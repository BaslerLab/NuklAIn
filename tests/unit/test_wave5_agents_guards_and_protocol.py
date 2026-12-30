"""Comprehensive Wave 5 tests for nuklain.agents, context/loop guards, Fred integration, and cloning protocols.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import asyncio
import json
import os
import signal
import subprocess
import sys
import types
from pathlib import Path
from typing import Any

import httpx2
import openai
import pytest
from nuklain.agent.fred import (
    AssistantDoneEvent,
    FredAgent,
    LLMProfile,
    ReasoningDeltaEvent,
    ThinkingDeltaEvent,
    ToolCallFinishedEvent,
    hydrate_workspace_context,
)
from nuklain.agent.guards import (
    ConstructDigestCard,
    NoRawDnaWriteGuard,
    ReasoningLoopGuard,
    RepeatErrorBreaker,
    build_compact_agent_tools,
    clamp_completion_max_tokens,
    compact_tool_result_for_llm,
    parse_fenced_tool_arguments,
    validate_agent_tool_call_guards,
)
from nuklain.agents import (
    AgentDefinition,
    AgentManifest,
    AgentRegistry,
    CliAgentRunner,
    agent_status_summary,
)
from nuklain.history.dag import record_operation
from nuklain.history.protocol import (
    build_construct_pedigree,
    compute_ancestor_provenance_spans,
    export_cloning_protocol,
)
from nuklain.identity import ATTRIBUTION, find_repo_root
from nuklain.model.sequence import Feature, Primer, SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.spec import ActionContext
from nuklain.tools.gibson import InputModel as GibsonInput
from nuklain.tools.gibson import SettingsModel as GibsonSettings
from nuklain.tools.gibson import execute as gibson_execute
from nuklain.tools.pcr import InputModel as PcrInput
from nuklain.tools.pcr import SettingsModel as PcrSettings
from nuklain.tools.pcr import execute as pcr_execute


def _sse_bytes(*chunks: dict[str, Any]) -> bytes:
    lines = [f"data: {json.dumps(chunk)}\n\n" for chunk in chunks]
    lines.append("data: [DONE]\n\n")
    return "".join(lines).encode("utf-8")


# ---------------------------------------------------------------------------
# 1. Context-Safe Compact Tools & Tool Result Compaction
# ---------------------------------------------------------------------------


def test_build_compact_agent_tools_under_budget() -> None:
    """Compact tool definitions stay < 36,000 chars with handle references and essential domain props."""
    registry = ToolRegistry.discover()
    tools = build_compact_agent_tools(registry)
    payload_str = json.dumps(tools)
    assert len(payload_str) < 36_000
    assert "$defs" not in payload_str

    by_name = {t["function"]["name"]: t["function"] for t in tools}
    assert "read_tool_docs" in by_name
    for spec in registry.list_tools():
        assert spec.manifest.id in by_name

    # Single-construct tools use `construct_id` / `input_path`, multi-fragment tools use `record_ids` / `fragments`
    assert "construct_id" in by_name["digest"]["parameters"]["properties"]["input"]["properties"]
    assert "input_path" in by_name["seq_inspect"]["parameters"]["properties"]["input"]["properties"]
    assert "export_protocol" in (
        by_name["seq_inspect"]["parameters"]["properties"]["input"]["properties"]["action"].get("enum") or []
    )
    assert "target_start" in by_name["primer_design"]["parameters"]["properties"]["input"]["properties"]
    assert "fwd_enzyme" in by_name["primer_design"]["parameters"]["properties"]["input"]["properties"]
    assert "output_path" in by_name["convert"]["parameters"]["properties"]["input"]["properties"]
    assert "fragments" in by_name["soe_pcr"]["parameters"]["properties"]["input"]["properties"]
    assert "record_ids" in by_name["gibson"]["parameters"]["properties"]["input"]["properties"]


def test_compact_tool_result_for_llm_500kb_caps_blobs_and_read_file_guard(tmp_path: Path) -> None:
    """500 kb construct compresses to <350-token card, caps tables at 25, spills >12 KB, and blocks raw reads."""
    seq_500k = "ATGC" * 125_000  # 500,000 bp
    many_features = [
        Feature(
            id=f"feat_{i:03d}",
            start=i * 100,
            end=i * 100 + 80,
            strand=1,
            type="CDS",
            label=f"gene_{i:03d}",
        )
        for i in range(40)
    ]
    big_rec = SequenceRecord.from_sequence(
        seq_500k,
        id="pHuge500k",
        name="pHuge500k_construct",
        topology="circular",
        features=many_features,
        primers=[Primer(id="pr1", name="fwd1", sequence="ATGC" * 5, start=0, end=20, strand=1, tm=60.0)],
    )
    big_rec = record_operation(
        big_rec,
        tool="seq_edit",
        actor="agent",
        fwd=[{"ins": [0, "AAAA"]}],
        params={"operation": "insert"},
    )

    cuts = [{"enzyme": "EcoRI", "top_cut": i * 1000} for i in range(60)]
    payload = {
        "tool_id": "digest",
        "status": "ok",
        "replay_spec": {"heavy_internal": "x" * 1000},
        "output": {
            "record": big_rec.model_dump(mode="json", by_alias=True),
            "cuts": cuts,
            "orfs": [{"id": f"orf_{i}", "len": 300} for i in range(45)],
            "features": [f.model_dump(mode="json") for f in many_features],
            "hits": [{"id": f"hit_{i}"} for i in range(32)],
            "sequence": seq_500k,
        },
    }

    compact = compact_tool_result_for_llm("digest", payload, workspace_root=tmp_path)
    compact_str = json.dumps(compact)
    assert len(compact_str) <= 12_000
    assert "replay_spec" not in compact_str

    card_dict = compact["output"]["record"]
    card = ConstructDigestCard.model_validate(card_dict)
    assert card.id == "pHuge500k"
    assert card.length == 500_004
    assert card.feature_count == 40
    assert len(card.top_features) == 8
    assert card.primer_count == 1
    assert len(json.dumps(card.model_dump(mode="json"))) < 1400  # < 350 tokens

    for list_key, expected_total in (("cuts", 60), ("orfs", 45), ("features", 40), ("hits", 32)):
        capped = compact["output"][list_key]
        assert len(capped["items"]) == 25
        assert capped["total_count"] == expected_total
        assert capped["truncated"] is True

    # Test > 12,000 char spill into `.nuklain/blobs/<sha256>.json`
    huge_summary_payload = {
        "tool_id": "annotate",
        "status": "ok",
        "output": {
            "summary": "Annotated large genome",
            "hits": [{"id": f"hit_{i}", "note": "Z" * 800} for i in range(25)],
        },
    }
    spilled = compact_tool_result_for_llm(
        "annotate",
        huge_summary_payload,
        workspace_root=tmp_path,
        max_chars=12_000,
    )
    assert spilled["blob_saved"] is True
    blob_rel = spilled["blob_path"]
    assert blob_rel.startswith(".nuklain/blobs/")
    blob_file = tmp_path / blob_rel
    assert blob_file.is_file()
    assert json.loads(blob_file.read_text(encoding="utf-8"))["tool_id"] == "annotate"

    # Test `workspace_ops` `read_file` interception on > 4 KB sequence files
    blocked_read = compact_tool_result_for_llm(
        "workspace_ops",
        {
            "tool_id": "workspace_ops",
            "status": "ok",
            "output": {
                "action": "read_file",
                "path": "construct.gb",
                "content": "LOCUS       pBig\n" + ("ATGC" * 1500),
            },
        },
        workspace_root=tmp_path,
    )
    assert blocked_read["status"] == "error"
    assert "seq_inspect" in blocked_read["error"]


# ---------------------------------------------------------------------------
# 2. NoRawDnaWriteGuard, Fenced Args, Token Clamping, Loop & Error Breakers
# ---------------------------------------------------------------------------


def test_guards_raw_dna_fenced_args_clamping_and_breakers(tmp_path: Path) -> None:
    """Validate NoRawDnaWriteGuard, parse_fenced_tool_arguments, token clamping, and breakers."""
    dna_250 = "ATGC" * 62 + "AT"  # 250 bp
    assert len(dna_250) == 250

    err_edit = validate_agent_tool_call_guards(
        "seq_edit",
        {"construct_id": "active", "operation": "insert", "position": 0, "sequence": dna_250},
    )
    assert err_edit is not None
    assert "NoRawDnaWriteGuard" in err_edit
    assert "gibson" in err_edit and "seq_edit" in err_edit

    err_conv = validate_agent_tool_call_guards("convert", {"sequence": dna_250})
    assert err_conv is not None

    with pytest.raises(ValueError, match="NoRawDnaWriteGuard"):
        NoRawDnaWriteGuard(max_inline_dna_bases=120).enforce("seq_edit", {"sequence": dna_250})

    # Short primer / handle-only calls pass cleanly
    assert (
        validate_agent_tool_call_guards(
            "seq_edit",
            {"construct_id": "active", "operation": "insert", "position": 0, "sequence": "GAATTCGCCACC"},
        )
        is None
    )
    assert validate_agent_tool_call_guards("digest", {"construct_id": "active", "enzymes": ["EcoRI"]}) is None

    # Pre-call workspace_ops.read_file block on > 4 KB sequence file
    big_fa = tmp_path / "plasmid.fasta"
    big_fa.write_text(">pBig\n" + ("ATGC" * 1500), encoding="utf-8")
    read_err = validate_agent_tool_call_guards(
        "workspace_ops",
        {"action": "read_file", "path": "plasmid.fasta"},
        workspace_root=tmp_path,
    )
    assert read_err is not None
    assert "seq_inspect" in read_err

    # Fenced tool JSON parsing (INC-005)
    assert parse_fenced_tool_arguments('```json\n{"input": {"action": "overview"}}\n```') == {
        "input": {"action": "overview"}
    }
    assert parse_fenced_tool_arguments('{"input": {"path": "x.md"}}```') == {
        "input": {"path": "x.md"}
    }
    assert parse_fenced_tool_arguments('{"content": "```python\\nprint(1)\\n```"}') == {
        "content": "```python\nprint(1)\n```"
    }

    # Max tokens clamping (INC-003)
    huge_msgs = [{"role": "user", "content": "X" * 135_000}]
    clamped = clamp_completion_max_tokens(4096, huge_msgs, None, model_ctx_limit=48_000)
    assert 1 <= clamped < 4096

    # ReasoningLoopGuard (n-gram repeat & max_thinking_chars)
    rguard = ReasoningLoopGuard()
    phrase = "Wait, let me verify again. "  # 27 chars
    tripped_msg: str | None = None
    for _ in range(6):
        res = rguard.feed(phrase)
        if res is not None:
            tripped_msg = res
            break
    assert tripped_msg is not None
    assert rguard.tripped is True

    rguard2 = ReasoningLoopGuard(max_thinking_chars=16_000)
    unique_part_1 = "".join(f"Token-{i:05d}-alpha " for i in range(500))  # 9,500 chars
    unique_part_2 = "".join(f"Token-{i:05d}-beta! " for i in range(500))  # 9,500 chars
    assert rguard2.feed(unique_part_1) is None
    limit_trip = rguard2.feed(unique_part_2)
    assert limit_trip is not None and "max_thinking_chars" in limit_trip

    # RepeatErrorBreaker
    breaker = RepeatErrorBreaker(max_identical_errors=2)
    assert breaker.record_error("digest", "Unknown enzyme FooBar") is None
    guidance = breaker.record_error("digest", "Unknown enzyme FooBar")
    assert guidance is not None
    assert breaker.tripped is True
    assert "read_tool_docs" in guidance


async def test_fred_loop_guard_aborts_stream_and_runs_synthesis(tmp_path: Path) -> None:
    """Fred cancels looped `<think>` streams cleanly, closes response, and triggers non-tool synthesis."""
    captured: list[dict[str, Any]] = []
    closed_flag = {"closed": False}

    class _LoopingStream:
        def __init__(self) -> None:
            self._idx = 0
            self._chunks = [
                types.SimpleNamespace(
                    choices=[
                        types.SimpleNamespace(
                            delta=types.SimpleNamespace(
                                reasoning_content="Checking the same codon over again! ",
                                content=None,
                                tool_calls=None,
                            ),
                            message=None,
                        )
                    ]
                )
                for _ in range(10)
            ]

        def __aiter__(self) -> _LoopingStream:
            return self

        async def __anext__(self) -> Any:
            if self._idx >= len(self._chunks):
                raise StopAsyncIteration
            item = self._chunks[self._idx]
            self._idx += 1
            return item

        async def aclose(self) -> None:
            closed_flag["closed"] = True

    class _MockCompletions:
        async def create(self, **kwargs: Any) -> Any:
            captured.append(kwargs)
            if len(captured) == 1:
                return _LoopingStream()
            return types.SimpleNamespace(
                choices=[
                    types.SimpleNamespace(
                        delta=None,
                        message=types.SimpleNamespace(
                            reasoning_content=None,
                            content="Clean non-tool synthesis after loop guard.",
                            tool_calls=None,
                        ),
                    )
                ]
            )

    fake_client = types.SimpleNamespace(
        chat=types.SimpleNamespace(completions=_MockCompletions())
    )
    agent = FredAgent(
        profile=LLMProfile(name="mock", model="qwen3.6"),
        workspace_root=tmp_path,
        client=fake_client,
    )
    done, events = await agent.run("Analyze construct")

    assert closed_flag["closed"] is True
    assert len(captured) == 2
    assert "tools" in captured[0]
    assert "tools" not in captured[1]
    assert any(isinstance(e, ReasoningDeltaEvent) for e in events)
    assert isinstance(done, AssistantDoneEvent)
    assert done.content == "Clean non-tool synthesis after loop guard."


async def test_fred_error_breaker_and_diagnostics_hook(tmp_path: Path) -> None:
    """Fred stops after 2 identical tool errors with remediation guidance and calls record_crash on LLM failure."""
    captured: list[dict[str, Any]] = []

    def handler(body: dict[str, Any], step_idx: int) -> bytes:
        if "tools" in body:
            return _sse_bytes(
                {
                    "id": f"chatcmpl-err-{step_idx}",
                    "object": "chat.completion.chunk",
                    "created": 1,
                    "model": "mock-model",
                    "choices": [
                        {
                            "index": 0,
                            "delta": {
                                "tool_calls": [
                                    {
                                        "index": 0,
                                        "id": f"call_err_{step_idx}",
                                        "type": "function",
                                        "function": {
                                            "name": "seq_edit",
                                            "arguments": json.dumps(
                                                {
                                                    "input": {
                                                        "operation": "insert",
                                                        "position": 0,
                                                        "sequence": "ATGC" * 65,
                                                    }
                                                }
                                            ),
                                        },
                                    }
                                ]
                            },
                            "finish_reason": "tool_calls",
                        }
                    ],
                }
            )
        return _sse_bytes(
            {
                "id": "chatcmpl-recover",
                "object": "chat.completion.chunk",
                "created": 2,
                "model": "mock-model",
                "choices": [
                    {
                        "index": 0,
                        "delta": {
                            "content": "Stopped repeated inline DNA writes; use handle-based tools."
                        },
                        "finish_reason": "stop",
                    }
                ],
            }
        )

    def _transport_handler(request: httpx2.Request) -> httpx2.Response:
        body = json.loads(request.content.decode("utf-8"))
        idx = len(captured)
        captured.append(body)
        return httpx2.Response(
            200,
            content=handler(body, idx),
            headers={"content-type": "text/event-stream"},
        )

    http_client = openai.DefaultAsyncHttpxClient(transport=httpx2.MockTransport(_transport_handler))
    agent = FredAgent(
        profile=LLMProfile(name="mock", model="mock-model", max_steps=6),
        workspace_root=tmp_path,
        http_client=http_client,
        api_key="sk-test",
    )
    done, events = await agent.run("Insert 260 bp raw DNA")

    # 2 tool steps + 1 non-tool synthesis (never burned all 6 steps)
    assert len(captured) == 3
    assert "tools" not in captured[2]
    finished = [e for e in events if isinstance(e, ToolCallFinishedEvent)]
    assert len(finished) == 2
    assert finished[1].error is not None and "RepeatErrorBreaker" in finished[1].error
    assert done.content == "Stopped repeated inline DNA writes; use handle-based tools."

    # Verify real `nuklain.diagnostics.record_crash` persistence on LLM exception
    class _FailingClient:
        class _C:
            async def create(self, **kwargs: Any) -> Any:
                raise RuntimeError("Upstream 500 with sk-secret12345678")

        chat = types.SimpleNamespace(completions=_C())

    broken_agent = FredAgent(
        profile=LLMProfile(name="mock", model="mock-model"),
        workspace_root=tmp_path,
        client=_FailingClient(),
    )
    with pytest.raises(RuntimeError, match="Upstream 500"):
        await broken_agent.run("Trigger crash hook")
    crashes_file = tmp_path / ".nuklain" / "crashes.jsonl"
    assert crashes_file.is_file()
    crash_text = crashes_file.read_text(encoding="utf-8")
    assert "fred.stream_turn" in crash_text
    assert "sk-secret12345678" not in crash_text


# ---------------------------------------------------------------------------
# 3. Declarative `.md` Agent Registry, Status Summary, Wrappers & CliAgentRunner
# ---------------------------------------------------------------------------


def test_agent_registry_discovers_six_builtin_and_custom_agents(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """AgentRegistry discovers all 6 configs/agents/*.md + .nuklain/agents/ without leaking keys."""
    repo_root = find_repo_root(Path(__file__))
    assert repo_root is not None

    # Create a custom project agent in `.nuklain/agents/`
    custom_dir = tmp_path / ".nuklain" / "agents"
    custom_dir.mkdir(parents=True)
    (custom_dir / "custom-cli.md").write_text(
        "---\n"
        "name: custom-cli\n"
        "title: Custom CLI Worker\n"
        "description: Test custom agent\n"
        "driver: cli_agent\n"
        "sandbox: direct\n"
        "binary: python3\n"
        "api_key_env: CUSTOM_AGENT_SECRET\n"
        "tools:\n"
        "  - seq_inspect\n"
        "  - digest\n"
        "---\n\n"
        f"{ATTRIBUTION}\n\n"
        "Custom instructions.\n",
        encoding="utf-8",
    )

    reg = AgentRegistry.discover(workspace_root=tmp_path, repo_root=repo_root)
    assert not reg.discovery_errors
    names = reg.list_names()
    for expected in (
        "fred-local",
        "fred-cloud",
        "agy-flash",
        "agy-pro",
        "opencode-local",
        "opencode-scicore",
        "custom-cli",
    ):
        assert expected in names

    assert reg.get("fred-local").manifest.driver == "openai_compat"
    assert reg.get("fred-cloud").manifest.api_key_env == "OPENAI_API_KEY"
    assert reg.get("agy-flash").manifest.bwrap_wrapper == "scripts/agents/nkl-agy-bwrap.sh"
    assert reg.get("opencode-scicore").manifest.bwrap_wrapper == "scripts/agents/nkl-opencode-bwrap.sh"

    # Ensure status summary never exposes secret key value
    monkeypatch.setenv("CUSTOM_AGENT_SECRET", "sk-never-leak-this-secret")
    status = agent_status_summary(reg.get("custom-cli"), workspace_root=tmp_path)
    assert status.api_key_present is True
    assert status.binary_available is True
    assert "sk-never-leak-this-secret" not in json.dumps(status.model_dump())

    monkeypatch.delenv("CUSTOM_AGENT_SECRET", raising=False)
    status_missing = agent_status_summary(reg.get("custom-cli"), workspace_root=tmp_path)
    assert status_missing.api_key_present is False


def test_shell_bwrap_wrappers_containment_and_dry_run(tmp_path: Path) -> None:
    """Verify shell wrappers enforce subfolder containment, ulimit, bwrap isolation, and env forwarding."""
    repo_root = find_repo_root(Path(__file__))
    assert repo_root is not None

    for rel in ("scripts/agents/nkl-agy-bwrap.sh", "scripts/agents/nkl-opencode-bwrap.sh"):
        script = repo_root / rel
        assert script.is_file()
        assert os.access(script, os.X_OK)
        text = script.read_text(encoding="utf-8")
        assert ATTRIBUTION in text
        assert str(Path.home()) not in text
        assert "/Users/" not in text

    # Dry-run test checking bwrap command generation and env forwarding
    target_dir = tmp_path / ".nuklain" / "agent_work"
    env = dict(os.environ)
    env.update(
        {
            "NUKLAIN_WORKSPACE_ROOT": str(tmp_path),
            "NUKLAIN_TARGET_DIR": str(target_dir),
            "NUKLAIN_BWRAP_DRY_RUN": "1",
            "NUKLAIN_AGENT_BINARY": sys.executable,
            "NUKLAIN_AGENT_ARG": "scicore",
            "NUKLAIN_DAEMON_URL": "http://127.0.0.1:8765",
            "NUKLAIN_MCP_URL": "http://127.0.0.1:8765/mcp",
            "NUKLAIN_DAEMON_TOKEN": "tok-test",
            "OPENCODE_CONFIG_CONTENT": '{"mcp":{"nuklain":{}}}',
            "NUKLAIN_API_KEY_ENV": "SCICORE_API_KEY",
            "SCICORE_API_KEY": "sk-sci-123",
        }
    )
    proc = subprocess.run(
        [str(repo_root / "scripts" / "agents" / "nkl-opencode-bwrap.sh"), "hello"],
        capture_output=True,
        text=True,
        env=env,
        check=True,
    )
    lines = proc.stdout.splitlines()
    assert "--bind" in lines and str(target_dir.resolve()) in lines
    assert "/workspace" in lines
    assert "NUKLAIN_MCP_URL" in lines
    assert "OPENCODE_CONFIG_CONTENT" in lines
    assert "SCICORE_API_KEY" in lines

    # Containment test: reject escaping target outside workspace_root
    bad_env = dict(env)
    bad_env["NUKLAIN_TARGET_DIR"] = "/tmp"
    bad_proc = subprocess.run(
        [str(repo_root / "scripts" / "agents" / "nkl-agy-bwrap.sh"), "hello"],
        capture_output=True,
        text=True,
        env=bad_env,
        check=False,
    )
    assert bad_proc.returncode != 0


async def test_cli_agent_runner_mcp_injection_and_killpg_on_cancel(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """CliAgentRunner injects MCP env vars, streams output, delegates via FredAgent, and kills pg on cancel."""
    helper = tmp_path / "echo_agent.py"
    helper.write_text(
        "import json, os, sys\n"
        "print(json.dumps({\n"
        "  'daemon': os.environ.get('NUKLAIN_DAEMON_URL'),\n"
        "  'mcp': os.environ.get('NUKLAIN_MCP_URL'),\n"
        "  'token': os.environ.get('NUKLAIN_DAEMON_TOKEN'),\n"
        "  'opencode': json.loads(os.environ.get('OPENCODE_CONFIG_CONTENT', '{}')),\n"
        "  'cwd': os.getcwd(),\n"
        "  'args': sys.argv[1:],\n"
        "}))\n",
        encoding="utf-8",
    )

    defn = AgentDefinition(
        manifest=AgentManifest(
            name="test-cli-mcp",
            title="Test CLI MCP",
            description="Test CLI runner",
            driver="cli_agent",
            sandbox="direct",
            binary=sys.executable,
            agent_arg=str(helper),
            attach_mcp=True,
            workspace_mode="subfolder",
            subfolder=".nuklain/agent_work",
        )
    )
    runner = CliAgentRunner()
    res = await runner.run(
        defn,
        "inspect plasmid",
        workspace_root=tmp_path,
        daemon_url="http://127.0.0.1:8765",
        daemon_token="secret-tok",
    )
    assert res.returncode == 0
    out_obj = json.loads(res.stdout)
    assert out_obj["daemon"] == "http://127.0.0.1:8765"
    assert out_obj["mcp"] == "http://127.0.0.1:8765/mcp"
    assert out_obj["token"] == "secret-tok"
    assert out_obj["opencode"]["mcp"]["nuklain"]["url"] == "http://127.0.0.1:8765/mcp"
    assert Path(out_obj["cwd"]) == (tmp_path / ".nuklain" / "agent_work").resolve()
    assert out_obj["args"] == ["inspect plasmid"]

    # Test FredAgent delegation via `.nuklain/agents/*.md`
    agents_dir = tmp_path / ".nuklain" / "agents"
    agents_dir.mkdir(parents=True)
    (agents_dir / "test-cli-mcp.md").write_text(
        "---\n"
        "name: test-cli-mcp\n"
        "title: Test CLI MCP\n"
        "description: Delegated CLI agent\n"
        "driver: cli_agent\n"
        "sandbox: direct\n"
        f"binary: {sys.executable}\n"
        f"agent_arg: {helper}\n"
        "attach_mcp: true\n"
        "---\n\n"
        f"{ATTRIBUTION}\n",
        encoding="utf-8",
    )
    ws_ctx = hydrate_workspace_context(workspace_root=tmp_path)
    fred = FredAgent(workspace_root=tmp_path)
    done, events = await fred.run(
        "run delegated prompt",
        context=ws_ctx,
        agent_name="test-cli-mcp",
        daemon_url="http://127.0.0.1:8765",
        daemon_token="tok-delegated",
    )
    assert any(isinstance(e, ThinkingDeltaEvent) for e in events)
    assert "http://127.0.0.1:8765/mcp" in done.content

    # Test immediate process group kill via `os.killpg(proc.pid, signal.SIGKILL)` on cancel_event
    sleeper = tmp_path / "sleep_agent.py"
    sleeper.write_text(
        "import sys, time\n"
        "print('started', flush=True)\n"
        "time.sleep(30)\n",
        encoding="utf-8",
    )
    sleep_defn = AgentDefinition(
        manifest=AgentManifest(
            name="test-sleep",
            title="Test Sleep",
            description="Cancel test",
            driver="cli_agent",
            sandbox="direct",
            binary=sys.executable,
            agent_arg=str(sleeper),
            timeout_s=30.0,
        )
    )
    killpg_calls: list[tuple[int, int]] = []
    real_killpg = os.killpg

    def _spy_killpg(pgid: int, sig: int) -> None:
        killpg_calls.append((pgid, sig))
        real_killpg(pgid, sig)

    monkeypatch.setattr("nuklain.agents.runner.os.killpg", _spy_killpg)

    cancel_ev = asyncio.Event()

    async def _trigger_cancel(ev: Any) -> None:
        if ev.line == "started":
            cancel_ev.set()

    cancel_res = await runner.run(
        sleep_defn,
        "",
        workspace_root=tmp_path,
        cancel_event=cancel_ev,
        on_event=_trigger_cancel,
    )
    assert cancel_res.cancelled is True
    assert any(sig == signal.SIGKILL for _, sig in killpg_calls)


# ---------------------------------------------------------------------------
# 4. Pedigree Graph, Provenance Spans & Wet-Lab Cloning Protocol Export
# ---------------------------------------------------------------------------


def test_pedigree_provenance_spans_and_protocol_export() -> None:
    """build_construct_pedigree, compute_ancestor_provenance_spans, and export_cloning_protocol work end-to-end."""
    # Empty construct fallback on compute_ancestor_provenance_spans
    bare = SequenceRecord.from_sequence("ATGC" * 10, id="pBare", name="BarePlasmid", topology="circular")
    bare_spans = compute_ancestor_provenance_spans(bare)
    assert len(bare_spans) == 1
    assert bare_spans[0].start == 0
    assert bare_spans[0].end == 40
    assert bare_spans[0].label == "BarePlasmid"

    # Real PCR -> Gibson multi-ancestor workflow
    template_seq = (
        "AAACCCGGGTTTAAACCCGGGTTT"
        "ATGGCTAGCAAAGGTGAACTATAA"
        "GGGGTTTTCCCCAAAATTTTGGGG"
    )
    template = SequenceRecord.from_sequence(
        template_seq,
        id="pDonor",
        name="pDonor_GFP",
        topology="circular",
        features=[Feature(id="gfp", start=24, end=48, strand=1, type="CDS", label="gfp_mini")],
    )
    ctx = ActionContext()
    pcr_out = pcr_execute(
        PcrInput(
            record=template,
            fwd_primer="TTGACAATTAATCATCGGCTCGTATAAATGGCTAGCAAAGGTG",
            rev_primer="GCCAAGCTTTTATAGTTCACCTTTG",
            product_id="gfp_amp",
        ),
        PcrSettings(min_3prime_match=12),
        ctx,
    )
    pcr_rec = pcr_out.record

    # Build vector sharing terminal overlaps with the PCR amplicon
    amp_seq = pcr_rec.sequence_str()
    vec_seq = amp_seq[-20:] + ("ATATCGATCG" * 8) + amp_seq[:20]
    vector = SequenceRecord.from_sequence(
        vec_seq,
        id="pVec",
        name="pVec_backbone",
        topology="linear",
    )
    gibson_out = gibson_execute(
        GibsonInput(
            records=[vector, pcr_rec],
            product_id="pFinal_GFP",
            product_name="pFinal_GFP",
        ),
        GibsonSettings(min_overlap_bp=18, max_overlap_bp=40),
        ctx,
    )
    final_rec = gibson_out.record

    # Inject a discarded fragment stub on a digest op to test discarded stub extraction
    final_with_discard = record_operation(
        final_rec,
        tool="digest",
        actor="user",
        fwd=[],
        params={
            "enzymes": ["EcoRI", "HindIII"],
            "discarded_fragments": [{"id": "stuffer_500bp", "length": 500}],
        },
    )

    pedigree = build_construct_pedigree(final_with_discard)
    kinds = {n.kind for n in pedigree.nodes}
    assert {"ancestor", "operation", "product", "discarded_fragment"} <= kinds
    assert any(n.tool == "gibson" for n in pedigree.nodes)
    assert any(n.tool == "pcr" for n in pedigree.nodes)
    assert any(e.kind == "op_to_discarded" for e in pedigree.edges)
    assert any(e.kind == "op_to_product" for e in pedigree.edges)

    # Provenance spans cover [0, len) with ancestor + overlap labels & palette colors
    spans = compute_ancestor_provenance_spans(final_with_discard)
    assert spans
    assert spans[0].start == 0
    assert spans[-1].end == final_with_discard.current.length
    assert all(spans[i].end == spans[i + 1].start for i in range(len(spans) - 1))
    assert all(s.color.startswith("#") for s in spans)

    # Export cloning protocol in markdown, html, and json
    md_proto = export_cloning_protocol(final_with_discard, format="markdown")
    assert ATTRIBUTION in md_proto
    assert "Materials & Methods — Plasmid Construction" in md_proto
    assert "EcoRI" in md_proto
    assert "Expected Colony PCR Check Sizes" in md_proto
    assert "TTGACAATTAATCATCGGCTCGTATAAATGGCTAGCAAAGGTG" in md_proto

    html_proto = export_cloning_protocol(final_with_discard, format="html")
    assert "<!DOCTYPE html>" in html_proto
    assert "Materials &amp; Methods" in html_proto
    assert ATTRIBUTION in html_proto

    json_proto = json.loads(export_cloning_protocol(final_with_discard, format="json"))
    assert json_proto["record_id"] == "pFinal_GFP"
    assert len(json_proto["steps"]) >= 3
    assert len(json_proto["enzymes"]) >= 2
    assert len(json_proto["primers"]) >= 2
    assert len(json_proto["colony_pcr_checks"]) >= 1


async def test_fred_cancels_immediately_during_slow_prefill_and_thinking(
    tmp_path: Path,
) -> None:
    """FredAgent.stream_turn cancels mid-prefill and mid-reasoning without hanging or yielding AssistantDone."""
    prefill_started = asyncio.Event()

    class _SlowPrefillClient:
        class _C:
            async def create(self, **_kwargs: Any) -> Any:
                prefill_started.set()
                await asyncio.sleep(30.0)
                return []

        chat = types.SimpleNamespace(completions=_C())

    agent = FredAgent(
        profile=LLMProfile(name="mock", model="mock-slow"),
        workspace_root=tmp_path,
        client=_SlowPrefillClient(),
    )
    cancel_ev = asyncio.Event()

    async def _cancel_soon() -> None:
        await prefill_started.wait()
        cancel_ev.set()

    trigger = asyncio.create_task(_cancel_soon())
    collected: list[Any] = []
    async for ev in agent.stream_turn("Slow prefill", cancel_event=cancel_ev):
        collected.append(ev)
    await trigger
    assert not any(isinstance(ev, AssistantDoneEvent) for ev in collected)

    # Now test slow reasoning stream close + exit
    closed_flag = {"closed": False}

    class _SlowStream:
        def __init__(self) -> None:
            self._count = 0

        def __aiter__(self) -> _SlowStream:
            return self

        async def __anext__(self) -> Any:
            self._count += 1
            if self._count == 1:
                return types.SimpleNamespace(
                    choices=[
                        types.SimpleNamespace(
                            delta=types.SimpleNamespace(
                                reasoning_content="Thinking step 1...",
                                content="",
                                tool_calls=None,
                            )
                        )
                    ]
                )
            await asyncio.sleep(30.0)
            raise StopAsyncIteration

        async def aclose(self) -> None:
            closed_flag["closed"] = True

    class _SlowStreamClient:
        class _C:
            async def create(self, **_kwargs: Any) -> Any:
                return _SlowStream()

        chat = types.SimpleNamespace(completions=_C())

    stream_agent = FredAgent(
        profile=LLMProfile(name="mock", model="mock-stream"),
        workspace_root=tmp_path,
        client=_SlowStreamClient(),
    )
    cancel_ev2 = asyncio.Event()
    events2: list[Any] = []
    async for ev in stream_agent.stream_turn("Slow thinking", cancel_event=cancel_ev2):
        events2.append(ev)
        if isinstance(ev, ReasoningDeltaEvent):
            cancel_ev2.set()

    assert any(isinstance(ev, ReasoningDeltaEvent) for ev in events2)
    assert not any(isinstance(ev, AssistantDoneEvent) for ev in events2)
    assert closed_flag["closed"] is True


def test_agent_cli_manifests_binary_lookup_and_daemon_mcp_endpoint(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Built-in CLI agent manifests carry expected agent_arg/key env and /mcp speaks JSON-RPC 2.0."""
    from fastapi.testclient import TestClient
    from nuklain.agents.schema import resolve_cli_binary
    from nuklain.daemon.server import create_daemon_app

    repo_root = find_repo_root(Path(__file__))
    assert repo_root is not None
    reg = AgentRegistry.discover(workspace_root=tmp_path, repo_root=repo_root)

    assert reg.get("agy-flash").manifest.agent_arg == "antigravity-flash"
    assert reg.get("agy-pro").manifest.agent_arg == "antigravity-pro"
    assert reg.get("opencode-local").manifest.agent_arg == "opencode-local"
    assert reg.get("opencode-scicore").manifest.agent_arg == "opencode-scicore"
    assert reg.get("opencode-scicore").manifest.api_key_env == "LLM_PLATFORM_API_KEY"

    # resolve_cli_binary finds fallback binaries in ~/.local/bin without hardcoded user paths
    fake_home = tmp_path / "home_dir"
    local_bin = fake_home / ".local" / "bin"
    local_bin.mkdir(parents=True)
    fake_agy = local_bin / "agy"
    fake_agy.write_text("#!/bin/sh\necho ok\n", encoding="utf-8")
    fake_agy.chmod(0o755)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: fake_home))
    monkeypatch.setattr("nuklain.agents.schema.shutil.which", lambda _x: None)
    assert resolve_cli_binary("agy") == str(fake_agy)

    # Verify /mcp JSON-RPC 2.0 initialize, tools/list, and tools/call over HTTP Bearer & query token
    app = create_daemon_app(token="mcp-test-tok", workspace_root=tmp_path)
    client = TestClient(app)
    headers = {"Authorization": "Bearer mcp-test-tok"}

    assert client.get("/mcp?token=mcp-test-tok").status_code == 200
    assert client.get("/mcp").status_code == 401

    init_resp = client.post(
        "/mcp",
        headers=headers,
        json={"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {}},
    )
    assert init_resp.status_code == 200
    assert init_resp.json()["result"]["serverInfo"]["name"] == "nuklain"

    tools_resp = client.post(
        "/mcp?token=mcp-test-tok",
        json={"jsonrpc": "2.0", "id": 2, "method": "tools/list", "params": {}},
    )
    assert tools_resp.status_code == 200
    tool_names = {t["name"] for t in tools_resp.json()["result"]["tools"]}
    assert {"seq_inspect", "seq_edit", "convert", "pcr", "digest", "ui_control"} <= tool_names

    rec = SequenceRecord.from_sequence(
        "ATGC" * 10,
        id="pMcpTest",
        name="pMcpTest",
        molecule="DNA",
        topology="circular",
    )
    app.state.open_records[rec.id] = rec
    app.state.active_construct_id = rec.id

    call_resp = client.post(
        "/mcp",
        headers=headers,
        json={
            "jsonrpc": "2.0",
            "id": 3,
            "method": "tools/call",
            "params": {"name": "seq_inspect", "arguments": {"action": "overview"}},
        },
    )
    assert call_resp.status_code == 200
    rpc_result = call_resp.json()["result"]
    assert rpc_result["isError"] is False
    parsed_tool_out = json.loads(rpc_result["content"][0]["text"])
    assert parsed_tool_out["output"]["record_id"] == "pMcpTest"


def test_topology_switch_protocol_workspace_save_and_fred_export_formats(
    tmp_path: Path,
) -> None:
    """seq_edit set_topology, seq_inspect export_protocol save, and convert FASTA/SnapGene (.dna with history)."""
    from nuklain.io.snapgene_io import load_snapgene
    from nuklain.tools.convert.schema import InputModel as ConvertInput
    from nuklain.tools.convert.schema import SettingsModel as ConvertSettings
    from nuklain.tools.convert.tool import execute as convert_execute
    from nuklain.tools.seq_edit.schema import InputModel as SeqEditInput
    from nuklain.tools.seq_edit.schema import SettingsModel as SeqEditSettings
    from nuklain.tools.seq_edit.tool import execute as seq_edit_execute
    from nuklain.tools.seq_inspect.schema import InputModel as SeqInspectInput
    from nuklain.tools.seq_inspect.schema import SettingsModel as SeqInspectSettings
    from nuklain.tools.seq_inspect.tool import execute as seq_inspect_execute

    base = SequenceRecord.from_sequence(
        "ATGGCTAGC" * 10,
        id="pTopoTest",
        name="pTopoTest",
        molecule="DNA",
        topology="circular",
        features=[
            Feature(id="f_wrap", start=70, end=15, strand=1, type="misc_feature", label="OriWrap"),
        ],
    )
    ctx_fred = ActionContext(workspace_root=tmp_path, surface="fred")

    # 1. set_topology -> linear clamps wrap-around feature & logs HistoryNode
    lin_out = seq_edit_execute(
        SeqEditInput(record=base, operation="set_topology", topology="linear"),
        SeqEditSettings(),
        ctx_fred,
    )
    assert lin_out.record.topology == "linear"
    assert lin_out.record.current.features[0].end == base.current.length
    assert lin_out.record.history[-1].params["operation"] == "set_topology"

    # Toggle back to circular
    circ_out = seq_edit_execute(
        SeqEditInput(record=lin_out.record, operation="set_topology", topology="circular"),
        SeqEditSettings(),
        ctx_fred,
    )
    assert circ_out.record.topology == "circular"

    # 2. export_protocol on fred surface saves under protocols/ and includes exact path in summary
    proto_out = seq_inspect_execute(
        SeqInspectInput(record=circ_out.record, action="export_protocol", protocol_format="markdown"),
        SeqInspectSettings(),
        ctx_fred,
    )
    assert proto_out.output_path is not None
    assert Path(proto_out.output_path).is_file()
    assert "protocols/pTopoTest_protocol.md" in proto_out.summary

    # 3. convert on fred surface without output_path exports FASTA and SnapGene .dna (with history) cleanly
    fasta_out = convert_execute(
        ConvertInput(record=circ_out.record, to_format="fasta"),
        ConvertSettings(),
        ctx_fred,
    )
    assert fasta_out.output_path is not None
    fasta_file = Path(fasta_out.output_path)
    assert fasta_file.is_file()
    assert fasta_file.suffix in {".fasta", ".fa"}
    assert ">pTopoTest" in fasta_file.read_text(encoding="utf-8")

    dna_out = convert_execute(
        ConvertInput(record=circ_out.record, to_format="snapgene", include_history=True),
        ConvertSettings(),
        ctx_fred,
    )
    assert dna_out.output_path is not None
    dna_file = Path(dna_out.output_path)
    assert dna_file.is_file()
    assert dna_file.suffix == ".dna"
    reloaded = load_snapgene(dna_file)
    assert reloaded.topology == "circular"
    assert len(reloaded.history) >= 1
    assert (len(reloaded.ancestors) + len(reloaded.history)) >= 2


def test_compact_primer_design_inline_preservation_and_spill_note(tmp_path: Path) -> None:
    """`primer_design` with `simulate_pcr=True` stays inline <=12 KB; spills preserve key fields and warn against reading blobs."""
    from nuklain.tools.primer_design import (
        InputModel as PrimerDesignInput,
    )
    from nuklain.tools.primer_design import (
        SettingsModel as PrimerDesignSettings,
    )
    from nuklain.tools.primer_design import (
        execute as primer_design_execute,
    )

    seq = (
        "ATGGCTAGCAAAGGAAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTTAATGGGCACAAATTTTCTGTCAGTGGAGAG"
        * 12
    )
    rec = SequenceRecord.from_sequence(seq, id="pCompactTest", name="pCompactTest", topology="circular")
    out = primer_design_execute(
        PrimerDesignInput(
            record=rec,
            mode="overhang",
            target_start=50,
            target_end=600,
            fwd_enzyme="NdeI",
            rev_enzyme="NotI",
            simulate_pcr=True,
        ),
        PrimerDesignSettings(),
        ActionContext(workspace_root=tmp_path),
    )
    payload = {"tool_id": "primer_design", "status": "ok", "output": out.model_dump(mode="json")}

    # 1. Default 12,000 char budget keeps `primer_design` inline with no blob spill
    compacted = compact_tool_result_for_llm("primer_design", payload, workspace_root=tmp_path)
    assert "blob_saved" not in compacted
    assert len(json.dumps(compacted)) <= 12_000
    c_out = compacted["output"]
    assert c_out["record"]["kind"] == "construct_digest"
    assert c_out["amplicon_record"]["kind"] == "construct_digest"
    assert c_out["best_pair"] is not None
    assert len(c_out["primers"]) == 2
    assert c_out["oligo_order_tsv"]
    assert len(c_out["pairs"]) <= 3
    assert len(c_out["candidates"]) <= 4
    assert c_out["record_id"] == "pCompactTest"

    # 2. Forced spill under tight budget keeps `blob_path`, preserves small summary keys, and warns against `workspace_ops.read_file`
    spilled = compact_tool_result_for_llm(
        "primer_design",
        payload,
        workspace_root=tmp_path,
        max_chars=4_000,
    )
    assert spilled["blob_saved"] is True
    assert spilled["blob_path"].startswith(".nuklain/blobs/")
    assert "workspace_ops.read_file" in spilled["note"]
    assert ".nuklain/blobs/" in spilled["note"]
    assert spilled["record_id"] == "pCompactTest"
    assert spilled["best_pair"] is not None
    assert spilled["oligo_order_tsv"]
