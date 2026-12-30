"""Comprehensive Wave 1 tests for ToolRegistry, ExecutionRecorder, CLI, MCP, Daemon, and Fred.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import tomllib
from collections.abc import AsyncIterator
from pathlib import Path
from typing import Any

import httpx2
import openai
import pytest
from fastapi.testclient import TestClient
from mcp.server.mcpserver.exceptions import ResourceError
from nuklain import ATTRIBUTION, __version__
from nuklain.agent.fred import (
    AssistantDoneEvent,
    FredAgent,
    MissingAPIKeyError,
    ThinkingDeltaEvent,
    ToolCallFinishedEvent,
    ToolCallStartedEvent,
    hydrate_workspace_context,
    load_fred_system_prompt,
    load_llm_profile,
    resolve_api_key,
)
from nuklain.cli.app import create_app
from nuklain.daemon.server import create_daemon_app
from nuklain.identity import find_repo_root
from nuklain.io.nkl_json import load_nkl, save_nkl
from nuklain.mcp.server import create_mcp_server
from nuklain.model.sequence import SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import BiologicalFailureError, ExecutionRecorder
from nuklain.registry.spec import (
    ActionContext,
    ActionSpec,
    BaseToolSettings,
    ScientificSource,
    ToolManifest,
)
from pydantic import BaseModel
from starlette.websockets import WebSocketDisconnect
from typer.testing import CliRunner

# ---------------------------------------------------------------------------
# Helpers for mock OpenAI SSE streaming
# ---------------------------------------------------------------------------


def _sse_bytes(*payloads: dict[str, Any]) -> bytes:
    lines = [f"data: {json.dumps(p)}\n\n" for p in payloads]
    lines.append("data: [DONE]\n\n")
    return "".join(lines).encode("utf-8")


def _make_mock_openai_http_client(
    captured_requests: list[dict[str, Any]],
) -> Any:
    """Create a real `DefaultAsyncHttpxClient` simulating 2-step SSE tool calling."""
    call_counter = {"n": 0}

    def handler(request: httpx2.Request) -> httpx2.Response:
        call_counter["n"] += 1
        body = json.loads(request.content.decode("utf-8"))
        captured_requests.append(body)

        if call_counter["n"] == 1:
            # Step 1: stream thinking delta + partial tool_call fragments for `example_gc_window`
            args_str = json.dumps(
                {
                    "input": {"sequence": "GGGGCCCC", "topology": "circular"},
                    "settings": {"window_size": 4, "step": 4},
                }
            )
            half = len(args_str) // 2
            payload = _sse_bytes(
                {
                    "id": "chatcmpl-1",
                    "object": "chat.completion.chunk",
                    "created": 1,
                    "model": "gpt-4o-mini",
                    "choices": [
                        {
                            "index": 0,
                            "delta": {"reasoning_content": "Measuring GC... "},
                            "finish_reason": None,
                        }
                    ],
                },
                {
                    "id": "chatcmpl-1",
                    "object": "chat.completion.chunk",
                    "created": 1,
                    "model": "gpt-4o-mini",
                    "choices": [
                        {
                            "index": 0,
                            "delta": {
                                "tool_calls": [
                                    {
                                        "index": 0,
                                        "id": "call_gc_1",
                                        "type": "function",
                                        "function": {
                                            "name": "example_gc_window",
                                            "arguments": args_str[:half],
                                        },
                                    }
                                ]
                            },
                            "finish_reason": None,
                        }
                    ],
                },
                {
                    "id": "chatcmpl-1",
                    "object": "chat.completion.chunk",
                    "created": 1,
                    "model": "gpt-4o-mini",
                    "choices": [
                        {
                            "index": 0,
                            "delta": {
                                "tool_calls": [
                                    {
                                        "index": 0,
                                        "function": {"arguments": args_str[half:]},
                                    }
                                ]
                            },
                            "finish_reason": "tool_calls",
                        }
                    ],
                },
            )
            return httpx2.Response(
                200,
                content=payload,
                headers={"content-type": "text/event-stream"},
            )

        # Step 2: assistant reads tool output and replies with final answer
        payload = _sse_bytes(
            {
                "id": "chatcmpl-2",
                "object": "chat.completion.chunk",
                "created": 2,
                "model": "gpt-4o-mini",
                "choices": [
                    {
                        "index": 0,
                        "delta": {"content": "Overall GC fraction is 1.0."},
                        "finish_reason": "stop",
                    }
                ],
            }
        )
        return httpx2.Response(
            200,
            content=payload,
            headers={"content-type": "text/event-stream"},
        )

    return openai.DefaultAsyncHttpxClient(transport=httpx2.MockTransport(handler))


# ---------------------------------------------------------------------------
# ToolRegistry, ExecutionRecorder & Redaction + `nkl logs` CLI
# ---------------------------------------------------------------------------


def test_registry_discovers_builtin_and_plugins() -> None:
    """Auto-discovery finds `logs` and `example_gc_window` with clean contracts."""
    registry = ToolRegistry.discover()
    assert not registry.discovery_errors
    assert registry.has("logs")
    assert registry.has("example_gc_window")
    assert not registry.is_plugin("logs")
    assert registry.is_plugin("example_gc_window")
    assert registry.check_contracts() == {}


def test_execution_recorder_redaction_and_cli_logs_replay(tmp_path: Path) -> None:
    """ExecutionRecorder redacts secrets and `nkl logs` replays runs identically."""

    class _SecretInput(BaseModel):
        value: str
        api_key: str = ""
        fail: bool = False

    class _SecretSettings(BaseToolSettings):
        authorization: str = ""
        multiplier: int = 2

    class _SecretOutput(BaseModel):
        doubled: str

    def _exec(inp: _SecretInput, settings: _SecretSettings, ctx: ActionContext) -> _SecretOutput:
        _ = ctx
        if inp.fail:
            raise BiologicalFailureError("No ORF found")
        return _SecretOutput(doubled=inp.value * settings.multiplier)

    registry = ToolRegistry.discover()
    registry.register(
        ActionSpec(
            manifest=ToolManifest(
                id="secret_echo",
                cli_name="secret-echo",
                category="test",
                summary="Test tool verifying secret redaction.",
                scientific_sources=[ScientificSource(title="Test Spec", year=2026)],
            ),
            input_model=_SecretInput,
            settings_model=_SecretSettings,
            output_model=_SecretOutput,
            execute_fn=_exec,
        ),
        source="builtin",
    )

    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=registry)
    ctx = ActionContext(workspace_root=tmp_path, surface="python")

    recorder.run_tool(
        "secret_echo",
        {"value": "AT", "api_key": "sk-super-secret-value"},
        settings_overrides={"authorization": "Bearer topsecret", "multiplier": 3},
        ctx=ctx,
    )
    ok_id = recorder.last_run_id
    assert ok_id is not None

    with pytest.raises(BiologicalFailureError):
        recorder.run_tool("secret_echo", {"value": "AT", "fail": True}, ctx=ctx)

    # Also record a deterministic `example_gc_window` run for `nkl logs replay`
    gc_res = recorder.run_tool(
        "example_gc_window",
        {"sequence": "GGGGAAAA", "topology": "circular"},
        settings_overrides={"window_size": 4, "step": 4},
        ctx=ctx,
    )
    gc_run_id = recorder.last_run_id
    assert gc_run_id is not None

    # Ensure zero secrets hit disk in `.nuklain/execution.jsonl`
    raw_logs = (tmp_path / ".nuklain" / "execution.jsonl").read_text(encoding="utf-8")
    assert "sk-super-secret-value" not in raw_logs
    assert "Bearer topsecret" not in raw_logs
    assert "***REDACTED***" in raw_logs

    # Exercise `nkl logs tail|stats|show|replay` via Typer CliRunner
    runner = CliRunner()
    app = create_app(registry=ToolRegistry.discover())

    tail_err = runner.invoke(
        app,
        ["logs", "tail", "--errors", "--limit", "25", "--workspace", str(tmp_path), "--json"],
    )
    assert tail_err.exit_code == 0, tail_err.output
    err_data = json.loads(tail_err.output)
    assert err_data["total_count"] == 1
    assert err_data["records"][0]["status"] == "biological_failure"

    stats_res = runner.invoke(
        app,
        ["logs", "stats", "--by-tool", "--workspace", str(tmp_path), "--json"],
    )
    assert stats_res.exit_code == 0, stats_res.output
    stats_data = json.loads(stats_res.output)
    assert stats_data["stats"]["secret_echo"]["count"] == 2
    assert stats_data["stats"]["secret_echo"]["error_count"] == 1

    show_res = runner.invoke(
        app,
        ["logs", "show", ok_id, "--workspace", str(tmp_path), "--json"],
    )
    assert show_res.exit_code == 0, show_res.output
    show_data = json.loads(show_res.output)
    assert show_data["input_summary"]["api_key"] == "***REDACTED***"
    assert show_data["effective_settings"]["authorization"] == "***REDACTED***"

    replay_res = runner.invoke(
        app,
        ["logs", "replay", gc_run_id, "--workspace", str(tmp_path), "--json"],
    )
    assert replay_res.exit_code == 0, replay_res.output
    replay_data = json.loads(replay_res.output)
    assert replay_data["output"] == gc_res.output.model_dump(mode="json")
    assert replay_data["settings_sha256"] == gc_res.settings_sha256


# ---------------------------------------------------------------------------
# CLI surface checks (--version, epilog, no standalone fred, inspect, plugin, docs)
# ---------------------------------------------------------------------------


def test_cli_identity_epilog_and_no_standalone_fred(tmp_path: Path) -> None:
    """CLI preserves version, attribution epilog, core commands, and exposes no standalone `fred`."""
    repo_root = find_repo_root()
    assert repo_root is not None
    pyproj = tomllib.loads((repo_root / "pyproject.toml").read_text(encoding="utf-8"))
    core_pyproj = tomllib.loads(
        (repo_root / "packages" / "core" / "pyproject.toml").read_text(encoding="utf-8")
    )
    assert "fred" not in pyproj.get("project", {}).get("scripts", {})
    assert "fred" not in core_pyproj.get("project", {}).get("scripts", {})
    assert "nkl" in core_pyproj["project"]["scripts"]
    assert "nuklain" in core_pyproj["project"]["scripts"]

    runner = CliRunner(env={"COLUMNS": "200"})
    app = create_app()

    ver = runner.invoke(app, ["--version"])
    assert ver.exit_code == 0
    assert __version__ in ver.output
    assert ATTRIBUTION in ver.output

    help_res = runner.invoke(app, ["--help"])
    assert help_res.exit_code == 0
    normalized_help = " ".join(help_res.output.split())
    assert ATTRIBUTION in normalized_help
    for expected_cmd in (
        "inspect",
        "history",
        "logs",
        "docs",
        "plugin",
        "fred",
        "mcp",
        "ui",
        "daemon",
        "example-gc-window",
    ):
        assert expected_cmd in help_res.output

    # `nkl inspect` on `.nkl` file
    rec = SequenceRecord.from_sequence("ATGC" * 10, id="pTest", topology="circular")
    nkl_path = save_nkl(rec, tmp_path / "pTest.nkl")
    inspect_res = runner.invoke(app, ["inspect", str(nkl_path), "--json"])
    assert inspect_res.exit_code == 0
    inspect_json = json.loads(inspect_res.output)
    assert inspect_json["id"] == "pTest"
    assert inspect_json["length"] == 40
    assert inspect_json["topology"] == "circular"

    # `nkl plugin list` and `nkl plugin check`
    plist = runner.invoke(app, ["plugin", "list", "--json"])
    assert plist.exit_code == 0
    assert any(p["id"] == "example_gc_window" for p in json.loads(plist.output)["plugins"])

    pcheck = runner.invoke(app, ["plugin", "check", "--json"])
    assert pcheck.exit_code == 0, pcheck.output
    assert json.loads(pcheck.output)["ok"] is True

    # `nkl docs`
    docs_res = runner.invoke(app, ["docs", "example_gc_window", "--json"])
    assert docs_res.exit_code == 0
    docs_payload = json.loads(docs_res.output)
    assert "Gardiner-Garden" in docs_payload["markdown"]


# ---------------------------------------------------------------------------
# MCP Server tests (`list_tools`, `call_tool`, `read_resource`, `logs_*`)
# ---------------------------------------------------------------------------


async def test_mcp_server_tools_docs_and_logs(tmp_path: Path) -> None:
    """MCPServer exposes ActionSpec tools, `nuklain://docs/*` resources, and `logs_*`."""
    registry = ToolRegistry.discover()
    server = create_mcp_server(registry, workspace_root=tmp_path)

    tools = await server.list_tools()
    tool_names = {t.name for t in tools}
    assert {"example_gc_window", "logs", "logs_query", "logs_stats", "logs_replay"} <= tool_names

    resources = await server.list_resources()
    uris = {str(r.uri) for r in resources}
    assert "nuklain://docs/example_gc_window" in uris
    assert "nuklain://docs/logs" in uris

    doc_contents = list(await server.read_resource("nuklain://docs/example_gc_window"))
    assert len(doc_contents) == 1
    doc_text = str(doc_contents[0].content)
    assert ATTRIBUTION in doc_text
    assert "Gardiner-Garden" in doc_text
    assert "10.1016/0022-2836(87)90689-9" in doc_text

    with pytest.raises(ResourceError):
        await server.read_resource("nuklain://docs/nonexistent_tool")

    call_res = await server.call_tool(
        "example_gc_window",
        {
            "input": {"sequence": "GGGGAAAACCCC", "topology": "circular"},
            "settings": {"window_size": 4, "step": 4},
        },
    )
    payload = json.loads(call_res.content[0].text)  # type: ignore[union-attr]
    assert payload["tool_id"] == "example_gc_window"
    assert payload["status"] == "ok"
    assert [w["gc_fraction"] for w in payload["output"]["windows"]] == [1.0, 0.0, 1.0]

    # Query MCP logs
    q_res = await server.call_tool("logs_query", {"limit": 5})
    q_payload = json.loads(q_res.content[0].text)  # type: ignore[union-attr]
    assert q_payload["total_count"] == 1
    run_id = q_payload["records"][0]["run_id"]
    assert q_payload["records"][0]["surface"] == "mcp"

    stats_res = await server.call_tool("logs_stats", {})
    stats_payload = json.loads(stats_res.content[0].text)  # type: ignore[union-attr]
    assert stats_payload["stats"]["example_gc_window"]["count"] == 1

    replay_res = await server.call_tool("logs_replay", {"run_id": run_id})
    replay_payload = json.loads(replay_res.content[0].text)  # type: ignore[union-attr]
    assert replay_payload["output"] == payload["output"]
    assert replay_payload["settings_sha256"] == payload["settings_sha256"]


# ---------------------------------------------------------------------------
# Fred OpenAI-compatible host tests (SSE streaming, key resolution, undo)
# ---------------------------------------------------------------------------


def test_fred_config_prompt_and_secret_key_resolution(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Fred loads profiles + system prompt and resolves keys strictly via env/keyring."""
    profile = load_llm_profile("openai")
    assert profile.model == "gpt-4o-mini"
    assert profile.api_key_env == "OPENAI_API_KEY"

    prompt_md = load_fred_system_prompt()
    assert "Fred" in prompt_md
    assert ATTRIBUTION in prompt_md

    # No env var and mocked empty keyring -> remote profile returns None and raises on client build
    monkeypatch.delenv("OPENAI_API_KEY", raising=False)
    monkeypatch.setattr("nuklain.agent.fred.keyring.get_password", lambda _s, _a: None)
    assert resolve_api_key(profile, allow_local_placeholder=True) is None

    agent = FredAgent(profile=profile, workspace_root=tmp_path)
    with pytest.raises(MissingAPIKeyError):
        agent._get_client()

    # Keyring fallback resolves without writing anything to disk
    monkeypatch.setattr(
        "nuklain.agent.fred.keyring.get_password",
        lambda _s, acct: "sk-from-keyring" if acct == "openai" else None,
    )
    assert resolve_api_key(profile) == "sk-from-keyring"

    # Env var takes precedence over keyring
    monkeypatch.setenv("OPENAI_API_KEY", "sk-from-env")
    assert resolve_api_key(profile) == "sk-from-env"
    assert not list(tmp_path.rglob("*"))


async def test_fred_streaming_openai_tool_calling_and_undo(tmp_path: Path) -> None:
    """Fred streams typed events over OpenAI SSE tool calls and cleanly reverts via checkpoint."""
    captured: list[dict[str, Any]] = []
    http_client = _make_mock_openai_http_client(captured)
    profile = load_llm_profile("openai")

    construct = SequenceRecord.from_sequence("GGGGCCCC", id="pTest", topology="circular")
    nkl_path = save_nkl(construct, tmp_path / "pTest.nkl")
    ws_ctx = hydrate_workspace_context(
        workspace_root=tmp_path,
        open_records=[construct],
        selection=(0, 4),
    )

    agent = FredAgent(
        profile=profile,
        workspace_root=tmp_path,
        http_client=http_client,
        api_key="sk-test-mock",
    )

    done, events = await agent.run(
        "Compute GC fraction on GGGGCCCC",
        context=ws_ctx,
        checkpoint_targets=[nkl_path],
    )

    assert isinstance(events[0], ThinkingDeltaEvent)
    assert any(
        isinstance(e, ToolCallStartedEvent) and e.tool_id == "example_gc_window" for e in events
    )
    finished = [e for e in events if isinstance(e, ToolCallFinishedEvent)]
    assert len(finished) == 1
    assert finished[0].status == "ok"
    assert finished[0].result is not None
    assert finished[0].result["output"]["overall_gc"] == 1.0
    assert isinstance(done, AssistantDoneEvent)
    assert done.content == "Overall GC fraction is 1.0."
    assert done.tool_calls_count == 1
    assert done.checkpoint_id is not None

    # Confirm system prompt hydrated live workspace context & mounted tools
    assert len(captured) == 2
    sys_msg = captured[0]["messages"][0]["content"]
    assert "pTest" in sys_msg
    assert "Live Workspace Context" in sys_msg
    mounted_names = {t["function"]["name"] for t in captured[0]["tools"]}
    assert {"read_tool_docs", "example_gc_window", "logs"} <= mounted_names

    # Confirm Fred tool call was recorded under `surface="fred"`
    log_records = agent.recorder.log_store.query(tool_id="example_gc_window", limit=10)
    assert len(log_records) == 1
    assert log_records[0].surface == "fred"
    assert log_records[0].parent_run_id is not None

    # Simulate construct mutation via real History DAG operation and verify reversible undo restores it
    from nuklain.history.dag import record_operation

    mutated = record_operation(
        construct,
        tool="seq_edit",
        actor="agent",
        fwd=[{"ins": [0, "AAAA"]}],
        params={"op": "insert"},
    )
    save_nkl(mutated, nkl_path)
    assert load_nkl(nkl_path).sequence_str() == "AAAAGGGGCCCC"
    assert load_nkl(nkl_path).head_op == mutated.head_op

    restored = agent.revert(done.checkpoint_id)
    assert len(restored) == 1
    assert restored[0].sequence_str() == "GGGGCCCC"
    assert restored[0].head_op is None
    assert load_nkl(nkl_path).sequence_str() == "GGGGCCCC"


def test_execution_recorder_and_logs_sqlite_backend(tmp_path: Path) -> None:
    """ExecutionRecorder and `nkl logs` integrate cleanly with `SQLiteLogStore` via `logging.toml`."""
    (tmp_path / "configs").mkdir(parents=True)
    (tmp_path / "configs" / "logging.toml").write_text(
        'backend = "sqlite"\nworkspace_dir = ".nuklain"\nsqlite_filename = "logs.sqlite"\n',
        encoding="utf-8",
    )
    recorder = ExecutionRecorder(workspace_root=tmp_path)
    res = recorder.run_tool(
        "example_gc_window",
        {"sequence": "ATATGCGC", "topology": "linear"},
        settings_overrides={"window_size": 4, "step": 4},
        ctx=ActionContext(workspace_root=tmp_path, surface="cli"),
    )
    assert (tmp_path / ".nuklain" / "logs.sqlite").is_file()
    run_id = recorder.last_run_id
    assert run_id is not None

    runner = CliRunner(env={"COLUMNS": "200"})
    app = create_app()
    replay_res = runner.invoke(
        app,
        ["logs", "replay", run_id, "--workspace", str(tmp_path), "--json"],
    )
    assert replay_res.exit_code == 0, replay_res.output
    assert json.loads(replay_res.output)["output"] == res.output.model_dump(mode="json")


# ---------------------------------------------------------------------------
# FastAPI Daemon & WebSocket `/ws/fred` tests
# ---------------------------------------------------------------------------


def test_daemon_bearer_auth_tools_and_ws_fred(tmp_path: Path) -> None:
    """Localhost daemon protects `/api/tools*` and `/ws/fred` while keeping `/api/health` open."""
    captured: list[dict[str, Any]] = []

    def _factory(**kwargs: Any) -> FredAgent:
        return FredAgent(
            profile=load_llm_profile("openai"),
            http_client=_make_mock_openai_http_client(captured),
            api_key="sk-test-mock",
            **kwargs,
        )

    app = create_daemon_app(workspace_root=tmp_path, fred_agent_factory=_factory)
    token = app.state.session_token
    assert isinstance(token, str) and len(token) >= 16

    client = TestClient(app)

    # Unauthenticated health endpoint remains accessible
    health = client.get("/api/health")
    assert health.status_code == 200
    assert health.json()["status"] == "ok"
    assert health.json()["attribution"] == ATTRIBUTION

    # Protected routes reject missing/invalid tokens
    assert client.get("/api/tools").status_code == 401
    assert client.get("/api/tools", headers={"Authorization": "Bearer wrong"}).status_code == 401
    assert (
        client.post(
            "/api/tools/example_gc_window",
            json={"input": {"sequence": "ATGC"}},
        ).status_code
        == 401
    )

    # Authorized HTTP calls succeed
    auth_hdr = {"Authorization": f"Bearer {token}"}
    tools_resp = client.get("/api/tools", headers=auth_hdr)
    assert tools_resp.status_code == 200
    assert any(t["tool_id"] == "example_gc_window" for t in tools_resp.json()["tools"])

    run_resp = client.post(
        "/api/tools/example_gc_window",
        headers=auth_hdr,
        json={
            "input": {"sequence": "GGGGAAAA", "topology": "linear"},
            "settings": {"window_size": 4, "step": 4},
        },
    )
    assert run_resp.status_code == 200
    assert [w["gc_fraction"] for w in run_resp.json()["output"]["windows"]] == [1.0, 0.0]

    # Unauthenticated WebSocket rejected
    with pytest.raises(WebSocketDisconnect):
        with client.websocket_connect("/ws/fred"):
            pass

    # Authenticated WebSocket streams Fred events
    ws_events: list[dict[str, Any]] = []
    with client.websocket_connect(f"/ws/fred?token={token}") as ws:
        ws.send_json({"type": "ping"})
        assert ws.receive_json() == {"type": "pong"}

        ws.send_json({"type": "prompt", "prompt": "Analyze GGGGCCCC"})
        while True:
            msg = ws.receive_json()
            ws_events.append(msg)
            if msg["type"] in {"assistant_done", "error"}:
                break

    event_types = [ev["type"] for ev in ws_events]
    assert "thinking_delta" in event_types
    assert "tool_call_started" in event_types
    assert "tool_call_finished" in event_types
    assert event_types[-1] == "assistant_done"
    assert ws_events[-1]["content"] == "Overall GC fraction is 1.0."


# Ensure AsyncIterator import stays referenced for static type completeness if needed
_ASYNC_ITER_TYPE = AsyncIterator
