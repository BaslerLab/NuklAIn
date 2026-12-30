"""Comprehensive tests for ConstructResolver, ui_control/wizard_run/workspace_ops, and autonomous FredAgent.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import re
import sys
import types
from collections.abc import Callable
from pathlib import Path
from typing import Any

import httpx2
import openai
import pytest
from nuklain.agent.fred import (
    AssistantDoneEvent,
    FredAgent,
    FredEvent,
    JournalTxEvent,
    LLMProfile,
    ReasoningDeltaEvent,
    ThinkingDeltaEvent,
    ToolCallFinishedEvent,
    UICommandEvent,
    UISettingsUpdatedEvent,
    WorkspaceContext,
    hydrate_workspace_context,
)
from nuklain.daemon.construct_resolver import (
    resolve_construct_inputs,
    sanitize_sequence_record_dict,
)
from nuklain.identity import ATTRIBUTION, find_repo_root
from nuklain.model.sequence import SequenceRecord
from nuklain.registry.loader import ToolRegistry, validate_tool_dir
from pydantic import TypeAdapter


def _sse_bytes(*chunks: dict[str, Any]) -> bytes:
    lines = [f"data: {json.dumps(chunk)}\n\n" for chunk in chunks]
    lines.append("data: [DONE]\n\n")
    return "".join(lines).encode("utf-8")


def _make_mock_sse_client(
    handler: Callable[[dict[str, Any], int], bytes],
    captured: list[dict[str, Any]],
) -> openai.AsyncClient | Any:
    def _transport_handler(request: httpx2.Request) -> httpx2.Response:
        body = json.loads(request.content.decode("utf-8"))
        step_idx = len(captured)
        captured.append(body)
        payload = handler(body, step_idx)
        return httpx2.Response(
            200,
            content=payload,
            headers={"content-type": "text/event-stream"},
        )

    return openai.DefaultAsyncHttpxClient(transport=httpx2.MockTransport(_transport_handler))


_HTML_TAG_RE = re.compile(r"<[^>]+>")
_SPACE_RE = re.compile(r"\s+")


# ---------------------------------------------------------------------------
# Tool Discovery, 5-File Contract & Attribution
# ---------------------------------------------------------------------------


def test_new_tools_pass_discovery_contracts_and_attribution() -> None:
    """`ui_control`, `wizard_run`, and `workspace_ops` pass registry discovery and 5-file validation."""
    repo_root = find_repo_root(Path(__file__))
    assert repo_root is not None

    registry = ToolRegistry.discover()
    assert not registry.discovery_errors
    contracts = registry.check_contracts()
    for tid, cli_name in (
        ("ui_control", "ui-control"),
        ("wizard_run", "wizard-run"),
        ("workspace_ops", "workspace-ops"),
    ):
        assert registry.has(tid)
        spec = registry.get(tid)
        assert spec.manifest.cli_name == cli_name
        assert spec.manifest.ui_view == "json"
        assert tid not in contracts

        tdir = repo_root / "packages" / "core" / "src" / "nuklain" / "tools" / tid
        assert validate_tool_dir(tdir) == []
        for path in tdir.rglob("*"):
            if path.is_file() and path.suffix.lower() in {".py", ".md", ".html"}:
                content = path.read_text(encoding="utf-8")
                if path.suffix.lower() == ".html":
                    plain = (
                        _SPACE_RE.sub(" ", _HTML_TAG_RE.sub("", content))
                        .replace("( ", "(")
                        .replace(" )", ")")
                    )
                    assert ATTRIBUTION in content or ATTRIBUTION in plain
                else:
                    assert ATTRIBUTION in content

    prompt_md = repo_root / "configs" / "prompts" / "fred_system.md"
    prompt_text = prompt_md.read_text(encoding="utf-8")
    assert ATTRIBUTION in prompt_text
    for expected in ("ui_control", "wizard_run", "workspace_ops", "open_records", '"active"'):
        assert expected in prompt_text


# ---------------------------------------------------------------------------
# ConstructResolver Contract Tests
# ---------------------------------------------------------------------------


def test_construct_resolver_fixes_input_path_active_ui_keys_and_multifrag() -> None:
    """Resolve `input_path='nkl_syn_workbench'`, `'active'`, UI keys, and multi-fragment specs."""
    eco_seq = "AAAAGAATTCTTTT"
    workbench_rec = SequenceRecord.from_sequence(
        eco_seq,
        id="nkl_syn_workbench",
        name="nkl_syn_workbench",
        topology="circular",
    )
    part_b = SequenceRecord.from_sequence(
        "AAAAGGGTCTCTATGTTT",
        id="part_b",
        name="GFP Part B",
        topology="circular",
    )
    # Attach UI-only fields + wrapper envelope to verify sanitization.
    workbench_ui_wrapped = {
        "record": {
            **workbench_rec.model_dump(mode="json", by_alias=True),
            "dirty": True,
            "filePath": "/tmp/fake_ui_path.nkl",
        },
        "residues_3d": [{"chain": "A", "resi": 1}],
    }
    open_records: dict[str, dict[str, Any]] = {
        "nkl_syn_workbench": sanitize_sequence_record_dict(workbench_ui_wrapped),
        "part_b": part_b.model_dump(mode="json", by_alias=True),
    }

    registry = ToolRegistry.discover()

    # 1. Empirical bug fix: Fred passes `input_path: "nkl_syn_workbench"` without file on disk.
    resolved_digest, notes = resolve_construct_inputs(
        "digest",
        {"input_path": "nkl_syn_workbench", "enzymes": ["EcoRI"]},
        open_records,
        active_construct_id="nkl_syn_workbench",
    )
    assert "input_path" not in resolved_digest
    assert resolved_digest["record"]["id"] == "nkl_syn_workbench"
    assert notes
    registry.get("digest").input_model.model_validate(resolved_digest)

    # 2. Omitted source auto-injects active open construct even on `extra="forbid"` schemas.
    resolved_prot, _ = resolve_construct_inputs(
        "protein_props",
        {"start": 0, "end": 12},
        open_records,
        active_construct_id="nkl_syn_workbench",
    )
    assert resolved_prot["record"]["id"] == "nkl_syn_workbench"
    registry.get("protein_props").input_model.model_validate(resolved_prot)

    # 3. `construct_id: "active"` resolves and strips helper keys for strict `extra="forbid"`.
    resolved_active, _ = resolve_construct_inputs(
        "digest",
        {"construct_id": "active", "enzymes": ["EcoRI"]},
        open_records,
        active_construct_id="nkl_syn_workbench",
    )
    assert "construct_id" not in resolved_active
    assert resolved_active["record"]["id"] == "nkl_syn_workbench"

    # 4. Multi-fragment `gibson` & `golden_gate` (strict `extra="forbid"` on input and fragments).
    resolved_gibson, _ = resolve_construct_inputs(
        "gibson",
        {
            "fragments": [{"construct_id": "active"}, "GFP Part B"],
            "product_id": "gibson_out",
        },
        open_records,
        active_construct_id="nkl_syn_workbench",
    )
    assert [f["record"]["id"] for f in resolved_gibson["fragments"]] == [
        "nkl_syn_workbench",
        "part_b",
    ]
    registry.get("gibson").input_model.model_validate(resolved_gibson)

    resolved_gg, _ = resolve_construct_inputs(
        "golden_gate",
        {"construct_ids": ["active", "part_b"], "product_id": "gg_out"},
        open_records,
        active_construct_id="nkl_syn_workbench",
    )
    assert "construct_ids" not in resolved_gg
    assert [r["id"] for r in resolved_gg["records"]] == ["nkl_syn_workbench", "part_b"]
    registry.get("golden_gate").input_model.model_validate(resolved_gg)

    # 5. `ui_control` preserves `construct_id` instead of converting to `record`.
    resolved_ui, _ = resolve_construct_inputs(
        "ui_control",
        {"action": "select_construct", "construct_id": "active"},
        open_records,
        active_construct_id="nkl_syn_workbench",
    )
    assert resolved_ui == {"action": "select_construct", "construct_id": "nkl_syn_workbench"}


# ---------------------------------------------------------------------------
# Fred SSE Streaming: <think> Separation, max_steps Synthesis, UI & Journal
# ---------------------------------------------------------------------------


async def test_fred_separates_split_think_tags_and_reasoning_content(tmp_path: Path) -> None:
    """Split `<think>...</think>` tags and `reasoning_content` never leak into visible content."""
    captured: list[dict[str, Any]] = []

    def handler(body: dict[str, Any], step_idx: int) -> bytes:
        return _sse_bytes(
            {
                "id": "chatcmpl-think-1",
                "object": "chat.completion.chunk",
                "created": 1,
                "model": "qwen3.6",
                "choices": [
                    {
                        "index": 0,
                        "delta": {"reasoning_content": "Internal pre-step."},
                        "finish_reason": None,
                    }
                ],
            },
            {
                "id": "chatcmpl-think-1",
                "object": "chat.completion.chunk",
                "created": 1,
                "model": "qwen3.6",
                "choices": [
                    {"index": 0, "delta": {"content": "<th"}, "finish_reason": None}
                ],
            },
            {
                "id": "chatcmpl-think-1",
                "object": "chat.completion.chunk",
                "created": 1,
                "model": "qwen3.6",
                "choices": [
                    {
                        "index": 0,
                        "delta": {"content": "ink>Hidden chain-of-thought"},
                        "finish_reason": None,
                    }
                ],
            },
            {
                "id": "chatcmpl-think-1",
                "object": "chat.completion.chunk",
                "created": 1,
                "model": "qwen3.6",
                "choices": [
                    {"index": 0, "delta": {"content": "</thi"}, "finish_reason": None}
                ],
            },
            {
                "id": "chatcmpl-think-1",
                "object": "chat.completion.chunk",
                "created": 1,
                "model": "qwen3.6",
                "choices": [
                    {
                        "index": 0,
                        "delta": {"content": "nk>\n\nVisible summary"},
                        "finish_reason": None,
                    }
                ],
            },
            {
                "id": "chatcmpl-think-1",
                "object": "chat.completion.chunk",
                "created": 1,
                "model": "qwen3.6",
                "choices": [
                    {"index": 0, "delta": {"content": " is ready."}, "finish_reason": "stop"}
                ],
            },
        )

    agent = FredAgent(
        profile=LLMProfile(name="mock", model="qwen3.6"),
        workspace_root=tmp_path,
        http_client=_make_mock_sse_client(handler, captured),
        api_key="sk-test",
    )

    done, events = await agent.run("Say hello cleanly")

    reasoning_text = "".join(
        ev.text for ev in events if isinstance(ev, ReasoningDeltaEvent)
    )
    visible_stream = "".join(
        ev.delta
        for ev in events
        if isinstance(ev, ThinkingDeltaEvent) and not isinstance(ev, ReasoningDeltaEvent)
    )

    assert "Internal pre-step." in reasoning_text
    assert "Hidden chain-of-thought" in reasoning_text
    assert "<think>" not in visible_stream
    assert "</think>" not in visible_stream
    assert "Hidden chain-of-thought" not in visible_stream
    assert visible_stream == "Visible summary is ready."
    assert done.content == "Visible summary is ready."


async def test_fred_max_steps_triggers_tool_free_synthesis_and_nonempty_answer(
    tmp_path: Path,
) -> None:
    """When `max_steps` is exhausted on tool calls, Fred issues a tool-free final synthesis pass."""
    captured: list[dict[str, Any]] = []

    def handler(body: dict[str, Any], step_idx: int) -> bytes:
        if "tools" in body:
            args = json.dumps({"input": {"sequence": "GGGGCCCC", "topology": "linear"}})
            return _sse_bytes(
                {
                    "id": f"chatcmpl-loop-{step_idx}",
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
                                        "id": f"call_{step_idx}",
                                        "type": "function",
                                        "function": {
                                            "name": "example_gc_window",
                                            "arguments": args,
                                        },
                                    }
                                ]
                            },
                            "finish_reason": "tool_calls",
                        }
                    ],
                }
            )
        # Final tool-free synthesis turn:
        return _sse_bytes(
            {
                "id": "chatcmpl-synth",
                "object": "chat.completion.chunk",
                "created": 2,
                "model": "mock-model",
                "choices": [
                    {
                        "index": 0,
                        "delta": {
                            "content": "Synthesized final summary: GC fraction measured cleanly at 1.0."
                        },
                        "finish_reason": "stop",
                    }
                ],
            }
        )

    agent = FredAgent(
        profile=LLMProfile(name="mock", model="mock-model", max_steps=2),
        workspace_root=tmp_path,
        http_client=_make_mock_sse_client(handler, captured),
        api_key="sk-test",
    )

    done, _events = await agent.run("Loop until budget exhaustion", max_steps=2)

    assert len(captured) == 3
    assert "tools" in captured[0]
    assert "tools" in captured[1]
    assert "tools" not in captured[2]
    assert done.tool_calls_count == 2
    assert done.content == "Synthesized final summary: GC fraction measured cleanly at 1.0."


async def test_fred_open_construct_ui_events_and_journal_tx(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Fred resolves `nkl_syn_workbench`, emits UI events, and commits a `ChangeJournal` tx."""
    fake_ui_mod = types.ModuleType("nuklain.ui_config")
    fake_ui_mod.load_ui_config = lambda workspace_root: {"theme": "light"}  # type: ignore[attr-defined]
    fake_ui_mod.update_ui_config = (  # type: ignore[attr-defined]
        lambda patch, workspace_root: {"theme": patch.get("theme", "dark"), "layout": patch.get("layout", {})}
    )
    monkeypatch.setitem(sys.modules, "nuklain.ui_config", fake_ui_mod)

    journal_calls: list[dict[str, Any]] = []

    class FakeTurnJournal:
        def record_turn(self, **kwargs: Any) -> str:
            journal_calls.append(dict(kwargs))
            return "tx_turn_abc123"

    construct = SequenceRecord.from_sequence(
        "AAAAGAATTCGCCCATGGTTTT",
        id="nkl_syn_workbench",
        name="nkl_syn_workbench",
        topology="circular",
    )
    ws_ctx = hydrate_workspace_context(
        workspace_root=tmp_path,
        open_records=[construct],
        active_construct_id="nkl_syn_workbench",
        journal=FakeTurnJournal(),
    )

    captured: list[dict[str, Any]] = []

    def handler(body: dict[str, Any], step_idx: int) -> bytes:
        if step_idx == 0:
            return _sse_bytes(
                {
                    "id": "chatcmpl-multi-0",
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
                                        "id": "call_digest",
                                        "type": "function",
                                        "function": {
                                            "name": "digest",
                                            "arguments": json.dumps(
                                                {
                                                    "input": {
                                                        "input_path": "nkl_syn_workbench",
                                                        "enzymes": ["EcoRI"],
                                                    }
                                                }
                                            ),
                                        },
                                    },
                                    {
                                        "index": 1,
                                        "id": "call_ui_pane",
                                        "type": "function",
                                        "function": {
                                            "name": "ui_control",
                                            "arguments": json.dumps(
                                                {
                                                    "input": {
                                                        "action": "open_pane",
                                                        "pane": "gel",
                                                    }
                                                }
                                            ),
                                        },
                                    },
                                    {
                                        "index": 2,
                                        "id": "call_ui_settings",
                                        "type": "function",
                                        "function": {
                                            "name": "ui_control",
                                            "arguments": json.dumps(
                                                {
                                                    "input": {
                                                        "action": "update_settings",
                                                        "fred_dock_width_px": 540,
                                                        "settings_patch": {"theme": "dark"},
                                                    }
                                                }
                                            ),
                                        },
                                    },
                                ]
                            },
                            "finish_reason": "tool_calls",
                        }
                    ],
                }
            )
        return _sse_bytes(
            {
                "id": "chatcmpl-multi-1",
                "object": "chat.completion.chunk",
                "created": 2,
                "model": "mock-model",
                "choices": [
                    {
                        "index": 0,
                        "delta": {
                            "content": "Digested active construct `nkl_syn_workbench`, opened gel pane, and updated UI theme."
                        },
                        "finish_reason": "stop",
                    }
                ],
            }
        )

    agent = FredAgent(
        profile=LLMProfile(name="mock", model="mock-model"),
        workspace_root=tmp_path,
        http_client=_make_mock_sse_client(handler, captured),
        api_key="sk-test",
    )

    done, events = await agent.run(
        "Digest the open workbench plasmid, open gel, and set dark theme",
        context=ws_ctx,
    )

    digest_fin = [
        ev
        for ev in events
        if isinstance(ev, ToolCallFinishedEvent) and ev.tool_id == "digest"
    ]
    assert len(digest_fin) == 1
    assert digest_fin[0].status == "ok"

    ui_cmds = [ev for ev in events if isinstance(ev, UICommandEvent)]
    assert any(ev.command.get("action") == "open_pane" and ev.command.get("pane") == "gel" for ev in ui_cmds)

    settings_evs = [ev for ev in events if isinstance(ev, UISettingsUpdatedEvent)]
    assert len(settings_evs) == 1
    assert settings_evs[0].settings["theme"] == "dark"

    journal_evs = [ev for ev in events if isinstance(ev, JournalTxEvent)]
    assert len(journal_evs) == 1
    assert journal_evs[0].tx_id == "tx_turn_abc123"
    assert events[-1] == done
    assert isinstance(done, AssistantDoneEvent)
    assert done.tx_id == "tx_turn_abc123"
    assert len(journal_calls) == 1


def test_fred_event_discriminated_union_and_workspace_schema() -> None:
    """Validate `FredEvent` discriminated union and `WorkspaceContext` JSON schema export."""
    adapter: TypeAdapter[FredEvent] = TypeAdapter(FredEvent)
    samples: list[dict[str, Any]] = [
        {"type": "reasoning_delta", "text": "plan", "step": 1},
        {"type": "thinking_delta", "delta": "hello", "step": 1},
        {"type": "ui_command", "command": {"action": "open_pane", "pane": "gel"}, "step": 1},
        {"type": "ui_settings_updated", "settings": {"theme": "dark"}, "step": 1},
        {"type": "journal_tx", "tx_id": "tx_1", "summary": "saved", "actor": "fred"},
        {
            "type": "assistant_done",
            "content": "done",
            "steps": 1,
            "tool_calls_count": 0,
            "tx_id": "tx_1",
        },
    ]
    parsed = [adapter.validate_python(item) for item in samples]
    assert [ev.type for ev in parsed] == [item["type"] for item in samples]

    schema = WorkspaceContext.model_json_schema()
    assert "ui_state" in schema["properties"]
    assert "confirm_policy" in schema["properties"]


def test_real_ui_control_updates_workspace_toml_with_journal(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Non-mocked `ui_control` mutates workspace TOML via `ui_config` and logs to `ChangeJournal`."""
    from nuklain.journal import ChangeJournal
    from nuklain.registry.spec import ActionContext
    from nuklain.tools.ui_control.schema import UIControlInput, UIControlSettings
    from nuklain.tools.ui_control.tool import execute as ui_execute

    monkeypatch.delenv("NUKLAIN_CONFIG_DIR", raising=False)
    repo_root = find_repo_root(Path(__file__))
    assert repo_root is not None

    cfg_dir = tmp_path / "configs"
    cfg_dir.mkdir()
    for fname in ("ui_settings.toml", "ui_palettes.toml", "ui_keybindings.toml"):
        (cfg_dir / fname).write_text((repo_root / "configs" / fname).read_text(encoding="utf-8"), encoding="utf-8")

    before = (cfg_dir / "ui_settings.toml").read_text(encoding="utf-8")
    out = ui_execute(
        UIControlInput(
            action="update_settings",
            fred_dock_width_px=520,
            settings_patch={"sequence_view": {"bases_per_row": 80}},
        ),
        UIControlSettings(persist_settings=True),
        ActionContext(workspace_root=tmp_path, surface="fred"),
    )
    assert out.status == "ok"
    assert out.ui_settings is not None
    assert out.ui_settings["layout"]["fred_dock_width_px"] == 520
    assert out.ui_settings["sequence_view"]["bases_per_row"] == 80

    entries = ChangeJournal(tmp_path).list_entries()
    assert len(entries) == 1
    ChangeJournal(tmp_path).revert(entries[0].tx_id)
    assert (cfg_dir / "ui_settings.toml").read_text(encoding="utf-8") == before
