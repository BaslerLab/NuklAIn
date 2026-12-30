"""Unit tests for the built-in `logs` tool (`tail`, `stats`, `show`, `replay`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path

import pytest
from pydantic import BaseModel, Field

from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import BiologicalFailureError, ExecutionRecorder
from nuklain.registry.spec import (
    ActionContext,
    ActionSpec,
    BaseToolSettings,
    ScientificSource,
    ToolManifest,
)
from nuklain.tools.logs.schema import LogsInput, LogsSettings
from nuklain.tools.logs.tool import SPEC as LOGS_SPEC
from nuklain.tools.logs.tool import execute as logs_execute


class _EchoInput(BaseModel):
    text: str
    fail: bool = False
    api_key: str | None = None


class _EchoSettings(BaseToolSettings):
    prefix: str = Field(default="ok")
    auth_token: str | None = None


class _EchoOutput(BaseModel):
    message: str


def _echo_exec(inp: _EchoInput, settings: _EchoSettings, ctx: ActionContext) -> _EchoOutput:
    _ = ctx
    if inp.fail:
        raise BiologicalFailureError("Simulated biological check failure")
    return _EchoOutput(message=f"{settings.prefix}:{inp.text}")


def _make_registry() -> ToolRegistry:
    registry = ToolRegistry()
    registry.register(LOGS_SPEC, source="builtin")
    echo_spec = ActionSpec(
        manifest=ToolManifest(
            id="echo_test",
            cli_name="echo-test",
            category="test",
            summary="Synthetic echo tool for log tests.",
            scientific_sources=[ScientificSource(title="Synthetic Test Spec", year=2026)],
        ),
        input_model=_EchoInput,
        settings_model=_EchoSettings,
        output_model=_EchoOutput,
        execute_fn=_echo_exec,
    )
    registry.register(echo_spec, source="builtin")
    return registry


def test_logs_tail_stats_show_and_replay_with_redaction(tmp_path: Path) -> None:
    """`logs` supports `tail`, `stats`, `show`, and `replay` while secrets remain redacted."""
    registry = _make_registry()
    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=registry)
    ctx = ActionContext(workspace_root=tmp_path, surface="python")

    res_ok = recorder.run_tool(
        "echo_test",
        {"text": "hello", "api_key": "sk-secret-123"},
        settings_overrides={"prefix": "bio", "auth_token": "tok-xyz"},
        ctx=ctx,
    )
    ok_run_id = recorder.last_run_id
    assert ok_run_id is not None
    assert res_ok.output.message == "bio:hello"

    with pytest.raises(BiologicalFailureError):
        recorder.run_tool("echo_test", {"text": "bad", "fail": True}, ctx=ctx)
    err_run_id = recorder.last_run_id
    assert err_run_id is not None

    log_file = tmp_path / ".nuklain" / "execution.jsonl"
    raw_log_text = log_file.read_text(encoding="utf-8")
    assert "sk-secret-123" not in raw_log_text
    assert "tok-xyz" not in raw_log_text
    assert "***REDACTED***" in raw_log_text

    tail_all = logs_execute(LogsInput(action="tail", limit=10), LogsSettings(), ctx)
    assert tail_all.total_count == 2

    tail_err = logs_execute(LogsInput(action="tail", errors_only=True, limit=10), LogsSettings(), ctx)
    assert tail_err.total_count == 1
    assert tail_err.records[0]["run_id"] == err_run_id
    assert tail_err.records[0]["status"] == "biological_failure"

    stats_out = logs_execute(LogsInput(action="stats"), LogsSettings(), ctx)
    assert stats_out.stats["echo_test"]["count"] == 2
    assert stats_out.stats["echo_test"]["error_count"] == 1

    show_out = logs_execute(LogsInput(action="show", run_id=ok_run_id), LogsSettings(), ctx)
    assert show_out.total_count == 1
    assert show_out.records[0]["input_summary"]["api_key"] == "***REDACTED***"
    assert show_out.records[0]["effective_settings"]["auth_token"] == "***REDACTED***"

    # Replay via ExecutionRecorder using full registry (redacted secret remains masked!)
    replayed = recorder.replay(ok_run_id, registry=registry, surface="cli", workspace_root=tmp_path)
    assert replayed.output.message == "bio:hello"
    assert replayed.effective_settings["auth_token"] == "***REDACTED***"

    # Replay via `logs` tool on discovered registry
    real_reg = ToolRegistry.discover()
    real_rec = ExecutionRecorder(workspace_root=tmp_path, registry=real_reg)
    gc_res = real_rec.run_tool(
        "example_gc_window",
        {"sequence": "GGGGCCCCAAAA", "topology": "linear"},
        settings_overrides={"window_size": 4, "step": 4},
        ctx=ctx,
    )
    gc_run_id = real_rec.last_run_id
    assert gc_run_id is not None

    replay_via_tool = logs_execute(
        LogsInput(action="replay", run_id=gc_run_id),
        LogsSettings(),
        ctx,
    )
    assert replay_via_tool.replayed_result is not None
    assert replay_via_tool.replayed_result["output"] == gc_res.output.model_dump(mode="json")
    assert replay_via_tool.replayed_result["settings_sha256"] == gc_res.settings_sha256
