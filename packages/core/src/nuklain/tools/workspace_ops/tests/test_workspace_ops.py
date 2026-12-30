"""Unit tests for the `workspace_ops` tool, protected paths, sandbox, and ChangeJournal.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import sys
import types
from pathlib import Path

import pytest

from nuklain.registry.spec import ActionContext
from nuklain.tools.workspace_ops.schema import WorkspaceOpsInput, WorkspaceOpsSettings
from nuklain.tools.workspace_ops.tool import execute


def test_workspace_ops_enforces_protected_paths_and_escapes(tmp_path: Path) -> None:
    (tmp_path / "configs").mkdir()
    (tmp_path / "configs" / "llm_profiles.toml").write_text("secret=1\n", encoding="utf-8")
    (tmp_path / ".git").mkdir()
    (tmp_path / ".git" / "HEAD").write_text("ref: refs/heads/main\n", encoding="utf-8")
    (tmp_path / "Examples").mkdir()
    (tmp_path / "Examples" / "restricted_probe.txt").write_text("nope\n", encoding="utf-8")

    ctx = ActionContext(workspace_root=tmp_path, surface="fred")
    settings = WorkspaceOpsSettings()

    for blocked in (
        "Examples/restricted_probe.txt",
        ".git/HEAD",
        "configs/llm_profiles.toml",
        "../outside.txt",
        "/etc/passwd",
    ):
        with pytest.raises(PermissionError):
            execute(WorkspaceOpsInput(action="read_file", path=blocked), settings, ctx)
        with pytest.raises(PermissionError):
            execute(
                WorkspaceOpsInput(action="write_file", path=blocked, content="hacked"),
                settings,
                ctx,
            )

    with pytest.raises(PermissionError):
        execute(
            WorkspaceOpsInput(action="run_command", argv=["cat", "configs/llm_profiles.toml"]),
            settings,
            ctx,
        )


def test_workspace_ops_delegates_to_sandbox_and_journal(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    writes: list[tuple[str, str]] = []
    undone_calls: list[str | None] = []

    class FakeSandbox:
        backend_name = "bwrap"

        def __init__(self, workspace_root: Path) -> None:
            self.workspace_root = workspace_root

        def list_files(self, rel_path: str = ".", limit: int = 20) -> list[str]:
            return ["notes/plan.md"][:limit]

        def read_file(self, rel_path: str) -> str:
            return "# Plan\n"

        def write_file(self, rel_path: str, content: str) -> None:
            writes.append((rel_path, content))

        def run_command(self, argv: list[str], timeout_sec: float = 30.0) -> dict[str, object]:
            return {"argv": argv, "returncode": 0, "stdout": "ok\n", "stderr": "", "backend": "bwrap"}

    class FakeJournal:
        def __init__(self, workspace_root: Path) -> None:
            self.workspace_root = workspace_root

        def record_file_write(self, **kwargs: object) -> str:
            return "tx_mock_001"

        def list_transactions(self, limit: int = 20) -> list[dict[str, object]]:
            return [{"tx_id": "tx_mock_001", "summary": "Write plan"}]

        def revert(self, tx_id: str | None = None) -> dict[str, object]:
            undone_calls.append(tx_id)
            return {"tx_id": tx_id or "tx_mock_001", "reverted": True}

    fake_sb = types.ModuleType("nuklain.sandbox")
    fake_sb.WorkspaceSandbox = FakeSandbox  # type: ignore[attr-defined]
    fake_jn = types.ModuleType("nuklain.journal")
    fake_jn.ChangeJournal = FakeJournal  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "nuklain.sandbox", fake_sb)
    monkeypatch.setitem(sys.modules, "nuklain.journal", fake_jn)

    ctx = ActionContext(workspace_root=tmp_path, surface="fred")
    settings = WorkspaceOpsSettings()

    listed = execute(WorkspaceOpsInput(action="list_files"), settings, ctx)
    assert listed.files == ["notes/plan.md"]
    assert listed.sandbox_backend == "bwrap"

    written = execute(
        WorkspaceOpsInput(action="write_file", path="notes/plan.md", content="# New\n"),
        settings,
        ctx,
    )
    assert writes == [("notes/plan.md", "# New\n")]
    assert written.tx_id == "tx_mock_001"

    ran = execute(
        WorkspaceOpsInput(action="run_command", argv=["python", "-V"]),
        settings,
        ctx,
    )
    assert ran.command_result is not None
    assert ran.command_result["returncode"] == 0
    assert ran.sandbox_backend == "bwrap"

    j_list = execute(WorkspaceOpsInput(action="journal_list"), settings, ctx)
    assert j_list.transactions == [{"tx_id": "tx_mock_001", "summary": "Write plan"}]

    j_undo = execute(
        WorkspaceOpsInput(action="journal_undo", tx_id="tx_mock_001"),
        settings,
        ctx,
    )
    assert j_undo.tx_id == "tx_mock_001"
    assert undone_calls == ["tx_mock_001"]


def test_workspace_ops_real_sandbox_and_journal_roundtrip(tmp_path: Path) -> None:
    """Non-mocked integration test exercising real `WorkspaceSandbox` and `ChangeJournal`."""
    (tmp_path / "configs").mkdir()
    (tmp_path / "configs" / "llm_profiles.toml").write_text("[default]\nmodel='x'\n", encoding="utf-8")
    (tmp_path / "Examples").mkdir()
    (tmp_path / "Examples" / "secret.gb").write_text("LOCUS secret\n", encoding="utf-8")

    ctx = ActionContext(workspace_root=tmp_path, surface="fred")
    settings = WorkspaceOpsSettings()

    # Protected paths are blocked by both tool guardrails and WorkspaceSandbox.
    for blocked in ("Examples/secret.gb", "configs/llm_profiles.toml"):
        with pytest.raises(PermissionError):
            execute(WorkspaceOpsInput(action="read_file", path=blocked), settings, ctx)
        with pytest.raises(PermissionError):
            execute(
                WorkspaceOpsInput(action="write_file", path=blocked, content="hack"),
                settings,
                ctx,
            )

    # Create a new file, then overwrite it, then revert latest tx with tx_id=None.
    w1 = execute(
        WorkspaceOpsInput(action="write_file", path="notes/bench.md", content="v1\n"),
        settings,
        ctx,
    )
    assert w1.status == "ok"
    assert w1.tx_id is not None

    w2 = execute(
        WorkspaceOpsInput(action="write_file", path="notes/bench.md", content="v2\n"),
        settings,
        ctx,
    )
    assert w2.status == "ok"
    assert w2.tx_id is not None
    assert w2.tx_id != w1.tx_id

    r1 = execute(WorkspaceOpsInput(action="read_file", path="notes/bench.md"), settings, ctx)
    assert r1.content == "v2\n"

    listed = execute(WorkspaceOpsInput(action="journal_list", limit=10), settings, ctx)
    assert len(listed.transactions) >= 2
    assert listed.transactions[0]["tx_id"] == w2.tx_id

    undone = execute(WorkspaceOpsInput(action="journal_undo"), settings, ctx)
    assert undone.status == "ok"
    assert undone.tx_id == w2.tx_id

    r2 = execute(WorkspaceOpsInput(action="read_file", path="notes/bench.md"), settings, ctx)
    assert r2.content == "v1\n"

    cmd = execute(
        WorkspaceOpsInput(
            action="run_command",
            argv=["python3", "-c", "from pathlib import Path; Path('notes/cmd_out.txt').write_text('hi')"],
        ),
        settings,
        ctx,
    )
    assert cmd.status == "ok"
    assert cmd.command_result is not None
    assert cmd.command_result["returncode"] == 0
    assert (tmp_path / "notes" / "cmd_out.txt").read_text(encoding="utf-8") == "hi"
    assert cmd.tx_id is not None

    # Revert the command's file side effect too!
    execute(WorkspaceOpsInput(action="journal_undo", tx_id=cmd.tx_id), settings, ctx)
    assert not (tmp_path / "notes" / "cmd_out.txt").exists()
