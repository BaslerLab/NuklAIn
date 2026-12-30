"""Comprehensive unit tests for UI TOML configs, ChangeJournal, and bwrap WorkspaceSandbox.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path
from unittest.mock import patch

import pytest
from nuklain.identity import ATTRIBUTION, find_repo_root
from nuklain.journal import ChangeJournal, JournalEntry, JournalMutation
from nuklain.sandbox import (
    SandboxPolicy,
    SandboxRunResult,
    WorkspaceSandbox,
    load_sandbox_policy,
)
from nuklain.ui_config import (
    CircularMapSettings,
    FredUiSettings,
    KeybindingsConfig,
    LayoutSettings,
    PaletteSettings,
    PrimerRenderingSettings,
    SequenceViewSettings,
    UiConfigBundle,
    get_ui_config_version,
    load_ui_config,
    resolve_ui_config_dir,
    update_ui_config,
)
from pydantic import ValidationError


def _copy_repo_ui_configs(dest: Path) -> Path:
    repo_root = find_repo_root()
    assert repo_root is not None
    dest.mkdir(parents=True, exist_ok=True)
    for name in ("ui_settings.toml", "ui_palettes.toml", "ui_keybindings.toml"):
        shutil.copy2(repo_root / "configs" / name, dest / name)
    return dest


# ---------------------------------------------------------------------------
# A. Plain-Text UI Config Tests
# ---------------------------------------------------------------------------


def test_load_repo_ui_config_defaults_and_version() -> None:
    repo_root = find_repo_root()
    assert repo_root is not None
    config_dir = repo_root / "configs"

    bundle = load_ui_config(config_dir)
    assert isinstance(bundle, UiConfigBundle)
    assert bundle.layout == LayoutSettings()
    assert bundle.fred == FredUiSettings()
    assert bundle.sequence_view == SequenceViewSettings()
    assert bundle.primers == PrimerRenderingSettings()
    assert bundle.circular_map == CircularMapSettings()
    assert bundle.palettes == PaletteSettings()
    assert bundle.keybindings == KeybindingsConfig()
    assert bundle.version.startswith("sha256:")
    assert bundle.version == get_ui_config_version(config_dir)


def test_resolve_ui_config_dir_honors_env_and_explicit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    env_dir = tmp_path / "env_configs"
    env_dir.mkdir()
    monkeypatch.setenv("NUKLAIN_CONFIG_DIR", str(env_dir))
    assert resolve_ui_config_dir() == env_dir.resolve()

    explicit = tmp_path / "explicit_configs"
    explicit.mkdir()
    assert resolve_ui_config_dir(explicit) == explicit.resolve()


def test_update_ui_config_splits_files_and_supports_journal_undo(tmp_path: Path) -> None:
    cfg_dir = _copy_repo_ui_configs(tmp_path / "configs")
    ws = tmp_path / "ws"
    ws.mkdir()
    journal = ChangeJournal(ws)

    before_bundle = load_ui_config(cfg_dir)
    before_settings_bytes = (cfg_dir / "ui_settings.toml").read_bytes()
    before_palettes_bytes = (cfg_dir / "ui_palettes.toml").read_bytes()
    before_kb_bytes = (cfg_dir / "ui_keybindings.toml").read_bytes()

    updated = update_ui_config(
        {
            "layout": {"explorer_width_px": 300, "fred_dock_position": "wide"},
            "fred": {"max_tool_steps": 24},
            "sequence_view": {"bases_per_row": 80, "translation_mode": "6frame"},
            "primers": {"fwd_color": "#0044cc", "arrow_width_px": 8.0},
            "circular_map": {"show_gc_ring": True},
            "palettes": {"surface_bg": "#0f172a", "feature_colors": {"CDS": "#facc15"}},
            "keybindings": {"bindings": {"command_palette": "Ctrl+Shift+K"}},
        },
        config_dir=cfg_dir,
        journal=journal,
        actor="fred",
        summary="Customize dark map layout",
    )

    assert updated.layout.explorer_width_px == 300
    assert updated.layout.fred_dock_position == "wide"
    assert updated.fred.max_tool_steps == 24
    assert updated.sequence_view.bases_per_row == 80
    assert updated.sequence_view.translation_mode == "6frame"
    assert updated.primers.fwd_color == "#0044cc"
    assert updated.primers.arrow_width_px == 8.0
    assert updated.circular_map.show_gc_ring is True
    assert updated.palettes.surface_bg == "#0f172a"
    # Partial nested dict merge preserves existing feature types & keybindings
    assert updated.palettes.feature_colors["CDS"] == "#facc15"
    assert updated.palettes.feature_colors["promoter"] == "#16a34a"
    assert updated.keybindings.bindings["command_palette"] == "Ctrl+Shift+K"
    assert updated.keybindings.bindings["save_file"] == "Ctrl+S"
    assert updated.version != before_bundle.version

    # Attribution preserved in rewritten TOML files
    for fname in ("ui_settings.toml", "ui_palettes.toml", "ui_keybindings.toml"):
        assert ATTRIBUTION in (cfg_dir / fname).read_text(encoding="utf-8")

    # Journal recorded a single config_edit transaction with 3 file mutations
    entries = journal.list_entries()
    assert len(entries) == 1
    tx = entries[0]
    assert tx.actor == "fred"
    assert len(tx.mutations) == 3
    assert all(m.kind == "config_edit" for m in tx.mutations)

    # Revert restores exact bytes and config version
    reverted = journal.revert(tx.tx_id)
    assert reverted.status == "reverted"
    assert (cfg_dir / "ui_settings.toml").read_bytes() == before_settings_bytes
    assert (cfg_dir / "ui_palettes.toml").read_bytes() == before_palettes_bytes
    assert (cfg_dir / "ui_keybindings.toml").read_bytes() == before_kb_bytes
    restored = load_ui_config(cfg_dir)
    assert restored.version == before_bundle.version
    assert restored.layout.explorer_width_px == 240
    assert restored.palettes.surface_bg == "#f8fafc"


def test_update_ui_config_validation_rejects_invalid_patches_atomically(tmp_path: Path) -> None:
    cfg_dir = _copy_repo_ui_configs(tmp_path / "configs")
    journal = ChangeJournal(tmp_path / "ws")
    before_version = get_ui_config_version(cfg_dir)

    invalid_patches: list[dict[str, object]] = [
        {"unknown_section": {"foo": 1}},
        {"layout": {"unknown_key": 123}},
        {"layout": {"fred_dock_position": "floating"}},
        {"layout": {"split_ratio": 1.5}},
        {"layout": {"explorer_width_px": True}},
        {"fred": {"confirm_policy": "unsafe_bypass"}},
        {"palettes": {"surface_bg": "not-a-hex-color"}},
        {"palettes": {"feature_colors": {"CDS": "blue"}}},
        {"keybindings": {"bindings": {"open_file": ""}}},
    ]

    for bad_patch in invalid_patches:
        with pytest.raises(ValidationError):
            update_ui_config(bad_patch, config_dir=cfg_dir, journal=journal)

    # Nothing was written to disk or committed to journal
    assert get_ui_config_version(cfg_dir) == before_version
    assert journal.list_entries() == []


def test_update_ui_config_creates_and_reverts_missing_config_file(tmp_path: Path) -> None:
    cfg_dir = tmp_path / "fresh_configs"
    journal = ChangeJournal(tmp_path / "ws")

    updated = update_ui_config(
        {"layout": {"explorer_width_px": 280}},
        config_dir=cfg_dir,
        journal=journal,
    )
    assert (cfg_dir / "ui_settings.toml").is_file()
    assert not (cfg_dir / "ui_palettes.toml").exists()
    assert updated.layout.explorer_width_px == 280

    tx_id = journal.list_entries()[0].tx_id
    journal.revert(tx_id)
    assert not (cfg_dir / "ui_settings.toml").exists()


def test_load_ui_config_rejects_extra_keys_in_toml_files(tmp_path: Path) -> None:
    cfg_dir = _copy_repo_ui_configs(tmp_path / "configs")
    (cfg_dir / "ui_settings.toml").write_text("[layout]\nbogus = 1\n", encoding="utf-8")
    with pytest.raises(ValidationError):
        load_ui_config(cfg_dir)


# ---------------------------------------------------------------------------
# B. ChangeJournal Tests
# ---------------------------------------------------------------------------


def test_change_journal_multi_mutation_rollback_and_reload(tmp_path: Path) -> None:
    ws = tmp_path / "ws"
    ws.mkdir()
    existing_mod = ws / "existing.txt"
    existing_mod.write_text("v1 content", encoding="utf-8")
    existing_del = ws / "to_delete.txt"
    existing_del.write_text("keep me safe", encoding="utf-8")
    created_file = ws / "nested" / "created.txt"

    construct_store: dict[str, dict[str, object] | None] = {
        "plasmid_1": {"id": "plasmid_1", "seq": "ATGC", "length": 4}
    }

    journal = ChangeJournal(ws)
    with journal.transaction("fred", "Multi-op cloning edit", metadata={"step": 1}) as tx_id:
        # 1. Create new file
        created_file.parent.mkdir(parents=True, exist_ok=True)
        created_bytes = b"brand new amplicon"
        created_file.write_bytes(created_bytes)
        journal.record_file_change(tx_id, created_file, None, created_bytes, kind="file_write")

        # 2. Modify existing file
        before_mod = existing_mod.read_bytes()
        after_mod = b"v2 updated content"
        existing_mod.write_bytes(after_mod)
        journal.record_file_change(tx_id, existing_mod, before_mod, after_mod, kind="file_write")

        # 3. Delete existing file
        before_del = existing_del.read_bytes()
        existing_del.unlink()
        journal.record_file_change(tx_id, existing_del, before_del, None, kind="file_delete")

        # 4. Mutate construct state
        before_c = dict(construct_store["plasmid_1"] or {})
        after_c: dict[str, object] = {"id": "plasmid_1", "seq": "ATGCGATC", "length": 8}
        construct_store["plasmid_1"] = after_c
        journal.record_construct_change(
            tx_id,
            "plasmid_1",
            before_c,
            after_c,
            detail={"op": "ins"},
        )

    # Second transaction to test ordering (newest first)
    with journal.transaction("ui", "UI note") as tx_2:
        journal.record_mutation(
            tx_2,
            JournalMutation(kind="ui_action", detail={"pane": "gel"}),
        )

    # Reload ChangeJournal from disk in a fresh instance
    reloaded = ChangeJournal(ws)
    entries = reloaded.list_entries()
    assert len(entries) == 2
    assert entries[0].tx_id == tx_2
    assert entries[1].tx_id == tx_id
    fetched = reloaded.get_entry(tx_id)
    assert isinstance(fetched, JournalEntry)
    assert fetched.status == "committed"
    assert len(fetched.mutations) == 4

    def _restore_construct(cid: str, before_payload: dict[str, object] | None) -> None:
        construct_store[cid] = before_payload

    reverted = reloaded.revert(tx_id, construct_restorer=_restore_construct)
    assert reverted.status == "reverted"
    assert reverted.reverted_at is not None

    assert not created_file.exists()
    assert existing_mod.read_text(encoding="utf-8") == "v1 content"
    assert existing_del.read_text(encoding="utf-8") == "keep me safe"
    assert construct_store["plasmid_1"] == {"id": "plasmid_1", "seq": "ATGC", "length": 4}

    # include_reverted filtering
    assert [e.tx_id for e in reloaded.list_entries(include_reverted=False)] == [tx_2]

    # Double revert rejected
    with pytest.raises(ValueError, match="already been reverted"):
        reloaded.revert(tx_id)


def test_change_journal_aborts_pending_tx_on_exception(tmp_path: Path) -> None:
    ws = tmp_path / "ws"
    ws.mkdir()
    journal = ChangeJournal(ws)

    with pytest.raises(RuntimeError, match="boom"):
        with journal.transaction("fred", "Failing step") as tx_id:
            journal.record_file_change(tx_id, ws / "x.txt", None, b"partial")
            raise RuntimeError("boom")

    assert journal.list_entries() == []
    assert not (journal.snapshots_dir / tx_id).exists()


# ---------------------------------------------------------------------------
# C. WorkspaceSandbox & bwrap Tests
# ---------------------------------------------------------------------------


def test_load_sandbox_policy_and_build_bwrap_command(tmp_path: Path) -> None:
    repo_root = find_repo_root()
    assert repo_root is not None
    policy = load_sandbox_policy(repo_root / "configs" / "sandbox.toml")
    assert isinstance(policy, SandboxPolicy)
    assert "Examples" in policy.blocked_paths
    assert "configs/llm_profiles.toml" in policy.blocked_paths

    ws = tmp_path / "ws"
    ws.mkdir()
    sandbox = WorkspaceSandbox(ws, policy=policy, repo_root=repo_root)

    cmd = sandbox.build_bwrap_command(["python", "-V"])
    assert cmd[0] == policy.bwrap_path
    assert "--ro-bind" in cmd
    assert "--unshare-net" in cmd
    assert "--unshare-pid" in cmd
    assert "--unshare-ipc" in cmd
    assert "--die-with-parent" in cmd
    assert "--clearenv" in cmd
    assert "--bind" in cmd
    bind_idx = cmd.index("--bind")
    assert cmd[bind_idx + 1] == str(ws.resolve())
    assert cmd[bind_idx + 2] == str(ws.resolve())

    # Protected paths masked after writable bind
    if (repo_root / "Examples").is_dir():
        assert str((repo_root / "Examples").resolve()) in cmd
    if (repo_root / ".git").is_dir():
        assert str((repo_root / ".git").resolve()) in cmd
    if (repo_root / "configs" / "llm_profiles.toml").is_file():
        assert str((repo_root / "configs" / "llm_profiles.toml").resolve()) in cmd
    assert cmd[-3:] == ["--", "python", "-V"]

    # net_unshare override
    cmd_net = sandbox.build_bwrap_command(["echo", "hi"], net_unshare=False)
    assert "--unshare-net" not in cmd_net

    # Invalid writable_paths rejected
    with pytest.raises(PermissionError):
        sandbox.build_bwrap_command(["echo", "hi"], writable_paths=["/etc"])


def test_workspace_sandbox_blocks_escapes_symlinks_and_protected_paths(tmp_path: Path) -> None:
    ws = tmp_path / "ws"
    ws.mkdir()
    (ws / "sub").mkdir()
    outside = tmp_path / "outside.txt"
    outside.write_text("external", encoding="utf-8")

    fake_repo = tmp_path / "repo"
    (fake_repo / "Examples").mkdir(parents=True)
    (fake_repo / "Examples" / "private_case.gb").write_text("LOCUS PRIVATE", encoding="utf-8")
    (fake_repo / ".git").mkdir()
    (fake_repo / ".git" / "HEAD").write_text("ref: refs/heads/main\n", encoding="utf-8")
    (fake_repo / "configs").mkdir()
    (fake_repo / "configs" / "llm_profiles.toml").write_text("secret = 1", encoding="utf-8")
    (fake_repo / "configs" / "ui_settings.toml").write_text("[layout]\n", encoding="utf-8")

    # Symlink escape attempts inside ws
    (ws / "escape_outside").symlink_to(outside)
    (ws / "escape_examples").symlink_to(fake_repo / "Examples" / "private_case.gb")
    (ws / "escape_etc").symlink_to(Path("/etc/passwd"))
    (ws / "dangling_escape").symlink_to(tmp_path / "nonexistent_outside.txt")

    sandbox = WorkspaceSandbox(ws, repo_root=fake_repo)

    # Allowed workspace write + read
    written_path, _ = sandbox.write_text_scoped("sub/notes.txt", "hello plasmid")
    assert written_path == (ws / "sub" / "notes.txt").resolve()
    assert sandbox.read_text_scoped("sub/notes.txt") == "hello plasmid"

    # Non-secret repo file readable, but NOT writable
    assert sandbox.validate_read_path(fake_repo / "configs" / "ui_settings.toml").is_file()
    with pytest.raises(PermissionError):
        sandbox.validate_write_path(fake_repo / "configs" / "ui_settings.toml")

    blocked_reads: list[Path | str] = [
        "../outside.txt",
        "sub/../../outside.txt",
        "escape_outside",
        "escape_examples",
        "escape_etc",
        "dangling_escape",
        fake_repo / "Examples" / "private_case.gb",
        fake_repo / ".git" / "HEAD",
        fake_repo / "configs" / "llm_profiles.toml",
        "/etc/passwd",
        "/etc/shadow",
        ws / ".env",
        "",
        "bad\x00path.txt",
    ]
    for target in blocked_reads:
        with pytest.raises(PermissionError):
            sandbox.validate_read_path(target)

    blocked_writes: list[Path | str] = [
        "../outside.txt",
        "sub/../../outside.txt",
        "escape_outside",
        "dangling_escape",
        "Examples/sneaky.txt",
        ".git/config",
        "configs/llm_profiles.toml",
        "/etc/passwd",
        fake_repo / "Examples" / "new.gb",
        ws / ".env",
    ]
    for target in blocked_writes:
        with pytest.raises(PermissionError):
            sandbox.write_text_scoped(target, "malicious")


def test_workspace_sandbox_write_scoped_and_command_journal_capture_undo(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    ws = tmp_path / "ws"
    ws.mkdir()
    journal = ChangeJournal(ws)
    sandbox = WorkspaceSandbox(ws)

    # Probe bwrap must return clean (bool, str) without crashing even in nested containers
    bwrap_ok, bwrap_reason = sandbox.probe_bwrap()
    assert isinstance(bwrap_ok, bool)
    assert isinstance(bwrap_reason, str) and len(bwrap_reason) > 0

    # write_text_scoped with journal undo
    target, write_tx = sandbox.write_text_scoped("modify_me.txt", "before", journal=journal)
    assert write_tx is not None
    assert target.read_text(encoding="utf-8") == "before"

    sandbox.write_text_scoped("delete_me.txt", "gone soon")

    # Ambient host secrets must NOT leak into confined command environment
    monkeypatch.setenv("NUKLAIN_SECRET_PROBE", "should_not_leak")

    script = (
        "import os; from pathlib import Path; "
        "assert 'NUKLAIN_SECRET_PROBE' not in os.environ; "
        "Path('created.txt').write_text('new_data'); "
        "Path('modify_me.txt').write_text('after'); "
        "Path('delete_me.txt').unlink(); "
        "print('sandbox_ok')"
    )
    result = sandbox.run_command(
        [sys.executable, "-c", script],
        journal=journal,
        actor="fred",
        force_fallback=True,
    )
    assert isinstance(result, SandboxRunResult)
    assert result.mode == "confined_fallback"
    assert result.returncode == 0
    assert "sandbox_ok" in result.stdout
    assert result.tx_id is not None
    assert sorted(result.changed_files) == ["created.txt", "delete_me.txt", "modify_me.txt"]

    # Revert subprocess filesystem side effects cleanly
    journal.revert(result.tx_id)
    assert not (ws / "created.txt").exists()
    assert (ws / "modify_me.txt").read_text(encoding="utf-8") == "before"
    assert (ws / "delete_me.txt").read_text(encoding="utf-8") == "gone soon"

    # Revert initial scoped write
    journal.revert(write_tx)
    assert not (ws / "modify_me.txt").exists()


def test_workspace_sandbox_bwrap_mode_and_fallback_disabled_and_timeout(tmp_path: Path) -> None:
    ws = tmp_path / "ws"
    ws.mkdir()

    # 1. When probe_bwrap reports available, run_command uses build_bwrap_command
    sandbox = WorkspaceSandbox(ws)
    expected_bwrap = sandbox.build_bwrap_command([sys.executable, "-c", "print(1)"], cwd=ws)
    with (
        patch.object(sandbox, "probe_bwrap", return_value=(True, "ok")),
        patch("nuklain.sandbox.bwrap.subprocess.run") as mock_run,
    ):
        mock_run.return_value.returncode = 0
        mock_run.return_value.stdout = b"1\n"
        mock_run.return_value.stderr = b""
        res = sandbox.run_command([sys.executable, "-c", "print(1)"])

    assert res.mode == "bwrap"
    assert res.bwrap_available is True
    assert res.executed_argv == expected_bwrap
    assert res.stdout == "1\n"

    # 2. When allow_confined_fallback=False and bwrap unavailable, raises RuntimeError
    strict_policy = SandboxPolicy(allow_confined_fallback=False)
    strict_sandbox = WorkspaceSandbox(ws, policy=strict_policy)
    with patch.object(strict_sandbox, "probe_bwrap", return_value=(False, "no userns")):
        with pytest.raises(RuntimeError, match="allow_confined_fallback=false"):
            strict_sandbox.run_command([sys.executable, "-c", "print(1)"])

    # 3. Protected path argument in command rejected even before subprocess execution
    with pytest.raises(PermissionError):
        sandbox.run_command(["cat", "/etc/shadow"], force_fallback=True)
    with pytest.raises(PermissionError):
        sandbox.run_command(["cat", "../Examples/secret.gb"], force_fallback=True)

    # 4. Timeout reported cleanly
    timeout_res = sandbox.run_command(
        [sys.executable, "-c", "import time; time.sleep(2.0)"],
        timeout_s=0.1,
        force_fallback=True,
    )
    assert timeout_res.timed_out is True
    assert timeout_res.returncode == -1

    # Sanity check: os.environ unchanged
    assert "NUKLAIN_SECRET_PROBE" not in os.environ
