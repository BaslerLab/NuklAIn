"""Unit tests for Wave 5 Subagent 5A: Agents_Scripts hygiene, blob offloading, CrashLogger, and UI configs.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import importlib.util
import json
import shutil
import sys
from pathlib import Path
from types import ModuleType

import pytest
from nuklain.diagnostics import CrashEvent, CrashLogger, record_crash
from nuklain.identity import ATTRIBUTION, find_repo_root
from nuklain.journal import ChangeJournal
from nuklain.model import SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import (
    DEFAULT_BLOB_THRESHOLD_BYTES,
    ExecutionRecorder,
    _offload_large_blobs,
    _rehydrate_blobs,
)
from nuklain.registry.spec import (
    ActionContext,
    ActionSpec,
    BaseToolSettings,
    ScientificSource,
    ToolManifest,
)
from nuklain.ui_config import (
    CircularMapSettings,
    FredGuardSettings,
    FredUiSettings,
    KeybindingsConfig,
    LayoutSettings,
    LinearMapSettings,
    NotificationSettings,
    PaletteSettings,
    PrimerRenderingSettings,
    SequenceViewSettings,
    UiConfigBundle,
    load_ui_config,
    update_ui_config,
)
from pydantic import BaseModel, ValidationError


def _load_script_module(script_rel_path: str, mod_name: str) -> ModuleType:
    repo_root = find_repo_root()
    assert repo_root is not None
    script_path = repo_root / script_rel_path
    spec = importlib.util.spec_from_file_location(mod_name, script_path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[mod_name] = module
    spec.loader.exec_module(module)
    return module


def _make_5mb_synthetic_genome() -> SequenceRecord:
    """Build a deterministic 5,000,000 bp circular genome with exactly two EcoRI sites."""
    # Motif "ATGCAACCGGTT" (12 bp) contains neither EcoRI (GAATTC) nor BamHI (GGATCC).
    motif = "ATGCAACCGGTT"
    base_chars = list((motif * (5_000_000 // len(motif) + 1))[:5_000_000])
    # Place two EcoRI sites far apart so digest produces 2 clean large fragments.
    for pos in (1_000_000, 3_500_000):
        base_chars[pos : pos + 6] = list("GAATTC")
    seq = "".join(base_chars)
    return SequenceRecord.from_sequence(
        seq,
        id="nkl_syn_5mb_genome",
        name="Synthetic 5 Mb Genome",
        topology="circular",
    )


def _copy_repo_ui_configs(dest: Path) -> Path:
    repo_root = find_repo_root()
    assert repo_root is not None
    dest.mkdir(parents=True, exist_ok=True)
    for name in ("ui_settings.toml", "ui_palettes.toml", "ui_keybindings.toml"):
        shutil.copy2(repo_root / "configs" / name, dest / name)
    return dest


# ---------------------------------------------------------------------------
# 1. Hygiene: Agents_Scripts ignored by .gitignore, md_to_html, attribution
# ---------------------------------------------------------------------------


def test_agents_scripts_ignored_by_hygiene_tools(tmp_path: Path) -> None:
    repo_root = find_repo_root()
    assert repo_root is not None

    gitignore_text = (repo_root / ".gitignore").read_text(encoding="utf-8")
    assert "Agents_Scripts/" in gitignore_text

    md_to_html = _load_script_module("scripts/md_to_html.py", "_test_md_to_html")
    check_attr = _load_script_module(
        "scripts/check_attribution_and_docs.py", "_test_check_attribution_and_docs"
    )

    assert "Agents_Scripts" in md_to_html.IGNORED_DIRS
    assert "Agents_Scripts" in check_attr.SKIP_DIRS

    fake_repo = tmp_path / "repo"
    (fake_repo / "Agents_Scripts").mkdir(parents=True)
    (fake_repo / "Agents_Scripts" / "scratch.md").write_text("# No Attribution\n", encoding="utf-8")
    (fake_repo / "Agents_Scripts" / "helper.py").write_text("x = 1\n", encoding="utf-8")
    (fake_repo / "docs").mkdir(parents=True)
    (fake_repo / "docs" / "guide.md").write_text(f"# Guide\n\n{ATTRIBUTION}\n", encoding="utf-8")

    discovered_md = md_to_html._discover_markdown_files([fake_repo])
    assert discovered_md == [(fake_repo / "docs" / "guide.md").resolve()]

    walked_files = check_attr._iter_repo_files(fake_repo)
    assert all("Agents_Scripts" not in p.parts for p in walked_files)
    assert check_attr._check_attributions(walked_files, fake_repo) == []


# ---------------------------------------------------------------------------
# 2. INC-002 Fix: .nuklain/blobs/ offloading & bit-for-bit replay on 5 Mb DNA
# ---------------------------------------------------------------------------


def test_blob_offload_and_rehydrate_helpers(tmp_path: Path) -> None:
    blobs_dir = tmp_path / ".nuklain" / "blobs"

    small_payload = {"id": "small", "seq": "ATGC" * 100}
    unchanged = _offload_large_blobs(small_payload, blobs_dir)
    assert unchanged == small_payload
    assert not blobs_dir.exists()

    big_seq = SequenceRecord.from_sequence(
        "ATGC" * 15_000,
        id="big_rec_01",
        name="Big Plasmid",
        topology="circular",
    ).model_dump(mode="json")
    payload = {
        "operation": "slice",
        "record": big_seq,
        "large_note": "X" * (DEFAULT_BLOB_THRESHOLD_BYTES + 100),
    }

    offloaded = _offload_large_blobs(payload, blobs_dir)
    assert offloaded["operation"] == "slice"
    rec_ptr = offloaded["record"]
    assert isinstance(rec_ptr, dict)
    assert "__nkl_blob_sha256__" in rec_ptr
    assert rec_ptr["byte_len"] > DEFAULT_BLOB_THRESHOLD_BYTES
    assert rec_ptr["preview"] == {
        "id": "big_rec_01",
        "name": "Big Plasmid",
        "topology": "circular",
        "length": 60_000,
    }
    assert "__nkl_blob_sha256__" in offloaded["large_note"]
    assert (blobs_dir / f"{rec_ptr['__nkl_blob_sha256__']}.json").is_file()

    rehydrated = _rehydrate_blobs(offloaded, blobs_dir)
    assert rehydrated == payload

    # Missing blob raises FileNotFoundError
    with pytest.raises(FileNotFoundError):
        _rehydrate_blobs({"__nkl_blob_sha256__": "0" * 64}, blobs_dir)


def test_5mb_genome_seq_edit_and_digest_compact_log_and_replay(tmp_path: Path) -> None:
    genome = _make_5mb_synthetic_genome()
    registry = ToolRegistry.discover()
    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=registry)
    ctx = ActionContext(workspace_root=tmp_path, surface="python")

    # 1. seq_edit on 5 Mb genome
    edit_res = recorder.run_tool(
        "seq_edit",
        {
            "record": genome.model_dump(mode="json", by_alias=True),
            "operation": "insert",
            "position": 500,
            "sequence": "GCGGCCGC",
        },
        ctx=ctx,
    )
    edit_run_id = recorder.last_run_id
    assert edit_run_id is not None

    log_path = tmp_path / ".nuklain" / "execution.jsonl"
    assert log_path.is_file()
    lines = log_path.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 1
    assert len(lines[0].encode("utf-8")) < 16_384

    edit_record = json.loads(lines[0])
    assert "__nkl_blob_sha256__" in edit_record["input_summary"]["record"]
    assert edit_record["input_summary"]["record"]["preview"]["length"] == 5_000_000
    assert "__nkl_blob_sha256__" in edit_record["output_summary"]["record"]
    assert edit_record["output_summary"]["record"]["preview"]["length"] == 5_000_008

    blobs_dir = tmp_path / ".nuklain" / "blobs"
    assert blobs_dir.is_dir() and any(blobs_dir.glob("*.json"))

    # Replay seq_edit produces bit-for-bit identical output
    replayed_edit = recorder.replay(edit_run_id, registry=registry, workspace_root=tmp_path)
    assert replayed_edit.output.model_dump(mode="json") == edit_res.output.model_dump(mode="json")
    assert replayed_edit.settings_sha256 == edit_res.settings_sha256

    # 2. digest on 5 Mb genome (2 EcoRI sites -> 2 fragments summing to 5 Mb)
    digest_res = recorder.run_tool(
        "digest",
        {
            "record": genome.model_dump(mode="json", by_alias=True),
            "enzymes": ["EcoRI"],
        },
        ctx=ctx,
    )
    digest_run_id = recorder.last_run_id
    assert digest_run_id is not None
    assert digest_res.output.cut_count == 2
    assert len(digest_res.output.fragments) == 2

    all_lines = log_path.read_text(encoding="utf-8").splitlines()
    digest_line = all_lines[-1]
    assert len(digest_line.encode("utf-8")) < 16_384

    replayed_digest = recorder.replay(digest_run_id, registry=registry, workspace_root=tmp_path)
    assert replayed_digest.output.model_dump(mode="json") == digest_res.output.model_dump(
        mode="json"
    )
    assert replayed_digest.settings_sha256 == digest_res.settings_sha256


# ---------------------------------------------------------------------------
# 3. CrashLogger & ExecutionRecorder runtime_exception integration
# ---------------------------------------------------------------------------


def test_crash_logger_scrubs_secrets_confidential_paths_query_and_clear(tmp_path: Path) -> None:
    # Create an isolated synthetic Examples/ entry inside tmp_path
    ex_dir = tmp_path / "Examples"
    ex_dir.mkdir()
    (ex_dir / "confidential_construct_xyz.gb").write_text("LOCUS PRIVATE\n", encoding="utf-8")

    try:
        raise RuntimeError(
            "Upstream failure api_key=sk-supersecretkey12345 "
            "Authorization: Bearer tok_live_98765 "
            "at https://alice:hunter2@api.example.com "
            "while reading Examples/confidential_construct_xyz.gb (confidential_construct_xyz)"
        )
    except RuntimeError as exc:
        ev1 = record_crash(
            tmp_path,
            "daemon",
            exc,
            details={
                "api_key": "raw-api-key-value",
                "nested": {"auth_token": "tok-nested", "password": "pw"},
                "path": str(ex_dir / "confidential_construct_xyz.gb"),
                "note": "stem confidential_construct_xyz leaked here",
            },
        )

    assert isinstance(ev1, CrashEvent)
    ev2 = record_crash(tmp_path, "ui", "Render panic with sk-abcdefgh12345678")

    crashes_file = tmp_path / ".nuklain" / "crashes.jsonl"
    assert crashes_file.is_file()
    raw_text = crashes_file.read_text(encoding="utf-8")

    for forbidden in (
        "sk-supersecretkey12345",
        "tok_live_98765",
        "hunter2",
        "raw-api-key-value",
        "tok-nested",
        "pw",
        "sk-abcdefgh12345678",
        "confidential_construct_xyz",
    ):
        assert forbidden not in raw_text

    assert "***REDACTED***" in raw_text

    logger = CrashLogger(tmp_path)
    all_events = logger.query(limit=50)
    assert [e.event_id for e in all_events] == [ev2.event_id, ev1.event_id]

    daemon_only = logger.query(limit=10, source="daemon")
    assert len(daemon_only) == 1
    assert daemon_only[0].event_id == ev1.event_id
    assert daemon_only[0].details["api_key"] == "***REDACTED***"
    assert daemon_only[0].details["nested"]["auth_token"] == "***REDACTED***"
    assert daemon_only[0].details["nested"]["password"] == "***REDACTED***"

    cleared = logger.clear()
    assert cleared == 2
    assert not crashes_file.exists()
    assert logger.query() == []
    assert logger.clear() == 0


def test_execution_recorder_logs_runtime_exception_to_crashes(tmp_path: Path) -> None:
    class _CrashInput(BaseModel):
        mode: str
        api_key: str | None = None

    class _CrashSettings(BaseToolSettings):
        flag: bool = False

    class _CrashOutput(BaseModel):
        ok: bool = True

    def _exec(inp: _CrashInput, settings: _CrashSettings, ctx: ActionContext) -> _CrashOutput:
        _ = settings, ctx
        if inp.mode == "boom":
            raise ZeroDivisionError("Unexpected crash with token=tok-secret-999")
        return _CrashOutput(ok=True)

    registry = ToolRegistry()
    registry.register(
        ActionSpec(
            manifest=ToolManifest(
                id="crash_probe",
                cli_name="crash-probe",
                category="test",
                summary="Synthetic crash probe tool.",
                scientific_sources=[ScientificSource(title="Synthetic Test", year=2026)],
            ),
            input_model=_CrashInput,
            settings_model=_CrashSettings,
            output_model=_CrashOutput,
            execute_fn=_exec,
        ),
        source="builtin",
    )
    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=registry)
    ctx = ActionContext(workspace_root=tmp_path, surface="python")

    with pytest.raises(ZeroDivisionError):
        recorder.run_tool("crash_probe", {"mode": "boom", "api_key": "sk-topsecret-123"}, ctx=ctx)

    crashes = CrashLogger(tmp_path).query()
    assert len(crashes) == 1
    assert crashes[0].source == "tool"
    assert crashes[0].error_type == "ZeroDivisionError"
    assert crashes[0].details["tool_id"] == "crash_probe"
    assert crashes[0].details["run_id"] == recorder.last_run_id
    assert "tok-secret-999" not in crashes[0].message


# ---------------------------------------------------------------------------
# 4. Extended UiConfigBundle defaults, validation, and patch+revert
# ---------------------------------------------------------------------------


def test_repo_ui_config_matches_all_wave5_defaults_and_patches(tmp_path: Path) -> None:
    repo_root = find_repo_root()
    assert repo_root is not None
    bundle = load_ui_config(repo_root / "configs")

    assert isinstance(bundle, UiConfigBundle)
    assert bundle.layout == LayoutSettings()
    assert bundle.fred == FredUiSettings()
    assert bundle.sequence_view == SequenceViewSettings()
    assert bundle.primers == PrimerRenderingSettings()
    assert bundle.circular_map == CircularMapSettings()
    assert bundle.linear_map == LinearMapSettings()
    assert bundle.notifications == NotificationSettings()
    assert bundle.fred_guards == FredGuardSettings()
    assert bundle.palettes == PaletteSettings()
    assert bundle.keybindings == KeybindingsConfig()

    # Key Wave 5 default invariants
    assert bundle.sequence_view.show_complement_strand is False
    assert bundle.layout.view_tabs_position == "bottom"
    assert bundle.layout.split_orientation == "vertical"
    assert bundle.layout.fred_dock_open is True
    assert bundle.notifications.auto_dismiss is True
    assert bundle.fred_guards.max_inline_dna_bases == 120
    assert bundle.keybindings.bindings["toggle_fred_dock"] == "Ctrl+J"
    assert bundle.keybindings.bindings["toggle_activity_rail"] == "Ctrl+B"
    assert bundle.keybindings.bindings["toggle_complement_strand"] == "Alt+C"

    # Patch + revert across all new sections
    cfg_dir = _copy_repo_ui_configs(tmp_path / "configs")
    ws = tmp_path / "ws"
    ws.mkdir()
    journal = ChangeJournal(ws)

    before_settings = (cfg_dir / "ui_settings.toml").read_bytes()
    before_palettes = (cfg_dir / "ui_palettes.toml").read_bytes()
    before_keybindings = (cfg_dir / "ui_keybindings.toml").read_bytes()

    updated = update_ui_config(
        {
            "layout": {
                "view_tabs_position": "top",
                "split_orientation": "horizontal",
                "show_activity_rail": False,
                "activity_rail_width_px": 52,
                "flyout_width_px": 320,
                "show_layer_strip": False,
                "show_status_footer": False,
                "fred_dock_open": False,
                "visible_bottom_tabs": ["circular", "sequence"],
            },
            "sequence_view": {
                "show_complement_strand": True,
                "font_size_px": 15,
                "row_gap_px": 10,
            },
            "circular_map": {
                "ring_stroke_px": 3.5,
                "feature_arc_width_px": 18.0,
                "enzyme_tick_px": 12.0,
                "label_font_size_px": 12.0,
                "max_visible_labels": 80,
                "color_mode": "ancestor_origin",
            },
            "linear_map": {
                "lane_height_px": 26,
                "lane_gap_px": 8,
                "ruler_y_px": 60,
                "color_mode": "ancestor_origin",
            },
            "notifications": {
                "auto_dismiss": False,
                "info_timeout_ms": 5000,
                "warning_timeout_ms": 8000,
                "error_timeout_ms": 15000,
                "max_visible": 5,
                "pause_on_hover": False,
                "position": "top-right",
            },
            "fred_guards": {
                "max_inline_dna_bases": 200,
                "max_thinking_chars": 24000,
                "max_context_tokens": 64000,
                "max_identical_errors": 3,
                "repeat_ngram_abort": False,
            },
            "palettes": {
                "dark_surface_bg": "#020617",
                "canvas_bg_dark": "#111827",
                "selection_fill_hex": "#38bdf8",
                "ancestor_palette": ["#111111", "#222222"],
            },
            "keybindings": {
                "bindings": {
                    "toggle_fred_dock": "Ctrl+Shift+J",
                    "toggle_complement_strand": "Alt+Shift+C",
                }
            },
        },
        config_dir=cfg_dir,
        journal=journal,
        actor="fred",
        summary="Patch all Wave 5 UI config sections",
    )

    assert updated.layout.view_tabs_position == "top"
    assert updated.layout.split_orientation == "horizontal"
    assert updated.layout.fred_dock_open is False
    assert updated.sequence_view.show_complement_strand is True
    assert updated.sequence_view.font_size_px == 15
    assert updated.circular_map.color_mode == "ancestor_origin"
    assert updated.linear_map.lane_height_px == 26
    assert updated.notifications.position == "top-right"
    assert updated.fred_guards.max_context_tokens == 64000
    assert updated.palettes.dark_surface_bg == "#020617"
    assert updated.palettes.ancestor_palette == ["#111111", "#222222"]
    assert updated.keybindings.bindings["toggle_fred_dock"] == "Ctrl+Shift+J"
    assert updated.keybindings.bindings["save_file"] == "Ctrl+S"

    tx = journal.list_entries()[0]
    journal.revert(tx.tx_id)
    assert (cfg_dir / "ui_settings.toml").read_bytes() == before_settings
    assert (cfg_dir / "ui_palettes.toml").read_bytes() == before_palettes
    assert (cfg_dir / "ui_keybindings.toml").read_bytes() == before_keybindings

    # Bool rejection and validation on new numeric / literal / color fields
    invalid_patches: list[dict[str, object]] = [
        {"layout": {"activity_rail_width_px": True}},
        {"layout": {"flyout_width_px": False}},
        {"sequence_view": {"font_size_px": True}},
        {"sequence_view": {"row_gap_px": False}},
        {"circular_map": {"ring_stroke_px": True}},
        {"circular_map": {"max_visible_labels": False}},
        {"linear_map": {"lane_height_px": True}},
        {"linear_map": {"color_mode": "invalid"}},
        {"notifications": {"info_timeout_ms": True}},
        {"notifications": {"position": "bottom-left"}},
        {"fred_guards": {"max_context_tokens": True}},
        {"palettes": {"dark_surface_bg": "not-hex"}},
        {"palettes": {"ancestor_palette": []}},
    ]
    for bad in invalid_patches:
        with pytest.raises(ValidationError):
            update_ui_config(bad, config_dir=cfg_dir)
