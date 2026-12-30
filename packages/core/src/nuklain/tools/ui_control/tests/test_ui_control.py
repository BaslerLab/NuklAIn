"""Unit tests for the `ui_control` tool across pane, selection, and settings actions.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import sys
import types
from pathlib import Path

import pytest

from nuklain.registry.spec import ActionContext
from nuklain.tools.ui_control.schema import UIControlInput, UIControlSettings
from nuklain.tools.ui_control.tool import execute


def test_ui_control_pane_and_selection_commands(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path, surface="fred")
    res_open = execute(
        UIControlInput(action="open_pane", pane="gel", split_enabled=True, split_ratio=0.6),
        UIControlSettings(),
        ctx,
    )
    assert res_open.status == "ok"
    assert res_open.ui_command == {
        "action": "open_pane",
        "pane": "gel",
        "split_enabled": True,
        "split_ratio": 0.6,
    }

    res_region = execute(
        UIControlInput(action="select_region", construct_id="pNKL", start=10, end=90),
        UIControlSettings(),
        ctx,
    )
    assert res_region.ui_command == {
        "action": "select_region",
        "construct_id": "pNKL",
        "start": 10,
        "end": 90,
    }

    res_primers = execute(
        UIControlInput(action="select_primers", fwd_primer="p_fwd", rev_primer="p_rev"),
        UIControlSettings(),
        ctx,
    )
    assert res_primers.ui_command == {
        "action": "select_primers",
        "fwd_primer": "p_fwd",
        "rev_primer": "p_rev",
    }


def test_ui_control_update_settings_delegates_to_ui_config(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    calls: list[dict[str, object]] = []
    fake_mod = types.ModuleType("nuklain.ui_config")

    def fake_load_ui_config(workspace_root: Path) -> dict[str, object]:
        return {"layout": {"fred_dock_width_px": 420}, "theme": "light"}

    def fake_update_ui_config(patch: dict[str, object], workspace_root: Path) -> dict[str, object]:
        calls.append({"patch": patch, "workspace_root": workspace_root})
        return {"layout": {"fred_dock_width_px": 560}, "theme": "dark"}

    fake_mod.load_ui_config = fake_load_ui_config  # type: ignore[attr-defined]
    fake_mod.update_ui_config = fake_update_ui_config  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "nuklain.ui_config", fake_mod)

    ctx = ActionContext(workspace_root=tmp_path, surface="fred")
    out = execute(
        UIControlInput(
            action="update_settings",
            fred_dock_width_px=560,
            settings_patch={"theme": "dark"},
        ),
        UIControlSettings(),
        ctx,
    )
    assert out.status == "ok"
    assert out.ui_settings == {"layout": {"fred_dock_width_px": 560}, "theme": "dark"}
    assert out.ui_command is not None
    assert out.ui_command["action"] == "update_settings"
    assert calls[0]["patch"] == {"theme": "dark", "layout": {"fred_dock_width_px": 560}}


def test_ui_control_requires_expected_arguments(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path, surface="python")
    with pytest.raises(ValueError, match="pane"):
        execute(UIControlInput(action="open_pane"), UIControlSettings(), ctx)
    with pytest.raises(ValueError, match="wizard_id"):
        execute(UIControlInput(action="open_wizard"), UIControlSettings(), ctx)
    with pytest.raises(ValueError, match="settings_patch"):
        execute(UIControlInput(action="update_settings"), UIControlSettings(), ctx)


def test_ui_control_real_ui_config_persist_and_revert(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Real non-mocked integration test with `ui_config` + `ChangeJournal` revert."""
    from nuklain.identity import find_repo_root
    from nuklain.journal import ChangeJournal

    monkeypatch.delenv("NUKLAIN_CONFIG_DIR", raising=False)
    repo_root = find_repo_root(Path(__file__))
    assert repo_root is not None

    cfg_dir = tmp_path / "configs"
    cfg_dir.mkdir()
    for fname in ("ui_settings.toml", "ui_palettes.toml", "ui_keybindings.toml"):
        (cfg_dir / fname).write_text((repo_root / "configs" / fname).read_text(encoding="utf-8"), encoding="utf-8")

    original_toml = (cfg_dir / "ui_settings.toml").read_text(encoding="utf-8")
    ctx = ActionContext(workspace_root=tmp_path, surface="fred")

    preview = execute(
        UIControlInput(
            action="update_settings",
            fred_dock_width_px=640,
            settings_patch={"circular_map": {"show_gc_ring": True}},
        ),
        UIControlSettings(persist_settings=False),
        ctx,
    )
    assert preview.status == "ok"
    assert preview.ui_settings is not None
    assert preview.ui_settings["layout"]["fred_dock_width_px"] == 640
    assert preview.ui_settings["circular_map"]["show_gc_ring"] is True
    assert (cfg_dir / "ui_settings.toml").read_text(encoding="utf-8") == original_toml

    journal = ChangeJournal(tmp_path)
    assert journal.list_entries() == []

    persisted = execute(
        UIControlInput(
            action="update_settings",
            fred_dock_width_px=640,
            fred_dock_position="wide",
            settings_patch={"circular_map": {"show_gc_ring": True}},
        ),
        UIControlSettings(persist_settings=True),
        ctx,
    )
    assert persisted.status == "ok"
    assert persisted.ui_settings is not None
    assert persisted.ui_settings["layout"]["fred_dock_position"] == "wide"
    assert persisted.ui_settings["circular_map"]["show_gc_ring"] is True

    loaded = execute(UIControlInput(action="get_settings"), UIControlSettings(), ctx)
    assert loaded.ui_settings is not None
    assert loaded.ui_settings["layout"]["fred_dock_width_px"] == 640

    entries = journal.list_entries()
    assert len(entries) == 1
    assert entries[0].actor == "fred"
    assert entries[0].mutations[0].kind == "config_edit"

    journal.revert(entries[0].tx_id)
    assert (cfg_dir / "ui_settings.toml").read_text(encoding="utf-8") == original_toml


def test_ui_control_wave5_actions_and_validation(tmp_path: Path) -> None:
    """Verify all 6 Wave 5 UI actions emit valid `ui_command` payloads and validate arguments."""
    ctx = ActionContext(workspace_root=tmp_path, surface="fred")

    fetch_out = execute(
        UIControlInput(action="fetch_and_open", provider="ncbi", accession="NC_000913"),
        UIControlSettings(),
        ctx,
    )
    assert fetch_out.status == "ok"
    assert fetch_out.ui_command == {
        "action": "fetch_and_open",
        "provider": "ncbi",
        "accession": "NC_000913",
    }

    color_out = execute(
        UIControlInput(
            action="color_features",
            construct_id="pSyn",
            feature_ids=["gfp", "lacZ"],
            feature_type="CDS",
            color="#e11d48",
        ),
        UIControlSettings(),
        ctx,
    )
    assert color_out.status == "ok"
    assert color_out.ui_command == {
        "action": "color_features",
        "construct_id": "pSyn",
        "feature_ids": ["gfp", "lacZ"],
        "feature_type": "CDS",
        "color": "#e11d48",
    }

    panel_out = execute(
        UIControlInput(action="set_panel_visibility", panel="fred_dock", visible=False),
        UIControlSettings(),
        ctx,
    )
    assert panel_out.ui_command == {
        "action": "set_panel_visibility",
        "panel": "fred_dock",
        "visible": False,
    }

    tab_out = execute(
        UIControlInput(action="open_bottom_tab", tab="gel"),
        UIControlSettings(),
        ctx,
    )
    assert tab_out.ui_command == {"action": "open_bottom_tab", "tab": "gel"}

    digest_out = execute(
        UIControlInput(action="arm_digest", construct_id="pSyn", enzymes=["EcoRI", "BamHI"]),
        UIControlSettings(),
        ctx,
    )
    assert digest_out.ui_command == {
        "action": "arm_digest",
        "construct_id": "pSyn",
        "enzymes": ["EcoRI", "BamHI"],
    }

    export_out = execute(
        UIControlInput(
            action="export_figure",
            construct_id="pSyn",
            view="circular",
            format="svg",
            output_path="figures/pSyn.svg",
        ),
        UIControlSettings(),
        ctx,
    )
    assert export_out.ui_command == {
        "action": "export_figure",
        "construct_id": "pSyn",
        "view": "circular",
        "format": "svg",
        "output_path": "figures/pSyn.svg",
    }

    with pytest.raises(ValueError, match="provider"):
        execute(UIControlInput(action="fetch_and_open", accession="NC_000913"), UIControlSettings(), ctx)
    with pytest.raises(ValueError, match="feature_ids"):
        execute(UIControlInput(action="color_features", color="#e11d48"), UIControlSettings(), ctx)
    with pytest.raises(ValueError, match="panel"):
        execute(UIControlInput(action="set_panel_visibility", visible=True), UIControlSettings(), ctx)
    with pytest.raises(ValueError, match="tab"):
        execute(UIControlInput(action="open_bottom_tab"), UIControlSettings(), ctx)
    with pytest.raises(ValueError, match="enzymes"):
        execute(UIControlInput(action="arm_digest"), UIControlSettings(), ctx)
    with pytest.raises(ValueError, match="format"):
        execute(UIControlInput(action="export_figure", view="circular"), UIControlSettings(), ctx)


def test_ui_control_open_construct_workspace_and_vector_library(tmp_path: Path) -> None:
    """`open_construct` / `open_file` loads workspace files and bundled library vectors safely."""
    from nuklain.model import SequenceRecord

    rec = SequenceRecord.from_sequence("ATGGCTAGC" * 8, id="pSynLocal", name="pSynLocal")
    (tmp_path / "pSynLocal.nkl").write_text(rec.model_dump_json(indent=2), encoding="utf-8")
    ctx = ActionContext(workspace_root=tmp_path, surface="mcp")

    opened = execute(
        UIControlInput(action="open_construct", path="pSynLocal"),
        UIControlSettings(),
        ctx,
    )
    assert opened.status == "ok"
    assert opened.resolved_path == "pSynLocal.nkl"
    assert opened.record is not None and opened.record["id"] == "pSynLocal"
    assert opened.ui_command == {
        "action": "select_construct",
        "construct_id": "pSynLocal",
        "path": "pSynLocal.nkl",
    }

    vec_out = execute(
        UIControlInput(action="open_file", path="pUC19"),
        UIControlSettings(),
        ctx,
    )
    assert vec_out.status == "ok"
    assert vec_out.resolved_path is None
    assert vec_out.record is not None and vec_out.record["id"] == "pUC19"

    with pytest.raises(ValueError, match="not found"):
        execute(UIControlInput(action="open_construct", path="Examples/secret.nkl"), UIControlSettings(), ctx)
