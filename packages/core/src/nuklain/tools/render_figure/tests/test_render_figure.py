"""Unit, contract, gel mobility, and README example tests for `render_figure`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import base64
import json
import re
from pathlib import Path

from nuklain.config import ConfigResolver
from nuklain.io.dispatch import save_sequence
from nuklain.model import Feature, Primer, SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.spec import ActionContext
from nuklain.render import (
    BUILTIN_FIGURE_PRESETS,
    FigureSceneGraph,
    agarose_relative_mobility,
    verify_aabb_collisions,
)
from nuklain.tools.render_figure.schema import InputModel, SettingsModel
from nuklain.tools.render_figure.tool import SPEC, execute

_ATTRIBUTION = (
    "Developed with Google Antigravity by Marek Basler — "
    "Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"
)
_HTML_TAG_RE = re.compile(r"<[^>]+>")
_SPACE_RE = re.compile(r"\s+")


def _synthetic_plasmid() -> SequenceRecord:
    unit = "ATGCGTAAGCTTGACGTCAATGCCGGATCCTAGCGTAACCTTGGCATTAGCAACGTAGTCGTCAGCTAGTCGAATTCCAT"
    seq = (unit * 30)[:2400]
    features = [
        Feature(id="f_prom", start=120, end=220, strand=1, type="promoter", label="nkl_syn_prom"),
        Feature(id="f_cds", start=240, end=1050, strand=1, type="CDS", label="nkl_syn_orf1"),
        Feature(id="f_term", start=1080, end=1180, strand=1, type="terminator", label="nkl_syn_term"),
        Feature(id="f_marker", start=1300, end=2050, strand=-1, type="CDS", label="nkl_syn_sel"),
        Feature(id="f_ori_wrap", start=2280, end=90, strand=1, type="rep_origin", label="nkl_syn_ori"),
    ]
    primers = [
        Primer(id="pr_f", name="nkl_syn_fwd", sequence=seq[230:252], start=230, end=252, strand=1, tm=61.4),
        Primer(id="pr_r", name="nkl_syn_rev", sequence=seq[1030:1052], start=1030, end=1052, strand=-1, tm=60.8),
    ]
    return SequenceRecord.from_sequence(
        seq,
        id="nkl_syn_vec1",
        name="nkl_syn_vec1",
        topology="circular",
        features=features,
        primers=primers,
    )


def test_render_figure_contract_docs_and_config_precedence(tmp_path: Path) -> None:
    """Verify 5-file ActionSpec contract, Pitfall A disjointness, docs, and 4-layer config."""
    assert SPEC.manifest.id == "render_figure"
    assert SPEC.manifest.cli_name == "render"
    assert SPEC.manifest.ui_view == "figure"
    assert len(SPEC.manifest.scientific_sources) >= 1

    # Pitfall A: zero field name overlap between InputModel and SettingsModel
    assert set(InputModel.model_fields).isdisjoint(set(SettingsModel.model_fields))

    readme = SPEC.readme_path
    assert readme is not None and readme.is_file()
    html = readme.with_suffix(".html")
    assert html.is_file()
    md_text = readme.read_text(encoding="utf-8")
    assert _ATTRIBUTION in md_text
    raw_html = html.read_text(encoding="utf-8")
    plain_html = _SPACE_RE.sub(" ", _HTML_TAG_RE.sub("", raw_html)).replace("( ", "(").replace(" )", ")")
    assert _ATTRIBUTION in raw_html or _ATTRIBUTION in plain_html
    headings = [line.strip().lower() for line in md_text.splitlines() if line.startswith("#")]
    assert any("purpose" in h or "scope" in h for h in headings)
    assert any("scientific" in h for h in headings)
    assert any("settings" in h for h in headings)
    assert any("example" in h for h in headings)

    sf = tmp_path / "render_settings.json"
    sf.write_text(json.dumps({"preset": "compact_qc", "dpi": 150, "show_enzymes": False}), encoding="utf-8")
    resolved, _, _ = ConfigResolver.resolve(
        SettingsModel,
        workspace_config={"format": "pdf", "dpi": 200},
        settings_file=sf,
        overrides={"dpi": 300},
    )
    assert resolved.format == "pdf"
    assert resolved.preset == "compact_qc"
    assert resolved.show_enzymes is False
    assert resolved.dpi == 300

    # Workspace preset overrides repo preset cleanly
    ws_presets = tmp_path / "configs" / "figure_presets"
    ws_presets.mkdir(parents=True)
    (ws_presets / "custom_lab.toml").write_text(
        '\n'.join(
            [
                'name = "custom_lab"',
                'default_view_mode = "linear"',
                "[canvas]",
                "width = 960.0",
                "height = 600.0",
                'background = "#FFFDF7"',
            ]
        ),
        encoding="utf-8",
    )
    rec = _synthetic_plasmid()
    out = execute(
        InputModel(record=rec),
        SettingsModel(preset="custom_lab", view_mode="linear", format="svg"),
        ActionContext(workspace_root=tmp_path),
    )
    assert out.scene_graph.preset == "custom_lab"
    assert out.scene_graph.background == "#FFFDF7"
    assert out.layout_diagnostics.collisions == 0


def test_render_figure_view_modes_json_gel_and_readme_example(tmp_path: Path) -> None:
    """Test circular, linear, sequence, gel inputs, mobility monotonicity, and README example."""
    rec = _synthetic_plasmid()
    nkl_path = tmp_path / "vec1.nkl"
    save_sequence(rec, nkl_path)
    ctx = ActionContext(workspace_root=tmp_path)

    # Circular from file + schema JSON round-trip
    circ = execute(
        InputModel(input_path=Path("vec1.nkl"), enzymes=["EcoRI", "BamHI", "HindIII"]),
        SettingsModel(preset="snapgene_classic", view_mode="circular", format="svg"),
        ctx,
    )
    assert circ.layout_diagnostics.collisions == 0
    assert verify_aabb_collisions(circ.scene_graph.labels) == []
    assert circ.svg_content is not None and "<svg" in circ.svg_content
    round_tripped = FigureSceneGraph.model_validate_json(circ.scene_graph.model_dump_json())
    assert round_tripped.view_mode == "circular"
    schema = FigureSceneGraph.model_json_schema()
    assert "properties" in schema and "layout_diagnostics" in schema["properties"]

    # Linear zoomed window + origin-wrapping feature
    lin = execute(
        InputModel(record=rec, seq_start=0, seq_end=2400),
        SettingsModel(preset="publication_light", view_mode="linear", format="svg"),
        ctx,
    )
    assert lin.layout_diagnostics.collisions == 0
    assert any(arr.feature_id == "f_ori_wrap" for arr in lin.scene_graph.linear_arrows)

    # Sequence view (DNA + PROTEIN)
    seq_dna = execute(
        InputModel(record=rec, seq_start=0, seq_end=240),
        SettingsModel(preset="publication_light", view_mode="sequence", format="svg"),
        ctx,
    )
    assert seq_dna.layout_diagnostics.collisions == 0
    assert len(seq_dna.scene_graph.sequence_rows) == 3

    prot = SequenceRecord.from_sequence("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRV", id="nkl_syn_prot", molecule="PROTEIN", topology="linear")
    seq_prot = execute(
        InputModel(record=prot),
        SettingsModel(preset="compact_qc", view_mode="sequence", format="svg"),
        ctx,
    )
    assert seq_prot.layout_diagnostics.collisions == 0

    # Gel mode from explicit gel_lanes JSON file + fragment_sizes + README example
    lanes_json = tmp_path / "lanes.json"
    lanes_json.write_text(
        json.dumps(
            {
                "gel_lanes": [
                    {"name": "1kb_plus", "is_ladder": True, "sizes_bp": [10000, 5000, 3000, 1500, 1000, 500]},
                    {"name": "EcoRI+BamHI", "sizes_bp": [3200, 1450, 650]},
                    {"name": "Uncut", "sizes_bp": [5300]},
                ]
            }
        ),
        encoding="utf-8",
    )
    gel_from_json = execute(
        InputModel(input_path=lanes_json, output_path=Path("gel.pdf")),
        SettingsModel(preset="gel_default", view_mode="gel", format="pdf"),
        ctx,
    )
    assert gel_from_json.layout_diagnostics.collisions == 0
    assert len(gel_from_json.scene_graph.gel_lanes) == 3
    assert (tmp_path / "gel.pdf").read_bytes().startswith(b"%PDF-")

    # README runnable example parity
    readme_res = execute(
        InputModel(fragment_sizes=[4200, 1650, 720]),
        SettingsModel(preset="gel_default", view_mode="gel", format="png"),
        ActionContext(),
    )
    assert readme_res.layout_diagnostics.collisions == 0
    assert readme_res.output_sha256.startswith("sha256:")
    assert readme_res.content_base64 is not None
    assert base64.b64decode(readme_res.content_base64).startswith(b"\x89PNG\r\n\x1a\n")

    # Helling/Southern monotonicity: smaller DNA migrates farther (higher mobility)
    assert agarose_relative_mobility(500) > agarose_relative_mobility(3000) > agarose_relative_mobility(10000)
    assert len(BUILTIN_FIGURE_PRESETS) == 4


def test_registry_discovers_render_figure() -> None:
    """Verify `ToolRegistry.discover()` picks up `render_figure` cleanly with zero contract errors."""
    registry = ToolRegistry.discover()
    assert registry.has("render_figure")
    spec = registry.get_by_cli_name("render")
    assert spec.manifest.id == "render_figure"
    errs = registry.check_contracts()
    assert "render_figure" not in errs
