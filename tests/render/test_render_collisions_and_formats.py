"""Gate 7 dense 50-feature collision-free rendering and Gate 3 4-path format SHA-256 parity tests.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import hashlib
import io
import json
from pathlib import Path

import pytest
from nuklain.cli.app import create_app
from nuklain.config import canonical_json_dumps
from nuklain.io.dispatch import save_sequence
from nuklain.mcp.server import create_mcp_server
from nuklain.model import Feature, Primer, SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import ExecutionRecorder, run_tool
from nuklain.registry.spec import ActionContext
from nuklain.render import BUILTIN_FIGURE_PRESETS, ExportFormat, ViewMode, verify_aabb_collisions
from nuklain.tools.render_figure import InputModel, SettingsModel, execute
from PIL import Image
from typer.testing import CliRunner


def _dense_50_feature_plasmid() -> SequenceRecord:
    """Construct a dense 6,000 bp circular plasmid with 50 overlapping features, primers, and cut sites."""
    motif_block = (
        "ATGGAATTCCATGGATCCGTAAGCTTCTCGAGGTCGACACTAGTTCTAGACTGCAGGGTACCGAGCTC"
        "CCCGGGGATATCCAGATCTAACCGGTGCTAGCACGCGTGGGCCCGGTCTCGAAGACCGTCTCGCTCTT"
    )  # 136 bp rich in standard cloning sites
    seq = (motif_block * 45)[:6000]
    feat_types = ("CDS", "promoter", "terminator", "rep_origin", "rbs", "misc_feature", "regulatory")

    features: list[Feature] = []
    for idx in range(48):
        start = (idx * 120) % 6000
        span = 140 + (idx % 5) * 85  # intentional overlaps on neighboring tracks
        end = (start + span) % 6000
        if end == start:
            end = (start + 100) % 6000
        strand = 1 if idx % 2 == 0 else -1
        ftype = feat_types[idx % len(feat_types)]
        features.append(
            Feature(
                id=f"nkl_f_{idx:02d}",
                start=start,
                end=end,
                strand=strand,  # type: ignore[arg-type]
                type=ftype,
                label=f"nkl_syn_part_{idx:02d}",
            )
        )
    # Add 2 explicit origin-spanning features to reach 50 total
    features.append(
        Feature(
            id="nkl_f_48",
            start=5880,
            end=180,
            strand=1,
            type="rep_origin",
            label="nkl_syn_wrap_ori",
        )
    )
    features.append(
        Feature(
            id="nkl_f_49",
            start=5920,
            end=95,
            strand=-1,
            type="CDS",
            label="nkl_syn_wrap_cds",
        )
    )

    primers = [
        Primer(id=f"nkl_p_{i}", name=f"nkl_syn_prm_{i}", start=i * 650, end=i * 650 + 24, strand=1 if i % 2 == 0 else -1, tm=60.5)
        for i in range(6)
    ]
    return SequenceRecord.from_sequence(
        seq,
        id="nkl_syn_dense50",
        name="nkl_syn_dense50",
        topology="circular",
        features=features,
        primers=primers,
    )


def _assert_valid_format_bytes(fmt: ExportFormat, raw: bytes) -> None:
    assert len(raw) > 100
    if fmt == "svg":
        text = raw.decode("utf-8")
        assert "<svg" in text and "</svg>" in text
        assert "Marek Basler" in text
    elif fmt == "png":
        assert raw.startswith(b"\x89PNG\r\n\x1a\n")
        im = Image.open(io.BytesIO(raw))
        assert im.size[0] >= 100 and im.size[1] >= 100
    elif fmt == "jpg":
        assert raw.startswith(b"\xff\xd8\xff")
        im = Image.open(io.BytesIO(raw))
        assert im.mode == "RGB"
        assert im.size[0] >= 100 and im.size[1] >= 100
    elif fmt == "pdf":
        assert raw.startswith(b"%PDF-")
        assert b"%%EOF" in raw[-64:]
        # Deterministic timestamp pinned by ReportLab invariant=1 (never wall-clock year 2026+)
        assert b"20000101000000" in raw


@pytest.mark.parametrize("preset_name", BUILTIN_FIGURE_PRESETS)
@pytest.mark.parametrize("view_mode", ["circular", "linear", "sequence", "gel"])
def test_gate7_dense_50_feature_zero_collisions_all_presets_and_views(
    tmp_path: Path,
    preset_name: str,
    view_mode: ViewMode,
) -> None:
    """Gate 7: Dense 50-feature plasmid achieves `collisions == 0` across all presets & view modes."""
    plasmid = _dense_50_feature_plasmid()
    ctx = ActionContext(workspace_root=tmp_path)
    seq_end = 1600 if view_mode == "sequence" else None

    for fmt in ("svg", "png", "jpg", "pdf"):
        export_fmt: ExportFormat = fmt  # type: ignore[assignment]
        out_file = tmp_path / f"{preset_name}_{view_mode}.{export_fmt}"
        res = execute(
            InputModel(
                record=plasmid,
                output_path=out_file,
                enzymes=["EcoRI", "BamHI", "HindIII", "NdeI", "XhoI", "BsaI"],
                seq_start=0 if seq_end is not None else None,
                seq_end=seq_end,
            ),
            SettingsModel(
                preset=preset_name,
                view_mode=view_mode,
                format=export_fmt,
                dpi=150,
            ),
            ctx,
        )
        assert res.layout_diagnostics.collisions == 0, (
            f"Collision detected for preset={preset_name}, view={view_mode}: "
            f"{res.layout_diagnostics.collision_pairs}"
        )
        assert res.layout_diagnostics.collision_pairs == []
        assert verify_aabb_collisions(res.scene_graph.labels) == []
        assert res.layout_diagnostics.label_count == len(res.scene_graph.labels)
        raw_bytes = out_file.read_bytes()
        _assert_valid_format_bytes(export_fmt, raw_bytes)
        assert res.output_sha256 == f"sha256:{hashlib.sha256(raw_bytes).hexdigest()}"
        assert res.byte_length == len(raw_bytes)


@pytest.mark.parametrize("export_fmt", ["svg", "png", "jpg", "pdf"])
async def test_gate3_four_path_determinism_parity_all_formats(
    tmp_path: Path,
    export_fmt: ExportFormat,
) -> None:
    """Gate 3: Verify byte-identical SHA-256 across CLI flags, `--settings`, override, MCP, and replay."""
    plasmid = _dense_50_feature_plasmid()
    rec_file = tmp_path / "dense50.nkl"
    save_sequence(plasmid, rec_file)

    preset_val = "gel_default" if export_fmt == "png" else "publication_light"
    view_val: ViewMode = "gel" if export_fmt == "png" else "circular"

    settings_toml = tmp_path / "render_cfg.toml"
    settings_toml.write_text(
        "\n".join(
            [
                f'preset = "{preset_val}"',
                f'view_mode = "{view_val}"',
                f'format = "{export_fmt}"',
                "dpi = 150",
                "show_enzymes = true",
                "unique_cutters_only = false",
                "max_enzymes = 12",
                "deterministic = true",
                "seed = 0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    registry = ToolRegistry.discover()
    app = create_app(registry=registry)
    runner = CliRunner()

    # Path 1: Direct CLI flags
    ws1 = tmp_path / "ws_cli_flags"
    ws1.mkdir()
    out1 = Path(f"fig.{export_fmt}")
    r1 = runner.invoke(
        app,
        [
            "render",
            "--input-path",
            str(rec_file),
            "--output-path",
            str(out1),
            "--preset",
            preset_val,
            "--view-mode",
            view_val,
            "--format",
            export_fmt,
            "--dpi",
            "150",
            "--max-enzymes",
            "12",
            "--workspace",
            str(ws1),
            "--json",
        ],
    )
    assert r1.exit_code == 0, r1.output
    p1 = json.loads(r1.output)

    # Path 2: CLI `--settings file.toml`
    ws2 = tmp_path / "ws_cli_toml"
    ws2.mkdir()
    r2 = runner.invoke(
        app,
        [
            "render",
            "--input-path",
            str(rec_file),
            "--output-path",
            str(out1),
            "--settings",
            str(settings_toml),
            "--workspace",
            str(ws2),
            "--json",
        ],
    )
    assert r2.exit_code == 0, r2.output
    p2 = json.loads(r2.output)

    # Path 3: `--settings file.toml` with explicit flag override (change format vs base and also confirm matching override)
    ws3 = tmp_path / "ws_cli_override"
    ws3.mkdir()
    alt_toml = tmp_path / "base_override.toml"
    alt_toml.write_text(
        'preset = "compact_qc"\nview_mode = "linear"\nformat = "svg"\ndpi = 300\nmax_enzymes = 12\n',
        encoding="utf-8",
    )
    r3 = runner.invoke(
        app,
        [
            "render",
            "--input-path",
            str(rec_file),
            "--output-path",
            str(out1),
            "--settings",
            str(alt_toml),
            "--preset",
            preset_val,
            "--view-mode",
            view_val,
            "--format",
            export_fmt,
            "--dpi",
            "150",
            "--workspace",
            str(ws3),
            "--json",
        ],
    )
    assert r3.exit_code == 0, r3.output
    p3 = json.loads(r3.output)

    # Path 4: Live MCP `call_tool`
    ws4 = tmp_path / "ws_mcp"
    ws4.mkdir()
    mcp_server = create_mcp_server(registry=registry, workspace_root=ws4)
    mcp_res = await mcp_server.call_tool(
        "render_figure",
        {
            "input": {"input_path": str(rec_file), "output_path": str(out1)},
            "settings": {
                "preset": preset_val,
                "view_mode": view_val,
                "format": export_fmt,
                "dpi": 150,
                "max_enzymes": 12,
            },
        },
    )
    p4 = json.loads(mcp_res.content[0].text)  # type: ignore[union-attr]

    # Path 5: Direct Python `run_tool` + `ExecutionRecorder.replay`
    ws5 = tmp_path / "ws_py"
    ws5.mkdir()
    rec = ExecutionRecorder(workspace_root=ws5, registry=registry)
    py_res = rec.run_tool(
        "render_figure",
        {"input_path": str(rec_file), "output_path": str(out1)},
        settings_file=settings_toml,
        ctx=ActionContext(workspace_root=ws5, surface="python"),
    )
    assert rec.last_run_id is not None
    replay_res = rec.replay(rec.last_run_id, registry=registry, workspace_root=ws5)

    # Verify byte-identical artifact hashes and scene graphs across every surface
    b1 = (ws1 / out1).read_bytes()
    b2 = (ws2 / out1).read_bytes()
    b3 = (ws3 / out1).read_bytes()
    b4 = (ws4 / out1).read_bytes()
    b5 = (ws5 / out1).read_bytes()
    _assert_valid_format_bytes(export_fmt, b1)

    sha1 = hashlib.sha256(b1).hexdigest()
    assert hashlib.sha256(b2).hexdigest() == sha1
    assert hashlib.sha256(b3).hexdigest() == sha1
    assert hashlib.sha256(b4).hexdigest() == sha1
    assert hashlib.sha256(b5).hexdigest() == sha1

    assert p1["output"]["output_sha256"] == f"sha256:{sha1}"
    assert p2["output"]["output_sha256"] == f"sha256:{sha1}"
    assert p3["output"]["output_sha256"] == f"sha256:{sha1}"
    assert p4["output"]["output_sha256"] == f"sha256:{sha1}"
    assert py_res.output.output_sha256 == f"sha256:{sha1}"
    assert replay_res.output.output_sha256 == f"sha256:{sha1}"

    assert canonical_json_dumps(p1["output"]["scene_graph"]) == canonical_json_dumps(
        p2["output"]["scene_graph"]
    )
    assert canonical_json_dumps(p1["output"]["scene_graph"]) == canonical_json_dumps(
        p3["output"]["scene_graph"]
    )
    assert canonical_json_dumps(p1["output"]["scene_graph"]) == canonical_json_dumps(
        p4["output"]["scene_graph"]
    )
    assert canonical_json_dumps(p1["output"]["scene_graph"]) == canonical_json_dumps(
        py_res.output.scene_graph.model_dump(mode="json")
    )
    assert p1["settings_sha256"] == p2["settings_sha256"] == p3["settings_sha256"] == p4["settings_sha256"]

    # Also confirm direct `run_tool` parity helper works cleanly
    ws6 = tmp_path / "ws_run_tool"
    ws6.mkdir()
    r6 = run_tool(
        "render_figure",
        {"input_path": str(rec_file)},
        settings_file=settings_toml,
        ctx=ActionContext(workspace_root=ws6, surface="python"),
        registry=registry,
    )
    assert r6.output.output_sha256 == f"sha256:{sha1}"
