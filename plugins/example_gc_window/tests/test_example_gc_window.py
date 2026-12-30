"""Unit and circular-wrap tests for `example_gc_window`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path

import pytest
from nuklain.model.sequence import SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import run_tool
from nuklain.registry.spec import ActionContext

from plugins.example_gc_window.schema import GcWindowInput, GcWindowSettings
from plugins.example_gc_window.tool import execute


def test_gc_window_linear_and_circular_wrapping() -> None:
    """Sliding windows compute exact GC fractions linearly and across circular origin."""
    ctx = ActionContext(surface="python")
    seq = "GGGGAAAA"  # 8 bp

    lin = execute(
        GcWindowInput(sequence=seq, topology="linear"),
        GcWindowSettings(window_size=4, step=2, precision=4),
        ctx,
    )
    assert lin.topology == "linear"
    assert lin.overall_gc == 0.5
    assert [(w.start, w.end, w.gc_fraction) for w in lin.windows] == [
        (0, 4, 1.0),
        (2, 6, 0.5),
        (4, 8, 0.0),
    ]

    circ = execute(
        GcWindowInput(sequence=seq, topology="circular"),
        GcWindowSettings(window_size=4, step=2, precision=4),
        ctx,
    )
    assert circ.topology == "circular"
    assert [(w.start, w.end, w.gc_fraction) for w in circ.windows] == [
        (0, 4, 1.0),
        (2, 6, 0.5),
        (4, 8, 0.0),
        (6, 2, 0.5),
    ]
    assert circ.min_gc == 0.0
    assert circ.max_gc == 1.0


def test_gc_window_circular_rotation_invariance_step_one() -> None:
    """Rotating a circular molecule preserves the multiset and cyclic order of GC windows."""
    ctx = ActionContext(surface="python")
    seq = "GGCCAATTGCGC"
    offset = 5
    rotated = seq[offset:] + seq[:offset]

    settings = GcWindowSettings(window_size=4, step=1, circular=True, precision=6)
    res_orig = execute(GcWindowInput(sequence=seq), settings, ctx)
    res_rot = execute(GcWindowInput(sequence=rotated), settings, ctx)

    gcs_orig = [w.gc_fraction for w in res_orig.windows]
    gcs_rot = [w.gc_fraction for w in res_rot.windows]
    expected_shifted = gcs_orig[offset:] + gcs_orig[:offset]
    assert gcs_rot == expected_shifted
    assert res_rot.overall_gc == res_orig.overall_gc


def test_gc_window_supports_nkl_file_and_registry_discovery(tmp_path: Path) -> None:
    """Plugin auto-discovers via `ToolRegistry` and reads `.nkl` input files cleanly."""
    from nuklain.io.nkl_json import save_nkl

    rec = SequenceRecord.from_sequence("GCGCATAT", id="pGC", topology="circular")
    nkl_path = save_nkl(rec, tmp_path / "pGC.nkl")

    registry = ToolRegistry.discover()
    assert registry.has("example_gc_window")
    assert registry.is_plugin("example_gc_window")

    res = run_tool(
        "example_gc_window",
        {"input_file": str(nkl_path)},
        settings_overrides={"window_size": 4, "step": 4},
        ctx=ActionContext(workspace_root=tmp_path, surface="python"),
        registry=registry,
    )
    assert res.output.topology == "circular"
    assert res.output.overall_gc == 0.5
    assert [w.gc_fraction for w in res.output.windows] == [1.0, 0.0]


def test_gc_window_rejects_oversized_window() -> None:
    """Window sizes larger than sequence length raise ValueError."""
    with pytest.raises(ValueError, match="exceeds sequence length"):
        execute(
            GcWindowInput(sequence="ATGC"),
            GcWindowSettings(window_size=10, step=1),
            ActionContext(),
        )
