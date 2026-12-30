"""Unit tests for `cloning_strategy` oligo tier pricing, break-even N*, and TSV export.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path

from nuklain.model.sequence import SequenceRecord
from nuklain.registry.spec import ActionContext
from nuklain.tools.cloning_strategy import InputModel, SettingsModel, execute


def test_cloning_strategy_breakeven_and_tier_jump(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path)
    out_small = execute(
        InputModel(tail_len_nt=65, n_variants=2, entry_enzyme="BsaI"),
        SettingsModel(),
        ctx,
    )
    assert out_small.recommended_route == "direct_1stage"
    assert out_small.direct_max_oligo_nt == 85
    assert out_small.entry_max_oligo_nt <= 35
    assert out_small.synthesis_tier_jump_triggered is True
    assert out_small.breakeven_variants is not None
    assert 3 <= out_small.breakeven_variants <= 4

    tsv_file = tmp_path / "oligos.tsv"
    out_series = execute(
        InputModel(
            tail_len_nt=65,
            n_variants=5,
            entry_enzyme="BsaI",
            vendor="Microsynth",
            output_path=tsv_file,
        ),
        SettingsModel(),
        ctx,
    )
    assert out_series.recommended_route == "entry_vector_2stage"
    assert tsv_file.is_file()
    tsv_text = tsv_file.read_text(encoding="utf-8")
    assert "Sequence_5_to_3" in tsv_text
    assert "Notes/Cost_Tier_Warning" in tsv_text


def test_cloning_strategy_hierarchical_for_many_parts_and_repeats(tmp_path: Path) -> None:
    shared_repeat = "ATCGATCGATCGTAGCTAGC"  # 20 bp repeat
    inserts = [
        SequenceRecord.from_sequence(shared_repeat + "ATG" * 30, id=f"part_{i}")
        for i in range(5)
    ]
    out = execute(
        InputModel(
            vector_length_bp=3500,
            insert_records=inserts,
            n_variants=1,
            linker_ids=["(GGGGS)3"],
            tag_ids=["His6"],
        ),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
    )
    assert out.recommended_route == "hierarchical_2stage"
    assert any("repeat" in w.lower() for w in out.warnings)
    assert len(out.routes) == 3
