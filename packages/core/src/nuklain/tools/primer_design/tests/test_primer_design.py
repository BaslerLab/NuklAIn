"""Unit tests for `primer_design` presets, modes, QC, circular targets, and SDM roundtrips.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest

from nuklain.io.dispatch import load_sequence
from nuklain.model import Feature, SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import run_tool
from nuklain.registry.spec import ActionContext
from nuklain.tools.pcr.schema import InputModel as PcrInputModel
from nuklain.tools.pcr.schema import SettingsModel as PcrSettingsModel
from nuklain.tools.pcr.tool import execute as execute_pcr
from nuklain.tools.primer_design import (
    SPEC,
    InputModel,
    SettingsModel,
    execute,
    load_polymerase_preset,
    load_polymerase_presets,
)


def _syn_dna(length: int, seed: int) -> str:
    """Generate a deterministic synthetic DNA template balanced around 50% GC."""
    rng = random.Random(seed)
    alphabet = "ATCG"
    # Build triplets/quads avoiding homopolymers longer than 4 nt for realistic design behavior
    bases: list[str] = []
    for i in range(length):
        choices = alphabet
        if len(bases) >= 3 and bases[-1] == bases[-2] == bases[-3]:
            choices = "".join(b for b in alphabet if b != bases[-1])
        # Bias slightly toward GC every 4th base so 20-mers reach ~55-62 C Tm reliably
        if i % 5 == 0:
            gc_choices = [b for b in choices if b in ("G", "C")]
            if gc_choices:
                bases.append(rng.choice(gc_choices))
                continue
        bases.append(rng.choice(choices))
    return "".join(bases)


def test_tool_registry_discovers_primer_design_cleanly() -> None:
    reg = ToolRegistry.discover()
    spec = reg.get("primer_design")
    assert spec.manifest.id == "primer_design"
    assert spec.manifest.cli_name == "primers"
    assert spec.manifest.ui_view == "table"
    assert spec.manifest.id == SPEC.manifest.id


def test_polymerase_presets_load_and_workspace_override(tmp_path: Path) -> None:
    presets = load_polymerase_presets()
    assert {"Q5", "Phusion", "Taq", "Platinum_II"} <= set(presets.keys())
    assert presets["Q5"].na_mm == 50.0
    assert presets["Q5"].mg_mm == 2.0
    assert presets["Q5"].adds_3prime_a is False
    assert presets["Taq"].primer_conc_nm == 200.0
    assert presets["Taq"].adds_3prime_a is True
    assert presets["Taq"].default_target_tm == 55.0

    # Workspace override takes precedence over repo default config
    override_cfg = tmp_path / "configs" / "cloning_standards" / "polymerases.toml"
    override_cfg.parent.mkdir(parents=True, exist_ok=True)
    override_cfg.write_text(
        """
[Q5]
na_mm = 75.0
mg_mm = 2.5
dntp_mm = 0.4
primer_conc_nm = 400.0
extension_sec_per_kb = 18.0
adds_3prime_a = false
default_target_tm = 63.5
""".lstrip(),
        encoding="utf-8",
    )
    ws_q5 = load_polymerase_preset("Q5", workspace_root=tmp_path)
    assert ws_q5.na_mm == 75.0
    assert ws_q5.mg_mm == 2.5
    assert ws_q5.default_target_tm == 63.5

    # Unknown polymerase raises clear error
    with pytest.raises(ValueError, match="Unknown polymerase"):
        load_polymerase_preset("NonExistentPoly")


def test_polymerase_preset_defaults_and_explicit_overrides(tmp_path: Path) -> None:
    seq = _syn_dna(360, seed=101)
    ctx = ActionContext(workspace_root=tmp_path)

    # Via run_tool (ConfigResolver populates all fields), Taq preset should set default_target_tm=55.0
    res_taq = run_tool(
        "primer_design",
        {"sequence": seq, "target_start": 40, "target_end": 280},
        settings_overrides={"polymerase": "Taq"},
        ctx=ctx,
    )
    assert res_taq.output.polymerase == "Taq"
    assert res_taq.output.reaction_conditions["target_tm"] == 55.0
    assert res_taq.output.reaction_conditions["primer_conc_nm"] == 200.0
    assert res_taq.output.reaction_conditions["adds_3prime_a"] is True

    # Explicit target_tm override takes precedence over Taq's 55.0 default
    res_override = run_tool(
        "primer_design",
        {"sequence": seq, "target_start": 40, "target_end": 280},
        settings_overrides={"polymerase": "Taq", "target_tm": 62.5},
        ctx=ctx,
    )
    assert res_override.output.reaction_conditions["target_tm"] == 62.5
    assert res_override.output.reaction_conditions["primer_conc_nm"] == 200.0


def test_pair_mode_linear_and_flank_bp(tmp_path: Path) -> None:
    seq = _syn_dna(500, seed=202)
    ctx = ActionContext(workspace_root=tmp_path)

    out = execute(
        InputModel(
            sequence=seq,
            topology="linear",
            mode="pair",
            target_start=100,
            target_end=350,
            flank_bp=20,
            name_prefix="nkl_syn_lin",
        ),
        SettingsModel(polymerase="Q5", max_candidates=6),
        ctx,
    )
    assert out.best_pair is not None
    assert len(out.pairs) >= 1
    pair = out.best_pair
    assert pair.forward.strand == 1
    assert pair.reverse.strand == -1
    assert pair.forward.tail_len == 0
    assert pair.reverse.tail_len == 0
    assert pair.forward.binding_tm == pair.forward.full_tm
    assert pair.amplicon_bp >= 250
    assert pair.amplicon_bp <= 290
    assert pair.forward.start >= 80
    assert pair.reverse.end <= 370

    # Deterministic sorting check for candidates
    keys = [(c.penalty, c.start, c.length, c.sequence) for c in out.candidates]
    assert keys == sorted(keys)

    # Verify primers amplify the exact linear template slice via `pcr`
    pcr_out = execute_pcr(
        PcrInputModel(
            sequence=seq,
            topology="linear",
            fwd_primer=pair.forward.sequence,
            rev_primer=pair.reverse.sequence,
        ),
        PcrSettingsModel(),
        ctx,
    )
    assert pcr_out.amplicon_bp == pair.amplicon_bp


def test_pair_mode_circular_origin_wrapping(tmp_path: Path) -> None:
    seq = _syn_dna(900, seed=303)
    rec = SequenceRecord.from_sequence(
        seq,
        id="nkl_syn_plasmid",
        name="nkl_syn_plasmid",
        topology="circular",
        features=[Feature(id="f_ori", type="CDS", label="nkl_syn_orf", start=800, end=140, strand=1)],
    )
    ctx = ActionContext(workspace_root=tmp_path)

    out = execute(
        InputModel(
            record=rec,
            mode="pair",
            target_start=790,
            target_end=150,
            output_path=Path("nkl_syn_primed.nkl"),
            name_prefix="nkl_syn_wrap",
        ),
        SettingsModel(polymerase="Phusion"),
        ctx,
    )
    assert out.best_pair is not None
    assert out.polymerase == "Phusion"
    pair = out.best_pair
    # Target span length across origin: (900 - 790) + 150 = 260 bp
    assert pair.amplicon_bp == 260
    assert len(out.primers) == 2
    assert out.output_path is not None and out.output_path.exists()

    reloaded = load_sequence(out.output_path)
    assert len(reloaded.current.primers) == 2

    # Roundtrip origin-wrapping amplification in PCR
    pcr_out = execute_pcr(
        PcrInputModel(record=rec, fwd_primer=pair.forward.sequence, rev_primer=pair.reverse.sequence),
        PcrSettingsModel(polymerase="Phusion"),
        ctx,
    )
    assert pcr_out.amplicon_bp == 260
    expected_seq = seq[790:] + seq[:150]
    assert pcr_out.record.sequence_str() == expected_seq
    assert [f.label for f in pcr_out.record.current.features] == ["nkl_syn_orf"]
    assert pcr_out.record.current.features[0].start == 10
    assert pcr_out.record.current.features[0].end == 250


def test_overhang_mode_tails_and_long_primer_qc(tmp_path: Path) -> None:
    seq = _syn_dna(420, seed=404)
    ctx = ActionContext(workspace_root=tmp_path)

    # 38 nt fwd tail + >=23 nt binding core exercises >60 bp primer QC safely without Primer3 error
    long_fwd_tail = "AAGGTCTCACATG" + "GCTAGCATGC" * 2 + "TACGT"
    rev_tail = "TTCGGTCTCCCTTG"
    out = execute(
        InputModel(
            sequence=seq,
            topology="linear",
            mode="overhang",
            target_start=60,
            target_end=320,
            fwd_tail=long_fwd_tail,
            rev_tail=rev_tail,
            name_prefix="nkl_syn_ovh",
        ),
        SettingsModel(polymerase="Q5", min_len=20, max_len=28),
        ctx,
    )
    assert out.best_pair is not None
    pair = out.best_pair
    assert pair.forward.tail_sequence == long_fwd_tail
    assert pair.forward.tail_len == len(long_fwd_tail)
    assert pair.forward.sequence.startswith(long_fwd_tail)
    assert pair.forward.length > 55
    assert pair.forward.full_tm > pair.forward.binding_tm
    assert pair.reverse.tail_sequence == rev_tail
    assert pair.amplicon_bp == 260 + len(long_fwd_tail) + len(rev_tail)

    pcr_out = execute_pcr(
        PcrInputModel(
            sequence=seq,
            topology="linear",
            fwd_primer=pair.forward.sequence,
            rev_primer=pair.reverse.sequence,
        ),
        PcrSettingsModel(),
        ctx,
    )
    assert pcr_out.amplicon_bp == pair.amplicon_bp
    assert pcr_out.record.sequence_str().startswith(long_fwd_tail)


def test_sdm_mode_overlapping_substitution_insertion_deletion(tmp_path: Path) -> None:
    seq = _syn_dna(500, seed=505)
    ctx = ActionContext(workspace_root=tmp_path)

    # 1. Substitution
    sub_out = execute(
        InputModel(
            sequence=seq,
            topology="circular",
            mode="sdm",
            sdm_style="overlapping",
            sdm_mutation_type="substitution",
            mutation_pos=220,
            alt_sequence="GATTAC",
            name_prefix="nkl_syn_sub",
        ),
        SettingsModel(gc_clamp=False),
        ctx,
    )
    assert sub_out.best_pair is not None
    assert "GATTAC" in sub_out.best_pair.forward.sequence
    assert sub_out.best_pair.forward.tail_sequence == "GATTAC"
    assert sub_out.best_pair.amplicon_bp == 500

    # 2. Insertion
    ins_out = execute(
        InputModel(
            sequence=seq,
            topology="circular",
            mode="sdm",
            sdm_style="overlapping",
            sdm_mutation_type="insertion",
            mutation_pos=150,
            alt_sequence="TTAAGCG",
            name_prefix="nkl_syn_ins",
        ),
        SettingsModel(gc_clamp=False),
        ctx,
    )
    assert ins_out.best_pair is not None
    assert "TTAAGCG" in ins_out.best_pair.forward.sequence
    assert ins_out.best_pair.amplicon_bp == 507

    # 3. Deletion
    del_out = execute(
        InputModel(
            sequence=seq,
            topology="circular",
            mode="sdm",
            sdm_style="overlapping",
            sdm_mutation_type="deletion",
            mutation_pos=180,
            delete_len=9,
            name_prefix="nkl_syn_del",
        ),
        SettingsModel(gc_clamp=False),
        ctx,
    )
    assert del_out.best_pair is not None
    assert del_out.best_pair.amplicon_bp == 491


def test_sdm_back_to_back_roundtrip_with_pcr(tmp_path: Path) -> None:
    seq = _syn_dna(360, seed=606)
    ctx = ActionContext(workspace_root=tmp_path)
    plasmid = SequenceRecord.from_sequence(seq, id="nkl_syn_sdm_tmpl", topology="circular")

    # Back-to-back insertion of 6 bp at position 180
    alt = "CCATGG"
    sdm_out = execute(
        InputModel(
            record=plasmid,
            mode="sdm",
            sdm_style="back_to_back",
            sdm_mutation_type="insertion",
            mutation_pos=180,
            alt_sequence=alt,
            name_prefix="nkl_syn_q5sdm",
        ),
        SettingsModel(polymerase="Q5", gc_clamp=False),
        ctx,
    )
    assert sdm_out.best_pair is not None
    assert sdm_out.best_pair.amplicon_bp == 366
    fwd_seq = sdm_out.best_pair.forward.sequence
    rev_seq = sdm_out.best_pair.reverse.sequence
    assert fwd_seq.startswith(alt)

    # PCR amplification linearizes whole plasmid with insertion prepended at 5' end
    pcr_out = execute_pcr(
        PcrInputModel(record=plasmid, fwd_primer=fwd_seq, rev_primer=rev_seq),
        PcrSettingsModel(polymerase="Q5"),
        ctx,
    )
    assert pcr_out.amplicon_bp == 366
    expected_linear = alt + seq[180:] + seq[:180]
    assert pcr_out.record.sequence_str() == expected_linear


def test_primer_design_wave6_enzyme_clamp_check_pool_and_order_tsv(tmp_path: Path) -> None:
    """Verify Wave 6 fwd_enzyme/rev_enzyme clamp padding, check_pool matrix, and IDT TSV export."""
    seq = "ATGGCTAGCAAAGGAAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTTAATGGGCACAAATTTTCTGTCAGTGGAGAG" * 2
    ctx = ActionContext(workspace_root=tmp_path)
    tsv_path = tmp_path / "order.tsv"
    ov = execute(
        InputModel(
            sequence=seq,
            mode="overhang",
            fwd_enzyme="NdeI",
            rev_enzyme="NotI",
            order_sheet_path=tsv_path,
        ),
        SettingsModel(gc_clamp=False),
        ctx,
    )
    assert ov.best_pair is not None
    assert "CATATG" in ov.best_pair.forward.tail_sequence
    assert ov.best_pair.forward.tail_sequence.index("CATATG") >= 7
    assert tsv_path.exists()

    pool = execute(
        InputModel(
            mode="check_pool",
            pool_primers=[
                "ATGGCTAGCAAAGGAAGAAGAAC",
                "GTTCTTCTTCCTTTGCTAGCCAT",
            ],
        ),
        SettingsModel(),
        ctx,
    )
    assert len(pool.pool_matrix) == 4
    assert any("heterodimer" in w.lower() for w in pool.pool_warnings)


def test_primer_design_background_active_and_re_tail_homodimer_qc(tmp_path: Path) -> None:
    """`background_construct_ids` resolves `'active'`/target IDs cleanly, palindromic 5' RE tails don't false-fail homodimer QC, and `in_frame` warns against default True."""
    # 1. `in_frame` schema guidance clearly defaults to False unless cloning into a fusion reading frame
    in_frame_desc = InputModel.model_fields["in_frame"].description or ""
    assert "false" in in_frame_desc.lower()
    assert "fusion reading frame" in in_frame_desc.lower()

    # 2. `background_construct_ids` containing `'active'` or target `rec.id`/`rec.name` skips gracefully without crashing
    # Also use BamHI (GGATCC) and HindIII (AAGCTT) 5' RE tails on a clean template without internal binding-region palindromes
    clean_seq = (
        "ATGAGTAAAGGAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTTAATGGGCACAAATTTTCTGTCAGTGGAGAGGGTGAAGGTGATGCAACATACGGAAAACTTACCCTTAAATTTATTTGCACTACTGGAAAACTACCTGTTCCATGGCCAACACTTGTCACTACTTTCTCTTATGGTGTTCAATGCTTTTCAAGATACCCAGATCATATGAAACGGCATGACTTTTTCAAGAGTGCCATGCCCGAAGGTTATGTACAGGAAAGAACTATATTTTTCAAAGATGACGGGAACTACAAGACACGTGCTGAAGTCAAGTTTGAAGGTGATACCCTTGTTAATAGAATCGAGTTAAAAGGTATTGATTTTAAAGAAGATGGAAACATTCTTGGACACAAATTGGAATACAACTATAACTCACACAATGTATACATCATGGCAGACAAACAAAAGAATGGAATCAAAGTTAACTTCAAAATTAGACACAACATTGAAGATGGAAGCGTTCAACTAGCAGACCATTATCAACAAAATACTCCAATTGGCGATGGCCCTGTCCTTTTACCAGACAACCATTACCTGTCCACACAATCTGCCCTTTCGAAAGATCCCAACGAAAAGAGAGACCACATGGTCCTTCTTGAGTTTGTAACAGCTGCTGGGATTACACATGGCATGGATGAACTATACAAATAA"
    )
    rec = SequenceRecord.from_sequence(clean_seq, id="pTargetActive", name="pTargetDisplay", topology="circular")
    ctx = ActionContext(workspace_root=tmp_path)

    out = execute(
        InputModel(
            record=rec,
            mode="overhang",
            target_start=120,
            target_end=420,
            fwd_enzyme="BamHI",
            rev_enzyme="HindIII",
            background_construct_ids=["active", "pTargetActive", "pTargetDisplay"],
        ),
        SettingsModel(gc_clamp=False, max_hairpin_tm=75.0),
        ctx,
    )
    assert out.best_pair is not None
    assert any("skipped" in w.lower() and "active" in w.lower() for w in out.warnings)

    # Palindromic 5' RE tails (BamHI/HindIII) cause full-oligo homodimer_dg < -6.0,
    # yet binding regions and 3' ends are clean -> should NOT emit false-alarm homodimer QC failure.
    assert out.best_pair.forward.homodimer_dg < -6.0 or out.best_pair.reverse.homodimer_dg < -6.0
    assert out.best_pair.forward.qc_passed is True
    assert out.best_pair.reverse.qc_passed is True
    assert not any("min_dimer_dg" in w for w in out.best_pair.forward.warnings)
    assert not any("min_dimer_dg" in w for w in out.best_pair.reverse.warnings)

    # 3. Genuine 3'-end self-complementarity still fails homodimer QC
    pool_bad = execute(
        InputModel(
            mode="check_pool",
            pool_primers=[
                "AAAAATTTTTGCATGCATGCAT",
                "GCTAGCTAGCTAGCATGCATGG",
            ],
        ),
        SettingsModel(gc_clamp=False),
        ctx,
    )
    assert pool_bad.candidates[0].qc_passed is False
    assert any("homodimer" in w.lower() for w in pool_bad.candidates[0].warnings)


def test_sequencing_mode_linear_junctions_and_bidirectional_tiling(tmp_path: Path) -> None:
    """Verify bidirectional Sanger walk, 50-150 bp flanking junction placement, Tm 55-65 C, and TSV/NKL output."""
    seq = _syn_dna(2200, seed=707)
    rec = SequenceRecord.from_sequence(seq, id="nkl_syn_lin_insert", topology="linear")
    ctx = ActionContext(workspace_root=tmp_path)
    out_nkl = tmp_path / "sequenced.nkl"
    order_tsv = tmp_path / "seq_order.tsv"

    out = execute(
        InputModel(
            record=rec,
            mode="sequencing",
            target_start=250,
            target_end=1850,
            read_length_bp=700,
            walk_overlap_bp=120,
            bidirectional=True,
            include_flanking_junctions=True,
            output_path=out_nkl,
            order_sheet_path=order_tsv,
            name_prefix="nkl_seq",
        ),
        SettingsModel(polymerase="Q5", gc_clamp=True),
        ctx,
    )

    assert out.mode == "sequencing"
    assert out.best_pair is None
    assert out.sequencing_coverage_pct == 100.0
    assert out.uncovered_intervals == []
    assert len(out.sequencing_primers) >= 6

    fwd = [p for p in out.sequencing_primers if p.strand == 1]
    rev = [p for p in out.sequencing_primers if p.strand == -1]
    assert len(fwd) >= 3
    assert len(rev) >= 3

    # Flanking junction primers placed 50-150 bp upstream of 250 and downstream of 1850
    assert 100 <= fwd[0].end <= 200
    assert 1900 <= rev[0].start <= 2000

    # Consecutive reads overlap by >= walk_overlap_bp (120 bp)
    for a, b in zip(fwd, fwd[1:], strict=False):
        assert (a.end + 700) - b.end >= 120
    for a, b in zip(rev, rev[1:], strict=False):
        assert b.start - (a.start - 700) >= 120

    # Real Thermo/Primer3 Tm (55-65 C), 3' clamp, and QC checks
    for p in out.sequencing_primers:
        assert 55.0 <= p.binding_tm <= 65.0
        assert p.gc_clamp is True
        assert p.qc_passed is True
        assert p.off_target_hits == 0

    # Primers attached to output_path .nkl and exported to vendor order TSV
    assert out_nkl.exists()
    reloaded = load_sequence(out_nkl)
    assert len(reloaded.current.primers) == len(out.sequencing_primers)
    assert order_tsv.exists()
    tsv_lines = order_tsv.read_text(encoding="utf-8").strip().splitlines()
    assert len(tsv_lines) == 1 + len(out.sequencing_primers)


def test_sequencing_mode_unidirectional_and_no_flanks_reports_uncovered(tmp_path: Path) -> None:
    """Sense-only walk without flanking space reports exact uncovered 5' primer-binding prefix."""
    seq = _syn_dna(1200, seed=808)
    ctx = ActionContext(workspace_root=tmp_path)

    out = execute(
        InputModel(
            sequence=seq,
            topology="linear",
            mode="sequencing",
            read_length_bp=500,
            walk_overlap_bp=100,
            bidirectional=False,
            include_flanking_junctions=False,
            name_prefix="nkl_uni",
        ),
        SettingsModel(polymerase="Q5", gc_clamp=False),
        ctx,
    )
    assert all(p.strand == 1 for p in out.sequencing_primers)
    assert len(out.sequencing_primers) >= 3
    for a, b in zip(out.sequencing_primers, out.sequencing_primers[1:], strict=False):
        assert (a.end + 500) - b.end >= 100
    first_end = out.sequencing_primers[0].end
    assert out.uncovered_intervals == [(0, first_end)]
    assert 95.0 < out.sequencing_coverage_pct < 100.0

    # Sub-interval with include_flanking_junctions=False keeps primers inside target
    sub = execute(
        InputModel(
            sequence=seq,
            topology="linear",
            mode="sequencing",
            target_start=200,
            target_end=1000,
            read_length_bp=500,
            walk_overlap_bp=100,
            bidirectional=True,
            include_flanking_junctions=False,
            name_prefix="nkl_sub",
        ),
        SettingsModel(polymerase="Q5", gc_clamp=False),
        ctx,
    )
    assert sub.sequencing_coverage_pct == 100.0
    assert sub.uncovered_intervals == []
    for p in sub.sequencing_primers:
        assert 200 <= p.start and p.end <= 1000


def test_sequencing_mode_circular_full_plasmid_and_origin_wrapping_feature(tmp_path: Path) -> None:
    """Circular full-construct walk omits whole_plasmid=True requirement and handles origin-wrapping features."""
    seq = _syn_dna(2600, seed=909)
    # Inject a duplicated 22-bp block at 1580 and 600 to verify off-target avoidance around junction
    dup_block = seq[600:622]
    seq_with_dup = seq[:1580] + dup_block + seq[1602:]
    rec = SequenceRecord.from_sequence(
        seq_with_dup,
        id="nkl_syn_circ",
        topology="circular",
        features=[Feature(id="feat_wrap", type="CDS", label="wrap_orf", start=1750, end=350, strand=1)],
    )
    ctx = ActionContext(workspace_root=tmp_path)

    # 1. Full-plasmid circular walk (>1200 bp) without target_start/target_end
    full_out = execute(
        InputModel(
            record=rec,
            mode="sequencing",
            read_length_bp=700,
            walk_overlap_bp=120,
            bidirectional=True,
            name_prefix="nkl_fullcirc",
        ),
        SettingsModel(polymerase="Q5", gc_clamp=False),
        ctx,
    )
    assert full_out.sequencing_coverage_pct == 100.0
    assert full_out.uncovered_intervals == []
    assert len(full_out.sequencing_primers) >= 8

    # 2. Origin-wrapping feature with flanking junctions
    wrap_out = execute(
        InputModel(
            record=rec,
            mode="sequencing",
            target_feature="feat_wrap",
            read_length_bp=700,
            walk_overlap_bp=120,
            bidirectional=True,
            include_flanking_junctions=True,
            name_prefix="nkl_wrapseq",
        ),
        SettingsModel(polymerase="Q5", gc_clamp=False),
        ctx,
    )
    assert wrap_out.sequencing_coverage_pct == 100.0
    assert wrap_out.uncovered_intervals == []
    fwd = [p for p in wrap_out.sequencing_primers if p.strand == 1]
    rev = [p for p in wrap_out.sequencing_primers if p.strand == -1]
    # Flanking F1 upstream of 1750 ([1600, 1700]), R1 downstream of 350 ([400, 500])
    assert 1600 <= fwd[0].end <= 1700
    assert 400 <= rev[0].start <= 500
    assert all(p.off_target_hits == 0 for p in wrap_out.sequencing_primers)


def test_sequencing_validation_and_backward_compatibility(tmp_path: Path) -> None:
    """Validate walk_overlap_bp < read_length_bp and verify existing modes keep clean defaults."""
    with pytest.raises(ValueError, match="walk_overlap_bp"):
        InputModel(sequence=_syn_dna(500, seed=11), mode="sequencing", read_length_bp=250, walk_overlap_bp=250)

    pair_out = execute(
        InputModel(sequence=_syn_dna(400, seed=12), mode="pair", target_start=40, target_end=340),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
    )
    assert pair_out.sequencing_primers == []
    assert pair_out.sequencing_coverage_pct == 0.0
    assert pair_out.uncovered_intervals == []
