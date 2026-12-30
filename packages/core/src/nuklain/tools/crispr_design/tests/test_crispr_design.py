"""Unit tests for the `crispr_design` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest
from pydantic import ValidationError

from nuklain.io import load_sequence
from nuklain.model import CircularInterval, SequenceRecord, reverse_complement
from nuklain.registry.spec import ActionContext
from nuklain.tools.crispr_design import (
    SPEC,
    GuideCandidate,
    InputModel,
    OutputModel,
    SettingsModel,
    execute,
)

_ATTRIBUTION = (
    "Developed with Google Antigravity by Marek Basler — "
    "Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"
)


def _extract_circular(seq: str, iv: CircularInterval) -> str:
    """Extract a 0-based half-open circular interval substring on the +1 frame."""
    n = len(seq)
    start = iv.start % n
    end = iv.end % n
    if iv.start < iv.end and iv.end <= n:
        return seq[iv.start : iv.end]
    if start < end:
        return seq[start:end]
    return seq[start:] + seq[:end]


def _mutate_positions(seq: str, indices: list[int]) -> str:
    """Deterministically substitute bases at given positions."""
    alt = {"A": "C", "C": "A", "G": "T", "T": "G"}
    chars = list(seq)
    for idx in indices:
        chars[idx] = alt[chars[idx]]
    return "".join(chars)


def test_spec_metadata_and_attribution() -> None:
    assert SPEC.manifest.id == "crispr_design"
    assert SPEC.manifest.cli_name == "crispr"
    assert SPEC.manifest.deterministic is True
    assert _ATTRIBUTION in SPEC.manifest.author
    assert SPEC.input_model is InputModel
    assert SPEC.settings_model is SettingsModel
    assert SPEC.output_model is OutputModel
    assert SPEC.execute_fn is execute


@pytest.mark.parametrize(
    ("cas_system", "expected_pam", "expected_side", "expected_len", "expected_ovhg", "plus_pam", "minus_pam"),
    [
        ("SpCas9_NGG", "NGG", "3prime", 20, 0, "AGG", "CCT"),
        ("SpCas9_NAG", "NAG", "3prime", 20, 0, "AAG", "CTT"),
        ("SaCas9", "NNGRRT", "3prime", 21, 0, "CAGGGT", "ACCCTG"),
        ("Cas12a_TTTV", "TTTV", "5prime", 23, 5, "TTTA", "TAAA"),
        ("SpCas9_NG", "NG", "3prime", 20, 0, "TG", "CA"),
    ],
)
def test_cas_presets_scan_both_strands(
    tmp_path: Path,
    cas_system: str,
    expected_pam: str,
    expected_side: str,
    expected_len: int,
    expected_ovhg: int,
    plus_pam: str,
    minus_pam: str,
) -> None:
    ctx = ActionContext(workspace_root=tmp_path)
    # ATAT... padding avoids GG/CC (SpCas9), TTTV (Cas12a), and NNGRRT (SaCas9)
    pad = "ATATATATATATATATATATATATATAT"
    plus_spacer = ("GCTAGCATGCTAGCATCGATCGATCGAT")[:expected_len]
    minus_spacer_sense = ("ACTGATCGATCGATGCTAGCTAGCATGC")[:expected_len]
    if expected_side == "3prime":
        plus_block = plus_spacer + plus_pam
        minus_block = minus_pam + reverse_complement(minus_spacer_sense)
    else:
        plus_block = plus_pam + plus_spacer
        minus_block = reverse_complement(minus_spacer_sense) + minus_pam

    seq = pad + plus_block + pad + minus_block + pad
    out = execute(
        InputModel(sequence=seq, topology="linear"),
        SettingsModel(cas_system=cas_system, hdr_arm_bp=12),
        ctx,
    )

    assert isinstance(out, OutputModel)
    assert out.pam_pattern == expected_pam
    assert out.pam_side == expected_side
    assert out.spacer_len == expected_len
    assert out.best_candidate is not None
    assert out.best_candidate == out.candidates[0]

    plus_hits = [c for c in out.candidates if c.strand == 1 and c.sequence == plus_spacer]
    minus_hits = [c for c in out.candidates if c.strand == -1 and c.sequence == minus_spacer_sense]
    assert len(plus_hits) == 1, f"{cas_system} missing +1 hit"
    assert len(minus_hits) == 1, f"{cas_system} missing -1 hit"

    for cand, expected_strand_pam in [(plus_hits[0], plus_pam), (minus_hits[0], plus_pam)]:
        assert isinstance(cand, GuideCandidate)
        assert cand.pam == expected_strand_pam if cand.strand == 1 else cand.pam == plus_pam or cand.pam
        assert cand.rna_sequence == cand.sequence.replace("T", "U")
        assert cand.overhang_bp == expected_ovhg
        assert abs(cand.cut_top - cand.cut_bottom) == expected_ovhg
        raw_spacer = _extract_circular(seq, cand.interval)
        raw_pam = _extract_circular(seq, cand.pam_interval)
        if cand.strand == 1:
            assert raw_spacer == cand.sequence
            assert raw_pam == cand.pam
        else:
            assert reverse_complement(raw_spacer) == cand.sequence
            assert reverse_complement(raw_pam) == cand.pam


def test_custom_cas_iupac_scanning_and_validation(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path)
    with pytest.raises(ValidationError, match="pam_pattern"):
        SettingsModel(cas_system="custom")

    # YYRN: Y=C/T, R=A/G, N=any; ATAT... (RYRY/YRYR) never matches YYRN or its revcomp NRRY
    pad = "ATATATATATATATATATATATAT"
    plus_spacer = "GCTAGCATGCATGCTAGC"  # 18 bp
    minus_spacer = "ACGTACGTAGCATCGATC"  # 18 bp
    seq = pad + "CCAT" + plus_spacer + pad + reverse_complement(minus_spacer) + "ATGG" + pad

    out = execute(
        InputModel(sequence=seq, topology="linear"),
        SettingsModel(
            cas_system="custom",
            pam_pattern="YYRN",
            pam_side="5prime",
            spacer_len=18,
            cut_offset_from_pam=14,
            overhang_bp=4,
            hdr_arm_bp=10,
        ),
        ctx,
    )
    assert out.cas_system == "custom"
    assert out.pam_pattern == "YYRN"
    assert out.pam_side == "5prime"
    assert out.spacer_len == 18
    assert out.total_candidates_found >= 2
    assert all(re.fullmatch(r"[CT][CT][AG][ACGT]", c.pam) for c in out.candidates)

    plus_match = [c for c in out.candidates if c.strand == 1 and c.sequence == plus_spacer]
    minus_match = [c for c in out.candidates if c.strand == -1 and c.sequence == minus_spacer]
    assert len(plus_match) == 1
    assert len(minus_match) == 1
    assert plus_match[0].pam == "CCAT"
    assert plus_match[0].overhang_bp == 4
    assert minus_match[0].pam == "CCAT"
    assert minus_match[0].overhang_bp == 4


def test_deterministic_sorting_ties_and_truncation(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path)
    pad = "ACACACACACACAC"
    spacer_a = "GCTAGCATGCTAGCATGCAT"
    spacer_b = "GCATAGTCCTGACATGCTAG"
    seq = pad + spacer_a + "AGG" + pad + spacer_b + "TGG" + pad + spacer_a + "AGG" + pad

    out_all = execute(
        InputModel(sequence=seq, topology="linear"),
        SettingsModel(max_candidates=100),
        ctx,
    )
    assert out_all.total_candidates_found == len(out_all.candidates)
    assert out_all.total_candidates_found >= 3

    sort_keys = [(-c.score, c.interval.start, c.strand, c.sequence) for c in out_all.candidates]
    assert sort_keys == sorted(sort_keys)
    assert [c.rank for c in out_all.candidates] == list(range(1, len(out_all.candidates) + 1))

    # Duplicate spacer_a loci share identical score/sequence and tie-break by interval.start
    dup_cands = [c for c in out_all.candidates if c.sequence == spacer_a]
    assert len(dup_cands) == 2
    assert dup_cands[0].score == dup_cands[1].score
    assert dup_cands[0].interval.start < dup_cands[1].interval.start
    assert dup_cands[0].rank < dup_cands[1].rank

    out_top2 = execute(
        InputModel(sequence=seq, topology="linear"),
        SettingsModel(max_candidates=2),
        ctx,
    )
    assert len(out_top2.candidates) == 2
    assert out_top2.total_candidates_found == out_all.total_candidates_found
    assert [c.id for c in out_top2.candidates] == [c.id for c in out_all.candidates[:2]]


def test_local_mismatch_counting_0_to_3_bp(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path)
    s0 = "GCATAGTCCTGACATGCTAG"
    s1 = _mutate_positions(s0, [0])            # 1 mismatch, PAM-flanked (TGG)
    s2 = _mutate_positions(s0, [5, 15])        # 2 mismatches, no PAM (AAA)
    s3 = _mutate_positions(s0, [2, 8, 15])     # 3 mismatches, PAM-flanked (CGG)
    s4_spread = _mutate_positions(s0, [1, 6, 12, 18])  # 4 mismatches, excluded at <=3
    s4_clust = _mutate_positions(s0, [0, 1, 2, 3])     # 4 clustered mismatches, must NEVER count for <=3
    pad = "ACACACACACACAC"
    seq = (
        pad
        + s0 + "AGG" + pad
        + s0 + "AAA" + pad
        + s1 + "TGG" + pad
        + s2 + "AAA" + pad
        + s3 + "CGG" + pad
        + s4_spread + "GGG" + pad
        + s4_clust + "TGG" + pad
    )

    out_mm3 = execute(InputModel(sequence=seq), SettingsModel(max_mismatches=3, max_candidates=200), ctx)
    c_mm3 = next(c for c in out_mm3.candidates if c.sequence == s0 and c.interval.start == len(pad))
    assert c_mm3.mismatches.exact_total == 2
    assert c_mm3.mismatches.exact_off_targets == 1
    assert c_mm3.mismatches.mismatch_1 == 1
    assert c_mm3.mismatches.mismatch_2 == 1
    assert c_mm3.mismatches.mismatch_3 == 1
    assert c_mm3.mismatches.total_off_targets == 4
    assert c_mm3.mismatches.pam_flanked_off_targets == 2

    out_mm2 = execute(InputModel(sequence=seq), SettingsModel(max_mismatches=2, max_candidates=200), ctx)
    c_mm2 = next(c for c in out_mm2.candidates if c.sequence == s0 and c.interval.start == len(pad))
    assert c_mm2.mismatches.exact_off_targets == 1
    assert c_mm2.mismatches.mismatch_1 == 1
    assert c_mm2.mismatches.mismatch_2 == 1
    assert c_mm2.mismatches.mismatch_3 == 0
    assert c_mm2.mismatches.total_off_targets == 3
    assert c_mm2.mismatches.pam_flanked_off_targets == 1

    out_mm1 = execute(InputModel(sequence=seq), SettingsModel(max_mismatches=1, max_candidates=200), ctx)
    c_mm1 = next(c for c in out_mm1.candidates if c.sequence == s0 and c.interval.start == len(pad))
    assert c_mm1.mismatches.exact_off_targets == 1
    assert c_mm1.mismatches.mismatch_1 == 1
    assert c_mm1.mismatches.mismatch_2 == 0
    assert c_mm1.mismatches.mismatch_3 == 0
    assert c_mm1.mismatches.total_off_targets == 2
    assert c_mm1.mismatches.pam_flanked_off_targets == 1

    out_mm0 = execute(InputModel(sequence=seq), SettingsModel(max_mismatches=0, max_candidates=200), ctx)
    c_mm0 = next(c for c in out_mm0.candidates if c.sequence == s0 and c.interval.start == len(pad))
    assert c_mm0.mismatches.exact_off_targets == 1
    assert c_mm0.mismatches.mismatch_1 == 0
    assert c_mm0.mismatches.mismatch_2 == 0
    assert c_mm0.mismatches.mismatch_3 == 0
    assert c_mm0.mismatches.total_off_targets == 1
    assert c_mm0.mismatches.pam_flanked_off_targets == 0
    assert c_mm0.specificity_score > c_mm3.specificity_score


@pytest.mark.parametrize(
    ("enzyme", "expected_fwd", "expected_rev", "expect_u6_g"),
    [
        ("BbsI", "CACC", "AAAC", True),
        ("BsaI", "ACCG", "AAAC", False),   # fwd_overhang already ends in G
        ("BsmBI", "CACC", "AAAC", True),
        ("SapI", "ACC", "AAC", True),
        ("none", "", "", False),           # no cloning overhang
    ],
)
def test_cloning_oligo_formatting_and_u6_g_rule(
    tmp_path: Path,
    enzyme: str,
    expected_fwd: str,
    expected_rev: str,
    expect_u6_g: bool,
) -> None:
    ctx = ActionContext(workspace_root=tmp_path)
    g_spacer = "GCTAGCATGCTAGCATGCAT"  # starts with G
    a_spacer = "ACTGATCGATGCTAGCATGC"  # does not start with G

    out_g = execute(
        InputModel(sequence="ACACAC" + g_spacer + "AGG" + "ACACAC"),
        SettingsModel(cloning_enzyme=enzyme, prepend_u6_g=True),  # type: ignore[arg-type]
        ctx,
    )
    c_g = next(c for c in out_g.candidates if c.sequence == g_spacer)
    assert c_g.oligos.enzyme == enzyme
    assert c_g.oligos.fwd_overhang == expected_fwd
    assert c_g.oligos.rev_overhang == expected_rev
    assert c_g.oligos.u6_g_prepended is False
    assert c_g.oligos.annealed_duplex_bp == 20
    assert c_g.oligos.forward_oligo == expected_fwd + g_spacer
    assert c_g.oligos.reverse_oligo == expected_rev + reverse_complement(g_spacer)

    out_a_u6 = execute(
        InputModel(sequence="ACACAC" + a_spacer + "AGG" + "ACACAC"),
        SettingsModel(cloning_enzyme=enzyme, prepend_u6_g=True),  # type: ignore[arg-type]
        ctx,
    )
    c_a_u6 = next(c for c in out_a_u6.candidates if c.sequence == a_spacer)
    assert c_a_u6.oligos.u6_g_prepended is expect_u6_g
    if expect_u6_g:
        assert c_a_u6.oligos.annealed_duplex_bp == 21
        assert c_a_u6.oligos.forward_oligo == expected_fwd + "G" + a_spacer
        assert c_a_u6.oligos.reverse_oligo == expected_rev + reverse_complement("G" + a_spacer)
    else:
        assert c_a_u6.oligos.annealed_duplex_bp == 20
        assert c_a_u6.oligos.forward_oligo == expected_fwd + a_spacer
        assert c_a_u6.oligos.reverse_oligo == expected_rev + reverse_complement(a_spacer)

    out_a_nou6 = execute(
        InputModel(sequence="ACACAC" + a_spacer + "AGG" + "ACACAC"),
        SettingsModel(cloning_enzyme=enzyme, prepend_u6_g=False),  # type: ignore[arg-type]
        ctx,
    )
    c_a_nou6 = next(c for c in out_a_nou6.candidates if c.sequence == a_spacer)
    assert c_a_nou6.oligos.u6_g_prepended is False
    assert c_a_nou6.oligos.annealed_duplex_bp == 20
    assert c_a_nou6.oligos.forward_oligo == expected_fwd + a_spacer
    assert c_a_nou6.oligos.reverse_oligo == expected_rev + reverse_complement(a_spacer)


def test_custom_cloning_enzyme_and_ambiguous_mismatch_scan(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path)
    s0 = "GCATAGTCCTGACATGCTAG"
    s_n = "NCATAGTCCTGACATGCTAG"
    s_n4 = "NNNNAGTCCTGACATGCTAG"
    seq = "ACACACACACACAC" + s0 + "AGG" + "ACACACACACACAC" + s_n + "TGG" + "ACACACACACACAC" + s_n4 + "AAA"

    out = execute(
        InputModel(sequence=seq),
        SettingsModel(
            cloning_enzyme="custom",
            cloning_fwd_overhang="TTAA",
            cloning_rev_overhang="CCGG",
            prepend_u6_g=False,
            max_mismatches=2,
        ),
        ctx,
    )
    c_s0 = next(c for c in out.candidates if c.sequence == s0)
    assert c_s0.oligos.enzyme == "custom"
    assert c_s0.oligos.fwd_overhang == "TTAA"
    assert c_s0.oligos.rev_overhang == "CCGG"
    assert c_s0.oligos.forward_oligo == "TTAA" + s0
    assert c_s0.oligos.reverse_oligo == "CCGG" + reverse_complement(s0)
    assert c_s0.mismatches.mismatch_1 == 1
    assert c_s0.mismatches.mismatch_2 == 0
    assert c_s0.mismatches.mismatch_3 == 0
    assert c_s0.mismatches.total_off_targets == 1

    c_sn = next(c for c in out.candidates if c.sequence == s_n)
    assert c_sn.mismatches.mismatch_1 == 1
    assert c_sn.mismatches.mismatch_2 == 0
    assert c_sn.mismatches.mismatch_3 == 0
    assert c_sn.mismatches.total_off_targets == 1


def test_qc_internal_site_poly_t_gc_and_filtering(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path)
    # 1) U6 G prepended to AAGAC... forms internal BbsI site GAAGAC
    u6_bbsi_spacer = "AAGACATGCTAGCATCGATC"
    # 2) Poly-T terminator spacer
    polyt_spacer = "GCTAGCATTTTTGCATGCAT"
    # 3) Clean QC-passing spacer
    clean_spacer = "GCTAGCATGCTAGCATGCAT"
    # 4) Low-GC spacer (20% GC)
    low_gc_spacer = "AATTATAATTATGCTAGCAT"

    pad = "ACACACACACACAC"
    seq = (
        pad
        + u6_bbsi_spacer + "AGG" + pad
        + polyt_spacer + "AGG" + pad
        + clean_spacer + "AGG" + pad
        + low_gc_spacer + "AGG" + pad
    )

    out_all = execute(
        InputModel(sequence=seq),
        SettingsModel(cloning_enzyme="BbsI", prepend_u6_g=True, gc_min=0.40, gc_max=0.65, avoid_poly_t=True),
        ctx,
    )
    by_seq = {c.sequence: c for c in out_all.candidates}
    assert by_seq[u6_bbsi_spacer].oligos.has_internal_site is True
    assert by_seq[u6_bbsi_spacer].has_internal_cloning_site is True
    assert by_seq[u6_bbsi_spacer].qc_passed is False

    assert by_seq[polyt_spacer].has_poly_t is True
    assert by_seq[polyt_spacer].qc_passed is False

    assert by_seq[low_gc_spacer].gc_in_range is False
    assert by_seq[low_gc_spacer].qc_passed is False

    assert by_seq[clean_spacer].qc_passed is True
    assert out_all.qc_passed_count == sum(1 for c in out_all.candidates if c.qc_passed)

    out_qc = execute(
        InputModel(sequence=seq),
        SettingsModel(
            cloning_enzyme="BbsI",
            prepend_u6_g=True,
            gc_min=0.40,
            gc_max=0.65,
            avoid_poly_t=True,
            require_qc_pass=True,
        ),
        ctx,
    )
    assert len(out_qc.candidates) == out_qc.qc_passed_count
    assert all(c.qc_passed for c in out_qc.candidates)
    assert clean_spacer in {c.sequence for c in out_qc.candidates}
    assert polyt_spacer not in {c.sequence for c in out_qc.candidates}


def test_hdr_arms_circular_origin_wrap_and_linear_clamping(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path)
    # Cut position near 5' origin (cut_position < hdr_arm_bp) -> left HDR arm wraps origin
    seq_near_start = "ACACAC" + "GCTAGCATGCTAGCATGCAT" + "AGG" + "ATATATATATATATATATATATATATATATATATATATATAT"
    # +1 spacer at [6, 26), PAM at [26, 29), cut_position = 23
    out_circ_left = execute(
        InputModel(sequence=seq_near_start, topology="circular"),
        SettingsModel(hdr_arm_bp=30),
        ctx,
    )
    cand_left = out_circ_left.best_candidate
    assert cand_left is not None
    assert cand_left.cut_position == 23
    assert cand_left.hdr_arms.wraps_origin is True
    assert cand_left.hdr_arms.left_length_bp == 30
    assert cand_left.hdr_arms.right_length_bp == 30
    assert cand_left.hdr_arms.left_interval.start > cand_left.hdr_arms.left_interval.end
    assert cand_left.hdr_arms.left_sequence == _extract_circular(seq_near_start, cand_left.hdr_arms.left_interval)
    assert cand_left.hdr_arms.right_sequence == _extract_circular(seq_near_start, cand_left.hdr_arms.right_interval)

    # Linear clamping when cut_position < hdr_arm_bp and remaining 3' < hdr_arm_bp
    short_lin = "ACACAC" + "GCTAGCATGCTAGCATGCAT" + "AGG" + "ATATATATAT"
    out_lin = execute(
        InputModel(sequence=short_lin, topology="linear"),
        SettingsModel(hdr_arm_bp=30),
        ctx,
    )
    cand_lin = out_lin.best_candidate
    assert cand_lin is not None
    assert cand_lin.hdr_arms.wraps_origin is False
    assert cand_lin.hdr_arms.left_interval == CircularInterval(start=0, end=23, strand=1)
    assert cand_lin.hdr_arms.left_length_bp == 23
    assert cand_lin.hdr_arms.right_interval == CircularInterval(start=23, end=len(short_lin), strand=1)
    assert cand_lin.hdr_arms.right_length_bp == len(short_lin) - 23
    assert cand_lin.hdr_arms.left_sequence + cand_lin.hdr_arms.right_sequence == short_lin

    # Zero-length HDR arms
    out_zero = execute(InputModel(sequence=short_lin, topology="linear"), SettingsModel(hdr_arm_bp=0), ctx)
    assert out_zero.best_candidate is not None
    assert out_zero.best_candidate.hdr_arms.left_length_bp == 0
    assert out_zero.best_candidate.hdr_arms.right_length_bp == 0
    assert out_zero.best_candidate.hdr_arms.left_sequence == ""
    assert out_zero.best_candidate.hdr_arms.right_sequence == ""


def test_target_window_rna_annotations_and_exports(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path)
    with pytest.raises(ValidationError, match="target_start"):
        InputModel(sequence="ACGT" * 10, target_start=5)

    # Circular sequence with one PAM far from origin and one PAM wrapping origin
    pad = "ATATATATATATATATATATATAT"
    seq_wrap = "GCTAGCATGCTAGCAT" + "AGG" + pad + "GACTGACTAGCTAGCTAGCA" + "TGG" + pad + "GCTA"
    n = len(seq_wrap)
    out_win = execute(
        InputModel(sequence=seq_wrap, topology="circular", target_start=n - 6, target_end=22),
        SettingsModel(),
        ctx,
    )
    assert out_win.total_candidates_found == 1
    assert out_win.best_candidate is not None
    assert out_win.best_candidate.wraps_origin is True

    # RNA input normalization
    rna_seq = "acacacgcuagcaugcuagcaugcauaggacacac"
    out_rna = execute(InputModel(sequence=rna_seq), SettingsModel(), ctx)
    assert out_rna.best_candidate is not None
    assert out_rna.best_candidate.sequence == "GCTAGCATGCTAGCATGCAT"
    assert out_rna.best_candidate.rna_sequence == "GCUAGCAUGCUAGCAUGCAU"

    # SequenceRecord annotation & HistoryNode provenance
    rec = SequenceRecord.from_sequence(
        "ACACAC" + "GCTAGCATGCTAGCATGCAT" + "AGG" + pad + "GACTGACTAGCTAGCTAGCA" + "TGG" + "ACACAC",
        id="nkl_syn_annotated",
        topology="circular",
    )
    out_rec = execute(InputModel(record=rec, annotate_top_n=2, actor="agent"), SettingsModel(), ctx)
    assert out_rec.record is not None
    assert len(out_rec.record.current.features) == 2
    assert all(f.type == "misc_RNA" for f in out_rec.record.current.features)
    assert out_rec.record.history[-1].tool == "crispr_design"
    assert out_rec.record.history[-1].actor == "agent"

    # File exports (.json, .tsv, .csv, .nkl)
    for ext in ("json", "tsv", "csv", "nkl"):
        out_path = tmp_path / f"nkl_syn_guides.{ext}"
        res = execute(InputModel(record=rec, output_path=out_path), SettingsModel(), ctx)
        assert res.output_path == out_path
        assert out_path.exists()
        assert out_path.stat().st_size > 0
        if ext == "json":
            parsed = OutputModel.model_validate(json.loads(out_path.read_text(encoding="utf-8")))
            assert parsed.total_candidates_found == res.total_candidates_found
        elif ext == "nkl":
            loaded = load_sequence(out_path)
            assert len(loaded.current.features) >= 1

    # No matching PAM sites returns clean empty output + warnings
    out_empty = execute(InputModel(sequence="ATATATATATATATATATATATATATATAT"), SettingsModel(), ctx)
    assert out_empty.total_candidates_found == 0
    assert out_empty.candidates == []
    assert out_empty.best_candidate is None
    assert len(out_empty.warnings) >= 1
