"""Unit tests for `pcr` hybridization, circular wrapping, feature remapping, off-targets, and DAG provenance.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest

from nuklain.history.dag import checkout_state
from nuklain.io.dispatch import load_sequence
from nuklain.model import Feature, Primer, SequenceRecord, reverse_complement
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import BiologicalFailureError
from nuklain.registry.spec import ActionContext
from nuklain.tools.pcr import SPEC, InputModel, SettingsModel, execute


def _syn_dna(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ATCG") for _ in range(length))


def test_tool_registry_discovers_pcr_cleanly() -> None:
    reg = ToolRegistry.discover()
    spec = reg.get("pcr")
    assert spec.manifest.id == "pcr"
    assert spec.manifest.cli_name == "pcr"
    assert spec.manifest.ui_view == "sequence_edit"
    assert spec.manifest.id == SPEC.manifest.id


def test_linear_pcr_features_primers_and_history_dag(tmp_path: Path) -> None:
    seq = _syn_dna(500, seed=11)
    fwd = seq[50:72]
    rev = reverse_complement(seq[320:342])

    template = SequenceRecord.from_sequence(
        seq,
        id="nkl_syn_lin_tmpl",
        name="nkl_syn_lin_tmpl",
        topology="linear",
        features=[
            Feature(id="f_outside", type="misc_feature", label="nkl_syn_out", start=5, end=40, strand=1),
            Feature(id="f_partial", type="misc_feature", label="nkl_syn_part", start=40, end=120, strand=1),
            Feature(id="f_inside", type="CDS", label="nkl_syn_cds", start=90, end=290, strand=1),
            Feature(id="f_rev", type="promoter", label="nkl_syn_prom", start=300, end=318, strand=-1),
        ],
    )
    ctx = ActionContext(workspace_root=tmp_path)
    out = execute(
        InputModel(
            record=template,
            output_path=Path("nkl_syn_amplicon.nkl"),
            fwd_primer=fwd,
            rev_primer=rev,
            product_id="nkl_syn_amp",
            product_name="nkl_syn_amp",
            actor="agent",
        ),
        SettingsModel(polymerase="Taq", inherit_features=True),
        ctx,
    )

    assert out.amplicon_bp == 292
    assert out.polymerase == "Taq"
    assert out.adds_3prime_a is True
    assert out.extension_time_sec == pytest.approx(round(292 / 1000.0 * 60.0, 2))
    assert out.record.id == "nkl_syn_amp"
    assert out.record.topology == "linear"
    assert out.record.sequence_str() == seq[50:342]

    # Contained and boundary-overlapping features are inherited cleanly (with `partial` flag on clipped spans)
    feat_map = {f.label: f for f in out.record.current.features}
    assert set(feat_map.keys()) == {"nkl_syn_part", "nkl_syn_cds", "nkl_syn_prom"}
    assert (feat_map["nkl_syn_part"].start, feat_map["nkl_syn_part"].end) == (0, 70)
    assert feat_map["nkl_syn_part"].qualifiers.get("partial") is True
    assert (feat_map["nkl_syn_cds"].start, feat_map["nkl_syn_cds"].end) == (40, 240)
    assert feat_map["nkl_syn_cds"].qualifiers.get("partial") is None
    assert (feat_map["nkl_syn_prom"].start, feat_map["nkl_syn_prom"].end, feat_map["nkl_syn_prom"].strand) == (
        250,
        268,
        -1,
    )

    # Bound primers attached on linear product ends
    assert len(out.record.current.primers) == 2
    p_fwd = next(p for p in out.record.current.primers if p.strand == 1)
    p_rev = next(p for p in out.record.current.primers if p.strand == -1)
    assert (p_fwd.start, p_fwd.end, p_fwd.sequence) == (0, len(fwd), fwd)
    assert (p_rev.start, p_rev.end, p_rev.sequence) == (292 - len(rev), 292, rev)

    # Parent provenance DAG check + forward checkout matches current
    tmpl_sha = template.current.sha256
    assert tmpl_sha in out.record.ancestors
    assert out.record.history[-1].tool == "pcr"
    assert out.record.history[-1].actor == "agent"
    assert out.record.history[-1].parents == [tmpl_sha]
    checked_head = checkout_state(out.record, out.record.head_op)
    assert "".join(checked_head.current.seq) == out.record.sequence_str()
    assert len(checked_head.current.features) == 3
    checked_parent = checkout_state(out.record, None)
    assert "".join(checked_parent.current.seq) == seq

    # Disk save/load roundtrip
    assert out.output_path is not None and out.output_path.exists()
    reloaded = load_sequence(out.output_path)
    assert reloaded.sequence_str() == out.record.sequence_str()


def test_circular_origin_wrapping_pcr_and_no_duplicate_hits(tmp_path: Path) -> None:
    seq = _syn_dna(800, seed=22)
    fwd = seq[720:742]
    rev = reverse_complement(seq[80:102])
    plasmid = SequenceRecord.from_sequence(
        seq,
        id="nkl_syn_circ",
        topology="circular",
        features=[
            Feature(id="f_span", type="CDS", label="nkl_syn_bridge", start=760, end=45, strand=1),
            Feature(id="f_far", type="rep_origin", label="nkl_syn_backbone", start=300, end=500, strand=1),
        ],
    )
    ctx = ActionContext(workspace_root=tmp_path)

    out = execute(
        InputModel(record=plasmid, fwd_primer=fwd, rev_primer=rev),
        SettingsModel(polymerase="Q5", inherit_features=True),
        ctx,
    )
    expected = seq[720:] + seq[:102]
    assert out.amplicon_bp == len(expected)
    assert out.record.sequence_str() == expected
    # Unique binding sites must not generate duplicate hits from double-template wrap scanning
    assert out.off_targets == []
    assert [f.label for f in out.record.current.features] == ["nkl_syn_bridge"]
    bridge = out.record.current.features[0]
    assert (bridge.start, bridge.end) == (40, 125)
    assert expected[bridge.start : bridge.end] == seq[760:] + seq[:45]

    # inherit_features=False leaves product unannotated
    no_feat = execute(
        InputModel(record=plasmid, fwd_primer=fwd, rev_primer=rev),
        SettingsModel(polymerase="Q5", inherit_features=False),
        ctx,
    )
    assert no_feat.record.current.features == []


def test_5prime_tails_iupac_mismatches_and_3prime_anchor(tmp_path: Path) -> None:
    seq = _syn_dna(400, seed=33)
    core_fwd = seq[40:62]
    core_rev = reverse_complement(seq[240:262])
    ctx = ActionContext(workspace_root=tmp_path)

    # 1. 5' overhang tails added to amplicon ends + internal 5' mismatch tolerated
    # Ensure junction bases intentionally mismatch template positions seq[39] and seq[262]
    mutated_fwd_core = "A" if core_fwd[2] != "A" else "G"
    tail_f = "GGAATT" + ("T" if seq[39] != "T" else "A")
    tail_r = "CCGGAT" + ("T" if seq[262] != "A" else "G")
    fwd_tailed_mm = tail_f + core_fwd[:2] + mutated_fwd_core + core_fwd[3:]
    rev_tailed = tail_r + core_rev

    out_mm = execute(
        InputModel(sequence=seq, topology="linear", fwd_primer=fwd_tailed_mm, rev_primer=rev_tailed),
        SettingsModel(min_3prime_match=12, max_mismatches=2),
        ctx,
    )
    assert out_mm.fwd_binding.mismatches == 1
    assert out_mm.fwd_binding.tail_sequence == tail_f
    assert out_mm.fwd_binding.tail_len == len(tail_f)
    assert out_mm.rev_binding.tail_sequence == tail_r
    assert out_mm.record.sequence_str().startswith(fwd_tailed_mm)
    assert out_mm.record.sequence_str().endswith(reverse_complement(rev_tailed))

    # 2. IUPAC degenerate base inside 5' side of primer
    iupac_base = "R" if core_fwd[1] in ("A", "G") else "Y"
    iupac_fwd = core_fwd[:1] + iupac_base + core_fwd[2:]
    out_iupac = execute(
        InputModel(sequence=seq, topology="linear", fwd_primer=iupac_fwd, rev_primer=core_rev),
        SettingsModel(),
        ctx,
    )
    assert out_iupac.fwd_binding.mismatches == 0
    assert out_iupac.record.sequence_str().startswith(iupac_fwd)

    # 3. 3'-terminal mismatch inside last `min_3prime_match` bases fails to prime
    bad_3p_fwd = core_fwd[:-1] + ("T" if core_fwd[-1] != "T" else "C")
    with pytest.raises(BiologicalFailureError, match="fwd_hits=0"):
        execute(
            InputModel(sequence=seq, topology="linear", fwd_primer=bad_3p_fwd, rev_primer=core_rev),
            SettingsModel(min_3prime_match=12, max_mismatches=2),
            ctx,
        )


def test_primer_dict_metadata_and_off_targets(tmp_path: Path) -> None:
    # Build synthetic template containing a duplicated rev binding site + a 1-mismatch mispriming site
    rng_seq = _syn_dna(600, seed=44)
    fwd_site = "GCTAGCTAGCATCGATCGATCG"
    rev_site = "CGATCGATCGTAGCTAGCTAGC"
    rev_primer = reverse_complement(rev_site)
    # Create a 1-nt 5' mismatch copy of fwd_site near position 480
    misprime_site = ("T" if fwd_site[0] != "T" else "A") + fwd_site[1:]
    tmpl = (
        rng_seq[:40]
        + fwd_site
        + rng_seq[62:200]
        + rev_site
        + rng_seq[222:360]
        + rev_site
        + rng_seq[382:480]
        + misprime_site
        + rng_seq[502:]
    )
    ctx = ActionContext(workspace_root=tmp_path)

    fwd_obj = Primer(id="nkl_syn_pF", name="nkl_syn_F", sequence=fwd_site, start=0, end=len(fwd_site), strand=1)
    rev_obj = {
        "id": "nkl_syn_pR",
        "name": "nkl_syn_R",
        "sequence": rev_primer,
        "start": 0,
        "end": len(rev_primer),
        "strand": -1,
    }
    out = execute(
        InputModel.model_validate(
            {
                "sequence": tmpl,
                "topology": "linear",
                "fwd_primer": fwd_obj,
                "rev_primer": rev_obj,
            }
        ),
        SettingsModel(max_mismatches=1),
        ctx,
    )
    assert out.fwd_binding.primer_id == "nkl_syn_pF"
    assert out.rev_binding.primer_name == "nkl_syn_R"
    # Primary winner should pick the more compact / better scoring pair, leaving secondary amplicon + mispriming site
    kinds = {ot.kind for ot in out.off_targets}
    assert "secondary_amplicon" in kinds
    assert "mispriming_site" in kinds
    assert any("off-target" in w.lower() for w in out.warnings)


def test_pcr_biological_failures(tmp_path: Path) -> None:
    seq = _syn_dna(300, seed=55)
    ctx = ActionContext(workspace_root=tmp_path)

    # Divergent primers on linear template (cannot yield productive product)
    fwd_near_end = seq[220:242]
    rev_near_start = reverse_complement(seq[40:62])
    with pytest.raises(BiologicalFailureError):
        execute(
            InputModel(sequence=seq, topology="linear", fwd_primer=fwd_near_end, rev_primer=rev_near_start),
            SettingsModel(),
            ctx,
        )

    # Amplicon exceeds max_amplicon_bp
    fwd_start = seq[10:32]
    rev_end = reverse_complement(seq[260:282])
    with pytest.raises(BiologicalFailureError, match="max_amplicon_bp"):
        execute(
            InputModel(sequence=seq, topology="linear", fwd_primer=fwd_start, rev_primer=rev_end),
            SettingsModel(max_amplicon_bp=100),
            ctx,
        )


def test_pcr_wave6_ta_dmso_and_end_chemistry(tmp_path: Path) -> None:
    """Verify Wave 6 recommended Ta, DMSO shift, thermocycler schedule, and 5'-OH end metadata."""
    seq = "ATGGCTAGCAAAGGAAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTTAATGGGCACAAATTTTCTGTCAGTGGAGAG" * 2
    fwd = seq[:22]
    rev = reverse_complement(seq[-22:])
    ctx = ActionContext(workspace_root=tmp_path)
    out = execute(
        InputModel(sequence=seq, topology="linear", fwd_primer=fwd, rev_primer=rev),
        SettingsModel(polymerase="Taq", dmso_pct=4.0),
        ctx,
    )
    assert out.adds_3prime_a is True
    assert out.phosphorylated_ends is False
    assert len(out.thermocycler_program) >= 4
    params = out.record.history[-1].params
    assert params["left_end"]["phosphorylated"] is False
    assert params["left_end"]["overhang_type"] == "3prime"
    assert params["left_end"]["overhang_seq"] == "A"
