# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Unit tests for the NuklAIn golden_gate Type IIS cloning tool."""

from __future__ import annotations

from pathlib import Path

import pytest

from nuklain.history.dag import checkout_state
from nuklain.model import Feature, SequenceRecord
from nuklain.model.intervals import CircularInterval, reverse_complement
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import BiologicalFailureError
from nuklain.registry.spec import ActionContext
from nuklain.tools.digest import InputModel as DigestIn
from nuklain.tools.digest import SettingsModel as DigestSet
from nuklain.tools.digest import execute as digest_exec
from nuklain.tools.golden_gate import (
    SPEC,
    GoldenGateFragmentSpec,
    InputModel,
    OutputModel,
    SettingsModel,
    execute,
)
from nuklain.tools.translate.codon_tables import get_genetic_code

_TYPE_IIS_SPECS: dict[str, tuple[str, int, int]] = {
    # enzyme -> (site, spacer_before_4nt_oh_on_plus, overhang_len)
    "BsaI": ("GGTCTC", 1, 4),
    "BsmBI": ("CGTCTC", 1, 4),
    "BbsI": ("GAAGAC", 2, 4),
    "SapI": ("GCTCTTC", 1, 3),
    "PaqCI": ("CACCTGC", 4, 4),
}


def _syn_dna(seed: int, length: int) -> str:
    """Generate deterministic ATGC sequence unlikely to introduce Type IIS motifs."""
    pattern = ("ATG", "CGA", "TTC", "GCA", "TAC", "GTA", "CTA", "AGC")
    raw = "".join(pattern[(seed + i) % len(pattern)] for i in range((length // 3) + 2))
    return raw[:length]


def _make_donor(
    enz: str,
    left_oh: str,
    insert_core: str,
    right_oh: str,
    *,
    construct_id: str,
    features: list[Feature] | None = None,
) -> SequenceRecord:
    """Build a circular donor plasmid with inward-facing Type IIS sites excising [left_oh + insert_core] (up to right_oh)."""
    site, spacer_len, _ = _TYPE_IIS_SPECS[enz]
    prefix = "TTTTAA" + site + ("A" * spacer_len)
    suffix = ("T" * spacer_len) + reverse_complement(site) + "CCCCCC"
    full_seq = prefix + left_oh + insert_core + right_oh + suffix
    offset = len(prefix)
    shifted_feats = [
        f.model_copy(update={"start": f.start + offset, "end": f.end + offset})
        for f in (features or [])
    ]
    return SequenceRecord.from_sequence(full_seq, id=construct_id, topology="circular", features=shifted_feats)


def _make_dest(enz: str, left_oh: str, backbone_core: str, right_oh: str, *, construct_id: str) -> SequenceRecord:
    """Build a circular Golden Gate destination plasmid releasing an internal dropout cassette."""
    site, spacer_len, _ = _TYPE_IIS_SPECS[enz]
    dropout = left_oh + ("T" * spacer_len) + reverse_complement(site) + "AATTCCGG" + site + ("A" * spacer_len) + right_oh
    full_seq = backbone_core + dropout
    return SequenceRecord.from_sequence(full_seq, id=construct_id, topology="circular")


@pytest.mark.parametrize("enzyme_name", ["BsaI", "BsmBI", "BbsI", "SapI", "PaqCI"])
def test_golden_gate_all_five_type_iis_enzymes_scar_free(enzyme_name: str) -> None:
    if enzyme_name == "SapI":
        oh_left, oh_right = "GGA", "ATG"
    else:
        oh_left, oh_right = "GGAG", "AATG"

    core_ins = _syn_dna(3, 36)
    core_vec = _syn_dna(7, 48)
    donor = _make_donor(
        enzyme_name,
        oh_left,
        core_ins,
        oh_right,
        construct_id=f"nkl_syn_donor_{enzyme_name}",
        features=[Feature(id="nkl_syn_part", start=len(oh_left), end=len(oh_left) + len(core_ins), strand=1, type="misc_feature", label="insert_core")],
    )
    dest = _make_dest(enzyme_name, oh_left, core_vec, oh_right, construct_id=f"nkl_syn_dest_{enzyme_name}")

    out = execute(
        InputModel(records=[donor, dest]),
        SettingsModel(enzyme=enzyme_name, min_fidelity=0.85),
        ActionContext(),
    )
    assert isinstance(out, OutputModel)
    assert out.topology == "circular"
    assert out.alternative_count == 1
    assert out.internal_sites == []
    assert out.overhangs == [oh_right, oh_left] or out.overhangs == [oh_left, oh_right]
    expected_seq = oh_left + core_ins + oh_right + core_vec
    assert out.length_bp == len(expected_seq)
    assert out.record.sequence_str() in expected_seq * 2
    assert out.fidelity_score >= 0.85
    assert out.record.history[-1].tool == "golden_gate"
    assert out.record.history[-1].timestamp_utc is None
    assert len(out.record.history[-1].parents) == 2
    assert checkout_state(out.record, out.record.history[-1].parents[0]).sequence_str() == donor.sequence_str()


def test_golden_gate_multipart_moclo_and_ytk_standards() -> None:
    # Assemble 4-part MoClo L0 transcription unit: Promoter (GGAG->TACT), CDS (TACT->AATG), Term (AATG->GCTT), Backbone (GCTT->GGAG)
    # Wait: use standard MoClo Promoter+UTR5 (GGAG->AATG), CDS (AATG->GCTT), Term (GCTT->CGCT), Backbone (CGCT->GGAG)
    p_prom = _make_donor("BsaI", "GGAG", _syn_dna(1, 24), "AATG", construct_id="nkl_syn_prom")
    p_cds = _make_donor("BsaI", "AATG", _syn_dna(2, 33), "GCTT", construct_id="nkl_syn_cds")
    p_term = _make_donor("BsaI", "GCTT", _syn_dna(3, 21), "CGCT", construct_id="nkl_syn_term")
    p_dest = _make_dest("BsaI", "GGAG", _syn_dna(4, 42), "CGCT", construct_id="nkl_syn_bb")

    out = execute(
        InputModel(records=[p_dest, p_term, p_prom, p_cds]),
        SettingsModel(enzyme="BsaI", standard="moclo_l0", min_fidelity=0.85),
        ActionContext(),
    )
    assert out.standard == "moclo_l0"
    assert out.standard_valid is True
    assert out.fidelity_score >= 0.85
    assert len(out.junctions) == 4

    # Scrambled/non-standard overhang or wrong enzyme violates standard grammar.
    with pytest.raises(BiologicalFailureError, match="requires enzyme 'BbsI'"):
        execute(
            InputModel(records=[p_dest, p_prom, p_cds, p_term]),
            SettingsModel(enzyme="BsaI", standard="moclo_l1", min_fidelity=0.85),
            ActionContext(),
        )

    bad_oh = _make_donor("BsaI", "GGAG", _syn_dna(5, 24), "TCAA", construct_id="nkl_syn_bad_oh")
    bad_dest = _make_dest("BsaI", "GGAG", _syn_dna(6, 36), "TCAA", construct_id="nkl_syn_bad_dest")
    with pytest.raises(BiologicalFailureError, match="violate cloning standard 'moclo_l0' syntax"):
        execute(
            InputModel(records=[bad_oh, bad_dest]),
            SettingsModel(enzyme="BsaI", standard="moclo_l0", min_fidelity=0.85),
            ActionContext(),
        )

    # Valid YTK L0 5-part construct: ConL(CCCT->AACG), Prom(AACG->TATG), CDS(TATG->ATCC), Term(ATCC->GCTG), BB(GCTG->CCCT)
    ytk_p1 = _make_donor("BsaI", "CCCT", _syn_dna(10, 21), "AACG", construct_id="nkl_syn_ytk1")
    ytk_p2 = _make_donor("BsaI", "AACG", _syn_dna(11, 21), "TATG", construct_id="nkl_syn_ytk2")
    ytk_p3 = _make_donor("BsaI", "TATG", _syn_dna(12, 24), "ATCC", construct_id="nkl_syn_ytk3")
    ytk_p4 = _make_donor("BsaI", "ATCC", _syn_dna(13, 21), "GCTG", construct_id="nkl_syn_ytk4")
    ytk_bb = _make_dest("BsaI", "CCCT", _syn_dna(14, 36), "GCTG", construct_id="nkl_syn_ytk_bb")
    ytk_out = execute(
        InputModel(records=[ytk_p1, ytk_p2, ytk_p3, ytk_p4, ytk_bb]),
        SettingsModel(enzyme="BsaI", standard="ytk_l0", min_fidelity=0.85),
        ActionContext(),
    )
    assert ytk_out.standard_valid is True
    assert ytk_out.fidelity_score >= 0.85


def test_golden_gate_fidelity_rejects_mismatched_and_palindromic_overhangs() -> None:
    # GGAG vs GGAA: strong Pryor G:T wobble collision -> fidelity_score < 0.85
    p1 = _make_donor("BsaI", "GGAG", _syn_dna(20, 24), "GGAA", construct_id="nkl_syn_col1")
    p2 = _make_dest("BsaI", "GGAG", _syn_dna(21, 36), "GGAA", construct_id="nkl_syn_col2")

    with pytest.raises(BiologicalFailureError, match="below min_fidelity"):
        execute(
            InputModel(records=[p1, p2]),
            SettingsModel(enzyme="BsaI", min_fidelity=0.85, fidelity_dataset="pryor_2020_bsai"),
            ActionContext(),
        )

    relaxed = execute(
        InputModel(records=[p1, p2]),
        SettingsModel(enzyme="BsaI", min_fidelity=0.30, fidelity_dataset="pryor_2020_bsai"),
        ActionContext(),
    )
    assert relaxed.fidelity_score < 0.85

    # Self-complementary palindrome GATC loses directionality -> fails min_fidelity=0.85
    pal1 = _make_donor("BsaI", "GATC", _syn_dna(22, 24), "AATG", construct_id="nkl_syn_pal1")
    pal2 = _make_dest("BsaI", "GATC", _syn_dna(23, 36), "AATG", construct_id="nkl_syn_pal2")
    with pytest.raises(BiologicalFailureError, match="below min_fidelity"):
        execute(
            InputModel(records=[pal1, pal2]),
            SettingsModel(enzyme="BsaI", min_fidelity=0.85),
            ActionContext(),
        )


def test_golden_gate_internal_site_domestication_both_strands() -> None:
    # CDS on +1 strand containing internal BsaI site GGTCTC: "ATG GGT CTC GCT TAA" -> Glu/Gly-Leu -> GGT->GGA or CTC->CTT
    cds_plus = "ATGGGTCTCGCTTAA"
    # CDS on -1 strand: reverse_complement("ATG GAA GGT CTC GCT TAA") puts GAGACC on top strand inside reverse CDS!
    cds_minus_coding = "ATGGAAGGTCTCGCTTAA"
    cds_minus_top = reverse_complement(cds_minus_coding)

    donor_seq_parts = "TTAC" + cds_plus + "AA" + cds_minus_top
    donor = _make_donor(
        "BsaI",
        "GGAG",
        donor_seq_parts,
        "AATG",
        construct_id="nkl_syn_undom",
        features=[
            Feature(id="nkl_syn_cds_pos", start=4 + 4, end=4 + 4 + len(cds_plus), strand=1, type="CDS", label="pos_cds"),
            Feature(
                id="nkl_syn_cds_neg",
                start=4 + 4 + len(cds_plus) + 2,
                end=4 + 4 + len(cds_plus) + 2 + len(cds_minus_top),
                strand=-1,
                type="CDS",
                label="neg_cds",
            ),
        ],
    )
    dest = _make_dest("BsaI", "GGAG", _syn_dna(30, 42), "AATG", construct_id="nkl_syn_dom_dest")

    out = execute(
        InputModel(records=[donor, dest]),
        SettingsModel(enzyme="BsaI", suggest_domestication=True, require_domesticated=False, min_fidelity=0.85),
        ActionContext(),
    )
    assert len(out.internal_sites) == 2
    assert len(out.domestication_suggestions) == 2
    assert all(s.in_cds and s.silent for s in out.domestication_suggestions)

    # Applying the proposed point mutations removes all internal BsaI sites while translating identically.
    table = get_genetic_code(1)
    chars = list(out.record.sequence_str())
    for sug in out.domestication_suggestions:
        assert chars[sug.genomic_position] == sug.original_base
        chars[sug.genomic_position] = sug.mutated_base

    mutated_seq = "".join(chars)
    for cds_feat in out.record.current.features:
        if cds_feat.type == "CDS":
            orig_cds = CircularInterval(start=cds_feat.start, end=cds_feat.end, strand=cds_feat.strand).extract(
                out.record.sequence_str(), out.topology, orient_by_strand=True
            )
            new_cds = CircularInterval(start=cds_feat.start, end=cds_feat.end, strand=cds_feat.strand).extract(
                mutated_seq, out.topology, orient_by_strand=True
            )
            orig_prot = "".join(table.translate_codon(orig_cds[i : i + 3]) for i in range(0, len(orig_cds) - 2, 3))
            new_prot = "".join(table.translate_codon(new_cds[i : i + 3]) for i in range(0, len(new_cds) - 2, 3))
            assert orig_prot == new_prot

    with pytest.raises(BiologicalFailureError, match="undomesticated internal BsaI site"):
        execute(
            InputModel(records=[donor, dest]),
            SettingsModel(enzyme="BsaI", require_domesticated=True),
            ActionContext(),
        )


def test_golden_gate_flipped_part_precut_digest_and_methylation(tmp_path: Path) -> None:
    donor = _make_donor(
        "BsaI",
        "GGAG",
        _syn_dna(40, 27),
        "AATG",
        construct_id="nkl_syn_flip_donor",
        features=[Feature(id="nkl_syn_f_flip", start=4, end=31, strand=1, type="misc_feature", label="flip_part")],
    )
    # Flip the donor insert cassette by using pre-cut reverse-complemented DigestFragment OR inverted dest sites.
    dig = digest_exec(DigestIn(record=donor, enzymes=["BsaI"]), DigestSet(), ActionContext())
    excised = [f for f in dig.fragments if "GGTCTC" not in f.record.sequence_str() and "GAGACC" not in f.record.sequence_str()][0]
    flipped_dest = _make_dest("BsaI", "CATT", _syn_dna(41, 36), "CTCC", construct_id="nkl_syn_flip_dest")

    out = execute(
        InputModel(
            fragments=[
                GoldenGateFragmentSpec.model_validate(flipped_dest),
                GoldenGateFragmentSpec.model_validate(excised),
            ]
        ),
        SettingsModel(enzyme="BsaI", allow_flip=True, min_fidelity=0.85),
        ActionContext(),
    )
    assert out.orientations == [1, -1]
    mapped = [f for f in out.record.current.features if f.label == "flip_part"][0]
    assert mapped.strand == -1

    # CpG methylation blocks BsaI cutting when cpg=True on CGTCTC? Wait: BsaI CCGG/CG overlaps GGTCTCG -> site + G forms CpG.
    cpg_donor = SequenceRecord.from_sequence(
        "AAAAAGGTCTCGGGAG" + _syn_dna(42, 24) + "AATGAGAGACCCCTTTT",
        id="nkl_syn_cpg",
        topology="circular",
    )
    with pytest.raises(BiologicalFailureError):
        execute(
            InputModel(records=[cpg_donor, _make_dest("BsaI", "GGAG", _syn_dna(43, 30), "AATG", construct_id="nkl_syn_cpg_dest")]),
            SettingsModel(enzyme="BsaI", methylation_state={"dam": True, "dcm": True, "cpg": True}),
            ActionContext(),
        )

    # Save and verify registry registration + disjoint schema contract.
    out_file = tmp_path / "gg_out.nkl"
    save_out = execute(
        InputModel(records=[donor, _make_dest("BsaI", "GGAG", _syn_dna(44, 36), "AATG", construct_id="nkl_syn_save_dest")], output_path=out_file),
        SettingsModel(enzyme="BsaI"),
        ActionContext(workspace_root=tmp_path),
    )
    assert save_out.output_path == out_file and out_file.exists()
    assert set(InputModel.model_fields).isdisjoint(set(SettingsModel.model_fields))
    reg = ToolRegistry.discover()
    assert reg.get("golden_gate").manifest.cli_name == SPEC.manifest.cli_name
