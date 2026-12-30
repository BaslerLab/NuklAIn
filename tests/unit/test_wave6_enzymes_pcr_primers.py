"""Wave 6 unit and integration tests for enzymes, PCR end physics, primers v2, SOE-PCR, Gibson v2, ligation, and silent domestication.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import csv
from pathlib import Path

import Bio.Restriction as Restriction
import pytest
from nuklain.model import Feature, SequenceRecord
from nuklain.registry.recorder import BiologicalFailureError
from nuklain.registry.spec import ActionContext
from nuklain.tools.digest import InputModel as DigestInput
from nuklain.tools.digest import SettingsModel as DigestSettings
from nuklain.tools.digest import execute as run_digest
from nuklain.tools.digest.enzymes import get_merged_rebase_catalog
from nuklain.tools.enzyme_info import InputModel as EnzymeInfoInput
from nuklain.tools.enzyme_info import SettingsModel as EnzymeInfoSettings
from nuklain.tools.enzyme_info import execute as run_enzyme_info
from nuklain.tools.gibson import GibsonFragmentSpec
from nuklain.tools.gibson import InputModel as GibsonInput
from nuklain.tools.gibson import SettingsModel as GibsonSettings
from nuklain.tools.gibson import execute as run_gibson
from nuklain.tools.ligation import InputModel as LigationInput
from nuklain.tools.ligation import SettingsModel as LigationSettings
from nuklain.tools.ligation import execute as run_ligation
from nuklain.tools.pcr import InputModel as PcrInput
from nuklain.tools.pcr import SettingsModel as PcrSettings
from nuklain.tools.pcr import execute as run_pcr
from nuklain.tools.primer_design import InputModel as PrimerDesignInput
from nuklain.tools.primer_design import SettingsModel as PrimerDesignSettings
from nuklain.tools.primer_design import execute as run_primer_design
from nuklain.tools.seq_edit import InputModel as SeqEditInput
from nuklain.tools.seq_edit import SettingsModel as SeqEditSettings
from nuklain.tools.seq_edit import execute as run_seq_edit
from nuklain.tools.soe_pcr import InputModel as SoeInput
from nuklain.tools.soe_pcr import SettingsModel as SoeSettings
from nuklain.tools.soe_pcr import SoeFragmentSpec
from nuklain.tools.soe_pcr import execute as run_soe_pcr
from nuklain.tools.translate.codon_tables import get_genetic_code

_REPO_ROOT = Path(__file__).resolve().parents[2]


def _ctx(tmp_path: Path | None = None) -> ActionContext:
    return ActionContext(workspace_root=tmp_path or _REPO_ROOT)


def _translate(seq: str) -> str:
    gc = get_genetic_code(1)
    return "".join(gc.translate_codon(seq[i : i + 3]) for i in range(0, len(seq) - 2, 3))


# Modular synthetic building blocks (no biological repetition)
_PART_ALPHA = (
    "ATGTCTAAAGGCGAAGAACTGTTCACCGGCGTGGTGCCGATTCTGGTGGAACTGGATGGT"
    "GACGTGAACGGCCACAAATTTTCTGTTTCTGGCGAAGGTGAAGGCGATGCGACCTACGGC"
    "AAACTGACCCTGAAATTTATCTGCACCACCGGCAAACTGCCGGTGCCGTGGCCGACCCTG"
    "GTGACCACCCTGACCTACGGCGTGCAGTGTTTTAGCCGCTATCCGGATCATATGAAACAG"
)
_PART_BETA = (
    "ATGGGCAAACCGATCCTGGCCATCGGCTTTGAAACCGATAGCGAAAGCCTGCGCGCGGCG"
    "ATTGCGGAATTTCAGAACGGCGTGGATCAGGTTACCCCGCTGGATCAGCTGTGGAGCCTG"
    "TTTCAGGATCATGGTCCGATTCATTATGTTCTGACCACCAGCGAAAACGAACCGAAAGGC"
    "AAACAGCATGATTTCTTTAAGTCTGCGTGATGACTACAAAGACGATGACGATAAATAA"
)


def _make_synthetic_reporter() -> SequenceRecord:
    """Create synthetic pSynReporter construct carrying sfGFP CDS and KanR-like marker."""
    up = "CGTATAGGATCCGTCGACGAATTCGTACGTCAGTCCGATACGTACGTAGCTAGCTA"
    cds = _PART_ALPHA + _PART_BETA[:-3] + "TAA"
    mid = "TTAAATCGATCGATGCAGTCCTGCAGGGGTACCGATCGATCATATGGGTACCC"
    # Second CDS without duplicate EcoRI/BsaI so EcoRI stays a unique cutter in `up`
    cds2_rev = "TTACTGCAGACCATTGTCATGCCGGCGAATACGGACACTGATCATGCTACTGGCCAT"
    seq = up + cds + mid + cds2_rev + "GCGGCCGCCGTACGATAGTCAG"
    return SequenceRecord.from_sequence(
        seq,
        id="pSynReporter",
        topology="circular",
        features=[
            Feature(
                id="sfGFP",
                type="CDS",
                label="sfGFP",
                start=len(up),
                end=len(up) + len(cds),
                strand=1,
            )
        ],
    )


def test_rebase_merged_catalog_and_bio_restriction_parity() -> None:
    """Merged REBASE catalog preserves exact cut offsets for all Bio.Restriction.CommOnly entries."""
    catalog = get_merged_rebase_catalog(preset="all")
    by_name = {entry["name"]: entry for entry in catalog}
    assert len(catalog) >= 500

    # Verify curated commercial enrichments
    assert by_name["NdeI"]["min_5prime_flank_bp"] == 7
    assert len(by_name["NdeI"]["recommended_clamp_seq"]) >= 7
    assert by_name["NotI"]["min_5prime_flank_bp"] == 8
    assert by_name["BsaI"]["is_type_iis"] is True
    assert "BglII" in by_name["BamHI"]["compatible_cohesive_enzymes"]

    # Parity across all Bio.Restriction.CommOnly enzymes
    checked = 0
    for enz in Restriction.CommOnly:
        ename = str(enz)
        if ename not in by_name:
            continue
        item = by_name[ename]
        assert item["site"].upper() == str(enz.site).upper()
        if enz.fst5 is not None and enz.ovhg is not None:
            assert item["cut_top"] == int(enz.fst5)
            assert item["cut_bottom"] == int(enz.fst5 - enz.ovhg)
        checked += 1
    assert checked >= 500


def test_enzyme_info_actions_end_to_end(tmp_path: Path) -> None:
    """Test lookup, motif search, compatible_ends, isoschizomers, non/unique_cutters, flank_check."""
    ctx = _ctx()

    # 1. Batch lookup & search_motif (scar GGATCT -> BamHI + BglII overhang GATC)
    lk = run_enzyme_info(EnzymeInfoInput(action="lookup", enzymes=["NdeI", "BsaI"]), EnzymeInfoSettings(), ctx)
    assert [e.name for e in lk.enzymes] == ["NdeI", "BsaI"]

    sm = run_enzyme_info(EnzymeInfoInput(action="search_motif", overhang="GATC"), EnzymeInfoSettings(), ctx)
    names = {e.name for e in sm.enzymes}
    assert {"BamHI", "BglII", "BclI"} <= names

    # 2. Compatible ends & hybrid scar detection
    comp = run_enzyme_info(
        EnzymeInfoInput(action="compatible_ends", enzyme="BamHI"),
        EnzymeInfoSettings(common_only=True),
        ctx,
    )
    bgl = next(m for m in comp.compatible_matches if m.enzyme == "BglII")
    assert bgl.overhang_seq == "GATC"
    assert bgl.destroys_query_site is True
    assert bgl.destroys_partner_site is True
    assert bgl.hybrid_scar in {"GGATCT", "AGATCC"}

    # 3. Isoschizomers (BsaI -> Eco31I / Bso31I)
    iso = run_enzyme_info(EnzymeInfoInput(action="isoschizomers", enzyme="BsaI"), EnzymeInfoSettings(), ctx)
    assert any(item.name == "Eco31I" for item in iso.isoschizomers)

    # 4. Unique & non-cutters on pSynReporter (and save optional JSON)
    rec = _make_synthetic_reporter()
    json_out = tmp_path / "unique.json"
    uniq = run_enzyme_info(
        EnzymeInfoInput(action="unique_cutters", record=rec, outside_cds_only=True, output_path=json_out),
        EnzymeInfoSettings(common_only=True),
        _ctx(tmp_path),
    )
    assert json_out.exists()
    assert all(e.cut_count == 1 for e in uniq.enzymes)
    assert any(e.name == "EcoRI" for e in uniq.enzymes)

    non_cut = run_enzyme_info(
        EnzymeInfoInput(action="non_cutters", record=rec),
        EnzymeInfoSettings(common_only=True),
        ctx,
    )
    assert all(e.cut_count == 0 for e in non_cut.enzymes)

    # 5. Terminal flank checks (unpadded 2 bp NdeI fails vs 8 bp passes)
    flank_fail = run_enzyme_info(
        EnzymeInfoInput(action="flank_check", enzyme="NdeI", sequence="ATCATATGGGGCCC"),
        EnzymeInfoSettings(),
        ctx,
    )
    assert flank_fail.flank_checks and flank_fail.flank_checks[0].passed is False

    flank_pass = run_enzyme_info(
        EnzymeInfoInput(action="flank_check", enzyme="NdeI", sequence="GCGATCGCATATGCCCCCCCTCGAG"),
        EnzymeInfoSettings(),
        ctx,
    )
    assert flank_pass.flank_checks and flank_pass.flank_checks[0].passed is True


def test_pcr_end_physics_ta_dmso_and_ligation_rejection(tmp_path: Path) -> None:
    """Verify polymerase Ta/DMSO rules, 5'-OH amplicon physics, rSAP vector failure, and DpnI advisory."""
    ctx = _ctx()
    reporter = _make_synthetic_reporter()

    # Design PCR insert flanked by EcoRI (5' clamp + GAATTC) and BamHI (5' clamp + GGATCC)
    fwd_p = "CGCGAATTC" + _PART_ALPHA[:20]
    rev_p = "CGCGGATCC" + "TTA" + "TTTATCGTCATCGTCTTTG"  # rc end of _PART_BETA

    # Q5 PCR: blunt, 5'-OH default, recommended_ta_c = min(Tm)+3 cap 72
    q5_res = run_pcr(
        PcrInput(record=reporter, fwd_primer=fwd_p, rev_primer=rev_p),
        PcrSettings(polymerase="Q5", dmso_pct=0.0, cycles=30),
        ctx,
    )
    assert q5_res.adds_3prime_a is False
    assert q5_res.phosphorylated_ends is False
    assert q5_res.thermocycler_program and len(q5_res.thermocycler_program) >= 4
    expected_q5_ta = round(min(72.0, min(q5_res.fwd_binding.tm, q5_res.rev_binding.tm) + 3.0), 2)
    assert q5_res.recommended_ta_c == expected_q5_ta

    # History node carries structured left_end/right_end with 5'-OH and blunt overhang
    pcr_params = q5_res.record.history[-1].params
    assert pcr_params["left_end"]["phosphorylated"] is False
    assert pcr_params["left_end"]["overhang_type"] == "blunt"
    assert pcr_params["right_end"]["phosphorylated"] is False

    # DMSO lowers annealing temperature and too-low manual Ta fails tm_tolerance_c
    ta_dmso = run_pcr(
        PcrInput(record=reporter, fwd_primer=fwd_p, rev_primer=rev_p),
        PcrSettings(polymerase="Q5", dmso_pct=5.0, annealing_temp_c=42.0, tm_tolerance_c=5.0),
        ctx,
    )
    assert ta_dmso.effective_ta_c == 42.0
    assert ta_dmso.ta_within_tolerance is False
    assert any("recommended Ta" in w for w in ta_dmso.warnings)

    # Taq PCR adds 3'-A overhang & uses lower_tm - 5
    taq_res = run_pcr(
        PcrInput(record=reporter, fwd_primer=fwd_p, rev_primer=rev_p),
        PcrSettings(polymerase="Taq"),
        ctx,
    )
    assert taq_res.adds_3prime_a is True
    assert taq_res.record.history[-1].params["left_end"]["overhang_type"] == "3prime"
    assert taq_res.record.history[-1].params["left_end"]["overhang_seq"] == "A"

    # Digest Q5 blunt amplicon? Wait - first test blunt PCR amplicon (5'-OH) + rSAP-dephosphorylated blunt vector -> REJECTED!
    blunt_vec = SequenceRecord.from_sequence(
        "AAAAAAAGCCCGGGTTTTTTT" + _PART_ALPHA[:40] + "GCCCGGG",
        id="pBluntVec",
        topology="circular",
    )
    vec_dig = run_digest(
        DigestInput(record=blunt_vec, enzymes=["SmaI"]),
        DigestSettings(dephosphorylate=True),
        ctx,
    )
    vec_frag = max(vec_dig.fragments, key=lambda f: f.length).record

    with pytest.raises(BiologicalFailureError) as exc_info:
        run_ligation(
            LigationInput(records=[vec_frag, q5_res.record]),
            LigationSettings(circular_only=True, allow_blunt=True),
            ctx,
        )
    assert "5'-OH" in str(exc_info.value) and "T4 PNK" in str(exc_info.value)

    # With phosphorylate_primers=True, blunt ligation with rSAP vector succeeds with nick + DpnI advisory
    q5_phos = run_pcr(
        PcrInput(record=reporter, fwd_primer=fwd_p, rev_primer=rev_p),
        PcrSettings(polymerase="Q5", phosphorylate_primers=True),
        ctx,
    )
    assert q5_phos.phosphorylated_ends is True
    lig_ok = run_ligation(
        LigationInput(records=[vec_frag, q5_phos.record]),
        LigationSettings(circular_only=True, allow_blunt=True),
        ctx,
    )
    assert lig_ok.topology == "circular"
    assert any(j.nicked for j in lig_ok.junctions)
    assert any("DpnI cleanup advisory" in w for w in lig_ok.warnings)


def test_ndei_flank_warning_vs_clamped_primer_design_pass() -> None:
    """Unpadded NdeI amplicon triggers digest short-flank warning; primer_design fwd_enzyme/rev_enzyme passes cleanly."""
    ctx = _ctx()
    reporter = _make_synthetic_reporter()

    # 1. Unpadded NdeI primer (only 2 bp 5' of CATATG) -> digest warns about min_5prime_flank_bp=7
    bad_fwd = "ATCATATG" + _PART_ALPHA[:20]
    bad_rev = "ATGCGGCCGC" + "TTTATCGTCATCGTCTTTG"
    bad_amp = run_pcr(PcrInput(record=reporter, fwd_primer=bad_fwd, rev_primer=bad_rev), PcrSettings(), ctx).record
    bad_dig = run_digest(DigestInput(record=bad_amp, enzymes=["NdeI"]), DigestSettings(), ctx)
    assert any("min_5prime_flank_bp=7" in w for w in bad_dig.warnings)

    # 2. primer_design auto-prepends REBASE clamps (>= 7 bp for NdeI, >= 8 bp for NotI) + in_frame spacer
    pd = run_primer_design(
        PrimerDesignInput(
            record=reporter,
            mode="overhang",
            target_start=56,
            target_end=56 + len(_PART_ALPHA) + len(_PART_BETA),
            fwd_enzyme="NdeI",
            rev_enzyme="NotI",
            in_frame=True,
        ),
        PrimerDesignSettings(polymerase="Q5", gc_clamp=False),
        ctx,
    )
    assert pd.best_pair is not None
    assert "CATATG" in pd.best_pair.forward.tail_sequence
    assert pd.best_pair.forward.tail_sequence.index("CATATG") >= 7
    assert "GCGGCCGC" in pd.best_pair.reverse.tail_sequence
    assert pd.best_pair.reverse.tail_sequence.index("GCGGCCGC") >= 8

    clean_amp = run_pcr(
        PcrInput(
            record=reporter,
            fwd_primer=pd.best_pair.forward.sequence,
            rev_primer=pd.best_pair.reverse.sequence,
        ),
        PcrSettings(polymerase="Q5"),
        ctx,
    ).record
    clean_dig = run_digest(DigestInput(record=clean_amp, enzymes=["NdeI", "NotI"]), DigestSettings(), ctx)
    assert not any("near linear end" in w for w in clean_dig.warnings)


def test_ligation_bamhi_bglii_hybrid_scar_warning() -> None:
    """Ligating BamHI and BglII compatible overhangs emits GGATCT hybrid-scar warning."""
    ctx = _ctx()
    # Two linear plasmids each with one EcoRI and one BamHI/BglII site
    vec = SequenceRecord.from_sequence(
        "AAAAGAATTCCCCCCCCGGATCCAATTTT" + "T" * 40,
        id="pVecBam",
        topology="circular",
    )
    ins = SequenceRecord.from_sequence(
        "TTTTGAATTCTTTTTAGATCTGCGCGCGC" + "A" * 40,
        id="pInsBgl",
        topology="circular",
    )
    vec_dig = run_digest(DigestInput(record=vec, enzymes=["EcoRI", "BamHI"]), DigestSettings(), ctx)
    ins_dig = run_digest(DigestInput(record=ins, enzymes=["EcoRI", "BglII"]), DigestSettings(), ctx)
    vec_pick = next(
        f.record
        for f in vec_dig.fragments
        if {f.left_end.enzyme, f.right_end.enzyme} == {"EcoRI", "BamHI"}
    )
    ins_pick = next(
        f.record
        for f in ins_dig.fragments
        if {f.left_end.enzyme, f.right_end.enzyme} == {"EcoRI", "BglII"}
    )
    lig = run_ligation(
        LigationInput(records=[vec_pick, ins_pick]),
        LigationSettings(circular_only=True, allow_blunt=False),
        ctx,
    )
    assert lig.topology == "circular"
    assert any(
        "Hybrid compatible-end scar" in w and ("GGATCT" in w or "AGATCC" in w)
        for w in lig.warnings
    )


def test_primer_design_v2_offtarget_snapback_primer3_check_pool_and_order_tsv(tmp_path: Path) -> None:
    """Test primer_design v2: primer3_core, 3'-anchor off-targets, chimeric snapback, check_pool, order TSV."""
    ctx = _ctx(tmp_path)
    reporter = _make_synthetic_reporter()
    # Target starts inside sfGFP where repeated synthetic blocks do NOT collide, plus background construct test
    anchor_8 = _PART_ALPHA[:20][-8:]
    bg_seq = "CCCCCCCCCC" + anchor_8 + "GGGGGGGGGGTTTTTTTTTT"

    pd_bg = run_primer_design(
        PrimerDesignInput(
            record=reporter,
            mode="pair",
            target_start=56,
            target_end=56 + len(_PART_ALPHA),
            flank_bp=12,
            background_sequences=[bg_seq],
        ),
        PrimerDesignSettings(polymerase="Q5", gc_clamp=False),
        ctx,
    )
    # Verify candidate containing bg anchor_8 was flagged/penalized while clean candidates rank best
    assert pd_bg.best_pair is not None
    assert pd_bg.best_pair.forward.off_target_hits == 0

    # primer3_core engine
    pd_p3 = run_primer_design(
        PrimerDesignInput(
            record=reporter,
            mode="pair",
            target_start=40,
            target_end=56 + len(_PART_ALPHA) + 40,
            flank_bp=20,
        ),
        PrimerDesignSettings(engine="primer3_core", polymerase="Q5", min_len=18, max_len=26, gc_clamp=False),
        ctx,
    )
    assert pd_p3.engine_used == "primer3_core"
    assert pd_p3.best_pair is not None and pd_p3.best_pair.amplicon_bp >= 180

    # Chimeric 5'-tail snapback onto 3' binding sequence triggers snapback warning & qc_passed=False
    tmpl_snap = "ATGGCTAGCAAAGGAAGAAGTTTTGGCCACAAATTTTCTGT" + "A" * 80
    # 20-nt forward binding is ATGGCTAGCAAAGGAAGAAG -> RC of 3' 14 nt is CTTCTTCCTTTGCT
    snap_pd = run_primer_design(
        PrimerDesignInput(
            sequence=tmpl_snap,
            mode="overhang",
            target_start=0,
            target_end=len(tmpl_snap),
            fwd_tail="CTTCTTCCTTTGCTAG",
        ),
        PrimerDesignSettings(max_snapback_dg=-5.0, min_len=20, max_len=20, gc_clamp=False),
        ctx,
    )
    assert snap_pd.best_pair is not None
    assert snap_pd.best_pair.forward.snapback_hairpin_dg < -5.0
    assert snap_pd.best_pair.forward.qc_passed is False
    assert any("snapback" in w.lower() for w in snap_pd.best_pair.forward.warnings)

    # Check pool (4x4 dimer matrix + heterodimer detection + TSV export)
    order_path = tmp_path / "orders" / "pool_idt.tsv"
    pool = run_primer_design(
        PrimerDesignInput(
            mode="check_pool",
            pool_primers=[
                "ATGGCTAGCAAAGGAAGAAGAAC",
                "GTTCTTCTTCCTTTGCTAGCCAT",  # direct RC -> strong heterodimer!
                "CGCGAATTCGATTACAGATAGATCGAACTAGG",
                "G" * 45 + "CTAGCTAGCTAGCTAAGCTA",  # > 60 nt -> PAGE/HPLC purification tier!
            ],
            order_sheet_path=order_path,
        ),
        PrimerDesignSettings(order_vendor="IDT", purification_threshold_nt=60),
        ctx,
    )
    assert len(pool.pool_matrix) == 16
    assert any("heterodimer" in w.lower() for w in pool.pool_warnings)
    assert order_path.exists()
    rows = list(csv.DictReader(order_path.read_text(encoding="utf-8").splitlines(), delimiter="\t"))
    assert len(rows) == 4
    assert any(r["Purification"] != "Standard Desalted" for r in rows)


def test_soe_pcr_two_four_and_eight_fragments_end_to_end() -> None:
    """SOE-PCR fuses 2, 4, and 8 coding fragments seamlessly in frame with linkers and multi-parent DAG."""
    ctx = _ctx()

    # 2-fragment fusion with (GGGGS)3 linker and strip_stop_codon=True
    f1 = SequenceRecord.from_sequence(_PART_ALPHA + "TAA", id="sfgfp_n")
    f2 = SequenceRecord.from_sequence("ATGGCTAGCAAAGGCGAAGAACTGTTCACCTAA", id="sfgfp_c")
    soe2 = run_soe_pcr(
        SoeInput(
            fragments=[
                SoeFragmentSpec(id="Nterm", record=f1, linker_id="GGGGS3", strip_stop_codon=True),
                SoeFragmentSpec(id="Cterm", record=f2),
            ],
            product_id="Nterm_GGGGS3_Cterm",
        ),
        SoeSettings(polymerase="Q5", check_frame=True, require_frame_ok=True),
        ctx,
    )
    assert soe2.fragment_count == 2
    assert len(soe2.primers) == 4
    assert soe2.frame_check_passed is True
    aa_out = _translate(soe2.record.sequence_str())
    assert "GGGGSGGGGSGGGGS" in aa_out
    assert aa_out.endswith("*") and aa_out[:-1].count("*") == 0
    assert soe2.record.history[-1].tool == "soe_pcr"
    assert len(soe2.stage1_amplicons) == 2

    # Build 8 non-repetitive coding fragments (30-36 bp each) -> test both 4-part and 8-part boundaries
    codons_pool = ["GCT", "ATC", "CTG", "GTG", "AAC", "CAG", "GAA", "GAC", "CCG", "ACC", "AAA", "CGC", "TTC", "TAC", "AGC", "GGT"]
    frags_8: list[SoeFragmentSpec] = []
    expected_aas: list[str] = []
    for k in range(8):
        body = "".join(codons_pool[(k * 3 + j) % len(codons_pool)] for j in range(9))
        dna = ("ATG" + body) if k == 0 else (body + ("TAA" if k == 7 else "GGTGGC"))
        expected_aas.append(_translate(dna))
        frags_8.append(
            SoeFragmentSpec(
                id=f"seg_{k + 1}",
                sequence=dna,
                spacer_seq="GGCGGT" if k < 7 else "",
            )
        )

    soe4 = run_soe_pcr(
        SoeInput(fragments=frags_8[:4]),
        SoeSettings(min_primer_len=14, max_primer_len=24, min_overlap_bp=12, max_overlap_bp=24),
        ctx,
    )
    assert soe4.fragment_count == 4 and len(soe4.primers) == 8

    soe8 = run_soe_pcr(
        SoeInput(fragments=frags_8, product_id="eight_part_fusion"),
        SoeSettings(min_primer_len=14, max_primer_len=24, min_overlap_bp=12, max_overlap_bp=24, check_frame=True),
        ctx,
    )
    assert soe8.fragment_count == 8
    assert len(soe8.primers) == 16
    assert len(soe8.junctions) == 7
    assert len(soe8.stage1_amplicons) == 8
    assert len(soe8.record.ancestors) == 8
    assert soe8.frame_check_passed is True


def test_gibson_v2_hairpin_internal_repeat_and_hifi_kinetics() -> None:
    """Gibson v2 catches 50 C junction hairpins, >=16 bp internal repeat collisions, and sets HiFi kinetics."""
    ctx = _ctx()
    # Construct 20-bp strong palindrome stem-loop overlap at 50 C: GGGCGCGCCCGGGCGCGCCC
    hp_ov = "GGGCGCGCCCGGGCGCGCCC"
    # Shared 18-bp internal repeat inside frag1 core and frag2 core (non-junction!)
    rep = "CTGACCGTACGATCGTAG"
    j2 = "ACGATCGATAGCTAGCATCG"
    f1 = f"{j2}AAAACCCCGGGG{rep}TTTT{hp_ov}"
    f2 = f"{hp_ov}CCCCAAAA{rep}GGGG{j2}"

    gib = run_gibson(
        GibsonInput(
            fragments=[
                GibsonFragmentSpec(id="part1", sequence=f1, part_kind="gblock"),
                GibsonFragmentSpec(id="part2", sequence=f2, part_kind="ssdna_oligo"),
            ]
        ),
        GibsonSettings(min_overlap_bp=20, max_overlap_bp=25),
        ctx,
    )
    assert any("50 C" in w and "hairpin" in w.lower() for w in gib.warnings)
    assert any("Homologous repeat collision" in w for w in gib.warnings)
    assert gib.recommended_kinetics["incubation_min"] == 60
    assert gib.recommended_kinetics["ssdna_oligo_bridging"] is True


def test_seq_edit_silent_site_domesticate_and_watermark() -> None:
    """seq_edit silent_site eliminates BsaI/EcoRI in-frame and watermarks CDS with 0 AA change."""
    ctx = _ctx()
    # Protein sequence containing Gly-Ser (BsaI: GGTCTC), Glu-Phe (EcoRI: GAATTC), Gly-Ser (BamHI candidate)
    coding = "ATGGCT" + "GGTCTC" + "GAATTC" + "GGATCT" + "CTGGTGACCAAATAA"
    rec = SequenceRecord.from_sequence(
        coding,
        id="sfGFP_dom",
        topology="linear",
        features=[Feature(id="cds1", type="CDS", label="sfGFP_core", start=0, end=len(coding), strand=1)],
    )
    orig_aa = _translate(coding)

    # 1. Domesticate BsaI
    dom = run_seq_edit(
        SeqEditInput(
            record=rec,
            operation="silent_site",
            enzyme="BsaI",
            site_action="domesticate",
        ),
        SeqEditSettings(),
        ctx,
    )
    assert "GGTCTC" not in dom.record.sequence_str()
    assert _translate(dom.record.sequence_str()) == orig_aa
    assert len(dom.silent_edits) == 1

    # 2. Introduce/watermark BamHI silently (GGATCT -> GGATCC)
    wm = run_seq_edit(
        SeqEditInput(
            record=dom.record,
            operation="silent_site",
            enzyme="BamHI",
            site_action="watermark",
        ),
        SeqEditSettings(),
        ctx,
    )
    assert "GGATCC" in wm.record.sequence_str()
    assert _translate(wm.record.sequence_str()) == orig_aa
    assert len(wm.silent_edits) == 1
    assert wm.record.history[-1].params["operation"] == "silent_site"


def test_digest_suggest_diagnostic_separates_clone_from_controls() -> None:
    """digest(action='suggest_diagnostic') recommends compatible digest separating clone vs parental."""
    ctx = _ctx()
    parent_seq = "A" * 400 + "GAATTC" + "C" * 500 + "GGATCC" + "G" * 500
    insert_seq = "TTTTCTCGAG" + "ACGT" * 100  # 410 bp insert with XhoI site!
    pos_seq = parent_seq[:406] + insert_seq + parent_seq[406:]

    parent_rec = SequenceRecord.from_sequence(parent_seq, id="pUC19_empty", topology="circular")
    pos_rec = SequenceRecord.from_sequence(pos_seq, id="pUC19_clone", topology="circular")

    out = run_digest(
        DigestInput(
            record=pos_rec,
            action="suggest_diagnostic",
            parental_records=[parent_rec],
            enzymes=["EcoRI", "BamHI", "XhoI", "NotI"],
            min_band_bp=180,
            min_separation_ratio=1.2,
            max_enzymes_per_combo=2,
            top_n=3,
        ),
        DigestSettings(gel_percent=1.0),
        ctx,
    )
    assert out.diagnostic_suggestions
    top = out.diagnostic_suggestions[0]
    assert top.min_band_bp >= 180
    assert top.min_delta_vs_controls_bp > 0
    assert top.control_bands and any("pUC19_empty" in k for k in top.control_bands)
    assert len(top.gel_lanes) >= 3  # positive + parental + uncut
