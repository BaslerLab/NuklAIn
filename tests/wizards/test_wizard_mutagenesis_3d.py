"""Tests for the Site-Directed Mutagenesis & 3D Residue Mapping Wizard (`mutagenesis_3d`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import random

from nuklain.model.sequence import Feature, SequenceRecord, Structure3DRef
from nuklain.wizards import WizardEngine, WizardRegistry, WizardRunRequest


def _make_cds_construct() -> SequenceRecord:
    rng = random.Random(71)
    left_flank = "".join(rng.choice("ACGT") for _ in range(120))
    # CDS starts with Met(ATG) Ala(GCT) Ser(TCT) Tyr(TAC) Trp(TGG) Gly(GGT) + 30 codons + TAA
    codons = ["ATG", "GCT", "TCT", "TAC", "TGG", "GGT"] + ["GCT"] * 30 + ["TAA"]
    cds_seq = "".join(codons)
    right_flank = "".join(rng.choice("ACGT") for _ in range(120))
    full_seq = left_flank + cds_seq + right_flank
    cds_feat = Feature(
        id="sfGFP",
        type="CDS",
        label="sfGFP",
        start=len(left_flank),
        end=len(left_flank) + len(cds_seq),
        strand=1,
    )
    sref = Structure3DRef(
        id="pdb_2b3p",
        source="2B3P",
        chain="B",
        dna_start=len(left_flank),
        dna_end=len(left_flank) + len(cds_seq),
        residue_offset=10,
    )
    return SequenceRecord.from_sequence(
        full_seq,
        id="pGFP_WT",
        topology="circular",
        features=[cds_feat],
        structures_3d=[sref],
    )


def test_mutagenesis_3d_codon_swap_and_molstar_mapping() -> None:
    registry = WizardRegistry.discover(strict=True)
    assert registry.validate_wizard_dir(registry.get_wizard("mutagenesis_3d").dir_path) == []

    wt_rec = _make_cds_construct()
    engine = WizardEngine(registry)
    res = engine.run(
        WizardRunRequest(
            wizard_id="mutagenesis_3d",
            open_records={"pGFP_WT": wt_rec.model_dump(mode="json")},
            active_construct_id="pGFP_WT",
            inputs={
                "edit_mode": "codon_swap",
                "residue_index": 4,  # Tyr (TAC) -> His (H)
                "target_aa": "H",
                "sdm_style": "overlapping",
                "product_name": "pGFP_Y4H",
            },
            settings_overrides={"highlight_color": "#2563eb"},
        )
    )
    assert res.status in {"ok", "warning"}
    assert res.metrics["wt_codon"] == "TAC"
    assert res.metrics["mut_codon"] == "CAC"
    assert res.metrics["mutation_label"] == "Y4H"
    assert len(res.constructs) == 1
    mutant_seq = "".join(res.constructs[0]["current"]["seq"])
    # Verify exact codon replacement at 120 + (4-1)*3 = 129
    assert mutant_seq[129:132] == "CAC"
    assert len(res.molstar_annotations) == 1
    ann = res.molstar_annotations[0]
    assert ann["chain"] == "B"
    assert ann["resSeq"] == 14  # residue_index 4 + residue_offset 10
    assert ann["color"] == "#2563eb"
    assert len(res.tables[0]["rows"]) == 2


def test_mutagenesis_3d_back_to_back_and_invalid_residue_error() -> None:
    wt_rec = _make_cds_construct()
    engine = WizardEngine(WizardRegistry.discover())

    btb_res = engine.run(
        WizardRunRequest(
            wizard_id="mutagenesis_3d",
            inputs={
                "construct": wt_rec.model_dump(mode="json"),
                "edit_mode": "codon_swap",
                "residue_index": 2,
                "target_aa": "W",
                "sdm_style": "back_to_back",
            },
        )
    )
    assert btb_res.status == "ok"
    assert btb_res.metrics["mutation_label"] == "A2W"

    err_res = engine.run(
        WizardRunRequest(
            wizard_id="mutagenesis_3d",
            inputs={
                "construct": wt_rec.model_dump(mode="json"),
                "edit_mode": "codon_swap",
                "residue_index": 999,
                "target_aa": "A",
            },
        )
    )
    assert err_res.status == "error"
    assert "exceeds CDS length" in err_res.summary


def test_mutagenesis_3d_batch_alanine_scan_and_site_saturation(tmp_path) -> None:
    wt_rec = _make_cds_construct()
    engine = WizardEngine(WizardRegistry.discover(strict=True))

    # Residue 2 is already Ala (GCT), 3 is Ser (TCT), 4 is Tyr (TAC), 5 is Trp (TGG).
    ala_res = engine.run(
        WizardRunRequest(
            wizard_id="mutagenesis_3d",
            inputs={
                "construct": wt_rec.model_dump(mode="json"),
                "edit_mode": "alanine_scan",
                "residue_range": "2-5",
                "plate_format": "96",
                "product_name": "pGFP_ala_scan",
            },
            out_dir=str(tmp_path),
        )
    )
    assert ala_res.status in {"ok", "warning"}
    assert ala_res.metrics["total_variants"] == 4
    assert ala_res.plate_heatmap is not None
    assert ala_res.plate_heatmap["plate_format"] == 96
    assert [w["edit"] for w in ala_res.plate_heatmap["wells"]] == ["A2A", "S3A", "Y4A", "W5A"]
    assert len(ala_res.constructs) == 4
    assert len(ala_res.molstar_annotations) == 4
    assert (tmp_path / "pGFP_ala_scan_alanine_scan_oligos.csv").is_file()

    # Site saturation at residue 4 generates 20 AA variants onto A01..B08.
    sat_res = engine.run(
        WizardRunRequest(
            wizard_id="mutagenesis_3d",
            inputs={
                "construct": wt_rec.model_dump(mode="json"),
                "edit_mode": "site_saturation",
                "residue_index": 4,
                "plate_format": "96",
                "product_name": "pGFP_Y4X",
            },
            out_dir=str(tmp_path),
        )
    )
    assert sat_res.status in {"ok", "warning"}
    assert sat_res.metrics["total_variants"] == 20
    assert sat_res.plate_heatmap is not None
    assert len(sat_res.plate_heatmap["wells"]) == 20
    assert sat_res.plate_heatmap["wells"][0]["well"] == "A01"
    assert sat_res.plate_heatmap["wells"][19]["well"] == "B08"
    assert (tmp_path / "pGFP_Y4X_site_saturation_oligos.csv").is_file()
