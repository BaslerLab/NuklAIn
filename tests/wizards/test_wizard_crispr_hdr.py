"""Tests for the CRISPR Guide + HDR Donor Wizard (`crispr_hdr`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import random

from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.wizards import WizardEngine, WizardRegistry, WizardRunRequest


def _make_coding_locus() -> SequenceRecord:
    rng = random.Random(81)
    left = "".join(rng.choice("ACGT") for _ in range(150))
    # Ensure rich PAM sites (NGG and TTTV) inside a coding sequence
    codons = [
        "ATG", "GCT", "CAG", "CTG", "GGA", "GGC", "AAG", "TTT", "GTT", "ACC",
        "GGT", "GAA", "CCG", "CGG", "CTG", "ATC", "GGT", "AAA", "TCC", "TGG",
        "TTT", "AAA", "GGT", "CCA", "TGG", "CTG", "GAG", "CGG", "TAC", "TAA",
    ]
    cds = "".join(codons)
    right = "".join(rng.choice("ACGT") for _ in range(150))
    full = left + cds + right
    feat = Feature(
        id="target_cds",
        type="CDS",
        label="target_cds",
        start=len(left),
        end=len(left) + len(cds),
        strand=1,
    )
    return SequenceRecord.from_sequence(full, id="locus_chr1", topology="linear", features=[feat])


def test_crispr_hdr_spcas9_asymmetric_donor_and_pam_block() -> None:
    registry = WizardRegistry.discover(strict=True)
    assert registry.validate_wizard_dir(registry.get_wizard("crispr_hdr").dir_path) == []

    locus = _make_coding_locus()
    engine = WizardEngine(registry)
    res = engine.run(
        WizardRunRequest(
            wizard_id="crispr_hdr",
            inputs={
                "locus": locus.model_dump(mode="json"),
                "target_start": 140,
                "target_end": 260,
                "cas_system": "SpCas9_NGG",
                "cloning_enzyme": "BbsI",
                "hdr_alt_sequence": "GACTACAAAGACGATGACGACAAG",  # FLAG tag insertion
            },
            settings_overrides={"left_arm_bp": 35, "right_arm_bp": 85},
        )
    )
    assert res.status in {"ok", "warning"}
    assert res.metrics["total_candidates"] >= 1
    assert res.metrics["pam_blocking_mutation"] != "none"
    assert len(res.constructs) == 2  # annotated locus + asymmetric HDR donor
    hdr_row = next(t for t in res.tables if t["id"] == "hdr_template")["rows"][0]
    assert hdr_row["asymmetric_left_bp"] == 35
    assert hdr_row["asymmetric_right_bp"] == 85
    assert hdr_row["payload_bp"] == 24
    assert hdr_row["total_donor_bp"] == 35 + 24 + 85
    assert any(t["id"] == "genotyping_primers" for t in res.tables)


def test_crispr_hdr_cas12a_and_invalid_window_error() -> None:
    locus = _make_coding_locus()
    engine = WizardEngine(WizardRegistry.discover())

    cas12a_res = engine.run(
        WizardRunRequest(
            wizard_id="crispr_hdr",
            inputs={
                "locus": locus.model_dump(mode="json"),
                "cas_system": "Cas12a_TTTV",
                "target_start": 120,
                "target_end": 300,
            },
        )
    )
    assert cas12a_res.status in {"ok", "warning"}
    assert cas12a_res.metrics["cas_system"] == "Cas12a_TTTV"

    err_res = engine.run(
        WizardRunRequest(
            wizard_id="crispr_hdr",
            inputs={
                "locus": locus.model_dump(mode="json"),
                "target_start": 350,
                "target_end": 200,
            },
        )
    )
    assert err_res.status == "error"
    assert "Invalid CRISPR target window" in err_res.summary
