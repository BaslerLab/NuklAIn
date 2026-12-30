"""Tests for the Colony PCR & Diagnostic Digest Wizard (`colony_pcr_diagnostic_digest`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import random

from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.wizards import WizardEngine, WizardRegistry, WizardRunRequest


def _rand_no_sites(seed: int, length: int, forbidden: tuple[str, ...]) -> str:
    rng = random.Random(seed)
    while True:
        s = "".join(rng.choice("ACGT") for _ in range(length))
        if all(site not in s for site in forbidden):
            return s


def test_colony_pcr_diagnostic_digest_separates_correct_empty_and_inverted() -> None:
    registry = WizardRegistry.discover(strict=True)
    assert (
        registry.validate_wizard_dir(registry.get_wizard("colony_pcr_diagnostic_digest").dir_path)
        == []
    )

    # EcoRI = GAATTC (vec site at 150), HindIII = AAGCTT (asymmetric site inside insert at +120)
    forbidden = ("GAATTC", "AAGCTT", "GGATCC")
    vec_left = _rand_no_sites(301, 150, forbidden) + "GAATTC" + _rand_no_sites(302, 244, forbidden)
    vec_right = _rand_no_sites(303, 900, forbidden)
    empty_vec_seq = vec_left + vec_right

    # Asymmetric insert (720 bp) with HindIII at offset 120 bp (far from center -> distinguishes inverted!)
    ins_seq = (
        "ATG"
        + _rand_no_sites(304, 117, forbidden)
        + "AAGCTT"
        + _rand_no_sites(305, 591, forbidden)
        + "TAA"
    )
    ins_start = len(vec_left)
    ins_end = ins_start + len(ins_seq)
    cloned_seq = vec_left + ins_seq + vec_right

    cloned_rec = SequenceRecord.from_sequence(
        cloned_seq,
        id="pCloned_sfGFP",
        topology="circular",
        features=[
            Feature(id="sfGFP", label="sfGFP", type="CDS", start=ins_start, end=ins_end, strand=1)
        ],
    )
    empty_rec = SequenceRecord.from_sequence(empty_vec_seq, id="pEmpty", topology="circular")

    engine = WizardEngine(registry)
    res = engine.run(
        WizardRunRequest(
            wizard_id="colony_pcr_diagnostic_digest",
            inputs={
                "construct": cloned_rec.model_dump(mode="json"),
                "insert_label": "sfGFP",
                "empty_vector": empty_rec.model_dump(mode="json"),
                "candidate_enzymes": "EcoRI, HindIII, BamHI",
            },
        )
    )
    assert res.status in {"ok", "warning"}, res.summary
    assert res.metrics["colony_pcr_correct_bp"] > 100
    assert res.metrics["colony_pcr_empty_vector"] == "NO_AMPLICON"
    assert res.metrics["colony_pcr_inverted_insert"] == "NO_AMPLICON"
    assert res.metrics["distinguishes_empty"] is True
    assert res.metrics["distinguishes_orientation"] is True
    assert "EcoRI" in res.metrics["best_digest_enzymes"]
    assert "HindIII" in res.metrics["best_digest_enzymes"]

    # Gel lanes: Ladder + 2 Colony PCR lanes (Correct + Empty) + 3 Digest lanes (Correct, Empty, Inverted)
    assert len(res.gel_lanes) == 6
    assert res.gel_lanes[1]["name"] == "Colony PCR: Correct Clone"
    assert len(res.gel_lanes[1]["bands"]) == 1
    assert res.gel_lanes[2]["name"] == "Colony PCR: Empty Vector"
    assert res.gel_lanes[2]["bands"] == []


def test_colony_pcr_diagnostic_digest_coordinate_span_without_empty_vector() -> None:
    registry = WizardRegistry.discover(strict=True)
    engine = WizardEngine(registry)

    forbidden = ("GAATTC", "GGATCC", "CTGCAG")
    vec_a = _rand_no_sites(310, 400, forbidden) + "GAATTC" + _rand_no_sites(311, 200, forbidden)
    ins = _rand_no_sites(312, 120, forbidden) + "GGATCC" + _rand_no_sites(313, 380, forbidden)
    vec_b = _rand_no_sites(314, 500, forbidden)
    cloned = SequenceRecord.from_sequence(vec_a + ins + vec_b, id="pSpanTest", topology="circular")

    res = engine.run(
        WizardRunRequest(
            wizard_id="colony_pcr_diagnostic_digest",
            inputs={
                "construct": cloned.model_dump(mode="json"),
                "insert_start": len(vec_a),
                "insert_end": len(vec_a) + len(ins),
            },
        )
    )
    assert res.status == "warning"  # warns that empty_vector was inferred
    assert res.metrics["colony_pcr_correct_bp"] > 80
    assert res.metrics["distinguishes_empty"] is True
    assert res.metrics["distinguishes_orientation"] is True
