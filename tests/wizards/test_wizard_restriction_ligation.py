"""Tests for the Restriction Digest & Ligation Wizard (`restriction_ligation`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import random

from nuklain.model.sequence import SequenceRecord
from nuklain.wizards import WizardEngine, WizardRegistry, WizardRunRequest


def _rand_no_sites(seed: int, length: int, forbidden: tuple[str, ...]) -> str:
    rng = random.Random(seed)
    while True:
        s = "".join(rng.choice("ACGT") for _ in range(length))
        if all(site not in s for site in forbidden):
            return s


def test_restriction_ligation_directional_happy_path() -> None:
    registry = WizardRegistry.discover(strict=True)
    assert registry.validate_wizard_dir(registry.get_wizard("restriction_ligation").dir_path) == []

    # EcoRI = GAATTC, BamHI = GGATCC
    forbidden = ("GAATTC", "GGATCC")
    backbone = _rand_no_sites(11, 500, forbidden)
    stuffer = _rand_no_sites(12, 180, forbidden)
    vector_seq = backbone + "GAATTC" + stuffer + "GGATCC"

    ins_flank_l = _rand_no_sites(13, 40, forbidden)
    ins_core = _rand_no_sites(14, 240, forbidden)
    ins_flank_r = _rand_no_sites(15, 40, forbidden)
    insert_seq = ins_flank_l + "GAATTC" + ins_core + "GGATCC" + ins_flank_r

    vec_rec = SequenceRecord.from_sequence(vector_seq, id="pVec", topology="circular")
    ins_rec = SequenceRecord.from_sequence(insert_seq, id="ins_donor", topology="linear")

    engine = WizardEngine(registry)
    req = WizardRunRequest(
        wizard_id="restriction_ligation",
        open_records={
            "pVec": vec_rec.model_dump(mode="json"),
            "ins_donor": ins_rec.model_dump(mode="json"),
        },
        inputs={
            "vector": "pVec",
            "insert": "ins_donor",
            "vector_enzymes": "EcoRI, BamHI",
            "vector_fragment_policy": "largest",
            "insert_fragment_policy": "largest",
            "dephosphorylate_vector": True,
            "product_name": "pCloned",
        },
    )

    res = engine.run(req)
    assert res.status in {"ok", "warning"}
    assert len(res.constructs) == 1
    assert res.constructs[0]["topology"] == "circular"
    assert res.metrics["directional"] is True
    assert res.metrics["product_bp"] > 700
    assert any(t["id"] == "colony_screening" for t in res.tables)
    assert len(res.gel_lanes) == 4

    phospho_req = req.model_copy(
        update={"inputs": {**req.inputs, "dephosphorylate_vector": False}}
    )
    phospho_res = engine.run(phospho_req)
    assert phospho_res.status == "ok"


def test_restriction_ligation_single_enzyme_warning_and_no_cut_error() -> None:
    engine = WizardEngine(WizardRegistry.discover())
    forbidden = ("GAATTC", "CTGCAG")
    vec = _rand_no_sites(21, 320, forbidden) + "GAATTC" + _rand_no_sites(22, 120, forbidden)
    ins = "ATG" * 10 + "GAATTC" + _rand_no_sites(23, 210, forbidden) + "GAATTC" + "ATG" * 10

    warn_res = engine.run(
        WizardRunRequest(
            wizard_id="restriction_ligation",
            inputs={
                "vector": SequenceRecord.from_sequence(vec, id="v1", topology="circular").model_dump(mode="json"),
                "insert": SequenceRecord.from_sequence(ins, id="i1", topology="linear").model_dump(mode="json"),
                "vector_enzymes": "EcoRI",
                "dephosphorylate_vector": True,
            },
        )
    )
    assert warn_res.status == "warning"
    assert warn_res.metrics["directional"] is False
    assert any("non-directional" in w for w in warn_res.metrics["warnings"])

    err_res = engine.run(
        WizardRunRequest(
            wizard_id="restriction_ligation",
            inputs={
                "vector": SequenceRecord.from_sequence(vec, id="v1", topology="circular").model_dump(mode="json"),
                "insert": SequenceRecord.from_sequence(ins, id="i1", topology="linear").model_dump(mode="json"),
                "vector_enzymes": "PstI",
            },
        )
    )
    assert err_res.status == "error"
    assert "no cut sites" in err_res.summary
