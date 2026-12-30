"""Tests for the Golden Gate / MoClo Assembly Wizard (`golden_gate_moclo`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import random
from typing import Any

from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.wizards import WizardEngine, WizardRegistry, WizardRunRequest


def _rand_no_bsai(seed: int, length: int) -> str:
    rng = random.Random(seed)
    while True:
        s = "".join(rng.choice("ACGT") for _ in range(length))
        # Avoid BsaI GGTCTC / GAGACC
        if "GGTCTC" not in s and "GAGACC" not in s:
            return s


def _make_bsai_part(
    part_id: str, left_ov: str, core: str, right_ov: str, *, cds: bool = False
) -> dict[str, Any]:
    # Type IIS outward-facing excised insert: ... GGTCTC A <left_ov> <core> <right_ov> T GAGACC ...
    seq = "ATGCATGC" + "GGTCTCA" + left_ov + core + right_ov + "TGAGACC" + "GCATGCAT"
    feats = []
    if cds:
        offset = len("ATGCATGCGGTCTCA" + left_ov)
        feats.append(
            Feature(
                id=f"{part_id}_cds",
                type="CDS",
                label=f"{part_id}_cds",
                start=offset,
                end=offset + (len(core) // 3) * 3,
                strand=1,
            )
        )
    return SequenceRecord.from_sequence(seq, id=part_id, topology="linear", features=feats).model_dump(mode="json")


def test_golden_gate_moclo_three_part_and_domestication_warning() -> None:
    registry = WizardRegistry.discover(strict=True)
    assert registry.validate_wizard_dir(registry.get_wizard("golden_gate_moclo").dir_path) == []

    # High-fidelity non-palindromic overhangs
    p1 = _make_bsai_part("vec", "GGAG", _rand_no_bsai(51, 120), "TACT")
    p2 = _make_bsai_part("prom", "TACT", _rand_no_bsai(52, 90), "AATG")
    p3 = _make_bsai_part("orf", "AATG", _rand_no_bsai(53, 99), "GGAG")

    engine = WizardEngine(registry)
    res = engine.run(
        WizardRunRequest(
            wizard_id="golden_gate_moclo",
            inputs={
                "parts": [p1, p2, p3],
                "enzyme": "BsaI",
                "product_name": "moclo_gfp",
            },
        )
    )
    assert res.status in {"ok", "warning"}
    assert len(res.constructs) == 1
    assert res.constructs[0]["topology"] == "circular"
    assert res.metrics["fidelity_score"] > 0.5
    assert len(res.metrics["overhangs"]) == 3

    # Inject internal BsaI site inside coding ORF -> warning with domestication suggestion,
    # whereas require_domesticated=True triggers error.
    bad_core = "ATGGCT" + "GGTCTC" + "AAAGCT" + _rand_no_bsai(54, 72)
    p3_internal = _make_bsai_part("orf_int", "AATG", bad_core, "GGAG", cds=True)

    warn_res = engine.run(
        WizardRunRequest(
            wizard_id="golden_gate_moclo",
            inputs={"parts": [p1, p2, p3_internal], "enzyme": "BsaI", "require_domesticated": False},
        )
    )
    assert warn_res.status == "warning"
    assert warn_res.metrics["internal_site_count"] >= 1
    assert any(t["id"] == "domestication_suggestions" for t in warn_res.tables)

    err_res = engine.run(
        WizardRunRequest(
            wizard_id="golden_gate_moclo",
            inputs={"parts": [p1, p2, p3_internal], "enzyme": "BsaI", "require_domesticated": True},
        )
    )
    assert err_res.status == "error"


def test_golden_gate_moclo_single_part_error() -> None:
    engine = WizardEngine(WizardRegistry.discover())
    err = engine.run(
        WizardRunRequest(
            wizard_id="golden_gate_moclo",
            inputs={"parts": [_rand_no_bsai(61, 100)], "enzyme": "BpiI"},
        )
    )
    assert err.status == "error"
