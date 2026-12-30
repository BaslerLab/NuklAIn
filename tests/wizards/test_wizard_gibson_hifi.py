"""Tests for the Gibson / HiFi Multi-Fragment Assembly Wizard (`gibson_hifi`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import random

from nuklain.model.sequence import SequenceRecord
from nuklain.wizards import WizardEngine, WizardRegistry, WizardRunRequest


def _rand_dna(seed: int, length: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def test_gibson_hifi_three_fragment_native_overlaps() -> None:
    registry = WizardRegistry.discover(strict=True)
    assert registry.validate_wizard_dir(registry.get_wizard("gibson_hifi").dir_path) == []

    ov1 = "ACTGCATCGTACGATCGATCGTAGC"  # 25 bp
    ov2 = "GGTACCATGCGATCGATCGTACCTA"  # 25 bp
    ov3 = "TTGACATCGTAGCTAGCTAGCATGC"  # 25 bp

    f1 = ov3 + _rand_dna(31, 140) + ov1
    f2 = ov1 + _rand_dna(32, 120) + ov2
    f3 = ov2 + _rand_dna(33, 110) + ov3

    engine = WizardEngine(registry)
    res = engine.run(
        WizardRunRequest(
            wizard_id="gibson_hifi",
            inputs={
                "fragments": [
                    SequenceRecord.from_sequence(f1, id="backbone", topology="linear").model_dump(mode="json"),
                    SequenceRecord.from_sequence(f2, id="promoter", topology="linear").model_dump(mode="json"),
                    SequenceRecord.from_sequence(f3, id="cds_part", topology="linear").model_dump(mode="json"),
                ],
                "auto_design_primers": True,
                "circular_output": True,
                "product_name": "pGibson3",
            },
        )
    )
    assert res.status in {"ok", "warning"}
    assert len(res.constructs) == 1
    assert res.constructs[0]["topology"] == "circular"
    assert res.metrics["fragment_count"] == 3
    assert res.metrics["min_junction_overlap_bp"] >= 25
    assert any(t["id"] == "junction_qc" for t in res.tables)


def test_gibson_hifi_bridged_primers_and_settings_override() -> None:
    engine = WizardEngine(WizardRegistry.discover())
    frag_a = _rand_dna(41, 160)
    frag_b = _rand_dna(42, 150)

    res_default = engine.run(
        WizardRunRequest(
            wizard_id="gibson_hifi",
            inputs={"fragments": [frag_a, frag_b], "auto_design_primers": True},
            settings_overrides={"min_overlap_bp": 20},
        )
    )
    assert res_default.metrics["bridged_without_native_overlap"] is True
    assert res_default.metrics["min_junction_overlap_bp"] == 20
    assert res_default.metrics["primer_pairs_designed"] == 2

    res_longer = engine.run(
        WizardRunRequest(
            wizard_id="gibson_hifi",
            inputs={"fragments": [frag_a, frag_b], "auto_design_primers": True},
            settings_overrides={"min_overlap_bp": 30},
        )
    )
    assert res_longer.metrics["min_junction_overlap_bp"] == 30

    err_res = engine.run(
        WizardRunRequest(
            wizard_id="gibson_hifi",
            inputs={"fragments": [frag_a]},
        )
    )
    assert err_res.status == "error"
    assert "at least 2 fragments" in err_res.summary
