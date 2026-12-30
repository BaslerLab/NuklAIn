"""Tests for the PCR & Primer Design Wizard (`pcr_primer`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import random
import shutil
from pathlib import Path

from nuklain.model.sequence import SequenceRecord
from nuklain.wizards import WizardEngine, WizardRegistry, WizardRunRequest


def _make_template(seed: int = 101, length: int = 450) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def test_pcr_primer_discovery_and_design_with_tails() -> None:
    registry = WizardRegistry.discover(strict=True)
    defn = registry.get_wizard("pcr_primer")
    assert registry.validate_wizard_dir(defn.dir_path) == []

    engine = WizardEngine(registry)
    tpl = _make_template()
    rec = SequenceRecord.from_sequence(tpl, id="pTemplate", topology="circular")
    req = WizardRunRequest(
        wizard_id="pcr_primer",
        open_records={"pTemplate": rec.model_dump(mode="json")},
        active_construct_id="pTemplate",
        inputs={
            "input_mode": "design_pair",
            "target_start": 60,
            "target_end": 360,
            "fwd_tail": "GCGCGAATTC",
            "rev_tail": "GCGCGGATCC",
            "product_name": "tailed_insert",
        },
    )

    preview_res = engine.preview(req)
    assert preview_res.status in {"ok", "warning"}
    assert preview_res.metrics["preview"] is True

    result = engine.run(req)
    assert result.status in {"ok", "warning"}
    assert len(result.constructs) == 1
    amplicon_seq = "".join(result.constructs[0]["current"]["seq"])
    assert amplicon_seq.startswith("GCGCGAATTC")
    assert amplicon_seq.endswith("GGATCCGCGC")
    assert result.metrics["amplicon_bp"] == len(amplicon_seq)
    assert len(result.tables) == 1
    assert len(result.tables[0]["rows"]) == 2
    assert len(result.gel_lanes) == 2
    assert result.gel_lanes[0]["is_ladder"] is True
    assert result.gel_lanes[1]["bands"][0]["size_bp"] == result.metrics["amplicon_bp"]


def test_pcr_primer_manual_mode_and_settings_override_effect() -> None:
    engine = WizardEngine(WizardRegistry.discover())
    tpl = _make_template(seed=202, length=360)
    # Deliberately pick one short AT-rich forward primer and longer GC-rich reverse primer
    fwd_primer = tpl[30:48]
    # Reverse complement of last 28 bp at end
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    rev_primer = "".join(comp[b] for b in reversed(tpl[300:328]))

    strict_req = WizardRunRequest(
        wizard_id="pcr_primer",
        inputs={
            "template": tpl,
            "input_mode": "manual_primers",
            "fwd_primer": fwd_primer,
            "rev_primer": rev_primer,
            "product_name": "manual_amp",
        },
        settings_overrides={"polymerase": "Taq", "max_tm_delta": 0.5},
    )
    strict_res = engine.run(strict_req)
    assert strict_res.status == "warning"
    assert any("Tm delta" in w for w in strict_res.metrics["warnings"])

    relaxed_req = strict_req.model_copy(
        update={"settings_overrides": {"polymerase": "Q5", "max_tm_delta": 14.0, "max_hairpin_tm": 78.0, "min_dimer_dg": -20.0}}
    )
    relaxed_res = engine.run(relaxed_req)
    assert relaxed_res.metrics["adds_3prime_a"] is False
    assert strict_res.metrics["adds_3prime_a"] is True


def test_pcr_primer_invalid_inputs_and_settings_persistence(tmp_path: Path) -> None:
    src_dir = WizardRegistry.discover().get_wizard("pcr_primer").dir_path
    copied = tmp_path / "pcr_primer"
    shutil.copytree(src_dir, copied)
    reg = WizardRegistry(wizards_dirs=[tmp_path])
    updated = reg.update_wizard_settings("pcr_primer", {"polymerase": "Phusion", "target_tm": 62.5})
    assert updated.settings["polymerase"] == "Phusion"
    assert updated.settings["target_tm"] == 62.5

    engine = WizardEngine(reg)
    bad_req = WizardRunRequest(
        wizard_id="pcr_primer",
        inputs={"template": _make_template(length=200), "target_start": 150, "target_end": 100},
    )
    err_res = engine.run(bad_req)
    assert err_res.status == "error"
    assert "Invalid target region" in err_res.summary
