"""Tests proving zero-code custom TOML pipeline wizard extensibility.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import random
from pathlib import Path
from typing import Any

import pytest
from nuklain.identity import ATTRIBUTION
from nuklain.model.sequence import SequenceRecord
from nuklain.wizards import (
    WizardEngine,
    WizardRegistry,
    WizardRunRequest,
    WizardValidationError,
)


def _write_custom_pipeline_wizard(base_dir: Path, wizard_id: str = "custom_pcr_digest") -> Path:
    wdir = base_dir / wizard_id
    wdir.mkdir(parents=True, exist_ok=True)
    (wdir / "wizard.toml").write_text(
        f"""# Custom zero-code TOML pipeline wizard
# {ATTRIBUTION}

wizard_id = "{wizard_id}"
title = "Custom TOML PCR + Digest Pipeline"
category = "custom"
summary = "Declarative TOML pipeline designing primers, simulating PCR, and optionally digesting the amplicon."
version = "0.1.0"
driver = "pipeline"
tags = ["custom", "toml", "pipeline"]

[[steps]]
id = "configure"
title = "Configure Template & Target"
field_ids = ["template", "target_start", "target_end", "run_digest", "digest_enzymes"]

[[fields]]
id = "template"
label = "Template Construct"
type = "construct"
required = true
step_id = "configure"

[[fields]]
id = "target_start"
label = "Target Start"
type = "integer"
default = 0
min = 0
step_id = "configure"

[[fields]]
id = "target_end"
label = "Target End"
type = "integer"
required = true
min = 40
step_id = "configure"

[[fields]]
id = "run_digest"
label = "Also Digest Amplicon"
type = "boolean"
default = true
step_id = "configure"

[[fields]]
id = "digest_enzymes"
label = "Digest Enzymes"
type = "text"
default = "EcoRI"
step_id = "configure"

[[pipeline]]
id = "design"
tool = "primer_design"
save_as = "primers"
args = {{ record = "${{inputs.template}}", mode = "overhang", target_start = "${{inputs.target_start}}", target_end = "${{inputs.target_end}}", fwd_tail = "GCGCGAATTC" }}

[[pipeline]]
id = "amplify"
tool = "pcr"
save_as = "amplicon"
args = {{ record = "${{inputs.template}}", fwd_primer = "${{steps.primers.best_pair.forward.sequence}}", rev_primer = "${{steps.primers.best_pair.reverse.sequence}}", product_name = "custom_amp" }}

[[pipeline]]
id = "check_digest"
tool = "digest"
when = "inputs.run_digest"
save_as = "digestion"
args = {{ record = "${{steps.amplicon.record}}", enzymes = "${{inputs.digest_enzymes}}" }}

[[outputs]]
id = "amplicon"
title = "Amplified Product"
kind = "construct"

[[outputs]]
id = "gel"
title = "Amplicon Digest Gel"
kind = "gel"

[settings_schema.target_tm]
type = "number"
min = 45.0
max = 72.0

[settings_schema.polymerase]
type = "string"
options = ["Q5", "Phusion", "Taq"]

[settings_schema.gel_percent]
type = "number"
min = 0.6
max = 3.0
""",
        encoding="utf-8",
    )
    (wdir / "settings.toml").write_text(
        f"""# Settings for custom pipeline wizard
# {ATTRIBUTION}

polymerase = "Q5"
target_tm = 60.0
gel_percent = 1.2
""",
        encoding="utf-8",
    )
    (wdir / "README.md").write_text(
        f"""# Custom TOML PCR + Digest Wizard (`{wizard_id}`)

{ATTRIBUTION}

Pure TOML-defined pipeline wizard discovered and executed without Python code modifications.
""",
        encoding="utf-8",
    )
    return wdir


def test_custom_toml_pipeline_discovery_validation_and_execution(
    tmp_path: Path, monkeypatch: Any
) -> None:
    wdir = _write_custom_pipeline_wizard(tmp_path)
    monkeypatch.setenv("NUKLAIN_WIZARDS_DIR", str(tmp_path))

    registry = WizardRegistry.discover(strict=True)
    assert registry.validate_wizard_dir(wdir) == []
    assert [w.manifest.wizard_id for w in registry.list_wizards()] == ["custom_pcr_digest"]

    # Validate TOML settings persistence + bounds validation
    updated = registry.update_wizard_settings("custom_pcr_digest", {"target_tm": 62.0})
    assert updated.settings["target_tm"] == 62.0
    with pytest.raises(WizardValidationError):
        registry.update_wizard_settings("custom_pcr_digest", {"target_tm": 99.0})

    rng = random.Random(131)
    tpl = "".join(rng.choice("ACGT") for _ in range(360))
    tpl_rec = SequenceRecord.from_sequence(tpl, id="pCustomTpl", topology="linear")

    engine = WizardEngine(registry)
    res = engine.run(
        WizardRunRequest(
            wizard_id="custom_pcr_digest",
            open_records={"pCustomTpl": tpl_rec.model_dump(mode="json")},
            inputs={
                "template": "pCustomTpl",
                "target_start": 40,
                "target_end": 300,
                "run_digest": True,
                "digest_enzymes": "EcoRI",
            },
        )
    )
    assert res.status in {"ok", "warning"}
    assert [s["step_id"] for s in res.step_logs] == ["design", "amplify", "check_digest"]
    assert len(res.constructs) >= 1
    assert res.metrics["digestion"]["cut_count"] >= 1
    assert len(res.gel_lanes) >= 1

    # Conditional `when = "inputs.run_digest"` skips digest step when false
    skip_res = engine.run(
        WizardRunRequest(
            wizard_id="custom_pcr_digest",
            inputs={
                "template": tpl,
                "target_start": 40,
                "target_end": 300,
                "run_digest": False,
            },
        )
    )
    assert skip_res.status in {"ok", "warning"}
    assert skip_res.step_logs[2]["status"] == "skipped"


def test_validate_wizard_dir_rejects_missing_attribution_and_unknown_tool(tmp_path: Path) -> None:
    bad_dir = _write_custom_pipeline_wizard(tmp_path, wizard_id="broken_custom")
    (bad_dir / "README.md").write_text("# No attribution here\n", encoding="utf-8")
    wtoml = (bad_dir / "wizard.toml").read_text(encoding="utf-8")
    (bad_dir / "wizard.toml").write_text(
        wtoml.replace('tool = "digest"', 'tool = "nonexistent_bio_tool"'),
        encoding="utf-8",
    )

    registry = WizardRegistry(wizards_dirs=[])
    issues = registry.validate_wizard_dir(bad_dir)
    assert any("attribution" in msg.lower() for msg in issues)
    assert any("nonexistent_bio_tool" in msg for msg in issues)
