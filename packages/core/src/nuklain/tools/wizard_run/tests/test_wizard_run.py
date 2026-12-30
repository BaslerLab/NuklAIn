"""Unit tests for the `wizard_run` tool and lazy `nuklain.wizards` delegation.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import sys
import types
from pathlib import Path

import pytest

from nuklain.registry.spec import ActionContext
from nuklain.tools.wizard_run.schema import WizardAction, WizardRunInput, WizardRunSettings
from nuklain.tools.wizard_run.tool import execute


def test_wizard_run_requires_wizard_id_for_non_list_actions(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path, surface="python")
    actions: tuple[WizardAction, ...] = (
        "describe",
        "read_settings",
        "pilot_one",
        "run_batch",
        "run",
        "update_settings",
    )
    for action in actions:
        with pytest.raises(ValueError, match="wizard_id"):
            execute(WizardRunInput(action=action), WizardRunSettings(), ctx)


def test_wizard_run_delegates_to_registry_and_engine(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    recorded_runs: list[dict[str, object]] = []

    class FakeWizardRegistry:
        def __init__(self, workspace_root: Path) -> None:
            self.workspace_root = workspace_root

        def list_wizards(self) -> list[dict[str, object]]:
            return [{"id": "pcr_primer", "title": "PCR & Primers"}]

        def describe(self, wizard_id: str) -> dict[str, object]:
            return {"id": wizard_id, "settings": {"target_tm_c": 60.0}}

        def update_settings(self, wizard_id: str, patch: dict[str, object]) -> dict[str, object]:
            return {"wizard_id": wizard_id, **patch}

    class FakeWizardEngine:
        def __init__(self, registry: FakeWizardRegistry, workspace_root: Path) -> None:
            self.registry = registry
            self.workspace_root = workspace_root

        def run(
            self,
            wizard_id: str,
            *,
            inputs: dict[str, object],
            settings_patch: dict[str, object],
            out_dir: Path | None = None,
        ) -> dict[str, object]:
            recorded_runs.append(
                {
                    "wizard_id": wizard_id,
                    "inputs": inputs,
                    "settings_patch": settings_patch,
                    "out_dir": str(out_dir) if out_dir else None,
                }
            )
            return {"constructs": [{"id": "amplicon_1"}], "warnings": []}

    fake_mod = types.ModuleType("nuklain.wizards")
    fake_mod.WizardRegistry = FakeWizardRegistry  # type: ignore[attr-defined]
    fake_mod.WizardEngine = FakeWizardEngine  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "nuklain.wizards", fake_mod)

    ctx = ActionContext(workspace_root=tmp_path, surface="fred")
    listed = execute(WizardRunInput(action="list"), WizardRunSettings(), ctx)
    assert listed.status == "ok"
    assert listed.wizards == [{"id": "pcr_primer", "title": "PCR & Primers"}]

    described = execute(
        WizardRunInput(action="describe", wizard_id="pcr_primer"),
        WizardRunSettings(),
        ctx,
    )
    assert described.definition == {"id": "pcr_primer", "settings": {"target_tm_c": 60.0}}
    assert described.settings == {"target_tm_c": 60.0}

    updated = execute(
        WizardRunInput(
            action="update_settings",
            wizard_id="pcr_primer",
            settings_patch={"target_tm_c": 62.5},
        ),
        WizardRunSettings(),
        ctx,
    )
    assert updated.settings == {"wizard_id": "pcr_primer", "target_tm_c": 62.5}

    ran = execute(
        WizardRunInput(
            action="run",
            wizard_id="pcr_primer",
            inputs={"construct_id": "pNKL"},
            settings_patch={"target_tm_c": 62.5},
            out_dir="out/pcr",
        ),
        WizardRunSettings(),
        ctx,
    )
    assert ran.status == "ok"
    assert ran.result == {"constructs": [{"id": "amplicon_1"}], "warnings": []}
    assert recorded_runs == [
        {
            "wizard_id": "pcr_primer",
            "inputs": {"construct_id": "pNKL"},
            "settings_patch": {"target_tm_c": 62.5},
            "out_dir": "out/pcr",
        }
    ]


def test_wizard_run_real_pcr_primer_execution(tmp_path: Path) -> None:
    """Non-mocked integration test running `list`, `describe`, and `pcr_primer` via real `WizardEngine`."""
    ctx = ActionContext(workspace_root=tmp_path, surface="fred")

    listed = execute(WizardRunInput(action="list"), WizardRunSettings(), ctx)
    assert listed.status == "ok"
    wizard_ids = {item["manifest"]["wizard_id"] for item in listed.wizards}
    assert "pcr_primer" in wizard_ids
    assert len(wizard_ids) >= 8

    described = execute(
        WizardRunInput(action="describe", wizard_id="pcr_primer"),
        WizardRunSettings(),
        ctx,
    )
    assert described.status == "ok"
    assert described.definition is not None
    assert described.definition["manifest"]["wizard_id"] == "pcr_primer"
    assert described.settings is not None

    # 300 bp non-repetitive synthetic DNA with balanced GC content for primer design.
    template_seq = (
        "ACGTGCATGCTAGCTAGTCA"  # 20
        "TTCGAGACGTAGCATCGATC"  # 40
        "CATGGCTAGCTAGCGTACGT"  # 60
        "GATCCTAGCTGATCGTAGCA"  # 80
        "TGACGTACGTAGCATGCATG"  # 100
        "CGTACGTAGCTAGCTGATCG"  # 120
        "ATGCTAGCATGCATGCTAGC"  # 140
        "GCTAGCATGCATCGTAGCTA"  # 160
        "TCGTAGCTGATCGTAGCTAG"  # 180
        "AGCTGATCGATCGATGCTAG"  # 200
        "CATGCATGCAGTCGTACGTA"  # 220
        "GTACGTAGCTGCTAGCATGC"  # 240
        "ATCGATCGATGCTAGCTAGC"  # 260
        "GCTAGCTAGCATGCATCGAT"  # 280
        "TGCATGCATGCATGCTAGCT"  # 300
    )
    ran = execute(
        WizardRunInput(
            action="run",
            wizard_id="pcr_primer",
            inputs={
                "template": template_seq,
                "input_mode": "design_pair",
                "target_start": 30,
                "target_end": 250,
                "product_name": "amp_test",
            },
            out_dir="out/pcr",
        ),
        WizardRunSettings(),
        ctx,
    )
    assert ran.status in {"ok", "warning"}, f"Unexpected error: {ran.summary} / {ran.result}"
    assert ran.result is not None
    assert len(ran.result["constructs"]) >= 1
    assert len(ran.result["tables"]) >= 1
    assert len(ran.result["gel_lanes"]) >= 1
    assert ran.result["metrics"]["amplicon_bp"] > 0


def test_wizard_run_read_settings_pilot_one_run_batch_and_write_campaign_plan(
    tmp_path: Path,
) -> None:
    """Verify Wave 5 actions: read_settings, pilot_one, run_batch, and write_campaign_plan."""
    import random

    from nuklain.model import Feature, SequenceRecord
    from nuklain.pipeline.schema import load_campaign_plan

    ctx = ActionContext(workspace_root=tmp_path, surface="fred")

    read_res = execute(
        WizardRunInput(action="read_settings", wizard_id="genome_orf_library"),
        WizardRunSettings(),
        ctx,
    )
    assert read_res.status == "ok"
    assert read_res.definition is not None
    assert read_res.definition["manifest"]["wizard_id"] == "genome_orf_library"
    assert read_res.settings is not None
    assert read_res.settings["genetic_code"] == 11
    assert read_res.settings_schema is not None
    assert "cloning_method" in read_res.settings_schema

    rng = random.Random(501)
    orfs = [
        "ATG" + "".join(rng.choice("ACGT") for _ in range(114)) + "TAA",
        "GTG" + "".join(rng.choice("ACGT") for _ in range(114)) + "TGA",
    ]
    genome_seq = "".join(rng.choice("ACGT") for _ in range(60)) + orfs[0] + ("ACGT" * 15) + orfs[1] + ("TGCA" * 15)
    feats = [
        Feature(id="geneA", label="geneA", type="CDS", start=60, end=60 + len(orfs[0]), strand=1),
        Feature(
            id="geneB",
            label="geneB",
            type="CDS",
            start=60 + len(orfs[0]) + 60,
            end=60 + len(orfs[0]) + 60 + len(orfs[1]),
            strand=1,
        ),
    ]
    genome = SequenceRecord.from_sequence(genome_seq, id="chr_mini", topology="circular", features=feats)
    vec = SequenceRecord.from_sequence("".join(rng.choice("ACGT") for _ in range(600)), id="pEntry", topology="circular")

    pilot = execute(
        WizardRunInput(
            action="pilot_one",
            wizard_id="genome_orf_library",
            pilot_target="geneB",
            inputs={
                "source_construct": genome.model_dump(mode="json"),
                "destination_vector": vec.model_dump(mode="json"),
                "normalize_alt_start_to_atg": True,
                "strip_stop_codon": True,
            },
            out_dir="out/pilot_should_not_write",
        ),
        WizardRunSettings(),
        ctx,
    )
    assert pilot.status in {"ok", "warning"}
    assert pilot.result is not None
    assert pilot.result["pilot_report"]["pilot_target"] == "geneB"
    assert not (tmp_path / "out/pilot_should_not_write").exists()

    batch = execute(
        WizardRunInput(
            action="run_batch",
            wizard_id="genome_orf_library",
            inputs={
                "source_construct": genome.model_dump(mode="json"),
                "destination_vector": vec.model_dump(mode="json"),
                "normalize_alt_start_to_atg": True,
                "strip_stop_codon": True,
            },
            out_dir="out/batch_orfs",
        ),
        WizardRunSettings(),
        ctx,
    )
    assert batch.status in {"ok", "warning"}
    assert batch.result is not None
    assert batch.result["batch_summary"]["processed_orfs"] == 2
    assert (tmp_path / "out/batch_orfs/primers_order.tsv").is_file()
    assert (tmp_path / "out/batch_orfs/constructs_qc.tsv").is_file()

    plan_res = execute(
        WizardRunInput(
            action="write_campaign_plan",
            plan_path="plans/my_library.nklplan.toml",
            plan_data={
                "campaign_name": "mini_orf_lib",
                "inputs": {"backbone": "pEntry.nkl", "inserts": "orfs.fa"},
                "backbone_prep": {"method": "digest", "enzymes": ["EcoRI"]},
                "assembly": {"method": "gibson", "overlap_bp": 20},
                "outputs": {"dir": "out/campaign"},
            },
        ),
        WizardRunSettings(),
        ctx,
    )
    assert plan_res.status == "ok"
    assert plan_res.plan_path is not None
    written = Path(plan_res.plan_path)
    assert written.is_file()
    loaded = load_campaign_plan(written)
    assert loaded.campaign_name == "mini_orf_lib"

    with pytest.raises(ValueError, match="escapes workspace"):
        execute(
            WizardRunInput(
                action="write_campaign_plan",
                plan_path="../outside.nklplan.toml",
                plan_data={
                    "campaign_name": "escape",
                    "inputs": {"backbone": "v.nkl", "inserts": "i.fa"},
                    "backbone_prep": {"method": "cut_coords", "cut_start": 0},
                },
            ),
            WizardRunSettings(),
            ctx,
        )
