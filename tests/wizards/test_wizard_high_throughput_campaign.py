"""Tests for the High-Throughput Combinatorial Campaign & Plate Wizard (`high_throughput_campaign`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import csv
import io
import random
from pathlib import Path

from nuklain.model.sequence import SequenceRecord
from nuklain.wizards import WizardEngine, WizardRegistry, WizardRunRequest


def _rand_part(seed: int, length: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def test_high_throughput_campaign_96_and_384_plate_heatmap_and_csv(tmp_path: Path) -> None:
    registry = WizardRegistry.discover(strict=True)
    assert registry.validate_wizard_dir(registry.get_wizard("high_throughput_campaign").dir_path) == []

    vectors = [
        SequenceRecord.from_sequence(_rand_part(111, 140), id="pVecA", topology="linear").model_dump(mode="json"),
        SequenceRecord.from_sequence(_rand_part(112, 140), id="pVecB", topology="linear").model_dump(mode="json"),
    ]
    inserts = [
        SequenceRecord.from_sequence(_rand_part(113, 120), id="ins1", topology="linear").model_dump(mode="json"),
        SequenceRecord.from_sequence(_rand_part(114, 120), id="ins2", topology="linear").model_dump(mode="json"),
        SequenceRecord.from_sequence(_rand_part(115, 120), id="ins3", topology="linear").model_dump(mode="json"),
    ]

    engine = WizardEngine(registry)
    req_96 = WizardRunRequest(
        wizard_id="high_throughput_campaign",
        inputs={
            "vectors": vectors,
            "inserts": inserts,
            "edits": "WT, His6",
            "assembly_method": "gibson",
            "plate_format": "96",
            "campaign_name": "screen_alpha",
        },
        out_dir=str(tmp_path),
    )

    # Preview must NOT write CSV artifact to disk
    prev = engine.preview(req_96)
    assert prev.plate_heatmap is not None
    assert not (tmp_path / "screen_alpha_plate_96.csv").exists()

    # Run writes CSV artifact and emits full 96-well heatmap
    res = engine.run(req_96)
    assert res.status in {"ok", "warning"}
    assert res.metrics["total_constructs"] == 12  # 2 x 3 x 2
    assert res.plate_heatmap is not None
    assert res.plate_heatmap["plate_format"] == 96
    assert len(res.plate_heatmap["rows"]) == 8
    assert len(res.plate_heatmap["cols"]) == 12
    assert len(res.plate_heatmap["wells"]) == 12
    assert res.plate_heatmap["wells"][0]["well"] == "A01"
    assert res.plate_heatmap["wells"][11]["well"] == "A12"

    csv_path = tmp_path / "screen_alpha_plate_96.csv"
    assert csv_path.is_file()
    parsed = list(csv.DictReader(io.StringIO(csv_path.read_text(encoding="utf-8"))))
    assert len(parsed) == 12

    report_path = tmp_path / "screen_alpha_qc_report.html"
    archive_path = tmp_path / "screen_alpha_constructs.nkl.json"
    assert report_path.is_file()
    assert archive_path.is_file()
    assert "screen_alpha" in report_path.read_text(encoding="utf-8")
    import json

    archive_data = json.loads(archive_path.read_text(encoding="utf-8"))
    assert archive_data["format"] == "nuklain_archive"
    assert archive_data["total_constructs"] == 12
    assert len(archive_data["constructs"]) == 12
    assert any(a.get("kind") == "report" for a in res.artifacts)
    assert any(a.get("kind") == "json" for a in res.artifacts)

    # Verify 384-well grid geometry & GC settings override flagging warnings
    res_384 = engine.run(
        WizardRunRequest(
            wizard_id="high_throughput_campaign",
            inputs={
                "vectors": vectors,
                "inserts": inserts,
                "edits": "WT, His6, FLAG",
                "assembly_method": "gibson",
                "plate_format": "384",
                "campaign_name": "screen_beta",
            },
            settings_overrides={"min_gc_pct": 58.0, "max_gc_pct": 60.0},
        )
    )
    assert res_384.status == "warning"
    assert res_384.plate_heatmap is not None
    assert res_384.plate_heatmap["plate_format"] == 384
    assert len(res_384.plate_heatmap["rows"]) == 16
    assert len(res_384.plate_heatmap["cols"]) == 24
    assert len(res_384.plate_heatmap["wells"]) == 18  # 2 x 3 x 3
    assert res_384.metrics["warn_count"] > 0


def test_high_throughput_campaign_invalid_plate_cap_error() -> None:
    engine = WizardEngine(WizardRegistry.discover())
    err = engine.run(
        WizardRunRequest(
            wizard_id="high_throughput_campaign",
            inputs={
                "vectors": [_rand_part(121, 100), _rand_part(122, 100)],
                "inserts": [_rand_part(123, 100), _rand_part(124, 100)],
                "edits": "WT, His6",
            },
            settings_overrides={"max_wells_per_plate": 4},
        )
    )
    assert err.status == "error"
    assert "exceeds max_wells_per_plate" in err.summary
