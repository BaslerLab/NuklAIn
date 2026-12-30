"""Tests for the Bacterial Allelic Exchange Knockout Wizard (`allelic_exchange_knockout`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import random

from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.wizards import WizardEngine, WizardRegistry, WizardRunRequest


def _make_operon_genome() -> tuple[SequenceRecord, SequenceRecord]:
    rng = random.Random(401)
    # Operon where geneB overlaps geneA by 4 bp (ATGA) and geneC is clean downstream
    seq = "".join(rng.choice("ACGT") for _ in range(3600))
    feats = [
        Feature(id="geneA", label="geneA", type="CDS", start=700, end=1204, strand=1),
        Feature(id="geneB", label="geneB", type="CDS", start=1200, end=1700, strand=1),
        Feature(id="geneC", label="geneC", type="CDS", start=2200, end=2700, strand=1),
    ]
    genome = SequenceRecord.from_sequence(seq, id="chr_operon", topology="circular", features=feats)
    suicide = SequenceRecord.from_sequence(
        "".join(rng.choice("ACGT") for _ in range(1500)),
        id="pK18mobsacB",
        topology="circular",
    )
    return genome, suicide


def test_allelic_exchange_knockout_pilot_and_batch_with_overlap_warning() -> None:
    registry = WizardRegistry.discover(strict=True)
    assert (
        registry.validate_wizard_dir(registry.get_wizard("allelic_exchange_knockout").dir_path)
        == []
    )

    genome, suicide = _make_operon_genome()
    engine = WizardEngine(registry)

    # Pilot on geneB -> detects 4 bp overlap with neighboring geneA
    pilot = engine.run(
        WizardRunRequest(
            wizard_id="allelic_exchange_knockout",
            mode="pilot_one",
            pilot_target="geneB",
            inputs={
                "genome_construct": genome.model_dump(mode="json"),
                "suicide_vector": suicide.model_dump(mode="json"),
                "target_genes": "geneB, geneC",
                "arm_length_bp": 400,
            },
        )
    )
    assert pilot.status in {"ok", "warning"}, pilot.summary
    assert pilot.pilot_report is not None
    assert pilot.pilot_report["pilot_target"] == "geneB"
    assert pilot.pilot_report["has_neighbor_overlap"] is True
    assert any("overlaps neighboring ORF" in n for n in pilot.pilot_report["boundary_notes"])
    assert set(pilot.pilot_report["primers"].keys()) == {"UF", "UR", "DF", "DR", "Screen_F", "Screen_R"}
    # Plasmid size = 1500 vector + 400 UP + 400 DOWN = 2300 bp
    assert pilot.pilot_report["plasmid_bp"] == 2300
    assert pilot.pilot_report["wt_band_bp"] - pilot.pilot_report["ko_band_bp"] == 500
    assert len(pilot.gel_lanes) == 3  # Ladder + WT + KO

    # Scale batch across both geneB and geneC
    batch = engine.run(
        WizardRunRequest(
            wizard_id="allelic_exchange_knockout",
            mode="batch_scale",
            inputs={
                "genome_construct": genome.model_dump(mode="json"),
                "suicide_vector": suicide.model_dump(mode="json"),
                "target_genes": "geneB, geneC",
                "arm_length_bp": 400,
            },
        )
    )
    assert batch.status == "warning"  # geneB overlap warning propagated
    assert batch.batch_summary is not None
    assert batch.batch_summary["processed_genes"] == 2
    assert batch.batch_summary["overlap_warnings"] == 1
    assert len(batch.constructs) == 2
    assert batch.plate_heatmap is not None
    assert len(batch.plate_heatmap["wells"]) == 2
    scr_rows = next(t for t in batch.tables if t["id"] == "screening_pcr")["rows"]
    assert [r["delta_bp"] for r in scr_rows] == [500, 500]


def test_allelic_exchange_knockout_coordinate_locus_span() -> None:
    genome, suicide = _make_operon_genome()
    engine = WizardEngine(WizardRegistry.discover())
    res = engine.run(
        WizardRunRequest(
            wizard_id="allelic_exchange_knockout",
            inputs={
                "genome_construct": genome.model_dump(mode="json"),
                "suicide_vector": suicide.model_dump(mode="json"),
                "target_genes": "2200..2700",
                "arm_length_bp": 350,
            },
        )
    )
    assert res.status == "ok"
    assert res.metrics["wt_band_bp"] - res.metrics["ko_band_bp"] == 500
