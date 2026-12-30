"""Tests for the Sanger / Contig Sequence Verification Wizard (`sequence_verification`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import random
from pathlib import Path
from types import SimpleNamespace
from typing import Any

from Bio import SeqIO
from nuklain.model.intervals import reverse_complement
from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.wizards import WizardEngine, WizardRegistry, WizardRunRequest


def _make_plasmid_ref() -> SequenceRecord:
    rng = random.Random(91)
    seq = "".join(rng.choice("ACGT") for _ in range(500))
    return SequenceRecord.from_sequence(
        seq,
        id="pRef",
        topology="circular",
        features=[Feature(id="geneA", type="CDS", label="geneA", start=150, end=350, strand=1)],
    )


def test_sequence_verification_clean_wraparound_and_revcomp() -> None:
    registry = WizardRegistry.discover(strict=True)
    assert registry.validate_wizard_dir(registry.get_wizard("sequence_verification").dir_path) == []

    ref = _make_plasmid_ref()
    ref_seq = ref.sequence_str()
    # Read 1 covers [0, 300), Read 2 reverse-complement covers origin wrap [280, 500) + [0, 60)
    r1 = ref_seq[0:300]
    r2_rc = reverse_complement(ref_seq[280:500] + ref_seq[0:60])

    engine = WizardEngine(registry)
    res = engine.run(
        WizardRunRequest(
            wizard_id="sequence_verification",
            inputs={
                "reference": ref.model_dump(mode="json"),
                "reads": [
                    {"id": "fwd_read", "sequence": r1},
                    {"id": "rev_origin_read", "sequence": r2_rc},
                ],
            },
        )
    )
    assert res.status == "ok"
    assert res.metrics["coverage_pct"] == 100.0
    assert res.metrics["variant_count"] == 0
    assert res.metrics["pass_count"] == 2
    aln_rows = next(t for t in res.tables if t["id"] == "read_alignments")["rows"]
    assert [r["orientation"] for r in aln_rows] == ["+", "-"]


def test_sequence_verification_flags_snp_indel_gap_and_ab1_read(
    tmp_path: Path, monkeypatch: Any
) -> None:
    ref = _make_plasmid_ref()
    ref_seq = ref.sequence_str()

    # Introduce 1 SNP and 1 base deletion inside geneA [150..350]
    mut_slice = list(ref_seq[150:280])
    mut_slice[20] = "A" if mut_slice[20] != "A" else "G"
    del mut_slice[60]
    mutated_read = "".join(mut_slice)

    ab1_file = tmp_path / "clone1.ab1"
    ab1_file.write_bytes(b"ABIF_STUB")

    def _fake_seqio_read(path_str: str, fmt: str) -> Any:
        assert fmt == "abi"
        return SimpleNamespace(
            seq=mutated_read,
            letter_annotations={"phred_quality": [45] * len(mutated_read)},
        )

    monkeypatch.setattr(SeqIO, "read", _fake_seqio_read)

    engine = WizardEngine(WizardRegistry.discover())
    res = engine.run(
        WizardRunRequest(
            wizard_id="sequence_verification",
            inputs={
                "reference": ref.model_dump(mode="json"),
                "reads": [str(ab1_file)],
            },
            settings_overrides={"min_identity_pct": 99.0},
        )
    )
    assert res.status == "warning"
    assert res.metrics["variant_count"] >= 2
    assert res.metrics["gap_count"] >= 1
    assert res.metrics["fail_count"] == 1
    variants_rows = next(t for t in res.tables if t["id"] == "variants")["rows"]
    assert any(v["kind"] == "SNP" for v in variants_rows)
    assert any("DEL" in v["kind"] for v in variants_rows)


def test_sequence_verification_invalid_read_error() -> None:
    ref = _make_plasmid_ref()
    engine = WizardEngine(WizardRegistry.discover())
    err = engine.run(
        WizardRunRequest(
            wizard_id="sequence_verification",
            inputs={"reference": ref.model_dump(mode="json"), "reads": ["NOT_VALID_DNA_123"]},
        )
    )
    assert err.status == "error"
