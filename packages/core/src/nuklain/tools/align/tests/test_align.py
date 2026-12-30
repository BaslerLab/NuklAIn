"""Core contract and algorithm unit tests for `nuklain.tools.align`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path

from nuklain.model import Feature, SequenceRecord, reverse_complement
from nuklain.registry import ActionContext
from nuklain.tools.align import InputModel, SettingsModel, execute


def test_align_pairwise_circular_and_cds_impacts() -> None:
    orf = "ATGGCTGCTAAATTTTAA"  # M A A K F *
    backbone = "GCTAGCATGCATGCTAGCTAGCATGCATGCTAGCTAGCATGC" * 2
    seq = backbone + orf
    cds_start = len(backbone)
    ref = SequenceRecord.from_sequence(
        seq,
        id="pSynCds",
        topology="circular",
        features=[Feature(id="orf1", label="orf1", type="CDS", start=cds_start, end=len(seq), strand=1)],
    )
    # Missense + nonsense in query wrapping origin
    q_mut = seq[cds_start:].replace("AAA", "CAA", 1) + seq[:20]  # K4Q missense across origin
    out = execute(
        InputModel(mode="pairwise", reference=ref, query_sequence=q_mut),
        SettingsModel(),
        ActionContext(workspace_root=Path(".")),
    )
    assert out.pairwise is not None
    assert out.pairwise.wraps_origin is True
    assert out.pairwise.strand == 1
    assert len(out.variants) == 1
    assert out.variants[0].cds_impacts[0].impact == "missense"
    assert out.variants[0].cds_impacts[0].ref_aa == "K"
    assert out.variants[0].cds_impacts[0].alt_aa == "Q"

    # Reverse-complement frameshift
    q_rc_fs = reverse_complement(seq[cds_start : cds_start + 6] + seq[cds_start + 7 :])
    out_fs = execute(
        InputModel(mode="pairwise", reference=ref, query_sequence=q_rc_fs),
        SettingsModel(),
        ActionContext(workspace_root=Path(".")),
    )
    assert out_fs.pairwise is not None
    assert out_fs.pairwise.strand == -1
    assert any(imp.impact == "frameshift" for v in out_fs.variants for imp in v.cds_impacts)


def test_align_msa_iupac_consensus() -> None:
    seqs = [
        "ATGGCTAGCAAAGGTGAACTG",
        "ATGGCTGGCAAAGGTGAACTG",
        "ATGGCTAGCAAAGGCGAACTG",
    ]
    out = execute(
        InputModel(mode="msa", sequences=seqs),
        SettingsModel(),
        ActionContext(workspace_root=Path(".")),
    )
    assert out.msa is not None
    assert out.msa.iupac_consensus[6] == "R"  # A/G -> R
    assert out.msa.iupac_consensus[14] == "Y"  # T/C -> Y
    assert len(out.msa.pairwise_identity_matrix) == 3
    assert out.record is not None
