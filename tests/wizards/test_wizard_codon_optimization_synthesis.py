"""Tests for the Codon Optimization & Synthesis Tiling Wizard (`codon_optimization_synthesis`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.tools.translate.codon_tables import get_genetic_code
from nuklain.wizards import WizardEngine, WizardRegistry, WizardRunRequest


def _translate_strict(dna: str, code: int = 11) -> str:
    tbl = get_genetic_code(code)
    return "".join(tbl.translate_codon(dna[i : i + 3]) for i in range(0, len(dna), 3))


def test_codon_optimization_removes_forbidden_sites_and_homopolymers() -> None:
    registry = WizardRegistry.discover(strict=True)
    assert (
        registry.validate_wizard_dir(registry.get_wizard("codon_optimization_synthesis").dir_path)
        == []
    )

    # Deliberately pack rare E. coli codons + BsaI (GGTCTC), BsmBI (CGTCTC), EcoRI (GAATTC), BamHI (GGATCC),
    # plus poly-A (AAAAAA), poly-T (TTTTTT), poly-G (GGGGGG), poly-C (CCCCCC)
    bad_cds = (
        "ATG"
        + "ATAGGAAGGCTA" * 6          # rare E. coli codons (ATA, GGA, AGG, CTA)
        + "GGTCTC"                    # BsaI site (Gly-Ser)
        + "CGTCTC"                    # BsmBI site (Arg-Leu)
        + "GAATTC"                    # EcoRI site (Glu-Phe)
        + "GGATCC"                    # BamHI site (Gly-Ser)
        + "AAAAAA"                    # poly-A homopolymer (Lys-Lys)
        + "TTTTTT"                    # poly-T homopolymer (Phe-Phe)
        + "GGGGGG"                    # poly-G homopolymer (Gly-Gly)
        + "CCCCCC"                    # poly-C homopolymer (Pro-Pro)
        + "ATAGGAAGGCTA" * 10
        + "TAA"
    )
    assert len(bad_cds) % 3 == 0
    orig_prot = _translate_strict(bad_cds, code=11)

    rec = SequenceRecord.from_sequence(
        bad_cds,
        id="bad_gene",
        topology="linear",
        features=[Feature(id="bad_gene", label="bad_gene", type="CDS", start=0, end=len(bad_cds), strand=1)],
    )
    engine = WizardEngine(registry)
    res = engine.run(
        WizardRunRequest(
            wizard_id="codon_optimization_synthesis",
            inputs={
                "cds_construct": rec.model_dump(mode="json"),
                "host_organism": "ecoli_k12",
                "avoid_enzymes": "BsaI, BsmBI, EcoRI, BamHI",
                "max_homopolymer_bp": 5,
                "max_tile_bp": 1500,
                "product_name": "opt_gene",
            },
        )
    )
    assert res.status == "ok", res.summary
    assert res.metrics["remaining_forbidden_sites"] == 0
    assert res.metrics["remaining_homopolymers_ge6"] == 0
    assert res.metrics["optimized_cai"] > res.metrics["orig_cai"]
    assert res.metrics["aa_identity_pct"] == 100.0
    assert res.metrics["tile_count"] == 1

    opt_dna = "".join(res.constructs[0]["current"]["seq"])
    assert len(opt_dna) == len(bad_cds)
    assert _translate_strict(opt_dna, code=11) == orig_prot
    for motif in ("GGTCTC", "GAGACC", "CGTCTC", "GAGACG", "GAATTC", "GGATCC", "AAAAAA", "TTTTTT", "GGGGGG", "CCCCCC"):
        assert motif not in opt_dna


def test_codon_optimization_synthesis_tiling_gibson_and_golden_gate() -> None:
    engine = WizardEngine(WizardRegistry.discover())
    # 1,800 bp CDS -> exceeds max_tile_bp=700 -> tiles into >= 3 overlapping synthesis fragments
    long_cds = "ATG" + ("GCTGAATTCAAGGGTATCGACCTG" * 74) + "AGCGCTTAA"
    assert len(long_cds) % 3 == 0
    rec = SequenceRecord.from_sequence(long_cds, id="long_cds", topology="linear")

    gib_res = engine.run(
        WizardRunRequest(
            wizard_id="codon_optimization_synthesis",
            inputs={
                "cds_construct": rec.model_dump(mode="json"),
                "host_organism": "human",
                "avoid_enzymes": "BsaI",
                "max_tile_bp": 700,
                "tile_overlap_bp": 30,
                "tile_adapter_mode": "gibson",
            },
        )
    )
    assert gib_res.status == "ok", gib_res.summary
    assert gib_res.metrics["tile_count"] >= 3
    tiles = next(t for t in gib_res.tables if t["id"] == "synthesis_tiles")["rows"]
    for idx in range(len(tiles) - 1):
        assert tiles[idx]["overlap_next_bp"] >= 25
        ov = tiles[idx]["overlap_next_bp"]
        assert tiles[idx]["sequence"][-ov:] == tiles[idx + 1]["sequence"][:ov]

    gg_res = engine.run(
        WizardRunRequest(
            wizard_id="codon_optimization_synthesis",
            inputs={
                "cds_construct": rec.model_dump(mode="json"),
                "host_organism": "s_cerevisiae",
                "avoid_enzymes": "EcoRI",
                "max_tile_bp": 700,
                "tile_adapter_mode": "golden_gate",
            },
        )
    )
    assert gg_res.status == "ok", gg_res.summary
    assert gg_res.metrics["tile_count"] >= 3
    gg_tiles = next(t for t in gg_res.tables if t["id"] == "synthesis_tiles")["rows"]
    assert all(row["five_prime_adapter"].startswith("GACTGGTCTC") for row in gg_tiles)
    assert all(row["overlap_next_bp"] == 4 for row in gg_tiles[:-1])
