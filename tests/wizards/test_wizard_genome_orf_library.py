"""Tests for the Genome & Multi-ORF Library Cloning Wizard and CDS modifiers.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import csv
import io
import random
from pathlib import Path

from nuklain.identity import find_repo_root
from nuklain.journal import ChangeJournal
from nuklain.model.intervals import reverse_complement
from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.pipeline.schema import loads_campaign_plan
from nuklain.wizards import WizardEngine, WizardRegistry, WizardRunRequest
from nuklain.wizards.modifiers import (
    CdsModifierConfig,
    apply_cds_modifiers,
    register_cds_modifier_hook,
    unregister_cds_modifier_hook,
)


def _rand_codons(rng: random.Random, n_internal: int) -> str:
    sense = [
        "GCT", "GCC", "GCA", "GCG", "AAC", "GAC", "GAG", "TTC", "GGC", "CAC",
        "ATC", "AAG", "CTG", "ATG", "CCG", "CAG", "CGT", "TCT", "ACC", "GTG",
    ]
    return "".join(rng.choice(sense) for _ in range(n_internal))


def _make_bacterial_chromosome(n_orfs: int = 305) -> tuple[SequenceRecord, SequenceRecord]:
    rng = random.Random(2026)
    parts: list[str] = []
    features: list[Feature] = []
    pos = 0
    alt_starts = ("ATG", "GTG", "TTG", "CTG")
    stops = ("TAA", "TAG", "TGA")

    spacer = "".join(rng.choice("ACGT") for _ in range(36))
    for i in range(1, n_orfs + 1):
        parts.append(spacer)
        pos += len(spacer)
        start_c = alt_starts[(i - 1) % len(alt_starts)]
        stop_c = stops[(i - 1) % len(stops)]
        orf_sense = f"{start_c}{_rand_codons(rng, 32)}{stop_c}"  # 102 bp
        if i % 4 == 0:
            chrom_chunk = reverse_complement(orf_sense)
            strand = -1
        else:
            chrom_chunk = orf_sense
            strand = 1
        parts.append(chrom_chunk)
        features.append(
            Feature(
                id=f"orf_{i:04d}",
                label=f"orf_{i:04d}",
                type="CDS",
                start=pos,
                end=pos + len(chrom_chunk),
                strand=strand,  # type: ignore[arg-type]
                qualifiers={"gene": f"gene_{i:04d}"},
            )
        )
        pos += len(chrom_chunk)

    parts.append(spacer)
    chrom_seq = "".join(parts)
    genome = SequenceRecord.from_sequence(
        chrom_seq,
        id="syn_bact_chr",
        topology="circular",
        features=features,
    )

    # Expression vector with N-terminal His6 tag near the 3' end of pos 0
    vec_body = "".join(rng.choice("ACGT") for _ in range(582))
    his_tag = "ATGCATCATCATCATCATCAT"  # 21 bp = 7 codons in-frame at end
    dest_vec = SequenceRecord.from_sequence(
        vec_body + his_tag,
        id="pDestHis",
        topology="circular",
        features=[
            Feature(
                id="His6_tag",
                label="His6_tag",
                type="CDS",
                start=len(vec_body),
                end=len(vec_body) + len(his_tag),
                strand=1,
            )
        ],
    )
    return genome, dest_vec


def test_cds_modifiers_and_extensible_hooks() -> None:
    feat = Feature(id="dnaA", label="dnaA", type="CDS", start=0, end=18, strand=1)
    native = "GTGAAATTCGGCTGCTAA"

    # Default config keeps native sequence unchanged
    seq_def, notes_def = apply_cds_modifiers(native, feat, CdsModifierConfig())
    assert seq_def == native
    assert notes_def == []

    # Normalize bacterial GTG->ATG + strip stop codon + 5' adapter
    cfg = CdsModifierConfig(
        normalize_alt_start_to_atg=True,
        strip_stop_codon=True,
        five_prime_adapter="GGATCC",
    )
    seq_mod, notes_mod = apply_cds_modifiers(native, feat, cfg)
    assert seq_mod == "GGATCCATGAAATTCGGCTGC"
    assert len(notes_mod) == 3

    # Custom hook registration
    register_cds_modifier_hook(
        "append_gs_linker",
        lambda s, f, c: (s + "GGTGGCGGT", f"Appended GS linker to {f.id}"),
    )
    try:
        seq_hook, notes_hook = apply_cds_modifiers(
            native,
            feat,
            CdsModifierConfig(strip_stop_codon=True, extra_hooks=["append_gs_linker"]),
        )
        assert seq_hook == "GTGAAATTCGGCTGCGGTGGCGGT"
        assert any("GS linker" in n for n in notes_hook)
    finally:
        unregister_cds_modifier_hook("append_gs_linker")


def test_registry_self_test_all_includes_12_wizards() -> None:
    registry = WizardRegistry.discover(strict=True)
    report = registry.self_test_all()
    assert report["ok"] is True
    assert report["failed"] == 0
    assert report["total"] >= 12
    wizard_ids = {w["wizard_id"] for w in report["wizards"]}
    assert {
        "genome_orf_library",
        "colony_pcr_diagnostic_digest",
        "allelic_exchange_knockout",
        "codon_optimization_synthesis",
    } <= wizard_ids


def test_genome_orf_library_305_orfs_pilot_batch_96_plates_and_journal_rollback(
    tmp_path: Path,
) -> None:
    repo_root = find_repo_root(Path(__file__))
    assert repo_root is not None
    registry = WizardRegistry(
        wizards_dirs=[repo_root / "configs" / "wizards"],
        repo_root=tmp_path,
        strict=True,
    )
    assert registry.validate_wizard_dir(registry.get_wizard("genome_orf_library").dir_path) == []

    genome, dest_vec = _make_bacterial_chromosome(305)
    engine = WizardEngine(registry)
    out_dir = tmp_path / "orf_lib_out"

    # Stage A: pilot_one on orf_0002 (GTG start, TGA stop) -> zero disk/journal side effects
    pilot_res = engine.run(
        WizardRunRequest(
            wizard_id="genome_orf_library",
            mode="pilot_one",
            pilot_target="orf_0002",
            record_journal=True,
            out_dir=str(out_dir),
            inputs={
                "source_construct": genome.model_dump(mode="json"),
                "destination_vector": dest_vec.model_dump(mode="json"),
                "cloning_method": "gibson",
                "normalize_alt_start_to_atg": True,
                "strip_stop_codon": True,
                "plate_format": "96",
            },
        )
    )
    assert pilot_res.status in {"ok", "warning"}, pilot_res.summary
    assert pilot_res.tx_id is None
    assert not out_dir.exists()
    assert pilot_res.pilot_report is not None
    assert pilot_res.pilot_report["pilot_target"] == "orf_0002"
    assert pilot_res.pilot_report["in_frame_ok"] is True
    assert pilot_res.pilot_report["total_matched_orfs"] == 305
    assert len(pilot_res.constructs) == 1
    piloted_seq = "".join(pilot_res.constructs[0]["current"]["seq"])
    # Destination vector (603 bp) + modified ORF (102 - 3 stop = 99 bp, GTG->ATG) = 702 bp
    assert len(piloted_seq) == 603 + 99
    assert piloted_seq[603:606] == "ATG"
    assert "|" in pilot_res.pilot_report["five_prime_junction_aa"]

    # Stage B: batch_scale across ALL 305 ORFs onto multi-plate 96-well layout + ChangeJournal
    batch_res = engine.run(
        WizardRunRequest(
            wizard_id="genome_orf_library",
            mode="batch_scale",
            record_journal=True,
            out_dir=str(out_dir),
            inputs={
                "source_construct": genome.model_dump(mode="json"),
                "destination_vector": dest_vec.model_dump(mode="json"),
                "cloning_method": "gibson",
                "normalize_alt_start_to_atg": True,
                "strip_stop_codon": True,
                "plate_format": "96",
            },
        )
    )
    assert batch_res.status in {"ok", "warning"}, batch_res.summary
    assert batch_res.tx_id is not None
    assert batch_res.batch_summary is not None
    assert batch_res.batch_summary["processed_orfs"] == 305
    assert batch_res.batch_summary["failed_count"] == 0
    assert batch_res.batch_summary["in_frame_count"] == 305
    assert (
        batch_res.batch_summary["passed_count"] + batch_res.batch_summary["warning_count"]
        == 305
    )
    assert batch_res.batch_summary["passed_count"] >= 180
    assert batch_res.batch_summary["construct_plates"] == 4  # ceil(305 / 96)
    assert batch_res.batch_summary["oligo_count"] == 610
    assert batch_res.batch_summary["oligo_plates"] == 7  # ceil(610 / 96)

    assert batch_res.plate_heatmap is not None
    assert batch_res.plate_heatmap["plate_format"] == 96
    assert len(batch_res.plate_heatmap["wells"]) == 305
    assert batch_res.plate_heatmap["wells"][0]["plate"] == 1
    assert batch_res.plate_heatmap["wells"][0]["well"] == "A01"
    assert batch_res.plate_heatmap["wells"][96]["plate"] == 2
    assert batch_res.plate_heatmap["wells"][96]["well"] == "A01"

    primers_tsv = out_dir / "primers_order.tsv"
    qc_tsv = out_dir / "constructs_qc.tsv"
    plan_toml = out_dir / "syn_bact_chr_library.nklplan.toml"
    assert primers_tsv.is_file()
    assert qc_tsv.is_file()
    assert plan_toml.is_file()

    primer_rows = list(csv.DictReader(io.StringIO(primers_tsv.read_text(encoding="utf-8")), delimiter="\t"))
    assert len(primer_rows) == 610
    assert {r["Plate"] for r in primer_rows} == {f"Plate_{p:02d}" for p in range(1, 8)}

    qc_rows = list(csv.DictReader(io.StringIO(qc_tsv.read_text(encoding="utf-8")), delimiter="\t"))
    assert len(qc_rows) == 305
    assert all(r["In_Frame_OK"] == "True" for r in qc_rows)

    parsed_plan = loads_campaign_plan(plan_toml.read_text(encoding="utf-8"))
    assert parsed_plan.campaign_name == "syn_bact_chr_orf_library"

    # Atomic ChangeJournal rollback removes all emitted files
    journal = ChangeJournal(tmp_path)
    journal.revert(batch_res.tx_id)
    assert not primers_tsv.exists()
    assert not qc_tsv.exists()
    assert not plan_toml.exists()


def test_genome_orf_library_golden_gate_and_restriction_ligation() -> None:
    registry = WizardRegistry.discover(strict=True)
    engine = WizardEngine(registry)

    # Small clean ORF without EcoRI/BamHI/BsaI sites
    orf_dna = "ATGGCTACCAAAGGTCTGGACGACGAATTTTAA"
    src = SequenceRecord.from_sequence(
        "ACGTACGTACGT" + orf_dna + "TGCATGCATGCA",
        id="src_orf",
        topology="linear",
        features=[Feature(id="g1", label="g1", type="CDS", start=12, end=12 + len(orf_dna), strand=1)],
    )

    # Golden Gate destination vector with BsaI stuffer
    gg_vec = SequenceRecord.from_sequence(
        "A" * 200 + "GGTCTCACCAT" + "T" * 40 + "AAGC" + "TGAGACC" + "C" * 200,
        id="pGG_dest",
        topology="circular",
    )
    gg_res = engine.run(
        WizardRunRequest(
            wizard_id="genome_orf_library",
            mode="batch_scale",
            inputs={
                "source_construct": src.model_dump(mode="json"),
                "destination_vector": gg_vec.model_dump(mode="json"),
                "cloning_method": "golden_gate",
                "min_orf_bp": 24,
            },
        )
    )
    assert gg_res.status in {"ok", "warning"}, gg_res.summary
    assert gg_res.batch_summary is not None
    assert gg_res.batch_summary["passed_count"] == 1

    # Restriction-Ligation destination vector with EcoRI + BamHI
    rl_vec = SequenceRecord.from_sequence(
        "A" * 250 + "GAATTC" + "T" * 40 + "GGATCC" + "C" * 250,
        id="pRL_dest",
        topology="circular",
    )
    rl_res = engine.run(
        WizardRunRequest(
            wizard_id="genome_orf_library",
            mode="batch_scale",
            inputs={
                "source_construct": src.model_dump(mode="json"),
                "destination_vector": rl_vec.model_dump(mode="json"),
                "cloning_method": "restriction_ligation",
                "vector_enzymes": "EcoRI, BamHI",
                "min_orf_bp": 24,
            },
        )
    )
    assert rl_res.status in {"ok", "warning"}, rl_res.summary
    assert rl_res.batch_summary is not None
    assert rl_res.batch_summary["passed_count"] == 1


def test_genome_orf_library_1000_cds_scale(tmp_path: Path) -> None:
    """Pilot-1 -> Batch-Scale across 1,000 synthetic CDS intervals into 384-well plates + ChangeJournal undo."""
    repo_root = find_repo_root(Path(__file__))
    assert repo_root is not None
    registry = WizardRegistry(
        wizards_dirs=[repo_root / "configs" / "wizards"],
        repo_root=tmp_path,
        strict=True,
    )
    genome, dest_vec = _make_bacterial_chromosome(1000)
    engine = WizardEngine(registry)
    out_dir = tmp_path / "cds_1000_out"

    pilot_res = engine.run(
        WizardRunRequest(
            wizard_id="genome_orf_library",
            mode="pilot_one",
            pilot_target="orf_0001",
            record_journal=True,
            out_dir=str(out_dir),
            inputs={
                "source_construct": genome.model_dump(mode="json"),
                "destination_vector": dest_vec.model_dump(mode="json"),
                "cloning_method": "gibson",
                "normalize_alt_start_to_atg": True,
                "strip_stop_codon": True,
                "plate_format": "384",
            },
        )
    )
    assert pilot_res.pilot_report is not None
    assert pilot_res.pilot_report["in_frame_ok"] is True
    assert pilot_res.tx_id is None
    assert not out_dir.exists()

    batch_res = engine.run(
        WizardRunRequest(
            wizard_id="genome_orf_library",
            mode="batch_scale",
            record_journal=True,
            out_dir=str(out_dir),
            inputs={
                "source_construct": genome.model_dump(mode="json"),
                "destination_vector": dest_vec.model_dump(mode="json"),
                "cloning_method": "gibson",
                "normalize_alt_start_to_atg": True,
                "strip_stop_codon": True,
                "plate_format": "384",
            },
            settings_overrides={"max_constructs": 1000},
        )
    )
    assert batch_res.status in {"ok", "warning"}, batch_res.summary
    assert batch_res.tx_id is not None
    assert batch_res.batch_summary is not None
    assert batch_res.batch_summary["processed_orfs"] == 1000
    assert batch_res.batch_summary["failed_count"] == 0
    assert batch_res.batch_summary["in_frame_count"] == 1000
    assert batch_res.batch_summary["construct_plates"] == 3  # ceil(1000 / 384)
    assert batch_res.batch_summary["oligo_count"] == 2000
    assert batch_res.batch_summary["oligo_plates"] == 6  # ceil(2000 / 384)
    assert len(batch_res.constructs) == 1000
    assert (out_dir / "primers_order.tsv").is_file()
    assert (out_dir / "constructs_qc.tsv").is_file()

    ChangeJournal(tmp_path).revert(batch_res.tx_id)
    assert not (out_dir / "primers_order.tsv").exists()
    assert not (out_dir / "constructs_qc.tsv").exists()
