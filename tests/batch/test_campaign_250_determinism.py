"""Gate 4 250-construct Gibson + Golden Gate batch determinism benchmark (`workers=1` vs `workers=8`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

from nuklain.io.dispatch import save_sequence
from nuklain.model import Feature, SequenceRecord
from nuklain.pipeline import load_campaign_plan, run_campaign


def _batch_synthetic_dna(length: int, seed: int) -> str:
    """Generate deterministic site-free DNA sequence cleanly avoiding cloning restriction sites."""
    codons = (
        "GCT", "GCC", "GTG", "GTC", "CTG", "CTC", "ATC", "AAG",
        "AAA", "CAG", "CAA", "GAC", "GAT", "TTC", "TTT", "TAC",
        "AAC", "AAT", "GGT", "GGC", "CCG", "CCC", "ACT", "ACC",
    )
    chunks: list[str] = []
    state = (seed * 2654435761 + 47) & 0xFFFFFFFF
    while sum(len(c) for c in chunks) < length + 6:
        state = (1664525 * state + 1013904223) & 0xFFFFFFFF
        cand = codons[state % len(codons)]
        tail = "".join(chunks[-2:]) + cand
        if any(s in tail for s in ("GAATTC", "GGATCC", "GGTCTC", "GAGACC", "CGTCTC", "GAGACG", "TAA", "TAG", "TGA")):
            cand = "GCT" if (state & 1) == 0 else "ACC"
        chunks.append(cand)
    return "".join(chunks)[:length]


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_250_inserts(dst: Path) -> list[str]:
    lines: list[str] = []
    ids: list[str] = []
    for idx in range(1, 251):
        cid = f"nkl_syn_ins_{idx:03d}"
        ids.append(cid)
        seq = "ATG" + _batch_synthetic_dna(108, seed=1000 + idx) + "TAA"
        lines.append(f">{cid}\n{seq}\n")
    dst.write_text("".join(lines), encoding="utf-8", newline="\n")
    return ids


def _assert_bit_identical_campaign_outputs(
    dir_w1: Path,
    dir_w8: Path,
    construct_ids: list[str],
) -> None:
    assert len(construct_ids) == 250
    for cid in construct_ids:
        for ext in (".nkl", ".dna"):
            rel = Path("constructs") / f"{cid}{ext}"
            p1, p8 = dir_w1 / rel, dir_w8 / rel
            assert p1.is_file() and p8.is_file(), f"Missing `{rel}`"
            assert _sha256_file(p1) == _sha256_file(p8), f"SHA-256 mismatch on `{rel}` (`workers=1` vs `workers=8`)"

    for shared_name in ("primers_order.tsv", "campaign_qc.tsv", "campaign_manifest.json"):
        p1, p8 = dir_w1 / shared_name, dir_w8 / shared_name
        assert p1.is_file() and p8.is_file(), f"Missing `{shared_name}`"
        assert _sha256_file(p1) == _sha256_file(p8), f"SHA-256 mismatch on `{shared_name}`"

    with (dir_w1 / "primers_order.tsv").open("r", encoding="utf-8") as fh:
        primer_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(primer_rows) == 500
    assert primer_rows[0]["Well"] == "A01"
    assert primer_rows[383]["Well"] == "P24"
    assert primer_rows[384]["Well"] == "P2-A01"

    manifest = json.loads((dir_w1 / "campaign_manifest.json").read_text(encoding="utf-8"))
    assert manifest["total_constructs"] == 250
    assert manifest["passed_constructs"] == 250


def test_campaign_250_gibson_workers_1_vs_8_determinism(tmp_path: Path) -> None:
    """Gate 4 (Gibson): 250 constructs with `workers=1` vs `workers=8` yield bit-for-bit identical files."""
    left = _batch_synthetic_dna(180, seed=11)
    his6 = "CATCACCATCACCATCAC"
    stuffer = "GAATTC" + _batch_synthetic_dna(60, seed=13) + "GGATCC"
    right = _batch_synthetic_dna(180, seed=17)
    vec = SequenceRecord.from_sequence(
        left + his6 + "GG" + stuffer + "C" + right,
        id="nkl_syn_vec_01",
        name="nkl_syn_vec_01",
        topology="circular",
        features=[Feature(id="his6", type="CDS", label="His6_Nterm", start=len(left), end=len(left) + 18, strand=1)],
    )
    save_sequence(vec, tmp_path / "nkl_syn_vec_01.nkl")
    ids = _write_250_inserts(tmp_path / "nkl_syn_inserts_250.fa")

    plan_path = tmp_path / "gibson_250.nklplan.toml"
    plan_path.write_text(
        "\n".join(
            [
                'schema = "nklplan/1.0"',
                'campaign_name = "syn_250_gibson"',
                "seed = 0",
                "workers = 1",
                "[inputs]",
                'backbone = "nkl_syn_vec_01.nkl"',
                'inserts = "nkl_syn_inserts_250.fa"',
                "[backbone_prep]",
                'method = "digest"',
                'enzymes = ["EcoRI", "BamHI"]',
                'keep_fragment = "largest"',
                "[assembly]",
                'method = "gibson"',
                "overlap_bp = 20",
                'in_frame_check = { feature = "His6_Nterm", stop_codon_policy = "allow_one_terminal" }',
                "[primer_settings]",
                "min_len = 18",
                "max_len = 21",
                'plate_format = "384"',
                "[outputs]",
                'dir = "out_w1"',
                'formats = ["nkl", "dna"]',
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    plan = load_campaign_plan(plan_path)
    out_w1 = tmp_path / "out_w1"
    out_w8 = tmp_path / "out_w8"
    res1 = run_campaign(plan, workspace_root=tmp_path, plan_dir=tmp_path, out_dir_override=out_w1, workers_override=1)
    res8 = run_campaign(plan, workspace_root=tmp_path, plan_dir=tmp_path, out_dir_override=out_w8, workers_override=8)

    assert res1.passed_constructs == 250
    assert res8.passed_constructs == 250
    assert all(c.in_frame_status == "PASS" for c in res1.constructs)
    _assert_bit_identical_campaign_outputs(out_w1, out_w8, ids)


def test_campaign_250_golden_gate_workers_1_vs_8_determinism(tmp_path: Path) -> None:
    """Gate 4 (Golden Gate): 250 constructs with `workers=1` vs `workers=8` yield bit-for-bit identical files."""
    bb_body = _batch_synthetic_dna(260, seed=21)
    stuffer = _batch_synthetic_dna(50, seed=23)
    gg_vec = SequenceRecord.from_sequence(
        "GCTT" + bb_body + "AATG" + "T" + "GAGACC" + stuffer + "GGTCTC" + "A",
        id="nkl_syn_vec_01",
        name="nkl_syn_vec_01",
        topology="circular",
    )
    save_sequence(gg_vec, tmp_path / "nkl_syn_vec_01.nkl")
    ids = _write_250_inserts(tmp_path / "nkl_syn_inserts_250.fa")

    plan_path = tmp_path / "gg_250.nklplan.toml"
    plan_path.write_text(
        "\n".join(
            [
                'schema = "nklplan/1.0"',
                'campaign_name = "syn_250_golden_gate"',
                "seed = 0",
                "workers = 1",
                "[inputs]",
                'backbone = "nkl_syn_vec_01.nkl"',
                'inserts = "nkl_syn_inserts_250.fa"',
                "[backbone_prep]",
                'method = "digest"',
                'enzymes = ["BsaI"]',
                'keep_fragment = "largest"',
                "[assembly]",
                'method = "golden_gate"',
                'enzyme = "BsaI"',
                "min_fidelity = 0.80",
                "[primer_settings]",
                "min_len = 18",
                "max_len = 21",
                'plate_format = "384"',
                "[outputs]",
                'dir = "out_gg_w1"',
                'formats = ["nkl", "dna"]',
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    plan = load_campaign_plan(plan_path)
    out_w1 = tmp_path / "out_gg_w1"
    out_w8 = tmp_path / "out_gg_w8"
    res1 = run_campaign(plan, workspace_root=tmp_path, plan_dir=tmp_path, out_dir_override=out_w1, workers_override=1)
    res8 = run_campaign(plan, workspace_root=tmp_path, plan_dir=tmp_path, out_dir_override=out_w8, workers_override=8)

    assert res1.passed_constructs == 250
    assert res8.passed_constructs == 250
    _assert_bit_identical_campaign_outputs(out_w1, out_w8, ids)
