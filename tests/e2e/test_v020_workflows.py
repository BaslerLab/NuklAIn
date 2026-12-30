"""v0.2.0 Black-Box End-to-End Workflows (`codon_optimize`, `primer_design` sequencing, `seq_inspect` audit).

Offline deterministic E2E test suite verifying:
  1. Full molecular biology pipeline:
     protein (>=120 aa sfGFP reporter) -> codon_optimize (ecoli_k12, no BsaI/homopolymers)
     -> primer_design(mode="sequencing", bidirectional, TSV export, 100% coverage)
     -> pcr (BsaI overhangs) -> golden_gate (circular plasmid) -> .nkl persistence
     -> seq_inspect(action="audit_construct") verifying 0 BsaI sites, clean CDS frame, passing QC.
  2. Live daemon HTTP roundtrip via `create_daemon_app` + FastAPI `TestClient`:
     bearer auth enforcement, `POST /api/tools/codon_optimize`, `/api/constructs/sync`,
     `POST /api/tools/primer_design` (`mode="sequencing"`), and `POST /api/tools/seq_inspect`
     (`action="audit_construct"`).
  3. CLI roundtrip via `nkl` (`create_app()` + `CliRunner`):
     `codon-optimize`, `primers --mode sequencing`, `seq-inspect --action audit_construct`,
     and `inspect --json` against real files in `tmp_path`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import csv
import json
import random
import sys
from pathlib import Path
from typing import Any

from fastapi.testclient import TestClient
from typer.testing import CliRunner

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from nuklain.cli.app import create_app  # noqa: E402
from nuklain.daemon.server import create_daemon_app  # noqa: E402
from nuklain.io.nkl_json import load_nkl, save_nkl  # noqa: E402
from nuklain.model import Feature, SequenceRecord, reverse_complement  # noqa: E402
from nuklain.registry.loader import get_default_registry  # noqa: E402
from nuklain.registry.recorder import ExecutionRecorder  # noqa: E402
from nuklain.registry.spec import ActionContext  # noqa: E402
from nuklain.tools.translate.codon_tables import get_genetic_code  # noqa: E402

# 239 aa sfGFP reporter protein (238 aa + terminal stop)
_SFGFP_PROTEIN = (
    "MSKGEELFTGVVPILVELDGDVNGHKFSVRGEGEGDATNGKLTLKFICTTGKLPVPWPTL"
    "VTTLTYGVQCFSRYPDHMKRHDFFKSAMPEGYVQERTISFKDDGTYKTRAEVKFEGDTLV"
    "NRIELKGIDFKEDGNILGHKLEYNFNSHNVYITADKQKNGIKANFKIRHNVEDGSVQLAD"
    "HYQQNTPIGDGPVLLPDNHYLSTQSVLSKDPNEKRDHMVLLEFVTAAGITHGMDELYK*"
)

_FORBIDDEN_AUDIT_MOTIFS = (
    "GGTCTC",
    "GAGACC",
    "CGTCTC",
    "GAGACG",
    "GAAGAC",
    "GTCTTC",
    "GCTCTTC",
    "GAAGAGC",
    "GAATTC",
    "GGATCC",
    "CATATG",
    "GCGGCCGC",
    "AAAAAA",
    "CCCCCC",
    "GGGGGG",
    "TTTTTT",
)


def _make_balanced_clean_dna(length: int, seed: int) -> str:
    """Generate ~50% GC deterministic DNA free of Type IIS sites, homopolymers >= 6 bp, and repeats >= 18 bp."""
    rng = random.Random(seed)
    tetramers = (
        "ACGT",
        "AGCT",
        "ATGC",
        "CATG",
        "CGAT",
        "CTAG",
        "GATC",
        "GCAT",
        "GTAC",
        "TAGC",
        "TCGA",
        "TGCA",
        "AACG",
        "TTCG",
        "CCTA",
        "GGAT",
    )
    seq_parts: list[str] = []
    while sum(len(p) for p in seq_parts) < length:
        seq_parts.append(rng.choice(tetramers))
    chars = list("".join(seq_parts)[:length])

    # Break any forbidden Type IIS/RE motifs or >= 5 bp homopolymers
    def _clean(buf: list[str]) -> str:
        s = "".join(buf)
        for motif in (*_FORBIDDEN_AUDIT_MOTIFS, "AAAAA", "CCCCC", "GGGGG", "TTTTT"):
            while motif in s:
                idx = s.index(motif)
                mut_idx = idx + len(motif) // 2
                cur = buf[mut_idx]
                buf[mut_idx] = "A" if cur in ("G", "C") else "G"
                s = "".join(buf)
        return s

    cleaned = _clean(chars)
    # Remove any accidental 18-bp exact repeats by local silent-like base flip
    buf = list(cleaned)
    seen: set[str] = set()
    for pos in range(0, max(0, len(buf) - 18)):
        kmer = "".join(buf[pos : pos + 18])
        if kmer in seen:
            buf[pos + 9] = "T" if buf[pos + 9] != "T" else "C"
        seen.add("".join(buf[pos : pos + 18]))
    return _clean(buf)


def _strict_translate_dna(dna: str, genetic_code: int = 11) -> str:
    table = get_genetic_code(genetic_code)
    aa: list[str] = []
    for i in range(0, len(dna) - 2, 3):
        codon = dna[i : i + 3]
        if i == 0 and codon in table.start_codons:
            aa.append("M")
        elif codon in table.stop_codons:
            aa.append("*")
        else:
            aa.append(table.forward_table[codon])
    return "".join(aa)


def test_v020_full_molbio_pipeline_protein_to_nkl_e2e(tmp_path: Path) -> None:
    """E2E: protein -> codon_optimize -> primer_design(sequencing) -> pcr -> golden_gate -> seq_inspect(audit_construct) -> .nkl."""
    reg = get_default_registry()
    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=reg)
    ctx = ActionContext(workspace_root=tmp_path, surface="python")

    # 1. Back-translate & optimize 239-aa sfGFP reporter for E. coli K12 avoiding BsaI & homopolymers
    opt_res = recorder.run_tool(
        "codon_optimize",
        {
            "protein_sequence": _SFGFP_PROTEIN,
            "host_organism": "ecoli_k12",
            "avoid_enzymes": ["BsaI", "BsmBI", "BbsI", "SapI"],
            "max_homopolymer_bp": 5,
            "gc_window_bp": 30,
            "gc_min_pct": 30.0,
            "gc_max_pct": 70.0,
            "preserve_terminal_stop": True,
        },
        ctx=ctx,
    )
    assert opt_res.status in {"ok", "warning"}
    opt_out = opt_res.output
    opt_cds = opt_out.optimized_sequence
    assert opt_out.host_organism == "ecoli_k12"
    assert opt_out.genetic_code == 11
    assert opt_out.amino_acid_sequence == _SFGFP_PROTEIN
    assert _strict_translate_dna(opt_cds, genetic_code=11) == _SFGFP_PROTEIN
    assert opt_cds.startswith("ATG")
    assert opt_out.cai_after > 0.7
    assert "GGTCTC" not in opt_cds and "GAGACC" not in opt_cds
    for hp in ("AAAAAA", "CCCCCC", "GGGGGG", "TTTTTT"):
        assert hp not in opt_cds

    # 2. Place optimized CDS into a flanked linear template & design bidirectional Sanger walk primers
    flank_up = _make_balanced_clean_dna(150, seed=201)
    # Ensure flank_up ends cleanly without creating BsaI at the boundary
    flank_down = _make_balanced_clean_dna(150, seed=202)
    template_seq = flank_up + opt_cds + flank_down
    cds_start = len(flank_up)
    cds_end = cds_start + len(opt_cds)
    template_rec = SequenceRecord.from_sequence(
        template_seq,
        id="sfGFP_opt_template",
        name="sfGFP_opt_template",
        topology="linear",
        features=[
            Feature(
                id="cds_sfgfp",
                label="sfGFP",
                type="CDS",
                start=cds_start,
                end=cds_end,
                strand=1,
            )
        ],
    )

    seq_tsv_path = tmp_path / "orders" / "sfgfp_sequencing_primers.tsv"
    seq_res = recorder.run_tool(
        "primer_design",
        {
            "record": template_rec.model_dump(mode="json", by_alias=True),
            "mode": "sequencing",
            "target_start": cds_start,
            "target_end": cds_end,
            "read_length_bp": 500,
            "walk_overlap_bp": 100,
            "bidirectional": True,
            "include_flanking_junctions": True,
            "order_sheet_path": seq_tsv_path,
            "name_prefix": "sfgfp_seq",
        },
        settings_overrides={"polymerase": "Q5", "gc_clamp": True},
        ctx=ctx,
    )
    assert seq_res.status in {"ok", "warning"}
    seq_out = seq_res.output
    assert seq_out.mode == "sequencing"
    assert seq_out.sequencing_coverage_pct == 100.0
    assert seq_out.uncovered_intervals == []
    fwd_seq_primers = [p for p in seq_out.sequencing_primers if p.strand == 1]
    rev_seq_primers = [p for p in seq_out.sequencing_primers if p.strand == -1]
    assert len(fwd_seq_primers) >= 2
    assert len(rev_seq_primers) >= 2
    assert "Primer_Name" in seq_out.oligo_order_tsv or "\t" in seq_out.oligo_order_tsv
    assert seq_tsv_path.is_file()
    tsv_rows = list(csv.DictReader(seq_tsv_path.read_text(encoding="utf-8").splitlines(), delimiter="\t"))
    assert len(tsv_rows) == len(seq_out.sequencing_primers)

    # 3. Amplify CDS via PCR adding inward-facing BsaI overhangs (5' AATG -> 3' GCTT)
    fwd_bsai_primer = "TTTTAA" + "GGTCTC" + "AA" + opt_cds[:22]
    rev_bsai_primer = "GGGGGG" + "GGTCTC" + "A" + "AAGC" + reverse_complement(opt_cds[-22:])
    pcr_res = recorder.run_tool(
        "pcr",
        {
            "record": template_rec.model_dump(mode="json", by_alias=True),
            "fwd_primer": fwd_bsai_primer,
            "rev_primer": rev_bsai_primer,
            "product_id": "sfGFP_BsaI_amplicon",
            "product_name": "sfGFP_BsaI_amplicon",
        },
        settings_overrides={"polymerase": "Q5"},
        ctx=ctx,
    )
    assert pcr_res.status in {"ok", "warning"}
    amplicon_rec = pcr_res.output.record
    assert amplicon_rec.topology == "linear"
    assert any(f.type == "CDS" and f.label == "sfGFP" for f in amplicon_rec.current.features)

    # 4. Golden Gate (BsaI) assembly into a clean circular destination vector
    backbone_core = _make_balanced_clean_dna(420, seed=203)
    dest_seq = (
        backbone_core
        + "AATG"
        + "T"
        + reverse_complement("GGTCTC")
        + "AATTCCGG"
        + "GGTCTC"
        + "A"
        + "GCTT"
    )
    dest_rec = SequenceRecord.from_sequence(
        dest_seq,
        id="pDest_BsaI_clean",
        name="pDest_BsaI_clean",
        topology="circular",
        features=[
            Feature(
                id="feat_bb",
                label="Backbone",
                type="misc_feature",
                start=0,
                end=len(backbone_core),
                strand=1,
            )
        ],
    )
    final_nkl = tmp_path / "pDest_sfGFP_final.nkl"
    gg_res = recorder.run_tool(
        "golden_gate",
        {
            "records": [
                amplicon_rec.model_dump(mode="json", by_alias=True),
                dest_rec.model_dump(mode="json", by_alias=True),
            ],
            "product_id": "pDest_sfGFP_final",
            "product_name": "pDest_sfGFP_final",
            "output_path": final_nkl,
        },
        settings_overrides={"enzyme": "BsaI", "min_fidelity": 0.85, "require_domesticated": True},
        ctx=ctx,
    )
    assert gg_res.status in {"ok", "warning"}
    gg_out = gg_res.output
    assert gg_out.topology == "circular"
    assert gg_out.internal_sites == []
    assert gg_out.fidelity_score >= 0.85
    assert final_nkl.is_file()

    # Reload from .nkl and verify construct via seq_inspect(action="audit_construct")
    reloaded = load_nkl(final_nkl)
    assert reloaded.id == "pDest_sfGFP_final"
    assert reloaded.topology == "circular"
    cds_feats = [f for f in reloaded.current.features if f.type == "CDS"]
    assert len(cds_feats) == 1
    assert cds_feats[0].end - cds_feats[0].start == len(opt_cds)

    audit_res = recorder.run_tool(
        "seq_inspect",
        {
            "input_path": final_nkl,
            "action": "audit_construct",
        },
        settings_overrides={"genetic_code": 11},
        ctx=ctx,
    )
    assert audit_res.status == "ok"
    audit_out = audit_res.output
    qc = audit_out.qc_report
    assert qc is not None
    assert qc["summary_counts"]["error"] == 0
    assert qc["summary_counts"]["cds_checked"] == 1
    assert qc["cds_checks"][0]["ok"] is True
    assert qc["cds_checks"][0]["has_valid_start"] is True
    assert qc["cds_checks"][0]["has_terminal_stop"] is True
    assert qc["cds_checks"][0]["internal_stops"] == 0
    assert qc["cds_checks"][0]["length_aa"] == len(_SFGFP_PROTEIN)
    assert not any(issue["category"] == "type_iis_site" for issue in qc["issues"])
    assert "GGTCTC" not in reloaded.sequence_str()
    assert "GAGACC" not in reloaded.sequence_str()
    assert qc["status"] == "pass"


def test_v020_live_daemon_http_roundtrip_e2e(tmp_path: Path) -> None:
    """E2E: FastAPI TestClient daemon auth, codon_optimize, construct sync, primer_design(sequencing), and seq_inspect(audit_construct)."""
    token = "nkl-v020-test-secret-token"
    app = create_daemon_app(token=token, workspace_root=tmp_path)
    auth_headers = {"Authorization": f"Bearer {token}"}

    with TestClient(app) as client:
        # 1. Verify bearer auth protection on /api/tools*
        assert client.get("/api/tools").status_code == 401
        assert (
            client.post(
                "/api/tools/codon_optimize",
                headers={"Authorization": "Bearer wrong-token"},
                json={"input": {"protein_sequence": _SFGFP_PROTEIN}},
            ).status_code
            == 401
        )

        # 2. POST /api/tools/codon_optimize
        opt_resp = client.post(
            "/api/tools/codon_optimize",
            headers=auth_headers,
            json={
                "input": {
                    "protein_sequence": _SFGFP_PROTEIN,
                    "host_organism": "ecoli_k12",
                    "avoid_enzymes": ["BsaI"],
                    "max_homopolymer_bp": 5,
                }
            },
        )
        assert opt_resp.status_code == 200, opt_resp.text
        opt_payload = opt_resp.json()
        assert opt_payload["tool_id"] == "codon_optimize"
        assert opt_payload["status"] in {"ok", "warning"}
        opt_cds = opt_payload["output"]["optimized_sequence"]
        assert opt_payload["output"]["amino_acid_sequence"] == _SFGFP_PROTEIN
        assert "GGTCTC" not in opt_cds and "GAGACC" not in opt_cds

        # 3. Sync construct into daemon state via POST /api/constructs/sync
        flank_up = _make_balanced_clean_dna(140, seed=301)
        flank_down = _make_balanced_clean_dna(140, seed=302)
        construct_seq = flank_up + opt_cds + flank_down
        construct_rec = SequenceRecord.from_sequence(
            construct_seq,
            id="pDaemon_sfGFP",
            name="pDaemon_sfGFP",
            topology="linear",
            features=[
                Feature(
                    id="cds_daemon_gfp",
                    label="sfGFP",
                    type="CDS",
                    start=len(flank_up),
                    end=len(flank_up) + len(opt_cds),
                    strand=1,
                )
            ],
        )
        rec_dump = construct_rec.model_dump(mode="json", by_alias=True)
        sync_resp = client.post(
            "/api/constructs/sync",
            headers=auth_headers,
            json={
                "open_records": {construct_rec.id: rec_dump},
                "active_construct_id": construct_rec.id,
                "replace": True,
            },
        )
        assert sync_resp.status_code == 200, sync_resp.text
        sync_data = sync_resp.json()
        assert construct_rec.id in sync_data["open_construct_ids"]

        # 4. POST /api/tools/primer_design (mode="sequencing") -> updates daemon construct sync state
        pd_resp = client.post(
            "/api/tools/primer_design",
            headers=auth_headers,
            json={
                "input": {
                    "record": rec_dump,
                    "mode": "sequencing",
                    "target_start": len(flank_up),
                    "target_end": len(flank_up) + len(opt_cds),
                    "read_length_bp": 500,
                    "walk_overlap_bp": 100,
                    "bidirectional": True,
                    "include_flanking_junctions": True,
                }
            },
        )
        assert pd_resp.status_code == 200, pd_resp.text
        pd_payload = pd_resp.json()
        assert pd_payload["tool_id"] == "primer_design"
        pd_out = pd_payload["output"]
        assert pd_out["mode"] == "sequencing"
        assert pd_out["sequencing_coverage_pct"] == 100.0
        assert len(pd_out["sequencing_primers"]) >= 4
        assert pd_out["oligo_order_tsv"]
        updated_rec = pd_out["record"]
        assert updated_rec is not None
        assert len(updated_rec["current"]["primers"]) == len(pd_out["sequencing_primers"])
        # Daemon open_records synchronized via sync_tool_output_to_ui
        assert len(app.state.open_records[construct_rec.id].current.primers) == len(
            pd_out["sequencing_primers"]
        )

        # 5. POST /api/tools/seq_inspect (action="audit_construct")
        audit_resp = client.post(
            "/api/tools/seq_inspect",
            headers=auth_headers,
            json={
                "input": {
                    "record": updated_rec,
                    "action": "audit_construct",
                },
                "settings": {"genetic_code": 11},
            },
        )
        assert audit_resp.status_code == 200, audit_resp.text
        audit_payload = audit_resp.json()
        assert audit_payload["tool_id"] == "seq_inspect"
        audit_out = audit_payload["output"]
        assert audit_out["action"] == "audit_construct"
        qc = audit_out["qc_report"]
        assert qc["status"] == "pass"
        assert qc["summary_counts"]["error"] == 0
        assert qc["summary_counts"]["cds_checked"] == 1
        assert qc["cds_checks"][0]["ok"] is True
        assert qc["cds_checks"][0]["has_valid_start"] is True
        assert qc["cds_checks"][0]["has_terminal_stop"] is True
        assert qc["cds_checks"][0]["internal_stops"] == 0


def test_v020_cli_roundtrip_e2e(tmp_path: Path) -> None:
    """E2E: `nkl codon-optimize`, `nkl primers --mode sequencing`, `nkl seq-inspect --action audit_construct`, and `nkl inspect`."""
    app = create_app()
    runner = CliRunner()

    # Seed an input .nkl with flanks + suboptimal CDS containing a BsaI site & homopolymer
    raw_cds = _strict_translate_dna_seed()
    flank_up = _make_balanced_clean_dna(130, seed=401)
    flank_down = _make_balanced_clean_dna(130, seed=402)
    in_nkl = tmp_path / "input_construct.nkl"
    opt_nkl = tmp_path / "optimized_construct.nkl"
    primed_nkl = tmp_path / "primed_construct.nkl"
    tsv_path = tmp_path / "cli_seq_primers.tsv"

    in_rec = SequenceRecord.from_sequence(
        flank_up + raw_cds + flank_down,
        id="cli_sfgfp_construct",
        name="cli_sfgfp_construct",
        topology="linear",
        features=[
            Feature(
                id="cds_cli",
                label="sfGFP_cli",
                type="CDS",
                start=len(flank_up),
                end=len(flank_up) + len(raw_cds),
                strand=1,
            )
        ],
    )
    save_nkl(in_rec, in_nkl)

    # 1. nkl codon-optimize
    res_opt = runner.invoke(
        app,
        [
            "codon-optimize",
            "--input-path",
            str(in_nkl),
            "--output-path",
            str(opt_nkl),
            "--host-organism",
            "ecoli_k12",
            "--avoid-enzymes",
            "BsaI",
            "--max-homopolymer-bp",
            "5",
            "--workspace",
            str(tmp_path),
            "--json",
        ],
    )
    assert res_opt.exit_code == 0, res_opt.output
    opt_json = json.loads(res_opt.stdout)
    assert opt_json["status"] in {"ok", "warning"}
    assert opt_json["output"]["host_organism"] == "ecoli_k12"
    assert "GGTCTC" not in opt_json["output"]["optimized_sequence"]
    assert "GAGACC" not in opt_json["output"]["optimized_sequence"]
    assert opt_nkl.is_file()

    # 2. nkl primers --mode sequencing
    res_primers = runner.invoke(
        app,
        [
            "primers",
            "--input-path",
            str(opt_nkl),
            "--output-path",
            str(primed_nkl),
            "--mode",
            "sequencing",
            "--target-start",
            str(len(flank_up)),
            "--target-end",
            str(len(flank_up) + len(raw_cds)),
            "--read-length-bp",
            "250",
            "--walk-overlap-bp",
            "60",
            "--bidirectional",
            "--include-flanking-junctions",
            "--order-sheet-path",
            str(tsv_path),
            "--workspace",
            str(tmp_path),
            "--json",
        ],
    )
    assert res_primers.exit_code == 0, res_primers.output
    primers_json = json.loads(res_primers.stdout)
    assert primers_json["status"] in {"ok", "warning"}
    assert primers_json["output"]["mode"] == "sequencing"
    assert primers_json["output"]["sequencing_coverage_pct"] == 100.0
    assert len(primers_json["output"]["sequencing_primers"]) >= 4
    assert primed_nkl.is_file()
    assert tsv_path.is_file()

    # 3. nkl seq-inspect --action audit_construct
    res_audit = runner.invoke(
        app,
        [
            "seq-inspect",
            "--input-path",
            str(primed_nkl),
            "--action",
            "audit_construct",
            "--genetic-code",
            "11",
            "--workspace",
            str(tmp_path),
            "--json",
        ],
    )
    assert res_audit.exit_code == 0, res_audit.output
    audit_json = json.loads(res_audit.stdout)
    assert audit_json["status"] == "ok"
    qc = audit_json["output"]["qc_report"]
    assert qc["status"] == "pass"
    assert qc["summary_counts"]["error"] == 0
    assert qc["cds_checks"][0]["ok"] is True
    assert qc["cds_checks"][0]["internal_stops"] == 0
    assert not any(issue["category"] == "type_iis_site" for issue in qc["issues"])

    # 4. nkl inspect <primed_nkl> --json
    res_inspect = runner.invoke(app, ["inspect", str(primed_nkl), "--json"])
    assert res_inspect.exit_code == 0, res_inspect.output
    inspect_json: dict[str, Any] = json.loads(res_inspect.stdout)
    assert inspect_json["id"] == "cli_sfgfp_construct"
    assert inspect_json["features_count"] == 1
    assert inspect_json["primers_count"] == len(primers_json["output"]["sequencing_primers"])


def _strict_translate_dna_seed() -> str:
    """Build a >360 bp suboptimal E. coli CDS with rare codons, a BsaI site, and a 6-bp homopolymer."""
    aa_core = (
        "MSKGEELFTGVVPILVELDGDVNGHKFSVRGEGEGDATNGKLTLKFICTTGKLPVPWPTL"
        "VTTLTYGVQCFSRYPDHMKRHDFFKSAMPEGYVQERTISFKDDGTYKTRAEVKFEGDTLV*"
    )
    rare_map = {
        "M": "ATG",
        "S": "TCG",
        "K": "AAG",
        "G": "GGA",
        "E": "GAG",
        "L": "CTA",
        "F": "TTT",
        "T": "ACA",
        "V": "GTA",
        "P": "CCC",
        "I": "ATA",
        "D": "GAT",
        "N": "AAT",
        "H": "CAT",
        "R": "AGG",
        "C": "TGT",
        "Y": "TAT",
        "Q": "CAA",
        "W": "TGG",
        "A": "GCA",
        "*": "TAA",
    }
    codons = [rare_map[ch] for ch in aa_core]
    return "".join(codons[:-1]) + "GGTCTC" + "AAAAAA" + "TAA"
