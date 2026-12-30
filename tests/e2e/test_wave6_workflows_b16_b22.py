"""Wave 6 End-to-End Biologist, UI Contrast/Gesture, Fred & Agentic Workflows (`B16`–`B22`).

Offline deterministic E2E test suite verifying:
  - B16: 4-fragment SOE-PCR with `(GGGGS)3` linker -> Stage 1 & Stage 2 simulation -> quantitative protocol + Microsynth oligo TSV
  - B17: 5-fragment Gibson vs 2-Stage Type IIS Entry Vector (`cloning_strategy`) -> `multistage_entry_vector` for 5 variants -> linked pedigree & cost savings
  - B18: `local_blast` homolog hunt -> +-500 bp locus extraction -> silent `BsaI` CDS domestication -> Q5 PCR (3% DMSO, 5'-OH) -> clamped `NdeI`/`NotI` digest -> `suggest_diagnostic` gel (`Uncut`, `Parental (-)`, `Wrong-Orientation (-)`, `Positive (+)`)
  - B19: Classic `.ab1` F/R trace verification flagging 30% mixed-colony peak + circularly permuted Nanopore `.fastq` plasmid QC catching 1 SNP + 1 indel
  - B20: Full live daemon + Node UI workbench flow (SnapGene `#ffffff` WCAG contrast, Feature->Feature & `Shift+Click`, `Map -> Sequence` auto-scroll & `Auto Fit 10 bp`, interactive enzyme lane click, `PrimerPcrBar` `Ta` PCR simulation, & ABIF Chromatogram strip)
  - B21: Mocked Qwen `FredAgent` turn with active selection (`SelectionContext`), `load_skill`, 25k+ benign `<think>` survival, `A <-> B` `ToolCycleGuard`, & `extra_body` verification
  - B22: Live daemon `/mcp` Streamable HTTP + mock `opencode` (`--format json`) and `agy` (`--output-format stream-json`) subagents inspecting/modifying active construct + `nkl agent doctor --json`

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import asyncio
import base64
import contextlib
import csv
import json
import os
import random
import shutil
import socket
import stat
import subprocess
import sys
import threading
import time
import types
from pathlib import Path
from typing import Any

import httpx
import pytest
import uvicorn
from fastapi.testclient import TestClient

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from nuklain import ATTRIBUTION  # noqa: E402
from nuklain.agent.fred import (  # noqa: E402
    FredAgent,
    ToolCallFinishedEvent,
    hydrate_workspace_context,
    load_llm_profile,
)
from nuklain.daemon.server import create_daemon_app  # noqa: E402
from nuklain.history.protocol import build_cloning_protocol, export_cloning_protocol  # noqa: E402
from nuklain.io.abif import build_synthetic_abif_bytes  # noqa: E402
from nuklain.model import Feature, Primer, SequenceRecord, reverse_complement  # noqa: E402
from nuklain.registry.loader import get_default_registry  # noqa: E402
from nuklain.registry.recorder import BiologicalFailureError, ExecutionRecorder  # noqa: E402
from nuklain.registry.spec import ActionContext  # noqa: E402
from nuklain.tools.translate.codon_tables import get_genetic_code  # noqa: E402
from nuklain.wizards.engine import WizardEngine  # noqa: E402
from nuklain.wizards.registry import WizardRegistry  # noqa: E402
from nuklain.wizards.schema import WizardRunRequest  # noqa: E402

_SAFE_CODONS = (
    "GCT",
    "GCC",
    "CAG",
    "GAG",
    "AAG",
    "TTG",
    "CTG",
    "ATC",
    "GTT",
    "ACT",
    "GGT",
    "GGC",
    "CCG",
    "CGT",
    "TAC",
    "AAC",
    "GAC",
    "TTC",
    "ATG",
    "TGG",
)


def _make_clean_dna(length: int, seed: int) -> str:
    """Generate deterministic DNA free of EcoRI, BamHI, NdeI, NotI, BsaI, BsmBI, and SapI motifs."""
    rng = random.Random(seed)
    bases = ("A", "C", "G", "T")
    seq = "".join(rng.choice(bases) for _ in range(length))
    forbidden = (
        "GAATTC",
        "GGATCC",
        "CATATG",
        "GCGGCCGC",
        "GGTCTC",
        "GAGACC",
        "CGTCTC",
        "GAGACG",
        "GCTCTTC",
        "GAAGAGC",
        "CCCGGG",
        "AAGCTT",
    )
    for motif in forbidden:
        while motif in seq:
            idx = seq.index(motif)
            chars = list(seq)
            chars[idx + 2] = "A" if chars[idx + 2] != "A" else "C"
            seq = "".join(chars)
    return seq


def _make_clean_cds(
    codon_count: int,
    seed: int,
    *,
    include_start: bool = True,
    include_stop: bool = True,
) -> str:
    """Generate a synthetic sense-only CDS free of internal stop codons and cloning sites."""
    rng = random.Random(seed)
    codons = [rng.choice(_SAFE_CODONS) for _ in range(codon_count)]
    if include_start:
        codons[0] = "ATG"
    if include_stop:
        codons[-1] = "TAA"
    seq = "".join(codons)
    for motif in ("GGTCTC", "GAGACC", "CGTCTC", "GAGACG", "GCTCTTC", "GAAGAGC", "CATATG", "GCGGCCGC"):
        while motif in seq:
            pos = seq.index(motif)
            c_idx = (pos // 3) * 3
            seq = seq[:c_idx] + "GCTGCT" + seq[c_idx + 6 :]
    return seq


def _translate_dna(seq: str) -> str:
    gc = get_genetic_code(1)
    return "".join(gc.translate_codon(seq[i : i + 3]) for i in range(0, len(seq) - 2, 3))


def _free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.bind(("127.0.0.1", 0))
        return int(sock.getsockname()[1])


@contextlib.contextmanager
def _live_daemon_server(workspace_root: Path, token: str):
    app = create_daemon_app(
        token=token,
        workspace_root=workspace_root,
        bootstrap_browser_token=True,
    )
    port = _free_port()
    config = uvicorn.Config(app, host="127.0.0.1", port=port, log_level="error")
    server = uvicorn.Server(config)
    server.install_signal_handlers = lambda: None  # type: ignore[method-assign]
    thread = threading.Thread(target=server.run, name="nkl-w6-e2e-daemon", daemon=True)
    thread.start()
    base_url = f"http://127.0.0.1:{port}"
    app.state.daemon_url = base_url
    deadline = time.monotonic() + 10.0
    while time.monotonic() < deadline:
        try:
            resp = httpx.get(f"{base_url}/api/health", timeout=1.0)
            if resp.status_code == 200:
                break
        except Exception:
            time.sleep(0.05)
    else:
        server.should_exit = True
        thread.join(timeout=3.0)
        raise RuntimeError("Ephemeral Wave 6 E2E daemon failed to start.")
    try:
        yield base_url, app
    finally:
        server.should_exit = True
        thread.join(timeout=5.0)


def _resolve_node_bin() -> str:
    which_node = shutil.which("node")
    if which_node:
        return which_node
    exe_node = Path(sys.executable).resolve().parent / "node"
    if exe_node.is_file():
        return str(exe_node)
    pixi_node = REPO_ROOT / ".pixi" / "envs" / "default" / "bin" / "node"
    if pixi_node.is_file():
        return str(pixi_node)
    raise RuntimeError("Unable to locate `node` binary.")


def _ensure_ui_dist(node_bin: str) -> None:
    dist_index = REPO_ROOT / "packages" / "ui" / "dist" / "index.html"
    build_script = REPO_ROOT / "packages" / "ui" / "scripts" / "build_dist.ts"
    if not dist_index.is_file():
        subprocess.run(
            [node_bin, "--no-warnings", "--experimental-strip-types", str(build_script)],
            cwd=str(REPO_ROOT),
            check=True,
            capture_output=True,
            text=True,
        )


def test_b16_soe_pcr_4frag_ggggs3_simulation_protocol_and_microsynth_tsv_e2e(tmp_path: Path) -> None:
    """B16: 4-fragment SOE-PCR with `(GGGGS)3` linker -> Stage 1/2 simulation -> protocol + Microsynth TSV."""
    reg = get_default_registry()
    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=reg)
    ctx = ActionContext(workspace_root=tmp_path, surface="cli")

    frag1_seq = _make_clean_dna(180, seed=1601)
    frag2_seq = _make_clean_cds(30, seed=1602, include_start=True, include_stop=True)
    frag3_seq = _make_clean_cds(28, seed=1603, include_start=False, include_stop=False)
    frag4_seq = _make_clean_cds(26, seed=1604, include_start=False, include_stop=True)

    frag1 = SequenceRecord.from_sequence(
        frag1_seq,
        id="pUC19_Promoter",
        name="pUC19_Promoter",
        topology="linear",
        features=[Feature(id="prom_lac", type="promoter", label="pUC19_Plac", start=20, end=160, strand=1)],
    )
    frag2 = SequenceRecord.from_sequence(
        frag2_seq,
        id="sfGFP_N",
        name="sfGFP_N",
        topology="linear",
        features=[Feature(id="sfgfp_n", type="CDS", label="sfGFP_N", start=0, end=len(frag2_seq), strand=1)],
    )
    frag3 = SequenceRecord.from_sequence(
        frag3_seq,
        id="sfGFP_C",
        name="sfGFP_C",
        topology="linear",
        features=[Feature(id="sfgfp_c", type="CDS", label="sfGFP_C", start=0, end=len(frag3_seq), strand=1)],
    )
    frag4 = SequenceRecord.from_sequence(
        frag4_seq,
        id="KanR_Term",
        name="KanR_Term",
        topology="linear",
        features=[Feature(id="kanr_c", type="CDS", label="KanR", start=0, end=len(frag4_seq), strand=1)],
    )

    tsv_path = tmp_path / "orders" / "b16_microsynth.tsv"
    soe_res = recorder.run_tool(
        "soe_pcr",
        {
            "fragments": [
                {"id": "pUC19_Promoter", "record": frag1.model_dump(mode="json", by_alias=True)},
                {"id": "sfGFP_N", "record": frag2.model_dump(mode="json", by_alias=True), "linker_id": "GGGGS3", "strip_stop_codon": True},
                {"id": "sfGFP_C", "record": frag3.model_dump(mode="json", by_alias=True), "linker_id": "GSG"},
                {"id": "KanR_Term", "record": frag4.model_dump(mode="json", by_alias=True)},
            ],
            "product_id": "pSynReporter_SOE4",
            "product_name": "pSynReporter_SOE4",
            "order_vendor": "Microsynth",
            "order_sheet_path": tsv_path,
        },
        settings_overrides={"polymerase": "Q5", "include_stage1_records": True, "check_frame": True},
        ctx=ctx,
    )
    assert soe_res.status in {"ok", "warning"}
    out = soe_res.output
    assert out.fragment_count == 4
    assert len(out.primers) == 8
    assert len(out.junctions) == 3
    assert len(out.stage1_amplicons) == 4
    assert all(a.record is not None for a in out.stage1_amplicons)
    assert out.frame_check_passed is True
    assert out.record.topology == "linear"
    assert len(out.record.ancestors) == 4
    assert out.record.history[-1].tool == "soe_pcr"
    assert len(out.gel_lanes) >= 6  # Ladder + 4 Stage 1 fragments + Stage 2 spliced product
    assert len(out.thermocycler_program) >= 8

    # Verify (GGGGS)3 + GSG in-frame fusion translation
    fused_cds_start = len(frag1_seq)
    fused_cds_dna = out.record.sequence_str()[fused_cds_start:]
    fused_aa = _translate_dna(fused_cds_dna)
    assert "GGGGSGGGGSGGGGS" in fused_aa
    assert "GSG" in fused_aa
    assert fused_aa.endswith("*") and fused_aa[:-1].count("*") == 0

    # Verify Microsynth vendor TSV order sheet
    assert tsv_path.is_file()
    rows = list(csv.DictReader(tsv_path.read_text(encoding="utf-8").splitlines(), delimiter="\t"))
    assert len(rows) == 8
    assert all("Sequence_5_to_3" in r and "Purification" in r for r in rows)
    assert all(r["Scale_nmol"] == "20nmol" for r in rows)
    assert any(r.get("Vendor") == "Microsynth" for r in out.oligo_order_rows)

    # Verify quantitative wet-lab protocol export (Ta C, pmol -> ng -> uL, agarose %, 5 controls)
    proto = build_cloning_protocol(
        out.record,
        stock_concentrations_ng_ul={out.record.id: 75.0, "pUC19_Promoter": 40.0},
    )
    assert proto.steps and proto.steps[-1].thermocycler_program is not None
    assert proto.agarose_gel_recommendation is not None
    assert proto.agarose_gel_recommendation["agarose_pct"] in (0.8, 1.2, 1.8)
    assert {c["control"] for c in (proto.wet_lab_controls or [])} == {
        "NTC",
        "Uncut",
        "Vector-Only",
        "Parental (-)",
        "Positive (+)",
    }
    proto_md = export_cloning_protocol(out.record, format="markdown")
    assert ATTRIBUTION in proto_md
    assert "NTC" in proto_md and "Positive (+)" in proto_md


def test_b17_cloning_strategy_and_multistage_entry_vector_5_variants_e2e(tmp_path: Path) -> None:
    """B17: 5-fragment Gibson vs 2-Stage Entry Vector -> execute `multistage_entry_vector` for 5 variants."""
    reg = get_default_registry()
    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=reg)
    ctx = ActionContext(workspace_root=tmp_path, surface="cli")

    # Fetch bundled pUC19 backbone or craft clean synthetic pUC19 destination backbone
    backbone_seq = _make_clean_dna(1800, seed=1701)
    p_uc19 = SequenceRecord.from_sequence(
        backbone_seq,
        id="pUC19",
        name="pUC19",
        topology="circular",
        features=[
            Feature(id="ori_puc", type="rep_origin", label="pMB1_ori", start=120, end=700, strand=1),
            Feature(id="kanr_cds", type="CDS", label="KanR", start=900, end=1550, strand=1),
        ],
    )
    variants_orfs = [
        SequenceRecord.from_sequence(
            _make_clean_cds(95, seed=1710 + i),
            id=f"sfGFP_var_{i + 1}",
            name=f"sfGFP_var_{i + 1}",
            topology="linear",
        )
        for i in range(5)
    ]

    # Step 1: Compare 5-part assembly / 5 variants using `cloning_strategy`
    strat_5part = recorder.run_tool(
        "cloning_strategy",
        {
            "vector": p_uc19.model_dump(mode="json", by_alias=True),
            "insert_sequences": [_make_clean_dna(260, seed=1720 + j) for j in range(4)],
            "n_variants": 1,
            "direct_method": "gibson",
            "tail_len_nt": 25,
        },
        ctx=ctx,
    )
    assert strat_5part.output.recommended_route == "hierarchical_2stage"

    strat_tsv = tmp_path / "b17_strategy_oligos.tsv"
    strat_5var = recorder.run_tool(
        "cloning_strategy",
        {
            "vector": p_uc19.model_dump(mode="json", by_alias=True),
            "insert_records": [variants_orfs[0].model_dump(mode="json", by_alias=True)],
            "n_variants": 5,
            "direct_method": "gibson",
            "tail_len_nt": 65,
            "linker_ids": ["(GGGGS)3"],
            "tag_ids": ["His6"],
            "entry_enzyme": "BsaI",
            "dropout_marker": "sfGFP",
            "output_path": strat_tsv,
        },
        ctx=ctx,
    )
    s_out = strat_5var.output
    assert s_out.recommended_route == "entry_vector_2stage"
    assert s_out.synthesis_tier_jump_triggered is True
    assert s_out.direct_max_oligo_nt > 60
    assert s_out.entry_max_oligo_nt <= 35
    assert s_out.breakeven_variants is not None and s_out.breakeven_variants <= 5
    direct_route = next(r for r in s_out.routes if r.route_id == "direct_1stage")
    entry_route = next(r for r in s_out.routes if r.route_id == "entry_vector_2stage")
    assert entry_route.total_cost_usd < direct_route.total_cost_usd
    assert strat_tsv.is_file()

    # Step 2: Run `multistage_entry_vector` wizard on variant 1, then recombine all 5 variants via Stage 1 Entry Vector
    engine = WizardEngine(WizardRegistry.discover(repo_root=REPO_ROOT), tool_registry=reg)
    wiz_res = engine.run(
        WizardRunRequest(
            wizard_id="multistage_entry_vector",
            inputs={
                "vector": p_uc19,
                "insert": variants_orfs[0],
                "entry_enzyme": "BsaI",
                "dropout_marker": "sfGFP",
                "c_terminal_linker": "(GGGGS)3",
                "c_terminal_tag": "His6",
                "planned_variants": 5,
                "chimeric_tail_nt": 65,
                "entry_vector_name": "pUC19_Entry_BsaI",
                "product_name": "pSynReporter_var_1",
            },
            out_dir=str(tmp_path / "entry_wiz"),
        )
    )
    assert wiz_res.status in {"ok", "warning"}
    assert len(wiz_res.constructs) == 2
    stage1_entry = SequenceRecord.model_validate(wiz_res.constructs[0])
    stage2_var1 = SequenceRecord.model_validate(wiz_res.constructs[1])
    assert any(f.id == "entry_dropout_sfGFP" for f in stage1_entry.current.features)
    assert wiz_res.metrics["stage2_max_primer_nt"] <= 35
    assert wiz_res.metrics["in_frame_ok"] is True

    # Verify all 5 variants recombine cleanly into the shared Stage 1 Entry Vector with short <=35 nt tails
    recombined_products: list[SequenceRecord] = [stage2_var1]
    for idx, var_orf in enumerate(variants_orfs[1:], start=2):
        amp_var = recorder.run_tool(
            "pcr",
            {
                "record": var_orf.model_dump(mode="json", by_alias=True),
                "fwd_primer": f"CGCGGTCTCTAATG{var_orf.sequence_str()[:18]}",  # 32 nt total (<=35 nt!)
                "rev_primer": f"CGCGGTCTCTAAGC{reverse_complement(var_orf.sequence_str()[-18:])}",
                "product_name": f"var_{idx}_amplicon",
            },
            ctx=ctx,
        ).output.record
        assert len(f"CGCGGTCTCTAATG{var_orf.sequence_str()[:18]}") <= 35
        gg_var = recorder.run_tool(
            "golden_gate",
            {
                "records": [
                    stage1_entry.model_dump(mode="json", by_alias=True),
                    amp_var.model_dump(mode="json", by_alias=True),
                ],
                "product_id": f"pSynReporter_var_{idx}",
                "product_name": f"pSynReporter_var_{idx}",
            },
            settings_overrides={"enzyme": "BsaI"},
            ctx=ctx,
        )
        prod = gg_var.output.record
        assert prod.topology == "circular"
        assert stage1_entry.current.sha256 in prod.ancestors
        recombined_products.append(prod)

    assert len(recombined_products) == 5
    ped = build_cloning_protocol(recombined_products[-1])
    assert any(step.tool == "golden_gate" for step in ped.steps)


def test_b18_local_blast_locus_domestication_q5_pcr_digest_diagnostic_e2e(tmp_path: Path) -> None:
    """B18: `local_blast` -> +-500 bp locus -> silent BsaI domestication -> Q5 PCR (3% DMSO, 5'-OH) -> clamped digest -> `suggest_diagnostic`."""
    reg = get_default_registry()
    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=reg)
    ctx = ActionContext(workspace_root=tmp_path, surface="cli")

    # Build a synthetic 80 kb bacterial chromosome with a sfGFP-like CDS containing an internal BsaI site (GGTCTC) on -1 strand
    coding_core = _make_clean_cds(90, seed=1801)
    # Inject in-frame GGTCTC (Gly-Ser) near codon 30 (offset 90..96) without changing frame
    cds_with_bsai = coding_core[:90] + "GGTCTC" + coding_core[96:]
    orig_protein = _translate_dna(cds_with_bsai)
    rc_cds = reverse_complement(cds_with_bsai)

    chr_seq = list(_make_clean_dna(80_000, seed=1802))
    insert_at = 32_000
    chr_seq[insert_at : insert_at + len(rc_cds)] = list(rc_cds)
    genome_fa = tmp_path / "syn_bacteria_80kb.fa"
    genome_fa.write_text(f">chr_syn_bact\n{''.join(chr_seq)}\n", encoding="utf-8")

    # 1. Offline tblastn homolog search (<1 s)
    t0 = time.perf_counter()
    blast_res = recorder.run_tool(
        "connectors",
        {
            "action": "blast",
            "provider": "local_blast",
            "sequence": orig_protein.rstrip("*"),
            "subject_paths": [genome_fa],
        },
        settings_overrides={"blast_program": "tblastn", "max_hits": 3, "use_cache": False},
        ctx=ctx,
    )
    assert (time.perf_counter() - t0) < 2.0
    hits = blast_res.output.hits
    assert len(hits) >= 1
    top = hits[0]
    lo = min(top.subject_start, top.subject_end)
    hi = max(top.subject_start, top.subject_end)
    assert insert_at - 10 <= lo <= insert_at + 10

    # 2. Extract +-500 bp locus, orient +1, annotate sfGFP homolog, & silently domesticate internal BsaI
    chr_rec = SequenceRecord.from_sequence("".join(chr_seq), id="chr_syn_bact", topology="linear")
    sliced = recorder.run_tool(
        "seq_edit",
        {
            "record": chr_rec.model_dump(mode="json", by_alias=True),
            "operation": "slice",
            "start": max(0, lo - 1 - 500),
            "end": min(len(chr_seq), hi + 500),
        },
        ctx=ctx,
    ).output.record
    oriented = recorder.run_tool(
        "seq_edit",
        {"record": sliced.model_dump(mode="json", by_alias=True), "operation": "revcomp"},
        ctx=ctx,
    ).output.record

    cds_idx = oriented.sequence_str().index(cds_with_bsai)
    annotated = recorder.run_tool(
        "seq_edit",
        {
            "record": oriented.model_dump(mode="json", by_alias=True),
            "operation": "annotate",
            "feature_id": "sfgfp_homolog",
            "feature_type": "CDS",
            "feature_label": "sfGFP",
            "start": cds_idx,
            "end": cds_idx + len(cds_with_bsai),
            "strand": 1,
        },
        ctx=ctx,
    ).output.record

    dom_res = recorder.run_tool(
        "seq_edit",
        {
            "record": annotated.model_dump(mode="json", by_alias=True),
            "operation": "silent_site",
            "enzyme": "BsaI",
            "site_action": "domesticate",
        },
        ctx=ctx,
    )
    dom_rec = dom_res.output.record
    dom_cds = dom_rec.sequence_str()[cds_idx : cds_idx + len(cds_with_bsai)]
    assert "GGTCTC" not in dom_cds and "GAGACC" not in dom_cds
    assert _translate_dna(dom_cds) == orig_protein

    # 3. Design clamped NdeI/NotI overhang primers & run Q5 PCR (3% DMSO, 5'-OH)
    pd_res = recorder.run_tool(
        "primer_design",
        {
            "record": dom_rec.model_dump(mode="json", by_alias=True),
            "mode": "overhang",
            "target_start": cds_idx,
            "target_end": cds_idx + len(cds_with_bsai),
            "fwd_enzyme": "NdeI",
            "rev_enzyme": "NotI",
            "in_frame": True,
        },
        settings_overrides={"polymerase": "Q5", "gc_clamp": False},
        ctx=ctx,
    ).output
    assert pd_res.best_pair is not None
    fwd_seq = pd_res.best_pair.forward.sequence
    rev_seq = pd_res.best_pair.reverse.sequence
    assert "CATATG" in fwd_seq and fwd_seq.index("CATATG") >= 7
    assert "GCGGCCGC" in rev_seq and rev_seq.index("GCGGCCGC") >= 8

    pcr_0 = recorder.run_tool(
        "pcr",
        {"record": dom_rec.model_dump(mode="json", by_alias=True), "fwd_primer": fwd_seq, "rev_primer": rev_seq},
        settings_overrides={"polymerase": "Q5", "dmso_pct": 0.0, "phosphorylate_primers": False},
        ctx=ctx,
    ).output
    pcr_3dmso = recorder.run_tool(
        "pcr",
        {"record": dom_rec.model_dump(mode="json", by_alias=True), "fwd_primer": fwd_seq, "rev_primer": rev_seq},
        settings_overrides={"polymerase": "Q5", "dmso_pct": 3.0, "phosphorylate_primers": False},
        ctx=ctx,
    ).output
    assert round(pcr_0.recommended_ta_c - pcr_3dmso.recommended_ta_c, 2) == pytest.approx(1.8, abs=0.1)
    assert pcr_3dmso.phosphorylated_ends is False
    assert pcr_3dmso.record.history[-1].params["left_end"]["phosphorylated"] is False

    # Build pSynReporter parental vector with NdeI + NotI cloning sites (plus asymmetric EcoRI site for orientation control)
    vec_left = _make_clean_dna(480, seed=1810)
    vec_stuffer = _make_clean_dna(260, seed=1811)
    vec_right = _make_clean_dna(920, seed=1812)
    parent_vec = SequenceRecord.from_sequence(
        f"{vec_left}CATATG{vec_stuffer}GCGGCCGC{vec_right}",
        id="pSynReporter_Parent",
        name="pSynReporter_Parent",
        topology="circular",
        features=[Feature(id="kanr_cds", type="CDS", label="KanR", start=1100, end=1550, strand=1)],
    )
    vec_dig = recorder.run_tool(
        "digest",
        {"record": parent_vec.model_dump(mode="json", by_alias=True), "enzymes": ["NdeI", "NotI"]},
        settings_overrides={"dephosphorylate": True},
        ctx=ctx,
    ).output
    vec_backbone = max(vec_dig.fragments, key=lambda f: f.length).record

    # Unphosphorylated blunt PCR amplicon cannot ligate directly to rSAP-dephosphorylated blunt vector
    blunt_rsap_vec = SequenceRecord.from_sequence(
        f"{vec_left}CCCGGG{vec_right}",
        id="pSynReporter_Blunt",
        topology="circular",
    )
    blunt_dig = recorder.run_tool(
        "digest",
        {"record": blunt_rsap_vec.model_dump(mode="json", by_alias=True), "enzymes": ["SmaI"]},
        settings_overrides={"dephosphorylate": True},
        ctx=ctx,
    ).output
    blunt_backbone = max(blunt_dig.fragments, key=lambda f: f.length).record
    with pytest.raises(BiologicalFailureError, match="T4 PNK"):
        recorder.run_tool(
            "ligation",
            {
                "records": [
                    blunt_backbone.model_dump(mode="json", by_alias=True),
                    pcr_3dmso.record.model_dump(mode="json", by_alias=True),
                ]
            },
            settings_overrides={"circular_only": True, "allow_blunt": True},
            ctx=ctx,
        )

    # 4. Directional NdeI + NotI digest of clamped PCR amplicon passes with 0 flank warnings, then ligates cleanly
    amp_dig = recorder.run_tool(
        "digest",
        {"record": pcr_3dmso.record.model_dump(mode="json", by_alias=True), "enzymes": ["NdeI", "NotI"]},
        ctx=ctx,
    ).output
    assert not any("min_5prime_flank_bp" in w for w in amp_dig.warnings)
    ins_frag = max(amp_dig.fragments, key=lambda f: f.length).record

    lig_pos = recorder.run_tool(
        "ligation",
        {
            "records": [
                vec_backbone.model_dump(mode="json", by_alias=True),
                ins_frag.model_dump(mode="json", by_alias=True),
            ],
            "product_id": "pSynReporter_Pos",
            "product_name": "pSynReporter_Pos",
        },
        settings_overrides={"circular_only": True, "allow_blunt": False},
        ctx=ctx,
    ).output.record
    assert lig_pos.topology == "circular"

    # Build wrong-orientation isomer (inverted insert + EcoRI diagnostic marker at asymmetric offset)
    wrong_seq = vec_left + "CATATG" + reverse_complement(ins_frag.sequence_str()) + "GCGGCCGC" + vec_right
    pos_with_ecori = SequenceRecord.from_sequence(
        lig_pos.sequence_str()[:120] + "GAATTC" + lig_pos.sequence_str()[126:520] + "GAATTC" + lig_pos.sequence_str()[526:],
        id="pSynReporter_Pos_Diag",
        topology="circular",
    )
    wrong_with_ecori = SequenceRecord.from_sequence(
        wrong_seq[:120] + "GAATTC" + wrong_seq[126:650] + "GAATTC" + wrong_seq[656:],
        id="pSynReporter_Wrong_Diag",
        topology="circular",
    )
    parent_with_ecori = SequenceRecord.from_sequence(
        parent_vec.sequence_str()[:120] + "GAATTC" + parent_vec.sequence_str()[126:],
        id="pSynReporter_Parent_Diag",
        topology="circular",
    )

    diag_out = recorder.run_tool(
        "digest",
        {
            "action": "suggest_diagnostic",
            "record": pos_with_ecori.model_dump(mode="json", by_alias=True),
            "parental_records": [parent_with_ecori.model_dump(mode="json", by_alias=True)],
            "wrong_orientation_record": wrong_with_ecori.model_dump(mode="json", by_alias=True),
            "enzymes": ["EcoRI", "NdeI", "NotI"],
            "include_uncut": True,
            "min_band_bp": 180,
            "max_enzymes_per_combo": 2,
            "top_n": 3,
        },
        ctx=ctx,
    ).output
    assert diag_out.diagnostic_suggestions
    top_diag = diag_out.diagnostic_suggestions[0]
    assert top_diag.min_delta_vs_controls_bp > 0
    lane_names = " | ".join(str(lane.get("name", "")) for lane in top_diag.gel_lanes).lower()
    assert "uncut" in lane_names
    assert "parental" in lane_names
    assert "wrong" in lane_names or "isomer" in lane_names
    assert "positive" in lane_names


def test_b19_sanger_ab1_double_peak_and_nanopore_fastq_qc_e2e(tmp_path: Path) -> None:
    """B19: Classic `.ab1` F/R trace QC flagging 30% mixed peak + rotated `-1` Nanopore `.fastq` QC."""
    reg = get_default_registry()
    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=reg)
    ctx = ActionContext(workspace_root=tmp_path, surface="cli")

    plasmid_seq = (
        _make_clean_dna(800, seed=1901)
        + _make_clean_cds(200, seed=1902)  # sfGFP [800..1400)
        + _make_clean_dna(1200, seed=1903)
        + _make_clean_cds(180, seed=1904)  # KanR [2600..3140)
        + _make_clean_dna(1460, seed=1905)
    )
    assert len(plasmid_seq) == 4600
    p_syn = SequenceRecord.from_sequence(
        plasmid_seq,
        id="pSynReporter",
        name="pSynReporter",
        topology="circular",
        features=[
            Feature(id="sfgfp", type="CDS", label="sfGFP", start=800, end=1400, strand=1),
            Feature(id="kanr", type="CDS", label="KanR", start=2600, end=3140, strand=1),
        ],
    )

    # Part A: Synthetic .ab1 F/R verification with 30% mixed-colony peak inside sfGFP
    fwd_core = plasmid_seq[760:1140]
    fwd_raw = "GGGGGG" + fwd_core + "TTTTTT"
    fwd_phred = [5] * 6 + [44] * len(fwd_core) + [5] * 6
    # Inject 30% secondary peak at index 100 in fwd_raw -> pos 760 + (100 - 6) = 854 (inside sfGFP!)
    primary_b = fwd_raw[100]
    alt_b = "C" if primary_b != "C" else "G"
    ab1_fwd_bytes = build_synthetic_abif_bytes(
        fwd_raw,
        phred=fwd_phred,
        fwo_order="CGAT",
        sample_id="pSyn_sfGFP_F",
        secondary_peaks={100: (alt_b, 0.30)},
    )
    ab1_fwd_path = tmp_path / "pSyn_sfGFP_F.ab1"
    ab1_fwd_path.write_bytes(ab1_fwd_bytes)

    rev_core = reverse_complement(plasmid_seq[1100:1480])
    ab1_rev_bytes = build_synthetic_abif_bytes(
        rev_core,
        phred=[42] * len(rev_core),
        fwo_order="GATC",
        sample_id="pSyn_sfGFP_R",
    )
    ab1_rev_path = tmp_path / "pSyn_sfGFP_R.ab1"
    ab1_rev_path.write_bytes(ab1_rev_bytes)

    # Also verify daemon upload endpoint `/api/sequences/open` parses `.ab1` and preserves `__nkl_abif_trace`
    app = create_daemon_app(token="b19-tok", workspace_root=tmp_path)
    client = TestClient(app)
    up_resp = client.post(
        "/api/sequences/open",
        headers={"Authorization": "Bearer b19-tok"},
        json={"filename": "pSyn_sfGFP_F.ab1", "content_base64": base64.b64encode(ab1_fwd_bytes).decode()},
    )
    assert up_resp.status_code == 200
    up_rec = up_resp.json()["record"]
    assert any(f["id"] == "__nkl_abif_trace" for f in up_rec["current"]["features"])

    sanger_qc = recorder.run_tool(
        "align",
        {
            "mode": "verify_plasmid",
            "reference": p_syn.model_dump(mode="json", by_alias=True),
            "reads": [ab1_fwd_path, ab1_rev_path],
        },
        settings_overrides={"secondary_peak_ratio": 0.25},
        ctx=ctx,
    ).output
    assert sanger_qc.verify_kind_used == "sanger"
    assert sanger_qc.verdict == "FAIL"
    assert len(sanger_qc.double_peak_alerts) == 1
    assert sanger_qc.double_peak_alerts[0].ref_pos == 760 + (100 - 6)
    assert sanger_qc.double_peak_alerts[0].ratio >= 0.25

    # Part B: Circularly permuted (+1,420 bp) reverse-complemented (-1) Nanopore .fastq with 1 SNP + 1 9-bp indel
    rot_offset = 1420
    permuted = list(plasmid_seq[rot_offset:] + plasmid_seq[:rot_offset])
    # 1 SNP at native pos 2800 (inside KanR): perm index = 2800 - 1420 = 1380
    permuted[1380] = "A" if permuted[1380] != "A" else "G"
    # 1 9-bp insertion at native pos 950 (inside sfGFP): wrapped perm index = 4600 - 1420 + 950 = 4130
    ins_9bp = "TTAACCTAG"
    permuted_str = "".join(permuted[:4130]) + ins_9bp + "".join(permuted[4130:])
    nanopore_seq = reverse_complement(permuted_str)
    np_fq = tmp_path / "pSynReporter_nanopore.fastq"
    np_fq.write_text(f"@plasmidsaurus_contig\n{nanopore_seq}\n+\n{'I' * len(nanopore_seq)}\n", encoding="utf-8")

    np_qc = recorder.run_tool(
        "align",
        {
            "mode": "verify_plasmid",
            "reference": p_syn.model_dump(mode="json", by_alias=True),
            "reads": [np_fq],
        },
        ctx=ctx,
    ).output
    assert np_qc.verify_kind_used == "nanopore"
    assert np_qc.verdict == "FAIL"
    assert np_qc.rotation_offset == rot_offset
    assert np_qc.query_strand == -1
    assert any(v.kind == "SNP" and v.ref_pos == 2800 for v in np_qc.variants)
    assert any(v.kind == "INS" and v.query_bases == ins_9bp and abs(v.ref_pos - 950) <= 3 for v in np_qc.variants)


_B20_NODE_DRIVER = r"""// Live Wave 6 UI E2E driver (contrast, selection gestures, Auto Fit 10 bp, enzyme lane, PCR Ta, & ABIF strip).
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import assert from "node:assert/strict";

import { DaemonClient } from "__UI_SRC_URI__/api/client.ts";
import { PrimerPcrBar } from "__UI_SRC_URI__/components/sequence/primer_pcr_bar.ts";
import { formatSelectionHudSummary } from "__UI_SRC_URI__/components/tabs/dock_workspace.ts";
import type { SequenceRecordTS } from "__UI_SRC_URI__/generated/schemas.ts";
import {
  computeContrastRatio,
  computeFeatureUnionInterval,
  computeSelectionMetrics,
} from "__UI_SRC_URI__/state/selection_math.ts";
import { WorkbenchStore } from "__UI_SRC_URI__/state/store.ts";
import { buildCircularLayoutGeometry, CircularMapViewer } from "__UI_SRC_URI__/viewers/circular_map.ts";
import { buildLinearLayoutGeometry } from "__UI_SRC_URI__/viewers/linear_map.ts";
import {
  computeAutoFitBasesPerRow,
  scanRestrictionSitesClient,
  SequenceEditorViewer,
  setGlobalEnzymeCatalog,
} from "__UI_SRC_URI__/viewers/sequence_editor.ts";
import {
  buildChromatogramStripGeometry,
  extractAbifTraceData,
  listTraceDiscrepancies,
  renderChromatogramCanvas,
  TraceAlignmentViewer,
} from "__UI_SRC_URI__/viewers/trace_alignment_viewer.ts";

class MiniClassList {
  private el: MiniEl;
  constructor(el: MiniEl) { this.el = el; }
  private asSet(): Set<string> { return new Set((this.el.className || "").split(/\s+/).filter(Boolean)); }
  private commit(s: Set<string>): void { this.el.className = Array.from(s).join(" "); }
  add(...tokens: string[]): void { const s = this.asSet(); for (const t of tokens) s.add(t); this.commit(s); }
  remove(...tokens: string[]): void { const s = this.asSet(); for (const t of tokens) s.delete(t); this.commit(s); }
  toggle(token: string, force?: boolean): boolean {
    const s = this.asSet();
    const next = force !== undefined ? force : !s.has(token);
    if (next) s.add(token); else s.delete(token);
    this.commit(s);
    return next;
  }
  contains(token: string): boolean { return this.asSet().has(token); }
}

class MiniCanvasCtx {
  fillStyles: string[] = [];
  texts: string[] = [];
  fillStyle = "#000000";
  strokeStyle = "#000000";
  globalAlpha = 1;
  lineWidth = 1;
  lineJoin = "miter";
  font = "10px sans-serif";
  textAlign = "left";
  textBaseline = "alphabetic";
  save() {}
  restore() {}
  scale() {}
  setTransform() {}
  translate() {}
  rotate() {}
  beginPath() {}
  closePath() {}
  moveTo() {}
  lineTo() {}
  arc() {}
  ellipse() {}
  quadraticCurveTo() {}
  bezierCurveTo() {}
  clearRect() {}
  fillRect() { this.fillStyles.push(String(this.fillStyle)); }
  strokeRect() {}
  fill() { this.fillStyles.push(String(this.fillStyle)); }
  stroke() {}
  measureText(txt: string) { return { width: txt.length * 6.2 }; }
  fillText(txt: string) { this.texts.push(txt); this.fillStyles.push(String(this.fillStyle)); }
  strokeText() {}
  setLineDash() {}
}

class MiniEl {
  tagName: string;
  className = "";
  id = "";
  children: MiniEl[] = [];
  parentElement: MiniEl | null = null;
  dataset: Record<string, string> = {};
  style: Record<string, unknown> = {
    setProperty(k: string, v: string) { this[k] = v; },
    removeProperty(k: string) { delete this[k]; },
  };
  attributes: Record<string, string> = {};
  listeners: Record<string, Array<(ev: unknown) => void>> = {};
  hidden = false;
  disabled = false;
  checked = false;
  selected = false;
  value = "";
  type = "";
  textContent = "";
  _innerHTML = "";
  clientWidth = 760;
  clientHeight = 420;
  scrollTop = 0;
  scrollHeight = 1200;
  width = 760;
  height = 420;
  title = "";
  placeholder = "";
  min = "";
  max = "";
  step = "";
  rect = { left: 0, top: 0, width: 640, height: 280, right: 640, bottom: 280 };
  capturedPointers = new Set<number>();
  classList: MiniClassList;
  _ctx = new MiniCanvasCtx();

  constructor(tag: string) {
    this.tagName = String(tag).toUpperCase();
    this.classList = new MiniClassList(this);
  }
  get options(): MiniEl[] { return this.children.filter((c) => c.tagName === "OPTION"); }
  get innerHTML(): string { return this._innerHTML; }
  set innerHTML(val: string) {
    this._innerHTML = String(val);
    this.children = [];
    const stack: MiniEl[] = [this];
    const tagRe = /<(\/?)([a-zA-Z0-9-]+)([^>]*)>/g;
    let m: RegExpExecArray | null;
    while ((m = tagRe.exec(this._innerHTML)) !== null) {
      const isClose = m[1] === "/";
      const tag = (m[2] ?? "").toUpperCase();
      if (isClose) {
        if (stack.length > 1) stack.pop();
        continue;
      }
      const attrs = m[3] ?? "";
      const selfClosing = /\/\s*$/.test(attrs) || tag === "INPUT" || tag === "BR" || tag === "HR";
      const child = new MiniEl(tag);
      const attrRe = /([a-zA-Z0-9_-]+)="([^"]*)"/g;
      let am: RegExpExecArray | null;
      while ((am = attrRe.exec(attrs)) !== null) {
        const k = am[1]!;
        const v = am[2]!;
        if (k === "class") child.className = v;
        else if (k.startsWith("data-")) {
          const camel = k.slice(5).replace(/-([a-z])/g, (_, ch) => ch.toUpperCase());
          child.dataset[camel] = v;
        } else child.attributes[k] = v;
      }
      const parent = stack[stack.length - 1]!;
      child.parentElement = parent;
      parent.children.push(child);
      if (!selfClosing) stack.push(child);
    }
  }
  append(...nodes: Array<MiniEl | string>): void {
    for (const n of nodes) this.appendChild(typeof n === "string" ? new MiniEl("#text") : n);
  }
  appendChild(node: MiniEl): MiniEl {
    if (node.tagName === "#FRAG") {
      for (const ch of node.children) this.appendChild(ch);
      return node;
    }
    node.parentElement = this;
    this.children.push(node);
    return node;
  }
  insertBefore(node: MiniEl, ref: MiniEl | null): MiniEl {
    node.parentElement = this;
    const idx = ref ? this.children.indexOf(ref) : -1;
    if (idx >= 0) this.children.splice(idx, 0, node);
    else this.children.push(node);
    return node;
  }
  removeChild(node: MiniEl): MiniEl {
    this.children = this.children.filter((c) => c !== node);
    return node;
  }
  setAttribute(k: string, v: string): void { this.attributes[k] = String(v); }
  getAttribute(k: string): string | null { return this.attributes[k] ?? null; }
  addEventListener(type: string, fn: (ev: unknown) => void): void { (this.listeners[type] ??= []).push(fn); }
  removeEventListener(type: string, fn: (ev: unknown) => void): void {
    if (this.listeners[type]) this.listeners[type] = this.listeners[type]!.filter((x) => x !== fn);
  }
  dispatchEvent(ev: Record<string, unknown>): boolean {
    const type = String(ev.type || "");
    const eventObj = { type, target: this, currentTarget: this, stopPropagation: () => {}, preventDefault: () => {}, ...ev };
    let cur: MiniEl | null = this;
    while (cur) {
      for (const fn of cur.listeners[type] ?? []) fn(eventObj);
      cur = ev.bubbles ? cur.parentElement : null;
    }
    return true;
  }
  setPointerCapture(id: number): void { this.capturedPointers.add(id); }
  hasPointerCapture(id: number): boolean { return this.capturedPointers.has(id); }
  releasePointerCapture(id: number): void { this.capturedPointers.delete(id); }
  getBoundingClientRect() { return this.rect; }
  closest(sel: string): MiniEl | null {
    let cur: MiniEl | null = this;
    while (cur) { if (cur.matches(sel)) return cur; cur = cur.parentElement; }
    return null;
  }
  matches(sel: string): boolean {
    const t = sel.trim();
    if (t.startsWith(".")) return t.slice(1).split(".").every((c) => this.classList.contains(c));
    const m = /^([a-zA-Z*]*)\[([^\]=]+)(?:="([^"]*)")?\]$/.exec(t);
    if (m) {
      if (m[1] && m[1] !== "*" && this.tagName.toLowerCase() !== m[1].toLowerCase()) return false;
      const attr = m[2]!;
      const val = m[3];
      if (attr.startsWith("data-")) {
        const camel = attr.slice(5).replace(/-([a-z])/g, (_, ch) => ch.toUpperCase());
        return val !== undefined ? this.dataset[camel] === val : this.dataset[camel] !== undefined;
      }
      return val !== undefined ? this.attributes[attr] === val : this.attributes[attr] !== undefined;
    }
    return this.tagName.toLowerCase() === t.toLowerCase();
  }
  querySelectorAll(sel: string): MiniEl[] {
    const out: MiniEl[] = [];
    const walk = (n: MiniEl) => { for (const ch of n.children) { if (ch.matches(sel)) out.push(ch); walk(ch); } };
    walk(this);
    return out;
  }
  querySelector(sel: string): MiniEl | null { return this.querySelectorAll(sel)[0] ?? null; }
  getContext(): MiniCanvasCtx { return this._ctx; }
  focus(): void {}
  select(): void {}
  remove(): void { if (this.parentElement) this.parentElement.removeChild(this); }
}

function withMiniDom<T>(root: MiniEl, fn: () => T): T {
  const g = globalThis as Record<string, unknown>;
  const prevDoc = g.document;
  const prevWin = g.window;
  const prevRaf = g.requestAnimationFrame;
  g.document = {
    documentElement: new MiniEl("html"),
    body: root,
    createElement: (t: string) => new MiniEl(t),
    createDocumentFragment: () => new MiniEl("#FRAG"),
    createTextNode: (t: string) => { const e = new MiniEl("#TEXT"); e.textContent = t; return e; },
    querySelector: (s: string) => root.querySelector(s),
    querySelectorAll: (s: string) => root.querySelectorAll(s),
    addEventListener: () => {},
    removeEventListener: () => {},
    execCommand: () => true,
    elementFromPoint: () => null,
  };
  g.window = {
    innerWidth: 1280,
    innerHeight: 800,
    devicePixelRatio: 1,
    addEventListener: () => {},
    removeEventListener: () => {},
    dispatchEvent: () => true,
  };
  g.requestAnimationFrame = (cb: () => void) => { cb(); return 1; };
  const restore = () => { g.document = prevDoc; g.window = prevWin; g.requestAnimationFrame = prevRaf; };
  try {
    const res = fn();
    if (res && typeof (res as unknown as { then?: unknown }).then === "function") {
      return (res as unknown as Promise<unknown>).finally(restore) as T;
    }
    restore();
    return res;
  } catch (err) {
    restore();
    throw err;
  }
}

async function run(): Promise<void> {
  const baseUrl = process.env.NKL_BASE_URL!;
  const token = process.env.NKL_TOKEN!;
  const recordJson = JSON.parse(process.env.NKL_RECORD_JSON!) as SequenceRecordTS;
  const ab1B64 = process.env.NKL_AB1_B64!;

  const client = new DaemonClient({ baseUrl, token });
  const store = new WorkbenchStore();
  const toolsList = await client.listTools();
  store.setTools(toolsList.tools);

  // 1) Hydrate global enzyme catalog from live `/api/enzymes?preset=common`
  const enzResp = await client.listEnzymes("common");
  assert.ok(enzResp.enzymes.length >= 40);
  const specs = setGlobalEnzymeCatalog(enzResp.enzymes);
  assert.ok(specs.some((s) => s.name === "EcoRI"));

  // 2) Open pSynReporter with #ffffff / #ffff00 SnapGene features and verify WCAG >= 4.5:1 contrast
  store.openConstruct(recordJson, { activate: true });
  const cuts = scanRestrictionSitesClient(recordJson, specs);
  const circ = buildCircularLayoutGeometry(recordJson, {
    width: 680,
    height: 680,
    cutSites: cuts,
    labelStyle: "leader",
    darkTheme: false,
  });
  const whiteArc = circ.arcs.find((a) => a.feature_id === "prom_white")!;
  assert.ok(whiteArc);
  assert.equal(whiteArc.stroke, "#334155");
  assert.ok(computeContrastRatio(whiteArc.text_color, whiteArc.effective_fill) >= 4.5);
  for (const arc of circ.arcs) {
    assert.ok(computeContrastRatio(arc.text_color, arc.effective_fill) >= 4.5);
  }
  const lin = buildLinearLayoutGeometry(recordJson, 0, recordJson.current.length, 700, 320, { cutSites: cuts });
  for (const arr of lin.arrows) {
    assert.ok(computeContrastRatio(arr.text_color, arr.effective_fill) >= 4.5);
  }

  // 3) Feature->Feature union + Shift+Click extension + Mini-HUD + WorkspaceContext enrichment
  const f1 = recordJson.current.features.find((f) => f.id === "prom_white")!;
  const f2 = recordJson.current.features.find((f) => f.id === "term_yellow")!;
  const fUnion = computeFeatureUnionInterval(f1, f2, recordJson.current.length, true);
  assert.deepEqual(fUnion, [f1.start, f2.end]);
  store.setSelection([100, 120], { recordSnapshot: true });
  const ext = store.extendSelectionTo([1800, 1810]);
  assert.deepEqual(ext, [100, 1810]);
  const hudMetrics = computeSelectionMetrics(recordJson.current.seq.join(""), ext, recordJson.current.features, true, 1)!;
  assert.ok(formatSelectionHudSummary(hudMetrics, 1).includes("101..1,810"));
  assert.equal(store.toWorkspaceContext().selection_summary?.start_1based, 101);

  // 4) Switch to Sequence editor, verify auto-scroll on mount, Auto Fit 10 bp, continuous drag, & enzyme badge click
  assert.equal(computeAutoFitBasesPerRow(680, 76, 7.8), 70);
  const root = new MiniEl("div");
  await withMiniDom(root, async () => {
    const circViewer = new CircularMapViewer(new MiniEl("div"), store);
    circViewer.destroy();

    const seqHost = new MiniEl("div");
    const seqViewer = new SequenceEditorViewer(seqHost, store, client);
    const scrollEl = seqHost.querySelector(".nkl-seq-scroll")!;
    assert.ok(scrollEl.scrollTop > 0, "Sequence editor should auto-scroll to active selection on mount");

    store.requestSequenceJump(100);
    scrollEl.scrollTop = 0;
    seqViewer.renderRows();
    const enzBadge = seqHost.querySelector(".nkl-seq-enz-badge")!;
    assert.ok(enzBadge);
    const ss = Number(enzBadge.dataset.siteStart ?? 0);
    const se = Number(enzBadge.dataset.siteEnd ?? 0);
    assert.ok(se > ss);
    enzBadge.dispatchEvent({ type: "click" });
    assert.deepEqual(store.getState().selection, [ss, se]);

    // Drag without DOM teardown
    const fwdLine = seqHost.querySelector(".nkl-seq-fwd")!;
    const basesEl = fwdLine.querySelector(".nkl-seq-bases")!;
    basesEl.rect = { left: 0, top: 0, width: 800, height: 18, right: 800, bottom: 18 };
    const viewport = seqHost.querySelector(".nkl-seq-viewport")!;
    const rowsBefore = [...viewport.children];
    fwdLine.dispatchEvent({ type: "mousedown", button: 0, clientX: 40, clientY: 10 });
    scrollEl.dispatchEvent({ type: "mousemove", buttons: 1, clientX: 200, clientY: 10 });
    assert.equal(viewport.children[0], rowsBefore[0]);
    scrollEl.dispatchEvent({ type: "mouseup" });
    seqViewer.destroy();

    // 5) PrimerPcrBar live PCR simulation with Q5 + manual Ta=61.5 + 3% DMSO
    const pcrHost = new MiniEl("div");
    const pcrBar = new PrimerPcrBar(pcrHost, store, client);
    store.selectPrimerPair("p_fwd_1", "p_rev_1");
    store.setPcrSettings({ polymerase: "Q5", dmsoPct: 3.0, annealingTempMode: "manual", annealingTempC: 61.5 });
    const simBtn = pcrHost.querySelector('[data-testid="pcr-simulate-btn"]')!;
    simBtn.dispatchEvent({ type: "click" });
    await new Promise((r) => setTimeout(r, 250));
    const activeAfterPcr = store.getActiveConstruct()!;
    assert.ok(activeAfterPcr.id !== recordJson.id, "Live PCR tool should activate simulated amplicon construct");
    assert.ok(store.getState().toasts.some((t) => t.message.includes("Q5") && t.message.includes("61.5")));
    pcrBar.destroy();

    // 6) Upload .ab1 via live `/api/sequences/open` and drive TraceAlignmentViewer
    const openedAb1 = await client.openSequenceBase64({ filename: "b20_trace.ab1", content_base64: ab1B64 });
    store.openConstruct(openedAb1.record, { activate: true });
    const abifData = extractAbifTraceData(openedAb1.record)!;
    assert.ok(abifData);
    const discs = listTraceDiscrepancies(abifData);
    assert.ok(discs.length >= 1);
    const geom = buildChromatogramStripGeometry(abifData, { width: 640, height: 162, startBp: 0, visibleBases: 40, selectedBp: discs[0] });
    assert.equal(geom.channels.length, 4);
    const canvasEl = new MiniEl("canvas");
    renderChromatogramCanvas(canvasEl as unknown as HTMLCanvasElement, geom, "light");
    const traceHost = new MiniEl("div");
    const traceViewer = new TraceAlignmentViewer(traceHost, store);
    const nextDiscBtn = traceHost.querySelector('[data-testid="trace-next-discrepancy"]')!;
    nextDiscBtn.dispatchEvent({ type: "click" });
    assert.deepEqual(store.getState().selection, [discs[0], discs[0]! + 1]);
    traceViewer.destroy();
  });

  console.log("B20_E2E_OK:" + JSON.stringify({ enzymes: enzResp.enzymes.length, discrepancies: 1 }));
}

run().catch((err) => {
  console.error(err);
  process.exit(1);
});
"""


def test_b20_live_ui_contrast_gestures_autofit_enzyme_pcr_and_trace_e2e(tmp_path: Path) -> None:
    """B20: Full live daemon + Node UI flow verifying contrast, selection gestures, Auto Fit 10 bp, enzyme lane, PCR Ta, & ABIF strip."""
    node_bin = _resolve_node_bin()
    _ensure_ui_dist(node_bin)

    base_seq = _make_clean_dna(4200, seed=2001)
    # Place EcoRI at 100 and BamHI at 220, plus clean primer binding sites at 580..602 and 1780..1802
    s_list = list(base_seq)
    s_list[100:106] = list("GAATTC")
    s_list[220:226] = list("GGATCC")
    full_seq = "".join(s_list)
    seq_chunks = [full_seq[i : i + 80] for i in range(0, len(full_seq), 80)]

    p_syn = SequenceRecord.model_validate(
        {
            "schema": "nkl/1.0",
            "id": "pSynReporter_B20",
            "name": "pSynReporter_B20",
            "molecule": "DNA",
            "topology": "circular",
            "head_op": None,
            "current": {
                "length": len(full_seq),
                "sha256": "b20_sha256",
                "seq": seq_chunks,
                "features": [
                    {
                        "id": "prom_white",
                        "start": 40,
                        "end": 180,
                        "strand": 1,
                        "type": "promoter",
                        "label": "P_snap_white",
                        "color": "#ffffff",
                        "qualifiers": {"color": "#ffffff"},
                    },
                    {
                        "id": "term_yellow",
                        "start": 200,
                        "end": 300,
                        "strand": -1,
                        "type": "terminator",
                        "label": "T_snap_yellow",
                        "color": "#ffff00",
                        "qualifiers": {"color": "#ffff00"},
                    },
                    {
                        "id": "sfgfp_cds",
                        "start": 600,
                        "end": 1800,
                        "strand": 1,
                        "type": "CDS",
                        "label": "sfGFP",
                        "color": "#0284c7",
                        "qualifiers": {"color": "#0284c7"},
                    },
                ],
                "primers": [
                    {
                        "id": "p_fwd_1",
                        "name": "sfGFP_F",
                        "start": 580,
                        "end": 604,
                        "strand": 1,
                        "sequence": full_seq[580:604],
                        "tail_len": 0,
                        "tm": 61.0,
                    },
                    {
                        "id": "p_rev_1",
                        "name": "sfGFP_R",
                        "start": 1780,
                        "end": 1804,
                        "strand": -1,
                        "sequence": reverse_complement(full_seq[1780:1804]),
                        "tail_len": 0,
                        "tm": 61.5,
                    },
                ],
                "structures_3d": [],
            },
            "ancestors": {},
            "history": [],
        }
    )

    trace_seq = "ACGTACGTACGTACGTACGTACGTACGTACGT"
    ab1_bytes = build_synthetic_abif_bytes(
        trace_seq,
        phred=[5] * 4 + [40] * 24 + [5] * 4,
        fwo_order="CGAT",
        sample_id="b20_trace",
        secondary_peaks={12: ("G", 0.34)},
    )

    token = "b20-token"
    with _live_daemon_server(tmp_path, token) as (base_url, _app):
        ui_src_uri = (REPO_ROOT / "packages" / "ui" / "src").resolve().as_uri()
        driver_path = tmp_path / "b20_driver.ts"
        driver_path.write_text(_B20_NODE_DRIVER.replace("__UI_SRC_URI__", ui_src_uri), encoding="utf-8")

        env = os.environ.copy()
        env.update(
            {
                "NKL_BASE_URL": base_url,
                "NKL_TOKEN": token,
                "NKL_RECORD_JSON": json.dumps(p_syn.model_dump(mode="json", by_alias=True)),
                "NKL_AB1_B64": base64.b64encode(ab1_bytes).decode("ascii"),
            }
        )
        proc = subprocess.run(
            [node_bin, "--no-warnings", "--experimental-strip-types", str(driver_path)],
            cwd=str(REPO_ROOT),
            env=env,
            capture_output=True,
            text=True,
            timeout=60,
            check=False,
        )
        assert proc.returncode == 0, f"B20 Node driver failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        assert "B20_E2E_OK:" in proc.stdout


def test_b21_mocked_qwen_fred_selection_skill_guards_and_extra_body_e2e(tmp_path: Path) -> None:
    """B21: Mocked Qwen `FredAgent` receives `SelectionContext`, loads skill, survives >25k benign `<think>`, trips on `A <-> B` tool cycle, & sends `extra_body`."""
    dna = "AAATGAATTCGGATCC" + _make_clean_cds(30, seed=2101)
    p_syn = SequenceRecord.from_sequence(
        dna,
        id="pSynReporter",
        name="pSynReporter",
        topology="circular",
        features=[Feature(id="sfgfp", type="CDS", label="sfGFP", start=16, end=len(dna), strand=1)],
        primers=[Primer(id="p_fwd", name="p_fwd", sequence=dna[16:38], start=16, end=38, strand=1, tm=60.5)],
    )
    ctx = hydrate_workspace_context(
        workspace_root=REPO_ROOT,
        open_records=[p_syn],
        active_construct_id="pSynReporter",
        selection=(4, 49),
        selection_strand=1,
        selected_primer_details=[{"id": "p_fwd", "name": "p_fwd", "start": 16, "end": 38, "strand": 1, "tm": 60.5}],
    )
    assert ctx.selection_summary is not None
    assert ctx.selection_summary["start_1based"] == 5
    assert ctx.selection_summary["length_bp"] == 45
    assert len(ctx.selected_primer_details) == 1

    # Build a deterministic >25,000-char benign cloning <think> trace (never repeats >=48 chars 4x in 3k window)
    enzymes = ("BsaI", "BsmBI", "EcoRI", "BamHI", "NdeI", "NotI", "BglII", "XhoI")
    think_parts: list[str] = []
    step_i = 0
    while sum(len(p) for p in think_parts) < 25_600:
        step_i += 1
        ez = enzymes[step_i % len(enzymes)]
        think_parts.append(
            f"Step {step_i}: check pSynReporter sfGFP codon {10 + step_i} near {20 + step_i * 7} bp for {ez} compatibility "
            f"(Ta={(58.0 + (step_i % 15) * 0.3):.1f}C, GC={41 + (step_i % 19)}%). "
        )
    long_think = "".join(think_parts)
    assert len(long_think) >= 25_500

    qwen_profile = load_llm_profile("local_openai_compat", workspace_root=REPO_ROOT)
    captured_turn1_kwargs: list[dict[str, Any]] = []
    turn1_calls = 0

    class _Turn1Completions:
        async def create(self, **kwargs: Any) -> Any:
            nonlocal turn1_calls
            turn1_calls += 1
            captured_turn1_kwargs.append(kwargs)
            if turn1_calls == 1:
                tc = types.SimpleNamespace(
                    index=0,
                    id="call_load_skill",
                    function=types.SimpleNamespace(name="load_skill", arguments='{"skill_id":"multistage_cloning"}'),
                )
                return types.SimpleNamespace(
                    choices=[
                        types.SimpleNamespace(
                            message=types.SimpleNamespace(
                                reasoning_content=long_think,
                                content=None,
                                tool_calls=[tc],
                            ),
                            delta=None,
                        )
                    ]
                )
            return types.SimpleNamespace(
                choices=[
                    types.SimpleNamespace(
                        message=types.SimpleNamespace(
                            reasoning_content=None,
                            content="Selection 5..49 inspected using multistage_cloning guidance.",
                            tool_calls=None,
                        ),
                        delta=None,
                    )
                ]
            )

    fred1 = FredAgent(
        workspace_root=tmp_path,
        profile=qwen_profile,
        client=types.SimpleNamespace(chat=types.SimpleNamespace(completions=_Turn1Completions())),
    )
    done1, evs1 = asyncio.run(fred1.run("Plan cloning for active selection", context=ctx))
    assert done1.tool_calls_count == 1
    assert "multistage_cloning" in done1.content
    assert captured_turn1_kwargs[0]["temperature"] == 0.6
    assert captured_turn1_kwargs[0]["top_p"] == 0.95
    assert captured_turn1_kwargs[0]["presence_penalty"] == 0.0
    assert captured_turn1_kwargs[0]["extra_body"]["top_k"] == 20
    # Verify SelectionContext reached the system prompt sent to Qwen
    sys_content = str(captured_turn1_kwargs[0]["messages"][0]["content"])
    assert "pSynReporter" in sys_content
    assert "selection_summary" in sys_content
    assert '"start_1based":5' in sys_content
    assert '"end_1based":49' in sys_content
    assert '"length_bp":45' in sys_content
    finished = [e for e in evs1 if isinstance(e, ToolCallFinishedEvent)]
    assert len(finished) == 1 and finished[0].tool_id == "load_skill"
    assert finished[0].result is not None and "cloning_strategy" in finished[0].result["instructions"]

    # Turn 2: A <-> B oscillation trips ToolCycleGuard cleanly before max_steps=10
    osc_step = 0
    osc_msgs: list[list[dict[str, Any]]] = []

    class _OscCompletions:
        async def create(self, **kwargs: Any) -> Any:
            nonlocal osc_step
            osc_step += 1
            osc_msgs.append(list(kwargs["messages"]))
            if kwargs.get("tools") is None:
                return types.SimpleNamespace(
                    choices=[
                        types.SimpleNamespace(
                            message=types.SimpleNamespace(
                                reasoning_content=None,
                                content="ToolCycleGuard halted oscillation cleanly.",
                                tool_calls=None,
                            ),
                            delta=None,
                        )
                    ]
                )
            if osc_step % 2 == 1:
                tc = types.SimpleNamespace(
                    index=0,
                    id=f"osc_{osc_step}",
                    function=types.SimpleNamespace(name="seq_inspect", arguments='{"action":"overview"}'),
                )
            else:
                tc = types.SimpleNamespace(
                    index=0,
                    id=f"osc_{osc_step}",
                    function=types.SimpleNamespace(name="digest", arguments='{"enzymes":["EcoRI"]}'),
                )
            return types.SimpleNamespace(
                choices=[
                    types.SimpleNamespace(
                        message=types.SimpleNamespace(reasoning_content=None, content=None, tool_calls=[tc]),
                        delta=None,
                    )
                ]
            )

    fred2 = FredAgent(
        workspace_root=tmp_path,
        profile=qwen_profile,
        client=types.SimpleNamespace(chat=types.SimpleNamespace(completions=_OscCompletions())),
    )
    done2, _ = asyncio.run(fred2.run("Inspect pSynReporter", context=ctx, max_steps=10))
    assert done2.steps < 10
    assert "ToolCycleGuard" in done2.content
    assert any(m.get("role") == "tool" and "guard_hint" in str(m.get("content", "")) for m in osc_msgs[-1])


def test_b22_daemon_mcp_opencode_agy_subagents_and_doctor_e2e(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """B22: Live daemon `/mcp` Streamable HTTP + mock `opencode` (`--format json`) & `agy` (`--output-format stream-json`) + `nkl agent doctor --json`."""
    p_syn = SequenceRecord.from_sequence(
        _make_clean_dna(240, seed=2201) + "GAATTC" + _make_clean_dna(240, seed=2202),
        id="pSynReporter",
        name="pSynReporter",
        topology="circular",
        features=[Feature(id="sfgfp", type="CDS", label="sfGFP", start=40, end=200, strand=1, color="#2563eb")],
    )

    # Create deterministic mock opencode (--format json) and agy (--output-format stream-json) subagents
    # that genuinely talk over Streamable HTTP POST /mcp to inspect and modify `pSynReporter` on the live daemon!
    oc_script = tmp_path / "mock_opencode.py"
    oc_script.write_text(
        """
import json, os, urllib.request
cfg = json.loads(os.environ["OPENCODE_CONFIG_CONTENT"])
assert cfg["permission"]["nuklain*"] == "allow"
mcp = cfg["mcp"]["nuklain"]
url = mcp["url"]
hdrs = {"Content-Type": "application/json", **mcp["headers"]}
def rpc(payload):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(), headers=hdrs, method="POST")
    with urllib.request.urlopen(req, timeout=5) as r:
        return json.loads(r.read().decode()), r.headers.get("Mcp-Session-Id")
_, sid = rpc({"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2025-03-26"}})
assert sid
hdrs["Mcp-Session-Id"] = sid
res, _ = rpc({"jsonrpc": "2.0", "id": 2, "method": "tools/call", "params": {"name": "seq_inspect", "arguments": {"action": "overview", "record": "active"}}})
out = json.loads(res["result"]["content"][0]["text"])
print(json.dumps({"type": "step_start", "timestamp": 1}), flush=True)
print(json.dumps({"type": "reasoning", "part": {"text": "Connected to Streamable HTTP /mcp to inspect pSynReporter."}}), flush=True)
print(json.dumps({"type": "tool_use", "part": {"callID": "oc_1", "tool": "nuklain_seq_inspect", "state": {"status": "completed", "input": {"action": "overview"}, "output": out["output"]}}}), flush=True)
print(json.dumps({"type": "text", "part": {"text": f"Inspected pSynReporter ({out['output']['overview']['length']} bp) via live /mcp."}}), flush=True)
""",
        encoding="utf-8",
    )

    agy_script = tmp_path / "mock_agy.py"
    agy_script.write_text(
        """
import json, os, urllib.request
url = os.environ["NUKLAIN_MCP_URL"]
tok = os.environ["NUKLAIN_DAEMON_TOKEN"]
hdrs = {"Content-Type": "application/json", "Authorization": f"Bearer {tok}"}
def rpc(payload):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(), headers=hdrs, method="POST")
    with urllib.request.urlopen(req, timeout=5) as r:
        return json.loads(r.read().decode())
rpc({"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2025-03-26"}})
res = rpc({
    "jsonrpc": "2.0",
    "id": 2,
    "method": "tools/call",
    "params": {
        "name": "seq_edit",
        "arguments": {
            "record": "active",
            "operation": "annotate",
            "feature_id": "kanr_tag",
            "feature_type": "CDS",
            "feature_label": "KanR",
            "start": 280,
            "end": 430,
            "strand": 1,
        },
    },
})
assert not res["result"].get("isError"), res
out = json.loads(res["result"]["content"][0]["text"])
print(json.dumps({"type": "init", "session_id": "agy-s1"}), flush=True)
print(json.dumps({"type": "tool_use", "id": "ag_1", "name": "nuklain_seq_edit", "input": {"operation": "annotate", "feature_id": "kanr_tag"}}), flush=True)
print(json.dumps({"type": "tool_result", "tool_use_id": "ag_1", "name": "nuklain_seq_edit", "output": {"status": out["status"]}}), flush=True)
print(json.dumps({"type": "result", "result": "Annotated KanR on pSynReporter via /mcp stream-json."}), flush=True)
""",
        encoding="utf-8",
    )

    auth_prompt_script = tmp_path / "mock_agy_auth.py"
    auth_prompt_script.write_text(
        "import sys; sys.stdout.write('Please login at https://accounts.google.com/o/oauth2/auth\\n'); sys.stdout.flush()\n",
        encoding="utf-8",
    )

    agents_dir = tmp_path / ".nuklain" / "agents"
    agents_dir.mkdir(parents=True)
    for name, extra_md in (
        ("mock-opencode", "agent_arg: " + str(oc_script)),
        ("mock-agy", "agent_arg: " + str(agy_script)),
        ("mock-agy-auth", "agent_arg: " + str(auth_prompt_script)),
    ):
        (agents_dir / f"{name}.md").write_text(
            f"---\nname: {name}\ntitle: {name}\ndescription: Wave 6 E2E mock agent\n"
            f"driver: cli_agent\nsandbox: direct\nbinary: {sys.executable}\n"
            f"{extra_md}\nattach_mcp: true\n---\n\n{ATTRIBUTION}\n",
            encoding="utf-8",
        )

    token = "b22-token"
    with _live_daemon_server(tmp_path, token) as (base_url, live_app):
        hdrs = {"Authorization": f"Bearer {token}"}

        # 1) Seed pSynReporter into live daemon & exercise Streamable HTTP /mcp lifecycle
        seed = httpx.post(
            f"{base_url}/api/constructs/sync",
            headers=hdrs,
            json={
                "open_records": [p_syn.model_dump(mode="json", by_alias=True)],
                "active_construct_id": p_syn.id,
            },
            timeout=5.0,
        )
        assert seed.status_code == 200

        init_r = httpx.post(
            f"{base_url}/mcp",
            headers=hdrs,
            json={"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2025-03-26"}},
            timeout=5.0,
        )
        assert init_r.status_code == 200
        sess_id = init_r.headers.get("Mcp-Session-Id")
        assert sess_id and sess_id.startswith("nkl-mcp-")

        sse_r = httpx.get(
            f"{base_url}/mcp",
            headers={**hdrs, "Mcp-Session-Id": sess_id, "Accept": "text/event-stream"},
            timeout=5.0,
        )
        assert sse_r.status_code == 200 and ": ping" in sse_r.text

        # 2) Run mock opencode (--format json) agent via /api/agents/mock-opencode/run
        oc_run = httpx.post(
            f"{base_url}/api/agents/mock-opencode/run",
            headers=hdrs,
            json={"prompt": "Inspect active plasmid"},
            timeout=15.0,
        )
        assert oc_run.status_code == 200, oc_run.text
        oc_data = oc_run.json()
        assert "486 bp" in oc_data["done"]["content"]
        assert any(e["type"] == "tool_call_started" and e["tool_id"] == "nuklain_seq_inspect" for e in oc_data["events"])
        assert any(e["type"] == "reasoning_delta" for e in oc_data["events"])

        # 3) Run mock agy (--output-format stream-json) agent modifying pSynReporter live via /mcp
        agy_run = httpx.post(
            f"{base_url}/api/agents/mock-agy/run",
            headers=hdrs,
            json={"prompt": "Annotate KanR on pSynReporter"},
            timeout=15.0,
        )
        assert agy_run.status_code == 200, agy_run.text
        agy_data = agy_run.json()
        assert "Annotated KanR on pSynReporter" in agy_data["done"]["content"]
        assert any(e["type"] == "tool_call_finished" and e["tool_id"] == "nuklain_seq_edit" for e in agy_data["events"])
        updated_feats = [f.id for f in live_app.state.open_records["pSynReporter"].current.features]
        assert "kanr_tag" in updated_feats

        # 4) Auth prompt early-abort maps to HTTP 401 (`AgentAuthRequired`)
        auth_run = httpx.post(
            f"{base_url}/api/agents/mock-agy-auth/run",
            headers=hdrs,
            json={"prompt": "hello"},
            timeout=10.0,
        )
        assert auth_run.status_code == 401
        assert "AgentAuthRequired" in auth_run.text

        # 5) DELETE /mcp session & run `nkl agent doctor --json` against live daemon.json
        del_r = httpx.delete(f"{base_url}/mcp", headers={**hdrs, "Mcp-Session-Id": sess_id}, timeout=5.0)
        assert del_r.status_code == 200

        daemon_json = tmp_path / ".nuklain" / "daemon.json"
        daemon_json.parent.mkdir(parents=True, exist_ok=True)
        daemon_json.write_text(json.dumps({"url": base_url, "token": token}), encoding="utf-8")

        fake_home = tmp_path / "b22_home"
        bin_dir = fake_home / ".local" / "bin"
        bin_dir.mkdir(parents=True)
        fake_agy = bin_dir / "agy"
        fake_agy.write_text("#!/bin/sh\necho ok\n", encoding="utf-8")
        fake_agy.chmod(stat.S_IRWXU)
        monkeypatch.setenv("HOME", str(fake_home))
        monkeypatch.setenv("GEMINI_API_KEY", "gm-b22-dummy-key")

        nkl_bin = str(Path(sys.executable).with_name("nkl"))
        doc_proc = subprocess.run(
            [nkl_bin, "agent", "doctor", "agy-flash", "--workspace", str(tmp_path), "--json"],
            env={**os.environ, "HOME": str(fake_home), "GEMINI_API_KEY": "gm-b22-dummy-key"},
            capture_output=True,
            text=True,
            check=True,
        )
        doc_json = json.loads(doc_proc.stdout)
        assert doc_json["agent"] == "agy-flash"
        assert doc_json["binary_found"] is True
        assert doc_json["credentials_ok"] is True
        assert doc_json["mcp_ok"] is True
        assert "gm-b22-dummy-key" not in doc_proc.stdout
