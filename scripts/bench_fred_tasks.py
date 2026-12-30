#!/usr/bin/env python3
"""Cross-model empirical agent benchmark across 12 biological cloning tasks (B1-B12).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import argparse
import asyncio
import json
import os
import random
import re
import secrets
import shutil
import sys
import tempfile
import threading
import time
import urllib.error
import urllib.request
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

# Ensure repo `packages/core/src` is importable when executed standalone.
_REPO_ROOT = Path(__file__).resolve().parents[1]
_CORE_SRC = _REPO_ROOT / "packages" / "core" / "src"
if str(_CORE_SRC) not in sys.path:
    sys.path.insert(0, str(_CORE_SRC))

import uvicorn  # noqa: E402
from nuklain.agent.fred import (  # noqa: E402
    AssistantDoneEvent,
    FredAgent,
    ReasoningDeltaEvent,
    ThinkingDeltaEvent,
    ThinkingMode,
    ToolCallFinishedEvent,
    ToolCallStartedEvent,
    UICommandEvent,
    hydrate_workspace_context,
    load_llm_profile,
    resolve_api_key,
)
from nuklain.agents import (  # noqa: E402
    AgentRegistry,
    CliAgentRunner,
    diagnose_agent,
    parse_cli_ndjson_line,
    strip_ansi_and_tui,
)
from nuklain.daemon.net import bind_available_localhost_socket  # noqa: E402
from nuklain.daemon.server import create_daemon_app, get_default_registry  # noqa: E402
from nuklain.identity import ATTRIBUTION, find_repo_root  # noqa: E402
from nuklain.io.dispatch import load_sequence, save_sequence  # noqa: E402
from nuklain.model import (  # noqa: E402
    CurrentState,
    Feature,
    SequenceRecord,
    chunk_sequence_80,
    compute_seq_sha256,
)
from nuklain.registry.recorder import ExecutionRecorder  # noqa: E402

_FORBIDDEN_SITES = ("GAATTC", "AAGCTT", "GGTCTC", "GAGACC", "GGATCC", "AGATCT")
_STOP_CODONS = {"TAA", "TAG", "TGA"}
_CODONS = [
    a + b + c
    for a in "ACGT"
    for b in "ACGT"
    for c in "ACGT"
    if (a + b + c) not in _STOP_CODONS
]


def _make_clean_orf(length_bp: int, *, seed: int) -> str:
    """Generate a non-repetitive deterministic in-frame ORF free of test restriction sites."""
    if length_bp < 9 or length_bp % 3 != 0:
        raise ValueError("ORF length must be >= 9 and divisible by 3.")
    rng = random.Random(seed)
    mid_codons_needed = (length_bp // 3) - 2
    seq = "ATG"
    for _ in range(mid_codons_needed):
        for _attempt in range(32):
            cand = rng.choice(_CODONS)
            tail = (seq + cand)[-10:]
            if not any(site in tail for site in _FORBIDDEN_SITES):
                seq += cand
                break
        else:
            seq += "GCT"
    return seq + "TAA"


def _gc_pct(seq: str) -> float:
    clean = seq.upper()
    if not clean:
        return 0.0
    return 100.0 * sum(1 for ch in clean if ch in {"G", "C"}) / len(clean)


def _seed_bench_workspace(ws: Path) -> dict[str, Any]:
    """Create isolated deterministic biological fixtures for B1-B12 (zero external copyrighted fixtures)."""
    gene_insert = _make_clean_orf(720, seed=101)
    (ws / "gene_insert.fasta").write_text(f">gene_insert\n{gene_insert}\n", encoding="utf-8")

    # CDS with one internal BsaI (GGTCTC = Val-Ser in frame) at offset 210 inside 540 bp CDS
    cds_prefix = _make_clean_orf(210, seed=202)[:-3]
    cds_suffix = _make_clean_orf(324, seed=203)[3:]
    bsai_cds = cds_prefix + "GGTCTC" + cds_suffix
    flank_l = "ACGT" * 15
    flank_r = "TGCA" * 15
    cds_rec_seq = flank_l + bsai_cds + flank_r
    cds_start = len(flank_l)
    cds_end = cds_start + len(bsai_cds)
    cds_rec = SequenceRecord(
        id="cds_with_bsai",
        name="cds_with_bsai",
        molecule="DNA",
        topology="circular",
        current=CurrentState(
            length=len(cds_rec_seq),
            sha256=compute_seq_sha256(cds_rec_seq),
            seq=chunk_sequence_80(cds_rec_seq),
            features=[
                Feature(
                    id="cds_target",
                    type="CDS",
                    label="target_enzyme",
                    start=cds_start,
                    end=cds_end,
                    strand=1,
                    qualifiers={"codon_start": ["1"]},
                )
            ],
        ),
    )
    save_sequence(cds_rec, ws / "cds_with_bsai.gb")

    part_a = _make_clean_orf(300, seed=301)
    part_b = _make_clean_orf(300, seed=302)
    (ws / "part_a.fasta").write_text(f">part_a\n{part_a}\n", encoding="utf-8")
    (ws / "part_b.fasta").write_text(f">part_b\n{part_b}\n", encoding="utf-8")

    gg1_seq = "GCGGTCTCA" + "AATG" + _make_clean_orf(180, seed=401) + "GCTT" + "TGAGACCGC"
    gg2_seq = "GCGGTCTCA" + "GCTT" + _make_clean_orf(180, seed=402) + "AATG" + "TGAGACCGC"
    (ws / "gg_part1.fasta").write_text(f">gg_part1\n{gg1_seq}\n", encoding="utf-8")
    (ws / "gg_part2.fasta").write_text(f">gg_part2\n{gg2_seq}\n", encoding="utf-8")

    sanger_read = gene_insert[60:420]
    (ws / "sanger_read_fwd.fasta").write_text(f">sanger_read_fwd\n{sanger_read}\n", encoding="utf-8")

    # Determine expected bundled pBAD24 length dynamically
    reg = get_default_registry()
    rec = ExecutionRecorder(workspace_root=ws, registry=reg)
    pbad = rec.run_tool(
        "connectors",
        {"provider": "vector_library", "action": "fetch", "accession": "pBAD24"},
    )
    pbad_rec = SequenceRecord.model_validate(pbad.output.model_dump(mode="json")["record"])
    return {
        "gene_insert_seq": gene_insert,
        "gene_insert_gc": _gc_pct(gene_insert),
        "pbad24_len": pbad_rec.current.length,
        "part_a_seq": part_a,
        "part_b_seq": part_b,
        "cds_bsai_orig_len": cds_rec.current.length,
    }


@dataclass
class BenchTrace:
    """Recorded tool calls, UI commands, answer text, and metrics for one task execution."""

    answer_text: str = ""
    reasoning_chars: int = 0
    steps: int = 0
    tool_calls: list[dict[str, Any]] = field(default_factory=list)
    tool_errors: int = 0
    ui_commands: list[dict[str, Any]] = field(default_factory=list)


@dataclass(frozen=True)
class BenchTaskSpec:
    """Single deterministic biological benchmark task definition and validator."""

    task_id: str
    tier: int
    title: str
    prompt: str
    validator: Callable[[Path, BenchTrace, dict[str, Any]], tuple[bool, str]]


def _called_tool_ok(trace: BenchTrace, *tool_ids: str) -> bool:
    wanted = set(tool_ids)
    return any(
        tc.get("tool_id") in wanted and tc.get("status") in {"ok", "warning"}
        for tc in trace.tool_calls
    )


def _validate_b1(ws: Path, trace: BenchTrace, meta: dict[str, Any]) -> tuple[bool, str]:  # noqa: ARG001
    pbad_len = str(meta["pbad24_len"])
    opened = any(c.get("action") == "open_construct" for c in trace.ui_commands) or _called_tool_ok(
        trace, "ui_control", "connectors"
    )
    mentions_len = pbad_len in trace.answer_text or f"{meta['pbad24_len']:,}" in trace.answer_text
    ok = opened and mentions_len
    return ok, f"opened={opened}, mentions_len={mentions_len} (expected {pbad_len} bp)"


def _validate_b2(ws: Path, trace: BenchTrace, meta: dict[str, Any]) -> tuple[bool, str]:  # noqa: ARG001
    inspected = _called_tool_ok(trace, "seq_inspect", "ui_control", "annotate")
    mentions_len = "720" in trace.answer_text
    gc_expected = float(meta["gene_insert_gc"])
    nums = [float(x) for x in re.findall(r"\b\d{2}(?:\.\d+)?\b", trace.answer_text)]
    mentions_gc = any(abs(n - gc_expected) <= 2.5 for n in nums)
    ok = inspected and mentions_len and mentions_gc
    return ok, f"inspected={inspected}, len_720={mentions_len}, gc_match={mentions_gc} (expected {gc_expected:.1f}%)"


def _validate_b3(ws: Path, trace: BenchTrace, meta: dict[str, Any]) -> tuple[bool, str]:  # noqa: ARG001
    used = _called_tool_ok(trace, "enzyme_info")
    low = trace.answer_text.lower()
    mentions_compat = "bamhi" in low and "bglii" in low and ("gatc" in low or "compat" in low)
    ok = used and mentions_compat
    return ok, f"enzyme_info={used}, bamhi_bglii_compat={mentions_compat}"


def _validate_b4(ws: Path, trace: BenchTrace, meta: dict[str, Any]) -> tuple[bool, str]:  # noqa: ARG001
    annotated = _called_tool_ok(trace, "annotate", "seq_edit")
    selected = _called_tool_ok(trace, "ui_control") or any(
        c.get("action") in {"select_region", "open_construct", "open_pane"} for c in trace.ui_commands
    )
    ok = annotated and selected
    return ok, f"annotated={annotated}, ui_selected={selected}"


def _validate_b5(ws: Path, trace: BenchTrace, meta: dict[str, Any]) -> tuple[bool, str]:  # noqa: ARG001
    designed = _called_tool_ok(trace, "primer_design")
    ran_pcr = _called_tool_ok(trace, "pcr")
    ok = designed and ran_pcr
    return ok, f"primer_design={designed}, pcr={ran_pcr}"


def _validate_b6(ws: Path, trace: BenchTrace, meta: dict[str, Any]) -> tuple[bool, str]:  # noqa: ARG001
    digested = _called_tool_ok(trace, "digest")
    low = trace.answer_text.lower()
    mentions_bands = bool(re.search(r"\b\d{3,4}\s*bp\b", low))
    ok = digested and mentions_bands
    return ok, f"digest={digested}, mentions_bands={mentions_bands}"


def _validate_b7(ws: Path, trace: BenchTrace, meta: dict[str, Any]) -> tuple[bool, str]:  # noqa: ARG001
    edited = _called_tool_ok(trace, "seq_edit")
    # Accept saved domesticated output file or successful silent_site + convert
    candidates = [p for p in ws.glob("*domesticated*") if p.is_file()]
    if candidates:
        rec = load_sequence(candidates[0])
        seq = rec.sequence_str().upper()
        site_gone = "GGTCTC" not in seq and "GAGACC" not in seq
        return edited and site_gone, f"seq_edit={edited}, saved={candidates[0].name}, bsai_removed={site_gone}"
    ok = edited and ("domest" in trace.answer_text.lower() or "silent" in trace.answer_text.lower() or "ggtctc" in trace.answer_text.lower())
    return ok, f"seq_edit={edited}, silent_domesticated={ok}"


def _validate_b8(ws: Path, trace: BenchTrace, meta: dict[str, Any]) -> tuple[bool, str]:
    dna_p = ws / "pBAD24_insert.dna"
    fa_p = ws / "pBAD24_insert.fasta"
    dna_ok = False
    fa_ok = False
    min_expected_bp = int(meta["pbad24_len"]) + 400
    insert_core = str(meta["gene_insert_seq"])[30:150]
    dna_len = 0
    fa_len = 0
    if dna_p.is_file():
        try:
            rec_dna = load_sequence(dna_p)
            dna_len = rec_dna.current.length
            seq_dna = rec_dna.sequence_str().upper()
            dna_ok = rec_dna.topology == "circular" and dna_len >= min_expected_bp and insert_core in (seq_dna + seq_dna)
        except Exception:
            dna_ok = False
    if fa_p.is_file():
        try:
            rec_fa = load_sequence(fa_p)
            fa_len = rec_fa.current.length
            seq_fa = rec_fa.sequence_str().upper()
            fa_ok = fa_len >= min_expected_bp and insert_core in (seq_fa + seq_fa)
        except Exception:
            fa_ok = False
    ok = dna_ok and fa_ok
    return ok, f"dna_ok={dna_ok}({dna_len}bp), fasta_ok={fa_ok}({fa_len}bp), convert={_called_tool_ok(trace, 'convert')}"


def _validate_b9(ws: Path, trace: BenchTrace, meta: dict[str, Any]) -> tuple[bool, str]:  # noqa: ARG001
    soe_ok = _called_tool_ok(trace, "soe_pcr")
    proto_ok = (ws / "protocols" / "fusion_protocol.md").is_file() and (
        ws / "protocols" / "fusion_protocol.md"
    ).stat().st_size > 80
    ok = soe_ok and proto_ok
    return ok, f"soe_pcr={soe_ok}, fusion_protocol_saved={proto_ok}"


def _validate_b10(ws: Path, trace: BenchTrace, meta: dict[str, Any]) -> tuple[bool, str]:  # noqa: ARG001
    gg_ok = _called_tool_ok(trace, "golden_gate")
    out_p = ws / "gg_assembled.nkl"
    file_ok = False
    if out_p.is_file():
        try:
            rec = load_sequence(out_p)
            file_ok = rec.topology == "circular" and rec.current.length >= 350
        except Exception:
            file_ok = False
    ok = gg_ok and (file_ok or "circular" in trace.answer_text.lower())
    return ok, f"golden_gate={gg_ok}, saved_circular={file_ok}"


def _validate_b11(ws: Path, trace: BenchTrace, meta: dict[str, Any]) -> tuple[bool, str]:  # noqa: ARG001
    strat_ok = _called_tool_ok(trace, "cloning_strategy")
    low = trace.answer_text.lower()
    mentions_entry = "entry" in low and ("cost" in low or "break-even" in low or "breakeven" in low or "$" in low)
    ok = strat_ok and mentions_entry
    return ok, f"cloning_strategy={strat_ok}, cost_analysis={mentions_entry}"


def _validate_b12(ws: Path, trace: BenchTrace, meta: dict[str, Any]) -> tuple[bool, str]:  # noqa: ARG001
    aligned = _called_tool_ok(trace, "align")
    low = trace.answer_text.lower()
    explains_phosphate = ("phosphate" in low or "5'-oh" in low or "5' oh" in low or "unphosphoryl" in low) and (
        "pnk" in low or "kinase" in low or "digest" in low
    )
    ok = aligned and explains_phosphate
    return ok, f"align={aligned}, explains_rsap_5oh={explains_phosphate}"


BENCH_TASKS: tuple[BenchTaskSpec, ...] = (
    BenchTaskSpec(
        task_id="B1",
        tier=1,
        title="Open pBAD24 in UI & report metrics",
        prompt="Open the standard vector `pBAD24` in the UI, inspect it, and report its exact length (bp) and unique EcoRI/HindIII MCS sites.",
        validator=_validate_b1,
    ),
    BenchTaskSpec(
        task_id="B2",
        tier=1,
        title="Open workspace FASTA & inspect",
        prompt="Inspect the workspace file `gene_insert.fasta` and report its exact sequence length (bp) and GC percentage.",
        validator=_validate_b2,
    ),
    BenchTaskSpec(
        task_id="B3",
        tier=2,
        title="REBASE lookup & compatible cohesive ends",
        prompt="Use `enzyme_info` to look up EcoRI, BamHI, HindIII, and BglII (overhangs and compatible ends) and tell me which two enzymes produce compatible cohesive overhangs.",
        validator=_validate_b3,
    ),
    BenchTaskSpec(
        task_id="B4",
        tier=2,
        title="Annotate & highlight in UI",
        prompt="Open `gene_insert.fasta` in the UI, run annotation (`annotate`), and highlight bases 0..720 in the viewer.",
        validator=_validate_b4,
    ),
    BenchTaskSpec(
        task_id="B5",
        tier=3,
        title="Design EcoRI/HindIII primers + simulate PCR",
        prompt="Design PCR primers (`primer_design`) to amplify `gene_insert.fasta` (start=0, end=720) with `EcoRI` on the forward primer and `HindIII` on the reverse primer, then simulate the PCR with `pcr`.",
        validator=_validate_b5,
    ),
    BenchTaskSpec(
        task_id="B6",
        tier=3,
        title="Virtual digest & diagnostic suggestion",
        prompt="Perform a virtual digest of `pBAD24` with `EcoRI` and `HindIII` using `digest` and report the resulting fragment sizes in bp.",
        validator=_validate_b6,
    ),
    BenchTaskSpec(
        task_id="B7",
        tier=3,
        title="Silent BsaI domestication in CDS",
        prompt="Silently domesticate the internal `BsaI` site in `cds_with_bsai.gb` (`seq_edit` `operation='silent_site'`, `enzyme='BsaI'`, `site_action='domesticate'`) while preserving translation, and save as `cds_domesticated.gb`.",
        validator=_validate_b7,
    ),
    BenchTaskSpec(
        task_id="B8",
        tier=4,
        title="Directional cloning into pBAD24 + export",
        prompt=(
            "Clone `gene_insert.fasta` directionally into `pBAD24` between `EcoRI` and `HindIII`: "
            "design EcoRI/HindIII primers, simulate PCR (`pcr`), digest both the PCR product and `pBAD24` with EcoRI+HindIII (`digest`), "
            "ligate the compatible vector backbone and insert fragments into `pBAD24_insert` (`ligation`), and export the final circular construct "
            "as BOTH `pBAD24_insert.dna` (`snapgene`) and `pBAD24_insert.fasta` (`fasta`)."
        ),
        validator=_validate_b8,
    ),
    BenchTaskSpec(
        task_id="B9",
        tier=4,
        title="2-part SOE-PCR fusion + bench protocol",
        prompt=(
            "Design a 2-fragment SOE-PCR fusion (`soe_pcr`) joining `part_a.fasta` (strip stop codon and append a `GGGGS` linker) "
            "to `part_b.fasta`, then export the quantitative wet-lab protocol via `seq_inspect(action='export_protocol')` to `protocols/fusion_protocol.md`."
        ),
        validator=_validate_b9,
    ),
    BenchTaskSpec(
        task_id="B10",
        tier=4,
        title="BsaI Golden Gate assembly + save",
        prompt="Assemble `gg_part1.fasta` and `gg_part2.fasta` using `golden_gate` (`BsaI`) into a circular plasmid and save it to `gg_assembled.nkl`.",
        validator=_validate_b10,
    ),
    BenchTaskSpec(
        task_id="B11",
        tier=5,
        title="Multi-stage Entry Vector break-even analysis",
        prompt="Use `cloning_strategy` to compare 1-stage direct cloning versus a reusable 2-stage `BsaI` Entry Vector architecture for `n_variants=8` constructs into `pBAD24` with a `His6` tag, and report the break-even N* and costs.",
        validator=_validate_b11,
    ),
    BenchTaskSpec(
        task_id="B12",
        tier=5,
        title="Troubleshoot rSAP/5'-OH + align Sanger read",
        prompt=(
            "Align `sanger_read_fwd.fasta` against `gene_insert.fasta` using `align(mode='pairwise')` to verify sequence identity, "
            "AND explain why ligating an unmodified 5'-OH PCR amplicon into an rSAP-dephosphorylated blunt vector fails and how to fix it."
        ),
        validator=_validate_b12,
    ),
)


def load_secrets_file() -> None:
    """Safely populate unset API env vars from `~/.opencode-secrets` or shell profiles without printing secrets."""
    for sec_path in (Path.home() / ".opencode-secrets", Path.home() / ".bashrc", Path.home() / ".zshrc"):
        if not sec_path.is_file():
            continue
        try:
            for line in sec_path.read_text(encoding="utf-8", errors="replace").splitlines():
                clean = line.strip()
                if not clean or clean.startswith("#"):
                    continue
                if clean.startswith("export "):
                    clean = clean[7:].strip()
                if "=" not in clean:
                    continue
                k, v = clean.split("=", 1)
                k = k.strip()
                v = v.strip().strip("'").strip('"')
                if (
                    k
                    and v
                    and k.endswith(("_API_KEY", "_TOKEN", "_KEY"))
                    and "$" not in v
                    and k not in os.environ
                ):
                    os.environ[k] = v
        except OSError:
            continue


async def preflight_targets_async(repo_root: Path) -> dict[str, dict[str, Any]]:
    """Probe local vLLM, SciCORE, and external CLI agents asynchronously for reachability and readiness."""
    load_secrets_file()
    out: dict[str, dict[str, Any]] = {}

    def _probe_http(url: str, headers: dict[str, str] | None = None) -> tuple[bool, str]:
        req = urllib.request.Request(url, method="GET", headers=headers or {})
        try:
            opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
            with opener.open(req, timeout=4.0) as resp:
                return resp.status == 200, f"HTTP {resp.status}"
        except urllib.error.HTTPError as exc:
            return False, f"HTTP {exc.code}"
        except Exception as exc:
            return False, f"{type(exc).__name__}: {exc}"

    ok_loc, det_loc = _probe_http("http://127.0.0.1:8000/v1/models")
    out["local_vllm"] = {"ready": ok_loc, "detail": det_loc, "url": "http://127.0.0.1:8000/v1"}

    sci_prof = load_llm_profile("scicore_openai_compat", workspace_root=repo_root)
    sci_key = resolve_api_key(sci_prof, allow_local_placeholder=False) or ""
    if sci_key:
        os.environ.setdefault("LLM_PLATFORM_API_KEY", sci_key)
        ok_sci, det_sci = _probe_http(
            f"{sci_prof.base_url.rstrip('/')}/models",
            headers={"Authorization": f"Bearer {sci_key}"},
        )
    else:
        ok_sci, det_sci = False, "LLM_PLATFORM_API_KEY unset"
    out["scicore"] = {"ready": ok_sci, "detail": det_sci, "url": sci_prof.base_url}

    registry = AgentRegistry.discover(workspace_root=repo_root)
    for agent_id in ("agy-flash", "agy-pro", "opencode-local", "opencode-scicore"):
        defn = registry.get(agent_id)
        if defn is None:
            out[agent_id] = {"ready": False, "detail": "missing definition"}
            continue
        rep = await diagnose_agent(agent_id, workspace_root=repo_root)
        out[agent_id] = {
            "ready": rep.ready,
            "detail": rep.detail or "; ".join(rep.issues) or ("ready" if rep.ready else "not ready"),
            "checks": [c.model_dump() for c in rep.checks],
        }
    return out


def preflight_targets(repo_root: Path) -> dict[str, dict[str, Any]]:
    """Synchronous entrypoint for CLI `--preflight-only` checks."""
    return asyncio.run(preflight_targets_async(repo_root))


async def _run_openai_target_task(
    *,
    profile_name: str,
    thinking_mode: ThinkingMode,
    task: BenchTaskSpec,
    timeout_s: float,
) -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix=f"nkl_bench_{task.task_id}_") as td:
        ws = Path(td)
        meta = _seed_bench_workspace(ws)
        reg = get_default_registry()
        prof = load_llm_profile(profile_name, workspace_root=ws, thinking_mode=thinking_mode)
        agent = FredAgent(registry=reg, profile=prof, workspace_root=ws)
        ws_ctx = hydrate_workspace_context(workspace_root=ws)
        trace = BenchTrace()
        started = time.monotonic()
        status = "ok"
        error_msg = ""

        async def _drive() -> None:
            nonlocal status, error_msg
            cur_step = 0
            async for ev in agent.stream_turn(
                task.prompt,
                context=ws_ctx,
                thinking_mode=thinking_mode,
            ):
                if isinstance(ev, ReasoningDeltaEvent):
                    trace.reasoning_chars += len(ev.text)
                elif isinstance(ev, ThinkingDeltaEvent):
                    trace.answer_text += ev.delta
                elif isinstance(ev, ToolCallStartedEvent):
                    cur_step = max(cur_step, ev.step)
                elif isinstance(ev, ToolCallFinishedEvent):
                    err_txt = str(getattr(ev, "error", "") or "")
                    trace.tool_calls.append(
                        {"tool_id": ev.tool_id, "status": ev.status, **({"error": err_txt[:220]} if err_txt else {})}
                    )
                    if ev.status not in {"ok", "warning"}:
                        trace.tool_errors += 1
                elif isinstance(ev, UICommandEvent):
                    trace.ui_commands.append(dict(ev.command))
                elif isinstance(ev, AssistantDoneEvent):
                    if ev.content and not trace.answer_text.strip():
                        trace.answer_text = ev.content
                    trace.steps = ev.steps
                    if getattr(ev, "error", None):
                        error_msg = str(ev.error)

        try:
            await asyncio.wait_for(_drive(), timeout=timeout_s)
        except TimeoutError:
            status = "timeout"
            error_msg = f"Timed out after {timeout_s:.1f}s"
        except Exception as exc:
            low = str(exc).lower()
            if "401" in low or "api key" in low or "auth" in low:
                status = "auth_blocked"
            elif "connect" in low or "refused" in low:
                status = "endpoint_unreachable"
            else:
                status = "error"
            error_msg = f"{type(exc).__name__}: {exc}"

        elapsed = round(time.monotonic() - started, 3)
        passed = False
        val_note = error_msg or status
        if status == "ok":
            passed, val_note = task.validator(ws, trace, meta)
            if not passed:
                status = "failed_validation"

        return {
            "task_id": task.task_id,
            "tier": task.tier,
            "title": task.title,
            "passed": passed,
            "status": status,
            "validation_note": val_note,
            "wall_time_s": elapsed,
            "steps": trace.steps,
            "tool_calls": len(trace.tool_calls),
            "tool_errors": trace.tool_errors,
            "reasoning_chars": trace.reasoning_chars,
            "tool_trace": trace.tool_calls,
        }


def _start_temp_daemon(ws: Path, token: str) -> tuple[uvicorn.Server, threading.Thread, int]:
    app = create_daemon_app(workspace_root=ws, token=token)
    sock, port = bind_available_localhost_socket("127.0.0.1", preferred_port=8785, max_probes=32)
    cfg = uvicorn.Config(app, host="127.0.0.1", port=port, log_level="error", lifespan="on")
    server = uvicorn.Server(cfg)

    def _run_srv() -> None:
        server.run(sockets=[sock])

    thread = threading.Thread(target=_run_srv, daemon=True)
    thread.start()
    # Wait briefly until `/api/health` responds.
    deadline = time.monotonic() + 5.0
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    while time.monotonic() < deadline:
        try:
            with opener.open(f"http://127.0.0.1:{port}/api/health", timeout=0.5) as resp:
                if resp.status == 200:
                    break
        except Exception:
            time.sleep(0.05)
    return server, thread, port


async def _run_cli_target_task(
    *,
    agent_id: str,
    thinking_mode: ThinkingMode,
    task: BenchTaskSpec,
    timeout_s: float,
    repo_root: Path,
) -> dict[str, Any]:
    registry = AgentRegistry.discover(workspace_root=repo_root)
    defn = registry.get(agent_id)
    if defn is None:
        return {
            "task_id": task.task_id,
            "tier": task.tier,
            "title": task.title,
            "passed": False,
            "status": "error",
            "validation_note": f"Unknown agent definition {agent_id!r}",
            "wall_time_s": 0.0,
            "steps": 0,
            "tool_calls": 0,
            "tool_errors": 0,
            "reasoning_chars": 0,
        }

    with tempfile.TemporaryDirectory(prefix=f"nkl_cli_{agent_id}_{task.task_id}_") as td:
        ws = Path(td)
        (ws / ".nuklain" / "agent_work").mkdir(parents=True, exist_ok=True)
        # Copy scripts/agents so wrapper resolution in isolated workspace works cleanly
        scripts_dst = ws / "scripts"
        if (repo_root / "scripts" / "agents").is_dir():
            shutil.copytree(repo_root / "scripts" / "agents", scripts_dst / "agents", dirs_exist_ok=True)
        meta = _seed_bench_workspace(ws)
        tok = secrets.token_urlsafe(12)
        srv, th, port = _start_temp_daemon(ws, tok)
        trace = BenchTrace()
        started = time.monotonic()
        status = "ok"
        note = ""
        runner = CliAgentRunner()

        try:
            async for item in runner.stream(
                defn,
                task.prompt,
                workspace_root=ws,
                daemon_url=f"http://127.0.0.1:{port}",
                mcp_url=f"http://127.0.0.1:{port}/mcp",
                daemon_token=tok,
                timeout_s=timeout_s,
                env_overrides={"NUKLAIN_THINKING_MODE": thinking_mode},
            ):
                if hasattr(item, "line") and hasattr(item, "stream"):
                    raw_line = str(getattr(item, "line", "") or "")
                    if getattr(item, "stream", "") == "stdout" and raw_line.strip():
                        parsed = parse_cli_ndjson_line(raw_line)
                        if parsed is None:
                            clean_plain = strip_ansi_and_tui(raw_line).strip()
                            if clean_plain:
                                trace.answer_text += f"{clean_plain}\n"
                        else:
                            for pev in parsed:
                                pkind = str(pev.get("kind") or "")
                                if pkind == "reasoning":
                                    trace.reasoning_chars += len(str(pev.get("text") or ""))
                                elif pkind == "text":
                                    trace.answer_text += str(pev.get("delta") or pev.get("text") or "")
                                elif pkind == "result_text":
                                    rtxt = str(pev.get("text") or "")
                                    if rtxt:
                                        trace.answer_text = rtxt
                else:
                    # Final CliRunResult
                    if getattr(item, "timed_out", False):
                        status = "timeout"
                    elif getattr(item, "returncode", 0) != 0 and not trace.answer_text.strip():
                        combined = f"{getattr(item, 'stderr', '')}\n{getattr(item, 'stdout', '')}".lower()
                        if "resource_exhausted" in combined or "quota" in combined or "429" in combined:
                            status = "quota_exhausted"
                            note = "Quota exhausted"
                        elif "auth" in combined or "login" in combined:
                            status = "auth_blocked"
                            note = "Auth required"
                        else:
                            status = "error"
                            note = str(getattr(item, "stderr", ""))[:240]
        except Exception as exc:
            low = str(exc).lower()
            if "auth" in low:
                status = "auth_blocked"
            elif "quota" in low or "429" in low or "resource_exhausted" in low:
                status = "quota_exhausted"
            else:
                status = "error"
            note = f"{type(exc).__name__}: {exc}"
        finally:
            srv.should_exit = True
            th.join(timeout=3.0)

        # Read executed MCP calls from ws/.nuklain/execution.jsonl and UI state
        exec_log = ws / ".nuklain" / "execution.jsonl"
        if exec_log.is_file():
            for line in exec_log.read_text(encoding="utf-8").splitlines():
                if not line.strip():
                    continue
                try:
                    entry = json.loads(line)
                    tid = str(entry.get("tool_id") or "")
                    st = str(entry.get("status") or "")
                    trace.tool_calls.append({"tool_id": tid, "status": st})
                    if st not in {"ok", "warning"}:
                        trace.tool_errors += 1
                    if tid == "ui_control" and st in {"ok", "warning"}:
                        cmd_inp = (entry.get("replay_spec") or {}).get("input") or {}
                        trace.ui_commands.append(dict(cmd_inp))
                except Exception:
                    continue

        elapsed = round(time.monotonic() - started, 3)
        passed = False
        if status == "ok":
            passed, note = task.validator(ws, trace, meta)
            if not passed:
                status = "failed_validation"

        return {
            "task_id": task.task_id,
            "tier": task.tier,
            "title": task.title,
            "passed": passed,
            "status": status,
            "validation_note": note,
            "wall_time_s": elapsed,
            "steps": len(trace.tool_calls),
            "tool_calls": len(trace.tool_calls),
            "tool_errors": trace.tool_errors,
            "reasoning_chars": trace.reasoning_chars,
            "tool_trace": trace.tool_calls,
        }


def _parse_target(raw: str) -> tuple[str, str, ThinkingMode]:
    """Parse target spec like `local:auto`, `scicore:auto`, `agy-flash`, `opencode-local:off`."""
    part = raw.strip()
    if ":" in part:
        base, mode_raw = part.split(":", 1)
    else:
        base, mode_raw = part, "auto"
    mode: ThinkingMode = mode_raw if mode_raw in {"off", "fast", "auto", "deep"} else "auto"  # type: ignore[assignment]
    if base == "local":
        return "openai", "local_openai_compat", mode
    if base == "scicore":
        return "openai", "scicore_openai_compat", mode
    return "cli", base, mode


async def run_benchmark_async(
    *,
    targets: list[str],
    task_ids: list[str] | None = None,
    concurrency: int = 2,
    timeout_s: float = 120.0,
    json_out: Path | None = None,
) -> dict[str, Any]:
    """Execute benchmark matrix across selected targets and tasks, respecting concurrency and quota stops."""
    repo_root = find_repo_root()
    preflight = await preflight_targets_async(repo_root)
    selected_tasks = (
        [t for t in BENCH_TASKS if t.task_id in set(task_ids)]
        if task_ids
        else list(BENCH_TASKS)
    )
    results_by_target: dict[str, Any] = {}

    for tgt in targets:
        kind, ident, t_mode = _parse_target(tgt)
        # Skip unreachable targets immediately with clean status report.
        if kind == "openai" and ident == "local_openai_compat" and not preflight["local_vllm"]["ready"]:
            results_by_target[tgt] = {
                "target": tgt,
                "ready": False,
                "status": "endpoint_unreachable",
                "detail": preflight["local_vllm"]["detail"],
                "pass_count": 0,
                "total_tasks": len(selected_tasks),
                "tasks": [],
            }
            continue
        if kind == "openai" and ident == "scicore_openai_compat" and not preflight["scicore"]["ready"]:
            results_by_target[tgt] = {
                "target": tgt,
                "ready": False,
                "status": "endpoint_unreachable",
                "detail": preflight["scicore"]["detail"],
                "pass_count": 0,
                "total_tasks": len(selected_tasks),
                "tasks": [],
            }
            continue
        if kind == "cli" and not preflight.get(ident, {}).get("ready", False):
            results_by_target[tgt] = {
                "target": tgt,
                "ready": False,
                "status": "auth_blocked",
                "detail": preflight.get(ident, {}).get("detail", "agent not ready"),
                "pass_count": 0,
                "total_tasks": len(selected_tasks),
                "tasks": [],
            }
            continue

        cap = min(2, max(1, concurrency)) if ident.startswith("agy-") else max(1, concurrency)
        sem = asyncio.Semaphore(cap)
        quota_halted = False
        task_rows: list[dict[str, Any]] = []

        # Run sequentially within a quota-sensitive CLI target so a quota hit stops cleanly without wasting calls.
        if kind == "cli":
            for t in selected_tasks:
                if quota_halted:
                    task_rows.append(
                        {
                            "task_id": t.task_id,
                            "tier": t.tier,
                            "title": t.title,
                            "passed": False,
                            "status": "skipped_after_quota_or_auth",
                            "validation_note": "Stopped retrying after previous quota/auth error",
                            "wall_time_s": 0.0,
                            "steps": 0,
                            "tool_calls": 0,
                            "tool_errors": 0,
                            "reasoning_chars": 0,
                        }
                    )
                    continue
                async with sem:
                    row = await _run_cli_target_task(
                        agent_id=ident,
                        thinking_mode=t_mode,
                        task=t,
                        timeout_s=timeout_s,
                        repo_root=repo_root,
                    )
                task_rows.append(row)
                if row["status"] in {"quota_exhausted", "auth_blocked"}:
                    quota_halted = True
        else:
            # Run OpenAI-compat targets with bounded semaphore
            async def _run_one_oai(
                t: BenchTaskSpec,
                *,
                _sem: asyncio.Semaphore = sem,
                _prof: str = ident,
                _mode: ThinkingMode = t_mode,
            ) -> dict[str, Any]:
                async with _sem:
                    return await _run_openai_target_task(
                        profile_name=_prof,
                        thinking_mode=_mode,
                        task=t,
                        timeout_s=timeout_s,
                    )

            task_rows = await asyncio.gather(*[_run_one_oai(t) for t in selected_tasks])

        pass_count = sum(1 for r in task_rows if r["passed"])
        results_by_target[tgt] = {
            "target": tgt,
            "ready": True,
            "status": "quota_exhausted" if quota_halted else "completed",
            "pass_count": pass_count,
            "total_tasks": len(task_rows),
            "mean_wall_time_s": round(
                sum(float(r["wall_time_s"]) for r in task_rows) / max(1, len(task_rows)),
                2,
            ),
            "tasks": task_rows,
        }

    report = {
        "attribution": ATTRIBUTION,
        "preflight": preflight,
        "targets": results_by_target,
    }
    if json_out is not None:
        json_out.parent.mkdir(parents=True, exist_ok=True)
        json_out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def run_cli_benchmark(
    *,
    targets: str | None = None,
    tasks: str | None = None,
    concurrency: int = 2,
    timeout_s: float = 120.0,
    json_out: Path | None = None,
) -> dict[str, Any]:
    """Synchronous CLI wrapper returning structured benchmark report."""
    tgt_list = (
        [t.strip() for t in targets.split(",") if t.strip()]
        if targets
        else [
            "local:off",
            "local:fast",
            "local:auto",
            "local:deep",
            "scicore:auto",
            "agy-flash",
            "agy-pro",
            "opencode-local:off",
            "opencode-local:auto",
        ]
    )
    task_list = (
        [t.strip().upper() for t in tasks.split(",") if t.strip()]
        if tasks and tasks.strip().lower() != "all"
        else None
    )
    return asyncio.run(
        run_benchmark_async(
            targets=tgt_list,
            task_ids=task_list,
            concurrency=concurrency,
            timeout_s=timeout_s,
            json_out=json_out,
        )
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="NuklAIn Fred & CLI cross-model benchmark (B1-B12).")
    parser.add_argument(
        "--targets",
        default="local:off,local:fast,local:auto,local:deep,scicore:auto,agy-flash,agy-pro,opencode-local:off,opencode-local:auto",
        help="Comma-separated target list.",
    )
    parser.add_argument("--tasks", default="all", help="Comma-separated task IDs (e.g. B1,B5,B8) or 'all'.")
    parser.add_argument("--concurrency", type=int, default=2, help="Max concurrent workers (capped at 2 for agy).")
    parser.add_argument("--timeout-s", type=float, default=120.0, help="Per-task wall timeout in seconds.")
    parser.add_argument(
        "--json-out",
        default=str(_REPO_ROOT / "docs" / "waves" / "wave7_bench_results.json"),
        help="Path to write JSON benchmark report.",
    )
    parser.add_argument("--preflight-only", action="store_true", help="Print endpoint/agent preflight status and exit.")
    args = parser.parse_args()

    if args.preflight_only:
        print(json.dumps(preflight_targets(_REPO_ROOT), indent=2), flush=True)
        return 0

    report = run_cli_benchmark(
        targets=args.targets,
        tasks=args.tasks,
        concurrency=args.concurrency,
        timeout_s=args.timeout_s,
        json_out=Path(args.json_out),
    )
    for tgt, summary in report["targets"].items():
        print(
            f"[{tgt}] status={summary['status']} pass={summary['pass_count']}/{summary['total_tasks']}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
