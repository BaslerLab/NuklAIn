"""Built-in verification, colony PCR/diagnostic digest, HT campaign, and codon optimization wizard handlers.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import html
import json
import math
import re
from collections.abc import Mapping, Sequence
from itertools import combinations
from pathlib import Path
from typing import Any

from Bio import SeqIO
from Bio.Align import PairwiseAligner

from nuklain.identity import ATTRIBUTION
from nuklain.io.dispatch import load_sequence
from nuklain.model.intervals import CircularInterval, Topology, reverse_complement
from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import BiologicalFailureError
from nuklain.registry.spec import ActionContext
from nuklain.render.gel_renderer import agarose_relative_mobility
from nuklain.tools.codon_optimize.tool import (
    _find_motif_and_homopolymer_spans,
    calc_cai,
    load_host_codon_table,
    optimize_cds_sequence,
)
from nuklain.tools.digest.enzymes import (
    load_enzyme_catalog,
    resolve_enzymes,
    scan_restriction_cuts,
)
from nuklain.tools.digest.schema import EnzymeDefinition, RestrictionCut
from nuklain.tools.gibson.schema import InputModel as GibsonInput
from nuklain.tools.gibson.schema import SettingsModel as GibsonSettings
from nuklain.tools.gibson.tool import execute as gibson_execute
from nuklain.tools.pcr.schema import InputModel as PcrInput
from nuklain.tools.pcr.schema import SettingsModel as PcrSettings
from nuklain.tools.pcr.tool import execute as pcr_execute
from nuklain.tools.primer_design.thermo import (
    calc_gc_percent,
    load_polymerase_preset,
)
from nuklain.tools.translate.codon_tables import get_genetic_code
from nuklain.wizards.impl._shared import (
    _PEPTIDE_TAG_DNA,
    _assert_safe_path,
    _build_gel_lanes,
    _call_tool,
    _clean_dna,
    _design_anchored_primer,
    _feature_names,
    _find_cds_feature,
    _make_csv_artifact,
    _make_table,
    _normalize_actor,
    _normalize_tm_settings,
    _plate_geometry,
    _resolve_construct,
    _resolve_enzyme_list,
    _resolve_sequence_list,
    _safe_existing_file,
    _split_multi_fasta,
    _unwrap_linear_slice,
    _write_optional_artifact,
)
from nuklain.wizards.schema import (
    WizardDefinition,
    WizardRunRequest,
    WizardRunResult,
    WizardStatus,
    WizardValidationError,
)


def _load_trace_or_read(item: Any, idx: int, q_thresh: int) -> tuple[str, str]:
    if isinstance(item, Mapping):
        rid = str(item.get("id") or item.get("name") or f"read_{idx + 1}")
        raw_seq = item.get("sequence") or item.get("seq")
        if isinstance(raw_seq, str) and raw_seq.strip():
            return rid, _clean_dna(raw_seq, rid)
        if "path" in item:
            item = item["path"]

    if isinstance(item, SequenceRecord):
        return item.id, item.sequence_str()

    if isinstance(item, (str, Path)):
        text = str(item).strip()
        existing = item if isinstance(item, Path) and item.is_file() else _safe_existing_file(text)
        if existing is not None:
            path = existing
            _assert_safe_path(path)
            if path.suffix.lower() in {".ab1", ".abi"}:
                abi_rec = SeqIO.read(str(path), "abi")  # type: ignore[no-untyped-call]
                raw_calls = str(abi_rec.seq).upper()
                quals = abi_rec.letter_annotations.get("phred_quality", [])
                if quals and len(quals) == len(raw_calls):
                    good = [i for i, q in enumerate(quals) if int(q) >= q_thresh]
                    if good and (good[-1] - good[0] + 1) >= 15:
                        raw_calls = raw_calls[good[0] : good[-1] + 1]
                return path.stem, _clean_dna(raw_calls, path.name)
            loaded = load_sequence(path)
            return loaded.id, loaded.sequence_str()
        if text.startswith(">"):
            parsed = _split_multi_fasta(text)
            if parsed:
                return parsed[0][0], _clean_dna(parsed[0][1], parsed[0][0])
        return f"read_{idx + 1}", _clean_dna(text, f"read_{idx + 1}")

    raise WizardValidationError(f"Unsupported read trace input at index {idx}: {item!r}")


def _resolve_reads_list(
    raw_reads: Any,
    q_thresh: int,
) -> list[tuple[str, str]]:
    if raw_reads is None or raw_reads == "":
        raise WizardValidationError("Missing required Sanger/contig traces in 'reads'")
    if isinstance(raw_reads, str):
        stripped = raw_reads.strip()
        if stripped.startswith(">"):
            parsed = _split_multi_fasta(stripped)
            if not parsed:
                raise WizardValidationError("Empty FASTA reads input")
            return [(name, _clean_dna(seq, name)) for name, seq in parsed]
        items: list[Any] = [tok.strip() for tok in re.split(r"[\n,;]+", stripped) if tok.strip()]
    elif isinstance(raw_reads, (list, tuple)):
        items = list(raw_reads)
    else:
        raise WizardValidationError("'reads' must be a list of reads/paths or FASTA text")
    if not items:
        raise WizardValidationError("'reads' must contain at least one trace/contig")
    return [_load_trace_or_read(it, idx, q_thresh) for idx, it in enumerate(items)]


def _extract_alignment_variants(
    aligner: PairwiseAligner,
    target_ref: str,
    query_seq: str,
    ref_len: int,
    read_id: str,
    orientation: str,
    features: list[Feature],
) -> dict[str, Any]:
    aln = next(iter(aligner.align(target_ref, query_seq)))  # type: ignore[no-untyped-call]
    t_blocks, q_blocks = aln.aligned
    if len(t_blocks) == 0:
        return {
            "read_id": read_id,
            "orientation": orientation,
            "score": float(aln.score),
            "ref_start": 0,
            "ref_end": 0,
            "aligned_bp": 0,
            "identity_pct": 0.0,
            "snps": 0,
            "indels": 0,
            "variants": [],
            "covered_positions": set(),
        }

    ref_start = int(t_blocks[0][0])
    ref_end = int(t_blocks[-1][1])
    matches = 0
    aligned_cols = 0
    snps = 0
    indels = 0
    variants: list[dict[str, Any]] = []
    covered: set[int] = set()

    def _feature_at(pos_mod: int) -> str:
        hits = [f.label or f.id for f in features if f.start <= pos_mod < f.end]
        return ", ".join(hits) if hits else "backbone"

    # Check unaligned internal gaps between aligned blocks
    for b_idx, ((ts_raw, te_raw), (qs_raw, qe_raw)) in enumerate(
        zip(t_blocks, q_blocks, strict=True)
    ):
        ts, te = int(ts_raw), int(te_raw)
        qs, qe = int(qs_raw), int(qe_raw)
        for off in range(te - ts):
            t_pos = ts + off
            q_pos = qs + off
            pos_mod = t_pos % ref_len
            covered.add(pos_mod)
            aligned_cols += 1
            rb = target_ref[t_pos]
            qb = query_seq[q_pos]
            if rb == qb:
                matches += 1
            else:
                snps += 1
                variants.append(
                    {
                        "read_id": read_id,
                        "ref_pos": pos_mod,
                        "kind": "SNP",
                        "ref_base": rb,
                        "read_base": qb,
                        "feature_hit": _feature_at(pos_mod),
                    }
                )
        if b_idx + 1 < len(t_blocks):
            next_ts, _ = t_blocks[b_idx + 1]
            next_qs, _ = q_blocks[b_idx + 1]
            del_len = int(next_ts - te)
            ins_len = int(next_qs - qe)
            if del_len > 0:
                indels += del_len
                aligned_cols += del_len
                variants.append(
                    {
                        "read_id": read_id,
                        "ref_pos": int(te) % ref_len,
                        "kind": f"DEL ({del_len} bp)",
                        "ref_base": target_ref[te:next_ts],
                        "read_base": "-",
                        "feature_hit": _feature_at(int(te) % ref_len),
                    }
                )
            if ins_len > 0:
                indels += ins_len
                aligned_cols += ins_len
                variants.append(
                    {
                        "read_id": read_id,
                        "ref_pos": int(te) % ref_len,
                        "kind": f"INS ({ins_len} bp)",
                        "ref_base": "-",
                        "read_base": query_seq[qe:next_qs],
                        "feature_hit": _feature_at(int(te) % ref_len),
                    }
                )

    identity_pct = (100.0 * matches / aligned_cols) if aligned_cols > 0 else 0.0
    return {
        "read_id": read_id,
        "orientation": orientation,
        "score": float(aln.score),
        "ref_start": ref_start % ref_len,
        "ref_end": ref_end % ref_len if ref_end % ref_len != 0 else ref_len,
        "aligned_bp": aligned_cols,
        "identity_pct": round(identity_pct, 2),
        "snps": snps,
        "indels": indels,
        "variants": variants,
        "covered_positions": covered,
    }


def _run_sequence_verification(
    defn: WizardDefinition,
    request: WizardRunRequest,
    inputs: dict[str, Any],
    settings: dict[str, Any],
    tool_registry: ToolRegistry,
    repo_root: Path,
    preview: bool,
) -> WizardRunResult:
    step_logs: list[dict[str, Any]] = []
    warnings: list[str] = []

    ref_rec = _resolve_construct(
        inputs.get("reference"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="reference",
        fallback_id="reference",
    )
    ref_seq = ref_rec.sequence_str()
    ref_len = len(ref_seq)
    q_thresh = int(settings.get("trim_q_threshold", 20))
    reads = _resolve_reads_list(inputs.get("reads"), q_thresh)

    min_id_raw = inputs.get("min_identity_pct")
    min_id = float(
        min_id_raw if min_id_raw not in (None, "") else settings.get("min_identity_pct", 98.0)
    )
    warn_id = float(settings.get("warn_identity_pct", 99.5))
    allow_rc = bool(settings.get("allow_reverse_complement", True))

    target_ref = ref_seq + ref_seq if ref_rec.topology == "circular" else ref_seq

    aligner = PairwiseAligner(  # type: ignore[no-untyped-call]
        mode="global",
        match_score=2.0,
        mismatch_score=-3.0,
        open_gap_score=-5.0,
        extend_gap_score=-2.0,
    )
    aligner.end_insertion_score = 0.0
    aligner.end_deletion_score = -2.0

    alignment_rows: list[dict[str, Any]] = []
    all_variants: list[dict[str, Any]] = []
    covered_all: set[int] = set()
    fail_count = 0
    warn_count = 0

    for read_id, read_seq in reads:
        fwd_res = _extract_alignment_variants(
            aligner, target_ref, read_seq, ref_len, read_id, "+", ref_rec.current.features
        )
        best_res = fwd_res
        if allow_rc:
            rc_res = _extract_alignment_variants(
                aligner,
                target_ref,
                reverse_complement(read_seq),
                ref_len,
                read_id,
                "-",
                ref_rec.current.features,
            )
            if rc_res["score"] > fwd_res["score"]:
                best_res = rc_res

        id_pct = float(best_res["identity_pct"])
        if id_pct < min_id or best_res["aligned_bp"] == 0:
            read_status = "FAIL"
            fail_count += 1
        elif id_pct < warn_id or best_res["snps"] > 0 or best_res["indels"] > 0:
            read_status = "WARNING"
            warn_count += 1
        else:
            read_status = "PASS"

        covered_all.update(best_res["covered_positions"])
        all_variants.extend(best_res["variants"])
        alignment_rows.append(
            {
                "read_id": read_id,
                "orientation": best_res["orientation"],
                "ref_start": best_res["ref_start"],
                "ref_end": best_res["ref_end"],
                "aligned_bp": best_res["aligned_bp"],
                "identity_pct": best_res["identity_pct"],
                "snps": best_res["snps"],
                "indels": best_res["indels"],
                "status": read_status,
            }
        )

    # Identify uncovered reference gaps and check feature/junction coverage
    gap_rows: list[dict[str, Any]] = []
    gap_start: int | None = None
    for pos in range(ref_len):
        if pos not in covered_all:
            if gap_start is None:
                gap_start = pos
        else:
            if gap_start is not None:
                gap_rows.append(
                    {
                        "region": "uncovered_gap",
                        "start": gap_start,
                        "end": pos,
                        "length_bp": pos - gap_start,
                        "status": "GAP",
                    }
                )
                gap_start = None
    if gap_start is not None:
        gap_rows.append(
            {
                "region": "uncovered_gap",
                "start": gap_start,
                "end": ref_len,
                "length_bp": ref_len - gap_start,
                "status": "GAP",
            }
        )

    coverage_pct = round(100.0 * len(covered_all) / max(1, ref_len), 2)
    if fail_count > 0:
        warnings.append(f"{fail_count} read(s) failed minimum identity threshold ({min_id}%).")
    if all_variants:
        warnings.append(f"Detected {len(all_variants)} sequence variant(s) (SNPs/indels) vs reference.")
    if gap_rows:
        warnings.append(f"{len(gap_rows)} uncovered gap region(s) remain across reference.")

    step_logs.append(
        {
            "step_id": "align_traces",
            "tool": "PairwiseAligner",
            "status": "warning" if warnings else "ok",
            "read_count": len(reads),
        }
    )

    tables = [
        _make_table(
            "read_alignments",
            "Trace & Contig Alignment Summary",
            list(alignment_rows[0].keys()),
            alignment_rows,
        ),
        _make_table(
            "variants",
            "Detected SNPs & Indels",
            ["read_id", "ref_pos", "kind", "ref_base", "read_base", "feature_hit"],
            all_variants,
        ),
        _make_table(
            "coverage_gaps",
            "Uncovered Reference / Junction Gaps",
            ["region", "start", "end", "length_bp", "status"],
            gap_rows,
        ),
    ]

    status: WizardStatus = "warning" if (fail_count or warn_count or all_variants) else "ok"
    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status=status,
        summary=(
            f"Verified {len(reads)} trace(s) against '{ref_rec.id}' ({ref_len} bp): "
            f"coverage {coverage_pct:.1f}%, {len(all_variants)} variant(s), {fail_count} fail(s)."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=[ref_rec.model_dump(mode="json")],
        tables=tables,
        metrics={
            "read_count": len(reads),
            "coverage_pct": coverage_pct,
            "variant_count": len(all_variants),
            "fail_count": fail_count,
            "warn_count": warn_count,
            "pass_count": len(reads) - fail_count - warn_count,
            "gap_count": len(gap_rows),
            "preview": preview,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )


def _parse_edits_spec(raw_edits: Any) -> list[str]:
    if raw_edits is None or raw_edits == "":
        return ["WT"]
    if isinstance(raw_edits, str):
        items = [tok.strip() for tok in re.split(r"[\n,;]+", raw_edits.strip()) if tok.strip()]
    elif isinstance(raw_edits, (list, tuple)):
        items = [str(tok).strip() for tok in raw_edits if str(tok).strip()]
    else:
        raise WizardValidationError("'edits' must be a list or delimited string")
    return items or ["WT"]


def _apply_campaign_edit(insert_seq: str, edit_spec: str) -> tuple[str, str]:
    clean_spec = edit_spec.strip()
    if clean_spec.lower() in {"wt", "none", ""}:
        return insert_seq, "WT"

    low = clean_spec.lower()
    if low in _PEPTIDE_TAG_DNA:
        tag_dna = _PEPTIDE_TAG_DNA[low]
        if insert_seq.endswith(("TAA", "TAG", "TGA")) and len(insert_seq) >= 6:
            return insert_seq[:-3] + tag_dna + insert_seq[-3:], clean_spec
        return insert_seq + tag_dna, clean_spec

    if ":" in clean_spec:
        pos_str, alt_str = clean_spec.split(":", 1)
        pos = int(pos_str.strip())
        alt = _clean_dna(alt_str.strip(), f"edit[{clean_spec}]")
        if pos < 0 or pos >= len(insert_seq):
            raise WizardValidationError(f"Edit position {pos} out of bounds for insert")
        end = min(len(insert_seq), pos + len(alt))
        return insert_seq[:pos] + alt + insert_seq[end:], clean_spec

    dna_edit = _clean_dna(clean_spec, f"edit[{clean_spec}]")
    return insert_seq + dna_edit, clean_spec


def _run_high_throughput_campaign(
    defn: WizardDefinition,
    request: WizardRunRequest,
    inputs: dict[str, Any],
    settings: dict[str, Any],
    tool_registry: ToolRegistry,
    repo_root: Path,
    preview: bool,
) -> WizardRunResult:
    step_logs: list[dict[str, Any]] = []
    warnings: list[str] = []
    actor = _normalize_actor(request.actor)

    vectors = _resolve_sequence_list(
        inputs.get("vectors"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="vectors",
    )
    inserts = _resolve_sequence_list(
        inputs.get("inserts"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="inserts",
    )
    edits = _parse_edits_spec(inputs.get("edits"))
    plate_fmt = int(inputs.get("plate_format") or settings.get("plate_format", "96"))
    if plate_fmt not in (96, 384):
        raise WizardValidationError(f"plate_format must be 96 or 384, got {plate_fmt}")

    method = str(inputs.get("assembly_method") or settings.get("assembly_method", "gibson"))
    min_overlap_bp = int(settings.get("min_overlap_bp", 20))
    gg_enzyme = str(settings.get("golden_gate_enzyme", "BsaI"))
    min_gc = float(settings.get("min_gc_pct", 35.0))
    max_gc = float(settings.get("max_gc_pct", 65.0))
    max_wells_cap = int(settings.get("max_wells_per_plate", 384))
    campaign_name = str(inputs.get("campaign_name") or "htp_campaign")

    total = len(vectors) * len(inserts) * len(edits)
    if total > max_wells_cap:
        raise WizardValidationError(
            f"Combinatorial matrix ({total} constructs) exceeds max_wells_per_plate={max_wells_cap}"
        )
    if total > plate_fmt:
        warnings.append(
            f"Construct count ({total}) spans {math.ceil(total / plate_fmt)} x {plate_fmt}-well plates."
        )

    rows_letters, cols_nums = _plate_geometry(plate_fmt)
    wells: list[dict[str, Any]] = []
    table_rows: list[dict[str, Any]] = []
    built_constructs: list[dict[str, Any]] = []

    pass_count = 0
    warn_count = 0
    fail_count = 0

    idx = 0
    for vec in vectors:
        for ins in inserts:
            for edit_spec in edits:
                plate_num = 1 + (idx // plate_fmt)
                within = idx % plate_fmt
                row_char = rows_letters[within // len(cols_nums)]
                col_num = cols_nums[within % len(cols_nums)]
                well_id = f"{row_char}{col_num:02d}"
                idx += 1

                edited_seq, edit_label = _apply_campaign_edit(ins.sequence_str(), edit_spec)
                mod_ins = SequenceRecord.from_sequence(
                    edited_seq,
                    id=f"{ins.id}_{edit_label}",
                    name=f"{ins.name}_{edit_label}",
                    topology="linear",
                )
                cname = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{vec.id}__{ins.id}__{edit_label}")

                junction_ok = False
                assembled_rec: SequenceRecord | None = None
                fwd_primer = ""
                rev_primer = ""
                well_status = "pass"
                score = 100.0

                try:
                    if method == "golden_gate":
                        gg_res = _call_tool(
                            "golden_gate",
                            {
                                "records": [vec, mod_ins],
                                "product_id": cname,
                                "product_name": cname,
                                "actor": actor,
                            },
                            settings_overrides={
                                "enzyme": gg_enzyme,
                                "circular_only": True,
                            },
                            tool_registry=tool_registry,
                            repo_root=repo_root,
                            step_logs=step_logs,
                            step_id=f"well_{well_id}",
                        ).output
                        assembled_rec = gg_res.record
                        junction_ok = True
                        score = round(float(gg_res.fidelity_score) * 100.0, 2)
                    else:
                        gib_res = _call_tool(
                            "gibson",
                            {
                                "records": [vec, mod_ins],
                                "product_id": cname,
                                "product_name": cname,
                                "actor": actor,
                            },
                            settings_overrides={
                                "min_overlap_bp": min_overlap_bp,
                                "circular_output": True,
                                "design_primers": True,
                            },
                            tool_registry=tool_registry,
                            repo_root=repo_root,
                            step_logs=step_logs,
                            step_id=f"well_{well_id}",
                        ).output
                        assembled_rec = gib_res.record
                        junction_ok = True
                        if gib_res.primers:
                            fwd_primer = gib_res.primers[0].forward_seq
                            rev_primer = gib_res.primers[0].reverse_seq
                        if gib_res.bridged_without_native_overlap:
                            score -= 5.0
                except WizardValidationError:
                    # Record failed assembly on the plate rather than aborting entire 96/384 plate
                    assembled_rec = SequenceRecord.from_sequence(
                        vec.sequence_str() + edited_seq,
                        id=cname,
                        name=cname,
                        topology="circular",
                    )
                    junction_ok = False
                    well_status = "fail"
                    score = 20.0

                assert assembled_rec is not None
                gc_pct = round(calc_gc_percent(assembled_rec.sequence_str()), 2)
                if well_status != "fail" and (gc_pct < min_gc or gc_pct > max_gc):
                    well_status = "warning"
                    score -= 15.0
                if well_status == "pass" and score < 85.0:
                    well_status = "warning"

                if well_status == "pass":
                    pass_count += 1
                elif well_status == "warning":
                    warn_count += 1
                else:
                    fail_count += 1

                if len(built_constructs) < 96:
                    built_constructs.append(assembled_rec.model_dump(mode="json"))

                well_entry = {
                    "plate": plate_num,
                    "well": well_id,
                    "row": row_char,
                    "col": col_num,
                    "construct_name": cname,
                    "vector": vec.id,
                    "insert": ins.id,
                    "edit": edit_label,
                    "length_bp": len(assembled_rec.sequence_str()),
                    "gc_pct": gc_pct,
                    "junction_ok": junction_ok,
                    "score": round(max(0.0, min(100.0, score)), 2),
                    "status": well_status,
                }
                wells.append(well_entry)
                table_rows.append(
                    {
                        **well_entry,
                        "fwd_primer": fwd_primer,
                        "rev_primer": rev_primer,
                    }
                )

    if fail_count > 0 or warn_count > 0:
        warnings.append(
            f"Plate QC summary: {pass_count} pass, {warn_count} warning, {fail_count} fail."
        )

    plate_heatmap = {
        "plate_format": plate_fmt,
        "rows": rows_letters,
        "cols": cols_nums,
        "wells": wells,
    }

    csv_columns = [
        "plate",
        "well",
        "construct_name",
        "vector",
        "insert",
        "edit",
        "length_bp",
        "gc_pct",
        "junction_ok",
        "score",
        "status",
        "fwd_primer",
        "rev_primer",
    ]
    safe_campaign = re.sub(r"[^A-Za-z0-9_.-]+", "_", campaign_name)
    artifacts: list[dict[str, Any]] = []
    if bool(settings.get("include_cherrypick_csv", True)):
        artifacts.append(
            _make_csv_artifact(
                "plate_order_csv",
                "Cherry-Pick / Primer Order CSV",
                f"{safe_campaign}_plate_{plate_fmt}.csv",
                csv_columns,
                table_rows,
                out_dir=request.out_dir,
                preview=preview,
            )
        )

    well_rows_html = "".join(
        "<tr>"
        f"<td>{html.escape(str(w['well']))}</td>"
        f"<td>{html.escape(str(w['construct_name']))}</td>"
        f"<td>{html.escape(str(w['vector']))}</td>"
        f"<td>{html.escape(str(w['insert']))}</td>"
        f"<td>{html.escape(str(w['edit']))}</td>"
        f"<td>{w['length_bp']} bp</td>"
        f"<td>{w['gc_pct']}%</td>"
        f"<td>{'OK' if w['junction_ok'] else 'FAIL'}</td>"
        f"<td>{w['score']}</td>"
        f"<td>{html.escape(str(w['status']))}</td>"
        "</tr>"
        for w in wells
    )
    report_html = (
        "<!doctype html>\n<html lang='en'>\n<head>\n<meta charset='utf-8'/>\n"
        f"<title>NuklAIn Campaign QC Report — {html.escape(campaign_name)}</title>\n"
        "<style>"
        "body{font-family:system-ui,sans-serif;max-width:1100px;margin:2rem auto;padding:0 1rem;color:#0f172a;}"
        ".kpis{display:flex;gap:1rem;margin:1rem 0;}"
        ".kpi{border:1px solid #cbd5e1;border-radius:8px;padding:0.75rem 1rem;background:#f8fafc;}"
        "table{border-collapse:collapse;width:100%;margin-top:1rem;font-size:0.9rem;}"
        "th,td{border:1px solid #e2e8f0;padding:0.4rem 0.6rem;text-align:left;}"
        "th{background:#f1f5f9;}"
        "</style>\n</head>\n<body>\n"
        f"<h1>High-Throughput Campaign QC Summary: {html.escape(campaign_name)}</h1>\n"
        f"<p>Method: <strong>{html.escape(method)}</strong> &middot; Plate format: <strong>{plate_fmt}-well</strong> &middot; Total constructs: <strong>{total}</strong></p>\n"
        "<div class='kpis'>"
        f"<div class='kpi'>Pass: <strong>{pass_count}</strong></div>"
        f"<div class='kpi'>Warning: <strong>{warn_count}</strong></div>"
        f"<div class='kpi'>Fail: <strong>{fail_count}</strong></div>"
        "</div>\n"
        "<table><thead><tr><th>Well</th><th>Construct</th><th>Vector</th><th>Insert</th><th>Edit</th><th>Length</th><th>GC%</th><th>Junction</th><th>Score</th><th>Status</th></tr></thead>"
        f"<tbody>{well_rows_html}</tbody></table>\n"
        f"<footer><p><small>{html.escape(ATTRIBUTION)}</small></p></footer>\n"
        "</body>\n</html>\n"
    )
    artifacts.append(
        _write_optional_artifact(
            "qc_report",
            "HTML Campaign QC Summary Report",
            "report",
            f"{safe_campaign}_qc_report.html",
            report_html,
            out_dir=request.out_dir,
            preview=preview,
        )
    )

    nkl_archive_payload = {
        "format": "nuklain_archive",
        "version": "1.0",
        "campaign": campaign_name,
        "assembly_method": method,
        "plate_format": plate_fmt,
        "total_constructs": total,
        "attribution": ATTRIBUTION,
        "constructs": built_constructs,
        "wells": wells,
    }
    artifacts.append(
        _write_optional_artifact(
            "constructs_archive",
            "Assembled Constructs Archive (.nkl.json)",
            "json",
            f"{safe_campaign}_constructs.nkl.json",
            json.dumps(nkl_archive_payload, indent=2),
            out_dir=request.out_dir,
            preview=preview,
        )
    )

    status: WizardStatus = "warning" if warnings else "ok"
    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status=status,
        summary=(
            f"Executed '{campaign_name}' ({len(vectors)}x{len(inserts)}x{len(edits)} = {total} "
            f"constructs on {plate_fmt}-well plate): {pass_count} pass, {warn_count} warn, {fail_count} fail."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=built_constructs,
        tables=[
            _make_table(
                "campaign_plate",
                f"Combinatorial Plate Layout ({plate_fmt}-well)",
                csv_columns,
                table_rows,
            )
        ],
        plate_heatmap=plate_heatmap,
        artifacts=artifacts,
        metrics={
            "total_constructs": total,
            "plate_format": plate_fmt,
            "pass_count": pass_count,
            "warn_count": warn_count,
            "fail_count": fail_count,
            "preview": preview,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )


def _cuts_to_fragment_sizes(
    cuts: Sequence[RestrictionCut], seq_len: int, topology: Topology
) -> list[int]:
    if not cuts:
        return [seq_len]
    positions = sorted({int(c.top_cut) % seq_len for c in cuts})
    if topology == "circular":
        if len(positions) == 1:
            return [seq_len]
        sizes = [
            (positions[(i + 1) % len(positions)] - positions[i]) % seq_len or seq_len
            for i in range(len(positions))
        ]
        return sorted(sizes, reverse=True)
    sizes = [positions[0]]
    for i in range(len(positions) - 1):
        sizes.append(positions[i + 1] - positions[i])
    sizes.append(seq_len - positions[-1])
    return sorted([s for s in sizes if s > 0], reverse=True)


def _band_pattern_distance(
    bands_a: Sequence[int], bands_b: Sequence[int], gel_percent: float
) -> float:
    """Compute symmetric agarose-mobility pattern distance in [0.0, 1.0]."""
    if len(bands_a) != len(bands_b):
        count_diff = abs(len(bands_a) - len(bands_b))
        # Also evaluate Rf differences among matched/nearest sizes
        rf_a = [agarose_relative_mobility(max(50, b), gel_percent=gel_percent) for b in bands_a]
        rf_b = [agarose_relative_mobility(max(50, b), gel_percent=gel_percent) for b in bands_b]
        max_shift = 0.0
        for ra in rf_a:
            nearest = min(abs(ra - rb) for rb in rf_b)
            max_shift = max(max_shift, nearest)
        return min(1.0, 0.35 + 0.15 * count_diff + 1.8 * max_shift)

    rf_a = sorted(agarose_relative_mobility(max(50, b), gel_percent=gel_percent) for b in bands_a)
    rf_b = sorted(agarose_relative_mobility(max(50, b), gel_percent=gel_percent) for b in bands_b)
    diffs = [abs(a - b) for a, b in zip(rf_a, rf_b, strict=True)]
    max_diff = max(diffs, default=0.0)
    if max_diff < 0.015 and all(abs(x - y) <= max(15, 0.04 * max(x, y)) for x, y in zip(sorted(bands_a), sorted(bands_b), strict=True)):
        return 0.0
    return min(1.0, max_diff * 4.5 + (sum(diffs) / max(1, len(diffs))) * 2.0)


def _run_colony_pcr_diagnostic_digest(
    defn: WizardDefinition,
    request: WizardRunRequest,
    inputs: dict[str, Any],
    settings: dict[str, Any],
    tool_registry: ToolRegistry,
    repo_root: Path,
    preview: bool,
) -> WizardRunResult:
    step_logs: list[dict[str, Any]] = []
    warnings: list[str] = []
    actor = _normalize_actor(request.actor)

    construct = _resolve_construct(
        inputs.get("construct"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="construct",
        fallback_id="cloned_plasmid",
    )
    seq = construct.sequence_str().upper().replace("U", "T")
    seq_len = len(seq)

    insert_label = str(inputs.get("insert_label") or "").strip()
    ins_start_raw = int(inputs.get("insert_start") or 0)
    ins_end_raw = int(inputs.get("insert_end") or 0)

    if insert_label:
        matched_feat = next(
            (
                f
                for f in construct.current.features
                if any(n.lower() == insert_label.lower() for n in _feature_names(f))
            ),
            None,
        )
        if matched_feat is None:
            raise WizardValidationError(
                f"Insert feature '{insert_label}' not found in '{construct.id}'."
            )
        ins_start = matched_feat.start
        ins_end = matched_feat.end
        ins_name = matched_feat.label or matched_feat.id
    elif ins_end_raw > ins_start_raw:
        if ins_start_raw < 0 or ins_end_raw > seq_len:
            raise WizardValidationError(
                f"Invalid insert span [{ins_start_raw}, {ins_end_raw}) for length {seq_len}."
            )
        ins_start = ins_start_raw
        ins_end = ins_end_raw
        ins_name = f"insert_{ins_start}_{ins_end}"
    else:
        cds_feats = [f for f in construct.current.features if f.type.upper() == "CDS"]
        if len(cds_feats) == 1:
            ins_start = cds_feats[0].start
            ins_end = cds_feats[0].end
            ins_name = cds_feats[0].label or cds_feats[0].id
        else:
            raise WizardValidationError(
                "Provide 'insert_label' or coordinate span ('insert_start', 'insert_end')."
            )

    if ins_start >= ins_end:
        raise WizardValidationError(
            "Origin-wrapping insert spans are not supported directly; rotate construct origin first."
        )
    ins_len = ins_end - ins_start
    if ins_len < 30:
        raise WizardValidationError(f"Insert span ({ins_len} bp) must be >= 30 bp.")

    empty_raw = inputs.get("empty_vector")
    if empty_raw not in (None, ""):
        empty_vec = _resolve_construct(
            empty_raw,
            open_records=request.open_records,
            active_construct_id=request.active_construct_id,
            field_label="empty_vector",
            fallback_id="empty_vector",
        )
    else:
        empty_vec = _call_tool(
            "seq_edit",
            {
                "record": construct,
                "operation": "delete",
                "start": ins_start,
                "end": ins_end,
                "actor": actor,
            },
            settings_overrides=None,
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id="synthesize_empty_vector",
        ).output.record
        empty_vec = empty_vec.model_copy(update={"id": f"{construct.id}_empty_vec"})
        warnings.append(
            f"empty_vector not supplied; inferred control by excising [{ins_start}, {ins_end})."
        )

    inverted_vec = _call_tool(
        "seq_edit",
        {
            "record": construct,
            "operation": "revcomp",
            "start": ins_start,
            "end": ins_end,
            "actor": actor,
        },
        settings_overrides=None,
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="synthesize_inverted_clone",
    ).output.record
    inverted_vec = inverted_vec.model_copy(update={"id": f"{construct.id}_inverted"})

    # 1. Design Vector-Insert Junction Colony PCR Primers
    polymerase, tm_method, salt_corr, target_tm, min_len, max_len, max_hp_tm, min_dimer_dg = (
        _normalize_tm_settings(settings)
    )
    preset = load_polymerase_preset(polymerase, workspace_root=repo_root)
    vec_anchor_max = int(settings.get("vector_anchor_max_bp", 450))
    ins_anchor_max = int(settings.get("insert_anchor_max_bp", 450))
    vec_len_avail = (seq_len - ins_len) if construct.topology == "circular" else ins_start
    up_len = min(vec_anchor_max, vec_len_avail)
    down_len = min(ins_anchor_max, ins_len)
    if up_len < 30:
        raise WizardValidationError("Vector backbone upstream of insert is too short (< 30 bp) for colony PCR.")

    up_seq = _unwrap_linear_slice(seq, construct.topology, ins_start - up_len, ins_start)
    down_seq = seq[ins_start : ins_start + down_len]
    junc_seq = up_seq + down_seq
    junc_rec = SequenceRecord.from_sequence(junc_seq, id="colony_junc", topology="linear")

    t_start = max(0, up_len - min(320, up_len))
    t_end = min(len(junc_seq), up_len + min(320, down_len))
    ctx = ActionContext(workspace_root=repo_root, surface="python")

    candidate_pairs: list[tuple[str, str, dict[str, Any], dict[str, Any]]] = []
    if t_end - t_start >= 80:
        try:
            pd_out = _call_tool(
                "primer_design",
                {
                    "record": junc_rec,
                    "mode": "pair",
                    "target_start": t_start,
                    "target_end": t_end,
                    "name_prefix": "colony_pcr",
                    "actor": actor,
                },
                settings_overrides={
                    "polymerase": polymerase,
                    "target_tm": target_tm,
                    "tm_method": tm_method,
                    "salt_correction": salt_corr if salt_corr in {"owczarzy2004", "owczarzy2008", "santalucia1998"} else "owczarzy2008",
                    "min_len": min_len,
                    "max_len": max_len,
                    "max_candidates": 8,
                },
                tool_registry=tool_registry,
                repo_root=repo_root,
                step_logs=step_logs,
                step_id="design_colony_pcr_primers",
            ).output
            for pair in pd_out.pairs:
                if pair.forward.end <= up_len and pair.reverse.start >= up_len:
                    candidate_pairs.append(
                        (
                            pair.forward.sequence,
                            pair.reverse.sequence,
                            {
                                "sequence": pair.forward.sequence,
                                "length_bp": pair.forward.length,
                                "gc_pct": round(float(pair.forward.gc_percent), 2),
                                "binding_tm_c": round(float(pair.forward.binding_tm), 2),
                                "hairpin_tm_c": round(float(pair.forward.hairpin_tm), 2),
                                "homodimer_dg": round(float(pair.forward.homodimer_dg), 2),
                                "qc_ok": bool(pair.forward.qc_passed),
                            },
                            {
                                "sequence": pair.reverse.sequence,
                                "length_bp": pair.reverse.length,
                                "gc_pct": round(float(pair.reverse.gc_percent), 2),
                                "binding_tm_c": round(float(pair.reverse.binding_tm), 2),
                                "hairpin_tm_c": round(float(pair.reverse.hairpin_tm), 2),
                                "homodimer_dg": round(float(pair.reverse.homodimer_dg), 2),
                                "qc_ok": bool(pair.reverse.qc_passed),
                            },
                        )
                    )
        except WizardValidationError:
            pass

    # Deterministic anchored fallback if primer_design windows missed junction split
    if not candidate_pairs:
        vec_win = up_seq[max(0, up_len - 300) : max(30, up_len - 20)]
        ins_win = down_seq[min(20, down_len // 3) : down_len]
        f_fb = _design_anchored_primer(
            vec_win,
            direction="forward",
            tail_seq="",
            target_tm=target_tm,
            preset=preset,
            tm_method=tm_method,
            salt_correction=salt_corr,
            min_len=min_len,
            max_len=max_len,
            max_hairpin_tm=max_hp_tm,
            min_dimer_dg=min_dimer_dg,
        )
        r_fb = _design_anchored_primer(
            ins_win,
            direction="reverse",
            tail_seq="",
            target_tm=target_tm,
            preset=preset,
            tm_method=tm_method,
            salt_correction=salt_corr,
            min_len=min_len,
            max_len=max_len,
            max_hairpin_tm=max_hp_tm,
            min_dimer_dg=min_dimer_dg,
        )
        candidate_pairs.append((f_fb["sequence"], r_fb["sequence"], f_fb, r_fb))

    chosen_cpcr: tuple[str, str, dict[str, Any], dict[str, Any], int] | None = None
    for fwd_seq, rev_seq, f_meta, r_meta in candidate_pairs:
        try:
            pos_pcr = pcr_execute(
                PcrInput(record=construct, fwd_primer=fwd_seq, rev_primer=rev_seq, product_id="cpcr_pos", actor=actor),
                PcrSettings(polymerase=polymerase, min_3prime_match=min(12, min_len)),
                ctx,
            )
        except BiologicalFailureError:
            continue

        empty_band: int | None = None
        try:
            empty_pcr = pcr_execute(
                PcrInput(record=empty_vec, fwd_primer=fwd_seq, rev_primer=rev_seq, product_id="cpcr_empty", actor=actor),
                PcrSettings(polymerase=polymerase, min_3prime_match=min(12, min_len)),
                ctx,
            )
            empty_band = int(empty_pcr.amplicon_bp)
        except BiologicalFailureError:
            empty_band = None

        if empty_band is not None:
            continue

        inv_band: int | None = None
        try:
            inv_pcr = pcr_execute(
                PcrInput(record=inverted_vec, fwd_primer=fwd_seq, rev_primer=rev_seq, product_id="cpcr_inv", actor=actor),
                PcrSettings(polymerase=polymerase, min_3prime_match=min(12, min_len)),
                ctx,
            )
            inv_band = int(inv_pcr.amplicon_bp)
        except BiologicalFailureError:
            inv_band = None

        if inv_band is not None:
            continue

        chosen_cpcr = (fwd_seq, rev_seq, f_meta, r_meta, int(pos_pcr.amplicon_bp))
        break

    if chosen_cpcr is None:
        raise WizardValidationError(
            "Could not find a vector-insert junction colony PCR pair specific to the positive clone."
        )

    fwd_cpcr, rev_cpcr, fwd_meta, rev_meta, cpcr_band_bp = chosen_cpcr
    step_logs.append(
        {
            "step_id": "verify_colony_pcr_specificity",
            "tool": "pcr",
            "status": "ok",
            "correct_bp": cpcr_band_bp,
            "empty_vector": "NO_AMPLICON",
            "inverted_insert": "NO_AMPLICON",
        }
    )

    # 2. Evaluate Commercial Restriction Enzymes & Pairs
    gel_percent = float(settings.get("gel_percent", 1.0))
    ladder_name = str(settings.get("ladder", "1kb_plus"))
    max_diag_frags = int(settings.get("max_diagnostic_fragments", 8))
    catalog_path = str(settings.get("enzyme_catalog", "configs/enzymes/rebase_commercial.toml"))

    cand_raw = inputs.get("candidate_enzymes")
    if cand_raw not in (None, "", []):
        cand_names = _resolve_enzyme_list(cand_raw, "candidate_enzymes")
        cand_enzymes = resolve_enzymes(cand_names, catalog=catalog_path, workspace_root=repo_root)
    else:
        full_catalog = load_enzyme_catalog(catalog_path, workspace_root=repo_root)
        cand_enzymes = [enz for enz in full_catalog.values() if len(enz.site) >= 6]

    meth = {"dam": True, "dcm": True, "cpg": False}
    corr_seq = construct.sequence_str()
    emp_seq = empty_vec.sequence_str()
    inv_seq = inverted_vec.sequence_str()

    # Precompute cuts per enzyme across all 3 constructs
    enz_cuts_map: dict[str, tuple[list[RestrictionCut], list[RestrictionCut], list[RestrictionCut]]] = {}
    cutting_enzymes: list[EnzymeDefinition] = []
    for enz in cand_enzymes:
        c_corr, _ = scan_restriction_cuts(corr_seq, construct.topology, [enz], meth)
        c_emp, _ = scan_restriction_cuts(emp_seq, empty_vec.topology, [enz], meth)
        c_inv, _ = scan_restriction_cuts(inv_seq, inverted_vec.topology, [enz], meth)
        if 1 <= len(c_corr) <= max_diag_frags or 1 <= len(c_emp) <= max_diag_frags:
            enz_cuts_map[enz.name] = (c_corr, c_emp, c_inv)
            cutting_enzymes.append(enz)

    if not cutting_enzymes:
        raise WizardValidationError(
            "No commercial restriction enzymes cut the construct within fragment limits."
        )

    digest_candidates: list[dict[str, Any]] = []

    def _eval_combo(enz_combo: tuple[EnzymeDefinition, ...]) -> None:
        c_corr: list[RestrictionCut] = []
        c_emp: list[RestrictionCut] = []
        c_inv: list[RestrictionCut] = []
        for e in enz_combo:
            cc, ce, ci = enz_cuts_map[e.name]
            c_corr.extend(cc)
            c_emp.extend(ce)
            c_inv.extend(ci)
        if len(c_corr) == 0 or len(c_corr) > max_diag_frags:
            return
        b_corr = _cuts_to_fragment_sizes(c_corr, len(corr_seq), construct.topology)
        b_emp = _cuts_to_fragment_sizes(c_emp, len(emp_seq), empty_vec.topology)
        b_inv = _cuts_to_fragment_sizes(c_inv, len(inv_seq), inverted_vec.topology)

        d_empty = _band_pattern_distance(b_corr, b_emp, gel_percent)
        d_inv = _band_pattern_distance(b_corr, b_inv, gel_percent)
        distinguishes_empty = d_empty >= 0.15
        distinguishes_inv = d_inv >= 0.15

        # Gel resolution bonus: penalize doublets / sub-60bp bands
        rfs = sorted(agarose_relative_mobility(max(50, b), gel_percent=gel_percent) for b in b_corr)
        min_gap_rf = min((rfs[i + 1] - rfs[i] for i in range(len(rfs) - 1)), default=0.5)
        small_pen = 6.0 * sum(1 for b in b_corr if b < 60)
        frag_pen = max(0, len(b_corr) - 5) * 4.0
        combo_pen = 2.0 if len(enz_combo) > 1 else 0.0
        res_bonus = min(10.0, min_gap_rf * 80.0)

        raw_score = (45.0 * d_empty) + (45.0 * d_inv) + res_bonus - small_pen - frag_pen - combo_pen
        score = round(max(0.0, min(100.0, raw_score)), 2)

        digest_candidates.append(
            {
                "enzymes": "+".join(e.name for e in enz_combo),
                "enzyme_list": [e.name for e in enz_combo],
                "score": score,
                "distinguishes_empty": distinguishes_empty,
                "distinguishes_orientation": distinguishes_inv,
                "correct_bands_bp": b_corr,
                "empty_bands_bp": b_emp,
                "inverted_bands_bp": b_inv,
                "min_band_sep_rf": round(min_gap_rf, 4),
            }
        )

    for enz in cutting_enzymes:
        _eval_combo((enz,))
    pair_pool = [e for e in cutting_enzymes if len(enz_cuts_map[e.name][0]) <= 4][:20]
    for e1, e2 in combinations(pair_pool, 2):
        _eval_combo((e1, e2))

    digest_candidates.sort(
        key=lambda d: (
            -float(d["score"]),
            -(1 if d["distinguishes_orientation"] else 0),
            len(d["enzyme_list"]),
            d["enzymes"],
        )
    )
    if not digest_candidates:
        raise WizardValidationError("No diagnostic restriction digest candidates yielded readable bands.")

    best_digest = digest_candidates[0]
    best_enz_list = best_digest["enzyme_list"]

    dig_corr = _call_tool(
        "digest",
        {"record": construct, "enzymes": best_enz_list, "actor": actor},
        settings_overrides={"gel_percent": gel_percent, "ladder": ladder_name},
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="digest_correct_clone",
    ).output
    dig_emp = _call_tool(
        "digest",
        {"record": empty_vec, "enzymes": best_enz_list, "actor": actor},
        settings_overrides={"gel_percent": gel_percent, "ladder": ladder_name},
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="digest_empty_vector",
    ).output
    dig_inv = _call_tool(
        "digest",
        {"record": inverted_vec, "enzymes": best_enz_list, "actor": actor},
        settings_overrides={"gel_percent": gel_percent, "ladder": ladder_name},
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="digest_inverted_insert",
    ).output

    enz_label = best_digest["enzymes"]
    gel_lanes = _build_gel_lanes(
        ladder_name,
        gel_percent,
        [
            ("Colony PCR: Correct Clone", [(cpcr_band_bp, f"{cpcr_band_bp} bp")]),
            ("Colony PCR: Empty Vector", []),
            (f"Digest ({enz_label}): Correct", [(int(f.length), f"{f.length} bp") for f in dig_corr.fragments]),
            (f"Digest ({enz_label}): Empty", [(int(f.length), f"{f.length} bp") for f in dig_emp.fragments]),
            (f"Digest ({enz_label}): Inverted", [(int(f.length), f"{f.length} bp") for f in dig_inv.fragments]),
        ],
    )

    primer_table_rows = [
        {
            "role": "Vector Forward",
            "sequence": fwd_cpcr,
            "length_bp": fwd_meta["length_bp"],
            "tm_c": fwd_meta["binding_tm_c"],
            "gc_pct": fwd_meta["gc_pct"],
            "hairpin_tm_c": fwd_meta["hairpin_tm_c"],
            "correct_clone_bp": cpcr_band_bp,
            "empty_vector": "NO_AMPLICON",
            "inverted_insert": "NO_AMPLICON",
        },
        {
            "role": "Insert Reverse",
            "sequence": rev_cpcr,
            "length_bp": rev_meta["length_bp"],
            "tm_c": rev_meta["binding_tm_c"],
            "gc_pct": rev_meta["gc_pct"],
            "hairpin_tm_c": rev_meta["hairpin_tm_c"],
            "correct_clone_bp": cpcr_band_bp,
            "empty_vector": "NO_AMPLICON",
            "inverted_insert": "NO_AMPLICON",
        },
    ]

    top_n = int(settings.get("max_enzyme_candidates", 10))
    digest_table_rows = [
        {
            "enzymes": row["enzymes"],
            "score": row["score"],
            "distinguishes_empty": row["distinguishes_empty"],
            "distinguishes_orientation": row["distinguishes_orientation"],
            "correct_bands_bp": ", ".join(str(b) for b in row["correct_bands_bp"]),
            "empty_bands_bp": ", ".join(str(b) for b in row["empty_bands_bp"]),
            "inverted_bands_bp": ", ".join(str(b) for b in row["inverted_bands_bp"]),
            "min_band_sep_rf": row["min_band_sep_rf"],
        }
        for row in digest_candidates[:top_n]
    ]

    if not best_digest["distinguishes_orientation"]:
        warnings.append(
            f"Top digest '{enz_label}' separates Correct vs Empty Vector, but Correct and Inverted Insert share identical band sizes (rely on directional colony PCR)."
        )

    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status="warning" if warnings else "ok",
        summary=(
            f"Designed junction colony PCR ({cpcr_band_bp} bp on '{construct.id}' vs NO_AMPLICON on empty vector) "
            f"and ranked {len(digest_candidates)} diagnostic digest(s); top='{enz_label}' (score {best_digest['score']})."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=[construct.model_dump(mode="json")],
        tables=[
            _make_table("colony_pcr_primers", "Vector-Insert Junction Colony PCR Primers", list(primer_table_rows[0].keys()), primer_table_rows),
            _make_table("diagnostic_digests", "Ranked Commercial Diagnostic Digests", list(digest_table_rows[0].keys()), digest_table_rows),
        ],
        gel_lanes=gel_lanes,
        metrics={
            "insert_name": ins_name,
            "colony_pcr_correct_bp": cpcr_band_bp,
            "colony_pcr_empty_vector": "NO_AMPLICON",
            "colony_pcr_inverted_insert": "NO_AMPLICON",
            "best_digest_enzymes": enz_label,
            "best_digest_score": best_digest["score"],
            "distinguishes_empty": best_digest["distinguishes_empty"],
            "distinguishes_orientation": best_digest["distinguishes_orientation"],
            "evaluated_digests": len(digest_candidates),
            "preview": preview,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )


def _load_compat_codon_usage_weights() -> dict[str, dict[str, float]]:
    """Populate compatibility weights map from `configs/cloning_standards/codon_tables.toml`."""
    out: dict[str, dict[str, float]] = {}
    for h in ("ecoli_k12", "s_cerevisiae", "human", "cho", "insect_sf9"):
        try:
            out[h] = load_host_codon_table(h).weights
        except FileNotFoundError:
            pass
    return out


_CODON_USAGE_WEIGHTS: dict[str, dict[str, float]] = _load_compat_codon_usage_weights()


def _calc_cai(dna: str, weights: Mapping[str, float]) -> float:
    return calc_cai(dna, weights)


def _find_forbidden_spans(
    dna: str,
    avoid_motifs: Sequence[str],
    max_homopolymer_bp: int,
) -> list[tuple[int, int, str]]:
    spans = _find_motif_and_homopolymer_spans(dna, avoid_motifs, (), max_homopolymer_bp)
    return [(sp.start, sp.end, sp.detail) for sp in spans]


def _run_codon_optimization_synthesis(
    defn: WizardDefinition,
    request: WizardRunRequest,
    inputs: dict[str, Any],
    settings: dict[str, Any],
    tool_registry: ToolRegistry,
    repo_root: Path,
    preview: bool,
) -> WizardRunResult:
    step_logs: list[dict[str, Any]] = []
    warnings: list[str] = []
    actor = _normalize_actor(request.actor)

    cds_rec = _resolve_construct(
        inputs.get("cds_construct"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="cds_construct",
        fallback_id="cds_construct",
    )
    raw_host = str(inputs.get("host_organism") or settings.get("host_organism", "ecoli_k12"))
    try:
        host_table = load_host_codon_table(raw_host, workspace_root=repo_root)
    except (ValueError, KeyError, FileNotFoundError) as exc:
        raise WizardValidationError(f"Unsupported host_organism '{raw_host}': {exc}") from exc

    host = host_table.host_id
    genetic_code = int(settings.get("genetic_code", host_table.default_genetic_code))
    get_genetic_code(genetic_code)  # Validate official NCBI code ID

    max_homopolymer_bp = int(inputs.get("max_homopolymer_bp") or settings.get("max_homopolymer_bp", 5))
    max_tile_bp = int(inputs.get("max_tile_bp") or settings.get("max_tile_bp", 1500))
    tile_overlap_bp = int(inputs.get("tile_overlap_bp") or settings.get("tile_overlap_bp", 30))
    tile_adapter_mode = str(inputs.get("tile_adapter_mode") or "gibson")
    gg_enzyme = str(settings.get("golden_gate_enzyme", "BsaI"))
    product_name = str(inputs.get("product_name") or f"{cds_rec.id}_{host}_opt")
    gc_min_pct = float(settings.get("target_gc_min", 0.0))
    gc_max_pct = float(settings.get("target_gc_max", 100.0))

    avoid_raw = inputs.get("avoid_enzymes")
    avoid_list = _resolve_enzyme_list(avoid_raw, "avoid_enzymes") if avoid_raw not in (None, "", []) else []
    if tile_adapter_mode == "golden_gate" and gg_enzyme not in avoid_list:
        avoid_list.append(gg_enzyme)
    avoid_enz_defs = resolve_enzymes(avoid_list, workspace_root=repo_root) if avoid_list else []
    re_motifs: list[str] = []
    for enz in avoid_enz_defs:
        re_motifs.append(enz.site)
        rc_s = reverse_complement(enz.site)
        if rc_s != enz.site:
            re_motifs.append(rc_s)

    cds_id = str(inputs.get("cds_feature_id") or "").strip() or None
    cds_feat = _find_cds_feature(cds_rec, cds_id)
    full_seq = cds_rec.sequence_str().upper().replace("U", "T")

    if cds_feat is not None:
        if cds_feat.start >= cds_feat.end:
            raise WizardValidationError("Origin-wrapping CDS optimization is unsupported; rotate origin first.")
        orig_cds = CircularInterval(start=cds_feat.start, end=cds_feat.end, strand=cds_feat.strand).extract(
            full_seq, cds_rec.topology, orient_by_strand=True
        )
    else:
        orig_cds = full_seq

    try:
        opt_core = optimize_cds_sequence(
            dna_cds=orig_cds,
            host_organism=host,
            genetic_code=genetic_code,
            avoid_enzymes=avoid_list,
            max_homopolymer_bp=max_homopolymer_bp,
            gc_min_pct=gc_min_pct,
            gc_max_pct=gc_max_pct,
            preserve_terminal_stop=True,
            workspace_root=repo_root,
        )
    except (ValueError, KeyError, BiologicalFailureError) as exc:
        raise WizardValidationError(str(exc)) from exc

    opt_cds = opt_core.optimized_dna
    orig_cai = float(opt_core.cai_before if opt_core.cai_before is not None else 0.0)
    opt_cai = opt_core.cai_after
    orig_gc = float(opt_core.gc_percent_before if opt_core.gc_percent_before is not None else 0.0)
    opt_gc = opt_core.gc_percent_after

    orig_viol = _find_motif_and_homopolymer_spans(orig_cds, re_motifs, (), max_homopolymer_bp)
    rem_viol = _find_motif_and_homopolymer_spans(opt_cds, re_motifs, (), max_homopolymer_bp)
    orig_sites = sum(1 for v in orig_viol if v.kind == "restriction_site")
    rem_sites = sum(1 for v in rem_viol if v.kind == "restriction_site")
    orig_hps = sum(1 for v in orig_viol if v.kind == "homopolymer")
    rem_hps = sum(1 for v in rem_viol if v.kind == "homopolymer")

    for w in opt_core.warnings:
        if cds_feat is not None or "internal stop" not in w:
            warnings.append(w)

    # Update SequenceRecord via seq_edit
    if cds_feat is not None:
        replacement_dna = opt_cds if cds_feat.strand == 1 else reverse_complement(opt_cds)
        edit_out = _call_tool(
            "seq_edit",
            {
                "record": cds_rec,
                "operation": "replace",
                "start": cds_feat.start,
                "end": cds_feat.end,
                "sequence": replacement_dna,
                "actor": actor,
            },
            settings_overrides=None,
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id="replace_optimized_cds",
        ).output
        out_rec = edit_out.record.model_copy(
            update={"id": re.sub(r"[^A-Za-z0-9_.-]+", "_", product_name), "name": product_name}
        )
    else:
        out_rec = _call_tool(
            "seq_edit",
            {
                "record": cds_rec,
                "operation": "replace",
                "start": 0,
                "end": len(full_seq),
                "sequence": opt_cds,
                "actor": actor,
            },
            settings_overrides=None,
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id="replace_optimized_cds",
        ).output.record.model_copy(
            update={"id": re.sub(r"[^A-Za-z0-9_.-]+", "_", product_name), "name": product_name}
        )

    # Tile sequence into overlapping synthesis fragments when > max_tile_bp
    opt_len = len(opt_cds)
    tile_rows: list[dict[str, Any]] = []
    eff_tile_ov = 4 if tile_adapter_mode == "golden_gate" else min(tile_overlap_bp, max_tile_bp // 3)
    if opt_len <= max_tile_bp:
        boundaries = [(0, opt_len)]
    else:
        stride = max(60, max_tile_bp - eff_tile_ov)
        n_tiles = max(2, math.ceil((opt_len - eff_tile_ov) / stride))
        step = (opt_len - eff_tile_ov) / n_tiles
        boundaries = []
        for t_i in range(n_tiles):
            if t_i == 0:
                s_i = 0
            elif tile_adapter_mode == "golden_gate":
                s_i = max(0, boundaries[-1][1] - 4)
            else:
                s_i = max(0, int(round(t_i * step)))
            e_i = opt_len if t_i == n_tiles - 1 else min(opt_len, int(round((t_i + 1) * step)) + eff_tile_ov)
            boundaries.append((s_i, e_i))

    gg_tile_enz = resolve_enzymes([gg_enzyme], workspace_root=repo_root)[0] if tile_adapter_mode == "golden_gate" else None
    for t_idx, (t_start, t_end) in enumerate(boundaries):
        core_seq = opt_cds[t_start:t_end]
        ov_next = max(0, t_end - boundaries[t_idx + 1][0]) if t_idx + 1 < len(boundaries) else 0
        five_ad = ""
        three_ad = ""
        if tile_adapter_mode == "golden_gate" and gg_tile_enz is not None:
            sp = "A" * max(1, gg_tile_enz.cut_top - len(gg_tile_enz.site))
            five_ad = f"GACT{gg_tile_enz.site}{sp}"
            three_ad = f"{sp}{reverse_complement(gg_tile_enz.site)}AGTC"
        elif tile_adapter_mode == "gibson" and len(boundaries) > 1:
            five_ad = f"[overlap:{t_start}..{t_start + tile_overlap_bp}]" if t_idx > 0 else ""
            three_ad = f"[overlap:{t_end - ov_next}..{t_end}]" if t_idx + 1 < len(boundaries) else ""

        full_tile = (
            f"{five_ad}{core_seq}{three_ad}"
            if tile_adapter_mode == "golden_gate"
            else core_seq
        )
        tile_rows.append(
            {
                "tile_id": f"tile_{t_idx + 1:02d}",
                "start_bp": t_start,
                "end_bp": t_end,
                "core_bp": len(core_seq),
                "total_bp": len(full_tile),
                "overlap_next_bp": max(0, ov_next),
                "gc_pct": round(calc_gc_percent(full_tile), 2),
                "five_prime_adapter": five_ad,
                "three_prime_adapter": three_ad,
                "sequence": full_tile,
            }
        )

    # Verify Gibson tile reassembly matches opt_cds when tiled > 1
    if tile_adapter_mode == "gibson" and len(tile_rows) >= 2:
        stitched = str(tile_rows[0]["sequence"])
        overlap_ok = True
        for t_i in range(len(tile_rows) - 1):
            ov_bp = int(tile_rows[t_i]["overlap_next_bp"])
            cur_s = str(tile_rows[t_i]["sequence"])
            nxt_s = str(tile_rows[t_i + 1]["sequence"])
            if ov_bp <= 0 or cur_s[-ov_bp:] != nxt_s[:ov_bp]:
                overlap_ok = False
                break
            stitched += nxt_s[ov_bp:]
        if not overlap_ok or stitched != opt_cds:
            warnings.append("Synthesis tile overlap stitching differed from optimized CDS.")
        else:
            # Also confirm gibson_execute agrees whenever tile overlaps are unique k-mers
            ov_kmers = [str(r["sequence"])[-int(r["overlap_next_bp"]) :] for r in tile_rows[:-1]]
            all_unique = all(opt_cds.count(k) == 1 for k in ov_kmers if k)
            if all_unique:
                ctx = ActionContext(workspace_root=repo_root, surface="python")
                tile_recs = [
                    SequenceRecord.from_sequence(r["sequence"], id=r["tile_id"], topology="linear")
                    for r in tile_rows
                ]
                try:
                    reasm = gibson_execute(
                        GibsonInput(records=tile_recs, product_id="tile_reassembly", actor=actor),
                        GibsonSettings(
                            min_overlap_bp=min(tile_overlap_bp, 15),
                            max_overlap_bp=max(tile_overlap_bp + 20, 120),
                            circular_output=False,
                            allow_flip=False,
                            design_primers=False,
                        ),
                        ctx,
                    )
                    if reasm.record.sequence_str() != opt_cds:
                        warnings.append("Synthesis tile reassembly length differed from optimized CDS.")
                except Exception as exc:
                    warnings.append(f"Tile overlap reassembly check failed: {exc}")

    metric_rows = [
        {"metric": "Length (bp)", "original": len(orig_cds), "optimized": len(opt_cds)},
        {"metric": "Host CAI", "original": orig_cai, "optimized": opt_cai},
        {"metric": "GC Content (%)", "original": orig_gc, "optimized": opt_gc},
        {"metric": "Forbidden Enzyme Sites", "original": orig_sites, "optimized": rem_sites},
        {"metric": f"Homopolymers (>= {max_homopolymer_bp + 1} bp)", "original": orig_hps, "optimized": rem_hps},
        {"metric": "Amino Acid Identity (%)", "original": 100.0, "optimized": 100.0},
    ]

    step_logs.append(
        {
            "step_id": "codon_optimize_and_tile",
            "tool": "codon_optimization_synthesis",
            "status": "warning" if warnings else "ok",
            "host": host,
            "tile_count": len(tile_rows),
        }
    )

    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status="warning" if warnings else "ok",
        summary=(
            f"Optimized '{cds_rec.id}' for {host} (CAI {orig_cai:.3f} -> {opt_cai:.3f}, "
            f"forbidden sites {orig_sites} -> {rem_sites}, homopolymers {orig_hps} -> {rem_hps}) "
            f"across {len(tile_rows)} synthesis tile(s)."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=[out_rec.model_dump(mode="json")],
        tables=[
            _make_table("optimization_metrics", "Codon Optimization & Domestication Metrics", ["metric", "original", "optimized"], metric_rows),
            _make_table("synthesis_tiles", "Overlapping Synthesis Tiles", list(tile_rows[0].keys()), tile_rows),
        ],
        metrics={
            "host_organism": host,
            "genetic_code": genetic_code,
            "orig_cai": orig_cai,
            "optimized_cai": opt_cai,
            "orig_gc_pct": orig_gc,
            "optimized_gc_pct": opt_gc,
            "orig_forbidden_sites": orig_sites,
            "remaining_forbidden_sites": rem_sites,
            "orig_homopolymers_ge6": orig_hps,
            "remaining_homopolymers_ge6": rem_hps,
            "aa_identity_pct": 100.0,
            "tile_count": len(tile_rows),
            "tile_adapter_mode": tile_adapter_mode,
            "preview": preview,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )

