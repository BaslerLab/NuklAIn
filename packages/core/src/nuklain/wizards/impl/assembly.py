"""Built-in multi-fragment assembly wizard handlers (Gibson/HiFi, Golden Gate, SOE-PCR, multi-stage entry).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import re
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel

from nuklain.history.protocol import export_cloning_protocol
from nuklain.identity import ATTRIBUTION
from nuklain.model.intervals import reverse_complement
from nuklain.model.sequence import SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.tools.cloning_strategy.schema import SettingsModel as StrategySettings
from nuklain.tools.cloning_strategy.tool import _load_linker_tag_map, classify_oligo_tier
from nuklain.tools.digest.enzymes import (
    resolve_enzymes,
    scan_restriction_cuts,
)
from nuklain.tools.primer_design.thermo import (
    calc_gc_percent,
    calc_hairpin,
    calc_tm,
)
from nuklain.tools.translate.codon_tables import get_genetic_code
from nuklain.wizards.impl._shared import (
    _STRICT_ACGT_RE,
    _build_gel_lanes,
    _build_primer_oligo_tsv_artifact,
    _call_tool,
    _make_table,
    _normalize_actor,
    _pick_float,
    _pick_int,
    _resolve_construct,
    _resolve_sequence_list,
    _write_optional_artifact,
)
from nuklain.wizards.schema import (
    WizardDefinition,
    WizardRunRequest,
    WizardRunResult,
    WizardStatus,
    WizardValidationError,
)


def _slice_record_for_slot(
    rec: SequenceRecord,
    *,
    start: int | None = None,
    end: int | None = None,
    feature_name: str | None = None,
    revcomp: bool = False,
    suffix_label: str = "",
) -> SequenceRecord:
    """Extract an optional sub-interval or named feature and optionally reverse-complement."""
    seq = rec.sequence_str()
    seq_len = len(seq)
    if feature_name:
        matched = next(
            (
                f
                for f in rec.current.features
                if f.id.lower() == feature_name.lower() or f.label.lower() == feature_name.lower()
            ),
            None,
        )
        if matched is None:
            raise WizardValidationError(
                f"Feature '{feature_name}' not found on construct '{rec.id}'."
            )
        start = matched.start
        end = matched.end
        if matched.strand == -1 and not revcomp:
            revcomp = True

    if start is not None or end is not None:
        s = 0 if start is None else int(start)
        e = seq_len if end is None else int(end)
        if s < 0 or e < 0 or s > seq_len or e > seq_len or s == e:
            raise WizardValidationError(
                f"Invalid slice [{s}, {e}) for construct '{rec.id}' ({seq_len} bp)."
            )
        if s < e:
            sub_seq = seq[s:e]
        elif rec.topology == "circular":
            sub_seq = seq[s:] + seq[:e]
        else:
            raise WizardValidationError(
                f"Linear construct '{rec.id}' cannot wrap origin [{s}, {e})."
            )
        sub_id = f"{rec.id}_{suffix_label or f'{s}_{e}'}"
        out_rec = SequenceRecord.from_sequence(
            reverse_complement(sub_seq) if revcomp else sub_seq,
            id=sub_id,
            name=f"{rec.name or rec.id} [{s}:{e}]" + (" (rc)" if revcomp else ""),
            topology="linear",
        )
        return out_rec

    if revcomp:
        return SequenceRecord.from_sequence(
            reverse_complement(seq),
            id=f"{rec.id}_rc",
            name=f"{rec.name or rec.id} (rc)",
            topology=rec.topology,
        )
    return rec


def _parse_slot_token(
    raw_item: Any,
    *,
    open_records: Mapping[str, dict[str, Any]],
    active_construct_id: str | None,
    field_label: str,
    fallback_id: str,
) -> SequenceRecord:
    """Resolve one fragment entry supporting `id[start:end]`, `id@feature`, `~id`, dicts, records, and DNA."""
    if isinstance(raw_item, Mapping):
        if "current" in raw_item:
            return SequenceRecord.model_validate(dict(raw_item))
        base_val = (
            raw_item.get("record")
            or raw_item.get("construct_id")
            or raw_item.get("id")
            or raw_item.get("input_path")
            or raw_item.get("sequence")
        )
        rec = _resolve_construct(
            base_val,
            open_records=open_records,
            active_construct_id=active_construct_id,
            field_label=field_label,
            fallback_id=fallback_id,
        )
        start_v = raw_item.get("start")
        end_v = raw_item.get("end")
        feat_v = raw_item.get("feature")
        rc_v = bool(raw_item.get("reverse_complement", False)) or raw_item.get("strand") == -1
        return _slice_record_for_slot(
            rec,
            start=int(start_v) if start_v is not None else None,
            end=int(end_v) if end_v is not None else None,
            feature_name=str(feat_v).strip() if feat_v else None,
            revcomp=rc_v,
        )

    if isinstance(raw_item, str):
        tok = raw_item.strip()
        if tok and not tok.startswith((">", "LOCUS ")):
            rc_flag = tok.startswith("~")
            if rc_flag:
                tok = tok[1:].strip()
            m_iv = re.match(r"^([^\[\]@]+)\[(\d+)\s*[:.]+\s*(\d+)\]$", tok)
            if m_iv:
                base_rec = _resolve_construct(
                    m_iv.group(1).strip(),
                    open_records=open_records,
                    active_construct_id=active_construct_id,
                    field_label=field_label,
                    fallback_id=fallback_id,
                )
                return _slice_record_for_slot(
                    base_rec,
                    start=int(m_iv.group(2)),
                    end=int(m_iv.group(3)),
                    revcomp=rc_flag,
                )
            m_ft = re.match(r"^([^@]+)@(.+)$", tok)
            if m_ft:
                base_rec = _resolve_construct(
                    m_ft.group(1).strip(),
                    open_records=open_records,
                    active_construct_id=active_construct_id,
                    field_label=field_label,
                    fallback_id=fallback_id,
                )
                return _slice_record_for_slot(
                    base_rec,
                    feature_name=m_ft.group(2).strip(),
                    revcomp=rc_flag,
                )
            if rc_flag:
                base_rec = _resolve_construct(
                    tok,
                    open_records=open_records,
                    active_construct_id=active_construct_id,
                    field_label=field_label,
                    fallback_id=fallback_id,
                )
                return _slice_record_for_slot(base_rec, revcomp=True)

    return _resolve_construct(
        raw_item,
        open_records=open_records,
        active_construct_id=active_construct_id,
        field_label=field_label,
        fallback_id=fallback_id,
    )


def _apply_part_intervals(fragments: list[SequenceRecord], raw_intervals: Any) -> list[SequenceRecord]:
    """Apply optional `1:start..end(:rc)` / `2:feature(:rc)` overrides onto resolved slots."""
    text = str(raw_intervals or "").strip()
    if not text:
        return fragments
    updated = list(fragments)
    for token in re.split(r"[,;]+", text):
        part = token.strip()
        if not part or ":" not in part:
            continue
        idx_s, spec_s = part.split(":", 1)
        if not idx_s.strip().isdigit():
            continue
        slot_idx = int(idx_s.strip()) - 1
        if slot_idx < 0 or slot_idx >= len(updated):
            raise WizardValidationError(
                f"part_intervals slot {slot_idx + 1} out of range (1..{len(updated)})"
            )
        spec_clean = spec_s.strip()
        rc_flag = False
        if spec_clean.lower().endswith(":rc"):
            rc_flag = True
            spec_clean = spec_clean[:-3].strip()
        m_span = re.match(r"^(\d+)\s*(?:\.\.|-|:)\s*(\d+)$", spec_clean)
        if m_span:
            updated[slot_idx] = _slice_record_for_slot(
                updated[slot_idx],
                start=int(m_span.group(1)),
                end=int(m_span.group(2)),
                revcomp=rc_flag,
            )
        elif spec_clean.lower() == "rc":
            updated[slot_idx] = _slice_record_for_slot(updated[slot_idx], revcomp=True)
        elif spec_clean:
            updated[slot_idx] = _slice_record_for_slot(
                updated[slot_idx],
                feature_name=spec_clean,
                revcomp=rc_flag,
            )
    return updated


def _resolve_ordered_wizard_fragments(
    inputs: Mapping[str, Any],
    *,
    open_records: Mapping[str, dict[str, Any]],
    active_construct_id: str | None,
    wizard_label: str,
) -> list[SequenceRecord]:
    """Resolve 2-8 ordered parts from `fragments`, `insert_records`, or `part_1..part_8`."""
    raw_frags = inputs.get("fragments")
    fragments: list[SequenceRecord] = []

    if raw_frags not in (None, "", []):
        if isinstance(raw_frags, str):
            stripped = raw_frags.strip()
            if stripped.startswith(">"):
                fragments = _resolve_sequence_list(
                    stripped,
                    open_records=open_records,
                    active_construct_id=active_construct_id,
                    field_label="fragments",
                )
            else:
                tokens = [t.strip() for t in re.split(r"[\n,;]+", stripped) if t.strip()]
                fragments = [
                    _parse_slot_token(
                        tok,
                        open_records=open_records,
                        active_construct_id=active_construct_id,
                        field_label=f"fragments[{i}]",
                        fallback_id=f"frag_{i + 1}",
                    )
                    for i, tok in enumerate(tokens)
                ]
        elif isinstance(raw_frags, (list, tuple)):
            fragments = [
                _parse_slot_token(
                    item,
                    open_records=open_records,
                    active_construct_id=active_construct_id,
                    field_label=f"fragments[{i}]",
                    fallback_id=f"frag_{i + 1}",
                )
                for i, item in enumerate(raw_frags)
            ]
        else:
            raise WizardValidationError("'fragments' must be a list or delimited sequence text")
    elif inputs.get("insert_records") not in (None, "", []):
        vec_raw = inputs.get("vector") or inputs.get("vector_record") or inputs.get("part_1")
        if vec_raw not in (None, ""):
            fragments.append(
                _parse_slot_token(
                    vec_raw,
                    open_records=open_records,
                    active_construct_id=active_construct_id,
                    field_label="vector",
                    fallback_id="vector",
                )
            )
        raw_ins = inputs.get("insert_records")
        ins_list = list(raw_ins) if isinstance(raw_ins, (list, tuple)) else [raw_ins]
        for i, item in enumerate(ins_list):
            fragments.append(
                _parse_slot_token(
                    item,
                    open_records=open_records,
                    active_construct_id=active_construct_id,
                    field_label=f"insert_records[{i}]",
                    fallback_id=f"insert_{i + 1}",
                )
            )
    else:
        for slot in range(1, 9):
            val = inputs.get(f"part_{slot}")
            if val not in (None, ""):
                fragments.append(
                    _parse_slot_token(
                        val,
                        open_records=open_records,
                        active_construct_id=active_construct_id,
                        field_label=f"part_{slot}",
                        fallback_id=f"part_{slot}",
                    )
                )

    if len(fragments) < 2:
        raise WizardValidationError(f"{wizard_label} requires at least 2 fragments")
    if len(fragments) > 8:
        raise WizardValidationError(
            f"{wizard_label} supports 2-8 ordered fragments; got {len(fragments)}"
        )
    return _apply_part_intervals(fragments, inputs.get("part_intervals"))


def _detect_fragment_repeats(
    fragments: Sequence[SequenceRecord],
    min_bp: int,
    *,
    trims: Sequence[tuple[int, int]] | None = None,
) -> list[str]:
    """Detect >=min_bp homologous repeats shared across internal fragment regions."""
    if min_bp < 8 or len(fragments) < 2:
        return []
    kmer_map: dict[str, set[str]] = {}
    for idx, rec in enumerate(fragments):
        raw_seq = rec.sequence_str().upper()
        lt, rt = trims[idx] if trims and idx < len(trims) else (0, 0)
        end = len(raw_seq) - max(0, rt)
        seq = raw_seq[max(0, lt) : end] if end > max(0, lt) else ""
        for i in range(0, max(0, len(seq) - min_bp + 1)):
            kmer = seq[i : i + min_bp]
            kmer_map.setdefault(kmer, set()).add(rec.id)
    shared_pairs: set[tuple[str, str]] = set()
    for owners in kmer_map.values():
        if len(owners) >= 2:
            ordered = sorted(owners)
            shared_pairs.add((ordered[0], ordered[1]))
    return [
        f"Homologous repeat (>={min_bp} bp) shared between '{a}' and '{b}' may cause misassembly."
        for a, b in sorted(shared_pairs)
    ]


def _run_gibson_hifi(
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

    fragments = _resolve_ordered_wizard_fragments(
        inputs,
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        wizard_label="Gibson / HiFi assembly",
    )

    min_overlap_bp = int(settings.get("min_overlap_bp", 20))
    if (
        "min_overlap_bp" not in request.settings_overrides
        and "overlap_bp" in request.inputs
        and request.inputs.get("overlap_bp") not in (None, "")
    ):
        min_overlap_bp = int(request.inputs["overlap_bp"])
    max_overlap_bp = int(settings.get("max_overlap_bp", 80))
    overlap_tm_min = float(settings.get("overlap_tm_c", 55.0))
    target_tm = _pick_float(request.inputs, inputs, settings, "target_tm", 60.0)
    polymerase = str(inputs.get("polymerase") if "target_tm" in request.inputs and inputs.get("polymerase") is not None else (inputs.get("polymerase") if "polymerase" in request.inputs else settings.get("polymerase", "Q5")))
    auto_primers = bool(inputs.get("auto_design_primers", True))
    circular_output = bool(
        inputs.get("circular_output")
        if "circular_output" in inputs
        else True
    )
    check_frame = bool(
        inputs.get("check_frame")
        if "check_frame" in inputs
        else settings.get("check_frame", False)
    )
    max_ssdna_hp_dg = float(settings.get("max_ssdna_hairpin_dg", -4.0))
    repeat_check_bp = int(settings.get("repeat_check_bp", 16))
    product_name = str(inputs.get("product_name") or "gibson_assembly")
    vendor = str(inputs.get("vendor") or "IDT")

    gib_spec = tool_registry.get("gibson")
    supported_gib_settings = set(gib_spec.settings_model.model_fields.keys())
    candidate_gib_settings: dict[str, Any] = {
        "min_overlap_bp": min_overlap_bp,
        "max_overlap_bp": max_overlap_bp,
        "circular_output": circular_output,
        "allow_flip": bool(settings.get("allow_flip", True)),
        "design_primers": auto_primers,
        "target_tm": target_tm,
        "polymerase": polymerase,
        "check_frame": check_frame,
        "require_frame_ok": bool(settings.get("require_frame_ok", False)),
    }
    filtered_gib_settings = {
        k: v for k, v in candidate_gib_settings.items() if k in supported_gib_settings
    }

    gib_res = _call_tool(
        "gibson",
        {
            "records": fragments,
            "product_id": re.sub(r"[^A-Za-z0-9_.-]+", "_", product_name),
            "product_name": product_name,
            "actor": actor,
        },
        settings_overrides=filtered_gib_settings,
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="gibson_assemble",
    )
    gib_out = gib_res.output
    warnings.extend(gib_res.warnings)

    # Check internal homologous repeats across fragments at repeat_check_bp (excluding terminal junction overlaps)
    left_trims = [0] * len(fragments)
    right_trims = [0] * len(fragments)
    for junc in gib_out.junctions:
        if junc.bridged_by_primers or junc.overlap_bp <= 0:
            continue
        ov_seq = junc.overlap_seq.upper()
        ov_rc = reverse_complement(ov_seq)
        li = junc.left_fragment_index
        if 0 <= li < len(fragments):
            lseq = fragments[li].sequence_str().upper()
            if lseq.startswith(ov_rc) and not lseq.endswith(ov_seq):
                left_trims[li] = max(left_trims[li], junc.overlap_bp)
            else:
                right_trims[li] = max(right_trims[li], junc.overlap_bp)
        ri = junc.right_fragment_index
        if 0 <= ri < len(fragments):
            rseq = fragments[ri].sequence_str().upper()
            if rseq.endswith(ov_rc) and not rseq.startswith(ov_seq):
                right_trims[ri] = max(right_trims[ri], junc.overlap_bp)
            else:
                left_trims[ri] = max(left_trims[ri], junc.overlap_bp)
    repeat_warns = _detect_fragment_repeats(
        fragments,
        repeat_check_bp,
        trims=list(zip(left_trims, right_trims, strict=True)),
    )
    warnings.extend(repeat_warns)

    junction_rows: list[dict[str, Any]] = []
    for idx, junc in enumerate(gib_out.junctions):
        ov_seq = junc.overlap_seq
        ov_tm = calc_tm(ov_seq, tm_method="santalucia1998", salt_correction="owczarzy2008")
        hp_50 = calc_hairpin(ov_seq, temp_c=50.0)
        if ov_tm < overlap_tm_min:
            warnings.append(
                f"Junction {idx + 1} ({junc.left_fragment_id} -> {junc.right_fragment_id}) "
                f"overlap Tm {ov_tm:.1f} C is below threshold {overlap_tm_min:.1f} C"
            )
        if hp_50.structure_found and hp_50.dg_kcal < max_ssdna_hp_dg:
            warnings.append(
                f"Junction {idx + 1} ({junc.left_fragment_id} -> {junc.right_fragment_id}) "
                f"chewed-back ssDNA overhang forms 50 C hairpin (dG={hp_50.dg_kcal:.2f} kcal/mol < {max_ssdna_hp_dg:.1f})"
            )
        junction_rows.append(
            {
                "junction": f"{junc.left_fragment_id} -> {junc.right_fragment_id}",
                "overlap_bp": int(junc.overlap_bp),
                "overlap_tm_c": round(float(ov_tm), 2),
                "overlap_gc_pct": round(calc_gc_percent(ov_seq), 2),
                "hairpin_50c_dg": round(float(hp_50.dg_kcal), 2),
                "hairpin_50c_tm": round(float(hp_50.tm), 2),
                "overlap_seq": ov_seq,
                "bridged_by_primers": bool(junc.bridged_by_primers),
                "tm_ok": ov_tm >= overlap_tm_min,
            }
        )

    primer_rows: list[dict[str, Any]] = []
    oligo_items: list[tuple[str, str, str]] = []
    for pp in gib_out.primers:
        primer_rows.append(
            {
                "fragment_id": pp.fragment_id,
                "forward_name": pp.forward_name,
                "forward_seq": pp.forward_seq,
                "forward_tm_c": round(float(pp.forward_binding_tm_c), 2),
                "reverse_name": pp.reverse_name,
                "reverse_seq": pp.reverse_seq,
                "reverse_tm_c": round(float(pp.reverse_binding_tm_c), 2),
                "heterodimer_tm_c": round(float(pp.heterodimer_tm_c), 2),
                "amplicon_bp": int(pp.amplicon_length_bp),
            }
        )
        oligo_items.append((pp.forward_name, pp.forward_seq, f"Gibson Fwd ({pp.fragment_id})"))
        oligo_items.append((pp.reverse_name, pp.reverse_seq, f"Gibson Rev ({pp.fragment_id})"))

    n_frags = len(fragments)
    rec_overlap = 20 if n_frags <= 3 else 25
    inc_min = 15 if n_frags <= 3 else 60
    rec_ratio = "1:2 (vector:insert)" if n_frags <= 3 else "1:1 equimolar"
    kinetics_rows = [
        {
            "fragment_count": n_frags,
            "recommended_overlap_bp": rec_overlap,
            "incubation_temp_c": 50.0,
            "incubation_min": inc_min,
            "recommended_molar_ratio": rec_ratio,
        }
    ]

    tables = [
        _make_table(
            "junction_qc",
            "Gibson Junction Overlap & 50 C Hairpin QC",
            list(junction_rows[0].keys()) if junction_rows else [],
            junction_rows,
        ),
        _make_table(
            "reaction_kinetics",
            "NEBuilder HiFi Fragment-Count Kinetics",
            list(kinetics_rows[0].keys()),
            kinetics_rows,
        ),
    ]
    if primer_rows:
        tables.append(
            _make_table(
                "gibson_primers",
                "Overhang Amplification Primers",
                list(primer_rows[0].keys()),
                primer_rows,
            )
        )

    artifacts: list[dict[str, Any]] = []
    if oligo_items:
        artifacts.append(
            _build_primer_oligo_tsv_artifact(
                oligo_items,
                vendor=vendor,
                product_name=product_name,
                out_dir=request.out_dir,
                preview=preview,
            )
        )

    status: WizardStatus = "warning" if warnings else "ok"
    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status=status,
        summary=(
            f"Assembled '{product_name}' ({gib_out.length_bp} bp, {gib_out.topology}) from "
            f"{len(fragments)} fragments with min overlap {gib_out.min_junction_overlap_bp} bp."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=[gib_out.record.model_dump(mode="json")],
        tables=tables,
        artifacts=artifacts,
        metrics={
            "length_bp": int(gib_out.length_bp),
            "fragment_count": len(fragments),
            "min_junction_overlap_bp": int(gib_out.min_junction_overlap_bp),
            "bridged_without_native_overlap": bool(gib_out.bridged_without_native_overlap),
            "primer_pairs_designed": len(primer_rows),
            "frame_check_passed": gib_out.frame_check_passed,
            "incubation_min": inc_min,
            "recommended_molar_ratio": rec_ratio,
            "preview": preview,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )


def _scan_internal_type_iis(
    parts: list[SequenceRecord],
    enzyme: str,
    repo_root: Path,
) -> list[dict[str, Any]]:
    conflicts: list[dict[str, Any]] = []
    enz_defs = resolve_enzymes([enzyme], workspace_root=repo_root)
    meth = {"dam": True, "dcm": True, "cpg": False}
    for part in parts:
        cuts, _ = scan_restriction_cuts(part.sequence_str(), part.topology, enz_defs, meth)
        if len(cuts) > 2:
            conflicts.append(
                {
                    "part_id": part.id,
                    "enzyme": enzyme,
                    "cut_count": len(cuts),
                    "detail": f"Contains {len(cuts)} {enzyme} sites (>2 flanking boundary cuts)",
                }
            )
    return conflicts


def _run_golden_gate_moclo(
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

    parts = _resolve_sequence_list(
        inputs.get("parts"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="parts",
    )
    if len(parts) < 2:
        raise WizardValidationError("Golden Gate assembly requires at least 2 DNA parts")

    requested_enzyme = str(inputs.get("enzyme") or settings.get("enzyme", "BsaI"))
    resolved_enzyme = "BbsI" if requested_enzyme == "BpiI" else requested_enzyme
    if resolved_enzyme != requested_enzyme:
        warnings.append(f"Mapped enzyme alias '{requested_enzyme}' to isoschizomer '{resolved_enzyme}'.")

    standard = str(inputs.get("standard") or "none")
    min_fidelity = float(settings.get("min_fidelity", 0.85))
    require_domesticated = bool(
        inputs.get("require_domesticated")
        if "require_domesticated" in inputs
        else settings.get("require_domesticated", False)
    )
    product_name = str(inputs.get("product_name") or "moclo_construct")

    try:
        gg_res = _call_tool(
            "golden_gate",
            {
                "records": parts,
                "product_id": re.sub(r"[^A-Za-z0-9_.-]+", "_", product_name),
                "product_name": product_name,
                "actor": actor,
            },
            settings_overrides={
                "enzyme": resolved_enzyme,
                "circular_only": bool(settings.get("circular_only", True)),
                "allow_flip": bool(inputs.get("allow_flip", True)),
                "fidelity_dataset": str(settings.get("fidelity_dataset", "auto")),
                "min_fidelity": min_fidelity,
                "suggest_domestication": bool(settings.get("suggest_domestication", True)),
                "require_domesticated": require_domesticated,
                "genetic_code": int(settings.get("genetic_code", 1)),
                "standard": standard,
            },
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id="golden_gate_assemble",
        )
    except WizardValidationError as exc:
        scan_hits = _scan_internal_type_iis(parts, resolved_enzyme, repo_root)
        if scan_hits:
            hint = "; ".join(f"{h['part_id']}: {h['detail']}" for h in scan_hits)
            raise WizardValidationError(f"{exc} ({hint})") from exc
        raise

    gg_out = gg_res.output
    warnings.extend(gg_res.warnings)

    palindromic_overhangs: list[str] = []
    seen_ov: dict[str, int] = {}
    junction_rows: list[dict[str, Any]] = []
    for j in gg_out.junctions:
        ov = j.overhang_seq.upper()
        is_pal = len(ov) > 0 and ov == reverse_complement(ov)
        if is_pal:
            palindromic_overhangs.append(ov)
        seen_ov[ov] = seen_ov.get(ov, 0) + 1
        junction_rows.append(
            {
                "junction": f"{j.left_construct_id} -> {j.right_construct_id}",
                "overhang_seq": ov,
                "palindromic": is_pal,
                "fidelity": round(float(j.junction_fidelity), 4),
                "position_bp": int(j.assembled_pos),
            }
        )

    if palindromic_overhangs:
        warnings.append(
            f"Palindromic overhang(s) detected ({sorted(set(palindromic_overhangs))}); self-ligation risk."
        )
    dup_ov = [ov for ov, cnt in seen_ov.items() if cnt > 1]
    if dup_ov:
        warnings.append(f"Duplicate overhang(s) detected: {dup_ov}")
    if float(gg_out.fidelity_score) < min_fidelity:
        warnings.append(
            f"Overall fidelity {gg_out.fidelity_score:.3f} is below min_fidelity {min_fidelity:.3f}"
        )

    dom_rows: list[dict[str, Any]] = []
    for idx, site in enumerate(gg_out.internal_sites):
        sug = gg_out.domestication_suggestions[idx] if idx < len(gg_out.domestication_suggestions) else None
        dom_rows.append(
            {
                "enzyme": site.enzyme,
                "position_bp": int(site.site_start),
                "strand": site.strand,
                "site_seq": site.site_seq,
                "in_cds": bool(site.in_cds),
                "suggested_base_edit": (
                    f"{sug.original_base}->{sug.mutated_base} at {sug.genomic_position}"
                    if sug
                    else "silent site disruption"
                ),
                "silent": bool(sug.silent) if sug else False,
            }
        )
    if dom_rows:
        warnings.append(
            f"Detected {len(dom_rows)} internal {resolved_enzyme} site(s) requiring domestication."
        )

    tables = [
        _make_table(
            "overhang_fidelity",
            "Golden Gate Overhang & Fidelity Table",
            list(junction_rows[0].keys()) if junction_rows else [],
            junction_rows,
        )
    ]
    if dom_rows:
        tables.append(
            _make_table(
                "domestication_suggestions",
                "Internal Cut-Site Domestication Suggestions",
                list(dom_rows[0].keys()),
                dom_rows,
            )
        )

    status: WizardStatus = "warning" if warnings else "ok"
    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status=status,
        summary=(
            f"Golden Gate ({requested_enzyme}) assembled '{product_name}' ({gg_out.length_bp} bp) "
            f"with fidelity {gg_out.fidelity_score:.3f} across {len(gg_out.overhangs)} overhangs."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=[gg_out.record.model_dump(mode="json")],
        tables=tables,
        metrics={
            "enzyme_requested": requested_enzyme,
            "enzyme_resolved": resolved_enzyme,
            "length_bp": int(gg_out.length_bp),
            "fidelity_score": round(float(gg_out.fidelity_score), 4),
            "overhangs": list(gg_out.overhangs),
            "palindromic_overhangs": sorted(set(palindromic_overhangs)),
            "internal_site_count": len(gg_out.internal_sites),
            "standard_valid": gg_out.standard_valid,
            "preview": preview,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )


def _run_soe_pcr(
    defn: WizardDefinition,
    request: WizardRunRequest,
    inputs: dict[str, Any],
    settings: dict[str, Any],
    tool_registry: ToolRegistry,
    repo_root: Path,
    preview: bool,
) -> WizardRunResult:
    """Design and simulate 2-stage SOE-PCR assembly across 2-8 ordered parts and optional linkers."""
    step_logs: list[dict[str, Any]] = []
    warnings: list[str] = []
    actor = _normalize_actor(request.actor)

    if not tool_registry.has("soe_pcr"):
        raise WizardValidationError(
            "Tool 'soe_pcr' is not yet registered in ToolRegistry; cannot execute SOE-PCR wizard."
        )

    fragments = _resolve_ordered_wizard_fragments(
        inputs,
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        wizard_label="SOE-PCR assembly",
    )

    raw_linkers = str(inputs.get("linkers") or "").strip()
    linker_tokens = [tok.strip() for tok in re.split(r"[,;]+", raw_linkers) if tok.strip()] if raw_linkers else []
    linker_map = _load_linker_tag_map(repo_root)

    soe_spec = tool_registry.get("soe_pcr")
    soe_in_fields = set(soe_spec.input_model.model_fields.keys())
    soe_set_fields = set(soe_spec.settings_model.model_fields.keys())

    frag_entries: list[dict[str, Any]] = []
    for idx, rec in enumerate(fragments):
        entry: dict[str, Any] = {
            "id": rec.id,
            "name": rec.name or rec.id,
            "record": rec,
        }
        if idx < len(linker_tokens):
            ltok = linker_tokens[idx]
            if ltok.lower() in {"none", "-", "0", ""}:
                pass
            elif ltok.lower() in linker_map and re.fullmatch(r"[ACGT]+", ltok.upper()) is None:
                entry["linker_id"] = ltok
            elif re.fullmatch(r"[ACGTRYKMSWBDHVN]+", ltok.upper()):
                entry["spacer_seq"] = ltok.upper()
            else:
                entry["linker_id"] = ltok
        frag_entries.append(entry)

    product_name = str(inputs.get("product_name") or "soe_fusion")
    safe_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", product_name) or "soe_fusion"
    vendor = str(inputs.get("vendor") or "IDT")

    polymerase = str(
        inputs.get("polymerase")
        if "polymerase" in request.inputs and inputs.get("polymerase") not in (None, "")
        else settings.get("polymerase", "Q5")
    )
    target_tm = _pick_float(request.inputs, inputs, settings, "target_tm", 60.0)
    target_overlap_tm = _pick_float(request.inputs, inputs, settings, "target_overlap_tm", 60.0)
    min_overlap_bp = _pick_int(request.inputs, inputs, settings, "min_overlap_bp", 18)
    max_overlap_bp = _pick_int(request.inputs, inputs, settings, "max_overlap_bp", 36)
    check_frame = bool(inputs.get("check_frame") if "check_frame" in inputs else settings.get("check_frame", True))
    dmso_pct = _pick_float(request.inputs, inputs, settings, "dmso_pct", 0.0)
    cycles = _pick_int(request.inputs, inputs, settings, "cycles", 30)
    gel_percent = float(settings.get("gel_percent", 1.2))
    ladder_name = str(settings.get("ladder", "1kb_plus"))

    raw_payload: dict[str, Any] = {
        "fragments": frag_entries,
        "outer_fwd_tail": str(inputs.get("outer_fwd_tail") or ""),
        "outer_rev_tail": str(inputs.get("outer_rev_tail") or ""),
        "product_id": safe_id,
        "product_name": product_name,
        "order_vendor": vendor,
        "actor": actor,
    }
    soe_payload = {k: v for k, v in raw_payload.items() if k in soe_in_fields}
    if "fragments" not in soe_payload and "records" in soe_in_fields:
        soe_payload["records"] = fragments

    candidate_settings: dict[str, Any] = {
        "polymerase": polymerase,
        "target_tm": target_tm,
        "target_overlap_tm": target_overlap_tm,
        "min_overlap_bp": min_overlap_bp,
        "max_overlap_bp": max_overlap_bp,
        "max_hairpin_tm": float(settings.get("max_hairpin_tm", 47.0)),
        "min_dimer_dg": float(settings.get("min_dimer_dg", -6.0)),
        "check_frame": check_frame,
        "dmso_pct": dmso_pct,
        "cycles": cycles,
        "cycles_stage1": cycles,
        "gel_percent": gel_percent,
        "ladder": ladder_name,
    }
    soe_settings = {k: v for k, v in candidate_settings.items() if k in soe_set_fields}

    soe_res = _call_tool(
        "soe_pcr",
        soe_payload,
        settings_overrides=soe_settings or None,
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="run_soe_pcr",
    )
    soe_out = soe_res.output
    warnings.extend(soe_res.warnings)
    out_dict = soe_out.model_dump(mode="json") if isinstance(soe_out, BaseModel) else {}

    out_record = getattr(soe_out, "record", None)
    if not isinstance(out_record, SequenceRecord):
        raise WizardValidationError("`soe_pcr` did not return a valid SequenceRecord.")

    # Normalize primer rows & oligo export from `soe_pcr` output
    primer_rows: list[dict[str, Any]] = []
    oligo_items: list[tuple[str, str, str]] = []
    raw_primers = out_dict.get("primers") or out_dict.get("fragment_primers") or []
    if isinstance(raw_primers, list):
        for idx, item in enumerate(raw_primers):
            if not isinstance(item, Mapping):
                continue
            if "forward_seq" in item or "fwd_seq" in item:
                fn = str(item.get("forward_name") or item.get("fwd_name") or f"SOE_F{idx + 1}")
                fs = str(item.get("forward_seq") or item.get("fwd_seq") or "")
                rn = str(item.get("reverse_name") or item.get("rev_name") or f"SOE_R{idx + 1}")
                rs = str(item.get("reverse_seq") or item.get("rev_seq") or "")
                frag_id = str(item.get("fragment_id") or f"frag_{idx + 1}")
                primer_rows.append(dict(item))
                if fs:
                    oligo_items.append((fn, fs, f"SOE-PCR Fwd ({frag_id})"))
                if rs:
                    oligo_items.append((rn, rs, f"SOE-PCR Rev ({frag_id})"))
            elif "sequence" in item:
                pname = str(item.get("name") or item.get("id") or f"SOE_P{idx + 1}")
                pseq = str(item.get("sequence") or "")
                primer_rows.append(dict(item))
                if pseq:
                    oligo_items.append((pname, pseq, str(item.get("role") or "SOE-PCR primer")))

    junction_rows: list[dict[str, Any]] = []
    raw_juncs = out_dict.get("junctions") or []
    if isinstance(raw_juncs, list):
        junction_rows = [dict(j) for j in raw_juncs if isinstance(j, Mapping)]

    thermo_rows: list[dict[str, Any]] = []
    raw_thermo = out_dict.get("thermocycler_program")
    if isinstance(raw_thermo, Mapping):
        thermo_rows = [{"parameter": str(k), "value": str(v)} for k, v in raw_thermo.items()]
    elif isinstance(raw_thermo, list):
        thermo_rows = [dict(r) for r in raw_thermo if isinstance(r, Mapping)]

    gel_lanes = out_dict.get("gel_lanes")
    if not isinstance(gel_lanes, list) or not gel_lanes:
        sample_lanes = [
            (f"Stage 1: {rec.id}", [(rec.current.length, f"{rec.id} ({rec.current.length} bp)")])
            for rec in fragments
        ]
        sample_lanes.append(
            (f"Stage 2: {product_name}", [(out_record.current.length, f"{product_name} ({out_record.current.length} bp)")])
        )
        gel_lanes = _build_gel_lanes(ladder_name, gel_percent, sample_lanes)

    tables = [
        _make_table(
            "soe_primers",
            "SOE-PCR Stage 1 & Stage 2 Primers",
            list(primer_rows[0].keys()) if primer_rows else ["name", "sequence"],
            primer_rows,
        ),
        _make_table(
            "junction_preview",
            "SOE-PCR Junction Overlaps & Frame Preview",
            list(junction_rows[0].keys()) if junction_rows else ["junction", "overlap_bp"],
            junction_rows,
        ),
        _make_table(
            "thermocycler_protocol",
            "2-Stage SOE-PCR Thermocycler Program",
            list(thermo_rows[0].keys()) if thermo_rows else ["parameter", "value"],
            thermo_rows,
        ),
    ]

    artifacts: list[dict[str, Any]] = []
    if oligo_items:
        artifacts.append(
            _build_primer_oligo_tsv_artifact(
                oligo_items,
                vendor=vendor,
                product_name=product_name,
                out_dir=request.out_dir,
                preview=preview,
            )
        )

    status: WizardStatus = "warning" if warnings else "ok"
    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status=status,
        summary=(
            f"SOE-PCR assembled '{product_name}' ({out_record.current.length} bp, linear) "
            f"from {len(fragments)} fragments."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=[out_record.model_dump(mode="json")],
        tables=tables,
        gel_lanes=gel_lanes,
        artifacts=artifacts,
        metrics={
            "fragment_count": len(fragments),
            "assembled_bp": out_record.current.length,
            "primer_count": len(oligo_items) or len(primer_rows),
            "frame_check_passed": out_dict.get("frame_check_passed"),
            "preview": preview,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )


_SYNTHETIC_DROPOUT_CORES: dict[str, str] = {
    "sfGFP": (
        "TTGACAATTAATCATCCGGCTCGTATAATGTGTGGAATTGTGAGCGGATAACAATTTCACACAGGAGGAAAAACAT"
        "ATGAGCAAAGGTGAAGAACTGTTTACCGGCGTGGTTCCGATTCTGGTGGAACTGGATGGCGATGTGAACGGCCAC"
        "AAATTCAGCGTGCGTGGCGAAGGTGAAGGCGATGCGACCAACGGCAAACTGACCCTGAAATTCATCTGCACCACC"
        "GGCAAACTGCCGGTGCCGTGGCCGACCCTGGTGACCACCCTGACCTATGGCGTTCAGTGCTTTGCGCGTTATCCG"
        "GATCACATGAAACGCCATGACTTCTTTAAAAGCGCGATGCCGGAAGGTTATGTTCAGGAACGTACCATCAGCTTC"
        "AAAGATGACGGCACCTATAAAACCCGTGCGGAAGTGAAATTCGAAGGCGATACCCTGGTGAACCGCATCGAACTG"
        "AAAGGTATCGATTTTAAAGAAGATGGCAACATCCTGGGCCATAAACTGGAATACAACTTTAACAGCCACAACGTT"
        "TAA"
    ),
    "lacZ": (
        "TTGACAATTAATCATCCGGCTCGTATAATGTGTGGAATTGTGAGCGGATAACAATTTCACACAGGAGGAAAAACAT"
        "ATGACCATGATTACGGATTCACTGGCCGTCGTTTTACAACGTCGTGACTGGGAAAACCCTGGCGTTACCCAACTT"
        "AATCGCCTTGCAGCACATCCCCCTTTCGCCAGCTGGCGTAATAGCGAAGAGGCCCGCACCGATCGCCCTTCCCAA"
        "CAGTTGCGCAGCCTGAATGGCGAATGGCGCCTGATGCGGTATTTTCTCCTTACGCATCTGTGCGGTATTTCACAC"
        "CGCATATGGTGCACTCTCAGTACAATCTGCTCTGATGCCGCATAGTTAAGCCAGCCCCGACACCCGCCAACACCC"
        "GCTGACGCGCCCTGACGGGCTTGTCTGCTCCCGGCATCCGCTTACAGACAAGCTGTGACCGTCTCCGGGAGCTAA"
    ),
}


def _strip_type_iis_motifs(seq: str) -> str:
    """Guarantee synthetic dropout DNA contains zero accidental BsaI/BsmBI/SapI sites."""
    forbidden = ("GGTCTC", "GAGACC", "CGTCTC", "GAGACG", "GCTCTTC", "GAAGAGC")
    clean = seq.upper()
    for motif in forbidden:
        while motif in clean:
            idx = clean.index(motif)
            # Synonymous/benign third-base wobble inside synthetic dropout reporter
            pos = idx + 2
            repl = "A" if clean[pos] != "A" else "T"
            clean = clean[:pos] + repl + clean[pos + 1 :]
    return clean


def _run_multistage_entry_vector(
    defn: WizardDefinition,
    request: WizardRunRequest,
    inputs: dict[str, Any],
    settings: dict[str, Any],
    tool_registry: ToolRegistry,
    repo_root: Path,
    preview: bool,
) -> WizardRunResult:
    """Evaluate Direct vs Entry Vector cost, build Stage 1 Entry Vector, and recombine Stage 2 construct."""
    step_logs: list[dict[str, Any]] = []
    warnings: list[str] = []
    actor = _normalize_actor(request.actor)

    raw_vec = inputs.get("vector") or inputs.get("construct") or request.active_construct_id
    vector_rec = _resolve_construct(
        raw_vec,
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="vector",
        fallback_id="pDest_Backbone",
    )

    raw_insert = inputs.get("insert")
    raw_inserts_list = inputs.get("inserts")
    ins_start = inputs.get("insert_start")
    ins_end = inputs.get("insert_end")

    if raw_insert not in (None, ""):
        insert_rec = _resolve_construct(
            raw_insert,
            open_records=request.open_records,
            active_construct_id=request.active_construct_id,
            field_label="insert",
            fallback_id="insert_part",
        )
    elif raw_inserts_list not in (None, "", []):
        resolved_ins = _resolve_sequence_list(
            raw_inserts_list,
            open_records=request.open_records,
            active_construct_id=request.active_construct_id,
            field_label="inserts",
        )
        insert_rec = resolved_ins[0]
    elif ins_start is not None and ins_end is not None and int(ins_end) > int(ins_start):
        s_i, e_i = int(ins_start), int(ins_end)
        insert_rec = _slice_record_for_slot(vector_rec, start=s_i, end=e_i, suffix_label="insert")
        vector_rec = _call_tool(
            "seq_edit",
            {"record": vector_rec, "operation": "delete", "start": s_i, "end": e_i, "actor": actor},
            settings_overrides=None,
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id="excise_context_insert",
        ).output.record
    else:
        raise WizardValidationError("Provide an 'insert' construct/sequence for Multi-Stage Entry Vector design.")

    raw_req_enzyme = str(request.inputs.get("entry_enzyme") or "").strip()
    raw_req_method = str(request.inputs.get("cloning_method") or "").strip()
    raw_method = str(inputs.get("cloning_method") or settings.get("cloning_method", "BsaI_MoClo")).strip()
    if raw_req_enzyme and not raw_req_method and "cloning_method" not in request.settings_overrides:
        effective_method = raw_req_enzyme
    elif raw_req_method:
        effective_method = raw_req_method
    else:
        effective_method = str(inputs.get("entry_enzyme") or raw_method or "BsaI_MoClo").strip()

    method_key = effective_method.lower()
    stage1_assembly_method = "seq_edit_cassette"
    direct_method_arg: Literal["auto", "gibson", "soe_pcr", "restriction"] = "auto"
    if method_key == "sapi":
        entry_enzyme: Literal["BsaI", "SapI", "BsmBI"] = "SapI"
        site_fwd, site_rev, default_lov, default_rov = "GCTCTTC", "GAAGAGC", "ATG", "GCT"
    elif method_key == "bsmbi":
        entry_enzyme = "BsmBI"
        site_fwd, site_rev, default_lov, default_rov = "CGTCTC", "GAGACG", "AATG", "GCTT"
    elif method_key == "gibson_to_entry":
        stage1_assembly_method = "gibson_to_entry"
        direct_method_arg = "gibson"
        if raw_req_enzyme.lower() == "sapi":
            entry_enzyme = "SapI"
            site_fwd, site_rev, default_lov, default_rov = "GCTCTTC", "GAAGAGC", "ATG", "GCT"
        elif raw_req_enzyme.lower() == "bsmbi":
            entry_enzyme = "BsmBI"
            site_fwd, site_rev, default_lov, default_rov = "CGTCTC", "GAGACG", "AATG", "GCTT"
        else:
            entry_enzyme = "BsaI"
            site_fwd, site_rev, default_lov, default_rov = "GGTCTC", "GAGACC", "AATG", "GCTT"
    else:
        entry_enzyme = "BsaI"
        site_fwd, site_rev, default_lov, default_rov = "GGTCTC", "GAGACC", "AATG", "GCTT"

    dropout_marker = str(inputs.get("dropout_marker") or "sfGFP")
    if dropout_marker not in {"sfGFP", "lacZ"}:
        dropout_marker = "sfGFP"
    linker_id = str(
        request.inputs.get("linker_id")
        or request.inputs.get("c_terminal_linker")
        or inputs.get("linker_id")
        or inputs.get("c_terminal_linker")
        or "(GGGGS)3"
    )
    tag_id = str(
        request.inputs.get("tag_id")
        or request.inputs.get("c_terminal_tag")
        or inputs.get("tag_id")
        or inputs.get("c_terminal_tag")
        or "His6"
    )
    planned_variants = int(inputs.get("planned_variants") or 5)
    chimeric_tail_nt = int(inputs.get("chimeric_tail_nt") or 65)
    left_ov = re.sub(r"\s+", "", str(inputs.get("left_overhang") or default_lov)).upper()
    right_ov = re.sub(r"\s+", "", str(inputs.get("right_overhang") or default_rov)).upper()
    expected_ov_len = 3 if entry_enzyme == "SapI" else 4
    if len(left_ov) != expected_ov_len or not _STRICT_ACGT_RE.match(left_ov):
        left_ov = default_lov
        warnings.append(f"Normalized left_overhang to '{left_ov}' ({expected_ov_len} bp for {entry_enzyme}).")
    if len(right_ov) != expected_ov_len or not _STRICT_ACGT_RE.match(right_ov):
        right_ov = default_rov
        warnings.append(f"Normalized right_overhang to '{right_ov}' ({expected_ov_len} bp for {entry_enzyme}).")

    entry_vector_name = str(inputs.get("entry_vector_name") or "pEntry_TypeIIS")
    product_name = str(inputs.get("product_name") or "pStage2_Recombined")
    vendor = str(inputs.get("vendor") or "IDT")
    polymerase = str(settings.get("polymerase", "Q5"))
    min_fidelity = float(settings.get("min_fidelity", 0.7))
    genetic_code = int(settings.get("genetic_code", 1))
    check_frame = bool(inputs.get("check_frame", True))

    # 1. Run cloning_strategy tool for Route A vs Route B vs Route C economics
    linker_ids_arg = [] if linker_id.lower() in {"", "none"} else [linker_id]
    tag_ids_arg = [] if tag_id.lower() in {"", "none"} else [tag_id]
    strat_res = _call_tool(
        "cloning_strategy",
        {
            "vector": vector_rec,
            "insert_records": [insert_rec],
            "linker_ids": linker_ids_arg,
            "tag_ids": tag_ids_arg,
            "n_variants": planned_variants,
            "tail_len_nt": chimeric_tail_nt,
            "direct_method": direct_method_arg,
            "entry_enzyme": entry_enzyme,
            "dropout_marker": dropout_marker,
            "vendor": vendor if vendor in {"IDT", "Eurofins", "Microsynth", "Twist"} else "IDT",
            "actor": actor,
        },
        settings_overrides={"polymerase": polymerase},
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="analyze_cloning_strategy",
    )
    strat_out = strat_res.output
    warnings.extend(strat_res.warnings)

    # Check if vector or insert carries internal sites for entry_enzyme
    enz_defs = resolve_enzymes([entry_enzyme], workspace_root=repo_root)
    vec_internal, _ = scan_restriction_cuts(
        vector_rec.sequence_str(),
        vector_rec.topology,
        enz_defs,
        {"dam": False, "dcm": False, "cpg": False},
    )
    if vec_internal:
        warnings.append(
            f"Destination vector '{vector_rec.id}' contains {len(vec_internal)} internal {entry_enzyme} site(s); "
            "consider domesticating them before Stage 2 Golden Gate."
        )

    # 2. Build Stage 1 Entry Vector carrying shared promoter/tag/linker + Type IIS dropout cassette
    linker_map = _load_linker_tag_map(repo_root)
    tag_dna = ""
    if tag_id.lower() not in {"", "none"}:
        tag_dna = linker_map.get(tag_id.lower(), ("CATCATCATCATCATCAT", 18, "tag"))[0]
    linker_dna = ""
    if linker_id.lower() not in {"", "none"}:
        linker_dna = linker_map.get(linker_id.lower(), ("GGTGGCGGTGGCTCT", 15, "linker"))[0]

    promoter_seq = ""
    if inputs.get("promoter_part") not in (None, ""):
        prom_rec = _resolve_construct(
            inputs.get("promoter_part"),
            open_records=request.open_records,
            active_construct_id=request.active_construct_id,
            field_label="promoter_part",
            fallback_id="promoter",
        )
        promoter_seq = prom_rec.sequence_str().upper()
    terminator_seq = ""
    if inputs.get("terminator_part") not in (None, ""):
        term_rec = _resolve_construct(
            inputs.get("terminator_part"),
            open_records=request.open_records,
            active_construct_id=request.active_construct_id,
            field_label="terminator_part",
            fallback_id="terminator",
        )
        terminator_seq = term_rec.sequence_str().upper()

    fusion_prefix = ""
    if tag_dna or linker_dna:
        body = f"{tag_dna}{linker_dna}"
        if not body.startswith("ATG"):
            body = f"ATG{body}"
        if expected_ov_len == 4:
            # Pad 2 nt so `body + 2nt + left_ov[0]` stays codon-aligned before `left_ov[1:4]`
            body = f"{body}GG"
        fusion_prefix = body

    dropout_seq = _strip_type_iis_motifs(_SYNTHETIC_DROPOUT_CORES[dropout_marker])
    # Exact Golden Gate acceptor cassette:
    # `<left_ov> T <rc_site> <dropout_seq> <site> A <right_ov>`
    # -> `golden_gate` excises `<dropout_seq>`, leaving `<left_ov>` on left and `<right_ov>` on right.
    cassette_left_site = f"{left_ov}T{site_rev}"
    cassette_right_site = f"{site_fwd}A{right_ov}"
    full_entry_cassette = f"{promoter_seq}{fusion_prefix}{cassette_left_site}{dropout_seq}{cassette_right_site}{terminator_seq}"

    vec_len = vector_rec.current.length
    raw_ins_bp = int(inputs.get("insertion_bp") or 0)
    ins_pos = max(0, min(vec_len, raw_ins_bp))
    if raw_ins_bp == 0 and vector_rec.current.features:
        # Place cassette cleanly at the end of the backbone when position 0 intersects a feature
        if any(f.start == 0 or f.start > f.end for f in vector_rec.current.features):
            ins_pos = vec_len

    entry_edit_res = _call_tool(
        "seq_edit",
        {
            "record": vector_rec,
            "operation": "insert",
            "position": ins_pos,
            "sequence": full_entry_cassette,
            "actor": actor,
        },
        settings_overrides={"preserve_features": True},
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="build_stage1_entry_vector",
    )
    entry_rec = entry_edit_res.output.record

    # Annotate Entry Vector functional modules cleanly via seq_edit(operation="annotate")
    cursor = ins_pos
    if promoter_seq:
        entry_rec = _call_tool(
            "seq_edit",
            {
                "record": entry_rec,
                "operation": "annotate",
                "annotate_action": "add",
                "start": cursor,
                "end": cursor + len(promoter_seq),
                "feature_id": "entry_promoter",
                "feature_type": "promoter",
                "feature_label": "Entry Promoter",
                "actor": actor,
            },
            settings_overrides=None,
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id="annotate_entry_promoter",
        ).output.record
        cursor += len(promoter_seq)

    if fusion_prefix:
        entry_rec = _call_tool(
            "seq_edit",
            {
                "record": entry_rec,
                "operation": "annotate",
                "annotate_action": "add",
                "start": cursor,
                "end": cursor + len(fusion_prefix),
                "feature_id": "entry_tag_linker",
                "feature_type": "misc_feature",
                "feature_label": f"{tag_id}+{linker_id}".strip("+"),
                "actor": actor,
            },
            settings_overrides=None,
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id="annotate_entry_tag_linker",
        ).output.record
        cursor += len(fusion_prefix)

    dropout_start = cursor + len(cassette_left_site)
    dropout_end = dropout_start + len(dropout_seq)
    entry_rec = _call_tool(
        "seq_edit",
        {
            "record": entry_rec,
            "operation": "annotate",
            "annotate_action": "add",
            "start": cursor,
            "end": dropout_end + len(cassette_right_site),
            "feature_id": f"entry_dropout_{dropout_marker}",
            "feature_type": "CDS",
            "feature_label": f"{entry_enzyme} {dropout_marker} Dropout",
            "actor": actor,
        },
        settings_overrides=None,
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="annotate_entry_dropout",
    ).output.record

    safe_entry_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", entry_vector_name) or "pEntry_TypeIIS"
    entry_rec = entry_rec.model_copy(update={"id": safe_entry_id, "name": entry_vector_name})

    # 3. Amplify initial insert with short <=35 nt universal Type IIS primers
    ins_seq = insert_rec.sequence_str().upper()
    core_offset = 3 if (ins_seq.startswith("ATG") and left_ov in {"AATG", "ATG"} and len(ins_seq) >= 42) else 0
    core_avail = len(ins_seq) - core_offset
    core_len = min(20, max(12, core_avail // 2))
    fwd_tail = f"GCAT{site_fwd}A{left_ov}"
    rev_tail = f"GCAT{site_fwd}A{reverse_complement(right_ov)}"
    # Keep total primer <= 35 nt when tail is <= 15 nt
    max_core = max(12, 35 - len(fwd_tail))
    core_len = min(core_len, max_core)
    fwd_primer_seq = f"{fwd_tail}{ins_seq[core_offset : core_offset + core_len]}"
    rev_primer_seq = f"{rev_tail}{reverse_complement(ins_seq[-core_len:])}"

    if len(ins_seq) >= 36:
        pcr_res = _call_tool(
            "pcr",
            {
                "record": insert_rec,
                "fwd_primer": fwd_primer_seq,
                "rev_primer": rev_primer_seq,
                "product_id": f"{insert_rec.id}_stage2_amp",
                "product_name": f"{insert_rec.name or insert_rec.id} Type IIS amplicon",
                "actor": actor,
            },
            settings_overrides={
                "min_3prime_match": min(12, core_len),
                "polymerase": polymerase,
            },
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id="amplify_stage2_insert",
        )
        insert_amp_rec = pcr_res.output.record
        warnings.extend(pcr_res.warnings)
    else:
        flanked_seq = f"{fwd_tail}{ins_seq[core_offset:]}{reverse_complement(rev_tail)}"
        insert_amp_rec = SequenceRecord.from_sequence(
            flanked_seq, id=f"{insert_rec.id}_stage2_amp", topology="linear"
        )

    # 4. Execute Stage 2 Golden Gate recombination into Stage 1 Entry Vector
    safe_prod_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", product_name) or "pStage2_Recombined"
    gg_res = _call_tool(
        "golden_gate",
        {
            "records": [entry_rec, insert_amp_rec],
            "product_id": safe_prod_id,
            "product_name": product_name,
            "actor": actor,
        },
        settings_overrides={
            "enzyme": entry_enzyme,
            "circular_only": True,
            "allow_flip": True,
            "min_fidelity": min(min_fidelity, 0.7),
            "suggest_domestication": True,
            "require_domesticated": False,
            "genetic_code": genetic_code,
            "standard": "none",
        },
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="recombine_stage2_golden_gate",
    )
    stage2_rec = gg_res.output.record
    warnings.extend(gg_res.warnings)

    # 5. Compute junction translation preview across fused cassette
    s2_seq = stage2_rec.sequence_str().upper()
    code_tbl = get_genetic_code(genetic_code)
    fusion_orf_seq = ""
    if fusion_prefix and fusion_prefix in s2_seq:
        f_idx = s2_seq.index(fusion_prefix)
        core_part = ins_seq[core_offset:]
        anchor = f"{fusion_prefix}{left_ov}{core_part}"
        if anchor in s2_seq:
            fusion_orf_seq = anchor
        else:
            fusion_orf_seq = s2_seq[f_idx : min(len(s2_seq), f_idx + len(anchor))]
    else:
        atg_anchor = f"{left_ov}{ins_seq[core_offset:]}"
        if atg_anchor in s2_seq:
            shift = 1 if left_ov == "AATG" else 0
            fusion_orf_seq = atg_anchor[shift:]
        else:
            fusion_orf_seq = ins_seq

    codons = [fusion_orf_seq[i : i + 3] for i in range(0, len(fusion_orf_seq) - (len(fusion_orf_seq) % 3), 3)]
    aa_seq = "".join(code_tbl.translate_codon(c) for c in codons)
    internal_stops = aa_seq[:-1].count("*") if aa_seq.endswith("*") else aa_seq.count("*")
    frame_ok = (len(fusion_orf_seq) >= 6) and (len(fusion_orf_seq) % 3 == 0) and (internal_stops == 0)
    if check_frame and not frame_ok:
        warnings.append(
            f"Junction reading-frame check flagged {internal_stops} internal stop(s) or remainder={len(fusion_orf_seq) % 3} bp."
        )

    junction_rows = [
        {
            "stage": "Stage 2 Recombined ORF",
            "fusion_tag_linker": f"{tag_id} + {linker_id}",
            "overhangs": f"{left_ov} / {right_ov}",
            "orf_bp": len(fusion_orf_seq),
            "aa_length": len(aa_seq),
            "internal_stops": internal_stops,
            "in_frame_ok": frame_ok,
            "n_terminus_aa_preview": aa_seq[:28],
        }
    ]

    # 6. Build Strategy Comparison Table + Oligo Order Sheet + 2-Stage Quantitative Protocol
    route_rows = [
        {
            "route": r.name,
            "bench_steps": r.bench_steps,
            "max_oligo_nt": r.max_oligo_len_nt,
            "highest_tier": r.highest_oligo_tier,
            "total_oligo_nt": r.total_oligo_nt,
            "fixed_cost_usd": r.fixed_cost_usd,
            "per_variant_usd": r.per_variant_cost_usd,
            "total_cost_usd": r.total_cost_usd,
            "failure_risk": r.failure_risk,
        }
        for r in strat_out.routes
    ]

    all_oligos: list[tuple[str, str, str]] = [
        (o.name, o.sequence_5_to_3, o.notes)
        for o in (strat_out.entry_vector_design.stage1_oligos if strat_out.entry_vector_design else [])
    ]
    all_oligos.append((f"Stage2_{insert_rec.id}_{entry_enzyme}_Fwd", fwd_primer_seq, "Stage 2 universal insert Fwd (<=35 nt)"))
    all_oligos.append((f"Stage2_{insert_rec.id}_{entry_enzyme}_Rev", rev_primer_seq, "Stage 2 universal insert Rev (<=35 nt)"))

    oligo_table_rows = [
        {
            "name": name,
            "sequence_5_to_3": seq_txt,
            "length_nt": len(seq_txt),
            "tier": classify_oligo_tier(len(seq_txt), StrategySettings())[0],
            "notes": note,
        }
        for name, seq_txt, note in all_oligos
    ]

    proto_stage1 = export_cloning_protocol(entry_rec, format="markdown")
    proto_stage2 = export_cloning_protocol(stage2_rec, format="markdown")
    combined_proto = (
        f"# Two-Stage Entry Vector Cloning Protocol ({entry_vector_name} -> {product_name})\n\n"
        f"{ATTRIBUTION}\n\n"
        f"## Strategy Break-Even Summary\n\n"
        f"- **Recommended Route:** `{strat_out.recommended_route}` ({strat_out.rationale})\n"
        f"- **Planned Variants:** `{planned_variants}` | **Break-Even N*:** `{strat_out.breakeven_variants}`\n\n"
        f"---\n\n{proto_stage1}\n---\n\n{proto_stage2}\n"
    )
    proto_artifact = _write_optional_artifact(
        "multistage_protocol",
        "2-Stage Quantitative Bench Protocol",
        "report",
        f"{safe_prod_id}_2stage_protocol.md",
        combined_proto,
        out_dir=request.out_dir,
        preview=preview,
    )
    tsv_artifact = _build_primer_oligo_tsv_artifact(
        all_oligos,
        vendor=vendor,
        product_name=product_name,
        out_dir=request.out_dir,
        preview=preview,
    )

    tables = [
        _make_table(
            "strategy_comparison",
            f"Direct vs Entry Vector Cost Comparison (N={planned_variants}, N*={strat_out.breakeven_variants})",
            list(route_rows[0].keys()),
            route_rows,
        ),
        _make_table(
            "junction_translations",
            "Stage 2 Recombined Junction Translation Preview",
            list(junction_rows[0].keys()),
            junction_rows,
        ),
        _make_table(
            "oligo_order_sheet",
            "Stage 1 + Stage 2 Oligo Order Sheet",
            list(oligo_table_rows[0].keys()),
            oligo_table_rows,
        ),
    ]

    status: WizardStatus = "warning" if warnings else "ok"
    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status=status,
        summary=(
            f"Generated Stage 1 Entry Vector '{entry_vector_name}' ({entry_rec.current.length} bp, {entry_enzyme} {dropout_marker} dropout) "
            f"and Stage 2 construct '{product_name}' ({stage2_rec.current.length} bp); "
            f"recommended={strat_out.recommended_route} (N*={strat_out.breakeven_variants})."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=[
            entry_rec.model_dump(mode="json"),
            stage2_rec.model_dump(mode="json"),
        ],
        tables=tables,
        artifacts=[proto_artifact, tsv_artifact],
        metrics={
            "recommended_route": strat_out.recommended_route,
            "breakeven_variants": strat_out.breakeven_variants,
            "planned_variants": planned_variants,
            "entry_enzyme": entry_enzyme,
            "cloning_method": effective_method,
            "stage1_assembly_method": stage1_assembly_method,
            "linker_id": linker_id,
            "tag_id": tag_id,
            "entry_vector_bp": entry_rec.current.length,
            "stage2_construct_bp": stage2_rec.current.length,
            "stage2_max_primer_nt": max(len(fwd_primer_seq), len(rev_primer_seq)),
            "golden_gate_fidelity": round(float(gg_res.output.fidelity_score), 4),
            "in_frame_ok": frame_ok,
            "preview": preview,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )

