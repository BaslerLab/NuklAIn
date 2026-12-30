"""Built-in basic cloning wizard handlers (PCR/primer, restriction/ligation, PCR cloning).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

from nuklain.history.protocol import export_cloning_protocol
from nuklain.io.dispatch import save_sequence
from nuklain.registry.loader import ToolRegistry
from nuklain.tools.primer_design.thermo import (
    calc_heterodimer,
    evaluate_primer_thermo,
    load_polymerase_preset,
)
from nuklain.wizards.impl._shared import (
    _build_gel_lanes,
    _build_primer_oligo_tsv_artifact,
    _call_tool,
    _clean_dna,
    _make_table,
    _normalize_actor,
    _resolve_construct,
    _resolve_enzyme_list,
    _write_optional_artifact,
)
from nuklain.wizards.schema import (
    WizardDefinition,
    WizardRunRequest,
    WizardRunResult,
    WizardStatus,
    WizardValidationError,
)


def _eval_manual_primer_qc(
    fwd_seq: str,
    rev_seq: str,
    *,
    polymerase: str,
    tm_method: str,
    salt_correction: str,
    max_tm_delta: float,
    max_hairpin_tm: float,
    min_dimer_dg: float,
) -> tuple[list[dict[str, Any]], list[str], float, float]:
    preset = load_polymerase_preset(polymerase)
    f_thermo = evaluate_primer_thermo(
        fwd_seq,
        fwd_seq,
        na_mm=preset.na_mm,
        mg_mm=preset.mg_mm,
        dntp_mm=preset.dntp_mm,
        primer_conc_nm=preset.primer_conc_nm,
        tm_method=tm_method,  # type: ignore[arg-type]
        salt_correction=salt_correction,  # type: ignore[arg-type]
    )
    r_thermo = evaluate_primer_thermo(
        rev_seq,
        rev_seq,
        na_mm=preset.na_mm,
        mg_mm=preset.mg_mm,
        dntp_mm=preset.dntp_mm,
        primer_conc_nm=preset.primer_conc_nm,
        tm_method=tm_method,  # type: ignore[arg-type]
        salt_correction=salt_correction,  # type: ignore[arg-type]
    )
    hetero = calc_heterodimer(
        fwd_seq,
        rev_seq,
        na_mm=preset.na_mm,
        mg_mm=preset.mg_mm,
        dntp_mm=preset.dntp_mm,
        primer_conc_nm=preset.primer_conc_nm,
    )
    tm_delta = abs(float(f_thermo.binding_tm) - float(r_thermo.binding_tm))
    warnings: list[str] = []
    if tm_delta > max_tm_delta:
        warnings.append(
            f"Primer Tm delta ({tm_delta:.2f} C) exceeds max_tm_delta ({max_tm_delta:.1f} C)"
        )
    for role, th in (("Forward", f_thermo), ("Reverse", r_thermo)):
        if float(th.hairpin_tm) > max_hairpin_tm:
            warnings.append(
                f"{role} primer hairpin Tm ({th.hairpin_tm:.1f} C) exceeds {max_hairpin_tm:.1f} C"
            )
        if float(th.homodimer_dg) < min_dimer_dg:
            warnings.append(
                f"{role} primer homodimer dG ({th.homodimer_dg:.1f} kcal/mol) below {min_dimer_dg:.1f}"
            )
    if float(hetero.dg_kcal) < min_dimer_dg:
        warnings.append(
            f"Heterodimer dG ({hetero.dg_kcal:.1f} kcal/mol) below {min_dimer_dg:.1f} kcal/mol"
        )

    rows = [
        {
            "role": "Forward",
            "sequence": fwd_seq,
            "length_bp": len(fwd_seq),
            "gc_pct": round(float(f_thermo.gc_percent), 2),
            "tm_c": round(float(f_thermo.binding_tm), 2),
            "hairpin_tm_c": round(float(f_thermo.hairpin_tm), 2),
            "homodimer_dg": round(float(f_thermo.homodimer_dg), 2),
            "qc_ok": len([w for w in warnings if "Forward" in w]) == 0
            and float(f_thermo.hairpin_tm) <= max_hairpin_tm,
        },
        {
            "role": "Reverse",
            "sequence": rev_seq,
            "length_bp": len(rev_seq),
            "gc_pct": round(float(r_thermo.gc_percent), 2),
            "tm_c": round(float(r_thermo.binding_tm), 2),
            "hairpin_tm_c": round(float(r_thermo.hairpin_tm), 2),
            "homodimer_dg": round(float(r_thermo.homodimer_dg), 2),
            "qc_ok": len([w for w in warnings if "Reverse" in w]) == 0
            and float(r_thermo.hairpin_tm) <= max_hairpin_tm,
        },
    ]
    return rows, warnings, round(tm_delta, 2), round(float(hetero.dg_kcal), 2)


# ---------------------------------------------------------------------------
# Wizard 1: PCR & Primer Design
# ---------------------------------------------------------------------------
def _run_pcr_primer(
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

    template = _resolve_construct(
        inputs.get("template"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="template",
        fallback_id="template",
    )
    template_len = len(template.sequence_str())
    input_mode = str(inputs.get("input_mode") or "design_pair")
    polymerase = str(settings.get("polymerase", "Q5"))
    tm_method = str(settings.get("tm_method", "santalucia1998"))
    salt_correction = str(settings.get("salt_correction", "owczarzy2008"))
    max_tm_delta = float(settings.get("max_tm_delta", 5.0))
    max_hairpin_tm = float(settings.get("max_hairpin_tm", 47.0))
    min_dimer_dg = float(settings.get("min_dimer_dg", -6.0))
    actor = _normalize_actor(request.actor)

    fwd_tail = re.sub(r"\s+", "", str(inputs.get("fwd_tail") or "")).upper()
    rev_tail = re.sub(r"\s+", "", str(inputs.get("rev_tail") or "")).upper()
    if fwd_tail:
        _clean_dna(fwd_tail, "fwd_tail")
    if rev_tail:
        _clean_dna(rev_tail, "rev_tail")

    primer_rows: list[dict[str, Any]] = []
    tm_delta = 0.0
    heterodimer_dg = 0.0
    recommended_anneal_tm = float(settings.get("target_tm", 60.0))

    if input_mode == "manual_primers":
        fwd_raw = _clean_dna(str(inputs.get("fwd_primer") or ""), "fwd_primer")
        rev_raw = _clean_dna(str(inputs.get("rev_primer") or ""), "rev_primer")
        fwd_seq = f"{fwd_tail}{fwd_raw}"
        rev_seq = f"{rev_tail}{rev_raw}"
        primer_rows, qc_warns, tm_delta, heterodimer_dg = _eval_manual_primer_qc(
            fwd_seq,
            rev_seq,
            polymerase=polymerase,
            tm_method=tm_method,
            salt_correction=salt_correction,
            max_tm_delta=max_tm_delta,
            max_hairpin_tm=max_hairpin_tm,
            min_dimer_dg=min_dimer_dg,
        )
        warnings.extend(qc_warns)
        tms = [row["tm_c"] for row in primer_rows]
        recommended_anneal_tm = round(min(tms) + (3.0 if polymerase == "Q5" else 0.0), 2)
    else:
        target_start = int(inputs.get("target_start") or 0)
        raw_end = inputs.get("target_end")
        target_end = int(raw_end) if raw_end not in (None, "", 0) else template_len
        if target_start < 0 or target_end > template_len or target_start >= target_end:
            raise WizardValidationError(
                f"Invalid target region [{target_start}, {target_end}) for template length {template_len}"
            )
        pd_mode = "overhang" if (fwd_tail or rev_tail) else "pair"
        pd_res = _call_tool(
            "primer_design",
            {
                "record": template,
                "mode": pd_mode,
                "target_start": target_start,
                "target_end": target_end,
                "fwd_tail": fwd_tail,
                "rev_tail": rev_tail,
                "name_prefix": str(inputs.get("product_name") or "amplicon"),
                "actor": actor,
            },
            settings_overrides={
                "target_tm": float(settings.get("target_tm", 60.0)),
                "tm_method": tm_method,
                "salt_correction": salt_correction,
                "polymerase": polymerase,
                "min_len": int(settings.get("min_len", 18)),
                "max_len": int(settings.get("max_len", 32)),
                "max_hairpin_tm": max_hairpin_tm,
                "min_dimer_dg": min_dimer_dg,
                "gc_clamp": bool(settings.get("gc_clamp", True)),
            },
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id="design_primers",
        )
        pd_out = pd_res.output
        warnings.extend(pd_res.warnings)
        pair = pd_out.best_pair or (pd_out.pairs[0] if pd_out.pairs else None)
        if pair is None:
            raise WizardValidationError("No primer pair candidate found for specified region")
        fwd_seq = pair.forward.sequence
        rev_seq = pair.reverse.sequence
        tm_delta = round(float(pair.tm_diff), 2)
        heterodimer_dg = round(float(pair.heterodimer_dg), 2)
        recommended_anneal_tm = round(float(pair.recommended_anneal_tm), 2)
        if tm_delta > max_tm_delta:
            warnings.append(
                f"Designed primer Tm delta ({tm_delta:.2f} C) exceeds max_tm_delta ({max_tm_delta:.1f} C)"
            )
        for role_name, cand in (("Forward", pair.forward), ("Reverse", pair.reverse)):
            primer_rows.append(
                {
                    "role": role_name,
                    "sequence": cand.sequence,
                    "binding_sequence": cand.binding_sequence,
                    "tail_sequence": cand.tail_sequence,
                    "length_bp": cand.length,
                    "gc_pct": round(float(cand.gc_percent), 2),
                    "tm_c": round(float(cand.binding_tm), 2),
                    "full_tm_c": round(float(cand.full_tm), 2),
                    "hairpin_tm_c": round(float(cand.hairpin_tm), 2),
                    "homodimer_dg": round(float(cand.homodimer_dg), 2),
                    "qc_ok": bool(cand.qc_passed),
                }
            )
        warnings.extend(pair.warnings)

    product_name = str(inputs.get("product_name") or f"{template.id}_pcr")
    pcr_res = _call_tool(
        "pcr",
        {
            "record": template,
            "fwd_primer": fwd_seq,
            "rev_primer": rev_seq,
            "product_id": re.sub(r"[^A-Za-z0-9_.-]+", "_", product_name),
            "product_name": product_name,
            "actor": actor,
        },
        settings_overrides={"polymerase": polymerase},
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="simulate_pcr",
    )
    pcr_out = pcr_res.output
    warnings.extend(pcr_res.warnings)

    gel_percent = float(settings.get("gel_percent", 1.0))
    ladder_name = str(settings.get("ladder", "1kb_plus"))
    gel_lanes = _build_gel_lanes(
        ladder_name,
        gel_percent,
        [(product_name, [(int(pcr_out.amplicon_bp), f"{product_name} ({pcr_out.amplicon_bp} bp)")])],
    )

    status: WizardStatus = "warning" if warnings else "ok"
    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status=status,
        summary=(
            f"PCR amplicon '{product_name}' ({pcr_out.amplicon_bp} bp) simulated with "
            f"{polymerase}; primer Tm delta {tm_delta:.2f} C."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=[pcr_out.record.model_dump(mode="json")],
        tables=[
            _make_table(
                "primer_qc",
                "Primer Pair & Thermodynamic QC",
                list(primer_rows[0].keys()) if primer_rows else [],
                primer_rows,
            )
        ],
        gel_lanes=gel_lanes,
        metrics={
            "amplicon_bp": int(pcr_out.amplicon_bp),
            "tm_delta_c": tm_delta,
            "heterodimer_dg": heterodimer_dg,
            "recommended_anneal_tm_c": recommended_anneal_tm,
            "extension_time_sec": int(pcr_out.extension_time_sec),
            "adds_3prime_a": bool(pcr_out.adds_3prime_a),
            "off_target_count": len(pcr_out.off_targets),
            "preview": preview,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )


def _select_digest_fragment(
    fragments: list[Any],
    policy: str,
    explicit_idx: int | None,
    target_bp: int | None,
    role: str,
) -> Any:
    if not fragments:
        raise WizardValidationError(f"Digest of {role} yielded zero fragments")
    if explicit_idx is not None:
        if explicit_idx < 0 or explicit_idx >= len(fragments):
            raise WizardValidationError(
                f"{role}_fragment_index={explicit_idx} out of range (0..{len(fragments) - 1})"
            )
        return fragments[explicit_idx]
    if policy == "index_0":
        return fragments[0]
    if policy == "smallest":
        return min(fragments, key=lambda f: int(f.length))
    if policy == "target_bp" and target_bp is not None:
        return min(fragments, key=lambda f: abs(int(f.length) - int(target_bp)))
    return max(fragments, key=lambda f: int(f.length))


def _ends_directional(left_end: Any, right_end: Any) -> bool:
    if left_end is None or right_end is None:
        return False
    if left_end.overhang_type == "blunt" and right_end.overhang_type == "blunt":
        return False
    return bool(
        left_end.overhang_type != right_end.overhang_type
        or left_end.overhang_seq != right_end.overhang_seq
    )


def _run_restriction_ligation(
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

    vector_rec = _resolve_construct(
        inputs.get("vector"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="vector",
        fallback_id="vector",
    )
    insert_rec = _resolve_construct(
        inputs.get("insert"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="insert",
        fallback_id="insert",
    )
    vec_enzymes = _resolve_enzyme_list(inputs.get("vector_enzymes"), "vector_enzymes")
    ins_raw_enz = inputs.get("insert_enzymes")
    ins_enzymes = _resolve_enzyme_list(ins_raw_enz, "insert_enzymes") if ins_raw_enz else vec_enzymes
    dephos = bool(
        inputs.get("dephosphorylate_vector")
        if "dephosphorylate_vector" in inputs
        else settings.get("dephosphorylate_default", True)
    )
    gel_percent = float(settings.get("gel_percent", 1.0))
    ladder_name = str(settings.get("ladder", "1kb_plus"))

    vec_digest = _call_tool(
        "digest",
        {"record": vector_rec, "enzymes": vec_enzymes, "actor": actor},
        settings_overrides={
            "gel_percent": gel_percent,
            "ladder": ladder_name,
            "dephosphorylate": dephos,
        },
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="digest_vector",
    ).output
    if vec_digest.cut_count < 1:
        raise WizardValidationError(
            f"Vector '{vector_rec.id}' has no cut sites for enzymes {vec_enzymes}"
        )

    ins_digest = _call_tool(
        "digest",
        {"record": insert_rec, "enzymes": ins_enzymes, "actor": actor},
        settings_overrides={
            "gel_percent": gel_percent,
            "ladder": ladder_name,
            "dephosphorylate": False,
        },
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="digest_insert",
    ).output
    if ins_digest.cut_count < 1:
        raise WizardValidationError(
            f"Insert '{insert_rec.id}' has no cut sites for enzymes {ins_enzymes}"
        )

    vec_frag = _select_digest_fragment(
        vec_digest.fragments,
        str(inputs.get("vector_fragment_policy") or "largest"),
        inputs.get("vector_fragment_index"),
        inputs.get("vector_target_bp"),
        "vector",
    )
    ins_frag = _select_digest_fragment(
        ins_digest.fragments,
        str(inputs.get("insert_fragment_policy") or "largest"),
        inputs.get("insert_fragment_index"),
        inputs.get("insert_target_bp"),
        "insert",
    )

    directional = _ends_directional(vec_frag.left_end, vec_frag.right_end)
    if not directional:
        warnings.append(
            "Single-enzyme or blunt ligation is non-directional; colonies should be screened for insert orientation."
        )

    product_name = str(inputs.get("product_name") or f"{vector_rec.id}_{insert_rec.id}")
    lig_fragments = [
        {
            "id": vec_frag.id,
            "name": vec_frag.name,
            "record": vec_frag.record,
            "left_end": vec_frag.left_end,
            "right_end": vec_frag.right_end,
            "phosphorylated": not dephos,
        },
        {
            "id": ins_frag.id,
            "name": ins_frag.name,
            "record": ins_frag.record,
            "left_end": ins_frag.left_end,
            "right_end": ins_frag.right_end,
            "phosphorylated": True,
        },
    ]

    lig_res = _call_tool(
        "ligation",
        {
            "fragments": lig_fragments,
            "product_id": re.sub(r"[^A-Za-z0-9_.-]+", "_", product_name),
            "product_name": product_name,
            "actor": actor,
        },
        settings_overrides={
            "allow_blunt": bool(settings.get("allow_blunt", True)),
            "require_5_phosphate": bool(settings.get("require_5_phosphate", True)),
            "allow_nicked_ligation": bool(settings.get("allow_nicked_ligation", True)),
            "allow_klenow_fill": bool(settings.get("allow_klenow_fill", False)),
            "circular_only": bool(settings.get("circular_only", True)),
        },
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="ligate_fragments",
    )
    lig_out = lig_res.output
    warnings.extend(lig_res.warnings)

    # Colony screening: junction primer design + diagnostic digest suggestions
    screen_rows: list[dict[str, Any]] = []
    colony_pcr_bp: int | None = None
    if len(lig_out.placements) >= 2:
        p1 = lig_out.placements[0]
        p2 = lig_out.placements[1]
        junc_pos = int(p1.end) % max(1, lig_out.length)
        flank = min(300, max(120, lig_out.length // 4))
        t_start = max(0, junc_pos - flank)
        t_end = min(lig_out.length, junc_pos + flank)
        if t_end - t_start >= 120:
            try:
                cpcr = _call_tool(
                    "primer_design",
                    {
                        "record": lig_out.record,
                        "mode": "pair",
                        "target_start": t_start,
                        "target_end": t_end,
                        "name_prefix": "colony_screen",
                        "actor": actor,
                    },
                    settings_overrides={"polymerase": "Taq", "max_candidates": 2},
                    tool_registry=tool_registry,
                    repo_root=repo_root,
                    step_logs=step_logs,
                    step_id="colony_screen_primers",
                ).output
                if cpcr.best_pair is not None:
                    colony_pcr_bp = int(cpcr.best_pair.amplicon_bp)
                    screen_rows.append(
                        {
                            "screen_method": "Colony PCR (Junction)",
                            "details": (
                                f"Fwd: {cpcr.best_pair.forward.sequence} / "
                                f"Rev: {cpcr.best_pair.reverse.sequence}"
                            ),
                            "expected_bands_bp": str(colony_pcr_bp),
                            "anneal_tm_c": round(float(cpcr.best_pair.recommended_anneal_tm), 1),
                        }
                    )
            except WizardValidationError:
                pass
        screen_rows.append(
            {
                "screen_method": "Diagnostic Digest",
                "details": f"Re-digest with {', '.join(vec_enzymes)}",
                "expected_bands_bp": f"{int(p1.length)}, {int(p2.length)}",
                "anneal_tm_c": 37.0,
            }
        )

    frag_rows = [
        {
            "role": "Vector Backbone",
            "id": vec_frag.id,
            "length_bp": int(vec_frag.length),
            "left_overhang": f"{vec_frag.left_end.overhang_type}:{vec_frag.left_end.overhang_seq}",
            "right_overhang": f"{vec_frag.right_end.overhang_type}:{vec_frag.right_end.overhang_seq}",
            "phosphorylated": not dephos,
        },
        {
            "role": "Insert Fragment",
            "id": ins_frag.id,
            "length_bp": int(ins_frag.length),
            "left_overhang": f"{ins_frag.left_end.overhang_type}:{ins_frag.left_end.overhang_seq}",
            "right_overhang": f"{ins_frag.right_end.overhang_type}:{ins_frag.right_end.overhang_seq}",
            "phosphorylated": True,
        },
    ]

    gel_lanes = _build_gel_lanes(
        ladder_name,
        gel_percent,
        [
            (f"{vector_rec.id} digest", [(int(f.length), f"{f.length} bp") for f in vec_digest.fragments]),
            (f"{insert_rec.id} digest", [(int(f.length), f"{f.length} bp") for f in ins_digest.fragments]),
            (f"{product_name} diag", [(int(p.length), f"{p.length} bp") for p in lig_out.placements]),
        ],
    )

    status: WizardStatus = "warning" if warnings else "ok"
    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status=status,
        summary=(
            f"Ligated '{product_name}' ({lig_out.length} bp, {lig_out.topology}); "
            f"directional={directional}, assemblies={lig_out.assembly_count}."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=[lig_out.record.model_dump(mode="json")],
        tables=[
            _make_table(
                "selected_fragments",
                "Selected Digest Fragments & Sticky Ends",
                list(frag_rows[0].keys()),
                frag_rows,
            ),
            _make_table(
                "colony_screening",
                "Colony Screening Recommendations",
                list(screen_rows[0].keys()) if screen_rows else ["screen_method", "details"],
                screen_rows,
            ),
        ],
        gel_lanes=gel_lanes,
        metrics={
            "vector_bp": int(vec_frag.length),
            "insert_bp": int(ins_frag.length),
            "product_bp": int(lig_out.length),
            "directional": directional,
            "assembly_count": int(lig_out.assembly_count),
            "dephosphorylated_vector": dephos,
            "colony_pcr_amplicon_bp": colony_pcr_bp,
            "preview": preview,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )


def _run_pcr_cloning(
    defn: WizardDefinition,
    request: WizardRunRequest,
    inputs: dict[str, Any],
    settings: dict[str, Any],
    tool_registry: ToolRegistry,
    repo_root: Path,
    preview: bool,
) -> WizardRunResult:
    """End-to-end PCR Amplification & Directional Restriction Cloning."""
    step_logs: list[dict[str, Any]] = []
    warnings: list[str] = []
    actor = _normalize_actor(request.actor)

    vector_rec = _resolve_construct(
        inputs.get("vector"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="vector",
        fallback_id="vector",
    )
    template_rec = _resolve_construct(
        inputs.get("insert_template") or inputs.get("template") or inputs.get("insert"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="insert_template",
        fallback_id="template",
    )

    fwd_enz = str(inputs.get("fwd_enzyme") or "").strip()
    rev_enz = str(inputs.get("rev_enzyme") or "").strip()
    vec_raw = str(inputs.get("vector_enzymes") or "").strip()

    if vec_raw:
        vec_enzymes = _resolve_enzyme_list(vec_raw, "vector_enzymes")
    elif fwd_enz and rev_enz:
        vec_enzymes = [fwd_enz, rev_enz]
    else:
        raise WizardValidationError("Both `fwd_enzyme` and `rev_enzyme` (or `vector_enzymes`) must be specified.")

    if not fwd_enz and len(vec_enzymes) >= 2:
        fwd_enz = vec_enzymes[0]
        rev_enz = vec_enzymes[1]

    template_len = template_rec.current.length
    raw_s = inputs.get("target_start")
    raw_e = inputs.get("target_end")
    if raw_s is not None and str(raw_s).strip() != "" and raw_e is not None and str(raw_e).strip() != "":
        target_start = int(raw_s)
        target_end = int(raw_e)
    else:
        cds_feats = [f for f in template_rec.current.features if f.type in {"CDS", "gene"}]
        if cds_feats:
            target_start = cds_feats[0].start
            target_end = cds_feats[0].end
        else:
            target_start = 0
            target_end = template_len

    if target_start < 0 or target_end > template_len or target_start >= target_end:
        raise WizardValidationError(
            f"Invalid target coordinates [{target_start}, {target_end}) for template length {template_len}"
        )

    polymerase = str(settings.get("polymerase", "Q5"))
    target_tm = float(settings.get("target_tm", 60.0))
    in_frame = bool(inputs.get("in_frame", True))
    dephos = bool(inputs.get("dephosphorylate_vector", True))
    gel_percent = float(settings.get("gel_percent", 1.0))
    ladder_name = str(settings.get("ladder", "1kb_plus"))

    # 1. Primer design with RE overhang flaps
    pd_res = _call_tool(
        "primer_design",
        {
            "record": template_rec,
            "mode": "pair",
            "target_start": target_start,
            "target_end": target_end,
            "fwd_enzyme": fwd_enz,
            "rev_enzyme": rev_enz,
            "in_frame": in_frame,
            "name_prefix": str(inputs.get("product_name") or "insert"),
            "actor": actor,
        },
        settings_overrides={
            "target_tm": target_tm,
            "polymerase": polymerase,
        },
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="design_primers",
    )
    pair = pd_res.output.best_pair or (pd_res.output.pairs[0] if pd_res.output.pairs else None)
    if not pair:
        raise WizardValidationError(f"Primer design failed to find suitable primers for {fwd_enz}/{rev_enz}")
    warnings.extend(pd_res.warnings)
    fwd_primer_seq = pair.forward.sequence
    rev_primer_seq = pair.reverse.sequence

    # 2. Simulate PCR amplification
    product_name = str(inputs.get("product_name") or f"{vector_rec.id}_{template_rec.id}")
    safe_product_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", product_name)
    pcr_res = _call_tool(
        "pcr",
        {
            "record": template_rec,
            "fwd_primer": fwd_primer_seq,
            "rev_primer": rev_primer_seq,
            "product_id": f"{safe_product_id}_amplicon",
            "product_name": f"{product_name} amplicon",
            "actor": actor,
        },
        settings_overrides={"polymerase": polymerase},
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="simulate_pcr",
    )
    amplicon_rec = pcr_res.output.record
    warnings.extend(pcr_res.warnings)

    # 3. Digest vector
    vec_digest = _call_tool(
        "digest",
        {"record": vector_rec, "enzymes": vec_enzymes, "actor": actor},
        settings_overrides={
            "gel_percent": gel_percent,
            "ladder": ladder_name,
            "dephosphorylate": dephos,
        },
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="digest_vector",
    ).output
    if vec_digest.cut_count < 1:
        raise WizardValidationError(f"Vector '{vector_rec.id}' has no cut sites for enzymes {vec_enzymes}")
    vec_frag = _select_digest_fragment(
        vec_digest.fragments,
        str(inputs.get("vector_fragment_policy") or "largest"),
        inputs.get("vector_fragment_index"),
        inputs.get("vector_target_bp"),
        "vector",
    )

    # 4. Digest amplicon
    ins_digest = _call_tool(
        "digest",
        {"record": amplicon_rec, "enzymes": [fwd_enz, rev_enz], "actor": actor},
        settings_overrides={
            "gel_percent": gel_percent,
            "ladder": ladder_name,
            "dephosphorylate": False,
        },
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="digest_amplicon",
    ).output
    if ins_digest.cut_count < 1:
        raise WizardValidationError(f"Amplicon has no cut sites for enzymes {[fwd_enz, rev_enz]}")
    ins_frag = _select_digest_fragment(
        ins_digest.fragments,
        "largest",
        None,
        None,
        "insert",
    )

    directional = _ends_directional(vec_frag.left_end, vec_frag.right_end)
    if not directional:
        warnings.append(
            "Single-enzyme or blunt ligation is non-directional; colonies should be screened for insert orientation."
        )

    # 5. Directional Ligation
    lig_fragments = [
        {
            "id": vec_frag.id,
            "name": vec_frag.name,
            "record": vec_frag.record,
            "left_end": vec_frag.left_end,
            "right_end": vec_frag.right_end,
            "phosphorylated": not dephos,
        },
        {
            "id": ins_frag.id,
            "name": ins_frag.name,
            "record": ins_frag.record,
            "left_end": ins_frag.left_end,
            "right_end": ins_frag.right_end,
            "phosphorylated": True,
        },
    ]

    lig_res = _call_tool(
        "ligation",
        {
            "fragments": lig_fragments,
            "product_id": safe_product_id,
            "product_name": product_name,
            "actor": actor,
        },
        settings_overrides=None,
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="ligate",
    )
    cloned_rec = lig_res.output.record
    warnings.extend(lig_res.warnings)

    # 6. Save construct if output_path specified or default to {safe_product_id}.nkl
    out_p = inputs.get("output_path") or f"{safe_product_id}.nkl"
    if out_p and not preview:
        save_p = repo_root / out_p if not Path(out_p).is_absolute() else Path(out_p)
        save_p.parent.mkdir(parents=True, exist_ok=True)
        save_sequence(cloned_rec, save_p)

    # 7. UI Auto-Open
    if request.open_records is not None:
        request.open_records[cloned_rec.id] = cloned_rec.model_dump(mode="json", by_alias=True)

    # 8. Tables and Artifacts
    vendor = str(settings.get("oligo_vendor", "IDT"))
    primer_items = [
        (pair.forward.name or f"{product_name}_F", fwd_primer_seq, f"5' {fwd_enz} tailed PCR forward primer"),
        (pair.reverse.name or f"{product_name}_R", rev_primer_seq, f"5' {rev_enz} tailed PCR reverse primer"),
    ]
    tsv_artifact = _build_primer_oligo_tsv_artifact(
        primer_items,
        vendor=vendor,
        product_name=product_name,
        out_dir=request.out_dir,
        preview=preview,
    )

    proto_md = export_cloning_protocol(cloned_rec, format="markdown")
    proto_artifact = _write_optional_artifact(
        "cloning_protocol",
        "Bench Protocol",
        "report",
        f"{safe_product_id}_protocol.md",
        f"# PCR & Directional Restriction Cloning Protocol: {product_name}\n\n{proto_md}",
        out_dir=request.out_dir,
        preview=preview,
    )

    primer_table_rows = [
        {
            "primer": pair.forward.name or "Forward",
            "sequence": fwd_primer_seq,
            "length_nt": len(fwd_primer_seq),
            "tm_c": round(float(pair.forward.tm), 1),
            "gc_pct": round(float(pair.forward.gc_percent), 1),
            "enzyme": fwd_enz,
        },
        {
            "primer": pair.reverse.name or "Reverse",
            "sequence": rev_primer_seq,
            "length_nt": len(rev_primer_seq),
            "tm_c": round(float(pair.reverse.tm), 1),
            "gc_pct": round(float(pair.reverse.gc_percent), 1),
            "enzyme": rev_enz,
        },
    ]

    gel_lanes = _build_gel_lanes(
        ladder_name,
        gel_percent,
        [
            ("Vector cut", [(int(f.length), f"{f.name} ({f.length} bp)") for f in vec_digest.fragments]),
            ("Amplicon cut", [(int(f.length), f"{f.name} ({f.length} bp)") for f in ins_digest.fragments]),
            ("Ligated plasmid", [(int(cloned_rec.current.length), f"{product_name} ({cloned_rec.current.length} bp)")]),
        ],
    )

    tables = [
        _make_table("primers", "Designed PCR Primers with RE Flaps", list(primer_table_rows[0].keys()), primer_table_rows),
        _make_table(
            "virtual_gel",
            f"Predicted Virtual Agarose Gel ({gel_percent}%, {ladder_name})",
            ["lane", "band_bp", "label"],
            [
                {"lane": lane["name"], "band_bp": b["size_bp"], "label": b["label"]}
                for lane in gel_lanes
                for b in lane.get("bands", [])
            ],
        ),
    ]

    status: WizardStatus = "warning" if warnings else "ok"
    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status=status,
        summary=(
            f"Successfully cloned '{product_name}' ({cloned_rec.current.length} bp circular): "
            f"amplified {ins_frag.length} bp insert from '{template_rec.id}' ({fwd_enz}/{rev_enz}) "
            f"and ligated into '{vector_rec.id}' ({vec_frag.length} bp backbone)."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=[cloned_rec.model_dump(mode="json")],
        tables=tables,
        artifacts=[tsv_artifact, proto_artifact],
        metrics={
            "product_name": product_name,
            "product_bp": cloned_rec.current.length,
            "vector_id": vector_rec.id,
            "vector_backbone_bp": vec_frag.length,
            "insert_template_id": template_rec.id,
            "insert_bp": ins_frag.length,
            "fwd_enzyme": fwd_enz,
            "rev_enzyme": rev_enz,
            "directional": directional,
            "fwd_primer_nt": len(fwd_primer_seq),
            "rev_primer_nt": len(rev_primer_seq),
            "annealing_tm_c": round(float(pair.forward.tm), 1),
            "preview": preview,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )

