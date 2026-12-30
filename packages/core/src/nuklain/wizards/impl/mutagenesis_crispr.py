"""Built-in mutagenesis, CRISPR HDR, and allelic exchange knockout wizard handlers.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import math
import re
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from nuklain.model.intervals import CircularInterval, reverse_complement
from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.spec import ActionContext
from nuklain.tools.gibson.schema import GibsonFragmentSpec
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
    _build_gel_lanes,
    _call_tool,
    _clean_dna,
    _design_anchored_primer,
    _feature_names,
    _find_cds_feature,
    _linearize_destination_vector,
    _make_csv_artifact,
    _make_table,
    _make_tsv_artifact,
    _match_target_filter,
    _normalize_actor,
    _normalize_tm_settings,
    _plate_geometry,
    _plate_well_coords,
    _resolve_construct,
    _unwrap_linear_slice,
)
from nuklain.wizards.schema import (
    WizardDefinition,
    WizardRunRequest,
    WizardRunResult,
    WizardStatus,
    WizardValidationError,
)


def _pick_minimal_codon(wt_codon: str, target_aa: str, genetic_code: int) -> str:
    table = get_genetic_code(genetic_code)
    aa = target_aa.strip().upper()
    if aa in {"*", "STOP"}:
        candidates = sorted(table.stop_codons)
    else:
        candidates = sorted(c for c, mapped in table.forward_table.items() if mapped == aa)
    if not candidates:
        raise WizardValidationError(f"Invalid target amino acid '{target_aa}' for genetic code {genetic_code}")
    return min(
        candidates,
        key=lambda c: (sum(a != b for a, b in zip(wt_codon, c, strict=True)), c),
    )


_STANDARD_AA_20 = "ACDEFGHIKLMNPQRSTVWY"


def _parse_residue_selection(
    residue_range: Any,
    residue_index: Any,
    max_res: int,
) -> list[int]:
    """Parse 1-based residue range specs like `'2-5'`, `'2..5'`, or `'2,4,6'` cleanly."""
    raw_text = str(residue_range or "").strip()
    if not raw_text:
        if residue_index in (None, ""):
            raise WizardValidationError(
                "Batch mutagenesis requires 'residue_range' (e.g. '2-5') or 'residue_index'."
            )
        idx = int(residue_index)
        if idx < 1 or idx > max_res:
            raise WizardValidationError(
                f"residue_index={idx} out of range for CDS length ({max_res} residues)"
            )
        return [idx]

    selected: list[int] = []
    seen: set[int] = set()
    for part in re.split(r"[,;\s]+", raw_text):
        tok = part.strip()
        if not tok:
            continue
        m_range = re.match(r"^(\d+)\s*(?:-|\.\.)\s*(\d+)$", tok)
        if m_range:
            start_i, end_i = int(m_range.group(1)), int(m_range.group(2))
            if start_i < 1 or end_i < start_i or end_i > max_res:
                raise WizardValidationError(
                    f"Residue range '{tok}' is invalid for CDS length ({max_res} residues)"
                )
            for idx in range(start_i, end_i + 1):
                if idx not in seen:
                    selected.append(idx)
                    seen.add(idx)
        elif tok.isdigit():
            idx = int(tok)
            if idx < 1 or idx > max_res:
                raise WizardValidationError(
                    f"Residue {idx} out of range for CDS length ({max_res} residues)"
                )
            if idx not in seen:
                selected.append(idx)
                seen.add(idx)
        else:
            raise WizardValidationError(
                f"Invalid residue range token '{tok}'; expected '2-5' or '2,4,6'."
            )
    if not selected:
        raise WizardValidationError("No residues selected for batch mutagenesis.")
    return selected


def _resolve_codon_edit_target(
    seq: str,
    topology: str,
    cds: Feature | None,
    res_seq: int,
    target_aa: str,
    genetic_code: int,
) -> tuple[int, int, str, str, str, str, str, str]:
    """Resolve DNA span, minimal replacement codon, and amino-acid labels for one CDS residue."""
    seq_len = len(seq)
    table = get_genetic_code(genetic_code)
    cds_start = cds.start if cds is not None else 0
    cds_end = cds.end if cds is not None else seq_len
    cds_strand = cds.strand if cds is not None else 1
    cds_len = CircularInterval(start=cds_start, end=cds_end, strand=cds_strand).length(
        seq_len, topology  # type: ignore[arg-type]
    )
    offset0 = (res_seq - 1) * 3
    if offset0 + 3 > cds_len:
        raise WizardValidationError(
            f"residue_index={res_seq} exceeds CDS length ({cds_len // 3} residues)"
        )
    if cds_strand == 1:
        mut_start = (cds_start + offset0) % seq_len
        mut_end = mut_start + 3
        if mut_end > seq_len:
            raise WizardValidationError("Codon wrapping origin is unsupported in SDM replace")
        wt_codon = seq[mut_start:mut_end]
        mut_codon = _pick_minimal_codon(wt_codon, target_aa, genetic_code)
        alt_dna = mut_codon
    else:
        dna_end = (cds_end - offset0) % seq_len or seq_len
        mut_start = dna_end - 3
        mut_end = dna_end
        if mut_start < 0:
            raise WizardValidationError("Codon wrapping origin is unsupported in SDM replace")
        wt_codon = reverse_complement(seq[mut_start:mut_end])
        mut_codon = _pick_minimal_codon(wt_codon, target_aa, genetic_code)
        alt_dna = reverse_complement(mut_codon)

    orig_aa = table.translate_codon(wt_codon)
    mut_aa = table.translate_codon(mut_codon)
    mut_label = f"{orig_aa}{res_seq}{mut_aa}"
    return mut_start, mut_end, alt_dna, wt_codon, mut_codon, orig_aa, mut_aa, mut_label


def _run_batch_mutagenesis_3d(
    *,
    defn: WizardDefinition,
    request: WizardRunRequest,
    construct: SequenceRecord,
    cds: Feature | None,
    edit_mode: str,
    inputs: dict[str, Any],
    settings: dict[str, Any],
    tool_registry: ToolRegistry,
    repo_root: Path,
    preview: bool,
) -> WizardRunResult:
    """Execute batch `alanine_scan` or `site_saturation` mutagenesis with plate heatmap & oligo CSV."""
    step_logs: list[dict[str, Any]] = []
    warnings: list[str] = []
    actor = _normalize_actor(request.actor)
    seq = construct.sequence_str()
    seq_len = len(seq)
    genetic_code = int(settings.get("genetic_code", 1))
    sdm_style = str(inputs.get("sdm_style") or settings.get("sdm_style", "overlapping"))
    highlight_color = str(settings.get("highlight_color", "#e11d48"))

    cds_start = cds.start if cds is not None else 0
    cds_end = cds.end if cds is not None else seq_len
    cds_strand = cds.strand if cds is not None else 1
    cds_len = CircularInterval(start=cds_start, end=cds_end, strand=cds_strand).length(
        seq_len, construct.topology
    )
    max_res = cds_len // 3
    if max_res < 1:
        raise WizardValidationError("Selected CDS is too short for batch codon mutagenesis.")

    selected_residues = _parse_residue_selection(
        inputs.get("residue_range"),
        inputs.get("residue_index"),
        max_res,
    )
    plate_fmt = 384 if str(inputs.get("plate_format") or "96").strip() == "384" else 96
    rows_letters, cols_nums = _plate_geometry(plate_fmt)

    variant_targets: list[tuple[int, str]] = []
    if edit_mode == "alanine_scan":
        variant_targets = [(res_idx, "A") for res_idx in selected_residues]
    else:
        for res_idx in selected_residues:
            for aa in _STANDARD_AA_20:
                variant_targets.append((res_idx, aa))

    if len(variant_targets) > plate_fmt:
        raise WizardValidationError(
            f"{edit_mode} generated {len(variant_targets)} variants, exceeding {plate_fmt}-well capacity."
        )

    built_constructs: list[dict[str, Any]] = []
    oligo_rows: list[dict[str, Any]] = []
    mapping_rows: list[dict[str, Any]] = []
    molstar_annotations: list[dict[str, Any]] = []
    wells: list[dict[str, Any]] = []
    n_cols = len(cols_nums)

    base_name = str(inputs.get("product_name") or construct.id or "mut_library")
    safe_base = re.sub(r"[^A-Za-z0-9_.-]+", "_", base_name)

    for idx, (res_seq, target_aa) in enumerate(variant_targets):
        row_idx = idx // n_cols
        col_idx = idx % n_cols
        row_char = rows_letters[row_idx]
        col_num = cols_nums[col_idx]
        well_id = f"{row_char}{col_num:02d}"

        (
            mut_start,
            mut_end,
            alt_dna,
            wt_codon,
            mut_codon,
            orig_aa,
            mut_aa,
            mut_label,
        ) = _resolve_codon_edit_target(
            seq,
            construct.topology,
            cds,
            res_seq,
            target_aa,
            genetic_code,
        )

        well_status = "warning" if wt_codon == mut_codon else "pass"
        if wt_codon == mut_codon:
            warnings.append(f"Well {well_id} ({mut_label}): already wild-type codon ({wt_codon}).")

        pd_res = _call_tool(
            "primer_design",
            {
                "record": construct,
                "mode": "sdm",
                "mutation_pos": mut_start,
                "mutation_end": mut_end,
                "alt_sequence": alt_dna,
                "sdm_style": sdm_style,
                "name_prefix": f"sdm_{mut_label}",
                "actor": actor,
            },
            settings_overrides={
                "polymerase": str(settings.get("polymerase", "Q5")),
                "target_tm": float(settings.get("target_tm", 60.0)),
            },
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id=f"design_sdm_{well_id}",
        )
        pd_out = pd_res.output
        best_pair = pd_out.best_pair or (pd_out.pairs[0] if pd_out.pairs else None)
        fwd_seq = best_pair.forward.sequence if best_pair else ""
        rev_seq = best_pair.reverse.sequence if best_pair else ""
        fwd_tm = round(float(best_pair.forward.tm), 2) if best_pair else 0.0
        rev_tm = round(float(best_pair.reverse.tm), 2) if best_pair else 0.0

        edit_res = _call_tool(
            "seq_edit",
            {
                "record": construct,
                "operation": "replace",
                "start": mut_start,
                "end": mut_end,
                "sequence": alt_dna,
                "actor": actor,
            },
            settings_overrides=None,
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id=f"apply_mut_{well_id}",
        )
        mutant_rec: SequenceRecord = edit_res.output.record
        cname = f"{safe_base}_{mut_label}"
        mutant_rec = mutant_rec.model_copy(update={"id": cname, "name": cname})
        if construct.current.structures_3d and not mutant_rec.current.structures_3d:
            mutant_rec.current.structures_3d = list(construct.current.structures_3d)
        mutant_rec.current.features.append(
            Feature(
                id=f"mut_{mut_label}",
                type="misc_feature",
                label=mut_label,
                start=mut_start,
                end=mut_start + len(alt_dna),
                strand=1,
                color=highlight_color,
                qualifiers={"mutation": mut_label, "well": well_id, "edit_mode": edit_mode},
            )
        )
        if len(built_constructs) < 96:
            built_constructs.append(mutant_rec.model_dump(mode="json"))

        res_3d = res_seq
        chain_3d = "A"
        if construct.current.structures_3d:
            for sref in construct.current.structures_3d:
                res_3d = int(res_seq + sref.residue_offset)
                chain_3d = sref.chain
                molstar_annotations.append(
                    {
                        "structure_id": sref.id,
                        "source": sref.source,
                        "chain": sref.chain,
                        "resSeq": res_3d,
                        "cds_residue_index": res_seq,
                        "wt_aa": orig_aa,
                        "mut_aa": mut_aa,
                        "codon_start": mut_start,
                        "codon_end": mut_start + len(alt_dna),
                        "label": mut_label,
                        "color": highlight_color,
                    }
                )
        else:
            molstar_annotations.append(
                {
                    "structure_id": "default",
                    "source": None,
                    "chain": "A",
                    "resSeq": res_seq,
                    "cds_residue_index": res_seq,
                    "wt_aa": orig_aa,
                    "mut_aa": mut_aa,
                    "codon_start": mut_start,
                    "codon_end": mut_start + len(alt_dna),
                    "label": mut_label,
                    "color": highlight_color,
                }
            )

        oligo_rows.append(
            {
                "well": well_id,
                "construct_name": cname,
                "mutation_label": mut_label,
                "wt_aa": orig_aa,
                "mut_aa": mut_aa,
                "wt_codon": wt_codon,
                "mut_codon": mut_codon,
                "fwd_primer": fwd_seq,
                "fwd_tm_c": fwd_tm,
                "rev_primer": rev_seq,
                "rev_tm_c": rev_tm,
                "status": well_status,
            }
        )
        mapping_rows.append(
            {
                "well": well_id,
                "mutation_label": mut_label,
                "dna_start": mut_start,
                "dna_end": mut_end,
                "wt_codon": wt_codon,
                "mut_codon": mut_codon,
                "wt_aa": orig_aa,
                "mut_aa": mut_aa,
                "res_seq_3d": res_3d,
                "chain": chain_3d,
            }
        )
        wells.append(
            {
                "plate": 1,
                "well": well_id,
                "row": row_char,
                "col": col_num,
                "construct_name": cname,
                "edit": mut_label,
                "length_bp": len(mutant_rec.sequence_str()),
                "gc_pct": round(calc_gc_percent(mutant_rec.sequence_str()), 2),
                "junction_ok": best_pair is not None,
                "score": 85.0 if well_status == "warning" else 100.0,
                "status": well_status,
            }
        )

    csv_cols = [
        "well",
        "construct_name",
        "mutation_label",
        "wt_aa",
        "mut_aa",
        "wt_codon",
        "mut_codon",
        "fwd_primer",
        "fwd_tm_c",
        "rev_primer",
        "rev_tm_c",
        "status",
    ]
    oligo_csv = _make_csv_artifact(
        "mutagenesis_oligos_csv",
        "Batch Mutagenesis Oligo Plate CSV",
        f"{safe_base}_{edit_mode}_oligos.csv",
        csv_cols,
        oligo_rows,
        out_dir=request.out_dir,
        preview=preview,
    )

    plate_heatmap = {
        "plate_format": plate_fmt,
        "rows": rows_letters,
        "cols": cols_nums,
        "wells": wells,
    }
    status: WizardStatus = "warning" if warnings else "ok"
    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status=status,
        summary=(
            f"Designed {edit_mode} mutagenesis library on '{construct.id}': "
            f"{len(variant_targets)} variant(s) across {len(selected_residues)} residue(s)."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=built_constructs,
        tables=[
            _make_table(
                "sdm_primers",
                "Batch SDM Primer Oligo Plate",
                csv_cols,
                oligo_rows,
            ),
            _make_table(
                "residue_3d_mapping",
                "Codon & 3D Residue Mapping",
                list(mapping_rows[0].keys()) if mapping_rows else [],
                mapping_rows,
            ),
        ],
        plate_heatmap=plate_heatmap,
        molstar_annotations=molstar_annotations,
        artifacts=[oligo_csv],
        metrics={
            "edit_mode": edit_mode,
            "total_variants": len(variant_targets),
            "mutated_residues": selected_residues,
            "plate_format": plate_fmt,
            "preview": preview,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )


def _run_mutagenesis_3d(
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
        fallback_id="wt_construct",
    )
    seq = construct.sequence_str()
    seq_len = len(seq)
    edit_mode = str(inputs.get("edit_mode") or "codon_swap")
    genetic_code = int(settings.get("genetic_code", 1))
    table = get_genetic_code(genetic_code)
    sdm_style = str(inputs.get("sdm_style") or settings.get("sdm_style", "overlapping"))
    highlight_color = str(settings.get("highlight_color", "#e11d48"))

    cds = _find_cds_feature(construct, inputs.get("cds_feature_id"))
    if edit_mode in {"alanine_scan", "site_saturation"}:
        return _run_batch_mutagenesis_3d(
            defn=defn,
            request=request,
            construct=construct,
            cds=cds,
            edit_mode=edit_mode,
            inputs=inputs,
            settings=settings,
            tool_registry=tool_registry,
            repo_root=repo_root,
            preview=preview,
        )

    res_seq: int | None = None
    orig_aa: str | None = None
    mut_aa: str | None = None
    wt_codon = ""
    mut_codon = ""

    if edit_mode == "codon_swap":
        raw_res = inputs.get("residue_index")
        raw_aa = inputs.get("target_aa")
        if raw_res is None or raw_aa in (None, ""):
            raise WizardValidationError(
                "codon_swap mode requires both 'residue_index' (>= 1) and 'target_aa'"
            )
        res_seq = int(raw_res)
        if res_seq < 1:
            raise WizardValidationError(f"residue_index must be >= 1, got {res_seq}")

        cds_start = cds.start if cds is not None else 0
        cds_end = cds.end if cds is not None else seq_len
        cds_strand = cds.strand if cds is not None else 1
        cds_len = CircularInterval(start=cds_start, end=cds_end, strand=cds_strand).length(
            seq_len, construct.topology
        )
        offset0 = (res_seq - 1) * 3
        if offset0 + 3 > cds_len:
            raise WizardValidationError(
                f"residue_index={res_seq} exceeds CDS length ({cds_len // 3} residues)"
            )

        if cds_strand == 1:
            mut_start = (cds_start + offset0) % seq_len
            mut_end = mut_start + 3
            if mut_end > seq_len:
                raise WizardValidationError("Codon wrapping origin is unsupported in SDM replace")
            wt_codon = seq[mut_start:mut_end]
            mut_codon = _pick_minimal_codon(wt_codon, str(raw_aa), genetic_code)
            alt_dna = mut_codon
        else:
            dna_end = (cds_end - offset0) % seq_len or seq_len
            mut_start = dna_end - 3
            mut_end = dna_end
            if mut_start < 0:
                raise WizardValidationError("Codon wrapping origin is unsupported in SDM replace")
            wt_codon = reverse_complement(seq[mut_start:mut_end])
            mut_codon = _pick_minimal_codon(wt_codon, str(raw_aa), genetic_code)
            alt_dna = reverse_complement(mut_codon)

        orig_aa = table.translate_codon(wt_codon)
        mut_aa = table.translate_codon(mut_codon)
        mut_label = f"{orig_aa}{res_seq}{mut_aa}"
        if wt_codon == mut_codon:
            warnings.append(f"Target amino acid matches wild-type codon ({mut_label}); no bases changed.")
    else:
        raw_pos = inputs.get("mutation_pos")
        if raw_pos is None:
            raise WizardValidationError("nucleotide_edit mode requires 'mutation_pos'")
        mut_start = int(raw_pos)
        if mut_start < 0 or mut_start >= seq_len:
            raise WizardValidationError(
                f"mutation_pos={mut_start} out of range for sequence length {seq_len}"
            )
        alt_dna_raw = str(inputs.get("alt_sequence") or "")
        alt_dna = _clean_dna(alt_dna_raw, "alt_sequence") if alt_dna_raw.strip() else ""
        mut_end = int(inputs.get("mutation_end") or (mut_start + max(1, len(alt_dna))))
        if mut_end < mut_start or mut_end > seq_len:
            raise WizardValidationError(f"Invalid mutation span [{mut_start}, {mut_end})")
        orig_slice = seq[mut_start:mut_end]
        mut_label = f"{mut_start}_{orig_slice}>{alt_dna or 'del'}"

        if cds is not None and mut_start >= cds.start and mut_end <= cds.end:
            codon_idx = (
                (mut_start - cds.start) // 3
                if cds.strand == 1
                else (cds.end - mut_end) // 3
            )
            res_seq = codon_idx + 1
            if cds.strand == 1 and cds.start + codon_idx * 3 + 3 <= seq_len:
                c0 = cds.start + codon_idx * 3
                wt_codon = seq[c0 : c0 + 3]
                mut_seq_tmp = seq[:mut_start] + alt_dna + seq[mut_end:]
                mut_codon = mut_seq_tmp[c0 : c0 + 3] if len(alt_dna) == (mut_end - mut_start) else ""
                orig_aa = table.translate_codon(wt_codon)
                mut_aa = table.translate_codon(mut_codon) if len(mut_codon) == 3 else None

    pd_res = _call_tool(
        "primer_design",
        {
            "record": construct,
            "mode": "sdm",
            "mutation_pos": mut_start,
            "mutation_end": mut_end,
            "alt_sequence": alt_dna,
            "sdm_style": sdm_style,
            "name_prefix": f"sdm_{mut_label}",
            "actor": actor,
        },
        settings_overrides={
            "polymerase": str(settings.get("polymerase", "Q5")),
            "target_tm": float(settings.get("target_tm", 60.0)),
        },
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="design_sdm_primers",
    )
    pd_out = pd_res.output
    warnings.extend(pd_res.warnings)
    best_pair = pd_out.best_pair or (pd_out.pairs[0] if pd_out.pairs else None)

    edit_op = "delete" if alt_dna == "" else "replace"
    edit_res = _call_tool(
        "seq_edit",
        {
            "record": construct,
            "operation": edit_op,
            "start": mut_start,
            "end": mut_end,
            "sequence": alt_dna or None,
            "actor": actor,
        },
        settings_overrides=None,
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="apply_mutation",
    )
    mutant_rec: SequenceRecord = edit_res.output.record
    product_name = str(inputs.get("product_name") or f"{construct.id}_{mut_label}")
    mutant_rec = mutant_rec.model_copy(
        update={
            "id": re.sub(r"[^A-Za-z0-9_.-]+", "_", product_name),
            "name": product_name,
        }
    )
    if construct.current.structures_3d and not mutant_rec.current.structures_3d:
        mutant_rec.current.structures_3d = list(construct.current.structures_3d)
    mutant_rec.current.features.append(
        Feature(
            id=f"mut_{mut_label}",
            type="misc_feature",
            label=mut_label,
            start=mut_start,
            end=mut_start + max(1, len(alt_dna)),
            strand=1,
            color=highlight_color,
            qualifiers={"mutation": mut_label, "note": "Generated by mutagenesis_3d wizard"},
        )
    )

    molstar_annotations: list[dict[str, Any]] = []
    if res_seq is not None:
        if construct.current.structures_3d:
            for sref in construct.current.structures_3d:
                molstar_annotations.append(
                    {
                        "structure_id": sref.id,
                        "source": sref.source,
                        "chain": sref.chain,
                        "resSeq": int(res_seq + sref.residue_offset),
                        "cds_residue_index": res_seq,
                        "wt_aa": orig_aa,
                        "mut_aa": mut_aa,
                        "codon_start": mut_start,
                        "codon_end": mut_start + len(alt_dna),
                        "label": mut_label,
                        "color": highlight_color,
                    }
                )
        else:
            molstar_annotations.append(
                {
                    "structure_id": "default",
                    "source": None,
                    "chain": "A",
                    "resSeq": res_seq,
                    "cds_residue_index": res_seq,
                    "wt_aa": orig_aa,
                    "mut_aa": mut_aa,
                    "codon_start": mut_start,
                    "codon_end": mut_start + len(alt_dna),
                    "label": mut_label,
                    "color": highlight_color,
                }
            )

    primer_rows: list[dict[str, Any]] = []
    if best_pair is not None:
        for role_name, cand in (("SDM Forward", best_pair.forward), ("SDM Reverse", best_pair.reverse)):
            primer_rows.append(
                {
                    "role": role_name,
                    "sequence": cand.sequence,
                    "length_bp": cand.length,
                    "tm_c": round(float(cand.tm), 2),
                    "gc_pct": round(float(cand.gc_percent), 2),
                    "hairpin_tm_c": round(float(cand.hairpin_tm), 2),
                }
            )

    mapping_rows = [
        {
            "mutation_label": mut_label,
            "dna_start": mut_start,
            "dna_end": mut_end,
            "wt_codon": wt_codon,
            "mut_codon": mut_codon,
            "wt_aa": orig_aa or "",
            "mut_aa": mut_aa or "",
            "res_seq_3d": molstar_annotations[0]["resSeq"] if molstar_annotations else None,
            "chain": molstar_annotations[0]["chain"] if molstar_annotations else None,
        }
    ]

    status: WizardStatus = "warning" if warnings else "ok"
    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status=status,
        summary=(
            f"Mutagenesis '{mut_label}' designed on '{construct.id}' with {sdm_style} SDM primers "
            f"and {len(molstar_annotations)} 3D annotation(s)."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=[mutant_rec.model_dump(mode="json")],
        tables=[
            _make_table(
                "sdm_primers",
                "Site-Directed Mutagenesis Primers",
                list(primer_rows[0].keys()) if primer_rows else [],
                primer_rows,
            ),
            _make_table(
                "residue_3d_mapping",
                "Codon & 3D Residue Mapping",
                list(mapping_rows[0].keys()),
                mapping_rows,
            ),
        ],
        molstar_annotations=molstar_annotations,
        metrics={
            "mutation_label": mut_label,
            "wt_codon": wt_codon,
            "mut_codon": mut_codon,
            "res_seq": res_seq,
            "mut_start": mut_start,
            "mut_end": mut_end,
            "anneal_tm_c": (
                round(float(best_pair.recommended_anneal_tm), 2) if best_pair else None
            ),
            "preview": preview,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )


def _apply_pam_blocking_mutation(
    seq: str,
    guide: Any,
    features: list[Feature],
    genetic_code: int,
) -> tuple[int, str, str, bool] | None:
    """Choose a PAM-disrupting mutation (silent when overlapping a CDS if possible)."""
    pam_start = int(guide.pam_interval.start)
    pam_end = int(guide.pam_interval.end)
    seq_len = len(seq)
    if pam_start >= pam_end or pam_end > seq_len:
        return None

    # Candidate PAM positions depending on orientation/Cas system
    pam_positions = list(range(pam_start, pam_end))
    # Prioritize the conserved GG (Cas9 +), CC (Cas9 -), or TTT (Cas12a) bases
    preferred: list[int] = []
    for pos in pam_positions:
        base = seq[pos]
        if (guide.strand == 1 and base == "G") or (guide.strand == -1 and base == "C"):
            preferred.append(pos)
        elif "Cas12a" in str(getattr(guide, "id", "")) or base == "T":
            preferred.append(pos)
    ordered_positions = preferred + [p for p in pam_positions if p not in preferred]

    table = get_genetic_code(genetic_code)
    cds_hits = [
        f
        for f in features
        if f.type.upper() == "CDS" and f.start <= pam_start and pam_end <= f.end
    ]

    if cds_hits:
        cds = cds_hits[0]
        for pos in ordered_positions:
            if cds.strand == 1:
                c_idx = (pos - cds.start) // 3
                c0 = cds.start + c_idx * 3
                if c0 + 3 <= len(seq):
                    wt_codon = seq[c0 : c0 + 3]
                    in_c = pos - c0
                    wt_aa = table.translate_codon(wt_codon)
                    for alt_b in ("A", "T", "C", "G"):
                        if alt_b == seq[pos]:
                            continue
                        cand_c = wt_codon[:in_c] + alt_b + wt_codon[in_c + 1 :]
                        if table.translate_codon(cand_c) == wt_aa:
                            return (pos, seq[pos], alt_b, True)
            else:
                c_idx = (cds.end - 1 - pos) // 3
                c1 = cds.end - c_idx * 3
                c0 = c1 - 3
                if c0 >= 0:
                    wt_codon = reverse_complement(seq[c0:c1])
                    in_c = (c1 - 1 - pos)
                    wt_aa = table.translate_codon(wt_codon)
                    for alt_b in ("A", "T", "C", "G"):
                        if alt_b == seq[pos]:
                            continue
                        comp_alt = reverse_complement(alt_b)
                        cand_c = wt_codon[:in_c] + comp_alt + wt_codon[in_c + 1 :]
                        if table.translate_codon(cand_c) == wt_aa:
                            return (pos, seq[pos], alt_b, True)

    for pos in ordered_positions:
        wt_b = seq[pos]
        for alt_b in ("A", "T", "C", "G"):
            if alt_b != wt_b:
                return (pos, wt_b, alt_b, False)
    return None


def _run_crispr_hdr(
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

    locus = _resolve_construct(
        inputs.get("locus"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="locus",
        fallback_id="target_locus",
    )
    seq = locus.sequence_str()
    seq_len = len(seq)
    target_start = int(inputs.get("target_start") or 0)
    raw_end = inputs.get("target_end")
    target_end = int(raw_end) if raw_end not in (None, "", 0) else seq_len
    if target_start < 0 or target_end > seq_len or target_start >= target_end:
        raise WizardValidationError(
            f"Invalid CRISPR target window [{target_start}, {target_end}) for locus length {seq_len}"
        )

    cas_system = str(inputs.get("cas_system") or settings.get("cas_system", "SpCas9_NGG"))
    cloning_enzyme = str(inputs.get("cloning_enzyme") or settings.get("cloning_enzyme", "BbsI"))
    left_arm_bp = int(settings.get("left_arm_bp", 36))
    right_arm_bp = int(settings.get("right_arm_bp", 91))
    genetic_code = int(settings.get("genetic_code", 1))

    crispr_res = _call_tool(
        "crispr_design",
        {
            "record": locus,
            "target_start": target_start,
            "target_end": target_end,
            "actor": actor,
        },
        settings_overrides={
            "cas_system": cas_system,
            "cloning_enzyme": cloning_enzyme,
            "gc_min": float(settings.get("gc_min", 0.30)),
            "gc_max": float(settings.get("gc_max", 0.80)),
            "avoid_poly_t": bool(settings.get("avoid_poly_t", True)),
            "hdr_arm_bp": max(left_arm_bp, right_arm_bp),
            "max_mismatches": int(settings.get("max_mismatches", 3)),
            "max_candidates": int(settings.get("max_candidates", 20)),
        },
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        step_id="design_sgrna",
    )
    cr_out = crispr_res.output
    warnings.extend(crispr_res.warnings)

    best = cr_out.best_candidate or (cr_out.candidates[0] if cr_out.candidates else None)
    if best is None:
        raise WizardValidationError(
            f"No {cas_system} sgRNA candidates found in [{target_start}, {target_end})"
        )

    # Build asymmetric HDR donor with optional edit + PAM-blocking mutation
    edit_pos = (
        int(inputs["hdr_edit_pos"])
        if inputs.get("hdr_edit_pos") not in (None, "")
        else int(best.cut_position)
    )
    if edit_pos < 0 or edit_pos > seq_len:
        raise WizardValidationError(f"hdr_edit_pos={edit_pos} out of range [0, {seq_len}]")
    hdr_alt = re.sub(r"\s+", "", str(inputs.get("hdr_alt_sequence") or "")).upper()
    if hdr_alt:
        _clean_dna(hdr_alt, "hdr_alt_sequence")
    replace_len = int(inputs.get("hdr_replace_len") or 0)
    if replace_len < 0 or edit_pos + replace_len > seq_len:
        raise WizardValidationError(f"Invalid hdr_replace_len={replace_len} at pos {edit_pos}")

    edited_locus = list(seq)
    pam_mut = _apply_pam_blocking_mutation(seq, best, locus.current.features, genetic_code)
    pam_mut_desc = "none"
    pam_silent = False
    if pam_mut is not None:
        p_pos, p_wt, p_alt, pam_silent = pam_mut
        edited_locus[p_pos] = p_alt
        pam_mut_desc = f"{p_wt}{p_pos}{p_alt} ({'silent' if pam_silent else 'non-coding/missense'})"

    left_arm_start = max(0, edit_pos - left_arm_bp)
    right_arm_end = min(seq_len, edit_pos + replace_len + right_arm_bp)
    edited_str = "".join(edited_locus)
    hdr_donor_seq = (
        edited_str[left_arm_start:edit_pos]
        + hdr_alt
        + edited_str[edit_pos + replace_len : right_arm_end]
    )

    donor_rec = SequenceRecord.from_sequence(
        hdr_donor_seq,
        id=f"{locus.id}_hdr_donor",
        name=f"{locus.id} Asymmetric HDR Donor",
        topology="linear",
        features=[
            Feature(
                id="hdr_left_arm",
                type="misc_feature",
                label=f"5' Left Arm ({edit_pos - left_arm_start} bp)",
                start=0,
                end=edit_pos - left_arm_start,
                strand=1,
            ),
            Feature(
                id="hdr_right_arm",
                type="misc_feature",
                label=f"3' Right Arm ({right_arm_end - (edit_pos + replace_len)} bp)",
                start=(edit_pos - left_arm_start) + len(hdr_alt),
                end=len(hdr_donor_seq),
                strand=1,
            ),
        ],
    )

    # Genotyping PCR primers flanking the HDR edit
    geno_rows: list[dict[str, Any]] = []
    geno_flank = min(150, max(40, seq_len // 5))
    g_start = max(0, edit_pos - geno_flank)
    g_end = min(seq_len, edit_pos + replace_len + geno_flank)
    if g_end - g_start >= 60:
        try:
            geno_res = _call_tool(
                "primer_design",
                {
                    "record": locus,
                    "mode": "pair",
                    "target_start": g_start,
                    "target_end": g_end,
                    "name_prefix": "hdr_genotype",
                    "actor": actor,
                },
                settings_overrides={"polymerase": "Q5", "max_candidates": 2},
                tool_registry=tool_registry,
                repo_root=repo_root,
                step_logs=step_logs,
                step_id="design_genotyping_primers",
            ).output
            if geno_res.best_pair is not None:
                gp = geno_res.best_pair
                geno_rows.append(
                    {
                        "pair": "Genotyping PCR",
                        "forward_seq": gp.forward.sequence,
                        "reverse_seq": gp.reverse.sequence,
                        "amplicon_bp": int(gp.amplicon_bp),
                        "anneal_tm_c": round(float(gp.recommended_anneal_tm), 2),
                    }
                )
        except WizardValidationError:
            warnings.append("Could not auto-design flanking genotyping PCR primers inside locus bounds.")

    guide_rows = [
        {
            "rank": int(cand.rank),
            "spacer": cand.sequence,
            "pam": cand.pam,
            "strand": cand.strand,
            "cut_pos": int(cand.cut_position),
            "score": round(float(cand.score), 3),
            "specificity_score": round(float(cand.specificity_score), 3),
            "off_targets": int(cand.mismatches.total_off_targets),
            "gc_pct": round(float(cand.gc_percent), 1),
            "qc_passed": bool(cand.qc_passed),
            "fwd_cloning_oligo": cand.oligos.forward_oligo if cand.oligos else "",
            "rev_cloning_oligo": cand.oligos.reverse_oligo if cand.oligos else "",
        }
        for cand in cr_out.candidates[:5]
    ]

    hdr_rows = [
        {
            "donor_id": donor_rec.id,
            "asymmetric_left_bp": edit_pos - left_arm_start,
            "asymmetric_right_bp": right_arm_end - (edit_pos + replace_len),
            "payload_bp": len(hdr_alt),
            "total_donor_bp": len(hdr_donor_seq),
            "pam_blocking_mutation": pam_mut_desc,
            "donor_sequence": hdr_donor_seq,
        }
    ]

    tables = [
        _make_table("sgrna_candidates", "Top sgRNA Candidates & Cloning Oligos", list(guide_rows[0].keys()), guide_rows),
        _make_table("hdr_template", "Asymmetric HDR Repair Template", list(hdr_rows[0].keys()), hdr_rows),
    ]
    if geno_rows:
        tables.append(
            _make_table("genotyping_primers", "HDR Genotyping PCR Primers", list(geno_rows[0].keys()), geno_rows)
        )

    status: WizardStatus = "warning" if warnings else "ok"
    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status=status,
        summary=(
            f"Ranked {cr_out.total_candidates_found} {cas_system} sgRNA(s) "
            f"(top score {best.score:.2f}); built {len(hdr_donor_seq)} bp asymmetric HDR donor "
            f"with PAM block {pam_mut_desc}."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=[
            cr_out.record.model_dump(mode="json"),
            donor_rec.model_dump(mode="json"),
        ],
        tables=tables,
        metrics={
            "cas_system": cas_system,
            "total_candidates": int(cr_out.total_candidates_found),
            "qc_passed_count": int(cr_out.qc_passed_count),
            "best_guide_score": round(float(best.score), 3),
            "best_off_targets": int(best.mismatches.total_off_targets),
            "pam_blocking_mutation": pam_mut_desc,
            "pam_mutation_silent": pam_silent,
            "hdr_donor_bp": len(hdr_donor_seq),
            "genotyping_primers_count": len(geno_rows),
            "preview": preview,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )


def _interval_overlap_bp(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    return max(0, min(a_end, b_end) - max(a_start, b_start))


def _check_neighbor_boundaries(
    del_start: int,
    del_end: int,
    left_arm_start: int,
    right_arm_end: int,
    target_id: str,
    all_orfs: Sequence[Feature],
    min_clearance_bp: int,
) -> tuple[list[str], bool]:
    notes: list[str] = []
    has_overlap = False
    for other in all_orfs:
        if other.id == target_id or other.start >= other.end:
            continue
        if other.start == del_start and other.end == del_end:
            continue
        ov_del = _interval_overlap_bp(del_start, del_end, other.start, other.end)
        other_name = other.label or other.id
        if ov_del > 0:
            has_overlap = True
            notes.append(
                f"Deletion [{del_start}..{del_end}) overlaps neighboring ORF '{other_name}' "
                f"[{other.start}..{other.end}) by {ov_del} bp; adjust preserve_start/stop_codons to protect neighbor."
            )
        else:
            dist_left = del_start - other.end if other.end <= del_start else 999999
            dist_right = other.start - del_end if other.start >= del_end else 999999
            if 0 <= dist_left < min_clearance_bp:
                notes.append(
                    f"Neighboring ORF '{other_name}' ends {dist_left} bp upstream of deletion boundary (potential RBS/operon overlap)."
                )
            elif 0 <= dist_right < min_clearance_bp:
                notes.append(
                    f"Neighboring ORF '{other_name}' starts {dist_right} bp downstream of deletion boundary (potential RBS/operon overlap)."
                )
            elif _interval_overlap_bp(left_arm_start, del_start, other.start, other.end) > 0:
                notes.append(f"Left homology arm includes '{other_name}' (kept intact).")
            elif _interval_overlap_bp(del_end, right_arm_end, other.start, other.end) > 0:
                notes.append(f"Right homology arm includes '{other_name}' (kept intact).")
    if not notes:
        notes.append("Clean intergenic boundaries; zero overlap with neighboring ORFs.")
    return notes, has_overlap


def _run_allelic_exchange_knockout(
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

    genome = _resolve_construct(
        inputs.get("genome_construct"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="genome_construct",
        fallback_id="genome",
    )
    suicide_vec = _resolve_construct(
        inputs.get("suicide_vector"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="suicide_vector",
        fallback_id="suicide_vector",
    )
    g_seq = genome.sequence_str().upper().replace("U", "T")
    g_len = len(g_seq)

    arm_len = int(inputs.get("arm_length_bp") or settings.get("arm_length_bp", 500))
    preserve_n = int(inputs.get("preserve_start_codons") or 0)
    preserve_c = int(inputs.get("preserve_stop_codons") or 0)
    gibson_ov = int(settings.get("gibson_overlap_bp", 20))
    outer_offset = int(settings.get("outer_flank_offset_bp", 200))
    min_clearance = int(settings.get("min_neighbor_clearance_bp", 30))
    plate_fmt = 384 if str(inputs.get("plate_format") or "96") == "384" else 96
    max_targets = int(settings.get("max_targets", 200))
    gel_percent = float(settings.get("gel_percent", 1.0))
    ladder_name = str(settings.get("ladder", "1kb_plus"))

    polymerase, tm_method, salt_corr, target_tm, min_len, max_len, max_hp_tm, min_dimer_dg = (
        _normalize_tm_settings(settings)
    )
    preset = load_polymerase_preset(polymerase, workspace_root=repo_root)

    all_orfs = [f for f in genome.current.features if f.type.upper() in {"CDS", "GENE"}]
    target_spec = str(inputs.get("target_genes") or "*").strip()
    targets: list[Feature] = []
    span_match = re.match(r"^(\d+)\s*(?:\.\.|-)\s*(\d+)$", target_spec)
    if span_match:
        s0, e0 = int(span_match.group(1)), int(span_match.group(2))
        if s0 < 0 or e0 > g_len or s0 >= e0:
            raise WizardValidationError(f"Invalid target locus span '{target_spec}' for length {g_len}.")
        targets.append(
            Feature(id=f"locus_{s0}_{e0}", label=f"locus_{s0}_{e0}", type="misc_feature", start=s0, end=e0, strand=1)
        )
    else:
        cds_only = [f for f in genome.current.features if f.type.upper() == "CDS"] or all_orfs
        targets = [f for f in cds_only if _match_target_filter(f, target_spec)]
        if not targets:
            raise WizardValidationError(f"No target genes matched '{target_spec}' on '{genome.id}'.")

    pilot_target = (request.pilot_target or str(inputs.get("pilot_target") or "")).strip() or None
    is_pilot = preview or request.mode in {"pilot_one", "preview"}

    if pilot_target is not None:
        chosen_pilot = next(
            (f for f in targets if any(n.lower() == pilot_target.lower() for n in _feature_names(f))),
            None,
        )
        if chosen_pilot is None:
            raise WizardValidationError(f"pilot_target '{pilot_target}' not found among target genes.")
    else:
        chosen_pilot = targets[0]

    selected_targets = [chosen_pilot] if is_pilot else targets[:max_targets]
    if not is_pilot and len(targets) > max_targets:
        warnings.append(f"Matched {len(targets)} genes; capped at max_targets={max_targets}.")

    lin_vec, _, _, _, vec_warns = _linearize_destination_vector(
        suicide_vec,
        cloning_method="gibson",
        vec_enzymes_raw=inputs.get("vector_enzymes"),
        gg_enzyme="BsaI",
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        actor=actor,
    )
    warnings.extend(vec_warns)
    lin_vec_seq = lin_vec.sequence_str().upper()
    if len(lin_vec_seq) < gibson_ov:
        raise WizardValidationError(f"Linearized suicide vector shorter than gibson_overlap_bp={gibson_ov}.")

    ctx = ActionContext(workspace_root=repo_root, surface="python")
    out_dir_val = request.out_dir or (str(inputs.get("out_dir") or "").strip() or None)

    built_constructs: list[dict[str, Any]] = []
    primer_rows: list[dict[str, Any]] = []
    screening_rows: list[dict[str, Any]] = []
    boundary_rows: list[dict[str, Any]] = []
    wells: list[dict[str, Any]] = []
    gel_sample_lanes: list[tuple[str, list[tuple[int, str]]]] = []
    pilot_report_payload: dict[str, Any] | None = None

    for idx, feat in enumerate(selected_targets):
        gene_label = feat.label or str(feat.qualifiers.get("gene") or feat.id) or f"gene_{idx + 1}"
        safe_gene = re.sub(r"[^A-Za-z0-9_.-]+", "_", gene_label)

        if feat.start >= feat.end:
            raise WizardValidationError(f"Origin-wrapping target '{gene_label}' is unsupported.")

        # Apply optional N/C-terminal codon preservation inside deletion bounds
        trim_left = (preserve_n * 3) if feat.strand == 1 else (preserve_c * 3)
        trim_right = (preserve_c * 3) if feat.strand == 1 else (preserve_n * 3)
        del_start = feat.start + trim_left
        del_end = feat.end - trim_right
        if del_end <= del_start:
            del_start, del_end = feat.start, feat.end
            warnings.append(f"Codon preservation exceeded '{gene_label}' span; reverted to full deletion.")
        deleted_bp = del_end - del_start

        if genome.topology == "circular":
            up_start_raw = del_start - arm_len
            dn_end_raw = del_end + arm_len
            up_arm_seq = _unwrap_linear_slice(g_seq, "circular", up_start_raw, del_start)
            dn_arm_seq = _unwrap_linear_slice(g_seq, "circular", del_end, dn_end_raw)
            l_arm_coord = up_start_raw % g_len
            r_arm_coord = dn_end_raw % g_len
        else:
            l_arm_coord = max(0, del_start - arm_len)
            r_arm_coord = min(g_len, del_end + arm_len)
            up_arm_seq = g_seq[l_arm_coord:del_start]
            dn_arm_seq = g_seq[del_end:r_arm_coord]
            if len(up_arm_seq) < arm_len or len(dn_arm_seq) < arm_len:
                warnings.append(
                    f"Linear genome boundary truncated homology arm for '{gene_label}' (UP={len(up_arm_seq)} bp, DOWN={len(dn_arm_seq)} bp)."
                )

        if len(up_arm_seq) < max(30, gibson_ov) or len(dn_arm_seq) < max(30, gibson_ov):
            raise WizardValidationError(
                f"Homology arms for '{gene_label}' too short (UP={len(up_arm_seq)}, DOWN={len(dn_arm_seq)} bp)."
            )

        b_notes, has_overlap = _check_neighbor_boundaries(
            del_start, del_end, l_arm_coord, r_arm_coord, feat.id, all_orfs, min_clearance
        )
        if has_overlap:
            warnings.extend(b_notes)

        # Design 4 Gibson/SOE primers: UF, UR, DF, DR
        uf_p = _design_anchored_primer(
            up_arm_seq[: max_len + 6],
            direction="forward",
            tail_seq=lin_vec_seq[-gibson_ov:],
            target_tm=target_tm,
            preset=preset,
            tm_method=tm_method,
            salt_correction=salt_corr,
            min_len=min_len,
            max_len=max_len,
            max_hairpin_tm=max_hp_tm,
            min_dimer_dg=min_dimer_dg,
        )
        ur_p = _design_anchored_primer(
            up_arm_seq[-(max_len + 6) :],
            direction="reverse",
            tail_seq=reverse_complement(dn_arm_seq[:gibson_ov]),
            target_tm=target_tm,
            preset=preset,
            tm_method=tm_method,
            salt_correction=salt_corr,
            min_len=min_len,
            max_len=max_len,
            max_hairpin_tm=max_hp_tm,
            min_dimer_dg=min_dimer_dg,
        )
        df_p = _design_anchored_primer(
            dn_arm_seq[: max_len + 6],
            direction="forward",
            tail_seq=up_arm_seq[-gibson_ov:],
            target_tm=target_tm,
            preset=preset,
            tm_method=tm_method,
            salt_correction=salt_corr,
            min_len=min_len,
            max_len=max_len,
            max_hairpin_tm=max_hp_tm,
            min_dimer_dg=min_dimer_dg,
        )
        dr_p = _design_anchored_primer(
            dn_arm_seq[-(max_len + 6) :],
            direction="reverse",
            tail_seq=reverse_complement(lin_vec_seq[:gibson_ov]),
            target_tm=target_tm,
            preset=preset,
            tm_method=tm_method,
            salt_correction=salt_corr,
            min_len=min_len,
            max_len=max_len,
            max_hairpin_tm=max_hp_tm,
            min_dimer_dg=min_dimer_dg,
        )

        # Assemble suicide knockout plasmid pKO_<gene>
        up_amp_rec = SequenceRecord.from_sequence(
            f"{lin_vec_seq[-gibson_ov:]}{up_arm_seq}{dn_arm_seq[:gibson_ov]}",
            id=f"{safe_gene}_UP",
            topology="linear",
            features=[
                Feature(
                    id=f"{safe_gene}_up_arm",
                    label=f"{gene_label} UP Arm",
                    type="misc_feature",
                    start=gibson_ov,
                    end=gibson_ov + len(up_arm_seq),
                    strand=1,
                )
            ],
        )
        dn_amp_rec = SequenceRecord.from_sequence(
            f"{up_arm_seq[-gibson_ov:]}{dn_arm_seq}{lin_vec_seq[:gibson_ov]}",
            id=f"{safe_gene}_DOWN",
            topology="linear",
            features=[
                Feature(
                    id=f"{safe_gene}_down_arm",
                    label=f"{gene_label} DOWN Arm",
                    type="misc_feature",
                    start=gibson_ov,
                    end=gibson_ov + len(dn_arm_seq),
                    strand=1,
                )
            ],
        )
        ko_plasmid_name = f"pKO_{safe_gene}"
        gib_out = gibson_execute(
            GibsonInput(
                fragments=[
                    GibsonFragmentSpec(record=lin_vec),
                    GibsonFragmentSpec(record=up_amp_rec),
                    GibsonFragmentSpec(record=dn_amp_rec),
                ],
                product_id=ko_plasmid_name,
                product_name=ko_plasmid_name,
                actor=actor,
            ),
            GibsonSettings(
                min_overlap_bp=gibson_ov,
                max_overlap_bp=max(gibson_ov * 3, 80),
                circular_output=True,
                allow_flip=False,
                design_primers=False,
                inherit_features=True,
            ),
            ctx,
        )
        pko_rec = gib_out.record
        if len(built_constructs) < max_targets:
            built_constructs.append(pko_rec.model_dump(mode="json"))

        # Design outer chromosomal flanking screening primers (outside homology arms!)
        if genome.topology == "circular":
            scr_up = _unwrap_linear_slice(g_seq, "circular", del_start - arm_len - outer_offset, del_start - arm_len)
            scr_dn = _unwrap_linear_slice(g_seq, "circular", del_end + arm_len, del_end + arm_len + outer_offset)
        else:
            scr_up = g_seq[max(0, l_arm_coord - outer_offset) : l_arm_coord]
            scr_dn = g_seq[r_arm_coord : min(g_len, r_arm_coord + outer_offset)]

        if len(scr_up) < min_len or len(scr_dn) < min_len:
            raise WizardValidationError(
                f"Outer chromosomal flanking regions around '{gene_label}' are too short (< {min_len} bp) for screening primers."
            )

        scr_f = _design_anchored_primer(
            scr_up[: max_len + 10],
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
        scr_r = _design_anchored_primer(
            scr_dn[-(max_len + 10) :],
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

        # Simulate WT vs KO screening PCR on local WT and KO locus records
        wt_locus_seq = f"{scr_up}{up_arm_seq}{g_seq[del_start:del_end]}{dn_arm_seq}{scr_dn}"
        wt_locus_rec = SequenceRecord.from_sequence(wt_locus_seq, id=f"{safe_gene}_wt", topology="linear")
        ko_locus_rec = _call_tool(
            "seq_edit",
            {
                "record": wt_locus_rec,
                "operation": "delete",
                "start": len(scr_up) + len(up_arm_seq),
                "end": len(scr_up) + len(up_arm_seq) + deleted_bp,
                "actor": actor,
            },
            settings_overrides=None,
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id=f"build_ko_locus_{safe_gene}",
        ).output.record

        wt_pcr = pcr_execute(
            PcrInput(record=wt_locus_rec, fwd_primer=scr_f["sequence"], rev_primer=scr_r["sequence"], actor=actor),
            PcrSettings(polymerase=polymerase, min_3prime_match=min(12, min_len)),
            ctx,
        )
        ko_pcr = pcr_execute(
            PcrInput(record=ko_locus_rec, fwd_primer=scr_f["sequence"], rev_primer=scr_r["sequence"], actor=actor),
            PcrSettings(polymerase=polymerase, min_3prime_match=min(12, min_len)),
            ctx,
        )
        wt_band_bp = int(wt_pcr.amplicon_bp)
        ko_band_bp = int(ko_pcr.amplicon_bp)

        if idx < 4:
            gel_sample_lanes.append((f"{gene_label} WT", [(wt_band_bp, f"WT {wt_band_bp} bp")]))
            gel_sample_lanes.append((f"{gene_label} KO", [(ko_band_bp, f"KO {ko_band_bp} bp")]))

        for role_name, p_dict in (
            ("UF", uf_p),
            ("UR", ur_p),
            ("DF", df_p),
            ("DR", dr_p),
            ("Screen_F", scr_f),
            ("Screen_R", scr_r),
        ):
            primer_rows.append(
                {
                    "gene_id": gene_label,
                    "role": role_name,
                    "oligo_name": f"{safe_gene}_{role_name}",
                    "sequence_5_to_3": p_dict["sequence"],
                    "length_bp": p_dict["length_bp"],
                    "binding_tm_c": p_dict["binding_tm_c"],
                    "full_tm_c": p_dict["full_tm_c"],
                    "gc_pct": p_dict["gc_pct"],
                    "hairpin_tm_c": p_dict["hairpin_tm_c"],
                }
            )

        screening_rows.append(
            {
                "gene_id": gene_label,
                "plasmid_id": ko_plasmid_name,
                "plasmid_bp": pko_rec.current.length,
                "deleted_bp": deleted_bp,
                "up_arm_bp": len(up_arm_seq),
                "down_arm_bp": len(dn_arm_seq),
                "wt_band_bp": wt_band_bp,
                "ko_band_bp": ko_band_bp,
                "delta_bp": wt_band_bp - ko_band_bp,
                "neighbor_overlap": has_overlap,
            }
        )
        boundary_rows.append(
            {
                "gene_id": gene_label,
                "del_start": del_start,
                "del_end": del_end,
                "has_neighbor_overlap": has_overlap,
                "boundary_notes": " | ".join(b_notes),
            }
        )

        p_num, p_name, w_id, r_ch, c_num = _plate_well_coords(idx, plate_fmt)
        wells.append(
            {
                "plate": p_num,
                "plate_name": p_name,
                "well": w_id,
                "row": r_ch,
                "col": c_num,
                "construct_name": ko_plasmid_name,
                "gene_id": gene_label,
                "length_bp": pko_rec.current.length,
                "wt_band_bp": wt_band_bp,
                "ko_band_bp": ko_band_bp,
                "score": 80.0 if has_overlap else 100.0,
                "status": "warning" if has_overlap else "pass",
            }
        )

        if is_pilot:
            pilot_report_payload = {
                "pilot_target": gene_label,
                "plasmid_id": ko_plasmid_name,
                "plasmid_bp": pko_rec.current.length,
                "deleted_span": [del_start, del_end],
                "deleted_bp": deleted_bp,
                "up_arm_bp": len(up_arm_seq),
                "down_arm_bp": len(dn_arm_seq),
                "boundary_notes": b_notes,
                "has_neighbor_overlap": has_overlap,
                "primers": {
                    "UF": uf_p,
                    "UR": ur_p,
                    "DF": df_p,
                    "DR": dr_p,
                    "Screen_F": scr_f,
                    "Screen_R": scr_r,
                },
                "wt_band_bp": wt_band_bp,
                "ko_band_bp": ko_band_bp,
                "total_matched_genes": len(targets),
            }

    gel_lanes = _build_gel_lanes(ladder_name, gel_percent, gel_sample_lanes)
    step_logs.append(
        {
            "step_id": "allelic_exchange_design",
            "tool": "gibson+pcr",
            "status": "warning" if warnings else "ok",
            "targets_processed": len(selected_targets),
        }
    )

    artifacts: list[dict[str, Any]] = []
    if not is_pilot and out_dir_val:
        artifacts.append(
            _make_tsv_artifact(
                "ko_primers_tsv",
                "Knockout & Screening Oligos (primers_order.tsv)",
                "primers_order.tsv",
                list(primer_rows[0].keys()) if primer_rows else [],
                primer_rows,
                out_dir=out_dir_val,
                preview=preview,
            )
        )
        artifacts.append(
            _make_tsv_artifact(
                "ko_qc_tsv",
                "Allelic Exchange Knockout QC (knockout_qc.tsv)",
                "knockout_qc.tsv",
                list(screening_rows[0].keys()) if screening_rows else [],
                screening_rows,
                out_dir=out_dir_val,
                preview=preview,
            )
        )

    rows_letters, cols_nums = _plate_geometry(plate_fmt)
    plate_heatmap = (
        None
        if is_pilot
        else {
            "plate_format": plate_fmt,
            "plate_count": math.ceil(len(wells) / plate_fmt) if wells else 0,
            "rows": rows_letters,
            "cols": cols_nums,
            "wells": wells,
        }
    )
    batch_summary = (
        None
        if is_pilot
        else {
            "total_genes": len(targets),
            "processed_genes": len(selected_targets),
            "overlap_warnings": sum(1 for r in boundary_rows if r["has_neighbor_overlap"]),
            "oligo_count": len(primer_rows),
            "plate_format": plate_fmt,
        }
    )

    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status="warning" if warnings else "ok",
        summary=(
            f"Designed allelic exchange knockout for {len(selected_targets)} target(s) in '{genome.id}' "
            f"({arm_len} bp arms into '{suicide_vec.id}')."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=built_constructs,
        tables=[
            _make_table("knockout_primers", "SOE / Gibson & Outer Screening Primers", list(primer_rows[0].keys()) if primer_rows else [], primer_rows),
            _make_table("screening_pcr", "WT vs Knockout Screening Bands", list(screening_rows[0].keys()) if screening_rows else [], screening_rows),
            _make_table("boundary_checks", "Neighboring ORF & Boundary Preservation Checks", list(boundary_rows[0].keys()) if boundary_rows else [], boundary_rows),
        ],
        plate_heatmap=plate_heatmap,
        gel_lanes=gel_lanes,
        artifacts=artifacts,
        pilot_report=pilot_report_payload,
        batch_summary=batch_summary,
        metrics={
            "mode": request.mode,
            "preview": preview,
            "targets_processed": len(selected_targets),
            "arm_length_bp": arm_len,
            "wt_band_bp": screening_rows[0]["wt_band_bp"] if screening_rows else None,
            "ko_band_bp": screening_rows[0]["ko_band_bp"] if screening_rows else None,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )

