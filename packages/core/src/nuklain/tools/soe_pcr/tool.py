"""2-to-8 fragment Overlap Extension PCR (`soe_pcr`) primer designer and Stage 1/2 simulator.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

from nuklain.history.dag import _compute_minimal_sequence_ops
from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.model import (
    AncestorRef,
    CircularInterval,
    CurrentState,
    Feature,
    HistoryNode,
    HistoryPatch,
    Primer,
    SequenceRecord,
    Strand,
    Structure3DRef,
    annotate_primer_tail_sites,
    chunk_sequence_80,
    compute_seq_sha256,
    project_interval_annotations,
    reverse_complement,
)
from nuklain.registry.recorder import BiologicalFailureError
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.digest.enzymes import VALID_DNA_CHARS
from nuklain.tools.digest.schema import TerminalEnd
from nuklain.tools.digest.tool import (
    helling_southern_rf,
    is_terminal_end_feature,
    resolve_ladder_sizes,
)
from nuklain.tools.primer_design.thermo import (
    PolymerasePreset,
    build_oligo_order_sheet,
    calc_end_stability,
    calc_hairpin,
    calc_heterodimer,
    calc_tm,
    compute_recommended_ta,
    evaluate_primer_thermo,
    is_self_complementary,
    load_polymerase_preset,
)
from nuklain.tools.soe_pcr.linkers import LinkerTagEntry, resolve_linker_or_tag
from nuklain.tools.soe_pcr.schema import (
    InputModel,
    OutputModel,
    SettingsModel,
    SoeFragmentSpec,
    SoeFrameCheck,
    SoeJunctionSpec,
    SoePrimerSpec,
    SoeStage1Amplicon,
)
from nuklain.tools.translate.codon_tables import get_genetic_code

_MANIFEST = load_tool_manifest(__file__)


@dataclass(frozen=True)
class _ExtractedPart:
    index: int
    id: str
    name: str
    seq: str
    features: tuple[Feature, ...]
    source_record: SequenceRecord | None
    origin_label: str
    linker_entry: LinkerTagEntry | None
    spacer_seq: str
    inserted_dna: str
    primers: tuple[Primer, ...] = ()
    structures_3d: tuple[Structure3DRef, ...] = ()


def _clean_dna(raw: str, label: str, *, allow_empty: bool = False) -> str:
    cleaned = "".join(raw.split()).upper().replace("U", "T")
    if not cleaned:
        if allow_empty:
            return ""
        raise ValueError(f"Sequence `{label}` must be non-empty.")
    invalid = sorted(set(cleaned) - VALID_DNA_CHARS)
    if invalid:
        raise ValueError(f"Sequence `{label}` contains invalid DNA character(s): {invalid}.")
    return cleaned


def _extract_sub_features(
    features: Sequence[Feature],
    *,
    start: int,
    sub_len: int,
    parent_len: int,
    parent_topology: str,
    strand: Strand,
) -> list[Feature]:
    kept: list[Feature] = []
    for feat in features:
        if is_terminal_end_feature(feat):
            continue
        iv = feat.to_interval()
        if parent_topology == "circular" and parent_len > 0:
            rot = iv.rotate(start, parent_len)
            if rot.spans_origin():
                continue
            ns, ne = rot.start, rot.end
        else:
            if iv.start < start or iv.end > start + sub_len:
                continue
            ns = iv.start - start
            ne = iv.end - start
        if ns < 0 or ne > sub_len:
            continue
        new_strand: Strand = feat.strand
        if strand == -1:
            flipped = CircularInterval(start=ns, end=ne, strand=feat.strand).flip(sub_len, "linear")
            ns, ne, new_strand = flipped.start, flipped.end, flipped.strand
        kept.append(feat.model_copy(deep=True, update={"start": ns, "end": ne, "strand": new_strand}))
    return kept


def _resolve_parts(
    specs: Sequence[SoeFragmentSpec],
    ctx: ActionContext,
) -> list[_ExtractedPart]:
    parts: list[_ExtractedPart] = []
    for idx, spec in enumerate(specs):
        rec: SequenceRecord | None = spec.record
        origin = ""
        if rec is not None:
            origin = f"memory:{rec.id}"
        elif spec.input_path is not None:
            resolved = resolve_tool_input_path(spec.input_path, ctx)
            rec = load_sequence(resolved)
            origin = str(resolved)
        elif spec.sequence is not None:
            origin = f"inline:frag_{idx + 1}"
        else:
            raise ValueError(f"Fragment at index {idx} must provide `record`, `input_path`, or `sequence`.")

        if rec is not None:
            if rec.molecule != "DNA":
                raise ValueError(f"Fragment `{rec.id}` must be DNA, got {rec.molecule!r}.")
            full_seq = _clean_dna(rec.sequence_str(), rec.id)
            topo = spec.topology or rec.topology
            pid = spec.id or rec.id
            pname = spec.name or rec.name or pid
        else:
            assert spec.sequence is not None
            full_seq = _clean_dna(spec.sequence, spec.id or f"frag_{idx + 1}")
            topo = spec.topology or "linear"
            pid = spec.id or f"frag_{idx + 1}"
            pname = spec.name or pid

        full_len = len(full_seq)
        s_idx = 0 if spec.start is None else spec.start
        e_idx = full_len if spec.end is None else spec.end
        iv = CircularInterval(start=s_idx, end=e_idx, strand=spec.strand)
        sub_seq = iv.extract(full_seq, topo, orient_by_strand=(spec.strand == -1), molecule="DNA")
        sub_len = len(sub_seq)
        if rec is not None:
            sub_feats, sub_primers, sub_structs = project_interval_annotations(
                rec,
                extract_start=s_idx,
                extract_len=sub_len,
                reverse_complemented=(spec.strand == -1),
                lead_offset=0,
                total_out_len=sub_len,
                out_topology="linear",
                include_partial=True,
            )
        else:
            sub_feats, sub_primers, sub_structs = [], [], []

        if spec.strip_stop_codon and len(sub_seq) >= 6 and sub_seq[-3:] in {"TAA", "TAG", "TGA"}:
            sub_seq = sub_seq[:-3]
            new_len = len(sub_seq)
            adjusted: list[Feature] = []
            for f in sub_feats:
                if f.end > new_len:
                    if f.start < new_len:
                        adjusted.append(f.model_copy(update={"end": new_len}))
                else:
                    adjusted.append(f)
            sub_feats = adjusted
            sub_primers = [p for p in sub_primers if p.end <= new_len]
            adj_structs: list[Structure3DRef] = []
            for sref in sub_structs:
                if sref.dna_end > new_len:
                    if sref.dna_start < new_len:
                        adj_structs.append(sref.model_copy(update={"dna_end": new_len}))
                else:
                    adj_structs.append(sref)
            sub_structs = adj_structs

        linker_entry: LinkerTagEntry | None = None
        if spec.linker_id:
            linker_entry = resolve_linker_or_tag(spec.linker_id, workspace_root=ctx.workspace_root)
        spacer_seq = _clean_dna(spec.spacer_seq, f"{pid}_spacer", allow_empty=True)
        inserted_dna = (linker_entry.dna_seq if linker_entry else "") + spacer_seq

        parts.append(
            _ExtractedPart(
                index=idx,
                id=pid,
                name=pname,
                seq=sub_seq,
                features=tuple(sub_feats),
                source_record=rec,
                origin_label=origin,
                linker_entry=linker_entry,
                spacer_seq=spacer_seq,
                inserted_dna=inserted_dna,
                primers=tuple(sub_primers),
                structures_3d=tuple(sub_structs),
            )
        )
    return parts


def _pick_binding_core(
    template_seq: str,
    *,
    is_forward: bool,
    tail_seq: str,
    settings: SettingsModel,
    preset: PolymerasePreset,
) -> tuple[str, float, float, float, bool, float, float, float, float]:
    """Select template-binding core length minimizing |Tm - target_tm| + hairpin/clamp penalties."""
    t_len = len(template_seq)
    min_k = min(settings.min_primer_len, t_len)
    max_k = min(settings.max_primer_len, t_len)
    best: tuple[tuple[float, float, int], str, float, float, float, bool, float, float, float, float] | None = None

    for k in range(min_k, max_k + 1):
        bind_seq = template_seq[:k] if is_forward else reverse_complement(template_seq[-k:])
        full_seq = tail_seq + bind_seq
        prof = evaluate_primer_thermo(
            full_seq,
            bind_seq,
            na_mm=preset.na_mm,
            mg_mm=preset.mg_mm,
            dntp_mm=preset.dntp_mm,
            primer_conc_nm=preset.primer_conc_nm,
            tm_method=settings.tm_method,
            salt_correction=settings.salt_correction,
        )
        pen = abs(prof.binding_tm - settings.target_tm)
        if prof.hairpin_tm > settings.max_hairpin_tm:
            pen += 12.0 + 2.0 * (prof.hairpin_tm - settings.max_hairpin_tm)
        if prof.homodimer_dg < settings.min_dimer_dg:
            pen += 10.0 + 2.0 * (settings.min_dimer_dg - prof.homodimer_dg)
        if settings.gc_clamp and not prof.gc_clamp:
            pen += 2.0
        key = (round(pen, 5), round(abs(prof.binding_tm - settings.target_tm), 5), k)
        cand = (
            key,
            bind_seq,
            prof.binding_tm,
            prof.full_tm,
            prof.gc_percent,
            prof.gc_clamp,
            prof.hairpin_tm,
            prof.hairpin_dg,
            prof.homodimer_dg,
            prof.end_stability_dg,
        )
        if best is None or cand[0] < best[0]:
            best = cand

    assert best is not None
    return best[1:]


def _design_junction_overlap(
    left_seq: str,
    inserted_dna: str,
    right_seq: str,
    settings: SettingsModel,
    preset: PolymerasePreset,
) -> tuple[str, str, str, float, float, float]:
    """Optimize junction overlap window and return `(rev_tail_for_left, fwd_tail_for_right, overlap_seq, overlap_tm, hp_tm, hp_dg)`."""
    # Window around junction: suffix of left + inserted linker/spacer + prefix of right
    max_half = settings.max_overlap_bp + len(inserted_dna) + 12
    l_edge = left_seq[-min(len(left_seq), max_half) :]
    r_edge = right_seq[: min(len(right_seq), max_half)]
    junc_window = l_edge + inserted_dna + r_edge
    l_len = len(l_edge)
    ins_len = len(inserted_dna)
    center = l_len + (ins_len // 2)

    min_w = min(settings.min_overlap_bp, len(junc_window))
    max_w = min(settings.max_overlap_bp, len(junc_window))
    best_choice: tuple[tuple[float, float, int], str, str, str, float, float, float] | None = None

    for w in range(min_w, max_w + 1):
        # Test symmetric placement and +/- 4 bp shifts around center to hit overlap Tm cleanly
        for shift in (0, -2, 2, -4, 4):
            s = center - (w // 2) + shift
            e = s + w
            if s < 0 or e > len(junc_window):
                continue
            # Ensure left fragment primer tail doesn't miss inserted_dna and right primer tail covers needed span
            if s > l_len + ins_len or e < l_len:
                continue
            ov_seq = junc_window[s:e]
            ov_tm = calc_tm(
                ov_seq,
                na_mm=preset.na_mm,
                mg_mm=preset.mg_mm,
                dntp_mm=preset.dntp_mm,
                primer_conc_nm=preset.primer_conc_nm,
                tm_method=settings.tm_method,
                salt_correction=settings.salt_correction,
            )
            hp = calc_hairpin(
                ov_seq,
                na_mm=preset.na_mm,
                mg_mm=preset.mg_mm,
                dntp_mm=preset.dntp_mm,
                primer_conc_nm=preset.primer_conc_nm,
            )
            pen = abs(ov_tm - settings.target_overlap_tm)
            if hp.tm > settings.max_hairpin_tm:
                pen += 15.0 + 2.0 * (hp.tm - settings.max_hairpin_tm)
            if is_self_complementary(ov_seq):
                pen += 25.0
            # Left fragment Stage 1 amplicon must extend up to `e` (`junc_window[l_len:e]`)
            rev_tail = reverse_complement(junc_window[l_len:e]) if e > l_len else ""
            # Right fragment Stage 1 amplicon must start at `s` (`junc_window[s : l_len + ins_len]`)
            fwd_tail = junc_window[s : l_len + ins_len] if s < l_len + ins_len else ""

            rank_key = (round(pen, 5), abs(shift) * 0.05, w)
            cand = (rank_key, rev_tail, fwd_tail, ov_seq, ov_tm, hp.tm, hp.dg_kcal)
            if best_choice is None or cand[0] < best_choice[0]:
                best_choice = cand

    if best_choice is None:
        # Fallback centered slice
        s = max(0, center - (min_w // 2))
        e = min(len(junc_window), s + min_w)
        ov_seq = junc_window[s:e]
        ov_tm = calc_tm(
            ov_seq,
            na_mm=preset.na_mm,
            mg_mm=preset.mg_mm,
            dntp_mm=preset.dntp_mm,
            primer_conc_nm=preset.primer_conc_nm,
            tm_method=settings.tm_method,
            salt_correction=settings.salt_correction,
        )
        hp = calc_hairpin(
            ov_seq,
            na_mm=preset.na_mm,
            mg_mm=preset.mg_mm,
            dntp_mm=preset.dntp_mm,
            primer_conc_nm=preset.primer_conc_nm,
        )
        rev_tail = reverse_complement(junc_window[l_len:e]) if e > l_len else ""
        fwd_tail = junc_window[s : l_len + ins_len] if s < l_len + ins_len else ""
        return rev_tail, fwd_tail, ov_seq, ov_tm, hp.tm, hp.dg_kcal

    return best_choice[1:]


def _next_op_id(existing: set[str]) -> str:
    idx = 1
    while f"op_{idx:04d}" in existing:
        idx += 1
    existing.add(f"op_{idx:04d}")
    return f"op_{idx:04d}"


def _build_soe_record(
    *,
    parts: Sequence[_ExtractedPart],
    assembled_seq: str,
    features: list[Feature],
    bound_primers: list[Primer],
    structures_3d: list[Structure3DRef],
    product_id: str,
    product_name: str,
    actor: Literal["user", "agent", "pipeline"],
    params: dict[str, Any],
) -> SequenceRecord:
    ancestors: dict[str, AncestorRef] = {}
    history: list[HistoryNode] = []
    used_ops: set[str] = set()
    parent_refs: list[str] = []

    for part in parts:
        rec = part.source_record
        if rec is None:
            sha = compute_seq_sha256(part.seq)
            ancestors.setdefault(
                sha,
                AncestorRef(
                    name=part.name,
                    topology="linear",
                    length=len(part.seq),
                    origin=part.origin_label,
                    seq=chunk_sequence_80(part.seq),
                ),
            )
            if sha not in parent_refs:
                parent_refs.append(sha)
            continue

        for k, anc in rec.ancestors.items():
            ancestors.setdefault(k, anc.model_copy(deep=True))
        sha = rec.current.sha256
        ancestors.setdefault(
            sha,
            AncestorRef(
                name=part.name,
                topology=rec.topology,
                length=rec.current.length,
                origin=part.origin_label,
                seq=list(rec.current.seq),
            ),
        )
        if not rec.history or rec.head_op is None:
            if sha not in parent_refs:
                parent_refs.append(sha)
            continue
        op_map = {n.op: _next_op_id(used_ops) for n in rec.history}
        for n in rec.history:
            history.append(
                n.model_copy(
                    deep=True,
                    update={
                        "op": op_map[n.op],
                        "parents": [op_map.get(p, p) for p in n.parents],
                        "timestamp_utc": None,
                    },
                )
            )
        mapped_head = op_map.get(rec.head_op, rec.head_op)
        if mapped_head not in parent_refs:
            parent_refs.append(mapped_head)

    p0_seq = parts[0].source_record.sequence_str() if parts[0].source_record else parts[0].seq
    seq_fwd, seq_rev = _compute_minimal_sequence_ops(p0_seq, assembled_seq)
    feat_adds: list[dict[str, Any]] = [
        {"feat_add": f.model_dump(mode="json", exclude_defaults=True, exclude_none=True)}
        for f in features
    ]
    feat_dels: list[dict[str, Any]] = [{"feat_del": f.id} for f in reversed(features)]
    head_op = _next_op_id(used_ops)
    history.append(
        HistoryNode(
            op=head_op,
            parents=parent_refs,
            tool="soe_pcr",
            actor=actor,
            timestamp_utc=None,
            params=params,
            patch=HistoryPatch(fwd=[*seq_fwd, *feat_adds], rev=[*feat_dels, *seq_rev]),
        )
    )

    return SequenceRecord(
        id=product_id,
        name=product_name,
        molecule="DNA",
        topology="linear",
        head_op=head_op,
        current=CurrentState(
            length=len(assembled_seq),
            sha256=compute_seq_sha256(assembled_seq),
            seq=chunk_sequence_80(assembled_seq),
            features=features,
            primers=bound_primers,
            structures_3d=structures_3d,
        ),
        ancestors=ancestors,
        history=history,
    )


def _check_cds_frames(
    assembled_seq: str,
    features: Sequence[Feature],
    genetic_code: int,
) -> tuple[list[SoeFrameCheck], bool]:
    table = get_genetic_code(genetic_code)
    checks: list[SoeFrameCheck] = []
    for feat in features:
        if feat.type.upper() != "CDS":
            continue
        iv = CircularInterval(start=feat.start, end=feat.end, strand=feat.strand)
        cds_seq = iv.extract(assembled_seq, "linear", orient_by_strand=True, molecule="DNA")
        mult3 = len(cds_seq) >= 3 and (len(cds_seq) % 3 == 0)
        n_codons = len(cds_seq) // 3
        codons = [cds_seq[i * 3 : (i + 1) * 3] for i in range(n_codons)]
        has_start = bool(codons) and table.is_start_codon(codons[0])
        has_stop = mult3 and bool(codons) and table.is_stop_codon(codons[-1])
        int_stops = 0
        aa_chars: list[str] = []
        for idx, cod in enumerate(codons):
            aa_chars.append(table.translate_codon(cod))
            if idx < n_codons - 1 and table.is_stop_codon(cod):
                int_stops += 1
        issues: list[str] = []
        if not mult3:
            issues.append(f"CDS `{feat.label or feat.id}` length {len(cds_seq)} nt is not a multiple of 3.")
        if not has_start:
            issues.append(f"CDS `{feat.label or feat.id}` does not start with a valid start codon.")
        if int_stops > 0:
            issues.append(f"CDS `{feat.label or feat.id}` contains {int_stops} internal stop codon(s).")
        if not has_stop:
            issues.append(f"CDS `{feat.label or feat.id}` lacks a terminal stop codon.")
        checks.append(
            SoeFrameCheck(
                feature_id=feat.id,
                label=feat.label or feat.id,
                start=feat.start,
                end=feat.end,
                strand=feat.strand,
                length_bp=len(cds_seq),
                multiple_of_three=mult3,
                has_start_codon=has_start,
                has_terminal_stop=has_stop,
                internal_stop_count=int_stops,
                protein_preview="".join(aa_chars)[:60],
                ok=(len(issues) == 0),
                issues=issues,
            )
        )
    return checks, all(c.ok for c in checks)


def execute(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> OutputModel:
    """Design chimeric SOE-PCR primers, simulate Stage 1 & Stage 2 assembly, and predict gel + protocol."""
    parts = _resolve_parts(inp.fragments, ctx)
    preset = load_polymerase_preset(settings.polymerase, workspace_root=ctx.workspace_root)
    outer_fwd_tail = _clean_dna(inp.outer_fwd_tail, "outer_fwd_tail", allow_empty=True)
    outer_rev_tail = _clean_dna(inp.outer_rev_tail, "outer_rev_tail", allow_empty=True)
    warnings: list[str] = []

    # 1. Design junction overlaps between adjacent fragments k and k+1
    n = len(parts)
    rev_tails: list[str] = [""] * n
    fwd_tails: list[str] = [""] * n
    fwd_tails[0] = outer_fwd_tail
    rev_tails[n - 1] = outer_rev_tail

    junction_meta: list[tuple[str, float, float, float]] = []
    for k in range(n - 1):
        rev_tail_k, fwd_tail_nxt, ov_seq, ov_tm, hp_tm, hp_dg = _design_junction_overlap(
            parts[k].seq,
            parts[k].inserted_dna,
            parts[k + 1].seq,
            settings,
            preset,
        )
        rev_tails[k] = rev_tail_k
        fwd_tails[k + 1] = fwd_tail_nxt
        junction_meta.append((ov_seq, ov_tm, hp_tm, hp_dg))
        if abs(ov_tm - settings.target_overlap_tm) > settings.overlap_tm_tolerance:
            warnings.append(
                f"Junction {k + 1} ({parts[k].id}->{parts[k + 1].id}) overlap Tm {ov_tm:.1f} C "
                f"differs from target {settings.target_overlap_tm:.1f} C by > {settings.overlap_tm_tolerance:.1f} C."
            )
        if hp_tm > settings.max_hairpin_tm:
            warnings.append(
                f"Junction {k + 1} overlap forms secondary hairpin (Tm={hp_tm:.1f} C > {settings.max_hairpin_tm:.1f} C)."
            )

    # 2. Pick template-binding cores for all 2N primers
    all_primers: list[SoePrimerSpec] = []
    per_frag_primers: list[tuple[SoePrimerSpec, SoePrimerSpec]] = []

    for idx, part in enumerate(parts):
        f_tail = fwd_tails[idx]
        r_tail = rev_tails[idx]
        f_bind, f_btm, f_ftm, f_gc, f_clamp, f_hptm, f_hpdg, f_homodg, f_enddg = _pick_binding_core(
            part.seq, is_forward=True, tail_seq=f_tail, settings=settings, preset=preset
        )
        r_bind, r_btm, r_ftm, r_gc, r_clamp, r_hptm, r_hpdg, r_homodg, r_enddg = _pick_binding_core(
            part.seq, is_forward=False, tail_seq=r_tail, settings=settings, preset=preset
        )
        f_seq = f_tail + f_bind
        r_seq = r_tail + r_bind
        f_role: Literal["outer_fwd", "overlap_fwd"] = "outer_fwd" if idx == 0 else "overlap_fwd"
        r_role: Literal["outer_rev", "overlap_rev"] = "outer_rev" if idx == n - 1 else "overlap_rev"
        f_tier = (
            f"Oligo length {len(f_seq)} nt > {settings.oligo_purification_threshold_nt} nt (PAGE/Ultramer tier)."
            if len(f_seq) > settings.oligo_purification_threshold_nt
            else None
        )
        r_tier = (
            f"Oligo length {len(r_seq)} nt > {settings.oligo_purification_threshold_nt} nt (PAGE/Ultramer tier)."
            if len(r_seq) > settings.oligo_purification_threshold_nt
            else None
        )
        p_fwd = SoePrimerSpec(
            fragment_index=idx,
            fragment_id=part.id,
            role=f_role,
            name=f"{part.id}_F{idx + 1}",
            sequence=f_seq,
            binding_sequence=f_bind,
            tail_sequence=f_tail,
            length=len(f_seq),
            binding_tm=round(f_btm, 2),
            full_tm=round(f_ftm, 2),
            gc_percent=round(f_gc, 2),
            gc_clamp=f_clamp,
            hairpin_tm=round(f_hptm, 2),
            hairpin_dg=round(f_hpdg, 2),
            homodimer_dg=round(f_homodg, 2),
            end_stability_dg=round(f_enddg, 2),
            order_tier_warning=f_tier,
        )
        p_rev = SoePrimerSpec(
            fragment_index=idx,
            fragment_id=part.id,
            role=r_role,
            name=f"{part.id}_R{idx + 1}",
            sequence=r_seq,
            binding_sequence=r_bind,
            tail_sequence=r_tail,
            length=len(r_seq),
            binding_tm=round(r_btm, 2),
            full_tm=round(r_ftm, 2),
            gc_percent=round(r_gc, 2),
            gc_clamp=r_clamp,
            hairpin_tm=round(r_hptm, 2),
            hairpin_dg=round(r_hpdg, 2),
            homodimer_dg=round(r_homodg, 2),
            end_stability_dg=round(r_enddg, 2),
            order_tier_warning=r_tier,
        )
        all_primers.extend([p_fwd, p_rev])
        per_frag_primers.append((p_fwd, p_rev))

    # 3. 2N cross-dimer QC (checking non-junction pairs + 3'-end priming on partner junctions)
    worst_dg = 0.0
    cross_issues: list[dict[str, Any]] = []
    for i in range(len(all_primers)):
        for j in range(i + 1, len(all_primers)):
            pi = all_primers[i]
            pj = all_primers[j]
            # Partner junction pair (R_k, F_{k+1}) shares an intentional 5'-tail overlap
            is_partner_overlap = (
                pi.role == "overlap_rev"
                and pj.role == "overlap_fwd"
                and pi.fragment_index + 1 == pj.fragment_index
            )
            if is_partner_overlap:
                # Screen only their 3' template-binding ends for unwanted 3' primer-dimer extension
                end_res = calc_end_stability(
                    pi.binding_sequence[-min(12, len(pi.binding_sequence)) :],
                    pj.binding_sequence[-min(12, len(pj.binding_sequence)) :],
                    na_mm=preset.na_mm,
                    mg_mm=preset.mg_mm,
                    dntp_mm=preset.dntp_mm,
                    primer_conc_nm=preset.primer_conc_nm,
                )
                if end_res.dg_kcal < settings.min_dimer_dg:
                    worst_dg = min(worst_dg, end_res.dg_kcal)
                    cross_issues.append(
                        {"primer_a": pi.name, "primer_b": pj.name, "dg_kcal": end_res.dg_kcal, "kind": "3prime_partner_dimer"}
                    )
                continue
            het = calc_heterodimer(
                pi.sequence,
                pj.sequence,
                na_mm=preset.na_mm,
                mg_mm=preset.mg_mm,
                dntp_mm=preset.dntp_mm,
                primer_conc_nm=preset.primer_conc_nm,
            )
            worst_dg = min(worst_dg, het.dg_kcal)
            if het.dg_kcal < settings.min_dimer_dg:
                cross_issues.append(
                    {"primer_a": pi.name, "primer_b": pj.name, "dg_kcal": het.dg_kcal, "tm": het.tm, "kind": "cross_dimer"}
                )
    if cross_issues:
        warnings.append(f"Detected {len(cross_issues)} 2N primer cross-dimer risk(s) below {settings.min_dimer_dg:.1f} kcal/mol.")

    # 4. In-silico Stage 1 amplification + Stage 2 overlap splicing
    ladder_name, ladder_sizes = resolve_ladder_sizes(settings.ladder)
    min_bp = min(100, min(ladder_sizes))
    max_bp = max(15000, max(ladder_sizes))

    stage1_list: list[SoeStage1Amplicon] = []
    stage1_seqs: list[str] = []
    for idx, part in enumerate(parts):
        pf, pr = per_frag_primers[idx]
        s1_seq = pf.tail_sequence + part.seq + reverse_complement(pr.tail_sequence)
        stage1_seqs.append(s1_seq)
        s1_rec = (
            SequenceRecord.from_sequence(s1_seq, id=f"{part.id}_stage1", topology="linear")
            if settings.include_stage1_records
            else None
        )
        stage1_list.append(
            SoeStage1Amplicon(
                fragment_index=idx,
                fragment_id=part.id,
                fwd_primer=pf.name,
                rev_primer=pr.name,
                length_bp=len(s1_seq),
                sequence=s1_seq,
                rf=helling_southern_rf(len(s1_seq), gel_percent=settings.gel_percent, min_bp=min_bp, max_bp=max_bp),
                record=s1_rec,
            )
        )

    # Splice Stage 1 amplicons across verified exact overlaps O_0..O_{N-2}
    spliced_pieces: list[str] = []
    for idx in range(n):
        cur_s1 = stage1_seqs[idx]
        if idx < n - 1:
            ov_seq = junction_meta[idx][0]
            if not cur_s1.endswith(ov_seq) or not stage1_seqs[idx + 1].startswith(ov_seq):
                raise BiologicalFailureError(
                    f"SOE-PCR Stage 2 overlap mismatch at junction {idx + 1} ({parts[idx].id} -> {parts[idx + 1].id})."
                )
            spliced_pieces.append(cur_s1[: len(cur_s1) - len(ov_seq)])
        else:
            spliced_pieces.append(cur_s1)
    assembled_seq = "".join(spliced_pieces)

    expected_seq = outer_fwd_tail
    part_starts: list[int] = []
    junction_specs: list[SoeJunctionSpec] = []
    cursor = len(outer_fwd_tail)
    for idx, part in enumerate(parts):
        part_starts.append(cursor)
        expected_seq += part.seq
        cursor += len(part.seq)
        if idx < n - 1:
            ov_seq, ov_tm, hp_tm, hp_dg = junction_meta[idx]
            j_start = cursor
            expected_seq += part.inserted_dna
            cursor += len(part.inserted_dna)
            frame_ok = (len(part.inserted_dna) % 3 == 0)
            if not frame_ok:
                warnings.append(
                    f"Junction {idx + 1} inserted spacer length ({len(part.inserted_dna)} bp) is not a multiple of 3."
                )
            junction_specs.append(
                SoeJunctionSpec(
                    junction_index=idx,
                    left_fragment_id=part.id,
                    right_fragment_id=parts[idx + 1].id,
                    linker_id=part.linker_entry.id if part.linker_entry else None,
                    spacer_seq=part.spacer_seq,
                    inserted_dna=part.inserted_dna,
                    overlap_seq=ov_seq,
                    overlap_bp=len(ov_seq),
                    overlap_tm=round(ov_tm, 2),
                    hairpin_tm=round(hp_tm, 2),
                    hairpin_dg=round(hp_dg, 2),
                    assembled_start=j_start,
                    assembled_end=cursor,
                    frame_ok=frame_ok,
                )
            )
    expected_seq += reverse_complement(outer_rev_tail)
    assert assembled_seq == expected_seq, "Stage 2 overlap splice verification mismatch."

    # 5. Remap features, internal primers, 3D structures & add linker/tail annotations
    remapped_features: list[Feature] = []
    remapped_internal_primers: list[Primer] = []
    remapped_structs: list[Structure3DRef] = []
    used_fids: set[str] = set()
    if settings.inherit_features:
        for idx, part in enumerate(parts):
            offset = part_starts[idx]
            for f in part.features:
                fid = f.id
                suffix = 2
                while fid in used_fids:
                    fid = f"{f.id}_{suffix}"
                    suffix += 1
                used_fids.add(fid)
                remapped_features.append(
                    f.model_copy(deep=True, update={"id": fid, "start": offset + f.start, "end": offset + f.end})
                )
            for p_int in part.primers:
                remapped_internal_primers.append(
                    p_int.model_copy(
                        deep=True,
                        update={"start": offset + p_int.start, "end": offset + p_int.end},
                    )
                )
            for s_ref in part.structures_3d:
                remapped_structs.append(
                    s_ref.model_copy(
                        deep=True,
                        update={"dna_start": offset + s_ref.dna_start, "dna_end": offset + s_ref.dna_end},
                    )
                )
            if part.linker_entry is not None and idx < n - 1:
                l_start = offset + len(part.seq)
                l_end = l_start + len(part.linker_entry.dna_seq)
                lid = f"linker_{idx + 1}_{part.linker_entry.id}"
                used_fids.add(lid)
                remapped_features.append(
                    Feature(
                        id=lid,
                        start=l_start,
                        end=l_end,
                        strand=1,
                        type="misc_feature",
                        label=part.linker_entry.label,
                        color="#94A3B8",
                        qualifiers={"linker_id": part.linker_entry.id, "protein_seq": part.linker_entry.protein_seq},
                    )
                )
        for tf in annotate_primer_tail_sites(
            assembled_seq,
            lead_tail_len=len(outer_fwd_tail),
            trail_tail_len=len(outer_rev_tail),
            workspace_root=ctx.workspace_root,
        ):
            if tf.id not in used_fids:
                used_fids.add(tf.id)
                remapped_features.append(tf)
    remapped_features.sort(key=lambda f: (f.start, f.end, f.type, f.id))
    remapped_structs.sort(key=lambda s: (s.dna_start, s.dna_end, s.source, s.chain, s.id))

    frame_checks: list[SoeFrameCheck] = []
    frame_ok_all = True
    if settings.check_frame:
        cds_feats = [f for f in remapped_features if f.type.upper() == "CDS"]
        # Merge adjacent +1 CDS features bridged seamlessly across a junction (e.g. N-domain + linker + C-domain)
        merged_cds_ids: set[str] = set()
        check_targets: list[Feature] = []
        j_by_start = {j.assembled_start: j for j in junction_specs}
        cds_by_start = {f.start: f for f in cds_feats if f.strand == 1}
        for f in cds_feats:
            if f.id in merged_cds_ids:
                continue
            if f.strand == 1 and f.end in j_by_start:
                chain = [f]
                cur_end = f.end
                while cur_end in j_by_start:
                    j_cur = j_by_start[cur_end]
                    nxt = cds_by_start.get(j_cur.assembled_end)
                    if nxt is None or nxt.id in merged_cds_ids:
                        break
                    chain.append(nxt)
                    cur_end = nxt.end
                if len(chain) > 1:
                    for item in chain:
                        merged_cds_ids.add(item.id)
                    labels = "+".join(item.label or item.id for item in chain)
                    check_targets.append(
                        Feature(
                            id=f"fused_{chain[0].id}_{chain[-1].id}",
                            start=chain[0].start,
                            end=chain[-1].end,
                            strand=1,
                            type="CDS",
                            label=labels,
                        )
                    )
                    continue
            check_targets.append(f)

        frame_checks, frame_ok_all = _check_cds_frames(assembled_seq, check_targets, settings.genetic_code)
        for j_spec in junction_specs:
            if not j_spec.frame_ok:
                frame_ok_all = False
        if not frame_ok_all:
            for fc in frame_checks:
                if not fc.ok:
                    warnings.extend(fc.issues)

    outer_f = per_frag_primers[0][0]
    outer_r = per_frag_primers[-1][1]
    bound_primers = [
        Primer(
            id="soe_outer_F1",
            name=outer_f.name,
            sequence=outer_f.sequence,
            start=0,
            end=outer_f.length,
            strand=1,
            tail_len=len(outer_f.tail_sequence),
            tm=outer_f.binding_tm,
        ),
        Primer(
            id=f"soe_outer_R{n}",
            name=outer_r.name,
            sequence=outer_r.sequence,
            start=len(assembled_seq) - outer_r.length,
            end=len(assembled_seq),
            strand=-1,
            tail_len=len(outer_r.tail_sequence),
            tm=outer_r.binding_tm,
        ),
    ]

    end_type: Literal["3prime", "blunt"] = "3prime" if preset.adds_3prime_a else "blunt"
    end_seq = "A" if preset.adds_3prime_a else ""
    left_end = TerminalEnd(overhang_type=end_type, overhang_seq=end_seq, phosphorylated=settings.phosphorylate_primers, enzyme=None)
    right_end = TerminalEnd(overhang_type=end_type, overhang_seq=end_seq, phosphorylated=settings.phosphorylate_primers, enzyme=None)

    ta_stage1 = compute_recommended_ta(
        min(p.binding_tm for p in all_primers),
        max(p.binding_tm for p in all_primers),
        preset,
        dmso_pct=settings.dmso_pct,
    )
    ta_stage2 = compute_recommended_ta(
        outer_f.binding_tm,
        outer_r.binding_tm,
        preset,
        dmso_pct=settings.dmso_pct,
    )

    max_s1_bp = max(s.length_bp for s in stage1_list)
    total_bp = len(assembled_seq)
    ext_s1_sec = max(10, math.ceil(max_s1_bp / 1000.0 * preset.extension_sec_per_kb))
    ext_s2_sec = max(15, math.ceil(total_bp / 1000.0 * preset.extension_sec_per_kb))
    overlap_anneal_c = round(
        max(45.0, min(72.0, min((j.overlap_tm for j in junction_specs), default=60.0) - settings.dmso_pct * 0.6)),
        1,
    )

    thermocycler = [
        {"stage": "Stage 1 (Fragment PCR)", "step": "Initial Denaturation", "temp_c": preset.denat_temp_c, "duration_sec": preset.initial_denat_sec, "cycles": 1},
        {"stage": "Stage 1 (Fragment PCR)", "step": "Denaturation", "temp_c": preset.denat_temp_c, "duration_sec": preset.cycle_denat_sec, "cycles": settings.cycles_stage1},
        {"stage": "Stage 1 (Fragment PCR)", "step": "Annealing", "temp_c": ta_stage1, "duration_sec": 20, "cycles": settings.cycles_stage1},
        {"stage": "Stage 1 (Fragment PCR)", "step": "Extension", "temp_c": preset.extension_temp_c, "duration_sec": ext_s1_sec, "cycles": settings.cycles_stage1},
        {"stage": "Stage 2A (Overlap Extension, no outer primers)", "step": "Denaturation", "temp_c": preset.denat_temp_c, "duration_sec": preset.cycle_denat_sec, "cycles": settings.cycles_stage2_overlap},
        {"stage": "Stage 2A (Overlap Extension, no outer primers)", "step": "Overlap Annealing", "temp_c": overlap_anneal_c, "duration_sec": 30, "cycles": settings.cycles_stage2_overlap},
        {"stage": "Stage 2A (Overlap Extension, no outer primers)", "step": "Extension", "temp_c": preset.extension_temp_c, "duration_sec": ext_s2_sec, "cycles": settings.cycles_stage2_overlap},
        {"stage": "Stage 2B (Outer Primer Amplification)", "step": "Denaturation", "temp_c": preset.denat_temp_c, "duration_sec": preset.cycle_denat_sec, "cycles": settings.cycles_stage2_amp},
        {"stage": "Stage 2B (Outer Primer Amplification)", "step": "Outer Annealing", "temp_c": ta_stage2, "duration_sec": 20, "cycles": settings.cycles_stage2_amp},
        {"stage": "Stage 2B (Outer Primer Amplification)", "step": "Extension", "temp_c": preset.extension_temp_c, "duration_sec": ext_s2_sec, "cycles": settings.cycles_stage2_amp},
        {"stage": "Stage 2B (Outer Primer Amplification)", "step": "Final Extension", "temp_c": preset.extension_temp_c, "duration_sec": int(round(preset.final_extension_min * 60)), "cycles": 1},
    ]

    combined_primers = [*bound_primers]
    seen_p_sigs = {(p.sequence, p.start, p.end, p.strand) for p in combined_primers}
    seen_p_ids = {p.id for p in combined_primers}
    for p_int in remapped_internal_primers:
        sig = (p_int.sequence, p_int.start, p_int.end, p_int.strand)
        if sig in seen_p_sigs:
            continue
        seen_p_sigs.add(sig)
        pid = p_int.id if p_int.id not in seen_p_ids else f"{p_int.id}_int"
        seen_p_ids.add(pid)
        combined_primers.append(p_int.model_copy(update={"id": pid}) if pid != p_int.id else p_int)
    combined_primers.sort(key=lambda p: (p.start, p.end, p.strand, p.name, p.id))

    product_id = inp.product_id or f"soe_{'_'.join(p.id for p in parts[:3])}"
    product_name = inp.product_name or f"SOE-PCR ({' + '.join(p.id for p in parts)})"
    record = _build_soe_record(
        parts=parts,
        assembled_seq=assembled_seq,
        features=remapped_features,
        bound_primers=combined_primers,
        structures_3d=remapped_structs,
        product_id=product_id,
        product_name=product_name,
        actor=inp.actor,
        params={
            "fragment_count": n,
            "fragments": [p.id for p in parts],
            "polymerase": preset.name,
            "recommended_ta_stage1_c": ta_stage1,
            "recommended_ta_stage2_c": ta_stage2,
            "dmso_pct": settings.dmso_pct,
            "extension_time_sec": ext_s2_sec,
            "left_end": left_end.model_dump(mode="json"),
            "right_end": right_end.model_dump(mode="json"),
        },
    )

    # Gel lanes: Ladder + Stage 1 fragments + Stage 2 spliced product
    max_lad = max(ladder_sizes, default=1)
    gel_lanes: list[dict[str, Any]] = [
        {
            "name": f"Ladder ({ladder_name})",
            "is_ladder": True,
            "bands": [
                {
                    "size_bp": bp,
                    "relative_mobility": helling_southern_rf(bp, gel_percent=settings.gel_percent, min_bp=min_bp, max_bp=max_bp),
                    "intensity": round(max(0.25, min(1.0, bp / max(1, max_lad))), 4),
                    "label": f"{bp} bp",
                }
                for bp in sorted(ladder_sizes, reverse=True)
            ],
        }
    ]
    gel_bands: list[dict[str, Any]] = []
    for s1 in stage1_list:
        gel_lanes.append(
            {
                "name": f"Stage 1: {s1.fragment_id}",
                "is_ladder": False,
                "bands": [
                    {
                        "size_bp": s1.length_bp,
                        "relative_mobility": s1.rf,
                        "intensity": 0.85,
                        "label": f"{s1.fragment_id} ({s1.length_bp} bp)",
                    }
                ],
            }
        )
        gel_bands.append({"lane": f"Stage 1: {s1.fragment_id}", "size_bp": s1.length_bp, "rf": s1.rf})

    s2_rf = helling_southern_rf(total_bp, gel_percent=settings.gel_percent, min_bp=min_bp, max_bp=max_bp)
    gel_lanes.append(
        {
            "name": f"Stage 2: {product_id} (Spliced)",
            "is_ladder": False,
            "bands": [
                {
                    "size_bp": total_bp,
                    "relative_mobility": s2_rf,
                    "intensity": 1.0,
                    "label": f"{product_id} ({total_bp} bp)",
                }
            ],
        }
    )
    gel_bands.append({"lane": f"Stage 2: {product_id}", "size_bp": total_bp, "rf": s2_rf})

    # Vendor oligo order sheet
    oligo_inputs = [
        {
            "name": p.name,
            "sequence": p.sequence,
            "notes": f"SOE {p.role} on {p.fragment_id} (bind Tm={p.binding_tm:.1f} C)",
        }
        for p in all_primers
    ]
    delim = "," if inp.order_sheet_path and inp.order_sheet_path.suffix.lower() == ".csv" else "\t"
    order_rows, order_tsv = build_oligo_order_sheet(
        oligo_inputs,
        vendor=inp.order_vendor,
        purification_threshold_nt=settings.oligo_purification_threshold_nt,
        phosphorylated=settings.phosphorylate_primers,
        delimiter=delim,
    )

    saved_path: Path | None = None
    if inp.output_path is not None:
        saved_path = save_sequence(record, resolve_tool_output_path(inp.output_path, ctx))
    saved_order_path: Path | None = None
    if inp.order_sheet_path is not None:
        dst_ord = resolve_tool_output_path(inp.order_sheet_path, ctx)
        dst_ord.parent.mkdir(parents=True, exist_ok=True)
        dst_ord.write_text(order_tsv, encoding="utf-8", newline="\n")
        saved_order_path = dst_ord

    return OutputModel(
        record=record,
        length_bp=total_bp,
        fragment_count=n,
        polymerase=preset.name,
        recommended_ta_stage1_c=ta_stage1,
        recommended_ta_stage2_c=ta_stage2,
        primers=all_primers,
        outer_fwd_primer=outer_f,
        outer_rev_primer=outer_r,
        junctions=junction_specs,
        stage1_amplicons=stage1_list,
        cross_dimer_worst_dg=round(worst_dg, 2),
        cross_dimer_issues=cross_issues,
        frame_checks=frame_checks,
        frame_check_passed=frame_ok_all,
        gel_percent=settings.gel_percent,
        ladder=ladder_name,
        gel_bands=gel_bands,
        gel_lanes=gel_lanes,
        thermocycler_program=thermocycler,
        oligo_order_rows=order_rows,
        oligo_order_tsv=order_tsv,
        order_sheet_path=saved_order_path,
        output_path=saved_path,
        warnings=list(dict.fromkeys(warnings)),
    )


SPEC: ActionSpec[InputModel, SettingsModel, OutputModel] = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
