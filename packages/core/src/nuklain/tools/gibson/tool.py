# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Gibson & terminal-homology DNA assembly tool implementation."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

from nuklain.history.dag import _compute_minimal_sequence_ops
from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.model.intervals import CircularInterval, Strand, Topology, reverse_complement
from nuklain.model.sequence import (
    AncestorRef,
    CurrentState,
    Feature,
    HistoryNode,
    HistoryPatch,
    Primer,
    SequenceRecord,
    chunk_sequence_80,
    compute_seq_sha256,
)
from nuklain.registry.recorder import BiologicalFailureError
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.tools._common import load_tool_manifest, resolve_tool_input_path
from nuklain.tools.digest.enzymes import VALID_DNA_CHARS
from nuklain.tools.digest.tool import is_terminal_end_feature
from nuklain.tools.gibson.schema import (
    ActorType,
    GibsonFragmentPlacement,
    GibsonFragmentSpec,
    GibsonFrameCheck,
    GibsonJunctionInfo,
    GibsonPrimerPair,
    InputModel,
    OutputModel,
    SettingsModel,
)
from nuklain.tools.primer_design.thermo import (
    PolymerasePreset,
    calc_hairpin,
    calc_heterodimer,
    calc_tm,
    evaluate_primer_thermo,
    load_polymerase_preset,
)
from nuklain.tools.translate.codon_tables import get_genetic_code

_MAX_GRAPH_SOLUTIONS = 2048


@dataclass(frozen=True)
class _NormalizedFragment:
    """Normalized internal representation of one input DNA fragment."""

    index: int
    id: str
    name: str
    seq: str
    topology: Topology
    features: tuple[Feature, ...]
    record: SequenceRecord | None
    origin: str
    part_kind: Literal["dsdna", "pcr", "gblock", "ssdna_oligo"] = "dsdna"


@dataclass(frozen=True)
class _AssemblyCandidate:
    """Candidate directed overlap path or cycle through all input fragments."""

    order: tuple[int, ...]
    orientations: tuple[Literal[1, -1], ...]
    junction_overlaps: tuple[int, ...]
    total_len: int

    def sort_key(self) -> tuple[Any, ...]:
        flip_count = sum(1 for ori in self.orientations if ori == -1)
        flips_bool = tuple(ori == -1 for ori in self.orientations)
        min_ov = min(self.junction_overlaps) if self.junction_overlaps else 0
        return (
            -sum(self.junction_overlaps),
            -min_ov,
            flip_count,
            flips_bool,
            self.order,
        )


def _validate_dna_sequence(seq: str, label: str) -> str:
    """Uppercase and validate DNA characters for Gibson assembly."""
    normalized = seq.strip().upper()
    if not normalized:
        raise ValueError(f"Fragment '{label}' has an empty sequence.")
    bad = sorted(set(normalized) - VALID_DNA_CHARS)
    if bad:
        raise ValueError(f"Fragment '{label}' contains non-DNA characters: {', '.join(bad)}.")
    return normalized


def _normalize_fragments(input_data: InputModel, ctx: ActionContext) -> list[_NormalizedFragment]:
    """Collect and validate all fragment inputs from specs, records, paths, or raw strings."""
    specs: list[GibsonFragmentSpec] = list(input_data.fragments)
    for rec in input_data.records:
        specs.append(GibsonFragmentSpec.model_validate(rec))
    for path in input_data.input_paths:
        specs.append(GibsonFragmentSpec(input_path=path))
    for raw_seq in input_data.sequences:
        specs.append(GibsonFragmentSpec(sequence=raw_seq))

    if len(specs) < 2:
        raise ValueError(f"Gibson assembly requires at least 2 fragments; got {len(specs)}.")

    fragments: list[_NormalizedFragment] = []
    for idx, spec in enumerate(specs):
        default_id = f"fragment_{idx + 1}"
        if spec.input_path is not None:
            resolved = resolve_tool_input_path(spec.input_path, ctx.workspace_root)
            rec = load_sequence(resolved)
            if rec.molecule != "DNA":
                raise ValueError(f"Fragment '{rec.id}' must be DNA, got molecule='{rec.molecule}'.")
            frag_id = spec.id or rec.id
            frag_name = spec.name or rec.name or frag_id
            seq = _validate_dna_sequence(rec.sequence_str(), frag_id)
            features = tuple(f for f in rec.current.features if not is_terminal_end_feature(f))
            fragments.append(
                _NormalizedFragment(
                    index=idx,
                    id=frag_id,
                    name=frag_name,
                    seq=seq,
                    topology=rec.topology,
                    features=features,
                    record=rec,
                    origin=str(resolved),
                    part_kind=spec.part_kind,
                )
            )
        elif spec.record is not None:
            rec = spec.record
            if rec.molecule != "DNA":
                raise ValueError(f"Fragment '{rec.id}' must be DNA, got molecule='{rec.molecule}'.")
            frag_id = spec.id or rec.id
            frag_name = spec.name or rec.name or frag_id
            seq = _validate_dna_sequence(rec.sequence_str(), frag_id)
            features = tuple(f for f in rec.current.features if not is_terminal_end_feature(f))
            fragments.append(
                _NormalizedFragment(
                    index=idx,
                    id=frag_id,
                    name=frag_name,
                    seq=seq,
                    topology=rec.topology,
                    features=features,
                    record=rec,
                    origin=f"memory:{rec.id}",
                    part_kind=spec.part_kind,
                )
            )
        elif spec.sequence is not None:
            if spec.molecule != "DNA":
                raise ValueError(f"Fragment '{spec.id or default_id}' must be DNA, got '{spec.molecule}'.")
            frag_id = spec.id or default_id
            frag_name = spec.name or frag_id
            seq = _validate_dna_sequence(spec.sequence, frag_id)
            features = tuple(f for f in spec.features if not is_terminal_end_feature(f))
            fragments.append(
                _NormalizedFragment(
                    index=idx,
                    id=frag_id,
                    name=frag_name,
                    seq=seq,
                    topology=spec.topology,
                    features=features,
                    record=None,
                    origin=f"memory:{frag_id}",
                    part_kind=spec.part_kind,
                )
            )
        else:
            raise ValueError(f"Fragment at index {idx} must provide record, input_path, or sequence.")

    return fragments


def _find_max_exact_overlap(
    left_seq: str,
    right_seq: str,
    min_overlap_bp: int,
    max_overlap_bp: int,
) -> int:
    """Return the longest exact suffix(left_seq) == prefix(right_seq) length, or 0."""
    upper = min(max_overlap_bp, len(left_seq) - 1, len(right_seq) - 1)
    if upper < min_overlap_bp:
        return 0
    for k in range(upper, min_overlap_bp - 1, -1):
        if left_seq.endswith(right_seq[:k]):
            return k
    return 0


def _solve_overlap_graph(
    fragments: Sequence[_NormalizedFragment],
    settings: SettingsModel,
) -> tuple[_AssemblyCandidate | None, int]:
    """Find the highest-overlap Hamiltonian cycle or path through all fragments."""
    n = len(fragments)
    orientations_allowed: tuple[Literal[1, -1], ...] = (1, -1) if settings.allow_flip else (1,)
    oriented_seqs: dict[tuple[int, Literal[1, -1]], str] = {}
    for frag in fragments:
        oriented_seqs[(frag.index, 1)] = frag.seq
        if settings.allow_flip:
            oriented_seqs[(frag.index, -1)] = reverse_complement(frag.seq)

    max_frag_len = max(len(frag.seq) for frag in fragments)
    adjacency: dict[tuple[int, Literal[1, -1]], list[tuple[tuple[int, Literal[1, -1]], int]]] = {}
    for i in range(n):
        for ori_i in orientations_allowed:
            edges: list[tuple[tuple[int, Literal[1, -1]], int]] = []
            seq_i = oriented_seqs[(i, ori_i)]
            for j in range(n):
                if i == j:
                    continue
                for ori_j in orientations_allowed:
                    k = _find_max_exact_overlap(
                        seq_i,
                        oriented_seqs[(j, ori_j)],
                        settings.min_overlap_bp,
                        settings.max_overlap_bp,
                    )
                    if k > 0:
                        edges.append(((j, ori_j), k))
            edges.sort(key=lambda item: (-item[1], item[0][1] == -1, item[0][0]))
            adjacency[(i, ori_i)] = edges

    solutions: list[_AssemblyCandidate] = []
    full_mask = (1 << n) - 1

    def _dfs_cycle(
        start_node: tuple[int, Literal[1, -1]],
        current: tuple[int, Literal[1, -1]],
        visited_mask: int,
        order: list[int],
        oris: list[Literal[1, -1]],
        overlaps: list[int],
    ) -> None:
        if len(solutions) >= _MAX_GRAPH_SOLUTIONS:
            return
        if visited_mask == full_mask:
            for nxt, k in adjacency[current]:
                if nxt == start_node:
                    cand_overlaps = tuple([*overlaps, k])
                    total_len = sum(len(fragments[idx].seq) - ov for idx, ov in zip(order, cand_overlaps, strict=True))
                    if total_len > 0 and total_len >= max_frag_len:
                        solutions.append(
                            _AssemblyCandidate(
                                order=tuple(order),
                                orientations=tuple(oris),
                                junction_overlaps=cand_overlaps,
                                total_len=total_len,
                            )
                        )
                    return
            return

        for nxt, k in adjacency[current]:
            nxt_idx, _ = nxt
            bit = 1 << nxt_idx
            if visited_mask & bit:
                continue
            order.append(nxt_idx)
            oris.append(nxt[1])
            overlaps.append(k)
            _dfs_cycle(start_node, nxt, visited_mask | bit, order, oris, overlaps)
            overlaps.pop()
            oris.pop()
            order.pop()

    def _dfs_path(
        current: tuple[int, Literal[1, -1]],
        visited_mask: int,
        order: list[int],
        oris: list[Literal[1, -1]],
        overlaps: list[int],
    ) -> None:
        if len(solutions) >= _MAX_GRAPH_SOLUTIONS:
            return
        if visited_mask == full_mask:
            total_len = sum(len(fragments[idx].seq) - ov for idx, ov in zip(order[:-1], overlaps, strict=True))
            total_len += len(fragments[order[-1]].seq)
            if total_len > 0 and total_len >= max_frag_len:
                solutions.append(
                    _AssemblyCandidate(
                        order=tuple(order),
                        orientations=tuple(oris),
                        junction_overlaps=tuple(overlaps),
                        total_len=total_len,
                    )
                )
            return

        for nxt, k in adjacency[current]:
            nxt_idx, _ = nxt
            bit = 1 << nxt_idx
            if visited_mask & bit:
                continue
            order.append(nxt_idx)
            oris.append(nxt[1])
            overlaps.append(k)
            _dfs_path(nxt, visited_mask | bit, order, oris, overlaps)
            overlaps.pop()
            oris.pop()
            order.pop()

    if settings.circular_output:
        for start_ori in orientations_allowed:
            start_node = (0, start_ori)
            _dfs_cycle(start_node, start_node, 1, [0], [start_ori], [])
    else:
        for start_idx in range(n):
            for start_ori in orientations_allowed:
                start_node = (start_idx, start_ori)
                _dfs_path(start_node, 1 << start_idx, [start_idx], [start_ori], [])

    if not solutions:
        return None, 0

    def _twin_key(cand: _AssemblyCandidate) -> tuple[Any, ...]:
        fwd = tuple(zip(cand.order, cand.orientations, strict=True))
        if settings.circular_output:
            rev = ((cand.order[0], -cand.orientations[0]),) + tuple(
                (idx, -ori) for idx, ori in zip(reversed(cand.order[1:]), reversed(cand.orientations[1:]), strict=True)
            )
            rev_ovs = tuple(reversed(cand.junction_overlaps))
        else:
            rev = tuple((idx, -ori) for idx, ori in zip(reversed(cand.order), reversed(cand.orientations), strict=True))
            rev_ovs = tuple(reversed(cand.junction_overlaps))
        a = (fwd, cand.junction_overlaps)
        b = (rev, rev_ovs)
        return a if a <= b else b

    solutions.sort(key=lambda c: c.sort_key())
    unique_solutions: list[_AssemblyCandidate] = []
    seen_twins: set[tuple[Any, ...]] = set()
    for cand in solutions:
        key = _twin_key(cand)
        if key not in seen_twins:
            seen_twins.add(key)
            unique_solutions.append(cand)

    return unique_solutions[0], len(unique_solutions)


def _linearize_features_for_fragment(feat: Feature, seq_len: int, orig_topology: Topology) -> list[Feature]:
    """Normalize a fragment's feature onto linear coordinates [0, seq_len)."""
    if feat.start == feat.end:
        return []
    if feat.start < feat.end:
        if feat.end > seq_len:
            return []
        return [feat.model_copy(deep=True)]
    if orig_topology != "circular":
        return []
    base_qualifiers = dict(feat.qualifiers)
    parent_key = str(base_qualifiers.get("nkl_split_parent_id", feat.id))
    right_qual = {**base_qualifiers, "nkl_split_parent_id": parent_key}
    left_qual = {**base_qualifiers, "nkl_split_parent_id": parent_key}
    parts: list[Feature] = []
    if feat.start < seq_len:
        parts.append(
            feat.model_copy(
                update={
                    "id": f"{feat.id}__wrap_r",
                    "start": feat.start,
                    "end": seq_len,
                    "qualifiers": right_qual,
                },
                deep=True,
            )
        )
    if feat.end > 0:
        parts.append(
            feat.model_copy(
                update={
                    "id": f"{feat.id}__wrap_l",
                    "start": 0,
                    "end": min(feat.end, seq_len),
                    "qualifiers": left_qual,
                },
                deep=True,
            )
        )
    return parts


def _map_interval(start: int, end: int, cursor: int, total_len: int, topology: Topology) -> tuple[int, int]:
    """Shift a linear interval [start, end) by cursor onto linear or circular coordinates."""
    span = end - start
    if topology == "linear":
        return cursor + start, cursor + end
    if span >= total_len:
        return 0, total_len
    mapped_start = (cursor + start) % total_len
    if mapped_start + span <= total_len:
        return mapped_start, mapped_start + span
    return mapped_start, (mapped_start + span) % total_len


def _merge_split_features(features: list[Feature], total_len: int, topology: Topology) -> list[Feature]:
    """Rejoin contiguous split feature segments created by origin wrapping or linearization."""
    if not features:
        return []
    by_parent: dict[str, list[Feature]] = {}
    passthrough: list[Feature] = []
    for feat in features:
        parent_id = feat.qualifiers.get("nkl_split_parent_id")
        if isinstance(parent_id, str) and parent_id:
            by_parent.setdefault(parent_id, []).append(feat)
        else:
            passthrough.append(feat)

    merged: list[Feature] = list(passthrough)
    for parent_id, parts in by_parent.items():
        if len(parts) != 2:
            merged.extend(parts)
            continue
        f1, f2 = parts[0], parts[1]
        if f1.strand != f2.strand or f1.type != f2.type:
            merged.extend(parts)
            continue
        new_start: int | None = None
        new_end: int | None = None
        if f1.end == f2.start:
            new_start, new_end = f1.start, f2.end
        elif f2.end == f1.start:
            new_start, new_end = f2.start, f1.end
        elif topology == "circular" and f1.end == total_len and f2.start == 0:
            new_start, new_end = f1.start, f2.end
        elif topology == "circular" and f2.end == total_len and f1.start == 0:
            new_start, new_end = f2.start, f1.end
        if new_start is None or new_end is None:
            merged.extend(parts)
            continue
        qualifiers = dict(f1.qualifiers)
        qualifiers.pop("nkl_split_parent_id", None)
        merged.append(
            f1.model_copy(
                update={
                    "id": parent_id,
                    "start": new_start,
                    "end": new_end,
                    "qualifiers": qualifiers,
                },
                deep=True,
            )
        )
    return merged


def _remap_and_deduplicate_features(
    fragments: Sequence[_NormalizedFragment],
    order: Sequence[int],
    orientations: Sequence[Literal[1, -1]],
    cursors: Sequence[int],
    total_len: int,
    topology: Topology,
) -> list[Feature]:
    """Remap non-terminal features onto the assembled construct and deduplicate overlaps."""
    raw_mapped: list[Feature] = []
    for frag_idx, ori, cursor in zip(order, orientations, cursors, strict=True):
        frag = fragments[frag_idx]
        frag_len = len(frag.seq)
        for orig_feat in frag.features:
            for lin_feat in _linearize_features_for_fragment(orig_feat, frag_len, frag.topology):
                interval = CircularInterval(start=lin_feat.start, end=lin_feat.end, strand=lin_feat.strand)
                if ori == -1:
                    interval = interval.flip(frag_len, "linear")
                mapped_start, mapped_end = _map_interval(interval.start, interval.end, cursor, total_len, topology)
                qualifiers = dict(lin_feat.qualifiers)
                if "nkl_source_fragment" not in qualifiers:
                    qualifiers["nkl_source_fragment"] = frag.id
                raw_mapped.append(
                    lin_feat.model_copy(
                        update={
                            "start": mapped_start,
                            "end": mapped_end,
                            "strand": interval.strand,
                            "qualifiers": qualifiers,
                        },
                        deep=True,
                    )
                )

    merged = _merge_split_features(raw_mapped, total_len, topology)

    deduped: list[Feature] = []
    seen_coords: set[tuple[int, int, Strand, str, str]] = set()
    seen_ids: set[str] = set()
    for feat in merged:
        coord_key = (feat.start, feat.end, feat.strand, feat.type, feat.label)
        if coord_key in seen_coords:
            continue
        seen_coords.add(coord_key)
        feat_id = feat.id
        if feat_id in seen_ids:
            suffix = 2
            while f"{feat_id}__{suffix}" in seen_ids:
                suffix += 1
            feat_id = f"{feat_id}__{suffix}"
            feat = feat.model_copy(update={"id": feat_id})
        seen_ids.add(feat_id)
        deduped.append(feat)

    deduped.sort(key=lambda f: (f.start, f.end, f.strand, f.type, f.id))
    return deduped


def _pick_terminal_binding_primer(
    template_seq: str,
    tail_seq: str,
    *,
    is_forward: bool,
    settings: SettingsModel,
    preset: PolymerasePreset,
) -> tuple[str, float, float, float, float | None]:
    """Choose the binding core length minimizing |Tm - target_tm| for a fragment end."""
    frag_len = len(template_seq)
    min_len = min(settings.min_primer_len, frag_len)
    max_len = min(settings.max_primer_len, frag_len)
    best_choice: tuple[tuple[float, float, int], str, float, float, float, float | None] | None = None

    for bind_len in range(min_len, max_len + 1):
        binding_seq = template_seq[:bind_len] if is_forward else reverse_complement(template_seq[-bind_len:])
        full_seq = tail_seq + binding_seq
        profile = evaluate_primer_thermo(
            full_seq,
            binding_seq,
            na_mm=preset.na_mm,
            mg_mm=preset.mg_mm,
            dntp_mm=preset.dntp_mm,
            primer_conc_nm=preset.primer_conc_nm,
            tm_method=settings.tm_method,
            salt_correction=settings.salt_correction,
        )
        tm_diff = abs(profile.binding_tm - settings.target_tm)
        hairpin_pen = max(0.0, (profile.hairpin_tm - (settings.target_tm - 5.0))) if profile.hairpin_tm else 0.0
        rank_key = (round(tm_diff, 4), round(hairpin_pen, 4), bind_len)
        candidate = (
            rank_key,
            binding_seq,
            round(profile.binding_tm, 2),
            round(profile.full_tm, 2),
            round(profile.gc_percent, 2),
            round(profile.hairpin_tm, 2) if profile.hairpin_tm is not None else None,
        )
        if best_choice is None or candidate[0] < best_choice[0]:
            best_choice = candidate

    assert best_choice is not None
    return best_choice[1], best_choice[2], best_choice[3], best_choice[4], best_choice[5]


def _design_gibson_primers(
    oriented_seqs: Sequence[str],
    placed_ids: Sequence[str],
    order: Sequence[int],
    cursors: Sequence[int],
    total_len: int,
    topology: Topology,
    bridged_mode: bool,
    settings: SettingsModel,
    preset: PolymerasePreset,
) -> tuple[list[GibsonPrimerPair], list[Primer]]:
    """Design forward and reverse amplification primers (plus record annotations) per fragment."""
    n = len(order)
    bridge_len = settings.min_overlap_bp
    half_left = bridge_len // 2
    half_right = bridge_len - half_left

    primer_pairs: list[GibsonPrimerPair] = []
    record_primers: list[Primer] = []

    for pos, frag_idx in enumerate(order):
        seq = oriented_seqs[pos]
        frag_id = placed_ids[pos]
        cursor = cursors[pos]

        fwd_tail = ""
        rev_tail = ""
        if bridged_mode:
            has_left = pos > 0 or topology == "circular"
            has_right = pos < n - 1 or topology == "circular"
            if has_left:
                left_seq = oriented_seqs[(pos - 1) % n]
                take_l = min(half_left, len(left_seq))
                fwd_tail = left_seq[-take_l:] if take_l > 0 else ""
            if has_right:
                right_seq = oriented_seqs[(pos + 1) % n]
                take_r = min(half_right, len(right_seq))
                rev_tail = reverse_complement(right_seq[:take_r]) if take_r > 0 else ""

        fwd_bind, fwd_bt, fwd_ft, fwd_gc, fwd_hp = _pick_terminal_binding_primer(
            seq,
            fwd_tail,
            is_forward=True,
            settings=settings,
            preset=preset,
        )
        rev_bind, rev_bt, rev_ft, rev_gc, rev_hp = _pick_terminal_binding_primer(
            seq,
            rev_tail,
            is_forward=False,
            settings=settings,
            preset=preset,
        )

        fwd_full = fwd_tail + fwd_bind
        rev_full = rev_tail + rev_bind
        hetero = calc_heterodimer(
            fwd_full,
            rev_full,
            na_mm=preset.na_mm,
            mg_mm=preset.mg_mm,
            dntp_mm=preset.dntp_mm,
            primer_conc_nm=preset.primer_conc_nm,
        )
        hetero_tm = round(hetero.tm, 2) if hetero.structure_found and hetero.tm is not None else None

        fwd_name = f"{frag_id}_gibson_F"
        rev_name = f"{frag_id}_gibson_R"
        amplicon_len = len(seq) + len(fwd_tail) + len(rev_tail)

        primer_pairs.append(
            GibsonPrimerPair(
                fragment_index=frag_idx,
                fragment_id=frag_id,
                forward_name=fwd_name,
                forward_seq=fwd_full,
                forward_binding_seq=fwd_bind,
                forward_tail_seq=fwd_tail,
                forward_binding_tm_c=fwd_bt,
                forward_full_tm_c=fwd_ft,
                forward_gc_percent=fwd_gc,
                forward_hairpin_tm_c=fwd_hp,
                reverse_name=rev_name,
                reverse_seq=rev_full,
                reverse_binding_seq=rev_bind,
                reverse_tail_seq=rev_tail,
                reverse_binding_tm_c=rev_bt,
                reverse_full_tm_c=rev_ft,
                reverse_gc_percent=rev_gc,
                reverse_hairpin_tm_c=rev_hp,
                heterodimer_tm_c=hetero_tm,
                amplicon_length_bp=amplicon_len,
            )
        )

        fwd_start, fwd_end = _map_interval(0, len(fwd_bind), cursor, total_len, topology)
        rev_start, rev_end = _map_interval(len(seq) - len(rev_bind), len(seq), cursor, total_len, topology)
        record_primers.append(
            Primer(
                id=f"primer_{pos + 1}_fwd",
                name=fwd_name,
                sequence=fwd_full,
                start=fwd_start,
                end=fwd_end,
                strand=1,
                tail_len=len(fwd_tail),
                tm=fwd_bt,
            )
        )
        record_primers.append(
            Primer(
                id=f"primer_{pos + 1}_rev",
                name=rev_name,
                sequence=rev_full,
                start=rev_start,
                end=rev_end,
                strand=-1,
                tail_len=len(rev_tail),
                tm=rev_bt,
            )
        )

    return primer_pairs, record_primers


def _run_frame_checks(
    assembled_seq: str,
    topology: Topology,
    features: Sequence[Feature],
    settings: SettingsModel,
) -> tuple[list[GibsonFrameCheck], bool, list[str]]:
    """Validate translation reading frames of all CDS features on the assembled construct."""
    table = get_genetic_code(settings.genetic_code)
    checks: list[GibsonFrameCheck] = []
    warnings: list[str] = []

    cds_features = [f for f in features if f.type.upper() == "CDS"]
    if not cds_features:
        warnings.append("check_frame is enabled, but no CDS features were found on the assembled construct.")
        return [], True, warnings

    for feat in cds_features:
        interval = CircularInterval(start=feat.start, end=feat.end, strand=feat.strand)
        raw_cds = interval.extract(assembled_seq, topology, orient_by_strand=True, molecule="DNA")
        codon_start_raw = feat.qualifiers.get("codon_start", 1)
        try:
            codon_start = int(codon_start_raw)
        except (TypeError, ValueError):
            codon_start = 1
        offset = codon_start - 1 if codon_start in (1, 2, 3) else 0
        cds_seq = raw_cds[offset:]

        multiple_of_three = len(cds_seq) >= 3 and (len(cds_seq) % 3 == 0)
        n_full_codons = len(cds_seq) // 3
        codons = [cds_seq[idx * 3 : (idx + 1) * 3] for idx in range(n_full_codons)]
        has_start = bool(codons) and table.is_start_codon(codons[0])
        has_terminal_stop = multiple_of_three and bool(codons) and table.is_stop_codon(codons[-1])

        internal_stops = 0
        aa_chars: list[str] = []
        for idx, codon in enumerate(codons):
            aa = table.translate_codon(codon)
            aa_chars.append(aa)
            if idx < len(codons) - 1 and table.is_stop_codon(codon):
                internal_stops += 1

        issues: list[str] = []
        if not multiple_of_three:
            issues.append(f"CDS '{feat.label or feat.id}' length ({len(cds_seq)} nt) is not a multiple of 3.")
        if not has_start:
            issues.append(
                f"CDS '{feat.label or feat.id}' starts with '{codons[0] if codons else ''}', not a valid start codon."
            )
        if internal_stops > 0 and not settings.allow_internal_stops:
            issues.append(f"CDS '{feat.label or feat.id}' contains {internal_stops} internal stop codon(s).")
        if not has_terminal_stop:
            issues.append(f"CDS '{feat.label or feat.id}' lacks a terminal stop codon.")

        checks.append(
            GibsonFrameCheck(
                feature_id=feat.id,
                label=feat.label or feat.id,
                start=feat.start,
                end=feat.end,
                strand=feat.strand,
                length_bp=len(cds_seq),
                multiple_of_three=multiple_of_three,
                has_start_codon=has_start,
                has_terminal_stop=has_terminal_stop,
                internal_stop_count=internal_stops,
                protein_preview="".join(aa_chars)[:60],
                ok=(len(issues) == 0),
                issues=issues,
            )
        )

    all_ok = all(item.ok for item in checks)
    if not all_ok:
        failed_labels = ", ".join(item.label for item in checks if not item.ok)
        warnings.append(f"Reading-frame validation failed for CDS feature(s): {failed_labels}.")
    return checks, all_ok, warnings


def _next_op_id(existing_ops: set[str]) -> str:
    """Return the next unused op_NNNN identifier deterministically."""
    max_num = 0
    for op_id in existing_ops:
        if op_id.startswith("op_") and op_id[3:].isdigit():
            max_num = max(max_num, int(op_id[3:]))
    return f"op_{max_num + 1:04d}"


def _build_assembled_record(
    fragments: Sequence[_NormalizedFragment],
    order: Sequence[int],
    assembled_seq: str,
    topology: Topology,
    features: list[Feature],
    primers: list[Primer],
    product_id: str,
    product_name: str,
    actor: ActorType,
    notes: str,
    params: dict[str, Any],
) -> SequenceRecord:
    """Build assembled SequenceRecord with multi-parent HistoryNode and preserved ancestors."""
    merged_ancestors: dict[str, AncestorRef] = {}
    ordered_nodes: list[HistoryNode] = []
    seen_ops: set[str] = set()
    parent_refs: list[str] = []

    ordered_fragments = [fragments[idx] for idx in order]
    primary_parent_seq = ordered_fragments[0].seq

    for frag in ordered_fragments:
        rec = frag.record
        if rec is None:
            sha = compute_seq_sha256(frag.seq)
            if sha not in merged_ancestors:
                merged_ancestors[sha] = AncestorRef(
                    name=frag.name,
                    topology=frag.topology,
                    length=len(frag.seq),
                    origin=frag.origin,
                    seq=chunk_sequence_80(frag.seq),
                )
            if sha not in parent_refs:
                parent_refs.append(sha)
            continue

        for anc_id, anc_ref in rec.ancestors.items():
            merged_ancestors.setdefault(anc_id, anc_ref.model_copy(deep=True))

        sha = rec.current.sha256
        if not rec.history or rec.head_op is None:
            if sha not in merged_ancestors:
                merged_ancestors[sha] = AncestorRef(
                    name=frag.name,
                    topology=rec.topology,
                    length=rec.current.length,
                    origin=frag.origin,
                    seq=chunk_sequence_80(frag.seq),
                )
            if sha not in parent_refs:
                parent_refs.append(sha)
            continue

        # Record carried prior operations; remap colliding op IDs cleanly per parent branch.
        id_map: dict[str, str] = {}
        for node in rec.history:
            new_id = node.op
            if new_id in seen_ops and node.op not in id_map:
                new_id = _next_op_id(seen_ops)
            id_map[node.op] = new_id
            seen_ops.add(new_id)

        for node in rec.history:
            mapped_op = id_map[node.op]
            if any(existing.op == mapped_op for existing in ordered_nodes):
                continue
            remapped_parents = [id_map.get(p, p) for p in node.parents]
            ordered_nodes.append(
                node.model_copy(
                    update={"op": mapped_op, "parents": remapped_parents, "timestamp_utc": None},
                    deep=True,
                )
            )

        if sha not in merged_ancestors:
            merged_ancestors[sha] = AncestorRef(
                name=frag.name,
                topology=rec.topology,
                length=rec.current.length,
                origin=frag.origin,
                seq=chunk_sequence_80(frag.seq),
            )
        mapped_head = id_map.get(rec.head_op, rec.head_op)
        if mapped_head not in parent_refs:
            parent_refs.append(mapped_head)

    new_op_id = _next_op_id(seen_ops)
    fwd_ops, rev_ops = _compute_minimal_sequence_ops(primary_parent_seq, assembled_seq)
    merge_node = HistoryNode(
        op=new_op_id,
        parents=parent_refs,
        tool="gibson",
        actor=actor,
        timestamp_utc=None,
        params=params,
        patch=HistoryPatch(fwd=fwd_ops, rev=rev_ops),
    )
    ordered_nodes.append(merge_node)

    return SequenceRecord(
        id=product_id,
        name=product_name,
        molecule="DNA",
        topology=topology,
        head_op=new_op_id,
        current=CurrentState(
            length=len(assembled_seq),
            sha256=compute_seq_sha256(assembled_seq),
            seq=chunk_sequence_80(assembled_seq),
            features=features,
            primers=primers,
            structures_3d=[],
            methylation={},
            notes=notes or None,
        ),
        ancestors=merged_ancestors,
        history=ordered_nodes,
    )


def _enrich_junction_thermo_and_warnings(
    junctions: list[GibsonJunctionInfo],
) -> tuple[list[GibsonJunctionInfo], list[str]]:
    """Evaluate 50 C ssDNA overhang hairpin secondary structure and overlap Tm on every junction."""
    enriched: list[GibsonJunctionInfo] = []
    warnings: list[str] = []
    for idx, junc in enumerate(junctions, start=1):
        ov_seq = junc.overlap_seq
        if len(ov_seq) < 4:
            enriched.append(junc)
            continue
        ov_tm = calc_tm(ov_seq, na_mm=50.0, mg_mm=2.0, dntp_mm=0.2, primer_conc_nm=50.0)
        hp_top = calc_hairpin(ov_seq, na_mm=50.0, mg_mm=2.0, dntp_mm=0.2, primer_conc_nm=50.0, temp_c=50.0)
        hp_bot = calc_hairpin(
            reverse_complement(ov_seq, "DNA"),
            na_mm=50.0,
            mg_mm=2.0,
            dntp_mm=0.2,
            primer_conc_nm=50.0,
            temp_c=50.0,
        )
        worst_dg = min(hp_top.dg_kcal, hp_bot.dg_kcal)
        worst_tm = max(hp_top.tm, hp_bot.tm)
        if worst_dg < -4.0:
            warnings.append(
                f"Junction {idx} ({junc.left_fragment_id} -> {junc.right_fragment_id}) {len(ov_seq)}-bp overlap "
                f"forms stable secondary structure at 50 C (hairpin dG={worst_dg:.2f} kcal/mol < -4.0 kcal/mol, "
                f"Tm={worst_tm:.1f} C) that can inhibit exonuclease/polymerase annealing."
            )
        if ov_tm < 48.0:
            warnings.append(
                f"Junction {idx} ({junc.left_fragment_id} -> {junc.right_fragment_id}) {len(ov_seq)}-bp overlap "
                f"Tm ({ov_tm:.1f} C) is below 48 C at 50 C isothermal Gibson/HiFi reaction conditions."
            )
        enriched.append(
            junc.model_copy(
                update={
                    "overlap_tm_c": ov_tm,
                    "overlap_hairpin_tm_c": worst_tm,
                    "overlap_hairpin_dg_kcal": worst_dg,
                }
            )
        )
    return enriched, warnings


def _scan_internal_homologous_repeats(
    *,
    oriented_seqs: Sequence[str],
    placed_ids: Sequence[str],
    native_overlaps: Sequence[int],
    topology: Topology,
    min_repeat_bp: int = 16,
) -> list[str]:
    """Detect non-junction >= 16 bp direct/inverted homologous repeats that cause misassembly."""
    n_frags = len(oriented_seqs)
    kmer_locs: dict[str, list[tuple[int, int]]] = {}
    for pos, seq in enumerate(oriented_seqs):
        if len(seq) < min_repeat_bp:
            continue
        for off in range(len(seq) - min_repeat_bp + 1):
            kmer = seq[off : off + min_repeat_bp]
            kmer_locs.setdefault(kmer, []).append((pos, off))

    def _is_legitimate_junction(p1: int, o1: int, p2: int, o2: int) -> bool:
        if p1 == p2 or not native_overlaps:
            return False
        if (p1 + 1) % n_frags == p2 and (p1 < n_frags - 1 or topology == "circular"):
            ov = native_overlaps[p1]
            if ov >= min_repeat_bp and o1 >= len(oriented_seqs[p1]) - ov and o2 + min_repeat_bp <= ov:
                expected_delta = o1 - (len(oriented_seqs[p1]) - ov)
                if expected_delta == o2:
                    return True
        if (p2 + 1) % n_frags == p1 and (p2 < n_frags - 1 or topology == "circular"):
            ov = native_overlaps[p2]
            if ov >= min_repeat_bp and o2 >= len(oriented_seqs[p2]) - ov and o1 + min_repeat_bp <= ov:
                expected_delta = o2 - (len(oriented_seqs[p2]) - ov)
                if expected_delta == o1:
                    return True
        return False

    seen_pairs: set[tuple[str, str, str]] = set()
    warnings: list[str] = []
    for kmer, locs in kmer_locs.items():
        if len(locs) > 1:
            for idx_a in range(len(locs)):
                p1, o1 = locs[idx_a]
                for idx_b in range(idx_a + 1, len(locs)):
                    p2, o2 = locs[idx_b]
                    if _is_legitimate_junction(p1, o1, p2, o2):
                        continue
                    key = (placed_ids[p1], placed_ids[p2], "direct")
                    if key not in seen_pairs:
                        seen_pairs.add(key)
                        warnings.append(
                            f"Homologous repeat collision (>= {min_repeat_bp} bp direct repeat `{kmer}`) "
                            f"between `{placed_ids[p1]}` (offset {o1}) and `{placed_ids[p2]}` (offset {o2}); "
                            "may misprime or delete intervening sequence."
                        )
        rc_kmer = reverse_complement(kmer, "DNA")
        inv_locs = kmer_locs.get(rc_kmer)
        if inv_locs:
            for p1, o1 in locs:
                for p2, o2 in inv_locs:
                    a_key, b_key = (
                        (placed_ids[p1], placed_ids[p2])
                        if (p1, o1) <= (p2, o2)
                        else (placed_ids[p2], placed_ids[p1])
                    )
                    key = (a_key, b_key, "inverted")
                    if key not in seen_pairs:
                        seen_pairs.add(key)
                        warnings.append(
                            f"Inverted homologous repeat collision (>= {min_repeat_bp} bp repeat `{kmer}`) "
                            f"between `{placed_ids[p1]}` (offset {o1}) and `{placed_ids[p2]}` (offset {o2}); "
                            "risk of hairpin snapback or inversion."
                        )
    return warnings


def _recommend_neb_hifi_kinetics(
    *,
    fragments: Sequence[_NormalizedFragment],
    order: Sequence[int],
    overlaps_bp: Sequence[int],
) -> tuple[dict[str, Any], list[str]]:
    """Compute NEB HiFi / Gibson kinetics parameters and part-class advisories."""
    frag_count = len(order)
    part_kinds = [fragments[idx].part_kind for idx in order]
    has_ssdna = "ssdna_oligo" in part_kinds
    has_gblock = "gblock" in part_kinds
    min_ov = min(overlaps_bp) if overlaps_bp else 0
    notes: list[str] = []

    if frag_count <= 3 and not has_ssdna:
        rec_overlap = "15-20 bp"
        incubation_min = 15
        molar_ratio = "1:2 (vector:insert)"
    else:
        rec_overlap = "25-30 bp (up to 40 bp)"
        incubation_min = 60
        molar_ratio = "1:1 (equimolar)"

    if has_ssdna:
        notes.append(
            "Single-stranded DNA oligo bridging (`part_kind='ssdna_oligo'`) used: supply oligo in 5-10 nM molar excess "
            "with >= 25 bp terminal overlap flanks and incubate 60 min at 50 C (NEB HiFi)."
        )
    if has_gblock and min_ov < 20:
        notes.append(
            f"gBlock fragment (`part_kind='gblock'`) has short junction overlap ({min_ov} bp < 20 bp): "
            "extend overlap to 20-30 bp for reliable exonuclease chew-back."
        )

    kinetics: dict[str, Any] = {
        "fragment_count": frag_count,
        "part_kinds": {fragments[idx].id: fragments[idx].part_kind for idx in order},
        "recommended_overlap_bp": rec_overlap,
        "incubation_temp_c": 50,
        "incubation_min": incubation_min,
        "vector_insert_molar_ratio": molar_ratio,
        "ssdna_oligo_bridging": has_ssdna,
    }
    return kinetics, notes


def execute(
    input_data: InputModel,
    settings: SettingsModel,
    ctx: ActionContext,
) -> OutputModel:
    """Assemble 2+ DNA fragments via terminal homology overlap or bridged Gibson primers."""
    fragments = _normalize_fragments(input_data, ctx)
    topology: Topology = "circular" if settings.circular_output else "linear"
    warnings: list[str] = []
    bridged_mode = False

    best, alternative_count = _solve_overlap_graph(fragments, settings)
    if best is None:
        if not settings.design_primers:
            raise BiologicalFailureError(
                f"No valid {topology} Gibson assembly found across {len(fragments)} fragments "
                f"within overlap range [{settings.min_overlap_bp}, {settings.max_overlap_bp}] bp.",
                code="NO_GIBSON_ASSEMBLY",
            )
        bridged_mode = True
        alternative_count = 1
        order = tuple(range(len(fragments)))
        orientations: tuple[Literal[1, -1], ...] = tuple(1 for _ in fragments)
        junction_overlaps: tuple[int, ...] = ()
        warnings.append(
            f"No native terminal overlaps in [{settings.min_overlap_bp}, {settings.max_overlap_bp}] bp; "
            f"bridged consecutive fragments in input order with {settings.min_overlap_bp} bp homology primer tails."
        )
    else:
        order = best.order
        orientations = best.orientations
        junction_overlaps = best.junction_overlaps

    oriented_seqs: list[str] = []
    placed_ids: list[str] = []
    for frag_idx, ori in zip(order, orientations, strict=True):
        frag = fragments[frag_idx]
        placed_ids.append(frag.id)
        oriented_seqs.append(frag.seq if ori == 1 else reverse_complement(frag.seq))

    # Build seamless assembled sequence without duplicating junction overlaps.
    seq_pieces: list[str] = []
    cursors: list[int] = []
    trimmed_right: list[int] = []
    cursor = 0

    for pos in range(len(order)):
        cursors.append(cursor)
        seq = oriented_seqs[pos]
        if bridged_mode:
            seq_pieces.append(seq)
            trimmed_right.append(0)
            cursor += len(seq)
            continue

        if pos < len(order) - 1 or topology == "circular":
            ov = junction_overlaps[pos]
            trimmed_right.append(ov)
            core = seq[:-ov] if ov > 0 else seq
            seq_pieces.append(core)
            cursor += len(core)
        else:
            trimmed_right.append(0)
            seq_pieces.append(seq)
            cursor += len(seq)

    assembled_seq = "".join(seq_pieces)
    total_len = len(assembled_seq)

    placements: list[GibsonFragmentPlacement] = []
    for pos, frag_idx in enumerate(order):
        frag_len = len(oriented_seqs[pos])
        start_pos = cursors[pos]
        end_pos = (start_pos + frag_len) % total_len if topology == "circular" and start_pos + frag_len > total_len else start_pos + frag_len
        if topology == "circular" and frag_len == total_len:
            end_pos = total_len
        placements.append(
            GibsonFragmentPlacement(
                input_index=frag_idx,
                fragment_id=placed_ids[pos],
                orientation=orientations[pos],
                input_length_bp=frag_len,
                assembled_start=start_pos,
                assembled_end=end_pos,
                trimmed_right_overlap_bp=trimmed_right[pos],
            )
        )

    junctions: list[GibsonJunctionInfo] = []
    overlaps_bp: list[int] = []
    num_junctions = len(order) if topology == "circular" else len(order) - 1

    if bridged_mode:
        bridge_len = settings.min_overlap_bp
        half_left = bridge_len // 2
        half_right = bridge_len - half_left
        for pos in range(num_junctions):
            nxt_pos = (pos + 1) % len(order)
            left_seq = oriented_seqs[pos]
            right_seq = oriented_seqs[nxt_pos]
            left_take = min(half_left, len(left_seq))
            right_take = min(half_right, len(right_seq))
            ov_seq = (left_seq[-left_take:] if left_take > 0 else "") + right_seq[:right_take]
            ov_bp = len(ov_seq)
            j_start = (cursors[nxt_pos] - left_take) % total_len if topology == "circular" else cursors[nxt_pos] - left_take
            j_end = (j_start + ov_bp) % total_len if topology == "circular" and j_start + ov_bp > total_len else j_start + ov_bp
            overlaps_bp.append(ov_bp)
            junctions.append(
                GibsonJunctionInfo(
                    left_fragment_index=order[pos],
                    left_fragment_id=placed_ids[pos],
                    right_fragment_index=order[nxt_pos],
                    right_fragment_id=placed_ids[nxt_pos],
                    overlap_seq=ov_seq,
                    overlap_bp=ov_bp,
                    assembled_start=j_start,
                    assembled_end=j_end,
                    bridged_by_primers=True,
                )
            )
    else:
        for pos in range(num_junctions):
            nxt_pos = (pos + 1) % len(order)
            ov_bp = junction_overlaps[pos]
            ov_seq = oriented_seqs[nxt_pos][:ov_bp]
            j_start = cursors[nxt_pos]
            j_end = (j_start + ov_bp) % total_len if topology == "circular" and j_start + ov_bp > total_len else j_start + ov_bp
            overlaps_bp.append(ov_bp)
            junctions.append(
                GibsonJunctionInfo(
                    left_fragment_index=order[pos],
                    left_fragment_id=placed_ids[pos],
                    right_fragment_index=order[nxt_pos],
                    right_fragment_id=placed_ids[nxt_pos],
                    overlap_seq=ov_seq,
                    overlap_bp=ov_bp,
                    assembled_start=j_start,
                    assembled_end=j_end,
                    bridged_by_primers=False,
                )
            )

    junctions, junc_warnings = _enrich_junction_thermo_and_warnings(junctions)
    warnings.extend(junc_warnings)
    warnings.extend(
        _scan_internal_homologous_repeats(
            oriented_seqs=oriented_seqs,
            placed_ids=placed_ids,
            native_overlaps=[] if bridged_mode else overlaps_bp,
            topology=topology,
        )
    )
    kinetics, part_notes = _recommend_neb_hifi_kinetics(
        fragments=fragments,
        order=order,
        overlaps_bp=overlaps_bp,
    )
    warnings.extend(part_notes)

    features: list[Feature] = []
    if settings.inherit_features:
        features = _remap_and_deduplicate_features(
            fragments=fragments,
            order=order,
            orientations=orientations,
            cursors=cursors,
            total_len=total_len,
            topology=topology,
        )

    primers_out: list[GibsonPrimerPair] = []
    record_primers: list[Primer] = []
    if settings.design_primers:
        preset = load_polymerase_preset(settings.polymerase, workspace_root=ctx.workspace_root)
        primers_out, record_primers = _design_gibson_primers(
            oriented_seqs=oriented_seqs,
            placed_ids=placed_ids,
            order=order,
            cursors=cursors,
            total_len=total_len,
            topology=topology,
            bridged_mode=bridged_mode,
            settings=settings,
            preset=preset,
        )

    frame_checks: list[GibsonFrameCheck] = []
    frame_check_passed: bool | None = None
    if settings.check_frame:
        frame_checks, frame_check_passed, frame_warnings = _run_frame_checks(
            assembled_seq=assembled_seq,
            topology=topology,
            features=features,
            settings=settings,
        )
        warnings.extend(frame_warnings)
        if not frame_check_passed and settings.require_frame_ok:
            raise BiologicalFailureError(
                "; ".join(issue for check in frame_checks for issue in check.issues),
                code="GIBSON_FRAME_CHECK_FAILED",
            )

    product_id = input_data.product_id or f"gibson_{'_'.join(placed_ids)}"
    product_name = input_data.product_name or f"Gibson({', '.join(placed_ids)})"
    summary_notes = (
        f"Gibson assembly ({topology}, {total_len} bp) of {len(order)} fragments "
        f"[overlaps={overlaps_bp} bp]."
    )

    params_summary: dict[str, Any] = {
        "min_overlap_bp": settings.min_overlap_bp,
        "max_overlap_bp": settings.max_overlap_bp,
        "circular_output": settings.circular_output,
        "allow_flip": settings.allow_flip,
        "design_primers": settings.design_primers,
        "check_frame": settings.check_frame,
        "fragment_order": list(order),
        "orientations": list(orientations),
        "overlaps_bp": overlaps_bp,
        "bridged_without_native_overlap": bridged_mode,
    }

    assembled_record = _build_assembled_record(
        fragments=fragments,
        order=order,
        assembled_seq=assembled_seq,
        topology=topology,
        features=features,
        primers=record_primers,
        product_id=product_id,
        product_name=product_name,
        actor=input_data.actor,
        notes=summary_notes,
        params=params_summary,
    )

    saved_path: Path | None = None
    if input_data.output_path is not None:
        out_path = (
            input_data.output_path
            if input_data.output_path.is_absolute()
            else ctx.workspace_root / input_data.output_path
        )
        saved_path = save_sequence(assembled_record, out_path)

    return OutputModel(
        record=assembled_record,
        topology=topology,
        length_bp=total_len,
        fragment_order=list(order),
        orientations=list(orientations),
        placements=placements,
        junctions=junctions,
        overlaps_bp=overlaps_bp,
        min_junction_overlap_bp=min(overlaps_bp) if overlaps_bp else 0,
        alternative_count=alternative_count,
        primers=primers_out,
        frame_checks=frame_checks,
        frame_check_passed=frame_check_passed,
        bridged_without_native_overlap=bridged_mode,
        recommended_kinetics=kinetics,
        output_path=saved_path,
        warnings=list(dict.fromkeys(warnings)),
    )


_MANIFEST = load_tool_manifest(__file__)

SPEC = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
