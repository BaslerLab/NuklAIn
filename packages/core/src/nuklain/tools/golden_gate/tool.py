# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Golden Gate Type IIS restriction-ligation DNA assembly tool implementation."""

from __future__ import annotations

import tomllib
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

from nuklain.history.dag import _compute_minimal_sequence_ops
from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.model.inheritance import project_interval_annotations
from nuklain.model.intervals import CircularInterval, Strand, Topology, reverse_complement
from nuklain.model.sequence import (
    AncestorRef,
    CurrentState,
    Feature,
    HistoryNode,
    HistoryPatch,
    Primer,
    SequenceRecord,
    Structure3DRef,
    chunk_sequence_80,
    compute_seq_sha256,
)
from nuklain.registry.recorder import BiologicalFailureError
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.resources import resolve_config_file
from nuklain.tools._common import load_tool_manifest, resolve_tool_input_path
from nuklain.tools.digest.enzymes import (
    VALID_DNA_CHARS,
    cut_terminal_ends,
    resolve_enzymes,
    scan_restriction_cuts,
)
from nuklain.tools.digest.schema import BlockedSite, EnzymeDefinition, RestrictionCut, TerminalEnd
from nuklain.tools.digest.tool import is_terminal_end_feature
from nuklain.tools.golden_gate.schema import (
    ActorType,
    DomesticationSuggestion,
    GoldenGateFragmentPlacement,
    GoldenGateFragmentSpec,
    GoldenGateJunctionInfo,
    InputModel,
    InternalSiteInfo,
    OutputModel,
    SettingsModel,
    StandardName,
)
from nuklain.tools.translate.codon_tables import get_genetic_code

_MAX_GRAPH_SOLUTIONS = 2048
_DNA_BASES: tuple[str, ...] = ("A", "C", "G", "T")
_COMPLEMENT_BASE: dict[str, str] = {"A": "T", "T": "A", "C": "G", "G": "C"}


@dataclass(frozen=True)
class _NormalizedInput:
    """Normalized input construct prior to Type IIS digestion."""

    index: int
    id: str
    name: str
    seq: str
    topology: Topology
    features: tuple[Feature, ...]
    methylation: dict[str, bool]
    record: SequenceRecord | None
    left_end: TerminalEnd | None
    right_end: TerminalEnd | None
    origin: str
    primers: tuple[Primer, ...] = ()
    structures_3d: tuple[Structure3DRef, ...] = ()


@dataclass(frozen=True)
class _CandidatePart:
    """Excised fragment candidate extracted from one input construct."""

    input_index: int
    construct_id: str
    construct_name: str
    orig_seq_len: int
    orig_topology: Topology
    seq: str
    features: tuple[Feature, ...]
    left_end: TerminalEnd
    right_end: TerminalEnd
    retained_boundary_sites: int
    internal_cut_count: int
    primers: tuple[Primer, ...] = ()
    structures_3d: tuple[Structure3DRef, ...] = ()


@dataclass(frozen=True)
class _OrientedPart:
    """Oriented candidate part ready for overhang matching and concatenation."""

    part: _CandidatePart
    orientation: Literal[1, -1]
    seq: str
    left_end: TerminalEnd
    right_end: TerminalEnd
    features: tuple[Feature, ...]
    primers: tuple[Primer, ...] = ()
    structures_3d: tuple[Structure3DRef, ...] = ()


@dataclass(frozen=True)
class _RingSolution:
    """Candidate circular or linear overhang assembly solution."""

    oriented_parts: tuple[_OrientedPart, ...]
    topology: Topology

    def rank_key(self) -> tuple[Any, ...]:
        boundary_pen = sum(op.part.retained_boundary_sites for op in self.oriented_parts)
        internal_pen = sum(op.part.internal_cut_count for op in self.oriented_parts)
        flip_count = sum(1 for op in self.oriented_parts if op.orientation == -1)
        flips_bool = tuple(op.orientation == -1 for op in self.oriented_parts)
        order = tuple(op.part.input_index for op in self.oriented_parts)
        return (boundary_pen, internal_pen, flip_count, flips_bool, order, self.topology != "circular")


def _resolve_workspace_or_repo_file(rel_or_abs: str | Path, workspace_root: Path) -> Path:
    """Check workspace, env, repo root, and bundled `_data` for config resolution."""
    resolved = resolve_config_file(rel_or_abs, workspace_root=workspace_root)
    if resolved is not None:
        return resolved
    cand = Path(rel_or_abs)
    return cand if cand.is_absolute() else workspace_root / cand


def _validate_dna_sequence(seq: str, label: str) -> str:
    """Uppercase and validate DNA characters for Golden Gate inputs."""
    normalized = seq.strip().upper()
    if not normalized:
        raise ValueError(f"Construct '{label}' has an empty sequence.")
    bad = sorted(set(normalized) - VALID_DNA_CHARS)
    if bad:
        raise ValueError(f"Construct '{label}' contains non-DNA characters: {', '.join(bad)}.")
    return normalized


def _normalize_inputs(input_data: InputModel, ctx: ActionContext) -> list[_NormalizedInput]:
    """Normalize specs, records, input paths, and bare sequences into internal constructs."""
    specs: list[GoldenGateFragmentSpec] = list(input_data.fragments)
    for rec in input_data.records:
        specs.append(GoldenGateFragmentSpec.model_validate(rec))
    for path in input_data.input_paths:
        specs.append(GoldenGateFragmentSpec(input_path=path))
    for raw_seq in input_data.sequences:
        specs.append(GoldenGateFragmentSpec(sequence=raw_seq, topology="linear"))

    if len(specs) < 2:
        raise ValueError(f"Golden Gate assembly requires at least 2 input constructs; got {len(specs)}.")

    normalized: list[_NormalizedInput] = []
    for idx, spec in enumerate(specs):
        default_id = f"gg_part_{idx + 1}"
        if spec.input_path is not None:
            resolved = resolve_tool_input_path(spec.input_path, ctx.workspace_root)
            rec = load_sequence(resolved)
            if rec.molecule != "DNA":
                raise ValueError(f"Construct '{rec.id}' must be DNA, got '{rec.molecule}'.")
            cid = spec.id or rec.id
            cname = spec.name or rec.name or cid
            seq = _validate_dna_sequence(rec.sequence_str(), cid)
            features = tuple(f for f in rec.current.features if not is_terminal_end_feature(f))
            normalized.append(
                _NormalizedInput(
                    index=idx,
                    id=cid,
                    name=cname,
                    seq=seq,
                    topology=rec.topology,
                    features=features,
                    methylation=dict(rec.current.methylation),
                    record=rec,
                    left_end=spec.left_end,
                    right_end=spec.right_end,
                    origin=str(resolved),
                    primers=tuple(rec.current.primers),
                    structures_3d=tuple(rec.current.structures_3d),
                )
            )
        elif spec.record is not None:
            rec = spec.record
            if rec.molecule != "DNA":
                raise ValueError(f"Construct '{rec.id}' must be DNA, got '{rec.molecule}'.")
            cid = spec.id or rec.id
            cname = spec.name or rec.name or cid
            seq = _validate_dna_sequence(rec.sequence_str(), cid)
            features = tuple(f for f in rec.current.features if not is_terminal_end_feature(f))
            normalized.append(
                _NormalizedInput(
                    index=idx,
                    id=cid,
                    name=cname,
                    seq=seq,
                    topology=rec.topology,
                    features=features,
                    methylation=dict(rec.current.methylation),
                    record=rec,
                    left_end=spec.left_end,
                    right_end=spec.right_end,
                    origin=f"memory:{rec.id}",
                    primers=tuple(rec.current.primers),
                    structures_3d=tuple(rec.current.structures_3d),
                )
            )
        elif spec.sequence is not None:
            if spec.molecule != "DNA":
                raise ValueError(f"Construct '{spec.id or default_id}' must be DNA, got '{spec.molecule}'.")
            cid = spec.id or default_id
            cname = spec.name or cid
            seq = _validate_dna_sequence(spec.sequence, cid)
            features = tuple(f for f in spec.features if not is_terminal_end_feature(f))
            normalized.append(
                _NormalizedInput(
                    index=idx,
                    id=cid,
                    name=cname,
                    seq=seq,
                    topology=spec.topology,
                    features=features,
                    methylation={},
                    record=None,
                    left_end=spec.left_end,
                    right_end=spec.right_end,
                    origin=f"memory:{cid}",
                )
            )
        else:
            raise ValueError(f"Construct at index {idx} must provide record, input_path, or sequence.")

    return normalized


def _site_retained_sides(cut: RestrictionCut, enz_def: EnzymeDefinition) -> tuple[bool, bool]:
    """Return (retained_on_left_fragment, retained_on_right_fragment) for a Type IIS cut."""
    site_len = len(enz_def.site)
    if min(enz_def.cut_top, enz_def.cut_bottom) >= site_len:
        # Downstream offset cleavage: +1 cuts after site (site on left); -1 cuts before site (site on right).
        return (True, False) if cut.strand == 1 else (False, True)
    if max(enz_def.cut_top, enz_def.cut_bottom) <= 0:
        return (False, True) if cut.strand == 1 else (True, False)
    return (True, True)


def _linearize_feature(feat: Feature, seq_len: int, topology: Topology) -> list[Feature]:
    """Split origin-spanning circular features into linear intervals inside [0, seq_len)."""
    if feat.start == feat.end:
        return []
    if feat.start < feat.end:
        return [feat.model_copy(deep=True)] if feat.end <= seq_len else []
    if topology != "circular":
        return []
    quals = dict(feat.qualifiers)
    parent_key = str(quals.get("nkl_split_parent_id", feat.id))
    parts: list[Feature] = []
    if feat.start < seq_len:
        parts.append(
            feat.model_copy(
                update={
                    "id": f"{feat.id}__wrap_r",
                    "start": feat.start,
                    "end": seq_len,
                    "qualifiers": {**quals, "nkl_split_parent_id": parent_key},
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
                    "qualifiers": {**quals, "nkl_split_parent_id": parent_key},
                },
                deep=True,
            )
        )
    return parts


def _merge_split_features(features: list[Feature], total_len: int, topology: Topology) -> list[Feature]:
    """Merge contiguous split feature segments created by origin wrapping or cutting."""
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
        if len(parts) != 2 or parts[0].strand != parts[1].strand or parts[0].type != parts[1].type:
            merged.extend(parts)
            continue
        f1, f2 = parts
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
        quals = dict(f1.qualifiers)
        quals.pop("nkl_split_parent_id", None)
        merged.append(
            f1.model_copy(
                update={"id": parent_id, "start": new_start, "end": new_end, "qualifiers": quals},
                deep=True,
            )
        )
    return merged


def _remap_features_for_arc(
    features: Sequence[Feature],
    seg_start: int,
    seg_len: int,
    orig_len: int,
    orig_topology: Topology,
) -> tuple[Feature, ...]:
    """Remap source features intersecting the excised segment [seg_start, seg_start + seg_len)."""
    if seg_len <= 0 or not features:
        return ()
    mapped: list[Feature] = []
    shifts = (0, orig_len) if orig_topology == "circular" else (0,)
    seg_end = seg_start + seg_len

    for orig_feat in features:
        for lin_feat in _linearize_feature(orig_feat, orig_len, orig_topology):
            quals = dict(lin_feat.qualifiers)
            for shift in shifts:
                a = lin_feat.start + shift
                b = lin_feat.end + shift
                ov_start = max(a, seg_start)
                ov_end = min(b, seg_end)
                if ov_start < ov_end:
                    local_start = ov_start - seg_start
                    local_end = ov_end - seg_start
                    part_id = lin_feat.id if shift == 0 else f"{lin_feat.id}__arc{shift}"
                    if shift != 0 and "nkl_split_parent_id" not in quals:
                        quals["nkl_split_parent_id"] = str(orig_feat.qualifiers.get("nkl_split_parent_id", orig_feat.id))
                    mapped.append(
                        lin_feat.model_copy(
                            update={
                                "id": part_id,
                                "start": local_start,
                                "end": local_end,
                                "qualifiers": dict(quals),
                            },
                            deep=True,
                        )
                    )

    merged = _merge_split_features(mapped, seg_len, "linear")
    return tuple(merged)


def _extract_candidate_parts(
    inp: _NormalizedInput,
    enz_def: EnzymeDefinition,
    settings: SettingsModel,
) -> tuple[list[_CandidatePart], list[BlockedSite]]:
    """Digest an input construct with enz_def and return site-free excised candidate parts."""
    eff_meth = dict(settings.methylation_state)
    if settings.use_record_methylation:
        eff_meth.update(inp.methylation)

    cuts, blocked = scan_restriction_cuts(inp.seq, inp.topology, [enz_def], eff_meth)
    src_len = len(inp.seq)

    # No enzyme cuts found: permit pre-cut sticky fragments supplied via DigestFragment or explicit ends.
    if not cuts:
        if inp.left_end is not None and inp.right_end is not None:
            return [
                _CandidatePart(
                    input_index=inp.index,
                    construct_id=inp.id,
                    construct_name=inp.name,
                    orig_seq_len=src_len,
                    orig_topology=inp.topology,
                    seq=inp.seq,
                    features=inp.features,
                    left_end=inp.left_end,
                    right_end=inp.right_end,
                    retained_boundary_sites=0,
                    internal_cut_count=0,
                    primers=inp.primers,
                    structures_3d=inp.structures_3d,
                )
            ], blocked
        return [], blocked

    sorted_cuts = sorted(cuts, key=lambda c: (c.top_cut, c.bot_cut, c.site_start, c.strand))
    candidates_zero_boundary: list[_CandidatePart] = []
    candidates_fallback: list[_CandidatePart] = []

    if len(sorted_cuts) == 1:
        if inp.topology == "circular":
            cut = sorted_cuts[0]
            left_ret, right_ret = _site_retained_sides(cut, enz_def)
            right_end, left_end = cut_terminal_ends(cut, phosphorylated=True)
            rotated_seq = inp.seq[cut.top_cut :] + inp.seq[: cut.top_cut]
            if inp.record is not None:
                proj_feats, proj_primers, proj_structs = project_interval_annotations(
                    inp.record,
                    extract_start=cut.top_cut,
                    extract_len=src_len,
                    reverse_complemented=False,
                    lead_offset=0,
                    total_out_len=src_len,
                    out_topology="linear",
                    include_partial=True,
                )
                remapped = tuple(proj_feats)
                rem_primers = tuple(proj_primers)
                rem_structs = tuple(proj_structs)
            else:
                remapped = _remap_features_for_arc(inp.features, cut.top_cut, src_len, src_len, "circular")
                rem_primers = ()
                rem_structs = ()
            retained_count = int(left_ret) + int(right_ret)
            candidates_fallback.append(
                _CandidatePart(
                    input_index=inp.index,
                    construct_id=inp.id,
                    construct_name=inp.name,
                    orig_seq_len=src_len,
                    orig_topology=inp.topology,
                    seq=rotated_seq,
                    features=remapped,
                    left_end=left_end,
                    right_end=right_end,
                    retained_boundary_sites=retained_count,
                    internal_cut_count=0,
                    primers=rem_primers,
                    structures_3d=rem_structs,
                )
            )
        return candidates_fallback, blocked

    n_cuts = len(sorted_cuts)
    for i in range(n_cuts):
        for j in range(n_cuts):
            if i == j:
                continue
            c_left = sorted_cuts[i]
            c_right = sorted_cuts[j]
            if inp.topology == "linear" and c_left.top_cut >= c_right.top_cut:
                continue

            _, ret_on_excised_left = _site_retained_sides(c_left, enz_def)
            ret_on_excised_right, _ = _site_retained_sides(c_right, enz_def)
            boundary_retained = int(ret_on_excised_left) + int(ret_on_excised_right)

            if c_left.top_cut < c_right.top_cut:
                seg_seq = inp.seq[c_left.top_cut : c_right.top_cut]
                internal_cuts = (j - i - 1) if j > i else 0
            else:
                seg_seq = inp.seq[c_left.top_cut :] + inp.seq[: c_right.top_cut]
                internal_cuts = (n_cuts - 1 - i) + j

            seg_len = len(seg_seq)
            if seg_len <= 0:
                continue

            _, left_end = cut_terminal_ends(c_left, phosphorylated=True)
            right_end, _ = cut_terminal_ends(c_right, phosphorylated=True)
            if left_end.overhang_type == "blunt" or right_end.overhang_type == "blunt":
                continue

            if inp.record is not None:
                proj_feats, proj_primers, proj_structs = project_interval_annotations(
                    inp.record,
                    extract_start=c_left.top_cut,
                    extract_len=seg_len,
                    reverse_complemented=False,
                    lead_offset=0,
                    total_out_len=seg_len,
                    out_topology="linear",
                    include_partial=True,
                )
                remapped = tuple(proj_feats)
                rem_primers = tuple(proj_primers)
                rem_structs = tuple(proj_structs)
            else:
                remapped = _remap_features_for_arc(inp.features, c_left.top_cut, seg_len, src_len, inp.topology)
                rem_primers = ()
                rem_structs = ()
            part = _CandidatePart(
                input_index=inp.index,
                construct_id=inp.id,
                construct_name=inp.name,
                orig_seq_len=src_len,
                orig_topology=inp.topology,
                seq=seg_seq,
                features=remapped,
                left_end=left_end,
                right_end=right_end,
                retained_boundary_sites=boundary_retained,
                internal_cut_count=internal_cuts,
                primers=rem_primers,
                structures_3d=rem_structs,
            )
            if boundary_retained == 0:
                candidates_zero_boundary.append(part)
            else:
                candidates_fallback.append(part)

    chosen = candidates_zero_boundary if candidates_zero_boundary else candidates_fallback
    return chosen, blocked


def _orient_part(part: _CandidatePart, orientation: Literal[1, -1]) -> _OrientedPart:
    """Orient an excised sticky-ended fragment (+1 forward or -1 180-degree flip)."""
    if orientation == 1:
        return _OrientedPart(
            part=part,
            orientation=1,
            seq=part.seq,
            left_end=part.left_end,
            right_end=part.right_end,
            features=part.features,
            primers=part.primers,
            structures_3d=part.structures_3d,
        )

    left_oh = len(part.left_end.overhang_seq)
    right_oh = len(part.right_end.overhang_seq)
    seq = part.seq

    if part.left_end.overhang_type == "5prime" and part.right_end.overhang_type == "5prime":
        core = seq[left_oh:]
        flipped_seq = part.right_end.overhang_seq + reverse_complement(core)
        full_span = len(seq) + right_oh
    elif part.left_end.overhang_type == "3prime" and part.right_end.overhang_type == "3prime":
        core = seq[:-right_oh] if right_oh > 0 else seq
        flipped_seq = reverse_complement(core) + reverse_complement(part.left_end.overhang_seq)
        full_span = left_oh + len(seq)
    else:
        flipped_seq = reverse_complement(seq)
        full_span = len(seq)

    flipped_len = len(flipped_seq)
    flipped_feats: list[Feature] = []
    for feat in part.features:
        new_start = (full_span - feat.end) % full_span
        span = feat.end - feat.start
        new_end = new_start + span if new_start + span <= flipped_len else (new_start + span) % flipped_len
        flipped_strand: Strand = -1 if feat.strand == 1 else 1
        flipped_feats.append(
            feat.model_copy(
                update={"start": new_start, "end": new_end, "strand": flipped_strand},
                deep=True,
            )
        )

    flipped_primers: list[Primer] = []
    for pr in part.primers:
        p_span = pr.end - pr.start
        if p_span <= 0:
            continue
        ps = (full_span - pr.end) % full_span
        pe = ps + p_span
        if pe <= flipped_len:
            flipped_primers.append(
                pr.model_copy(
                    update={"start": ps, "end": pe, "strand": -1 if pr.strand == 1 else 1},
                    deep=True,
                )
            )

    flipped_structs: list[Structure3DRef] = []
    for sr in part.structures_3d:
        s_span = sr.dna_end - sr.dna_start
        if s_span <= 0:
            continue
        ss = (full_span - sr.dna_end) % full_span
        se = ss + s_span
        if se <= flipped_len:
            flipped_structs.append(sr.model_copy(update={"dna_start": ss, "dna_end": se}, deep=True))

    return _OrientedPart(
        part=part,
        orientation=-1,
        seq=flipped_seq,
        left_end=part.right_end,
        right_end=part.left_end,
        features=tuple(flipped_feats),
        primers=tuple(flipped_primers),
        structures_3d=tuple(flipped_structs),
    )


def _ends_compatible(right_end: TerminalEnd, left_end: TerminalEnd) -> bool:
    """Return True if two sticky TerminalEnds pair by exact antiparallel Watson-Crick complementarity."""
    if right_end.overhang_type == "blunt" or left_end.overhang_type == "blunt":
        return False
    if right_end.overhang_type != left_end.overhang_type:
        return False
    if len(right_end.overhang_seq) != len(left_end.overhang_seq):
        return False
    return right_end.overhang_seq == reverse_complement(left_end.overhang_seq)


def _solve_overhang_ring(
    parts_by_input: Sequence[Sequence[_CandidatePart]],
    settings: SettingsModel,
) -> tuple[_RingSolution | None, int]:
    """Search exact overhang ring closure (or linear path if circular_only=False)."""
    n_inputs = len(parts_by_input)
    orientations: tuple[Literal[1, -1], ...] = (1, -1) if settings.allow_flip else (1,)
    oriented_by_input: list[list[_OrientedPart]] = [
        [_orient_part(part, ori) for part in cand_list for ori in orientations]
        for cand_list in parts_by_input
    ]

    for idx, cands in enumerate(oriented_by_input):
        if not cands:
            raise BiologicalFailureError(
                f"Input construct index {idx} yielded zero Golden Gate fragments for enzyme '{settings.enzyme}'.",
                code="NO_GOLDEN_GATE_FRAGMENTS",
            )

    circular_solutions: list[_RingSolution] = []
    full_mask = (1 << n_inputs) - 1

    def _dfs_ring(start_op: _OrientedPart, cur_op: _OrientedPart, mask: int, chain: list[_OrientedPart]) -> None:
        if len(circular_solutions) >= _MAX_GRAPH_SOLUTIONS:
            return
        if mask == full_mask:
            if _ends_compatible(cur_op.right_end, start_op.left_end):
                circular_solutions.append(_RingSolution(oriented_parts=tuple(chain), topology="circular"))
            return
        for nxt_idx in range(n_inputs):
            if mask & (1 << nxt_idx):
                continue
            for nxt_op in oriented_by_input[nxt_idx]:
                if _ends_compatible(cur_op.right_end, nxt_op.left_end):
                    chain.append(nxt_op)
                    _dfs_ring(start_op, nxt_op, mask | (1 << nxt_idx), chain)
                    chain.pop()

    def _deduplicate_strand_twins(cands: list[_RingSolution]) -> list[_RingSolution]:
        cands.sort(key=lambda sol: sol.rank_key())
        unique: list[_RingSolution] = []
        seen_twins: set[tuple[Any, ...]] = set()
        for sol in cands:
            fwd = tuple((op.part.input_index, op.part.seq, op.orientation) for op in sol.oriented_parts)
            if sol.topology == "circular":
                rev_seq = [sol.oriented_parts[0], *reversed(sol.oriented_parts[1:])]
            else:
                rev_seq = list(reversed(sol.oriented_parts))
            rev = tuple((op.part.input_index, op.part.seq, -op.orientation) for op in rev_seq)
            key = fwd if fwd <= rev else rev
            if key not in seen_twins:
                seen_twins.add(key)
                unique.append(sol)
        return unique

    # Anchor circular assemblies at input 0 for deterministic origin placement.
    for start_op in oriented_by_input[0]:
        _dfs_ring(start_op, start_op, 1, [start_op])

    if circular_solutions:
        unique_circ = _deduplicate_strand_twins(circular_solutions)
        return unique_circ[0], len(unique_circ)

    if settings.circular_only:
        return None, 0

    linear_solutions: list[_RingSolution] = []

    def _dfs_linear(cur_op: _OrientedPart, mask: int, chain: list[_OrientedPart]) -> None:
        if len(linear_solutions) >= _MAX_GRAPH_SOLUTIONS:
            return
        if mask == full_mask:
            linear_solutions.append(_RingSolution(oriented_parts=tuple(chain), topology="linear"))
            return
        for nxt_idx in range(n_inputs):
            if mask & (1 << nxt_idx):
                continue
            for nxt_op in oriented_by_input[nxt_idx]:
                if _ends_compatible(cur_op.right_end, nxt_op.left_end):
                    chain.append(nxt_op)
                    _dfs_linear(nxt_op, mask | (1 << nxt_idx), chain)
                    chain.pop()

    for start_idx in range(n_inputs):
        for start_op in oriented_by_input[start_idx]:
            _dfs_linear(start_op, 1 << start_idx, [start_op])

    if not linear_solutions:
        return None, 0
    unique_lin = _deduplicate_strand_twins(linear_solutions)
    return unique_lin[0], len(unique_lin)


def _load_cloning_standards_toml(settings: SettingsModel, ctx: ActionContext) -> dict[str, Any]:
    """Load offline MoClo/YTK grammar & Potapov/Pryor fidelity matrices."""
    path = _resolve_workspace_or_repo_file(settings.standards_config, ctx.workspace_root)
    if not path.exists():
        raise FileNotFoundError(f"Cloning standards config not found: {path}")
    return tomllib.loads(path.read_text(encoding="utf-8"))


def _resolve_fidelity_dataset(
    cfg: Mapping[str, Any],
    dataset_name: str,
    enzyme_name: str,
) -> tuple[str, Mapping[str, Any]]:
    """Resolve explicit or enzyme-matched fidelity dataset from moclo_ytk.toml."""
    datasets = cfg.get("fidelity_datasets", {})
    if not isinstance(datasets, Mapping) or not datasets:
        raise ValueError("No [fidelity_datasets] entries found in cloning standards TOML.")

    req = dataset_name.strip()
    req_low = req.lower()
    if req_low and req_low != "auto":
        for key, ds in datasets.items():
            if key.lower() == req_low:
                return str(key), ds
            aliases = ds.get("aliases", [])
            if any(str(alias).lower() == req_low for alias in aliases):
                return str(key), ds
        raise ValueError(f"Unknown fidelity_dataset '{dataset_name}'. Available: {', '.join(sorted(datasets))}.")

    enz_low = enzyme_name.strip().lower()
    for key, ds in datasets.items():
        if str(ds.get("enzyme", "")).lower() == enz_low:
            return str(key), ds
    if "potapov_2018_25c" in datasets:
        return "potapov_2018_25c", datasets["potapov_2018_25c"]
    first_key = sorted(datasets)[0]
    return str(first_key), datasets[first_key]


def _wc_ligation_count(overhang: str, ds: Mapping[str, Any]) -> float:
    """Compute Watson-Crick ligation frequency for one overhang and its reverse complement."""
    wc_table = ds.get("wc_counts", {})
    rc_oh = reverse_complement(overhang)
    if overhang in wc_table:
        return float(wc_table[overhang])
    if rc_oh in wc_table:
        return float(wc_table[rc_oh])

    base = float(ds.get("base_wc_count", 950.0))
    if len(overhang) == 4 and overhang[0] == "T" and overhang[3] == "A":
        return base * float(ds.get("tnna_wc_factor", 0.52))
    if set(overhang) <= {"A", "T"}:
        return base * float(ds.get("pure_at_wc_factor", 0.55))
    if set(overhang) <= {"G", "C"}:
        return base * float(ds.get("pure_gc_wc_factor", 0.92))
    gc_frac = sum(1 for ch in overhang if ch in ("G", "C")) / max(1, len(overhang))
    return base * (0.85 + float(ds.get("gc_stack_boost", 0.15)) * gc_frac)


def _pair_ligation_count(end_a: str, end_b: str, ds: Mapping[str, Any]) -> float:
    """Return symmetric ligation count between single-stranded 5' ends end_a and end_b."""
    rc_b = reverse_complement(end_b)
    if end_a == rc_b:
        return _wc_ligation_count(end_a, ds)

    overrides = ds.get("pair_overrides", {})
    rc_a = reverse_complement(end_a)
    for key in (f"{end_a}:{rc_b}", f"{rc_b}:{end_a}", f"{rc_a}:{end_b}", f"{end_b}:{rc_a}"):
        if key in overrides:
            return float(overrides[key])

    if len(end_a) != len(end_b):
        return 0.0

    k = len(end_a)
    mismatches = [idx for idx in range(k) if end_a[idx] != rc_b[idx]]
    n_mm = len(mismatches)
    if n_mm >= 3 or n_mm == 0:
        return 0.0

    base = float(ds.get("base_wc_count", 950.0))
    scale = float(ds.get("mismatch_scale", 1.0))

    if n_mm == 1:
        pos = mismatches[0]
        terminal = pos == 0 or pos == k - 1
        actual_partner_base = _COMPLEMENT_BASE.get(rc_b[pos], "")
        is_gt = {end_a[pos], actual_partner_base} == {"G", "T"}
        if is_gt:
            rate = float(ds.get("gt_wobble_terminal" if terminal else "gt_wobble_internal", 0.20))
        else:
            rate = float(ds.get("non_gt_terminal" if terminal else "non_gt_internal", 0.02))
        return base * scale * rate

    all_gt_terminal = all(
        (pos == 0 or pos == k - 1) and ({end_a[pos], _COMPLEMENT_BASE.get(rc_b[pos], "")} == {"G", "T"})
        for pos in mismatches
    )
    rate = float(ds.get("double_gt_terminal" if all_gt_terminal else "double_other", 0.003))
    return base * scale * rate


def _score_junction_fidelities(
    overhangs: Sequence[str],
    ds: Mapping[str, Any],
) -> tuple[list[float], float]:
    """Compute per-junction and overall Potapov/Pryor one-pot fidelity scores."""
    if not overhangs:
        return [], 1.0

    pool: list[str] = sorted({seq for oh in overhangs for seq in (oh, reverse_complement(oh))})
    canon_counts: dict[str, int] = {}
    for oh in overhangs:
        canon = min(oh, reverse_complement(oh))
        canon_counts[canon] = canon_counts.get(canon, 0) + 1

    palindrome_penalty = float(ds.get("palindrome_directional_penalty", 0.5))
    per_junction: list[float] = []
    overall = 1.0

    for oh in overhangs:
        rc_oh = reverse_complement(oh)
        wc_count = _wc_ligation_count(oh, ds)
        mis_sum = 0.0
        for candidate in pool:
            if candidate != rc_oh:
                mis_sum += _pair_ligation_count(oh, candidate, ds)
            if rc_oh != oh and candidate != oh:
                mis_sum += _pair_ligation_count(rc_oh, candidate, ds)

        denom = wc_count + mis_sum
        base_fid = (wc_count / denom) if denom > 0.0 else 0.0

        # Duplicate identical overhang pairs or self-complementary palindromes lose directionality.
        if oh == rc_oh:
            base_fid *= palindrome_penalty
        dup_count = canon_counts[min(oh, rc_oh)]
        if dup_count > 1:
            base_fid /= float(dup_count)

        clamped = round(max(0.0, min(1.0, base_fid)), 4)
        per_junction.append(clamped)
        overall *= base_fid

    return per_junction, round(max(0.0, min(1.0, overall)), 4)


def _validate_cloning_standard(
    overhangs: Sequence[str],
    enzyme_name: str,
    standard: StandardName,
    cfg: Mapping[str, Any],
) -> bool:
    """Validate assembled overhang sequence against MoClo or YTK Level 0/1 grammar rules."""
    if standard == "none":
        return True

    standards = cfg.get("standards", {})
    if not isinstance(standards, Mapping):
        raise ValueError("Missing [standards] section in cloning standards TOML.")

    target_key: str
    if standard == "moclo":
        target_key = "moclo_l1" if enzyme_name.lower() == "bbsi" else "moclo_l0"
    elif standard == "ytk":
        target_key = "ytk_l1" if enzyme_name.lower() in ("bsmbi", "esp3i") else "ytk_l0"
    else:
        target_key = standard

    std_cfg = standards.get(target_key)
    if not isinstance(std_cfg, Mapping):
        raise ValueError(f"Standard '{standard}' not found in cloning standards TOML.")

    expected_enzyme = str(std_cfg.get("enzyme", ""))
    allowed_enzymes = {expected_enzyme.lower()}
    if expected_enzyme.lower() == "bsmbi":
        allowed_enzymes.add("esp3i")
    if enzyme_name.lower() not in allowed_enzymes:
        raise BiologicalFailureError(
            f"Cloning standard '{target_key}' requires enzyme '{expected_enzyme}', but '{enzyme_name}' was used.",
            code="CLONING_STANDARD_VIOLATION",
        )

    syntax_set = {str(x).upper() for x in std_cfg.get("syntax_overhangs", [])}
    chain = [str(x).upper() for x in std_cfg.get("canonical_chain", [])]
    chain_pos = {oh: idx for idx, oh in enumerate(chain)}

    # Check either forward strand orientation or uniformly flipped strand against standard syntax.
    upper_ohs = [oh.upper() for oh in overhangs]
    if all(oh in syntax_set for oh in upper_ohs):
        oriented_ohs = upper_ohs
    else:
        rc_ohs = [reverse_complement(oh) for oh in upper_ohs]
        if all(oh in syntax_set for oh in rc_ohs):
            oriented_ohs = list(reversed(rc_ohs))
        else:
            invalid = sorted({oh for oh in upper_ohs if oh not in syntax_set})
            raise BiologicalFailureError(
                f"Overhang(s) {invalid} violate cloning standard '{target_key}' syntax.",
                code="CLONING_STANDARD_VIOLATION",
            )

    if len(set(oriented_ohs)) != len(oriented_ohs):
        raise BiologicalFailureError(
            f"Cloning standard '{target_key}' forbids duplicate junction overhangs: {oriented_ohs}.",
            code="CLONING_STANDARD_VIOLATION",
        )

    if chain and len(oriented_ohs) >= 2:
        indices = [chain_pos[oh] for oh in oriented_ohs if oh in chain_pos]
        if len(indices) == len(oriented_ohs):
            # Exactly one cyclic wrap-around decrement is permitted in a closed ring.
            wraps = sum(1 for a, b in zip(indices, [*indices[1:], indices[0]], strict=True) if b <= a)
            if wraps != 1:
                raise BiologicalFailureError(
                    f"Overhang order {oriented_ohs} violates monotonic '{target_key}' modular syntax progression.",
                    code="CLONING_STANDARD_VIOLATION",
                )

    return True


def _interval_overlaps(
    feat: Feature,
    site_start: int,
    site_end: int,
    seq_len: int,
    topology: Topology,
) -> bool:
    """Return True if a feature interval intersects genomic window [site_start, site_end)."""
    site_iv = CircularInterval(start=site_start, end=site_end, strand=1)
    feat_iv = CircularInterval(start=feat.start, end=feat.end, strand=feat.strand)
    step = 0
    cur = site_start
    site_span = site_iv.length(seq_len, topology)
    while step < site_span:
        if feat_iv.contains(cur, seq_len, topology):
            return True
        cur = (cur + 1) % seq_len if topology == "circular" else cur + 1
        step += 1
    return False


def _extract_cds_genome_map(
    feat: Feature,
    seq: str,
    topology: Topology,
) -> tuple[str, list[int]]:
    """Extract CDS nucleotide sequence (5'->3') and parallel genomic coordinate list."""
    seq_len = len(seq)
    if feat.start <= feat.end:
        fwd_positions = list(range(feat.start, min(feat.end, seq_len)))
    elif topology == "circular":
        fwd_positions = list(range(feat.start, seq_len)) + list(range(0, feat.end))
    else:
        fwd_positions = []

    if not fwd_positions:
        return "", []

    codon_start_raw = feat.qualifiers.get("codon_start", 1)
    try:
        offset = int(codon_start_raw) - 1
    except (TypeError, ValueError):
        offset = 0
    if offset not in (0, 1, 2):
        offset = 0

    if feat.strand == 1:
        trimmed_positions = fwd_positions[offset:]
        cds_seq = "".join(seq[pos] for pos in trimmed_positions)
        return cds_seq, trimmed_positions

    rev_positions = list(reversed(fwd_positions))[offset:]
    cds_seq = "".join(_COMPLEMENT_BASE.get(seq[pos], seq[pos]) for pos in rev_positions)
    return cds_seq, rev_positions


def _site_positions(site_start: int, site_end: int, seq_len: int, topology: Topology) -> set[int]:
    """Return exact set of genomic indices occupied by [site_start, site_end)."""
    if site_start <= site_end:
        return set(range(site_start, min(site_end, seq_len)))
    if topology == "circular":
        return set(range(site_start, seq_len)) | set(range(0, site_end))
    return set()


def _site_survives_point_mutations(
    seq: str,
    topology: Topology,
    enz_def: EnzymeDefinition,
    mutations: Mapping[int, str],
) -> bool:
    """Check whether any restriction cut of enz_def overlaps the mutated genomic positions."""
    if not mutations:
        return True
    chars = list(seq)
    for pos, new_base in mutations.items():
        chars[pos] = new_base
    mutated_seq = "".join(chars)
    cuts, _ = scan_restriction_cuts(mutated_seq, topology, [enz_def], {"dam": False, "dcm": False, "cpg": False})
    mut_positions = set(mutations)
    seq_len = len(seq)
    for cut in cuts:
        if _site_positions(cut.site_start, cut.site_end, seq_len, topology) & mut_positions:
            return True
    return False


def _find_domestication_for_cds(
    site_idx: int,
    cut: RestrictionCut,
    site_seq: str,
    cds: Feature,
    seq: str,
    topology: Topology,
    enz_def: EnzymeDefinition,
    genetic_code: int,
) -> DomesticationSuggestion | None:
    """Search single-base synonymous silent codon mutations destroying an internal site inside a CDS."""
    cds_seq, genome_positions = _extract_cds_genome_map(cds, seq, topology)
    if len(cds_seq) < 3:
        return None
    table = get_genetic_code(genetic_code)
    site_pos_set = _site_positions(cut.site_start, cut.site_end, len(seq), topology)

    pos_to_cds_idx = {gpos: cidx for cidx, gpos in enumerate(genome_positions)}
    overlapping_cidx = sorted(pos_to_cds_idx[gpos] for gpos in site_pos_set if gpos in pos_to_cds_idx)
    if not overlapping_cidx:
        return None

    codon_indices = sorted({cidx // 3 for cidx in overlapping_cidx if (cidx // 3) * 3 + 3 <= len(cds_seq)})
    candidates: list[tuple[tuple[int, int, str], DomesticationSuggestion]] = []

    for codon_idx in codon_indices:
        c0 = codon_idx * 3
        orig_codon = cds_seq[c0 : c0 + 3]
        if len(orig_codon) != 3:
            continue
        orig_aa = table.translate_codon(orig_codon)
        for frame_pos in range(3):
            cidx = c0 + frame_pos
            gpos = genome_positions[cidx]
            orig_genomic = seq[gpos]
            for alt_genomic in _DNA_BASES:
                if alt_genomic == orig_genomic:
                    continue
                alt_cds_base = alt_genomic if cds.strand == 1 else _COMPLEMENT_BASE[alt_genomic]
                mut_codon_list = list(orig_codon)
                mut_codon_list[frame_pos] = alt_cds_base
                mut_codon = "".join(mut_codon_list)
                if table.translate_codon(mut_codon) != orig_aa:
                    continue
                if _site_survives_point_mutations(seq, topology, enz_def, {gpos: alt_genomic}):
                    continue
                suggestion = DomesticationSuggestion(
                    site_index=site_idx,
                    enzyme=enz_def.name,
                    strand=cut.strand,
                    site_start=cut.site_start,
                    site_end=cut.site_end,
                    site_seq=site_seq,
                    in_cds=True,
                    cds_id=cds.id,
                    cds_label=cds.label or cds.id,
                    codon_index_in_cds=codon_idx,
                    original_codon=orig_codon,
                    mutated_codon=mut_codon,
                    amino_acid=orig_aa,
                    silent=True,
                    genomic_position=gpos,
                    original_base=orig_genomic,
                    mutated_base=alt_genomic,
                    notes=(
                        f"Synonymous silent mutation {orig_codon}->{mut_codon} ({orig_aa}) at genomic pos {gpos} "
                        f"removes {enz_def.name} site in CDS '{cds.label or cds.id}'."
                    ),
                )
                candidates.append(((0, gpos, alt_genomic), suggestion))

    if not candidates:
        return None
    candidates.sort(key=lambda item: item[0])
    return candidates[0][1]


def _scan_internal_sites_and_domesticate(
    assembled_seq: str,
    topology: Topology,
    features: Sequence[Feature],
    enz_def: EnzymeDefinition,
    eff_meth: Mapping[str, bool],
    settings: SettingsModel,
) -> tuple[list[InternalSiteInfo], list[DomesticationSuggestion]]:
    """Scan assembled construct for retained recognition sites and generate domestication fixes."""
    cuts, _ = scan_restriction_cuts(assembled_seq, topology, [enz_def], eff_meth)
    cds_features = [f for f in features if f.type.upper() == "CDS"]
    seq_len = len(assembled_seq)

    internal_sites: list[InternalSiteInfo] = []
    suggestions: list[DomesticationSuggestion] = []

    for site_idx, cut in enumerate(cuts):
        site_iv = CircularInterval(start=cut.site_start, end=cut.site_end, strand=1)
        site_seq = site_iv.extract(assembled_seq, topology, orient_by_strand=False, molecule="DNA")
        hit_cds = next(
            (cds for cds in cds_features if _interval_overlaps(cds, cut.site_start, cut.site_end, seq_len, topology)),
            None,
        )
        internal_sites.append(
            InternalSiteInfo(
                enzyme=enz_def.name,
                strand=cut.strand,
                site_start=cut.site_start,
                site_end=cut.site_end,
                site_seq=site_seq,
                in_cds=hit_cds is not None,
                cds_id=hit_cds.id if hit_cds is not None else None,
                cds_label=(hit_cds.label or hit_cds.id) if hit_cds is not None else None,
            )
        )

        if not settings.suggest_domestication:
            continue

        if hit_cds is not None:
            cds_fix = _find_domestication_for_cds(
                site_idx=site_idx,
                cut=cut,
                site_seq=site_seq,
                cds=hit_cds,
                seq=assembled_seq,
                topology=topology,
                enz_def=enz_def,
                genetic_code=settings.genetic_code,
            )
            if cds_fix is not None:
                suggestions.append(cds_fix)
                continue

        # Fallback non-coding or non-silent single-nucleotide disruption suggestion.
        for gpos in sorted(_site_positions(cut.site_start, cut.site_end, seq_len, topology)):
            orig_b = assembled_seq[gpos]
            chosen: DomesticationSuggestion | None = None
            for alt_b in _DNA_BASES:
                if alt_b == orig_b:
                    continue
                if not _site_survives_point_mutations(assembled_seq, topology, enz_def, {gpos: alt_b}):
                    chosen = DomesticationSuggestion(
                        site_index=site_idx,
                        enzyme=enz_def.name,
                        strand=cut.strand,
                        site_start=cut.site_start,
                        site_end=cut.site_end,
                        site_seq=site_seq,
                        in_cds=hit_cds is not None,
                        cds_id=hit_cds.id if hit_cds is not None else None,
                        cds_label=(hit_cds.label or hit_cds.id) if hit_cds is not None else None,
                        codon_index_in_cds=None,
                        original_codon=None,
                        mutated_codon=None,
                        amino_acid=None,
                        silent=False,
                        genomic_position=gpos,
                        original_base=orig_b,
                        mutated_base=alt_b,
                        notes=(
                            f"Point mutation {orig_b}->{alt_b} at genomic pos {gpos} removes {enz_def.name} "
                            f"site (non-CDS or no single-base synonymous fix available)."
                        ),
                    )
                    break
            if chosen is not None:
                suggestions.append(chosen)
                break

    return internal_sites, suggestions


def _next_op_id(existing_ops: set[str]) -> str:
    """Return the next deterministic op_NNNN identifier."""
    max_num = 0
    for op_id in existing_ops:
        if op_id.startswith("op_") and op_id[3:].isdigit():
            max_num = max(max_num, int(op_id[3:]))
    return f"op_{max_num + 1:04d}"


def _build_assembled_record(
    inputs: Sequence[_NormalizedInput],
    oriented_parts: Sequence[_OrientedPart],
    assembled_seq: str,
    topology: Topology,
    features: list[Feature],
    product_id: str,
    product_name: str,
    actor: ActorType,
    notes: str,
    params: dict[str, Any],
    primers: list[Primer] | None = None,
    structures_3d: list[Structure3DRef] | None = None,
) -> SequenceRecord:
    """Construct assembled SequenceRecord with multi-parent HistoryNode and preserved ancestors."""
    merged_ancestors: dict[str, AncestorRef] = {}
    ordered_nodes: list[HistoryNode] = []
    seen_ops: set[str] = set()
    parent_refs: list[str] = []

    ordered_inputs = [inputs[op.part.input_index] for op in oriented_parts]
    primary_parent_seq = ordered_inputs[0].seq

    for inp in ordered_inputs:
        rec = inp.record
        if rec is None:
            sha = compute_seq_sha256(inp.seq)
            if sha not in merged_ancestors:
                merged_ancestors[sha] = AncestorRef(
                    name=inp.name,
                    topology=inp.topology,
                    length=len(inp.seq),
                    origin=inp.origin,
                    seq=chunk_sequence_80(inp.seq),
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
                    name=inp.name,
                    topology=rec.topology,
                    length=rec.current.length,
                    origin=inp.origin,
                    seq=chunk_sequence_80(inp.seq),
                )
            if sha not in parent_refs:
                parent_refs.append(sha)
            continue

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
                name=inp.name,
                topology=rec.topology,
                length=rec.current.length,
                origin=inp.origin,
                seq=chunk_sequence_80(inp.seq),
            )
        mapped_head = id_map.get(rec.head_op, rec.head_op)
        if mapped_head not in parent_refs:
            parent_refs.append(mapped_head)

    new_op_id = _next_op_id(seen_ops)
    fwd_ops, rev_ops = _compute_minimal_sequence_ops(primary_parent_seq, assembled_seq)
    merge_node = HistoryNode(
        op=new_op_id,
        parents=parent_refs,
        tool="golden_gate",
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
            primers=list(primers or []),
            structures_3d=list(structures_3d or []),
            methylation={},
            notes=notes or None,
        ),
        ancestors=merged_ancestors,
        history=ordered_nodes,
    )


def execute(
    input_data: InputModel,
    settings: SettingsModel,
    ctx: ActionContext,
) -> OutputModel:
    """Simulate one-pot Type IIS Golden Gate restriction-ligation assembly."""
    inputs = _normalize_inputs(input_data, ctx)
    enzymes = resolve_enzymes([settings.enzyme], catalog=settings.enzyme_catalog, workspace_root=ctx.workspace_root)
    enz_def = enzymes[0]
    if not enz_def.is_type_iis:
        raise ValueError(
            f"Enzyme '{enz_def.name}' (site {enz_def.site}) is not a Type IIS offset-cutting restriction enzyme."
        )

    parts_by_input: list[list[_CandidatePart]] = []
    all_blocked: list[BlockedSite] = []
    warnings: list[str] = []

    for inp in inputs:
        candidates, blocked = _extract_candidate_parts(inp, enz_def, settings)
        all_blocked.extend(blocked)
        parts_by_input.append(candidates)

    if all_blocked:
        warnings.append(
            f"{len(all_blocked)} potential {enz_def.name} site(s) were blocked by host DNA methylation."
        )

    solution, alt_count = _solve_overhang_ring(parts_by_input, settings)
    if solution is None:
        raise BiologicalFailureError(
            f"No closed overhang ring closure found across {len(inputs)} construct(s) using {enz_def.name}.",
            code="NO_GOLDEN_GATE_ASSEMBLY",
        )

    oriented_parts = solution.oriented_parts
    topology = solution.topology
    seq_pieces = [op.seq for op in oriented_parts]
    assembled_seq = "".join(seq_pieces)
    total_len = len(assembled_seq)

    cursors: list[int] = []
    cursor = 0
    for op in oriented_parts:
        cursors.append(cursor)
        cursor += len(op.seq)

    placements: list[GoldenGateFragmentPlacement] = []
    for pos, op in enumerate(oriented_parts):
        part_len = len(op.seq)
        start_pos = cursors[pos]
        end_pos = start_pos + part_len
        placements.append(
            GoldenGateFragmentPlacement(
                input_index=op.part.input_index,
                construct_id=op.part.construct_id,
                orientation=op.orientation,
                excised_length_bp=part_len,
                assembled_start=start_pos,
                assembled_end=end_pos,
                left_overhang=op.left_end.overhang_seq,
                right_overhang=op.right_end.overhang_seq,
                retained_boundary_sites=op.part.retained_boundary_sites,
            )
        )

    # Junction overhang list on the forward assembled ring: junction pos -> pos+1 starts with op_next.left_end.
    num_junctions = len(oriented_parts) if topology == "circular" else len(oriented_parts) - 1
    junction_overhangs: list[str] = []
    junction_positions: list[int] = []
    for pos in range(num_junctions):
        nxt_pos = (pos + 1) % len(oriented_parts)
        junction_overhangs.append(oriented_parts[nxt_pos].left_end.overhang_seq)
        junction_positions.append(cursors[nxt_pos])

    standards_cfg = _load_cloning_standards_toml(settings, ctx)
    ds_name, ds_cfg = _resolve_fidelity_dataset(standards_cfg, settings.fidelity_dataset, enz_def.name)
    per_junction_fids, fidelity_score = _score_junction_fidelities(junction_overhangs, ds_cfg)

    if fidelity_score < settings.min_fidelity:
        raise BiologicalFailureError(
            f"Golden Gate assembly fidelity_score={fidelity_score:.4f} ({ds_name}) is below min_fidelity={settings.min_fidelity:.4f} "
            f"for overhangs {junction_overhangs}.",
            code="LOW_GOLDEN_GATE_FIDELITY",
        )

    standard_valid: bool | None = None
    if settings.standard != "none":
        standard_valid = _validate_cloning_standard(
            overhangs=junction_overhangs,
            enzyme_name=enz_def.name,
            standard=settings.standard,
            cfg=standards_cfg,
        )

    junctions: list[GoldenGateJunctionInfo] = []
    for pos in range(num_junctions):
        nxt_pos = (pos + 1) % len(oriented_parts)
        left_op = oriented_parts[pos]
        right_op = oriented_parts[nxt_pos]
        junctions.append(
            GoldenGateJunctionInfo(
                left_fragment_index=left_op.part.input_index,
                left_construct_id=left_op.part.construct_id,
                right_fragment_index=right_op.part.input_index,
                right_construct_id=right_op.part.construct_id,
                overhang_seq=junction_overhangs[pos],
                overhang_type=right_op.left_end.overhang_type,
                junction_fidelity=per_junction_fids[pos],
                assembled_pos=junction_positions[pos],
            )
        )

    # Remap inherited features onto assembled construct coordinates.
    features: list[Feature] = []
    if settings.inherit_features:
        raw_feats: list[Feature] = []
        for op, part_cursor in zip(oriented_parts, cursors, strict=True):
            for feat in op.features:
                span = feat.end - feat.start if feat.end >= feat.start else (op.part.orig_seq_len - feat.start + feat.end)
                if span <= 0:
                    continue
                if topology == "linear":
                    nstart, nend = part_cursor + feat.start, part_cursor + feat.end
                elif span >= total_len:
                    nstart, nend = 0, total_len
                else:
                    nstart = (part_cursor + feat.start) % total_len
                    nend = nstart + span if nstart + span <= total_len else (nstart + span) % total_len
                quals = dict(feat.qualifiers)
                if "nkl_source_fragment" not in quals:
                    quals["nkl_source_fragment"] = op.part.construct_id
                raw_feats.append(
                    feat.model_copy(
                        update={"start": nstart, "end": nend, "qualifiers": quals},
                        deep=True,
                    )
                )

        merged_feats = _merge_split_features(raw_feats, total_len, topology)
        seen_ids: set[str] = set()
        seen_coords: set[tuple[int, int, Strand, str, str]] = set()
        for feat in merged_feats:
            coord_key = (feat.start, feat.end, feat.strand, feat.type, feat.label)
            if coord_key in seen_coords:
                continue
            seen_coords.add(coord_key)
            fid = feat.id
            if fid in seen_ids:
                idx = 2
                while f"{fid}__{idx}" in seen_ids:
                    idx += 1
                fid = f"{fid}__{idx}"
                feat = feat.model_copy(update={"id": fid})
            seen_ids.add(fid)
            features.append(feat)
        features.sort(key=lambda f: (f.start, f.end, f.strand, f.type, f.id))

    inherited_primers: list[Primer] = []
    inherited_structs: list[Structure3DRef] = []
    if settings.inherit_features:
        for op, part_cursor in zip(oriented_parts, cursors, strict=True):
            for pr in op.primers:
                span = pr.end - pr.start
                if span > 0 and part_cursor + pr.end <= total_len:
                    inherited_primers.append(
                        pr.model_copy(
                            update={"start": part_cursor + pr.start, "end": part_cursor + pr.end},
                            deep=True,
                        )
                    )
            for sr in op.structures_3d:
                span = sr.dna_end - sr.dna_start
                if span > 0 and part_cursor + sr.dna_end <= total_len:
                    inherited_structs.append(
                        sr.model_copy(
                            update={
                                "dna_start": part_cursor + sr.dna_start,
                                "dna_end": part_cursor + sr.dna_end,
                            },
                            deep=True,
                        )
                    )
        inherited_primers.sort(key=lambda p: (p.start, p.end, p.strand, p.name, p.id))
        inherited_structs.sort(key=lambda s: (s.dna_start, s.dna_end, s.source, s.chain, s.id))

    internal_sites, suggestions = _scan_internal_sites_and_domesticate(
        assembled_seq=assembled_seq,
        topology=topology,
        features=features,
        enz_def=enz_def,
        eff_meth=settings.methylation_state,
        settings=settings,
    )
    if internal_sites:
        warnings.append(
            f"Assembled construct retains {len(internal_sites)} internal {enz_def.name} recognition site(s); domestication recommended."
        )
        if settings.require_domesticated:
            raise BiologicalFailureError(
                f"Assembled construct contains {len(internal_sites)} undomesticated internal {enz_def.name} site(s).",
                code="UNDOMESTICATED_INTERNAL_SITE",
            )

    frag_order = [op.part.input_index for op in oriented_parts]
    orientations_out = [op.orientation for op in oriented_parts]
    ordered_ids = [op.part.construct_id for op in oriented_parts]
    product_id = input_data.product_id or f"gg_{enz_def.name}_{'_'.join(ordered_ids)}"
    product_name = input_data.product_name or f"GoldenGate({enz_def.name}: {', '.join(ordered_ids)})"
    summary_notes = (
        f"Golden Gate ({enz_def.name}, {topology}, {total_len} bp, fidelity={fidelity_score:.4f}) "
        f"from {len(oriented_parts)} parts."
    )

    params_summary: dict[str, Any] = {
        "enzyme": enz_def.name,
        "circular_only": settings.circular_only,
        "allow_flip": settings.allow_flip,
        "fidelity_dataset": ds_name,
        "fidelity_score": fidelity_score,
        "standard": settings.standard,
        "fragment_order": frag_order,
        "orientations": orientations_out,
        "overhangs": junction_overhangs,
    }

    assembled_record = _build_assembled_record(
        inputs=inputs,
        oriented_parts=oriented_parts,
        assembled_seq=assembled_seq,
        topology=topology,
        features=features,
        product_id=product_id,
        product_name=product_name,
        actor=input_data.actor,
        notes=summary_notes,
        params=params_summary,
        primers=inherited_primers,
        structures_3d=inherited_structs,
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
        enzyme=enz_def.name,
        fragment_order=frag_order,
        orientations=orientations_out,
        placements=placements,
        junctions=junctions,
        overhangs=junction_overhangs,
        fidelity_dataset=ds_name,
        fidelity_score=fidelity_score,
        standard=settings.standard,
        standard_valid=standard_valid,
        internal_sites=internal_sites,
        domestication_suggestions=suggestions,
        blocked_sites=all_blocked,
        alternative_count=alt_count,
        output_path=saved_path,
        warnings=warnings,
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
