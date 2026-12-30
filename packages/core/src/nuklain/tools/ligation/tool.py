"""Deterministic sticky-end/blunt/Klenow DNA ligation engine and ActionSpec for `ligation`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import copy
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from nuklain.history.dag import _compute_minimal_sequence_ops
from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.model import (
    AncestorRef,
    CurrentState,
    Feature,
    HistoryNode,
    HistoryPatch,
    Primer,
    SequenceRecord,
    Strand,
    Structure3DRef,
    Topology,
    chunk_sequence_80,
    compute_seq_sha256,
    reverse_complement,
)
from nuklain.registry.recorder import BiologicalFailureError
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.digest.enzymes import (
    VALID_DNA_CHARS,
    get_merged_rebase_entry,
    scan_restriction_cuts,
)
from nuklain.tools.digest.schema import EnzymeDefinition, TerminalEnd
from nuklain.tools.digest.tool import (
    build_terminal_end_features,
    extract_terminal_ends_from_record,
    is_terminal_end_feature,
)
from nuklain.tools.ligation.schema import (
    FragmentPlacement,
    InputModel,
    JunctionInfo,
    LigationFragmentSpec,
    OutputModel,
    SettingsModel,
)

_MANIFEST = load_tool_manifest(__file__)

_MAX_SOLUTIONS_TRACKED = 64


@dataclass(frozen=True)
class _ResolvedFrag:
    source_index: int
    id: str
    name: str
    seq: str
    left_end: TerminalEnd
    right_end: TerminalEnd
    features: tuple[Feature, ...]
    primers: tuple[Primer, ...]
    structures_3d: tuple[Structure3DRef, ...]
    source_record: SequenceRecord | None
    origin_label: str
    klenow_treated: bool = False


@dataclass(frozen=True)
class _OrientedFrag:
    base: _ResolvedFrag
    orientation: Strand
    seq: str
    left_end: TerminalEnd
    right_end: TerminalEnd
    features: tuple[Feature, ...]
    primers: tuple[Primer, ...]
    structures_3d: tuple[Structure3DRef, ...]


@dataclass(frozen=True)
class _AssemblyCandidate:
    is_circular: bool
    steps: tuple[tuple[int, Strand], ...]  # (source_index, orientation)
    rank_key: tuple[Any, ...]


def _normalize_dna(seq: str, label: str) -> str:
    cleaned = "".join(seq.split()).upper().replace("U", "T")
    if not cleaned:
        raise ValueError(f"Fragment `{label}` sequence must be non-empty.")
    invalid = sorted({ch for ch in cleaned if ch not in VALID_DNA_CHARS})
    if invalid:
        raise ValueError(f"Fragment `{label}` contains invalid DNA character(s): {invalid}.")
    return cleaned


def _resolve_single_fragment(
    spec: LigationFragmentSpec,
    idx: int,
    ctx: ActionContext,
) -> _ResolvedFrag:
    rec: SequenceRecord | None = spec.record
    origin_label = ""
    if rec is not None:
        origin_label = f"memory:{rec.id}"
    elif spec.input_path is not None:
        resolved = resolve_tool_input_path(spec.input_path, ctx)
        rec = load_sequence(resolved)
        origin_label = str(resolved)
    elif spec.sequence is not None:
        origin_label = f"inline:frag_{idx + 1}"
    else:
        raise ValueError(
            f"Fragment at index {idx} must provide `record`, `input_path`, or `sequence`."
        )

    if rec is not None:
        if rec.molecule != "DNA":
            raise ValueError(f"Fragment `{rec.id}` must be DNA, got molecule={rec.molecule!r}.")
        if rec.topology != "linear":
            raise BiologicalFailureError(
                f"Fragment `{rec.id}` has circular topology and has no free ends to ligate."
            )
        frag_id = spec.id or rec.id
        frag_name = spec.name or rec.name or frag_id
        seq = _normalize_dna(rec.sequence_str(), frag_id)
        rec_left, rec_right = extract_terminal_ends_from_record(rec)
        left_end = spec.left_end or rec_left
        right_end = spec.right_end or rec_right
        user_feats = tuple(
            f.model_copy(deep=True)
            for f in rec.current.features
            if not is_terminal_end_feature(f)
        )
        primers = tuple(p.model_copy(deep=True) for p in rec.current.primers)
        structs = tuple(s.model_copy(deep=True) for s in rec.current.structures_3d)
    else:
        assert spec.sequence is not None
        frag_id = spec.id or f"frag_{idx + 1}"
        frag_name = spec.name or frag_id
        seq = _normalize_dna(spec.sequence, frag_id)
        left_end = spec.left_end or TerminalEnd(overhang_type="blunt", overhang_seq="", phosphorylated=True)
        right_end = spec.right_end or TerminalEnd(overhang_type="blunt", overhang_seq="", phosphorylated=True)
        user_feats = tuple(f.model_copy(deep=True) for f in spec.features if not is_terminal_end_feature(f))
        primers = ()
        structs = ()

    if spec.phosphorylated is not None:
        if spec.left_end is None:
            left_end = left_end.model_copy(update={"phosphorylated": spec.phosphorylated})
        if spec.right_end is None:
            right_end = right_end.model_copy(update={"phosphorylated": spec.phosphorylated})

    return _ResolvedFrag(
        source_index=idx,
        id=frag_id,
        name=frag_name,
        seq=seq,
        left_end=left_end,
        right_end=right_end,
        features=user_feats,
        primers=primers,
        structures_3d=structs,
        source_record=rec,
        origin_label=origin_label,
    )


def _apply_klenow_fill(frag: _ResolvedFrag) -> _ResolvedFrag:
    """Fill in 5' overhangs and chew back 3' overhangs to blunt dsDNA ends."""
    seq = frag.seq
    feats = list(frag.features)
    primers = list(frag.primers)
    structs = list(frag.structures_3d)

    # Left end:
    # - 5prime overhang: top strand already carries the overhang; bottom strand extends to match.
    # - 3prime overhang: bottom strand protrudes; chewed back, leaving top strand unchanged.
    new_left = TerminalEnd(
        overhang_type="blunt",
        overhang_seq="",
        phosphorylated=frag.left_end.phosphorylated,
        enzyme=frag.left_end.enzyme,
    )

    # Right end:
    # - 5prime overhang: bottom strand protrudes (`right_end.overhang_seq`, 5'->3');
    #   Klenow extends top strand by `reverse_complement(overhang_seq)`.
    # - 3prime overhang: top strand protrudes by `len(overhang_seq)`;
    #   Klenow 3'->5' exonuclease chews back top strand to the dsDNA boundary.
    if frag.right_end.overhang_type == "5prime" and frag.right_end.overhang_seq:
        seq = seq + reverse_complement(frag.right_end.overhang_seq, "DNA")
    elif frag.right_end.overhang_type == "3prime" and frag.right_end.overhang_seq:
        k = len(frag.right_end.overhang_seq)
        if k >= len(seq):
            raise BiologicalFailureError(
                f"Klenow chew-back of `{frag.id}` removes entire {len(seq)} bp fragment."
            )
        new_len = len(seq) - k
        seq = seq[:new_len]
        clipped_feats: list[Feature] = []
        for f in feats:
            ns = min(f.start, new_len)
            ne = min(f.end, new_len)
            if ne > ns or (f.start == f.end and f.start <= new_len):
                clipped_feats.append(f.model_copy(update={"start": ns, "end": ne}))
        feats = clipped_feats
        primers = [
            p.model_copy(update={"start": min(p.start, new_len), "end": min(p.end, new_len)})
            for p in primers
            if min(p.end, new_len) > min(p.start, new_len)
        ]
        structs = [
            s.model_copy(update={"dna_start": min(s.dna_start, new_len), "dna_end": min(s.dna_end, new_len)})
            for s in structs
            if min(s.dna_end, new_len) > min(s.dna_start, new_len)
        ]

    new_right = TerminalEnd(
        overhang_type="blunt",
        overhang_seq="",
        phosphorylated=frag.right_end.phosphorylated,
        enzyme=frag.right_end.enzyme,
    )
    return _ResolvedFrag(
        source_index=frag.source_index,
        id=frag.id,
        name=frag.name,
        seq=seq,
        left_end=new_left,
        right_end=new_right,
        features=tuple(feats),
        primers=tuple(primers),
        structures_3d=tuple(structs),
        source_record=frag.source_record,
        origin_label=frag.origin_label,
        klenow_treated=True,
    )


def _orient_fragment(frag: _ResolvedFrag, orientation: Strand) -> _OrientedFrag:
    """Materialize fragment sequence, ends, and coordinates in `+1` or `-1` (flipped) orientation."""
    if orientation == 1:
        return _OrientedFrag(
            base=frag,
            orientation=1,
            seq=frag.seq,
            left_end=frag.left_end,
            right_end=frag.right_end,
            features=frag.features,
            primers=frag.primers,
            structures_3d=frag.structures_3d,
        )

    seq_len = len(frag.seq)
    k_l = len(frag.left_end.overhang_seq) if frag.left_end.overhang_type != "blunt" else 0
    k_r = len(frag.right_end.overhang_seq) if frag.right_end.overhang_type != "blunt" else 0
    core_start = k_l if frag.left_end.overhang_type == "5prime" else 0
    core_end = seq_len - (k_r if frag.right_end.overhang_type == "3prime" else 0)
    if core_start > core_end:
        raise ValueError(
            f"Fragment `{frag.id}` overhangs overlap on a {seq_len} bp fragment and cannot be inverted."
        )

    ds_core = frag.seq[core_start:core_end]
    prefix = frag.right_end.overhang_seq if frag.right_end.overhang_type == "5prime" else ""
    suffix = frag.left_end.overhang_seq if frag.left_end.overhang_type == "3prime" else ""
    new_seq = prefix + reverse_complement(ds_core, "DNA") + suffix
    new_len = len(new_seq)
    p_len = len(prefix)

    def _map_span(s: int, e: int) -> tuple[int, int] | None:
        ns = p_len + (core_end - e)
        ne = p_len + (core_end - s)
        ns_clamped = max(0, min(new_len, ns))
        ne_clamped = max(0, min(new_len, ne))
        if s == e:
            if 0 <= ns <= new_len:
                return ns, ns
            return None
        if ne_clamped <= ns_clamped:
            return None
        return ns_clamped, ne_clamped

    new_feats: list[Feature] = []
    for f in frag.features:
        mapped = _map_span(f.start, f.end)
        if mapped is None:
            continue
        quals = dict(f.qualifiers)
        split_side = quals.get("nkl_split_side")
        if split_side == "left":
            quals["nkl_split_side"] = "right"
        elif split_side == "right":
            quals["nkl_split_side"] = "left"
        new_feats.append(
            f.model_copy(
                deep=True,
                update={
                    "start": mapped[0],
                    "end": mapped[1],
                    "strand": -1 if f.strand == 1 else 1,
                    "qualifiers": quals,
                },
            )
        )

    new_primers: list[Primer] = []
    for p in frag.primers:
        mapped = _map_span(p.start, p.end)
        if mapped is None:
            continue
        new_primers.append(
            p.model_copy(
                deep=True,
                update={
                    "start": mapped[0],
                    "end": mapped[1],
                    "strand": -1 if p.strand == 1 else 1,
                },
            )
        )

    new_structs: list[Structure3DRef] = []
    for s in frag.structures_3d:
        mapped = _map_span(s.dna_start, s.dna_end)
        if mapped is None:
            continue
        new_structs.append(
            s.model_copy(
                deep=True,
                update={"dna_start": mapped[0], "dna_end": mapped[1]},
            )
        )

    return _OrientedFrag(
        base=frag,
        orientation=-1,
        seq=new_seq,
        left_end=frag.right_end.model_copy(),
        right_end=frag.left_end.model_copy(),
        features=tuple(new_feats),
        primers=tuple(new_primers),
        structures_3d=tuple(new_structs),
    )


def ends_compatible(
    left_frag_right_end: TerminalEnd,
    right_frag_left_end: TerminalEnd,
    settings: SettingsModel,
) -> tuple[bool, bool, str]:
    """Check whether `left_frag_right_end` can ligate to `right_frag_left_end`.

    Returns `(compatible, is_nicked, failure_reason)`.
    """
    if left_frag_right_end.overhang_type != right_frag_left_end.overhang_type:
        return (
            False,
            False,
            f"Overhang polarity mismatch: `{left_frag_right_end.overhang_type}` vs `{right_frag_left_end.overhang_type}`.",
        )

    if left_frag_right_end.overhang_type == "blunt":
        if not settings.allow_blunt:
            return False, False, "Blunt-end ligation is disabled (`allow_blunt=false`)."
    else:
        s1 = left_frag_right_end.overhang_seq
        s2 = right_frag_left_end.overhang_seq
        if not s1 or len(s1) != len(s2) or s1 != reverse_complement(s2, "DNA"):
            return (
                False,
                False,
                f"Non-complementary {left_frag_right_end.overhang_type} overhangs: `{s1}` vs `{s2}`.",
            )

    p1 = left_frag_right_end.phosphorylated
    p2 = right_frag_left_end.phosphorylated
    nicked = p1 != p2
    if settings.require_5_phosphate:
        if not p1 and not p2:
            return (
                False,
                False,
                "Missing 5'-phosphate on both joined termini (5'-OH + 5'-OH, e.g., unphosphorylated PCR amplicons "
                "or dephosphorylated rSAP/CIP vector ends): phosphorylate at least one partner with T4 PNK or "
                "5'-phosphorylated primers before ligation.",
            )
        if nicked and not settings.allow_nicked_ligation:
            return (
                False,
                True,
                "Single-strand 5'-phosphate missing (`allow_nicked_ligation=false`; set `allow_nicked_ligation=true` or treat with T4 PNK).",
            )

    return True, nicked, ""


def _resolve_rebase_def(enzyme_name: str) -> EnzymeDefinition | None:
    if not enzyme_name:
        return None
    entry = get_merged_rebase_entry(enzyme_name)
    if entry is None:
        return None
    return EnzymeDefinition.model_validate(entry)


def _circular_window(seq: str, center: int, left_radius: int, right_radius: int, is_circular: bool) -> tuple[str, int]:
    """Extract `[center - left_radius, center + right_radius)` around a ligation junction."""
    n = len(seq)
    if n == 0:
        return "", 0
    if is_circular:
        chars = [seq[(center + offset) % n] for offset in range(-left_radius, right_radius)]
        return "".join(chars), left_radius
    start = max(0, center - left_radius)
    end = min(n, center + right_radius)
    return seq[start:end], center - start


def _diagnose_hybrid_scar(
    *,
    assembled_seq: str,
    is_circular: bool,
    pos: int,
    left_end: TerminalEnd,
    right_end: TerminalEnd,
    klenow_treated: bool,
    j_idx: int,
) -> str | None:
    """Warn when two distinct cohesive enzymes form a non-recuttable hybrid scar (e.g. BamHI + BglII)."""
    e1_name = (left_end.enzyme or "").strip()
    e2_name = (right_end.enzyme or "").strip()
    if klenow_treated or left_end.overhang_type == "blunt" or not e1_name or not e2_name:
        return None
    if e1_name.lower() == e2_name.lower():
        return None
    enz1 = _resolve_rebase_def(e1_name)
    enz2 = _resolve_rebase_def(e2_name)
    if enz1 is None or enz2 is None:
        return None

    radius = max(len(enz1.site), len(enz2.site), 6) + 4
    win_seq, center = _circular_window(assembled_seq, pos, radius, radius, is_circular)
    cuts, _ = scan_restriction_cuts(win_seq, "linear", [enz1, enz2], {})
    cuts_across = any(c.site_start < center < c.site_end for c in cuts)
    if cuts_across:
        return None

    left_bp = max(1, min(len(enz1.site), enz1.cut_top))
    right_bp = max(1, len(enz2.site) - enz2.cut_top) if 0 <= enz2.cut_top < len(enz2.site) else len(enz2.site)
    scar_seq, _ = _circular_window(assembled_seq, pos, left_bp, right_bp, is_circular)
    return (
        f"Hybrid compatible-end scar at junction {j_idx + 1} ({enz1.name} + {enz2.name} -> `{scar_seq}`): "
        f"neither {enz1.name} nor {enz2.name} re-cuts this ligated junction."
    )


def _has_circular_pcr_origin(rec: SequenceRecord | None) -> bool:
    """Return True if record has a PCR/SOE-PCR node amplified from a circular template."""
    if rec is None:
        return False
    has_pcr = any(node.tool in {"pcr", "soe_pcr"} for node in rec.history)
    if not has_pcr:
        return False
    return any(anc.topology == "circular" for anc in rec.ancestors.values()) or any(
        node.params.get("template_topology") == "circular" for node in rec.history
    )


def _search_assemblies(
    oriented_pool: dict[tuple[int, Strand], _OrientedFrag],
    n_frags: int,
    settings: SettingsModel,
) -> list[_AssemblyCandidate]:
    """Deterministically find valid circular and (if allowed) linear assembly paths."""
    allowed_orients: tuple[Strand, ...] = (1, -1) if settings.allow_flip else (1,)
    circular_solutions: list[_AssemblyCandidate] = []
    linear_solutions: list[_AssemblyCandidate] = []

    def _rank(steps: tuple[tuple[int, Strand], ...], is_circ: bool) -> tuple[Any, ...]:
        nick_count = 0
        pairs = list(zip(steps, steps[1:], strict=False))
        if is_circ:
            pairs.append((steps[-1], steps[0]))
        for s_a, s_b in pairs:
            _, is_nick, _ = ends_compatible(
                oriented_pool[s_a].right_end,
                oriented_pool[s_b].left_end,
                settings,
            )
            if is_nick:
                nick_count += 1
        flips = tuple(0 if o == 1 else 1 for _, o in steps)
        order = tuple(idx for idx, _ in steps)
        return (0 if is_circ else 1, nick_count, flips, order)

    # 1. Search closed circular rings, anchored at fragment 0 (+1) to remove cyclic symmetry.
    used = [False] * n_frags
    used[0] = True
    circ_path: list[tuple[int, Strand]] = [(0, 1)]

    def _dfs_circular() -> None:
        if len(circular_solutions) >= _MAX_SOLUTIONS_TRACKED:
            return
        if len(circ_path) == n_frags:
            ok, _, _ = ends_compatible(
                oriented_pool[circ_path[-1]].right_end,
                oriented_pool[circ_path[0]].left_end,
                settings,
            )
            if ok:
                steps_t = tuple(circ_path)
                circular_solutions.append(
                    _AssemblyCandidate(is_circular=True, steps=steps_t, rank_key=_rank(steps_t, True))
                )
            return
        tail = oriented_pool[circ_path[-1]]
        for nxt_idx in range(1, n_frags):
            if used[nxt_idx]:
                continue
            for orient in allowed_orients:
                cand = oriented_pool[(nxt_idx, orient)]
                ok, _, _ = ends_compatible(tail.right_end, cand.left_end, settings)
                if not ok:
                    continue
                used[nxt_idx] = True
                circ_path.append((nxt_idx, orient))
                _dfs_circular()
                circ_path.pop()
                used[nxt_idx] = False
                if len(circular_solutions) >= _MAX_SOLUTIONS_TRACKED:
                    return

    _dfs_circular()
    if circular_solutions:
        circular_solutions.sort(key=lambda c: c.rank_key)
        return circular_solutions

    if settings.circular_only or n_frags < 2:
        return []

    # 2. Search linear concatenations across all starting fragments/orientations,
    # deduplicating physical 180-degree reverse pairs (`A-B` vs `rc(B)-rc(A)`).
    seen_linear_canonical: set[tuple[tuple[int, Strand], ...]] = set()
    used_lin = [False] * n_frags
    lin_path: list[tuple[int, Strand]] = []

    def _canonical_linear_key(steps: tuple[tuple[int, Strand], ...]) -> tuple[tuple[int, Strand], ...]:
        rev_steps: tuple[tuple[int, Strand], ...] = tuple(
            (idx, -1 if o == 1 else 1) for idx, o in reversed(steps)
        )
        return min(steps, rev_steps)

    def _dfs_linear() -> None:
        if len(linear_solutions) >= _MAX_SOLUTIONS_TRACKED:
            return
        if len(lin_path) == n_frags:
            steps_t = tuple(lin_path)
            ckey = _canonical_linear_key(steps_t)
            if ckey not in seen_linear_canonical:
                seen_linear_canonical.add(ckey)
                linear_solutions.append(
                    _AssemblyCandidate(is_circular=False, steps=steps_t, rank_key=_rank(steps_t, False))
                )
            return
        for nxt_idx in range(n_frags):
            if used_lin[nxt_idx]:
                continue
            for orient in allowed_orients:
                if lin_path:
                    tail = oriented_pool[lin_path[-1]]
                    cand = oriented_pool[(nxt_idx, orient)]
                    ok, _, _ = ends_compatible(tail.right_end, cand.left_end, settings)
                    if not ok:
                        continue
                used_lin[nxt_idx] = True
                lin_path.append((nxt_idx, orient))
                _dfs_linear()
                lin_path.pop()
                used_lin[nxt_idx] = False
                if len(linear_solutions) >= _MAX_SOLUTIONS_TRACKED:
                    return

    _dfs_linear()
    linear_solutions.sort(key=lambda c: c.rank_key)
    return linear_solutions


def _diagnose_failure(
    oriented_pool: dict[tuple[int, Strand], _OrientedFrag],
    n_frags: int,
    settings: SettingsModel,
) -> str:
    if n_frags == 1:
        f0 = oriented_pool[(0, 1)]
        _, _, reason = ends_compatible(f0.right_end, f0.left_end, settings)
        return (
            f"Single fragment `{f0.base.id}` cannot self-circularize: {reason}"
        )

    reasons: list[str] = []
    allowed_orients: tuple[Strand, ...] = (1, -1) if settings.allow_flip else (1,)
    for i in range(n_frags):
        for j in range(n_frags):
            if i == j:
                continue
            for o1 in allowed_orients:
                for o2 in allowed_orients:
                    _, _, r = ends_compatible(
                        oriented_pool[(i, o1)].right_end,
                        oriented_pool[(j, o2)].left_end,
                        settings,
                    )
                    if r and r not in reasons:
                        reasons.append(r)
    summary = "; ".join(reasons[:3]) if reasons else "No closed or contiguous path joins all fragments."
    if settings.circular_only:
        return f"No closed circular ligation assembly found for {n_frags} fragment(s) (`circular_only=true`): {summary}"
    return f"No compatible ligation assembly found for {n_frags} fragment(s): {summary}"


def _merge_split_features(
    features: list[Feature],
    *,
    total_len: int,
    topology: Topology,
) -> list[Feature]:
    """Rejoin contiguous split feature segments produced when restriction cuts bisected a parent feature."""
    non_split: list[Feature] = []
    by_parent: dict[str, list[Feature]] = {}
    for f in features:
        pid = f.qualifiers.get("nkl_split_parent_id")
        if isinstance(pid, str) and pid:
            by_parent.setdefault(pid, []).append(f)
        else:
            non_split.append(f)

    merged_out: list[Feature] = list(non_split)
    for pid, parts in sorted(by_parent.items()):
        if len(parts) < 2:
            merged_out.extend(parts)
            continue

        # Attempt contiguous merge if two parts touch at an internal junction or circular origin 0.
        working = sorted(parts, key=lambda item: (item.start, item.end))
        consumed = [False] * len(working)
        results_for_pid: list[Feature] = []

        for i in range(len(working)):
            if consumed[i]:
                continue
            cur = working[i]
            changed = True
            while changed:
                changed = False
                for j in range(len(working)):
                    if i == j or consumed[j]:
                        continue
                    nxt = working[j]
                    if cur.strand != nxt.strand or cur.type != nxt.type:
                        continue
                    if cur.end == nxt.start and nxt.start > cur.start:
                        quals = dict(cur.qualifiers)
                        quals.pop("nkl_split_parent_id", None)
                        quals.pop("nkl_split_orig_len", None)
                        quals.pop("nkl_split_side", None)
                        cur = cur.model_copy(update={"id": pid, "end": nxt.end, "qualifiers": quals})
                        consumed[j] = True
                        changed = True
                        break
                    if topology == "circular" and cur.end == total_len and nxt.start == 0:
                        quals = dict(cur.qualifiers)
                        quals.pop("nkl_split_parent_id", None)
                        quals.pop("nkl_split_orig_len", None)
                        quals.pop("nkl_split_side", None)
                        cur = cur.model_copy(update={"id": pid, "end": nxt.end, "qualifiers": quals})
                        consumed[j] = True
                        changed = True
                        break
            consumed[i] = True
            results_for_pid.append(cur)

        merged_out.extend(results_for_pid)

    # Deduplicate feature IDs deterministically
    used_ids: set[str] = set()
    final_feats: list[Feature] = []
    for f in merged_out:
        fid = f.id
        if fid in used_ids:
            idx = 2
            while f"{fid}_{idx}" in used_ids:
                idx += 1
            fid = f"{fid}_{idx}"
            f = f.model_copy(update={"id": fid})
        used_ids.add(fid)
        final_feats.append(f)

    return final_feats


def _merge_history_and_ancestors(
    placed_frags: Sequence[_OrientedFrag],
    *,
    assembled_seq: str,
    assembled_feats: Sequence[Feature],
    topology: Topology,
    junctions: Sequence[JunctionInfo],
    actor: str,
) -> tuple[dict[str, AncestorRef], list[HistoryNode], str]:
    """Merge upstream fragment DAG branches into a reversible multi-parent `HistoryNode(tool='ligation')`."""
    ancestors: dict[str, AncestorRef] = {}
    merged_history: list[HistoryNode] = []
    parent_ids: list[str] = []
    next_op_idx = 1

    def _alloc_op(existing_ops: set[str]) -> str:
        nonlocal next_op_idx
        while f"op_{next_op_idx:04d}" in existing_ops:
            next_op_idx += 1
        op = f"op_{next_op_idx:04d}"
        existing_ops.add(op)
        next_op_idx += 1
        return op

    allocated_ops: set[str] = set()

    for ofrag in placed_frags:
        rec = ofrag.base.source_record
        if rec is not None:
            for k, anc in rec.ancestors.items():
                if k not in ancestors:
                    ancestors[k] = anc.model_copy(deep=True)
            if rec.history:
                op_remap: dict[str, str] = {}
                for node in rec.history:
                    op_remap[node.op] = _alloc_op(allocated_ops)
                for node in rec.history:
                    remapped_parents = [op_remap.get(p, p) for p in node.parents]
                    merged_history.append(
                        HistoryNode(
                            op=op_remap[node.op],
                            parents=remapped_parents,
                            tool=node.tool,
                            actor=node.actor,
                            timestamp_utc=node.timestamp_utc,
                            params=copy.deepcopy(node.params),
                            patch=node.patch.model_copy(deep=True),
                        )
                    )
                branch_head = op_remap.get(rec.head_op or rec.history[-1].op, rec.history[-1].op)
                if branch_head not in parent_ids:
                    parent_ids.append(branch_head)
                continue

        # Fallback: raw fragment or record with no prior history -> embed as AncestorRef
        raw_seq = ofrag.base.seq
        raw_sha = rec.current.sha256 if rec is not None else compute_seq_sha256(raw_seq)
        if raw_sha not in ancestors:
            ancestors[raw_sha] = AncestorRef(
                name=ofrag.base.name,
                topology=rec.topology if rec is not None else "linear",
                length=len(raw_seq),
                origin=ofrag.base.origin_label,
                seq=chunk_sequence_80(raw_seq),
            )
        if raw_sha not in parent_ids:
            parent_ids.append(raw_sha)

    # Primary parent state (parents[0]) for reversible fwd/rev delta computation
    primary_base = placed_frags[0].base
    primary_seq = primary_base.source_record.sequence_str() if primary_base.source_record else primary_base.seq
    primary_feats = (
        [f for f in primary_base.source_record.current.features]
        if primary_base.source_record is not None
        else list(primary_base.features)
    )

    seq_fwd, seq_rev = _compute_minimal_sequence_ops(primary_seq, assembled_seq)
    feat_del_primary: list[dict[str, Any]] = [{"feat_del": f.id} for f in primary_feats]
    feat_add_primary: list[dict[str, Any]] = [
        {"feat_add": f.model_dump(mode="json", exclude_defaults=True, exclude_none=True)}
        for f in reversed(primary_feats)
    ]
    feat_add_final: list[dict[str, Any]] = [
        {"feat_add": f.model_dump(mode="json", exclude_defaults=True, exclude_none=True)}
        for f in assembled_feats
    ]
    feat_del_final: list[dict[str, Any]] = [{"feat_del": f.id} for f in reversed(assembled_feats)]

    ligation_op = _alloc_op(allocated_ops)
    ligation_node = HistoryNode(
        op=ligation_op,
        parents=parent_ids,
        tool="ligation",
        actor=actor,  # type: ignore[arg-type]
        params={
            "topology": topology,
            "fragments": [
                {"id": ofrag.base.id, "orientation": ofrag.orientation, "length": len(ofrag.seq)}
                for ofrag in placed_frags
            ],
            "junctions": [j.model_dump(mode="json") for j in junctions],
        },
        patch=HistoryPatch(
            fwd=[*feat_del_primary, *seq_fwd, *feat_add_final],
            rev=[*feat_del_final, *seq_rev, *feat_add_primary],
        ),
    )
    merged_history.append(ligation_node)
    return ancestors, merged_history, ligation_op


def execute(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> OutputModel:
    """Assemble sticky-end, blunt, or Klenow-filled DNA fragments with full provenance."""
    specs: list[LigationFragmentSpec] = list(inp.fragments)
    for rec in inp.records:
        specs.append(LigationFragmentSpec(id=rec.id, name=rec.name, record=rec))
    for path in inp.input_paths:
        specs.append(LigationFragmentSpec(input_path=path))

    if not specs:
        raise ValueError("Provide fragments via `fragments`, `records`, or `input_paths` to `ligation`.")

    resolved_frags = [_resolve_single_fragment(spec, i, ctx) for i, spec in enumerate(specs)]
    if settings.allow_klenow_fill:
        resolved_frags = [_apply_klenow_fill(frag) for frag in resolved_frags]

    oriented_pool: dict[tuple[int, Strand], _OrientedFrag] = {}
    for i, frag in enumerate(resolved_frags):
        oriented_pool[(i, 1)] = _orient_fragment(frag, 1)
        if settings.allow_flip:
            oriented_pool[(i, -1)] = _orient_fragment(frag, -1)

    candidates = _search_assemblies(oriented_pool, len(resolved_frags), settings)
    if not candidates:
        raise BiologicalFailureError(_diagnose_failure(oriented_pool, len(resolved_frags), settings))

    winner = candidates[0]
    placed: list[_OrientedFrag] = [oriented_pool[step] for step in winner.steps]
    topology: Topology = "circular" if winner.is_circular else "linear"

    warnings: list[str] = []
    if len(candidates) > 1:
        warnings.append(
            f"Multiple compatible ligation assemblies found ({len(candidates)} solution(s)); "
            "selected canonical forward-ordered assembly."
        )

    assembled_seq = "".join(item.seq for item in placed)
    total_len = len(assembled_seq)

    placements: list[FragmentPlacement] = []
    raw_feats: list[Feature] = []
    raw_primers: list[Primer] = []
    raw_structs: list[Structure3DRef] = []
    cursor = 0

    for frag_idx, ofrag in enumerate(placed):
        flen = len(ofrag.seq)
        placements.append(
            FragmentPlacement(
                fragment_index=frag_idx,
                source_index=ofrag.base.source_index,
                id=ofrag.base.id,
                orientation=ofrag.orientation,
                start=cursor,
                end=cursor + flen,
                length=flen,
            )
        )
        if settings.inherit_features:
            for feat in ofrag.features:
                raw_feats.append(
                    feat.model_copy(
                        deep=True,
                        update={"start": cursor + feat.start, "end": cursor + feat.end},
                    )
                )
            for pr in ofrag.primers:
                raw_primers.append(
                    pr.model_copy(
                        deep=True,
                        update={"start": cursor + pr.start, "end": cursor + pr.end},
                    )
                )
            for st_ref in ofrag.structures_3d:
                raw_structs.append(
                    st_ref.model_copy(
                        deep=True,
                        update={
                            "dna_start": cursor + st_ref.dna_start,
                            "dna_end": cursor + st_ref.dna_end,
                        },
                    )
                )
        cursor += flen

    junctions: list[JunctionInfo] = []
    num_junctions = len(placed) if winner.is_circular else max(0, len(placed) - 1)
    for j_idx in range(num_junctions):
        left_p = placed[j_idx]
        right_p = placed[(j_idx + 1) % len(placed)]
        _, nicked, _ = ends_compatible(left_p.right_end, right_p.left_end, settings)
        pos = placements[j_idx].end % total_len if winner.is_circular else placements[j_idx].end
        if nicked:
            warnings.append(
                f"Nicked junction {j_idx + 1} ({left_p.base.id} -> {right_p.base.id}): "
                "only one strand carries a 5'-phosphate."
            )
        scar_warning = _diagnose_hybrid_scar(
            assembled_seq=assembled_seq,
            is_circular=winner.is_circular,
            pos=pos,
            left_end=left_p.right_end,
            right_end=right_p.left_end,
            klenow_treated=left_p.base.klenow_treated or right_p.base.klenow_treated,
            j_idx=j_idx,
        )
        if scar_warning is not None:
            warnings.append(scar_warning)
        junctions.append(
            JunctionInfo(
                junction_index=j_idx,
                left_fragment_id=left_p.base.id,
                left_orientation=left_p.orientation,
                right_fragment_id=right_p.base.id,
                right_orientation=right_p.orientation,
                position=pos,
                overhang_type=left_p.right_end.overhang_type,
                overhang_seq=right_p.left_end.overhang_seq,
                nicked=nicked,
                klenow_treated=left_p.base.klenow_treated or right_p.base.klenow_treated,
            )
        )

    dpni_frags = [
        ofrag.base.id
        for ofrag in placed
        if _has_circular_pcr_origin(ofrag.base.source_record)
    ]
    if dpni_frags:
        warnings.append(
            f"DpnI cleanup advisory: PCR fragment(s) {', '.join(dpni_frags)} amplified from circular plasmid "
            "template; treat amplicon with DpnI before transformation to eliminate methylated template background."
        )

    final_feats = (
        _merge_split_features(raw_feats, total_len=total_len, topology=topology)
        if settings.inherit_features
        else []
    )

    out_left_end: TerminalEnd | None = None
    out_right_end: TerminalEnd | None = None
    if topology == "linear":
        out_left_end = placed[0].left_end.model_copy()
        out_right_end = placed[-1].right_end.model_copy()
        final_feats = [*final_feats, *build_terminal_end_features(out_left_end, out_right_end, total_len)]

    final_feats.sort(key=lambda f: (f.start, f.end, f.type, f.id))
    raw_primers.sort(key=lambda p: (p.start, p.end, p.strand, p.name, p.id))
    raw_structs.sort(key=lambda s: (s.dna_start, s.dna_end, s.source, s.chain, s.id))

    ancestors, history, head_op = _merge_history_and_ancestors(
        placed,
        assembled_seq=assembled_seq,
        assembled_feats=final_feats,
        topology=topology,
        junctions=junctions,
        actor=inp.actor,
    )

    default_id = "+".join(item.base.id for item in placed)
    product_id = inp.product_id or (f"{default_id}_ligated" if len(default_id) <= 48 else "ligated_construct")
    product_name = inp.product_name or f"Ligated construct ({' + '.join(item.base.id for item in placed)})"

    ligated_record = SequenceRecord(
        id=product_id,
        name=product_name,
        molecule="DNA",
        topology=topology,
        head_op=head_op,
        current=CurrentState(
            length=total_len,
            sha256=compute_seq_sha256(assembled_seq),
            seq=chunk_sequence_80(assembled_seq),
            features=final_feats,
            primers=raw_primers,
            structures_3d=raw_structs,
        ),
        ancestors=ancestors,
        history=history,
    )

    saved_path: Path | None = None
    if inp.output_path is not None:
        saved_path = save_sequence(ligated_record, resolve_tool_output_path(inp.output_path, ctx))

    return OutputModel(
        record=ligated_record,
        topology=topology,
        length=total_len,
        fragment_count=len(placed),
        placements=placements,
        junctions=junctions,
        left_end=out_left_end,
        right_end=out_right_end,
        assembly_count=len(candidates),
        output_path=saved_path,
        warnings=warnings,
    )


SPEC: ActionSpec[InputModel, SettingsModel, OutputModel] = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
