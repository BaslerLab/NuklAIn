"""Immutable forward/reverse delta engine and <1 ms DAG state checkout for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import copy
from collections import deque
from collections.abc import Mapping, Sequence
from typing import Any, Literal

from pydantic import BaseModel, Field

from nuklain.model.intervals import CircularInterval, Topology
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

__all__ = [
    "StateDiff",
    "apply_patch_fwd",
    "apply_patch_rev",
    "checkout_state",
    "diff_ops",
    "diff_states",
    "record_operation",
]

_SUPPORTED_OPS = frozenset({"ins", "del", "rep", "rot", "feat_add", "feat_del"})


class StateDiff(BaseModel):
    """Structured difference and reversible patch between two sequence states."""

    before_op: str | None = None
    after_op: str | None = None
    length_before: int
    length_after: int
    length_delta: int
    sha256_before: str
    sha256_after: str
    sequence_changed: bool
    features_added: list[Feature] = Field(default_factory=list)
    features_removed: list[Feature] = Field(default_factory=list)
    features_modified: list[tuple[Feature, Feature]] = Field(default_factory=list)
    ops_between: list[str] = Field(default_factory=list)
    patch: HistoryPatch = Field(default_factory=HistoryPatch)


def _normalize_seq(text: str) -> str:
    return "".join(text.split()).upper()


def _parse_single_op(op: Mapping[str, Any]) -> tuple[str, Any]:
    if len(op) != 1:
        raise ValueError(f"Patch operation must contain exactly 1 key, got {dict(op)!r}.")
    key, value = next(iter(op.items()))
    if key not in _SUPPORTED_OPS:
        raise ValueError(f"Unsupported patch operation {key!r}.")
    return key, value


def _validate_span(start: int, end: int, seq_len: int, topology: Topology) -> None:
    if isinstance(start, bool) or isinstance(end, bool) or not isinstance(start, int) or not isinstance(end, int):
        raise ValueError(f"Span bounds must be integers, got ({start!r}, {end!r}).")
    if seq_len == 0:
        if start == 0 and end == 0:
            return
        raise ValueError(f"Span [{start}, {end}) out of bounds for empty sequence.")
    if start < 0 or end < 0 or start > seq_len or end > seq_len:
        raise ValueError(f"Span [{start}, {end}) out of bounds for sequence length {seq_len}.")
    if start > end and topology != "circular":
        raise ValueError(f"Origin-wrapping span [{start}, {end}) invalid for linear topology.")
    if start == seq_len and end < seq_len:
        raise ValueError(f"Span start {start} equals sequence length {seq_len}.")


def _rotate_working_state(
    seq: str,
    features: list[Feature],
    primers: list[Primer],
    structures_3d: list[Structure3DRef],
    offset: int,
    topology: Topology,
) -> tuple[str, list[Feature], list[Primer], list[Structure3DRef]]:
    if isinstance(offset, bool) or not isinstance(offset, int):
        raise ValueError(f"Rotation offset must be an integer, got {offset!r}.")
    if offset == 0 or len(seq) == 0:
        if offset != 0 and topology != "circular":
            raise ValueError("Cannot rotate a non-circular sequence.")
        return seq, features, primers, structures_3d
    if topology != "circular":
        raise ValueError("Cannot rotate a linear sequence.")

    seq_len = len(seq)
    shift = offset % seq_len
    if shift == 0:
        return seq, features, primers, structures_3d

    new_seq = seq[shift:] + seq[:shift]
    new_features = [
        f.model_copy(
            update={
                "start": rot.start,
                "end": rot.end,
            }
        )
        for f in features
        for rot in (CircularInterval(start=f.start, end=f.end, strand=f.strand).rotate(offset, seq_len),)
    ]
    new_primers: list[Primer] = []
    for p in primers:
        if p.start == 0 and p.end == 0:
            new_primers.append(p.model_copy())
        else:
            rot_p = CircularInterval(start=p.start, end=p.end, strand=p.strand).rotate(offset, seq_len)
            new_primers.append(p.model_copy(update={"start": rot_p.start, "end": rot_p.end}))

    new_structs: list[Structure3DRef] = []
    for s in structures_3d:
        if s.dna_start == 0 and s.dna_end == 0:
            new_structs.append(s.model_copy())
        else:
            rot_s = CircularInterval(start=s.dna_start, end=s.dna_end, strand=1).rotate(offset, seq_len)
            new_structs.append(s.model_copy(update={"dna_start": rot_s.start, "dna_end": rot_s.end}))

    return new_seq, new_features, new_primers, new_structs


def _apply_op_with_inverse(
    seq: str,
    features: list[Feature],
    primers: list[Primer],
    structures_3d: list[Structure3DRef],
    op: Mapping[str, Any],
    topology: Topology,
) -> tuple[str, list[Feature], list[Primer], list[Structure3DRef], list[dict[str, Any]]]:
    """Apply a single patch op to mutable working copies and return `(..., inverse_ops)`."""
    kind, arg = _parse_single_op(op)
    inv: list[dict[str, Any]]

    if kind == "ins":
        if not isinstance(arg, (list, tuple)) or len(arg) != 2:
            raise ValueError(f"`ins` expects [pos, seq_str], got {arg!r}.")
        pos, raw_text = arg
        if isinstance(pos, bool) or not isinstance(pos, int):
            raise ValueError(f"`ins` position must be int, got {pos!r}.")
        if pos < 0 or pos > len(seq):
            raise ValueError(f"`ins` position {pos} out of bounds for length {len(seq)}.")
        ins_text = _normalize_seq(str(raw_text))
        new_seq = seq[:pos] + ins_text + seq[pos:]
        inv = [{"del": [pos, pos + len(ins_text)]}]
        return new_seq, features, primers, structures_3d, inv

    if kind == "del":
        if not isinstance(arg, (list, tuple)) or len(arg) != 2:
            raise ValueError(f"`del` expects [start, end], got {arg!r}.")
        start, end = arg
        _validate_span(start, end, len(seq), topology)
        if start <= end:
            deleted = seq[start:end]
            new_seq = seq[:start] + seq[end:]
            inv = [{"ins": [start, deleted]}]
        else:
            deleted_tail = seq[start:]
            deleted_head = seq[:end]
            remaining = seq[end:start]
            new_seq = remaining
            inv = []
            if deleted_head:
                inv.append({"ins": [0, deleted_head]})
            if deleted_tail:
                inv.append({"ins": [len(remaining) + len(deleted_head), deleted_tail]})
            if not inv:
                inv.append({"ins": [0, ""]})
        return new_seq, features, primers, structures_3d, inv

    if kind == "rep":
        if not isinstance(arg, (list, tuple)) or len(arg) != 3:
            raise ValueError(f"`rep` expects [start, end, new_seq], got {arg!r}.")
        start, end, raw_text = arg
        _validate_span(start, end, len(seq), topology)
        rep_text = _normalize_seq(str(raw_text))
        if start <= end:
            old_text = seq[start:end]
            new_seq = seq[:start] + rep_text + seq[end:]
            inv = [{"rep": [start, start + len(rep_text), old_text]}]
        else:
            tail_len = len(seq) - start
            old_tail = seq[start:]
            old_head = seq[:end]
            remaining = seq[end:start]
            if len(rep_text) == tail_len + end:
                new_seq = rep_text[tail_len:] + remaining + rep_text[:tail_len]
                inv = [{"rep": [start, end, old_tail + old_head]}]
            else:
                new_seq = rep_text + remaining
                inv = [{"del": [0, len(rep_text)]}]
                if old_head:
                    inv.append({"ins": [0, old_head]})
                if old_tail:
                    inv.append({"ins": [len(remaining) + len(old_head), old_tail]})
        return new_seq, features, primers, structures_3d, inv

    if kind == "rot":
        offset = arg[0] if isinstance(arg, (list, tuple)) and len(arg) == 1 else arg
        new_seq, new_feats, new_primers, new_structs = _rotate_working_state(
            seq, features, primers, structures_3d, offset, topology
        )
        inv = [{"rot": -int(offset)}]
        return new_seq, new_feats, new_primers, new_structs, inv

    if kind == "feat_add":
        feat = arg.model_copy(deep=True) if isinstance(arg, Feature) else Feature.model_validate(arg)
        if any(existing.id == feat.id for existing in features):
            raise ValueError(f"Cannot add duplicate feature id {feat.id!r}.")
        new_feats = [*features, feat]
        return seq, new_feats, primers, structures_3d, [{"feat_del": feat.id}]

    # kind == "feat_del"
    if isinstance(arg, str):
        target_id = arg
    elif isinstance(arg, Feature):
        target_id = arg.id
    elif isinstance(arg, Mapping) and "id" in arg:
        target_id = str(arg["id"])
    else:
        raise ValueError(f"`feat_del` expects feature id or dict with 'id', got {arg!r}.")

    removed: Feature | None = None
    remaining_feats: list[Feature] = []
    for f in features:
        if f.id == target_id and removed is None:
            removed = f
        else:
            remaining_feats.append(f)
    if removed is None:
        raise ValueError(f"Cannot delete unknown feature id {target_id!r}.")
    dumped = removed.model_dump(mode="json", exclude_defaults=True, exclude_none=True)
    return seq, remaining_feats, primers, structures_3d, [{"feat_add": dumped}]


def _apply_ops_sequence(
    seq: str,
    features: list[Feature],
    primers: list[Primer],
    structures_3d: list[Structure3DRef],
    ops: Sequence[Mapping[str, Any]],
    topology: Topology,
) -> tuple[str, list[Feature], list[Primer], list[Structure3DRef], list[dict[str, Any]]]:
    """Apply a list of delta operations sequentially and return the composed reverse ops."""
    cur_seq = seq
    cur_feats = list(features)
    cur_primers = list(primers)
    cur_structs = list(structures_3d)
    rev_groups: list[list[dict[str, Any]]] = []

    for op in ops:
        cur_seq, cur_feats, cur_primers, cur_structs, inv_ops = _apply_op_with_inverse(
            cur_seq, cur_feats, cur_primers, cur_structs, op, topology
        )
        rev_groups.append(inv_ops)

    # Reverse step order so rev executes from last forward op back to first.
    composed_rev: list[dict[str, Any]] = []
    for group in reversed(rev_groups):
        composed_rev.extend(group)
    return cur_seq, cur_feats, cur_primers, cur_structs, composed_rev


def _invert_self_invertible_fwd(ops: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    """Fallback inversion when a `HistoryPatch` omitted `rev` for self-invertible ops."""
    rev: list[dict[str, Any]] = []
    for op in reversed(ops):
        kind, arg = _parse_single_op(op)
        if kind == "ins":
            pos, text = arg
            ins_len = len(_normalize_seq(str(text)))
            rev.append({"del": [pos, pos + ins_len]})
        elif kind == "rot":
            offset = arg[0] if isinstance(arg, (list, tuple)) and len(arg) == 1 else arg
            rev.append({"rot": -int(offset)})
        elif kind == "feat_add":
            feat_id = arg.id if isinstance(arg, Feature) else str(arg["id"])
            rev.append({"feat_del": feat_id})
        else:
            raise ValueError(
                f"Cannot invert patch operation {kind!r} without an explicit `rev` patch."
            )
    return rev


def _materialize_record(
    template: SequenceRecord,
    seq: str,
    features: list[Feature],
    primers: list[Primer],
    structures_3d: list[Structure3DRef],
    *,
    head_op: str | None,
    history: list[HistoryNode] | None = None,
    ancestors: dict[str, AncestorRef] | None = None,
) -> SequenceRecord:
    """Build a fresh immutable `SequenceRecord` from finalized working state."""
    sorted_feats = sorted(features, key=lambda f: (f.start, f.end, f.type, f.id))
    sorted_primers = sorted(primers, key=lambda p: (p.start, p.end, p.strand, p.name, p.id))
    sorted_structs = sorted(
        structures_3d, key=lambda s: (s.dna_start, s.dna_end, s.source, s.chain, s.id)
    )
    new_current = CurrentState(
        length=len(seq),
        sha256=compute_seq_sha256(seq),
        seq=chunk_sequence_80(seq),
        features=[f.model_copy(deep=True) for f in sorted_feats],
        primers=[p.model_copy(deep=True) for p in sorted_primers],
        structures_3d=[s.model_copy(deep=True) for s in sorted_structs],
        methylation=dict(template.current.methylation),
        notes=template.current.notes,
    )
    return SequenceRecord(
        schema=template.schema_version,
        id=template.id,
        name=template.name,
        molecule=template.molecule,
        topology=template.topology,
        head_op=head_op,
        current=new_current,
        ancestors=(
            {k: v.model_copy(deep=True) for k, v in ancestors.items()}
            if ancestors is not None
            else {k: v.model_copy(deep=True) for k, v in template.ancestors.items()}
        ),
        history=(
            [n.model_copy(deep=True) for n in history]
            if history is not None
            else [n.model_copy(deep=True) for n in template.history]
        ),
    )


def apply_patch_fwd(
    record: SequenceRecord,
    patch: HistoryPatch | Sequence[Mapping[str, Any]],
) -> SequenceRecord:
    """Immutably apply forward delta operations to `record.current`."""
    ops: Sequence[Mapping[str, Any]] = patch.fwd if isinstance(patch, HistoryPatch) else patch
    seq, feats, primers, structs, _ = _apply_ops_sequence(
        record.sequence_str(),
        record.current.features,
        record.current.primers,
        record.current.structures_3d,
        ops,
        record.topology,
    )
    return _materialize_record(
        record,
        seq,
        feats,
        primers,
        structs,
        head_op=record.head_op,
    )


def apply_patch_rev(
    record: SequenceRecord,
    patch: HistoryPatch | Sequence[Mapping[str, Any]],
) -> SequenceRecord:
    """Immutably apply reverse delta operations to `record.current`."""
    if isinstance(patch, HistoryPatch):
        if patch.rev:
            ops: Sequence[Mapping[str, Any]] = patch.rev
        elif patch.fwd:
            ops = _invert_self_invertible_fwd(patch.fwd)
        else:
            ops = ()
    else:
        ops = patch

    seq, feats, primers, structs, _ = _apply_ops_sequence(
        record.sequence_str(),
        record.current.features,
        record.current.primers,
        record.current.structures_3d,
        ops,
        record.topology,
    )
    return _materialize_record(
        record,
        seq,
        feats,
        primers,
        structs,
        head_op=record.head_op,
    )


def _next_op_id(history: Sequence[HistoryNode]) -> str:
    existing = {node.op for node in history}
    idx = len(history) + 1
    while f"op_{idx:04d}" in existing:
        idx += 1
    return f"op_{idx:04d}"


def record_operation(
    record: SequenceRecord,
    *,
    tool: str,
    patch: HistoryPatch | Sequence[Mapping[str, Any]] | None = None,
    fwd: Sequence[Mapping[str, Any]] | None = None,
    rev: Sequence[Mapping[str, Any]] | None = None,
    op_id: str | None = None,
    parents: list[str] | None = None,
    actor: Literal["user", "agent", "pipeline"] = "user",
    params: Mapping[str, Any] | None = None,
    timestamp_utc: str | None = None,
    ancestors: Mapping[str, AncestorRef] | None = None,
) -> SequenceRecord:
    """Apply a forward edit, auto-compute exact `rev` if absent, and append a `HistoryNode`."""
    if patch is not None and fwd is not None:
        raise ValueError("Provide either `patch` or `fwd`, not both.")

    if isinstance(patch, HistoryPatch):
        fwd_ops = [copy.deepcopy(dict(op)) for op in patch.fwd]
        explicit_rev = [copy.deepcopy(dict(op)) for op in patch.rev]
    elif patch is not None:
        fwd_ops = [copy.deepcopy(dict(op)) for op in patch]
        explicit_rev = [copy.deepcopy(dict(op)) for op in rev] if rev else []
    elif fwd is not None:
        fwd_ops = [copy.deepcopy(dict(op)) for op in fwd]
        explicit_rev = [copy.deepcopy(dict(op)) for op in rev] if rev else []
    else:
        fwd_ops = []
        explicit_rev = [copy.deepcopy(dict(op)) for op in rev] if rev else []

    seq, feats, primers, structs, computed_rev = _apply_ops_sequence(
        record.sequence_str(),
        record.current.features,
        record.current.primers,
        record.current.structures_3d,
        fwd_ops,
        record.topology,
    )

    final_rev = explicit_rev if explicit_rev else computed_rev
    resolved_op = op_id if op_id is not None else _next_op_id(record.history)
    if any(n.op == resolved_op for n in record.history):
        raise ValueError(f"Duplicate history operation id {resolved_op!r}.")

    merged_ancestors = {k: v.model_copy(deep=True) for k, v in record.ancestors.items()}
    if ancestors:
        for k, v in ancestors.items():
            merged_ancestors[k] = v.model_copy(deep=True)

    if parents is not None:
        resolved_parents = list(parents)
    elif record.head_op is not None:
        resolved_parents = [record.head_op]
    elif not record.history and merged_ancestors:
        resolved_parents = sorted(merged_ancestors.keys())
    else:
        resolved_parents = []

    node = HistoryNode(
        op=resolved_op,
        parents=resolved_parents,
        tool=tool,
        actor=actor,
        timestamp_utc=timestamp_utc,
        params=copy.deepcopy(dict(params)) if params else {},
        patch=HistoryPatch(fwd=fwd_ops, rev=final_rev),
    )
    new_history = [n.model_copy(deep=True) for n in record.history]
    new_history.append(node)

    return _materialize_record(
        record,
        seq,
        feats,
        primers,
        structs,
        head_op=resolved_op,
        history=new_history,
        ancestors=merged_ancestors,
    )


def _find_reversible_steps(
    record: SequenceRecord,
    start_op: str | None,
    target_op: str | None,
) -> list[tuple[Literal["fwd", "rev"], HistoryNode]] | None:
    """BFS shortest path of reversible `(direction, node)` steps from `start_op` to `target_op`."""
    node_by_op = {n.op: n for n in record.history}
    adj: dict[str | None, list[tuple[str | None, Literal["fwd", "rev"], HistoryNode]]] = {}

    for node in record.history:
        parent_id: str | None = node.parents[0] if node.parents else None
        # Forward edge: parent -> node.op; Reverse edge: node.op -> parent
        adj.setdefault(parent_id, []).append((node.op, "fwd", node))
        adj.setdefault(node.op, []).append((parent_id, "rev", node))

    root_sentinel_targets: set[str | None] = {None}
    if target_op is None:
        for node in record.history:
            p0 = node.parents[0] if node.parents else None
            if p0 is None or p0 not in node_by_op:
                root_sentinel_targets.add(p0)

    def _is_goal(state_id: str | None) -> bool:
        if target_op is None:
            return state_id in root_sentinel_targets
        return state_id == target_op

    if _is_goal(start_op):
        return []

    queue: deque[str | None] = deque([start_op])
    prev: dict[str | None, tuple[str | None, Literal["fwd", "rev"], HistoryNode] | None] = {
        start_op: None
    }

    goal_state: str | None = None
    found = False
    while queue:
        cur = queue.popleft()
        for nxt, direction, node in adj.get(cur, ()):
            if nxt in prev:
                continue
            prev[nxt] = (cur, direction, node)
            if _is_goal(nxt):
                goal_state = nxt
                found = True
                break
            queue.append(nxt)
        if found:
            break

    if not found:
        return None

    steps: list[tuple[Literal["fwd", "rev"], HistoryNode]] = []
    cursor = goal_state
    while True:
        edge = prev[cursor]
        if edge is None:
            break
        parent_cursor, direction, node = edge
        steps.append((direction, node))
        cursor = parent_cursor
    steps.reverse()
    return steps


def _checkout_from_embedded_ancestor(
    record: SequenceRecord,
    target_op_id: str,
) -> SequenceRecord | None:
    """Fallback checkout for secondary DAG branches whose root `AncestorRef` embeds `seq`."""
    children: dict[str, list[HistoryNode]] = {}
    for node in record.history:
        for p in node.parents:
            children.setdefault(p, []).append(node)

    for anc_key, anc_ref in record.ancestors.items():
        if anc_ref.seq is None:
            continue
        queue: deque[str] = deque([anc_key])
        parent_edge: dict[str, tuple[str, HistoryNode] | None] = {anc_key: None}
        found = False
        while queue:
            cur = queue.popleft()
            if cur == target_op_id:
                found = True
                break
            for child in children.get(cur, ()):
                if child.op not in parent_edge:
                    parent_edge[child.op] = (cur, child)
                    queue.append(child.op)
        if found:
            path_nodes: list[HistoryNode] = []
            cur_id = target_op_id
            while True:
                info = parent_edge[cur_id]
                if info is None:
                    break
                prev_id, node = info
                path_nodes.append(node)
                cur_id = prev_id
            path_nodes.reverse()

            seq = "".join(anc_ref.seq)
            feats: list[Feature] = []
            primers: list[Primer] = []
            structs: list[Structure3DRef] = []
            for node in path_nodes:
                seq, feats, primers, structs, _ = _apply_ops_sequence(
                    seq, feats, primers, structs, node.patch.fwd, anc_ref.topology
                )
            return _materialize_record(
                record,
                seq,
                feats,
                primers,
                structs,
                head_op=target_op_id,
            )
    return None


def checkout_state(record: SequenceRecord, target_op_id: str | None) -> SequenceRecord:
    """Non-destructively reconstruct the sequence & feature state at `target_op_id` in <1 ms."""
    if target_op_id == record.head_op:
        return record.model_copy(deep=True)

    node_by_op = {n.op: n for n in record.history}
    if (
        target_op_id is not None
        and target_op_id not in node_by_op
        and target_op_id not in record.ancestors
    ):
        raise KeyError(f"Unknown history target operation: {target_op_id!r}.")

    steps = _find_reversible_steps(record, record.head_op, target_op_id)
    if steps is not None:
        seq = "".join(record.current.seq)
        feats = list(record.current.features)
        primers = list(record.current.primers)
        structs = list(record.current.structures_3d)
        topology = record.topology

        for direction, node in steps:
            if direction == "fwd":
                ops: Sequence[Mapping[str, Any]] = node.patch.fwd
            else:
                ops = (
                    node.patch.rev
                    if node.patch.rev
                    else (_invert_self_invertible_fwd(node.patch.fwd) if node.patch.fwd else ())
                )
            for op in ops:
                seq, feats, primers, structs, _ = _apply_op_with_inverse(
                    seq, feats, primers, structs, op, topology
                )

        new_head = None if target_op_id in record.ancestors else target_op_id
        return _materialize_record(
            record,
            seq,
            feats,
            primers,
            structs,
            head_op=new_head,
        )

    if target_op_id is not None and target_op_id in node_by_op:
        reconstructed = _checkout_from_embedded_ancestor(record, target_op_id)
        if reconstructed is not None:
            return reconstructed

    raise ValueError(
        f"Cannot reach target operation {target_op_id!r} from head_op {record.head_op!r}."
    )


def _compute_minimal_sequence_ops(
    seq_a: str, seq_b: str
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Compute minimal single-hunk `(fwd, rev)` patch transforming `seq_a` into `seq_b`."""
    if seq_a == seq_b:
        return [], []

    len_a = len(seq_a)
    len_b = len(seq_b)
    min_len = min(len_a, len_b)

    prefix = 0
    while prefix < min_len and seq_a[prefix] == seq_b[prefix]:
        prefix += 1

    suffix = 0
    max_suffix = min_len - prefix
    while suffix < max_suffix and seq_a[len_a - 1 - suffix] == seq_b[len_b - 1 - suffix]:
        suffix += 1

    mid_a = seq_a[prefix : len_a - suffix]
    mid_b = seq_b[prefix : len_b - suffix]

    if not mid_a:
        fwd: list[dict[str, Any]] = [{"ins": [prefix, mid_b]}]
        rev: list[dict[str, Any]] = [{"del": [prefix, prefix + len(mid_b)]}]
        return fwd, rev
    if not mid_b:
        fwd = [{"del": [prefix, len_a - suffix]}]
        rev = [{"ins": [prefix, mid_a]}]
        return fwd, rev
    fwd = [{"rep": [prefix, len_a - suffix, mid_b]}]
    rev = [{"rep": [prefix, prefix + len(mid_b), mid_a]}]
    return fwd, rev


def diff_states(before: SequenceRecord, after: SequenceRecord) -> StateDiff:
    """Compute sequence, feature, and reversible delta diff between two `SequenceRecord`s."""
    seq_a = before.sequence_str()
    seq_b = after.sequence_str()
    fwd_ops, rev_ops = _compute_minimal_sequence_ops(seq_a, seq_b)

    feats_a = {f.id: f for f in before.current.features}
    feats_b = {f.id: f for f in after.current.features}

    removed: list[Feature] = []
    added: list[Feature] = []
    modified: list[tuple[Feature, Feature]] = []

    for fid in sorted(set(feats_a) | set(feats_b)):
        fa = feats_a.get(fid)
        fb = feats_b.get(fid)
        if fa is not None and fb is None:
            removed.append(fa.model_copy(deep=True))
            fwd_ops.append({"feat_del": fid})
            rev_ops.insert(
                0,
                {"feat_add": fa.model_dump(mode="json", exclude_defaults=True, exclude_none=True)},
            )
        elif fa is None and fb is not None:
            added.append(fb.model_copy(deep=True))
            fwd_ops.append(
                {"feat_add": fb.model_dump(mode="json", exclude_defaults=True, exclude_none=True)}
            )
            rev_ops.insert(0, {"feat_del": fid})
        elif fa is not None and fb is not None and fa != fb:
            modified.append((fa.model_copy(deep=True), fb.model_copy(deep=True)))
            fwd_ops.append({"feat_del": fid})
            fwd_ops.append(
                {"feat_add": fb.model_dump(mode="json", exclude_defaults=True, exclude_none=True)}
            )
            rev_ops.insert(
                0,
                {"feat_add": fa.model_dump(mode="json", exclude_defaults=True, exclude_none=True)},
            )
            rev_ops.insert(0, {"feat_del": fid})

    ops_between: list[str] = []
    ref_record = after if len(after.history) >= len(before.history) else before
    if before.head_op != after.head_op:
        steps = _find_reversible_steps(ref_record, before.head_op, after.head_op)
        if steps is not None:
            ops_between = [node.op for _, node in steps]

    return StateDiff(
        before_op=before.head_op,
        after_op=after.head_op,
        length_before=before.current.length,
        length_after=after.current.length,
        length_delta=after.current.length - before.current.length,
        sha256_before=before.current.sha256,
        sha256_after=after.current.sha256,
        sequence_changed=(before.current.sha256 != after.current.sha256),
        features_added=added,
        features_removed=removed,
        features_modified=modified,
        ops_between=ops_between,
        patch=HistoryPatch(fwd=fwd_ops, rev=rev_ops),
    )


def diff_ops(
    record: SequenceRecord,
    from_op_id: str | None,
    to_op_id: str | None,
) -> StateDiff:
    """Compute `StateDiff` between two operation IDs inside the same `SequenceRecord` DAG."""
    before = checkout_state(record, from_op_id)
    after = checkout_state(record, to_op_id)
    return diff_states(before, after)
