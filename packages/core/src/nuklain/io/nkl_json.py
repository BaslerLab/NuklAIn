"""Record-Compact Deterministic JSON serializer (`.nkl` and `.nkl.gz`) for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import gzip
import heapq
import json
from collections.abc import Mapping
from pathlib import Path
from typing import Any

from nuklain.model.sequence import (
    AncestorRef,
    Feature,
    HistoryNode,
    Primer,
    SequenceRecord,
    Structure3DRef,
    chunk_sequence_80,
)

__all__ = [
    "dumps_nkl",
    "load_nkl",
    "loads_nkl",
    "save_nkl",
]


def _compact_json(obj: Any) -> str:
    """Serialize one JSON value as a deterministic single-line compact string."""
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def _dump_model_compact(model: Any) -> dict[str, Any]:
    """Dump a Pydantic model omitting defaults and None values with JSON-safe primitives."""
    dumped = model.model_dump(mode="json", by_alias=True, exclude_defaults=True, exclude_none=True)
    if not isinstance(dumped, dict):  # pragma: no cover - defensive guard
        raise TypeError("Expected Pydantic model dump to return a dict.")
    return dumped


def _sort_features(features: list[Feature]) -> list[Feature]:
    return sorted(features, key=lambda f: (f.start, f.end, f.type, f.id))


def _sort_primers(primers: list[Primer]) -> list[Primer]:
    return sorted(primers, key=lambda p: (p.start, p.end, p.strand, p.name, p.id))


def _sort_structures(structures: list[Structure3DRef]) -> list[Structure3DRef]:
    return sorted(structures, key=lambda s: (s.dna_start, s.dna_end, s.source, s.chain, s.id))


def _toposort_history(history: list[HistoryNode]) -> list[HistoryNode]:
    """Sort history nodes in deterministic topological DAG order (parents before children)."""
    if len(history) <= 1:
        return list(history)

    node_by_op: dict[str, HistoryNode] = {}
    duplicates: list[HistoryNode] = []
    for node in history:
        if node.op in node_by_op:
            duplicates.append(node)
        else:
            node_by_op[node.op] = node

    in_degree: dict[str, int] = {op: 0 for op in node_by_op}
    children: dict[str, list[str]] = {op: [] for op in node_by_op}

    for node in node_by_op.values():
        seen_parents: set[str] = set()
        for parent_op in node.parents:
            if parent_op in node_by_op and parent_op != node.op and parent_op not in seen_parents:
                seen_parents.add(parent_op)
                in_degree[node.op] += 1
                children[parent_op].append(node.op)

    heap: list[str] = [op for op, deg in in_degree.items() if deg == 0]
    heapq.heapify(heap)

    ordered: list[HistoryNode] = []
    visited: set[str] = set()

    while heap:
        op = heapq.heappop(heap)
        visited.add(op)
        ordered.append(node_by_op[op])
        for child_op in children[op]:
            in_degree[child_op] -= 1
            if in_degree[child_op] == 0:
                heapq.heappush(heap, child_op)

    # Append any remaining nodes (only possible on malformed cyclic input) deterministically.
    if len(visited) < len(node_by_op):
        for op in sorted(node_by_op):
            if op not in visited:
                ordered.append(node_by_op[op])

    if duplicates:
        ordered.extend(sorted(duplicates, key=lambda n: n.op))
    return ordered


def _format_current(record: SequenceRecord) -> list[str]:
    """Render the `current` JSON object lines with 80-col seq and compact one-line arrays."""
    cur = record.current
    seq_chunks = chunk_sequence_80("".join(cur.seq))

    fields: list[str] = [
        f'    "length": {cur.length}',
        f'    "sha256": {json.dumps(cur.sha256, ensure_ascii=False)}',
    ]

    if seq_chunks:
        seq_lines = ",\n".join(
            f"      {json.dumps(chunk, ensure_ascii=False)}" for chunk in seq_chunks
        )
        fields.append(f'    "seq": [\n{seq_lines}\n    ]')
    else:
        fields.append('    "seq": []')

    if cur.features:
        feat_lines = ",\n".join(
            f"      {_compact_json(_dump_model_compact(feat))}"
            for feat in _sort_features(cur.features)
        )
        fields.append(f'    "features": [\n{feat_lines}\n    ]')

    if cur.primers:
        primer_lines = ",\n".join(
            f"      {_compact_json(_dump_model_compact(primer))}"
            for primer in _sort_primers(cur.primers)
        )
        fields.append(f'    "primers": [\n{primer_lines}\n    ]')

    if cur.structures_3d:
        struct_lines = ",\n".join(
            f"      {_compact_json(_dump_model_compact(struct))}"
            for struct in _sort_structures(cur.structures_3d)
        )
        fields.append(f'    "structures_3d": [\n{struct_lines}\n    ]')

    if cur.methylation:
        sorted_meth = {k: cur.methylation[k] for k in sorted(cur.methylation)}
        fields.append(f'    "methylation": {_compact_json(sorted_meth)}')

    if cur.notes is not None:
        fields.append(f'    "notes": {json.dumps(cur.notes, ensure_ascii=False)}')

    return ['  "current": {', ",\n".join(fields), "  }"]


def _format_ancestors(
    ancestors: Mapping[str, AncestorRef], *, embed_ancestors: bool
) -> list[str]:
    """Render deterministic `ancestors` entries as single-line compact objects."""
    entries: list[str] = []
    for sha_key in sorted(ancestors):
        ref = ancestors[sha_key]
        if not embed_ancestors and ref.seq is not None:
            ref = ref.model_copy(update={"seq": None})
        elif ref.seq is not None:
            ref = ref.model_copy(update={"seq": chunk_sequence_80("".join(ref.seq))})
        dumped = _dump_model_compact(ref)
        entries.append(f"    {json.dumps(sha_key, ensure_ascii=False)}: {_compact_json(dumped)}")
    return ['  "ancestors": {', ",\n".join(entries), "  }"]


def _format_history(history: list[HistoryNode]) -> list[str]:
    """Render `history` nodes in topological DAG order, one compact JSON line per op."""
    ordered = _toposort_history(history)
    entries = [f"    {_compact_json(_dump_model_compact(node))}" for node in ordered]
    return ['  "history": [', ",\n".join(entries), "  ]"]


def dumps_nkl(
    record: SequenceRecord,
    *,
    include_history: bool = True,
    embed_ancestors: bool = True,
) -> str:
    """Serialize a `SequenceRecord` into Record-Compact Deterministic `.nkl` JSON."""
    top_blocks: list[str] = [
        f'  "schema": {json.dumps(record.schema_version, ensure_ascii=False)}',
        f'  "id": {json.dumps(record.id, ensure_ascii=False)}',
    ]

    if record.name is not None:
        top_blocks.append(f'  "name": {json.dumps(record.name, ensure_ascii=False)}')
    if record.molecule != "DNA":
        top_blocks.append(f'  "molecule": {json.dumps(record.molecule, ensure_ascii=False)}')
    if record.topology != "circular":
        top_blocks.append(f'  "topology": {json.dumps(record.topology, ensure_ascii=False)}')
    if record.head_op is not None:
        top_blocks.append(f'  "head_op": {json.dumps(record.head_op, ensure_ascii=False)}')

    top_blocks.append("\n".join(_format_current(record)))

    if record.ancestors:
        top_blocks.append("\n".join(_format_ancestors(record.ancestors, embed_ancestors=embed_ancestors)))

    if include_history and record.history:
        top_blocks.append("\n".join(_format_history(record.history)))

    return "{\n" + ",\n".join(top_blocks) + "\n}\n"


def loads_nkl(data: str | bytes) -> SequenceRecord:
    """Deserialize `.nkl` JSON (or gzip-compressed `.nkl.gz` bytes) into `SequenceRecord`."""
    if isinstance(data, bytes):
        if data.startswith(b"\x1f\x8b"):
            text = gzip.decompress(data).decode("utf-8")
        else:
            text = data.decode("utf-8")
    else:
        text = data

    parsed = json.loads(text)
    if not isinstance(parsed, dict):
        raise ValueError("NKL document root must be a JSON object.")
    return SequenceRecord.model_validate(parsed)


def _is_gzip_path(path: Path) -> bool:
    return path.suffix.lower() == ".gz" or "".join(path.suffixes[-2:]).lower() == ".nkl.gz"


def save_nkl(
    record: SequenceRecord,
    path: str | Path,
    *,
    gzip_compress: bool | None = None,
    include_history: bool = True,
    embed_ancestors: bool = True,
) -> Path:
    """Write a `SequenceRecord` deterministically to `.nkl` or `.nkl.gz`."""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    text = dumps_nkl(
        record,
        include_history=include_history,
        embed_ancestors=embed_ancestors,
    )
    use_gzip = _is_gzip_path(target) if gzip_compress is None else gzip_compress
    if use_gzip:
        payload = gzip.compress(text.encode("utf-8"), mtime=0)
        target.write_bytes(payload)
    else:
        target.write_text(text, encoding="utf-8", newline="\n")
    return target


def load_nkl(path: str | Path) -> SequenceRecord:
    """Read a `.nkl` or `.nkl.gz` file into a validated `SequenceRecord`."""
    source = Path(path)
    raw = source.read_bytes()
    if _is_gzip_path(source) or raw.startswith(b"\x1f\x8b"):
        text = gzip.decompress(raw).decode("utf-8")
        return loads_nkl(text)
    return loads_nkl(raw)
