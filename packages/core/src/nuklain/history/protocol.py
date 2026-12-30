"""Cloning pedigree DAG extraction, ancestor provenance spans, and wet-lab protocol export.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import html
import math
import tomllib
from collections.abc import Mapping, Sequence
from typing import Any, Literal

from pydantic import BaseModel, Field

from nuklain.config import canonical_json_dumps
from nuklain.identity import ATTRIBUTION
from nuklain.model.intervals import CircularInterval, Topology, reverse_complement
from nuklain.model.sequence import HistoryNode, Primer, SequenceRecord
from nuklain.resources import resolve_config_file

DEFAULT_PROVENANCE_PALETTE: tuple[str, ...] = (
    "#2563eb",
    "#16a34a",
    "#d97706",
    "#7c3aed",
    "#0d9488",
    "#db2777",
    "#dc2626",
    "#0284c7",
)

PedigreeNodeKind = Literal[
    "root",
    "ancestor",
    "operation",
    "product",
    "discarded_fragment",
]

PedigreeEdgeKind = Literal[
    "root_to_op",
    "root_to_product",
    "ancestor_to_op",
    "op_to_op",
    "op_to_product",
    "op_to_discarded",
]


class PedigreeNode(BaseModel):
    """Single node in a construct's cloning provenance graph."""

    id: str
    kind: PedigreeNodeKind
    label: str
    tool: str | None = None
    actor: str | None = None
    topology: Topology | None = None
    length: int | None = None
    op: str | None = None
    params: dict[str, Any] = Field(default_factory=dict)
    metadata: dict[str, Any] = Field(default_factory=dict)


class PedigreeEdge(BaseModel):
    """Directed edge linking ancestors, cloning operations, discarded fragments, and products."""

    source: str
    target: str
    kind: PedigreeEdgeKind
    label: str = ""


class PedigreeGraph(BaseModel):
    """Complete cloning pedigree DAG extracted from `SequenceRecord.ancestors` and `history`."""

    record_id: str
    record_name: str | None = None
    head_op: str | None = None
    nodes: list[PedigreeNode] = Field(default_factory=list)
    edges: list[PedigreeEdge] = Field(default_factory=list)


class ProvenanceSpan(BaseModel):
    """Contiguous `[start, end)` coordinate span attributed to a construct, insert, primer, or overlap."""

    start: int
    end: int
    label: str
    source_id: str
    source_kind: Literal["ancestor", "insert", "primer", "overlap", "edit", "self"] = "ancestor"
    color: str
    overlaps_with: list[str] = Field(default_factory=list)


class ProtocolStep(BaseModel):
    """Single deterministic wet-lab bench reaction or verification step."""

    step_number: int
    op: str
    tool: str
    title: str
    reaction_mix: list[str] = Field(default_factory=list)
    thermocycling_or_incubation: str = ""
    expected_products_bp: list[int] = Field(default_factory=list)
    notes: str = ""
    thermocycler_program: dict[str, Any] | None = None
    dpni_advisory: str | None = None
    excised_byproduct_bp: list[int] | None = None


class CloningProtocol(BaseModel):
    """Complete deterministic bench cloning protocol, QC tables, and Materials & Methods."""

    record_id: str
    record_name: str | None = None
    topology: Topology
    length_bp: int
    sha256: str
    steps: list[ProtocolStep] = Field(default_factory=list)
    enzymes: list[dict[str, Any]] = Field(default_factory=list)
    primers: list[dict[str, Any]] = Field(default_factory=list)
    colony_pcr_checks: list[dict[str, Any]] = Field(default_factory=list)
    materials_and_methods: str
    provenance_spans: list[ProvenanceSpan] = Field(default_factory=list)
    attribution: str = ATTRIBUTION
    mass_pipetting_table: list[dict[str, Any]] | None = None
    agarose_gel_recommendation: dict[str, Any] | None = None
    wet_lab_controls: list[dict[str, Any]] | None = None
    dpni_advisories: list[str] | None = None


_DISCARDED_PARAM_KEYS: tuple[str, ...] = (
    "discarded_fragments",
    "discarded",
    "dropped_fragments",
    "excised_fragments",
    "unused_fragments",
    "unselected_fragments",
)


def _extract_discarded_entries(node: HistoryNode) -> list[dict[str, Any]]:
    """Extract optional discarded fragment stubs recorded inside `HistoryNode.params`."""
    entries: list[dict[str, Any]] = []
    for key in _DISCARDED_PARAM_KEYS:
        raw = node.params.get(key)
        if not raw:
            continue
        items = raw if isinstance(raw, list) else [raw]
        for idx, item in enumerate(items, 1):
            if isinstance(item, Mapping):
                frag_id = str(item.get("id") or item.get("name") or f"{node.op}_discarded_{idx}")
                label = str(item.get("name") or item.get("label") or frag_id)
                length_val = item.get("length") or item.get("length_bp")
                length = int(length_val) if isinstance(length_val, int) else None
                entries.append(
                    {
                        "id": frag_id,
                        "label": label,
                        "length": length,
                        "metadata": {str(k): v for k, v in item.items()},
                    }
                )
            else:
                text = str(item).strip()
                if text:
                    entries.append(
                        {
                            "id": f"{node.op}_discarded_{idx}",
                            "label": text,
                            "length": None,
                            "metadata": {"source_key": key, "value": text},
                        }
                    )
    return entries


def build_construct_pedigree(record: SequenceRecord) -> PedigreeGraph:
    """Extract ancestor glyph nodes, operation nodes, active product, and discarded stubs."""
    nodes: list[PedigreeNode] = []
    edges: list[PedigreeEdge] = []
    node_ids: set[str] = set()

    def _add_node(node: PedigreeNode) -> None:
        if node.id not in node_ids:
            node_ids.add(node.id)
            nodes.append(node)

    needs_root = (
        not record.ancestors
        or not record.history
        or any((not op_node.parents) or ("__root__" in op_node.parents) for op_node in record.history)
    )
    if needs_root:
        _add_node(
            PedigreeNode(
                id="__root__",
                kind="root",
                label=record.name or record.id,
                topology=record.topology,
                length=record.current.length if not record.history else None,
            )
        )

    for anc_key, anc_ref in record.ancestors.items():
        _add_node(
            PedigreeNode(
                id=anc_key,
                kind="ancestor",
                label=anc_ref.name or anc_key,
                topology=anc_ref.topology,
                length=anc_ref.length,
                metadata={"origin": anc_ref.origin, "has_seq": anc_ref.seq is not None},
            )
        )

    op_ids = {n.op for n in record.history}
    for op_node in record.history:
        _add_node(
            PedigreeNode(
                id=op_node.op,
                kind="operation",
                label=f"{op_node.op}: {op_node.tool}",
                tool=op_node.tool,
                actor=op_node.actor,
                op=op_node.op,
                params=dict(op_node.params),
                metadata={"timestamp_utc": op_node.timestamp_utc},
            )
        )

        parents = op_node.parents if op_node.parents else ["__root__"]
        for parent_id in parents:
            if parent_id == "__root__":
                edge_kind: PedigreeEdgeKind = "root_to_op"
            elif parent_id in record.ancestors:
                edge_kind = "ancestor_to_op"
            elif parent_id in op_ids:
                edge_kind = "op_to_op"
            else:
                _add_node(
                    PedigreeNode(
                        id=parent_id,
                        kind="ancestor",
                        label=parent_id,
                    )
                )
                edge_kind = "ancestor_to_op"
            edges.append(
                PedigreeEdge(
                    source=parent_id,
                    target=op_node.op,
                    kind=edge_kind,
                    label=op_node.tool,
                )
            )

        for idx, disc in enumerate(_extract_discarded_entries(op_node), 1):
            disc_id = f"discarded:{op_node.op}:{idx}"
            _add_node(
                PedigreeNode(
                    id=disc_id,
                    kind="discarded_fragment",
                    label=disc["label"],
                    length=disc["length"],
                    metadata=disc["metadata"],
                )
            )
            edges.append(
                PedigreeEdge(
                    source=op_node.op,
                    target=disc_id,
                    kind="op_to_discarded",
                    label="discarded",
                )
            )

    product_node_id = f"product:{record.id}"
    _add_node(
        PedigreeNode(
            id=product_node_id,
            kind="product",
            label=record.name or record.id,
            topology=record.topology,
            length=record.current.length,
            op=record.head_op,
            metadata={"record_id": record.id, "sha256": record.current.sha256},
        )
    )

    if record.head_op and record.head_op in op_ids:
        edges.append(
            PedigreeEdge(
                source=record.head_op,
                target=product_node_id,
                kind="op_to_product",
                label="head",
            )
        )
    elif record.history:
        edges.append(
            PedigreeEdge(
                source=record.history[-1].op,
                target=product_node_id,
                kind="op_to_product",
                label="head",
            )
        )
    else:
        edges.append(
            PedigreeEdge(
                source="__root__",
                target=product_node_id,
                kind="root_to_product",
                label="active",
            )
        )

    return PedigreeGraph(
        record_id=record.id,
        record_name=record.name,
        head_op=record.head_op,
        nodes=nodes,
        edges=edges,
    )


def _find_subsequence_intervals(
    target_seq: str,
    anc_seq: str,
    *,
    topology: Topology,
    min_match: int,
) -> list[tuple[int, int]]:
    """Find contiguous `[start, end)` intervals in `target_seq` matching substrings of `anc_seq`."""
    t_len = len(target_seq)
    a_len = len(anc_seq)
    if t_len == 0 or a_len < min_match:
        return []

    k = min(15, max(4, min_match))
    kmer_positions: dict[str, list[int]] = {}
    for pos in range(a_len - k + 1):
        kmer = anc_seq[pos : pos + k]
        kmer_positions.setdefault(kmer, []).append(pos)

    extended_target = target_seq + target_seq[: max(0, a_len - 1)] if topology == "circular" else target_seq
    raw_spans: list[tuple[int, int]] = []
    covered_pairs: set[tuple[int, int]] = set()

    t_limit = t_len if topology == "circular" else (t_len - k + 1)
    i = 0
    while i < t_limit:
        seed = extended_target[i : i + k]
        if len(seed) < k:
            break
        hits = kmer_positions.get(seed)
        if not hits:
            i += 1
            continue

        best_start = -1
        best_end = -1
        best_len = 0
        for a_pos in hits:
            left = 0
            while (
                i - left > 0
                and a_pos - left > 0
                and extended_target[i - left - 1] == anc_seq[a_pos - left - 1]
            ):
                left += 1
            right = k
            max_r = min(len(extended_target) - i, a_len - a_pos, t_len + left)
            while right < max_r and extended_target[i + right] == anc_seq[a_pos + right]:
                right += 1
            match_len = right + left
            if match_len >= min_match and match_len > best_len:
                best_len = match_len
                best_start = i - left
                best_end = i + right

        if best_len >= min_match:
            s_mod = best_start % t_len
            e_raw = s_mod + best_len
            if e_raw <= t_len:
                pair = (s_mod, e_raw)
                if pair not in covered_pairs:
                    covered_pairs.add(pair)
                    raw_spans.append(pair)
            else:
                pair1 = (s_mod, t_len)
                pair2 = (0, min(t_len, e_raw - t_len))
                for p in (pair1, pair2):
                    if p[1] > p[0] and p not in covered_pairs:
                        covered_pairs.add(p)
                        raw_spans.append(p)
            i = max(i + 1, best_end - k + 1)
        else:
            i += 1

    if not raw_spans:
        return []
    raw_spans.sort()
    merged: list[tuple[int, int]] = [raw_spans[0]]
    for s, e in raw_spans[1:]:
        ps, pe = merged[-1]
        if s <= pe:
            merged[-1] = (ps, max(pe, e))
        else:
            merged.append((s, e))
    return merged


def _resolve_color(
    source_key: str,
    label: str,
    palette: Sequence[str] | Mapping[str, str] | None,
    assigned: dict[str, str],
) -> str:
    if isinstance(palette, Mapping):
        if source_key in palette:
            return str(palette[source_key])
        if label in palette:
            return str(palette[label])
        colors = tuple(palette.values()) or DEFAULT_PROVENANCE_PALETTE
    elif palette:
        colors = tuple(str(c) for c in palette)
    else:
        colors = DEFAULT_PROVENANCE_PALETTE

    key = f"{source_key}:{label}"
    if key not in assigned:
        assigned[key] = colors[len(assigned) % len(colors)]
    return assigned[key]


def _collect_ligation_spans(
    record: SequenceRecord,
    seq_len: int,
) -> list[tuple[int, int, str, str, Literal["ancestor", "insert", "primer", "edit"]]]:
    spans: list[tuple[int, int, str, str, Literal["ancestor", "insert", "primer", "edit"]]] = []
    for node in reversed(record.history):
        if node.tool != "ligation":
            continue
        raw_frags = node.params.get("fragments")
        if not isinstance(raw_frags, list):
            continue
        parsed: list[tuple[str, int]] = []
        total = 0
        for idx, item in enumerate(raw_frags):
            if not isinstance(item, Mapping):
                continue
            fid = str(item.get("id") or f"fragment_{idx + 1}")
            flen = item.get("length")
            if isinstance(flen, int) and flen > 0:
                parsed.append((fid, flen))
                total += flen
        if total == seq_len and parsed:
            cursor = 0
            for fid, flen in parsed:
                spans.append((cursor, cursor + flen, fid, fid, "ancestor"))
                cursor += flen
            return spans
    return spans


def _collect_edit_spans(
    record: SequenceRecord,
    seq_len: int,
) -> list[tuple[int, int, str, str, Literal["ancestor", "insert", "primer", "edit"]]]:
    """Identify inserted/replaced spans recorded by `seq_edit` / `sdm` when history ends with them."""
    spans: list[tuple[int, int, str, str, Literal["ancestor", "insert", "primer", "edit"]]] = []
    if not record.history:
        return spans
    seq = record.sequence_str()
    for node in record.history:
        if node.tool not in {"seq_edit", "sdm"}:
            continue
        for op in node.patch.fwd:
            if "ins" in op and isinstance(op["ins"], (list, tuple)) and len(op["ins"]) == 2:
                pos, raw_text = op["ins"]
                ins_seq = "".join(str(raw_text).split()).upper()
                if isinstance(pos, int) and ins_seq and 0 <= pos <= seq_len - len(ins_seq):
                    if seq[pos : pos + len(ins_seq)] == ins_seq:
                        spans.append(
                            (
                                pos,
                                pos + len(ins_seq),
                                node.op,
                                f"{node.tool}:{node.op} insert",
                                "insert",
                            )
                        )
            elif "rep" in op and isinstance(op["rep"], (list, tuple)) and len(op["rep"]) == 3:
                start, _, raw_text = op["rep"]
                rep_seq = "".join(str(raw_text).split()).upper()
                if isinstance(start, int) and rep_seq and 0 <= start <= seq_len - len(rep_seq):
                    if seq[start : start + len(rep_seq)] == rep_seq:
                        spans.append(
                            (
                                start,
                                start + len(rep_seq),
                                node.op,
                                f"{node.tool}:{node.op} edit",
                                "edit",
                            )
                        )
    return spans


def compute_ancestor_provenance_spans(
    record: SequenceRecord,
    palette: Sequence[str] | Mapping[str, str] | None = None,
) -> list[ProvenanceSpan]:
    """Map `[start, end)` intervals across `record` to source ancestors, inserts, primers, and overlaps."""
    seq_len = record.current.length
    if seq_len <= 0:
        return []

    assigned_colors: dict[str, str] = {}
    self_label = record.name or record.id

    if not record.ancestors and not record.history:
        return [
            ProvenanceSpan(
                start=0,
                end=seq_len,
                label=self_label,
                source_id=record.id,
                source_kind="self",
                color=_resolve_color(record.id, self_label, palette, assigned_colors),
            )
        ]

    # Collect candidate intervals: (start, end, source_id, label, kind)
    hits: list[tuple[int, int, str, str, Literal["ancestor", "insert", "primer", "edit"]]] = []

    lig_spans = _collect_ligation_spans(record, seq_len)
    if lig_spans:
        hits.extend(lig_spans)
    else:
        seq = record.sequence_str()
        for anc_key, anc_ref in record.ancestors.items():
            if not anc_ref.seq:
                continue
            anc_seq = "".join(anc_ref.seq).upper()
            min_match = min(18, max(6, len(anc_seq) // 2))
            candidates = [anc_seq]
            if record.molecule == "DNA":
                candidates.append(reverse_complement(anc_seq, "DNA"))
            anc_intervals: list[tuple[int, int]] = []
            for cand_seq in candidates:
                anc_intervals.extend(
                    _find_subsequence_intervals(
                        seq,
                        cand_seq,
                        topology=record.topology,
                        min_match=min_match,
                    )
                )
            if anc_intervals:
                anc_intervals.sort()
                merged_anc: list[tuple[int, int]] = [anc_intervals[0]]
                for s, e in anc_intervals[1:]:
                    ps, pe = merged_anc[-1]
                    if s <= pe:
                        merged_anc[-1] = (ps, max(pe, e))
                    else:
                        merged_anc.append((s, e))
                for s, e in merged_anc:
                    hits.append((s, e, anc_key, anc_ref.name or anc_key, "ancestor"))

    # Add source qualifiers when ancestor sequence matching had no hits
    if not hits:
        for feat in record.current.features:
            src_frag = feat.qualifiers.get("nkl_source_fragment")
            if isinstance(src_frag, str) and src_frag.strip():
                if feat.start < feat.end:
                    hits.append((feat.start, feat.end, src_frag, src_frag, "ancestor"))
                elif feat.start > feat.end:
                    hits.append((feat.start, seq_len, src_frag, src_frag, "ancestor"))
                    hits.append((0, feat.end, src_frag, src_frag, "ancestor"))

    # Add PCR primer overhang tails / primer binding spans when present
    is_pcr = any(n.tool == "pcr" for n in record.history)
    if is_pcr:
        for primer in record.current.primers:
            if primer.tail_len > 0:
                if primer.strand == 1:
                    t_s = max(0, primer.start)
                    t_e = min(seq_len, primer.start + primer.tail_len)
                else:
                    t_e = min(seq_len, primer.end)
                    t_s = max(0, t_e - primer.tail_len)
                if t_e > t_s:
                    hits.append(
                        (
                            t_s,
                            t_e,
                            primer.id,
                            f"primer:{primer.name}",
                            "primer",
                        )
                    )

    # Add explicit seq_edit / sdm insert/edit spans
    hits.extend(_collect_edit_spans(record, seq_len))

    # Fallback ancestor if only history exists without ancestor seq matches
    if not hits:
        if record.ancestors:
            first_key, first_ref = next(iter(record.ancestors.items()))
            hits.append((0, seq_len, first_key, first_ref.name or first_key, "ancestor"))
        else:
            hits.append((0, seq_len, "__root__", self_label, "ancestor"))

    # Partition [0, seq_len) across all boundary points
    points: set[int] = {0, seq_len}
    for s, e, _, _, _ in hits:
        s_clamped = max(0, min(seq_len, s))
        e_clamped = max(0, min(seq_len, e))
        if e_clamped > s_clamped:
            points.add(s_clamped)
            points.add(e_clamped)

    sorted_pts = sorted(points)
    raw_segments: list[ProvenanceSpan] = []

    fallback_id = "__root__" if record.history else record.id
    fallback_label = (
        next(iter(record.ancestors.values())).name
        if record.ancestors and not lig_spans
        else self_label
    ) or self_label

    for idx in range(len(sorted_pts) - 1):
        seg_s = sorted_pts[idx]
        seg_e = sorted_pts[idx + 1]
        if seg_e <= seg_s:
            continue

        covering = [
            item
            for item in hits
            if item[0] <= seg_s and item[1] >= seg_e
        ]
        # Primers and edits take precedence over underlying template/backbone when overlapping
        priority_edits = [c for c in covering if c[4] in {"primer", "insert", "edit"}]
        anc_hits = [c for c in covering if c[4] == "ancestor"]

        skind: Literal["ancestor", "insert", "primer", "overlap", "edit", "self"]
        if priority_edits:
            chosen = priority_edits[-1]
            sid, label, skind = chosen[2], chosen[3], chosen[4]
            overlaps: list[str] = [a[3] for a in anc_hits]
        elif len(anc_hits) >= 2:
            unique_names: list[str] = []
            unique_ids: list[str] = []
            for a in anc_hits:
                if a[3] not in unique_names:
                    unique_names.append(a[3])
                if a[2] not in unique_ids:
                    unique_ids.append(a[2])
            if len(unique_names) >= 2:
                sid = "+".join(unique_ids)
                label = " / ".join(unique_names) + " (overlap)"
                skind = "overlap"
                overlaps = unique_names
            else:
                sid = unique_ids[0]
                label = unique_names[0]
                skind = "ancestor"
                overlaps = []
        elif len(anc_hits) == 1:
            sid, label, skind = anc_hits[0][2], anc_hits[0][3], "ancestor"
            overlaps = []
        else:
            sid = fallback_id
            label = fallback_label
            skind = "self"
            overlaps = []

        color = _resolve_color(sid, label, palette, assigned_colors)
        if (
            raw_segments
            and raw_segments[-1].end == seg_s
            and raw_segments[-1].source_id == sid
            and raw_segments[-1].label == label
            and raw_segments[-1].source_kind == skind
            and raw_segments[-1].overlaps_with == overlaps
        ):
            prev = raw_segments[-1]
            raw_segments[-1] = prev.model_copy(update={"end": seg_e})
        else:
            raw_segments.append(
                ProvenanceSpan(
                    start=seg_s,
                    end=seg_e,
                    label=label,
                    source_id=sid,
                    source_kind=skind,
                    color=color,
                    overlaps_with=overlaps,
                )
            )

    return raw_segments


_DEFAULT_POLY_CYCLING: dict[str, dict[str, Any]] = {
    "q5": {
        "name": "Q5",
        "na_mm": 50.0,
        "mg_mm": 2.0,
        "dntp_mm": 0.2,
        "primer_conc_nm": 500.0,
        "extension_sec_per_kb": 20.0,
        "denat_temp_c": 98,
        "initial_denat_sec": 30,
        "cycle_denat_sec": 10,
        "extension_temp_c": 72,
        "final_extension_min": 2,
        "ta_rule": "neb_q5_lower_plus_3_cap_72",
        "default_dmso_pct": 0.0,
    },
    "phusion": {
        "name": "Phusion",
        "na_mm": 50.0,
        "mg_mm": 1.5,
        "dntp_mm": 0.2,
        "primer_conc_nm": 500.0,
        "extension_sec_per_kb": 30.0,
        "denat_temp_c": 98,
        "initial_denat_sec": 30,
        "cycle_denat_sec": 10,
        "extension_temp_c": 72,
        "final_extension_min": 5,
        "ta_rule": "phusion_lower_plus_3_cap_72",
        "default_dmso_pct": 0.0,
    },
    "taq": {
        "name": "Taq",
        "na_mm": 50.0,
        "mg_mm": 1.5,
        "dntp_mm": 0.2,
        "primer_conc_nm": 200.0,
        "extension_sec_per_kb": 60.0,
        "denat_temp_c": 95,
        "initial_denat_sec": 30,
        "cycle_denat_sec": 15,
        "extension_temp_c": 68,
        "final_extension_min": 5,
        "ta_rule": "taq_lower_minus_5",
        "default_dmso_pct": 0.0,
    },
    "platinum_ii": {
        "name": "Platinum_II",
        "na_mm": 50.0,
        "mg_mm": 1.5,
        "dntp_mm": 0.2,
        "primer_conc_nm": 200.0,
        "extension_sec_per_kb": 15.0,
        "denat_temp_c": 94,
        "initial_denat_sec": 120,
        "cycle_denat_sec": 15,
        "extension_temp_c": 68,
        "final_extension_min": 2,
        "ta_rule": "universal_60",
        "default_dmso_pct": 0.0,
    },
}


def _load_polymerase_cycling_info(polymerase_name: str) -> dict[str, Any]:
    """Load polymerase salt and cycling rules from `configs/cloning_standards/polymerases.toml`."""
    key_norm = polymerase_name.strip().lower().replace(" ", "_").replace("-", "_")
    base = dict(_DEFAULT_POLY_CYCLING.get("q5", {}))
    for k, v in _DEFAULT_POLY_CYCLING.items():
        if k == key_norm or key_norm.startswith(k):
            base = dict(v)
            break

    poly_path = resolve_config_file("configs/cloning_standards/polymerases.toml")
    if poly_path is not None and poly_path.is_file():
        try:
            raw = tomllib.loads(poly_path.read_text(encoding="utf-8"))
            for sec_name, sec_vals in raw.items():
                if not isinstance(sec_vals, Mapping):
                    continue
                sec_norm = str(sec_name).strip().lower().replace(" ", "_").replace("-", "_")
                if sec_norm == key_norm or key_norm.startswith(sec_norm):
                    base.update({str(k): v for k, v in sec_vals.items()})
                    base["name"] = str(sec_name)
                    break
        except Exception:
            pass
    return base


def _compute_numeric_ta_c(
    params: Mapping[str, Any],
    record: SequenceRecord,
    poly_info: Mapping[str, Any],
) -> tuple[float, float]:
    """Return `(effective_ta_c, dmso_pct)` computed deterministically from primer Tms and polymerase rules."""
    raw_dmso = (
        params.get("dmso_pct")
        if params.get("dmso_pct") is not None
        else poly_info.get("default_dmso_pct", 0.0)
    )
    dmso_pct = float(raw_dmso) if isinstance(raw_dmso, (int, float)) else 0.0
    for explicit_key in ("effective_ta_c", "annealing_temp_c"):
        val = params.get(explicit_key)
        if isinstance(val, (int, float)):
            return round(float(val), 1), dmso_pct

    rec_ta = params.get("recommended_ta_c")
    if isinstance(rec_ta, (int, float)):
        return round(float(rec_ta) - 0.6 * dmso_pct, 1), dmso_pct

    tms: list[float] = []
    for k in ("fwd_binding_tm", "rev_binding_tm", "fwd_tm", "rev_tm"):
        v = params.get(k)
        if isinstance(v, (int, float)) and float(v) > 0:
            tms.append(float(v))

    if len(tms) < 2:
        primer_by_seq = {p.sequence.strip().upper(): p for p in record.current.primers}
        for role_key in ("fwd_primer", "rev_primer"):
            raw_seq = params.get(role_key)
            if not isinstance(raw_seq, str) or not raw_seq.strip():
                continue
            p_clean = raw_seq.strip().upper()
            matched_p = primer_by_seq.get(p_clean)
            if matched_p is not None and matched_p.tm is not None:
                tms.append(float(matched_p.tm))
                continue
            core = p_clean[-min(20, len(p_clean)) :]
            try:
                from nuklain.tools.primer_design.thermo import calc_tm

                tms.append(
                    float(
                        calc_tm(
                            core,
                            na_mm=float(poly_info.get("na_mm", 50.0)),
                            mg_mm=float(poly_info.get("mg_mm", 2.0)),
                            dntp_mm=float(poly_info.get("dntp_mm", 0.2)),
                            primer_conc_nm=float(poly_info.get("primer_conc_nm", 500.0)),
                        )
                    )
                )
            except Exception:
                gc = sum(1 for c in core if c in ("G", "C"))
                at = len(core) - gc
                tms.append(float(2 * at + 4 * gc))

    min_tm = min(tms) if tms else float(poly_info.get("default_target_tm", 60.0))
    ta_rule = str(poly_info.get("ta_rule") or "neb_q5_lower_plus_3_cap_72").lower()
    if "taq" in ta_rule or "minus_5" in ta_rule:
        base_ta = max(45.0, min_tm - 5.0)
    elif "universal" in ta_rule or "platinum" in ta_rule:
        base_ta = 60.0
    else:
        base_ta = min(min_tm + 3.0, 72.0)

    effective_ta = round(max(40.0, base_ta - 0.6 * dmso_pct), 1)
    return effective_ta, dmso_pct


def _lookup_enzyme_metadata(names: Sequence[str]) -> list[dict[str, Any]]:
    """Resolve enzyme recognition sites and reaction parameters from the REBASE catalog."""
    catalog: dict[str, Any] = {}
    try:
        import nuklain.tools.digest.enzymes as enz_mod

        merged_fn = getattr(enz_mod, "get_merged_rebase_catalog", None)
        if callable(merged_fn):
            merged_rows = merged_fn(preset="all")
            if isinstance(merged_rows, list):
                for row in merged_rows:
                    if isinstance(row, Mapping) and row.get("name"):
                        catalog[str(row["name"])] = dict(row)
        if not catalog:
            catalog = enz_mod.load_enzyme_catalog()
    except Exception:
        catalog = {}

    by_lower = {k.lower(): v for k, v in catalog.items()}
    rows: list[dict[str, Any]] = []
    seen: set[str] = set()
    for raw_name in names:
        clean = raw_name.strip()
        if not clean or clean.lower() in seen:
            continue
        seen.add(clean.lower())
        enz = by_lower.get(clean.lower())
        if isinstance(enz, Mapping):
            heat_inact = bool(enz.get("heat_inactivatable", False))
            inact_temp = int(enz.get("heat_inactivation_temp_c") or 0)
            inact_min = int(enz.get("heat_inactivation_min") or 0)
            inact = (
                f"{inact_temp}°C for {inact_min} min"
                if heat_inact and inact_temp > 0
                else "No (column purify)"
            )
            rows.append(
                {
                    "name": str(enz.get("name") or clean),
                    "site": str(enz.get("site") or "N/A"),
                    "overhang_type": str(enz.get("overhang_type") or "unknown"),
                    "opt_temp_c": int(enz.get("opt_temp_c") or 37),
                    "heat_inactivation": inact,
                }
            )
        elif enz is not None:
            inact = (
                f"{enz.heat_inactivation_temp_c}°C for {enz.heat_inactivation_min} min"
                if enz.heat_inactivatable and enz.heat_inactivation_temp_c > 0
                else "No (column purify)"
            )
            rows.append(
                {
                    "name": enz.name,
                    "site": enz.site,
                    "overhang_type": enz.overhang_type,
                    "opt_temp_c": enz.opt_temp_c,
                    "heat_inactivation": inact,
                }
            )
        else:
            rows.append(
                {
                    "name": clean,
                    "site": "N/A",
                    "overhang_type": "unknown",
                    "opt_temp_c": 37,
                    "heat_inactivation": "Per supplier",
                }
            )
    return rows


def _collect_primers_for_protocol(record: SequenceRecord) -> list[dict[str, Any]]:
    """Collect deduplicated oligonucleotide primer metadata with sequence and Tm."""
    rows: list[dict[str, Any]] = []
    seen_seqs: set[str] = set()

    for pr in record.current.primers:
        seq = pr.sequence.strip().upper()
        key = f"{pr.name}:{seq}"
        if key in seen_seqs:
            continue
        seen_seqs.add(key)
        rows.append(
            {
                "id": pr.id,
                "name": pr.name,
                "sequence": seq,
                "length_nt": len(seq),
                "tm_c": round(pr.tm, 2) if pr.tm is not None else None,
                "tail_len": pr.tail_len,
                "start": pr.start,
                "end": pr.end,
                "strand": pr.strand,
            }
        )

    for node in record.history:
        if node.tool != "pcr":
            continue
        for role_key, strand_val in (("fwd_primer", 1), ("rev_primer", -1)):
            raw_seq = node.params.get(role_key)
            if not isinstance(raw_seq, str) or not raw_seq.strip():
                continue
            seq = raw_seq.strip().upper()
            if any(r["sequence"] == seq for r in rows):
                continue
            rows.append(
                {
                    "id": f"{node.op}_{role_key}",
                    "name": f"{node.op}_{role_key}",
                    "sequence": seq,
                    "length_nt": len(seq),
                    "tm_c": None,
                    "tail_len": 0,
                    "start": node.params.get("fwd_start" if strand_val == 1 else "rev_start", 0),
                    "end": node.params.get("fwd_end" if strand_val == 1 else "rev_end", 0),
                    "strand": strand_val,
                }
            )

    return rows


def _compute_colony_pcr_checks(
    record: SequenceRecord,
    primers: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    """Compute expected diagnostic colony PCR amplicon sizes across bound primers and junctions."""
    checks: list[dict[str, Any]] = []
    seq_len = record.current.length

    # Compute amplicons between bound opposing primers on the final construct
    fwd_primers: list[Primer] = [p for p in record.current.primers if p.strand == 1 and p.end > 0]
    rev_primers: list[Primer] = [p for p in record.current.primers if p.strand == -1 and p.end > 0]

    for fp in fwd_primers:
        for rp in rev_primers:
            if seq_len <= 0:
                continue
            if record.topology == "circular":
                amp_bp = ((rp.end - fp.start - 1) % seq_len) + 1
            else:
                if rp.end <= fp.start:
                    continue
                amp_bp = rp.end - fp.start
            checks.append(
                {
                    "pair_name": f"{fp.name} + {rp.name}",
                    "fwd_primer": fp.name,
                    "rev_primer": rp.name,
                    "expected_amplicon_bp": amp_bp,
                    "junction_covered": f"[{fp.start}, {rp.end})",
                }
            )

    # Also record PCR amplicons from history if no bound pairs yielded checks
    if not checks:
        for node in record.history:
            if node.tool == "pcr" and isinstance(node.params.get("amplicon_bp"), int):
                checks.append(
                    {
                        "pair_name": f"{node.op} PCR check",
                        "fwd_primer": str(node.params.get("fwd_primer", "fwd"))[:24],
                        "rev_primer": str(node.params.get("rev_primer", "rev"))[:24],
                        "expected_amplicon_bp": int(node.params["amplicon_bp"]),
                        "junction_covered": str(node.params.get("template_id") or record.id),
                    }
                )

    if not checks and seq_len > 0:
        checks.append(
            {
                "pair_name": "Full-length / junction check",
                "fwd_primer": primers[0]["name"] if primers else "junction_fwd",
                "rev_primer": primers[1]["name"] if len(primers) > 1 else "junction_rev",
                "expected_amplicon_bp": seq_len,
                "junction_covered": f"full construct ({record.topology})",
            }
        )

    return checks


def _build_step_for_history_node(step_num: int, node: HistoryNode, record: SequenceRecord) -> ProtocolStep:
    """Create a deterministic wet-lab bench protocol step for a single `HistoryNode`."""
    tool = node.tool
    params = node.params

    if tool == "digest":
        enz_list = [str(e) for e in params.get("enzymes", [])] if isinstance(params.get("enzymes"), list) else []
        enz_label = " + ".join(enz_list) if enz_list else "restriction enzyme(s)"
        parent_name = str(params.get("parent_id") or "parent construct")
        enz_meta = _lookup_enzyme_metadata(enz_list)
        opt_temps = sorted({int(e.get("opt_temp_c") or 37) for e in enz_meta}) or [37]
        inact_notes = [f"{e['name']}: {e['heat_inactivation']}" for e in enz_meta]

        if len(opt_temps) > 1:
            temp_desc_parts = []
            for temp_c in opt_temps:
                en_at_t = ", ".join(str(e["name"]) for e in enz_meta if int(e.get("opt_temp_c") or 37) == temp_c)
                temp_desc_parts.append(f"{temp_c}°C for 30 min ({en_at_t})")
            incubation = f"Sequential digest: {'; then '.join(temp_desc_parts)}; {'; '.join(inact_notes) or 'gel-purify target band'}."
        else:
            incubation = f"Incubate at {opt_temps[0]}°C for 30–60 min; {'; '.join(inact_notes) or 'heat-inactivate per enzyme table or agarose gel-purify target band'}."

        frag_s = params.get("frag_start")
        frag_e = params.get("frag_end")
        desired_bp: list[int] = []
        excised_bp: list[int] = []
        parent_ref = record.ancestors.get(str(params.get("parent_sha256") or ""))
        p_len = parent_ref.length if parent_ref is not None else None

        if isinstance(frag_s, int) and isinstance(frag_e, int):
            eff_len = p_len if p_len is not None else record.current.length
            try:
                t_len = CircularInterval(start=frag_s, end=frag_e, strand=1).length(
                    max(eff_len, frag_e), "circular" if frag_s > frag_e else "linear"
                )
                desired_bp.append(t_len)
            except Exception:
                t_len = 0
            if p_len is not None and t_len > 0 and p_len > t_len:
                if parent_ref is not None and parent_ref.topology == "linear":
                    if frag_s > 0:
                        excised_bp.append(frag_s)
                    if p_len - frag_e > 0:
                        excised_bp.append(p_len - frag_e)
                else:
                    excised_bp.append(p_len - t_len)

        for disc in _extract_discarded_entries(node):
            dlen = disc.get("length")
            if isinstance(dlen, int) and dlen > 0 and dlen not in excised_bp:
                excised_bp.append(dlen)

        explicit_bands: list[int] = []
        for bkey in ("all_fragments_bp", "expected_bands_bp", "fragment_sizes_bp"):
            raw_b = params.get(bkey)
            if isinstance(raw_b, list):
                for item in raw_b:
                    if isinstance(item, int) and item > 0:
                        explicit_bands.append(item)
        if explicit_bands:
            for item in explicit_bands:
                if item not in desired_bp and item not in excised_bp:
                    excised_bp.append(item)

        all_bands = sorted([*desired_bp, *excised_bp], reverse=True)
        if not all_bands:
            all_bands = [record.current.length]

        excised_desc = (
            f" Excised byproduct band(s): {', '.join(f'{b} bp' for b in sorted(excised_bp, reverse=True))}."
            if excised_bp
            else ""
        )
        return ProtocolStep(
            step_number=step_num,
            op=node.op,
            tool=tool,
            title=f"Restriction Digest of `{parent_name}` ({enz_label})",
            reaction_mix=[
                f"1.0 µg `{parent_name}` DNA",
                "5.0 µL 10× CutSmart / Reaction Buffer",
                f"1.0 µL (10–20 U) each: {enz_label}",
                "Nuclease-free H2O to 50.0 µL",
            ],
            thermocycling_or_incubation=incubation,
            expected_products_bp=all_bands,
            notes=f"Target region [{frag_s}, {frag_e}); dephosphorylated={params.get('dephosphorylated', False)}.{excised_desc}",
            thermocycler_program={
                "opt_temps_c": opt_temps,
                "sequential": len(opt_temps) > 1,
                "duration_min": 45,
                "heat_inactivation": inact_notes,
            },
            excised_byproduct_bp=sorted(excised_bp, reverse=True) if excised_bp else None,
        )

    if tool == "pcr":
        tmpl = str(params.get("template_id") or "template")
        poly_raw = str(params.get("polymerase") or "Q5")
        poly_info = _load_polymerase_cycling_info(poly_raw)
        poly_label = str(poly_info.get("name") or poly_raw)
        amp_bp = params.get("amplicon_bp")
        ext_rate = float(poly_info.get("extension_sec_per_kb", 20.0))
        if isinstance(amp_bp, int) and amp_bp > 0:
            ext_sec = max(1, math.ceil((amp_bp / 1000.0) * ext_rate))
        else:
            raw_ext = params.get("extension_time_sec") or params.get("extension_sec") or 30
            ext_sec = max(1, int(math.ceil(float(raw_ext))))

        ta_c, dmso_pct = _compute_numeric_ta_c(params, record, poly_info)
        cycles = int(params.get("cycles") or 30)
        denat_c = int(poly_info.get("denat_temp_c", 98))
        init_denat_s = int(poly_info.get("initial_denat_sec", 30))
        cyc_denat_s = int(poly_info.get("cycle_denat_sec", 10))
        ext_c = int(poly_info.get("extension_temp_c", 72))
        fin_ext_m = int(poly_info.get("final_extension_min", 2))
        dmso_note = f" ({dmso_pct:g}% DMSO: -{0.6 * dmso_pct:.1f}°C applied)" if dmso_pct > 0 else ""

        tmpl_sha = str(params.get("template_sha256") or "")
        tmpl_anc = record.ancestors.get(tmpl_sha)
        is_plasmid_tmpl = (
            (tmpl_anc is not None and tmpl_anc.topology == "circular")
            or params.get("template_topology") == "circular"
            or bool(params.get("dpni_recommended"))
        )
        dpni_msg = (
            f"DpnI template cleanup required for circular plasmid `{tmpl}`: add 1.0 µL (20 U) DpnI directly to PCR product, "
            "incubate at 37°C for 15–30 min, and heat-inactivate at 80°C for 20 min before purification."
            if is_plasmid_tmpl
            else None
        )

        expected = [int(amp_bp)] if isinstance(amp_bp, int) else []
        mix = [
            f"1–10 ng `{tmpl}` template DNA",
            f"25.0 µL 2× {poly_label} Master Mix",
            "2.5 µL 10 µM Forward primer (0.5 µM final)",
            "2.5 µL 10 µM Reverse primer (0.5 µM final)",
        ]
        if dmso_pct > 0:
            mix.append(f"{round(50.0 * dmso_pct / 100.0, 2)} µL DMSO ({dmso_pct:g}% v/v)")
        mix.append("Nuclease-free H2O to 50.0 µL")

        return ProtocolStep(
            step_number=step_num,
            op=node.op,
            tool=tool,
            title=f"PCR Amplification from `{tmpl}` ({poly_label})",
            reaction_mix=mix,
            thermocycling_or_incubation=(
                f"{denat_c}°C {init_denat_s} s; {cycles} cycles of [{denat_c}°C {cyc_denat_s} s, "
                f"{ta_c:.1f}°C 20 s{dmso_note}, {ext_c}°C {ext_sec} s]; {ext_c}°C {fin_ext_m} min; 4°C hold."
            ),
            expected_products_bp=expected,
            notes=(
                "Verify single amplicon band on agarose gel and column-purify. "
                + (dpni_msg or "PCR amplicon ends carry 5'-OH unless primers were 5'-phosphorylated.")
            ),
            thermocycler_program={
                "polymerase": poly_label,
                "initial_denat": f"{denat_c}°C {init_denat_s} s",
                "cycles": cycles,
                "cycle_denat": f"{denat_c}°C {cyc_denat_s} s",
                "annealing_temp_c": ta_c,
                "dmso_pct": dmso_pct,
                "extension_temp_c": ext_c,
                "extension_sec": ext_sec,
                "final_extension": f"{ext_c}°C {fin_ext_m} min",
            },
            dpni_advisory=dpni_msg,
        )

    if tool == "soe_pcr":
        poly_raw = str(params.get("polymerase") or "Q5")
        poly_info = _load_polymerase_cycling_info(poly_raw)
        poly_label = str(poly_info.get("name") or poly_raw)
        ext_rate = float(poly_info.get("extension_sec_per_kb", 20.0))
        ta_stage1 = float(params.get("stage1_ta_c") or params.get("recommended_ta_c") or 60.0)
        ta_overlap = float(params.get("overlap_ta_c") or 60.0)
        ta_outer = float(params.get("outer_ta_c") or ta_stage1)
        full_bp = int(params.get("assembled_bp") or record.current.length)
        ext_stage2 = max(1, math.ceil((full_bp / 1000.0) * ext_rate))
        denat_c = int(poly_info.get("denat_temp_c", 98))
        ext_c = int(poly_info.get("extension_temp_c", 72))
        has_plasmid = bool(params.get("dpni_recommended")) or any(
            anc.topology == "circular" for anc in record.ancestors.values()
        )
        dpni_msg = (
            "DpnI-treat Stage 1 PCR products derived from circular plasmid templates (37°C 15–30 min, 80°C 20 min) "
            "and gel/column-purify before Stage 2 overlap extension."
            if has_plasmid
            else None
        )
        return ProtocolStep(
            step_number=step_num,
            op=node.op,
            tool=tool,
            title=f"2-Stage Overlap Extension PCR (SOE-PCR, {poly_label})",
            reaction_mix=[
                "Stage 1: Individual fragment PCRs (1–10 ng template, 0.5 µM chimeric F_k/R_k primers, 25 µL 2× master mix to 50 µL)",
                "Stage 2A (15 cycles, no outer primers): Equimolar (0.05 pmol each) purified Stage 1 fragments + 2× master mix to 50 µL",
                "Stage 2B (25 cycles): Add 2.5 µL 10 µM outer F_1 + 2.5 µL 10 µM outer R_N primers",
            ],
            thermocycling_or_incubation=(
                f"Stage 1: {denat_c}°C 30 s; 30× [{denat_c}°C 10 s, {ta_stage1:.1f}°C 20 s, {ext_c}°C 20–45 s]. "
                f"Stage 2A: 15× [{denat_c}°C 10 s, {ta_overlap:.1f}°C 20 s, {ext_c}°C {ext_stage2} s]. "
                f"Stage 2B: 25× [{denat_c}°C 10 s, {ta_outer:.1f}°C 20 s, {ext_c}°C {ext_stage2} s]; {ext_c}°C 2 min."
            ),
            expected_products_bp=[full_bp],
            notes=dpni_msg or "Verify full-length spliced band and gel-purify prior to cloning.",
            thermocycler_program={
                "polymerase": poly_label,
                "stage1_ta_c": ta_stage1,
                "overlap_ta_c": ta_overlap,
                "outer_ta_c": ta_outer,
                "stage2_extension_sec": ext_stage2,
            },
            dpni_advisory=dpni_msg,
        )

    if tool == "gibson":
        overlaps = params.get("overlaps_bp", [])
        raw_frags = params.get("fragments") if isinstance(params.get("fragments"), list) else []
        n_frags = len(raw_frags) if raw_frags else max(2, len(params.get("overlaps_bp", [])) or 2)
        inc_min = 60 if n_frags >= 4 else 15
        ratio_txt = "1:1 equimolar" if n_frags >= 4 else "2:1 insert:vector molar ratio"
        return ProtocolStep(
            step_number=step_num,
            op=node.op,
            tool=tool,
            title="Isothermal Gibson / NEBuilder HiFi DNA Assembly",
            reaction_mix=[
                "Purified vector + insert fragments per Molar Mass & Pipetting Table below",
                f"Target stoichiometry: {ratio_txt} ({n_frags} fragments)",
                "10.0 µL 2× Gibson / NEBuilder HiFi Assembly Master Mix",
                "Nuclease-free H2O to 20.0 µL",
            ],
            thermocycling_or_incubation=f"Incubate at 50°C for {inc_min} min; transform 2 µL into 50 µL chemically competent E. coli.",
            expected_products_bp=[record.current.length],
            notes=f"Junction overlaps: {overlaps} bp; bridged_without_native_overlap={params.get('bridged_without_native_overlap', False)}.",
            thermocycler_program={"opt_temp_c": 50, "duration_min": inc_min, "fragment_count": n_frags},
        )

    if tool == "golden_gate":
        enz = str(params.get("enzyme") or "BsaI")
        enz_meta = _lookup_enzyme_metadata([enz])
        opt_temp = int(enz_meta[0]["opt_temp_c"]) if enz_meta else 37
        overhangs = params.get("overhangs", [])
        fidelity = params.get("fidelity_score")
        fid_str = f"{fidelity:.4f}" if isinstance(fidelity, float) else "N/A"
        return ProtocolStep(
            step_number=step_num,
            op=node.op,
            tool=tool,
            title=f"One-Pot Type IIS Golden Gate Assembly ({enz})",
            reaction_mix=[
                "75 ng acceptor backbone + equimolar (75 fmol / 1:1) donor part plasmids/amplicons",
                "2.0 µL 10× T4 DNA Ligase Buffer (with ATP)",
                f"1.0 µL {enz} (Type IIS restriction endonuclease, opt_temp={opt_temp}°C)",
                "1.0 µL T4 DNA Ligase (400 U/µL)",
                "Nuclease-free H2O to 20.0 µL",
            ],
            thermocycling_or_incubation=(
                f"30 cycles of [{opt_temp}°C 5 min, 16°C 5 min]; 60°C 5 min enzyme inactivation; transform into E. coli."
            ),
            expected_products_bp=[record.current.length],
            notes=f"Overhangs={overhangs}; fidelity_score={fid_str}; standard={params.get('standard', 'none')}.",
            thermocycler_program={"opt_temp_c": opt_temp, "ligase_temp_c": 16, "cycles": 30, "inactivation_c": 60},
        )

    if tool == "ligation":
        frags = params.get("fragments", [])
        frag_labels = [str(f.get("id")) for f in frags if isinstance(f, Mapping) and f.get("id")]
        return ProtocolStep(
            step_number=step_num,
            op=node.op,
            tool=tool,
            title=f"Sticky/Blunt DNA Ligation ({' + '.join(frag_labels) or 'fragments'})",
            reaction_mix=[
                "100 ng linearized vector fragment + 3:1 molar excess insert(s) per Mass & Pipetting Table",
                "2.0 µL 10× T4 DNA Ligase Buffer (with ATP)",
                "1.0 µL T4 DNA Ligase (400 U/µL)",
                "Nuclease-free H2O to 20.0 µL",
            ],
            thermocycling_or_incubation="Incubate at 25°C for 15 min (sticky) or 16°C overnight (blunt); heat-inactivate 65°C 10 min and transform.",
            expected_products_bp=[record.current.length],
            notes=f"Assembled topology={params.get('topology', record.topology)}.",
            thermocycler_program={"sticky_temp_c": 25, "blunt_temp_c": 16, "inactivation_c": 65},
        )

    if tool in {"seq_edit", "sdm"}:
        op_name = str(params.get("operation") or tool)
        return ProtocolStep(
            step_number=step_num,
            op=node.op,
            tool=tool,
            title=f"Site-Directed Sequence Edit (`{op_name}`)",
            reaction_mix=[
                "10 ng parent plasmid DNA",
                "2× Q5 Site-Directed Mutagenesis / KLD enzyme mix (if wet-lab SDM) or synthetic oligo/dsDNA fragment",
            ],
            thermocycling_or_incubation="Perform KLD phosphorylation/ligation/DpnI treatment 5 min at 25°C (or sequence-verify synthetic edit).",
            expected_products_bp=[record.current.length],
            notes=f"Edit params={params}; patch_ops={len(node.patch.fwd)}.",
        )

    return ProtocolStep(
        step_number=step_num,
        op=node.op,
        tool=tool,
        title=f"In-Silico Step `{tool}` ({node.op})",
        reaction_mix=[],
        thermocycling_or_incubation="Computational annotation/curation step (no wet-lab reaction required).",
        expected_products_bp=[record.current.length],
        notes=f"Params={params}.",
    )


def _build_mass_pipetting_table(
    record: SequenceRecord,
    *,
    stock_concentrations_ng_ul: Mapping[str, float] | None,
    backbone_ng: float,
    insert_molar_ratio: float | None,
) -> list[dict[str, Any]]:
    """Build deterministic `pmol -> ng` mass and optional `ng/uL -> uL` pipetting rows."""
    stock_lower = {str(k).strip().lower(): float(v) for k, v in (stock_concentrations_ng_ul or {}).items() if v > 0}

    # Collect assembly parts from the final assembly node or ancestors
    parts: list[tuple[str, int, bool]] = []  # (id, length_bp, is_backbone)
    assembly_tool = ""
    for node in reversed(record.history):
        if node.tool in {"ligation", "gibson", "golden_gate", "soe_pcr"}:
            assembly_tool = node.tool
            raw_list = (
                node.params.get("fragments")
                or node.params.get("parts")
                or node.params.get("placements")
                or []
            )
            if isinstance(raw_list, list) and raw_list:
                parsed: list[tuple[str, int]] = []
                for idx, item in enumerate(raw_list):
                    if isinstance(item, Mapping):
                        fid = str(item.get("id") or item.get("fragment_id") or item.get("construct_id") or f"part_{idx + 1}")
                        flen = item.get("length") or item.get("length_bp") or item.get("excised_length_bp")
                        if isinstance(flen, int) and flen > 0:
                            parsed.append((fid, flen))
                if parsed:
                    max_len = max(p[1] for p in parsed)
                    assigned_bb = False
                    for fid, flen in parsed:
                        is_bb = (not assigned_bb) and (flen == max_len or "vec" in fid.lower() or "backbone" in fid.lower())
                        if is_bb:
                            assigned_bb = True
                        parts.append((fid, flen, is_bb))
                    break

    if not parts and record.ancestors:
        anc_items = [(anc.name or key, anc.length, anc.topology == "circular") for key, anc in record.ancestors.items() if anc.length > 0]
        if anc_items:
            max_len = max(x[1] for x in anc_items)
            assigned_bb = False
            for fid, flen, is_circ in anc_items:
                is_bb = (not assigned_bb) and (is_circ or flen == max_len)
                if is_bb:
                    assigned_bb = True
                parts.append((fid, flen, is_bb))

    if not parts:
        parts = [(record.name or record.id, max(1, record.current.length), True)]

    n_parts = len(parts)
    if insert_molar_ratio is not None:
        ratio = float(insert_molar_ratio)
    elif assembly_tool == "golden_gate" or n_parts >= 4:
        ratio = 1.0
    elif assembly_tool == "ligation":
        ratio = 3.0
    else:
        ratio = 2.0

    bb_len = next((flen for _, flen, is_bb in parts if is_bb), parts[0][1])
    backbone_pmol = backbone_ng / (float(bb_len) * 0.66)

    rows: list[dict[str, Any]] = []
    for fid, flen, is_bb in parts:
        role = "Backbone (1x)" if is_bb else f"Insert ({ratio:g}x)"
        pmol = round(backbone_pmol * (1.0 if is_bb else ratio), 4)
        mass_ng = round(pmol * float(flen) * 0.66, 2)
        stock = stock_lower.get(fid.lower())
        vol_ul = round(mass_ng / stock, 2) if stock is not None and stock > 0 else None
        rows.append(
            {
                "fragment_id": fid,
                "role": role,
                "length_bp": flen,
                "target_pmol": pmol,
                "mass_ng": mass_ng,
                "stock_ng_ul": stock,
                "volume_ul": vol_ul,
            }
        )
    return rows


def _build_gel_recommendation(
    record: SequenceRecord,
    steps: Sequence[ProtocolStep],
    colony_checks: Sequence[Mapping[str, Any]],
) -> dict[str, Any]:
    """Select optimal agarose % (`0.8%`, `1.2%`, or `1.8%`), ladder, and all digest bands."""
    digest_bands: list[int] = []
    excised_bands: list[int] = []
    pcr_bands: list[int] = []
    for st in steps:
        if st.tool == "digest":
            digest_bands.extend(st.expected_products_bp)
            if st.excised_byproduct_bp:
                excised_bands.extend(st.excised_byproduct_bp)
        elif st.tool in {"pcr", "soe_pcr"}:
            pcr_bands.extend(st.expected_products_bp)

    cpcr_bands = [int(c["expected_amplicon_bp"]) for c in colony_checks if isinstance(c.get("expected_amplicon_bp"), int)]
    diagnostic_bands = digest_bands or pcr_bands or cpcr_bands or [record.current.length]
    min_band = min(diagnostic_bands)
    max_band = max(diagnostic_bands)

    if min_band < 500:
        agarose_pct = 1.8
        ladder = "100bp" if max_band <= 2000 else "100bp + 1kb_plus"
    elif min_band > 3000:
        agarose_pct = 0.8
        ladder = "1kb_plus"
    else:
        agarose_pct = 1.2
        ladder = "1kb_plus"

    return {
        "agarose_pct": agarose_pct,
        "ladder": ladder,
        "all_digest_bands_bp": sorted(digest_bands, reverse=True),
        "excised_byproduct_bands_bp": sorted(excised_bands, reverse=True),
        "pcr_bands_bp": sorted(pcr_bands, reverse=True),
    }


def _build_wet_lab_controls(
    record: SequenceRecord,
    steps: Sequence[ProtocolStep],
    colony_checks: Sequence[Mapping[str, Any]],
) -> list[dict[str, Any]]:
    """Generate mandatory bench control lanes and transformation checks."""
    parent_lens = [anc.length for anc in record.ancestors.values() if anc.length > 0]
    parental_label = ", ".join(f"{ln} bp" for ln in sorted(set(parent_lens), reverse=True)) or f"{record.current.length} bp"
    digest_bands = sorted(
        {bp for st in steps if st.tool == "digest" for bp in st.expected_products_bp},
        reverse=True,
    )
    cpcr_sizes = sorted(
        {int(c["expected_amplicon_bp"]) for c in colony_checks if isinstance(c.get("expected_amplicon_bp"), int)},
        reverse=True,
    )
    pos_bands = (
        ", ".join(f"{b} bp" for b in digest_bands)
        if digest_bands
        else (", ".join(f"{b} bp" for b in cpcr_sizes) if cpcr_sizes else f"{record.current.length} bp")
    )

    return [
        {
            "control": "NTC",
            "name": "PCR Water No-Template Control (NTC)",
            "purpose": "Detect primer-dimer artifacts or reagent DNA contamination.",
            "expected_outcome": "No band (clean lane)",
        },
        {
            "control": "Uncut",
            "name": "Uncut Supercoiled Plasmid Control",
            "purpose": "Verify complete restriction cleavage and reference supercoiled mobility.",
            "expected_outcome": f"Single uncut band ({record.current.length} bp linearized equivalent)",
        },
        {
            "control": "Vector-Only",
            "name": "Vector-Only Self-Ligation / No-Insert Control",
            "purpose": "Quantify undigested/re-ligated empty backbone background colonies.",
            "expected_outcome": "<5% of +insert colony count on selective plates",
        },
        {
            "control": "Parental (-)",
            "name": "Parental / Empty-Vector Digest (-)",
            "purpose": "Distinguish unrecombined parental vector from positive recombinant clones.",
            "expected_outcome": f"Parental backbone pattern ({parental_label})",
        },
        {
            "control": "Positive (+)",
            "name": "Positive Clone Verification (+)",
            "purpose": "Confirm expected insert orientation, junction amplicon, and band spacing.",
            "expected_outcome": f"Expected diagnostic band(s): {pos_bands}",
        },
    ]


def _build_materials_and_methods(
    record: SequenceRecord,
    enzymes: list[dict[str, Any]],
    primers: list[dict[str, Any]],
    steps: list[ProtocolStep],
) -> str:
    """Compose a publication-ready 'Materials & Methods — Plasmid Construction' paragraph."""
    name = record.name or record.id
    anc_names = [a.name for a in record.ancestors.values() if a.name]
    anc_phrase = (
        f" from parent constructs {', '.join(f'`{n}`' for n in anc_names)}"
        if anc_names
        else ""
    )

    methods_used = sorted({n.tool for n in record.history if n.tool not in {"annotate", "convert"}})
    method_labels = {
        "pcr": "high-fidelity PCR amplification",
        "soe_pcr": "two-stage overlap extension PCR (SOE-PCR)",
        "digest": "restriction endonuclease digestion",
        "gibson": "Gibson isothermal assembly",
        "golden_gate": "one-pot Type IIS Golden Gate assembly",
        "ligation": "T4 DNA ligase-mediated ligation",
        "seq_edit": "targeted sequence editing / site-directed mutagenesis",
        "sdm": "site-directed mutagenesis",
    }
    readable_methods = [method_labels.get(m, m) for m in methods_used]
    method_phrase = (
        f" using {' followed by '.join(readable_methods)}"
        if readable_methods
        else " and verified computationally"
    )

    enz_names = [e["name"] for e in enzymes]
    enz_phrase = f" Restriction enzymes ({', '.join(enz_names)}) were used according to manufacturer protocols." if enz_names else ""

    primer_phrase = (
        f" Oligonucleotide primers ({len(primers)} total; {', '.join(p['name'] for p in primers[:4])}"
        f"{'...' if len(primers) > 4 else ''}) were used for amplification and junction verification."
        if primers
        else ""
    )

    return (
        f"Construct `{name}` ({record.topology} {record.molecule}, {record.current.length} bp, "
        f"SHA-256 `{record.current.sha256[:19]}...`) was engineered{anc_phrase}{method_phrase} "
        f"across {len(steps)} documented workflow step(s).{enz_phrase}{primer_phrase} "
        "Assembled plasmids were transformed into chemically competent E. coli, screened by diagnostic "
        "colony PCR and/or restriction mapping, and confirmed by whole-plasmid sequencing."
    )


def build_cloning_protocol(
    record: SequenceRecord,
    *,
    stock_concentrations_ng_ul: Mapping[str, float] | None = None,
    backbone_ng: float = 100.0,
    insert_molar_ratio: float | None = None,
) -> CloningProtocol:
    """Deterministically build structured `CloningProtocol` from `SequenceRecord` DAG and features."""
    enzyme_names: list[str] = []
    for node in record.history:
        if isinstance(node.params.get("enzymes"), list):
            enzyme_names.extend(str(e) for e in node.params["enzymes"])
        if isinstance(node.params.get("enzyme"), str):
            enzyme_names.append(node.params["enzyme"])
        for end_key in ("left_end", "right_end"):
            end_val = node.params.get(end_key)
            if isinstance(end_val, Mapping) and end_val.get("enzyme"):
                enzyme_names.append(str(end_val["enzyme"]))

    enzymes = _lookup_enzyme_metadata(enzyme_names)
    primers = _collect_primers_for_protocol(record)
    colony_checks = _compute_colony_pcr_checks(record, primers)
    spans = compute_ancestor_provenance_spans(record)

    steps: list[ProtocolStep] = []
    if record.history:
        for idx, node in enumerate(record.history, 1):
            steps.append(_build_step_for_history_node(idx, node, record))
    else:
        steps.append(
            ProtocolStep(
                step_number=1,
                op="__root__",
                tool="verification",
                title=f"Construct Propagation & Colony Verification (`{record.name or record.id}`)",
                reaction_mix=[
                    f"1–10 ng `{record.name or record.id}` construct DNA",
                    "Chemically competent E. coli or diagnostic colony PCR master mix",
                ],
                thermocycling_or_incubation="Verify construct identity by colony PCR or diagnostic digest and whole-plasmid sequencing.",
                expected_products_bp=[record.current.length],
                notes=f"Topology={record.topology}, length={record.current.length} bp.",
            )
        )

    materials = _build_materials_and_methods(record, enzymes, primers, steps)
    mass_table = _build_mass_pipetting_table(
        record,
        stock_concentrations_ng_ul=stock_concentrations_ng_ul,
        backbone_ng=backbone_ng,
        insert_molar_ratio=insert_molar_ratio,
    )
    gel_rec = _build_gel_recommendation(record, steps, colony_checks)
    controls = _build_wet_lab_controls(record, steps, colony_checks)
    dpni_list = [st.dpni_advisory for st in steps if st.dpni_advisory]

    return CloningProtocol(
        record_id=record.id,
        record_name=record.name,
        topology=record.topology,
        length_bp=record.current.length,
        sha256=record.current.sha256,
        steps=steps,
        enzymes=enzymes,
        primers=primers,
        colony_pcr_checks=colony_checks,
        materials_and_methods=materials,
        provenance_spans=spans,
        mass_pipetting_table=mass_table,
        agarose_gel_recommendation=gel_rec,
        wet_lab_controls=controls,
        dpni_advisories=dpni_list or None,
    )


def _render_protocol_markdown(proto: CloningProtocol) -> str:
    lines: list[str] = [
        f"# Cloning Protocol: {proto.record_name or proto.record_id}",
        "",
        f"- **Construct ID:** `{proto.record_id}`",
        f"- **Topology:** `{proto.topology}`",
        f"- **Length:** `{proto.length_bp}` bp",
        f"- **SHA-256:** `{proto.sha256}`",
        "",
        "## Materials & Methods — Plasmid Construction",
        "",
        proto.materials_and_methods,
        "",
        "## Wet-Lab Bench Reactions",
        "",
    ]

    for step in proto.steps:
        lines.append(f"### Step {step.step_number}: {step.title} (`{step.op}` / `{step.tool}`)")
        lines.append("")
        if step.reaction_mix:
            lines.append("**Reaction Mix:**")
            for item in step.reaction_mix:
                lines.append(f"- {item}")
            lines.append("")
        if step.thermocycling_or_incubation:
            lines.append(f"**Conditions:** {step.thermocycling_or_incubation}")
            lines.append("")
        if step.expected_products_bp:
            sizes = ", ".join(f"{bp} bp" for bp in step.expected_products_bp)
            lines.append(f"**Expected Product Size(s):** {sizes}")
            lines.append("")
        if step.dpni_advisory:
            lines.append(f"**DpnI Advisory:** {step.dpni_advisory}")
            lines.append("")
        if step.notes:
            lines.append(f"**Notes:** {step.notes}")
            lines.append("")

    if proto.mass_pipetting_table:
        lines.append("## Molar Mass & DNA Stock Pipetting Table")
        lines.append("")
        lines.append("| Fragment | Role | Length (bp) | Target (pmol) | Mass (ng) | Stock (ng/µL) | Volume (µL) |")
        lines.append("| :--- | :--- | ---: | ---: | ---: | ---: | ---: |")
        for row in proto.mass_pipetting_table:
            stock_s = f"{row['stock_ng_ul']:.1f}" if isinstance(row.get("stock_ng_ul"), (int, float)) else "—"
            vol_s = f"{row['volume_ul']:.2f}" if isinstance(row.get("volume_ul"), (int, float)) else "mass / stock"
            lines.append(
                f"| `{row['fragment_id']}` | {row['role']} | {row['length_bp']} | {row['target_pmol']:.4f} | {row['mass_ng']:.2f} | {stock_s} | {vol_s} |"
            )
        lines.append("")

    if proto.agarose_gel_recommendation:
        gel = proto.agarose_gel_recommendation
        lines.append("## Agarose Gel & Digest Band Prediction")
        lines.append("")
        lines.append(f"- **Recommended Gel:** `{gel['agarose_pct']}%` agarose in 1× TAE/TBE")
        lines.append(f"- **DNA Ladder:** `{gel['ladder']}`")
        if gel.get("all_digest_bands_bp"):
            lines.append(
                f"- **All Digest Bands:** {', '.join(f'{b} bp' for b in gel['all_digest_bands_bp'])}"
            )
        if gel.get("excised_byproduct_bands_bp"):
            lines.append(
                f"- **Excised Stuffer / Byproduct Bands:** {', '.join(f'{b} bp' for b in gel['excised_byproduct_bands_bp'])}"
            )
        lines.append("")

    if proto.wet_lab_controls:
        lines.append("## Mandatory Wet-Lab Controls")
        lines.append("")
        lines.append("| Control | Description | Purpose | Expected Result |")
        lines.append("| :--- | :--- | :--- | :--- |")
        for ctrl in proto.wet_lab_controls:
            lines.append(
                f"| **{ctrl['control']}** | {ctrl['name']} | {ctrl['purpose']} | {ctrl['expected_outcome']} |"
            )
        lines.append("")

    lines.append("## Enzymes")
    lines.append("")
    if proto.enzymes:
        lines.append("| Enzyme | Recognition Site | Overhang | Opt Temp (°C) | Heat Inactivation |")
        lines.append("| :--- | :--- | :--- | ---: | :--- |")
        for e in proto.enzymes:
            lines.append(
                f"| `{e['name']}` | `{e['site']}` | {e['overhang_type']} | {e['opt_temp_c']} | {e['heat_inactivation']} |"
            )
    else:
        lines.append("_No restriction enzymes recorded in cloning history._")
    lines.append("")

    lines.append("## Primers")
    lines.append("")
    if proto.primers:
        lines.append("| Name | Sequence (5'→3') | Length (nt) | Tm (°C) | Tail (nt) | Strand |")
        lines.append("| :--- | :--- | ---: | ---: | ---: | ---: |")
        for p in proto.primers:
            tm_str = f"{p['tm_c']:.1f}" if isinstance(p["tm_c"], (int, float)) else "—"
            lines.append(
                f"| `{p['name']}` | `{p['sequence']}` | {p['length_nt']} | {tm_str} | {p['tail_len']} | {p['strand']} |"
            )
    else:
        lines.append("_No oligonucleotide primers recorded._")
    lines.append("")

    lines.append("## Expected Colony PCR Check Sizes")
    lines.append("")
    if proto.colony_pcr_checks:
        lines.append("| Check | Forward | Reverse | Expected Amplicon (bp) | Region / Junction |")
        lines.append("| :--- | :--- | :--- | ---: | :--- |")
        for c in proto.colony_pcr_checks:
            lines.append(
                f"| {c['pair_name']} | `{c['fwd_primer']}` | `{c['rev_primer']}` | {c['expected_amplicon_bp']} | {c['junction_covered']} |"
            )
    else:
        lines.append("_No diagnostic colony PCR pairs available._")
    lines.extend(["", "---", "", f"*{proto.attribution}*", ""])

    return "\n".join(lines)


def _render_protocol_html(proto: CloningProtocol) -> str:
    esc = html.escape
    step_blocks: list[str] = []
    for step in proto.steps:
        mix_html = (
            "<ul>" + "".join(f"<li>{esc(item)}</li>" for item in step.reaction_mix) + "</ul>"
            if step.reaction_mix
            else ""
        )
        expected_str = ", ".join(f"{bp} bp" for bp in step.expected_products_bp)
        dpni_html = (
            f"<p class=\"advisory\"><strong>DpnI Advisory:</strong> {esc(step.dpni_advisory)}</p>"
            if step.dpni_advisory
            else ""
        )
        step_blocks.append(
            "<section class=\"step\">"
            f"<h3>Step {step.step_number}: {esc(step.title)} (<code>{esc(step.op)}</code>)</h3>"
            f"{mix_html}"
            f"<p><strong>Conditions:</strong> {esc(step.thermocycling_or_incubation)}</p>"
            + (f"<p><strong>Expected Sizes:</strong> {esc(expected_str)}</p>" if expected_str else "")
            + dpni_html
            + (f"<p><strong>Notes:</strong> {esc(step.notes)}</p>" if step.notes else "")
            + "</section>"
        )

    mass_rows = ""
    if proto.mass_pipetting_table:
        mass_row_parts = []
        for row in proto.mass_pipetting_table:
            stock_s = f"{row['stock_ng_ul']:.1f}" if isinstance(row.get("stock_ng_ul"), (int, float)) else "—"
            vol_s = f"{row['volume_ul']:.2f}" if isinstance(row.get("volume_ul"), (int, float)) else "mass / stock"
            mass_row_parts.append(
                "<tr>"
                f"<td><code>{esc(str(row['fragment_id']))}</code></td>"
                f"<td>{esc(str(row['role']))}</td>"
                f"<td>{esc(str(row['length_bp']))}</td>"
                f"<td>{row['target_pmol']:.4f}</td>"
                f"<td>{row['mass_ng']:.2f}</td>"
                f"<td>{esc(stock_s)}</td>"
                f"<td>{esc(vol_s)}</td>"
                "</tr>"
            )
        mass_rows = (
            "  <h2>Molar Mass &amp; DNA Stock Pipetting Table</h2>\n"
            "  <table><thead><tr><th>Fragment</th><th>Role</th><th>Length (bp)</th><th>Target (pmol)</th>"
            "<th>Mass (ng)</th><th>Stock (ng/&mu;L)</th><th>Volume (&mu;L)</th></tr></thead>"
            f"<tbody>{''.join(mass_row_parts)}</tbody></table>\n"
        )

    gel_html = ""
    if proto.agarose_gel_recommendation:
        gel = proto.agarose_gel_recommendation
        all_b = ", ".join(f"{b} bp" for b in gel.get("all_digest_bands_bp", [])) or "N/A"
        exc_b = ", ".join(f"{b} bp" for b in gel.get("excised_byproduct_bands_bp", [])) or "None"
        gel_html = (
            "  <h2>Agarose Gel &amp; Digest Band Prediction</h2>\n"
            f"  <p><strong>Gel:</strong> <code>{esc(str(gel['agarose_pct']))}%</code> agarose &middot; "
            f"<strong>Ladder:</strong> <code>{esc(str(gel['ladder']))}</code> &middot; "
            f"<strong>All Digest Bands:</strong> {esc(all_b)} &middot; "
            f"<strong>Excised Byproducts:</strong> {esc(exc_b)}</p>\n"
        )

    ctrl_html = ""
    if proto.wet_lab_controls:
        ctrl_rows = "".join(
            "<tr>"
            f"<td><strong>{esc(str(c['control']))}</strong></td>"
            f"<td>{esc(str(c['name']))}</td>"
            f"<td>{esc(str(c['purpose']))}</td>"
            f"<td>{esc(str(c['expected_outcome']))}</td>"
            "</tr>"
            for c in proto.wet_lab_controls
        )
        ctrl_html = (
            "  <h2>Mandatory Wet-Lab Controls</h2>\n"
            "  <table><thead><tr><th>Control</th><th>Description</th><th>Purpose</th><th>Expected Result</th></tr></thead>"
            f"<tbody>{ctrl_rows}</tbody></table>\n"
        )

    enz_rows = "".join(
        "<tr>"
        f"<td><code>{esc(str(e['name']))}</code></td>"
        f"<td><code>{esc(str(e['site']))}</code></td>"
        f"<td>{esc(str(e['overhang_type']))}</td>"
        f"<td>{esc(str(e['opt_temp_c']))}</td>"
        f"<td>{esc(str(e['heat_inactivation']))}</td>"
        "</tr>"
        for e in proto.enzymes
    ) or "<tr><td colspan=\"5\">No restriction enzymes recorded.</td></tr>"

    primer_row_parts: list[str] = []
    for p in proto.primers:
        tm_val = p.get("tm_c")
        tm_txt = f"{tm_val:.1f}" if isinstance(tm_val, (int, float)) else "—"
        primer_row_parts.append(
            "<tr>"
            f"<td><code>{esc(str(p['name']))}</code></td>"
            f"<td><code>{esc(str(p['sequence']))}</code></td>"
            f"<td>{esc(str(p['length_nt']))}</td>"
            f"<td>{esc(tm_txt)}</td>"
            f"<td>{esc(str(p['tail_len']))}</td>"
            f"<td>{esc(str(p['strand']))}</td>"
            "</tr>"
        )
    primer_rows = "".join(primer_row_parts) or "<tr><td colspan=\"6\">No primers recorded.</td></tr>"

    check_rows = "".join(
        "<tr>"
        f"<td>{esc(str(c['pair_name']))}</td>"
        f"<td><code>{esc(str(c['fwd_primer']))}</code></td>"
        f"<td><code>{esc(str(c['rev_primer']))}</code></td>"
        f"<td>{esc(str(c['expected_amplicon_bp']))}</td>"
        f"<td>{esc(str(c['junction_covered']))}</td>"
        "</tr>"
        for c in proto.colony_pcr_checks
    )

    return (
        "<!DOCTYPE html>\n"
        "<html lang=\"en\">\n"
        "<head>\n"
        "  <meta charset=\"utf-8\" />\n"
        f"  <title>Cloning Protocol — {esc(proto.record_name or proto.record_id)}</title>\n"
        "  <style>\n"
        "    body { font-family: system-ui, -apple-system, sans-serif; max-width: 920px; margin: 2rem auto; padding: 0 1.5rem; color: #0f172a; line-height: 1.55; }\n"
        "    h1, h2, h3 { color: #0f172a; }\n"
        "    code { background: #f1f5f9; padding: 0.1rem 0.35rem; border-radius: 4px; }\n"
        "    table { width: 100%; border-collapse: collapse; margin: 1rem 0; }\n"
        "    th, td { border: 1px solid #cbd5e1; padding: 0.45rem 0.65rem; text-align: left; }\n"
        "    th { background: #f8fafc; }\n"
        "    .step { border-left: 3px solid #0284c7; padding-left: 1rem; margin: 1rem 0; }\n"
        "    .advisory { background: #fef3c7; border-left: 3px solid #d97706; padding: 0.45rem 0.75rem; }\n"
        "    .meta { color: #475569; font-size: 0.92rem; }\n"
        "  </style>\n"
        "</head>\n"
        "<body>\n"
        f"  <h1>Cloning Protocol: {esc(proto.record_name or proto.record_id)}</h1>\n"
        f"  <p><strong>Construct:</strong> <code>{esc(proto.record_id)}</code> &middot; "
        f"<strong>Topology:</strong> <code>{esc(proto.topology)}</code> &middot; "
        f"<strong>Length:</strong> {proto.length_bp} bp</p>\n"
        "  <h2>Materials &amp; Methods — Plasmid Construction</h2>\n"
        f"  <p>{esc(proto.materials_and_methods)}</p>\n"
        "  <h2>Wet-Lab Bench Reactions</h2>\n"
        f"  {''.join(step_blocks)}\n"
        f"{mass_rows}"
        f"{gel_html}"
        f"{ctrl_html}"
        "  <h2>Enzymes</h2>\n"
        "  <table><thead><tr><th>Enzyme</th><th>Site</th><th>Overhang</th><th>Opt Temp (°C)</th><th>Heat Inactivation</th></tr></thead>"
        f"<tbody>{enz_rows}</tbody></table>\n"
        "  <h2>Primers</h2>\n"
        "  <table><thead><tr><th>Name</th><th>Sequence (5'&rarr;3')</th><th>Length (nt)</th><th>Tm (&deg;C)</th><th>Tail</th><th>Strand</th></tr></thead>"
        f"<tbody>{primer_rows}</tbody></table>\n"
        "  <h2>Expected Colony PCR Check Sizes</h2>\n"
        "  <table><thead><tr><th>Check</th><th>Forward</th><th>Reverse</th><th>Expected (bp)</th><th>Junction</th></tr></thead>"
        f"<tbody>{check_rows}</tbody></table>\n"
        f"  <footer class=\"meta\" style=\"margin-top:2rem;padding-top:0.75rem;border-top:1px solid #cbd5e1;\">{esc(proto.attribution)}</footer>\n"
        "</body>\n"
        "</html>\n"
    )


def export_cloning_protocol(
    record: SequenceRecord,
    format: Literal["markdown", "html", "json"] = "markdown",
    *,
    stock_concentrations_ng_ul: Mapping[str, float] | None = None,
    backbone_ng: float = 100.0,
    insert_molar_ratio: float | None = None,
) -> str:
    """Export deterministic wet-lab cloning protocol as `markdown`, `html`, or `json`."""
    proto = build_cloning_protocol(
        record,
        stock_concentrations_ng_ul=stock_concentrations_ng_ul,
        backbone_ng=backbone_ng,
        insert_molar_ratio=insert_molar_ratio,
    )
    fmt = format.strip().lower()
    if fmt == "markdown":
        return _render_protocol_markdown(proto)
    if fmt == "html":
        return _render_protocol_html(proto)
    if fmt == "json":
        return canonical_json_dumps(proto.model_dump(mode="json"))
    raise ValueError(f"Unsupported cloning protocol export format: {format!r}.")
