"""SnapGene binary (`.dna`, `.rna`, `.prot`) reader/writer using `sgffp`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from sgffp import (
    HistoryOperation,
    SgffBindingSite,
    SgffFeature,
    SgffObject,
    SgffPrimer,
    SgffReader,
    SgffSegment,
    SgffWriter,
)

from nuklain.model import (
    AncestorRef,
    Feature,
    HistoryNode,
    HistoryPatch,
    MoleculeType,
    Primer,
    SequenceRecord,
    Strand,
    Topology,
    chunk_sequence_80,
    compute_seq_sha256,
)

_SGFF_OP_TO_TOOL: dict[str, str] = {
    HistoryOperation.AMPLIFY.value: "pcr",
    HistoryOperation.DIGEST.value: "digest",
    HistoryOperation.LIGATE.value: "ligation",
    HistoryOperation.GIBSON.value: "gibson",
    HistoryOperation.GOLDEN_GATE.value: "golden_gate",
    HistoryOperation.INSERT.value: "seq_edit",
    HistoryOperation.INSERT_MULTI.value: "seq_edit",
    HistoryOperation.REPLACE.value: "seq_edit",
    HistoryOperation.FLIP.value: "seq_edit",
    HistoryOperation.NEW_FROM_SELECTION.value: "seq_edit",
    HistoryOperation.MUTAGENESIS.value: "primer_design",
    HistoryOperation.MAKE_DNA.value: "create",
    HistoryOperation.MAKE_RNA.value: "create",
    HistoryOperation.MAKE_PROTEIN.value: "create",
    HistoryOperation.INVALID.value: "import",
}

_TOOL_TO_SGFF_OP: dict[str, str] = {
    "pcr": HistoryOperation.AMPLIFY.value,
    "digest": HistoryOperation.DIGEST.value,
    "ligation": HistoryOperation.LIGATE.value,
    "gibson": HistoryOperation.GIBSON.value,
    "golden_gate": HistoryOperation.GOLDEN_GATE.value,
    "primer_design": HistoryOperation.MUTAGENESIS.value,
    "seq_edit": HistoryOperation.REPLACE.value,
    "create": HistoryOperation.MAKE_DNA.value,
    "import": HistoryOperation.INVALID.value,
}


def _detect_molecule(sgff: SgffObject, *, ext_hint: str | None = None) -> MoleculeType:
    block_id = sgff.sequence.block_id
    if block_id == 21:
        return "PROTEIN"
    if block_id == 32:
        return "RNA"
    if block_id in (0, 1):
        return "DNA"

    cookie_type = sgff.cookie.type_of_sequence
    if cookie_type == 2:
        return "PROTEIN"
    if cookie_type == 7:
        return "RNA"
    if cookie_type == 1:
        return "DNA"

    if ext_hint:
        low = ext_hint.lower()
        if low == ".prot":
            return "PROTEIN"
        if low == ".rna":
            return "RNA"
    return "DNA"


def _detect_topology(sgff: SgffObject, molecule: MoleculeType) -> Topology:
    if molecule == "PROTEIN":
        return "linear"
    block_id = sgff.sequence.block_id
    if block_id in (0, 32):
        return "circular" if sgff.sequence.is_circular else "linear"
    if 0 in sgff.blocks:
        blk0 = sgff.blocks[0][0]
        if isinstance(blk0, dict) and blk0.get("topology") == "circular":
            return "circular"
    if sgff.has_history and sgff.history.tree and sgff.history.tree.root:
        return "circular" if sgff.history.tree.root.circular else "linear"
    return "linear"


def _sanitize_json_value(value: Any) -> Any:
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, list):
        return [_sanitize_json_value(item) for item in value]
    if isinstance(value, dict):
        return {str(k): _sanitize_json_value(v) for k, v in value.items()}
    return str(value)


def _sgff_qualifier_value(value: Any) -> Any:
    if isinstance(value, bool):
        return str(value).lower()
    if isinstance(value, int):
        return value
    if isinstance(value, list):
        return [_sgff_qualifier_value(item) for item in value]
    return str(value)


def _compute_minimal_patch(prev_seq: str, curr_seq: str) -> HistoryPatch:
    if prev_seq == curr_seq:
        return HistoryPatch()
    n_prev = len(prev_seq)
    n_curr = len(curr_seq)
    prefix = 0
    limit = min(n_prev, n_curr)
    while prefix < limit and prev_seq[prefix] == curr_seq[prefix]:
        prefix += 1

    suffix = 0
    while (
        suffix < (limit - prefix)
        and prev_seq[n_prev - 1 - suffix] == curr_seq[n_curr - 1 - suffix]
    ):
        suffix += 1

    prev_mid_end = n_prev - suffix
    curr_mid_end = n_curr - suffix
    removed = prev_seq[prefix:prev_mid_end]
    inserted = curr_seq[prefix:curr_mid_end]

    if not removed and inserted:
        return HistoryPatch(
            fwd=[{"ins": [prefix, inserted]}],
            rev=[{"del": [prefix, curr_mid_end]}],
        )
    if removed and not inserted:
        return HistoryPatch(
            fwd=[{"del": [prefix, prev_mid_end]}],
            rev=[{"ins": [prefix, removed]}],
        )
    return HistoryPatch(
        fwd=[{"rep": [prefix, prev_mid_end, inserted]}],
        rev=[{"rep": [prefix, curr_mid_end, removed]}],
    )


def _extract_features(sgff: SgffObject, seq_len: int, topology: Topology) -> list[Feature]:
    if not sgff.has_features:
        return []
    features: list[Feature] = []
    for idx, feat in enumerate(sgff.features, 1):
        strand: Strand = -1 if feat.strand == "-" else 1
        segs = feat.segments
        start = 0
        end = 0
        quals: dict[str, Any] = {
            str(k): _sanitize_json_value(v) for k, v in feat.qualifiers.items()
        }
        if len(segs) == 1:
            start = segs[0].start
            end = segs[0].end
        elif len(segs) == 2 and topology == "circular" and seq_len > 0:
            s0, s1 = segs[0], segs[1]
            if s0.end == seq_len and s1.start == 0:
                start, end = s0.start, s1.end
            elif s1.end == seq_len and s0.start == 0:
                start, end = s1.start, s0.end
            else:
                start, end = feat.start, feat.end
                quals["_sgff_segments"] = [[s.start, s.end] for s in segs]
        elif segs:
            start, end = feat.start, feat.end
            quals["_sgff_segments"] = [[s.start, s.end] for s in segs]

        if seq_len > 0:
            start = max(0, min(start, seq_len))
            end = max(0, min(end, seq_len))
            if start == seq_len and end == 0 and topology == "circular":
                start, end = 0, 0
            if topology == "linear" and start > end:
                start, end = end, start
        else:
            start, end = 0, 0

        if feat.reading_frame is not None and "reading_frame" not in quals:
            quals["reading_frame"] = feat.reading_frame

        raw_color = feat.color or (segs[0].color if segs else None)
        color = raw_color.strip() if isinstance(raw_color, str) and raw_color.strip() else None

        features.append(
            Feature(
                id=f"f{idx}",
                start=start,
                end=end,
                strand=strand,
                type=feat.type or "misc_feature",
                label=feat.name or "",
                color=color,
                qualifiers=quals,
            )
        )
    return features


def _extract_primers(sgff: SgffObject, seq_len: int) -> list[Primer]:
    if not sgff.has_primers:
        return []
    primers: list[Primer] = []
    for idx, primer in enumerate(sgff.primers, 1):
        chosen_bs: SgffBindingSite | None = None
        for bs in primer.binding_sites:
            if not bs.simplified:
                chosen_bs = bs
                break
        if chosen_bs is None and primer.binding_sites:
            chosen_bs = primer.binding_sites[0]

        p_seq = "".join(primer.sequence.split()).upper()
        if chosen_bs is not None:
            start = max(0, min(chosen_bs.start, seq_len)) if seq_len > 0 else 0
            end = max(0, min(chosen_bs.end, seq_len)) if seq_len > 0 else 0
            strand: Strand = -1 if chosen_bs.bound_strand == "-" else 1
            annealed_len = len(chosen_bs.annealed_bases.strip())
            tail_len = max(0, len(p_seq) - annealed_len) if annealed_len > 0 else 0
            tm = chosen_bs.melting_temperature
        else:
            start, end, strand, tail_len, tm = 0, 0, 1, 0, None

        primers.append(
            Primer(
                id=f"p{idx}",
                name=primer.name or f"primer_{idx}",
                sequence=p_seq,
                start=start,
                end=end,
                strand=strand,
                tail_len=tail_len,
                tm=tm,
            )
        )
    return primers


def _extract_history(
    sgff: SgffObject,
    molecule: MoleculeType,
) -> tuple[dict[str, AncestorRef], list[HistoryNode], str | None]:
    if not sgff.has_history or not sgff.history.tree or not sgff.history.tree.root:
        return {}, [], None

    history_obj = sgff.history
    tree = history_obj.tree
    assert tree is not None

    ancestors: dict[str, AncestorRef] = {}
    history: list[HistoryNode] = []
    node_ref: dict[int, str] = {}
    node_seq_cache: dict[int, str] = {}
    op_counter = 0

    def _get_seq(node_id: int) -> str:
        if node_id not in node_seq_cache:
            raw = history_obj.get_sequence_at(node_id) or ""
            clean = "".join(raw.split()).upper()
            if molecule == "RNA" and "T" in clean and "U" not in clean:
                clean = clean.replace("T", "U")
            node_seq_cache[node_id] = clean
        return node_seq_cache[node_id]

    for t_node in tree.walk_reverse():
        node_seq = _get_seq(t_node.id)
        if not t_node.children:
            if t_node.id == tree.root.id and t_node.operation == HistoryOperation.INVALID.value:
                continue
            if not t_node.children and t_node.id == tree.root.id:
                op_counter += 1
                op_id = f"op_{op_counter:04d}"
                params: dict[str, Any] = {
                    "sgff_operation": t_node.operation,
                    "sgff_id": t_node.id,
                }
                if t_node.name:
                    params["name"] = t_node.name
                history.append(
                    HistoryNode(
                        op=op_id,
                        parents=[],
                        tool=_SGFF_OP_TO_TOOL.get(t_node.operation, t_node.operation),
                        actor="user",
                        params=params,
                        patch=HistoryPatch(),
                    )
                )
                node_ref[t_node.id] = op_id
                continue

            anc_key = (
                compute_seq_sha256(node_seq) if node_seq else f"sgff_node:{t_node.id}"
            )
            if anc_key not in ancestors:
                ancestors[anc_key] = AncestorRef(
                    name=t_node.name or f"node_{t_node.id}",
                    topology="circular" if t_node.circular else "linear",
                    length=t_node.seq_len or len(node_seq),
                    origin=f"snapgene:node_{t_node.id}",
                    seq=chunk_sequence_80(node_seq) if node_seq else None,
                )
            node_ref[t_node.id] = anc_key
            continue

        op_counter += 1
        op_id = f"op_{op_counter:04d}"
        parents = [node_ref[child.id] for child in t_node.children if child.id in node_ref]

        params = {
            "sgff_operation": t_node.operation,
            "sgff_id": t_node.id,
        }
        if t_node.name:
            params["name"] = t_node.name
        if t_node.parameters:
            params["parameters"] = dict(t_node.parameters)
        if t_node.oligos:
            params["oligos"] = [
                {"name": o.name, "sequence": o.sequence} for o in t_node.oligos
            ]
        if t_node.input_summaries:
            params["input_summaries"] = [
                {
                    "manipulation": s.manipulation,
                    "val1": s.val1,
                    "val2": s.val2,
                    "enzymes": list(s.enzymes),
                }
                for s in t_node.input_summaries
            ]

        patch = HistoryPatch()
        if t_node.children and node_seq:
            primary_child_seq = _get_seq(t_node.children[0].id)
            if primary_child_seq:
                patch = _compute_minimal_patch(primary_child_seq, node_seq)

        history.append(
            HistoryNode(
                op=op_id,
                parents=parents,
                tool=_SGFF_OP_TO_TOOL.get(t_node.operation, t_node.operation),
                actor="user",
                params=params,
                patch=patch,
            )
        )
        node_ref[t_node.id] = op_id

    head_op = history[-1].op if history else None
    return ancestors, history, head_op


def sgff_to_sequence_record(
    sgff: SgffObject,
    *,
    record_id: str | None = None,
    ext_hint: str | None = None,
) -> SequenceRecord:
    """Convert an in-memory `SgffObject` into a canonical `SequenceRecord`."""
    molecule = _detect_molecule(sgff, ext_hint=ext_hint)
    topology = _detect_topology(sgff, molecule)

    raw_seq = sgff.sequence.value
    if not raw_seq and 1 in sgff.blocks:
        blk1 = sgff.blocks[1][0]
        if isinstance(blk1, dict):
            raw_seq = str(blk1.get("sequence", ""))
    clean_seq = "".join(raw_seq.split()).upper()
    if molecule == "RNA" and "T" in clean_seq and "U" not in clean_seq:
        clean_seq = clean_seq.replace("T", "U")
    seq_len = len(clean_seq)

    root_name = ""
    if sgff.has_history and sgff.history.tree and sgff.history.tree.root:
        root_name = sgff.history.tree.root.name.strip()

    resolved_id = (record_id or root_name or "snapgene_seq").strip() or "snapgene_seq"
    resolved_name = root_name if root_name and root_name != resolved_id else None

    methylation: dict[str, bool] = {}
    seq_data = sgff.sequence.data
    if seq_data.dam_methylated:
        methylation["dam"] = True
    if seq_data.dcm_methylated:
        methylation["dcm"] = True
    if seq_data.ecoki_methylated:
        methylation["ecoki"] = True

    notes: str | None = None
    if sgff.has_notes:
        desc = sgff.notes.description.strip()
        if desc:
            notes = desc
        else:
            comments = str(sgff.notes.get("Comments", "") or "").strip()
            if comments:
                notes = comments

    features = _extract_features(sgff, seq_len, topology)
    primers = _extract_primers(sgff, seq_len)
    ancestors, history, head_op = _extract_history(sgff, molecule)

    base = SequenceRecord.from_sequence(
        clean_seq,
        id=resolved_id,
        name=resolved_name,
        molecule=molecule,
        topology=topology,
        features=features,
        primers=primers,
        notes=notes,
    )
    return base.model_copy(
        update={
            "head_op": head_op,
            "current": base.current.model_copy(update={"methylation": methylation}),
            "ancestors": ancestors,
            "history": history,
        }
    )


def _resolve_op_sequence(record: SequenceRecord, op_id: str) -> str:
    if op_id == record.head_op:
        return record.sequence_str()
    try:
        from nuklain.history.dag import checkout_state

        checked = checkout_state(record, op_id)
        return checked.sequence_str()
    except Exception:
        return record.sequence_str()


def sequence_record_to_sgff(
    record: SequenceRecord,
    *,
    include_history: bool = True,
) -> SgffObject:
    """Convert a `SequenceRecord` into an `SgffObject` ready for `.dna`/`.rna`/`.prot` export."""
    seq_str = record.sequence_str()
    mol_lower = "protein" if record.molecule == "PROTEIN" else record.molecule.lower()
    strandedness = "double" if record.molecule == "DNA" else "single"
    topo = "linear" if record.molecule == "PROTEIN" else record.topology

    sgff = SgffObject.new(
        sequence=seq_str,
        topology=topo,
        strandedness=strandedness,
        sequence_type=mol_lower,
    )
    if not seq_str:
        sgff.sequence.data.topology = topo
        sgff.sequence.data.strandedness = strandedness
        sgff.sequence._block_id = SgffObject.BLOCK_MAP[mol_lower]
        sgff.sequence._sync()

    if record.current.methylation:
        sgff.sequence.data.dam_methylated = bool(record.current.methylation.get("dam", False))
        sgff.sequence.data.dcm_methylated = bool(record.current.methylation.get("dcm", False))
        sgff.sequence.data.ecoki_methylated = bool(record.current.methylation.get("ecoki", False))
        sgff.sequence._sync()

    if record.current.notes:
        sgff.notes.description = record.current.notes

    for feat in record.current.features:
        strand = "-" if feat.strand == -1 else "+"
        quals: dict[str, Any] = {}
        raw_segs = feat.qualifiers.get("_sgff_segments")
        for key, val in feat.qualifiers.items():
            if key in {"_sgff_segments", "reading_frame"}:
                continue
            quals[key] = _sgff_qualifier_value(val)

        if isinstance(raw_segs, list) and len(raw_segs) >= 2:
            segments = [
                SgffSegment(start=int(pair[0]), end=int(pair[1]), color=feat.color)
                for pair in raw_segs
            ]
        else:
            segments = [SgffSegment(start=feat.start, end=feat.end, color=feat.color)]

        rf_val = feat.qualifiers.get("reading_frame")
        reading_frame = int(rf_val) if isinstance(rf_val, int) else None

        sgff.features.add(
            SgffFeature(
                name=feat.label or feat.id,
                type=feat.type or "misc_feature",
                strand=strand,
                segments=segments,
                qualifiers=quals,
                color=feat.color,
                reading_frame=reading_frame,
            )
        )

    for primer in record.current.primers:
        binding_sites: list[SgffBindingSite] = []
        if primer.end > 0:
            annealed_len = max(0, len(primer.sequence) - primer.tail_len)
            annealed = primer.sequence[-annealed_len:] if annealed_len > 0 else primer.sequence
            binding_sites.append(
                SgffBindingSite(
                    start=primer.start,
                    end=primer.end,
                    bound_strand="-" if primer.strand == -1 else "+",
                    annealed_bases=annealed,
                    melting_temperature=primer.tm,
                )
            )
        sgff.primers.add(
            SgffPrimer(
                name=primer.name,
                sequence=primer.sequence,
                binding_sites=binding_sites,
            )
        )

    if include_history and (record.history or record.ancestors):
        sgff_type_name = (
            "Protein" if record.molecule == "PROTEIN" else record.molecule
        )
        nodes_spec: list[dict[str, Any]] = []
        ref_to_nid: dict[str, int] = {}
        next_id = 1

        for anc_key in sorted(record.ancestors):
            anc = record.ancestors[anc_key]
            nid = next_id
            next_id += 1
            ref_to_nid[anc_key] = nid
            anc_seq = "".join(anc.seq) if anc.seq else ""
            nodes_spec.append(
                {
                    "id": nid,
                    "operation": HistoryOperation.INVALID.value,
                    "name": anc.name,
                    "type": sgff_type_name,
                    "strandedness": strandedness,
                    "circular": anc.topology == "circular",
                    "sequence": anc_seq,
                    "seq_len": anc.length or len(anc_seq),
                    "children": [],
                }
            )

        for idx, hnode in enumerate(record.history):
            nid = next_id
            next_id += 1
            ref_to_nid[hnode.op] = nid
            children_ids = [ref_to_nid[p] for p in hnode.parents if p in ref_to_nid]

            default_sgff_op = _TOOL_TO_SGFF_OP.get(hnode.tool, HistoryOperation.REPLACE.value)
            if hnode.tool == "create":
                default_sgff_op = {
                    "DNA": HistoryOperation.MAKE_DNA.value,
                    "RNA": HistoryOperation.MAKE_RNA.value,
                    "PROTEIN": HistoryOperation.MAKE_PROTEIN.value,
                }[record.molecule]
            sgff_op = str(hnode.params.get("sgff_operation") or default_sgff_op)

            is_head = hnode.op == record.head_op or idx == len(record.history) - 1
            node_seq = seq_str if is_head else _resolve_op_sequence(record, hnode.op)
            node_name = str(hnode.params.get("name") or record.name or record.id)

            spec_entry: dict[str, Any] = {
                "id": nid,
                "operation": sgff_op,
                "name": node_name,
                "type": sgff_type_name,
                "strandedness": strandedness,
                "circular": topo == "circular",
                "sequence": node_seq,
                "seq_len": len(node_seq),
                "children": children_ids,
            }
            if isinstance(hnode.params.get("parameters"), dict):
                raw_params = [
                    {"name": str(k), "val": str(v)}
                    for k, v in hnode.params["parameters"].items()
                ]
                if raw_params:
                    spec_entry["Parameter"] = (
                        raw_params[0] if len(raw_params) == 1 else raw_params
                    )
            nodes_spec.append(spec_entry)

        if nodes_spec:
            root_specs = [
                n for n in nodes_spec if all(n["id"] not in m["children"] for m in nodes_spec)
            ]
            if len(root_specs) > 1:
                # Connect disconnected ancestor/branch roots under a synthetic current root.
                nodes_spec.append(
                    {
                        "id": next_id,
                        "operation": HistoryOperation.REPLACE.value,
                        "name": record.name or record.id,
                        "type": sgff_type_name,
                        "strandedness": strandedness,
                        "circular": topo == "circular",
                        "sequence": seq_str,
                        "seq_len": len(seq_str),
                        "children": [r["id"] for r in root_specs],
                    }
                )
            sgff.ops.build_from_spec(nodes_spec, seq_str)

            # Fix block 11 sequence_type for RNA/Protein snapshots.
            if molecule_blk := (32 if record.molecule == "RNA" else (21 if record.molecule == "PROTEIN" else None)):
                for hist_node in sgff.history.nodes.values():
                    hist_node.sequence_type = molecule_blk
                sgff.history._sync_nodes()

    return sgff


def loads_snapgene(
    data: bytes,
    *,
    record_id: str | None = None,
    ext_hint: str | None = None,
) -> SequenceRecord:
    """Parse raw SnapGene `.dna`/`.rna`/`.prot` bytes into a `SequenceRecord`."""
    sgff = SgffReader.from_bytes(data)
    return sgff_to_sequence_record(sgff, record_id=record_id, ext_hint=ext_hint)


def dumps_snapgene(
    record: SequenceRecord,
    *,
    include_history: bool = True,
) -> bytes:
    """Serialize a `SequenceRecord` to SnapGene binary bytes."""
    sgff = sequence_record_to_sgff(record, include_history=include_history)
    return bytes(SgffWriter.to_bytes(sgff))


def load_snapgene(path: Path | str) -> SequenceRecord:
    """Read a SnapGene `.dna`, `.rna`, or `.prot` file into a `SequenceRecord`."""
    src = Path(path)
    sgff = SgffReader.from_file(src)
    return sgff_to_sequence_record(sgff, record_id=src.stem, ext_hint=src.suffix)


def save_snapgene(
    record: SequenceRecord,
    path: Path | str,
    *,
    include_history: bool = True,
) -> Path:
    """Write a `SequenceRecord` to a SnapGene `.dna`, `.rna`, or `.prot` file."""
    dst = Path(path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    sgff = sequence_record_to_sgff(record, include_history=include_history)
    SgffWriter.to_file(sgff, dst)
    return dst
