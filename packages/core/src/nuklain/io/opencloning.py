"""OpenCloning LinkML JSON (`.oc.json`) sequence and provenance reader/writer.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from nuklain.io.fasta import loads_fasta
from nuklain.io.genbank import dumps_genbank, loads_genbank
from nuklain.model import (
    AncestorRef,
    HistoryNode,
    HistoryPatch,
    Primer,
    SequenceRecord,
    Topology,
    chunk_sequence_80,
    compute_seq_sha256,
    reverse_complement,
)

_TOOL_TO_OC_SOURCE: dict[str, str] = {
    "pcr": "PCRSource",
    "digest": "RestrictionEnzymeDigestionSource",
    "ligation": "LigationSource",
    "gibson": "GibsonAssemblySource",
    "golden_gate": "GoldenGateAssemblySource",
    "crispr_design": "CRISPRSource",
    "annotate": "AnnotationSource",
    "seq_edit": "ManuallyTypedSource",
    "import": "UploadedFileSource",
}

_OC_SOURCE_TO_TOOL: dict[str, str] = {
    "PCRSource": "pcr",
    "RestrictionEnzymeDigestionSource": "digest",
    "RestrictionAndLigationSource": "ligation",
    "LigationSource": "ligation",
    "GibsonAssemblySource": "gibson",
    "InFusionSource": "gibson",
    "GoldenGateAssemblySource": "golden_gate",
    "CRISPRSource": "crispr_design",
    "AnnotationSource": "annotate",
    "ManuallyTypedSource": "seq_edit",
    "UploadedFileSource": "import",
    "RepositoryIdSource": "import",
    "NCBISequenceSource": "connectors",
    "AddgeneIdSource": "connectors",
    "CopySource": "seq_edit",
}


def _parse_oc_sequence_entry(entry: dict[str, Any], index: int) -> SequenceRecord | None:
    raw_id = str(entry.get("id", f"oc_{index}"))
    seq_type = str(entry.get("type", ""))
    if seq_type == "TextFileSequence" or "file_content" in entry:
        content = str(entry.get("file_content", ""))
        if not content.strip():
            return None
        fmt = str(entry.get("sequence_file_format", "")).strip().lower()
        if fmt == "fasta" or (not fmt and content.lstrip().startswith(">")):
            recs = loads_fasta(content)
        else:
            recs = loads_genbank(content)
        return recs[0] if recs else None

    if "sequence" in entry and isinstance(entry["sequence"], str):
        seq_str = entry["sequence"].strip().upper()
        topo: Topology = "circular" if entry.get("circular") else "linear"
        name = str(entry.get("name")) if entry.get("name") else None
        return SequenceRecord.from_sequence(
            seq_str,
            id=str(entry.get("name") or raw_id),
            name=name,
            topology=topo,
        )
    return None


def _extract_input_seq_ids(source: dict[str, Any]) -> list[str]:
    raw_inputs = source.get("input", [])
    if not isinstance(raw_inputs, list):
        return []
    ids: list[str] = []
    for item in raw_inputs:
        if isinstance(item, dict) and "sequence" in item:
            ids.append(str(item["sequence"]))
        elif item is not None:
            ids.append(str(item))
    return ids


def _locate_primer_binding(primer_seq: str, target_seq: str) -> tuple[int, int, int]:
    if not primer_seq or not target_seq:
        return 0, 0, 1
    p_upper = primer_seq.upper()
    t_upper = target_seq.upper()
    pos = t_upper.find(p_upper)
    if pos != -1:
        return pos, pos + len(p_upper), 1
    try:
        p_rc = reverse_complement(p_upper, "DNA")
    except ValueError:
        return 0, 0, 1
    pos_rc = t_upper.find(p_rc)
    if pos_rc != -1:
        return pos_rc, pos_rc + len(p_rc), -1
    return 0, 0, 1


def loads_opencloning(text: str) -> SequenceRecord:
    """Parse OpenCloning LinkML `.oc.json` text into a `SequenceRecord`."""
    data = json.loads(text)
    if not isinstance(data, dict) or "sequences" not in data:
        raise ValueError("Invalid OpenCloning JSON: expected an object with 'sequences'.")

    raw_seqs = data.get("sequences", [])
    raw_sources = data.get("sources", [])
    raw_primers = data.get("primers", [])
    if not isinstance(raw_seqs, list) or not raw_seqs:
        raise ValueError("Invalid OpenCloning JSON: 'sequences' must be a non-empty list.")

    parsed_by_id: dict[str, SequenceRecord] = {}
    meta_by_id: dict[str, dict[str, Any]] = {}
    seq_ids_order: list[str] = []
    for idx, entry in enumerate(raw_seqs, 1):
        if not isinstance(entry, dict):
            continue
        sid = str(entry.get("id", idx))
        seq_ids_order.append(sid)
        meta_by_id[sid] = entry
        rec = _parse_oc_sequence_entry(entry, idx)
        if rec is not None:
            parsed_by_id[sid] = rec

    all_inputs: set[str] = set()
    output_to_source: dict[str, dict[str, Any]] = {}
    for src in raw_sources if isinstance(raw_sources, list) else []:
        if not isinstance(src, dict):
            continue
        for in_id in _extract_input_seq_ids(src):
            all_inputs.add(in_id)
        if src.get("output") is not None:
            output_to_source[str(src["output"])] = src

    terminal_id: str | None = None
    for sid in reversed(seq_ids_order):
        if sid not in all_inputs and sid in parsed_by_id:
            terminal_id = sid
            break
    if terminal_id is None:
        for sid in reversed(seq_ids_order):
            if sid in parsed_by_id:
                terminal_id = sid
                break
    if terminal_id is None:
        raise ValueError("OpenCloning JSON contains no decodable sequence content.")

    terminal_rec = parsed_by_id[terminal_id]
    terminal_seq_str = terminal_rec.sequence_str()

    ancestors: dict[str, AncestorRef] = {}
    history: list[HistoryNode] = []
    id_to_ref: dict[str, str] = {}

    # Register upstream leaf sequences as AncestorRefs
    for sid in seq_ids_order:
        if sid == terminal_id:
            continue
        src = output_to_source.get(sid)
        src_inputs = _extract_input_seq_ids(src) if src else []
        if not src_inputs:
            rec = parsed_by_id.get(sid)
            if rec is not None:
                rec_seq = rec.sequence_str()
                sha = compute_seq_sha256(rec_seq)
                origin = (
                    str(src.get("file_name") or f"opencloning:{sid}") if src else f"opencloning:{sid}"
                )
                ancestors[sha] = AncestorRef(
                    name=rec.name or rec.id,
                    topology=rec.topology,
                    length=rec.current.length,
                    origin=origin,
                    seq=chunk_sequence_80(rec_seq),
                )
                id_to_ref[sid] = sha
            else:
                meta = meta_by_id.get(sid, {})
                stub_key = f"oc_seq:{sid}"
                ancestors[stub_key] = AncestorRef(
                    name=str(meta.get("name") or f"seq_{sid}"),
                    topology="circular" if meta.get("circular") else "linear",
                    length=int(meta.get("length", 0)),
                    origin=str((src or {}).get("file_name") or f"opencloning:{sid}"),
                    seq=None,
                )
                id_to_ref[sid] = stub_key

    # Map cloning sources into HistoryNodes in order
    op_counter = 0
    for src in raw_sources if isinstance(raw_sources, list) else []:
        if not isinstance(src, dict):
            continue
        out_id = str(src.get("output", ""))
        src_inputs = _extract_input_seq_ids(src)
        src_type = str(src.get("type", "ManuallyTypedSource"))
        if not src_inputs and out_id != terminal_id:
            continue
        if not src_inputs and out_id == terminal_id and src_type in {"UploadedFileSource", "RepositoryIdSource"}:
            continue

        op_counter += 1
        op_id = f"op_{op_counter:04d}"
        parents = [id_to_ref.get(in_id, f"oc_seq:{in_id}") for in_id in src_inputs]
        tool = _OC_SOURCE_TO_TOOL.get(src_type, src_type)
        params = {
            k: v
            for k, v in src.items()
            if k not in {"id", "type", "input", "output"}
        }
        history.append(
            HistoryNode(
                op=op_id,
                parents=parents,
                tool=tool,
                actor="pipeline",
                params=params,
                patch=HistoryPatch(),
            )
        )
        if out_id:
            id_to_ref[out_id] = op_id

    primers: list[Primer] = []
    if isinstance(raw_primers, list):
        for idx, p_item in enumerate(raw_primers, 1):
            if not isinstance(p_item, dict):
                continue
            p_seq = str(p_item.get("sequence", "")).strip().upper()
            if "start" in p_item and "end" in p_item:
                p_start = int(p_item["start"])
                p_end = int(p_item["end"])
                p_strand = -1 if int(p_item.get("strand", 1)) == -1 else 1
            else:
                p_start, p_end, p_strand = _locate_primer_binding(p_seq, terminal_seq_str)
            primers.append(
                Primer(
                    id=f"p{idx}",
                    name=str(p_item.get("name") or f"primer_{idx}"),
                    sequence=p_seq,
                    start=p_start,
                    end=p_end,
                    strand=-1 if p_strand == -1 else 1,
                    tail_len=int(p_item.get("tail_len", 0)),
                    tm=float(p_item["tm"]) if p_item.get("tm") is not None else None,
                )
            )

    notes = terminal_rec.current.notes
    if not notes and isinstance(data.get("description"), str) and data["description"].strip():
        notes = data["description"].strip()

    head_op = history[-1].op if history else None
    term_src = output_to_source.get(terminal_id, {})
    rec_id = terminal_rec.id
    if rec_id.startswith("seq_") and term_src.get("output_name"):
        rec_id = str(term_src["output_name"])

    current_update: dict[str, Any] = {"notes": notes}
    if primers:
        current_update["primers"] = primers
    return terminal_rec.model_copy(
        update={
            "id": rec_id,
            "head_op": head_op,
            "current": terminal_rec.current.model_copy(update=current_update),
            "ancestors": ancestors,
            "history": history,
        }
    )


def dumps_opencloning(
    record: SequenceRecord,
    *,
    include_history: bool = True,
    embed_ancestors: bool = True,
) -> str:
    """Serialize a `SequenceRecord` into OpenCloning LinkML `.oc.json` text."""
    sequences: list[dict[str, Any]] = []
    sources: list[dict[str, Any]] = []
    ref_to_seq_id: dict[str, int] = {}
    next_seq_id = 1
    next_src_id = 1

    if include_history and (record.ancestors or record.history):
        for anc_key in sorted(record.ancestors.keys()):
            anc = record.ancestors[anc_key]
            sid = next_seq_id
            next_seq_id += 1
            ref_to_seq_id[anc_key] = sid
            if embed_ancestors and anc.seq:
                anc_rec = SequenceRecord.from_sequence(
                    "".join(anc.seq),
                    id=anc.name or f"ancestor_{sid}",
                    name=anc.name or None,
                    molecule=record.molecule,
                    topology=anc.topology,
                )
                sequences.append(
                    {
                        "id": sid,
                        "type": "TextFileSequence",
                        "sequence_file_format": "genbank",
                        "file_content": dumps_genbank(anc_rec, include_history=False),
                        "overhang_crick_3prime": 0,
                        "overhang_watson_3prime": 0,
                    }
                )
            else:
                sequences.append(
                    {
                        "id": sid,
                        "type": "TemplateSequence",
                        "name": anc.name,
                        "circular": anc.topology == "circular",
                        "length": anc.length,
                    }
                )
            sources.append(
                {
                    "id": next_src_id,
                    "type": "UploadedFileSource",
                    "input": [],
                    "output": sid,
                    "file_name": anc.origin or anc.name,
                    "sequence_file_format": "genbank",
                }
            )
            next_src_id += 1

        for idx, node in enumerate(record.history):
            is_last = idx == len(record.history) - 1
            sid = next_seq_id
            next_seq_id += 1
            ref_to_seq_id[node.op] = sid

            if is_last:
                sequences.append(
                    {
                        "id": sid,
                        "type": "TextFileSequence",
                        "sequence_file_format": "genbank",
                        "file_content": dumps_genbank(record, include_history=False),
                        "overhang_crick_3prime": 0,
                        "overhang_watson_3prime": 0,
                    }
                )
            else:
                sequences.append(
                    {
                        "id": sid,
                        "type": "TemplateSequence",
                        "name": f"{record.id}_{node.op}",
                        "circular": record.topology == "circular",
                    }
                )

            inputs = [
                {"sequence": ref_to_seq_id[parent]}
                for parent in node.parents
                if parent in ref_to_seq_id
            ]
            src_entry: dict[str, Any] = {
                "id": next_src_id,
                "type": _TOOL_TO_OC_SOURCE.get(node.tool, "ManuallyTypedSource"),
                "input": inputs,
                "output": sid,
            }
            for k, v in node.params.items():
                if k not in {"id", "type", "input", "output"}:
                    src_entry[k] = v
            sources.append(src_entry)
            next_src_id += 1
    else:
        sequences.append(
            {
                "id": 1,
                "type": "TextFileSequence",
                "sequence_file_format": "genbank",
                "file_content": dumps_genbank(record, include_history=False),
                "overhang_crick_3prime": 0,
                "overhang_watson_3prime": 0,
            }
        )
        sources.append(
            {
                "id": 1,
                "type": "UploadedFileSource",
                "input": [],
                "output": 1,
                "file_name": f"{record.id}.gb",
                "sequence_file_format": "genbank",
            }
        )

    primers = [
        {"id": idx, "name": p.name, "sequence": p.sequence}
        for idx, p in enumerate(record.current.primers, 1)
    ]

    payload: dict[str, Any] = {
        "schema_version": "0.4.0",
        "description": record.current.notes or "",
        "sequences": sequences,
        "sources": sources,
        "primers": primers,
    }
    return json.dumps(payload, indent=2, ensure_ascii=False) + "\n"


def load_opencloning(path: Path | str) -> SequenceRecord:
    """Read an OpenCloning `.oc.json` file into a `SequenceRecord`."""
    return loads_opencloning(Path(path).read_text(encoding="utf-8"))


def save_opencloning(
    record: SequenceRecord,
    path: Path | str,
    *,
    include_history: bool = True,
    embed_ancestors: bool = True,
) -> Path:
    """Write a `SequenceRecord` to an OpenCloning `.oc.json` file."""
    dst = Path(path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(
        dumps_opencloning(
            record,
            include_history=include_history,
            embed_ancestors=embed_ancestors,
        ),
        encoding="utf-8",
        newline="\n",
    )
    return dst
