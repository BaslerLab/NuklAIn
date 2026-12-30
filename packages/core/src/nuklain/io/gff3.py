"""GFF3 annotation + optional FASTA reader/writer for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path
from typing import Any
from urllib.parse import quote, unquote

from nuklain.io.fasta import dumps_fasta, loads_fasta
from nuklain.model import Feature, MoleculeType, SequenceRecord, Strand, Topology

_GFF3_SAFE_CHARS = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789._:-+#@()[]/ "


def _gff3_escape(value: str) -> str:
    return quote(value, safe=_GFF3_SAFE_CHARS).replace(";", "%3B").replace("=", "%3D").replace(",", "%2C")


def _parse_attributes(raw: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    if not raw or raw == ".":
        return attrs
    for item in raw.split(";"):
        part = item.strip()
        if not part or "=" not in part:
            continue
        key, val = part.split("=", 1)
        attrs[unquote(key.strip())] = unquote(val.strip())
    return attrs


def _format_attributes(attrs: dict[str, str]) -> str:
    if not attrs:
        return "."
    return ";".join(f"{_gff3_escape(k)}={_gff3_escape(v)}" for k, v in attrs.items())


def _merge_split_origin_features(features: list[Feature], seq_len: int) -> list[Feature]:
    if seq_len <= 0 or len(features) < 2:
        return features
    by_id: dict[str, list[int]] = {}
    for idx, feat in enumerate(features):
        by_id.setdefault(feat.id, []).append(idx)

    consumed: set[int] = set()
    merged: list[Feature] = []
    for idx, feat in enumerate(features):
        if idx in consumed:
            continue
        indices = by_id.get(feat.id, [idx])
        if len(indices) == 2 and idx == indices[0]:
            f1 = features[indices[0]]
            f2 = features[indices[1]]
            if f1.strand == f2.strand and f1.type == f2.type:
                if f1.end == seq_len and f2.start == 0:
                    merged.append(f1.model_copy(update={"start": f1.start, "end": f2.end}))
                    consumed.update(indices)
                    continue
                if f2.end == seq_len and f1.start == 0:
                    merged.append(f1.model_copy(update={"start": f2.start, "end": f1.end}))
                    consumed.update(indices)
                    continue
        consumed.add(idx)
        merged.append(feat)
    return merged


def loads_gff3(text: str) -> list[SequenceRecord]:
    """Parse GFF3 text (with optional `##FASTA` section) into `SequenceRecord` objects."""
    if not text.strip():
        raise ValueError("Empty GFF3 input.")

    fasta_marker = "##FASTA"
    if fasta_marker in text:
        gff_part, fasta_part = text.split(fasta_marker, 1)
    else:
        gff_part, fasta_part = text, ""

    fasta_by_id: dict[str, SequenceRecord] = {}
    if fasta_part.strip():
        for rec in loads_fasta(fasta_part):
            fasta_by_id[rec.id] = rec

    region_lengths: dict[str, int] = {}
    meta_map: dict[str, dict[str, str]] = {}
    raw_rows: dict[str, list[tuple[str, str, int, int, Strand, dict[str, str]]]] = {}
    seq_order: list[str] = list(fasta_by_id.keys())

    for raw_line in gff_part.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("##sequence-region"):
            parts = line.split()
            if len(parts) >= 4:
                seq_id = parts[1]
                region_lengths[seq_id] = int(parts[3])
                if seq_id not in seq_order:
                    seq_order.append(seq_id)
            continue
        if line.startswith("#!nuklain-meta "):
            payload = line[len("#!nuklain-meta ") :].strip()
            seq_id, _, attr_str = payload.partition(" ")
            meta_map[seq_id] = _parse_attributes(attr_str)
            if seq_id and seq_id not in seq_order:
                seq_order.append(seq_id)
            continue
        if line.startswith("#"):
            continue

        cols = raw_line.rstrip("\r\n").split("\t")
        if len(cols) != 9:
            raise ValueError(f"Invalid GFF3 line (expected 9 tab-separated columns): {raw_line!r}")

        seq_id = unquote(cols[0].strip())
        feat_type = unquote(cols[2].strip()) or "misc_feature"
        gff_start = int(cols[3])
        gff_end = int(cols[4])
        strand: Strand = -1 if cols[6].strip() == "-" else 1
        phase = cols[7].strip()
        attrs = _parse_attributes(cols[8])
        if phase in {"0", "1", "2"} and "codon_start" not in attrs:
            attrs["codon_start"] = str(int(phase) + 1)

        if seq_id not in seq_order:
            seq_order.append(seq_id)
        raw_rows.setdefault(seq_id, []).append(
            (attrs.get("ID", ""), feat_type, gff_start, gff_end, strand, attrs)
        )

    if not seq_order:
        raise ValueError("No sequence regions or features found in GFF3 input.")

    records: list[SequenceRecord] = []
    for seq_id in seq_order:
        fasta_rec = fasta_by_id.get(seq_id)
        meta = meta_map.get(seq_id, {})
        rows = raw_rows.get(seq_id, [])

        inferred_len = 0
        if fasta_rec is not None:
            inferred_len = fasta_rec.current.length
        elif seq_id in region_lengths:
            inferred_len = region_lengths[seq_id]
        elif rows:
            inferred_len = max(r[3] for r in rows)

        raw_mol = meta.get("molecule") or (fasta_rec.molecule if fasta_rec else "DNA")
        molecule: MoleculeType = (
            "PROTEIN"
            if raw_mol == "PROTEIN"
            else ("RNA" if raw_mol == "RNA" else "DNA")
        )
        topology: Topology = (
            "circular" if meta.get("topology") == "circular" else "linear"
        )
        for _, feat_type, _, gff_end, _, attrs in rows:
            if attrs.get("Is_circular", "").lower() == "true" and feat_type == "region":
                topology = "circular"
            if inferred_len > 0 and gff_end > inferred_len:
                topology = "circular"
        if molecule == "PROTEIN":
            topology = "linear"

        features: list[Feature] = []
        for idx, (raw_fid, feat_type, gff_start, gff_end, strand, attrs) in enumerate(rows, 1):
            is_zero = attrs.pop("nuklain_zero_len", "").lower() == "true"
            if is_zero:
                start = max(0, gff_start - 1)
                end = start
            elif topology == "circular" and inferred_len > 0 and gff_end > inferred_len:
                start = gff_start - 1
                end = ((gff_end - 1) % inferred_len) + 1
            else:
                start = max(0, gff_start - 1)
                end = gff_end

            fid = raw_fid or f"f{idx}"
            label = attrs.pop("Name", "")
            color = attrs.pop("color", None) or None
            attrs.pop("ID", None)
            quals: dict[str, Any] = dict(attrs)
            features.append(
                Feature(
                    id=fid,
                    start=start,
                    end=end,
                    strand=strand,
                    type=feat_type,
                    label=label,
                    color=color,
                    qualifiers=quals,
                )
            )

        if topology == "circular" and inferred_len > 0:
            features = _merge_split_origin_features(features, inferred_len)

        seq_str = fasta_rec.sequence_str() if fasta_rec is not None else ("N" * inferred_len)
        rec_name = meta.get("name") or (fasta_rec.name if fasta_rec else None)
        notes = meta.get("notes") or None
        records.append(
            SequenceRecord.from_sequence(
                seq_str,
                id=seq_id,
                name=rec_name,
                molecule=molecule,
                topology=topology,
                features=features,
                notes=notes,
            )
        )
    return records


def dumps_gff3(
    records: SequenceRecord | Sequence[SequenceRecord],
    *,
    include_fasta: bool = True,
    line_width: int = 80,
) -> str:
    """Serialize one or more `SequenceRecord` instances to GFF3 text."""
    items = [records] if isinstance(records, SequenceRecord) else list(records)
    if not items:
        raise ValueError("Cannot serialize an empty sequence list to GFF3.")

    lines: list[str] = ["##gff-version 3"]
    for rec in items:
        seq_len = rec.current.length
        if seq_len > 0:
            lines.append(f"##sequence-region {rec.id} 1 {seq_len}")
        meta_attrs: dict[str, str] = {
            "molecule": rec.molecule,
            "topology": rec.topology,
        }
        if rec.name:
            meta_attrs["name"] = rec.name
        if rec.current.notes:
            meta_attrs["notes"] = rec.current.notes
        lines.append(f"#!nuklain-meta {rec.id} {_format_attributes(meta_attrs)}")

        for feat in rec.current.features:
            attrs: dict[str, str] = {"ID": feat.id}
            if feat.label:
                attrs["Name"] = feat.label
            if feat.color:
                attrs["color"] = feat.color

            if feat.start == feat.end:
                gff_start = feat.start + 1
                gff_end = feat.start + 1
                attrs["nuklain_zero_len"] = "true"
            elif feat.start > feat.end and rec.topology == "circular" and seq_len > 0:
                gff_start = feat.start + 1
                gff_end = seq_len + feat.end
            else:
                gff_start = feat.start + 1
                gff_end = feat.end

            for key, val in feat.qualifiers.items():
                if key in {"ID", "Name", "color"}:
                    continue
                if isinstance(val, list):
                    attrs[key] = ",".join(str(x) for x in val)
                else:
                    attrs[key] = str(val)

            strand_char = "-" if feat.strand == -1 else "+"
            phase = "."
            if feat.type.upper() == "CDS":
                raw_cs = feat.qualifiers.get("codon_start", 1)
                try:
                    cs = int(raw_cs[0] if isinstance(raw_cs, list) else raw_cs)
                    phase = str(max(0, min(2, cs - 1)))
                except (TypeError, ValueError):
                    phase = "0"

            row = "\t".join(
                [
                    _gff3_escape(rec.id),
                    "NuklAIn",
                    _gff3_escape(feat.type or "misc_feature"),
                    str(gff_start),
                    str(gff_end),
                    ".",
                    strand_char,
                    phase,
                    _format_attributes(attrs),
                ]
            )
            lines.append(row)

    if include_fasta:
        lines.append("##FASTA")
        lines.append(dumps_fasta(items, line_width=line_width).rstrip("\n"))

    return "\n".join(lines) + "\n"


def load_gff3(path: Path | str) -> list[SequenceRecord]:
    """Read a GFF3 file into a list of `SequenceRecord` instances."""
    return loads_gff3(Path(path).read_text(encoding="utf-8"))


def save_gff3(
    records: SequenceRecord | Sequence[SequenceRecord],
    path: Path | str,
    *,
    include_fasta: bool = True,
    line_width: int = 80,
) -> Path:
    """Write one or more `SequenceRecord` instances to a GFF3 file."""
    dst = Path(path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(
        dumps_gff3(records, include_fasta=include_fasta, line_width=line_width),
        encoding="utf-8",
        newline="\n",
    )
    return dst
