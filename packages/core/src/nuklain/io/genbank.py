"""GenBank and shared INSDC flatfile sequence reader/writer for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import warnings
from collections.abc import Sequence
from io import StringIO
from pathlib import Path
from typing import Any, Literal

from Bio import BiopythonWarning, SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from nuklain.model import Feature, MoleculeType, SequenceRecord, Strand, Topology

_HISTORY_MARKER = "[NuklAIn History]"
_LABEL_QUALIFIER_KEYS = ("label", "gene", "product", "locus_tag", "standard_name", "note")
_COLOR_QUALIFIER_KEYS = ("ApEinfo_fwdcolor", "ApEinfo_revcolor", "color")


def _normalize_molecule(raw_mol: Any) -> MoleculeType:
    text = str(raw_mol or "DNA").strip().upper()
    if "PROTEIN" in text or text == "AA":
        return "PROTEIN"
    if "RNA" in text:
        return "RNA"
    return "DNA"


def _normalize_topology(raw_topo: Any, molecule: MoleculeType) -> Topology:
    if molecule == "PROTEIN":
        return "linear"
    if str(raw_topo or "").strip().lower() == "circular":
        return "circular"
    return "linear"


def _sanitize_insdc_id(raw_id: str | None, fallback: str = "sequence") -> str:
    clean = "_".join((raw_id or "").split())
    return clean or fallback


def _extract_feature_interval(
    location: FeatureLocation | CompoundLocation | SimpleLocation,
    seq_len: int,
    topology: Topology,
) -> tuple[int, int, Strand, list[tuple[int, int, Strand]] | None]:
    parts = list(getattr(location, "parts", [location]))
    raw_strand = parts[0].strand if parts else getattr(location, "strand", 1)
    strand: Strand = -1 if raw_strand == -1 else 1

    if len(parts) == 1:
        start = int(parts[0].start)
        end = int(parts[0].end)
        return start, end, strand, None

    if len(parts) == 2 and topology == "circular" and seq_len > 0:
        p0, p1 = parts[0], parts[1]
        s0, e0 = int(p0.start), int(p0.end)
        s1, e1 = int(p1.start), int(p1.end)
        st0: Strand = -1 if p0.strand == -1 else 1
        st1: Strand = -1 if p1.strand == -1 else 1
        if st0 == st1:
            if e0 == seq_len and s1 == 0:
                return s0, e1, st0, None
            if e1 == seq_len and s0 == 0:
                return s1, e0, st0, None

    part_tuples: list[tuple[int, int, Strand]] = [
        (int(p.start), int(p.end), -1 if p.strand == -1 else 1) for p in parts
    ]
    min_start = min(s for s, _, _ in part_tuples)
    max_end = max(e for _, e, _ in part_tuples)
    return min_start, max_end, strand, part_tuples


def _simplify_qualifiers(raw_quals: dict[str, list[Any]]) -> tuple[str, str | None, dict[str, Any]]:
    label = ""
    for key in _LABEL_QUALIFIER_KEYS:
        vals = raw_quals.get(key)
        if vals:
            label = str(vals[0]).strip()
            if label:
                break

    color: str | None = None
    for key in _COLOR_QUALIFIER_KEYS:
        vals = raw_quals.get(key)
        if vals:
            cand = str(vals[0]).strip()
            if cand:
                color = cand
                break

    clean: dict[str, Any] = {}
    for key, val in raw_quals.items():
        if isinstance(val, list):
            clean[key] = val[0] if len(val) == 1 else list(val)
        else:
            clean[key] = val
    return label, color, clean


def _split_notes_and_history(comment_raw: Any) -> str | None:
    if comment_raw is None:
        return None
    if isinstance(comment_raw, list):
        text = "\n".join(str(item) for item in comment_raw if item)
    else:
        text = str(comment_raw)
    if _HISTORY_MARKER in text:
        before, _ = text.split(_HISTORY_MARKER, 1)
        text = before
    stripped = text.strip()
    return stripped or None


def insdc_record_to_sequence_record(bio_rec: SeqRecord, *, index: int = 1) -> SequenceRecord:
    """Convert a Biopython INSDC `SeqRecord` (GenBank or EMBL) to `SequenceRecord`."""
    raw_id = str(bio_rec.id or "").strip()
    if not raw_id or raw_id == "." or raw_id.startswith("<unknown"):
        raw_name = str(bio_rec.name or "").strip()
        raw_id = raw_name if raw_name and not raw_name.startswith("<unknown") else f"seq_{index}"

    desc = str(bio_rec.description or "").strip()
    bio_name = str(bio_rec.name or "").strip()
    rec_name: str | None = None
    if bio_name and not bio_name.startswith("<unknown") and bio_name != raw_id:
        rec_name = bio_name
    elif desc and desc not in {".", "<unknown description>"}:
        rec_name = desc

    molecule = _normalize_molecule(bio_rec.annotations.get("molecule_type"))
    topology = _normalize_topology(bio_rec.annotations.get("topology"), molecule)

    try:
        seq_str = str(bio_rec.seq).upper()
    except Exception:
        seq_str = ""
    seq_len = len(seq_str)

    features: list[Feature] = []
    for idx, feat in enumerate(bio_rec.features, start=1):
        if feat.location is None:
            continue
        start, end, strand, multi_parts = _extract_feature_interval(feat.location, seq_len, topology)
        label, color, qualifiers = _simplify_qualifiers(dict(feat.qualifiers))
        if multi_parts is not None:
            qualifiers["_insdc_parts"] = [list(p) for p in multi_parts]
        features.append(
            Feature(
                id=f"f{idx}",
                start=start,
                end=end,
                strand=strand,
                type=str(feat.type or "misc_feature"),
                label=label,
                color=color,
                qualifiers=qualifiers,
            )
        )

    notes = _split_notes_and_history(bio_rec.annotations.get("comment"))
    return SequenceRecord.from_sequence(
        seq_str,
        id=raw_id,
        name=rec_name,
        molecule=molecule,
        topology=topology,
        features=features,
        notes=notes,
    )


def _feature_to_seq_feature(feat: Feature, seq_len: int, topology: Topology) -> SeqFeature:
    quals: dict[str, Any] = {}
    multi_parts = feat.qualifiers.get("_insdc_parts")
    for key, val in feat.qualifiers.items():
        if key == "_insdc_parts":
            continue
        if isinstance(val, list):
            quals[key] = [str(x) for x in val]
        else:
            quals[key] = [str(val)]

    if feat.label and "label" not in quals:
        quals["label"] = [feat.label]
    if feat.color:
        color_key = "ApEinfo_revcolor" if feat.strand == -1 else "ApEinfo_fwdcolor"
        quals.setdefault(color_key, [feat.color])

    location: FeatureLocation | CompoundLocation | SimpleLocation
    if isinstance(multi_parts, list) and len(multi_parts) >= 2:
        loc_parts = [
            SimpleLocation(int(p[0]), int(p[1]), strand=-1 if int(p[2]) == -1 else 1)  # type: ignore[no-untyped-call]
            for p in multi_parts
        ]
        location = CompoundLocation(loc_parts, operator="join")  # type: ignore[no-untyped-call]
    elif feat.start > feat.end and topology == "circular" and seq_len > 0:
        if feat.strand == -1:
            # Biopython expects [0..end, start..seq_len] for complement(join(start+1..L,1..end))
            loc_parts = [
                SimpleLocation(0, feat.end, strand=-1),  # type: ignore[no-untyped-call]
                SimpleLocation(feat.start, seq_len, strand=-1),  # type: ignore[no-untyped-call]
            ]
        else:
            loc_parts = [
                SimpleLocation(feat.start, seq_len, strand=1),  # type: ignore[no-untyped-call]
                SimpleLocation(0, feat.end, strand=1),  # type: ignore[no-untyped-call]
            ]
        location = CompoundLocation(loc_parts, operator="join")  # type: ignore[no-untyped-call]
    else:
        location = SimpleLocation(feat.start, feat.end, strand=feat.strand)  # type: ignore[no-untyped-call]

    return SeqFeature(location=location, type=feat.type or "misc_feature", qualifiers=quals)  # type: ignore[no-untyped-call]


def _format_history_comment(record: SequenceRecord) -> str | None:
    if not record.history and not record.ancestors:
        return None
    parts = [f"{_HISTORY_MARKER} head={record.head_op or 'none'} ops={len(record.history)}"]
    for node in record.history:
        parents = ",".join(node.parents) if node.parents else "root"
        parts.append(f"  {node.op}: tool={node.tool} actor={node.actor} parents=[{parents}]")
    return "\n".join(parts)


def sequence_record_to_insdc_record(
    record: SequenceRecord,
    *,
    include_history: bool = True,
) -> SeqRecord:
    """Convert a `SequenceRecord` into a Biopython `SeqRecord` suitable for GenBank/EMBL."""
    seq_str = record.sequence_str()
    seq_len = len(seq_str)
    locus_id = _sanitize_insdc_id(record.id)
    mol_type = "protein" if record.molecule == "PROTEIN" else record.molecule

    annotations: dict[str, Any] = {
        "molecule_type": mol_type,
        "topology": "linear" if record.molecule == "PROTEIN" else record.topology,
    }

    comment_blocks: list[str] = []
    if record.current.notes:
        comment_blocks.append(record.current.notes.strip())
    if include_history:
        hist_comment = _format_history_comment(record)
        if hist_comment:
            comment_blocks.append(hist_comment)
    if comment_blocks:
        annotations["comment"] = "\n".join(comment_blocks)

    bio_features = [
        _feature_to_seq_feature(feat, seq_len, record.topology) for feat in record.current.features
    ]

    description = record.name or ""
    return SeqRecord(
        Seq(seq_str),
        id=locus_id,
        name=locus_id,
        description=description,
        annotations=annotations,
        features=bio_features,
    )


def loads_insdc(text: str, fmt: Literal["genbank", "embl"]) -> list[SequenceRecord]:
    """Parse GenBank or EMBL flatfile text into `SequenceRecord` objects."""
    if not text.strip():
        raise ValueError(f"Empty {fmt.upper()} input.")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", BiopythonWarning)
        parsed = list(SeqIO.parse(StringIO(text), fmt))  # type: ignore[no-untyped-call]
    if not parsed:
        raise ValueError(f"No {fmt.upper()} records found in input.")
    return [insdc_record_to_sequence_record(rec, index=idx) for idx, rec in enumerate(parsed, 1)]


def dumps_insdc(
    records: SequenceRecord | Sequence[SequenceRecord],
    fmt: Literal["genbank", "embl"],
    *,
    include_history: bool = True,
) -> str:
    """Serialize one or more `SequenceRecord` instances to GenBank or EMBL text."""
    items = [records] if isinstance(records, SequenceRecord) else list(records)
    if not items:
        raise ValueError(f"Cannot serialize an empty sequence list to {fmt.upper()}.")
    bio_records = [
        sequence_record_to_insdc_record(rec, include_history=include_history) for rec in items
    ]
    buf = StringIO()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", BiopythonWarning)
        SeqIO.write(bio_records, buf, fmt)
    return buf.getvalue()


def loads_genbank(text: str) -> list[SequenceRecord]:
    """Parse GenBank flatfile text into `SequenceRecord` objects."""
    return loads_insdc(text, "genbank")


def dumps_genbank(
    records: SequenceRecord | Sequence[SequenceRecord],
    *,
    include_history: bool = True,
) -> str:
    """Serialize one or more `SequenceRecord` instances to GenBank text."""
    return dumps_insdc(records, "genbank", include_history=include_history)


def load_genbank(path: Path | str) -> list[SequenceRecord]:
    """Read a GenBank `.gb`/`.gbk` file into a list of `SequenceRecord` instances."""
    return loads_genbank(Path(path).read_text(encoding="utf-8"))


def save_genbank(
    records: SequenceRecord | Sequence[SequenceRecord],
    path: Path | str,
    *,
    include_history: bool = True,
) -> Path:
    """Write one or more `SequenceRecord` instances to a GenBank file."""
    dst = Path(path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(
        dumps_genbank(records, include_history=include_history),
        encoding="utf-8",
        newline="\n",
    )
    return dst
