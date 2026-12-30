"""Unified sequence format detection, dispatch, and TSV/CSV table I/O for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import csv
import gzip
import json
from collections.abc import Sequence
from io import StringIO
from pathlib import Path

from nuklain.io.abif import (
    dumps_fastq,
    load_abif,
    load_fastq,
    load_scf,
    loads_abif,
    loads_fastq,
    loads_scf,
)
from nuklain.io.embl import dumps_embl, loads_embl
from nuklain.io.fasta import dumps_fasta, loads_fasta
from nuklain.io.genbank import dumps_genbank, loads_genbank
from nuklain.io.gff3 import dumps_gff3, loads_gff3
from nuklain.io.nkl_json import dumps_nkl, load_nkl, loads_nkl, save_nkl
from nuklain.io.opencloning import dumps_opencloning, loads_opencloning
from nuklain.io.snapgene_io import dumps_snapgene, load_snapgene, loads_snapgene, save_snapgene
from nuklain.model import MoleculeType, SequenceRecord, Topology

SUPPORTED_FORMATS: tuple[str, ...] = (
    "nkl",
    "nkl.gz",
    "snapgene",
    "genbank",
    "embl",
    "fasta",
    "fastq",
    "ab1",
    "abi",
    "scf",
    "gff3",
    "opencloning",
    "tsv",
    "csv",
)

_FORMAT_ALIASES: dict[str, str] = {
    "nkl": "nkl",
    ".nkl": "nkl",
    "nkl.gz": "nkl.gz",
    ".nkl.gz": "nkl.gz",
    "nkl_gz": "nkl.gz",
    "snapgene": "snapgene",
    "sgff": "snapgene",
    "dna": "snapgene",
    ".dna": "snapgene",
    "rna": "snapgene",
    ".rna": "snapgene",
    "prot": "snapgene",
    ".prot": "snapgene",
    "genbank": "genbank",
    "gb": "genbank",
    "gbk": "genbank",
    ".gb": "genbank",
    ".gbk": "genbank",
    ".genbank": "genbank",
    "embl": "embl",
    "emb": "embl",
    ".embl": "embl",
    ".emb": "embl",
    "fasta": "fasta",
    "fa": "fasta",
    "fna": "fasta",
    "faa": "fasta",
    ".fa": "fasta",
    ".fasta": "fasta",
    ".fna": "fasta",
    ".faa": "fasta",
    ".ffn": "fasta",
    ".frn": "fasta",
    "fastq": "fastq",
    "fq": "fastq",
    "fastq-sanger": "fastq",
    ".fastq": "fastq",
    ".fq": "fastq",
    "ab1": "ab1",
    ".ab1": "ab1",
    "abi": "abi",
    ".abi": "abi",
    "abif": "ab1",
    "scf": "scf",
    ".scf": "scf",
    "gff3": "gff3",
    "gff": "gff3",
    ".gff3": "gff3",
    ".gff": "gff3",
    "opencloning": "opencloning",
    "oc": "opencloning",
    "oc.json": "opencloning",
    ".oc.json": "opencloning",
    "tsv": "tsv",
    ".tsv": "tsv",
    "csv": "csv",
    ".csv": "csv",
}

_DELIMITED_FIELDS: tuple[str, ...] = (
    "id",
    "name",
    "molecule",
    "topology",
    "length",
    "sha256",
    "feature_count",
    "primer_count",
    "history_ops",
    "notes",
    "sequence",
)


def normalize_format(fmt: str) -> str:
    """Resolve format aliases and extensions into a canonical NuklAIn format name."""
    key = fmt.strip().lower()
    if key in _FORMAT_ALIASES:
        return _FORMAT_ALIASES[key]
    raise ValueError(
        f"Unsupported sequence format: {fmt!r}. Expected one of {SUPPORTED_FORMATS}."
    )


def detect_format(path: Path | str) -> str:
    """Detect canonical sequence format from a file path (and JSON probe if `.json`)."""
    src = Path(path)
    name_low = src.name.lower()
    if name_low.endswith(".nkl.gz"):
        return "nkl.gz"
    if name_low.endswith(".oc.json"):
        return "opencloning"
    suffix = src.suffix.lower()
    if suffix in _FORMAT_ALIASES:
        return _FORMAT_ALIASES[suffix]
    if suffix == ".json":
        if src.is_file():
            try:
                parsed = json.loads(src.read_text(encoding="utf-8"))
                if isinstance(parsed, dict):
                    if parsed.get("schema") == "nkl/1.0":
                        return "nkl"
                    if "sequences" in parsed:
                        return "opencloning"
            except Exception:
                pass
        return "nkl"
    raise ValueError(f"Cannot infer sequence format from path extension: {src.name!r}")


def default_extension(
    fmt: str,
    *,
    molecule: MoleculeType = "DNA",
    gzip: bool = False,
) -> str:
    """Return canonical file extension for a target format and molecule type."""
    canon = normalize_format(fmt)
    if canon == "nkl":
        return ".nkl.gz" if gzip else ".nkl"
    if canon == "nkl.gz":
        return ".nkl.gz"
    if canon == "snapgene":
        return {"DNA": ".dna", "RNA": ".rna", "PROTEIN": ".prot"}[molecule]
    if canon == "genbank":
        return ".gb"
    if canon == "embl":
        return ".embl"
    if canon == "fasta":
        return ".faa" if molecule == "PROTEIN" else ".fa"
    if canon == "fastq":
        return ".fastq"
    if canon == "ab1":
        return ".ab1"
    if canon == "abi":
        return ".abi"
    if canon == "scf":
        return ".scf"
    if canon == "gff3":
        return ".gff3"
    if canon == "opencloning":
        return ".oc.json"
    if canon == "tsv":
        return ".tsv"
    if canon == "csv":
        return ".csv"
    raise ValueError(f"Unsupported format: {fmt!r}")


def dumps_delimited(
    records: SequenceRecord | Sequence[SequenceRecord],
    *,
    delimiter: str = "\t",
) -> str:
    """Serialize one or more `SequenceRecord` instances into a summary TSV/CSV table."""
    items = [records] if isinstance(records, SequenceRecord) else list(records)
    if not items:
        raise ValueError("Cannot serialize an empty sequence list to delimited table.")
    buf = StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(_DELIMITED_FIELDS), delimiter=delimiter, lineterminator="\n")
    writer.writeheader()
    for rec in items:
        writer.writerow(
            {
                "id": rec.id,
                "name": rec.name or "",
                "molecule": rec.molecule,
                "topology": rec.topology,
                "length": str(rec.current.length),
                "sha256": rec.current.sha256,
                "feature_count": str(len(rec.current.features)),
                "primer_count": str(len(rec.current.primers)),
                "history_ops": str(len(rec.history)),
                "notes": rec.current.notes or "",
                "sequence": rec.sequence_str(),
            }
        )
    return buf.getvalue()


def loads_delimited(text: str, *, delimiter: str = "\t") -> list[SequenceRecord]:
    """Parse a construct or oligo summary TSV/CSV table into `SequenceRecord` objects."""
    if not text.strip():
        raise ValueError("Empty delimited sequence table.")
    reader = csv.DictReader(StringIO(text), delimiter=delimiter)
    if not reader.fieldnames:
        raise ValueError("Delimited sequence table is missing header row.")

    records: list[SequenceRecord] = []
    for idx, row in enumerate(reader, 1):
        norm_row = {str(k).strip().lower(): (v or "").strip() for k, v in row.items() if k is not None}
        seq = norm_row.get("sequence") or norm_row.get("seq") or ""
        rec_id = (
            norm_row.get("id")
            or norm_row.get("name")
            or norm_row.get("oligo_name")
            or f"row_{idx}"
        )
        raw_name = norm_row.get("name") or ""
        rec_name = raw_name if raw_name and raw_name != rec_id else None
        raw_mol = (norm_row.get("molecule") or "DNA").upper()
        molecule: MoleculeType = (
            "PROTEIN" if "PROTEIN" in raw_mol else ("RNA" if "RNA" in raw_mol else "DNA")
        )
        raw_topo = (norm_row.get("topology") or "linear").lower()
        topology: Topology = (
            "linear"
            if molecule == "PROTEIN"
            else ("circular" if raw_topo == "circular" else "linear")
        )
        notes = norm_row.get("notes") or None
        records.append(
            SequenceRecord.from_sequence(
                seq,
                id=rec_id,
                name=rec_name,
                molecule=molecule,
                topology=topology,
                notes=notes,
            )
        )
    if not records:
        raise ValueError("Delimited sequence table contains no sequence rows.")
    return records


def loads_sequences(
    data: str | bytes,
    fmt: str,
    *,
    record_id: str | None = None,
    ext_hint: str | None = None,
) -> list[SequenceRecord]:
    """Deserialize raw text or bytes in any supported format into `SequenceRecord` objects."""
    canon = normalize_format(fmt)
    if canon == "snapgene":
        raw_bytes = data.encode("latin-1") if isinstance(data, str) else data
        return [loads_snapgene(raw_bytes, record_id=record_id, ext_hint=ext_hint)]
    if canon in {"ab1", "abi"}:
        raw_bytes = data.encode("latin-1") if isinstance(data, str) else data
        fmt_lit: str = "abi" if canon == "abi" else "ab1"
        return [loads_abif(raw_bytes, record_id=record_id, fmt="abi" if fmt_lit == "abi" else "ab1")]
    if canon == "scf":
        raw_bytes = data.encode("latin-1") if isinstance(data, str) else data
        return [loads_scf(raw_bytes, record_id=record_id)]
    if canon in {"nkl", "nkl.gz"}:
        return [loads_nkl(data)]

    text = data.decode("utf-8") if isinstance(data, bytes) else data
    if canon == "fasta":
        return loads_fasta(text, ext_hint=ext_hint)
    if canon == "fastq":
        return loads_fastq(text, record_id=record_id)
    if canon == "genbank":
        return loads_genbank(text)
    if canon == "embl":
        return loads_embl(text)
    if canon == "gff3":
        return loads_gff3(text)
    if canon == "opencloning":
        return [loads_opencloning(text)]
    if canon == "tsv":
        return loads_delimited(text, delimiter="\t")
    if canon == "csv":
        return loads_delimited(text, delimiter=",")
    raise ValueError(f"Unsupported format: {fmt!r}")


def loads_sequence(
    data: str | bytes,
    fmt: str,
    *,
    record_id: str | None = None,
    ext_hint: str | None = None,
) -> SequenceRecord:
    """Deserialize raw text or bytes and return the primary `SequenceRecord`."""
    recs = loads_sequences(data, fmt, record_id=record_id, ext_hint=ext_hint)
    if not recs:
        raise ValueError(f"No sequence records found in {fmt!r} payload.")
    return recs[0]


def _sniff_file_format(src: Path) -> str:
    """Detect sequence format from file header bytes before falling back to extension."""
    try:
        with src.open("rb") as fh:
            head = fh.read(512)
    except OSError:
        return detect_format(src)
    if head.startswith(b"\x09") and b"SnapGene" in head[:32]:
        return "snapgene"
    if (
        head.lstrip().startswith(b"{")
        and (b'"schema"' in head or b'"schema_version"' in head)
        and b'"nkl/' in head
    ):
        return "nkl"
    if head.startswith(b"ABIF"):
        return "ab1"
    if head.startswith(b".scf"):
        return "scf"
    return detect_format(src)


def load_sequences(
    path: Path | str,
    *,
    format: str | None = None,
) -> list[SequenceRecord]:
    """Load one or more `SequenceRecord` objects from a sequence file."""
    src = Path(path)
    canon = normalize_format(format) if format else (_sniff_file_format(src) if src.is_file() else detect_format(src))
    if canon in {"nkl", "nkl.gz"}:
        return [load_nkl(src)]
    if canon == "snapgene":
        return [load_snapgene(src)]
    if canon in {"ab1", "abi"}:
        return [load_abif(src)]
    if canon == "scf":
        return [load_scf(src)]
    if canon == "fasta":
        return loads_fasta(src.read_text(encoding="utf-8"), ext_hint=src.suffix)
    if canon == "fastq":
        return load_fastq(src)
    if canon == "genbank":
        return loads_genbank(src.read_text(encoding="utf-8"))
    if canon == "embl":
        return loads_embl(src.read_text(encoding="utf-8"))
    if canon == "gff3":
        return loads_gff3(src.read_text(encoding="utf-8"))
    if canon == "opencloning":
        return [loads_opencloning(src.read_text(encoding="utf-8"))]
    if canon == "tsv":
        return loads_delimited(src.read_text(encoding="utf-8"), delimiter="\t")
    if canon == "csv":
        return loads_delimited(src.read_text(encoding="utf-8"), delimiter=",")
    raise ValueError(f"Unsupported format: {canon!r}")


def load_sequence(
    path: Path | str,
    *,
    format: str | None = None,
) -> SequenceRecord:
    """Load the primary `SequenceRecord` from a sequence file."""
    recs = load_sequences(path, format=format)
    if not recs:
        raise ValueError(f"No sequence records found in {path}.")
    return recs[0]


def dumps_sequences(
    records: SequenceRecord | Sequence[SequenceRecord],
    fmt: str,
    *,
    embed_ancestors: bool = True,
    include_history: bool = True,
    line_width: int = 80,
) -> str | bytes:
    """Serialize one or more `SequenceRecord` objects to text or binary bytes."""
    items = [records] if isinstance(records, SequenceRecord) else list(records)
    if not items:
        raise ValueError("Cannot serialize an empty sequence list.")
    canon = normalize_format(fmt)

    if canon in {"nkl", "nkl.gz", "snapgene", "opencloning"} and len(items) != 1:
        raise ValueError(
            f"Format '{canon}' supports exactly 1 record per output; got {len(items)}."
        )

    if canon == "nkl":
        return dumps_nkl(
            items[0],
            include_history=include_history,
            embed_ancestors=embed_ancestors,
        )
    if canon == "nkl.gz":
        nkl_text = dumps_nkl(
            items[0],
            include_history=include_history,
            embed_ancestors=embed_ancestors,
        )
        return gzip.compress(nkl_text.encode("utf-8"), mtime=0)
    if canon == "snapgene":
        return dumps_snapgene(items[0], include_history=include_history)
    if canon == "opencloning":
        return dumps_opencloning(
            items[0],
            include_history=include_history,
            embed_ancestors=embed_ancestors,
        )
    if canon == "fasta":
        return dumps_fasta(items, line_width=line_width)
    if canon == "fastq":
        return dumps_fastq(items)
    if canon in {"ab1", "abi", "scf"}:
        raise ValueError(
            f"Format '{canon}' is read-only chromatogram input; export as '.nkl', '.gb', '.fasta', or '.fastq'."
        )
    if canon == "genbank":
        return dumps_genbank(items, include_history=include_history)
    if canon == "embl":
        return dumps_embl(items, include_history=include_history)
    if canon == "gff3":
        return dumps_gff3(items, include_fasta=True, line_width=line_width)
    if canon == "tsv":
        return dumps_delimited(items, delimiter="\t")
    if canon == "csv":
        return dumps_delimited(items, delimiter=",")
    raise ValueError(f"Unsupported format: {fmt!r}")


def dumps_sequence(
    record: SequenceRecord,
    fmt: str,
    *,
    embed_ancestors: bool = True,
    include_history: bool = True,
    line_width: int = 80,
) -> str | bytes:
    """Serialize a single `SequenceRecord` into the target format."""
    return dumps_sequences(
        [record],
        fmt,
        embed_ancestors=embed_ancestors,
        include_history=include_history,
        line_width=line_width,
    )


def save_sequences(
    records: SequenceRecord | Sequence[SequenceRecord],
    path: Path | str,
    *,
    format: str | None = None,
    embed_ancestors: bool = True,
    include_history: bool = True,
    line_width: int = 80,
    gzip: bool | None = None,
) -> Path:
    """Write one or more `SequenceRecord` objects to disk in the target format."""
    dst = Path(path)
    items = [records] if isinstance(records, SequenceRecord) else list(records)
    if not items:
        raise ValueError("Cannot save an empty sequence list.")
    canon = normalize_format(format) if format else detect_format(dst)

    if canon in {"nkl", "nkl.gz", "snapgene", "opencloning"} and len(items) != 1:
        raise ValueError(
            f"Format '{canon}' supports exactly 1 record per file; got {len(items)}."
        )

    if canon in {"nkl", "nkl.gz"}:
        use_gzip = True if canon == "nkl.gz" else gzip
        return save_nkl(
            items[0],
            dst,
            gzip_compress=use_gzip,
            include_history=include_history,
            embed_ancestors=embed_ancestors,
        )
    if canon == "snapgene":
        return save_snapgene(items[0], dst, include_history=include_history)

    payload = dumps_sequences(
        items,
        canon,
        embed_ancestors=embed_ancestors,
        include_history=include_history,
        line_width=line_width,
    )
    dst.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(payload, bytes):
        dst.write_bytes(payload)
    else:
        dst.write_text(payload, encoding="utf-8", newline="\n")
    return dst


def save_sequence(
    record: SequenceRecord,
    path: Path | str,
    *,
    format: str | None = None,
    embed_ancestors: bool = True,
    include_history: bool = True,
    line_width: int = 80,
    gzip: bool | None = None,
) -> Path:
    """Write a single `SequenceRecord` to disk in the target format."""
    return save_sequences(
        [record],
        path,
        format=format,
        embed_ancestors=embed_ancestors,
        include_history=include_history,
        line_width=line_width,
        gzip=gzip,
    )
