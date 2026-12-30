"""FASTA and multi-FASTA sequence reader/writer for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

from nuklain.model import MoleculeType, SequenceRecord, Topology

_NUCLEIC_IUPAC_CHARS = frozenset("ACGTUNRYWSKMBDHV")


def infer_molecule_type(seq: str, *, ext_hint: str | None = None) -> MoleculeType:
    """Infer DNA, RNA, or PROTEIN molecule type from sequence alphabet and extension."""
    if ext_hint and ext_hint.lower() == ".faa":
        return "PROTEIN"
    upper = seq.upper()
    if any(ch not in _NUCLEIC_IUPAC_CHARS for ch in upper):
        return "PROTEIN"
    if "U" in upper and "T" not in upper:
        return "RNA"
    return "DNA"


def _wrap_sequence(seq: str, line_width: int) -> list[str]:
    if not seq:
        return []
    if line_width <= 0:
        return [seq]
    return [seq[i : i + line_width] for i in range(0, len(seq), line_width)]


def loads_fasta(
    text: str,
    *,
    default_molecule: MoleculeType | None = None,
    default_topology: Topology = "linear",
    ext_hint: str | None = None,
) -> list[SequenceRecord]:
    """Parse single- or multi-FASTA text into `SequenceRecord` objects."""
    records: list[SequenceRecord] = []
    current_header: str | None = None
    chunks: list[str] = []

    def _flush() -> None:
        if current_header is None:
            return
        header = current_header.strip()
        parts = header.split(None, 1)
        seq_id = parts[0] if parts else f"seq_{len(records) + 1}"
        seq_name = parts[1].strip() if len(parts) > 1 and parts[1].strip() else None
        raw_seq = "".join(chunks).upper()
        molecule = default_molecule or infer_molecule_type(raw_seq, ext_hint=ext_hint)
        topo: Topology = "linear" if molecule == "PROTEIN" else default_topology
        records.append(
            SequenceRecord.from_sequence(
                raw_seq,
                id=seq_id,
                name=seq_name,
                molecule=molecule,
                topology=topo,
            )
        )

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            _flush()
            current_header = line[1:]
            chunks = []
        elif line.startswith(";") and current_header is None:
            continue
        else:
            if current_header is None:
                raise ValueError("Invalid FASTA input: sequence data appears before '>' header.")
            chunks.append("".join(line.split()))

    _flush()
    if not records:
        raise ValueError("No FASTA records found in input.")
    return records


def dumps_fasta(
    records: SequenceRecord | Sequence[SequenceRecord],
    *,
    line_width: int = 80,
) -> str:
    """Serialize one or more `SequenceRecord` instances to FASTA text."""
    items = [records] if isinstance(records, SequenceRecord) else list(records)
    if not items:
        raise ValueError("Cannot serialize an empty sequence list to FASTA.")
    lines: list[str] = []
    for rec in items:
        header = f">{rec.id} {rec.name}" if rec.name and rec.name != rec.id else f">{rec.id}"
        lines.append(header)
        lines.extend(_wrap_sequence(rec.sequence_str(), line_width))
    return "\n".join(lines) + "\n"


def load_fasta(
    path: Path | str,
    *,
    default_molecule: MoleculeType | None = None,
    default_topology: Topology = "linear",
) -> list[SequenceRecord]:
    """Read FASTA / multi-FASTA file into a list of `SequenceRecord` instances."""
    src = Path(path)
    return loads_fasta(
        src.read_text(encoding="utf-8"),
        default_molecule=default_molecule,
        default_topology=default_topology,
        ext_hint=src.suffix,
    )


def save_fasta(
    records: SequenceRecord | Sequence[SequenceRecord],
    path: Path | str,
    *,
    line_width: int = 80,
) -> Path:
    """Write one or more `SequenceRecord` instances to a FASTA file."""
    dst = Path(path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(dumps_fasta(records, line_width=line_width), encoding="utf-8", newline="\n")
    return dst
