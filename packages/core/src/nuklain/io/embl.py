"""EMBL flatfile sequence reader/writer for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

from nuklain.io.genbank import dumps_insdc, loads_insdc
from nuklain.model import SequenceRecord


def loads_embl(text: str) -> list[SequenceRecord]:
    """Parse EMBL flatfile text into `SequenceRecord` objects."""
    return loads_insdc(text, "embl")


def dumps_embl(
    records: SequenceRecord | Sequence[SequenceRecord],
    *,
    include_history: bool = True,
) -> str:
    """Serialize one or more `SequenceRecord` instances to EMBL text."""
    return dumps_insdc(records, "embl", include_history=include_history)


def load_embl(path: Path | str) -> list[SequenceRecord]:
    """Read an EMBL `.embl` file into a list of `SequenceRecord` instances."""
    return loads_embl(Path(path).read_text(encoding="utf-8"))


def save_embl(
    records: SequenceRecord | Sequence[SequenceRecord],
    path: Path | str,
    *,
    include_history: bool = True,
) -> Path:
    """Write one or more `SequenceRecord` instances to an EMBL file."""
    dst = Path(path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(
        dumps_embl(records, include_history=include_history),
        encoding="utf-8",
        newline="\n",
    )
    return dst
