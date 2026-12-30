"""Inline `.nkl` file-backed `HistoryStore` implementation for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path

from nuklain.io.nkl_json import load_nkl, save_nkl
from nuklain.model.sequence import SequenceRecord

__all__ = [
    "InlineHistoryStore",
    "RecordNotFoundError",
]


class RecordNotFoundError(KeyError):
    """Raised when a requested sequence record ID cannot be located in a `HistoryStore`."""


def _validate_record_id(record_id: str) -> str:
    if not record_id or record_id in {".", ".."} or "/" in record_id or "\\" in record_id:
        raise ValueError(f"Invalid record_id for store lookup: {record_id!r}.")
    return record_id


class InlineHistoryStore:
    """File-per-construct `.nkl` / `.nkl.gz` history store (full DAG stored inline)."""

    def __init__(self, base_dir: Path | str = Path(".nuklain") / "records") -> None:
        self.base_dir = Path(base_dir)

    def _record_path(self, record_id: str, *, gzip_ext: bool = False) -> Path:
        clean_id = _validate_record_id(record_id)
        ext = ".nkl.gz" if gzip_ext else ".nkl"
        return self.base_dir / f"{clean_id}{ext}"

    def save_record(self, record: SequenceRecord) -> None:
        """Persist `record` with its full inline history and ancestors as `<id>.nkl`."""
        target = self._record_path(record.id)
        save_nkl(record, target, include_history=True, embed_ancestors=True)

    def load_record(self, record_id: str, *, embed_history: bool = True) -> SequenceRecord:
        """Load a `SequenceRecord` by ID (or explicit `.nkl`/`.nkl.gz` file path)."""
        candidate = Path(record_id)
        if candidate.is_file():
            record = load_nkl(candidate)
        else:
            nkl_path = self._record_path(record_id, gzip_ext=False)
            gz_path = self._record_path(record_id, gzip_ext=True)
            if nkl_path.is_file():
                record = load_nkl(nkl_path)
            elif gz_path.is_file():
                record = load_nkl(gz_path)
            else:
                raise RecordNotFoundError(f"Sequence record not found: {record_id!r}")

        if not embed_history:
            return record.model_copy(update={"history": [], "ancestors": {}})
        return record

    def list_records(self) -> list[str]:
        """Return sorted record IDs currently stored in `base_dir`."""
        if not self.base_dir.is_dir():
            return []
        ids: set[str] = set()
        for entry in self.base_dir.iterdir():
            if not entry.is_file():
                continue
            if entry.name.endswith(".nkl.gz"):
                ids.add(entry.name[:-7])
            elif entry.suffix == ".nkl":
                ids.add(entry.stem)
        return sorted(ids)

    def delete_record(self, record_id: str) -> bool:
        """Delete stored `.nkl` / `.nkl.gz` files for `record_id`; return True if deleted."""
        removed = False
        for gzip_ext in (False, True):
            path = self._record_path(record_id, gzip_ext=gzip_ext)
            if path.is_file():
                path.unlink()
                removed = True
        return removed
