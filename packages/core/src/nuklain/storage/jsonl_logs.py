"""Rotating JSONL `LogStore` implementation and shared log stats helpers for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import math
from collections import defaultdict
from collections.abc import Iterable
from datetime import UTC, datetime, timedelta
from pathlib import Path
from typing import Any

from nuklain.config import canonical_json_dumps
from nuklain.storage.protocols import (
    DEFAULT_SENSITIVE_SUBSTRINGS,
    ExecutionLogRecord,
    RunStatus,
    redact_secrets,
)

__all__ = [
    "JsonlLogStore",
    "aggregate_tool_stats",
    "compute_percentile",
    "parse_utc_timestamp",
    "sanitize_log_record",
]


def sanitize_log_record(
    record: ExecutionLogRecord,
    redact_keys: tuple[str, ...] = DEFAULT_SENSITIVE_SUBSTRINGS,
) -> ExecutionLogRecord:
    """Return a copy of `record` with all sensitive keys recursively masked."""
    return record.model_copy(
        update={
            "input_summary": dict(redact_secrets(record.input_summary, redact_keys)),
            "effective_settings": dict(redact_secrets(record.effective_settings, redact_keys)),
            "output_summary": dict(redact_secrets(record.output_summary, redact_keys)),
            "replay_spec": dict(redact_secrets(record.replay_spec, redact_keys)),
        }
    )


def parse_utc_timestamp(ts: str) -> datetime:
    """Parse an ISO-8601 timestamp string into a timezone-aware UTC `datetime`."""
    dt = datetime.fromisoformat(ts)
    if dt.tzinfo is None:
        return dt.replace(tzinfo=UTC)
    return dt.astimezone(UTC)


def compute_percentile(sorted_values: list[float], q: float) -> float:
    """Compute linear-interpolated percentile (`0 <= q <= 1`) on a pre-sorted list."""
    if not sorted_values:
        return 0.0
    if len(sorted_values) == 1:
        return float(sorted_values[0])
    idx = q * (len(sorted_values) - 1)
    lo = math.floor(idx)
    hi = math.ceil(idx)
    if lo == hi:
        return float(sorted_values[lo])
    frac = idx - lo
    return float(sorted_values[lo] + frac * (sorted_values[hi] - sorted_values[lo]))


def aggregate_tool_stats(records: Iterable[ExecutionLogRecord]) -> dict[str, dict[str, Any]]:
    """Aggregate execution counts, error rates, and p50/p95 latencies per `tool_id`."""
    grouped: dict[str, list[ExecutionLogRecord]] = defaultdict(list)
    for rec in records:
        grouped[rec.tool_id].append(rec)

    stats: dict[str, dict[str, Any]] = {}
    for tool_id in sorted(grouped):
        recs = grouped[tool_id]
        count = len(recs)
        ok_count = sum(1 for r in recs if r.status == "ok")
        error_count = count - ok_count
        durations = sorted(float(r.duration_ms) for r in recs)
        stats[tool_id] = {
            "count": count,
            "ok_count": ok_count,
            "error_count": error_count,
            "error_rate": (error_count / count) if count else 0.0,
            "min_ms": durations[0],
            "max_ms": durations[-1],
            "mean_ms": sum(durations) / count,
            "p50_ms": compute_percentile(durations, 0.50),
            "p95_ms": compute_percentile(durations, 0.95),
        }
    return stats


class JsonlLogStore:
    """Size-rotating flat JSONL execution log backend implementing `LogStore`."""

    def __init__(
        self,
        path: Path | str = Path(".nuklain") / "execution.jsonl",
        *,
        max_bytes: int | None = None,
        max_mb: float = 10.0,
        backup_count: int = 5,
        redact_keys: tuple[str, ...] = DEFAULT_SENSITIVE_SUBSTRINGS,
    ) -> None:
        self.path = Path(path)
        self.max_bytes = max_bytes if max_bytes is not None else max(1, int(max_mb * 1024 * 1024))
        self.backup_count = max(0, backup_count)
        self.redact_keys = tuple(redact_keys)

    def _backup_path(self, index: int) -> Path:
        return Path(f"{self.path}.{index}")

    def _all_files_oldest_first(self) -> list[Path]:
        files: list[Path] = []
        for idx in range(self.backup_count, 0, -1):
            bp = self._backup_path(idx)
            if bp.is_file():
                files.append(bp)
        if self.path.is_file():
            files.append(self.path)
        return files

    def _rotate_if_needed(self, incoming_bytes: int) -> None:
        if not self.path.is_file():
            return
        current_size = self.path.stat().st_size
        if current_size == 0 or current_size + incoming_bytes <= self.max_bytes:
            return

        if self.backup_count <= 0:
            self.path.unlink()
            return

        oldest = self._backup_path(self.backup_count)
        if oldest.is_file():
            oldest.unlink()

        for idx in range(self.backup_count - 1, 0, -1):
            src = self._backup_path(idx)
            if src.is_file():
                src.replace(self._backup_path(idx + 1))

        self.path.replace(self._backup_path(1))

    def _iter_all_records(self) -> list[ExecutionLogRecord]:
        records: list[ExecutionLogRecord] = []
        for file_path in self._all_files_oldest_first():
            text = file_path.read_text(encoding="utf-8")
            for raw_line in text.splitlines():
                line = raw_line.strip()
                if line:
                    records.append(ExecutionLogRecord.model_validate_json(line))
        return records

    def append(self, record: ExecutionLogRecord) -> None:
        """Redact sensitive keys and append `record` as a single canonical JSONL line."""
        self.path.parent.mkdir(parents=True, exist_ok=True)
        clean = sanitize_log_record(record, self.redact_keys)
        line = canonical_json_dumps(clean.model_dump(mode="json")) + "\n"
        encoded = line.encode("utf-8")
        self._rotate_if_needed(len(encoded))
        with self.path.open("a", encoding="utf-8", newline="\n") as fh:
            fh.write(line)

    def query(
        self,
        *,
        tool_id: str | None = None,
        status: RunStatus | None = None,
        limit: int = 50,
    ) -> list[ExecutionLogRecord]:
        """Return matching execution log records, newest first, up to `limit`."""
        if limit <= 0:
            return []
        all_recs = self._iter_all_records()
        matched: list[ExecutionLogRecord] = []
        for rec in reversed(all_recs):
            if tool_id is not None and rec.tool_id != tool_id:
                continue
            if status is not None and rec.status != status:
                continue
            matched.append(rec)
            if len(matched) >= limit:
                break
        return matched

    def get_run(self, run_id: str) -> ExecutionLogRecord | None:
        """Fetch one execution record by exact `run_id`, searching newest files first."""
        for file_path in reversed(self._all_files_oldest_first()):
            lines = file_path.read_text(encoding="utf-8").splitlines()
            for raw_line in reversed(lines):
                line = raw_line.strip()
                if not line:
                    continue
                rec = ExecutionLogRecord.model_validate_json(line)
                if rec.run_id == run_id:
                    return rec
        return None

    def stats_by_tool(self) -> dict[str, dict[str, Any]]:
        """Aggregate counts, error rates, and p50/p95 latencies per `tool_id`."""
        return aggregate_tool_stats(self._iter_all_records())

    def prune(self, *, max_rows: int | None = None, max_age_days: int | None = None) -> int:
        """Enforce row-count and age retention bounds across active and rotated logs."""
        all_recs = self._iter_all_records()
        total_before = len(all_recs)
        if total_before == 0:
            return 0

        kept = all_recs
        if max_age_days is not None:
            cutoff = datetime.now(UTC) - timedelta(days=max_age_days)
            kept = [r for r in kept if parse_utc_timestamp(r.timestamp_utc) >= cutoff]

        if max_rows is not None:
            kept = [] if max_rows <= 0 else kept[-max_rows:]

        removed = total_before - len(kept)
        if removed == 0:
            return 0

        for idx in range(1, self.backup_count + 1):
            bp = self._backup_path(idx)
            if bp.is_file():
                bp.unlink()

        self.path.parent.mkdir(parents=True, exist_ok=True)
        lines = [canonical_json_dumps(rec.model_dump(mode="json")) + "\n" for rec in kept]
        self.path.write_text("".join(lines), encoding="utf-8", newline="\n")
        return removed
