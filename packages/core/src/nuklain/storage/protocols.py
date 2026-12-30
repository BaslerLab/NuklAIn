"""Storage protocol interfaces and secret redaction helpers for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any, Literal, Protocol, runtime_checkable

from pydantic import BaseModel, Field

from nuklain.model.sequence import SequenceRecord

SurfaceType = Literal["cli", "mcp", "gui", "fred", "campaign", "python"]
RunStatus = Literal["ok", "validation_error", "biological_failure", "runtime_exception"]

DEFAULT_SENSITIVE_SUBSTRINGS: tuple[str, ...] = (
    "api_key",
    "apikey",
    "authorization",
    "token",
    "secret",
    "password",
)


def redact_secrets(
    value: Any,
    sensitive_substrings: tuple[str, ...] = DEFAULT_SENSITIVE_SUBSTRINGS,
) -> Any:
    """Recursively mask values whose mapping keys match sensitive substrings."""
    if isinstance(value, Mapping):
        sanitized: dict[str, Any] = {}
        for raw_key, raw_val in value.items():
            key_str = str(raw_key)
            key_low = key_str.lower()
            if any(sub in key_low for sub in sensitive_substrings):
                sanitized[key_str] = "***REDACTED***"
            else:
                sanitized[key_str] = redact_secrets(raw_val, sensitive_substrings)
        return sanitized
    if isinstance(value, list):
        return [redact_secrets(item, sensitive_substrings) for item in value]
    if isinstance(value, tuple):
        return [redact_secrets(item, sensitive_substrings) for item in value]
    return value


class ExecutionLogRecord(BaseModel):
    """Structured telemetry & replay record captured by `ExecutionRecorder`."""

    run_id: str
    parent_run_id: str | None = None
    timestamp_utc: str
    surface: SurfaceType
    tool_id: str
    tool_version: str
    status: RunStatus
    duration_ms: float
    peak_rss_mb: float | None = None
    input_summary: dict[str, Any] = Field(default_factory=dict)
    effective_settings: dict[str, Any] = Field(default_factory=dict)
    settings_sha256: str = ""
    output_summary: dict[str, Any] = Field(default_factory=dict)
    error_code: str | None = None
    traceback_frames: list[str] = Field(default_factory=list)
    replay_spec: dict[str, Any] = Field(default_factory=dict)


@runtime_checkable
class HistoryStore(Protocol):
    """Pluggable backend for storing construct state, lineage DAG, and ancestors."""

    def save_record(self, record: SequenceRecord) -> None:
        """Persist a sequence record and its history/ancestors."""

    def load_record(self, record_id: str, *, embed_history: bool = True) -> SequenceRecord:
        """Retrieve a sequence record by ID, optionally hydrating full lineage."""


@runtime_checkable
class LogStore(Protocol):
    """Pluggable backend for structured tool execution and diagnostic logs."""

    def append(self, record: ExecutionLogRecord) -> None:
        """Write a single redacted log record."""

    def query(
        self,
        *,
        tool_id: str | None = None,
        status: RunStatus | None = None,
        limit: int = 50,
    ) -> Sequence[ExecutionLogRecord]:
        """Return recent log records matching optional filters."""

    def get_run(self, run_id: str) -> ExecutionLogRecord | None:
        """Fetch one execution record by exact `run_id`."""

    def stats_by_tool(self) -> dict[str, dict[str, Any]]:
        """Aggregate counts, error counts, and latency percentiles per tool."""

    def prune(self, *, max_rows: int | None = None, max_age_days: int | None = None) -> int:
        """Enforce log retention bounds and return count of removed rows."""
