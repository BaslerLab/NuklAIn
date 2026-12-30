"""SQLite WAL `LogStore` backend with indexing, p50/p95 stats, and auto-vacuum pruning.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import sqlite3
from datetime import UTC, datetime, timedelta
from pathlib import Path
from typing import Any

from nuklain.config import canonical_json_dumps
from nuklain.storage.jsonl_logs import (
    aggregate_tool_stats,
    parse_utc_timestamp,
    sanitize_log_record,
)
from nuklain.storage.protocols import (
    DEFAULT_SENSITIVE_SUBSTRINGS,
    ExecutionLogRecord,
    RunStatus,
)

__all__ = [
    "SQLiteLogStore",
]

_LOG_SCHEMA_SQL = """
CREATE TABLE IF NOT EXISTS execution_logs (
    seq_id INTEGER PRIMARY KEY AUTOINCREMENT,
    run_id TEXT UNIQUE NOT NULL,
    parent_run_id TEXT,
    timestamp_utc TEXT NOT NULL,
    surface TEXT NOT NULL,
    tool_id TEXT NOT NULL,
    tool_version TEXT NOT NULL,
    status TEXT NOT NULL,
    duration_ms REAL NOT NULL,
    peak_rss_mb REAL,
    error_code TEXT,
    record_json TEXT NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_logs_ts ON execution_logs(timestamp_utc);
CREATE INDEX IF NOT EXISTS idx_logs_tool ON execution_logs(tool_id);
CREATE INDEX IF NOT EXISTS idx_logs_status ON execution_logs(status);
CREATE INDEX IF NOT EXISTS idx_logs_error_code ON execution_logs(error_code);
"""


class SQLiteLogStore:
    """SQLite WAL execution log store implementing `LogStore`."""

    def __init__(
        self,
        db_path: Path | str = Path(".nuklain") / "logs.sqlite",
        *,
        vacuum_on_prune: bool = True,
        redact_keys: tuple[str, ...] = DEFAULT_SENSITIVE_SUBSTRINGS,
    ) -> None:
        self.db_path = Path(db_path)
        self.vacuum_on_prune = vacuum_on_prune
        self.redact_keys = tuple(redact_keys)
        self._init_schema()

    def _connect(self) -> sqlite3.Connection:
        conn = sqlite3.connect(self.db_path, timeout=30.0)
        conn.execute("PRAGMA busy_timeout=30000;")
        return conn

    def _init_schema(self) -> None:
        self.db_path.parent.mkdir(parents=True, exist_ok=True)
        conn = sqlite3.connect(self.db_path, timeout=30.0)
        try:
            conn.execute("PRAGMA journal_mode=WAL;")
            conn.execute("PRAGMA synchronous=NORMAL;")
            conn.execute("PRAGMA busy_timeout=30000;")
            conn.executescript(_LOG_SCHEMA_SQL)
            conn.commit()
        finally:
            conn.close()

    def journal_mode(self) -> str:
        """Return active SQLite journal mode (expected `'wal'`)."""
        conn = self._connect()
        try:
            row = conn.execute("PRAGMA journal_mode;").fetchone()
            return str(row[0]).lower() if row else ""
        finally:
            conn.close()

    def count_rows(self) -> int:
        """Return total stored log rows."""
        conn = self._connect()
        try:
            row = conn.execute("SELECT COUNT(*) FROM execution_logs").fetchone()
            return int(row[0]) if row else 0
        finally:
            conn.close()

    def append(self, record: ExecutionLogRecord) -> None:
        """Redact sensitive keys and persist an `ExecutionLogRecord` to SQLite WAL."""
        clean = sanitize_log_record(record, self.redact_keys)
        payload = canonical_json_dumps(clean.model_dump(mode="json"))

        conn = self._connect()
        try:
            with conn:
                conn.execute(
                    """
                    INSERT OR REPLACE INTO execution_logs (
                        run_id, parent_run_id, timestamp_utc, surface, tool_id,
                        tool_version, status, duration_ms, peak_rss_mb, error_code, record_json
                    )
                    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                    """,
                    (
                        clean.run_id,
                        clean.parent_run_id,
                        clean.timestamp_utc,
                        clean.surface,
                        clean.tool_id,
                        clean.tool_version,
                        clean.status,
                        float(clean.duration_ms),
                        clean.peak_rss_mb,
                        clean.error_code,
                        payload,
                    ),
                )
        finally:
            conn.close()

    def query(
        self,
        *,
        tool_id: str | None = None,
        status: RunStatus | None = None,
        limit: int = 50,
    ) -> list[ExecutionLogRecord]:
        """Return recent log records matching optional filters, newest first."""
        if limit <= 0:
            return []

        clauses: list[str] = []
        params: list[Any] = []
        if tool_id is not None:
            clauses.append("tool_id = ?")
            params.append(tool_id)
        if status is not None:
            clauses.append("status = ?")
            params.append(status)

        where_sql = f"WHERE {' AND '.join(clauses)}" if clauses else ""
        params.append(limit)

        conn = self._connect()
        try:
            rows = conn.execute(
                f"""
                SELECT record_json
                FROM execution_logs
                {where_sql}
                ORDER BY seq_id DESC
                LIMIT ?
                """,
                params,
            ).fetchall()
            return [ExecutionLogRecord.model_validate_json(r[0]) for r in rows]
        finally:
            conn.close()

    def get_run(self, run_id: str) -> ExecutionLogRecord | None:
        """Fetch one execution record by exact `run_id`."""
        conn = self._connect()
        try:
            row = conn.execute(
                "SELECT record_json FROM execution_logs WHERE run_id = ?",
                (run_id,),
            ).fetchone()
            if row is None:
                return None
            return ExecutionLogRecord.model_validate_json(row[0])
        finally:
            conn.close()

    def stats_by_tool(self) -> dict[str, dict[str, Any]]:
        """Aggregate counts, error rates, and p50/p95 latencies per `tool_id`."""
        conn = self._connect()
        try:
            rows = conn.execute(
                "SELECT record_json FROM execution_logs ORDER BY seq_id ASC"
            ).fetchall()
            records = [ExecutionLogRecord.model_validate_json(r[0]) for r in rows]
            return aggregate_tool_stats(records)
        finally:
            conn.close()

    def prune(self, *, max_rows: int | None = None, max_age_days: int | None = None) -> int:
        """Enforce row-count and age retention bounds, optionally running `VACUUM`."""
        conn = self._connect()
        removed = 0
        try:
            with conn:
                if max_age_days is not None:
                    cutoff = datetime.now(UTC) - timedelta(days=max_age_days)
                    rows = conn.execute(
                        "SELECT seq_id, timestamp_utc FROM execution_logs"
                    ).fetchall()
                    expired_ids = [
                        (int(seq_id),)
                        for seq_id, ts_str in rows
                        if parse_utc_timestamp(str(ts_str)) < cutoff
                    ]
                    if expired_ids:
                        conn.executemany(
                            "DELETE FROM execution_logs WHERE seq_id = ?",
                            expired_ids,
                        )
                        removed += len(expired_ids)

                if max_rows is not None:
                    if max_rows <= 0:
                        cur = conn.execute("DELETE FROM execution_logs")
                        removed += cur.rowcount
                    else:
                        cur = conn.execute(
                            """
                            DELETE FROM execution_logs
                            WHERE seq_id NOT IN (
                                SELECT seq_id FROM execution_logs
                                ORDER BY seq_id DESC
                                LIMIT ?
                            )
                            """,
                            (max_rows,),
                        )
                        removed += cur.rowcount

            if removed > 0 and self.vacuum_on_prune:
                conn.isolation_level = None
                conn.execute("VACUUM;")
            return removed
        finally:
            conn.close()
