"""SQLite WAL and Hybrid `HistoryStore` backends with SHA-256 ancestor deduplication.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import sqlite3
from datetime import UTC, datetime
from pathlib import Path

from nuklain.model.intervals import MoleculeType, Topology
from nuklain.model.sequence import (
    AncestorRef,
    CurrentState,
    HistoryNode,
    SequenceRecord,
    chunk_sequence_80,
)
from nuklain.storage.inline_store import InlineHistoryStore, RecordNotFoundError

__all__ = [
    "HybridHistoryStore",
    "SQLiteHistoryStore",
]

_SCHEMA_SQL = """
CREATE TABLE IF NOT EXISTS ancestors (
    sha256 TEXT PRIMARY KEY,
    name TEXT NOT NULL,
    topology TEXT NOT NULL,
    length INTEGER NOT NULL,
    origin TEXT NOT NULL DEFAULT '',
    seq_json TEXT
);

CREATE TABLE IF NOT EXISTS records (
    record_id TEXT PRIMARY KEY,
    schema_version TEXT NOT NULL,
    name TEXT,
    molecule TEXT NOT NULL,
    topology TEXT NOT NULL,
    head_op TEXT,
    current_json TEXT NOT NULL,
    ancestor_keys_json TEXT NOT NULL,
    updated_at TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS history_nodes (
    record_id TEXT NOT NULL,
    seq_order INTEGER NOT NULL,
    op_id TEXT NOT NULL,
    node_json TEXT NOT NULL,
    PRIMARY KEY (record_id, op_id),
    FOREIGN KEY (record_id) REFERENCES records(record_id) ON DELETE CASCADE
);

CREATE INDEX IF NOT EXISTS idx_history_record_order
    ON history_nodes(record_id, seq_order);
"""


def _compact_dump(obj: object) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


class SQLiteHistoryStore:
    """SQLite WAL history store deduplicating ancestor constructs by SHA-256."""

    def __init__(self, db_path: Path | str = Path(".nuklain") / "history.sqlite") -> None:
        self.db_path = Path(db_path)
        self._init_schema()

    def _connect(self) -> sqlite3.Connection:
        conn = sqlite3.connect(self.db_path, timeout=30.0)
        conn.execute("PRAGMA foreign_keys=ON;")
        conn.execute("PRAGMA busy_timeout=30000;")
        return conn

    def _init_schema(self) -> None:
        self.db_path.parent.mkdir(parents=True, exist_ok=True)
        conn = sqlite3.connect(self.db_path, timeout=30.0)
        try:
            conn.execute("PRAGMA journal_mode=WAL;")
            conn.execute("PRAGMA synchronous=NORMAL;")
            conn.execute("PRAGMA foreign_keys=ON;")
            conn.execute("PRAGMA busy_timeout=30000;")
            conn.executescript(_SCHEMA_SQL)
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

    def save_record(self, record: SequenceRecord) -> None:
        """Persist a sequence record, deduplicating `ancestors` by SHA-256 and storing DAG."""
        normalized_current = record.current.model_copy(
            update={"seq": chunk_sequence_80("".join(record.current.seq))}
        )
        current_json = normalized_current.model_dump_json(by_alias=True)
        ancestor_keys = sorted(record.ancestors.keys())
        ancestor_keys_json = _compact_dump(ancestor_keys)
        updated_at = datetime.now(UTC).isoformat()

        conn = self._connect()
        try:
            with conn:
                for sha_key in ancestor_keys:
                    ref = record.ancestors[sha_key]
                    seq_chunks = (
                        chunk_sequence_80("".join(ref.seq)) if ref.seq is not None else None
                    )
                    seq_json = _compact_dump(seq_chunks) if seq_chunks is not None else None
                    conn.execute(
                        """
                        INSERT INTO ancestors (sha256, name, topology, length, origin, seq_json)
                        VALUES (?, ?, ?, ?, ?, ?)
                        ON CONFLICT(sha256) DO UPDATE SET
                            name = excluded.name,
                            topology = excluded.topology,
                            length = excluded.length,
                            origin = CASE
                                WHEN excluded.origin != '' THEN excluded.origin
                                ELSE ancestors.origin
                            END,
                            seq_json = COALESCE(excluded.seq_json, ancestors.seq_json)
                        """,
                        (sha_key, ref.name, ref.topology, ref.length, ref.origin, seq_json),
                    )

                conn.execute(
                    """
                    INSERT INTO records (
                        record_id, schema_version, name, molecule, topology,
                        head_op, current_json, ancestor_keys_json, updated_at
                    )
                    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
                    ON CONFLICT(record_id) DO UPDATE SET
                        schema_version = excluded.schema_version,
                        name = excluded.name,
                        molecule = excluded.molecule,
                        topology = excluded.topology,
                        head_op = excluded.head_op,
                        current_json = excluded.current_json,
                        ancestor_keys_json = excluded.ancestor_keys_json,
                        updated_at = excluded.updated_at
                    """,
                    (
                        record.id,
                        record.schema_version,
                        record.name,
                        record.molecule,
                        record.topology,
                        record.head_op,
                        current_json,
                        ancestor_keys_json,
                        updated_at,
                    ),
                )

                conn.execute("DELETE FROM history_nodes WHERE record_id = ?", (record.id,))
                if record.history:
                    rows = [
                        (
                            record.id,
                            idx,
                            node.op,
                            node.model_dump_json(exclude_defaults=True, exclude_none=True),
                        )
                        for idx, node in enumerate(record.history)
                    ]
                    conn.executemany(
                        """
                        INSERT INTO history_nodes (record_id, seq_order, op_id, node_json)
                        VALUES (?, ?, ?, ?)
                        """,
                        rows,
                    )
        finally:
            conn.close()

    def load_record(self, record_id: str, *, embed_history: bool = True) -> SequenceRecord:
        """Load a `SequenceRecord` by ID, optionally re-hydrating full DAG + ancestors."""
        conn = self._connect()
        try:
            row = conn.execute(
                """
                SELECT schema_version, name, molecule, topology, head_op,
                       current_json, ancestor_keys_json
                FROM records
                WHERE record_id = ?
                """,
                (record_id,),
            ).fetchone()
            if row is None:
                raise RecordNotFoundError(f"Sequence record not found in SQLite: {record_id!r}")

            schema_version, name, molecule_raw, topology_raw, head_op, current_json, anc_keys_json = row
            molecule: MoleculeType = molecule_raw
            topology: Topology = topology_raw
            current = CurrentState.model_validate_json(current_json)

            ancestors: dict[str, AncestorRef] = {}
            history: list[HistoryNode] = []

            if embed_history:
                anc_keys: list[str] = json.loads(anc_keys_json)
                if anc_keys:
                    placeholders = ",".join("?" for _ in anc_keys)
                    anc_rows = conn.execute(
                        f"""
                        SELECT sha256, name, topology, length, origin, seq_json
                        FROM ancestors
                        WHERE sha256 IN ({placeholders})
                        """,
                        anc_keys,
                    ).fetchall()
                    anc_by_key: dict[str, AncestorRef] = {}
                    for sha256_k, a_name, a_topo, a_len, a_origin, a_seq_json in anc_rows:
                        seq_val = json.loads(a_seq_json) if a_seq_json is not None else None
                        anc_by_key[sha256_k] = AncestorRef(
                            name=a_name,
                            topology=a_topo,
                            length=a_len,
                            origin=a_origin,
                            seq=seq_val,
                        )
                    for key in sorted(anc_by_key):
                        ancestors[key] = anc_by_key[key]

                hist_rows = conn.execute(
                    """
                    SELECT node_json
                    FROM history_nodes
                    WHERE record_id = ?
                    ORDER BY seq_order ASC
                    """,
                    (record_id,),
                ).fetchall()
                history = [HistoryNode.model_validate_json(h_row[0]) for h_row in hist_rows]

            return SequenceRecord(
                schema=schema_version,
                id=record_id,
                name=name,
                molecule=molecule,
                topology=topology,
                head_op=head_op,
                current=current,
                ancestors=ancestors,
                history=history,
            )
        finally:
            conn.close()

    def list_records(self) -> list[str]:
        """Return sorted record IDs stored in SQLite."""
        conn = self._connect()
        try:
            rows = conn.execute("SELECT record_id FROM records ORDER BY record_id ASC").fetchall()
            return [str(r[0]) for r in rows]
        finally:
            conn.close()

    def delete_record(self, record_id: str) -> bool:
        """Delete a record and its history nodes from SQLite; return True if removed."""
        conn = self._connect()
        try:
            with conn:
                cur = conn.execute("DELETE FROM records WHERE record_id = ?", (record_id,))
                return cur.rowcount > 0
        finally:
            conn.close()

    def count_ancestors(self) -> int:
        """Return total deduplicated ancestor rows in SQLite."""
        conn = self._connect()
        try:
            row = conn.execute("SELECT COUNT(*) FROM ancestors").fetchone()
            return int(row[0]) if row else 0
        finally:
            conn.close()

    def get_ancestor(self, sha256: str) -> AncestorRef | None:
        """Fetch a single deduplicated ancestor entry by SHA-256 key."""
        conn = self._connect()
        try:
            row = conn.execute(
                """
                SELECT name, topology, length, origin, seq_json
                FROM ancestors
                WHERE sha256 = ?
                """,
                (sha256,),
            ).fetchone()
            if row is None:
                return None
            a_name, a_topo, a_len, a_origin, a_seq_json = row
            return AncestorRef(
                name=a_name,
                topology=a_topo,
                length=a_len,
                origin=a_origin,
                seq=json.loads(a_seq_json) if a_seq_json is not None else None,
            )
        finally:
            conn.close()


class HybridHistoryStore:
    """Hybrid store keeping last `inline_ops` in `.nkl` and full DAG/ancestors in SQLite."""

    def __init__(
        self,
        *,
        inline_dir: Path | str = Path(".nuklain") / "records",
        sqlite_path: Path | str = Path(".nuklain") / "history.sqlite",
        inline_ops: int = 10,
    ) -> None:
        if inline_ops < 0:
            raise ValueError(f"inline_ops must be non-negative, got {inline_ops}.")
        self.inline = InlineHistoryStore(inline_dir)
        self.sqlite = SQLiteHistoryStore(sqlite_path)
        self.inline_ops = inline_ops

    def _trim_for_inline(self, record: SequenceRecord) -> SequenceRecord:
        """Keep at most the last `inline_ops` history nodes inline and offload ancestors."""
        if self.inline_ops == 0 or not record.history:
            trimmed_history: list[HistoryNode] = []
        else:
            tail = [n.model_copy(deep=True) for n in record.history[-self.inline_ops :]]
            if record.head_op is not None and not any(n.op == record.head_op for n in tail):
                head_nodes = [n for n in record.history if n.op == record.head_op]
                if head_nodes:
                    tail = [head_nodes[0].model_copy(deep=True), *tail[-(self.inline_ops - 1) :]]
            trimmed_history = tail

        return record.model_copy(
            update={
                "ancestors": {},
                "history": trimmed_history,
            }
        )

    def save_record(self, record: SequenceRecord) -> None:
        """Persist full DAG + deduplicated ancestors in SQLite and trimmed `.nkl` inline."""
        self.sqlite.save_record(record)
        trimmed = self._trim_for_inline(record)
        self.inline.save_record(trimmed)

    def embed_full_history(self, record: SequenceRecord | str) -> SequenceRecord:
        """Re-hydrate full lineage DAG and ancestors from SQLite onto an inline record."""
        if isinstance(record, str):
            return self.sqlite.load_record(record, embed_history=True)

        try:
            full_stored = self.sqlite.load_record(record.id, embed_history=True)
        except RecordNotFoundError:
            return record.model_copy(deep=True)

        merged_ancestors = dict(full_stored.ancestors)
        merged_ancestors.update(record.ancestors)

        seen_ops = {node.op for node in full_stored.history}
        merged_history = [node.model_copy(deep=True) for node in full_stored.history]
        for node in record.history:
            if node.op not in seen_ops:
                merged_history.append(node.model_copy(deep=True))
                seen_ops.add(node.op)

        return record.model_copy(
            update={
                "ancestors": merged_ancestors,
                "history": merged_history,
            }
        )

    def load_record(self, record_id: str, *, embed_history: bool = True) -> SequenceRecord:
        """Load inline record and optionally re-hydrate full lineage + ancestors from SQLite."""
        try:
            inline_rec = self.inline.load_record(record_id, embed_history=True)
        except RecordNotFoundError:
            return self.sqlite.load_record(record_id, embed_history=embed_history)

        if not embed_history:
            return inline_rec

        return self.embed_full_history(inline_rec)

    def list_records(self) -> list[str]:
        """Return sorted union of record IDs across SQLite and inline storage."""
        return sorted(set(self.sqlite.list_records()) | set(self.inline.list_records()))

    def delete_record(self, record_id: str) -> bool:
        """Remove a record from both inline `.nkl` and SQLite storage."""
        del_sql = self.sqlite.delete_record(record_id)
        del_inl = self.inline.delete_record(record_id)
        return del_sql or del_inl
