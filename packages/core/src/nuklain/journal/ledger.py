"""Persistent atomic transaction journal and rollback ledger for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import copy
import hashlib
import os
import shutil
import threading
import uuid
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, Field

JournalKind = Literal[
    "file_write",
    "file_delete",
    "config_edit",
    "construct_op",
    "wizard_run",
    "ui_action",
]


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat()


def _new_tx_id() -> str:
    stamp = datetime.now(UTC).strftime("%Y%m%d%H%M%S")
    return f"tx_{stamp}_{uuid.uuid4().hex[:8]}"


class JournalMutation(BaseModel):
    """Single reversible change recorded inside a `ChangeJournal` transaction."""

    kind: JournalKind
    path: str | None = None
    existed_before: bool = False
    before_snapshot: str | None = None
    after_snapshot: str | None = None
    before_sha256: str | None = None
    after_sha256: str | None = None
    construct_id: str | None = None
    before_construct: dict[str, Any] | None = None
    after_construct: dict[str, Any] | None = None
    detail: dict[str, Any] = Field(default_factory=dict)


class JournalEntry(BaseModel):
    """Committed transaction record stored in `.nuklain/journal/events.jsonl`."""

    tx_id: str
    timestamp: str
    actor: str
    summary: str
    status: Literal["committed", "reverted"] = "committed"
    reverted_at: str | None = None
    mutations: list[JournalMutation] = Field(default_factory=list)
    metadata: dict[str, Any] = Field(default_factory=dict)


class ChangeJournal:
    """Persistent workspace change journal supporting atomic multi-surface rollback."""

    def __init__(
        self,
        workspace_root: Path | str = ".",
        *,
        journal_dir: Path | str | None = None,
    ) -> None:
        self.workspace_root: Path = Path(workspace_root).resolve()
        self.journal_dir: Path = (
            Path(journal_dir).resolve()
            if journal_dir is not None
            else self.workspace_root / ".nuklain" / "journal"
        )
        self.events_path: Path = self.journal_dir / "events.jsonl"
        self.snapshots_dir: Path = self.journal_dir / "snapshots"
        self._lock = threading.RLock()
        self._pending: dict[str, JournalEntry] = {}
        self._snapshot_seq: dict[str, int] = {}

    def _format_path(self, path: Path | str) -> str:
        raw = Path(path)
        resolved = raw.resolve() if raw.is_absolute() else (self.workspace_root / raw).resolve()
        try:
            return resolved.relative_to(self.workspace_root).as_posix()
        except ValueError:
            return str(resolved)

    def _resolve_mutation_path(self, raw_path: str) -> Path:
        p = Path(raw_path)
        if p.is_absolute():
            return p.resolve()
        return (self.workspace_root / p).resolve()

    def _resolve_snapshot_path(self, snapshot_ref: str) -> Path:
        p = Path(snapshot_ref)
        if p.is_absolute():
            return p
        return self.journal_dir / p

    def _require_pending(self, tx_id: str) -> JournalEntry:
        entry = self._pending.get(tx_id)
        if entry is None:
            raise KeyError(f"Unknown or already committed transaction: {tx_id}")
        return entry

    def begin_transaction(
        self,
        actor: str,
        summary: str,
        metadata: dict[str, Any] | None = None,
    ) -> str:
        """Start an uncommitted journal transaction and return its unique `tx_id`."""
        with self._lock:
            tx_id = _new_tx_id()
            while tx_id in self._pending:
                tx_id = _new_tx_id()
            self._pending[tx_id] = JournalEntry(
                tx_id=tx_id,
                timestamp=_utc_now_iso(),
                actor=actor,
                summary=summary,
                status="committed",
                mutations=[],
                metadata=copy.deepcopy(dict(metadata)) if metadata is not None else {},
            )
            self._snapshot_seq[tx_id] = 0
            return tx_id

    def discard(self, tx_id: str) -> None:
        """Drop an uncommitted transaction and clean up any staged snapshots."""
        with self._lock:
            self._pending.pop(tx_id, None)
            self._snapshot_seq.pop(tx_id, None)
            tx_snap_dir = self.snapshots_dir / tx_id
            if tx_snap_dir.exists():
                shutil.rmtree(tx_snap_dir, ignore_errors=True)

    def record_file_change(
        self,
        tx_id: str,
        path: Path | str,
        before_bytes: bytes | None,
        after_bytes: bytes | None,
        kind: JournalKind | str = "file_write",
    ) -> JournalMutation:
        """Snapshot pre/post file bytes and append a file mutation to `tx_id`."""
        with self._lock:
            entry = self._require_pending(tx_id)
            seq = self._snapshot_seq.get(tx_id, 0) + 1
            self._snapshot_seq[tx_id] = seq

            before_rel: str | None = None
            after_rel: str | None = None
            before_sha: str | None = None
            after_sha: str | None = None
            existed_before = before_bytes is not None

            tx_snap_dir = self.snapshots_dir / tx_id
            if before_bytes is not None:
                tx_snap_dir.mkdir(parents=True, exist_ok=True)
                before_rel = f"snapshots/{tx_id}/{seq:04d}_before.bin"
                (self.journal_dir / before_rel).write_bytes(before_bytes)
                before_sha = hashlib.sha256(before_bytes).hexdigest()

            if after_bytes is not None:
                tx_snap_dir.mkdir(parents=True, exist_ok=True)
                after_rel = f"snapshots/{tx_id}/{seq:04d}_after.bin"
                (self.journal_dir / after_rel).write_bytes(after_bytes)
                after_sha = hashlib.sha256(after_bytes).hexdigest()

            mutation = JournalMutation.model_validate(
                {
                    "kind": kind,
                    "path": self._format_path(path),
                    "existed_before": existed_before,
                    "before_snapshot": before_rel,
                    "after_snapshot": after_rel,
                    "before_sha256": before_sha,
                    "after_sha256": after_sha,
                }
            )
            entry.mutations.append(mutation)
            return mutation

    def record_construct_change(
        self,
        tx_id: str,
        construct_id: str,
        before_construct: dict[str, Any] | None,
        after_construct: dict[str, Any] | None,
        detail: dict[str, Any] | None = None,
    ) -> JournalMutation:
        """Record an in-memory or store construct state transition inside `tx_id`."""
        with self._lock:
            entry = self._require_pending(tx_id)
            mutation = JournalMutation(
                kind="construct_op",
                construct_id=construct_id,
                existed_before=before_construct is not None,
                before_construct=(
                    copy.deepcopy(before_construct) if before_construct is not None else None
                ),
                after_construct=(
                    copy.deepcopy(after_construct) if after_construct is not None else None
                ),
                detail=copy.deepcopy(dict(detail)) if detail is not None else {},
            )
            entry.mutations.append(mutation)
            return mutation

    def record_mutation(self, tx_id: str, mutation: JournalMutation) -> None:
        """Append a pre-built `JournalMutation` to an open transaction."""
        with self._lock:
            entry = self._require_pending(tx_id)
            entry.mutations.append(mutation)

    def commit(self, tx_id: str) -> JournalEntry:
        """Persist a pending transaction atomically to `events.jsonl`."""
        with self._lock:
            entry = self._pending.pop(tx_id, None)
            self._snapshot_seq.pop(tx_id, None)
            if entry is None:
                raise KeyError(f"Unknown or already committed transaction: {tx_id}")
            self.journal_dir.mkdir(parents=True, exist_ok=True)
            line = entry.model_dump_json() + "\n"
            with self.events_path.open("a", encoding="utf-8") as fh:
                fh.write(line)
                fh.flush()
                os.fsync(fh.fileno())
            return entry

    @contextmanager
    def transaction(
        self,
        actor: str,
        summary: str,
        metadata: dict[str, Any] | None = None,
    ) -> Iterator[str]:
        """Context manager that opens a transaction and commits cleanly on exit."""
        tx_id = self.begin_transaction(actor=actor, summary=summary, metadata=metadata)
        try:
            yield tx_id
        except BaseException:
            self.discard(tx_id)
            raise
        if tx_id in self._pending:
            self.commit(tx_id)

    def _load_all_entries(self) -> list[JournalEntry]:
        if not self.events_path.is_file():
            return []
        entries: list[JournalEntry] = []
        raw_text = self.events_path.read_text(encoding="utf-8")
        for line in raw_text.splitlines():
            stripped = line.strip()
            if not stripped:
                continue
            entries.append(JournalEntry.model_validate_json(stripped))
        return entries

    def _rewrite_all_entries(self, entries: list[JournalEntry]) -> None:
        self.journal_dir.mkdir(parents=True, exist_ok=True)
        tmp_path = self.journal_dir / f".events.{uuid.uuid4().hex}.tmp"
        payload = "".join(entry.model_dump_json() + "\n" for entry in entries)
        with tmp_path.open("w", encoding="utf-8") as fh:
            fh.write(payload)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_path, self.events_path)

    def list_entries(
        self,
        limit: int = 50,
        include_reverted: bool = True,
    ) -> list[JournalEntry]:
        """Return committed journal entries ordered newest-first."""
        with self._lock:
            entries = self._load_all_entries()
            if not include_reverted:
                entries = [e for e in entries if e.status != "reverted"]
            entries.reverse()
            if limit <= 0:
                return []
            return entries[:limit]

    def get_entry(self, tx_id: str) -> JournalEntry | None:
        """Fetch a persisted `JournalEntry` by `tx_id`, or `None` if absent."""
        with self._lock:
            for entry in self._load_all_entries():
                if entry.tx_id == tx_id:
                    return entry
            return None

    def revert(
        self,
        tx_id: str,
        construct_restorer: Callable[[str, dict[str, Any] | None], None] | None = None,
    ) -> JournalEntry:
        """Reverse every mutation in `tx_id` in reverse order and mark it reverted."""
        with self._lock:
            entries = self._load_all_entries()
            target_idx: int | None = None
            for idx, entry in enumerate(entries):
                if entry.tx_id == tx_id:
                    target_idx = idx
                    break
            if target_idx is None:
                raise KeyError(f"Transaction not found: {tx_id}")

            entry = entries[target_idx]
            if entry.status == "reverted":
                raise ValueError(f"Transaction {tx_id!r} has already been reverted.")

            for mutation in reversed(entry.mutations):
                if mutation.kind in ("file_write", "config_edit"):
                    if mutation.path is None:
                        raise ValueError(f"Missing path on {mutation.kind} mutation in {tx_id}")
                    target_path = self._resolve_mutation_path(mutation.path)
                    if mutation.existed_before:
                        if mutation.before_snapshot is None:
                            raise FileNotFoundError(
                                f"Missing before_snapshot for {mutation.path} in {tx_id}"
                            )
                        snap_path = self._resolve_snapshot_path(mutation.before_snapshot)
                        before_bytes = snap_path.read_bytes()
                        target_path.parent.mkdir(parents=True, exist_ok=True)
                        target_path.write_bytes(before_bytes)
                    else:
                        target_path.unlink(missing_ok=True)
                elif mutation.kind == "file_delete":
                    if mutation.path is None:
                        raise ValueError(f"Missing path on file_delete mutation in {tx_id}")
                    target_path = self._resolve_mutation_path(mutation.path)
                    if mutation.existed_before and mutation.before_snapshot is not None:
                        snap_path = self._resolve_snapshot_path(mutation.before_snapshot)
                        before_bytes = snap_path.read_bytes()
                        target_path.parent.mkdir(parents=True, exist_ok=True)
                        target_path.write_bytes(before_bytes)
                elif mutation.kind == "construct_op":
                    if construct_restorer is not None and mutation.construct_id is not None:
                        construct_restorer(
                            mutation.construct_id,
                            copy.deepcopy(mutation.before_construct)
                            if mutation.before_construct is not None
                            else None,
                        )

            entry.status = "reverted"
            entry.reverted_at = _utc_now_iso()
            entries[target_idx] = entry
            self._rewrite_all_entries(entries)
            return entry


def record_wizard_run(
    request: Any,
    result: Any,
    *,
    workspace_root: Path | None = None,
) -> str | None:
    """Persist construct and artifact outputs from a completed wizard run into `ChangeJournal`."""
    if getattr(result, "status", "ok") == "error":
        return None

    out_dir_raw = getattr(request, "out_dir", None)
    if workspace_root is not None:
        ws = workspace_root.resolve()
    elif out_dir_raw:
        ws = Path(str(out_dir_raw)).resolve().parent
    else:
        ws = Path.cwd().resolve()

    journal = ChangeJournal(ws)
    wizard_id = str(getattr(request, "wizard_id", "") or "wizard")
    actor = str(getattr(request, "actor", "wizard") or "wizard")
    summary = str(getattr(result, "summary", "") or f"Wizard {wizard_id}")
    status = str(getattr(result, "status", "ok") or "ok")
    tx_id = journal.begin_transaction(
        actor=actor,
        summary=summary,
        metadata={"wizard_id": wizard_id, "status": status},
    )
    try:
        raw_open = getattr(request, "open_records", None)
        open_map = raw_open if isinstance(raw_open, dict) else {}
        for item in getattr(result, "constructs", []) or []:
            if not isinstance(item, dict):
                continue
            cid = item.get("id")
            if not isinstance(cid, str) or not cid:
                continue
            before_construct = open_map.get(cid)
            before_dict = (
                dict(before_construct) if isinstance(before_construct, dict) else None
            )
            journal.record_construct_change(
                tx_id,
                cid,
                before_construct=before_dict,
                after_construct=item,
                detail={"wizard_id": wizard_id},
            )

        for art in getattr(result, "artifacts", []) or []:
            if not isinstance(art, dict):
                continue
            raw_path = art.get("path")
            if not raw_path:
                continue
            art_path = Path(str(raw_path)).resolve()
            if art_path.is_file() and art_path.is_relative_to(ws):
                journal.record_file_change(
                    tx_id,
                    art_path,
                    before_bytes=None,
                    after_bytes=art_path.read_bytes(),
                    kind="file_write",
                )
        journal.commit(tx_id)
    except BaseException:
        journal.discard(tx_id)
        raise
    return tx_id


__all__ = [
    "ChangeJournal",
    "JournalEntry",
    "JournalKind",
    "JournalMutation",
    "record_wizard_run",
]
