"""Scrubbed JSONL crash diagnostics logger and confidentiality sanitizer for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import os
import re
import threading
import tomllib
import traceback
import uuid
from collections.abc import Mapping
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from pydantic import BaseModel, Field

from nuklain.config import canonical_json_dumps
from nuklain.identity import find_repo_root
from nuklain.resources import resolve_config_file
from nuklain.storage.protocols import DEFAULT_SENSITIVE_SUBSTRINGS, redact_secrets

__all__ = [
    "CrashEvent",
    "CrashLogger",
    "record_crash",
]

_MAX_MESSAGE_CHARS = 4096
_MAX_FRAME_CHARS = 1024
_MAX_TRACEBACK_FRAMES = 15

_PATH_LOCKS_GUARD = threading.Lock()
_PATH_LOCKS: dict[Path, threading.RLock] = {}

_URL_CREDS_RE = re.compile(r"(https?://)([^:@/\s]+:[^@/\s]+)(@)", re.IGNORECASE)
_BEARER_RE = re.compile(r"\b(Bearer)\s+([A-Za-z0-9._~+/=-]{4,})", re.IGNORECASE)
_KV_SECRET_RE = re.compile(
    r"\b(api[_-]?key|apikey|authorization|token|secret|password)\b(\s*[:=]\s*)([^\s,;\"'\]})]+)",
    re.IGNORECASE,
)
_KNOWN_TOKEN_RE = re.compile(
    r"\b(?:sk-[A-Za-z0-9_-]{8,}|ghp_[A-Za-z0-9]{16,}|AIza[0-9A-Za-z_-]{20,})\b"
)
_EXAMPLES_PATH_RE = re.compile(
    r"(?:[A-Za-z]:)?[^\s\"']*[/\\]examples(?:[/\\][^\s\"']*)?|\bexamples[/\\][^\s\"']+",
    re.IGNORECASE,
)


def _lock_for_path(path: Path) -> threading.RLock:
    resolved = path.resolve()
    with _PATH_LOCKS_GUARD:
        lock = _PATH_LOCKS.get(resolved)
        if lock is None:
            lock = threading.RLock()
            _PATH_LOCKS[resolved] = lock
        return lock


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def _new_crash_id() -> str:
    stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    return f"crash_{stamp}_{uuid.uuid4().hex[:8]}"


def _load_redact_keys(workspace_root: Path) -> tuple[str, ...]:
    path = resolve_config_file("configs/logging.toml", workspace_root=workspace_root)
    if path is not None and path.is_file():
        try:
            data = tomllib.loads(path.read_text(encoding="utf-8"))
            keys = data.get("redact_keys")
            if isinstance(keys, list) and all(isinstance(k, str) for k in keys):
                merged = dict.fromkeys(
                    [*DEFAULT_SENSITIVE_SUBSTRINGS, *(k.lower() for k in keys)]
                )
                return tuple(merged.keys())
        except Exception:
            pass
    return DEFAULT_SENSITIVE_SUBSTRINGS


def _collect_confidential_tokens(workspace_root: Path) -> tuple[str, ...]:
    """Collect confidential `Examples/` filename stems without reading file contents."""
    candidate_dirs: list[Path] = [workspace_root / "Examples"]
    for root in (find_repo_root(workspace_root), find_repo_root()):
        if root is not None:
            ex_dir = root / "Examples"
            if ex_dir not in candidate_dirs:
                candidate_dirs.append(ex_dir)

    tokens: set[str] = set()
    for ex_dir in candidate_dirs:
        if not ex_dir.is_dir():
            continue
        try:
            entries = os.listdir(ex_dir)
        except OSError:
            continue
        for raw_name in entries:
            if raw_name.startswith(".") and len(raw_name) < 3:
                continue
            tokens.add(raw_name.lower())
            stem = Path(raw_name).stem.lower()
            if len(stem) >= 3:
                tokens.add(stem)

    return tuple(sorted(tokens, key=len, reverse=True))


def _compile_confidential_regex(tokens: tuple[str, ...]) -> re.Pattern[str] | None:
    if not tokens:
        return None
    pattern = "|".join(re.escape(tok) for tok in tokens)
    return re.compile(pattern, re.IGNORECASE)


def _scrub_text(
    text: str,
    *,
    confidential_re: re.Pattern[str] | None,
    max_chars: int | None = None,
) -> str:
    cleaned = _URL_CREDS_RE.sub(r"\1***REDACTED***\3", text)
    cleaned = _BEARER_RE.sub(r"\1 ***REDACTED***", cleaned)

    def _kv_repl(match: re.Match[str]) -> str:
        val = match.group(3)
        if val == "***REDACTED***":
            return match.group(0)
        return f"{match.group(1)}{match.group(2)}***REDACTED***"

    cleaned = _KV_SECRET_RE.sub(_kv_repl, cleaned)
    cleaned = _KNOWN_TOKEN_RE.sub("***REDACTED***", cleaned)
    cleaned = _EXAMPLES_PATH_RE.sub("[CONFIDENTIAL_PATH]", cleaned)
    if confidential_re is not None:
        cleaned = confidential_re.sub("***CONFIDENTIAL***", cleaned)
    if max_chars is not None and len(cleaned) > max_chars:
        cleaned = cleaned[:max_chars] + "...[truncated]"
    return cleaned


def _scrub_value(
    value: Any,
    *,
    sensitive_substrings: tuple[str, ...],
    confidential_re: re.Pattern[str] | None,
) -> Any:
    redacted = redact_secrets(value, sensitive_substrings)

    def _walk(node: Any) -> Any:
        if isinstance(node, Mapping):
            out: dict[str, Any] = {}
            for k, v in node.items():
                key_scrubbed = _scrub_text(str(k), confidential_re=confidential_re)
                out[key_scrubbed] = _walk(v)
            return out
        if isinstance(node, list):
            return [_walk(item) for item in node]
        if isinstance(node, tuple):
            return [_walk(item) for item in node]
        if isinstance(node, Path):
            return _scrub_text(str(node), confidential_re=confidential_re)
        if isinstance(node, str):
            return _scrub_text(node, confidential_re=confidential_re, max_chars=_MAX_MESSAGE_CHARS)
        return node

    return _walk(redacted)


class CrashEvent(BaseModel):
    """Scrubbed crash diagnostic event persisted to `.nuklain/crashes.jsonl`."""

    event_id: str = Field(default_factory=_new_crash_id)
    timestamp_utc: str = Field(default_factory=_utc_now_iso)
    source: str
    error_type: str
    message: str
    traceback_frames: list[str] = Field(default_factory=list)
    details: dict[str, Any] = Field(default_factory=dict)


class CrashLogger:
    """Thread-safe JSONL crash telemetry store under `<workspace>/.nuklain/crashes.jsonl`."""

    def __init__(
        self,
        workspace_root: Path | str = ".",
        *,
        log_path: Path | str | None = None,
        sensitive_substrings: tuple[str, ...] | None = None,
        max_bytes: int = 5 * 1024 * 1024,
    ) -> None:
        self.workspace_root = Path(workspace_root).resolve()
        self.log_path = (
            Path(log_path).resolve()
            if log_path is not None
            else self.workspace_root / ".nuklain" / "crashes.jsonl"
        )
        self.sensitive_substrings = (
            tuple(k.lower() for k in sensitive_substrings)
            if sensitive_substrings is not None
            else _load_redact_keys(self.workspace_root)
        )
        self.max_bytes = max(0, int(max_bytes))
        self._lock = _lock_for_path(self.log_path)

    def _scrub_event(self, event: CrashEvent) -> CrashEvent:
        tokens = _collect_confidential_tokens(self.workspace_root)
        confidential_re = _compile_confidential_regex(tokens)
        scrubbed_details = _scrub_value(
            event.details,
            sensitive_substrings=self.sensitive_substrings,
            confidential_re=confidential_re,
        )
        details_dict = (
            dict(scrubbed_details) if isinstance(scrubbed_details, Mapping) else {}
        )
        scrubbed_frames = [
            _scrub_text(frame, confidential_re=confidential_re, max_chars=_MAX_FRAME_CHARS)
            for frame in event.traceback_frames[-_MAX_TRACEBACK_FRAMES:]
        ]
        return event.model_copy(
            update={
                "source": _scrub_text(event.source, confidential_re=confidential_re) or "unknown",
                "error_type": _scrub_text(event.error_type, confidential_re=confidential_re)
                or "CrashError",
                "message": _scrub_text(
                    event.message,
                    confidential_re=confidential_re,
                    max_chars=_MAX_MESSAGE_CHARS,
                ),
                "traceback_frames": scrubbed_frames,
                "details": details_dict,
            }
        )

    def _read_all_unlocked(self) -> list[CrashEvent]:
        if not self.log_path.is_file():
            return []
        events: list[CrashEvent] = []
        for raw_line in self.log_path.read_text(encoding="utf-8", errors="replace").splitlines():
            stripped = raw_line.strip()
            if not stripped:
                continue
            try:
                events.append(CrashEvent.model_validate_json(stripped))
            except Exception:
                continue
        return events

    def append(self, event: CrashEvent) -> CrashEvent:
        """Scrub secrets and confidential identifiers, then append `event` to JSONL."""
        clean = self._scrub_event(event)
        line = canonical_json_dumps(clean.model_dump(mode="json")) + "\n"
        encoded_len = len(line.encode("utf-8"))

        with self._lock:
            self.log_path.parent.mkdir(parents=True, exist_ok=True)
            if (
                self.max_bytes > 0
                and self.log_path.is_file()
                and self.log_path.stat().st_size + encoded_len > self.max_bytes
            ):
                existing = self._read_all_unlocked()
                kept = existing[len(existing) // 2 :]
                rebuilt = "".join(
                    canonical_json_dumps(item.model_dump(mode="json")) + "\n" for item in kept
                )
                self.log_path.write_text(rebuilt, encoding="utf-8", newline="\n")

            with self.log_path.open("a", encoding="utf-8", newline="\n") as fh:
                fh.write(line)
                fh.flush()
        return clean

    def record(
        self,
        source: str,
        error: BaseException | str,
        *,
        details: Mapping[str, Any] | None = None,
    ) -> CrashEvent:
        """Construct a `CrashEvent` from an exception or message, scrub it, and persist it."""
        if isinstance(error, BaseException):
            error_type = type(error).__name__
            message = str(error) or error_type
            frames = [
                frame.rstrip()
                for frame in traceback.format_exception(type(error), error, error.__traceback__)
            ][-_MAX_TRACEBACK_FRAMES:]
        else:
            error_type = "CrashError"
            message = str(error)
            frames = []

        event = CrashEvent(
            source=str(source),
            error_type=error_type,
            message=message,
            traceback_frames=frames,
            details=dict(details) if details is not None else {},
        )
        return self.append(event)

    def query(self, limit: int = 50, source: str | None = None) -> list[CrashEvent]:
        """Return scrubbed crash events ordered newest-first, optionally filtered by `source`."""
        if limit <= 0:
            return []
        with self._lock:
            events = self._read_all_unlocked()
        if source is not None:
            events = [ev for ev in events if ev.source == source]
        events.reverse()
        return events[:limit]

    def clear(self) -> int:
        """Remove `crashes.jsonl` and return the count of crash events cleared."""
        with self._lock:
            if not self.log_path.is_file():
                return 0
            count = len(self._read_all_unlocked())
            self.log_path.unlink(missing_ok=True)
            return count


def record_crash(
    workspace_root: Path | str,
    source: str,
    error: BaseException | str,
    *,
    details: Mapping[str, Any] | None = None,
) -> CrashEvent:
    """Record a scrubbed crash event in `<workspace_root>/.nuklain/crashes.jsonl`."""
    return CrashLogger(workspace_root).record(source, error, details=details)
