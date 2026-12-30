"""Execution recorder, 4-layer config runner, secret redaction, and replay engine.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import hashlib
import importlib
import json
import math
import os
import re
import time
import tomllib
import traceback
import uuid
from collections import defaultdict
from collections.abc import Mapping, Sequence
from datetime import UTC, datetime, timedelta
from pathlib import Path
from typing import Any

from pydantic import BaseModel, ValidationError

from nuklain.config import ConfigResolver, canonical_json_dumps, load_settings_file
from nuklain.identity import find_repo_root
from nuklain.registry.loader import ToolRegistry, get_default_registry
from nuklain.registry.spec import ActionContext, ActionResult, ActionSpec
from nuklain.resources import resolve_config_dir, resolve_config_file
from nuklain.storage.protocols import (
    DEFAULT_SENSITIVE_SUBSTRINGS,
    ExecutionLogRecord,
    LogStore,
    RunStatus,
    SurfaceType,
    redact_secrets,
)

try:
    import resource as _resource
except ImportError:  # pragma: no cover - Windows does not ship stdlib `resource`
    _resource = None  # type: ignore[assignment]


class BiologicalFailureError(ValueError):
    """Domain-specific error indicating a valid request failed biological constraints."""

    def __init__(self, message: str, *, code: str = "BiologicalFailureError") -> None:
        super().__init__(message)
        self.code = code


class InvalidToolArgumentError(ValueError):
    """Raised when unknown parameters, type mismatches, or protected targets fail strict validation."""


_RAW_TRACE_SUFFIXES: frozenset[str] = frozenset({".ab1", ".abi", ".scf"})
_PROTECTED_WORKSPACE_DIRS: frozenset[str] = frozenset({".git", "examples", ".nuklain"})
_PROTECTED_REPO_DIRS: frozenset[str] = frozenset({"packages", "scripts", ".git", "examples"})


def _collect_allowed_model_keys(model_cls: type[BaseModel]) -> set[str] | None:
    """Return allowed field names + aliases for `model_cls`, or `None` if `extra='allow'`."""
    if model_cls.model_config.get("extra") == "allow":
        return None
    allowed: set[str] = set()
    for fname, field in model_cls.model_fields.items():
        allowed.add(fname)
        if field.alias:
            allowed.add(field.alias)
        val_alias = field.validation_alias
        if isinstance(val_alias, str):
            allowed.add(val_alias)
        elif val_alias is not None and hasattr(val_alias, "choices"):
            for choice in getattr(val_alias, "choices", ()):
                if isinstance(choice, str):
                    allowed.add(choice)
    return allowed


def _validate_known_model_keys(
    raw_dict: Mapping[str, Any],
    model_cls: type[BaseModel],
    *,
    role: str,
    tool_id: str,
) -> None:
    """Reject unknown input or settings keys explicitly instead of silently ignoring them."""
    allowed = _collect_allowed_model_keys(model_cls)
    if allowed is None:
        return
    unknown = sorted(str(k) for k in raw_dict.keys() if str(k) not in allowed)
    if unknown:
        valid_fields = ", ".join(sorted(model_cls.model_fields.keys()))
        raise InvalidToolArgumentError(
            f"Unknown {role} key(s) for `{tool_id}`: {unknown}. "
            f"Valid {role} fields: [{valid_fields}]."
        )


def _check_protected_output_target(target_path: Path, ws_root: Path) -> str | None:
    """Return an error reason if `target_path` points to a protected trace, code, or config path."""
    if target_path.suffix.lower() in _RAW_TRACE_SUFFIXES:
        return f"Refusing to overwrite raw sequencing trace file `{target_path.name}`."
    resolved_target = target_path.resolve()
    resolved_ws = ws_root.resolve()
    if resolved_target.is_relative_to(resolved_ws):
        rel = resolved_target.relative_to(resolved_ws)
        rel_parts_low = [p.lower() for p in rel.parts]
        if any(p in _PROTECTED_WORKSPACE_DIRS for p in rel_parts_low):
            return f"Refusing to write inside protected workspace path `{rel.as_posix()}`."
        if rel.as_posix().lower() == "configs/llm_profiles.toml":
            return "Refusing to overwrite protected `configs/llm_profiles.toml`."
    repo_root = find_repo_root(resolved_target) or find_repo_root(resolved_ws) or find_repo_root()
    if repo_root is not None:
        resolved_repo = repo_root.resolve()
        if resolved_target.is_relative_to(resolved_repo):
            rel_repo = resolved_target.relative_to(resolved_repo)
            rel_repo_parts = [p.lower() for p in rel_repo.parts]
            if rel_repo_parts and rel_repo_parts[0] in _PROTECTED_REPO_DIRS:
                return f"Refusing to overwrite repository path `{rel_repo.as_posix()}`."
            if rel_repo.as_posix().lower() == "configs/llm_profiles.toml":
                return "Refusing to overwrite repository `configs/llm_profiles.toml`."
    return None


def _current_peak_rss_mb() -> float | None:
    """Return process peak RSS in megabytes when supported by the OS."""
    if _resource is None:
        return None
    try:
        rss_kb = float(_resource.getrusage(_resource.RUSAGE_SELF).ru_maxrss)
    except Exception:
        return None
    if rss_kb <= 0:
        return None
    return round(rss_kb / 1024.0, 3)


def _percentile(sorted_vals: list[float], p: float) -> float:
    """Compute linear-interpolated percentile over a sorted non-empty list."""
    if not sorted_vals:
        return 0.0
    if len(sorted_vals) == 1:
        return round(sorted_vals[0], 3)
    k = (len(sorted_vals) - 1) * (p / 100.0)
    lo = math.floor(k)
    hi = math.ceil(k)
    if lo == hi:
        return round(sorted_vals[lo], 3)
    val = sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * (k - lo)
    return round(val, 3)


class _FallbackJsonlLogStore:
    """Minimal rotating-safe JSONL `LogStore` used if `storage.factory` is unavailable."""

    def __init__(self, path: Path) -> None:
        self.path = path

    def _read_all(self) -> list[ExecutionLogRecord]:
        if not self.path.is_file():
            return []
        records: list[ExecutionLogRecord] = []
        for raw_line in self.path.read_text(encoding="utf-8").splitlines():
            stripped = raw_line.strip()
            if not stripped:
                continue
            try:
                records.append(ExecutionLogRecord.model_validate_json(stripped))
            except Exception:
                continue
        return records

    def _write_all(self, records: Sequence[ExecutionLogRecord]) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        lines = [canonical_json_dumps(rec.model_dump(mode="json")) for rec in records]
        payload = ("\n".join(lines) + "\n") if lines else ""
        self.path.write_text(payload, encoding="utf-8", newline="\n")

    def append(self, record: ExecutionLogRecord) -> None:
        """Append one execution log record as a deterministic JSON line."""
        self.path.parent.mkdir(parents=True, exist_ok=True)
        line = canonical_json_dumps(record.model_dump(mode="json")) + "\n"
        with self.path.open("a", encoding="utf-8", newline="\n") as handle:
            handle.write(line)

    def query(
        self,
        *,
        tool_id: str | None = None,
        status: RunStatus | None = None,
        limit: int = 50,
    ) -> Sequence[ExecutionLogRecord]:
        """Return matching execution records ordered newest-first."""
        records = self._read_all()
        filtered = [
            rec
            for rec in records
            if (tool_id is None or rec.tool_id == tool_id)
            and (status is None or rec.status == status)
        ]
        filtered.reverse()
        return filtered[: max(0, limit)]

    def get_run(self, run_id: str) -> ExecutionLogRecord | None:
        """Return a single record by exact `run_id`, or `None`."""
        for rec in reversed(self._read_all()):
            if rec.run_id == run_id:
                return rec
        return None

    def stats_by_tool(self) -> dict[str, dict[str, Any]]:
        """Aggregate run counts, error counts, and p50/p95 latencies per tool."""
        grouped: dict[str, list[ExecutionLogRecord]] = defaultdict(list)
        for rec in self._read_all():
            grouped[rec.tool_id].append(rec)

        summary: dict[str, dict[str, Any]] = {}
        for tid in sorted(grouped):
            rows = grouped[tid]
            durations = sorted(float(r.duration_ms) for r in rows)
            errors = sum(1 for r in rows if r.status != "ok")
            count = len(rows)
            summary[tid] = {
                "count": count,
                "error_count": errors,
                "error_rate": round(errors / count, 4) if count else 0.0,
                "p50_ms": _percentile(durations, 50.0),
                "p95_ms": _percentile(durations, 95.0),
                "max_ms": round(durations[-1], 3) if durations else 0.0,
            }
        return summary

    def prune(self, *, max_rows: int | None = None, max_age_days: int | None = None) -> int:
        """Retain bounded rows/age and return count of removed records."""
        records = self._read_all()
        original_count = len(records)
        kept = list(records)
        if max_age_days is not None:
            cutoff = datetime.now(UTC) - timedelta(days=max_age_days)
            next_kept: list[ExecutionLogRecord] = []
            for rec in kept:
                try:
                    ts = datetime.fromisoformat(rec.timestamp_utc.replace("Z", "+00:00"))
                    if ts >= cutoff:
                        next_kept.append(rec)
                except Exception:
                    next_kept.append(rec)
            kept = next_kept
        if max_rows is not None and max_rows >= 0 and len(kept) > max_rows:
            kept = kept[-max_rows:] if max_rows > 0 else []
        removed = original_count - len(kept)
        if removed > 0:
            self._write_all(kept)
        return removed


def load_redact_keys(workspace_root: Path | None = None) -> tuple[str, ...]:
    """Read `redact_keys` from `configs/logging.toml` when present."""
    path = resolve_config_file("configs/logging.toml", workspace_root=workspace_root)
    if path is not None and path.is_file():
        try:
            data = tomllib.loads(path.read_text(encoding="utf-8"))
            keys = data.get("redact_keys")
            if isinstance(keys, list) and all(isinstance(k, str) for k in keys):
                return tuple(k.lower() for k in keys)
        except Exception:
            pass
    return DEFAULT_SENSITIVE_SUBSTRINGS


def resolve_log_store(
    workspace_root: Path | None = None,
    *,
    backend: str | None = None,
) -> LogStore:
    """Resolve the configured `LogStore` using `nuklain.storage.factory` or JSONL fallback."""
    ws = (workspace_root or Path(".")).resolve()
    cfg_path = resolve_config_file("configs/logging.toml", workspace_root=ws)

    try:
        factory_mod = importlib.import_module("nuklain.storage.factory")
        create_fn = getattr(factory_mod, "create_log_store", None)
        if callable(create_fn):
            kwargs: dict[str, Any] = {"workspace_root": ws}
            if cfg_path is not None:
                kwargs["config_path"] = cfg_path
            if backend is not None and backend != "auto":
                kwargs["backend"] = backend
            store = create_fn(**kwargs)
            if isinstance(store, LogStore):
                return store
    except ImportError:
        pass
    except Exception:
        # Fall back gracefully if optional backend config is missing during early setup.
        pass

    return _FallbackJsonlLogStore(ws / ".nuklain" / "execution.jsonl")


def load_workspace_tool_config(tool_id: str, workspace_root: Path | None) -> dict[str, Any]:
    """Load optional layer-2 workspace tool defaults from `configs/`."""
    cfg_dirs: list[Path] = []
    base_cfg = resolve_config_dir("configs", env_var=None)
    if base_cfg is not None:
        cfg_dirs.append(base_cfg.resolve())
    if workspace_root is not None:
        ws_cfg = (workspace_root.resolve() / "configs").resolve()
        if ws_cfg not in cfg_dirs:
            cfg_dirs.append(ws_cfg)

    merged: dict[str, Any] = {}
    for cfg_dir in cfg_dirs:
        for candidate in (
            cfg_dir / f"{tool_id}.toml",
            cfg_dir / "tools" / f"{tool_id}.toml",
            cfg_dir / f"{tool_id}.json",
            cfg_dir / "tools" / f"{tool_id}.json",
        ):
            if candidate.is_file():
                merged.update(load_settings_file(candidate))
        tools_bundle = cfg_dir / "tools.toml"
        if tools_bundle.is_file():
            bundle = load_settings_file(tools_bundle)
            section = bundle.get(tool_id)
            if isinstance(section, Mapping):
                merged.update(dict(section))
            tools_section = bundle.get("tools")
            if isinstance(tools_section, Mapping):
                nested = tools_section.get(tool_id)
                if isinstance(nested, Mapping):
                    merged.update(dict(nested))
    return merged


def _new_run_id() -> str:
    stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    return f"run_{stamp}_{uuid.uuid4().hex[:8]}"


DEFAULT_BLOB_THRESHOLD_BYTES = 32_768
_BLOB_SHA_KEY = "__nkl_blob_sha256__"
_HEX_SHA256_RE = re.compile(r"^[0-9a-fA-F]{64}$")


def _is_sequence_record_dict(value: Mapping[str, Any]) -> bool:
    current = value.get("current")
    return (
        isinstance(value.get("id"), str)
        and isinstance(current, Mapping)
        and "length" in current
        and ("seq" in current or "sha256" in current)
    )


def _build_compact_preview(value: Any) -> Any:
    if isinstance(value, Mapping):
        if _is_sequence_record_dict(value):
            current = value["current"]
            return {
                "id": value.get("id"),
                "name": value.get("name"),
                "topology": value.get("topology"),
                "length": current.get("length"),
            }
        return {
            "type": "dict",
            "keys": [str(k) for k in list(value.keys())[:16]],
            "len": len(value),
        }
    if isinstance(value, str):
        if len(value) <= 96:
            return value
        return f"{value[:64]}...[{len(value)} chars]"
    if isinstance(value, (list, tuple)):
        return {"type": "list", "len": len(value)}
    return str(value)[:96]


def _write_blob_atomically(value: Any, blobs_dir: Path) -> dict[str, Any]:
    raw_bytes = canonical_json_dumps(value).encode("utf-8")
    sha_hex = hashlib.sha256(raw_bytes).hexdigest()
    blobs_dir.mkdir(parents=True, exist_ok=True)
    target = blobs_dir / f"{sha_hex}.json"
    if not target.is_file() or target.stat().st_size != len(raw_bytes):
        tmp_path = blobs_dir / f".{sha_hex}.{uuid.uuid4().hex}.tmp"
        with tmp_path.open("wb") as fh:
            fh.write(raw_bytes)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_path, target)
    return {
        _BLOB_SHA_KEY: sha_hex,
        "byte_len": len(raw_bytes),
        "preview": _build_compact_preview(value),
    }


def _offload_large_blobs(
    payload: Any,
    blobs_dir: Path,
    threshold_bytes: int = DEFAULT_BLOB_THRESHOLD_BYTES,
) -> Any:
    """Offload large serialized dict/list/string values to `<blobs_dir>/<sha256>.json`."""

    def _walk(node: Any, *, is_root: bool) -> Any:
        if isinstance(node, str):
            raw_bytes = canonical_json_dumps(node).encode("utf-8")
            if len(raw_bytes) > threshold_bytes:
                return _write_blob_atomically(node, blobs_dir)
            return node

        if isinstance(node, Mapping):
            if _is_sequence_record_dict(node):
                plain_rec = {str(k): v for k, v in node.items()}
                raw_bytes = canonical_json_dumps(plain_rec).encode("utf-8")
                if len(raw_bytes) > threshold_bytes:
                    return _write_blob_atomically(plain_rec, blobs_dir)
                return plain_rec

            transformed = {str(k): _walk(v, is_root=False) for k, v in node.items()}
            if not is_root:
                raw_bytes = canonical_json_dumps(transformed).encode("utf-8")
                if len(raw_bytes) > threshold_bytes:
                    return _write_blob_atomically(transformed, blobs_dir)
            return transformed

        if isinstance(node, (list, tuple)):
            transformed_list = [_walk(item, is_root=False) for item in node]
            raw_bytes = canonical_json_dumps(transformed_list).encode("utf-8")
            if len(raw_bytes) > threshold_bytes:
                return _write_blob_atomically(transformed_list, blobs_dir)
            return transformed_list

        return node

    return _walk(payload, is_root=True)


def _is_blob_pointer(value: Any) -> bool:
    if not isinstance(value, Mapping):
        return False
    sha = value.get(_BLOB_SHA_KEY)
    return isinstance(sha, str) and bool(_HEX_SHA256_RE.match(sha))


def _rehydrate_blobs(payload: Any, blobs_dir: Path) -> Any:
    """Recursively restore `__nkl_blob_sha256__` pointers from `<blobs_dir>/<sha256>.json`."""
    if _is_blob_pointer(payload):
        sha_hex = str(payload[_BLOB_SHA_KEY]).lower()
        blob_path = blobs_dir / f"{sha_hex}.json"
        if not blob_path.is_file():
            raise FileNotFoundError(
                f"Missing offloaded execution blob `{sha_hex}` at {blob_path}"
            )
        loaded = json.loads(blob_path.read_text(encoding="utf-8"))
        return _rehydrate_blobs(loaded, blobs_dir)

    if isinstance(payload, Mapping):
        return {str(k): _rehydrate_blobs(v, blobs_dir) for k, v in payload.items()}

    if isinstance(payload, list):
        return [_rehydrate_blobs(item, blobs_dir) for item in payload]

    return payload


def _offload_summary_dict(
    payload: Mapping[str, Any],
    blobs_dir: Path,
    threshold_bytes: int = DEFAULT_BLOB_THRESHOLD_BYTES,
) -> dict[str, Any]:
    res = _offload_large_blobs(dict(payload), blobs_dir, threshold_bytes=threshold_bytes)
    return dict(res) if isinstance(res, Mapping) else {}


class ExecutionRecorder:
    """Executes `ActionSpec` tools with 4-layer config precedence and structured logging."""

    def __init__(
        self,
        *,
        log_store: LogStore | None = None,
        workspace_root: Path | None = None,
        registry: ToolRegistry | None = None,
        sensitive_substrings: tuple[str, ...] | None = None,
    ) -> None:
        self.workspace_root = (workspace_root or Path(".")).resolve()
        self.log_store: LogStore = log_store or resolve_log_store(self.workspace_root)
        self.registry = registry
        self.sensitive_substrings = sensitive_substrings or load_redact_keys(self.workspace_root)
        self.last_run_id: str | None = None

    def _get_registry(self, registry: ToolRegistry | None) -> ToolRegistry:
        if registry is not None:
            return registry
        if self.registry is None:
            self.registry = get_default_registry()
        return self.registry

    def run_tool(
        self,
        tool_id: str,
        inp: BaseModel | Mapping[str, Any],
        *,
        settings_overrides: Mapping[str, Any] | None = None,
        settings_file: Path | None = None,
        ctx: ActionContext | None = None,
        registry: ToolRegistry | None = None,
        workspace_config: Mapping[str, Any] | None = None,
    ) -> ActionResult[Any]:
        """Run `tool_id` with strict config precedence and persist a redacted `ExecutionLogRecord`."""
        active_registry = self._get_registry(registry)
        spec: ActionSpec[Any, Any, Any] = active_registry.get(tool_id)
        context = ctx or ActionContext(workspace_root=self.workspace_root, surface="python")
        ws_root = context.workspace_root.resolve()

        raw_input_dict: dict[str, Any]
        if isinstance(inp, BaseModel):
            raw_input_dict = inp.model_dump(mode="json")
        else:
            raw_input_dict = json.loads(canonical_json_dumps(dict(inp)))

        redacted_input: dict[str, Any] = redact_secrets(raw_input_dict, self.sensitive_substrings)
        raw_overrides = dict(settings_overrides) if settings_overrides else {}
        redacted_overrides: dict[str, Any] = redact_secrets(raw_overrides, self.sensitive_substrings)

        ws_cfg = load_workspace_tool_config(spec.manifest.id, ws_root)
        if workspace_config:
            ws_cfg.update(dict(workspace_config))

        run_id = _new_run_id()
        timestamp_utc = datetime.now(UTC).isoformat().replace("+00:00", "Z")
        start_time = time.perf_counter()

        effective_settings: dict[str, Any] = {}
        redacted_settings: dict[str, Any] = {}
        settings_sha256 = ""

        backup_target: Path | None = None
        backup_before_bytes: bytes | None = None
        try:
            if raw_overrides:
                _validate_known_model_keys(
                    raw_overrides,
                    spec.settings_model,
                    role="settings",
                    tool_id=spec.manifest.id,
                )
            validated_settings, effective_settings, settings_sha256 = ConfigResolver.resolve(
                spec.settings_model,
                workspace_config=ws_cfg or None,
                settings_file=settings_file,
                overrides=settings_overrides,
            )
            redacted_settings = redact_secrets(effective_settings, self.sensitive_substrings)

            if not isinstance(inp, spec.input_model):
                _validate_known_model_keys(
                    raw_input_dict,
                    spec.input_model,
                    role="input",
                    tool_id=spec.manifest.id,
                )

            raw_out_val = raw_input_dict.get("output_path")
            if isinstance(raw_out_val, (str, Path)) and str(raw_out_val).strip():
                out_p = Path(str(raw_out_val).strip())
                cand_out = out_p.resolve() if out_p.is_absolute() else (ws_root / out_p).resolve()
                protected_reason = _check_protected_output_target(cand_out, ws_root)
                if protected_reason is not None:
                    raise InvalidToolArgumentError(protected_reason)
                if cand_out.is_file():
                    try:
                        if cand_out.stat().st_size <= 50 * 1024 * 1024:
                            backup_target = cand_out
                            backup_before_bytes = cand_out.read_bytes()
                    except OSError:
                        pass

            if isinstance(inp, spec.input_model):
                validated_inp = inp
            else:
                validated_inp = spec.input_model.model_validate(raw_input_dict)

            output = spec.execute_fn(validated_inp, validated_settings, context)
            duration_ms = round((time.perf_counter() - start_time) * 1000.0, 3)

            if backup_target is not None and backup_before_bytes is not None and backup_target.is_file():
                try:
                    after_bytes = backup_target.read_bytes()
                    if after_bytes != backup_before_bytes:
                        from nuklain.journal.ledger import ChangeJournal

                        cj = ChangeJournal(ws_root)
                        tx_id = cj.begin_transaction(
                            actor=str(context.surface),
                            summary=f"Pre-overwrite backup for `{spec.manifest.id}` -> `{backup_target.name}`",
                        )
                        cj.record_file_change(
                            tx_id,
                            backup_target,
                            backup_before_bytes,
                            after_bytes,
                            kind="file_write",
                        )
                        cj.commit(tx_id)
                except Exception:
                    pass

            output_dict = output.model_dump(mode="json")
            redacted_output: dict[str, Any] = redact_secrets(output_dict, self.sensitive_substrings)

            raw_warnings = getattr(output, "warnings", [])
            warnings = [str(w) for w in raw_warnings] if isinstance(raw_warnings, list) else []

            replay_spec: dict[str, Any] = {
                "tool_id": spec.manifest.id,
                "tool_version": spec.manifest.version,
                "surface": context.surface,
                "input": redacted_input,
                "settings": redacted_settings,
                "settings_sha256": settings_sha256,
            }

            blobs_dir = ws_root / ".nuklain" / "blobs"
            logged_input = _offload_summary_dict(redacted_input, blobs_dir)
            logged_output = _offload_summary_dict(redacted_output, blobs_dir)
            logged_replay = _offload_summary_dict(replay_spec, blobs_dir)

            record = ExecutionLogRecord(
                run_id=run_id,
                parent_run_id=context.parent_run_id,
                timestamp_utc=timestamp_utc,
                surface=context.surface,
                tool_id=spec.manifest.id,
                tool_version=spec.manifest.version,
                status="ok",
                duration_ms=duration_ms,
                peak_rss_mb=_current_peak_rss_mb(),
                input_summary=logged_input,
                effective_settings=redacted_settings,
                settings_sha256=settings_sha256,
                output_summary=logged_output,
                replay_spec=logged_replay,
            )
            self.log_store.append(record)
            self.last_run_id = run_id

            return ActionResult(
                tool_id=spec.manifest.id,
                status="warning" if warnings else "ok",
                output=output,
                effective_settings=effective_settings,
                settings_sha256=settings_sha256,
                warnings=warnings,
            )
        except Exception as exc:
            duration_ms = round((time.perf_counter() - start_time) * 1000.0, 3)
            if isinstance(exc, (ValidationError, InvalidToolArgumentError)):
                status: RunStatus = "validation_error"
                error_code = (
                    "InvalidToolArgumentError"
                    if isinstance(exc, InvalidToolArgumentError)
                    else "ValidationError"
                )
            elif isinstance(exc, BiologicalFailureError):
                status = "biological_failure"
                error_code = exc.code
            else:
                status = "runtime_exception"
                error_code = type(exc).__name__

            if status == "runtime_exception":
                try:
                    from nuklain.diagnostics import record_crash

                    record_crash(
                        ws_root,
                        "tool",
                        exc,
                        details={"tool_id": spec.manifest.id, "run_id": run_id},
                    )
                except Exception:
                    pass

            frames = [
                line.rstrip()
                for line in traceback.format_exception(type(exc), exc, exc.__traceback__)
            ][-15:]

            fail_replay: dict[str, Any] = {
                "tool_id": spec.manifest.id,
                "tool_version": spec.manifest.version,
                "surface": context.surface,
                "input": redacted_input,
            }
            if redacted_settings:
                fail_replay["settings"] = redacted_settings
                fail_replay["settings_sha256"] = settings_sha256
            else:
                fail_replay["settings_overrides"] = redacted_overrides
                if settings_file is not None:
                    fail_replay["settings_file"] = str(settings_file)

            error_summary: dict[str, Any] = redact_secrets(
                {"error": str(exc)}, self.sensitive_substrings
            )
            blobs_dir = ws_root / ".nuklain" / "blobs"
            logged_fail_input = _offload_summary_dict(redacted_input, blobs_dir)
            logged_error_summary = _offload_summary_dict(error_summary, blobs_dir)
            logged_fail_replay = _offload_summary_dict(fail_replay, blobs_dir)
            fail_record = ExecutionLogRecord(
                run_id=run_id,
                parent_run_id=context.parent_run_id,
                timestamp_utc=timestamp_utc,
                surface=context.surface,
                tool_id=spec.manifest.id,
                tool_version=spec.manifest.version,
                status=status,
                duration_ms=duration_ms,
                peak_rss_mb=_current_peak_rss_mb(),
                input_summary=logged_fail_input,
                effective_settings=redacted_settings or redacted_overrides,
                settings_sha256=settings_sha256,
                output_summary=logged_error_summary,
                error_code=error_code,
                traceback_frames=frames,
                replay_spec=logged_fail_replay,
            )
            self.log_store.append(fail_record)
            self.last_run_id = run_id
            raise

    def replay(
        self,
        run_id: str,
        *,
        registry: ToolRegistry | None = None,
        surface: SurfaceType = "python",
        workspace_root: Path | None = None,
    ) -> ActionResult[Any]:
        """Re-execute a previously recorded run deterministically from its `replay_spec`."""
        record = self.log_store.get_run(run_id)
        if record is None:
            raise KeyError(f"Unknown execution run_id: `{run_id}`")

        ws = (workspace_root or self.workspace_root).resolve()
        ws_blobs = ws / ".nuklain" / "blobs"
        fallback_blobs = self.workspace_root.resolve() / ".nuklain" / "blobs"
        blobs_dir = ws_blobs if ws_blobs.is_dir() or not fallback_blobs.is_dir() else fallback_blobs

        raw_replay_src = record.replay_spec or {}
        try:
            hydrated_replay = _rehydrate_blobs(raw_replay_src, blobs_dir)
        except FileNotFoundError:
            if blobs_dir != fallback_blobs and fallback_blobs.is_dir():
                blobs_dir = fallback_blobs
                hydrated_replay = _rehydrate_blobs(raw_replay_src, blobs_dir)
            else:
                raise
        replay_spec = dict(hydrated_replay) if isinstance(hydrated_replay, Mapping) else {}
        target_tool = str(replay_spec.get("tool_id") or record.tool_id)
        if "input" in replay_spec:
            raw_inp = replay_spec["input"]
        else:
            raw_inp = _rehydrate_blobs(record.input_summary, blobs_dir)
        if not isinstance(raw_inp, Mapping):
            raw_inp = {}

        raw_settings = replay_spec.get("settings")
        if raw_settings is None:
            raw_settings = replay_spec.get("settings_overrides", record.effective_settings)
        settings_overrides = dict(raw_settings) if isinstance(raw_settings, Mapping) else None

        settings_file_val = replay_spec.get("settings_file")
        settings_file = Path(settings_file_val) if isinstance(settings_file_val, str) else None

        ctx = ActionContext(
            workspace_root=ws,
            surface=surface,
            parent_run_id=run_id,
        )
        return self.run_tool(
            target_tool,
            raw_inp,
            settings_overrides=settings_overrides,
            settings_file=settings_file,
            ctx=ctx,
            registry=registry,
        )


def run_tool(
    tool_id: str,
    inp: BaseModel | Mapping[str, Any],
    *,
    settings_overrides: Mapping[str, Any] | None = None,
    settings_file: Path | None = None,
    ctx: ActionContext | None = None,
    registry: ToolRegistry | None = None,
    recorder: ExecutionRecorder | None = None,
    workspace_config: Mapping[str, Any] | None = None,
) -> ActionResult[Any]:
    """Execute a registered `ActionSpec` with 4-layer settings resolution and log recording."""
    ws = ctx.workspace_root if ctx is not None else Path(".")
    active_recorder = recorder or ExecutionRecorder(workspace_root=ws, registry=registry)
    return active_recorder.run_tool(
        tool_id,
        inp,
        settings_overrides=settings_overrides,
        settings_file=settings_file,
        ctx=ctx,
        registry=registry,
        workspace_config=workspace_config,
    )
