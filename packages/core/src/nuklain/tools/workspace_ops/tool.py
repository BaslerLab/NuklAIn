"""Execution handler and ActionSpec registration for `workspace_ops`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import importlib
import inspect
import os
import subprocess
from collections.abc import Mapping
from pathlib import Path
from typing import Any

from nuklain.registry.loader import load_manifest
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.tools.workspace_ops.schema import (
    WorkspaceOpsInput,
    WorkspaceOpsOutput,
    WorkspaceOpsSettings,
)

_TOOL_DIR = Path(__file__).resolve().parent

_PROTECTED_PREFIXES: tuple[str, ...] = (
    "examples",
    ".git",
    "configs/llm_profiles.toml",
)


def _is_protected_relpath(rel_posix: str) -> bool:
    """Return True if a workspace-relative POSIX path touches a protected target."""
    norm = rel_posix.strip().replace("\\", "/")
    while norm.startswith("./"):
        norm = norm[2:]
    norm = norm.lstrip("/").lower()
    if not norm:
        return False
    parts = [p for p in norm.split("/") if p]
    if any(p in {"examples", ".git"} for p in parts):
        return True
    if len(parts) >= 2 and parts[0] == ".nuklain" and parts[1] == "blobs":
        return True
    if norm == "configs/llm_profiles.toml" or norm.startswith("configs/llm_profiles.toml/"):
        return True
    return False


def _resolve_safe_workspace_path(workspace_root: Path, raw_path: str) -> tuple[Path, str]:
    """Resolve `raw_path` strictly inside `workspace_root`, rejecting escapes and protected paths."""
    if not raw_path or "\x00" in raw_path:
        raise ValueError("Invalid workspace path.")

    ws_resolved = workspace_root.resolve()
    candidate_input = Path(raw_path)
    if candidate_input.is_absolute():
        if ".." in candidate_input.parts:
            raise PermissionError(f"Parent-directory traversal (`..`) is forbidden: `{raw_path}`.")
        resolved_abs = candidate_input.resolve()
        try:
            rel_abs = resolved_abs.relative_to(ws_resolved)
        except ValueError as exc:
            raise PermissionError(
                f"Absolute path outside workspace contract is forbidden: `{raw_path}`."
            ) from exc
        rel_posix_abs = rel_abs.as_posix() or "."
        if _is_protected_relpath(rel_posix_abs):
            raise PermissionError(f"Access to protected path `{rel_posix_abs}` is strictly forbidden.")
        return resolved_abs, rel_posix_abs
    # Reject `..` lexical segments immediately as defense-in-depth before resolution.
    if ".." in candidate_input.parts:
        raise PermissionError(f"Parent-directory traversal (`..`) is forbidden: `{raw_path}`.")

    raw_norm = raw_path.replace("\\", "/").strip()
    if _is_protected_relpath(raw_norm):
        raise PermissionError(f"Access to protected path `{raw_path}` is strictly forbidden.")

    resolved = (ws_resolved / candidate_input).resolve()
    try:
        rel = resolved.relative_to(ws_resolved)
    except ValueError as exc:
        raise PermissionError(
            f"Path `{raw_path}` escapes workspace root via symlink or relative resolution."
        ) from exc

    rel_posix = rel.as_posix()
    if _is_protected_relpath(rel_posix):
        raise PermissionError(f"Access to protected path `{rel_posix}` is strictly forbidden.")

    return resolved, rel_posix


def _assert_safe_argv(argv: list[str]) -> None:
    """Validate non-empty `argv` and reject protected path or escape tokens."""
    if not argv or not all(isinstance(tok, str) and tok.strip() for tok in argv):
        raise ValueError("`argv` must be a non-empty list of non-empty command tokens.")
    for tok in argv:
        low = tok.replace("\\", "/").lower()
        if (
            _is_protected_relpath(tok)
            or "llm_profiles.toml" in low
            or "/.git" in low
            or low == ".git"
            or low.startswith(".git/")
            or "/examples" in low
            or low == "examples"
            or low.startswith("examples/")
        ):
            raise PermissionError(f"Command argument references protected path: `{tok}`.")
        if ".." in Path(tok).parts:
            raise PermissionError(f"Parent traversal (`..`) in command argument is forbidden: `{tok}`.")


def _serialize(value: Any) -> Any:
    """Convert models, Paths, and mappings into plain JSON-compatible structures."""
    if hasattr(value, "model_dump"):
        return value.model_dump(mode="json")
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, Mapping):
        return {str(k): _serialize(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_serialize(v) for v in value]
    return value


def _open_sandbox(workspace_root: Path) -> Any | None:
    """Lazily instantiate `nuklain.sandbox.WorkspaceSandbox` when available."""
    try:
        mod = importlib.import_module("nuklain.sandbox")
    except ImportError:
        return None
    cls = getattr(mod, "WorkspaceSandbox", None)
    if cls is None:
        return None
    sig = inspect.signature(cls)
    kwargs: dict[str, Any] = {}
    for key in ("workspace_root", "root", "repo_root"):
        if key in sig.parameters:
            kwargs[key] = workspace_root
            break
    return cls(**kwargs)


def _open_journal(workspace_root: Path) -> Any | None:
    """Lazily instantiate `nuklain.journal.ChangeJournal` when available."""
    try:
        mod = importlib.import_module("nuklain.journal")
    except ImportError:
        return None
    cls = getattr(mod, "ChangeJournal", None)
    if cls is None:
        return None
    sig = inspect.signature(cls)
    kwargs: dict[str, Any] = {}
    for key in ("workspace_root", "root", "repo_root"):
        if key in sig.parameters:
            kwargs[key] = workspace_root
            break
    return cls(**kwargs)


def _call_adaptive(fn: Any, *args: Any, **candidates: Any) -> Any:
    sig = inspect.signature(fn)
    params = sig.parameters
    accepts_kwargs = any(p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values())
    kwargs = (
        {k: v for k, v in candidates.items() if v is not None}
        if accepts_kwargs
        else {k: v for k, v in candidates.items() if k in params and v is not None}
    )
    return fn(*args, **kwargs)


def _sandbox_backend_label(sandbox: Any) -> str:
    """Resolve sandbox backend label across real `WorkspaceSandbox` and test doubles."""
    explicit = getattr(sandbox, "backend_name", None) or getattr(sandbox, "backend", None)
    if explicit:
        return str(explicit)
    probe = getattr(sandbox, "probe_bwrap", None)
    if callable(probe):
        try:
            ok, _ = probe()
            return "bwrap" if ok else "confined_fallback"
        except Exception:
            return "confined_fallback"
    return "sandbox"


def _record_journal_mutation(
    journal: Any | None,
    *,
    action: str,
    summary: str,
    rel_path: str | None = None,
    before_text: str | None = None,
    after_text: str | None = None,
    command: list[str] | None = None,
) -> str | None:
    """Best-effort recording of a workspace write or command in `ChangeJournal`."""
    if journal is None:
        return None

    for method_name in ("record_file_write", "log_write"):
        fn = getattr(journal, method_name, None)
        if callable(fn) and rel_path is not None:
            try:
                res = _call_adaptive(
                    fn,
                    path=rel_path,
                    before=before_text,
                    after=after_text,
                    actor="fred",
                    summary=summary,
                )
                return _extract_tx_id(res)
            except Exception:
                pass

    begin_fn = getattr(journal, "begin_transaction", None) or getattr(journal, "begin", None)
    commit_fn = getattr(journal, "commit_transaction", None) or getattr(journal, "commit", None)
    if callable(begin_fn):
        try:
            tx = _call_adaptive(begin_fn, actor="fred", summary=summary)
            tx_id = _extract_tx_id(tx)
            if rel_path is not None and tx_id is not None:
                rec_bytes_fn = getattr(journal, "record_file_change", None)
                if callable(rec_bytes_fn):
                    rec_bytes_fn(
                        tx_id,
                        rel_path,
                        before_text.encode("utf-8") if before_text is not None else None,
                        after_text.encode("utf-8") if after_text is not None else None,
                    )
                else:
                    rec_fn = getattr(journal, "record_file", None) or getattr(journal, "add_file", None)
                    if callable(rec_fn):
                        _call_adaptive(
                            rec_fn,
                            tx_id=tx_id,
                            path=rel_path,
                            before=before_text,
                            after=after_text,
                        )
            if command is not None and tx_id is not None:
                cmd_fn = getattr(journal, "record_command", None)
                if callable(cmd_fn):
                    _call_adaptive(cmd_fn, tx_id=tx_id, argv=command)
            if callable(commit_fn) and tx_id is not None:
                _call_adaptive(commit_fn, tx_id=tx_id)
            return tx_id
        except Exception:
            return None

    append_fn = getattr(journal, "append", None) or getattr(journal, "record", None)
    if callable(append_fn):
        try:
            res = _call_adaptive(
                append_fn,
                actor="fred",
                action=action,
                summary=summary,
                path=rel_path,
                before=before_text,
                after=after_text,
                argv=command,
            )
            return _extract_tx_id(res)
        except Exception:
            return None

    return None


def _extract_tx_id(obj: Any) -> str | None:
    if isinstance(obj, str) and obj:
        return obj
    if isinstance(obj, Mapping):
        val = obj.get("tx_id") or obj.get("id")
        return str(val) if val else None
    val = getattr(obj, "tx_id", None) or getattr(obj, "id", None)
    return str(val) if val else None


def execute(
    inp: WorkspaceOpsInput, settings: WorkspaceOpsSettings, ctx: ActionContext
) -> WorkspaceOpsOutput:
    """Execute sandboxed workspace file, command, and `ChangeJournal` operations."""
    ws_root = ctx.workspace_root.resolve()
    sandbox = _open_sandbox(ws_root)
    journal = _open_journal(ws_root)
    warnings: list[str] = []

    if inp.action == "list_files":
        rel_dir = inp.path or "."
        if rel_dir != ".":
            target_dir, rel_posix = _resolve_safe_workspace_path(ws_root, rel_dir)
        else:
            target_dir, rel_posix = ws_root, "."

        if sandbox is not None and callable(getattr(sandbox, "list_files", None)):
            raw_files = _call_adaptive(sandbox.list_files, rel_posix, limit=inp.limit)
            files = [
                str(f)
                for f in (raw_files or [])
                if not _is_protected_relpath(str(f))
            ][: inp.limit]
            backend = str(getattr(sandbox, "backend_name", getattr(sandbox, "backend", "sandbox")))
            return WorkspaceOpsOutput(
                status="ok",
                action="list_files",
                path=rel_posix,
                files=files,
                sandbox_backend=backend,
                summary=f"Listed {len(files)} workspace file(s) under `{rel_posix}`.",
            )

        collected: list[str] = []
        if target_dir.is_dir():
            for dirpath, dirnames, filenames in os.walk(target_dir):
                dirnames[:] = sorted(
                    d
                    for d in dirnames
                    if d.lower() not in {".git", "examples", "__pycache__", ".pytest_cache", ".mypy_cache"}
                )
                base = Path(dirpath)
                for name in sorted(filenames):
                    rel_item = (base / name).resolve().relative_to(ws_root).as_posix()
                    if not _is_protected_relpath(rel_item):
                        collected.append(rel_item)
                        if len(collected) >= inp.limit:
                            break
                if len(collected) >= inp.limit:
                    break
        return WorkspaceOpsOutput(
            status="ok",
            action="list_files",
            path=rel_posix,
            files=collected,
            sandbox_backend="confined_fallback",
            summary=f"Listed {len(collected)} workspace file(s) under `{rel_posix}`.",
        )

    if inp.action == "read_file":
        if not inp.path:
            raise ValueError("`path` is required when `action='read_file'`.")
        resolved, rel_posix = _resolve_safe_workspace_path(ws_root, inp.path)
        read_scoped = getattr(sandbox, "read_text_scoped", None) if sandbox is not None else None
        if callable(read_scoped):
            text = str(read_scoped(rel_posix))
            raw_bytes = text.encode("utf-8")
            if len(raw_bytes) > settings.max_read_bytes:
                text = raw_bytes[: settings.max_read_bytes].decode("utf-8", errors="replace")
                warnings.append(f"Truncated `{rel_posix}` to {settings.max_read_bytes} bytes.")
            backend = _sandbox_backend_label(sandbox)
            return WorkspaceOpsOutput(
                status="warning" if warnings else "ok",
                action="read_file",
                path=rel_posix,
                content=text,
                sandbox_backend=backend,
                summary=f"Read `{rel_posix}` ({len(text)} chars).",
                warnings=warnings,
            )

        if sandbox is not None and callable(getattr(sandbox, "read_file", None)):
            content = str(_call_adaptive(sandbox.read_file, rel_posix, max_bytes=settings.max_read_bytes))
            backend = _sandbox_backend_label(sandbox)
            return WorkspaceOpsOutput(
                status="ok",
                action="read_file",
                path=rel_posix,
                content=content,
                sandbox_backend=backend,
                summary=f"Read `{rel_posix}` ({len(content)} chars).",
            )

        if not resolved.is_file():
            raise FileNotFoundError(f"Workspace file not found: `{rel_posix}`.")
        raw_bytes = resolved.read_bytes()
        truncated = len(raw_bytes) > settings.max_read_bytes
        if truncated:
            raw_bytes = raw_bytes[: settings.max_read_bytes]
            warnings.append(f"Truncated `{rel_posix}` to {settings.max_read_bytes} bytes.")
        text = raw_bytes.decode("utf-8", errors="replace")
        return WorkspaceOpsOutput(
            status="warning" if warnings else "ok",
            action="read_file",
            path=rel_posix,
            content=text,
            sandbox_backend="confined_fallback",
            summary=f"Read `{rel_posix}` ({len(text)} chars).",
            warnings=warnings,
        )

    if inp.action == "write_file":
        if not inp.path:
            raise ValueError("`path` is required when `action='write_file'`.")
        if inp.content is None:
            raise ValueError("`content` is required when `action='write_file'`.")
        resolved, rel_posix = _resolve_safe_workspace_path(ws_root, inp.path)
        before_text = resolved.read_text(encoding="utf-8", errors="replace") if resolved.is_file() else None
        summary_text = inp.summary or f"Fred wrote `{rel_posix}`"

        backend = "confined_fallback"
        write_scoped = getattr(sandbox, "write_text_scoped", None) if sandbox is not None else None
        if callable(write_scoped):
            _, tx_id = write_scoped(
                rel_posix,
                inp.content,
                journal=journal,
                actor="fred",
                summary=summary_text,
            )
            backend = _sandbox_backend_label(sandbox)
        elif sandbox is not None and callable(getattr(sandbox, "write_file", None)):
            _call_adaptive(sandbox.write_file, rel_posix, inp.content)
            backend = _sandbox_backend_label(sandbox)
            tx_id = _record_journal_mutation(
                journal,
                action="write_file",
                summary=summary_text,
                rel_path=rel_posix,
                before_text=before_text,
                after_text=inp.content,
            )
        else:
            resolved.parent.mkdir(parents=True, exist_ok=True)
            resolved.write_text(inp.content, encoding="utf-8")
            tx_id = _record_journal_mutation(
                journal,
                action="write_file",
                summary=summary_text,
                rel_path=rel_posix,
                before_text=before_text,
                after_text=inp.content,
            )

        return WorkspaceOpsOutput(
            status="ok",
            action="write_file",
            path=rel_posix,
            tx_id=tx_id,
            sandbox_backend=backend,
            summary=f"Wrote `{rel_posix}` ({len(inp.content)} chars).",
        )

    if inp.action == "run_command":
        if not inp.argv:
            raise ValueError("`argv` is required when `action='run_command'`.")
        _assert_safe_argv(inp.argv)

        if sandbox is not None:
            run_fn = getattr(sandbox, "run_command", None) or getattr(sandbox, "run", None)
            if callable(run_fn):
                raw_cmd = _call_adaptive(
                    run_fn,
                    inp.argv,
                    timeout_s=settings.timeout_sec,
                    timeout_sec=settings.timeout_sec,
                    journal=journal,
                    actor="fred",
                )
                cmd_dict = _serialize(raw_cmd)
                if not isinstance(cmd_dict, dict):
                    cmd_dict = {"result": cmd_dict}
                backend = str(
                    cmd_dict.get("mode")
                    or cmd_dict.get("backend")
                    or _sandbox_backend_label(sandbox)
                )
                if "tx_id" in cmd_dict:
                    raw_tx = cmd_dict.get("tx_id")
                    cmd_tx_id: str | None = str(raw_tx) if raw_tx else None
                else:
                    cmd_tx_id = _record_journal_mutation(
                        journal,
                        action="run_command",
                        summary=inp.summary or f"Fred ran `{inp.argv[0]}`",
                        command=list(inp.argv),
                    )
                returncode = int(cmd_dict.get("returncode", 0))
                if returncode != 0:
                    warnings.append(f"Command exited with non-zero status {returncode}.")
                return WorkspaceOpsOutput(
                    status="warning" if warnings else "ok",
                    action="run_command",
                    command_result=cmd_dict,
                    tx_id=cmd_tx_id,
                    sandbox_backend=backend,
                    summary=f"Executed `{inp.argv[0]}` (exit={returncode}) via `{backend}`.",
                    warnings=warnings,
                )

        completed = subprocess.run(
            list(inp.argv),
            cwd=str(ws_root),
            capture_output=True,
            text=True,
            timeout=settings.timeout_sec,
            shell=False,
            check=False,
        )
        warnings.append("`nuklain.sandbox` unavailable; executed confined non-shell fallback in workspace_root.")
        if completed.returncode != 0:
            warnings.append(f"Command exited with non-zero status {completed.returncode}.")
        cmd_dict = {
            "argv": list(inp.argv),
            "returncode": completed.returncode,
            "stdout": completed.stdout,
            "stderr": completed.stderr,
            "backend": "confined_fallback",
        }
        tx_id = _record_journal_mutation(
            journal,
            action="run_command",
            summary=inp.summary or f"Fred ran `{inp.argv[0]}`",
            command=list(inp.argv),
        )
        return WorkspaceOpsOutput(
            status="warning",
            action="run_command",
            command_result=cmd_dict,
            tx_id=tx_id,
            sandbox_backend="confined_fallback",
            summary=f"Executed `{inp.argv[0]}` (exit={completed.returncode}) via confined_fallback.",
            warnings=warnings,
        )

    if inp.action == "journal_list":
        if journal is None:
            return WorkspaceOpsOutput(
                status="warning",
                action="journal_list",
                transactions=[],
                summary="`nuklain.journal.ChangeJournal` is not installed yet.",
                warnings=["`nuklain.journal` could not be imported."],
            )
        list_fn = (
            getattr(journal, "list_transactions", None)
            or getattr(journal, "list_entries", None)
            or getattr(journal, "list", None)
            or getattr(journal, "history", None)
        )
        if not callable(list_fn):
            raise RuntimeError("`ChangeJournal` does not expose a listing method.")
        raw_items = _call_adaptive(list_fn, limit=inp.limit)
        txs = [_serialize(item) for item in (raw_items or [])]
        normalized = [t if isinstance(t, dict) else {"tx_id": str(t)} for t in txs]
        return WorkspaceOpsOutput(
            status="ok",
            action="journal_list",
            transactions=normalized,
            summary=f"Retrieved {len(normalized)} ChangeJournal transaction(s).",
        )

    # inp.action == "journal_undo"
    if journal is None:
        return WorkspaceOpsOutput(
            status="warning",
            action="journal_undo",
            tx_id=inp.tx_id,
            summary="`nuklain.journal.ChangeJournal` is not installed yet.",
            warnings=["`nuklain.journal` could not be imported."],
        )
    undo_fn = (
        getattr(journal, "revert", None)
        or getattr(journal, "undo", None)
        or getattr(journal, "rollback", None)
    )
    if not callable(undo_fn):
        raise RuntimeError("`ChangeJournal` does not expose `revert` or `undo`.")

    sig_undo = inspect.signature(undo_fn)
    target_tx_id = inp.tx_id
    if target_tx_id is None:
        tx_param = sig_undo.parameters.get("tx_id")
        if tx_param is not None and tx_param.default is inspect.Parameter.empty:
            list_fn = (
                getattr(journal, "list_entries", None)
                or getattr(journal, "list_transactions", None)
                or getattr(journal, "list", None)
            )
            if callable(list_fn):
                entries = _call_adaptive(list_fn, limit=50, include_reverted=False)
                for item in entries or []:
                    ser = _serialize(item)
                    if isinstance(ser, dict) and ser.get("status", "committed") != "reverted":
                        cand = _extract_tx_id(item) or _extract_tx_id(ser)
                        if cand:
                            target_tx_id = cand
                            break
            if target_tx_id is None:
                raise ValueError("No committed journal transactions available to undo.")

    if target_tx_id and "tx_id" in sig_undo.parameters:
        undone = undo_fn(tx_id=target_tx_id)
    elif target_tx_id and len(sig_undo.parameters) >= 1:
        undone = undo_fn(target_tx_id)
    else:
        undone = _call_adaptive(undo_fn, tx_id=target_tx_id)
    undone_ser = _serialize(undone)
    restored_id = _extract_tx_id(undone) or target_tx_id
    tx_list = (
        [undone_ser]
        if isinstance(undone_ser, dict)
        else (undone_ser if isinstance(undone_ser, list) else [])
    )
    return WorkspaceOpsOutput(
        status="ok",
        action="journal_undo",
        tx_id=restored_id,
        transactions=[t for t in tx_list if isinstance(t, dict)],
        summary=f"Reverted ChangeJournal state ({restored_id or 'latest'}).",
    )


SPEC: ActionSpec[WorkspaceOpsInput, WorkspaceOpsSettings, WorkspaceOpsOutput] = ActionSpec(
    manifest=load_manifest(_TOOL_DIR / "manifest.toml"),
    input_model=WorkspaceOpsInput,
    settings_model=WorkspaceOpsSettings,
    output_model=WorkspaceOpsOutput,
    execute_fn=execute,
    readme_path=_TOOL_DIR / "README.md",
)
