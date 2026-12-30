"""Execution log query, summary statistics, and deterministic replay handler (`logs`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import importlib
from pathlib import Path
from typing import Any

from nuklain.registry.loader import load_manifest
from nuklain.registry.recorder import (
    ExecutionRecorder,
    _FallbackJsonlLogStore,
    resolve_log_store,
)
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.storage.protocols import LogStore
from nuklain.tools.logs.schema import LogsInput, LogsOutput, LogsSettings

_TOOL_DIR = Path(__file__).resolve().parent


def _open_store(settings: LogsSettings, ctx: ActionContext) -> LogStore:
    if settings.log_path:
        target = Path(settings.log_path)
        if target.suffix.lower() in {".sqlite", ".db"}:
            try:
                mod = importlib.import_module("nuklain.storage.sqlite_logs")
                cls = getattr(mod, "SQLiteLogStore", None)
                if cls is not None:
                    store = cls(target)
                    if isinstance(store, LogStore):
                        return store
            except ImportError:
                pass
        else:
            try:
                mod = importlib.import_module("nuklain.storage.jsonl_logs")
                cls = getattr(mod, "JsonlLogStore", None)
                if cls is not None:
                    store = cls(target)
                    if isinstance(store, LogStore):
                        return store
            except ImportError:
                pass
            return _FallbackJsonlLogStore(target)

    backend = None if settings.backend == "auto" else settings.backend
    return resolve_log_store(ctx.workspace_root, backend=backend)


def execute(inp: LogsInput, settings: LogsSettings, ctx: ActionContext) -> LogsOutput:
    """Query, summarize, inspect, or deterministically replay recorded tool runs."""
    store = _open_store(settings, ctx)

    if inp.action == "tail":
        if inp.errors_only and inp.status is None:
            pool = store.query(tool_id=inp.tool_id, status=None, limit=max(inp.limit * 10, 500))
            rows = [r for r in pool if r.status != "ok"][: inp.limit]
        else:
            rows = list(store.query(tool_id=inp.tool_id, status=inp.status, limit=inp.limit))
        records = [r.model_dump(mode="json") for r in rows]
        return LogsOutput(action="tail", records=records, total_count=len(records))

    if inp.action == "stats":
        stats = store.stats_by_tool()
        total = sum(int(entry.get("count", 0)) for entry in stats.values())
        return LogsOutput(action="stats", stats=stats, total_count=total)

    if inp.action == "show":
        if not inp.run_id:
            raise ValueError("`run_id` is required when `action='show'`.")
        found = store.get_run(inp.run_id)
        if found is None:
            raise KeyError(f"Execution run `{inp.run_id}` not found.")
        return LogsOutput(
            action="show",
            records=[found.model_dump(mode="json")],
            total_count=1,
        )

    # action == "replay"
    if not inp.run_id:
        raise ValueError("`run_id` is required when `action='replay'`.")
    found = store.get_run(inp.run_id)
    if found is None:
        raise KeyError(f"Execution run `{inp.run_id}` not found.")
    if found.tool_id == "logs" and found.input_summary.get("action") == "replay":
        raise ValueError("Refusing recursive replay of a `logs replay` invocation.")

    recorder = ExecutionRecorder(log_store=store, workspace_root=ctx.workspace_root)
    res = recorder.replay(
        inp.run_id,
        surface=ctx.surface,
        workspace_root=ctx.workspace_root,
    )
    replayed_dict: dict[str, Any] = res.model_dump(mode="json")
    return LogsOutput(
        action="replay",
        records=[found.model_dump(mode="json")],
        replayed_result=replayed_dict,
        total_count=1,
    )


SPEC: ActionSpec[LogsInput, LogsSettings, LogsOutput] = ActionSpec(
    manifest=load_manifest(_TOOL_DIR / "manifest.toml"),
    input_model=LogsInput,
    settings_model=LogsSettings,
    output_model=LogsOutput,
    execute_fn=execute,
    readme_path=_TOOL_DIR / "README.md",
)
