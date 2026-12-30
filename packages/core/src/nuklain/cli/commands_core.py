"""Core non-tool CLI subcommands (`inspect`, `history`, `logs`, `docs`, `plugin`, `fred`, `campaign`, `blast`, `mcp`, `ui`, `daemon`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import asyncio
import importlib
import json
import sys
import threading
import urllib.error
import urllib.request
import webbrowser
from pathlib import Path
from typing import Annotated, Any, Literal

import typer

from nuklain import ATTRIBUTION, __version__
from nuklain.agent.fred import (
    AssistantDoneEvent,
    FredAgent,
    JournalTxEvent,
    ReasoningDeltaEvent,
    ThinkingDeltaEvent,
    ToolCallFinishedEvent,
    ToolCallStartedEvent,
    UICommandEvent,
    UISettingsUpdatedEvent,
    WorkspaceContext,
    hydrate_workspace_context,
)
from nuklain.cli.auto_typer import mount_tool_command
from nuklain.config import canonical_json_dumps
from nuklain.daemon.net import bind_available_localhost_socket, probe_workspace_daemon
from nuklain.daemon.server import (
    create_daemon_app,
    remove_daemon_session_file,
    write_daemon_session_file,
)
from nuklain.daemon.ui_assets import ensure_ui_dist
from nuklain.io.nkl_json import load_nkl, save_nkl
from nuklain.mcp.server import create_mcp_server, discover_daemon_connection
from nuklain.model.sequence import SequenceRecord
from nuklain.registry.loader import ToolNotFoundError, ToolRegistry, validate_tool_dir
from nuklain.registry.recorder import ExecutionRecorder, resolve_log_store
from nuklain.registry.spec import ActionContext
from nuklain.storage.protocols import RunStatus
from nuklain.tools.logs.schema import LogsInput, LogsSettings
from nuklain.tools.logs.tool import execute as logs_execute

RESERVED_CLI_NAMES: frozenset[str] = frozenset(
    {
        "about",
        "inspect",
        "history",
        "logs",
        "docs",
        "plugin",
        "wizard",
        "journal",
        "agent",
        "fred",
        "campaign",
        "blast",
        "mcp",
        "ui",
        "daemon",
    }
)


def _load_sequence_any(path: Path) -> SequenceRecord:
    """Load sequence via `io.dispatch` when available or `.nkl`/FASTA fallback."""
    try:
        dispatch_mod = importlib.import_module("nuklain.io.dispatch")
        loader = getattr(dispatch_mod, "load_sequence", None)
        if callable(loader):
            loaded = loader(path)
            if isinstance(loaded, SequenceRecord):
                return loaded
    except ImportError:
        pass

    lower = path.name.lower()
    if lower.endswith((".nkl", ".nkl.gz")):
        return load_nkl(path)

    lines = path.read_text(encoding="utf-8").splitlines()
    header = path.stem
    seq_parts: list[str] = []
    for line in lines:
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith(">"):
            header = stripped[1:].strip().split()[0] or header
        else:
            seq_parts.append(stripped)
    return SequenceRecord.from_sequence("".join(seq_parts), id=header, topology="linear")


def _save_sequence_any(record: SequenceRecord, path: Path) -> Path:
    """Save sequence via `io.dispatch` when available or `.nkl` fallback."""
    try:
        dispatch_mod = importlib.import_module("nuklain.io.dispatch")
        saver = getattr(dispatch_mod, "save_sequence", None)
        if callable(saver):
            out = saver(record, path)
            return Path(out)
    except ImportError:
        pass
    return save_nkl(record, path)


def _hydrate_history_if_needed(record: SequenceRecord, workspace_root: Path) -> SequenceRecord:
    """Re-hydrate history from `HistoryStore` when available and inline history is absent."""
    if record.history or not record.head_op:
        return record
    try:
        factory_mod = importlib.import_module("nuklain.storage.factory")
        create_fn = getattr(factory_mod, "create_history_store", None)
        if callable(create_fn):
            store = create_fn(workspace_root=workspace_root)
            loaded = store.load_record(record.id, embed_history=True)
            if isinstance(loaded, SequenceRecord):
                return loaded
    except Exception:
        pass
    return record


def register_core_commands(app: typer.Typer, registry: ToolRegistry) -> None:
    """Attach core operational commands and sub-apps onto the root Typer app."""

    @app.command("about")
    def about() -> None:
        """Display project version and mandatory NuklAIn attribution metadata."""
        typer.echo(f"NuklAIn {__version__}")
        typer.echo(ATTRIBUTION)

    @app.command("inspect")
    def inspect_cmd(
        path: Annotated[
            Path,
            typer.Argument(help="Sequence file path (`.nkl`, `.dna`, `.gb`, `.fa`, etc.)."),
        ],
        json_out: Annotated[
            bool,
            typer.Option("--json", help="Emit canonical JSON summary."),
        ] = False,
    ) -> None:
        """Inspect sequence metadata, length, SHA-256 checksum, annotations, and history head."""
        if not path.exists():
            typer.echo(f"File not found: {path}", err=True)
            raise typer.Exit(code=1)
        try:
            rec = _load_sequence_any(path)
        except Exception as exc:
            typer.echo(f"Failed to read `{path}`: {exc}", err=True)
            raise typer.Exit(code=1) from exc

        summary: dict[str, Any] = {
            "id": rec.id,
            "name": rec.name,
            "molecule": rec.molecule,
            "topology": rec.topology,
            "length": rec.current.length,
            "sha256": rec.current.sha256,
            "head_op": rec.head_op,
            "features_count": len(rec.current.features),
            "primers_count": len(rec.current.primers),
            "structures_3d_count": len(rec.current.structures_3d),
            "history_count": len(rec.history),
            "ancestors_count": len(rec.ancestors),
        }
        if json_out:
            typer.echo(canonical_json_dumps(summary))
        else:
            typer.echo(
                f"{rec.id} ({rec.molecule}, {rec.topology}, {rec.current.length} bp) "
                f"sha256={rec.current.sha256}"
            )
            typer.echo(
                f"features={len(rec.current.features)} primers={len(rec.current.primers)} "
                f"history={len(rec.history)} head_op={rec.head_op}"
            )

    @app.command("history")
    def history_cmd(
        path: Annotated[
            Path,
            typer.Argument(help="Sequence file (`.nkl`, `.dna`, etc.)."),
        ],
        checkout: Annotated[
            str | None,
            typer.Option("--checkout", help="Target `op` ID to restore."),
        ] = None,
        out: Annotated[
            Path | None,
            typer.Option("--out", help="Output path when checking out a state."),
        ] = None,
        diff_from: Annotated[
            str | None,
            typer.Option("--diff-from", help="Starting `op` ID for diff."),
        ] = None,
        diff_to: Annotated[
            str | None,
            typer.Option("--diff-to", help="Ending `op` ID for diff."),
        ] = None,
        pedigree: Annotated[
            bool,
            typer.Option("--pedigree", help="Emit construct pedigree graph and provenance spans."),
        ] = False,
        protocol: Annotated[
            bool,
            typer.Option("--protocol", help="Generate deterministic wet-lab cloning protocol & Materials & Methods."),
        ] = False,
        fmt: Annotated[
            Literal["md", "html", "json"],
            typer.Option("--format", help="Output format for `--protocol` (`md`, `html`, or `json`)."),
        ] = "md",
        workspace: Annotated[
            Path | None,
            typer.Option("--workspace", help="Workspace root directory."),
        ] = None,
        json_out: Annotated[
            bool,
            typer.Option("--json", help="Emit canonical JSON output."),
        ] = False,
    ) -> None:
        """Inspect cloning history DAG, pedigree provenance, cloning protocol, diff, or checkout."""
        if not path.exists():
            typer.echo(f"File not found: {path}", err=True)
            raise typer.Exit(code=1)
        ws = (workspace or Path(".")).resolve()
        rec = _hydrate_history_if_needed(_load_sequence_any(path), ws)

        if pedigree:
            from nuklain.history.protocol import (
                build_construct_pedigree,
                compute_ancestor_provenance_spans,
            )

            ped = build_construct_pedigree(rec)
            spans = compute_ancestor_provenance_spans(rec)
            payload_ped = {
                "pedigree": ped.model_dump(mode="json"),
                "provenance_spans": [sp.model_dump(mode="json") for sp in spans],
            }
            if json_out:
                typer.echo(canonical_json_dumps(payload_ped))
            else:
                typer.echo(
                    f"Pedigree for `{rec.id}`: {len(ped.nodes)} node(s), {len(ped.edges)} edge(s), "
                    f"{len(spans)} provenance span(s)"
                )
                for ped_node in ped.nodes:
                    typer.echo(f"  [{ped_node.kind}] {ped_node.id}: {ped_node.label}")
            return

        if protocol:
            from nuklain.history.protocol import (
                build_cloning_protocol,
                export_cloning_protocol,
            )

            if json_out or fmt == "json":
                proto = build_cloning_protocol(rec)
                rendered = canonical_json_dumps(proto.model_dump(mode="json"))
            elif fmt == "html":
                rendered = export_cloning_protocol(rec, format="html")
            else:
                rendered = export_cloning_protocol(rec, format="markdown")
            if out is not None:
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_text(rendered, encoding="utf-8")
            typer.echo(rendered)
            return

        if checkout is not None:
            try:
                dag_mod = importlib.import_module("nuklain.history.dag")
                restored: SequenceRecord = dag_mod.checkout_state(rec, checkout)
            except Exception as exc:
                typer.echo(f"Checkout failed: {exc}", err=True)
                raise typer.Exit(code=1) from exc

            dest = out or path
            _save_sequence_any(restored, dest)
            payload = {
                "id": restored.id,
                "head_op": restored.head_op,
                "length": restored.current.length,
                "sha256": restored.current.sha256,
                "written_to": str(dest),
            }
            typer.echo(
                canonical_json_dumps(payload)
                if json_out
                else f"Checked out `{checkout}` -> {dest} ({restored.current.length} bp)"
            )
            return

        if diff_from is not None and diff_to is not None:
            try:
                dag_mod = importlib.import_module("nuklain.history.dag")
                diff_obj = dag_mod.diff_ops(rec, diff_from, diff_to)
                diff_dict = (
                    diff_obj.model_dump(mode="json")
                    if hasattr(diff_obj, "model_dump")
                    else dict(diff_obj)
                )
            except Exception as exc:
                typer.echo(f"Diff failed: {exc}", err=True)
                raise typer.Exit(code=1) from exc
            typer.echo(
                canonical_json_dumps(diff_dict)
                if json_out
                else json.dumps(diff_dict, indent=2, sort_keys=True)
            )
            return

        nodes = [node.model_dump(mode="json") for node in rec.history]
        if json_out:
            typer.echo(
                canonical_json_dumps(
                    {
                        "id": rec.id,
                        "head_op": rec.head_op,
                        "ancestors": sorted(rec.ancestors.keys()),
                        "history": nodes,
                    }
                )
            )
        else:
            typer.echo(f"{rec.id} head_op={rec.head_op} history_nodes={len(nodes)}")
            for node in rec.history:
                typer.echo(
                    f"  {node.op} tool={node.tool} actor={node.actor} parents={node.parents}"
                )

    # ------------------------------------------------------------------
    # `nkl logs` sub-app
    # ------------------------------------------------------------------
    logs_app = typer.Typer(
        name="logs",
        help="Inspect, aggregate, and replay structured execution logs.",
        epilog=ATTRIBUTION,
        no_args_is_help=True,
    )

    @logs_app.command("tail")
    def logs_tail(
        errors: Annotated[
            bool,
            typer.Option("--errors", help="Show only failed/non-ok runs."),
        ] = False,
        tool: Annotated[
            str | None,
            typer.Option("--tool", help="Filter by `tool_id`."),
        ] = None,
        status: Annotated[
            RunStatus | None,
            typer.Option("--status", help="Filter by run status."),
        ] = None,
        limit: Annotated[
            int,
            typer.Option("--limit", min=1, max=5000, help="Maximum records to display."),
        ] = 25,
        workspace: Annotated[
            Path | None,
            typer.Option("--workspace", help="Workspace root directory."),
        ] = None,
        json_out: Annotated[
            bool,
            typer.Option("--json", help="Emit canonical JSON."),
        ] = False,
    ) -> None:
        """Show recent structured execution log records."""
        ctx = ActionContext(workspace_root=(workspace or Path(".")).resolve(), surface="cli")
        out = logs_execute(
            LogsInput(
                action="tail",
                tool_id=tool,
                status=status,
                errors_only=errors,
                limit=limit,
            ),
            LogsSettings(),
            ctx,
        )
        if json_out:
            typer.echo(canonical_json_dumps(out.model_dump(mode="json")))
        else:
            for rec in out.records:
                typer.echo(
                    f"{rec['timestamp_utc']} {rec['run_id']} tool={rec['tool_id']} "
                    f"surface={rec['surface']} status={rec['status']} {rec['duration_ms']}ms"
                )

    @logs_app.command("stats")
    def logs_stats(
        by_tool: Annotated[
            bool,
            typer.Option("--by-tool/--summary", help="Group metrics per tool."),
        ] = True,
        workspace: Annotated[
            Path | None,
            typer.Option("--workspace", help="Workspace root directory."),
        ] = None,
        json_out: Annotated[
            bool,
            typer.Option("--json", help="Emit canonical JSON."),
        ] = False,
    ) -> None:
        """Display per-tool execution counts, error rates, and p50/p95 latencies."""
        _ = by_tool
        ctx = ActionContext(workspace_root=(workspace or Path(".")).resolve(), surface="cli")
        out = logs_execute(LogsInput(action="stats"), LogsSettings(), ctx)
        if json_out:
            typer.echo(canonical_json_dumps(out.model_dump(mode="json")))
        else:
            for tid, metrics in sorted(out.stats.items()):
                typer.echo(
                    f"{tid}: count={metrics['count']} errors={metrics['error_count']} "
                    f"p50={metrics['p50_ms']}ms p95={metrics['p95_ms']}ms"
                )

    @logs_app.command("show")
    def logs_show(
        run_id: Annotated[
            str,
            typer.Argument(help="Execution `run_id` to inspect."),
        ],
        workspace: Annotated[
            Path | None,
            typer.Option("--workspace", help="Workspace root directory."),
        ] = None,
        json_out: Annotated[
            bool,
            typer.Option("--json", help="Emit canonical JSON."),
        ] = False,
    ) -> None:
        """Inspect a single redacted `ExecutionLogRecord` and its `replay_spec`."""
        ctx = ActionContext(workspace_root=(workspace or Path(".")).resolve(), surface="cli")
        try:
            out = logs_execute(LogsInput(action="show", run_id=run_id), LogsSettings(), ctx)
        except Exception as exc:
            typer.echo(f"Error: {exc}", err=True)
            raise typer.Exit(code=1) from exc

        if json_out:
            typer.echo(canonical_json_dumps(out.records[0]))
        else:
            typer.echo(json.dumps(out.records[0], indent=2, sort_keys=True))

    @logs_app.command("replay")
    def logs_replay(
        run_id: Annotated[
            str,
            typer.Argument(help="Execution `run_id` to deterministically replay."),
        ],
        workspace: Annotated[
            Path | None,
            typer.Option("--workspace", help="Workspace root directory."),
        ] = None,
        json_out: Annotated[
            bool,
            typer.Option("--json", help="Emit canonical JSON."),
        ] = False,
    ) -> None:
        """Deterministically re-execute a previously recorded tool invocation."""
        ws = (workspace or Path(".")).resolve()
        store = resolve_log_store(ws)
        rec = ExecutionRecorder(log_store=store, workspace_root=ws, registry=registry)
        try:
            result = rec.replay(run_id, registry=registry, surface="cli", workspace_root=ws)
        except Exception as exc:
            if json_out:
                typer.echo(
                    canonical_json_dumps(
                        {
                            "run_id": run_id,
                            "status": "reproduced_error",
                            "error_type": type(exc).__name__,
                            "error": str(exc),
                        }
                    ),
                    err=True,
                )
            else:
                typer.echo(f"Replay error [{type(exc).__name__}]: {exc}", err=True)
            raise typer.Exit(code=1) from exc

        if json_out:
            typer.echo(canonical_json_dumps(result.model_dump(mode="json")))
        else:
            typer.echo(
                f"Replayed {run_id} -> tool={result.tool_id} status={result.status} "
                f"settings_sha256={result.settings_sha256}"
            )
            typer.echo(json.dumps(result.output.model_dump(mode="json"), indent=2, sort_keys=True))

    app.add_typer(logs_app, name="logs")

    # ------------------------------------------------------------------
    # `nkl docs`
    # ------------------------------------------------------------------
    @app.command("docs")
    def docs_cmd(
        tool_id: Annotated[
            str | None,
            typer.Argument(help="Tool or plugin ID (or omit to list all)."),
        ] = None,
        html: Annotated[
            bool,
            typer.Option("--html", help="Show path to rendered `README.html`."),
        ] = False,
        json_out: Annotated[
            bool,
            typer.Option("--json", help="Emit canonical JSON."),
        ] = False,
    ) -> None:
        """Display tool/plugin Markdown documentation and scientific citations."""
        if tool_id is None:
            listing = [
                {
                    "tool_id": entry.spec.manifest.id,
                    "cli_name": entry.spec.manifest.cli_name,
                    "source": entry.source,
                    "summary": entry.spec.manifest.summary,
                }
                for entry in registry.list_entries()
            ]
            if json_out:
                typer.echo(canonical_json_dumps({"tools": listing}))
            else:
                for row in listing:
                    typer.echo(f"{row['tool_id']} ({row['source']}): {row['summary']}")
            return

        try:
            spec = (
                registry.get(tool_id)
                if registry.has(tool_id)
                else registry.get_by_cli_name(tool_id)
            )
        except ToolNotFoundError as exc:
            typer.echo(f"Error: {exc}", err=True)
            raise typer.Exit(code=1) from exc

        tdir = registry.tool_dir(spec.manifest.id)
        if html:
            html_path = (tdir / "README.html") if tdir is not None else None
            if json_out:
                typer.echo(
                    canonical_json_dumps(
                        {
                            "tool_id": spec.manifest.id,
                            "html_path": str(html_path) if html_path else None,
                        }
                    )
                )
            else:
                typer.echo(str(html_path) if html_path else "No README.html found.")
            return

        doc_text = registry.read_docs(spec.manifest.id)
        if json_out:
            typer.echo(
                canonical_json_dumps(
                    {
                        "tool_id": spec.manifest.id,
                        "manifest": spec.manifest.model_dump(mode="json"),
                        "markdown": doc_text,
                    }
                )
            )
        else:
            typer.echo(doc_text)

    # ------------------------------------------------------------------
    # `nkl plugin` sub-app
    # ------------------------------------------------------------------
    plugin_app = typer.Typer(
        name="plugin",
        help="List, verify 5-file contracts, and execute drop-in plugins.",
        epilog=ATTRIBUTION,
        no_args_is_help=True,
    )

    @plugin_app.command("list")
    def plugin_list(
        all_tools: Annotated[
            bool,
            typer.Option("--all", help="Include built-in tools alongside plugins."),
        ] = False,
        json_out: Annotated[
            bool,
            typer.Option("--json", help="Emit canonical JSON."),
        ] = False,
    ) -> None:
        """List discovered drop-in plugins (or all registered tools with `--all`)."""
        entries = (
            registry.list_entries()
            if all_tools
            else [e for e in registry.list_entries() if e.source == "plugin"]
        )
        rows = [
            {
                "id": e.spec.manifest.id,
                "cli_name": e.spec.manifest.cli_name,
                "version": e.spec.manifest.version,
                "category": e.spec.manifest.category,
                "source": e.source,
                "deterministic": e.spec.manifest.deterministic,
                "summary": e.spec.manifest.summary,
            }
            for e in entries
        ]
        if json_out:
            typer.echo(canonical_json_dumps({"plugins": rows, "count": len(rows)}))
        else:
            for r in rows:
                typer.echo(
                    f"{r['id']} v{r['version']} [{r['source']}/{r['category']}] — {r['summary']}"
                )

    @plugin_app.command("check")
    def plugin_check(
        name: Annotated[
            str | None,
            typer.Argument(help="Optional tool/plugin ID to validate."),
        ] = None,
        self_test: Annotated[
            bool,
            typer.Option("--self-test", help="Execute schema and deterministic smoke self-tests for each tool/plugin."),
        ] = False,
        workspace: Annotated[
            Path | None,
            typer.Option("--workspace", help="Optional workspace root for self-tests."),
        ] = None,
        json_out: Annotated[
            bool,
            typer.Option("--json", help="Emit canonical JSON report."),
        ] = False,
    ) -> None:
        """Verify 5-file contracts (and run isolated smoke self-tests with `--self-test`)."""
        if self_test:
            ws = (workspace or Path(".")).resolve()
            if name is not None:
                try:
                    spec = registry.get(name) if registry.has(name) else registry.get_by_cli_name(name)
                except ToolNotFoundError as exc:
                    typer.echo(f"Error: {exc}", err=True)
                    raise typer.Exit(code=1) from exc
                item = registry.self_test_tool(spec.manifest.id, workspace_root=ws)
                st_report: dict[str, Any] = {
                    "ok": bool(item["ok"]),
                    "total": 1,
                    "passed": 1 if item["ok"] else 0,
                    "failed": 0 if item["ok"] else 1,
                    "tools": [item],
                }
            else:
                st_report = registry.self_test_all(workspace_root=ws)
            if json_out:
                typer.echo(canonical_json_dumps(st_report))
            elif st_report["ok"]:
                typer.echo(
                    f"OK: {st_report['passed']}/{st_report['total']} tool/plugin self-test(s) passed."
                )
            else:
                for t in st_report["tools"]:
                    if not t["ok"]:
                        for err_msg in t.get("errors", []):
                            typer.echo(f"FAIL [{t['tool_id']}]: {err_msg}", err=True)
            if not st_report["ok"]:
                raise typer.Exit(code=1)
            return

        if name is not None:
            try:
                spec = registry.get(name) if registry.has(name) else registry.get_by_cli_name(name)
            except ToolNotFoundError as exc:
                typer.echo(f"Error: {exc}", err=True)
                raise typer.Exit(code=1) from exc
            tdir = registry.tool_dir(spec.manifest.id)
            errs = validate_tool_dir(tdir) if tdir is not None else ["No directory path recorded."]
            report: dict[str, list[str]] = {spec.manifest.id: errs} if errs else {}
            checked = [spec.manifest.id]
        else:
            report = registry.check_contracts()
            checked = [e.spec.manifest.id for e in registry.list_entries()]

        ok = len(report) == 0
        payload = {"ok": ok, "checked": checked, "errors": report}
        if json_out:
            typer.echo(canonical_json_dumps(payload))
        elif ok:
            typer.echo(f"OK: {len(checked)} tool/plugin contract(s) passed.")
        else:
            for key, msgs in report.items():
                for msg in msgs:
                    typer.echo(f"FAIL [{key}]: {msg}", err=True)
        if not ok:
            raise typer.Exit(code=1)

    plugin_run_app = typer.Typer(
        name="run",
        help="Run any discovered drop-in plugin by ID with auto-generated flags.",
        epilog=ATTRIBUTION,
        no_args_is_help=True,
    )
    for entry in registry.list_entries():
        if entry.source == "plugin":
            mount_tool_command(
                plugin_run_app,
                entry.spec,
                registry=registry,
                name=entry.spec.manifest.id,
            )
            if entry.spec.manifest.cli_name != entry.spec.manifest.id:
                mount_tool_command(
                    plugin_run_app,
                    entry.spec,
                    registry=registry,
                    name=entry.spec.manifest.cli_name,
                    hidden=True,
                )
    plugin_app.add_typer(plugin_run_app, name="run")
    app.add_typer(plugin_app, name="plugin")

    def _dispatch_fred_benchmark(
        *,
        targets: str | None = None,
        tasks: str | None = None,
        concurrency: int = 2,
        json_out: Path | None = None,
        json_mode: bool = False,
    ) -> None:
        import importlib.util

        import nuklain.identity as _identity

        repo_root = _identity.find_repo_root() or Path(".").resolve()
        bench_script = repo_root / "scripts" / "bench_fred_tasks.py"
        if not bench_script.is_file():
            typer.echo(f"Benchmark script not found at {bench_script}", err=True)
            raise typer.Exit(code=1)
        spec = importlib.util.spec_from_file_location("nkl_bench_fred_tasks", bench_script)
        if spec is None or spec.loader is None:
            typer.echo("Failed to load benchmark harness module.", err=True)
            raise typer.Exit(code=1)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        out_path = json_out or (repo_root / "docs" / "waves" / "wave7_bench_results.json")
        report = mod.run_cli_benchmark(
            targets=targets,
            tasks=tasks,
            concurrency=concurrency,
            json_out=out_path,
        )
        if json_mode:
            typer.echo(json.dumps(report, indent=2))
            return
        for tgt, summary in report["targets"].items():
            typer.echo(
                f"[{tgt}] status={summary['status']} pass={summary['pass_count']}/{summary['total_tasks']}"
            )
        typer.echo(f"Saved report -> {out_path}")

    # ------------------------------------------------------------------
    # `nkl fred`
    # ------------------------------------------------------------------
    @app.command("fred")
    def fred_cmd(
        prompt: Annotated[
            str | None,
            typer.Argument(help="Prompt to send to Fred (omit for REPL)."),
        ] = None,
        profile: Annotated[
            str | None,
            typer.Option("--profile", help="Profile from `configs/llm_profiles.toml`."),
        ] = None,
        agent_name: Annotated[
            str | None,
            typer.Option("--agent", help="Declarative agent from `configs/agents/*.md`."),
        ] = None,
        workspace: Annotated[
            Path | None,
            typer.Option("--workspace", "-w", help="Workspace root directory."),
        ] = None,
        once: Annotated[
            bool,
            typer.Option("--once", help="Run one prompt turn and exit."),
        ] = False,
        json_out: Annotated[
            bool,
            typer.Option("--json", help="Emit events as JSON lines."),
        ] = False,
        undo_tx: Annotated[
            str | None,
            typer.Option("--undo", help="Revert a specific ChangeJournal transaction ID and exit."),
        ] = None,
        undo_last: Annotated[
            bool,
            typer.Option("--undo-last", help="Revert the latest committed ChangeJournal transaction and exit."),
        ] = False,
        sandbox_enabled: Annotated[
            bool,
            typer.Option("--sandbox/--no-sandbox", help="Run workspace operations inside WorkspaceSandbox."),
        ] = True,
        daemon_url: Annotated[
            str | None,
            typer.Option("--daemon-url", help="Optional daemon URL (e.g. http://127.0.0.1:8765) for UI commands."),
        ] = None,
        daemon_token: Annotated[
            str | None,
            typer.Option("--token", envvar="NUKLAIN_DAEMON_TOKEN", help="Bearer token for `--daemon-url`."),
        ] = None,
        thinking_mode: Annotated[
            str | None,
            typer.Option("--thinking-mode", help="Thinking mode override: off, fast, auto, deep."),
        ] = None,
        bench: Annotated[
            bool,
            typer.Option("--bench", help="Run cross-model B1-B12 benchmark harness instead of chat prompt."),
        ] = False,
        bench_targets: Annotated[
            str | None,
            typer.Option("--bench-targets", help="Comma-separated benchmark targets (e.g. local:off,local:auto)."),
        ] = None,
        bench_tasks: Annotated[
            str | None,
            typer.Option("--bench-tasks", help="Comma-separated task IDs (B1..B12) or 'all'."),
        ] = None,
        bench_out: Annotated[
            Path | None,
            typer.Option("--bench-out", help="Optional JSON report path for `--bench`."),
        ] = None,
    ) -> None:
        """Launch interactive or one-shot Fred molecular biology copilot (`nkl fred`)."""
        if bench or (prompt is not None and prompt.strip().lower() == "bench"):
            _dispatch_fred_benchmark(
                targets=bench_targets,
                tasks=bench_tasks,
                json_out=bench_out,
                json_mode=json_out,
            )
            return

        from nuklain.journal import ChangeJournal as _ChangeJournal
        from nuklain.sandbox import WorkspaceSandbox as _WorkspaceSandbox

        ws = (workspace or Path(".")).resolve()
        journal = _ChangeJournal(ws)

        if undo_tx is not None or undo_last:
            target_tx = undo_tx
            if not target_tx:
                committed = [
                    e
                    for e in journal.list_entries(limit=50, include_reverted=False)
                    if e.status == "committed"
                ]
                if not committed:
                    typer.echo("No committed ChangeJournal transaction found to undo.", err=True)
                    raise typer.Exit(code=1)
                target_tx = committed[0].tx_id
            try:
                reverted = journal.revert(target_tx)
            except (KeyError, ValueError) as exc:
                typer.echo(f"Undo failed: {exc}", err=True)
                raise typer.Exit(code=1) from exc
            if json_out:
                typer.echo(json.dumps({"entry": reverted.model_dump(mode="json")}, indent=2))
            else:
                typer.echo(f"Reverted ChangeJournal tx `{reverted.tx_id}` ({reverted.summary}).")
            return

        norm_thinking_mode: Any = (
            thinking_mode.strip().lower()
            if thinking_mode and thinking_mode.strip().lower() in {"off", "fast", "auto", "deep"}
            else None
        )
        agent = FredAgent(registry=registry, profile_name=profile, workspace_root=ws)

        def _discover_workspace_records() -> list[SequenceRecord]:
            skip_dirs = {
                ".git",
                ".pixi",
                ".nuklain",
                ".venv",
                "venv",
                "node_modules",
                "dist",
                "build",
                "examples",
            }
            recs: list[SequenceRecord] = []
            if not ws.is_dir():
                return recs
            for nkl_file in sorted(ws.rglob("*.nkl")):
                rel_parts = [p.lower() for p in nkl_file.relative_to(ws).parts]
                if len(rel_parts) > 3 or any(part in skip_dirs for part in rel_parts):
                    continue
                try:
                    recs.append(load_nkl(nkl_file))
                except Exception:
                    continue
                if len(recs) >= 20:
                    break
            return recs

        def _build_cli_context() -> WorkspaceContext:
            recs = _discover_workspace_records()
            return hydrate_workspace_context(
                workspace_root=ws,
                open_records=recs,
                active_construct_id=(recs[0].id if recs else None),
                journal=journal,
                sandbox=(_WorkspaceSandbox(ws) if sandbox_enabled else None),
            )

        def _forward_ui_cmd(cmd: dict[str, Any]) -> None:
            if not daemon_url:
                return
            url = f"{daemon_url.rstrip('/')}/api/ui/command"
            req = urllib.request.Request(
                url,
                data=json.dumps(cmd).encode("utf-8"),
                method="POST",
                headers={
                    "Content-Type": "application/json",
                    **(
                        {"Authorization": f"Bearer {daemon_token}"}
                        if daemon_token
                        else {}
                    ),
                },
            )
            try:
                with urllib.request.urlopen(req, timeout=3.0) as _resp:
                    pass
            except (urllib.error.URLError, TimeoutError, OSError):
                pass

        async def _run_single(text: str) -> None:
            ws_ctx = _build_cli_context()
            printed_reasoning = False
            printed_tx = False
            async for ev in agent.stream_turn(
                text,
                context=ws_ctx,
                agent_name=agent_name,
                daemon_url=daemon_url,
                daemon_token=daemon_token,
                thinking_mode=norm_thinking_mode,
            ):
                if json_out:
                    typer.echo(canonical_json_dumps(ev.model_dump(mode="json")))
                elif isinstance(ev, ReasoningDeltaEvent):
                    if not printed_reasoning:
                        typer.echo("[thinking] ", nl=False)
                        printed_reasoning = True
                    typer.echo(ev.text, nl=False)
                elif isinstance(ev, ThinkingDeltaEvent):
                    if printed_reasoning:
                        typer.echo("\n", nl=False)
                        printed_reasoning = False
                    typer.echo(ev.delta, nl=False)
                elif isinstance(ev, ToolCallStartedEvent):
                    if printed_reasoning:
                        typer.echo("")
                        printed_reasoning = False
                    typer.echo(f"\n[tool -> {ev.tool_id}]")
                elif isinstance(ev, ToolCallFinishedEvent):
                    typer.echo(f"[tool <- {ev.tool_id} status={ev.status} {ev.duration_ms}ms]")
                elif isinstance(ev, UICommandEvent):
                    _forward_ui_cmd(ev.command)
                    typer.echo(f"\n[ui -> {ev.command.get('action', 'command')}]")
                elif isinstance(ev, UISettingsUpdatedEvent):
                    typer.echo("\n[ui settings updated]")
                elif isinstance(ev, JournalTxEvent):
                    printed_tx = True
                    typer.echo(f"\n[journal tx={ev.tx_id}: {ev.summary}]")
                elif isinstance(ev, AssistantDoneEvent):
                    typer.echo("")
                    if ev.tx_id and not printed_tx:
                        typer.echo(f"[journal tx={ev.tx_id}]")

        if prompt is not None or once:
            if not prompt:
                typer.echo("Provide a prompt argument when using `--once`.", err=True)
                raise typer.Exit(code=1)
            try:
                asyncio.run(_run_single(prompt))
            except Exception as exc:
                typer.echo(f"Fred error: {exc}", err=True)
                raise typer.Exit(code=1) from exc
            return

        typer.echo(f"Fred ({agent.profile.model}) ready in {ws}. Type `exit` or Ctrl-D to quit.")
        while True:
            try:
                line = input("fred> ").strip()
            except (EOFError, KeyboardInterrupt):
                typer.echo("")
                break
            if not line:
                continue
            if line.lower() in {"exit", "quit", "/exit", "/quit"}:
                break
            if line == "/reset":
                agent.reset()
                typer.echo("Session context cleared.")
                continue
            if line == "/tools":
                typer.echo(", ".join(spec.manifest.id for spec in registry.list_tools()))
                continue
            if line == "/undo":
                try:
                    committed = [
                        e
                        for e in journal.list_entries(limit=20, include_reverted=False)
                        if e.status == "committed"
                    ]
                    if committed:
                        reverted = journal.revert(committed[0].tx_id)
                        typer.echo(f"Reverted ChangeJournal tx `{reverted.tx_id}`.")
                    else:
                        restored = agent.revert()
                        typer.echo(f"Reverted {len(restored)} construct(s).")
                except Exception as exc:
                    typer.echo(f"Undo failed: {exc}", err=True)
                continue
            try:
                asyncio.run(_run_single(line))
            except Exception as exc:
                typer.echo(f"Fred error: {exc}", err=True)

    @app.command("fred-bench")
    def fred_bench_cmd(
        targets: Annotated[
            str | None,
            typer.Option("--targets", help="Comma-separated benchmark targets (e.g. local:off,local:auto,agy-flash)."),
        ] = None,
        tasks: Annotated[
            str | None,
            typer.Option("--tasks", help="Comma-separated task IDs (B1..B12) or 'all'."),
        ] = None,
        concurrency: Annotated[
            int,
            typer.Option("--concurrency", help="Worker concurrency (max 2 for agy)."),
        ] = 2,
        json_out_path: Annotated[
            Path | None,
            typer.Option("--json-out", help="Output path for JSON benchmark report."),
        ] = None,
        json_mode: Annotated[
            bool,
            typer.Option("--json", help="Print full JSON report to stdout."),
        ] = False,
    ) -> None:
        """Run the 12-task cross-model Fred/CLI benchmark (`B1`–`B12`)."""
        _dispatch_fred_benchmark(
            targets=targets,
            tasks=tasks,
            concurrency=concurrency,
            json_out=json_out_path,
            json_mode=json_mode,
        )

    # ------------------------------------------------------------------
    # `nkl mcp`, `nkl daemon`, `nkl ui`
    # ------------------------------------------------------------------
    @app.command("mcp")
    def mcp_cmd(
        transport: Annotated[
            Literal["stdio", "sse"],
            typer.Option("--transport", help="MCP transport (`stdio` or `sse`)."),
        ] = "stdio",
        host: Annotated[
            str,
            typer.Option("--host", help="Bind host for SSE transport."),
        ] = "127.0.0.1",
        port: Annotated[
            int,
            typer.Option("--port", help="Bind port for SSE transport."),
        ] = 8000,
        workspace: Annotated[
            Path | None,
            typer.Option("--workspace", help="Workspace root directory."),
        ] = None,
        attach_ui: Annotated[
            bool | None,
            typer.Option(
                "--attach-ui/--no-attach-ui",
                help="Attach MCP tool calls directly to a live `nkl ui` daemon (auto-detects `.nuklain/daemon.json` when omitted).",
            ),
        ] = None,
        daemon_url: Annotated[
            str | None,
            typer.Option("--daemon-url", help="Explicit running NuklAIn UI daemon URL."),
        ] = None,
        daemon_token: Annotated[
            str | None,
            typer.Option("--token", envvar="NUKLAIN_DAEMON_TOKEN", help="Bearer token for `--daemon-url`."),
        ] = None,
    ) -> None:
        """Start the NuklAIn MCP server (`nuklain`) over stdio or SSE."""
        ws = (workspace or Path(".")).resolve()
        resolved_attach = attach_ui if attach_ui is not None else (
            bool(daemon_url) or discover_daemon_connection(ws) is not None
        )
        server = create_mcp_server(
            registry=registry,
            workspace_root=ws,
            attach_ui=resolved_attach,
            daemon_url=daemon_url,
            daemon_token=daemon_token,
        )
        if transport == "sse":
            asyncio.run(server.run_sse_async(host=host, port=port))
        else:
            server.run(transport="stdio")

    @app.command("daemon")
    def daemon_cmd(
        host: Annotated[
            str,
            typer.Option("--host", help="Localhost bind address."),
        ] = "127.0.0.1",
        port: Annotated[
            int,
            typer.Option("--port", help="TCP port for localhost IPC (probes +32 if busy)."),
        ] = 8765,
        token: Annotated[
            str | None,
            typer.Option("--token", help="Explicit bearer token (optional)."),
        ] = None,
        workspace: Annotated[
            Path | None,
            typer.Option("--workspace", help="Workspace root directory."),
        ] = None,
    ) -> None:
        """Launch the persistent `nuklain-daemon` HTTP + WebSocket localhost server."""
        from contextlib import suppress

        import uvicorn

        ws = (workspace or Path(".")).resolve()
        daemon_app = create_daemon_app(
            token=token,
            registry=registry,
            workspace_root=ws,
        )
        sock, actual_port = bind_available_localhost_socket(host, port)
        base_url = f"http://{host}:{actual_port}"
        daemon_app.state.daemon_url = base_url
        write_daemon_session_file(ws, url=base_url, token=str(daemon_app.state.session_token))
        if actual_port != port:
            typer.echo(f"Port {port} busy; bound nuklain-daemon on {base_url}.")
        typer.echo(f"Starting nuklain-daemon on {base_url} — {ATTRIBUTION}")
        try:
            config = uvicorn.Config(daemon_app, host=host, port=actual_port)
            uvicorn.Server(config).run(sockets=[sock])
        finally:
            with suppress(OSError):
                sock.close()
            remove_daemon_session_file(ws)

    ui_app = typer.Typer(
        name="ui",
        help="Launch NuklAIn sidecar UI workbench or run automated visual/DOM audit (`nkl ui audit`).",
        epilog=ATTRIBUTION,
        invoke_without_command=True,
    )

    @ui_app.callback()
    def ui_cmd(
        ctx: typer.Context,
        browser: Annotated[
            bool,
            typer.Option("--browser", help="Open local UI URL in web browser."),
        ] = False,
        host: Annotated[
            str,
            typer.Option("--host", help="Daemon host address."),
        ] = "127.0.0.1",
        port: Annotated[
            int,
            typer.Option("--port", help="Daemon port (probes +32 if busy)."),
        ] = 8765,
        workspace: Annotated[
            Path | None,
            typer.Option("--workspace", help="Workspace root directory."),
        ] = None,
        no_server: Annotated[
            bool,
            typer.Option("--no-server", help="Print UI info without starting uvicorn."),
        ] = False,
    ) -> None:
        """Launch NuklAIn sidecar daemon and open the browser/desktop workbench."""
        from contextlib import suppress

        if ctx.invoked_subcommand is not None:
            return
        ws = (workspace or Path(".")).resolve()
        ensure_ui_dist()
        ui_url = f"http://{host}:{port}/"
        health_url = f"http://{host}:{port}/api/health"
        if no_server:
            if browser and not _is_headless_pytest():
                webbrowser.open(ui_url)
            typer.echo(
                f"NuklAIn UI sidecar target: {ui_url} (health: {health_url}, workspace={ws})"
            )
            return
        import uvicorn

        existing = probe_workspace_daemon(ws)
        if existing is not None and browser:
            live_url = str(existing["url"]).rstrip("/") + "/"
            typer.echo(f"Reusing live NuklAIn daemon for workspace `{ws}` at {live_url}")
            if not _is_headless_pytest():
                webbrowser.open(live_url)
            return

        daemon_app = create_daemon_app(
            registry=registry,
            workspace_root=ws,
            bootstrap_browser_token=(host in {"127.0.0.1", "localhost", "::1"}),
        )
        sock, actual_port = bind_available_localhost_socket(host, port)
        base_url = f"http://{host}:{actual_port}"
        actual_ui_url = f"{base_url}/"
        daemon_app.state.daemon_url = base_url
        write_daemon_session_file(ws, url=base_url, token=str(daemon_app.state.session_token))
        if actual_port != port:
            typer.echo(f"Port {port} busy; bound NuklAIn UI sidecar on {actual_ui_url}")
        browser_timer: threading.Timer | None = None
        if browser and not _is_headless_pytest():
            browser_timer = threading.Timer(0.5, webbrowser.open, args=[actual_ui_url])
            browser_timer.daemon = True
            browser_timer.start()
        try:
            config = uvicorn.Config(daemon_app, host=host, port=actual_port)
            uvicorn.Server(config).run(sockets=[sock])
        finally:
            if browser_timer is not None:
                browser_timer.cancel()
            with suppress(OSError):
                sock.close()
            remove_daemon_session_file(ws)

    @ui_app.command("audit")
    def ui_audit_cmd(
        workspace: Annotated[
            Path | None,
            typer.Option("--workspace", "-w", help="Optional source workspace root."),
        ] = None,
        out_dir: Annotated[
            Path | None,
            typer.Option("--out-dir", help="Optional directory to write audit JSON & visual snapshots."),
        ] = None,
        viewports: Annotated[
            str,
            typer.Option("--viewports", help="Comma-separated `WxH` viewport matrix."),
        ] = "1024x768,1280x720,1920x1080",
        json_out: Annotated[
            bool,
            typer.Option("--json", help="Emit canonical JSON audit report."),
        ] = False,
    ) -> None:
        """Run automated TOML settings-cycle, canvas pixel, overflow & hit-test UI audit."""
        import nuklain.identity as _identity

        root = _identity.find_repo_root(workspace) or _identity.find_repo_root()
        if root is None or not (root / "scripts" / "ui_visual_cycle.py").is_file():
            msg = "UI audit requires a NuklAIn source checkout containing `scripts/ui_visual_cycle.py`."
            if json_out:
                typer.echo(canonical_json_dumps({"ok": False, "error": msg}))
            else:
                typer.echo(msg, err=True)
            raise typer.Exit(code=1)
        if str(root) not in sys.path:
            sys.path.insert(0, str(root))
        audit_mod = importlib.import_module("scripts.ui_visual_cycle")
        run_visual_audit_cycle = audit_mod.run_visual_audit_cycle

        parsed_vps: list[tuple[int, int]] = []
        for tok in viewports.split(","):
            tok_c = tok.strip().lower()
            if not tok_c:
                continue
            if "x" not in tok_c:
                typer.echo(f"Invalid viewport `{tok}`; expected `WxH`.", err=True)
                raise typer.Exit(code=2)
            w_s, h_s = tok_c.split("x", 1)
            parsed_vps.append((int(w_s), int(h_s)))

        report = run_visual_audit_cycle(
            workspace_root=(workspace or root or Path(".")).resolve(),
            out_dir=out_dir.resolve() if out_dir is not None else None,
            viewports=tuple(parsed_vps) if parsed_vps else ((1024, 768), (1280, 720), (1920, 1080)),
        )
        if json_out:
            typer.echo(canonical_json_dumps(report))
        else:
            typer.echo(
                f"UI Audit {'PASS' if report.get('ok') else 'FAIL'}: "
                f"{len(report.get('viewports', []))} viewport(s), "
                f"toml_color_verified={report.get('toml_color_verified')}, "
                f"toast_auto_dismiss_verified={report.get('toast_auto_dismiss_verified')}"
            )
            for err_item in report.get("errors", []):
                typer.echo(f"  ERROR: {err_item}", err=True)
        if not report.get("ok"):
            raise typer.Exit(code=1)

    app.add_typer(ui_app, name="ui")

    def _run_recorded_cli_tool(
        *,
        tool_id: str,
        inputs: dict[str, Any],
        workspace: Path | None,
        settings: Path | None,
        settings_overrides: dict[str, Any],
        json_out: bool,
    ) -> Any:
        ws = (workspace or Path(".")).resolve()
        recorder = ExecutionRecorder(workspace_root=ws, registry=registry)
        try:
            result = recorder.run_tool(
                tool_id,
                inputs,
                settings_file=settings,
                settings_overrides=settings_overrides or None,
            )
        except Exception as exc:
            if json_out:
                typer.echo(
                    canonical_json_dumps(
                        {
                            "tool_id": tool_id,
                            "status": "failed",
                            "error": f"{type(exc).__name__}: {exc}",
                        }
                    )
                )
            else:
                typer.echo(f"{tool_id} failed: {exc}", err=True)
            raise typer.Exit(code=1) from exc

        if json_out:
            typer.echo(canonical_json_dumps(result.model_dump(mode="json")))

        if result.status not in {"ok", "warning"}:
            if not json_out:
                err_detail = getattr(result, "error_message", None) or getattr(result, "error", None) or "unknown error"
                typer.echo(f"{tool_id} failed ({result.status}): {err_detail}", err=True)
            raise typer.Exit(code=1)
        return result

    # ------------------------------------------------------------------
    # `nkl campaign` sub-app
    # ------------------------------------------------------------------
    campaign_app = typer.Typer(
        name="campaign",
        help="Run deterministic multi-construct cloning campaigns from `.nklplan.toml`.",
        epilog=ATTRIBUTION,
        no_args_is_help=True,
    )

    @campaign_app.command("run")
    def campaign_run_cmd(
        plan_path: Annotated[
            Path,
            typer.Argument(help="Path to `.nklplan.toml` campaign specification."),
        ],
        workers: Annotated[
            int | None,
            typer.Option("--workers", min=1, help="Override worker process count from `.nklplan.toml`/settings."),
        ] = None,
        out_dir: Annotated[
            Path | None,
            typer.Option("--out-dir", help="Override output directory from `.nklplan.toml`."),
        ] = None,
        fail_fast: Annotated[
            bool | None,
            typer.Option("--fail-fast/--no-fail-fast", help="Abort immediately on the first construct failure."),
        ] = None,
        plate_format: Annotated[
            Literal["96", "384"] | None,
            typer.Option("--plate-format", help="Override primer plate layout format (`96` or `384`)."),
        ] = None,
        settings: Annotated[
            Path | None,
            typer.Option("--settings", help="TOML/JSON settings file for `campaign_run`."),
        ] = None,
        workspace: Annotated[
            Path | None,
            typer.Option("--workspace", help="Workspace root directory."),
        ] = None,
        json_out: Annotated[
            bool,
            typer.Option("--json", help="Emit canonical ActionResult JSON."),
        ] = False,
    ) -> None:
        """Execute a `.nklplan.toml` cloning campaign via `ExecutionRecorder`."""
        inp_payload: dict[str, Any] = {"plan_path": str(plan_path)}
        if out_dir is not None:
            inp_payload["out_dir"] = str(out_dir)

        settings_overrides: dict[str, Any] = {}
        if workers is not None:
            settings_overrides["workers_override"] = workers
        if fail_fast is not None:
            settings_overrides["fail_fast"] = fail_fast
        if plate_format is not None:
            settings_overrides["plate_format_override"] = plate_format

        result = _run_recorded_cli_tool(
            tool_id="campaign_run",
            inputs=inp_payload,
            workspace=workspace,
            settings=settings,
            settings_overrides=settings_overrides,
            json_out=json_out,
        )
        if not json_out:
            out = result.output or {}
            typer.echo(
                f"Campaign `{out.get('campaign_name', '')}` complete: "
                f"{out.get('passed_constructs', 0)}/{out.get('total_constructs', 0)} PASS, "
                f"{out.get('primer_count', 0)} primers -> {out.get('out_dir', '')}"
            )

    app.add_typer(campaign_app, name="campaign")

    # ------------------------------------------------------------------
    # `nkl blast` dedicated NCBI BLAST wrapper over `connectors`
    # ------------------------------------------------------------------
    @app.command("blast")
    def blast_cmd(
        sequence: Annotated[
            str | None,
            typer.Option("--sequence", help="Raw DNA or protein query sequence."),
        ] = None,
        input_path: Annotated[
            Path | None,
            typer.Option("--input-path", help="Query sequence file path."),
        ] = None,
        output_path: Annotated[
            Path | None,
            typer.Option("--output-path", help="Optional output file path."),
        ] = None,
        database: Annotated[
            str | None,
            typer.Option("--database", help="BLAST target database (e.g. `nt`, `nr`)."),
        ] = None,
        offline_fixture: Annotated[
            Path | None,
            typer.Option("--offline-fixture", help="Local BLAST JSON/XML fixture for offline execution."),
        ] = None,
        program: Annotated[
            str | None,
            typer.Option("--program", help="BLAST program (`blastn`, `blastp`, `blastx`, `tblastn`)."),
        ] = None,
        max_hits: Annotated[
            int | None,
            typer.Option("--max-hits", min=1, help="Maximum BLAST hits to retain."),
        ] = None,
        timeout_s: Annotated[
            float | None,
            typer.Option("--timeout-s", help="Request/polling timeout in seconds."),
        ] = None,
        use_cache: Annotated[
            bool | None,
            typer.Option("--use-cache/--no-use-cache", help="Enable or bypass local BLAST cache."),
        ] = None,
        settings: Annotated[
            Path | None,
            typer.Option("--settings", help="TOML/JSON settings file for `connectors`."),
        ] = None,
        workspace: Annotated[
            Path | None,
            typer.Option("--workspace", help="Workspace root directory."),
        ] = None,
        json_out: Annotated[
            bool,
            typer.Option("--json", help="Emit canonical ActionResult JSON."),
        ] = False,
    ) -> None:
        """Query NCBI BLAST (or offline BLAST fixture) through `connectors`."""
        inp_payload: dict[str, Any] = {
            "action": "blast",
            "provider": "ncbi_blast",
        }
        if sequence is not None:
            inp_payload["sequence"] = sequence
        if input_path is not None:
            inp_payload["input_path"] = str(input_path)
        if output_path is not None:
            inp_payload["output_path"] = str(output_path)
        if database is not None:
            inp_payload["database"] = database
        if offline_fixture is not None:
            inp_payload["offline_fixture"] = str(offline_fixture)

        settings_overrides: dict[str, Any] = {}
        if program is not None:
            settings_overrides["blast_program"] = program
        if max_hits is not None:
            settings_overrides["max_hits"] = max_hits
        if timeout_s is not None:
            settings_overrides["timeout_s"] = timeout_s
        if use_cache is not None:
            settings_overrides["use_cache"] = use_cache

        result = _run_recorded_cli_tool(
            tool_id="connectors",
            inputs=inp_payload,
            workspace=workspace,
            settings=settings,
            settings_overrides=settings_overrides,
            json_out=json_out,
        )
        if not json_out:
            out = result.output or {}
            hits = out.get("hits", [])
            typer.echo(
                f"BLAST complete (provider=ncbi_blast, database={out.get('database', database or 'nt')}, "
                f"hits={len(hits)})"
            )


    # ------------------------------------------------------------------
    # `nkl wizard` and `nkl journal`
    # ------------------------------------------------------------------
    wizard_app = typer.Typer(
        name="wizard",
        help="Discover, inspect, configure, validate, and run cloning wizards.",
        no_args_is_help=True,
    )
    app.add_typer(wizard_app, name="wizard")

    def _cli_wizard_registry(ws: Path) -> Any:
        from nuklain.resources import resolve_bundled_plugins_dir, resolve_config_dir
        from nuklain.wizards import WizardRegistry as _WizardRegistry

        dirs: list[Path] = []
        for rel in ("configs/wizards", "plugins/wizards", ".nuklain/wizards"):
            cand = ws / rel
            if cand.is_dir() and cand not in dirs:
                dirs.append(cand)
        cfg_wizards = resolve_config_dir("configs/wizards", env_var=None)
        if cfg_wizards is not None and cfg_wizards not in dirs:
            dirs.append(cfg_wizards)
        bundled_plugins = resolve_bundled_plugins_dir()
        if bundled_plugins is not None:
            pwiz = bundled_plugins / "wizards"
            if pwiz.is_dir() and pwiz not in dirs:
                dirs.append(pwiz)
        return _WizardRegistry(
            wizards_dirs=dirs or None,
            repo_root=ws,
            tool_registry=registry,
        )

    @wizard_app.command("list")
    def wizard_list_cmd(
        category: Annotated[str | None, typer.Option("--category", help="Filter by wizard category.")] = None,
        workspace: Annotated[Path | None, typer.Option("--workspace", "-w", help="Workspace root.")] = None,
        json_out: Annotated[bool, typer.Option("--json", help="Emit JSON list.")] = False,
    ) -> None:
        """List discovered wizards."""
        ws = (workspace or Path(".")).resolve()
        wreg = _cli_wizard_registry(ws)
        items = [
            {
                "wizard_id": d.manifest.wizard_id,
                "title": d.manifest.title,
                "category": d.manifest.category,
                "summary": d.manifest.summary,
                "driver": d.manifest.driver,
                "version": d.manifest.version,
                "tags": list(d.manifest.tags),
            }
            for d in wreg.list_wizards(category=category)
        ]
        if json_out:
            typer.echo(json.dumps({"wizards": items, "count": len(items)}, indent=2))
            return
        for item in items:
            typer.echo(f"{item['wizard_id']} [{item['category']}] - {item['title']}: {item['summary']}")

    @wizard_app.command("describe")
    def wizard_describe_cmd(
        wizard_id: Annotated[str, typer.Argument(help="Wizard ID to inspect.")],
        workspace: Annotated[Path | None, typer.Option("--workspace", "-w", help="Workspace root.")] = None,
        json_out: Annotated[bool, typer.Option("--json", help="Emit full WizardDefinition JSON.")] = False,
    ) -> None:
        """Show full steps, fields, settings, and README docs for a wizard."""
        from nuklain.wizards import WizardNotFoundError as _WizardNotFoundError

        ws = (workspace or Path(".")).resolve()
        wreg = _cli_wizard_registry(ws)
        try:
            defn = wreg.get_wizard(wizard_id)
        except _WizardNotFoundError as exc:
            typer.echo(str(exc), err=True)
            raise typer.Exit(code=1) from exc
        payload = defn.model_dump(mode="json")
        if defn.readme_path is not None and defn.readme_path.is_file():
            payload["readme_markdown"] = defn.readme_path.read_text(encoding="utf-8")
        if json_out:
            typer.echo(json.dumps(payload, indent=2))
            return
        typer.echo(f"{defn.manifest.title} ({defn.manifest.wizard_id}) v{defn.manifest.version}")
        typer.echo(defn.manifest.summary)
        typer.echo(f"Steps: {', '.join(s.id for s in defn.manifest.steps)}")
        typer.echo(f"Fields: {', '.join(f.name for f in defn.manifest.fields)}")

    @wizard_app.command("check")
    def wizard_check_cmd(
        self_test: Annotated[
            bool,
            typer.Option("--self-test", help="Validate wizard handlers, tools, settings schemas, and docs."),
        ] = False,
        workspace: Annotated[Path | None, typer.Option("--workspace", "-w", help="Workspace root.")] = None,
        json_out: Annotated[bool, typer.Option("--json", help="Emit JSON contract check report.")] = False,
    ) -> None:
        """Validate all discovered `wizard.toml`, `settings.toml`, and `README.md` contracts."""
        ws = (workspace or Path(".")).resolve()
        wreg = _cli_wizard_registry(ws)
        if self_test:
            report = wreg.self_test_all()
            if json_out:
                typer.echo(canonical_json_dumps(report))
            elif report["ok"]:
                typer.echo(f"OK: {report['passed']}/{report['total']} wizard self-test(s) passed.")
            else:
                for item in report["wizards"]:
                    if not item["ok"]:
                        for err in item.get("errors", []):
                            typer.echo(f"ERROR [{item['wizard_id']}]: {err}", err=True)
            if not report["ok"]:
                raise typer.Exit(code=1)
            return

        errors: dict[str, list[str]] = {}
        checked: list[str] = []
        for search_dir in wreg.wizards_dirs:
            if not search_dir.is_dir():
                continue
            for entry in sorted(search_dir.iterdir()):
                if entry.is_dir() and (entry / "wizard.toml").is_file():
                    checked.append(str(entry))
                    dir_errs = wreg.validate_wizard_dir(entry)
                    if dir_errs:
                        errors[str(entry)] = dir_errs
        ok = not errors and bool(checked)
        if json_out:
            typer.echo(
                json.dumps(
                    {
                        "ok": ok,
                        "checked": checked,
                        "wizard_count": len(wreg.list_wizards()),
                        "errors": errors,
                    },
                    indent=2,
                )
            )
            if not ok:
                raise typer.Exit(code=1)
            return
        if not ok:
            for path_str, errs in errors.items():
                for err in errs:
                    typer.echo(f"ERROR [{path_str}]: {err}", err=True)
            raise typer.Exit(code=1)
        typer.echo(f"OK: {len(checked)} wizard directory contract(s) passed.")

    @wizard_app.command("run")
    def wizard_run_cmd(
        wizard_id: Annotated[str, typer.Argument(help="Wizard ID to run.")],
        inputs_json: Annotated[str, typer.Option("--inputs", help="JSON object of wizard inputs.")] = "{}",
        settings_json: Annotated[str, typer.Option("--settings", help="JSON object of settings overrides.")] = "{}",
        out_dir: Annotated[Path | None, typer.Option("--out-dir", help="Optional output artifact directory.")] = None,
        preview: Annotated[bool, typer.Option("--preview", help="Run preview without writing artifacts or journal.")] = False,
        pilot: Annotated[bool, typer.Option("--pilot", help="Run Stage A pilot_one validation on one representative target.")] = False,
        pilot_target: Annotated[str | None, typer.Option("--pilot-target", help="Specific ORF/gene target ID for `--pilot`.")] = None,
        scale: Annotated[bool, typer.Option("--scale", help="Run Stage B batch_scale across all matched targets.")] = False,
        workspace: Annotated[Path | None, typer.Option("--workspace", "-w", help="Workspace root.")] = None,
        json_out: Annotated[bool, typer.Option("--json", help="Emit WizardRunResult JSON.")] = False,
    ) -> None:
        """Execute (or pilot/preview/scale) a cloning wizard from the CLI."""
        from nuklain.wizards import WizardEngine as _WizardEngine
        from nuklain.wizards import WizardNotFoundError as _WizardNotFoundError
        from nuklain.wizards import WizardRunMode as _WizardRunMode
        from nuklain.wizards import WizardRunRequest as _WizardRunRequest
        from nuklain.wizards import WizardValidationError as _WizardValidationError

        ws = (workspace or Path(".")).resolve()
        try:
            parsed_inputs = json.loads(inputs_json)
            parsed_settings = json.loads(settings_json)
        except json.JSONDecodeError as exc:
            typer.echo(f"Invalid JSON argument: {exc}", err=True)
            raise typer.Exit(code=2) from exc
        if not isinstance(parsed_inputs, dict) or not isinstance(parsed_settings, dict):
            typer.echo("`--inputs` and `--settings` must decode to JSON objects.", err=True)
            raise typer.Exit(code=2)

        wreg = _cli_wizard_registry(ws)
        engine = _WizardEngine(registry=wreg, tool_registry=registry)
        resolved_out = None
        if out_dir is not None:
            resolved_out = str(out_dir if out_dir.is_absolute() else (ws / out_dir).resolve())
        run_mode: _WizardRunMode = (
            "pilot_one"
            if (pilot or pilot_target)
            else ("batch_scale" if scale else ("preview" if preview else "run"))
        )
        req = _WizardRunRequest(
            wizard_id=wizard_id,
            mode=run_mode,
            pilot_target=pilot_target,
            inputs=parsed_inputs,
            settings_overrides=parsed_settings,
            out_dir=resolved_out,
            record_journal=(not preview and run_mode != "pilot_one"),
            actor="cli",
        )
        try:
            res = engine.preview(req) if (preview and run_mode != "pilot_one") else engine.run(req)
        except (_WizardNotFoundError, _WizardValidationError, ValueError) as exc:
            typer.echo(str(exc), err=True)
            raise typer.Exit(code=1) from exc

        payload = res.model_dump(mode="json")
        if json_out:
            typer.echo(json.dumps(payload, indent=2))
            return
        typer.echo(f"Wizard `{res.wizard_id}` [{res.status}]: {res.summary}")
        if res.tx_id:
            typer.echo(f"Journal tx: {res.tx_id}")

    journal_app = typer.Typer(
        name="journal",
        help="Inspect and revert atomic workspace ChangeJournal transactions.",
        no_args_is_help=True,
    )
    app.add_typer(journal_app, name="journal")

    @journal_app.command("list")
    def journal_list_cmd(
        limit: Annotated[int, typer.Option("--limit", help="Maximum transactions to show.")] = 20,
        workspace: Annotated[Path | None, typer.Option("--workspace", "-w", help="Workspace root.")] = None,
        json_out: Annotated[bool, typer.Option("--json", help="Emit JSON journal entries.")] = False,
    ) -> None:
        """List recorded ChangeJournal transactions."""
        from nuklain.journal import ChangeJournal as _ChangeJournal

        ws = (workspace or Path(".")).resolve()
        entries = _ChangeJournal(ws).list_entries(limit=limit, include_reverted=True)
        serialized = [e.model_dump(mode="json") for e in entries]
        if json_out:
            typer.echo(json.dumps({"entries": serialized, "count": len(serialized)}, indent=2))
            return
        for entry in entries:
            typer.echo(
                f"{entry.tx_id} [{entry.status}] ({entry.actor}) {entry.timestamp}: "
                f"{entry.summary} ({len(entry.mutations)} mutation(s))"
            )

    @journal_app.command("undo")
    def journal_undo_cmd(
        tx_id: Annotated[str | None, typer.Argument(help="Transaction ID to revert (defaults to latest committed).")] = None,
        workspace: Annotated[Path | None, typer.Option("--workspace", "-w", help="Workspace root.")] = None,
        json_out: Annotated[bool, typer.Option("--json", help="Emit reverted JournalEntry JSON.")] = False,
    ) -> None:
        """Revert a committed ChangeJournal transaction (or the latest one)."""
        from nuklain.journal import ChangeJournal as _ChangeJournal

        ws = (workspace or Path(".")).resolve()
        journal = _ChangeJournal(ws)
        target_id = tx_id
        if not target_id:
            committed = [e for e in journal.list_entries(limit=50, include_reverted=False) if e.status == "committed"]
            if not committed:
                typer.echo("No committed ChangeJournal transaction found to undo.", err=True)
                raise typer.Exit(code=1)
            target_id = committed[0].tx_id
        try:
            reverted = journal.revert(target_id)
        except (KeyError, ValueError) as exc:
            typer.echo(str(exc), err=True)
            raise typer.Exit(code=1) from exc
        if json_out:
            typer.echo(json.dumps({"entry": reverted.model_dump(mode="json")}, indent=2))
            return
        typer.echo(f"Reverted ChangeJournal tx `{reverted.tx_id}` ({reverted.summary}).")

    # ------------------------------------------------------------------
    # `nkl agent` sub-app (declarative `configs/agents/*.md`)
    # ------------------------------------------------------------------
    agent_app = typer.Typer(
        name="agent",
        help="List, inspect, validate, and execute declarative Markdown agents (`configs/agents/*.md`).",
        epilog=ATTRIBUTION,
        no_args_is_help=True,
    )
    app.add_typer(agent_app, name="agent")

    @agent_app.command("list")
    def agent_list_cmd(
        workspace: Annotated[Path | None, typer.Option("--workspace", "-w", help="Workspace root.")] = None,
        json_out: Annotated[bool, typer.Option("--json", help="Emit canonical JSON agent list.")] = False,
    ) -> None:
        """List discovered declarative `.md` agents and their runtime readiness."""
        from nuklain.agents import AgentRegistry as _AgentRegistry

        ws = (workspace or Path(".")).resolve()
        areg = _AgentRegistry.discover(workspace_root=ws)
        statuses = [s.model_dump(mode="json") for s in areg.list_statuses(workspace_root=ws)]
        if json_out:
            typer.echo(canonical_json_dumps({"agents": statuses, "count": len(statuses)}))
            return
        for st in statuses:
            typer.echo(
                f"{st['name']} [{st['driver']}/{st['sandbox']}] ready={st['ready']} — {st['title']}"
            )

    @agent_app.command("describe")
    def agent_describe_cmd(
        name: Annotated[str, typer.Argument(help="Agent name from `configs/agents/*.md`.")],
        workspace: Annotated[Path | None, typer.Option("--workspace", "-w", help="Workspace root.")] = None,
        json_out: Annotated[bool, typer.Option("--json", help="Emit full AgentDefinition JSON.")] = False,
    ) -> None:
        """Inspect frontmatter configuration, tool list, and instructions for an agent."""
        from nuklain.agents import AgentNotFoundError as _AgentNotFoundError
        from nuklain.agents import AgentRegistry as _AgentRegistry
        from nuklain.agents import agent_status_summary as _agent_status_summary

        ws = (workspace or Path(".")).resolve()
        areg = _AgentRegistry.discover(workspace_root=ws)
        try:
            defn = areg.get(name)
        except _AgentNotFoundError as exc:
            typer.echo(str(exc), err=True)
            raise typer.Exit(code=1) from exc
        status = _agent_status_summary(defn, workspace_root=ws)
        payload = {
            **defn.model_dump(mode="json"),
            "status": status.model_dump(mode="json"),
        }
        if json_out:
            typer.echo(canonical_json_dumps(payload))
            return
        typer.echo(f"{defn.manifest.title} ({defn.manifest.name}) [{defn.manifest.driver}/{defn.manifest.sandbox}]")
        typer.echo(defn.manifest.description)
        typer.echo(
            f"Ready: {status.ready} (api_key={status.api_key_present}, "
            f"binary={status.binary_available}, wrapper={status.wrapper_available})"
        )
        if defn.instructions_markdown:
            typer.echo("\n" + defn.instructions_markdown)

    @agent_app.command("check")
    def agent_check_cmd(
        workspace: Annotated[Path | None, typer.Option("--workspace", "-w", help="Workspace root.")] = None,
        json_out: Annotated[bool, typer.Option("--json", help="Emit JSON contract check report.")] = False,
    ) -> None:
        """Validate all discovered `.md` agent definitions, attribution, and bwrap wrappers."""
        from nuklain.agents import AgentRegistry as _AgentRegistry
        from nuklain.agents import CliAgentRunner as _CliAgentRunner

        ws = (workspace or Path(".")).resolve()
        areg = _AgentRegistry.discover(workspace_root=ws, strict=False)
        errors: dict[str, list[str]] = {
            str(path): [err] for path, err in sorted(areg.discovery_errors.items(), key=lambda kv: str(kv[0]))
        }
        runner = _CliAgentRunner()
        checked: list[str] = []
        for defn in areg.list_agents():
            checked.append(defn.manifest.name)
            errs: list[str] = []
            if ATTRIBUTION not in defn.instructions_markdown and defn.path is not None:
                raw_txt = defn.path.read_text(encoding="utf-8")
                if ATTRIBUTION not in raw_txt:
                    errs.append(f"Missing mandatory attribution in {defn.path}")
            if defn.manifest.driver == "cli_agent" and defn.manifest.sandbox == "bwrap":
                if not defn.manifest.bwrap_wrapper:
                    errs.append("Missing `bwrap_wrapper` for `sandbox='bwrap'`")
                else:
                    try:
                        runner.resolve_wrapper_path(
                            defn.manifest.bwrap_wrapper,
                            workspace_root=ws,
                            defn_path=defn.path,
                        )
                    except FileNotFoundError as exc:
                        errs.append(str(exc))
            if errs:
                errors[defn.manifest.name] = errs

        ok = bool(checked) and not errors
        payload = {"ok": ok, "checked": checked, "errors": errors}
        if json_out:
            typer.echo(canonical_json_dumps(payload))
        elif ok:
            typer.echo(f"OK: {len(checked)} agent definition(s) passed.")
        else:
            for key, msgs in errors.items():
                for msg in msgs:
                    typer.echo(f"FAIL [{key}]: {msg}", err=True)
        if not ok:
            raise typer.Exit(code=1)

    @agent_app.command("doctor")
    def agent_doctor_cmd(
        name: Annotated[
            str | None,
            typer.Argument(help="Optional agent name; checks all discovered agents if omitted."),
        ] = None,
        workspace: Annotated[Path | None, typer.Option("--workspace", "-w", help="Workspace root.")] = None,
        daemon_url: Annotated[str | None, typer.Option("--daemon-url", help="Optional live daemon URL.")] = None,
        daemon_token: Annotated[
            str | None,
            typer.Option("--token", envvar="NUKLAIN_DAEMON_TOKEN", help="Bearer token for `--daemon-url`."),
        ] = None,
        strict: Annotated[
            bool,
            typer.Option("--strict", help="Exit with code 1 if any diagnosed agent is not ready."),
        ] = False,
        json_out: Annotated[bool, typer.Option("--json", help="Emit JSON diagnostics report.")] = False,
    ) -> None:
        """Check CLI binary resolution, credentials, bwrap dry-run, and live `/mcp` handshake."""
        from nuklain.agents import (
            AgentNotFoundError as _AgentNotFoundError,
        )
        from nuklain.agents import (
            diagnose_agent as _diagnose_agent,
        )
        from nuklain.agents import (
            diagnose_all_agents as _diagnose_all_agents,
        )
        from nuklain.agents.doctor import (
            format_doctor_summary_lines as _format_doctor_summary_lines,
        )

        ws = (workspace or Path(".")).resolve()
        try:
            if name is not None:
                reports = [
                    asyncio.run(
                        _diagnose_agent(
                            name,
                            workspace_root=ws,
                            daemon_url=daemon_url,
                            token=daemon_token,
                        )
                    )
                ]
            else:
                reports = asyncio.run(
                    _diagnose_all_agents(
                        workspace_root=ws,
                        daemon_url=daemon_url,
                        token=daemon_token,
                    )
                )
        except _AgentNotFoundError as exc:
            typer.echo(str(exc), err=True)
            raise typer.Exit(code=1) from exc

        all_ready = all(r.ready for r in reports)
        if json_out:
            payload: Any = (
                reports[0].model_dump(mode="json")
                if name is not None and len(reports) == 1
                else {
                    "ready": all_ready,
                    "count": len(reports),
                    "agents": [r.model_dump(mode="json") for r in reports],
                }
            )
            typer.echo(canonical_json_dumps(payload))
        else:
            for r in reports:
                for line in _format_doctor_summary_lines(r):
                    typer.echo(line)
        if strict and not all_ready:
            raise typer.Exit(code=1)

    @agent_app.command("run")
    def agent_run_cmd(
        name: Annotated[str, typer.Argument(help="Agent name from `configs/agents/*.md`.")],
        prompt: Annotated[str, typer.Argument(help="Task prompt to send to the agent.")],
        sandbox: Annotated[Literal["bwrap", "direct"] | None, typer.Option("--sandbox", help="Override sandbox mode.")] = None,
        workspace: Annotated[Path | None, typer.Option("--workspace", "-w", help="Workspace root.")] = None,
        daemon_url: Annotated[str | None, typer.Option("--daemon-url", help="Optional live daemon URL.")] = None,
        daemon_token: Annotated[str | None, typer.Option("--token", envvar="NUKLAIN_DAEMON_TOKEN", help="Bearer token for `--daemon-url`.")] = None,
        json_out: Annotated[bool, typer.Option("--json", help="Emit JSON result.")] = False,
    ) -> None:
        """Execute a declarative `.md` agent (`openai_compat` or `cli_agent`)."""
        from nuklain.agents import AgentNotFoundError as _AgentNotFoundError
        from nuklain.agents import AgentRegistry as _AgentRegistry
        from nuklain.agents import CliAgentRunner as _CliAgentRunner
        from nuklain.agents import CliRunResult as _CliRunResult
        from nuklain.agents import CliStreamEvent as _CliStreamEvent

        ws = (workspace or Path(".")).resolve()
        areg = _AgentRegistry.discover(workspace_root=ws)
        try:
            defn = areg.get(name)
        except _AgentNotFoundError as exc:
            typer.echo(str(exc), err=True)
            raise typer.Exit(code=1) from exc

        if sandbox is not None:
            defn = defn.model_copy(
                update={"manifest": defn.manifest.model_copy(update={"sandbox": sandbox})}
            )

        resolved_url = daemon_url
        resolved_tok = daemon_token
        if resolved_url is None and defn.manifest.attach_mcp:
            disc = discover_daemon_connection(ws)
            if disc is not None:
                resolved_url, resolved_tok = disc

        if defn.manifest.driver == "cli_agent":
            runner = _CliAgentRunner()

            async def _run_cli() -> _CliRunResult:
                final_res: _CliRunResult | None = None
                async for item in runner.stream(
                    defn,
                    prompt,
                    workspace_root=ws,
                    daemon_url=resolved_url,
                    daemon_token=resolved_tok,
                ):
                    if isinstance(item, _CliStreamEvent):
                        if not json_out:
                            typer.echo(item.line)
                    else:
                        final_res = item
                assert final_res is not None
                return final_res

            cli_res = asyncio.run(_run_cli())
            if json_out:
                typer.echo(canonical_json_dumps(cli_res.model_dump(mode="json")))
            if cli_res.returncode != 0:
                raise typer.Exit(code=cli_res.returncode)
            return

        fred = FredAgent(registry=registry, profile_name=defn.manifest.profile, workspace_root=ws)
        ws_ctx = hydrate_workspace_context(workspace_root=ws, open_records=[])
        done, events = asyncio.run(
            fred.run(
                prompt,
                context=ws_ctx,
                agent_name=name,
                daemon_url=resolved_url,
                daemon_token=resolved_tok,
            )
        )
        if json_out:
            typer.echo(
                canonical_json_dumps(
                    {
                        "done": done.model_dump(mode="json"),
                        "events": [ev.model_dump(mode="json") for ev in events],
                    }
                )
            )
        else:
            typer.echo(done.content)


def _is_headless_pytest() -> bool:
    return "pytest" in sys.modules
