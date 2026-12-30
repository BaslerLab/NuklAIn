"""MCPServer (`mcp 2.x`) host exposing ActionSpec tools, `nuklain://docs/*`, and `logs_*`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import inspect
import json
import os
import urllib.error
import urllib.request
from collections.abc import Callable
from pathlib import Path
from typing import Any

from mcp.server.mcpserver import MCPServer
from mcp.server.mcpserver.exceptions import ResourceError, ToolError
from pydantic import BaseModel

from nuklain import ATTRIBUTION, __version__
from nuklain.agents import AgentRegistry
from nuklain.registry.loader import ToolNotFoundError, ToolRegistry, get_default_registry
from nuklain.registry.recorder import (
    BiologicalFailureError,
    ExecutionRecorder,
    resolve_log_store,
)
from nuklain.registry.spec import ActionContext, ActionResult, ActionSpec
from nuklain.resources import resolve_bundled_plugins_dir, resolve_config_dir
from nuklain.storage.protocols import LogStore, RunStatus
from nuklain.ui_config import load_ui_config
from nuklain.wizards import WizardNotFoundError, WizardRegistry


def discover_daemon_connection(workspace_root: Path) -> tuple[str, str | None] | None:
    """Discover and health-check a running UI daemon via `.nuklain/daemon.json` or env vars."""
    candidates: list[tuple[str, str | None]] = []
    env_url = os.environ.get("NUKLAIN_DAEMON_URL", "").strip()
    env_tok = os.environ.get("NUKLAIN_DAEMON_TOKEN", "").strip() or None
    if env_url:
        candidates.append((env_url.rstrip("/"), env_tok))

    session_file = workspace_root.resolve() / ".nuklain" / "daemon.json"
    if session_file.is_file():
        try:
            data = json.loads(session_file.read_text(encoding="utf-8"))
            if isinstance(data, dict) and isinstance(data.get("url"), str) and data["url"].strip():
                tok = str(data.get("token") or "").strip() or env_tok
                candidates.append((str(data["url"]).strip().rstrip("/"), tok))
        except Exception:
            pass

    for url, token in candidates:
        try:
            req = urllib.request.Request(f"{url}/api/health", method="GET")
            with urllib.request.urlopen(req, timeout=1.5) as resp:
                if int(getattr(resp, "status", 200)) == 200:
                    return url, token
        except (urllib.error.URLError, TimeoutError, OSError):
            continue
    return None


def _proxy_daemon_get(
    url: str,
    token: str | None,
    path: str,
) -> dict[str, Any]:
    headers: dict[str, str] = {}
    if token:
        headers["Authorization"] = f"Bearer {token}"
    req = urllib.request.Request(f"{url}{path}", method="GET", headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=10.0) as resp:
            raw = resp.read().decode("utf-8")
            data = json.loads(raw)
            return dict(data) if isinstance(data, dict) else {}
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", errors="replace")
        raise RuntimeError(f"Daemon HTTP {exc.code}: {detail}") from exc


def _proxy_daemon_post(
    url: str,
    token: str | None,
    path: str,
    payload: dict[str, Any],
) -> dict[str, Any]:
    headers = {"Content-Type": "application/json"}
    if token:
        headers["Authorization"] = f"Bearer {token}"
    req = urllib.request.Request(
        f"{url}{path}",
        data=json.dumps(payload).encode("utf-8"),
        method="POST",
        headers=headers,
    )
    try:
        with urllib.request.urlopen(req, timeout=120.0) as resp:
            raw = resp.read().decode("utf-8")
            data = json.loads(raw)
            return dict(data) if isinstance(data, dict) else {}
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", errors="replace")
        raise ToolError(f"Daemon HTTP {exc.code}: {detail}") from exc


def _make_action_tool_fn(
    spec: ActionSpec[Any, Any, Any],
    *,
    registry: ToolRegistry,
    default_workspace: Path,
    default_recorder: ExecutionRecorder | None,
    attached_conn: tuple[str, str | None] | None = None,
) -> Callable[..., ActionResult[Any]]:
    """Build a typed callable for `MCPServer.add_tool` preserving `input_model`/`output_model`."""
    in_model = spec.input_model
    out_model = spec.output_model
    result_type: Any = ActionResult[out_model]  # type: ignore[valid-type]

    def _invoke(
        input: Any,
        settings: dict[str, Any] | None = None,
        settings_file: str | None = None,
        workspace_root: str | None = None,
    ) -> ActionResult[Any]:
        if attached_conn is not None and workspace_root is None:
            daemon_url, daemon_token = attached_conn
            inp_dict = (
                input.model_dump(mode="json")
                if isinstance(input, BaseModel)
                else dict(input)
            )
            try:
                raw_res = _proxy_daemon_post(
                    daemon_url,
                    daemon_token,
                    "/api/mcp/call",
                    {
                        "tool_id": spec.manifest.id,
                        "input": inp_dict,
                        "settings": settings,
                        "settings_file": settings_file,
                    },
                )
                return result_type.model_validate(raw_res)  # type: ignore[no-any-return]
            except ToolError:
                raise
            except Exception as exc:
                raise ToolError(str(exc)) from exc

        ws = Path(workspace_root).resolve() if workspace_root else default_workspace
        active_recorder = (
            default_recorder
            if (default_recorder is not None and workspace_root is None)
            else ExecutionRecorder(workspace_root=ws, registry=registry)
        )
        ctx = ActionContext(workspace_root=ws, surface="mcp")
        try:
            return active_recorder.run_tool(
                spec.manifest.id,
                input,
                settings_overrides=settings,
                settings_file=Path(settings_file) if settings_file else None,
                ctx=ctx,
                registry=registry,
            )
        except (BiologicalFailureError, ValueError, KeyError) as exc:
            raise ToolError(str(exc)) from exc

    _invoke.__name__ = spec.manifest.id
    _invoke.__qualname__ = spec.manifest.id
    _invoke.__annotations__ = {
        "input": in_model,
        "settings": dict[str, Any] | None,
        "settings_file": str | None,
        "workspace_root": str | None,
        "return": result_type,
    }
    _invoke.__signature__ = inspect.Signature(  # type: ignore[attr-defined]
        parameters=[
            inspect.Parameter(
                "input",
                inspect.Parameter.POSITIONAL_OR_KEYWORD,
                annotation=in_model,
            ),
            inspect.Parameter(
                "settings",
                inspect.Parameter.POSITIONAL_OR_KEYWORD,
                default=None,
                annotation=dict[str, Any] | None,
            ),
            inspect.Parameter(
                "settings_file",
                inspect.Parameter.POSITIONAL_OR_KEYWORD,
                default=None,
                annotation=str | None,
            ),
            inspect.Parameter(
                "workspace_root",
                inspect.Parameter.POSITIONAL_OR_KEYWORD,
                default=None,
                annotation=str | None,
            ),
        ],
        return_annotation=result_type,
    )
    return _invoke


def _make_doc_fn(registry: ToolRegistry, tool_id: str) -> Callable[[], str]:
    """Create a static MCP resource reader returning docs + citations for `tool_id`."""

    def _read_doc() -> str:
        try:
            return registry.read_docs(tool_id)
        except ToolNotFoundError as exc:
            raise ResourceError(str(exc)) from exc

    _read_doc.__name__ = f"read_docs_{tool_id}"
    return _read_doc


def create_mcp_server(
    registry: ToolRegistry | None = None,
    *,
    workspace_root: Path | None = None,
    recorder: ExecutionRecorder | None = None,
    attach_ui: bool = False,
    daemon_url: str | None = None,
    daemon_token: str | None = None,
) -> MCPServer:
    """Create a configured `MCPServer` with tools, docs, UI/wizard/agent resources, and optional UI attach."""
    active_registry = registry or get_default_registry()
    default_ws = (workspace_root or Path(".")).resolve()
    attached_conn: tuple[str, str | None] | None = None
    if daemon_url and daemon_url.strip():
        attached_conn = (daemon_url.strip().rstrip("/"), daemon_token)
    elif attach_ui:
        attached_conn = discover_daemon_connection(default_ws)
        if attached_conn is None:
            raise RuntimeError(
                f"No running NuklAIn UI daemon found for workspace `{default_ws}`. Start `nkl ui` first."
            )

    server = MCPServer(
        name="nuklain",
        title="NuklAIn MCP Server",
        description=f"Deterministic sequence manipulation & Fred copilot MCP server. {ATTRIBUTION}",
        instructions=(
            "Consult `nuklain://docs/<tool_id>` before calling unfamiliar tools. "
            "Prefer handle-first inspection via `seq_inspect` instead of reading raw DNA sequences. "
            f"{ATTRIBUTION}"
        ),
        version=__version__,
    )

    for spec in active_registry.list_tools():
        settings_props = list(spec.settings_model.model_fields.keys())
        desc = (
            f"{spec.manifest.summary} "
            f"[category={spec.manifest.category}, ui_view={spec.manifest.ui_view}, "
            f"docs=nuklain://docs/{spec.manifest.id}, settings_keys={settings_props}]"
        )
        tool_fn = _make_action_tool_fn(
            spec,
            registry=active_registry,
            default_workspace=default_ws,
            default_recorder=recorder,
            attached_conn=attached_conn,
        )
        server.add_tool(
            tool_fn,
            name=spec.manifest.id,
            title=spec.manifest.id,
            description=desc,
        )

        static_uri = f"nuklain://docs/{spec.manifest.id}"
        server.resource(
            static_uri,
            name=f"docs_{spec.manifest.id}",
            title=f"{spec.manifest.id} documentation",
            description=f"README and scientific citations for `{spec.manifest.id}`.",
            mime_type="text/markdown",
        )(_make_doc_fn(active_registry, spec.manifest.id))

    @server.resource(
        "nuklain://docs/{tool_id}",
        name="tool_documentation",
        title="Tool Documentation Resource",
        description="Read a tool or plugin README.md and manifest.toml scientific citations.",
        mime_type="text/markdown",
    )
    def read_tool_doc_template(tool_id: str) -> str:
        if not active_registry.has(tool_id):
            raise ResourceError(f"Unknown tool documentation URI: nuklain://docs/{tool_id}")
        return active_registry.read_docs(tool_id)

    def _get_store(ws_arg: str | None) -> tuple[LogStore, Path]:
        ws = Path(ws_arg).resolve() if ws_arg else default_ws
        if recorder is not None and ws_arg is None:
            return recorder.log_store, ws
        return resolve_log_store(ws), ws

    @server.tool(
        name="logs_query",
        description="Query recent structured NuklAIn execution log records.",
    )
    def logs_query(
        tool_id: str | None = None,
        status: RunStatus | None = None,
        errors_only: bool = False,
        limit: int = 25,
        workspace_root: str | None = None,
    ) -> dict[str, Any]:
        store, _ = _get_store(workspace_root)
        if errors_only and status is None:
            pool = store.query(tool_id=tool_id, status=None, limit=max(limit * 10, 500))
            rows = [r for r in pool if r.status != "ok"][:limit]
        else:
            rows = list(store.query(tool_id=tool_id, status=status, limit=limit))
        records = [r.model_dump(mode="json") for r in rows]
        return {"records": records, "total_count": len(records)}

    @server.tool(
        name="logs_stats",
        description="Aggregate per-tool execution counts, error rates, and p50/p95 latencies.",
    )
    def logs_stats(workspace_root: str | None = None) -> dict[str, Any]:
        store, _ = _get_store(workspace_root)
        stats = store.stats_by_tool()
        total = sum(int(entry.get("count", 0)) for entry in stats.values())
        return {"stats": stats, "total_count": total}

    @server.tool(
        name="logs_replay",
        description="Deterministically replay a previously recorded execution run by `run_id`.",
    )
    def logs_replay(run_id: str, workspace_root: str | None = None) -> dict[str, Any]:
        store, ws = _get_store(workspace_root)
        active_rec = (
            recorder
            if (recorder is not None and workspace_root is None)
            else ExecutionRecorder(log_store=store, workspace_root=ws, registry=active_registry)
        )
        try:
            res = active_rec.replay(
                run_id,
                registry=active_registry,
                surface="mcp",
                workspace_root=ws,
            )
            return res.model_dump(mode="json")
        except (KeyError, ValueError, BiologicalFailureError) as exc:
            raise ToolError(str(exc)) from exc
        except Exception as exc:
            raise ToolError(f"Replayed run `{run_id}` reproduced {type(exc).__name__}: {exc}") from exc

    def _build_wizard_registry(ws_path: Path | None) -> WizardRegistry:
        base_ws = (ws_path or Path(".")).resolve()
        dirs: list[Path] = []
        for rel in ("configs/wizards", "plugins/wizards", ".nuklain/wizards"):
            cand = base_ws / rel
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
        return WizardRegistry(
            wizards_dirs=dirs or None,
            repo_root=base_ws,
            tool_registry=active_registry,
        )

    @server.resource("nuklain://ui/settings", mime_type="application/json")
    def read_ui_settings() -> str:
        ws_cfg = (workspace_root or Path(".")).resolve() / "configs"
        cfg_dir = (
            ws_cfg
            if (ws_cfg / "ui_settings.toml").is_file()
            or (ws_cfg / "ui_palettes.toml").is_file()
            or (ws_cfg / "ui_keybindings.toml").is_file()
            else None
        )
        bundle = load_ui_config(cfg_dir)
        return json.dumps(bundle.model_dump(mode="json"), indent=2)

    @server.resource("nuklain://wizards", mime_type="application/json")
    def list_wizard_resources() -> str:
        wreg = _build_wizard_registry(workspace_root)
        items = [
            {
                "wizard_id": d.manifest.wizard_id,
                "title": d.manifest.title,
                "category": d.manifest.category,
                "summary": d.manifest.summary,
                "version": d.manifest.version,
                "driver": d.manifest.driver,
                "steps": [s.id for s in d.manifest.steps],
                "tags": list(d.manifest.tags),
            }
            for d in wreg.list_wizards()
        ]
        return json.dumps({"wizards": items, "attribution": ATTRIBUTION}, indent=2)

    @server.resource("nuklain://wizards/{wizard_id}", mime_type="application/json")
    def read_wizard_resource(wizard_id: str) -> str:
        wreg = _build_wizard_registry(workspace_root)
        try:
            defn = wreg.get_wizard(wizard_id)
        except WizardNotFoundError as exc:
            raise ResourceError(str(exc)) from exc
        payload = defn.model_dump(mode="json")
        if defn.readme_path is not None and defn.readme_path.is_file():
            payload["readme_markdown"] = defn.readme_path.read_text(encoding="utf-8")
        return json.dumps(payload, indent=2)

    @server.resource("nuklain://ui/state", mime_type="application/json")
    def read_ui_state_resource() -> str:
        if attached_conn is not None:
            try:
                data = _proxy_daemon_get(attached_conn[0], attached_conn[1], "/api/ui/state")
                return json.dumps(data, indent=2)
            except Exception as exc:
                raise ResourceError(str(exc)) from exc
        ws_cfg = default_ws / "configs"
        cfg_dir = (
            ws_cfg
            if any(
                (ws_cfg / fname).is_file()
                for fname in ("ui_settings.toml", "ui_palettes.toml", "ui_keybindings.toml")
            )
            else None
        )
        bundle = load_ui_config(cfg_dir)
        return json.dumps(
            {
                "workspace_root": str(default_ws),
                "attached": False,
                "active_construct_id": None,
                "open_constructs": [],
                "ui_settings": bundle.model_dump(mode="json"),
            },
            indent=2,
        )

    @server.resource("nuklain://agents", mime_type="application/json")
    def read_agents_resource() -> str:
        areg = AgentRegistry.discover(workspace_root=default_ws)
        items = [s.model_dump(mode="json") for s in areg.list_statuses(workspace_root=default_ws)]
        return json.dumps(
            {"agents": items, "count": len(items), "attribution": ATTRIBUTION},
            indent=2,
        )

    return server
