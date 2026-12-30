"""Tool execution, Streamable HTTP MCP, docs catalog, and UI config/command routes.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import asyncio
import json
import os
import secrets
import time
from collections.abc import Mapping
from pathlib import Path
from typing import Annotated, Any

from fastapi import APIRouter, Body, Depends, HTTPException, Query, Request
from fastapi.responses import Response, StreamingResponse
from pydantic import BaseModel, ValidationError

from nuklain import ATTRIBUTION, __version__
from nuklain.agent.guards import build_compact_mcp_tools, compact_tool_result_for_llm
from nuklain.daemon.construct_resolver import (
    normalize_agent_tool_args,
    resolve_construct_inputs,
)
from nuklain.daemon.routes._deps import (
    DaemonState,
    DaemonStateDep,
    _build_daemon_wizard_registry,
    _resolve_daemon_ui_config_dir,
    require_bearer,
    require_bearer_or_query_token,
)
from nuklain.journal import ChangeJournal
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import (
    BiologicalFailureError,
    InvalidToolArgumentError,
)
from nuklain.registry.spec import ActionContext
from nuklain.resources import resolve_docs_path
from nuklain.storage.protocols import SurfaceType
from nuklain.tools.ui_control.schema import UIControlInput
from nuklain.ui_config import UiConfigBundle, load_ui_config, update_ui_config
from nuklain.wizards import WizardRegistry


class ToolInvokeRequest(BaseModel):
    """JSON body accepted by `POST /api/tools/{tool_id}`."""

    input: dict[str, Any]
    settings: dict[str, Any] | None = None
    settings_file: str | None = None
    surface: SurfaceType = "gui"


class McpCallRequest(BaseModel):
    """JSON body accepted by `POST /api/mcp/call` for live UI-attached MCP execution."""

    tool_id: str
    input: dict[str, Any] = {}
    settings: dict[str, Any] | None = None
    settings_file: str | None = None


_CURATED_DOCS_PAGES: dict[str, dict[str, str]] = {
    "guide:quickstart": {
        "title": "NuklAIn Workbench Quickstart",
        "category": "guide",
        "summary": "Open/create constructs, click primers for 2-click PCR, run cloning wizards, and ask Fred.",
        "markdown": (
            "# NuklAIn Workbench Quickstart\n\n"
            "1. **Open or Create Constructs**: Use `File -> Open Local File`, drag-and-drop `.dna/.gb/.fa/.nkl`, or click `Demo Construct`.\n"
            "2. **2-Click Primer PCR**: Click two opposing primers on the Circular Map, Linear Map, or Sequence Editor, then click **Run PCR** in the Primer Action Bar.\n"
            "3. **Run Cloning Wizards**: Open the **Wizards** menu for dedicated 4-step workflows (PCR, Restriction/Ligation, Gibson/HiFi, Golden Gate MoClo, 3D Mutagenesis, CRISPR HDR, Verification, HT Campaigns).\n"
            "4. **Ask Fred**: Ask Fred in the right/bottom dock (`Ctrl+Shift+F` for wide view) to design primers, change `configs/ui_settings.toml` colors/fonts, or run pipelines with full ChangeJournal Undo (`Ctrl+Z`).\n"
        ),
    },
    "guide:ui-settings": {
        "title": "Plain-Text UI & Wizard Settings",
        "category": "guide",
        "summary": "All UI layout, palettes, keybindings, sandbox policy, and wizard rules are stored in TOML.",
        "markdown": (
            "# Plain-Text TOML Configuration\n\n"
            "- `configs/ui_settings.toml` — dock widths, split ratios, default panes, translation mode, primer geometry.\n"
            "- `configs/ui_palettes.toml` — surface/accent/feature/plate heatmap colors.\n"
            "- `configs/ui_keybindings.toml` — keyboard shortcuts (`Ctrl+K`, `Ctrl+O`, `Ctrl+S`, `Ctrl+F`, `F1`).\n"
            "- `configs/sandbox.toml` — Bubblewrap (`bwrap`) isolation & protected paths.\n"
            "- `configs/wizards/<wizard_id>/wizard.toml` & `settings.toml` — declarative multi-step wizards.\n\n"
            "Edits on disk automatically hot-reload into the open browser session.\n"
        ),
    },
    "guide:fred-autonomy": {
        "title": "Autonomous Fred & ChangeJournal Undo",
        "category": "guide",
        "summary": "How Fred operates across UI and `nkl fred` CLI with reversible workspace snapshots.",
        "markdown": (
            "# Autonomous Fred & ChangeJournal Undo\n\n"
            "Fred executes deterministic molecular biology tools (`ui_control`, `wizard_run`, `workspace_ops`, `digest`, `pcr`, `crispr_design`, etc.) without interrupting with confirmation dialogs.\n\n"
            "- **In-Memory Constructs**: Fred sees open browser construct tabs automatically via `ConstructResolver`.\n"
            "- **Sandbox**: Subprocess commands and file edits are confined inside `WorkspaceSandbox` (`bwrap` when kernel namespaces permit, scoped fallback otherwise).\n"
            "- **1-Click Rollback**: Every turn commits a `ChangeJournal` transaction (`nkl journal list`, `nkl journal undo`, `nkl fred --undo-last`, or the Undo drawer in the UI).\n"
        ),
    },
}


def _build_docs_catalog(
    ws: Path,
    active_registry: ToolRegistry,
    wreg: WizardRegistry,
) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    """Collect indexed markdown documentation across guides, tools, wizards, and wave docs."""
    items: list[dict[str, Any]] = []
    pages: dict[str, dict[str, Any]] = {}

    for doc_id, meta in _CURATED_DOCS_PAGES.items():
        items.append(
            {
                "id": doc_id,
                "title": meta["title"],
                "category": meta["category"],
                "summary": meta["summary"],
            }
        )
        pages[doc_id] = {
            "id": doc_id,
            "title": meta["title"],
            "category": meta["category"],
            "markdown": meta["markdown"],
            "path": None,
        }

    for defn in wreg.list_wizards():
        doc_id = f"wizard:{defn.manifest.wizard_id}"
        items.append(
            {
                "id": doc_id,
                "title": f"{defn.manifest.title} ({defn.manifest.wizard_id})",
                "category": "wizard",
                "summary": defn.manifest.summary,
            }
        )
        md_text = (
            defn.readme_path.read_text(encoding="utf-8")
            if defn.readme_path is not None and defn.readme_path.is_file()
            else f"# {defn.manifest.title}\n\n{defn.manifest.summary}\n"
        )
        pages[doc_id] = {
            "id": doc_id,
            "title": defn.manifest.title,
            "category": "wizard",
            "markdown": md_text,
            "path": str(defn.readme_path) if defn.readme_path else None,
        }

    for spec in sorted(active_registry.list_tools(), key=lambda s: s.manifest.id):
        doc_id = f"tool:{spec.manifest.id}"
        title = f"Tool: {spec.manifest.id} (`nkl {spec.manifest.cli_name}`)"
        items.append(
            {
                "id": doc_id,
                "title": title,
                "category": "tool",
                "summary": spec.manifest.summary,
            }
        )
        md_text = (
            spec.readme_path.read_text(encoding="utf-8")
            if spec.readme_path is not None and spec.readme_path.is_file()
            else f"# `{spec.manifest.id}`\n\n{spec.manifest.summary}\n"
        )
        pages[doc_id] = {
            "id": doc_id,
            "title": title,
            "category": "tool",
            "markdown": md_text,
            "path": str(spec.readme_path) if spec.readme_path else None,
        }

    waves_dir = resolve_docs_path("docs/waves")
    if waves_dir is not None and waves_dir.is_dir():
        for md_file in sorted(waves_dir.glob("*.md")):
            doc_id = f"wave:{md_file.stem}"
            title = f"Documentation: {md_file.stem.replace('_', ' ').title()}"
            items.append(
                {
                    "id": doc_id,
                    "title": title,
                    "category": "architecture",
                    "summary": f"Wave engineering documentation ({md_file.name})",
                }
            )
            pages[doc_id] = {
                "id": doc_id,
                "title": title,
                "category": "architecture",
                "markdown": md_file.read_text(encoding="utf-8"),
                "path": str(md_file),
            }

    return items, pages


async def run_mcp_tool_call(
    ctx: DaemonState,
    tool_id: str,
    raw_input: dict[str, Any],
    *,
    settings: dict[str, Any] | None = None,
    settings_file: str | None = None,
) -> dict[str, Any]:
    active_registry = ctx.registry
    active_recorder = ctx.recorder
    ws = ctx.ws
    api = ctx.api
    if not active_registry.has(tool_id):
        raise KeyError(f"Unknown tool: `{tool_id}`")
    open_map: dict[str, dict[str, Any]] = {
        cid: rec.model_dump(mode="json", by_alias=True)
        for cid, rec in api.state.open_records.items()
    }
    eph_map: dict[str, dict[str, Any]] = {
        cid: dict(rec)
        for cid, rec in getattr(api.state, "ephemeral_records", {}).items()
    }
    cleaned_input = dict(raw_input)
    eff_settings = dict(settings) if settings else None
    spec = active_registry.get(tool_id)
    in_fields = set(spec.input_model.model_fields.keys())
    set_fields = set(spec.settings_model.model_fields.keys())
    if isinstance(cleaned_input.get("input"), Mapping) and "input" not in in_fields:
        raw_nested_settings = cleaned_input.get("settings")
        if eff_settings is None and isinstance(raw_nested_settings, Mapping):
            eff_settings = dict(raw_nested_settings)
        cleaned_input = dict(cleaned_input["input"])
    if eff_settings is None:
        extracted: dict[str, Any] = {}
        for k in list(cleaned_input.keys()):
            if k in set_fields and k not in in_fields:
                extracted[k] = cleaned_input.pop(k)
        if extracted:
            eff_settings = extracted

    norm_input, norm_settings, _norm_notes = normalize_agent_tool_args(
        tool_id,
        cleaned_input,
        spec=spec,
    )
    if norm_settings:
        eff_settings = {**(eff_settings or {}), **dict(norm_settings)}

    resolved_input, _notes = resolve_construct_inputs(
        tool_id,
        norm_input,
        open_records=open_map,
        active_construct_id=getattr(api.state, "active_construct_id", None),
        workspace_root=ws,
        ephemeral_records=eph_map,
    )
    cfg_dir = _resolve_daemon_ui_config_dir(
        ws, write=(tool_id == "ui_control" and resolved_input.get("action") == "update_settings")
    )
    old_env = os.environ.get("NUKLAIN_CONFIG_DIR")
    if cfg_dir is not None:
        os.environ["NUKLAIN_CONFIG_DIR"] = str(cfg_dir)
    try:
        action_ctx = ActionContext(workspace_root=ws, surface="mcp")
        res = await asyncio.to_thread(
            active_recorder.run_tool,
            tool_id,
            resolved_input,
            settings_overrides=eff_settings,
            settings_file=Path(settings_file) if settings_file else None,
            ctx=action_ctx,
            registry=active_registry,
        )
    except InvalidToolArgumentError as exc:
        return {
            "tool_id": tool_id,
            "status": "validation_error",
            "error": str(exc),
        }
    finally:
        if old_env is None:
            os.environ.pop("NUKLAIN_CONFIG_DIR", None)
        else:
            os.environ["NUKLAIN_CONFIG_DIR"] = old_env

    res_dict = res.model_dump(mode="json")
    op_str = str(resolved_input.get("operation") or "") or None
    out_path_str = (
        str(resolved_input.get("output_path"))
        if resolved_input.get("output_path") is not None
        else None
    )
    await ctx.sync_tool_output_to_ui(
        tool_id,
        res_dict.get("output"),
        cfg_dir,
        operation=op_str,
        explicit_output_path=out_path_str,
    )
    return res_dict


def resolve_or_create_mcp_session(
    ctx: DaemonState,
    request: Request,
    *,
    force_new: bool = False,
) -> str:
    incoming = (request.headers.get("mcp-session-id") or "").strip()
    if incoming and not force_new:
        ctx.api.state.mcp_sessions.setdefault(incoming, {"created_at": time.time()})
        return incoming
    new_id = f"nkl-mcp-{secrets.token_hex(12)}"
    ctx.api.state.mcp_sessions[new_id] = {"created_at": time.time()}
    return new_id


async def handle_mcp_rpc(ctx: DaemonState, msg: Any) -> dict[str, Any] | None:
    if not isinstance(msg, dict):
        return {
            "jsonrpc": "2.0",
            "id": None,
            "error": {"code": -32600, "message": "Invalid Request"},
        }
    req_id = msg.get("id")
    method = str(msg.get("method") or "")
    raw_params = msg.get("params")
    params: dict[str, Any] = raw_params if isinstance(raw_params, dict) else {}

    if method.startswith("notifications/") or req_id is None:
        return None

    if method == "initialize":
        req_proto = str(params.get("protocolVersion") or "").strip()
        supported = {"2024-11-05", "2025-03-26", "2025-06-18"}
        proto = req_proto if req_proto in supported else "2025-03-26"
        result: dict[str, Any] = {
            "protocolVersion": proto,
            "capabilities": {"tools": {"listChanged": False}, "resources": {}},
            "serverInfo": {"name": "nuklain", "version": __version__},
        }
        return {"jsonrpc": "2.0", "id": req_id, "result": result}

    if method == "ping":
        return {"jsonrpc": "2.0", "id": req_id, "result": {}}

    if method == "tools/list":
        tools_list = build_compact_mcp_tools(ctx.registry)
        return {"jsonrpc": "2.0", "id": req_id, "result": {"tools": tools_list}}

    if method == "tools/call":
        tool_name = str(params.get("name") or "").strip()
        raw_args = params.get("arguments")
        arg_dict = dict(raw_args) if isinstance(raw_args, dict) else {}
        try:
            res_dict = await run_mcp_tool_call(ctx, tool_name, arg_dict)
            compact_res = compact_tool_result_for_llm(
                tool_name,
                res_dict,
                workspace_root=ctx.ws,
            )
            return {
                "jsonrpc": "2.0",
                "id": req_id,
                "result": {
                    "content": [
                        {"type": "text", "text": json.dumps(compact_res, default=str)}
                    ],
                    "isError": res_dict.get("status") in {"error", "validation_error", "biological_failure"},
                },
            }
        except Exception as exc:
            return {
                "jsonrpc": "2.0",
                "id": req_id,
                "result": {
                    "content": [
                        {"type": "text", "text": f"{type(exc).__name__}: {exc}"}
                    ],
                    "isError": True,
                },
            }

    if method == "resources/list":
        resources = [
            {
                "uri": f"nuklain://constructs/{rec.id}",
                "name": rec.name or rec.id,
                "mimeType": "application/json",
            }
            for rec in ctx.api.state.open_records.values()
        ]
        return {"jsonrpc": "2.0", "id": req_id, "result": {"resources": resources}}

    if method == "resources/read":
        uri = str(params.get("uri") or "")
        prefix = "nuklain://constructs/"
        if uri.startswith(prefix):
            cid = uri[len(prefix) :]
            if cid in ctx.api.state.open_records:
                rec = ctx.api.state.open_records[cid]
                return {
                    "jsonrpc": "2.0",
                    "id": req_id,
                    "result": {
                        "contents": [
                            {
                                "uri": uri,
                                "mimeType": "application/json",
                                "text": json.dumps(rec.model_dump(mode="json", by_alias=True)),
                            }
                        ]
                    },
                }
        return {
            "jsonrpc": "2.0",
            "id": req_id,
            "error": {"code": -32602, "message": f"Resource not found: `{uri}`"},
        }

    return {
        "jsonrpc": "2.0",
        "id": req_id,
        "error": {"code": -32601, "message": f"Method not found: `{method}`"},
    }


async def internal_mcp_probe(ctx: DaemonState) -> dict[str, Any]:
    sess_id = f"nkl-mcp-probe-{secrets.token_hex(8)}"
    ctx.api.state.mcp_sessions[sess_id] = {"created_at": time.time()}
    rpc_res = await handle_mcp_rpc(
        ctx,
        {
            "jsonrpc": "2.0",
            "id": "doctor-probe",
            "method": "initialize",
            "params": {
                "protocolVersion": "2025-03-26",
                "capabilities": {},
                "clientInfo": {"name": "nuklain-daemon-doctor", "version": __version__},
            },
        },
    )
    ok = isinstance(rpc_res, dict) and "result" in rpc_res and not rpc_res.get("error")
    return {
        "ok": ok,
        "session_id": sess_id,
        "detail": (
            f"Live daemon `/mcp` initialize handshake succeeded (session `{sess_id}`)."
            if ok
            else "Daemon `/mcp` initialize handshake failed."
        ),
    }


router = APIRouter()


@router.get("/api/tools", dependencies=[Depends(require_bearer)])
def list_tools(ctx: DaemonStateDep) -> dict[str, Any]:
    tools_payload: list[dict[str, Any]] = []
    for entry in ctx.registry.list_entries():
        spec = entry.spec
        tools_payload.append(
            {
                "tool_id": spec.manifest.id,
                "cli_name": spec.manifest.cli_name,
                "version": spec.manifest.version,
                "category": spec.manifest.category,
                "summary": spec.manifest.summary,
                "deterministic": spec.manifest.deterministic,
                "ui_view": spec.manifest.ui_view,
                "is_plugin": entry.source == "plugin",
                "scientific_sources": [
                    src.model_dump(mode="json") for src in spec.manifest.scientific_sources
                ],
                "input_schema": spec.input_model.model_json_schema(),
                "settings_schema": spec.settings_model.model_json_schema(),
                "output_schema": spec.output_model.model_json_schema(),
            }
        )
    return {"tools": tools_payload, "count": len(tools_payload)}


@router.post("/api/tools/{tool_id}", dependencies=[Depends(require_bearer)])
async def invoke_tool(
    tool_id: str,
    body: ToolInvokeRequest,
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    active_registry = ctx.registry
    active_recorder = ctx.recorder
    ws = ctx.ws
    if not active_registry.has(tool_id):
        raise HTTPException(status_code=404, detail=f"Unknown tool: `{tool_id}`")

    action_ctx = ActionContext(workspace_root=ws, surface=body.surface)
    cfg_dir = _resolve_daemon_ui_config_dir(
        ws,
        write=(
            tool_id == "ui_control"
            and isinstance(body.input, dict)
            and body.input.get("action") == "update_settings"
        ),
    )
    old_env = os.environ.get("NUKLAIN_CONFIG_DIR")
    if tool_id == "ui_control" and cfg_dir is not None:
        os.environ["NUKLAIN_CONFIG_DIR"] = str(cfg_dir)
    try:
        res = await asyncio.to_thread(
            active_recorder.run_tool,
            tool_id,
            body.input,
            settings_overrides=body.settings,
            settings_file=Path(body.settings_file) if body.settings_file else None,
            ctx=action_ctx,
            registry=active_registry,
        )
        res_dict = res.model_dump(mode="json")
    except ValidationError as exc:
        raise HTTPException(status_code=422, detail=exc.errors()) from exc
    except (BiologicalFailureError, ValueError, KeyError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    finally:
        if tool_id == "ui_control":
            if old_env is None:
                os.environ.pop("NUKLAIN_CONFIG_DIR", None)
            else:
                os.environ["NUKLAIN_CONFIG_DIR"] = old_env

    await ctx.sync_tool_output_to_ui(tool_id, res_dict.get("output"), cfg_dir)
    return res_dict


@router.get("/api/ui/settings", dependencies=[Depends(require_bearer)])
def get_ui_settings(ctx: DaemonStateDep) -> dict[str, Any]:
    cfg_dir = _resolve_daemon_ui_config_dir(ctx.ws, write=False)
    bundle = load_ui_config(cfg_dir)
    ctx.api.state.ui_config_version = bundle.version
    return {"settings": bundle.model_dump(mode="json"), "version": bundle.version}


@router.patch("/api/ui/settings", dependencies=[Depends(require_bearer)])
async def patch_ui_settings(
    payload: Annotated[dict[str, Any], Body(...)],
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    if not isinstance(payload, dict):
        raise HTTPException(status_code=400, detail="PATCH body must be a JSON object.")
    if isinstance(payload.get("patch"), dict):
        patch_dict = dict(payload["patch"])
        actor = str(payload.get("actor") or "ui")
        summary = str(payload.get("summary") or "Update plain-text UI settings")
    else:
        patch_dict = {
            k: v for k, v in payload.items() if k not in {"persist", "actor", "summary", "version"}
        }
        actor = str(payload.get("actor") or "ui")
        summary = str(payload.get("summary") or "Update plain-text UI settings")
    if not patch_dict:
        raise HTTPException(status_code=400, detail="No UI setting fields provided to update.")
    cfg_dir = _resolve_daemon_ui_config_dir(ctx.ws, write=True)
    try:
        bundle = update_ui_config(
            patch_dict,
            config_dir=cfg_dir,
            journal=ChangeJournal(ctx.ws),
            actor=actor,
            summary=summary,
        )
    except (ValidationError, ValueError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    dumped = bundle.model_dump(mode="json")
    ctx.api.state.ui_config_version = bundle.version
    await ctx.broadcast_ws({"type": "ui_settings_updated", "settings": dumped})
    return {"settings": dumped, "version": bundle.version}


@router.post("/api/ui/settings/reset", dependencies=[Depends(require_bearer)])
async def reset_ui_settings(ctx: DaemonStateDep) -> dict[str, Any]:
    cfg_dir = _resolve_daemon_ui_config_dir(ctx.ws, write=True)
    defaults = UiConfigBundle().model_dump(mode="json", exclude={"version"})
    bundle = update_ui_config(
        defaults,
        config_dir=cfg_dir,
        journal=ChangeJournal(ctx.ws),
        actor="ui",
        summary="Reset plain-text UI settings to defaults",
    )
    dumped = bundle.model_dump(mode="json")
    ctx.api.state.ui_config_version = bundle.version
    await ctx.broadcast_ws({"type": "ui_settings_updated", "settings": dumped})
    return {"settings": dumped, "version": bundle.version}


@router.post("/api/ui/command", dependencies=[Depends(require_bearer)])
async def dispatch_ui_command(
    body: UIControlInput,
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    ws = ctx.ws
    cfg_dir = _resolve_daemon_ui_config_dir(
        ws, write=(body.action == "update_settings")
    )
    old_env = os.environ.get("NUKLAIN_CONFIG_DIR")
    if cfg_dir is not None:
        os.environ["NUKLAIN_CONFIG_DIR"] = str(cfg_dir)
    try:
        action_ctx = ActionContext(workspace_root=ws, surface="gui")
        res = ctx.recorder.run_tool(
            "ui_control",
            body.model_dump(exclude_none=True),
            ctx=action_ctx,
        )
    except (ValidationError, ValueError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    except BiologicalFailureError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    finally:
        if old_env is None:
            os.environ.pop("NUKLAIN_CONFIG_DIR", None)
        else:
            os.environ["NUKLAIN_CONFIG_DIR"] = old_env

    res_json: dict[str, Any] = dict(res.model_dump(mode="json"))
    out_data = res_json.get("output") or {}
    if body.action == "select_construct" and body.construct_id and body.construct_id in ctx.api.state.open_records:
        ctx.api.state.active_construct_id = body.construct_id
    await ctx.sync_tool_output_to_ui("ui_control", out_data, cfg_dir)
    return res_json


@router.get("/api/docs/index", dependencies=[Depends(require_bearer)])
def docs_index_route(ctx: DaemonStateDep) -> dict[str, Any]:
    wreg = _build_daemon_wizard_registry(ctx.ws, ctx.registry)
    items, _ = _build_docs_catalog(ctx.ws, ctx.registry, wreg)
    bundle = load_ui_config(_resolve_daemon_ui_config_dir(ctx.ws, write=False))
    return {
        "items": items,
        "keybindings": bundle.keybindings.bindings,
        "attribution": ATTRIBUTION,
    }


@router.get("/api/docs/page", dependencies=[Depends(require_bearer)])
def docs_page_route(
    ctx: DaemonStateDep,
    id: str = Query(..., description="Document ID from `/api/docs/index`."),
) -> dict[str, Any]:
    wreg = _build_daemon_wizard_registry(ctx.ws, ctx.registry)
    _, pages = _build_docs_catalog(ctx.ws, ctx.registry, wreg)
    page = pages.get(id)
    if page is None:
        raise HTTPException(status_code=404, detail=f"Documentation page `{id}` not found.")
    return page


@router.get("/api/ui/state", dependencies=[Depends(require_bearer)])
def get_ui_state_route(ctx: DaemonStateDep) -> dict[str, Any]:
    cfg_dir = _resolve_daemon_ui_config_dir(ctx.ws, write=False)
    bundle = load_ui_config(cfg_dir)
    constructs = [
        {
            "id": rec.id,
            "name": rec.name,
            "molecule": rec.molecule,
            "topology": rec.topology,
            "length": rec.current.length,
            "sha256": rec.current.sha256,
            "head_op": rec.head_op,
            "feature_count": len(rec.current.features),
            "primer_count": len(rec.current.primers),
        }
        for rec in ctx.api.state.open_records.values()
    ]
    return {
        "workspace_root": str(ctx.ws),
        "active_construct_id": getattr(ctx.api.state, "active_construct_id", None),
        "active_agent": getattr(ctx.api.state, "active_agent_name", "fred-local"),
        "open_constructs": constructs,
        "ui_context": dict(getattr(ctx.api.state, "latest_ui_context", {})),
        "ui_settings": bundle.model_dump(mode="json"),
    }


@router.get("/api/ui/diagnostics", dependencies=[Depends(require_bearer)])
def get_ui_diagnostics_route(ctx: DaemonStateDep) -> dict[str, Any]:
    return dict(getattr(ctx.api.state, "latest_ui_diagnostics", {}))


@router.post("/api/ui/diagnostics", dependencies=[Depends(require_bearer)])
def post_ui_diagnostics_route(
    payload: Annotated[dict[str, Any], Body(...)],
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    if not isinstance(payload, dict):
        raise HTTPException(status_code=400, detail="Diagnostics payload must be a JSON object.")
    ctx.api.state.latest_ui_diagnostics = dict(payload)
    return {"stored": True, "diagnostics": ctx.api.state.latest_ui_diagnostics}


@router.post("/api/mcp/call", dependencies=[Depends(require_bearer)])
async def mcp_call_route(
    body: McpCallRequest,
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    active_registry = ctx.registry
    ws = ctx.ws
    api = ctx.api
    if not active_registry.has(body.tool_id):
        raise HTTPException(status_code=404, detail=f"Unknown tool: `{body.tool_id}`")
    norm_input, norm_settings, _norm_notes = normalize_agent_tool_args(
        body.tool_id,
        dict(body.input),
        spec=active_registry.get(body.tool_id),
    )
    eff_settings = dict(norm_settings) if norm_settings else None
    if body.settings:
        eff_settings = {**(eff_settings or {}), **dict(body.settings)}
    open_map: dict[str, dict[str, Any]] = {
        cid: rec.model_dump(mode="json", by_alias=True)
        for cid, rec in api.state.open_records.items()
    }
    eph_map: dict[str, dict[str, Any]] = {
        cid: dict(rec)
        for cid, rec in getattr(api.state, "ephemeral_records", {}).items()
    }
    try:
        resolved_input, _notes = resolve_construct_inputs(
            body.tool_id,
            norm_input,
            open_records=open_map,
            active_construct_id=getattr(api.state, "active_construct_id", None),
            workspace_root=ws,
            ephemeral_records=eph_map,
        )
    except (ValueError, KeyError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    cfg_dir = _resolve_daemon_ui_config_dir(
        ws, write=(body.tool_id == "ui_control" and resolved_input.get("action") == "update_settings")
    )
    old_env = os.environ.get("NUKLAIN_CONFIG_DIR")
    if cfg_dir is not None:
        os.environ["NUKLAIN_CONFIG_DIR"] = str(cfg_dir)
    try:
        action_ctx = ActionContext(workspace_root=ws, surface="mcp")
        res = ctx.recorder.run_tool(
            body.tool_id,
            resolved_input,
            settings_overrides=eff_settings,
            settings_file=Path(body.settings_file) if body.settings_file else None,
            ctx=action_ctx,
            registry=active_registry,
        )
    except InvalidToolArgumentError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    except ValidationError as exc:
        raise HTTPException(status_code=422, detail=exc.errors()) from exc
    except (BiologicalFailureError, ValueError, KeyError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    finally:
        if old_env is None:
            os.environ.pop("NUKLAIN_CONFIG_DIR", None)
        else:
            os.environ["NUKLAIN_CONFIG_DIR"] = old_env

    res_dict = res.model_dump(mode="json")
    op_str = str(resolved_input.get("operation") or "") or None
    out_path_str = (
        str(resolved_input.get("output_path"))
        if resolved_input.get("output_path") is not None
        else None
    )
    await ctx.sync_tool_output_to_ui(
        body.tool_id,
        res_dict.get("output"),
        cfg_dir,
        operation=op_str,
        explicit_output_path=out_path_str,
    )
    return res_dict


@router.get("/mcp", dependencies=[Depends(require_bearer_or_query_token)])
@router.get("/mcp/", dependencies=[Depends(require_bearer_or_query_token)])
async def mcp_streamable_get(
    request: Request,
    ctx: DaemonStateDep,
) -> Response:
    sess_id = resolve_or_create_mcp_session(ctx, request)
    accept = (request.headers.get("accept") or "").lower()
    if "text/event-stream" in accept:
        async def _sse_ping() -> Any:
            yield ": ping\n\n"

        return StreamingResponse(
            _sse_ping(),
            media_type="text/event-stream",
            headers={
                "Mcp-Session-Id": sess_id,
                "Cache-Control": "no-cache",
                "Connection": "keep-alive",
            },
        )
    return Response(
        content=json.dumps(
            {
                "name": "nuklain",
                "protocolVersion": "2025-03-26",
                "status": "ok",
                "version": __version__,
                "session_id": sess_id,
            }
        ),
        media_type="application/json",
        headers={"Mcp-Session-Id": sess_id},
    )


@router.post("/mcp", dependencies=[Depends(require_bearer_or_query_token)])
@router.post("/mcp/", dependencies=[Depends(require_bearer_or_query_token)])
async def mcp_streamable_post(
    request: Request,
    ctx: DaemonStateDep,
) -> Response:
    try:
        body = await request.json()
    except Exception:
        return Response(
            content=json.dumps(
                {"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": "Parse error"}}
            ),
            media_type="application/json",
            status_code=400,
        )

    is_init = (
        isinstance(body, dict) and str(body.get("method") or "") == "initialize"
    ) or (
        isinstance(body, list)
        and any(isinstance(it, dict) and str(it.get("method") or "") == "initialize" for it in body)
    )
    sess_id = resolve_or_create_mcp_session(ctx, request, force_new=is_init)
    resp_headers = {"Mcp-Session-Id": sess_id}

    if isinstance(body, list):
        responses = []
        for item in body:
            resp_item = await handle_mcp_rpc(ctx, item)
            if resp_item is not None:
                responses.append(resp_item)
        if not responses:
            return Response(status_code=202, headers=resp_headers)
        return Response(
            content=json.dumps(responses),
            media_type="application/json",
            headers=resp_headers,
        )

    single_resp = await handle_mcp_rpc(ctx, body)
    if single_resp is None:
        return Response(status_code=202, headers=resp_headers)
    return Response(
        content=json.dumps(single_resp),
        media_type="application/json",
        headers=resp_headers,
    )


@router.delete("/mcp", dependencies=[Depends(require_bearer_or_query_token)])
@router.delete("/mcp/", dependencies=[Depends(require_bearer_or_query_token)])
async def mcp_streamable_delete(
    request: Request,
    ctx: DaemonStateDep,
) -> Response:
    sess_id = (request.headers.get("mcp-session-id") or "").strip()
    if sess_id:
        ctx.api.state.mcp_sessions.pop(sess_id, None)
    return Response(
        content=json.dumps({"ok": True, "terminated_session_id": sess_id or None}),
        media_type="application/json",
        status_code=200,
    )
