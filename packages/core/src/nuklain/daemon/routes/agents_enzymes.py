"""Agent orchestration, diagnostics, and REBASE enzyme catalog routes for `nuklain-daemon`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import asyncio
import re
from contextlib import suppress
from typing import Annotated, Any, Literal

from fastapi import APIRouter, Body, Depends, HTTPException, Query, Request
from pydantic import BaseModel

from nuklain.agent.fred import hydrate_workspace_context, load_llm_profile
from nuklain.agents import (
    AgentAuthRequired,
    AgentNotFoundError,
    AgentRegistry,
    diagnose_agent,
    diagnose_all_agents,
)
from nuklain.daemon.routes._deps import (
    DaemonStateDep,
    require_bearer,
)
from nuklain.daemon.routes.tools_mcp import internal_mcp_probe
from nuklain.journal import ChangeJournal
from nuklain.sandbox import WorkspaceSandbox


class AgentSelectRequest(BaseModel):
    """JSON body accepted by `POST /api/agents/select`."""

    agent: str


class AgentRunRequest(BaseModel):
    """JSON body accepted by `POST /api/agents/{agent_name}/run`."""

    prompt: str
    sandbox: Literal["bwrap", "direct"] | None = None


router = APIRouter()


@router.get("/api/agents", dependencies=[Depends(require_bearer)])
def list_agents_route(ctx: DaemonStateDep) -> dict[str, Any]:
    reg = AgentRegistry.discover(workspace_root=ctx.ws)
    statuses = [s.model_dump(mode="json") for s in reg.list_statuses(workspace_root=ctx.ws)]
    return {
        "active_agent": getattr(ctx.api.state, "active_agent_name", "fred-local"),
        "agents": statuses,
        "count": len(statuses),
    }


@router.post("/api/agents/select", dependencies=[Depends(require_bearer)])
async def select_agent_route(
    body: AgentSelectRequest,
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    name = body.agent.strip()
    if not name:
        raise HTTPException(status_code=400, detail="`agent` must not be empty.")
    reg = AgentRegistry.discover(workspace_root=ctx.ws)
    try:
        defn = reg.get(name)
    except AgentNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    ctx.api.state.active_agent_name = name
    agent = ctx.get_or_create_fred_agent()
    if defn.manifest.driver == "openai_compat" and defn.manifest.profile:
        with suppress(Exception):
            agent.profile = load_llm_profile(defn.manifest.profile, workspace_root=ctx.ws)
    payload = {
        "type": "agent_set",
        "active_agent": name,
        "driver": defn.manifest.driver,
    }
    await ctx.broadcast_ws(payload)
    return payload


@router.post("/api/agents/{agent_name}/run", dependencies=[Depends(require_bearer)])
async def run_agent_route(
    agent_name: str,
    body: AgentRunRequest,
    request: Request,
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    ws = ctx.ws
    api = ctx.api
    reg = AgentRegistry.discover(workspace_root=ws)
    try:
        defn = reg.get(agent_name)
    except AgentNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    if body.sandbox is not None:
        defn = defn.model_copy(
            update={"manifest": defn.manifest.model_copy(update={"sandbox": body.sandbox})}
        )
        reg.register(defn)
    agent = ctx.get_or_create_fred_agent()
    ws_ctx = hydrate_workspace_context(
        workspace_root=ws,
        open_records=list(api.state.open_records.values()),
        active_construct_id=getattr(api.state, "active_construct_id", None),
        journal=ChangeJournal(ws),
        sandbox=WorkspaceSandbox(ws),
    )
    effective_daemon_url = (
        getattr(api.state, "daemon_url", None)
        or str(request.base_url).rstrip("/")
    )
    cancel_ev = asyncio.Event()
    try:
        done, events = await agent.run(
            body.prompt,
            context=ws_ctx,
            cancel_event=cancel_ev,
            agent_name=agent_name,
            daemon_url=effective_daemon_url,
            daemon_token=ctx.session_token,
        )
    except AgentAuthRequired as exc:
        raise HTTPException(status_code=401, detail=f"AgentAuthRequired: {exc}") from exc
    return {
        "agent": agent_name,
        "done": done.model_dump(mode="json"),
        "events": [ev.model_dump(mode="json") for ev in events],
    }


@router.get("/api/agents/doctor", dependencies=[Depends(require_bearer)])
async def doctor_all_agents_route(
    request: Request,
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    effective_daemon_url = (
        getattr(ctx.api.state, "daemon_url", None)
        or str(request.base_url).rstrip("/")
    )
    reports = await diagnose_all_agents(
        workspace_root=ctx.ws,
        daemon_url=effective_daemon_url,
        token=ctx.session_token,
        mcp_probe=lambda: internal_mcp_probe(ctx),
    )
    return {
        "ready": all(r.ready for r in reports),
        "count": len(reports),
        "agents": [r.model_dump(mode="json") for r in reports],
    }


@router.post("/api/agents/{agent_name}/doctor", dependencies=[Depends(require_bearer)])
async def doctor_agent_route(
    agent_name: str,
    request: Request,
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    effective_daemon_url = (
        getattr(ctx.api.state, "daemon_url", None)
        or str(request.base_url).rstrip("/")
    )
    try:
        report = await diagnose_agent(
            agent_name,
            workspace_root=ctx.ws,
            daemon_url=effective_daemon_url,
            token=ctx.session_token,
            mcp_probe=lambda: internal_mcp_probe(ctx),
        )
    except AgentNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    return report.model_dump(mode="json")


@router.get("/api/enzymes", dependencies=[Depends(require_bearer)])
def list_enzymes_route(
    ctx: DaemonStateDep,
    preset: str = Query(default="all"),
) -> dict[str, Any]:
    import nuklain.tools.digest.enzymes as enzymes_mod

    ws = ctx.ws
    merged_fn = getattr(enzymes_mod, "get_merged_rebase_catalog", None)
    norm_preset = preset.strip() or "all"
    if callable(merged_fn):
        try:
            raw_entries = merged_fn(preset=norm_preset, workspace_root=ws)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        items: list[dict[str, Any]] = []
        for raw_item in raw_entries:
            entry = dict(raw_item)
            entry.setdefault("cut_5", entry.get("cut_top"))
            entry.setdefault("cut_3", entry.get("cut_bottom"))
            entry.setdefault("overhang", entry.get("overhang_type"))
            entry.setdefault(
                "compatible_with",
                list(entry.get("compatible_cohesive_enzymes") or []),
            )
            if entry.get("heat_inactivatable"):
                entry.setdefault(
                    "heat_inactivation",
                    f"{entry.get('heat_inactivation_temp_c', 0)} °C / {entry.get('heat_inactivation_min', 0)} min",
                )
            entry.setdefault(
                "buffers",
                {"rCutSmart": entry.get("rcutsmart_activity_pct", 100)},
            )
            items.append(entry)
        return {
            "preset": norm_preset,
            "count": len(items),
            "enzymes": items,
        }

    catalog = enzymes_mod.load_enzyme_catalog(workspace_root=ws)
    low_preset = norm_preset.lower()
    if low_preset not in {"all", "unique", "common", "six_cutters", "6_cutter", "common_6", "type_iis", "commercial"}:
        raise HTTPException(
            status_code=400,
            detail=(
                f"Unknown enzyme catalog preset {preset!r}. "
                "Supported presets: 'all', 'common', 'unique', 'six_cutters', 'type_iis'."
            ),
        )
    fallback_items: list[dict[str, Any]] = []
    for ename in sorted(catalog):
        edef = catalog[ename]
        if low_preset in {"six_cutters", "6_cutter", "common_6"} and len(edef.site) != 6:
            continue
        if low_preset == "type_iis" and not edef.is_type_iis:
            continue
        dumped = edef.model_dump(mode="json")
        dumped["cut_5"] = edef.cut_top
        dumped["cut_3"] = edef.cut_bottom
        dumped["overhang"] = edef.overhang_type
        dumped["overhang_seq"] = ""
        dumped["compatible_with"] = list(edef.compatible_cohesive_enzymes)
        dumped["is_common"] = True
        dumped["buffers"] = {"rCutSmart": edef.rcutsmart_activity_pct}
        fallback_items.append(dumped)
    return {
        "preset": norm_preset,
        "count": len(fallback_items),
        "enzymes": fallback_items,
    }


@router.get("/api/enzymes/sets", dependencies=[Depends(require_bearer)])
def list_enzyme_sets_route(ctx: DaemonStateDep) -> dict[str, Any]:
    import nuklain.tools.digest.enzymes as enzymes_mod

    ws = ctx.ws
    discover_fn = getattr(enzymes_mod, "discover_enzyme_sets", None)
    sets_list = discover_fn(workspace_root=ws) if callable(discover_fn) else []
    merged_fn = getattr(enzymes_mod, "get_merged_rebase_catalog", None)
    full_count = len(merged_fn(preset="all", workspace_root=ws)) if callable(merged_fn) else 0
    virtual_presets = [
        {
            "id": "all",
            "label": f"Comprehensive REBASE ({full_count})" if full_count else "Comprehensive REBASE",
            "description": "All commercial REBASE restriction enzymes.",
            "source": "virtual",
            "count": full_count,
        },
        {
            "id": "six_cutters",
            "label": "All 6-bp Cutters",
            "description": "All commercial enzymes with 6-bp recognition sites.",
            "source": "virtual",
            "count": None,
        },
        {
            "id": "type_iis",
            "label": "All Type IIS Cutters",
            "description": "All offset-cutting Type IIS enzymes in REBASE.",
            "source": "virtual",
            "count": None,
        },
    ]
    return {"sets": sets_list, "virtual_presets": virtual_presets}


@router.post("/api/enzymes/sets", dependencies=[Depends(require_bearer)])
def save_custom_enzyme_set_route(
    payload: Annotated[dict[str, Any], Body(...)],
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    import nuklain.tools.digest.enzymes as enzymes_mod

    ws = ctx.ws
    raw_name = str(payload.get("name") or "").strip()
    raw_text = str(payload.get("text") or "")
    desc = str(payload.get("description") or "").strip()
    if not raw_name:
        raise HTTPException(status_code=400, detail="Provide a non-empty `name` for the enzyme set.")
    safe_id = re.sub(r"[^A-Za-z0-9_\-]+", "_", raw_name).strip("_").lower()
    if not safe_id:
        raise HTTPException(status_code=400, detail="Enzyme set name must contain alphanumeric characters.")
    resolved_names, unknown_tokens = enzymes_mod.parse_enzyme_list_text(
        raw_text,
        workspace_root=ws,
    )
    if not resolved_names:
        raise HTTPException(
            status_code=422,
            detail=f"No valid REBASE restriction enzyme names found in text (unknown: {unknown_tokens[:10]}).",
        )
    sets_dir = (ws / ".nuklain" / "enzyme_sets").resolve()
    sets_dir.mkdir(parents=True, exist_ok=True)
    out_file = (sets_dir / f"{safe_id}.txt").resolve()
    if not out_file.is_relative_to(sets_dir):
        raise HTTPException(status_code=403, detail="Invalid enzyme set target path.")
    header = f"# {desc or raw_name}\n# Custom enzyme list saved in .nuklain/enzyme_sets/{safe_id}.txt\n\n"
    out_file.write_text(header + "\n".join(resolved_names) + "\n", encoding="utf-8")
    all_sets = enzymes_mod.discover_enzyme_sets(workspace_root=ws)
    saved_meta = next((s for s in all_sets if s["id"] == safe_id), None)
    return {
        "saved": True,
        "set": saved_meta,
        "unknown_tokens": unknown_tokens,
        "sets": all_sets,
    }
