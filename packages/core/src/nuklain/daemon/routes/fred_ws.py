"""Fred LLM profile, checkpoint/revert, and live WebSocket streaming routes.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import asyncio
import hmac
import tomllib
from contextlib import suppress
from pathlib import Path
from typing import Annotated, Any, cast

from fastapi import APIRouter, Body, Depends, HTTPException, WebSocket, WebSocketDisconnect
from pydantic import BaseModel, ValidationError

from nuklain.agent.fred import (
    FredAgent,
    LLMProfile,
    ThinkingMode,
    WorkspaceContext,
    hydrate_workspace_context,
    load_llm_profile,
    resolve_api_key,
)
from nuklain.agents import AgentRegistry
from nuklain.daemon.routes._deps import (
    DaemonStateDep,
    _extract_bearer,
    _resolve_daemon_ui_config_dir,
    get_ws_daemon_state,
    require_bearer,
)
from nuklain.journal import ChangeJournal
from nuklain.model.sequence import SequenceRecord
from nuklain.resources import resolve_config_file
from nuklain.sandbox import WorkspaceSandbox
from nuklain.ui_config import get_ui_config_version, update_ui_config


class FredProfileSetRequest(BaseModel):
    """JSON body accepted by `POST /api/fred/profile`."""

    profile: str


class FredCheckpointRequest(BaseModel):
    """JSON body accepted by `POST /api/fred/checkpoint`."""

    records: list[dict[str, Any]] | None = None
    label: str = "manual"


class FredRevertRequest(BaseModel):
    """JSON body accepted by `POST /api/fred/revert`."""

    checkpoint_id: str | None = None
    records: dict[str, dict[str, Any]] | None = None


def _load_all_profiles(ws: Path, agent: FredAgent) -> tuple[str, list[LLMProfile]]:
    path = resolve_config_file("configs/llm_profiles.toml", workspace_root=ws)
    if path is not None and path.is_file():
        data = tomllib.loads(path.read_text(encoding="utf-8"))
        default_name = str(data.get("default_profile") or "local_openai_compat")
        profiles_raw = data.get("profiles", {})
        parsed: list[LLMProfile] = []
        if isinstance(profiles_raw, dict):
            for name, cfg in profiles_raw.items():
                if not isinstance(cfg, dict):
                    continue
                payload = dict(cfg)
                payload["name"] = str(name)
                parsed.append(LLMProfile.model_validate(payload))
        if parsed:
            return default_name, parsed

    return agent.profile.name, [agent.profile]


router = APIRouter()


@router.get("/api/fred/profiles", dependencies=[Depends(require_bearer)])
def list_fred_profiles(ctx: DaemonStateDep) -> dict[str, Any]:
    agent = ctx.get_or_create_fred_agent()
    default_name, profiles = _load_all_profiles(ctx.ws, agent)
    return {
        "default_profile": default_name,
        "active_profile": agent.profile.name,
        "profiles": [
            {
                "name": prof.name,
                "base_url": prof.base_url,
                "model": prof.model,
                "temperature": prof.temperature,
                "max_tokens": prof.max_tokens,
                "max_steps": prof.max_steps,
                "has_api_key": bool(
                    resolve_api_key(prof, allow_local_placeholder=False)
                ),
            }
            for prof in profiles
        ],
    }


@router.post("/api/fred/profile", dependencies=[Depends(require_bearer)])
def set_fred_profile(
    body: FredProfileSetRequest,
    ctx: DaemonStateDep,
) -> dict[str, str]:
    prof_name = body.profile.strip()
    if not prof_name:
        raise HTTPException(status_code=400, detail="`profile` must not be empty.")
    agent = ctx.get_or_create_fred_agent()
    try:
        new_profile = load_llm_profile(prof_name, workspace_root=ctx.ws)
    except KeyError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    except ValidationError as exc:
        raise HTTPException(status_code=422, detail=exc.errors()) from exc
    agent.profile = new_profile
    return {"active_profile": agent.profile.name, "model": agent.profile.model}


@router.post("/api/fred/checkpoint", dependencies=[Depends(require_bearer)])
def create_fred_checkpoint(
    ctx: DaemonStateDep,
    body: Annotated[FredCheckpointRequest | None, Body()] = None,
) -> dict[str, str]:
    agent = ctx.get_or_create_fred_agent()
    try:
        targets = ctx.checkpoint_targets_from_open_or_payload(
            body.records if body is not None else None
        )
    except ValidationError as exc:
        raise HTTPException(status_code=422, detail=exc.errors()) from exc
    cp_id = agent.checkpoint(targets, label=body.label if body is not None else "manual")
    return {"checkpoint_id": cp_id}


@router.post("/api/fred/revert", dependencies=[Depends(require_bearer)])
def revert_fred_checkpoint(
    ctx: DaemonStateDep,
    body: Annotated[FredRevertRequest | None, Body()] = None,
) -> dict[str, Any]:
    agent = ctx.get_or_create_fred_agent()
    cp_id = body.checkpoint_id if body is not None else None
    supplied = body.records if body is not None else None
    try:
        current_records = ctx.build_current_records_for_revert(supplied)
        restored = agent.revert(cp_id, current_records=current_records)
    except ValidationError as exc:
        raise HTTPException(status_code=422, detail=exc.errors()) from exc
    except KeyError as exc:
        status = 404 if cp_id is not None else 400
        raise HTTPException(status_code=status, detail=str(exc)) from exc
    except (RuntimeError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc

    for rec in restored:
        ctx.api.state.open_records[rec.id] = rec
    return {
        "restored": [rec.model_dump(mode="json", by_alias=True) for rec in restored]
    }


@router.post("/api/fred/stop", dependencies=[Depends(require_bearer)])
async def stop_fred_turn(ctx: DaemonStateDep) -> dict[str, Any]:
    ctx.api.state.fred_cancel_event.set()
    for ws_ev in list(ctx.api.state.ws_cancel_events):
        ws_ev.set()
    for task in list(ctx.api.state.active_runner_tasks):
        if not task.done():
            task.cancel()
    await ctx.broadcast_ws({"type": "stopped"})
    return {"stopped": True}


@router.post("/api/fred/reset", dependencies=[Depends(require_bearer)])
async def reset_fred_session(ctx: DaemonStateDep) -> dict[str, Any]:
    ctx.api.state.fred_cancel_event.set()
    for ws_ev in list(ctx.api.state.ws_cancel_events):
        ws_ev.set()
    for task in list(ctx.api.state.active_runner_tasks):
        if not task.done():
            task.cancel()
    ctx.get_or_create_fred_agent().reset()
    await ctx.broadcast_ws({"type": "reset_ok"})
    return {"reset": True}


@router.websocket("/api/fred/ws")
@router.websocket("/ws/fred")
async def ws_fred(websocket: WebSocket) -> None:
    ctx = get_ws_daemon_state(websocket)
    api = ctx.api
    ws = ctx.ws
    supplied = _extract_bearer(websocket.headers.get("authorization")) or websocket.query_params.get(
        "token"
    )
    if not supplied or not hmac.compare_digest(supplied, ctx.session_token):
        await websocket.close(code=1008)
        return

    await websocket.accept()
    api.state.ws_clients.add(websocket)
    ctx.ensure_config_watcher()
    agent = ctx.get_or_create_fred_agent()
    cancel_event = asyncio.Event()
    api.state.ws_cancel_events.add(cancel_event)
    active_prompt_task: asyncio.Task[None] | None = None
    ws_host = websocket.headers.get("host")
    ws_daemon_url = (
        getattr(api.state, "daemon_url", None)
        or (f"http://{ws_host}" if ws_host else None)
    )

    async def _ws_send(msg: dict[str, Any]) -> None:
        ok = await ctx.send_ws_payload(websocket, msg)
        if not ok:
            raise RuntimeError("WebSocket send failed.")

    async def _cancel_active_prompt() -> None:
        nonlocal active_prompt_task
        cancel_event.set()
        api.state.fred_cancel_event.set()
        task = active_prompt_task
        if task is not None and not task.done():
            task.cancel()
            with suppress(asyncio.CancelledError, Exception):
                await task

    async def _run_prompt_task(
        *,
        prompt_text: str,
        ws_ctx: WorkspaceContext,
        checkpoint_targets: list[SequenceRecord | Path] | None,
        selected_agent: str | None,
        thinking_mode: ThinkingMode | None,
        max_steps: int | None = None,
    ) -> None:
        sent_done = False
        call_inputs: dict[str, dict[str, Any]] = {}
        try:
            async for event in agent.stream_turn(
                prompt_text,
                context=ws_ctx,
                checkpoint_targets=checkpoint_targets,
                cancel_event=cancel_event,
                max_steps=max_steps,
                agent_name=selected_agent,
                daemon_url=ws_daemon_url,
                daemon_token=ctx.session_token,
                thinking_mode=thinking_mode,
            ):
                if cancel_event.is_set() or api.state.fred_cancel_event.is_set():
                    cancel_event.set()
                    break
                ev_json = event.model_dump(mode="json")
                ev_type = ev_json.get("type")
                if ev_type == "assistant_done":
                    sent_done = True
                await _ws_send(ev_json)
                if ev_type == "tool_call_started":
                    cid_str = str(ev_json.get("call_id") or "")
                    raw_targs = ev_json.get("arguments")
                    if cid_str and isinstance(raw_targs, dict):
                        call_inputs[cid_str] = dict(raw_targs)
                elif ev_type == "tool_call_finished" and isinstance(ev_json.get("result"), dict):
                    output = ev_json["result"].get("output")
                    tid = str(ev_json.get("tool_id") or "")
                    cid_str = str(ev_json.get("call_id") or "")
                    res_inp = ev_json["result"].get("input")
                    call_arg = call_inputs.pop(cid_str, {})
                    inp_src = res_inp if isinstance(res_inp, dict) else call_arg
                    op_str = str(inp_src.get("operation") or "") or None
                    raw_out_p = inp_src.get("output_path") if isinstance(inp_src, dict) else None
                    if raw_out_p is None and isinstance(call_arg, dict):
                        raw_out_p = call_arg.get("output_path")
                    await ctx.sync_tool_output_to_ui(
                        tid,
                        output,
                        exclude_ws=websocket,
                        suppress_ui_command=(tid == "ui_control"),
                        operation=op_str,
                        explicit_output_path=(
                            str(raw_out_p) if raw_out_p is not None else None
                        ),
                    )
                elif ev_type == "ui_settings_updated":
                    api.state.ui_config_version = get_ui_config_version(
                        _resolve_daemon_ui_config_dir(ws, write=False)
                    )
                    await ctx.broadcast_other_clients(websocket, ev_json)
                elif ev_type in {"ui_command", "journal_tx"}:
                    if ev_type == "ui_command" and isinstance(ev_json.get("command"), dict):
                        cmd_obj = ev_json["command"]
                        if cmd_obj.get("action") in {"select_construct", "open_construct", "open_file"}:
                            cmd_obj, resolved_rec = ctx.resolve_select_construct_command(cmd_obj)
                            ev_json["command"] = cmd_obj
                            if resolved_rec is not None:
                                await ctx.broadcast_ws(
                                    {
                                        "type": "construct_updated",
                                        "record": resolved_rec.model_dump(mode="json", by_alias=True),
                                    }
                                )
                        elif cmd_obj.get("action") == "color_features":
                            ctx.apply_color_features_mutation(cmd_obj)
                    await ctx.broadcast_other_clients(websocket, ev_json)
            if (cancel_event.is_set() or api.state.fred_cancel_event.is_set()) and not sent_done:
                sent_done = True
                await _ws_send(
                    {
                        "type": "assistant_done",
                        "content": "Cancelled.",
                        "steps": 0,
                        "tool_calls_count": 0,
                        "checkpoint_id": None,
                        "tx_id": None,
                    }
                )
        except asyncio.CancelledError:
            if not sent_done:
                with suppress(Exception):
                    await _ws_send(
                        {
                            "type": "assistant_done",
                            "content": "Cancelled.",
                            "steps": 0,
                            "tool_calls_count": 0,
                            "checkpoint_id": None,
                            "tx_id": None,
                        }
                    )
            raise
        except Exception as exc:
            with suppress(Exception):
                await _ws_send(
                    {
                        "type": "error",
                        "detail": f"{type(exc).__name__}: {exc}",
                    }
                )

    try:
        while True:
            payload = await websocket.receive_json()
            if not isinstance(payload, dict):
                await _ws_send({"type": "error", "detail": "Payload must be JSON object."})
                continue

            msg_type = str(payload.get("type") or ("prompt" if "prompt" in payload else ""))
            if msg_type == "ping":
                await _ws_send({"type": "pong"})
                continue
            if msg_type == "stop":
                await _cancel_active_prompt()
                await _ws_send({"type": "stopped"})
                continue
            if msg_type == "reset":
                await _cancel_active_prompt()
                agent.reset()
                await _ws_send({"type": "reset_ok"})
                continue
            if msg_type == "sync_state":
                raw_hashes = payload.get("construct_hashes")
                hashes_dict = (
                    {str(k): str(v) for k, v in raw_hashes.items()}
                    if isinstance(raw_hashes, dict)
                    else {}
                )
                ctx_obj = payload.get("context")
                raw_active = payload.get("active_construct_id")
                missing_ids = ctx.sync_constructs_impl(
                    construct_hashes=hashes_dict,
                    raw_open=payload.get("open_records"),
                    replace=bool(payload.get("replace") is True),
                    active_construct_id=(
                        str(raw_active)
                        if isinstance(raw_active, str) and raw_active
                        else None
                    ),
                    context_obj=ctx_obj if isinstance(ctx_obj, dict) else None,
                )
                sync_ack_payload: dict[str, Any] = {
                    "type": "sync_ack",
                    "open_construct_ids": list(api.state.open_records.keys()),
                }
                if isinstance(raw_hashes, dict):
                    sync_ack_payload["missing_construct_ids"] = missing_ids
                await _ws_send(sync_ack_payload)
                continue
            if msg_type == "set_profile":
                prof_name = str(payload.get("profile") or "").strip()
                if not prof_name:
                    await _ws_send(
                        {"type": "error", "detail": "`profile` must not be empty."}
                    )
                    continue
                try:
                    agent.profile = load_llm_profile(prof_name, workspace_root=ws)
                    await _ws_send(
                        {
                            "type": "profile_set",
                            "profile": agent.profile.name,
                            "model": agent.profile.model,
                        }
                    )
                except Exception as exc:
                    await _ws_send(
                        {"type": "error", "detail": f"{type(exc).__name__}: {exc}"}
                    )
                continue
            if msg_type == "set_agent":
                agent_id = str(payload.get("agent") or "").strip()
                if not agent_id:
                    await _ws_send(
                        {"type": "error", "detail": "`agent` must not be empty."}
                    )
                    continue
                try:
                    reg = AgentRegistry.discover(workspace_root=ws)
                    defn = reg.get(agent_id)
                    api.state.active_agent_name = agent_id
                    if defn.manifest.driver == "openai_compat" and defn.manifest.profile:
                        with suppress(Exception):
                            agent.profile = load_llm_profile(
                                defn.manifest.profile, workspace_root=ws
                            )
                    await _ws_send(
                        {
                            "type": "agent_set",
                            "active_agent": agent_id,
                            "driver": defn.manifest.driver,
                        }
                    )
                except Exception as exc:
                    await _ws_send(
                        {"type": "error", "detail": f"{type(exc).__name__}: {exc}"}
                    )
                continue
            if msg_type == "set_thinking_mode":
                raw_tm = str(payload.get("thinking_mode") or "").strip().lower()
                if raw_tm not in {"off", "fast", "auto", "deep"}:
                    await _ws_send(
                        {
                            "type": "error",
                            "detail": "`thinking_mode` must be off, fast, auto, or deep.",
                        }
                    )
                    continue
                tm_val = cast(ThinkingMode, raw_tm)
                api.state.thinking_mode = tm_val
                with suppress(Exception):
                    cfg_dir_tm = _resolve_daemon_ui_config_dir(ws, write=True)
                    if cfg_dir_tm is not None:
                        bundle = update_ui_config(
                            {"fred": {"thinking_mode": tm_val}},
                            config_dir=cfg_dir_tm,
                            journal=ChangeJournal(ws),
                            actor="ui",
                            summary=f"Set Fred thinking mode to {tm_val}",
                        )
                        api.state.ui_config_version = bundle.version
                await _ws_send(
                    {
                        "type": "thinking_mode_changed",
                        "thinking_mode": tm_val,
                    }
                )
                continue
            if msg_type == "revert":
                raw_cp = payload.get("checkpoint_id")
                cp_id = str(raw_cp) if isinstance(raw_cp, str) and raw_cp.strip() else None
                raw_recs = payload.get("records")
                supplied_recs = raw_recs if isinstance(raw_recs, dict) else None
                try:
                    cur_map = ctx.build_current_records_for_revert(supplied_recs)
                    restored = agent.revert(cp_id, current_records=cur_map)
                    for rec in restored:
                        api.state.open_records[rec.id] = rec
                    await _ws_send(
                        {
                            "type": "reverted",
                            "checkpoint_id": cp_id,
                            "restored": [
                                rec.model_dump(mode="json", by_alias=True) for rec in restored
                            ],
                        }
                    )
                except Exception as exc:
                    await _ws_send(
                        {"type": "error", "detail": f"{type(exc).__name__}: {exc}"}
                    )
                continue
            if msg_type != "prompt":
                await _ws_send(
                    {"type": "error", "detail": f"Unsupported message type: `{msg_type}`"}
                )
                continue

            prompt_text = str(payload.get("prompt") or "").strip()
            if not prompt_text:
                await _ws_send({"type": "error", "detail": "`prompt` must not be empty."})
                continue

            if active_prompt_task is not None and not active_prompt_task.done():
                await _cancel_active_prompt()

            raw_ctx = payload.get("context")
            raw_hashes = payload.get("construct_hashes")
            ctx.sync_constructs_impl(
                construct_hashes=(
                    {str(k): str(v) for k, v in raw_hashes.items()}
                    if isinstance(raw_hashes, dict)
                    else {}
                ),
                raw_open=payload.get("open_records"),
                replace=False,
                active_construct_id=None,
                context_obj=raw_ctx if isinstance(raw_ctx, dict) else None,
            )

            if isinstance(raw_ctx, dict):
                merged_open = {
                    cid: rec.model_dump(mode="json", by_alias=True)
                    for cid, rec in api.state.open_records.items()
                }
                ctx_open = raw_ctx.get("open_records")
                if isinstance(ctx_open, dict):
                    merged_open.update(ctx_open)
                ws_ctx_obj = WorkspaceContext.model_validate(raw_ctx)
                if merged_open and not ws_ctx_obj.open_records:
                    ws_ctx_obj = hydrate_workspace_context(
                        workspace_root=ws,
                        open_records=merged_open,
                        active_construct_id=ws_ctx_obj.active_construct_id,
                        selection=ws_ctx_obj.selection,
                        selection_strand=ws_ctx_obj.selection_strand,
                        selection_summary=ws_ctx_obj.selection_summary,
                        selected_primer_details=ws_ctx_obj.selected_primer_details,
                        selected_features=ws_ctx_obj.selected_features,
                        highlighted_residues=ws_ctx_obj.highlighted_residues,
                        recent_errors=ws_ctx_obj.recent_errors,
                        ui_state=ws_ctx_obj.ui_state,
                    )
                ctx_update: dict[str, Any] = {
                    "journal": ChangeJournal(ws),
                    "sandbox": WorkspaceSandbox(ws),
                }
                if ws_ctx_obj.selection is not None and not ws_ctx_obj.selection_1based:
                    ctx_update["selection_1based"] = (
                        f"{ws_ctx_obj.selection[0] + 1}..{ws_ctx_obj.selection[1]}"
                    )
                ws_ctx: WorkspaceContext = ws_ctx_obj.model_copy(update=ctx_update)
            elif api.state.open_records:
                ws_ctx = hydrate_workspace_context(
                    workspace_root=ws,
                    open_records=list(api.state.open_records.values()),
                    active_construct_id=getattr(api.state, "active_construct_id", None),
                    journal=ChangeJournal(ws),
                    sandbox=WorkspaceSandbox(ws),
                )
            else:
                ws_ctx = hydrate_workspace_context(
                    workspace_root=ws,
                    open_records=[],
                    journal=ChangeJournal(ws),
                    sandbox=WorkspaceSandbox(ws),
                )

            checkpoint_targets: list[SequenceRecord | Path] | None = None
            if payload.get("auto_checkpoint", True):
                raw_payload_records = payload.get("records")
                payload_records = (
                    raw_payload_records if isinstance(raw_payload_records, list) else None
                )
                targets = ctx.checkpoint_targets_from_open_or_payload(payload_records)
                if targets:
                    checkpoint_targets = targets

            requested_agent: str | None = None
            raw_agent = payload.get("agent")
            if isinstance(raw_agent, str) and raw_agent.strip():
                requested_agent = raw_agent.strip()
            elif getattr(api.state, "active_agent_name", "fred-local") != "fred-local":
                requested_agent = str(api.state.active_agent_name)

            raw_req_tm = str(payload.get("thinking_mode") or "").strip().lower()
            if raw_req_tm in {"off", "fast", "auto", "deep"}:
                requested_thinking_mode: ThinkingMode = cast(ThinkingMode, raw_req_tm)
            else:
                state_tm = str(getattr(api.state, "thinking_mode", "auto") or "auto").lower()
                requested_thinking_mode = cast(
                    ThinkingMode,
                    state_tm if state_tm in {"off", "fast", "auto", "deep"} else "auto",
                )

            raw_max_steps = payload.get("max_steps")
            eff_max_steps: int | None = None
            if raw_max_steps is not None:
                with suppress(ValueError, TypeError):
                    eff_max_steps = max(1, min(200, int(raw_max_steps)))

            cancel_event.clear()
            api.state.fred_cancel_event.clear()
            active_prompt_task = asyncio.create_task(
                _run_prompt_task(
                    prompt_text=prompt_text,
                    ws_ctx=ws_ctx,
                    checkpoint_targets=checkpoint_targets,
                    selected_agent=requested_agent,
                    thinking_mode=requested_thinking_mode,
                    max_steps=eff_max_steps,
                )
            )
            api.state.active_runner_tasks.add(active_prompt_task)
            active_prompt_task.add_done_callback(api.state.active_runner_tasks.discard)
    except WebSocketDisconnect:
        if active_prompt_task is not None and not active_prompt_task.done():
            cancel_event.set()
            active_prompt_task.cancel()
        return
    finally:
        if active_prompt_task is not None and not active_prompt_task.done():
            cancel_event.set()
            active_prompt_task.cancel()
        api.state.ws_cancel_events.discard(cancel_event)
        api.state.ws_clients.discard(websocket)
        api.state.ws_send_locks.pop(id(websocket), None)
