"""Cloning wizard and ChangeJournal routes for `nuklain-daemon`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import shutil
from typing import Annotated, Any

from fastapi import APIRouter, Body, Depends, HTTPException, Query
from pydantic import BaseModel

from nuklain.daemon.routes._deps import (
    DaemonState,
    DaemonStateDep,
    _build_daemon_wizard_registry,
    _resolve_daemon_ui_config_dir,
    _resolve_safe_workspace_path,
    require_bearer,
)
from nuklain.journal import ChangeJournal
from nuklain.model.sequence import SequenceRecord
from nuklain.ui_config import load_ui_config
from nuklain.wizards import (
    WizardEngine,
    WizardNotFoundError,
    WizardRunMode,
    WizardRunRequest,
    WizardValidationError,
)


class WizardInvokeRequest(BaseModel):
    """JSON body accepted by `POST /api/wizards/{wizard_id}/preview` and `/run`."""

    inputs: dict[str, Any] = {}
    settings_overrides: dict[str, Any] = {}
    settings_patch: dict[str, Any] = {}
    mode: WizardRunMode | None = None
    pilot_target: str | None = None
    active_construct_id: str | None = None
    open_records: dict[str, Any] | None = None
    out_dir: str | None = None


class JournalRevertRequest(BaseModel):
    """Optional JSON body accepted by `POST /api/journal/{tx_id}/revert`."""

    actor: str = "ui"


def _run_or_preview_wizard(
    ctx: DaemonState,
    wizard_id: str,
    body: WizardInvokeRequest,
    *,
    preview: bool,
) -> dict[str, Any]:
    wreg = _build_daemon_wizard_registry(ctx.ws, ctx.registry)
    engine = WizardEngine(registry=wreg, tool_registry=ctx.registry)
    open_map: dict[str, Any] = {
        cid: rec.model_dump(mode="json", by_alias=True)
        for cid, rec in ctx.api.state.open_records.items()
    }
    if isinstance(body.open_records, dict):
        open_map.update(body.open_records)
    active_cid = body.active_construct_id or getattr(
        ctx.api.state, "active_construct_id", None
    )
    if not active_cid and open_map:
        active_cid = next(iter(open_map))
    resolved_out_dir: str | None = None
    if body.out_dir:
        resolved_out_dir = str(_resolve_safe_workspace_path(ctx.ws, body.out_dir))
    overrides = dict(body.settings_overrides or body.settings_patch or {})
    effective_mode: WizardRunMode = body.mode or ("preview" if preview else "run")
    req = WizardRunRequest(
        wizard_id=wizard_id,
        mode=effective_mode,
        pilot_target=body.pilot_target,
        inputs=dict(body.inputs),
        settings_overrides=overrides,
        open_records=open_map,
        active_construct_id=active_cid,
        out_dir=resolved_out_dir,
        record_journal=(not preview and effective_mode != "pilot_one"),
        actor="ui",
    )
    try:
        res = engine.preview(req) if preview else engine.run(req)
    except WizardNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    except (WizardValidationError, ValueError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    res_dict = res.model_dump(mode="json")
    if not preview:
        ctx.register_records_from_wizard_result(res_dict)
    return res_dict


router = APIRouter()


@router.get("/api/wizards", dependencies=[Depends(require_bearer)])
def list_wizards_route(
    ctx: DaemonStateDep,
    category: str | None = Query(default=None),
) -> dict[str, Any]:
    wreg = _build_daemon_wizard_registry(ctx.ws, ctx.registry)
    defns = wreg.list_wizards(category=category)
    items: list[dict[str, Any]] = []
    for d in defns:
        dumped = d.model_dump(mode="json")
        dumped["wizard_id"] = d.manifest.wizard_id
        dumped["title"] = d.manifest.title
        dumped["category"] = d.manifest.category
        dumped["summary"] = d.manifest.summary
        dumped["icon"] = d.manifest.icon
        dumped["driver"] = d.manifest.driver
        items.append(dumped)
    return {"wizards": items, "count": len(items)}


@router.get("/api/wizards/{wizard_id}", dependencies=[Depends(require_bearer)])
def get_wizard_route(
    wizard_id: str,
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    wreg = _build_daemon_wizard_registry(ctx.ws, ctx.registry)
    try:
        defn = wreg.get_wizard(wizard_id)
    except WizardNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    payload = defn.model_dump(mode="json")
    if defn.readme_path is not None and defn.readme_path.is_file():
        payload["readme_markdown"] = defn.readme_path.read_text(encoding="utf-8")
    return payload


@router.patch("/api/wizards/{wizard_id}/settings", dependencies=[Depends(require_bearer)])
def patch_wizard_settings_route(
    wizard_id: str,
    payload: Annotated[dict[str, Any], Body(...)],
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    ws = ctx.ws
    wreg = _build_daemon_wizard_registry(ws, ctx.registry)
    patch_dict = (
        dict(payload["patch"])
        if isinstance(payload.get("patch"), dict)
        else dict(payload)
    )
    if not patch_dict:
        raise HTTPException(status_code=400, detail="No wizard setting fields provided.")
    try:
        defn = wreg.get_wizard(wizard_id)
    except WizardNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc

    settings_file = (
        defn.dir_path / "settings.toml" if defn.dir_path is not None else None
    )
    if (
        defn.dir_path is not None
        and not defn.dir_path.resolve().is_relative_to(ws.resolve())
    ):
        ws_wiz_dir = (ws / "configs" / "wizards" / wizard_id).resolve()
        ws_wiz_dir.parent.mkdir(parents=True, exist_ok=True)
        if not ws_wiz_dir.exists():
            shutil.copytree(defn.dir_path, ws_wiz_dir)
        wreg = _build_daemon_wizard_registry(ws, ctx.registry)
        defn = wreg.get_wizard(wizard_id)
        settings_file = ws_wiz_dir / "settings.toml"

    journal = ChangeJournal(ws)
    before_bytes = (
        settings_file.read_bytes()
        if (settings_file is not None and settings_file.is_file())
        else None
    )
    tx_id = journal.begin_transaction(
        actor="ui",
        summary=f"Update wizard `{wizard_id}` settings.toml",
    )
    try:
        updated = wreg.update_wizard_settings(wizard_id, patch_dict)
        if settings_file is not None and settings_file.is_file():
            after_bytes = settings_file.read_bytes()
            journal.record_file_change(
                tx_id,
                settings_file,
                before_bytes,
                after_bytes,
                kind="config_edit",
            )
        journal.commit(tx_id)
    except WizardValidationError as exc:
        journal.discard(tx_id)
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    except ValueError as exc:
        journal.discard(tx_id)
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    except Exception:
        journal.discard(tx_id)
        raise
    out = updated.model_dump(mode="json")
    out["tx_id"] = tx_id
    return out


@router.post("/api/wizards/{wizard_id}/preview", dependencies=[Depends(require_bearer)])
def preview_wizard_route(
    wizard_id: str,
    ctx: DaemonStateDep,
    body: WizardInvokeRequest | None = None,
) -> dict[str, Any]:
    return _run_or_preview_wizard(ctx, wizard_id, body or WizardInvokeRequest(), preview=True)


@router.post("/api/wizards/{wizard_id}/run", dependencies=[Depends(require_bearer)])
async def run_wizard_route(
    wizard_id: str,
    ctx: DaemonStateDep,
    body: WizardInvokeRequest | None = None,
) -> dict[str, Any]:
    res_dict = _run_or_preview_wizard(
        ctx, wizard_id, body or WizardInvokeRequest(), preview=False
    )
    if res_dict.get("tx_id"):
        await ctx.broadcast_ws(
            {
                "type": "journal_tx",
                "tx_id": res_dict["tx_id"],
                "summary": res_dict.get("summary") or f"Wizard {wizard_id}",
                "actor": "ui",
            }
        )
    return res_dict


@router.get("/api/journal", dependencies=[Depends(require_bearer)])
def list_journal_route(
    ctx: DaemonStateDep,
    limit: int = Query(default=30, ge=1, le=200),
    include_reverted: bool = Query(default=True),
) -> dict[str, Any]:
    entries = ChangeJournal(ctx.ws).list_entries(
        limit=limit, include_reverted=include_reverted
    )
    return {
        "entries": [e.model_dump(mode="json") for e in entries],
        "count": len(entries),
    }


@router.post("/api/journal/{tx_id}/revert", dependencies=[Depends(require_bearer)])
async def revert_journal_route(
    tx_id: str,
    ctx: DaemonStateDep,
    _body: JournalRevertRequest | None = None,
) -> dict[str, Any]:
    ws = ctx.ws
    api = ctx.api
    journal = ChangeJournal(ws)

    def _restore_construct(cid: str, before_dict: dict[str, Any] | None) -> None:
        if before_dict is None:
            api.state.open_records.pop(cid, None)
            api.state.record_paths.pop(cid, None)
        else:
            api.state.open_records[cid] = SequenceRecord.model_validate(before_dict)

    try:
        reverted = journal.revert(tx_id, construct_restorer=_restore_construct)
    except KeyError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(status_code=409, detail=str(exc)) from exc

    cfg_dir = _resolve_daemon_ui_config_dir(ws, write=False)
    bundle = load_ui_config(cfg_dir)
    api.state.ui_config_version = bundle.version
    await ctx.broadcast_ws(
        {
            "type": "ui_settings_updated",
            "settings": bundle.model_dump(mode="json"),
        }
    )
    entry_json = reverted.model_dump(mode="json")
    await ctx.broadcast_ws(
        {
            "type": "journal_reverted",
            "tx_id": tx_id,
            "entry": entry_json,
        }
    )
    return {
        "entry": entry_json,
        "ui_settings": bundle.model_dump(mode="json"),
        "open_records": [
            rec.model_dump(mode="json", by_alias=True)
            for rec in api.state.open_records.values()
        ],
    }
