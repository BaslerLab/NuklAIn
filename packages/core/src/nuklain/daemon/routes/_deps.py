"""Shared daemon state, auth dependencies, path guards, and UI sync helpers.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import asyncio
import hmac
import json
import os
import shutil
from collections import OrderedDict
from collections.abc import Callable, Mapping
from contextlib import suppress
from pathlib import Path
from typing import Annotated, Any, cast

from fastapi import Depends, FastAPI, Header, HTTPException, Query, Request, WebSocket
from pydantic import ValidationError

import nuklain.identity as _identity
from nuklain.agent.fred import FredAgent
from nuklain.daemon.construct_resolver import (
    extract_ephemeral_records_from_output,
    merge_additive_record_edits,
)
from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import ExecutionRecorder
from nuklain.resources import resolve_bundled_plugins_dir, resolve_config_dir
from nuklain.ui_config import get_ui_config_version, load_ui_config
from nuklain.wizards import WizardRegistry


def write_daemon_session_file(
    workspace_root: Path,
    *,
    url: str,
    token: str,
) -> Path:
    """Write `.nuklain/daemon.json` with restrictive `0o600` permissions for `nkl mcp --attach-ui`."""
    ws = workspace_root.resolve()
    nkl_dir = ws / ".nuklain"
    nkl_dir.mkdir(parents=True, exist_ok=True)
    session_file = nkl_dir / "daemon.json"
    payload = {
        "url": url.rstrip("/"),
        "workspace_root": str(ws),
        "pid": os.getpid(),
        "token": token,
    }
    session_file.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")
    with suppress(OSError):
        os.chmod(session_file, 0o600)
    return session_file


def remove_daemon_session_file(workspace_root: Path) -> None:
    """Remove `.nuklain/daemon.json` when the current process matches its recorded PID."""
    session_file = workspace_root.resolve() / ".nuklain" / "daemon.json"
    if not session_file.is_file():
        return
    try:
        data = json.loads(session_file.read_text(encoding="utf-8"))
        if int(data.get("pid", -1)) == os.getpid():
            session_file.unlink(missing_ok=True)
    except Exception:
        with suppress(OSError):
            session_file.unlink(missing_ok=True)


def _extract_bearer(authorization: str | None) -> str | None:
    if not authorization:
        return None
    parts = authorization.split(" ", 1)
    if len(parts) == 2 and parts[0].lower() == "bearer":
        return parts[1].strip()
    return None


def _has_examples_segment(parts: tuple[str, ...]) -> bool:
    return any(part.lower() == "examples" for part in parts)


def _resolve_safe_workspace_path(ws: Path, raw_path: str) -> Path:
    stripped = raw_path.strip()
    if not stripped:
        raise HTTPException(status_code=400, detail="Path must not be empty.")
    candidate = Path(stripped)
    if _has_examples_segment(candidate.parts):
        raise HTTPException(status_code=403, detail="Access to `Examples/` is forbidden.")

    resolved = (candidate if candidate.is_absolute() else (ws / candidate)).resolve()
    if not resolved.is_relative_to(ws):
        raise HTTPException(
            status_code=403,
            detail="Path traversal outside workspace root is forbidden.",
        )
    rel = resolved.relative_to(ws)
    if _has_examples_segment(rel.parts):
        raise HTTPException(status_code=403, detail="Access to `Examples/` is forbidden.")
    return resolved


def _resolve_daemon_ui_config_dir(ws: Path, *, write: bool = False) -> Path | None:
    """Resolve the plain-text UI TOML config directory without dirtying repo defaults on tmp workspaces."""
    env_dir = os.environ.get("NUKLAIN_CONFIG_DIR", "").strip()
    if env_dir:
        return Path(env_dir).resolve()
    ws_cfg = (ws / "configs").resolve()
    toml_names = ("ui_settings.toml", "ui_palettes.toml", "ui_keybindings.toml")
    if any((ws_cfg / fname).is_file() for fname in toml_names):
        return ws_cfg
    repo_root = _identity.find_repo_root(ws) or _identity.find_repo_root()
    base_cfg = resolve_config_dir("configs", env_var=None)
    if not write:
        if base_cfg is not None and base_cfg.is_dir():
            return base_cfg
        return None
    if repo_root is not None and ws.resolve() == repo_root.resolve() and base_cfg is not None:
        return base_cfg
    ws_cfg.mkdir(parents=True, exist_ok=True)
    if base_cfg is not None and base_cfg.is_dir():
        for fname in toml_names:
            src = base_cfg / fname
            dst = ws_cfg / fname
            if src.is_file() and not dst.is_file():
                shutil.copyfile(src, dst)
    return ws_cfg


def _build_daemon_wizard_registry(ws: Path, tool_registry: ToolRegistry) -> WizardRegistry:
    """Discover cloning wizards across workspace, repository, and bundled `_data` wizard roots."""
    dirs: list[Path] = []
    for rel in ("configs/wizards", "plugins/wizards", ".nuklain/wizards"):
        cand = (ws / rel).resolve()
        if cand.is_dir() and cand not in dirs:
            dirs.append(cand)
    cfg_wizards = resolve_config_dir("configs/wizards", env_var=None)
    if cfg_wizards is not None and cfg_wizards.resolve() not in dirs:
        dirs.append(cfg_wizards.resolve())
    bundled_plugins = resolve_bundled_plugins_dir()
    if bundled_plugins is not None:
        pwiz = (bundled_plugins / "wizards").resolve()
        if pwiz.is_dir() and pwiz not in dirs:
            dirs.append(pwiz)
    return WizardRegistry(
        wizards_dirs=dirs or None,
        repo_root=ws,
        tool_registry=tool_registry,
    )


async def require_bearer(
    request: Request,
    authorization: str | None = Header(default=None),
) -> None:
    """Validate bearer token against `app.state.session_token`."""
    supplied = _extract_bearer(authorization)
    session_token: str = request.app.state.session_token
    if not supplied or not hmac.compare_digest(supplied, session_token):
        raise HTTPException(status_code=401, detail="Invalid or missing bearer token.")


async def require_bearer_or_query_token(
    request: Request,
    authorization: str | None = Header(default=None),
    token: str | None = Query(default=None),
) -> None:
    """Validate bearer or query token for Streamable HTTP MCP endpoints."""
    supplied = _extract_bearer(authorization) or (token.strip() if token else None)
    session_token: str = request.app.state.session_token
    if not supplied or not hmac.compare_digest(supplied, session_token):
        raise HTTPException(status_code=401, detail="Invalid or missing MCP authentication token.")


class DaemonState:
    """Shared runtime coordinator bound to `FastAPI.state` across daemon route modules."""

    def __init__(
        self,
        *,
        api: FastAPI,
        ws: Path,
        active_registry: ToolRegistry,
        active_recorder: ExecutionRecorder,
        session_token: str,
        fred_agent_factory: Callable[..., FredAgent] | None,
        bootstrap_browser_token: bool,
    ) -> None:
        self.api = api
        self.ws = ws
        self.registry = active_registry
        self.recorder = active_recorder
        self.session_token = session_token
        self.fred_agent_factory = fred_agent_factory
        self.bootstrap_browser_token = bootstrap_browser_token

        api.state.session_token = session_token
        api.state.registry = active_registry
        api.state.recorder = active_recorder
        api.state.workspace_root = ws
        api.state.bootstrap_browser_token = bootstrap_browser_token
        api.state.open_records = {}
        api.state.ephemeral_records = OrderedDict()
        api.state.record_paths = {}
        api.state.fred_agent = None
        api.state.ws_clients = set()
        api.state.active_construct_id = None
        api.state.latest_ui_context = {}
        api.state.ui_config_version = get_ui_config_version(
            _resolve_daemon_ui_config_dir(ws, write=False)
        )
        api.state.thinking_mode = load_ui_config(ws).fred.thinking_mode
        api.state.config_watcher_task = None
        api.state.fred_cancel_event = asyncio.Event()
        api.state.ws_cancel_events = set()
        api.state.active_runner_tasks = set()
        api.state.active_agent_name = "fred-local"
        api.state.latest_ui_diagnostics = {}
        api.state.daemon_url = None
        api.state.mcp_sessions = {}
        api.state.ws_send_locks = {}
        api.state._daemon_ctx = self

    def get_ws_lock(self, client_ws: WebSocket) -> asyncio.Lock:
        locks: dict[int, asyncio.Lock] = self.api.state.ws_send_locks
        key = id(client_ws)
        lock = locks.get(key)
        if lock is None:
            lock = asyncio.Lock()
            locks[key] = lock
        return lock

    async def send_ws_payload(self, client_ws: WebSocket, payload: dict[str, Any]) -> bool:
        lock = self.get_ws_lock(client_ws)
        async with lock:
            try:
                await client_ws.send_json(payload)
                return True
            except Exception:
                return False

    async def broadcast_ws(
        self,
        payload: dict[str, Any],
        *,
        exclude_ws: WebSocket | None = None,
    ) -> None:
        stale: list[WebSocket] = []
        for client_ws in list(self.api.state.ws_clients):
            if exclude_ws is not None and client_ws is exclude_ws:
                continue
            ok = await self.send_ws_payload(client_ws, payload)
            if not ok:
                stale.append(client_ws)
        for dead in stale:
            self.api.state.ws_clients.discard(dead)
            self.api.state.ws_send_locks.pop(id(dead), None)

    async def broadcast_other_clients(
        self,
        source_ws: WebSocket,
        payload: dict[str, Any],
    ) -> None:
        await self.broadcast_ws(payload, exclude_ws=source_ws)

    def apply_color_features_mutation(self, cmd: Mapping[str, Any]) -> SequenceRecord | None:
        raw_cid = cmd.get("construct_id")
        target_id: str | None = (
            str(raw_cid)
            if isinstance(raw_cid, str) and raw_cid and raw_cid != "active"
            else getattr(self.api.state, "active_construct_id", None)
        )
        if not target_id and self.api.state.open_records:
            target_id = next(iter(self.api.state.open_records))
        if not target_id or target_id not in self.api.state.open_records:
            return None
        rec = cast(SequenceRecord, self.api.state.open_records[target_id])
        color = str(cmd.get("color") or "").strip()
        if not color:
            return None
        raw_ids = cmd.get("feature_ids")
        target_ids = {str(item) for item in raw_ids} if isinstance(raw_ids, list) else set()
        target_type = str(cmd.get("feature_type") or "").strip()
        updated_features: list[Feature] = []
        changed = False
        for feat in rec.current.features:
            match_id = bool(target_ids and (feat.id in target_ids or feat.label in target_ids))
            match_type = bool(target_type and feat.type.lower() == target_type.lower())
            if match_id or match_type:
                updated_features.append(feat.model_copy(update={"color": color}))
                changed = True
            else:
                updated_features.append(feat)
        if not changed:
            return None
        updated_rec: SequenceRecord = rec.model_copy(
            update={"current": rec.current.model_copy(update={"features": updated_features})}
        )
        self.api.state.open_records[updated_rec.id] = updated_rec
        return updated_rec

    def resolve_select_construct_command(
        self,
        cmd_obj: Mapping[str, Any],
    ) -> tuple[dict[str, Any], SequenceRecord | None]:
        out_cmd = dict(cmd_obj)
        raw_cid = out_cmd.get("construct_id") or out_cmd.get("path") or out_cmd.get("target")
        if not isinstance(raw_cid, str) or not raw_cid.strip():
            return out_cmd, None
        cid_str = raw_cid.strip()
        if cid_str.lower() == "active":
            return out_cmd, None
        if cid_str in self.api.state.open_records:
            self.api.state.active_construct_id = cid_str
            return out_cmd, None

        from nuklain.tools.ui_control.tool import resolve_and_load_construct_for_ui

        loaded = resolve_and_load_construct_for_ui(cid_str, self.ws)
        if loaded is not None:
            loaded_rec_dict, loaded_rel = loaded
            try:
                rec_obj = SequenceRecord.model_validate(loaded_rec_dict)
                self.api.state.open_records[rec_obj.id] = rec_obj
                self.api.state.active_construct_id = rec_obj.id
                if loaded_rel and loaded_rel.lower().endswith((".nkl", ".nkl.gz")):
                    self.api.state.record_paths[rec_obj.id] = (self.ws / loaded_rel).resolve()
                out_cmd["action"] = "select_construct"
                out_cmd["construct_id"] = rec_obj.id
                if loaded_rel:
                    out_cmd["path"] = loaded_rel
                return out_cmd, rec_obj
            except Exception:
                pass
        self.api.state.active_construct_id = cid_str
        return out_cmd, None

    def register_records_from_wizard_result(self, res_dict: dict[str, Any]) -> None:
        raw_constructs = res_dict.get("constructs")
        if not isinstance(raw_constructs, list):
            return
        for item in raw_constructs:
            if not isinstance(item, dict):
                continue
            try:
                rec = SequenceRecord.model_validate(item)
            except Exception:
                continue
            self.api.state.open_records[rec.id] = rec
            self.api.state.active_construct_id = rec.id

    async def sync_tool_output_to_ui(
        self,
        tool_id: str,
        out_data: Any,
        cfg_dir: Path | None = None,
        *,
        exclude_ws: WebSocket | None = None,
        suppress_ui_command: bool = False,
        operation: str | None = None,
        explicit_output_path: str | None = None,
    ) -> None:
        if not isinstance(out_data, dict):
            return

        eff_op = operation or (
            str(out_data.get("operation")) if out_data.get("operation") is not None else None
        )
        for eph_rec in extract_ephemeral_records_from_output(out_data):
            eph_id = str(eph_rec.get("id") or "")
            if eph_id:
                if eph_id in self.api.state.ephemeral_records:
                    self.api.state.ephemeral_records.move_to_end(eph_id)
                self.api.state.ephemeral_records[eph_id] = dict(eph_rec)
                while len(self.api.state.ephemeral_records) > 64:
                    self.api.state.ephemeral_records.popitem(last=False)

        raw_rec = out_data.get("record")
        resolved_path = out_data.get("resolved_path")
        is_transient_slice = (
            tool_id == "seq_edit"
            and eff_op == "slice"
            and not (explicit_output_path and str(explicit_output_path).strip())
        )
        should_register_record = isinstance(raw_rec, dict) and not is_transient_slice
        if (
            should_register_record
            and tool_id == "ui_control"
            and out_data.get("action") == "select_construct"
            and isinstance(raw_rec, dict)
            and raw_rec.get("id") in self.api.state.open_records
            and not resolved_path
        ):
            # Preserve an already-open in-memory construct over a stock vector fallback.
            should_register_record = False

        if should_register_record and isinstance(raw_rec, dict):
            try:
                rec_id_raw = str(raw_rec.get("id") or "")
                merged_raw: Mapping[str, Any] = raw_rec
                if rec_id_raw and rec_id_raw in self.api.state.open_records:
                    existing_dump = self.api.state.open_records[rec_id_raw].model_dump(
                        mode="json",
                        by_alias=True,
                    )
                    merged_raw = merge_additive_record_edits(
                        existing_dump,
                        raw_rec,
                        tool_name=tool_id,
                        operation=eff_op,
                    )
                rec_obj = SequenceRecord.model_validate(merged_raw)
                self.api.state.open_records[rec_obj.id] = rec_obj
                should_activate = (
                    self.api.state.active_construct_id is None
                    or rec_obj.id == self.api.state.active_construct_id
                    or tool_id == "ui_control"
                    or tool_id in {"ligation", "gibson", "golden_gate", "soe_pcr"}
                )
                if should_activate:
                    self.api.state.active_construct_id = rec_obj.id
                if isinstance(resolved_path, str) and resolved_path:
                    cand_path = (self.ws / resolved_path).resolve()
                    if cand_path.is_file() and resolved_path.lower().endswith((".nkl", ".nkl.gz")):
                        self.api.state.record_paths[rec_obj.id] = cand_path
                await self.broadcast_ws(
                    {
                        "type": "construct_updated",
                        "record": rec_obj.model_dump(mode="json", by_alias=True),
                        "activate": should_activate,
                    },
                    exclude_ws=exclude_ws,
                )
            except Exception:
                pass

        raw_result = out_data.get("result")
        if isinstance(raw_result, dict):
            self.register_records_from_wizard_result(raw_result)
            for item in raw_result.get("constructs", []):
                if isinstance(item, dict):
                    with suppress(Exception):
                        w_rec = SequenceRecord.model_validate(item)
                        await self.broadcast_ws(
                            {
                                "type": "construct_updated",
                                "record": w_rec.model_dump(mode="json", by_alias=True),
                            },
                            exclude_ws=exclude_ws,
                        )

        cmd_obj = out_data.get("ui_command")
        if isinstance(cmd_obj, dict):
            cmd_action = str(cmd_obj.get("action") or "")
            if cmd_action in {"select_construct", "open_construct", "open_file"}:
                cmd_obj, resolved_rec = self.resolve_select_construct_command(cmd_obj)
                if resolved_rec is not None:
                    await self.broadcast_ws(
                        {
                            "type": "construct_updated",
                            "record": resolved_rec.model_dump(mode="json", by_alias=True),
                        }
                    )
            elif cmd_action == "color_features":
                recolored = self.apply_color_features_mutation(cmd_obj)
                if recolored is not None:
                    await self.broadcast_ws(
                        {
                            "type": "construct_updated",
                            "record": recolored.model_dump(mode="json", by_alias=True),
                        },
                        exclude_ws=exclude_ws,
                    )
            if not suppress_ui_command:
                await self.broadcast_ws(
                    {"type": "ui_command", "command": cmd_obj},
                    exclude_ws=exclude_ws,
                )

        if isinstance(out_data.get("ui_settings"), dict) and (
            out_data.get("action") == "update_settings"
            or (isinstance(cmd_obj, dict) and cmd_obj.get("action") == "update_settings")
        ):
            if cfg_dir is not None:
                self.api.state.ui_config_version = get_ui_config_version(cfg_dir)
            await self.broadcast_ws(
                {"type": "ui_settings_updated", "settings": out_data["ui_settings"]},
                exclude_ws=exclude_ws,
            )

    async def watch_ui_config_loop(self) -> None:
        while self.api.state.ws_clients:
            try:
                await asyncio.sleep(0.45)
            except asyncio.CancelledError:
                return
            if not self.api.state.ws_clients:
                return
            cfg_dir = _resolve_daemon_ui_config_dir(self.ws, write=False)
            try:
                ver = get_ui_config_version(cfg_dir)
                if ver != self.api.state.ui_config_version:
                    self.api.state.ui_config_version = ver
                    bundle = load_ui_config(cfg_dir)
                    await self.broadcast_ws(
                        {
                            "type": "ui_settings_updated",
                            "settings": bundle.model_dump(mode="json"),
                        }
                    )
            except Exception:
                continue

    def ensure_config_watcher(self) -> None:
        task = getattr(self.api.state, "config_watcher_task", None)
        if task is None or task.done():
            self.api.state.config_watcher_task = asyncio.create_task(self.watch_ui_config_loop())

    def get_or_create_fred_agent(self) -> FredAgent:
        existing: FredAgent | None = self.api.state.fred_agent
        if existing is not None:
            return existing
        created = (
            self.fred_agent_factory(
                registry=self.registry,
                recorder=self.recorder,
                workspace_root=self.ws,
            )
            if self.fred_agent_factory is not None
            else FredAgent(
                registry=self.registry,
                recorder=self.recorder,
                workspace_root=self.ws,
            )
        )
        self.api.state.fred_agent = created
        return created

    def build_current_records_for_revert(
        self,
        supplied: dict[str, dict[str, Any]] | None = None,
    ) -> dict[str, SequenceRecord]:
        if supplied:
            out: dict[str, SequenceRecord] = {}
            for key, raw_rec in supplied.items():
                parsed = SequenceRecord.model_validate(raw_rec)
                out[key] = parsed
                out[parsed.id] = parsed
            return out
        return {
            rec_id: rec
            for rec_id, rec in self.api.state.open_records.items()
            if rec_id not in self.api.state.record_paths
        }

    def checkpoint_targets_from_open_or_payload(
        self,
        raw_records: list[Any] | None = None,
    ) -> list[SequenceRecord | Path]:
        targets: list[SequenceRecord | Path] = []
        if raw_records:
            for item in raw_records:
                if isinstance(item, dict):
                    rec = SequenceRecord.model_validate(item)
                    rec_path: Path | None = self.api.state.record_paths.get(rec.id)
                    if rec_path is not None and rec_path.is_file():
                        targets.append(rec_path)
                    else:
                        targets.append(rec)
            return targets

        for rec_id, rec in self.api.state.open_records.items():
            rec_path = self.api.state.record_paths.get(rec_id)
            if rec_path is not None and rec_path.is_file():
                targets.append(rec_path)
            else:
                targets.append(rec)
        return targets

    def resolve_record_for_history(
        self,
        raw_rec: dict[str, Any] | None,
        record_id: str | None,
    ) -> SequenceRecord:
        if raw_rec is not None:
            try:
                return SequenceRecord.model_validate(raw_rec)
            except ValidationError as exc:
                raise HTTPException(status_code=422, detail=exc.errors()) from exc
        target_id = (
            self.api.state.active_construct_id
            if record_id == "active" or not record_id
            else record_id
        )
        if target_id and target_id in self.api.state.open_records:
            return cast(SequenceRecord, self.api.state.open_records[target_id])
        if not target_id and self.api.state.open_records:
            return cast(SequenceRecord, next(iter(self.api.state.open_records.values())))
        raise HTTPException(status_code=400, detail="Provide `record` payload or an open `record_id`.")

    def sync_constructs_impl(
        self,
        *,
        construct_hashes: dict[str, str],
        raw_open: Any,
        replace: bool,
        active_construct_id: str | None,
        context_obj: dict[str, Any] | None,
    ) -> list[str]:
        if replace:
            keep_ids = set(construct_hashes.keys())
            if isinstance(raw_open, dict):
                keep_ids.update(str(k) for k in raw_open.keys())
            elif isinstance(raw_open, list):
                for item in raw_open:
                    if isinstance(item, dict) and item.get("id"):
                        keep_ids.add(str(item["id"]))
            for existing_id in list(self.api.state.open_records.keys()):
                if existing_id not in keep_ids:
                    self.api.state.open_records.pop(existing_id, None)

        if isinstance(raw_open, list):
            for item in raw_open:
                if isinstance(item, dict) and item.get("id"):
                    try:
                        parsed_rec = SequenceRecord.model_validate(item)
                        self.api.state.open_records[parsed_rec.id] = parsed_rec
                    except Exception:
                        pass
        elif isinstance(raw_open, dict):
            for cid_key, item in raw_open.items():
                if isinstance(item, dict):
                    try:
                        parsed_rec = SequenceRecord.model_validate(item)
                        self.api.state.open_records[str(cid_key)] = parsed_rec
                    except Exception:
                        pass

        if isinstance(context_obj, dict):
            self.api.state.latest_ui_context = dict(context_obj)
        if active_construct_id:
            self.api.state.active_construct_id = active_construct_id
        elif isinstance(context_obj, dict) and isinstance(context_obj.get("active_construct_id"), str):
            self.api.state.active_construct_id = str(context_obj["active_construct_id"])

        missing: list[str] = []
        for cid, expected_sha in construct_hashes.items():
            rec = self.api.state.open_records.get(cid)
            if rec is None or (expected_sha and rec.current.sha256 != expected_sha):
                missing.append(cid)
        return missing


def get_daemon_state(request: Request) -> DaemonState:
    """FastAPI dependency returning the active `DaemonState`."""
    return cast(DaemonState, request.app.state._daemon_ctx)


DaemonStateDep = Annotated[DaemonState, Depends(get_daemon_state)]


def get_ws_daemon_state(websocket: WebSocket) -> DaemonState:
    """Return the active `DaemonState` from a `WebSocket` connection."""
    return cast(DaemonState, websocket.app.state._daemon_ctx)
