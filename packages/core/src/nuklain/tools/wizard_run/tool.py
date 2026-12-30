"""Execution handler and ActionSpec registration for `wizard_run`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import copy
import importlib
import inspect
import os
import re
from collections.abc import Mapping
from pathlib import Path
from typing import Any, Literal

import tomli_w

from nuklain.identity import ATTRIBUTION
from nuklain.pipeline.schema import CampaignPlan, loads_campaign_plan
from nuklain.registry.loader import load_manifest
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.resources import resolve_bundled_plugins_dir, resolve_config_dir
from nuklain.tools.wizard_run.schema import WizardRunInput, WizardRunOutput, WizardRunSettings

_TOOL_DIR = Path(__file__).resolve().parent


def _serialize(value: Any) -> Any:
    """Convert Pydantic models, Paths, and mappings into JSON-compatible data."""
    if hasattr(value, "model_dump"):
        return value.model_dump(mode="json")
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, Mapping):
        return {str(k): _serialize(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_serialize(v) for v in value]
    return value


def _build_registry(cls: Any, workspace_root: Path) -> Any:
    """Instantiate real `WizardRegistry` or test fake with appropriate wizard search paths."""
    sig_init = inspect.signature(cls)
    if "wizards_dirs" in sig_init.parameters:
        env_override = os.environ.get("NUKLAIN_WIZARDS_DIR", "").strip()
        ws_wizards = workspace_root / "configs" / "wizards"
        if env_override or ws_wizards.is_dir():
            return cls(repo_root=workspace_root)
        cfg_wizards = resolve_config_dir("configs/wizards", env_var=None)
        dirs: list[Path] = []
        if cfg_wizards is not None:
            dirs.append(cfg_wizards)
        bundled_plugins = resolve_bundled_plugins_dir()
        if bundled_plugins is not None:
            pwiz = bundled_plugins / "wizards"
            if pwiz.is_dir():
                dirs.append(pwiz)
        return cls(wizards_dirs=dirs or None, repo_root=workspace_root)
    return _build_with_workspace(cls, workspace_root)


def _build_with_workspace(cls: Any, workspace_root: Path, **extra: Any) -> Any:
    """Instantiate a wizard registry/engine class flexibly with `workspace_root`."""
    discover = getattr(cls, "discover", None)
    sig_init = inspect.signature(cls)
    init_kw: dict[str, Any] = {}
    for key in ("workspace_root", "repo_root", "root"):
        if key in sig_init.parameters:
            init_kw[key] = workspace_root
            break
    for k, v in extra.items():
        if k in sig_init.parameters and v is not None:
            init_kw[k] = v

    if callable(discover) and not sig_init.parameters:
        sig_disc = inspect.signature(discover)
        disc_kw: dict[str, Any] = {}
        for key in ("workspace_root", "repo_root", "root"):
            if key in sig_disc.parameters:
                disc_kw[key] = workspace_root
                break
        return discover(**disc_kw)
    return cls(**init_kw)


def _call_adaptive(fn: Any, *args: Any, **candidates: Any) -> Any:
    """Call `fn` passing only the keyword parameters it accepts."""
    sig = inspect.signature(fn)
    params = sig.parameters
    accepts_kwargs = any(p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values())
    kwargs = (
        {k: v for k, v in candidates.items() if v is not None}
        if accepts_kwargs
        else {k: v for k, v in candidates.items() if k in params and v is not None}
    )
    return fn(*args, **kwargs)


def _strip_none(value: Any) -> Any:
    """Recursively strip `None` values so dicts serialize cleanly to TOML."""
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, Mapping):
        return {str(k): _strip_none(v) for k, v in value.items() if v is not None}
    if isinstance(value, (list, tuple)):
        return [_strip_none(v) for v in value if v is not None]
    return value


def _write_campaign_plan_action(
    inp: WizardRunInput,
    settings: WizardRunSettings,
    ctx: ActionContext,
) -> WizardRunOutput:
    raw_plan: dict[str, Any] | None = inp.plan_data
    if raw_plan is None and inp.inputs:
        raw_plan = copy.deepcopy(inp.inputs)
    if not raw_plan:
        raise ValueError(
            "`plan_data` (or campaign fields in `inputs`) is required when `action='write_campaign_plan'`."
        )

    plan = CampaignPlan.model_validate(raw_plan)
    safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", plan.campaign_name) or "campaign"
    ws_root = ctx.workspace_root.resolve()

    if inp.plan_path:
        raw_target = Path(inp.plan_path)
        target_path = raw_target.resolve() if raw_target.is_absolute() else (ws_root / raw_target).resolve()
    elif inp.out_dir:
        raw_out = Path(inp.out_dir)
        out_base = raw_out.resolve() if raw_out.is_absolute() else (ws_root / raw_out).resolve()
        target_path = out_base if str(out_base).endswith(".toml") else (out_base / f"{safe_name}.nklplan.toml")
    else:
        target_path = (ws_root / f"{safe_name}.nklplan.toml").resolve()

    if not target_path.is_relative_to(ws_root):
        raise ValueError(
            f"Campaign plan path '{target_path}' escapes workspace root '{ws_root}'."
        )

    clean_payload = _strip_none(plan.model_dump(mode="python", by_alias=True))
    toml_text = (
        f"# NuklAIn Campaign Plan ({plan.campaign_name})\n"
        f"# {ATTRIBUTION}\n\n"
        + tomli_w.dumps(clean_payload)
    )
    loads_campaign_plan(toml_text)

    if not settings.dry_run:
        target_path.parent.mkdir(parents=True, exist_ok=True)
        target_path.write_text(toml_text, encoding="utf-8")

    return WizardRunOutput(
        status="ok",
        action="write_campaign_plan",
        wizard_id=inp.wizard_id,
        plan_path=str(target_path),
        result={
            "plan_path": str(target_path),
            "plan": plan.model_dump(mode="json", by_alias=True),
            "toml": toml_text,
            "written": not settings.dry_run,
        },
        summary=(
            f"{'Validated (dry-run)' if settings.dry_run else 'Wrote'} campaign plan "
            f"'{plan.campaign_name}' to `{target_path}`."
        ),
    )


def execute(inp: WizardRunInput, settings: WizardRunSettings, ctx: ActionContext) -> WizardRunOutput:
    """List, describe, configure, pilot, batch-execute, or export NuklAIn cloning wizards."""
    if inp.action == "write_campaign_plan":
        return _write_campaign_plan_action(inp, settings, ctx)

    if inp.action in {"describe", "read_settings", "pilot_one", "run_batch", "run", "update_settings"} and not inp.wizard_id:
        raise ValueError(f"`wizard_id` is required when `action='{inp.action}'`.")

    try:
        wizards_mod = importlib.import_module("nuklain.wizards")
    except ImportError:
        return WizardRunOutput(
            status="warning",
            action=inp.action,
            wizard_id=inp.wizard_id,
            summary="`nuklain.wizards` engine is not installed yet.",
            warnings=["`nuklain.wizards` could not be imported; check wizard package installation."],
        )

    registry_cls = getattr(wizards_mod, "WizardRegistry", None)
    engine_cls = getattr(wizards_mod, "WizardEngine", None)
    if registry_cls is None:
        return WizardRunOutput(
            status="warning",
            action=inp.action,
            wizard_id=inp.wizard_id,
            summary="`nuklain.wizards.WizardRegistry` is unavailable.",
            warnings=["Missing `WizardRegistry` export in `nuklain.wizards`."],
        )

    registry = _build_registry(registry_cls, ctx.workspace_root)

    if inp.action == "list":
        list_fn = (
            getattr(registry, "list_wizards", None)
            or getattr(registry, "list", None)
            or getattr(registry, "all", None)
        )
        items = list(list_fn()) if callable(list_fn) else []
        serialized = [_serialize(item) for item in items]
        return WizardRunOutput(
            status="ok",
            action="list",
            wizards=[item if isinstance(item, dict) else {"id": str(item)} for item in serialized],
            summary=f"Discovered {len(serialized)} wizard(s).",
        )

    assert inp.wizard_id is not None

    if inp.action in {"describe", "read_settings"}:
        desc_fn = (
            getattr(registry, "describe", None)
            or getattr(registry, "get_wizard", None)
            or getattr(registry, "get", None)
        )
        if not callable(desc_fn):
            raise RuntimeError("`WizardRegistry` does not expose `describe` or `get`.")
        entry = desc_fn(inp.wizard_id)
        entry_data = _serialize(entry)
        def_dict = entry_data if isinstance(entry_data, dict) else {"value": entry_data}
        settings_data = def_dict.get("settings") if isinstance(def_dict, dict) else None
        schema_data = def_dict.get("settings_schema") if isinstance(def_dict, dict) else None
        if inp.action == "read_settings":
            return WizardRunOutput(
                status="ok",
                action="read_settings",
                wizard_id=inp.wizard_id,
                definition=def_dict,
                settings=settings_data if isinstance(settings_data, dict) else None,
                settings_schema=schema_data if isinstance(schema_data, dict) else None,
                summary=f"Loaded manifest, settings, and schema rules for wizard `{inp.wizard_id}`.",
            )
        return WizardRunOutput(
            status="ok",
            action="describe",
            wizard_id=inp.wizard_id,
            definition=def_dict,
            settings=settings_data if isinstance(settings_data, dict) else None,
            summary=f"Loaded specification for wizard `{inp.wizard_id}`.",
        )

    if inp.action == "update_settings":
        if not inp.settings_patch:
            raise ValueError("`settings_patch` is required when `action='update_settings'`.")
        patch_fn = (
            getattr(registry, "update_wizard_settings", None)
            or getattr(registry, "update_settings", None)
            or getattr(registry, "patch_settings", None)
        )
        if not callable(patch_fn):
            raise RuntimeError("`WizardRegistry` does not support `update_wizard_settings`.")
        updated = _call_adaptive(
            patch_fn,
            inp.wizard_id,
            copy.deepcopy(inp.settings_patch),
            workspace_root=ctx.workspace_root,
        )
        updated_dict = _serialize(updated)
        if (
            isinstance(updated_dict, dict)
            and "manifest" in updated_dict
            and isinstance(updated_dict.get("settings"), dict)
        ):
            settings_out: dict[str, Any] = updated_dict["settings"]
        elif isinstance(updated_dict, dict):
            settings_out = updated_dict
        else:
            settings_out = {"updated": updated_dict}
        return WizardRunOutput(
            status="ok",
            action="update_settings",
            wizard_id=inp.wizard_id,
            settings=settings_out,
            summary=f"Updated settings for wizard `{inp.wizard_id}`.",
        )

    # inp.action in {"run", "pilot_one", "run_batch"}
    if engine_cls is None:
        return WizardRunOutput(
            status="warning",
            action=inp.action,
            wizard_id=inp.wizard_id,
            summary="`nuklain.wizards.WizardEngine` is unavailable.",
            warnings=["Missing `WizardEngine` export in `nuklain.wizards`."],
        )

    is_pilot = inp.action == "pilot_one"
    is_dry = settings.dry_run or is_pilot
    req_mode = (
        "pilot_one"
        if is_pilot
        else ("batch_scale" if inp.action == "run_batch" else ("preview" if settings.dry_run else "run"))
    )

    engine = _build_with_workspace(engine_cls, ctx.workspace_root, registry=registry)
    run_fn = (
        getattr(engine, "preview", None)
        if is_dry and callable(getattr(engine, "preview", None))
        else (getattr(engine, "run", None) or getattr(engine, "execute", None))
    )
    if not callable(run_fn):
        raise RuntimeError("`WizardEngine` does not expose `run` or `execute`.")

    request_cls = getattr(wizards_mod, "WizardRunRequest", None)
    run_params = inspect.signature(run_fn).parameters
    if request_cls is not None and "request" in run_params:
        out_dir_str: str | None = None
        if inp.out_dir:
            raw_out = Path(inp.out_dir)
            out_dir_str = (
                str(raw_out)
                if raw_out.is_absolute()
                else str((ctx.workspace_root / raw_out).resolve())
            )
        inputs_payload = copy.deepcopy(inp.inputs)
        open_records = inputs_payload.pop("open_records", {}) if isinstance(inputs_payload.get("open_records"), dict) else {}
        active_id = inputs_payload.pop("active_construct_id", None)
        if not isinstance(active_id, str):
            active_id = None
        req_kwargs: dict[str, Any] = {
            "wizard_id": inp.wizard_id,
            "inputs": inputs_payload,
            "settings_overrides": copy.deepcopy(inp.settings_patch),
            "open_records": open_records,
            "active_construct_id": active_id,
            "out_dir": out_dir_str,
            "record_journal": (not is_dry),
            "actor": "fred",
        }
        req_fields = getattr(request_cls, "model_fields", {})
        if "mode" in req_fields:
            req_kwargs["mode"] = req_mode
        if "pilot_target" in req_fields and inp.pilot_target is not None:
            req_kwargs["pilot_target"] = inp.pilot_target
        req = request_cls(**req_kwargs)
        raw_result = run_fn(req)
    else:
        raw_result = _call_adaptive(
            run_fn,
            inp.wizard_id,
            inputs=copy.deepcopy(inp.inputs),
            settings_patch=copy.deepcopy(inp.settings_patch),
            out_dir=Path(inp.out_dir) if inp.out_dir else None,
            workspace_root=ctx.workspace_root,
            deterministic=settings.deterministic,
            seed=settings.seed,
            dry_run=is_dry,
            mode=req_mode,
            pilot_target=inp.pilot_target,
        )

    res_dict = _serialize(raw_result)
    res_payload = res_dict if isinstance(res_dict, dict) else {"value": res_dict}
    raw_metrics = res_payload.get("metrics")
    metrics_obj: dict[str, Any] = raw_metrics if isinstance(raw_metrics, dict) else {}
    raw_top_warns = res_payload.get("warnings")
    top_warnings: list[Any] = raw_top_warns if isinstance(raw_top_warns, list) else []
    raw_metric_warns = metrics_obj.get("warnings")
    metric_warnings: list[Any] = raw_metric_warns if isinstance(raw_metric_warns, list) else []
    res_warnings = [str(w) for w in (top_warnings or metric_warnings)]
    raw_status = res_payload.get("status")
    status: Literal["ok", "warning", "error"]
    if raw_status == "error":
        status = "error"
    elif raw_status == "warning" or res_warnings:
        status = "warning"
    else:
        status = "ok"

    result_summary = res_payload.get("summary")
    summary_text = (
        str(result_summary)
        if isinstance(result_summary, str) and result_summary.strip()
        else f"Executed wizard `{inp.wizard_id}` ({inp.action})."
    )
    return WizardRunOutput(
        status=status,
        action=inp.action,
        wizard_id=inp.wizard_id,
        result=res_payload,
        summary=summary_text,
        warnings=res_warnings,
    )


SPEC: ActionSpec[WizardRunInput, WizardRunSettings, WizardRunOutput] = ActionSpec(
    manifest=load_manifest(_TOOL_DIR / "manifest.toml"),
    input_model=WizardRunInput,
    settings_model=WizardRunSettings,
    output_model=WizardRunOutput,
    execute_fn=execute,
    readme_path=_TOOL_DIR / "README.md",
)
