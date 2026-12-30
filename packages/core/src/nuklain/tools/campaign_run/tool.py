"""Tool entrypoint wrapping `nuklain.pipeline.run_campaign` under `ExecutionRecorder` & MCP.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path

from nuklain.pipeline.engine import run_campaign
from nuklain.pipeline.schema import CampaignPlan, load_campaign_plan
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.resources import get_bundled_data_root, resolve_config_file
from nuklain.tools._common import load_tool_manifest
from nuklain.tools.campaign_run.schema import InputModel, OutputModel, SettingsModel


def _resolve_plan_path(raw: str | Path, ctx: ActionContext) -> Path:
    cand = Path(raw)
    if cand.is_absolute():
        return cand
    resolved = resolve_config_file(cand, workspace_root=ctx.workspace_root, env_var=None)
    if resolved is not None:
        return resolved
    data_root = get_bundled_data_root()
    if data_root is not None:
        bundled = (data_root / cand).resolve()
        if bundled.exists():
            return bundled
    return ctx.workspace_root.resolve() / cand


def execute(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> OutputModel:
    """Validate and execute a deterministic parallel multi-construct cloning campaign."""
    plan_dir: Path | None = None
    if inp.plan_data is not None:
        plan = (
            inp.plan_data
            if isinstance(inp.plan_data, CampaignPlan)
            else CampaignPlan.model_validate(inp.plan_data)
        )
        if inp.plan_path is not None:
            resolved_plan = _resolve_plan_path(inp.plan_path, ctx)
            plan_dir = resolved_plan.parent
    else:
        assert inp.plan_path is not None
        resolved_plan = _resolve_plan_path(inp.plan_path, ctx)
        if not resolved_plan.exists():
            raise FileNotFoundError(f"Campaign plan file not found: `{resolved_plan}`.")
        plan = load_campaign_plan(resolved_plan)
        plan_dir = resolved_plan.parent

    result = run_campaign(
        plan,
        workspace_root=ctx.workspace_root,
        plan_dir=plan_dir,
        out_dir_override=inp.out_dir,
        workers_override=settings.workers_override,
        plate_format_override=settings.plate_format_override,
        export_formats_override=settings.export_formats_override,
        fail_fast=settings.fail_fast,
    )
    return OutputModel.model_validate(result.model_dump(mode="python"))


SPEC = ActionSpec(
    manifest=load_tool_manifest(__file__),
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
)
