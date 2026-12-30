"""Pydantic input, settings, and output schemas for the `wizard_run` built-in tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field

from nuklain.registry.spec import BaseToolSettings

WizardAction = Literal[
    "list",
    "describe",
    "read_settings",
    "pilot_one",
    "run_batch",
    "write_campaign_plan",
    "run",
    "update_settings",
]


class WizardRunInput(BaseModel):
    """Validated command payload for discovering, configuring, and running NuklAIn wizards."""

    model_config = ConfigDict(extra="forbid")

    action: WizardAction = Field(
        default="run",
        description=(
            "Wizard operation: 'list', 'describe', 'read_settings', 'pilot_one', "
            "'run_batch', 'write_campaign_plan', 'run', or 'update_settings'."
        ),
    )
    wizard_id: str | None = Field(
        default=None,
        description=(
            "Target wizard ID (required for 'describe', 'read_settings', 'pilot_one', "
            "'run_batch', 'run', and 'update_settings')."
        ),
    )
    inputs: dict[str, Any] = Field(
        default_factory=dict,
        description="Step-1 inputs and sequence/part parameters forwarded to the wizard engine.",
    )
    settings_patch: dict[str, Any] = Field(
        default_factory=dict,
        description="Plain-text `settings.toml` override fields applied before running or updating.",
    )
    out_dir: str | None = Field(
        default=None,
        description="Optional workspace-relative output directory for wizard artifacts and oligo plates.",
    )
    pilot_target: str | None = Field(
        default=None,
        description="Optional representative gene/ORF/locus identifier for `pilot_one`.",
    )
    plan_path: str | None = Field(
        default=None,
        description="Workspace-relative `.nklplan.toml` path for `write_campaign_plan`.",
    )
    plan_data: dict[str, Any] | None = Field(
        default=None,
        description="Validated `.nklplan.toml` campaign specification dictionary for `write_campaign_plan`.",
    )


class WizardRunSettings(BaseToolSettings):
    """Deterministic execution settings for `wizard_run`."""

    model_config = ConfigDict(extra="forbid")

    dry_run: bool = Field(
        default=False,
        description="Validate wizard inputs and render dry-run preview without emitting output artifacts.",
    )


class WizardRunOutput(BaseModel):
    """Structured output returned by `wizard_run` across CLI, MCP, and Fred."""

    model_config = ConfigDict(extra="forbid")

    status: Literal["ok", "warning", "error"] = "ok"
    action: str
    wizard_id: str | None = None
    wizards: list[dict[str, Any]] = Field(default_factory=list)
    definition: dict[str, Any] | None = None
    settings: dict[str, Any] | None = None
    settings_schema: dict[str, Any] | None = None
    plan_path: str | None = None
    result: dict[str, Any] | None = None
    summary: str
    warnings: list[str] = Field(default_factory=list)
