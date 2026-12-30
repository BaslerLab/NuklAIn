"""Input, settings, and output Pydantic schemas for `campaign_run`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from nuklain.pipeline.schema import (
    CampaignPlan,
    CampaignResult,
    ExportFormat,
)
from nuklain.registry.spec import BaseToolSettings


class InputModel(BaseModel):
    """Inputs specifying `.nklplan.toml` file or inline plan payload and output directory."""

    model_config = ConfigDict(extra="forbid")

    plan_path: str | Path | None = Field(
        default=None,
        description="Path to `.nklplan.toml` cloning campaign file (workspace-first resolution).",
    )
    plan_data: dict[str, Any] | CampaignPlan | None = Field(
        default=None,
        description="Inline `.nklplan.toml` table mapping or validated `CampaignPlan` object.",
    )
    out_dir: str | Path | None = Field(
        default=None,
        description="Optional output directory overriding `[outputs].dir` in the campaign plan.",
    )

    @model_validator(mode="after")
    def _require_plan_source(self) -> InputModel:
        if self.plan_path is None and self.plan_data is None:
            raise ValueError("Provide either `plan_path` or `plan_data` to `campaign_run`.")
        return self


class SettingsModel(BaseToolSettings):
    """Runtime settings overriding campaign execution policy without colliding with inputs."""

    workers_override: int | None = Field(
        default=None,
        ge=1,
        description="Override `workers` from `.nklplan.toml` across `ProcessPoolExecutor`.",
    )
    fail_fast: bool = Field(
        default=False,
        description="Stop campaign execution immediately when any construct fails biological/QC validation.",
    )
    plate_format_override: Literal["96", "384"] | None = Field(
        default=None,
        description="Override primer plate layout format (`96` or `384`).",
    )
    export_formats_override: list[ExportFormat] | None = Field(
        default=None,
        description="Override output construct sequence formats (e.g. `['nkl', 'dna', 'gb']`).",
    )

    @field_validator("plate_format_override", mode="before")
    @classmethod
    def _coerce_plate_format_override(cls, value: Any) -> Any:
        if isinstance(value, int):
            return str(value)
        return value


class OutputModel(CampaignResult):
    """Structured campaign execution summary and generated file paths."""


InputModel.model_rebuild()
SettingsModel.model_rebuild()
OutputModel.model_rebuild()
