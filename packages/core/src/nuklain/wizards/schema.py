"""Pydantic v2 schemas for declarative and built-in NuklAIn cloning wizards.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

FieldType = Literal[
    "text",
    "textarea",
    "number",
    "integer",
    "boolean",
    "select",
    "multiselect",
    "construct",
    "sequence_list",
    "file",
]

WizardCategory = Literal[
    "cloning",
    "pcr",
    "editing",
    "verification",
    "campaign",
    "custom",
]

WizardDriver = Literal["builtin", "pipeline"]

WizardOutputKind = Literal[
    "construct",
    "table",
    "plate_heatmap",
    "gel",
    "molstar_3d",
    "report",
    "csv",
    "json",
]

WizardStatus = Literal["ok", "warning", "error"]
WizardRunMode = Literal["run", "preview", "pilot_one", "batch_scale"]


class WizardValidationError(ValueError):
    """Raised when a wizard definition, setting patch, or input payload is invalid."""


class WizardNotFoundError(KeyError):
    """Raised when a requested wizard ID cannot be found in the registry."""


class WizardFieldSpec(BaseModel):
    """Schema describing one form input field inside a wizard step."""

    model_config = ConfigDict(extra="forbid")

    id: str = Field(min_length=1)
    label: str = Field(min_length=1)
    type: FieldType
    required: bool = False
    default: Any = None
    options: list[str] = Field(default_factory=list)
    min: float | None = None
    max: float | None = None
    step: float | None = None
    help: str = ""
    step_id: str = "configure"

    @model_validator(mode="after")
    def _validate_bounds_and_options(self) -> WizardFieldSpec:
        if self.min is not None and self.max is not None and self.min > self.max:
            raise ValueError(f"Field '{self.id}': min ({self.min}) cannot exceed max ({self.max})")
        if self.step is not None and self.step <= 0:
            raise ValueError(f"Field '{self.id}': step ({self.step}) must be positive")
        if self.type in {"select", "multiselect"} and self.options:
            if self.type == "select" and self.default not in (None, "") and self.default not in self.options:
                raise ValueError(
                    f"Field '{self.id}': default '{self.default}' must be one of {self.options}"
                )
            if self.type == "multiselect" and isinstance(self.default, list):
                unknown = [opt for opt in self.default if opt not in self.options]
                if unknown:
                    raise ValueError(
                        f"Field '{self.id}': default options {unknown} not in {self.options}"
                    )
        return self


class WizardStepSpec(BaseModel):
    """One guided UI/workflow step grouping related wizard fields."""

    model_config = ConfigDict(extra="forbid")

    id: str = Field(min_length=1)
    title: str = Field(min_length=1)
    description: str = ""
    field_ids: list[str] = Field(default_factory=list)


class WizardPipelineStepSpec(BaseModel):
    """One declarative tool step for `driver = "pipeline"` TOML wizards."""

    model_config = ConfigDict(extra="forbid")

    id: str = Field(min_length=1)
    tool: str = Field(min_length=1)
    args: dict[str, Any] = Field(default_factory=dict)
    save_as: str | None = None
    when: str | None = None


class WizardOutputSpec(BaseModel):
    """Declared output artifact/panel emitted by a wizard run."""

    model_config = ConfigDict(extra="forbid")

    id: str = Field(min_length=1)
    title: str = Field(min_length=1)
    kind: WizardOutputKind


class WizardSettingRule(BaseModel):
    """Validation rule for one key in `settings.toml`."""

    model_config = ConfigDict(extra="allow")

    type: Literal["string", "number", "integer", "boolean", "array", "object"] | None = None
    min: float | None = None
    max: float | None = None
    options: list[Any] = Field(default_factory=list)
    description: str = ""
    unit: str = ""

    @model_validator(mode="after")
    def _validate_bounds(self) -> WizardSettingRule:
        if self.min is not None and self.max is not None and self.min > self.max:
            raise ValueError(f"Setting rule min ({self.min}) cannot exceed max ({self.max})")
        return self


class WizardManifest(BaseModel):
    """Declarative specification loaded from `configs/wizards/<id>/wizard.toml`."""

    model_config = ConfigDict(extra="forbid")

    wizard_id: str = Field(min_length=1, pattern=r"^[a-z0-9][a-z0-9_]*$")
    title: str = Field(min_length=1)
    category: WizardCategory
    summary: str = Field(min_length=1)
    version: str = "0.1.0"
    icon: str = ""
    driver: WizardDriver = "builtin"
    handler: str | None = None
    steps: list[WizardStepSpec] = Field(min_length=1)
    fields: list[WizardFieldSpec] = Field(default_factory=list)
    pipeline: list[WizardPipelineStepSpec] = Field(default_factory=list)
    outputs: list[WizardOutputSpec] = Field(default_factory=list)
    tags: list[str] = Field(default_factory=list)
    examples: list[dict[str, Any]] = Field(default_factory=list)

    @model_validator(mode="after")
    def _validate_cross_references(self) -> WizardManifest:
        step_ids = [s.id for s in self.steps]
        if len(set(step_ids)) != len(step_ids):
            raise ValueError("Duplicate step IDs in wizard manifest")

        field_ids = [f.id for f in self.fields]
        if len(set(field_ids)) != len(field_ids):
            raise ValueError("Duplicate field IDs in wizard manifest")

        step_set = set(step_ids)
        field_set = set(field_ids)

        for field in self.fields:
            if field.step_id not in step_set:
                raise ValueError(
                    f"Field '{field.id}' references unknown step_id '{field.step_id}'"
                )

        for step in self.steps:
            for fid in step.field_ids:
                if fid not in field_set:
                    raise ValueError(
                        f"Step '{step.id}' references unknown field_id '{fid}'"
                    )

        pipe_ids = [p.id for p in self.pipeline]
        if len(set(pipe_ids)) != len(pipe_ids):
            raise ValueError("Duplicate pipeline step IDs in wizard manifest")

        out_ids = [o.id for o in self.outputs]
        if len(set(out_ids)) != len(out_ids):
            raise ValueError("Duplicate output IDs in wizard manifest")

        if self.driver == "pipeline" and not self.pipeline:
            raise ValueError("Pipeline wizard must declare at least one [[pipeline]] step")
        if self.driver == "builtin" and not self.handler:
            self.handler = self.wizard_id

        return self

    def fields_for_step(self, step_id: str) -> list[WizardFieldSpec]:
        """Return fields belonging to a step in declared display order."""
        by_id = {f.id: f for f in self.fields}
        step = next((s for s in self.steps if s.id == step_id), None)
        if step is None:
            return []
        ordered: list[WizardFieldSpec] = []
        seen: set[str] = set()
        for fid in step.field_ids:
            if fid in by_id and fid not in seen:
                ordered.append(by_id[fid])
                seen.add(fid)
        for field in self.fields:
            if field.step_id == step_id and field.id not in seen:
                ordered.append(field)
                seen.add(field.id)
        return ordered


class WizardDefinition(BaseModel):
    """Resolved wizard bundle combining manifest, settings, schema, and disk paths."""

    model_config = ConfigDict(extra="forbid")

    manifest: WizardManifest
    settings: dict[str, Any] = Field(default_factory=dict)
    settings_schema: dict[str, Any] = Field(default_factory=dict)
    dir_path: Path
    readme_path: Path | None = None


class WizardRunRequest(BaseModel):
    """Execution request sent by UI/CLI/API callers to `WizardEngine`."""

    model_config = ConfigDict(extra="forbid")

    wizard_id: str = Field(min_length=1)
    inputs: dict[str, Any] = Field(default_factory=dict)
    settings_overrides: dict[str, Any] = Field(default_factory=dict)
    open_records: dict[str, dict[str, Any]] = Field(default_factory=dict)
    active_construct_id: str | None = None
    out_dir: str | None = None
    record_journal: bool = False
    actor: str = "wizard"
    mode: WizardRunMode = "run"
    pilot_target: str | None = None


class WizardRunResult(BaseModel):
    """Structured output returned by a wizard preview or execution run."""

    model_config = ConfigDict(extra="forbid")

    wizard_id: str
    status: WizardStatus = "ok"
    summary: str
    inputs: dict[str, Any] = Field(default_factory=dict)
    settings_used: dict[str, Any] = Field(default_factory=dict)
    constructs: list[dict[str, Any]] = Field(default_factory=list)
    tables: list[dict[str, Any]] = Field(default_factory=list)
    plate_heatmap: dict[str, Any] | None = None
    gel_lanes: list[dict[str, Any]] = Field(default_factory=list)
    molstar_annotations: list[dict[str, Any]] = Field(default_factory=list)
    artifacts: list[dict[str, Any]] = Field(default_factory=list)
    metrics: dict[str, Any] = Field(default_factory=dict)
    step_logs: list[dict[str, Any]] = Field(default_factory=list)
    pilot_report: dict[str, Any] | None = None
    batch_summary: dict[str, Any] | None = None
    tx_id: str | None = None
    duration_ms: float = 0.0
