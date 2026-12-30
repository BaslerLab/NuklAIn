"""ActionSpec tool/plugin contract and manifest models for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, Field

from nuklain.identity import ATTRIBUTION
from nuklain.storage.protocols import SurfaceType

UIViewKind = Literal["sequence_edit", "table", "figure", "gel", "json"]


class ScientificSource(BaseModel):
    """Bibliographic citation backing a tool's algorithm or constants."""

    title: str
    doi: str | None = None
    url: str | None = None
    year: int | None = None


class ToolManifest(BaseModel):
    """Metadata loaded from a tool or plugin `manifest.toml`."""

    id: str
    cli_name: str
    version: str = "0.1.0"
    category: str
    summary: str
    author: str = ATTRIBUTION
    deterministic: bool = True
    ui_view: UIViewKind = "json"
    scientific_sources: list[ScientificSource] = Field(min_length=1)


class BaseToolSettings(BaseModel):
    """Common determinism and seed fields inherited by all tool settings."""

    deterministic: bool = True
    seed: int = 0


class ActionContext(BaseModel):
    """Runtime execution context passed into every `ActionSpec.execute_fn`."""

    workspace_root: Path = Field(default_factory=lambda: Path("."))
    surface: SurfaceType = "python"
    parent_run_id: str | None = None


class ActionResult[OutT: BaseModel](BaseModel):
    """Envelope returned by every tool invocation across CLI, MCP, Python, and GUI."""

    tool_id: str
    status: Literal["ok", "warning"] = "ok"
    output: OutT
    effective_settings: dict[str, Any]
    settings_sha256: str
    warnings: list[str] = Field(default_factory=list)


@dataclass(frozen=True)
class ActionSpec[InT: BaseModel, SetT: BaseToolSettings, OutT: BaseModel]:
    """Self-describing tool contract uniting schema, pure handler, manifest, and docs."""

    manifest: ToolManifest
    input_model: type[InT]
    settings_model: type[SetT]
    output_model: type[OutT]
    execute_fn: Callable[[InT, SetT, ActionContext], OutT]
    readme_path: Path | None = None
