"""Pydantic v2 input, settings, and output schemas for the `render_figure` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from pydantic import BaseModel, Field

from nuklain.model import SequenceRecord
from nuklain.registry.spec import BaseToolSettings
from nuklain.render.scene_graph import (
    ExportFormat,
    FigureSceneGraph,
    LayoutDiagnostics,
    ViewMode,
)


class InputModel(BaseModel):
    """Inputs accepted by `render_figure` across map, sequence, and virtual gel views."""

    action: str | None = Field(
        default=None,
        description="Optional action verb for agent tool call compatibility (e.g. 'export_figure', 'render', 'show').",
    )
    record: SequenceRecord | None = Field(
        default=None,
        description="Optional in-memory SequenceRecord to visualize.",
    )
    input_path: Path | None = Field(
        default=None,
        description="Optional path to a sequence file (.nkl, .dna, .gb, .embl, .fa, .gff3, .oc.json) or gel JSON payload.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional file path where exported SVG, PNG, JPG, or PDF bytes are written.",
    )
    title: str | None = Field(
        default=None,
        description="Optional explicit figure title overriding construct name/ID.",
    )
    subtitle: str | None = Field(
        default=None,
        description="Optional explicit figure subtitle.",
    )
    gel_lanes: list[dict[str, Any]] | None = Field(
        default=None,
        description="Optional gel lane JSON specifications (`[{name, sizes_bp, is_ladder}]`) for `view_mode='gel'`.",
    )
    fragment_sizes: list[int] | None = Field(
        default=None,
        description="Optional digested DNA fragment lengths in bp for `view_mode='gel'`.",
    )
    enzymes: list[str] = Field(
        default_factory=list,
        description="Optional restriction enzyme names or `Name:MOTIF` specs to display or preview-digest.",
    )
    seq_start: int | None = Field(
        default=None,
        ge=0,
        description="Optional 0-based inclusive start coordinate for zoomed linear/sequence views.",
    )
    seq_end: int | None = Field(
        default=None,
        ge=0,
        description="Optional 0-based exclusive end coordinate for zoomed linear/sequence views.",
    )


class SettingsModel(BaseToolSettings):
    """Declarative rendering, styling preset, and format settings for `render_figure`."""

    preset: str = Field(
        default="publication_light",
        description="Figure preset name (`publication_light`, `snapgene_classic`, `compact_qc`, `gel_default`) or `.toml` path.",
    )
    view_mode: ViewMode = Field(
        default="circular",
        description="Visualization mode: `circular`, `linear`, `sequence`, or `gel`.",
    )
    format: ExportFormat = Field(
        default="svg",
        description="Target output format: `svg`, `png`, `jpg`, or `pdf`.",
    )
    dpi: int = Field(
        default=300,
        ge=72,
        le=1200,
        description="Resolution in dots per inch for raster exports and embedded image metadata.",
    )
    width_px: int | None = Field(
        default=None,
        ge=100,
        le=8000,
        description="Optional explicit canvas/raster width override in pixels.",
    )
    height_px: int | None = Field(
        default=None,
        ge=100,
        le=8000,
        description="Optional explicit canvas height override in pixels.",
    )
    show_features: bool = Field(
        default=True,
        description="Render annotated features on circular, linear, and sequence maps.",
    )
    show_enzymes: bool = Field(
        default=True,
        description="Scan and annotate restriction enzyme cut sites.",
    )
    show_primers: bool = Field(
        default=True,
        description="Render bound primer binding arrows.",
    )
    show_ticks: bool = Field(
        default=True,
        description="Render coordinate ruler tick marks and bp labels.",
    )
    show_labels: bool = Field(
        default=True,
        description="Render collision-solved text labels and leader polylines.",
    )
    unique_cutters_only: bool = Field(
        default=False,
        description="Restrict enzyme callouts to unique single-cut restriction sites.",
    )
    max_enzymes: int = Field(
        default=24,
        ge=0,
        le=200,
        description="Maximum number of restriction site callouts displayed.",
    )
    gel_percent: float | None = Field(
        default=None,
        ge=0.3,
        le=4.0,
        description="Optional agarose gel percentage (w/v) override for `view_mode='gel'`.",
    )
    ladder_name: str = Field(
        default="1kb_plus",
        description="Reference DNA ladder preset (`1kb_plus`, `1kb`, `100bp`) for `view_mode='gel'`.",
    )
    include_base64: bool = Field(
        default=False,
        description="Always embed base64-encoded exported bytes in `OutputModel.content_base64`.",
    )


class OutputModel(BaseModel):
    """Structured scene graph, diagnostics, and exported artifact summary from `render_figure`."""

    view_mode: ViewMode = Field(description="Rendered visualization mode.")
    preset: str = Field(description="Applied preset identifier.")
    format: ExportFormat = Field(description="Exported output format.")
    mime_type: str = Field(description="MIME media type for exported payload.")
    width: float = Field(description="Final resolved canvas width in logical pixels.")
    height: float = Field(description="Final resolved canvas height in logical pixels.")
    output_path: Path | None = Field(default=None, description="Written output path, if requested.")
    output_sha256: str = Field(description="Canonical `sha256:<hex>` digest of exported bytes.")
    byte_length: int = Field(description="Byte length of the exported payload.")
    svg_content: str | None = Field(
        default=None,
        description="UTF-8 SVG markup when `format='svg'`.",
    )
    content_base64: str | None = Field(
        default=None,
        description="Base64-encoded binary export when `include_base64=True` or binary without `output_path`.",
    )
    scene_graph: FigureSceneGraph = Field(description="Full declarative FigureSceneGraph JSON.")
    layout_diagnostics: LayoutDiagnostics = Field(description="Collision solver diagnostics (`collisions == 0`).")
    warnings: list[str] = Field(default_factory=list, description="Deterministic rendering warnings.")
