"""Pydantic input, settings, and output schemas for the `ui_control` built-in tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator

from nuklain.registry.spec import BaseToolSettings

UIControlAction = Literal[
    "open_pane",
    "close_pane",
    "split_view",
    "select_construct",
    "open_construct",
    "open_file",
    "select_region",
    "select_primers",
    "open_wizard",
    "open_help",
    "toggle_layer",
    "update_settings",
    "get_settings",
    "get_state",
    "refresh_view",
    "fetch_and_open",
    "color_features",
    "set_panel_visibility",
    "open_bottom_tab",
    "arm_digest",
    "export_figure",
]

UIPanelId = Literal[
    "fred_dock",
    "activity_rail",
    "flyout",
    "layer_strip",
    "bottom_bar",
    "footer",
    "secondary",
]


class UIControlInput(BaseModel):
    """Validated command payload for controlling UI layout, selection, and TOML settings."""

    model_config = ConfigDict(extra="forbid")

    action: UIControlAction = Field(
        description="UI operation or plain-text settings action to perform."
    )
    pane: str | None = Field(
        default=None,
        description="Primary UI pane identifier (e.g., 'circular', 'linear', 'sequence', 'gel', 'molstar', 'fred').",
    )
    secondary_pane: str | None = Field(
        default=None,
        description="Secondary split pane identifier when configuring split view.",
    )
    split_enabled: bool | None = Field(
        default=None,
        description="Whether dual-pane split view is active.",
    )
    split_ratio: float | None = Field(
        default=None,
        description="Primary-to-secondary split ratio (typically 0.2 to 0.8).",
    )
    fred_dock_width_px: int | None = Field(
        default=None,
        description="Fred assistant dock width in pixels.",
    )
    fred_dock_position: Literal["right", "bottom", "wide"] | None = Field(
        default=None,
        description="Fred assistant dock placement mode.",
    )
    construct_id: str | None = Field(
        default=None,
        description="Target open construct ID or 'active'.",
    )
    path: str | None = Field(
        default=None,
        description="Workspace sequence path or vector ID for `open_construct`.",
    )
    start: int | None = Field(
        default=None,
        description="0-based inclusive start coordinate for region selection.",
    )
    end: int | None = Field(
        default=None,
        description="0-based exclusive end coordinate for region selection.",
    )
    fwd_primer: str | None = Field(
        default=None,
        description="Forward primer ID or name to select on the active construct.",
    )
    rev_primer: str | None = Field(
        default=None,
        description="Reverse primer ID or name to select on the active construct.",
    )
    wizard_id: str | None = Field(
        default=None,
        description="Target wizard identifier for `open_wizard`.",
    )
    prefill: dict[str, Any] = Field(
        default_factory=dict,
        description="Optional prefill values passed to the opened wizard modal.",
    )
    help_topic: str | None = Field(
        default=None,
        description="Help topic, tool ID, or wizard ID to display.",
    )
    layer: str | None = Field(
        default=None,
        description="Map/editor overlay layer identifier (e.g., 'features', 'primers', 'enzymes', 'cds_aa').",
    )
    visible: bool | None = Field(
        default=None,
        description="Explicit visibility toggle for `toggle_layer` (omit to flip).",
    )
    settings_patch: dict[str, Any] | None = Field(
        default=None,
        description="Nested patch dictionary applied to `ui_settings` TOML configuration.",
    )
    provider: str | None = Field(
        default=None,
        description="Database provider for `fetch_and_open` (e.g., 'ncbi', 'uniprot', 'rcsb_pdb', 'alphafold_db').",
    )
    accession: str | None = Field(
        default=None,
        description="Database accession identifier for `fetch_and_open`.",
    )
    feature_ids: list[str] = Field(
        default_factory=list,
        description="Target feature IDs or labels to recolor in `color_features`.",
    )
    feature_type: str | None = Field(
        default=None,
        description="Target feature type filter for `color_features` (e.g., 'CDS', 'promoter').",
    )
    color: str | None = Field(
        default=None,
        description="Hex or CSS color value for `color_features` (e.g., '#e11d48').",
    )
    panel: UIPanelId | None = Field(
        default=None,
        description="Workbench panel identifier for `set_panel_visibility`.",
    )
    tab: str | None = Field(
        default=None,
        description="Bottom view switcher tab identifier for `open_bottom_tab`.",
    )
    enzymes: list[str] = Field(
        default_factory=list,
        description="Restriction enzyme names to arm in 2-click digest mode for `arm_digest`.",
    )
    view: str | None = Field(
        default=None,
        description="Target canvas/view name for `export_figure` (e.g., 'circular', 'linear', 'sequence', 'gel', 'lineage').",
    )
    format: Literal["svg", "png", "jpg", "pdf"] | None = Field(
        default=None,
        description="Export format for `export_figure`.",
    )
    output_path: str | None = Field(
        default=None,
        description="Workspace-relative output path for `export_figure`.",
    )

    @field_validator("feature_ids", "enzymes", mode="before")
    @classmethod
    def _coerce_string_list(cls, value: Any) -> list[str]:
        if value is None:
            return []
        if isinstance(value, str):
            return [tok.strip() for tok in value.split(",") if tok.strip()]
        if isinstance(value, (list, tuple)):
            return [str(tok).strip() for tok in value if str(tok).strip()]
        raise ValueError("Expected a list of strings or comma-separated string.")


class UIControlSettings(BaseToolSettings):
    """Deterministic settings for `ui_control`."""

    model_config = ConfigDict(extra="forbid")

    persist_settings: bool = Field(
        default=True,
        description="Persist `update_settings` changes to workspace UI TOML overrides when available.",
    )


class UIControlOutput(BaseModel):
    """Structured command/settings response emitted by `ui_control`."""

    model_config = ConfigDict(extra="forbid")

    status: Literal["ok", "warning", "error"] = "ok"
    action: str
    record: dict[str, Any] | None = Field(
        default=None,
        description="Loaded SequenceRecord payload when opening a construct.",
    )
    resolved_path: str | None = Field(
        default=None,
        description="Workspace-relative path loaded for `open_construct`.",
    )
    ui_command: dict[str, Any] | None = None
    ui_settings: dict[str, Any] | None = None
    summary: str
    warnings: list[str] = Field(default_factory=list)
