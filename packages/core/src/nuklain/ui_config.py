"""Plain-text TOML UI configuration loader, validator, and reversible writer for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import copy
import hashlib
import os
import re
import tomllib
import uuid
from collections.abc import Mapping
from pathlib import Path
from typing import Any, Literal

import tomli_w
from pydantic import BaseModel, ConfigDict, Field, field_validator

from nuklain.identity import ATTRIBUTION
from nuklain.journal.ledger import ChangeJournal
from nuklain.resources import resolve_config_dir

UI_SETTINGS_FILENAME = "ui_settings.toml"
UI_PALETTES_FILENAME = "ui_palettes.toml"
UI_KEYBINDINGS_FILENAME = "ui_keybindings.toml"

_HEX_COLOR_RE = re.compile(r"^#(?:[0-9a-fA-F]{3}|[0-9a-fA-F]{6}|[0-9a-fA-F]{8})$")
_SETTINGS_SECTION_KEYS = frozenset(
    {
        "layout",
        "fred",
        "sequence_view",
        "primers",
        "pcr",
        "circular_map",
        "linear_map",
        "notifications",
        "fred_guards",
    }
)


def _reject_bool(value: Any) -> Any:
    if isinstance(value, bool):
        raise ValueError("Boolean is not valid for numeric configuration field.")
    return value


def _validate_hex_color(value: str) -> str:
    if not isinstance(value, str) or not _HEX_COLOR_RE.match(value.strip()):
        raise ValueError(f"Expected hex color (#RGB, #RRGGBB, or #RRGGBBAA), got {value!r}.")
    return value.strip()


def _validate_non_empty_str(value: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError("Configuration string value must be non-empty.")
    return value


def _default_feature_colors() -> dict[str, str]:
    return {
        "CDS": "#2563eb",
        "promoter": "#16a34a",
        "terminator": "#dc2626",
        "rep_origin": "#0284c7",
        "primer_bind": "#7c3aed",
        "misc_feature": "#64748b",
        "rbs": "#ea580c",
        "gene": "#ca8a04",
        "regulatory": "#0d9488",
        "protein_bind": "#db2777",
        "default": "#475569",
    }


def _default_ancestor_palette() -> list[str]:
    return [
        "#2563eb",
        "#16a34a",
        "#7c3aed",
        "#d97706",
        "#db2777",
        "#0d9488",
        "#dc2626",
        "#4f46e5",
    ]


def _default_keybindings() -> dict[str, str]:
    return {
        "command_palette": "Ctrl+K",
        "open_file": "Ctrl+O",
        "save_file": "Ctrl+S",
        "find_motif": "Ctrl+F",
        "run_pcr_wizard": "Ctrl+Shift+P",
        "toggle_fred_wide": "Ctrl+Shift+F",
        "undo_fred_tx": "Ctrl+Z",
        "help_docs": "F1",
        "toggle_fred_dock": "Ctrl+J",
        "toggle_activity_rail": "Ctrl+B",
        "toggle_complement_strand": "Alt+C",
    }


class LayoutSettings(BaseModel):
    """Workbench dock sizes, active panes, split ratio, and 3D auto-hide policy."""

    model_config = ConfigDict(extra="forbid")

    explorer_width_px: int = Field(default=240, ge=80, le=800)
    fred_dock_width_px: int = Field(default=380, ge=200, le=1200)
    fred_dock_position: Literal["right", "bottom", "wide"] = "right"
    fred_bottom_height_px: int = Field(default=260, ge=100, le=900)
    primary_pane: str = "map"
    secondary_pane: str = "sequence"
    split_enabled: bool = False
    split_ratio: float = Field(default=0.52, gt=0.05, lt=0.95)
    auto_hide_molstar_when_empty: bool = True
    visible_panes: list[str] = Field(
        default_factory=lambda: ["map", "sequence", "enzymes", "primers", "gel", "history"]
    )
    view_tabs_position: Literal["bottom", "top"] = "bottom"
    split_orientation: Literal["vertical", "horizontal"] = "vertical"
    show_activity_rail: bool = True
    activity_rail_width_px: int = Field(default=44, ge=32, le=96)
    flyout_width_px: int = Field(default=260, ge=160, le=600)
    show_layer_strip: bool = True
    show_status_footer: bool = True
    fred_dock_open: bool = True
    visible_bottom_tabs: list[str] = Field(
        default_factory=lambda: [
            "map",
            "sequence",
            "enzymes",
            "primers",
            "gel",
            "history",
            "molstar",
        ]
    )

    @field_validator(
        "explorer_width_px",
        "fred_dock_width_px",
        "fred_bottom_height_px",
        "split_ratio",
        "activity_rail_width_px",
        "flyout_width_px",
        mode="before",
    )
    @classmethod
    def _no_bool_numbers(cls, value: Any) -> Any:
        return _reject_bool(value)

    @field_validator("primary_pane", "secondary_pane")
    @classmethod
    def _non_empty_pane_id(cls, value: str) -> str:
        return _validate_non_empty_str(value)


class FredUiSettings(BaseModel):
    """UI-level autonomy policy, streaming display, and profile selection for Fred."""

    model_config = ConfigDict(extra="forbid")

    confirm_policy: Literal["autonomous_tracked", "confirm_destructive", "read_only"] = (
        "autonomous_tracked"
    )
    show_thinking_trace: bool = True
    stream_markdown: bool = True
    default_dock_mode: Literal["right", "bottom", "wide"] = "right"
    max_tool_steps: int = Field(default=16, ge=1, le=128)
    active_profile: str = "local_openai_compat"
    thinking_mode: Literal["off", "fast", "auto", "deep"] = "auto"

    @field_validator("max_tool_steps", mode="before")
    @classmethod
    def _no_bool_steps(cls, value: Any) -> Any:
        return _reject_bool(value)

    @field_validator("active_profile")
    @classmethod
    def _non_empty_profile(cls, value: str) -> str:
        return _validate_non_empty_str(value)


class SequenceViewSettings(BaseModel):
    """Base-aligned sequence editor display, translation frame, and enzyme tracks."""

    model_config = ConfigDict(extra="forbid")

    translation_mode: Literal["off", "cds_only", "1frame", "3frame", "6frame"] = "cds_only"
    show_primers: bool = True
    show_enzymes: bool = True
    show_features: bool = True
    show_ruler: bool = True
    bases_per_row: int = Field(default=60, ge=20, le=200)
    bases_per_row_mode: Literal["auto_fit_10", "fixed"] = "auto_fit_10"
    enzyme_label_density: Literal["compact", "all", "unique_only"] = "compact"
    show_complement_strand: bool = False
    font_size_px: int = Field(default=13, ge=9, le=24)
    row_gap_px: int = Field(default=6, ge=0, le=24)

    @field_validator("bases_per_row", "font_size_px", "row_gap_px", mode="before")
    @classmethod
    def _no_bool_bases(cls, value: Any) -> Any:
        return _reject_bool(value)


class PrimerRenderingSettings(BaseModel):
    """Directional primer arrow visibility, 5' tail rendering, and colors."""

    model_config = ConfigDict(extra="forbid")

    show_on_circular: bool = True
    show_on_linear: bool = True
    show_on_sequence: bool = True
    show_5prime_tails: bool = True
    show_labels: bool = True
    fwd_color: str = "#1d6fd6"
    rev_color: str = "#d95f02"
    selected_color: str = "#ff2e93"
    arrow_width_px: float = Field(default=6.5, gt=0.5, le=24.0)

    @field_validator("arrow_width_px", mode="before")
    @classmethod
    def _no_bool_width(cls, value: Any) -> Any:
        return _reject_bool(value)

    @field_validator("fwd_color", "rev_color", "selected_color")
    @classmethod
    def _valid_primer_hex(cls, value: str) -> str:
        return _validate_hex_color(value)


class PcrUiSettings(BaseModel):
    """Default polymerase, annealing temperature, and buffer settings for UI PCR controls."""

    model_config = ConfigDict(extra="forbid")

    polymerase: Literal["Q5", "Phusion", "Taq", "Platinum_II"] = "Q5"
    annealing_temp_mode: Literal["auto", "manual"] = "auto"
    annealing_temp_c: float | None = Field(default=60.0, ge=30.0, le=85.0)
    dmso_pct: float = Field(default=0.0, ge=0.0, le=20.0)
    tm_method: Literal["santalucia1998", "breslauer1986"] = "santalucia1998"
    salt_correction: Literal["owczarzy2008", "owczarzy2004", "santalucia1998"] = "owczarzy2008"
    na_mm: float = Field(default=50.0, ge=1.0, le=1000.0)
    mg_mm: float = Field(default=2.0, ge=0.0, le=50.0)
    dntp_mm: float = Field(default=0.2, ge=0.0, le=10.0)
    primer_conc_nm: float = Field(default=500.0, ge=1.0, le=10000.0)
    cycles: int = Field(default=30, ge=10, le=50)
    phosphorylate_primers: bool = False

    @field_validator(
        "annealing_temp_c",
        "dmso_pct",
        "na_mm",
        "mg_mm",
        "dntp_mm",
        "primer_conc_nm",
        "cycles",
        mode="before",
    )
    @classmethod
    def _no_bool_numbers(cls, value: Any) -> Any:
        return _reject_bool(value)


class CircularMapSettings(BaseModel):
    """Circular plasmid map track toggles, stroke/font geometry, and annotation callout style."""

    model_config = ConfigDict(extra="forbid")

    show_primers: bool = True
    show_enzymes: bool = True
    show_features: bool = True
    show_gc_ring: bool = False
    label_style: Literal["radial", "leader"] = "leader"
    ring_stroke_px: float = Field(default=2.5, gt=0.5, le=12.0)
    feature_arc_width_px: float = Field(default=14.0, ge=4.0, le=32.0)
    enzyme_tick_px: float = Field(default=8.0, ge=2.0, le=24.0)
    label_font_size_px: float = Field(default=10.0, ge=7.0, le=20.0)
    max_visible_labels: int = Field(default=48, ge=4, le=250)
    color_mode: Literal["feature_type", "ancestor_origin"] = "feature_type"

    @field_validator(
        "ring_stroke_px",
        "feature_arc_width_px",
        "enzyme_tick_px",
        "label_font_size_px",
        "max_visible_labels",
        mode="before",
    )
    @classmethod
    def _no_bool_numbers(cls, value: Any) -> Any:
        return _reject_bool(value)


class LinearMapSettings(BaseModel):
    """Linear construct map track lane height, gap, ruler offset, and color mode."""

    model_config = ConfigDict(extra="forbid")

    lane_height_px: int = Field(default=20, ge=8, le=64)
    lane_gap_px: int = Field(default=6, ge=0, le=32)
    ruler_y_px: int = Field(default=48, ge=16, le=128)
    color_mode: Literal["feature_type", "ancestor_origin"] = "feature_type"

    @field_validator("lane_height_px", "lane_gap_px", "ruler_y_px", mode="before")
    @classmethod
    def _no_bool_numbers(cls, value: Any) -> Any:
        return _reject_bool(value)


class NotificationSettings(BaseModel):
    """Toast notification auto-dismiss timeouts, stack cap, and viewport placement."""

    model_config = ConfigDict(extra="forbid")

    auto_dismiss: bool = True
    info_timeout_ms: int = Field(default=4000, ge=500, le=60000)
    warning_timeout_ms: int = Field(default=6500, ge=500, le=60000)
    error_timeout_ms: int = Field(default=10000, ge=500, le=120000)
    max_visible: int = Field(default=3, ge=1, le=20)
    pause_on_hover: bool = True
    position: Literal["bottom-right", "top-right"] = "bottom-right"

    @field_validator(
        "info_timeout_ms",
        "warning_timeout_ms",
        "error_timeout_ms",
        "max_visible",
        mode="before",
    )
    @classmethod
    def _no_bool_numbers(cls, value: Any) -> Any:
        return _reject_bool(value)


class FredGuardSettings(BaseModel):
    """Runtime guardrails bounding inline DNA snippets, thinking traces, and loop errors."""

    model_config = ConfigDict(extra="forbid")

    max_inline_dna_bases: int = Field(default=120, ge=0, le=10000)
    max_thinking_chars: int = Field(default=32000, ge=500, le=200000)
    max_context_tokens: int = Field(default=48000, ge=2048, le=1000000)
    max_identical_errors: int = Field(default=2, ge=1, le=20)
    repeat_ngram_abort: bool = True
    chunk_stall_timeout_s: float = Field(default=45.0, gt=0.5, le=600.0)

    @field_validator(
        "max_inline_dna_bases",
        "max_thinking_chars",
        "max_context_tokens",
        "max_identical_errors",
        "chunk_stall_timeout_s",
        mode="before",
    )
    @classmethod
    def _no_bool_numbers(cls, value: Any) -> Any:
        return _reject_bool(value)


class PaletteSettings(BaseModel):
    """UI theme surface tokens, feature type colors, and plate QC status colors."""

    model_config = ConfigDict(extra="forbid")

    feature_colors: dict[str, str] = Field(default_factory=_default_feature_colors)
    surface_bg: str = "#f8fafc"
    surface_panel: str = "#ffffff"
    text_primary: str = "#0f172a"
    accent_primary: str = "#0284c7"
    enzyme_color: str = "#b91c1c"
    gel_band_color: str = "#e2e8f0"
    plate_pass_color: str = "#22c55e"
    plate_warn_color: str = "#f59e0b"
    plate_fail_color: str = "#ef4444"
    dark_surface_bg: str = "#0b1120"
    dark_surface_panel: str = "#0f172a"
    dark_text_primary: str = "#e2e8f0"
    canvas_bg_light: str = "#ffffff"
    canvas_bg_dark: str = "#0f172a"
    backbone_stroke_light: str = "#334155"
    backbone_stroke_dark: str = "#64748b"
    selection_fill_hex: str = "#0ea5e9"
    ancestor_palette: list[str] = Field(default_factory=_default_ancestor_palette)

    @field_validator(
        "surface_bg",
        "surface_panel",
        "text_primary",
        "accent_primary",
        "enzyme_color",
        "gel_band_color",
        "plate_pass_color",
        "plate_warn_color",
        "plate_fail_color",
        "dark_surface_bg",
        "dark_surface_panel",
        "dark_text_primary",
        "canvas_bg_light",
        "canvas_bg_dark",
        "backbone_stroke_light",
        "backbone_stroke_dark",
        "selection_fill_hex",
    )
    @classmethod
    def _valid_surface_hex(cls, value: str) -> str:
        return _validate_hex_color(value)

    @field_validator("feature_colors")
    @classmethod
    def _valid_feature_colors(cls, value: dict[str, str]) -> dict[str, str]:
        return {str(k): _validate_hex_color(v) for k, v in value.items()}

    @field_validator("ancestor_palette")
    @classmethod
    def _valid_ancestor_palette(cls, value: list[str]) -> list[str]:
        if not value:
            raise ValueError("ancestor_palette must contain at least one hex color.")
        return [_validate_hex_color(v) for v in value]


class KeybindingsConfig(BaseModel):
    """Configurable keyboard shortcut map loaded from `configs/ui_keybindings.toml`."""

    model_config = ConfigDict(extra="forbid")

    bindings: dict[str, str] = Field(default_factory=_default_keybindings)

    @field_validator("bindings")
    @classmethod
    def _valid_bindings(cls, value: dict[str, str]) -> dict[str, str]:
        return {
            _validate_non_empty_str(str(k)): _validate_non_empty_str(v)
            for k, v in value.items()
        }


class UiConfigBundle(BaseModel):
    """Unified validated UI configuration bundle across all `configs/ui_*.toml` files."""

    model_config = ConfigDict(extra="forbid")

    layout: LayoutSettings = Field(default_factory=LayoutSettings)
    fred: FredUiSettings = Field(default_factory=FredUiSettings)
    sequence_view: SequenceViewSettings = Field(default_factory=SequenceViewSettings)
    primers: PrimerRenderingSettings = Field(default_factory=PrimerRenderingSettings)
    pcr: PcrUiSettings = Field(default_factory=PcrUiSettings)
    circular_map: CircularMapSettings = Field(default_factory=CircularMapSettings)
    linear_map: LinearMapSettings = Field(default_factory=LinearMapSettings)
    notifications: NotificationSettings = Field(default_factory=NotificationSettings)
    fred_guards: FredGuardSettings = Field(default_factory=FredGuardSettings)
    palettes: PaletteSettings = Field(default_factory=PaletteSettings)
    keybindings: KeybindingsConfig = Field(default_factory=KeybindingsConfig)
    version: str = ""


class _UiSettingsFileModel(BaseModel):
    model_config = ConfigDict(extra="forbid")

    layout: LayoutSettings = Field(default_factory=LayoutSettings)
    fred: FredUiSettings = Field(default_factory=FredUiSettings)
    sequence_view: SequenceViewSettings = Field(default_factory=SequenceViewSettings)
    primers: PrimerRenderingSettings = Field(default_factory=PrimerRenderingSettings)
    pcr: PcrUiSettings = Field(default_factory=PcrUiSettings)
    circular_map: CircularMapSettings = Field(default_factory=CircularMapSettings)
    linear_map: LinearMapSettings = Field(default_factory=LinearMapSettings)
    notifications: NotificationSettings = Field(default_factory=NotificationSettings)
    fred_guards: FredGuardSettings = Field(default_factory=FredGuardSettings)


def resolve_ui_config_dir(config_dir: Path | None = None) -> Path:
    """Resolve UI config directory from explicit path, `NUKLAIN_CONFIG_DIR`, repo `configs/`, or bundled `_data`."""
    if config_dir is not None:
        return Path(config_dir).resolve()
    env_dir = os.environ.get("NUKLAIN_CONFIG_DIR", "").strip()
    if env_dir:
        return Path(env_dir).resolve()
    resolved = resolve_config_dir("configs", env_var=None)
    if resolved is not None:
        return resolved
    return (Path.cwd() / "configs").resolve()


def get_ui_config_version(config_dir: Path | None = None) -> str:
    """Compute a deterministic SHA-256 digest over the plain-text UI TOML files."""
    resolved = resolve_ui_config_dir(config_dir)
    digest = hashlib.sha256()
    for filename in (UI_SETTINGS_FILENAME, UI_PALETTES_FILENAME, UI_KEYBINDINGS_FILENAME):
        digest.update(filename.encode("utf-8"))
        digest.update(b"\x00")
        fpath = resolved / filename
        if fpath.is_file():
            digest.update(fpath.read_bytes())
        else:
            digest.update(b"<missing>")
    return f"sha256:{digest.hexdigest()}"


def _load_toml_dict(path: Path) -> dict[str, Any]:
    data = tomllib.loads(path.read_text(encoding="utf-8"))
    return dict(data)


def load_ui_config(config_dir: Path | None = None) -> UiConfigBundle:
    """Load and validate all `ui_*.toml` files into a `UiConfigBundle`."""
    resolved = resolve_ui_config_dir(config_dir)

    settings_path = resolved / UI_SETTINGS_FILENAME
    if settings_path.is_file():
        settings_model = _UiSettingsFileModel.model_validate(_load_toml_dict(settings_path))
    else:
        settings_model = _UiSettingsFileModel()

    palettes_path = resolved / UI_PALETTES_FILENAME
    if palettes_path.is_file():
        palettes_model = PaletteSettings.model_validate(_load_toml_dict(palettes_path))
    else:
        palettes_model = PaletteSettings()

    keybindings_path = resolved / UI_KEYBINDINGS_FILENAME
    if keybindings_path.is_file():
        keybindings_model = KeybindingsConfig.model_validate(_load_toml_dict(keybindings_path))
    else:
        keybindings_model = KeybindingsConfig()

    return UiConfigBundle(
        layout=settings_model.layout,
        fred=settings_model.fred,
        sequence_view=settings_model.sequence_view,
        primers=settings_model.primers,
        pcr=settings_model.pcr,
        circular_map=settings_model.circular_map,
        linear_map=settings_model.linear_map,
        notifications=settings_model.notifications,
        fred_guards=settings_model.fred_guards,
        palettes=palettes_model,
        keybindings=keybindings_model,
        version=get_ui_config_version(resolved),
    )


def _strict_deep_merge(base: dict[str, Any], updates: Mapping[str, Any]) -> dict[str, Any]:
    merged = copy.deepcopy(base)
    for key, value in updates.items():
        existing = merged.get(key)
        if isinstance(existing, dict) and isinstance(value, Mapping):
            merged[key] = _strict_deep_merge(existing, value)
        else:
            merged[key] = copy.deepcopy(value)
    return merged


def _render_toml_with_header(description: str, payload: dict[str, Any]) -> str:
    body = tomli_w.dumps(payload)
    return f"# {description}\n# {ATTRIBUTION}\n\n{body}"


def _atomic_write_bytes(target: Path, data: bytes) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = target.parent / f".{target.name}.{uuid.uuid4().hex}.tmp"
    with tmp_path.open("wb") as fh:
        fh.write(data)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp_path, target)


def update_ui_config(
    patch: dict[str, Any],
    *,
    config_dir: Path | None = None,
    journal: ChangeJournal | None = None,
    actor: str = "ui",
    summary: str = "Update UI settings",
) -> UiConfigBundle:
    """Validate `patch` against `UiConfigBundle`, persist affected TOML files, and optionally journal."""
    if not isinstance(patch, Mapping):
        raise TypeError("UI config patch must be a mapping.")

    resolved = resolve_ui_config_dir(config_dir)
    current = load_ui_config(resolved)
    base_dict = current.model_dump(exclude={"version"})
    merged = _strict_deep_merge(base_dict, patch)

    # Strict validation BEFORE touching disk or opening a journal transaction.
    validated = UiConfigBundle.model_validate(merged)

    writes: list[tuple[Path, bytes]] = []
    if any(k in _SETTINGS_SECTION_KEYS for k in patch):
        settings_payload = validated.model_dump(include=set(_SETTINGS_SECTION_KEYS), exclude_none=True)
        settings_text = _render_toml_with_header(
            "Plain-text UI layout, Fred copilot, sequence viewer, primer, and circular map settings for NuklAIn.",
            settings_payload,
        )
        writes.append((resolved / UI_SETTINGS_FILENAME, settings_text.encode("utf-8")))

    if "palettes" in patch:
        palettes_payload = validated.palettes.model_dump()
        palettes_text = _render_toml_with_header(
            "Plain-text UI surface, feature, gel, and plate QC color palettes for NuklAIn.",
            palettes_payload,
        )
        writes.append((resolved / UI_PALETTES_FILENAME, palettes_text.encode("utf-8")))

    if "keybindings" in patch:
        keybindings_payload = validated.keybindings.model_dump()
        keybindings_text = _render_toml_with_header(
            "Plain-text keyboard shortcut bindings for NuklAIn UI.",
            keybindings_payload,
        )
        writes.append((resolved / UI_KEYBINDINGS_FILENAME, keybindings_text.encode("utf-8")))

    if not writes:
        return current

    if journal is not None:
        with journal.transaction(
            actor=actor,
            summary=summary,
            metadata={"config_dir": str(resolved), "updated_keys": sorted(patch.keys())},
        ) as tx_id:
            for target, after_bytes in writes:
                before_bytes = target.read_bytes() if target.is_file() else None
                _atomic_write_bytes(target, after_bytes)
                journal.record_file_change(
                    tx_id,
                    target,
                    before_bytes,
                    after_bytes,
                    kind="config_edit",
                )
    else:
        for target, after_bytes in writes:
            _atomic_write_bytes(target, after_bytes)

    return load_ui_config(resolved)


__all__ = [
    "CircularMapSettings",
    "FredGuardSettings",
    "FredUiSettings",
    "KeybindingsConfig",
    "LayoutSettings",
    "LinearMapSettings",
    "NotificationSettings",
    "PaletteSettings",
    "PcrUiSettings",
    "PrimerRenderingSettings",
    "SequenceViewSettings",
    "UI_KEYBINDINGS_FILENAME",
    "UI_PALETTES_FILENAME",
    "UI_SETTINGS_FILENAME",
    "UiConfigBundle",
    "get_ui_config_version",
    "load_ui_config",
    "resolve_ui_config_dir",
    "update_ui_config",
]
