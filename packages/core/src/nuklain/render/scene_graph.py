"""Declarative Pydantic v2 FigureSceneGraph and TOML preset models for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import tomllib
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field

from nuklain.model.intervals import Strand, Topology
from nuklain.resources import resolve_config_file

ViewMode = Literal["circular", "linear", "sequence", "gel"]
ExportFormat = Literal["svg", "png", "jpg", "pdf"]
LabelKind = Literal[
    "feature",
    "enzyme",
    "primer",
    "tick",
    "gel_band",
    "gel_lane",
    "title",
    "subtitle",
    "center",
    "sequence_ruler",
]
TextAnchor = Literal["start", "middle", "end"]
Hemisphere = Literal["left", "right", "top", "bottom", "center"]

BUILTIN_FIGURE_PRESETS: tuple[str, ...] = (
    "publication_light",
    "snapgene_classic",
    "compact_qc",
    "gel_default",
)


class CanvasPreset(BaseModel):
    """Canvas geometry, DPI, and base surface color settings."""

    width: float = Field(default=1040.0, gt=0.0)
    height: float = Field(default=820.0, gt=0.0)
    padding: float = Field(default=36.0, ge=0.0)
    dpi: int = Field(default=300, ge=72, le=1200)
    background: str = "#FFFFFF"
    surface: str = "#F8FAFC"
    border: str = "#CBD5E1"
    text_primary: str = "#0F172A"
    text_secondary: str = "#475569"
    axis_stroke: str = "#334155"
    leader_stroke: str = "#64748B"
    leader_width: float = Field(default=1.0, gt=0.0)
    tick_stroke: str = "#64748B"


class TypographyPreset(BaseModel):
    """Font families and point sizes used across views."""

    font_family: str = "DejaVu Sans, Liberation Sans, Arial, sans-serif"
    mono_font_family: str = "DejaVu Sans Mono, Liberation Mono, monospace"
    title_size: float = Field(default=18.0, gt=0.0)
    subtitle_size: float = Field(default=11.5, gt=0.0)
    label_size: float = Field(default=10.0, gt=0.0)
    tick_size: float = Field(default=8.5, gt=0.0)
    sequence_size: float = Field(default=11.0, gt=0.0)
    gel_label_size: float = Field(default=10.0, gt=0.0)


class CircularPreset(BaseModel):
    """Ring radii, track widths, and callout spacing for circular plasmid maps."""

    backbone_radius: float = Field(default=185.0, gt=10.0)
    feature_ring_radius: float = Field(default=185.0, gt=10.0)
    feature_track_width: float = Field(default=15.0, gt=2.0)
    feature_track_gap: float = Field(default=5.0, ge=0.0)
    primer_ring_offset: float = Field(default=20.0, ge=4.0)
    tick_length: float = Field(default=6.0, ge=1.0)
    callout_offset: float = Field(default=54.0, ge=8.0)
    hemisphere_margin: float = Field(default=24.0, ge=4.0)
    max_ring_lanes: int = Field(default=4, ge=1, le=12)


class LinearPreset(BaseModel):
    """Track heights and swimlane spacing for linear construct maps."""

    track_height: float = Field(default=16.0, gt=2.0)
    track_gap: float = Field(default=7.0, ge=1.0)
    ruler_height: float = Field(default=28.0, gt=4.0)
    lane_height: float = Field(default=18.0, gt=4.0)
    primer_height: float = Field(default=12.0, gt=2.0)
    enzyme_row_height: float = Field(default=18.0, gt=4.0)
    max_feature_lanes: int = Field(default=8, ge=1, le=32)


class SequencePreset(BaseModel):
    """Wrapped sequence grid dimensions for sequence-level views."""

    bases_per_row: int = Field(default=80, ge=20, le=200)
    row_height: float = Field(default=54.0, gt=16.0)
    char_width: float = Field(default=8.0, gt=2.0)
    annotation_track_height: float = Field(default=12.0, gt=4.0)
    max_rows: int = Field(default=40, ge=1, le=500)


class GelPreset(BaseModel):
    """Virtual agarose gel chamber geometry, band palette, and log-mobility bounds."""

    gel_background: str = "#0F172A"
    well_color: str = "#1E293B"
    band_color: str = "#E2E8F0"
    ladder_band_color: str = "#38BDF8"
    lane_width: float = Field(default=56.0, gt=12.0)
    lane_gap: float = Field(default=24.0, ge=4.0)
    top_margin: float = Field(default=76.0, ge=20.0)
    bottom_margin: float = Field(default=44.0, ge=10.0)
    gel_percent: float = Field(default=1.0, ge=0.3, le=4.0)
    min_bp: int = Field(default=100, ge=10)
    max_bp: int = Field(default=15000, gt=100)


class SolverPreset(BaseModel):
    """Deterministic label collision solver parameters."""

    label_padding_x: float = Field(default=4.0, ge=0.0)
    label_padding_y: float = Field(default=2.5, ge=0.0)
    min_slot_gap: float = Field(default=4.0, ge=0.5)
    callout_column_gap: float = Field(default=18.0, ge=2.0)
    max_iterations: int = Field(default=400, ge=10, le=5000)
    allow_canvas_expansion: bool = True
    char_width_factor: float = Field(default=0.62, gt=0.2, le=1.2)


class PalettePreset(BaseModel):
    """Feature-type to hex color mapping."""

    model_config = ConfigDict(extra="allow")

    CDS: str = "#2563EB"
    promoter: str = "#059669"
    terminator: str = "#DC2626"
    rep_origin: str = "#D97706"
    primer_bind: str = "#7C3AED"
    misc_feature: str = "#64748B"
    rbs: str = "#0D9488"
    gene: str = "#1D4ED8"
    regulatory: str = "#10B981"
    protein_bind: str = "#9333EA"
    primer: str = "#7C3AED"
    enzyme: str = "#B91C1C"
    default: str = "#475569"

    def color_for(self, feature_type: str, override: str | None = None) -> str:
        """Resolve color for `feature_type`, honoring explicit hex overrides."""
        if override and override.strip():
            return override.strip()
        key = feature_type.strip()
        data = self.model_dump()
        if key in data and isinstance(data[key], str):
            return str(data[key])
        low_map = {k.lower(): v for k, v in data.items() if isinstance(v, str)}
        return low_map.get(key.lower(), self.default)


class FigurePreset(BaseModel):
    """Complete validated figure styling preset loaded from `configs/figure_presets/*.toml`."""

    name: str
    description: str = ""
    default_view_mode: ViewMode = "circular"
    canvas: CanvasPreset = Field(default_factory=CanvasPreset)
    typography: TypographyPreset = Field(default_factory=TypographyPreset)
    circular: CircularPreset = Field(default_factory=CircularPreset)
    linear: LinearPreset = Field(default_factory=LinearPreset)
    sequence: SequencePreset = Field(default_factory=SequencePreset)
    gel: GelPreset = Field(default_factory=GelPreset)
    solver: SolverPreset = Field(default_factory=SolverPreset)
    palette: PalettePreset = Field(default_factory=PalettePreset)


def resolve_figure_preset_path(preset: str, workspace_root: Path | None = None) -> Path:
    """Resolve `configs/figure_presets/<preset>.toml` checking workspace, env, repo, and bundled `_data`."""
    raw = preset.strip()
    if raw.endswith(".toml"):
        direct = Path(raw)
        resolved_direct = resolve_config_file(direct, workspace_root=workspace_root, env_var=None)
        if resolved_direct is not None:
            return resolved_direct
        if direct.is_file():
            return direct
        raise FileNotFoundError(f"Figure preset file not found: `{preset}`.")

    rel_path = Path("configs") / "figure_presets" / f"{raw}.toml"
    resolved = resolve_config_file(rel_path, workspace_root=workspace_root)
    if resolved is not None:
        return resolved
    raise FileNotFoundError(
        f"Unknown figure preset `{preset}` (expected `{rel_path.as_posix()}`)."
    )


def load_figure_preset(preset: str, workspace_root: Path | None = None) -> FigurePreset:
    """Load and validate a declarative TOML figure preset."""
    path = resolve_figure_preset_path(preset, workspace_root=workspace_root)
    parsed = tomllib.loads(path.read_text(encoding="utf-8"))
    return FigurePreset.model_validate(parsed)


class Point2D(BaseModel):
    """2D Cartesian coordinate in logical canvas pixels."""

    x: float
    y: float


class BoundingBox(BaseModel):
    """Axis-aligned bounding box `[x, y, width, height]`."""

    x: float
    y: float
    width: float = Field(ge=0.0)
    height: float = Field(ge=0.0)

    def intersects(self, other: BoundingBox, min_gap: float = 0.0) -> bool:
        """Return True if this box overlaps or comes within `min_gap` of `other`."""
        eps = 1e-6
        return (
            self.x < other.x + other.width + min_gap - eps
            and self.x + self.width + min_gap > other.x + eps
            and self.y < other.y + other.height + min_gap - eps
            and self.y + self.height + min_gap > other.y + eps
        )


class PlacedLabel(BaseModel):
    """Collision-resolved text label with explicit AABB `[x, y, width, height]`."""

    id: str
    text: str
    kind: LabelKind = "feature"
    x: float
    y: float
    width: float = Field(gt=0.0)
    height: float = Field(gt=0.0)
    anchor_x: float
    anchor_y: float
    text_anchor: TextAnchor = "start"
    font_size: float = Field(default=10.0, gt=0.0)
    font_family: str = "DejaVu Sans, Liberation Sans, Arial, sans-serif"
    font_weight: Literal["normal", "bold"] = "normal"
    color: str = "#0F172A"
    target_x: float | None = None
    target_y: float | None = None
    displacement_px: float = Field(default=0.0, ge=0.0)
    hemisphere: Hemisphere = "center"
    source_id: str | None = None

    @property
    def bbox(self) -> list[float]:
        """Return axis-aligned bounding box `[x, y, width, height]`."""
        return [self.x, self.y, self.width, self.height]


class LeaderPolyline(BaseModel):
    """Elbow connector polyline linking a sequence anchor to a placed callout label."""

    id: str
    points: list[Point2D]
    stroke: str = "#64748B"
    stroke_width: float = Field(default=1.0, gt=0.0)
    dashed: bool = False
    label_id: str | None = None


class TrackRing(BaseModel):
    """Circular ring or linear horizontal track baseline."""

    id: str
    name: str
    kind: Literal["backbone", "features", "primers", "gc", "ruler", "enzymes"]
    cx: float = 0.0
    cy: float = 0.0
    radius: float = 0.0
    stroke: str = "#334155"
    stroke_width: float = Field(default=1.5, ge=0.0)
    x: float = 0.0
    y: float = 0.0
    width: float = 0.0
    height: float = 0.0


class CircularArcFeature(BaseModel):
    """Circular wedge/arrow arc representing an annotated sequence feature."""

    id: str
    feature_id: str
    label: str
    feature_type: str
    start_bp: int
    end_bp: int
    strand: Strand = 1
    wraps_origin: bool = False
    start_angle_deg: float
    end_angle_deg: float
    inner_radius: float
    outer_radius: float
    lane: int = 0
    color: str
    stroke: str = "#1E293B"
    arrow_path_d: str
    midpoint: Point2D


class LinearArrowFeature(BaseModel):
    """Linear directional arrow polygon representing an annotated sequence feature."""

    id: str
    feature_id: str
    label: str
    feature_type: str
    start_bp: int
    end_bp: int
    strand: Strand = 1
    lane: int = 0
    x: float
    y: float
    width: float
    height: float
    color: str
    stroke: str = "#1E293B"
    polygon_points: list[Point2D]


class TickMark(BaseModel):
    """Coordinate ruler tick mark on circular or linear backbone."""

    position_bp: int
    label: str
    x1: float
    y1: float
    x2: float
    y2: float
    angle_deg: float | None = None
    is_major: bool = True


class EnzymeCallout(BaseModel):
    """Restriction site cut marker and anchor coordinate."""

    id: str
    enzyme: str
    cut_bp: int
    cut_count: int = 1
    is_unique: bool = False
    angle_deg: float | None = None
    anchor: Point2D
    tick_end: Point2D | None = None
    label_id: str


class PrimerArrow(BaseModel):
    """Oligonucleotide primer arrow geometry."""

    id: str
    primer_id: str
    name: str
    start_bp: int
    end_bp: int
    strand: Strand = 1
    tm: float | None = None
    tail_len: int = 0
    color: str = "#7C3AED"
    points: list[Point2D] = Field(default_factory=list)
    path_d: str = ""
    label_id: str | None = None


class SequenceRow(BaseModel):
    """One wrapped double/single-strand nucleotide row for `sequence` view mode."""

    row_index: int
    start_bp: int
    end_bp: int
    forward_seq: str
    complement_seq: str = ""
    x: float
    y: float
    width: float
    height: float
    feature_spans: list[LinearArrowFeature] = Field(default_factory=list)
    primer_spans: list[PrimerArrow] = Field(default_factory=list)
    enzyme_cuts: list[EnzymeCallout] = Field(default_factory=list)


class GelBand(BaseModel):
    """One simulated DNA fragment band inside a gel lane."""

    id: str
    size_bp: int
    relative_mobility: float = Field(ge=0.0, le=1.0)
    intensity: float = Field(default=1.0, ge=0.0, le=1.0)
    x: float
    y: float
    width: float
    height: float
    color: str
    label: str = ""
    is_ladder: bool = False


class GelLane(BaseModel):
    """One vertical electrophoresis lane containing a sample well and DNA bands."""

    id: str
    lane_index: int
    name: str
    is_ladder: bool = False
    x: float
    y: float
    width: float
    height: float
    well_y: float
    bands: list[GelBand] = Field(default_factory=list)


class LayoutDiagnostics(BaseModel):
    """Quantitative metrics certifying collision-free deterministic label placement."""

    collisions: int = Field(default=0, ge=0)
    max_displacement_px: float = Field(default=0.0, ge=0.0)
    mean_displacement_px: float = Field(default=0.0, ge=0.0)
    iterations: int = Field(default=0, ge=0)
    label_count: int = Field(default=0, ge=0)
    canvas_expanded: bool = False
    collision_pairs: list[tuple[str, str]] = Field(default_factory=list)


class FigureSceneGraph(BaseModel):
    """Canonical declarative scene graph consumed by SVG/PDF/PNG/JPG exporters and Wave 3 UI."""

    schema_version: str = "nklfig/1.0"
    view_mode: ViewMode
    preset: str
    width: float = Field(gt=0.0)
    height: float = Field(gt=0.0)
    background: str
    title: str
    subtitle: str = ""
    sequence_id: str = ""
    sequence_length: int = 0
    topology: Topology = "circular"
    center_x: float = 0.0
    center_y: float = 0.0
    tracks: list[TrackRing] = Field(default_factory=list)
    circular_arcs: list[CircularArcFeature] = Field(default_factory=list)
    linear_arrows: list[LinearArrowFeature] = Field(default_factory=list)
    ticks: list[TickMark] = Field(default_factory=list)
    enzyme_callouts: list[EnzymeCallout] = Field(default_factory=list)
    primer_arrows: list[PrimerArrow] = Field(default_factory=list)
    sequence_rows: list[SequenceRow] = Field(default_factory=list)
    gel_lanes: list[GelLane] = Field(default_factory=list)
    gel_chamber: BoundingBox | None = None
    leaders: list[LeaderPolyline] = Field(default_factory=list)
    labels: list[PlacedLabel] = Field(default_factory=list)
    layout_diagnostics: LayoutDiagnostics = Field(default_factory=LayoutDiagnostics)
    metadata: dict[str, Any] = Field(default_factory=dict)
