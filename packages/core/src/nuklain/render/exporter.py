"""Deterministic SVG, PNG, JPG, and vector PDF (`invariant=1`) exporters for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import io
import math
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import resvg_py
from PIL import Image
from reportlab.lib.colors import HexColor
from reportlab.pdfgen import canvas as rl_canvas

from nuklain.identity import ATTRIBUTION
from nuklain.model import SequenceRecord
from nuklain.render.gel_renderer import solve_gel_layout
from nuklain.render.layout_solver import (
    solve_circular_layout,
    solve_linear_layout,
    solve_sequence_layout,
)
from nuklain.render.scene_graph import (
    CircularArcFeature,
    ExportFormat,
    FigurePreset,
    FigureSceneGraph,
    Point2D,
    ViewMode,
    load_figure_preset,
)
from nuklain.render.svg_writer import scene_to_svg

MIME_TYPES: dict[ExportFormat, str] = {
    "svg": "image/svg+xml",
    "png": "image/png",
    "jpg": "image/jpeg",
    "pdf": "application/pdf",
}

_PDF_CHAR_MAP: dict[str, str] = {
    "—": "-",
    "–": "-",
    "·": "-",
    "′": "'",
    "″": '"',
    "→": "->",
    "←": "<-",
    "Δ": "d",
    "μ": "u",
    "°": " deg",
    "\u202f": " ",
    "\xa0": " ",
}


def _pdf_safe_text(text: str) -> str:
    """Normalize text cleanly into WinAnsi/cp1252-compatible characters for ReportLab Type1 fonts."""
    out = text
    for src, dst in _PDF_CHAR_MAP.items():
        out = out.replace(src, dst)
    return out.encode("cp1252", errors="replace").decode("cp1252")


def _parse_hex_rgb(hex_color: str) -> tuple[int, int, int]:
    cleaned = hex_color.strip().lstrip("#")
    if len(cleaned) == 3:
        cleaned = "".join(ch * 2 for ch in cleaned)
    if len(cleaned) != 6:
        return (255, 255, 255)
    try:
        return (int(cleaned[0:2], 16), int(cleaned[2:4], 16), int(cleaned[4:6], 16))
    except ValueError:
        return (255, 255, 255)


def _compute_raster_width(
    scene: FigureSceneGraph,
    dpi: int,
    width_px: int | None = None,
) -> int:
    if width_px is not None:
        return max(100, int(round(max(float(width_px), scene.width))))
    scale = max(1.0, min(2.0, float(dpi) / 150.0))
    target = int(round(scene.width * scale))
    if scene.height * scale > 4000.0:
        cap_scale = 4000.0 / max(1.0, scene.height)
        target = max(int(round(scene.width)), int(round(scene.width * cap_scale)))
    return min(2600, max(100, target))


def export_svg_bytes(
    scene: FigureSceneGraph,
    *,
    preset: FigurePreset | None = None,
) -> bytes:
    """Export `FigureSceneGraph` to deterministic UTF-8 SVG bytes."""
    return scene_to_svg(scene, preset=preset).encode("utf-8")


def export_png_bytes(
    scene: FigureSceneGraph,
    *,
    preset: FigurePreset | None = None,
    dpi: int = 300,
    width_px: int | None = None,
) -> bytes:
    """Rasterize `FigureSceneGraph` via `resvg_py` and normalize deterministic PNG DPI metadata."""
    svg_text = scene_to_svg(scene, preset=preset)
    pixel_w = _compute_raster_width(scene, dpi=dpi, width_px=width_px)
    raw_png = resvg_py.svg_to_bytes(
        svg_text,
        width=pixel_w,
        font_family="DejaVu Sans",
        sans_serif_family="DejaVu Sans",
        monospace_family="DejaVu Sans Mono",
    )
    img = Image.open(io.BytesIO(raw_png))
    out = io.BytesIO()
    img.save(out, format="PNG", dpi=(dpi, dpi), compress_level=6, optimize=False)
    payload = out.getvalue()
    if not payload.startswith(b"\x89PNG\r\n\x1a\n"):
        raise RuntimeError("PNG export failed magic-byte validation.")
    return payload


def export_jpg_bytes(
    scene: FigureSceneGraph,
    *,
    preset: FigurePreset | None = None,
    dpi: int = 300,
    width_px: int | None = None,
    quality: int = 92,
) -> bytes:
    """Rasterize `FigureSceneGraph`, composite onto `scene.background`, and encode deterministic JPEG."""
    svg_text = scene_to_svg(scene, preset=preset)
    pixel_w = _compute_raster_width(scene, dpi=dpi, width_px=width_px)
    raw_png = resvg_py.svg_to_bytes(
        svg_text,
        width=pixel_w,
        font_family="DejaVu Sans",
        sans_serif_family="DejaVu Sans",
        monospace_family="DejaVu Sans Mono",
    )
    rgba = Image.open(io.BytesIO(raw_png)).convert("RGBA")
    bg_rgb = _parse_hex_rgb(scene.background)
    canvas_bg = Image.new("RGBA", rgba.size, (*bg_rgb, 255))
    rgb = Image.alpha_composite(canvas_bg, rgba).convert("RGB")
    out = io.BytesIO()
    rgb.save(
        out,
        format="JPEG",
        quality=quality,
        optimize=False,
        progressive=False,
        dpi=(dpi, dpi),
    )
    payload = out.getvalue()
    if not payload.startswith(b"\xff\xd8\xff"):
        raise RuntimeError("JPG export failed magic-byte validation.")
    return payload


def _polar_pt(cx: float, cy: float, r: float, angle_deg: float) -> tuple[float, float]:
    rad = math.radians(angle_deg)
    return (cx + r * math.sin(rad), cy - r * math.cos(rad))


def _sample_arc_points(
    cx: float,
    cy: float,
    r: float,
    a0: float,
    a1: float,
    step_deg: float = 2.0,
) -> list[tuple[float, float]]:
    diff = a1 - a0
    steps = max(2, int(math.ceil(abs(diff) / step_deg)))
    return [_polar_pt(cx, cy, r, a0 + diff * (i / steps)) for i in range(steps + 1)]


def _draw_polygon(
    c: rl_canvas.Canvas,
    pts: Sequence[tuple[float, float] | Point2D],
    *,
    fill_color: str,
    stroke_color: str | None = None,
    stroke_width: float = 0.8,
    fill_alpha: float = 1.0,
) -> None:
    if len(pts) < 3:
        return
    c.saveState()
    c.setFillColor(HexColor(fill_color))
    c.setFillAlpha(fill_alpha)
    if stroke_color is not None:
        c.setStrokeColor(HexColor(stroke_color))
        c.setLineWidth(stroke_width)
    path = c.beginPath()
    first = pts[0]
    fx, fy = (first.x, first.y) if isinstance(first, Point2D) else first
    path.moveTo(fx, fy)
    for item in pts[1:]:
        px, py = (item.x, item.y) if isinstance(item, Point2D) else item
        path.lineTo(px, py)
    path.close()
    c.drawPath(path, stroke=1 if stroke_color is not None else 0, fill=1)
    c.restoreState()


def _circular_arc_polygon(
    cx: float, cy: float, arc: CircularArcFeature
) -> list[tuple[float, float]]:
    span = (arc.end_angle_deg - arc.start_angle_deg) % 360.0
    if span <= 0.0:
        span = 359.5
    clamped_span = max(0.8, min(359.5, span))
    r_in = arc.inner_radius
    r_out = arc.outer_radius
    mid_r = (r_in + r_out) / 2.0
    if clamped_span >= 359.0:
        outer = _sample_arc_points(cx, cy, r_out, arc.start_angle_deg, arc.start_angle_deg + 359.0)
        inner = _sample_arc_points(cx, cy, r_in, arc.start_angle_deg + 359.0, arc.start_angle_deg)
        return outer + inner

    head_deg = min(4.5, clamped_span * 0.42)
    end_deg = arc.start_angle_deg + clamped_span
    flare = 2.0
    if arc.strand >= 0:
        shoulder = end_deg - head_deg
        pts = _sample_arc_points(cx, cy, r_out, arc.start_angle_deg, shoulder)
        pts.append(_polar_pt(cx, cy, r_out + flare, shoulder))
        pts.append(_polar_pt(cx, cy, mid_r, end_deg))
        pts.append(_polar_pt(cx, cy, max(2.0, r_in - flare), shoulder))
        pts.extend(_sample_arc_points(cx, cy, r_in, shoulder, arc.start_angle_deg))
        return pts

    shoulder = arc.start_angle_deg + head_deg
    pts = [_polar_pt(cx, cy, mid_r, arc.start_angle_deg)]
    pts.append(_polar_pt(cx, cy, r_out + flare, shoulder))
    pts.extend(_sample_arc_points(cx, cy, r_out, shoulder, end_deg))
    pts.extend(_sample_arc_points(cx, cy, r_in, end_deg, shoulder))
    pts.append(_polar_pt(cx, cy, max(2.0, r_in - flare), shoulder))
    return pts


def export_pdf_bytes(
    scene: FigureSceneGraph,
    *,
    preset: FigurePreset | None = None,
) -> bytes:
    """Export `FigureSceneGraph` to deterministic vector PDF using ReportLab `invariant=1`."""
    buf = io.BytesIO()
    c = rl_canvas.Canvas(
        buf,
        pagesize=(scene.width, scene.height),
        bottomup=0,
        invariant=1,
    )
    c.setTitle(_pdf_safe_text(scene.title or "NuklAIn Figure"))
    c.setAuthor(_pdf_safe_text(ATTRIBUTION))
    c.setSubject(_pdf_safe_text(f"{scene.view_mode} figure ({scene.preset})"))
    c.setCreator("NuklAIn Vector Renderer")

    gel_bg = preset.gel.gel_background if preset is not None else "#0F172A"
    well_color = preset.gel.well_color if preset is not None else "#1E293B"
    tick_stroke = preset.canvas.tick_stroke if preset is not None else "#64748B"
    enzyme_stroke = preset.palette.enzyme if preset is not None else "#B91C1C"
    seq_font_size = preset.typography.sequence_size if preset is not None else 11.0
    text_primary = preset.canvas.text_primary if preset is not None else "#0F172A"
    text_secondary = preset.canvas.text_secondary if preset is not None else "#475569"

    # Background
    c.setFillColor(HexColor(scene.background))
    c.rect(0.0, 0.0, scene.width, scene.height, stroke=0, fill=1)

    # Gel chamber
    if scene.gel_chamber is not None:
        ch = scene.gel_chamber
        c.saveState()
        c.setFillColor(HexColor(gel_bg))
        c.setStrokeColor(HexColor("#334155"))
        c.setLineWidth(1.5)
        c.roundRect(ch.x, ch.y, ch.width, ch.height, 6.0, stroke=1, fill=1)
        for lane in scene.gel_lanes:
            c.setFillColor(HexColor("#111827"))
            c.setFillAlpha(0.35)
            c.rect(lane.x, lane.y, lane.width, lane.height, stroke=0, fill=1)
            c.setFillAlpha(1.0)
            c.setFillColor(HexColor(well_color))
            c.setStrokeColor(HexColor("#475569"))
            c.setLineWidth(0.8)
            c.roundRect(lane.x + 2.0, lane.well_y - 7.0, max(6.0, lane.width - 4.0), 7.0, 1.5, stroke=1, fill=1)
        c.restoreState()

    # Tracks
    for trk in scene.tracks:
        c.saveState()
        c.setStrokeColor(HexColor(trk.stroke))
        c.setLineWidth(trk.stroke_width)
        if trk.radius > 0.0:
            c.circle(trk.cx, trk.cy, trk.radius, stroke=1, fill=0)
        elif trk.width > 0.0:
            c.line(trk.x, trk.y, trk.x + trk.width, trk.y)
        c.restoreState()

    # Ticks
    if scene.ticks:
        c.saveState()
        c.setStrokeColor(HexColor(tick_stroke))
        c.setLineWidth(1.0)
        for tick in scene.ticks:
            c.line(tick.x1, tick.y1, tick.x2, tick.y2)
        c.restoreState()

    # Circular arcs
    for arc in scene.circular_arcs:
        poly = _circular_arc_polygon(scene.center_x, scene.center_y, arc)
        _draw_polygon(
            c,
            poly,
            fill_color=arc.color,
            stroke_color=arc.stroke,
            stroke_width=0.8,
            fill_alpha=0.88,
        )

    # Linear arrows
    for arr in scene.linear_arrows:
        _draw_polygon(
            c,
            arr.polygon_points,
            fill_color=arr.color,
            stroke_color=arr.stroke,
            stroke_width=0.8,
            fill_alpha=0.88,
        )

    # Sequence rows
    for row in scene.sequence_rows:
        c.saveState()
        c.setFont("Courier", seq_font_size)
        c.setFillColor(HexColor(text_primary))
        char_step = row.width / max(1, len(row.forward_seq))
        for idx, ch_fwd in enumerate(row.forward_seq):
            c.drawString(row.x + idx * char_step, row.y + 10.0, ch_fwd)
        if row.complement_seq:
            c.setFillColor(HexColor(text_secondary))
            for idx, ch_cmp in enumerate(row.complement_seq):
                c.drawString(row.x + idx * char_step, row.y + 22.0, ch_cmp)
        c.restoreState()
        for span in row.feature_spans:
            _draw_polygon(
                c,
                span.polygon_points,
                fill_color=span.color,
                stroke_color=span.stroke,
                stroke_width=0.6,
                fill_alpha=0.85,
            )
        for pspan in row.primer_spans:
            if pspan.points:
                _draw_polygon(c, pspan.points, fill_color=pspan.color, fill_alpha=0.90)
        for cut in row.enzyme_cuts:
            if cut.tick_end is not None:
                c.saveState()
                c.setStrokeColor(HexColor(enzyme_stroke))
                c.setLineWidth(1.2)
                c.line(cut.anchor.x, cut.anchor.y, cut.tick_end.x, cut.tick_end.y)
                c.restoreState()

    # Gel bands
    for lane in scene.gel_lanes:
        for band in lane.bands:
            c.saveState()
            c.setFillColor(HexColor(band.color))
            c.setFillAlpha(band.intensity)
            c.roundRect(band.x, band.y, band.width, band.height, 1.5, stroke=0, fill=1)
            c.restoreState()

    # Primer arrows
    seq_len = max(1, scene.sequence_length)
    for prm in scene.primer_arrows:
        if prm.points:
            _draw_polygon(c, prm.points, fill_color=prm.color, fill_alpha=0.90)
        elif scene.view_mode == "circular" and preset is not None:
            r_mid = (
                preset.circular.feature_ring_radius
                + 4.0
                + preset.circular.max_ring_lanes
                * (preset.circular.feature_track_width + preset.circular.feature_track_gap)
                + preset.circular.primer_ring_offset * 0.6
            )
            span_bp = (
                (prm.end_bp - prm.start_bp)
                if prm.start_bp <= prm.end_bp
                else (seq_len - prm.start_bp + prm.end_bp)
            )
            start_deg = (prm.start_bp / seq_len) * 360.0
            span_deg = max(1.0, (span_bp / seq_len) * 360.0)
            pts = _sample_arc_points(
                scene.center_x, scene.center_y, r_mid, start_deg, start_deg + span_deg
            )
            if len(pts) >= 2:
                c.saveState()
                c.setStrokeColor(HexColor(prm.color))
                c.setLineWidth(3.0)
                p = c.beginPath()
                p.moveTo(pts[0][0], pts[0][1])
                for px, py in pts[1:]:
                    p.lineTo(px, py)
                c.drawPath(p, stroke=1, fill=0)
                c.restoreState()

    # Enzyme callout ticks
    if scene.view_mode in {"circular", "linear"}:
        c.saveState()
        c.setStrokeColor(HexColor(enzyme_stroke))
        c.setLineWidth(1.2)
        for enz in scene.enzyme_callouts:
            if enz.tick_end is not None:
                c.line(enz.anchor.x, enz.anchor.y, enz.tick_end.x, enz.tick_end.y)
        c.restoreState()

    # Leaders
    for ldr in scene.leaders:
        if len(ldr.points) < 2:
            continue
        c.saveState()
        c.setStrokeColor(HexColor(ldr.stroke))
        c.setLineWidth(ldr.stroke_width)
        if ldr.dashed:
            c.setDash(3.0, 2.5)
        p = c.beginPath()
        p.moveTo(ldr.points[0].x, ldr.points[0].y)
        for pt in ldr.points[1:]:
            p.lineTo(pt.x, pt.y)
        c.drawPath(p, stroke=1, fill=0)
        c.restoreState()

    # Placed labels
    for lbl in scene.labels:
        c.saveState()
        is_mono = "mono" in lbl.font_family.lower() or "courier" in lbl.font_family.lower()
        if is_mono:
            font_name = "Courier-Bold" if lbl.font_weight == "bold" else "Courier"
        else:
            font_name = "Helvetica-Bold" if lbl.font_weight == "bold" else "Helvetica"
        c.setFont(font_name, lbl.font_size)
        c.setFillColor(HexColor(lbl.color))
        safe = _pdf_safe_text(lbl.text)
        baseline_y = lbl.anchor_y + lbl.font_size * 0.34
        if lbl.text_anchor == "middle":
            c.drawCentredString(lbl.anchor_x, baseline_y, safe)
        elif lbl.text_anchor == "end":
            c.drawRightString(lbl.anchor_x, baseline_y, safe)
        else:
            c.drawString(lbl.anchor_x, baseline_y, safe)
        c.restoreState()

    c.showPage()
    c.save()
    payload = buf.getvalue()
    if not payload.startswith(b"%PDF-"):
        raise RuntimeError("PDF export failed magic-byte validation.")
    return payload


def export_scene(
    scene: FigureSceneGraph,
    fmt: ExportFormat,
    *,
    preset: FigurePreset | None = None,
    dpi: int = 300,
    width_px: int | None = None,
) -> bytes:
    """Export `FigureSceneGraph` to deterministic `svg`, `png`, `jpg`, or `pdf` bytes."""
    if fmt == "svg":
        return export_svg_bytes(scene, preset=preset)
    if fmt == "png":
        return export_png_bytes(scene, preset=preset, dpi=dpi, width_px=width_px)
    if fmt == "jpg":
        return export_jpg_bytes(scene, preset=preset, dpi=dpi, width_px=width_px)
    if fmt == "pdf":
        return export_pdf_bytes(scene, preset=preset)
    raise ValueError(f"Unsupported export format: {fmt!r}")


def render_figure(
    *,
    record: SequenceRecord | None = None,
    view_mode: ViewMode = "circular",
    preset: str = "publication_light",
    fmt: ExportFormat = "svg",
    dpi: int | None = None,
    width_px: int | None = None,
    height_px: int | None = None,
    title: str | None = None,
    subtitle: str | None = None,
    enzymes: Sequence[str] = (),
    gel_lanes: Sequence[dict[str, Any]] | None = None,
    fragment_sizes: Sequence[int] | None = None,
    gel_percent: float | None = None,
    ladder_name: str = "1kb_plus",
    show_features: bool = True,
    show_enzymes: bool = True,
    show_primers: bool = True,
    show_ticks: bool = True,
    show_labels: bool = True,
    unique_cutters_only: bool = False,
    max_enzymes: int = 24,
    seq_start: int | None = None,
    seq_end: int | None = None,
    workspace_root: Path | None = None,
) -> tuple[FigureSceneGraph, bytes]:
    """Build a collision-free `FigureSceneGraph` and export bytes in `svg`/`png`/`jpg`/`pdf`."""
    preset_cfg = load_figure_preset(preset, workspace_root=workspace_root)
    if width_px is not None or height_px is not None or dpi is not None:
        canvas_upd: dict[str, Any] = {}
        if width_px is not None:
            canvas_upd["width"] = float(width_px)
        if height_px is not None:
            canvas_upd["height"] = float(height_px)
        if dpi is not None:
            canvas_upd["dpi"] = dpi
        preset_cfg = preset_cfg.model_copy(
            update={"canvas": preset_cfg.canvas.model_copy(update=canvas_upd)}
        )

    effective_dpi = dpi if dpi is not None else preset_cfg.canvas.dpi

    if view_mode == "gel":
        scene = solve_gel_layout(
            preset_cfg,
            gel_lanes=gel_lanes,
            fragment_sizes=fragment_sizes,
            record=record,
            enzymes=enzymes,
            title=title,
            subtitle=subtitle,
            gel_percent=gel_percent,
            ladder_name=ladder_name,
            show_labels=show_labels,
            workspace_root=workspace_root,
        )
    else:
        if record is None:
            raise ValueError(f"`record` or `input_path` is required for `view_mode='{view_mode}'`.")
        if view_mode == "circular":
            scene = solve_circular_layout(
                record,
                preset_cfg,
                title=title,
                subtitle=subtitle,
                enzymes=enzymes,
                show_features=show_features,
                show_enzymes=show_enzymes,
                show_primers=show_primers,
                show_ticks=show_ticks,
                show_labels=show_labels,
                unique_cutters_only=unique_cutters_only,
                max_enzymes=max_enzymes,
                workspace_root=workspace_root,
            )
        elif view_mode == "linear":
            scene = solve_linear_layout(
                record,
                preset_cfg,
                title=title,
                subtitle=subtitle,
                enzymes=enzymes,
                show_features=show_features,
                show_enzymes=show_enzymes,
                show_primers=show_primers,
                show_ticks=show_ticks,
                show_labels=show_labels,
                unique_cutters_only=unique_cutters_only,
                max_enzymes=max_enzymes,
                seq_start=seq_start,
                seq_end=seq_end,
                workspace_root=workspace_root,
            )
        elif view_mode == "sequence":
            scene = solve_sequence_layout(
                record,
                preset_cfg,
                title=title,
                subtitle=subtitle,
                enzymes=enzymes,
                show_features=show_features,
                show_enzymes=show_enzymes,
                show_primers=show_primers,
                show_labels=show_labels,
                unique_cutters_only=unique_cutters_only,
                max_enzymes=max_enzymes,
                seq_start=seq_start,
                seq_end=seq_end,
                workspace_root=workspace_root,
            )
        else:
            raise ValueError(f"Unsupported view_mode: {view_mode!r}")

    payload = export_scene(
        scene,
        fmt,
        preset=preset_cfg,
        dpi=effective_dpi,
        width_px=width_px,
    )
    return scene, payload
