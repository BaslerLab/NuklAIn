"""Deterministic UTF-8 SVG serializer for NuklAIn `FigureSceneGraph`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from xml.sax.saxutils import escape

from nuklain.identity import ATTRIBUTION
from nuklain.render.scene_graph import FigurePreset, FigureSceneGraph, Point2D


def _fmt(val: float) -> str:
    if abs(val) < 0.005:
        return "0.00"
    return f"{val:.2f}"


def _pts_attr(points: list[Point2D]) -> str:
    return " ".join(f"{_fmt(pt.x)},{_fmt(pt.y)}" for pt in points)


def scene_to_svg(
    scene: FigureSceneGraph,
    preset: FigurePreset | None = None,
) -> str:
    """Serialize a `FigureSceneGraph` into a deterministic UTF-8 SVG document (no timestamps)."""
    gel_bg = preset.gel.gel_background if preset is not None else "#0F172A"
    well_color = preset.gel.well_color if preset is not None else "#1E293B"
    tick_stroke = preset.canvas.tick_stroke if preset is not None else "#64748B"
    enzyme_stroke = preset.palette.enzyme if preset is not None else "#B91C1C"
    mono_font = (
        preset.typography.mono_font_family
        if preset is not None
        else "DejaVu Sans Mono, Liberation Mono, monospace"
    )
    seq_font_size = preset.typography.sequence_size if preset is not None else 11.0
    text_primary = preset.canvas.text_primary if preset is not None else "#0F172A"
    text_secondary = preset.canvas.text_secondary if preset is not None else "#475569"

    lines: list[str] = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f"<!-- {escape(ATTRIBUTION)} -->",
        (
            f'<svg xmlns="http://www.w3.org/2000/svg" '
            f'width="{_fmt(scene.width)}" height="{_fmt(scene.height)}" '
            f'viewBox="0 0 {_fmt(scene.width)} {_fmt(scene.height)}">'
        ),
        f'  <rect x="0.00" y="0.00" width="{_fmt(scene.width)}" height="{_fmt(scene.height)}" fill="{escape(scene.background)}"/>',
    ]

    # 1. Virtual Gel Chamber + Wells
    if scene.gel_chamber is not None:
        ch = scene.gel_chamber
        lines.append(
            f'  <rect id="gel_chamber" x="{_fmt(ch.x)}" y="{_fmt(ch.y)}" '
            f'width="{_fmt(ch.width)}" height="{_fmt(ch.height)}" rx="6.00" ry="6.00" '
            f'fill="{escape(gel_bg)}" stroke="#334155" stroke-width="1.50"/>'
        )
        for lane in scene.gel_lanes:
            lines.append(
                f'  <rect id="{escape(lane.id)}_track" x="{_fmt(lane.x)}" y="{_fmt(lane.y)}" '
                f'width="{_fmt(lane.width)}" height="{_fmt(lane.height)}" '
                f'fill="#111827" fill-opacity="0.35"/>'
            )
            lines.append(
                f'  <rect id="{escape(lane.id)}_well" x="{_fmt(lane.x + 2.0)}" y="{_fmt(lane.well_y - 7.0)}" '
                f'width="{_fmt(max(6.0, lane.width - 4.0))}" height="7.00" rx="1.50" '
                f'fill="{escape(well_color)}" stroke="#475569" stroke-width="0.80"/>'
            )

    # 2. Tracks
    for trk in scene.tracks:
        if trk.radius > 0.0:
            lines.append(
                f'  <circle id="{escape(trk.id)}" cx="{_fmt(trk.cx)}" cy="{_fmt(trk.cy)}" '
                f'r="{_fmt(trk.radius)}" fill="none" stroke="{escape(trk.stroke)}" '
                f'stroke-width="{_fmt(trk.stroke_width)}"/>'
            )
        elif trk.width > 0.0:
            lines.append(
                f'  <line id="{escape(trk.id)}" x1="{_fmt(trk.x)}" y1="{_fmt(trk.y)}" '
                f'x2="{_fmt(trk.x + trk.width)}" y2="{_fmt(trk.y)}" '
                f'stroke="{escape(trk.stroke)}" stroke-width="{_fmt(trk.stroke_width)}"/>'
            )

    # 3. Ruler Ticks
    for tick in scene.ticks:
        lines.append(
            f'  <line x1="{_fmt(tick.x1)}" y1="{_fmt(tick.y1)}" '
            f'x2="{_fmt(tick.x2)}" y2="{_fmt(tick.y2)}" '
            f'stroke="{escape(tick_stroke)}" stroke-width="1.00"/>'
        )

    # 4. Circular Feature Arcs
    for arc in scene.circular_arcs:
        lines.append(
            f'  <path id="{escape(arc.id)}" d="{escape(arc.arrow_path_d)}" '
            f'fill="{escape(arc.color)}" fill-opacity="0.88" '
            f'stroke="{escape(arc.stroke)}" stroke-width="0.80"/>'
        )

    # 5. Linear Feature Arrows
    for arr in scene.linear_arrows:
        lines.append(
            f'  <polygon id="{escape(arr.id)}" points="{_pts_attr(arr.polygon_points)}" '
            f'fill="{escape(arr.color)}" fill-opacity="0.88" '
            f'stroke="{escape(arr.stroke)}" stroke-width="0.80"/>'
        )

    # 6. Sequence Rows
    for row in scene.sequence_rows:
        row_len_attr = (
            f' textLength="{_fmt(row.width)}" lengthAdjust="spacing"'
            if len(row.forward_seq) > 1
            else ""
        )
        lines.append(
            f'  <text x="{_fmt(row.x)}" y="{_fmt(row.y + 10.0)}" '
            f'font-family="{escape(mono_font)}" font-size="{_fmt(seq_font_size)}" '
            f'fill="{escape(text_primary)}"{row_len_attr}>{escape(row.forward_seq)}</text>'
        )
        if row.complement_seq:
            lines.append(
                f'  <text x="{_fmt(row.x)}" y="{_fmt(row.y + 22.0)}" '
                f'font-family="{escape(mono_font)}" font-size="{_fmt(seq_font_size)}" '
                f'fill="{escape(text_secondary)}"{row_len_attr}>{escape(row.complement_seq)}</text>'
            )
        for span in row.feature_spans:
            lines.append(
                f'  <polygon id="{escape(span.id)}" points="{_pts_attr(span.polygon_points)}" '
                f'fill="{escape(span.color)}" fill-opacity="0.85" '
                f'stroke="{escape(span.stroke)}" stroke-width="0.60"/>'
            )
        for pspan in row.primer_spans:
            if pspan.points:
                lines.append(
                    f'  <polygon id="{escape(pspan.id)}" points="{_pts_attr(pspan.points)}" '
                    f'fill="{escape(pspan.color)}" fill-opacity="0.90"/>'
                )
        for cut in row.enzyme_cuts:
            if cut.tick_end is not None:
                lines.append(
                    f'  <line x1="{_fmt(cut.anchor.x)}" y1="{_fmt(cut.anchor.y)}" '
                    f'x2="{_fmt(cut.tick_end.x)}" y2="{_fmt(cut.tick_end.y)}" '
                    f'stroke="{escape(enzyme_stroke)}" stroke-width="1.20"/>'
                )

    # 7. Gel Bands
    for lane in scene.gel_lanes:
        for band in lane.bands:
            lines.append(
                f'  <rect id="{escape(band.id)}" x="{_fmt(band.x)}" y="{_fmt(band.y)}" '
                f'width="{_fmt(band.width)}" height="{_fmt(band.height)}" rx="1.50" ry="1.50" '
                f'fill="{escape(band.color)}" fill-opacity="{band.intensity:.3f}"/>'
            )

    # 8. Primer Arrows
    for prm in scene.primer_arrows:
        if prm.path_d:
            lines.append(
                f'  <path id="{escape(prm.id)}" d="{escape(prm.path_d)}" '
                f'fill="{escape(prm.color)}" fill-opacity="0.90" '
                f'stroke="{escape(prm.color)}" stroke-width="0.60"/>'
            )
        elif prm.points:
            lines.append(
                f'  <polygon id="{escape(prm.id)}" points="{_pts_attr(prm.points)}" '
                f'fill="{escape(prm.color)}" fill-opacity="0.90"/>'
            )

    # 9. Enzyme Callout Ticks (Circular & Linear)
    if scene.view_mode in {"circular", "linear"}:
        for enz in scene.enzyme_callouts:
            if enz.tick_end is not None:
                lines.append(
                    f'  <line x1="{_fmt(enz.anchor.x)}" y1="{_fmt(enz.anchor.y)}" '
                    f'x2="{_fmt(enz.tick_end.x)}" y2="{_fmt(enz.tick_end.y)}" '
                    f'stroke="{escape(enzyme_stroke)}" stroke-width="1.20"/>'
                )

    # 10. Leader Polylines
    for ldr in scene.leaders:
        if len(ldr.points) < 2:
            continue
        dash = ' stroke-dasharray="3.0,2.5"' if ldr.dashed else ""
        lines.append(
            f'  <polyline id="{escape(ldr.id)}" points="{_pts_attr(ldr.points)}" '
            f'fill="none" stroke="{escape(ldr.stroke)}" stroke-width="{_fmt(ldr.stroke_width)}"{dash}/>'
        )

    # 11. Placed Labels (AABB-verified)
    for lbl in scene.labels:
        lines.append(
            f'  <text id="{escape(lbl.id)}" x="{_fmt(lbl.anchor_x)}" y="{_fmt(lbl.anchor_y)}" '
            f'text-anchor="{lbl.text_anchor}" dominant-baseline="central" '
            f'font-family="{escape(lbl.font_family)}" font-size="{_fmt(lbl.font_size)}" '
            f'font-weight="{lbl.font_weight}" fill="{escape(lbl.color)}">{escape(lbl.text)}</text>'
        )

    lines.append("</svg>")
    return "\n".join(lines) + "\n"
