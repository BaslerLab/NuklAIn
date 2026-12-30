"""Deterministic virtual agarose gel electrophoresis renderer and Helling/Southern mobility model.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from nuklain.model import SequenceRecord
from nuklain.render.layout_solver import (
    _build_header_labels,
    estimate_text_dimensions,
    scan_restriction_sites,
    verify_and_resolve_aabb_collisions,
)
from nuklain.render.scene_graph import (
    BoundingBox,
    FigurePreset,
    FigureSceneGraph,
    GelBand,
    GelLane,
    LeaderPolyline,
    PlacedLabel,
    Point2D,
)

STANDARD_LADDERS: dict[str, tuple[int, ...]] = {
    "1kb_plus": (10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 750, 500, 250),
    "1kb": (10000, 8000, 6000, 5000, 4000, 3000, 2500, 2000, 1500, 1000, 750, 500, 250),
    "100bp": (1500, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100),
}

_LADDER_BRIGHT_MARKERS: frozenset[int] = frozenset({5000, 3000, 1500, 1000, 500})


@dataclass(frozen=True)
class _ParsedBand:
    size_bp: int
    intensity: float | None = None
    relative_mobility: float | None = None
    label: str = ""


@dataclass(frozen=True)
class _ParsedLane:
    name: str
    is_ladder: bool
    bands: tuple[_ParsedBand, ...]


def agarose_relative_mobility(
    size_bp: int,
    *,
    gel_percent: float = 1.0,
    min_bp: int = 100,
    max_bp: int = 15000,
) -> float:
    """Compute normalized relative electrophoretic mobility in `[0.04, 0.96]` via Helling/Southern log model."""
    lo = max(10, min_bp)
    hi = max(lo + 10, max_bp)
    clamped = min(max(float(size_bp), float(lo)), float(hi))
    denom = math.log10(hi) - math.log10(lo)
    u = (math.log10(hi) - math.log10(clamped)) / denom if denom > 0.0 else 0.5
    exponent = max(0.55, 1.0 + 0.18 * (gel_percent - 1.0))
    shaped: float = max(0.0, min(1.0, u)) ** exponent
    return float(round(0.04 + 0.92 * shaped, 5))


def _format_bp_label(size_bp: int) -> str:
    if size_bp >= 1000 and size_bp % 1000 == 0:
        return f"{size_bp // 1000} kb"
    if size_bp >= 1000 and size_bp % 500 == 0:
        return f"{size_bp / 1000:.1f} kb"
    return f"{size_bp} bp"


def _extract_bands_from_lane_dict(raw: dict[str, Any]) -> list[_ParsedBand]:
    out: list[_ParsedBand] = []
    if isinstance(raw.get("bands"), list):
        for item in raw["bands"]:
            if isinstance(item, dict):
                sz = int(item.get("size_bp") or item.get("length") or item.get("bp") or 0)
                if sz > 0:
                    raw_int = item.get("intensity")
                    raw_mob = item.get("relative_mobility")
                    out.append(
                        _ParsedBand(
                            size_bp=sz,
                            intensity=float(raw_int) if raw_int is not None else None,
                            relative_mobility=float(raw_mob) if raw_mob is not None else None,
                            label=str(item.get("label") or ""),
                        )
                    )
            elif isinstance(item, (int, float)) and int(item) > 0:
                out.append(_ParsedBand(size_bp=int(item)))
        return out

    for key in ("sizes_bp", "fragment_sizes", "fragments", "sizes"):
        val = raw.get(key)
        if isinstance(val, list):
            for item in val:
                if isinstance(item, dict):
                    sz = int(item.get("size_bp") or item.get("length") or item.get("bp") or 0)
                    if sz > 0:
                        out.append(
                            _ParsedBand(
                                size_bp=sz,
                                label=str(item.get("label") or ""),
                            )
                        )
                elif isinstance(item, (int, float)) and int(item) > 0:
                    out.append(_ParsedBand(size_bp=int(item)))
            if out:
                return out
    return out


def _compute_digest_fragments(cut_positions: Sequence[int], seq_len: int, topology: str) -> list[int]:
    if seq_len <= 0:
        return []
    uniq = sorted({p % seq_len for p in cut_positions})
    if not uniq:
        return [seq_len]
    if topology == "circular":
        if len(uniq) == 1:
            return [seq_len]
        frags = [uniq[i + 1] - uniq[i] for i in range(len(uniq) - 1)]
        frags.append((seq_len - uniq[-1]) + uniq[0])
        return sorted((f for f in frags if f > 0), reverse=True)
    pts = [0, *uniq, seq_len]
    return sorted((pts[i + 1] - pts[i] for i in range(len(pts) - 1) if pts[i + 1] > pts[i]), reverse=True)


def normalize_gel_lanes(
    *,
    gel_lanes: Sequence[dict[str, Any]] | None = None,
    fragment_sizes: Sequence[int] | None = None,
    record: SequenceRecord | None = None,
    enzymes: Sequence[str] = (),
    ladder_name: str = "1kb_plus",
    workspace_root: Path | None = None,
) -> list[_ParsedLane]:
    """Normalize explicit `gel_lanes`, `fragment_sizes`, or a `SequenceRecord` into gel lanes."""
    ladder_key = ladder_name.strip().lower()
    ladder_sizes = STANDARD_LADDERS.get(ladder_key, STANDARD_LADDERS["1kb_plus"])
    ladder_lane = _ParsedLane(
        name=f"Ladder ({ladder_key})",
        is_ladder=True,
        bands=tuple(_ParsedBand(size_bp=sz) for sz in ladder_sizes),
    )

    if gel_lanes:
        parsed: list[_ParsedLane] = []
        for idx, raw in enumerate(gel_lanes):
            name = str(raw.get("name") or raw.get("label") or f"Lane {idx + 1}")
            is_lad = bool(raw.get("is_ladder", False)) or ("ladder" in name.lower())
            bands = _extract_bands_from_lane_dict(raw)
            if not bands and is_lad:
                bands = [_ParsedBand(size_bp=sz) for sz in ladder_sizes]
            parsed.append(_ParsedLane(name=name, is_ladder=is_lad, bands=tuple(bands)))
        if parsed and not any(lane_item.is_ladder for lane_item in parsed):
            return [ladder_lane, *parsed]
        return parsed

    if fragment_sizes is not None:
        clean_sizes = sorted((int(sz) for sz in fragment_sizes if int(sz) > 0), reverse=True)
        return [
            ladder_lane,
            _ParsedLane(
                name="Digest",
                is_ladder=False,
                bands=tuple(_ParsedBand(size_bp=sz) for sz in clean_sizes),
            ),
        ]

    lanes: list[_ParsedLane] = [ladder_lane]
    if record is not None and record.current.length > 0:
        seq_len = record.current.length
        lanes.append(
            _ParsedLane(
                name=f"Uncut ({record.name or record.id})",
                is_ladder=False,
                bands=(_ParsedBand(size_bp=seq_len),),
            )
        )
        scan_enzymes = list(enzymes) if enzymes else ["EcoRI", "BamHI", "HindIII", "XhoI"]
        hits = scan_restriction_sites(
            record,
            enzymes=scan_enzymes,
            workspace_root=workspace_root,
            unique_only=False,
            max_enzymes=64,
        )
        by_enz: dict[str, list[int]] = {}
        for enz_name, pos, _cnt in hits:
            by_enz.setdefault(enz_name, []).append(pos)
        if by_enz:
            all_cuts = [pos for positions in by_enz.values() for pos in positions]
            digest_frags = _compute_digest_fragments(all_cuts, seq_len, record.topology)
            enz_label = " + ".join(sorted(by_enz)[:3])
            if len(by_enz) > 3:
                enz_label += f" (+{len(by_enz) - 3})"
            lanes.append(
                _ParsedLane(
                    name=enz_label,
                    is_ladder=False,
                    bands=tuple(_ParsedBand(size_bp=sz) for sz in digest_frags),
                )
            )
    return lanes


def solve_gel_layout(
    preset: FigurePreset,
    *,
    gel_lanes: Sequence[dict[str, Any]] | None = None,
    fragment_sizes: Sequence[int] | None = None,
    record: SequenceRecord | None = None,
    enzymes: Sequence[str] = (),
    title: str | None = None,
    subtitle: str | None = None,
    gel_percent: float | None = None,
    ladder_name: str = "1kb_plus",
    show_labels: bool = True,
    workspace_root: Path | None = None,
) -> FigureSceneGraph:
    """Build a collision-free virtual agarose gel `FigureSceneGraph`."""
    lanes = normalize_gel_lanes(
        gel_lanes=gel_lanes,
        fragment_sizes=fragment_sizes,
        record=record,
        enzymes=enzymes,
        ladder_name=ladder_name,
        workspace_root=workspace_root,
    )
    gel_cfg = preset.gel
    pct = gel_percent if gel_percent is not None else gel_cfg.gel_percent
    pad = preset.canvas.padding
    solver = preset.solver

    fig_title = title or (
        f"Virtual Agarose Gel — {record.name or record.id}"
        if record is not None
        else "Virtual Agarose Gel"
    )
    fig_sub = (
        subtitle
        if subtitle is not None
        else f"{pct:.1f}% agarose · {len(lanes)} lane(s) · ladder={ladder_name}"
    )

    all_labels, header_bottom_y, min_header_w = _build_header_labels(
        fig_title, fig_sub, preset.canvas.width, preset
    )

    # Measure lane header widths so lane spacing fits headers without crowding
    header_dims: list[tuple[float, float]] = [
        estimate_text_dimensions(
            lane.name,
            preset.typography.gel_label_size,
            solver.char_width_factor,
            solver.label_padding_x,
            solver.label_padding_y,
        )
        for lane in lanes
    ]
    max_hdr_w = max((w for w, _ in header_dims), default=60.0)
    lane_w = max(gel_cfg.lane_width, min(110.0, max_hdr_w * 0.72))
    lane_gap = max(gel_cfg.lane_gap, 18.0)

    # Compute left/right callout margins dynamically so ladder/sample labels never clip padding
    max_ladder_lbl_w = max(
        (
            estimate_text_dimensions(
                _format_bp_label(b.size_bp),
                preset.typography.tick_size,
                solver.char_width_factor,
                3.0,
                1.5,
            )[0]
            for ln in lanes
            if ln.is_ladder
            for b in ln.bands
        ),
        default=64.0,
    )
    left_margin_w = (max(88.0, max_ladder_lbl_w + 22.0)) if show_labels else 18.0
    non_ladder_lanes = [ln for ln in lanes if not ln.is_ladder]
    has_right_callouts = show_labels and len(non_ladder_lanes) == 1 and len(non_ladder_lanes[0].bands) > 0
    max_right_lbl_w = (
        max(
            (
                estimate_text_dimensions(
                    b.label or _format_bp_label(b.size_bp),
                    preset.typography.tick_size,
                    solver.char_width_factor,
                    3.0,
                    1.5,
                )[0]
                for b in non_ladder_lanes[0].bands
            ),
            default=64.0,
        )
        if has_right_callouts
        else 0.0
    )
    right_margin_w = (max(88.0, max_right_lbl_w + 22.0)) if has_right_callouts else 18.0

    num_lanes = max(1, len(lanes))
    chamber_inner_w = num_lanes * lane_w + (num_lanes + 1) * lane_gap
    req_w = max(preset.canvas.width, min_header_w, 2.0 * pad + left_margin_w + chamber_inner_w + right_margin_w)

    # Chamber placement centered horizontally between margins
    chamber_w = round(max(chamber_inner_w, req_w - 2.0 * pad - left_margin_w - right_margin_w), 2)
    chamber_x = round((req_w - chamber_w) / 2.0, 2)

    # Lane header rows (interval-colored/staggered if wider than lane_w + lane_gap)
    max_hdr_h = max((h for _, h in header_dims), default=16.0)
    hdr_top = round(header_bottom_y + 4.0, 2)
    # Use 2 header rows if adjacent headers would overlap horizontally
    need_stagger = False
    step_x = (chamber_w - lane_gap) / num_lanes
    for idx in range(num_lanes - 1):
        w_a = header_dims[idx][0]
        w_b = header_dims[idx + 1][0]
        if (w_a + w_b) / 2.0 + solver.min_slot_gap > step_x:
            need_stagger = True
            break

    header_block_h = (max_hdr_h * 2.0 + solver.min_slot_gap + 10.0) if need_stagger else (max_hdr_h + 10.0)
    chamber_y = round(hdr_top + header_block_h, 2)
    max_side_bands = max(
        (len(ln.bands) for ln in lanes if ln.is_ladder),
        default=0,
    )
    min_chamber_h = max(360.0, max_side_bands * (preset.typography.tick_size * 1.25 + 8.0) + 40.0)
    chamber_h = round(max(min_chamber_h, preset.canvas.height - chamber_y - pad), 2)
    chamber_box = BoundingBox(x=chamber_x, y=chamber_y, width=chamber_w, height=chamber_h)

    well_y = round(chamber_y + 18.0, 2)
    run_top = well_y + 14.0
    run_bottom = chamber_y + chamber_h - 18.0
    run_span = max(120.0, run_bottom - run_top)

    # Dynamic bp range adapting cleanly to largest/smallest input bands
    all_bp = [b.size_bp for ln in lanes for b in ln.bands]
    min_bp = min([gel_cfg.min_bp, *all_bp]) if all_bp else gel_cfg.min_bp
    max_bp = max([gel_cfg.max_bp, *all_bp]) if all_bp else gel_cfg.max_bp

    gel_lanes_out: list[GelLane] = []
    leaders: list[LeaderPolyline] = []
    left_callouts: list[tuple[str, float, float, str, float]] = []
    right_callouts: list[tuple[str, float, float, str, float]] = []

    lane_pitch = (chamber_w - lane_gap) / num_lanes
    actual_lane_w = min(lane_w, max(26.0, lane_pitch - lane_gap * 0.6))

    for l_idx, lane in enumerate(lanes):
        lx = round(chamber_x + lane_gap * 0.5 + l_idx * lane_pitch + (lane_pitch - actual_lane_w) / 2.0, 2)
        lane_cx = round(lx + actual_lane_w / 2.0, 2)

        if show_labels:
            hw, hh = header_dims[l_idx]
            row_offset = (l_idx % 2) * (max_hdr_h + solver.min_slot_gap) if need_stagger else 0.0
            hy = round(hdr_top + row_offset, 2)
            hx = round(min(max(pad, lane_cx - hw / 2.0), req_w - pad - hw), 2)
            lbl_id = f"lbl_lane_{l_idx}"
            all_labels.append(
                PlacedLabel(
                    id=lbl_id,
                    text=lane.name,
                    kind="gel_lane",
                    x=hx,
                    y=hy,
                    width=hw,
                    height=hh,
                    anchor_x=round(hx + hw / 2.0, 2),
                    anchor_y=round(hy + hh / 2.0, 2),
                    text_anchor="middle",
                    font_size=preset.typography.gel_label_size,
                    font_family=preset.typography.font_family,
                    font_weight="bold",
                    color=preset.canvas.text_primary,
                    target_x=lane_cx,
                    target_y=well_y,
                    hemisphere="top",
                )
            )

        max_band_bp = max((b.size_bp for b in lane.bands), default=1)
        bands_out: list[GelBand] = []
        # Deduplicate identical sizes in same lane while boosting intensity slightly
        seen_bp: dict[int, int] = {}
        for b in lane.bands:
            seen_bp[b.size_bp] = seen_bp.get(b.size_bp, 0) + 1

        emitted_bp: set[int] = set()
        for b_idx, band in enumerate(sorted(lane.bands, key=lambda x: -x.size_bp)):
            if band.size_bp in emitted_bp:
                continue
            emitted_bp.add(band.size_bp)
            count = seen_bp[band.size_bp]
            mob = (
                band.relative_mobility
                if band.relative_mobility is not None
                else agarose_relative_mobility(
                    band.size_bp,
                    gel_percent=pct,
                    min_bp=min_bp,
                    max_bp=max_bp,
                )
            )
            by = round(run_top + mob * run_span, 2)
            if band.intensity is not None:
                intensity = max(0.2, min(1.0, band.intensity))
            elif lane.is_ladder:
                intensity = 1.0 if band.size_bp in _LADDER_BRIGHT_MARKERS else 0.72
            else:
                mass_ratio = math.log1p(band.size_bp * count) / math.log1p(max(1, max_band_bp))
                intensity = round(max(0.38, min(1.0, 0.32 + 0.68 * mass_ratio)), 3)

            band_h = round(3.0 + intensity * 2.5, 2)
            band_color = gel_cfg.ladder_band_color if lane.is_ladder else gel_cfg.band_color
            band_lbl = band.label or _format_bp_label(band.size_bp)
            band_id = f"band_{l_idx}_{b_idx}_{band.size_bp}"
            bands_out.append(
                GelBand(
                    id=band_id,
                    size_bp=band.size_bp,
                    relative_mobility=mob,
                    intensity=intensity,
                    x=round(lx + 4.0, 2),
                    y=round(by - band_h / 2.0, 2),
                    width=round(max(8.0, actual_lane_w - 8.0), 2),
                    height=band_h,
                    color=band_color,
                    label=band_lbl,
                    is_ladder=lane.is_ladder,
                )
            )
            if show_labels and lane.is_ladder and l_idx == 0:
                left_callouts.append((f"lbl_lad_{band.size_bp}", lx + 4.0, by, band_lbl, intensity))
            elif show_labels and has_right_callouts and not lane.is_ladder:
                right_callouts.append(
                    (f"lbl_gel_{l_idx}_{b_idx}_{band.size_bp}", lx + actual_lane_w - 4.0, by, band_lbl, intensity)
                )

        gel_lanes_out.append(
            GelLane(
                id=f"lane_{l_idx}",
                lane_index=l_idx,
                name=lane.name,
                is_ladder=lane.is_ladder,
                x=lx,
                y=well_y,
                width=round(actual_lane_w, 2),
                height=round(run_bottom - well_y, 2),
                well_y=well_y,
                bands=bands_out,
            )
        )

    # Sweep ladder labels vertically on left side of gel chamber with zero overlap
    def _sweep_gel_side_labels(
        items: list[tuple[str, float, float, str, float]],
        *,
        is_left: bool,
    ) -> None:
        if not items:
            return
        items_sorted = sorted(items, key=lambda it: (it[2], it[0]))
        prev_bottom = chamber_y - solver.min_slot_gap
        placed_side: list[tuple[str, float, float, float, float, float, float]] = []
        for lid, anchor_x, ideal_y, txt, _inten in items_sorted:
            lw, lh = estimate_text_dimensions(
                txt,
                preset.typography.tick_size,
                solver.char_width_factor,
                3.0,
                1.5,
            )
            top = max(ideal_y - lh / 2.0, prev_bottom + solver.min_slot_gap)
            prev_bottom = top + lh
            placed_side.append((lid, anchor_x, ideal_y, top, lw, lh, top + lh / 2.0))

        # Clamp upward if overflowing chamber bottom
        if prev_bottom > chamber_y + chamber_h:
            next_top = chamber_y + chamber_h
            for idx in range(len(placed_side) - 1, -1, -1):
                lid, ax, iy, top, lw, lh, _ = placed_side[idx]
                new_top = min(top, next_top - lh)
                placed_side[idx] = (lid, ax, iy, new_top, lw, lh, new_top + lh / 2.0)
                next_top = new_top - solver.min_slot_gap

        for lid, anchor_x, ideal_y, top, lw, lh, cy_lbl in placed_side:
            txt = next(it[3] for it in items_sorted if it[0] == lid)
            if is_left:
                edge_x = chamber_x - 12.0
                x_box = round(edge_x - lw, 2)
                t_anchor_x = round(edge_x - 3.0, 2)
                hemi = "left"
                t_anchor = "end"
            else:
                edge_x = chamber_x + chamber_w + 12.0
                x_box = round(edge_x, 2)
                t_anchor_x = round(edge_x + 3.0, 2)
                hemi = "right"
                t_anchor = "start"

            all_labels.append(
                PlacedLabel(
                    id=lid,
                    text=txt,
                    kind="gel_band",
                    x=x_box,
                    y=round(top, 2),
                    width=lw,
                    height=lh,
                    anchor_x=t_anchor_x,
                    anchor_y=round(cy_lbl, 2),
                    text_anchor=t_anchor,  # type: ignore[arg-type]
                    font_size=preset.typography.tick_size,
                    font_family=preset.typography.font_family,
                    color=preset.canvas.text_primary,
                    target_x=round(anchor_x, 2),
                    target_y=round(ideal_y, 2),
                    hemisphere=hemi,  # type: ignore[arg-type]
                )
            )
            leaders.append(
                LeaderPolyline(
                    id=f"ldr_{lid}",
                    points=[
                        Point2D(x=round(anchor_x, 2), y=round(ideal_y, 2)),
                        Point2D(x=round(chamber_x - 4.0 if is_left else chamber_x + chamber_w + 4.0, 2), y=round(ideal_y, 2)),
                        Point2D(x=round(edge_x, 2), y=round(cy_lbl, 2)),
                    ],
                    stroke=preset.canvas.leader_stroke,
                    stroke_width=0.9,
                    label_id=lid,
                )
            )

    _sweep_gel_side_labels(left_callouts, is_left=True)
    _sweep_gel_side_labels(right_callouts, is_left=False)

    # Ensure title/subtitle stay centered on final width
    prelim_w = max(req_w, max((lbl.x + lbl.width for lbl in all_labels), default=req_w) + pad)
    prelim_h = max(
        preset.canvas.height,
        chamber_y + chamber_h + pad,
        max((lbl.y + lbl.height for lbl in all_labels), default=0.0) + pad,
    )
    for idx, lbl in enumerate(all_labels):
        if lbl.kind in {"title", "subtitle"}:
            all_labels[idx] = lbl.model_copy(
                update={
                    "x": round(prelim_w / 2.0 - lbl.width / 2.0, 2),
                    "anchor_x": round(prelim_w / 2.0, 2),
                }
            )

    resolved_labels, resolved_leaders, final_w, final_h, diagnostics = verify_and_resolve_aabb_collisions(
        all_labels,
        leaders=leaders,
        canvas_width=prelim_w,
        canvas_height=prelim_h,
        padding=pad,
        min_gap=solver.min_slot_gap,
        max_iterations=solver.max_iterations,
        allow_expansion=solver.allow_canvas_expansion,
    )
    return FigureSceneGraph(
        view_mode="gel",
        preset=preset.name,
        width=round(final_w, 2),
        height=round(final_h, 2),
        background=preset.canvas.background,
        title=fig_title,
        subtitle=fig_sub,
        sequence_id=record.id if record is not None else "",
        sequence_length=record.current.length if record is not None else 0,
        topology=record.topology if record is not None else "linear",
        gel_lanes=gel_lanes_out,
        gel_chamber=chamber_box,
        leaders=resolved_leaders,
        labels=resolved_labels,
        layout_diagnostics=diagnostics,
    )
