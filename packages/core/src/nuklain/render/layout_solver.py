"""Deterministic collision-free circular, linear, and sequence layout solver for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import math
import tomllib
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from nuklain.model import Feature, Primer, SequenceRecord, reverse_complement
from nuklain.render.scene_graph import (
    CircularArcFeature,
    EnzymeCallout,
    FigurePreset,
    FigureSceneGraph,
    Hemisphere,
    LayoutDiagnostics,
    LeaderPolyline,
    LinearArrowFeature,
    PlacedLabel,
    Point2D,
    PrimerArrow,
    SequenceRow,
    TextAnchor,
    TickMark,
    TrackRing,
)
from nuklain.resources import resolve_config_file

# Built-in canonical restriction recognition patterns used when no explicit enzymes are passed
# or when `configs/enzymes/rebase_commercial.toml` is absent.
_COMMON_RESTRICTION_SITES: dict[str, str] = {
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT",
    "NdeI": "CATATG",
    "XhoI": "CTCGAG",
    "NcoI": "CCATGG",
    "NotI": "GCGGCCGC",
    "SalI": "GTCGAC",
    "SpeI": "ACTAGT",
    "XbaI": "TCTAGA",
    "PstI": "CTGCAG",
    "KpnI": "GGTACC",
    "SacI": "GAGCTC",
    "SmaI": "CCCGGG",
    "EcoRV": "GATATC",
    "BglII": "AGATCT",
    "AgeI": "ACCGGT",
    "NheI": "GCTAGC",
    "MluI": "ACGCGT",
    "ApaI": "GGGCCC",
    "PacI": "TTAATTAA",
    "AscI": "GGCGCGCC",
    "BsaI": "GGTCTC",
    "BbsI": "GAAGAC",
    "BsmBI": "CGTCTC",
    "SapI": "GCTCTTC",
}

_IUPAC_BASES: dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "U": "T",
    "R": "AG",
    "Y": "CT",
    "S": "GC",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}

_WIDE_CHARS = frozenset("MWGOQ@#%&")
_NARROW_CHARS = frozenset("iljtfrI1.,:;|!/'()[]{}- ")


@dataclass(frozen=True)
class _CalloutItem:
    item_id: str
    source_id: str
    kind: str
    text: str
    angle_deg: float
    anchor: Point2D
    color: str
    font_size: float


def estimate_text_dimensions(
    text: str,
    font_size: float,
    char_width_factor: float,
    pad_x: float,
    pad_y: float,
    *,
    mono: bool = False,
) -> tuple[float, float]:
    """Deterministically estimate axis-aligned label dimensions `(width, height)` in pixels."""
    if not text:
        return (max(12.0, 2.0 * pad_x), font_size * 1.25 + 2.0 * pad_y)
    if mono:
        text_w = len(text) * font_size * max(char_width_factor, 0.62)
    else:
        units = 0.0
        for ch in text:
            if ch in _WIDE_CHARS:
                units += 1.22
            elif ch in _NARROW_CHARS:
                units += 0.56
            elif ch.isupper():
                units += 1.08
            else:
                units += 0.92
        text_w = units * font_size * char_width_factor
    width = max(14.0, round(text_w + 2.0 * pad_x, 2))
    height = round(font_size * 1.25 + 2.0 * pad_y, 2)
    return width, height


def aabb_intersects(a: PlacedLabel, b: PlacedLabel, min_gap: float = 0.0) -> bool:
    """Return True if two `PlacedLabel` AABBs overlap or fall closer than `min_gap`."""
    eps = 1e-6
    return (
        a.x < b.x + b.width + min_gap - eps
        and a.x + a.width + min_gap > b.x + eps
        and a.y < b.y + b.height + min_gap - eps
        and a.y + a.height + min_gap > b.y + eps
    )


def verify_aabb_collisions(
    labels: Sequence[PlacedLabel],
    min_gap: float = 0.0,
) -> list[tuple[str, str]]:
    """Return all deterministic colliding `(label_id_a, label_id_b)` pairs."""
    pairs: list[tuple[str, str]] = []
    n = len(labels)
    for i in range(n):
        a = labels[i]
        for j in range(i + 1, n):
            b = labels[j]
            if aabb_intersects(a, b, min_gap=min_gap):
                pairs.append((a.id, b.id))
    return pairs


def _shift_label(label: PlacedLabel, dx: float, dy: float) -> PlacedLabel:
    return label.model_copy(
        update={
            "x": round(label.x + dx, 2),
            "y": round(label.y + dy, 2),
            "anchor_x": round(label.anchor_x + dx, 2),
            "anchor_y": round(label.anchor_y + dy, 2),
        }
    )


def _label_center(label: PlacedLabel) -> Point2D:
    return Point2D(x=label.x + label.width / 2.0, y=label.y + label.height / 2.0)


def _label_edge_point(label: PlacedLabel) -> Point2D:
    cy = label.y + label.height / 2.0
    if label.hemisphere == "right":
        return Point2D(x=round(label.x, 2), y=round(cy, 2))
    if label.hemisphere == "left":
        return Point2D(x=round(label.x + label.width, 2), y=round(cy, 2))
    return Point2D(x=round(label.x + label.width / 2.0, 2), y=round(cy, 2))


def _reconnect_leaders(
    leaders: Sequence[LeaderPolyline],
    label_map: dict[str, PlacedLabel],
) -> list[LeaderPolyline]:
    updated: list[LeaderPolyline] = []
    for leader in leaders:
        if leader.label_id and leader.label_id in label_map and len(leader.points) >= 2:
            lbl = label_map[leader.label_id]
            end_pt = _label_edge_point(lbl)
            pts = list(leader.points)
            if len(pts) >= 3:
                pts[-2] = Point2D(x=pts[-2].x, y=end_pt.y)
            pts[-1] = end_pt
            updated.append(leader.model_copy(update={"points": pts}))
        else:
            updated.append(leader)
    return updated


def _point_to_box_distance(cx: float, cy: float, lbl: PlacedLabel) -> float:
    nearest_x = min(max(cx, lbl.x), lbl.x + lbl.width)
    nearest_y = min(max(cy, lbl.y), lbl.y + lbl.height)
    return math.hypot(cx - nearest_x, cy - nearest_y)


def verify_and_resolve_aabb_collisions(
    labels: Sequence[PlacedLabel],
    *,
    leaders: Sequence[LeaderPolyline] = (),
    canvas_width: float,
    canvas_height: float,
    padding: float,
    min_gap: float,
    max_iterations: int = 400,
    allow_expansion: bool = True,
    ring_center: Point2D | None = None,
    ring_clear_radius: float = 0.0,
) -> tuple[list[PlacedLabel], list[LeaderPolyline], float, float, LayoutDiagnostics]:
    """Verify and deterministically resolve all pairwise AABB overlaps so `collisions == 0`."""
    placed = [lbl.model_copy() for lbl in labels]
    cur_w = float(canvas_width)
    cur_h = float(canvas_height)
    expanded = False

    if not placed:
        return (
            [],
            list(leaders),
            cur_w,
            cur_h,
            LayoutDiagnostics(collisions=0, max_displacement_px=0.0, iterations=0),
        )

    ideal_centers: dict[str, tuple[float, float]] = {
        lbl.id: (lbl.x + lbl.width / 2.0, lbl.y + lbl.height / 2.0) for lbl in placed
    }
    pinned_kinds = frozenset({"title", "subtitle", "center"})
    # Order indices deterministically so resolution never depends on hash order
    order = sorted(range(len(placed)), key=lambda idx: (placed[idx].y, placed[idx].x, placed[idx].id))

    iterations = 0
    for it in range(1, max_iterations + 1):
        iterations = it
        moved_any = False

        # 1. Enforce minimum clearance from circular plasmid ring when applicable
        if ring_center is not None and ring_clear_radius > 0.0:
            for idx in order:
                lbl = placed[idx]
                if lbl.kind in pinned_kinds or lbl.kind == "tick":
                    continue
                dist = _point_to_box_distance(ring_center.x, ring_center.y, lbl)
                if dist < ring_clear_radius - 1e-3:
                    push = (ring_clear_radius - dist) + 2.0
                    if lbl.hemisphere == "right":
                        placed[idx] = _shift_label(lbl, push, 0.0)
                    elif lbl.hemisphere == "left":
                        placed[idx] = _shift_label(lbl, -push, 0.0)
                    else:
                        dy = -push if (lbl.y + lbl.height / 2.0) < ring_center.y else push
                        placed[idx] = _shift_label(lbl, 0.0, dy)
                    moved_any = True

        # 2. Pairwise AABB overlap resolution
        n = len(order)
        for p_i in range(n):
            i = order[p_i]
            for p_j in range(p_i + 1, n):
                j = order[p_j]
                a = placed[i]
                b = placed[j]
                if not aabb_intersects(a, b, min_gap=min_gap):
                    continue
                moved_any = True

                # Choose which label moves (keep pinned/title fixed)
                a_pinned = a.kind in pinned_kinds
                b_pinned = b.kind in pinned_kinds
                move_idx = i if (b_pinned and not a_pinned) else j
                fixed = b if move_idx == i else a
                mover = placed[move_idx]

                overlap_x = min(
                    mover.x + mover.width + min_gap - fixed.x,
                    fixed.x + fixed.width + min_gap - mover.x,
                )
                overlap_y = min(
                    mover.y + mover.height + min_gap - fixed.y,
                    fixed.y + fixed.height + min_gap - mover.y,
                )

                if mover.kind == "tick" and fixed.kind == "center":
                    # Push tick away radially from center
                    cx = fixed.x + fixed.width / 2.0
                    cy = fixed.y + fixed.height / 2.0
                    mcx = mover.x + mover.width / 2.0
                    mcy = mover.y + mover.height / 2.0
                    vx = mcx - cx
                    vy = mcy - cy
                    norm = math.hypot(vx, vy) or 1.0
                    step = max(overlap_x, overlap_y, 2.0)
                    placed[move_idx] = _shift_label(mover, (vx / norm) * step, (vy / norm) * step)
                elif overlap_y <= overlap_x * 1.35 or mover.hemisphere in {"left", "right"}:
                    dy = (fixed.y + fixed.height + min_gap) - mover.y
                    if (
                        mover.y + mover.height / 2.0 < fixed.y + fixed.height / 2.0
                        and fixed.kind not in pinned_kinds
                    ):
                        cand_up = fixed.y - min_gap - mover.height
                        if cand_up >= padding:
                            dy = cand_up - mover.y
                    placed[move_idx] = _shift_label(mover, 0.0, dy)
                else:
                    dx = (fixed.x + fixed.width + min_gap) - mover.x
                    if mover.hemisphere == "left":
                        dx = (fixed.x - min_gap - mover.width) - mover.x
                    placed[move_idx] = _shift_label(mover, dx, 0.0)

        if not moved_any:
            break

    # 3. Deterministic fallback sweep if any collisions remain after max_iterations
    residual = verify_aabb_collisions(placed, min_gap=0.0)
    if residual:
        placed_sorted = sorted(
            range(len(placed)),
            key=lambda idx: (
                0 if placed[idx].kind in pinned_kinds else 1,
                placed[idx].y,
                placed[idx].x,
                placed[idx].id,
            ),
        )
        max_y = max(lbl.y + lbl.height for lbl in placed) + min_gap
        bad_ids = {lid for pair in residual for lid in pair if lid not in {
            lbl.id for lbl in placed if lbl.kind in pinned_kinds
        }}
        col_x = padding
        row_y = max_y + min_gap
        row_h = 0.0
        for idx in placed_sorted:
            lbl = placed[idx]
            if lbl.id not in bad_ids:
                continue
            # Only move the second conflicting label or unpinned label if still overlapping
            still_bad = any(
                aabb_intersects(lbl, placed[other_idx], min_gap=1.0)
                for other_idx in range(len(placed))
                if other_idx != idx
            )
            if not still_bad:
                continue
            if col_x + lbl.width + padding > max(cur_w, 800.0):
                col_x = padding
                row_y += row_h + min_gap
                row_h = 0.0
            dx = col_x - lbl.x
            dy = row_y - lbl.y
            placed[idx] = _shift_label(lbl, dx, dy)
            col_x += lbl.width + min_gap * 2.0
            row_h = max(row_h, lbl.height)
            iterations += 1

    # 4. Expand canvas if any label sits beyond padding
    if allow_expansion and placed:
        min_x = min(lbl.x for lbl in placed)
        min_y = min(lbl.y for lbl in placed)
        shift_x = padding - min_x if min_x < padding else 0.0
        shift_y = padding - min_y if min_y < padding else 0.0
        if shift_x > 0.0 or shift_y > 0.0:
            placed = [_shift_label(lbl, shift_x, shift_y) for lbl in placed]
            expanded = True

        max_x = max(lbl.x + lbl.width for lbl in placed) + padding
        max_y = max(lbl.y + lbl.height for lbl in placed) + padding
        if max_x > cur_w:
            cur_w = round(max_x, 2)
            expanded = True
        if max_y > cur_h:
            cur_h = round(max_y, 2)
            expanded = True

        # Keep shifted leaders synchronized when global shift occurred
        if shift_x > 0.0 or shift_y > 0.0:
            shifted_leaders = [
                ldr.model_copy(
                    update={
                        "points": [
                            Point2D(x=round(pt.x + shift_x, 2), y=round(pt.y + shift_y, 2))
                            for pt in ldr.points
                        ]
                    }
                )
                for ldr in leaders
            ]
        else:
            shifted_leaders = list(leaders)
    else:
        shifted_leaders = list(leaders)

    label_map = {lbl.id: lbl for lbl in placed}
    final_leaders = _reconnect_leaders(shifted_leaders, label_map)

    # 5. Compute diagnostics & final strict audit
    displacements: list[float] = []
    final_placed: list[PlacedLabel] = []
    for lbl in placed:
        ix, iy = ideal_centers[lbl.id]
        cx = lbl.x + lbl.width / 2.0
        cy = lbl.y + lbl.height / 2.0
        disp = round(math.hypot(cx - ix, cy - iy), 2)
        displacements.append(disp)
        final_placed.append(lbl.model_copy(update={"displacement_px": disp}))

    collision_pairs = verify_aabb_collisions(final_placed, min_gap=0.0)
    diagnostics = LayoutDiagnostics(
        collisions=len(collision_pairs),
        max_displacement_px=round(max(displacements, default=0.0), 2),
        mean_displacement_px=round(
            sum(displacements) / len(displacements) if displacements else 0.0, 2
        ),
        iterations=iterations,
        label_count=len(final_placed),
        canvas_expanded=expanded,
        collision_pairs=collision_pairs,
    )
    return final_placed, final_leaders, cur_w, cur_h, diagnostics


def circular_intervals_overlap(
    s1: int, e1: int, s2: int, e2: int, seq_len: int
) -> bool:
    """Return True if two half-open `[start, end)` intervals on a ring of `seq_len` share bases."""
    if seq_len <= 0:
        return False

    def _segments(s: int, e: int) -> list[tuple[int, int]]:
        if s == e:
            return [(s, min(seq_len, s + 1))]
        if s < e:
            return [(s, e)]
        return [(s, seq_len), (0, e)]

    for a0, a1 in _segments(s1, e1):
        for b0, b1 in _segments(s2, e2):
            if a0 < b1 and b0 < a1:
                return True
    return False


def _feature_span_bp(feat: Feature, seq_len: int) -> int:
    if seq_len <= 0:
        return max(0, feat.end - feat.start)
    if feat.start <= feat.end:
        return feat.end - feat.start
    return (seq_len - feat.start) + feat.end


def assign_circular_lanes(
    features: Sequence[Feature],
    seq_len: int,
    max_lanes: int,
) -> dict[str, int]:
    """Assign concentric track lanes to overlapping circular features deterministically."""
    ordered = sorted(
        features,
        key=lambda f: (f.start, -_feature_span_bp(f, seq_len), f.id),
    )
    lane_items: list[list[Feature]] = []
    assignments: dict[str, int] = {}
    for feat in ordered:
        chosen: int | None = None
        for lane_idx, items in enumerate(lane_items):
            if not any(
                circular_intervals_overlap(feat.start, feat.end, prev.start, prev.end, seq_len)
                for prev in items
            ):
                chosen = lane_idx
                break
        if chosen is None:
            if len(lane_items) < max_lanes:
                lane_items.append([])
                chosen = len(lane_items) - 1
            else:
                # Pick lane with fewest overlapping items deterministically
                chosen = min(
                    range(max_lanes),
                    key=lambda idx: sum(
                        1
                        for prev in lane_items[idx]
                        if circular_intervals_overlap(
                            feat.start, feat.end, prev.start, prev.end, seq_len
                        )
                    ),
                )
        lane_items[chosen].append(feat)
        assignments[feat.id] = chosen
    return assignments


def assign_linear_lanes(
    intervals: Sequence[tuple[str, float, float]],
    gap: float = 0.0,
) -> tuple[dict[str, int], int]:
    """Greedy interval-coloring assigning each `(id, x0, x1)` to the lowest non-overlapping lane."""
    ordered = sorted(intervals, key=lambda item: (item[1], item[2], item[0]))
    lane_ends: list[float] = []
    assignments: dict[str, int] = {}
    for item_id, x0, x1 in ordered:
        placed_lane: int | None = None
        for idx, end_x in enumerate(lane_ends):
            if end_x + gap <= x0 + 1e-6:
                placed_lane = idx
                lane_ends[idx] = x1
                break
        if placed_lane is None:
            lane_ends.append(x1)
            placed_lane = len(lane_ends) - 1
        assignments[item_id] = placed_lane
    return assignments, max(1, len(lane_ends))


def _load_enzyme_patterns(workspace_root: Path | None) -> dict[str, str]:
    patterns = dict(_COMMON_RESTRICTION_SITES)
    rel = Path("configs") / "enzymes" / "rebase_commercial.toml"
    cand = resolve_config_file(rel, workspace_root=workspace_root)
    if cand is not None and cand.is_file():
        try:
            data = tomllib.loads(cand.read_text(encoding="utf-8"))
            enzymes_tbl = data.get("enzymes", data)
            if isinstance(enzymes_tbl, dict):
                for name, entry in enzymes_tbl.items():
                    if isinstance(entry, dict) and isinstance(entry.get("site"), str):
                        patterns[str(name)] = entry["site"].strip().upper()
        except Exception:
            pass
    return patterns


def _match_iupac(window: str, motif: str) -> bool:
    for b, code in zip(window, motif, strict=True):
        allowed = _IUPAC_BASES.get(code, code)
        if b not in allowed:
            return False
    return True


def scan_restriction_sites(
    record: SequenceRecord,
    *,
    enzymes: Sequence[str] = (),
    workspace_root: Path | None = None,
    unique_only: bool = False,
    max_enzymes: int = 24,
) -> list[tuple[str, int, int]]:
    """Scan DNA sequence for restriction recognition sites, returning `(name, cut_bp, cut_count)`."""
    if record.molecule == "PROTEIN" or record.current.length == 0:
        return []
    seq = record.sequence_str().upper()
    seq_len = len(seq)
    known = _load_enzyme_patterns(workspace_root)

    targets: list[tuple[str, str]] = []
    if enzymes:
        for spec in enzymes:
            cleaned = spec.strip()
            if not cleaned:
                continue
            if ":" in cleaned:
                name, motif = cleaned.split(":", 1)
                targets.append((name.strip(), motif.strip().upper()))
            elif cleaned in known:
                targets.append((cleaned, known[cleaned]))
            else:
                low_map = {k.lower(): k for k in known}
                if cleaned.lower() in low_map:
                    canon = low_map[cleaned.lower()]
                    targets.append((canon, known[canon]))
    else:
        targets = sorted(known.items(), key=lambda kv: kv[0])

    # Include explicit restriction_site features if present
    raw_hits: dict[str, list[int]] = {}
    for feat in record.current.features:
        if feat.type.lower() in {"restriction_site", "enzyme", "cut_site"}:
            name = (feat.label or feat.id).strip()
            raw_hits.setdefault(name, []).append(feat.start % seq_len)

    for name, motif in targets:
        if not motif or len(motif) > seq_len:
            continue
        rc_motif = reverse_complement(motif, "DNA")
        is_pal = motif == rc_motif
        extended = seq + seq[: len(motif) - 1] if record.topology == "circular" else seq
        limit = seq_len if record.topology == "circular" else seq_len - len(motif) + 1
        positions: set[int] = set()
        for pos in range(max(0, limit)):
            win = extended[pos : pos + len(motif)]
            if _match_iupac(win, motif) or (not is_pal and _match_iupac(win, rc_motif)):
                positions.add((pos + len(motif) // 2) % seq_len)
        if positions:
            raw_hits.setdefault(name, []).extend(sorted(positions))

    # Deduplicate and filter
    hits: list[tuple[str, int, int]] = []
    for name in sorted(raw_hits):
        uniq_pos = sorted(set(raw_hits[name]))
        cnt = len(uniq_pos)
        if unique_only and cnt != 1:
            continue
        for pos in uniq_pos:
            hits.append((name, pos, cnt))

    # Prefer unique cutters first when truncating to max_enzymes
    hits.sort(key=lambda item: (0 if item[2] == 1 else 1, item[1], item[0]))
    if max_enzymes >= 0:
        hits = hits[:max_enzymes]
    hits.sort(key=lambda item: (item[1], item[0]))
    return hits


def _polar_point(cx: float, cy: float, radius: float, angle_deg: float) -> Point2D:
    rad = math.radians(angle_deg)
    return Point2D(
        x=round(cx + radius * math.sin(rad), 2),
        y=round(cy - radius * math.cos(rad), 2),
    )


def _circular_arc_arrow_path(
    cx: float,
    cy: float,
    inner_r: float,
    outer_r: float,
    start_deg: float,
    span_deg: float,
    strand: int,
) -> tuple[str, Point2D]:
    """Generate deterministic SVG `<path d>` for a circular feature arc with directional arrowhead."""
    clamped_span = max(0.8, min(359.8, span_deg))
    mid_r = (inner_r + outer_r) / 2.0
    mid_angle = start_deg + clamped_span / 2.0
    midpoint = _polar_point(cx, cy, mid_r, mid_angle)

    if clamped_span >= 359.2:
        # Split full-circle annotation into two 180-deg arcs so SVG `A` never collapses
        p1_out = _polar_point(cx, cy, outer_r, start_deg)
        p2_out = _polar_point(cx, cy, outer_r, start_deg + 180.0)
        p3_out = _polar_point(cx, cy, outer_r, start_deg + 359.0)
        p3_in = _polar_point(cx, cy, inner_r, start_deg + 359.0)
        p2_in = _polar_point(cx, cy, inner_r, start_deg + 180.0)
        p1_in = _polar_point(cx, cy, inner_r, start_deg)
        d = (
            f"M {p1_out.x:.2f} {p1_out.y:.2f} "
            f"A {outer_r:.2f} {outer_r:.2f} 0 0 1 {p2_out.x:.2f} {p2_out.y:.2f} "
            f"A {outer_r:.2f} {outer_r:.2f} 0 0 1 {p3_out.x:.2f} {p3_out.y:.2f} "
            f"L {p3_in.x:.2f} {p3_in.y:.2f} "
            f"A {inner_r:.2f} {inner_r:.2f} 0 0 0 {p2_in.x:.2f} {p2_in.y:.2f} "
            f"A {inner_r:.2f} {inner_r:.2f} 0 0 0 {p1_in.x:.2f} {p1_in.y:.2f} Z"
        )
        return d, midpoint

    head_deg = min(4.5, clamped_span * 0.42)
    end_deg = start_deg + clamped_span
    flare = 2.0

    if strand >= 0:
        shoulder_deg = end_deg - head_deg
        large_arc = 1 if (shoulder_deg - start_deg) > 180.0 else 0
        p0_out = _polar_point(cx, cy, outer_r, start_deg)
        p1_out = _polar_point(cx, cy, outer_r, shoulder_deg)
        p_wing_out = _polar_point(cx, cy, outer_r + flare, shoulder_deg)
        p_tip = _polar_point(cx, cy, mid_r, end_deg)
        p_wing_in = _polar_point(cx, cy, max(2.0, inner_r - flare), shoulder_deg)
        p1_in = _polar_point(cx, cy, inner_r, shoulder_deg)
        p0_in = _polar_point(cx, cy, inner_r, start_deg)
        d = (
            f"M {p0_out.x:.2f} {p0_out.y:.2f} "
            f"A {outer_r:.2f} {outer_r:.2f} 0 {large_arc} 1 {p1_out.x:.2f} {p1_out.y:.2f} "
            f"L {p_wing_out.x:.2f} {p_wing_out.y:.2f} "
            f"L {p_tip.x:.2f} {p_tip.y:.2f} "
            f"L {p_wing_in.x:.2f} {p_wing_in.y:.2f} "
            f"L {p1_in.x:.2f} {p1_in.y:.2f} "
            f"A {inner_r:.2f} {inner_r:.2f} 0 {large_arc} 0 {p0_in.x:.2f} {p0_in.y:.2f} Z"
        )
    else:
        shoulder_deg = start_deg + head_deg
        large_arc = 1 if (end_deg - shoulder_deg) > 180.0 else 0
        p_tip = _polar_point(cx, cy, mid_r, start_deg)
        p_wing_out = _polar_point(cx, cy, outer_r + flare, shoulder_deg)
        p1_out = _polar_point(cx, cy, outer_r, shoulder_deg)
        p2_out = _polar_point(cx, cy, outer_r, end_deg)
        p2_in = _polar_point(cx, cy, inner_r, end_deg)
        p1_in = _polar_point(cx, cy, inner_r, shoulder_deg)
        p_wing_in = _polar_point(cx, cy, max(2.0, inner_r - flare), shoulder_deg)
        d = (
            f"M {p_tip.x:.2f} {p_tip.y:.2f} "
            f"L {p_wing_out.x:.2f} {p_wing_out.y:.2f} "
            f"L {p1_out.x:.2f} {p1_out.y:.2f} "
            f"A {outer_r:.2f} {outer_r:.2f} 0 {large_arc} 1 {p2_out.x:.2f} {p2_out.y:.2f} "
            f"L {p2_in.x:.2f} {p2_in.y:.2f} "
            f"A {inner_r:.2f} {inner_r:.2f} 0 {large_arc} 0 {p1_in.x:.2f} {p1_in.y:.2f} "
            f"L {p_wing_in.x:.2f} {p_wing_in.y:.2f} Z"
        )
    return d, midpoint


def _build_header_labels(
    title: str,
    subtitle: str,
    width: float,
    preset: FigurePreset,
) -> tuple[list[PlacedLabel], float, float]:
    """Place centered title & subtitle header labels and return `(labels, header_bottom_y, min_width)`."""
    pad = preset.canvas.padding
    t_w, t_h = estimate_text_dimensions(
        title,
        preset.typography.title_size,
        preset.solver.char_width_factor,
        preset.solver.label_padding_x,
        preset.solver.label_padding_y,
    )
    req_w = max(width, t_w + 2.0 * pad)
    labels: list[PlacedLabel] = []
    t_y = pad
    if subtitle:
        s_w, s_h = estimate_text_dimensions(
            subtitle,
            preset.typography.subtitle_size,
            preset.solver.char_width_factor,
            preset.solver.label_padding_x,
            preset.solver.label_padding_y,
        )
        req_w = max(req_w, s_w + 2.0 * pad)
    else:
        s_w, s_h = 0.0, 0.0

    cx = req_w / 2.0
    labels.append(
        PlacedLabel(
            id="lbl_title",
            text=title,
            kind="title",
            x=round(cx - t_w / 2.0, 2),
            y=round(t_y, 2),
            width=t_w,
            height=t_h,
            anchor_x=round(cx, 2),
            anchor_y=round(t_y + t_h / 2.0, 2),
            text_anchor="middle",
            font_size=preset.typography.title_size,
            font_family=preset.typography.font_family,
            font_weight="bold",
            color=preset.canvas.text_primary,
            hemisphere="center",
        )
    )
    bottom_y = t_y + t_h
    if subtitle:
        s_y = bottom_y + 4.0
        labels.append(
            PlacedLabel(
                id="lbl_subtitle",
                text=subtitle,
                kind="subtitle",
                x=round(cx - s_w / 2.0, 2),
                y=round(s_y, 2),
                width=s_w,
                height=s_h,
                anchor_x=round(cx, 2),
                anchor_y=round(s_y + s_h / 2.0, 2),
                text_anchor="middle",
                font_size=preset.typography.subtitle_size,
                font_family=preset.typography.font_family,
                color=preset.canvas.text_secondary,
                hemisphere="center",
            )
        )
        bottom_y = s_y + s_h
    return labels, round(bottom_y + 14.0, 2), round(req_w, 2)


def _place_hemisphere_stack(
    items: list[_CalloutItem],
    *,
    side: Hemisphere,
    cx: float,
    cy: float,
    callout_radius: float,
    ring_outer_radius: float,
    y_min: float,
    y_max: float,
    preset: FigurePreset,
) -> tuple[list[PlacedLabel], list[LeaderPolyline]]:
    """Place labels for left or right hemisphere cleanly across 1 or 2 outer columns."""
    if not items:
        return [], []

    solver = preset.solver
    gap = solver.min_slot_gap
    pad_x = solver.label_padding_x
    pad_y = solver.label_padding_y

    measured: list[tuple[_CalloutItem, float, float]] = []
    for item in items:
        w, h = estimate_text_dimensions(
            item.text, item.font_size, solver.char_width_factor, pad_x, pad_y
        )
        measured.append((item, w, h))

    total_1col_h = sum(h for _, _, h in measured) + gap * max(0, len(measured) - 1)
    avail_h = max(60.0, y_max - y_min)
    use_two_cols = total_1col_h > avail_h and len(measured) >= 6

    col0_max_w = max((w for idx, (_, w, _) in enumerate(measured) if (idx % 2 == 0 or not use_two_cols)), default=40.0)
    col_step = col0_max_w + solver.callout_column_gap

    # Vertical slot sweep:
    # - 1 column: sweep monotonically top-to-bottom with `gap` between consecutive labels.
    # - 2 alternating columns: place col 0 (`even`) and col 1 (`odd`) with separate per-column cursors,
    #   offsetting col 1 vertically so horizontal leader tails pass cleanly through empty gaps in col 0!
    y_positions: list[float] = [0.0] * len(measured)
    if not use_two_cols:
        prev_bottom = y_min - gap
        for idx, (item, _, h) in enumerate(measured):
            ideal_top = item.anchor.y - h / 2.0
            top = max(ideal_top, prev_bottom + gap)
            y_positions[idx] = top
            prev_bottom = top + h
        # Clamp upward from y_max if stack overflowed bottom
        if prev_bottom > y_max:
            next_top = y_max
            for idx in range(len(measured) - 1, -1, -1):
                _, _, h = measured[idx]
                top = min(y_positions[idx], next_top - h)
                y_positions[idx] = top
                next_top = top - gap
            # If still above y_min, push uniformly down from y_min
            if y_positions[0] < y_min:
                prev_b = y_min - gap
                for idx, (_, _, h) in enumerate(measured):
                    top = max(y_positions[idx], prev_b + gap)
                    y_positions[idx] = top
                    prev_b = top + h
    else:
        col0_bottom = y_min - gap
        col1_bottom = y_min + measured[0][2] * 0.55
        for idx, (item, _, h) in enumerate(measured):
            ideal_top = item.anchor.y - h / 2.0
            if idx % 2 == 0:
                top = max(ideal_top, col0_bottom + h * 0.45 + gap)
                y_positions[idx] = top
                col0_bottom = top + h
            else:
                prev_even_top = y_positions[idx - 1]
                prev_even_h = measured[idx - 1][2]
                # Center odd item strictly below bottom of preceding even item so its leader clears col 0
                min_odd_top = max(prev_even_top + prev_even_h * 0.72, col1_bottom + gap)
                top = max(ideal_top, min_odd_top)
                y_positions[idx] = top
                col1_bottom = top + h
                # Push next col 0 item safely below this col 1 label's midline
                col0_bottom = max(col0_bottom, top + h * 0.35)

    placed: list[PlacedLabel] = []
    leaders: list[LeaderPolyline] = []
    knee_r = ring_outer_radius + 14.0

    for idx, (item, w, h) in enumerate(measured):
        col = (idx % 2) if use_two_cols else 0
        top_y = round(y_positions[idx], 2)
        cy_lbl = round(top_y + h / 2.0, 2)
        rail_offset = callout_radius + col * col_step
        if side == "right":
            x_box = round(cx + rail_offset, 2)
            anchor_x = round(x_box + pad_x, 2)
            text_anchor: TextAnchor = "start"
            edge_x = x_box
        else:
            right_edge = cx - rail_offset
            x_box = round(right_edge - w, 2)
            anchor_x = round(right_edge - pad_x, 2)
            text_anchor = "end"
            edge_x = round(right_edge, 2)

        lbl = PlacedLabel(
            id=item.item_id,
            text=item.text,
            kind=item.kind,  # type: ignore[arg-type]
            x=x_box,
            y=top_y,
            width=w,
            height=h,
            anchor_x=anchor_x,
            anchor_y=cy_lbl,
            text_anchor=text_anchor,
            font_size=item.font_size,
            font_family=preset.typography.font_family,
            color=item.color,
            target_x=item.anchor.x,
            target_y=item.anchor.y,
            hemisphere=side,
            source_id=item.source_id,
        )
        placed.append(lbl)

        # Build crisp 3-point elbow leader from sequence anchor -> radial knee -> label edge
        knee = _polar_point(cx, cy, knee_r, item.angle_deg)
        if side == "right":
            knee_x = min(max(knee.x, item.anchor.x), cx + callout_radius - 6.0)
        else:
            knee_x = max(min(knee.x, item.anchor.x), cx - callout_radius + 6.0)

        leaders.append(
            LeaderPolyline(
                id=f"ldr_{item.item_id}",
                points=[
                    item.anchor,
                    Point2D(x=round(knee_x, 2), y=cy_lbl),
                    Point2D(x=edge_x, y=cy_lbl),
                ],
                stroke=preset.canvas.leader_stroke,
                stroke_width=preset.canvas.leader_width,
                dashed=(item.kind == "enzyme"),
                label_id=item.item_id,
            )
        )
    return placed, leaders


def solve_circular_layout(
    record: SequenceRecord,
    preset: FigurePreset,
    *,
    title: str | None = None,
    subtitle: str | None = None,
    enzymes: Sequence[str] = (),
    show_features: bool = True,
    show_enzymes: bool = True,
    show_primers: bool = True,
    show_ticks: bool = True,
    show_labels: bool = True,
    unique_cutters_only: bool = False,
    max_enzymes: int = 24,
    workspace_root: Path | None = None,
) -> FigureSceneGraph:
    """Solve deterministic collision-free circular plasmid map scene graph."""
    seq_len = max(1, record.current.length)
    fig_title = title or record.name or record.id or "Construct Map"
    fig_sub = (
        subtitle
        if subtitle is not None
        else f"{record.current.length:,} bp · {record.topology} · {record.molecule}"
    )

    header_labels, header_bottom_y, base_w = _build_header_labels(
        fig_title, fig_sub, preset.canvas.width, preset
    )

    circ = preset.circular
    r_bb = circ.backbone_radius
    r_feat_base = circ.feature_ring_radius + 4.0

    # Assign concentric feature lanes
    features = list(record.current.features) if show_features else []
    lane_map = assign_circular_lanes(features, seq_len, circ.max_ring_lanes)
    num_lanes = max(1, (max(lane_map.values()) + 1) if lane_map else 1)
    r_feat_outer_max = r_feat_base + num_lanes * (circ.feature_track_width + circ.feature_track_gap)
    primers = [p for p in record.current.primers if p.start != p.end] if show_primers else []
    r_primer_ring = r_feat_outer_max + (circ.primer_ring_offset * 0.6 if primers else 0.0)
    r_outer_ring = r_primer_ring + (10.0 if primers else 4.0)
    r_callout = max(r_bb + circ.callout_offset, r_outer_ring + 24.0)

    # First estimate needed height from callout counts so circle stays centered vertically
    enzyme_hits = (
        scan_restriction_sites(
            record,
            enzymes=enzymes,
            workspace_root=workspace_root,
            unique_only=unique_cutters_only,
            max_enzymes=max_enzymes,
        )
        if show_enzymes
        else []
    )
    est_items = len(features) + len(enzyme_hits) + len(primers)
    est_side = max(1, math.ceil(est_items / 2))
    est_lbl_h = preset.typography.label_size * 1.25 + 2.0 * preset.solver.label_padding_y + preset.solver.min_slot_gap
    min_circle_h = header_bottom_y + 2.0 * (r_outer_ring + 36.0) + preset.canvas.padding
    # Allow gentle vertical growth up to 1.45x before engaging 2-column alternating callouts
    max_single_col_h = preset.canvas.height * 1.45
    desired_h = max(
        preset.canvas.height,
        min_circle_h,
        min(max_single_col_h, header_bottom_y + est_side * est_lbl_h + preset.canvas.padding),
    )

    cx = round(base_w / 2.0, 2)
    cy = round(header_bottom_y + (desired_h - preset.canvas.padding - header_bottom_y) / 2.0, 2)

    tracks: list[TrackRing] = [
        TrackRing(
            id="trk_backbone",
            name="Backbone",
            kind="backbone",
            cx=cx,
            cy=cy,
            radius=r_bb,
            stroke=preset.canvas.axis_stroke,
            stroke_width=2.0,
        )
    ]

    # Build circular arcs + callout specs
    circular_arcs: list[CircularArcFeature] = []
    right_items: list[_CalloutItem] = []
    left_items: list[_CalloutItem] = []

    for feat in sorted(features, key=lambda f: (f.start, f.end, f.id)):
        lane = lane_map.get(feat.id, 0)
        r_in = r_feat_base + lane * (circ.feature_track_width + circ.feature_track_gap)
        r_out = r_in + circ.feature_track_width
        span_bp = max(1, _feature_span_bp(feat, seq_len))
        start_deg = (feat.start / seq_len) * 360.0
        span_deg = (span_bp / seq_len) * 360.0
        end_deg = (start_deg + span_deg) % 360.0
        color = preset.palette.color_for(feat.type, feat.color)
        d, mid = _circular_arc_arrow_path(cx, cy, r_in, r_out, start_deg, span_deg, feat.strand)

        circular_arcs.append(
            CircularArcFeature(
                id=f"arc_{feat.id}",
                feature_id=feat.id,
                label=feat.label or feat.id,
                feature_type=feat.type,
                start_bp=feat.start,
                end_bp=feat.end,
                strand=feat.strand,
                wraps_origin=feat.start > feat.end,
                start_angle_deg=round(start_deg, 3),
                end_angle_deg=round(end_deg, 3),
                inner_radius=round(r_in, 2),
                outer_radius=round(r_out, 2),
                lane=lane,
                color=color,
                stroke=preset.canvas.axis_stroke,
                arrow_path_d=d,
                midpoint=mid,
            )
        )
        if show_labels:
            mid_angle = (start_deg + min(359.8, max(0.8, span_deg)) / 2.0) % 360.0
            anchor = _polar_point(cx, cy, r_out, mid_angle)
            item = _CalloutItem(
                item_id=f"lbl_feat_{feat.id}",
                source_id=feat.id,
                kind="feature",
                text=feat.label or feat.id,
                angle_deg=mid_angle,
                anchor=anchor,
                color=preset.canvas.text_primary,
                font_size=preset.typography.label_size,
            )
            if mid_angle < 180.0:
                right_items.append(item)
            else:
                left_items.append(item)

    # Enzyme callouts
    enzyme_callouts: list[EnzymeCallout] = []
    for idx, (enz_name, cut_bp, cut_cnt) in enumerate(enzyme_hits):
        ang = (cut_bp / seq_len) * 360.0
        anchor_in = _polar_point(cx, cy, r_bb - 3.0, ang)
        anchor_out = _polar_point(cx, cy, r_outer_ring, ang)
        lbl_id = f"lbl_enz_{idx}_{enz_name}"
        enzyme_callouts.append(
            EnzymeCallout(
                id=f"enz_{idx}_{enz_name}",
                enzyme=enz_name,
                cut_bp=cut_bp,
                cut_count=cut_cnt,
                is_unique=(cut_cnt == 1),
                angle_deg=round(ang, 3),
                anchor=anchor_out,
                tick_end=anchor_in,
                label_id=lbl_id,
            )
        )
        if show_labels:
            suffix = f" ({cut_bp + 1})" if cut_cnt > 1 else f" ({cut_bp + 1})*"
            item = _CalloutItem(
                item_id=lbl_id,
                source_id=f"enz_{idx}_{enz_name}",
                kind="enzyme",
                text=f"{enz_name}{suffix}",
                angle_deg=ang,
                anchor=anchor_out,
                color=preset.palette.enzyme,
                font_size=max(7.5, preset.typography.label_size - 0.5),
            )
            if ang < 180.0:
                right_items.append(item)
            else:
                left_items.append(item)

    # Primers
    primer_arrows: list[PrimerArrow] = []
    for p_idx, primer in enumerate(sorted(primers, key=lambda p: (p.start, p.end, p.id))):
        span_bp = (
            (primer.end - primer.start)
            if primer.start <= primer.end
            else (seq_len - primer.start + primer.end)
        )
        start_deg = (primer.start / seq_len) * 360.0
        span_deg = max(1.0, (span_bp / seq_len) * 360.0)
        d, _ = _circular_arc_arrow_path(
            cx, cy, r_primer_ring - 3.0, r_primer_ring + 3.0, start_deg, span_deg, primer.strand
        )
        lbl_id = f"lbl_primer_{p_idx}_{primer.id}"
        primer_arrows.append(
            PrimerArrow(
                id=f"prm_{p_idx}_{primer.id}",
                primer_id=primer.id,
                name=primer.name,
                start_bp=primer.start,
                end_bp=primer.end,
                strand=primer.strand,
                tm=primer.tm,
                tail_len=primer.tail_len,
                color=preset.palette.primer,
                path_d=d,
                label_id=lbl_id,
            )
        )
        if show_labels:
            mid_angle = (start_deg + span_deg / 2.0) % 360.0
            anchor = _polar_point(cx, cy, r_primer_ring + 3.0, mid_angle)
            item = _CalloutItem(
                item_id=lbl_id,
                source_id=primer.id,
                kind="primer",
                text=primer.name or primer.id,
                angle_deg=mid_angle,
                anchor=anchor,
                color=preset.palette.primer,
                font_size=max(7.5, preset.typography.label_size - 0.5),
            )
            if mid_angle < 180.0:
                right_items.append(item)
            else:
                left_items.append(item)

    # Sort hemispheres strictly top-to-bottom (`anchor.y`)
    right_items.sort(key=lambda it: (it.anchor.y, it.angle_deg, it.item_id))
    left_items.sort(key=lambda it: (it.anchor.y, -it.angle_deg, it.item_id))

    y_min = header_bottom_y
    y_max = desired_h - preset.canvas.padding
    r_labels, r_leaders = _place_hemisphere_stack(
        right_items,
        side="right",
        cx=cx,
        cy=cy,
        callout_radius=r_callout,
        ring_outer_radius=r_outer_ring,
        y_min=y_min,
        y_max=y_max,
        preset=preset,
    )
    l_labels, l_leaders = _place_hemisphere_stack(
        left_items,
        side="left",
        cx=cx,
        cy=cy,
        callout_radius=r_callout,
        ring_outer_radius=r_outer_ring,
        y_min=y_min,
        y_max=y_max,
        preset=preset,
    )

    # Inner coordinate ticks and center label
    all_labels: list[PlacedLabel] = list(header_labels)
    ticks: list[TickMark] = []
    center_text = f"{record.name or record.id or 'Construct'} ({record.current.length:,} bp)"
    c_w, c_h = estimate_text_dimensions(
        center_text,
        preset.typography.subtitle_size,
        preset.solver.char_width_factor,
        preset.solver.label_padding_x,
        preset.solver.label_padding_y,
    )
    all_labels.append(
        PlacedLabel(
            id="lbl_center_summary",
            text=center_text,
            kind="center",
            x=round(cx - c_w / 2.0, 2),
            y=round(cy - c_h / 2.0, 2),
            width=c_w,
            height=c_h,
            anchor_x=cx,
            anchor_y=cy,
            text_anchor="middle",
            font_size=preset.typography.subtitle_size,
            font_family=preset.typography.font_family,
            font_weight="bold",
            color=preset.canvas.text_primary,
            hemisphere="center",
        )
    )

    if show_ticks and seq_len > 0:
        tick_count = 8 if r_bb >= 160.0 else 4
        step = max(1, seq_len // tick_count)
        step = max(1, int(round(step / 100.0)) * 100) if seq_len >= 800 else step
        r_tick_in = r_bb - circ.tick_length
        r_tick_lbl = r_tick_in - 16.0
        for pos in range(0, seq_len, step):
            if seq_len - pos < step * 0.45 and pos > 0:
                continue
            ang = (pos / seq_len) * 360.0
            p1 = _polar_point(cx, cy, r_bb, ang)
            p2 = _polar_point(cx, cy, r_tick_in, ang)
            tick_txt = f"{pos:,}"
            ticks.append(
                TickMark(
                    position_bp=pos,
                    label=tick_txt,
                    x1=p1.x,
                    y1=p1.y,
                    x2=p2.x,
                    y2=p2.y,
                    angle_deg=round(ang, 2),
                    is_major=True,
                )
            )
            if show_labels and r_tick_lbl > 55.0:
                pt_lbl = _polar_point(cx, cy, r_tick_lbl, ang)
                tw, th = estimate_text_dimensions(
                    tick_txt,
                    preset.typography.tick_size,
                    preset.solver.char_width_factor,
                    2.0,
                    1.5,
                )
                lbl_candidate = PlacedLabel(
                    id=f"lbl_tick_{pos}",
                    text=tick_txt,
                    kind="tick",
                    x=round(pt_lbl.x - tw / 2.0, 2),
                    y=round(pt_lbl.y - th / 2.0, 2),
                    width=tw,
                    height=th,
                    anchor_x=pt_lbl.x,
                    anchor_y=pt_lbl.y,
                    text_anchor="middle",
                    font_size=preset.typography.tick_size,
                    font_family=preset.typography.font_family,
                    color=preset.canvas.text_secondary,
                    hemisphere="center",
                )
                # Skip tick label if it sits directly over center summary
                if not aabb_intersects(lbl_candidate, all_labels[-1], min_gap=4.0):
                    all_labels.append(lbl_candidate)

    all_labels.extend(r_labels)
    all_labels.extend(l_labels)
    all_leaders = r_leaders + l_leaders

    # If left hemisphere pushed min_x < padding, translate whole circular diagram right cleanly
    min_lbl_x = min((lbl.x for lbl in all_labels), default=preset.canvas.padding)
    shift_x = round(preset.canvas.padding - min_lbl_x, 2) if min_lbl_x < preset.canvas.padding else 0.0
    if shift_x > 0.0:
        cx = round(cx + shift_x, 2)
        all_labels = [_shift_label(lbl, shift_x, 0.0) for lbl in all_labels]
        # Re-center header title/subtitle onto expanded width later
        tracks = [t.model_copy(update={"cx": round(t.cx + shift_x, 2)}) for t in tracks]
        ticks = [
            t.model_copy(
                update={
                    "x1": round(t.x1 + shift_x, 2),
                    "x2": round(t.x2 + shift_x, 2),
                }
            )
            for t in ticks
        ]
        circular_arcs = []
        for arc in sorted(features, key=lambda f: (f.start, f.end, f.id)):
            lane = lane_map.get(arc.id, 0)
            r_in = r_feat_base + lane * (circ.feature_track_width + circ.feature_track_gap)
            r_out = r_in + circ.feature_track_width
            span_bp = max(1, _feature_span_bp(arc, seq_len))
            start_deg = (arc.start / seq_len) * 360.0
            span_deg = (span_bp / seq_len) * 360.0
            end_deg = (start_deg + span_deg) % 360.0
            d, mid = _circular_arc_arrow_path(cx, cy, r_in, r_out, start_deg, span_deg, arc.strand)
            circular_arcs.append(
                CircularArcFeature(
                    id=f"arc_{arc.id}",
                    feature_id=arc.id,
                    label=arc.label or arc.id,
                    feature_type=arc.type,
                    start_bp=arc.start,
                    end_bp=arc.end,
                    strand=arc.strand,
                    wraps_origin=arc.start > arc.end,
                    start_angle_deg=round(start_deg, 3),
                    end_angle_deg=round(end_deg, 3),
                    inner_radius=round(r_in, 2),
                    outer_radius=round(r_out, 2),
                    lane=lane,
                    color=preset.palette.color_for(arc.type, arc.color),
                    stroke=preset.canvas.axis_stroke,
                    arrow_path_d=d,
                    midpoint=mid,
                )
            )
        primer_arrows = [
            pa.model_copy(
                update={
                    "path_d": _circular_arc_arrow_path(
                        cx,
                        cy,
                        r_primer_ring - 3.0,
                        r_primer_ring + 3.0,
                        (pa.start_bp / seq_len) * 360.0,
                        max(
                            1.0,
                            (
                                (pa.end_bp - pa.start_bp)
                                if pa.start_bp <= pa.end_bp
                                else (seq_len - pa.start_bp + pa.end_bp)
                            )
                            / seq_len
                            * 360.0,
                        ),
                        pa.strand,
                    )[0]
                }
            )
            for pa in primer_arrows
        ]
        enzyme_callouts = [
            ec.model_copy(
                update={
                    "anchor": Point2D(x=round(ec.anchor.x + shift_x, 2), y=ec.anchor.y),
                    "tick_end": (
                        Point2D(x=round(ec.tick_end.x + shift_x, 2), y=ec.tick_end.y)
                        if ec.tick_end is not None
                        else None
                    ),
                }
            )
            for ec in enzyme_callouts
        ]
        all_leaders = [
            ldr.model_copy(
                update={
                    "points": [
                        Point2D(x=round(pt.x + shift_x, 2), y=pt.y) for pt in ldr.points
                    ]
                }
            )
            for ldr in all_leaders
        ]

    prelim_w = max(base_w, max((lbl.x + lbl.width for lbl in all_labels), default=base_w) + preset.canvas.padding)
    prelim_h = max(desired_h, max((lbl.y + lbl.height for lbl in all_labels), default=desired_h) + preset.canvas.padding)

    # Center title/subtitle nicely over final preliminary width before collision verification
    for idx, lbl in enumerate(all_labels):
        if lbl.kind in {"title", "subtitle"}:
            new_x = round(prelim_w / 2.0 - lbl.width / 2.0, 2)
            all_labels[idx] = lbl.model_copy(update={"x": new_x, "anchor_x": round(prelim_w / 2.0, 2)})

    resolved_labels, resolved_leaders, final_w, final_h, diagnostics = verify_and_resolve_aabb_collisions(
        all_labels,
        leaders=all_leaders,
        canvas_width=prelim_w,
        canvas_height=prelim_h,
        padding=preset.canvas.padding,
        min_gap=preset.solver.min_slot_gap,
        max_iterations=preset.solver.max_iterations,
        allow_expansion=preset.solver.allow_canvas_expansion,
        ring_center=Point2D(x=cx, y=cy),
        ring_clear_radius=r_outer_ring + 8.0,
    )
    if shift_x > 0.0:
        diagnostics = diagnostics.model_copy(update={"canvas_expanded": True})

    return FigureSceneGraph(
        view_mode="circular",
        preset=preset.name,
        width=round(final_w, 2),
        height=round(final_h, 2),
        background=preset.canvas.background,
        title=fig_title,
        subtitle=fig_sub,
        sequence_id=record.id,
        sequence_length=record.current.length,
        topology=record.topology,
        center_x=cx,
        center_y=cy,
        tracks=tracks,
        circular_arcs=circular_arcs,
        ticks=ticks,
        enzyme_callouts=enzyme_callouts,
        primer_arrows=primer_arrows,
        leaders=resolved_leaders,
        labels=resolved_labels,
        layout_diagnostics=diagnostics,
    )


def _linear_arrow_polygon(
    x: float, y: float, w: float, h: float, strand: int
) -> list[Point2D]:
    w = max(4.0, w)
    head = min(10.0, w * 0.45)
    ymid = y + h / 2.0
    if strand >= 0:
        return [
            Point2D(x=round(x, 2), y=round(y, 2)),
            Point2D(x=round(x + w - head, 2), y=round(y, 2)),
            Point2D(x=round(x + w, 2), y=round(ymid, 2)),
            Point2D(x=round(x + w - head, 2), y=round(y + h, 2)),
            Point2D(x=round(x, 2), y=round(y + h, 2)),
        ]
    return [
        Point2D(x=round(x, 2), y=round(ymid, 2)),
        Point2D(x=round(x + head, 2), y=round(y, 2)),
        Point2D(x=round(x + w, 2), y=round(y, 2)),
        Point2D(x=round(x + w, 2), y=round(y + h, 2)),
        Point2D(x=round(x + head, 2), y=round(y + h, 2)),
    ]


def solve_linear_layout(
    record: SequenceRecord,
    preset: FigurePreset,
    *,
    title: str | None = None,
    subtitle: str | None = None,
    enzymes: Sequence[str] = (),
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
) -> FigureSceneGraph:
    """Solve deterministic collision-free linear construct map with swimlane interval coloring."""
    seq_len = max(1, record.current.length)
    win_start = max(0, seq_start or 0)
    win_end = min(seq_len, seq_end) if seq_end is not None else seq_len
    if win_end <= win_start:
        win_start, win_end = 0, seq_len
    span_bp = max(1, win_end - win_start)

    fig_title = title or record.name or record.id or "Linear Sequence Map"
    fig_sub = (
        subtitle
        if subtitle is not None
        else f"{win_start + 1:,}..{win_end:,} bp (total {record.current.length:,} bp) · {record.topology}"
    )

    all_labels, cursor_y, cur_w = _build_header_labels(
        fig_title, fig_sub, preset.canvas.width, preset
    )
    pad = preset.canvas.padding
    map_left = pad + 18.0
    map_right = cur_w - pad - 18.0
    map_w = max(200.0, map_right - map_left)

    def _bp_to_x(bp: int) -> float:
        return round(map_left + ((bp - win_start) / span_bp) * map_w, 2)

    leaders: list[LeaderPolyline] = []
    solver = preset.solver
    lin = preset.linear

    # 1. Enzyme swimlanes above ruler
    enzyme_hits = (
        scan_restriction_sites(
            record,
            enzymes=enzymes,
            workspace_root=workspace_root,
            unique_only=unique_cutters_only,
            max_enzymes=max_enzymes,
        )
        if show_enzymes
        else []
    )
    filtered_enzymes = [h for h in enzyme_hits if win_start <= h[1] < win_end]
    enzyme_callouts: list[EnzymeCallout] = []
    enz_items: list[tuple[str, float, float, int, str, int, int]] = []
    for idx, (ename, cut_bp, cut_cnt) in enumerate(filtered_enzymes):
        ex = _bp_to_x(cut_bp)
        suffix = f" ({cut_bp + 1})" if cut_cnt > 1 else f" ({cut_bp + 1})*"
        txt = f"{ename}{suffix}"
        lw, lh = estimate_text_dimensions(
            txt,
            max(7.5, preset.typography.label_size - 0.5),
            solver.char_width_factor,
            solver.label_padding_x,
            solver.label_padding_y,
        )
        lx = min(max(pad, ex - lw / 2.0), cur_w - pad - lw)
        enz_items.append((f"lbl_enz_{idx}_{ename}", lx, lx + lw, cut_bp, txt, cut_cnt, idx))

    enz_lanes, num_enz_lanes = assign_linear_lanes(
        [(it[0], it[1], it[2]) for it in enz_items],
        gap=solver.min_slot_gap * 1.5,
    )
    enz_row_h = lin.enzyme_row_height + solver.min_slot_gap
    enz_area_top = cursor_y
    if enz_items and show_labels:
        cursor_y += num_enz_lanes * enz_row_h + 10.0

    # 2. Ruler track
    ruler_y = round(cursor_y + 16.0, 2)
    tracks: list[TrackRing] = [
        TrackRing(
            id="trk_linear_ruler",
            name="Sequence Backbone",
            kind="ruler",
            x=map_left,
            y=ruler_y,
            width=map_w,
            height=2.0,
            stroke=preset.canvas.axis_stroke,
            stroke_width=2.0,
        )
    ]

    for lbl_id, lx, _lx2, cut_bp, txt, cut_cnt, idx in enz_items:
        ex = _bp_to_x(cut_bp)
        anchor = Point2D(x=ex, y=ruler_y)
        tick_end = Point2D(x=ex, y=round(ruler_y - 8.0, 2))
        enzyme_callouts.append(
            EnzymeCallout(
                id=f"enz_{idx}_{txt}",
                enzyme=txt.split(" ")[0],
                cut_bp=cut_bp,
                cut_count=cut_cnt,
                is_unique=(cut_cnt == 1),
                anchor=anchor,
                tick_end=tick_end,
                label_id=lbl_id,
            )
        )
        if show_labels:
            lane_idx = enz_lanes[lbl_id]
            lw, lh = estimate_text_dimensions(
                txt,
                max(7.5, preset.typography.label_size - 0.5),
                solver.char_width_factor,
                solver.label_padding_x,
                solver.label_padding_y,
            )
            ly = round(enz_area_top + (num_enz_lanes - 1 - lane_idx) * enz_row_h, 2)
            all_labels.append(
                PlacedLabel(
                    id=lbl_id,
                    text=txt,
                    kind="enzyme",
                    x=round(lx, 2),
                    y=ly,
                    width=lw,
                    height=lh,
                    anchor_x=round(lx + lw / 2.0, 2),
                    anchor_y=round(ly + lh / 2.0, 2),
                    text_anchor="middle",
                    font_size=max(7.5, preset.typography.label_size - 0.5),
                    font_family=preset.typography.font_family,
                    color=preset.palette.enzyme,
                    target_x=ex,
                    target_y=ruler_y,
                    hemisphere="top",
                )
            )
            leaders.append(
                LeaderPolyline(
                    id=f"ldr_{lbl_id}",
                    points=[
                        anchor,
                        Point2D(x=ex, y=round(ly + lh, 2)),
                        Point2D(x=round(lx + lw / 2.0, 2), y=round(ly + lh, 2)),
                    ],
                    stroke=preset.canvas.leader_stroke,
                    stroke_width=preset.canvas.leader_width,
                    dashed=True,
                    label_id=lbl_id,
                )
            )

    # Ticks along ruler
    ticks: list[TickMark] = []
    if show_ticks and span_bp > 0:
        num_ticks = 8
        step = max(1, span_bp // num_ticks)
        if span_bp >= 800:
            step = max(100, int(round(step / 100.0)) * 100)
        tick_positions = list(range(win_start, win_end + 1, step))
        if tick_positions and win_end - tick_positions[-1] > step * 0.4:
            tick_positions.append(win_end)
        last_tick_right = -1e9
        for pos in tick_positions:
            tx = _bp_to_x(pos)
            tick_txt = f"{pos:,}"
            ticks.append(
                TickMark(
                    position_bp=pos,
                    label=tick_txt,
                    x1=tx,
                    y1=round(ruler_y - 4.0, 2),
                    x2=tx,
                    y2=round(ruler_y + 6.0, 2),
                    is_major=True,
                )
            )
            if show_labels:
                tw, th = estimate_text_dimensions(
                    tick_txt, preset.typography.tick_size, solver.char_width_factor, 2.0, 1.0
                )
                lx = round(min(max(pad, tx - tw / 2.0), cur_w - pad - tw), 2)
                if lx >= last_tick_right + 8.0:
                    ly = round(ruler_y + 8.0, 2)
                    all_labels.append(
                        PlacedLabel(
                            id=f"lbl_tick_{pos}",
                            text=tick_txt,
                            kind="tick",
                            x=lx,
                            y=ly,
                            width=tw,
                            height=th,
                            anchor_x=round(lx + tw / 2.0, 2),
                            anchor_y=round(ly + th / 2.0, 2),
                            text_anchor="middle",
                            font_size=preset.typography.tick_size,
                            font_family=preset.typography.font_family,
                            color=preset.canvas.text_secondary,
                            hemisphere="center",
                        )
                    )
                    last_tick_right = lx + tw

    cursor_y = ruler_y + 28.0

    # 3. Feature arrow swimlanes (split origin-wrapping features cleanly)
    features = list(record.current.features) if show_features else []
    feat_segments: list[tuple[str, Feature, int, int, bool]] = []
    for feat in sorted(features, key=lambda f: (f.start, f.end, f.id)):
        if feat.start <= feat.end:
            s = max(win_start, feat.start)
            e = min(win_end, feat.end)
            if s < e or (feat.start == feat.end and win_start <= feat.start <= win_end):
                feat_segments.append((feat.id, feat, s, max(s + 1, e), True))
        else:
            # Origin-wrapping circular feature rendered as 2 segments on linear axis
            s1, e1 = max(win_start, feat.start), min(win_end, seq_len)
            s2, e2 = max(win_start, 0), min(win_end, feat.end)
            seg1_len = max(0, e1 - s1)
            seg2_len = max(0, e2 - s2)
            label_first = seg1_len >= seg2_len
            if seg1_len > 0:
                feat_segments.append((f"{feat.id}__tail", feat, s1, e1, label_first))
            if seg2_len > 0:
                feat_segments.append((f"{feat.id}__head", feat, s2, e2, not label_first))

    arrow_intervals: list[tuple[str, float, float]] = []
    for seg_id, _f, s, e, _lbl in feat_segments:
        x0 = _bp_to_x(s)
        x1 = max(x0 + 5.0, _bp_to_x(e))
        arrow_intervals.append((seg_id, x0, x1))

    feat_lane_map, num_feat_lanes = assign_linear_lanes(arrow_intervals, gap=4.0)
    feat_area_top = cursor_y
    linear_arrows: list[LinearArrowFeature] = []
    feat_lbl_intervals: list[tuple[str, float, float]] = []
    feat_lbl_meta: dict[str, tuple[Feature, float, float, float, float, str]] = {}

    for seg_id, feat, s, e, emit_lbl in feat_segments:
        lane_idx = feat_lane_map[seg_id]
        x0 = _bp_to_x(s)
        x1 = max(x0 + 5.0, _bp_to_x(e))
        w = round(x1 - x0, 2)
        h = lin.track_height
        y = round(feat_area_top + lane_idx * (h + lin.track_gap), 2)
        color = preset.palette.color_for(feat.type, feat.color)
        poly = _linear_arrow_polygon(x0, y, w, h, feat.strand)
        linear_arrows.append(
            LinearArrowFeature(
                id=f"lin_{seg_id}",
                feature_id=feat.id,
                label=feat.label or feat.id,
                feature_type=feat.type,
                start_bp=s,
                end_bp=e,
                strand=feat.strand,
                lane=lane_idx,
                x=x0,
                y=y,
                width=w,
                height=h,
                color=color,
                stroke=preset.canvas.axis_stroke,
                polygon_points=poly,
            )
        )
        if show_labels and emit_lbl:
            txt = feat.label or feat.id
            lw, lh = estimate_text_dimensions(
                txt,
                preset.typography.label_size,
                solver.char_width_factor,
                solver.label_padding_x,
                solver.label_padding_y,
            )
            mid_x = (x0 + x1) / 2.0
            lx = round(min(max(pad, mid_x - lw / 2.0), cur_w - pad - lw), 2)
            lbl_id = f"lbl_feat_{feat.id}"
            feat_lbl_intervals.append((lbl_id, lx, lx + lw))
            feat_lbl_meta[lbl_id] = (feat, mid_x, y + h, lw, lh, txt)

    cursor_y = feat_area_top + num_feat_lanes * (lin.track_height + lin.track_gap) + 12.0

    # 4. Feature label swimlanes below feature arrows
    if show_labels and feat_lbl_intervals:
        lbl_lanes, num_lbl_lanes = assign_linear_lanes(
            feat_lbl_intervals, gap=solver.min_slot_gap * 1.5
        )
        lbl_row_h = lin.lane_height + solver.min_slot_gap
        lbl_area_top = cursor_y
        for lbl_id, lx0, _lx1 in feat_lbl_intervals:
            feat, target_x, target_y, lw, lh, txt = feat_lbl_meta[lbl_id]
            r_idx = lbl_lanes[lbl_id]
            ly = round(lbl_area_top + r_idx * lbl_row_h, 2)
            all_labels.append(
                PlacedLabel(
                    id=lbl_id,
                    text=txt,
                    kind="feature",
                    x=lx0,
                    y=ly,
                    width=lw,
                    height=lh,
                    anchor_x=round(lx0 + lw / 2.0, 2),
                    anchor_y=round(ly + lh / 2.0, 2),
                    text_anchor="middle",
                    font_size=preset.typography.label_size,
                    font_family=preset.typography.font_family,
                    color=preset.canvas.text_primary,
                    target_x=round(target_x, 2),
                    target_y=round(target_y, 2),
                    hemisphere="bottom",
                    source_id=feat.id,
                )
            )
            leaders.append(
                LeaderPolyline(
                    id=f"ldr_{lbl_id}",
                    points=[
                        Point2D(x=round(target_x, 2), y=round(target_y, 2)),
                        Point2D(x=round(target_x, 2), y=ly),
                        Point2D(x=round(lx0 + lw / 2.0, 2), y=ly),
                    ],
                    stroke=preset.canvas.leader_stroke,
                    stroke_width=preset.canvas.leader_width,
                    label_id=lbl_id,
                )
            )
        cursor_y = lbl_area_top + num_lbl_lanes * lbl_row_h + 12.0

    # 5. Primer arrows + swimlane labels
    primer_arrows: list[PrimerArrow] = []
    if show_primers:
        prim_items: list[tuple[Primer, int, int]] = []
        for primer in sorted(record.current.primers, key=lambda p: (p.start, p.end, p.id)):
            if primer.start == primer.end:
                continue
            s = max(win_start, primer.start)
            e = min(win_end, primer.end if primer.end > primer.start else seq_len)
            if s < e:
                prim_items.append((primer, s, e))
        if prim_items:
            p_intervals = [
                (p.id, _bp_to_x(s), max(_bp_to_x(s) + 6.0, _bp_to_x(e)))
                for p, s, e in prim_items
            ]
            p_lanes, num_p_lanes = assign_linear_lanes(p_intervals, gap=solver.min_slot_gap * 2.0)
            p_top = cursor_y
            for idx, (primer, s, e) in enumerate(prim_items):
                lane_idx = p_lanes[primer.id]
                px0 = _bp_to_x(s)
                px1 = max(px0 + 6.0, _bp_to_x(e))
                py = round(p_top + lane_idx * (lin.primer_height + lin.lane_height + 6.0), 2)
                pts = _linear_arrow_polygon(px0, py, px1 - px0, lin.primer_height, primer.strand)
                lbl_id = f"lbl_primer_{idx}_{primer.id}"
                primer_arrows.append(
                    PrimerArrow(
                        id=f"prm_{idx}_{primer.id}",
                        primer_id=primer.id,
                        name=primer.name,
                        start_bp=s,
                        end_bp=e,
                        strand=primer.strand,
                        tm=primer.tm,
                        tail_len=primer.tail_len,
                        color=preset.palette.primer,
                        points=pts,
                        label_id=lbl_id if show_labels else None,
                    )
                )
                if show_labels:
                    ptxt = primer.name or primer.id
                    pw, ph = estimate_text_dimensions(
                        ptxt,
                        max(7.5, preset.typography.label_size - 0.5),
                        solver.char_width_factor,
                        solver.label_padding_x,
                        solver.label_padding_y,
                    )
                    plx = round(min(max(pad, (px0 + px1) / 2.0 - pw / 2.0), cur_w - pad - pw), 2)
                    ply = round(py + lin.primer_height + 3.0, 2)
                    all_labels.append(
                        PlacedLabel(
                            id=lbl_id,
                            text=ptxt,
                            kind="primer",
                            x=plx,
                            y=ply,
                            width=pw,
                            height=ph,
                            anchor_x=round(plx + pw / 2.0, 2),
                            anchor_y=round(ply + ph / 2.0, 2),
                            text_anchor="middle",
                            font_size=max(7.5, preset.typography.label_size - 0.5),
                            font_family=preset.typography.font_family,
                            color=preset.palette.primer,
                            target_x=round((px0 + px1) / 2.0, 2),
                            target_y=round(py + lin.primer_height, 2),
                            hemisphere="bottom",
                        )
                    )
            cursor_y = p_top + num_p_lanes * (lin.primer_height + lin.lane_height + 6.0) + 10.0

    prelim_h = max(preset.canvas.height, cursor_y + pad)
    resolved_labels, resolved_leaders, final_w, final_h, diagnostics = verify_and_resolve_aabb_collisions(
        all_labels,
        leaders=leaders,
        canvas_width=cur_w,
        canvas_height=prelim_h,
        padding=pad,
        min_gap=solver.min_slot_gap,
        max_iterations=solver.max_iterations,
        allow_expansion=solver.allow_canvas_expansion,
    )
    return FigureSceneGraph(
        view_mode="linear",
        preset=preset.name,
        width=round(final_w, 2),
        height=round(final_h, 2),
        background=preset.canvas.background,
        title=fig_title,
        subtitle=fig_sub,
        sequence_id=record.id,
        sequence_length=record.current.length,
        topology=record.topology,
        tracks=tracks,
        linear_arrows=linear_arrows,
        ticks=ticks,
        enzyme_callouts=enzyme_callouts,
        primer_arrows=primer_arrows,
        leaders=resolved_leaders,
        labels=resolved_labels,
        layout_diagnostics=diagnostics,
    )


def solve_sequence_layout(
    record: SequenceRecord,
    preset: FigurePreset,
    *,
    title: str | None = None,
    subtitle: str | None = None,
    enzymes: Sequence[str] = (),
    show_features: bool = True,
    show_enzymes: bool = True,
    show_primers: bool = True,
    show_labels: bool = True,
    unique_cutters_only: bool = False,
    max_enzymes: int = 24,
    seq_start: int | None = None,
    seq_end: int | None = None,
    workspace_root: Path | None = None,
) -> FigureSceneGraph:
    """Solve deterministic collision-free wrapped nucleotide/protein sequence view."""
    full_seq = record.sequence_str()
    seq_len = len(full_seq)
    seq_cfg = preset.sequence
    pad = preset.canvas.padding
    solver = preset.solver

    win_start = max(0, seq_start or 0)
    max_bp_window = seq_cfg.bases_per_row * seq_cfg.max_rows
    win_end = min(seq_len, seq_end) if seq_end is not None else min(seq_len, win_start + max_bp_window)
    if win_end <= win_start and seq_len > 0:
        win_start = 0
        win_end = min(seq_len, max_bp_window)

    sub_seq = full_seq[win_start:win_end]
    is_double_strand = record.molecule != "PROTEIN"
    comp_seq = reverse_complement(sub_seq, record.molecule)[::-1] if (is_double_strand and sub_seq) else ""

    fig_title = title or record.name or record.id or "Sequence View"
    if subtitle is not None:
        fig_sub = subtitle
    elif win_end < seq_len or win_start > 0:
        fig_sub = f"Showing bases {win_start + 1:,}..{win_end:,} of {seq_len:,} bp · {record.topology}"
    else:
        fig_sub = f"{seq_len:,} bp · {record.topology} · {record.molecule}"

    # Determine bases per row fitting cleanly inside canvas width
    coord_col_w = 64.0
    avail_seq_w = max(240.0, preset.canvas.width - 2.0 * pad - coord_col_w)
    bp_per_row = max(20, min(seq_cfg.bases_per_row, int(avail_seq_w // seq_cfg.char_width)))
    req_w = max(preset.canvas.width, pad * 2.0 + coord_col_w + bp_per_row * seq_cfg.char_width)

    all_labels, cursor_y, cur_w = _build_header_labels(fig_title, fig_sub, req_w, preset)
    seq_x = round(pad + coord_col_w, 2)

    enzyme_hits = (
        scan_restriction_sites(
            record,
            enzymes=enzymes,
            workspace_root=workspace_root,
            unique_only=unique_cutters_only,
            max_enzymes=max_enzymes,
        )
        if show_enzymes
        else []
    )

    sequence_rows: list[SequenceRow] = []
    all_enzymes: list[EnzymeCallout] = []
    all_primers: list[PrimerArrow] = []

    if seq_len == 0:
        empty_w, empty_h = estimate_text_dimensions(
            "(empty sequence)", preset.typography.label_size, solver.char_width_factor, 4.0, 2.0
        )
        all_labels.append(
            PlacedLabel(
                id="lbl_empty_seq",
                text="(empty sequence)",
                kind="sequence_ruler",
                x=seq_x,
                y=cursor_y,
                width=empty_w,
                height=empty_h,
                anchor_x=seq_x,
                anchor_y=round(cursor_y + empty_h / 2.0, 2),
                font_size=preset.typography.label_size,
                font_family=preset.typography.font_family,
                color=preset.canvas.text_secondary,
            )
        )
        cursor_y += empty_h + pad
    else:
        num_rows = math.ceil(len(sub_seq) / bp_per_row)
        for r_idx in range(num_rows):
            r_start = win_start + r_idx * bp_per_row
            r_end = min(win_end, r_start + bp_per_row)
            s_slice = sub_seq[r_start - win_start : r_end - win_start]
            c_slice = comp_seq[r_start - win_start : r_end - win_start] if comp_seq else ""
            row_w = round(len(s_slice) * seq_cfg.char_width, 2)

            # Collect overlapping features, enzymes, primers on [r_start, r_end)
            row_feats: list[tuple[Feature, int, int, bool]] = []
            if show_features:
                for feat in sorted(record.current.features, key=lambda f: (f.start, f.end, f.id)):
                    segs = (
                        [(feat.start, feat.end)]
                        if feat.start <= feat.end
                        else [(feat.start, seq_len), (0, feat.end)]
                    )
                    for seg_s, seg_e in segs:
                        ov_s = max(r_start, seg_s)
                        ov_e = min(r_end, seg_e)
                        if ov_s < ov_e:
                            is_first = ov_s == max(win_start, seg_s)
                            row_feats.append((feat, ov_s, ov_e, is_first))

            row_enz = [h for h in enzyme_hits if r_start <= h[1] < r_end]
            row_primers: list[tuple[Primer, int, int]] = []
            if show_primers:
                for prm in sorted(record.current.primers, key=lambda p: (p.start, p.end, p.id)):
                    if prm.start == prm.end:
                        continue
                    p_end = prm.end if prm.end > prm.start else seq_len
                    ov_s = max(r_start, prm.start)
                    ov_e = min(r_end, p_end)
                    if ov_s < ov_e:
                        row_primers.append((prm, ov_s, ov_e))

            # Assign interval-colored label swimlanes above the sequence bases
            row_lbl_specs: list[tuple[str, float, float, str, str, str]] = []
            if show_labels:
                for f_idx, (feat, ov_s, _ov_e, is_first) in enumerate(row_feats):
                    if not is_first:
                        continue
                    txt = feat.label or feat.id
                    lw, lh = estimate_text_dimensions(
                        txt,
                        max(7.5, preset.typography.label_size - 1.0),
                        solver.char_width_factor,
                        3.0,
                        1.5,
                    )
                    lx = min(
                        max(seq_x, seq_x + (ov_s - r_start) * seq_cfg.char_width),
                        cur_w - pad - lw,
                    )
                    row_lbl_specs.append(
                        (
                            f"lbl_seq_f_{r_idx}_{f_idx}_{feat.id}",
                            lx,
                            lx + lw,
                            txt,
                            "feature",
                            preset.palette.color_for(feat.type, feat.color),
                        )
                    )
                for e_idx, (ename, cut_bp, cut_cnt) in enumerate(row_enz):
                    txt = f"{ename}{'*' if cut_cnt == 1 else ''}"
                    lw, lh = estimate_text_dimensions(
                        txt,
                        max(7.5, preset.typography.label_size - 1.0),
                        solver.char_width_factor,
                        3.0,
                        1.5,
                    )
                    ex = seq_x + (cut_bp - r_start) * seq_cfg.char_width
                    lx = min(max(seq_x, ex - lw / 2.0), cur_w - pad - lw)
                    row_lbl_specs.append(
                        (
                            f"lbl_seq_e_{r_idx}_{e_idx}_{ename}",
                            lx,
                            lx + lw,
                            txt,
                            "enzyme",
                            preset.palette.enzyme,
                        )
                    )
                for p_idx, (prm, ov_s, _ov_e) in enumerate(row_primers):
                    txt = prm.name or prm.id
                    lw, lh = estimate_text_dimensions(
                        txt,
                        max(7.5, preset.typography.label_size - 1.0),
                        solver.char_width_factor,
                        3.0,
                        1.5,
                    )
                    lx = min(
                        max(seq_x, seq_x + (ov_s - r_start) * seq_cfg.char_width),
                        cur_w - pad - lw,
                    )
                    row_lbl_specs.append(
                        (
                            f"lbl_seq_p_{r_idx}_{p_idx}_{prm.id}",
                            lx,
                            lx + lw,
                            txt,
                            "primer",
                            preset.palette.primer,
                        )
                    )

            lbl_lanes_map, num_lbl_lanes = (
                assign_linear_lanes(
                    [(sp[0], sp[1], sp[2]) for sp in row_lbl_specs],
                    gap=solver.min_slot_gap,
                )
                if row_lbl_specs
                else ({}, 0)
            )
            lbl_font = max(7.5, preset.typography.label_size - 1.0)
            lbl_row_h = lbl_font * 1.25 + 2.0 * 1.5 + solver.min_slot_gap
            for lid, lx0, lx1, txt, kind, color in row_lbl_specs:
                l_lane = lbl_lanes_map[lid]
                ly = round(cursor_y + l_lane * lbl_row_h, 2)
                lw = round(lx1 - lx0, 2)
                lh = round(lbl_font * 1.25 + 3.0, 2)
                all_labels.append(
                    PlacedLabel(
                        id=lid,
                        text=txt,
                        kind=kind,  # type: ignore[arg-type]
                        x=round(lx0, 2),
                        y=ly,
                        width=lw,
                        height=lh,
                        anchor_x=round(lx0 + 2.0, 2),
                        anchor_y=round(ly + lh / 2.0, 2),
                        text_anchor="start",
                        font_size=lbl_font,
                        font_family=preset.typography.font_family,
                        color=color,
                    )
                )

            if num_lbl_lanes > 0:
                cursor_y += num_lbl_lanes * lbl_row_h + 2.0

            # Row coordinate label on left margin
            coord_txt = f"{r_start + 1:,}"
            cw, ch = estimate_text_dimensions(
                coord_txt,
                preset.typography.tick_size,
                solver.char_width_factor,
                2.0,
                1.5,
                mono=True,
            )
            all_labels.append(
                PlacedLabel(
                    id=f"lbl_seq_coord_{r_idx}",
                    text=coord_txt,
                    kind="sequence_ruler",
                    x=round(max(pad, seq_x - cw - 8.0), 2),
                    y=round(cursor_y, 2),
                    width=cw,
                    height=ch,
                    anchor_x=round(seq_x - 8.0, 2),
                    anchor_y=round(cursor_y + ch / 2.0, 2),
                    text_anchor="end",
                    font_size=preset.typography.tick_size,
                    font_family=preset.typography.mono_font_family,
                    color=preset.canvas.text_secondary,
                )
            )

            seq_y = round(cursor_y, 2)
            row_feat_arrows: list[LinearArrowFeature] = []
            feat_bar_y = seq_y + (28.0 if is_double_strand else 16.0)
            feat_lanes_map, num_feat_bars = (
                assign_linear_lanes(
                    [
                        (
                            f"r{r_idx}_{f_idx}_{f.id}",
                            seq_x + (ov_s - r_start) * seq_cfg.char_width,
                            seq_x + (ov_e - r_start) * seq_cfg.char_width,
                        )
                        for f_idx, (f, ov_s, ov_e, _is_first) in enumerate(row_feats)
                    ],
                    gap=2.0,
                )
                if row_feats
                else ({}, 0)
            )
            for f_idx, (feat, ov_s, ov_e, _is_first) in enumerate(row_feats):
                key = f"r{r_idx}_{f_idx}_{feat.id}"
                flane = feat_lanes_map[key]
                fx0 = round(seq_x + (ov_s - r_start) * seq_cfg.char_width, 2)
                fw = round(max(4.0, (ov_e - ov_s) * seq_cfg.char_width), 2)
                fy = round(feat_bar_y + flane * (seq_cfg.annotation_track_height + 2.0), 2)
                fh = seq_cfg.annotation_track_height
                row_feat_arrows.append(
                    LinearArrowFeature(
                        id=f"seq_f_{r_idx}_{f_idx}_{feat.id}",
                        feature_id=feat.id,
                        label=feat.label or feat.id,
                        feature_type=feat.type,
                        start_bp=ov_s,
                        end_bp=ov_e,
                        strand=feat.strand,
                        lane=flane,
                        x=fx0,
                        y=fy,
                        width=fw,
                        height=fh,
                        color=preset.palette.color_for(feat.type, feat.color),
                        stroke=preset.canvas.axis_stroke,
                        polygon_points=_linear_arrow_polygon(fx0, fy, fw, fh, feat.strand),
                    )
                )

            row_enz_cuts: list[EnzymeCallout] = []
            for e_idx, (ename, cut_bp, cut_cnt) in enumerate(row_enz):
                ex = round(seq_x + (cut_bp - r_start) * seq_cfg.char_width, 2)
                ec = EnzymeCallout(
                    id=f"seq_enz_{r_idx}_{e_idx}_{ename}",
                    enzyme=ename,
                    cut_bp=cut_bp,
                    cut_count=cut_cnt,
                    is_unique=(cut_cnt == 1),
                    anchor=Point2D(x=ex, y=seq_y),
                    tick_end=Point2D(x=ex, y=round(seq_y + (24.0 if is_double_strand else 12.0), 2)),
                    label_id=f"lbl_seq_e_{r_idx}_{e_idx}_{ename}",
                )
                row_enz_cuts.append(ec)
                all_enzymes.append(ec)

            row_prm_arrows: list[PrimerArrow] = []
            for p_idx, (prm, ov_s, ov_e) in enumerate(row_primers):
                px0 = round(seq_x + (ov_s - r_start) * seq_cfg.char_width, 2)
                pw = round(max(4.0, (ov_e - ov_s) * seq_cfg.char_width), 2)
                py = round(seq_y - 6.0, 2)
                pa = PrimerArrow(
                    id=f"seq_p_{r_idx}_{p_idx}_{prm.id}",
                    primer_id=prm.id,
                    name=prm.name,
                    start_bp=ov_s,
                    end_bp=ov_e,
                    strand=prm.strand,
                    tm=prm.tm,
                    tail_len=prm.tail_len,
                    color=preset.palette.primer,
                    points=_linear_arrow_polygon(px0, py, pw, 5.0, prm.strand),
                )
                row_prm_arrows.append(pa)
                all_primers.append(pa)

            row_total_h = (
                (28.0 if is_double_strand else 16.0)
                + num_feat_bars * (seq_cfg.annotation_track_height + 2.0)
                + 14.0
            )
            sequence_rows.append(
                SequenceRow(
                    row_index=r_idx,
                    start_bp=r_start,
                    end_bp=r_end,
                    forward_seq=s_slice,
                    complement_seq=c_slice,
                    x=seq_x,
                    y=seq_y,
                    width=row_w,
                    height=round(row_total_h, 2),
                    feature_spans=row_feat_arrows,
                    primer_spans=row_prm_arrows,
                    enzyme_cuts=row_enz_cuts,
                )
            )
            cursor_y += max(seq_cfg.row_height * 0.75, row_total_h)

    prelim_h = max(preset.canvas.height, cursor_y + pad)
    resolved_labels, resolved_leaders, final_w, final_h, diagnostics = verify_and_resolve_aabb_collisions(
        all_labels,
        leaders=[],
        canvas_width=cur_w,
        canvas_height=prelim_h,
        padding=pad,
        min_gap=solver.min_slot_gap,
        max_iterations=solver.max_iterations,
        allow_expansion=solver.allow_canvas_expansion,
    )
    return FigureSceneGraph(
        view_mode="sequence",
        preset=preset.name,
        width=round(final_w, 2),
        height=round(final_h, 2),
        background=preset.canvas.background,
        title=fig_title,
        subtitle=fig_sub,
        sequence_id=record.id,
        sequence_length=record.current.length,
        topology=record.topology,
        enzyme_callouts=all_enzymes,
        primer_arrows=all_primers,
        sequence_rows=sequence_rows,
        leaders=resolved_leaders,
        labels=resolved_labels,
        layout_diagnostics=diagnostics,
    )
