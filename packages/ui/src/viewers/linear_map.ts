// Viewport-culled linear construct map geometry builder and Canvas/SVG renderer.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type {
  EnzymeCalloutTS,
  LinearArrowFeatureTS,
  Point2DTS,
  PrimerTS,
  ProvenanceSpanTS,
  SequenceRecordTS,
  TickMarkTS,
  UiConfigBundleTS,
} from "../generated/schemas.ts";
import {
  computeContrastRatio,
  computeFeatureUnionInterval,
  isTechnicalInternalFeature,
  normalizeFeaturePaint,
  pickContrastingTextColor,
} from "../state/selection_math.ts";
import { createDefaultUiConfig, type WorkbenchStore } from "../state/store.ts";
import { computeClientProvenanceSpans } from "./history_dag.ts";
import {
  filterRestrictionCutsByPreset,
  getEffectiveEnzymeSpecs,
  getRestrictionEnzymeSpec,
  hexToRgbaString,
  resolveFeatureDisplayColor,
  scanRestrictionSitesClient,
} from "./sequence_editor.ts";

export { computeContrastRatio, normalizeFeaturePaint, pickContrastingTextColor };

const DEFAULT_LINEAR_UI_CONFIG: UiConfigBundleTS = createDefaultUiConfig();

export interface LinearPillBox {
  x: number;
  y: number;
  width: number;
  height: number;
}

export interface LinearCutInput {
  enzyme: string;
  cut_bp: number;
  site_start?: number;
  site_end?: number;
  cut_count?: number;
  is_unique?: boolean;
  site?: string;
  cut_top?: number;
  cut_bottom?: number;
  overhang_type?: string;
  strand?: number;
}

export interface LinearEnzymeCallout extends EnzymeCalloutTS {
  site_start: number;
  site_end: number;
  site: string;
  overhang_type: string;
  cut_top: number;
  cut_bottom: number;
  strand?: number;
  leaderPoints: Point2DTS[];
  pillBbox: LinearPillBox;
  visiblePill: boolean;
  armed: boolean;
}

export interface LinearFeatureCallout {
  id: string;
  feature_id: string;
  label: string;
  feature_type: string;
  start_bp: number;
  end_bp: number;
  strand: 1 | -1 | 0;
  fillColor: string;
  effectiveFill: string;
  borderColor: string;
  textColor: "#0F172A" | "#FFFFFF";
  anchor: Point2DTS;
  leaderPoints: Point2DTS[];
  pillBbox: LinearPillBox;
  selected: boolean;
}

export interface LinearLayoutOptions {
  paddingX?: number;
  rulerY?: number;
  laneHeight?: number;
  laneGap?: number;
  maxLanes?: number;
  selection?: [number, number] | null;
  selectedFeatures?: readonly string[];
  selectedPrimers?: { forwardId?: string | null; reverseId?: string | null };
  cutSites?: readonly LinearCutInput[];
  autoScanEnzymes?: boolean;
  showFeatures?: boolean;
  showEnzymes?: boolean;
  showPrimers?: boolean;
  primerColors?: {
    fwd?: string;
    rev?: string;
    selected?: string;
    arrowWidthPx?: number;
  };
  uiConfig?: UiConfigBundleTS;
  darkTheme?: boolean;
  colorMode?: "feature_type" | "ancestor_origin";
  provenanceSpans?: readonly ProvenanceSpanTS[];
  armedEnzymes?: readonly string[];
  hoveredEnzymeId?: string | null;
}

export interface LinearFeatureItem extends LinearArrowFeatureTS {
  selected: boolean;
  wraps_origin: boolean;
  effective_fill: string;
  text_color: "#0F172A" | "#FFFFFF";
  halo_color: string;
  label_mode: "inside" | "leader" | "hidden";
}

export interface LinearPrimerItem {
  id: string;
  name: string;
  sequence: string;
  start_bp: number;
  end_bp: number;
  strand: 1 | -1;
  tail_len: number;
  tm?: number | null;
  lane: number;
  x: number;
  y: number;
  width: number;
  tailX: number;
  tailY: number;
  selected?: boolean;
  color?: string;
}

export interface LinearSelectionRect {
  x: number;
  y: number;
  width: number;
  height: number;
  startBp: number;
  endBp: number;
}

export interface LinearResolvedStyles {
  darkTheme: boolean;
  canvasBg: string;
  backboneStroke: string;
  rulerStroke: string;
  rulerText: string;
  selectionFill: string;
  selectionStroke: string;
  enzymeColor: string;
  uniqueEnzymeColor: string;
  armedEnzymeColor: string;
  primerFwdColor: string;
  primerRevColor: string;
  primerSelectedColor: string;
  primerArrowWidthPx: number;
  featureColors: Record<string, string>;
  colorMode: "feature_type" | "ancestor_origin";
  laneHeightPx: number;
  laneGapPx: number;
  rulerYPx: number;
}

export interface LinearLayoutGeometry {
  sequenceId: string;
  sequenceLength: number;
  topology: "linear" | "circular";
  viewStartBp: number;
  viewEndBp: number;
  width: number;
  height: number;
  paddingX: number;
  rulerY: number;
  pxPerBp: number;
  arrows: LinearFeatureItem[];
  primers: LinearPrimerItem[];
  ticks: TickMarkTS[];
  cutTicks: LinearEnzymeCallout[];
  featureCallouts: LinearFeatureCallout[];
  selectionRects: LinearSelectionRect[];
  styles: LinearResolvedStyles;
  provenanceSpans: ProvenanceSpanTS[];
}

export type LinearMapHit =
  | {
      kind: "enzyme";
      enzyme: string;
      bp: number;
      site: string;
      cutCount: number;
      overhangType: string;
      callout: LinearEnzymeCallout;
    }
  | {
      kind: "primer";
      primerId: string;
      bp: number;
      primer: LinearPrimerItem;
    }
  | {
      kind: "feature";
      featureId: string;
      bp: number;
      arrow: LinearFeatureItem;
    };

function resolveLinearStyles(
  uiConfig: UiConfigBundleTS | undefined,
  options: {
    darkTheme?: boolean;
    colorMode?: "feature_type" | "ancestor_origin";
    primerColors?: {
      fwd?: string;
      rev?: string;
      selected?: string;
      arrowWidthPx?: number;
    };
    laneHeight?: number;
    laneGap?: number;
    rulerY?: number;
  } = {},
): LinearResolvedStyles {
  const cfg = uiConfig ?? DEFAULT_LINEAR_UI_CONFIG;
  const pal = cfg.palettes ?? DEFAULT_LINEAR_UI_CONFIG.palettes;
  const lin = cfg.linear_map ?? DEFAULT_LINEAR_UI_CONFIG.linear_map;
  const prm = cfg.primers ?? DEFAULT_LINEAR_UI_CONFIG.primers;
  const darkTheme = Boolean(options.darkTheme);
  const colorMode: "feature_type" | "ancestor_origin" =
    options.colorMode ??
    (lin.color_mode === "ancestor_origin" ? "ancestor_origin" : "feature_type");

  const selectionHex = pal.selection_fill_hex || "#38BDF8";
  const featureColors: Record<string, string> = {
    ...(DEFAULT_LINEAR_UI_CONFIG.palettes.feature_colors ?? {}),
    ...(pal.feature_colors ?? {}),
  };

  return {
    darkTheme,
    canvasBg: darkTheme
      ? pal.canvas_bg_dark || "#0F172A"
      : pal.canvas_bg_light || "#FFFFFF",
    backboneStroke: darkTheme
      ? pal.backbone_stroke_dark || "#64748B"
      : pal.backbone_stroke_light || "#334155",
    rulerStroke: darkTheme ? "#475569" : "#94A3B8",
    rulerText: darkTheme ? "#CBD5E1" : "#475569",
    selectionFill: hexToRgbaString(selectionHex, darkTheme ? 0.2 : 0.16),
    selectionStroke: selectionHex,
    enzymeColor: pal.enzyme_color || "#0284C7",
    uniqueEnzymeColor: "#DC2626",
    armedEnzymeColor: "#F59E0B",
    primerFwdColor: options.primerColors?.fwd || prm.fwd_color || "#0D9488",
    primerRevColor: options.primerColors?.rev || prm.rev_color || "#9333EA",
    primerSelectedColor: options.primerColors?.selected || prm.selected_color || "#F59E0B",
    primerArrowWidthPx:
      options.primerColors?.arrowWidthPx ?? prm.arrow_width_px ?? 2.4,
    featureColors,
    colorMode,
    laneHeightPx: Math.max(8, options.laneHeight ?? lin.lane_height_px ?? 20),
    laneGapPx: Math.max(2, options.laneGap ?? lin.lane_gap_px ?? 6),
    rulerYPx: Math.max(24, options.rulerY ?? lin.ruler_y_px ?? 64),
  };
}

function resolvePrimerTm(p: PrimerTS): number | null {
  if (typeof p.tm === "number") {
    return p.tm;
  }
  const alt = (p as { tm_c?: number | null }).tm_c;
  return typeof alt === "number" ? alt : null;
}

function inferOverhangType(cutTop: number, cutBottom: number, explicit?: string): string {
  if (explicit && explicit.length > 0) {
    return explicit;
  }
  const delta = cutBottom - cutTop;
  if (delta === 0) {
    return "blunt";
  }
  return delta > 0 ? "5' overhang" : "3' overhang";
}

function splitInterval(
  start: number,
  end: number,
  length: number,
  topology: "linear" | "circular",
): [number, number][] {
  if (length <= 0) {
    return [];
  }
  if (topology === "circular" && start > end) {
    return [
      [start, length],
      [0, end],
    ];
  }
  const s = Math.max(0, Math.min(length, start));
  const e = Math.max(s, Math.min(length, end));
  return [[s, e]];
}

function pickLinearTickStep(spanBp: number): number {
  const candidates = [
    1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000,
  ];
  for (const step of candidates) {
    const count = spanBp / step;
    if (count >= 4 && count <= 14) {
      return step;
    }
  }
  return Math.max(1, Math.round(spanBp / 8));
}

function buildLinearArrowPolygon(
  x: number,
  y: number,
  w: number,
  h: number,
  strand: 1 | -1,
): Point2DTS[] {
  const tip = Math.min(10, w * 0.38);
  const midY = y + h * 0.5;
  if (strand === 1) {
    return [
      { x, y },
      { x: x + w - tip, y },
      { x: x + w, y: midY },
      { x: x + w - tip, y: y + h },
      { x, y: y + h },
    ];
  }
  return [
    { x, y: midY },
    { x: x + tip, y },
    { x: x + w, y },
    { x: x + w, y: y + h },
    { x: x + tip, y: y + h },
  ];
}

function pointToSegmentDistSq(
  px: number,
  py: number,
  ax: number,
  ay: number,
  bx: number,
  by: number,
): number {
  const vx = bx - ax;
  const vy = by - ay;
  const lenSq = vx * vx + vy * vy;
  if (lenSq <= 1e-6) {
    const dx = px - ax;
    const dy = py - ay;
    return dx * dx + dy * dy;
  }
  const t = Math.max(0, Math.min(1, ((px - ax) * vx + (py - ay) * vy) / lenSq));
  const projX = ax + t * vx;
  const projY = ay + t * vy;
  const dx = px - projX;
  const dy = py - projY;
  return dx * dx + dy * dy;
}

function pointInBox(x: number, y: number, box: LinearPillBox, pad = 2): boolean {
  return (
    x >= box.x - pad &&
    x <= box.x + box.width + pad &&
    y >= box.y - pad &&
    y <= box.y + box.height + pad
  );
}

/** Viewport-culled linear map geometry builder for fast pan/zoom across large plasmids. */
export function buildLinearLayoutGeometry(
  record: SequenceRecordTS,
  viewStartBp: number,
  viewEndBp: number,
  widthPx: number,
  heightPx: number,
  options: LinearLayoutOptions = {},
): LinearLayoutGeometry {
  const length = Math.max(1, record.current.length);
  const vStart = Math.max(0, Math.min(length - 1, viewStartBp));
  const vEnd = Math.max(vStart + 1, Math.min(length, viewEndBp));
  const viewSpan = Math.max(1, vEnd - vStart);

  const width = Math.max(100, widthPx);
  const height = Math.max(120, heightPx);
  const styles = resolveLinearStyles(options.uiConfig, options);
  const paddingX = options.paddingX ?? 24;
  const usableWidth = Math.max(40, width - paddingX * 2);
  const pxPerBp = usableWidth / viewSpan;
  const rulerY = styles.rulerYPx;
  const laneHeight = styles.laneHeightPx;
  const laneGap = styles.laneGapPx;
  const maxLanes = Math.max(1, options.maxLanes ?? 10);
  const selectedSet = new Set(options.selectedFeatures ?? []);
  const armedSet = new Set((options.armedEnzymes ?? []).map((e) => e.toLowerCase()));
  const showFeatures = options.showFeatures ?? true;
  const showEnzymes = options.showEnzymes ?? true;
  const showPrimers = options.showPrimers ?? true;
  const fwdColor = styles.primerFwdColor;
  const revColor = styles.primerRevColor;
  const selPrimerColor = styles.primerSelectedColor;

  const provenanceSpans: ProvenanceSpanTS[] =
    styles.colorMode === "ancestor_origin"
      ? options.provenanceSpans
        ? [...options.provenanceSpans]
        : computeClientProvenanceSpans(record)
      : [];

  const bpToX = (bp: number): number => paddingX + (bp - vStart) * pxPerBp;

  // Culled & lane-packed primers just below the backbone ruler
  const primers: LinearPrimerItem[] = [];
  let maxPrimerBottomY = rulerY + 14;
  if (showPrimers && record.current.primers.length > 0) {
    const primerLaneEnds: number[] = [];
    const maxPrimerLanes = 4;
    for (let i = 0; i < record.current.primers.length; i++) {
      const p = record.current.primers[i];
      const pieces = splitInterval(p.start, p.end, length, record.topology);
      const isSelected = Boolean(
        (p.strand === 1 && options.selectedPrimers?.forwardId === p.id) ||
          (p.strand === -1 && options.selectedPrimers?.reverseId === p.id),
      );
      const tailLen = Math.max(0, p.tail_len ?? 0);
      const tm = resolvePrimerTm(p);
      const color = isSelected ? selPrimerColor : p.strand === 1 ? fwdColor : revColor;

      for (let pIdx = 0; pIdx < pieces.length; pIdx++) {
        const [segS, segE] = pieces[pIdx];
        if (segE <= vStart || segS >= vEnd) {
          continue;
        }
        const clipS = Math.max(vStart, segS);
        const clipE = Math.min(vEnd, segE);
        const x1 = bpToX(clipS);
        const x2 = bpToX(clipE);
        const x = Math.min(x1, x2);
        const w = Math.max(5, Math.abs(x2 - x1));

        let lane = 0;
        while (lane < maxPrimerLanes) {
          if (primerLaneEnds[lane] === undefined || primerLaneEnds[lane] <= clipS) {
            break;
          }
          lane++;
        }
        const resolvedLane = Math.min(lane, maxPrimerLanes - 1);
        primerLaneEnds[resolvedLane] = Math.max(primerLaneEnds[resolvedLane] ?? 0, clipE);

        const y = rulerY + 12 + resolvedLane * 14;
        let tailX = p.strand === 1 ? x : x + w;
        let tailY = y;
        if (tailLen > 0) {
          const isFivePrimePiece =
            pieces.length === 1 ||
            (p.strand === 1 ? pIdx === 0 : pIdx === pieces.length - 1);
          if (isFivePrimePiece) {
            const flapLen = Math.min(22, 6 + Math.min(20, tailLen) * 0.75);
            if (p.strand === 1) {
              tailX = x - flapLen * 0.7;
              tailY = y - flapLen * 0.65;
            } else {
              tailX = x + w + flapLen * 0.7;
              tailY = y + flapLen * 0.65;
            }
          }
        }
        maxPrimerBottomY = Math.max(maxPrimerBottomY, y + 6, tailY + 4);
        primers.push({
          id: p.id,
          name: p.name,
          sequence: p.sequence ?? "",
          start_bp: segS,
          end_bp: segE,
          strand: p.strand,
          tail_len: tailLen,
          tm,
          lane: resolvedLane,
          x,
          y,
          width: w,
          tailX,
          tailY,
          selected: isSelected,
          color,
        });
      }
    }
  }

  // Viewport culling + lane packing ONLY on visible features
  const featureTopY =
    primers.length > 0 ? Math.max(rulerY + 28, maxPrimerBottomY + 6) : rulerY + 26;
  const laneEnds: number[] = [];
  const arrows: LinearFeatureItem[] = [];
  let maxFeatureBottomY = featureTopY + laneHeight;

  if (showFeatures) {
    for (let i = 0; i < record.current.features.length; i++) {
      const feat = record.current.features[i];
      if (isTechnicalInternalFeature(feat)) {
        continue;
      }
      const wraps = record.topology === "circular" && feat.start > feat.end;
      const pieces = splitInterval(feat.start, feat.end, length, record.topology);
      const rawFeatColor = resolveFeatureDisplayColor(
        feat,
        length,
        styles.featureColors,
        styles.colorMode,
        provenanceSpans,
      );
      const selected = selectedSet.has(feat.id);
      const paint = normalizeFeaturePaint(
        rawFeatColor,
        styles.canvasBg,
        styles.darkTheme,
        selected ? 0.98 : 0.96,
      );

      for (let pIdx = 0; pIdx < pieces.length; pIdx++) {
        const [segS, segE] = pieces[pIdx];
        if (segE <= vStart || segS >= vEnd) {
          continue;
        }
        const clipS = Math.max(vStart, segS);
        const clipE = Math.min(vEnd, segE);
        const x = bpToX(clipS);
        const w = Math.max(3, (clipE - clipS) * pxPerBp);

        let lane = 0;
        while (lane < maxLanes) {
          if (laneEnds[lane] === undefined || laneEnds[lane] <= clipS) {
            break;
          }
          lane++;
        }
        const resolvedLane = Math.min(lane, maxLanes - 1);
        laneEnds[resolvedLane] = Math.max(laneEnds[resolvedLane] ?? 0, clipE);

        const y = featureTopY + resolvedLane * (laneHeight + laneGap);
        maxFeatureBottomY = Math.max(maxFeatureBottomY, y + laneHeight);
        const label = feat.label || feat.id;
        const approxTextW = Math.max(18, Math.min(label.length, 20) * 6.4);
        const labelMode: "inside" | "leader" | "hidden" = w >= approxTextW + 8 ? "inside" : "leader";

        arrows.push({
          id: `lin_${feat.id}_${i}_${pIdx}`,
          feature_id: feat.id,
          label,
          feature_type: feat.type,
          start_bp: segS,
          end_bp: segE,
          strand: feat.strand,
          lane: resolvedLane,
          x,
          y,
          width: w,
          height: laneHeight,
          color: paint.fillColor,
          effective_fill: paint.effectiveFill,
          text_color: paint.textColor,
          halo_color: paint.haloColor,
          label_mode: labelMode,
          stroke: selected
            ? styles.primerSelectedColor
            : paint.isPaleNormalized
              ? paint.borderColor
              : styles.backboneStroke,
          polygon_points: buildLinearArrowPolygon(x, y, w, laneHeight, feat.strand),
          selected,
          wraps_origin: wraps,
        });
      }
    }
  }

  // External collision-free leader callouts below feature lanes for narrow linear features
  const featureCallouts: LinearFeatureCallout[] = [];
  const narrowArrows = arrows.filter((a) => a.label_mode === "leader").slice(0, 32);
  if (narrowArrows.length > 0) {
    const leaderBaseY = maxFeatureBottomY + 14;
    const leaderRowEnds: number[] = [-Infinity, -Infinity, -Infinity];
    for (let i = 0; i < narrowArrows.length; i++) {
      const arr = narrowArrows[i]!;
      const displayLbl = arr.label.length > 18 ? `${arr.label.slice(0, 17)}…` : arr.label;
      const pillW = Math.max(38, Math.round(displayLbl.length * 6.2 + 12));
      const pillH = 15;
      const anchorX = arr.x + arr.width * 0.5;
      const anchorY = arr.y + arr.height;
      let chosenRow = -1;
      let pillX = Math.max(4, Math.min(width - pillW - 4, anchorX - pillW * 0.5));
      for (let r = 0; r < leaderRowEnds.length; r++) {
        const minX = Math.max(4, leaderRowEnds[r]! + 4);
        const candX = Math.max(minX, Math.min(width - pillW - 4, anchorX - pillW * 0.5));
        if (candX >= leaderRowEnds[r]! + 3 && candX + pillW <= width - 4 && Math.abs(candX + pillW * 0.5 - anchorX) <= 120) {
          chosenRow = r;
          pillX = candX;
          leaderRowEnds[r] = candX + pillW;
          break;
        }
      }
      if (chosenRow < 0 && !arr.selected) {
        continue;
      }
      const resolvedRow = chosenRow >= 0 ? chosenRow : 0;
      const pillY = Math.min(height - pillH - 6, leaderBaseY + resolvedRow * 18);
      if (pillY + pillH > height - 2) {
        continue;
      }
      featureCallouts.push({
        id: `lin_fc_${arr.feature_id}_${i}`,
        feature_id: arr.feature_id,
        label: displayLbl,
        feature_type: arr.feature_type,
        start_bp: arr.start_bp,
        end_bp: arr.end_bp,
        strand: arr.strand === -1 ? -1 : arr.strand === 1 ? 1 : 0,
        fillColor: arr.color,
        effectiveFill: arr.effective_fill,
        borderColor: arr.stroke,
        textColor: arr.text_color,
        anchor: { x: anchorX, y: anchorY },
        leaderPoints: [
          { x: anchorX, y: anchorY },
          { x: pillX + pillW * 0.5, y: pillY },
        ],
        pillBbox: { x: pillX, y: pillY, width: pillW, height: pillH },
        selected: arr.selected,
      });
    }
  }

  // Ruler ticks inside visible window
  const ticks: TickMarkTS[] = [];
  const step = pickLinearTickStep(viewSpan);
  const firstTick = Math.ceil(vStart / step) * step;
  for (let bp = firstTick; bp <= vEnd; bp += step) {
    const x = bpToX(bp);
    ticks.push({
      position_bp: bp,
      label: String(bp),
      x1: x,
      y1: rulerY - 7,
      x2: x,
      y2: rulerY + 5,
      angle_deg: null,
      is_major: true,
    });
  }

  // Culled restriction cut ticks + staggered clickable pills (no O(N^2) collision scans)
  const cutSource = !showEnzymes
    ? []
    : options.cutSites !== undefined
      ? options.cutSites
      : options.autoScanEnzymes
        ? scanRestrictionSitesClient(record)
        : [];

  const visibleRaw: LinearCutInput[] = [];
  for (let i = 0; i < cutSource.length; i++) {
    const c = cutSource[i];
    if (c.cut_bp >= vStart && c.cut_bp <= vEnd) {
      visibleRaw.push(c);
    }
  }
  if (visibleRaw.length > 1) {
    visibleRaw.sort((a, b) => a.cut_bp - b.cut_bp || a.enzyme.localeCompare(b.enzyme));
  }

  const cutTicks: LinearEnzymeCallout[] = [];
  const pillHeight = 14;
  const rowPitch = pillHeight + 3;
  const topAnchorBottomY = Math.max(pillHeight + 2, rulerY - 14);
  const maxStaggerRows = Math.max(1, Math.min(3, Math.floor((topAnchorBottomY - 2) / rowPitch)));
  const maxRenderedCuts = 60;
  const sliceCuts = visibleRaw.slice(0, maxRenderedCuts);
  const hoveredId = options.hoveredEnzymeId ?? null;

  // Priority pass so armed/hovered/unique enzymes win non-overlapping stagger lanes first
  const placedMeta = sliceCuts.map((c, origIdx) => {
    const id = `lin_cut_${c.enzyme}_${c.cut_bp}_${origIdx}`;
    const armed = armedSet.has(c.enzyme.toLowerCase());
    const hovered = hoveredId === id;
    const priority = (armed ? 8 : 0) + (hovered ? 4 : 0) + (c.is_unique ? 2 : 0);
    return { c, origIdx, id, armed, hovered, priority };
  });
  const allocOrder = [...placedMeta].sort(
    (a, b) => b.priority - a.priority || a.c.cut_bp - b.c.cut_bp || a.origIdx - b.origIdx,
  );
  const rowIntervals: Array<Array<[number, number]>> = Array.from(
    { length: maxStaggerRows },
    () => [],
  );
  const resolvedPlacements = new Map<
    string,
    { chosenRow: number; placedX: number; pillW: number; showPillLabel: boolean }
  >();

  for (const item of allocOrder) {
    const x = bpToX(item.c.cut_bp);
    const estPillW = Math.max(36, item.c.enzyme.length * 6.3 + 12);
    const desiredCenter = x;
    let chosenRow = -1;
    let placedX = Math.max(4, Math.min(width - estPillW - 4, desiredCenter - estPillW * 0.5));
    for (let row = 0; row < maxStaggerRows; row++) {
      const occ = rowIntervals[row]!;
      const candX = Math.max(4, Math.min(width - estPillW - 4, desiredCenter - estPillW * 0.5));
      const collides = occ.some(([s, e]) => candX < e + 4 && candX + estPillW > s - 4);
      if (!collides) {
        chosenRow = row;
        placedX = candX;
        occ.push([candX, candX + estPillW]);
        break;
      }
    }
    const showPillLabel = chosenRow >= 0 || Boolean(item.armed || item.hovered);
    resolvedPlacements.set(item.id, { chosenRow, placedX, pillW: estPillW, showPillLabel });
  }

  for (const item of placedMeta) {
    const c = item.c;
    const x = bpToX(c.cut_bp);
    const spec = getRestrictionEnzymeSpec(c.enzyme);
    const site = c.site ?? spec?.site ?? "N/A";
    const siteLen = Math.max(1, site !== "N/A" ? site.length : 6);
    const siteStart = typeof c.site_start === "number" ? c.site_start : c.cut_bp;
    const siteEnd =
      typeof c.site_end === "number"
        ? c.site_end
        : record.topology === "circular"
          ? (siteStart + siteLen) % length
          : Math.min(length, siteStart + siteLen);
    const cutTop = c.cut_top ?? spec?.cutTop ?? 0;
    const cutBottom = c.cut_bottom ?? spec?.cutBottom ?? 0;
    const overhangType = inferOverhangType(cutTop, cutBottom, c.overhang_type);
    const placement = resolvedPlacements.get(item.id)!;
    const resolvedRow = placement.chosenRow >= 0 ? placement.chosenRow : 0;
    const pillTopY = topAnchorBottomY - pillHeight - resolvedRow * rowPitch;
    const pillBottomY = pillTopY + pillHeight;
    const tickEndY = Math.min(rulerY - 4, pillBottomY + 4);
    const pillCenterX = placement.placedX + placement.pillW * 0.5;
    const pillBbox: LinearPillBox = {
      x: placement.placedX,
      y: pillTopY,
      width: placement.pillW,
      height: pillHeight,
    };
    const leaderPoints: Point2DTS[] = [
      { x, y: rulerY },
      { x, y: tickEndY },
      { x: pillCenterX, y: pillBottomY },
    ];

    cutTicks.push({
      id: item.id,
      enzyme: c.enzyme,
      cut_bp: c.cut_bp,
      site_start: siteStart,
      site_end: siteEnd,
      cut_count: c.cut_count ?? 1,
      is_unique: c.is_unique ?? false,
      angle_deg: null,
      anchor: { x, y: rulerY },
      tick_end: { x, y: tickEndY },
      label_id: c.enzyme,
      site,
      overhang_type: overhangType,
      cut_top: cutTop,
      cut_bottom: cutBottom,
      strand: c.strand,
      leaderPoints,
      pillBbox,
      visiblePill: placement.showPillLabel,
      armed: item.armed,
    });
  }

  // Culled selection rectangles
  const selectionRects: LinearSelectionRect[] = [];
  if (options.selection) {
    const pieces = splitInterval(options.selection[0], options.selection[1], length, record.topology);
    for (const [s, e] of pieces) {
      if (e <= vStart || s >= vEnd) {
        continue;
      }
      const cs = Math.max(vStart, s);
      const ce = Math.min(vEnd, e);
      selectionRects.push({
        x: bpToX(cs),
        y: rulerY - 6,
        width: Math.max(2, (ce - cs) * pxPerBp),
        height: Math.max(60, height - rulerY - 12),
        startBp: cs,
        endBp: ce,
      });
    }
  }

  return {
    sequenceId: record.id,
    sequenceLength: record.current.length,
    topology: record.topology,
    viewStartBp: vStart,
    viewEndBp: vEnd,
    width,
    height,
    paddingX,
    rulerY,
    pxPerBp,
    arrows,
    primers,
    ticks,
    cutTicks,
    featureCallouts,
    selectionRects,
    styles,
    provenanceSpans,
  };
}

/** Canonical scene-builder alias for TOML-driven linear map layouts. */
export function buildLinearScene(
  record: SequenceRecordTS,
  viewStartBp: number,
  viewEndBp: number,
  widthPx: number,
  heightPx: number,
  options: LinearLayoutOptions = {},
): LinearLayoutGeometry {
  return buildLinearLayoutGeometry(record, viewStartBp, viewEndBp, widthPx, heightPx, options);
}

export function hitTestLinearFeature(
  layout: LinearLayoutGeometry,
  x: number,
  y: number,
): LinearFeatureItem | null {
  for (let i = layout.arrows.length - 1; i >= 0; i--) {
    const arr = layout.arrows[i];
    if (x >= arr.x && x <= arr.x + arr.width && y >= arr.y && y <= arr.y + arr.height) {
      return arr;
    }
  }
  return null;
}

export function hitTestLinearPrimer(
  geom: LinearLayoutGeometry,
  x: number,
  y: number,
  tolerance = 7,
): LinearPrimerItem | null {
  const tolSq = tolerance * tolerance;
  let best: LinearPrimerItem | null = null;
  let bestDistSq = tolSq;
  for (let i = 0; i < geom.primers.length; i++) {
    const p = geom.primers[i];
    const bodyDistSq = pointToSegmentDistSq(x, y, p.x, p.y, p.x + p.width, p.y);
    let distSq = bodyDistSq;
    if (p.tail_len > 0) {
      const fivePrimeX = p.strand === 1 ? p.x : p.x + p.width;
      const tailDistSq = pointToSegmentDistSq(x, y, fivePrimeX, p.y, p.tailX, p.tailY);
      if (tailDistSq < distSq) {
        distSq = tailDistSq;
      }
    }
    if (distSq <= bestDistSq) {
      bestDistSq = distSq;
      best = p;
    }
  }
  return best;
}

export function hitTestLinearCut(
  geom: LinearLayoutGeometry,
  x: number,
  y: number,
  tolerance = 7,
): LinearEnzymeCallout | null {
  // Priority 1: explicit outer enzyme pill bounding box
  for (let i = geom.cutTicks.length - 1; i >= 0; i--) {
    const cut = geom.cutTicks[i];
    if (cut.visiblePill && pointInBox(x, y, cut.pillBbox, 2)) {
      return cut;
    }
  }
  // Priority 2: cut tick and leader line
  const tolSq = tolerance * tolerance;
  for (let i = 0; i < geom.cutTicks.length && i < 60; i++) {
    const cut = geom.cutTicks[i];
    const endY = cut.tick_end?.y ?? geom.rulerY - 18;
    if (Math.abs(x - cut.anchor.x) <= tolerance && y >= endY - 6 && y <= cut.anchor.y + 4) {
      return cut;
    }
    if (cut.leaderPoints.length >= 3) {
      const p1 = cut.leaderPoints[1];
      const p2 = cut.leaderPoints[2];
      if (pointToSegmentDistSq(x, y, p1.x, p1.y, p2.x, p2.y) <= tolSq) {
        return cut;
      }
    }
  }
  return null;
}

export function hitTestLinearMap(
  geom: LinearLayoutGeometry,
  x: number,
  y: number,
  tolerance = 7,
): LinearMapHit | null {
  // Check visible enzyme pills first
  for (let i = geom.cutTicks.length - 1; i >= 0; i--) {
    const cut = geom.cutTicks[i];
    if (cut.visiblePill && pointInBox(x, y, cut.pillBbox, 2)) {
      return {
        kind: "enzyme",
        enzyme: cut.enzyme,
        bp: cut.cut_bp,
        site: cut.site,
        cutCount: cut.cut_count ?? 1,
        overhangType: cut.overhang_type,
        callout: cut,
      };
    }
  }

  const primerHit = hitTestLinearPrimer(geom, x, y, tolerance);
  if (primerHit) {
    return {
      kind: "primer",
      primerId: primerHit.id,
      bp: primerHit.start_bp,
      primer: primerHit,
    };
  }

  const featHit = hitTestLinearFeature(geom, x, y);
  if (featHit) {
    return {
      kind: "feature",
      featureId: featHit.feature_id,
      bp: featHit.start_bp,
      arrow: featHit,
    };
  }
  for (const fc of geom.featureCallouts) {
    if (pointInBox(x, y, fc.pillBbox, 2)) {
      const arrow = geom.arrows.find((a) => a.feature_id === fc.feature_id);
      if (arrow) {
        return {
          kind: "feature",
          featureId: arrow.feature_id,
          bp: arrow.start_bp,
          arrow,
        };
      }
    }
  }

  const cutHit = hitTestLinearCut(geom, x, y, tolerance);
  if (cutHit) {
    return {
      kind: "enzyme",
      enzyme: cutHit.enzyme,
      bp: cutHit.cut_bp,
      site: cutHit.site,
      cutCount: cutHit.cut_count ?? 1,
      overhangType: cutHit.overhang_type,
      callout: cutHit,
    };
  }

  return null;
}

function drawRoundedPill(
  ctx: CanvasRenderingContext2D,
  box: LinearPillBox,
  radius: number,
): void {
  const r = Math.min(radius, box.width * 0.5, box.height * 0.5);
  ctx.beginPath();
  ctx.moveTo(box.x + r, box.y);
  ctx.lineTo(box.x + box.width - r, box.y);
  ctx.quadraticCurveTo(box.x + box.width, box.y, box.x + box.width, box.y + r);
  ctx.lineTo(box.x + box.width, box.y + box.height - r);
  ctx.quadraticCurveTo(
    box.x + box.width,
    box.y + box.height,
    box.x + box.width - r,
    box.y + box.height,
  );
  ctx.lineTo(box.x + r, box.y + box.height);
  ctx.quadraticCurveTo(box.x, box.y + box.height, box.x, box.y + box.height - r);
  ctx.lineTo(box.x, box.y + r);
  ctx.quadraticCurveTo(box.x, box.y, box.x + r, box.y);
  ctx.closePath();
}

export function renderLinearMapCanvas(
  ctx: CanvasRenderingContext2D,
  layout: LinearLayoutGeometry,
  options: { darkTheme?: boolean; uiConfig?: UiConfigBundleTS } = {},
): void {
  const styles =
    options.uiConfig || options.darkTheme !== undefined
      ? resolveLinearStyles(options.uiConfig, {
          darkTheme: options.darkTheme ?? layout.styles?.darkTheme,
          colorMode: layout.styles?.colorMode,
          laneHeight: layout.styles?.laneHeightPx,
          laneGap: layout.styles?.laneGapPx,
          rulerY: layout.rulerY,
        })
      : layout.styles ?? resolveLinearStyles(undefined, { darkTheme: false });
  const dark = styles.darkTheme;

  ctx.save();
  ctx.clearRect(0, 0, layout.width, layout.height);
  ctx.fillStyle = styles.canvasBg;
  ctx.fillRect(0, 0, layout.width, layout.height);

  // Selection rects
  for (const sel of layout.selectionRects) {
    ctx.fillStyle = styles.selectionFill;
    ctx.fillRect(sel.x, sel.y, sel.width, sel.height);
    ctx.strokeStyle = styles.selectionStroke;
    ctx.lineWidth = 1;
    ctx.strokeRect(sel.x, sel.y, sel.width, sel.height);
  }

  // Provenance origin ribbon along backbone when ancestor_origin coloring is active
  if (styles.colorMode === "ancestor_origin" && layout.provenanceSpans.length > 0) {
    const viewSpan = Math.max(1, layout.viewEndBp - layout.viewStartBp);
    const usableW = Math.max(40, layout.width - layout.paddingX * 2);
    const pxPerBp = usableW / viewSpan;
    for (const span of layout.provenanceSpans) {
      if (span.end <= layout.viewStartBp || span.start >= layout.viewEndBp) {
        continue;
      }
      const cs = Math.max(layout.viewStartBp, span.start);
      const ce = Math.min(layout.viewEndBp, span.end);
      const sx = layout.paddingX + (cs - layout.viewStartBp) * pxPerBp;
      const sw = Math.max(2, (ce - cs) * pxPerBp);
      ctx.fillStyle = hexToRgbaString(span.color, 0.35);
      ctx.fillRect(sx, layout.rulerY - 4, sw, 8);
    }
  }

  // Backbone baseline
  const xStart = layout.paddingX;
  const xEnd = layout.width - layout.paddingX;
  ctx.beginPath();
  ctx.moveTo(xStart, layout.rulerY);
  ctx.lineTo(xEnd, layout.rulerY);
  ctx.strokeStyle = styles.backboneStroke;
  ctx.lineWidth = 2;
  ctx.stroke();

  // Ruler ticks
  ctx.font = "10px ui-monospace, monospace";
  ctx.fillStyle = styles.rulerText;
  ctx.strokeStyle = styles.rulerStroke;
  ctx.lineWidth = 1;
  ctx.textAlign = "center";
  ctx.textBaseline = "bottom";
  for (const t of layout.ticks) {
    ctx.beginPath();
    ctx.moveTo(t.x1, t.y1);
    ctx.lineTo(t.x2, t.y2);
    ctx.stroke();
    ctx.fillText(t.label, t.x1, t.y1 - 2);
  }

  // Restriction cut ticks, leader lines, and interactive pills
  ctx.font = "600 9.5px system-ui, sans-serif";
  for (let i = 0; i < layout.cutTicks.length && i < 60; i++) {
    const cut = layout.cutTicks[i];
    const endY = cut.tick_end?.y ?? layout.rulerY - 14;
    const stroke = cut.armed
      ? styles.armedEnzymeColor
      : cut.is_unique
        ? styles.uniqueEnzymeColor
        : styles.enzymeColor;

    ctx.beginPath();
    ctx.moveTo(cut.anchor.x, cut.anchor.y);
    ctx.lineTo(cut.anchor.x, endY);
    if (cut.visiblePill && cut.leaderPoints.length >= 3) {
      ctx.lineTo(cut.leaderPoints[2].x, cut.leaderPoints[2].y);
    }
    ctx.strokeStyle = stroke;
    ctx.lineWidth = cut.armed ? 2 : cut.is_unique ? 1.5 : 1;
    ctx.stroke();

    if (cut.visiblePill) {
      drawRoundedPill(ctx, cut.pillBbox, 4);
      ctx.fillStyle = cut.armed
        ? hexToRgbaString(styles.armedEnzymeColor, dark ? 0.28 : 0.2)
        : dark
          ? "rgba(15, 23, 42, 0.9)"
          : "rgba(255, 255, 255, 0.92)";
      ctx.fill();
      ctx.lineWidth = cut.armed ? 1.6 : 1;
      ctx.strokeStyle = stroke;
      ctx.stroke();

      ctx.fillStyle = stroke;
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      ctx.fillText(
        cut.enzyme,
        cut.pillBbox.x + cut.pillBbox.width * 0.5,
        cut.pillBbox.y + cut.pillBbox.height * 0.5 + 0.5,
      );
    }
  }

  // Primers with directional chevron arrowheads and 5' overhang tail flaps
  const renderedColors: string[] = [];
  for (let i = 0; i < layout.primers.length; i++) {
    const p = layout.primers[i];
    const strokeColor = p.selected
      ? styles.primerSelectedColor
      : p.color ?? (p.strand === 1 ? styles.primerFwdColor : styles.primerRevColor);

    if (p.selected) {
      ctx.beginPath();
      ctx.moveTo(p.x, p.y);
      ctx.lineTo(p.x + p.width, p.y);
      ctx.strokeStyle = hexToRgbaString(styles.primerSelectedColor, 0.3);
      ctx.lineWidth = styles.primerArrowWidthPx + 4.5;
      ctx.lineCap = "round";
      ctx.stroke();
    }

    ctx.beginPath();
    ctx.moveTo(p.x, p.y);
    ctx.lineTo(p.x + p.width, p.y);
    ctx.strokeStyle = strokeColor;
    ctx.lineWidth = p.selected ? styles.primerArrowWidthPx + 0.8 : styles.primerArrowWidthPx;
    ctx.lineCap = "round";
    ctx.stroke();

    const tipX = p.strand === 1 ? p.x + p.width : p.x;
    const dir = p.strand === 1 ? 1 : -1;
    const headLen = Math.min(6.5, Math.max(3.5, p.width * 0.45));
    ctx.beginPath();
    ctx.moveTo(tipX - dir * headLen, p.y - 3.6);
    ctx.lineTo(tipX, p.y);
    ctx.lineTo(tipX - dir * headLen, p.y + 3.6);
    ctx.strokeStyle = strokeColor;
    ctx.lineWidth = styles.primerArrowWidthPx;
    ctx.stroke();

    if (p.tail_len > 0 && (p.tailX !== p.x || p.tailY !== p.y)) {
      const fivePrimeX = p.strand === 1 ? p.x : p.x + p.width;
      if (p.tailX !== fivePrimeX || p.tailY !== p.y) {
        ctx.beginPath();
        ctx.moveTo(fivePrimeX, p.y);
        ctx.lineTo(p.tailX, p.tailY);
        ctx.strokeStyle = strokeColor;
        ctx.lineWidth = Math.max(1.5, styles.primerArrowWidthPx - 0.5);
        ctx.stroke();

        ctx.beginPath();
        ctx.arc(p.tailX, p.tailY, 2, 0, Math.PI * 2);
        ctx.fillStyle = strokeColor;
        ctx.fill();
      }
    }

    if (i < 32) {
      ctx.fillStyle = strokeColor;
      ctx.font = p.selected ? "bold 9.5px system-ui, sans-serif" : "9px system-ui, sans-serif";
      ctx.textBaseline = "bottom";
      ctx.textAlign = p.strand === 1 ? "left" : "right";
      const suffix = p.tail_len > 0 ? ` (+${p.tail_len})` : "";
      const lx = p.strand === 1 ? p.x : p.x + p.width;
      ctx.fillText(`${p.name}${suffix}`, lx, p.y - 3);
    }
  }

  // Features
  for (const arr of layout.arrows) {
    renderedColors.push(arr.color);
    ctx.beginPath();
    const pts = arr.polygon_points;
    if (pts.length > 0) {
      ctx.moveTo(pts[0].x, pts[0].y);
      for (let i = 1; i < pts.length; i++) {
        ctx.lineTo(pts[i].x, pts[i].y);
      }
      ctx.closePath();
    }
    ctx.fillStyle = arr.color;
    ctx.globalAlpha = arr.selected ? 0.98 : 0.96;
    ctx.fill();
    ctx.globalAlpha = 1;
    ctx.lineWidth = arr.selected ? 2.2 : arr.stroke !== styles.backboneStroke ? 1.3 : 1;
    ctx.strokeStyle = arr.selected ? styles.primerSelectedColor : arr.stroke;
    ctx.stroke();

    if (arr.label_mode === "inside" || arr.width > 36) {
      const text = arr.label.slice(0, Math.max(1, Math.floor(arr.width / 7)));
      const tx = arr.x + arr.width * 0.5;
      const ty = arr.y + arr.height * 0.5;
      ctx.font = "bold 10px system-ui, sans-serif";
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      ctx.strokeStyle = arr.halo_color;
      ctx.lineWidth = 2.2;
      ctx.lineJoin = "round";
      ctx.strokeText(text, tx, ty);
      ctx.fillStyle = arr.text_color;
      ctx.fillText(text, tx, ty);
    }
  }

  for (const fc of layout.featureCallouts) {
    ctx.beginPath();
    ctx.moveTo(fc.anchor.x, fc.anchor.y);
    ctx.lineTo(fc.pillBbox.x + fc.pillBbox.width * 0.5, fc.pillBbox.y);
    ctx.strokeStyle = fc.selected ? styles.primerSelectedColor : fc.borderColor;
    ctx.lineWidth = 1;
    ctx.stroke();

    const b = fc.pillBbox;
    ctx.fillStyle = fc.effectiveFill;
    ctx.strokeStyle = fc.selected ? styles.primerSelectedColor : fc.borderColor;
    ctx.lineWidth = fc.selected ? 1.8 : 1.1;
    ctx.fillRect(b.x, b.y, b.width, b.height);
    ctx.strokeRect(b.x, b.y, b.width, b.height);
    ctx.fillStyle = fc.textColor;
    ctx.font = "600 9.5px system-ui, sans-serif";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText(fc.label, b.x + b.width * 0.5, b.y + b.height * 0.5);
  }

  ctx.restore();

  const canvasObj = (ctx as unknown as { canvas?: Record<string, unknown> }).canvas;
  if (canvasObj) {
    canvasObj.__nklLastGeometry = {
      sequenceId: layout.sequenceId,
      viewStartBp: layout.viewStartBp,
      viewEndBp: layout.viewEndBp,
      featureCount: layout.arrows.length,
      enzymeCount: layout.cutTicks.length,
      primerCount: layout.primers.length,
      pillCount: layout.cutTicks.filter((c) => c.visiblePill).length,
    };
    canvasObj.__nklLastStyles = {
      canvasBg: styles.canvasBg,
      backboneStroke: styles.backboneStroke,
      selectionFill: styles.selectionFill,
      enzymeColor: styles.enzymeColor,
      colorMode: styles.colorMode,
      laneHeightPx: styles.laneHeightPx,
      laneGapPx: styles.laneGapPx,
      rulerYPx: styles.rulerYPx,
      primerArrowWidthPx: styles.primerArrowWidthPx,
      renderedFeatureColors: renderedColors,
    };
  }
}

export function renderLinearMap(
  ctx: CanvasRenderingContext2D,
  layout: LinearLayoutGeometry,
  options: { darkTheme?: boolean; uiConfig?: UiConfigBundleTS } = {},
): void {
  renderLinearMapCanvas(ctx, layout, options);
}

function escapeXml(value: string): string {
  return value
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

export function renderLinearMapSvg(
  layout: LinearLayoutGeometry,
  options: { darkTheme?: boolean; uiConfig?: UiConfigBundleTS } = {},
): string {
  const styles = options.uiConfig || options.darkTheme !== undefined
    ? resolveLinearStyles(options.uiConfig, {
        darkTheme: options.darkTheme ?? layout.styles?.darkTheme,
        colorMode: layout.styles?.colorMode,
      })
    : layout.styles;
  const parts: string[] = [];
  parts.push(
    `<svg xmlns="http://www.w3.org/2000/svg" width="${layout.width}" height="${layout.height}" viewBox="0 0 ${layout.width} ${layout.height}">`,
  );
  parts.push(`<rect x="0" y="0" width="${layout.width}" height="${layout.height}" fill="${escapeXml(styles.canvasBg)}"/>`);
  for (const sel of layout.selectionRects) {
    parts.push(
      `<rect x="${sel.x.toFixed(1)}" y="${sel.y.toFixed(1)}" width="${sel.width.toFixed(1)}" height="${sel.height.toFixed(1)}" fill="${escapeXml(styles.selectionFill)}" stroke="${escapeXml(styles.selectionStroke)}" stroke-width="1"/>`,
    );
  }
  parts.push(
    `<line x1="${layout.paddingX}" y1="${layout.rulerY}" x2="${layout.width - layout.paddingX}" y2="${layout.rulerY}" stroke="${escapeXml(styles.backboneStroke)}" stroke-width="2"/>`,
  );
  for (const t of layout.ticks) {
    parts.push(
      `<line x1="${t.x1.toFixed(1)}" y1="${t.y1.toFixed(1)}" x2="${t.x2.toFixed(1)}" y2="${t.y2.toFixed(1)}" stroke="${escapeXml(styles.rulerStroke)}" stroke-width="1"/>`,
    );
    parts.push(
      `<text x="${t.x1.toFixed(1)}" y="${(t.y1 - 2).toFixed(1)}" fill="${escapeXml(styles.rulerText)}" font-family="monospace" font-size="10" text-anchor="middle">${escapeXml(t.label)}</text>`,
    );
  }
  for (let i = 0; i < layout.cutTicks.length && i < 60; i++) {
    const cut = layout.cutTicks[i];
    const stroke = cut.armed
      ? styles.armedEnzymeColor
      : cut.is_unique
        ? styles.uniqueEnzymeColor
        : styles.enzymeColor;
    const endY = cut.tick_end?.y ?? layout.rulerY - 14;
    parts.push(
      `<line x1="${cut.anchor.x.toFixed(1)}" y1="${cut.anchor.y.toFixed(1)}" x2="${cut.anchor.x.toFixed(1)}" y2="${endY.toFixed(1)}" stroke="${escapeXml(stroke)}" stroke-width="1.2"/>`,
    );
    if (cut.visiblePill) {
      parts.push(
        `<rect x="${cut.pillBbox.x.toFixed(1)}" y="${cut.pillBbox.y.toFixed(1)}" width="${cut.pillBbox.width.toFixed(1)}" height="${cut.pillBbox.height.toFixed(1)}" rx="4" fill="#FFFFFF" fill-opacity="0.92" stroke="${escapeXml(stroke)}" stroke-width="1"/>`,
      );
      parts.push(
        `<text x="${(cut.pillBbox.x + cut.pillBbox.width * 0.5).toFixed(1)}" y="${(cut.pillBbox.y + cut.pillBbox.height * 0.5 + 3).toFixed(1)}" fill="${escapeXml(stroke)}" font-family="sans-serif" font-size="9.5" font-weight="600" text-anchor="middle">${escapeXml(cut.enzyme)}</text>`,
      );
    }
  }
  for (const arr of layout.arrows) {
    const pts = arr.polygon_points.map((p) => `${p.x.toFixed(1)},${p.y.toFixed(1)}`).join(" ");
    parts.push(
      `<polygon points="${pts}" fill="${escapeXml(arr.color)}" fill-opacity="${arr.selected ? "0.98" : "0.96"}" stroke="${escapeXml(arr.stroke)}" stroke-width="${arr.selected ? 2 : 1.1}"/>`,
    );
    if (arr.label_mode === "inside" || arr.width > 36) {
      parts.push(
        `<text x="${(arr.x + arr.width * 0.5).toFixed(1)}" y="${(arr.y + arr.height * 0.5 + 3).toFixed(1)}" fill="${escapeXml(arr.text_color)}" font-family="sans-serif" font-size="10" font-weight="700" text-anchor="middle">${escapeXml(arr.label.slice(0, Math.max(1, Math.floor(arr.width / 7))))}</text>`,
      );
    }
  }
  for (const fc of layout.featureCallouts) {
    const b = fc.pillBbox;
    parts.push(
      `<line x1="${fc.anchor.x.toFixed(1)}" y1="${fc.anchor.y.toFixed(1)}" x2="${(b.x + b.width * 0.5).toFixed(1)}" y2="${b.y.toFixed(1)}" stroke="${escapeXml(fc.borderColor)}" stroke-width="1"/>`,
      `<rect x="${b.x.toFixed(1)}" y="${b.y.toFixed(1)}" width="${b.width.toFixed(1)}" height="${b.height.toFixed(1)}" rx="3" fill="${escapeXml(fc.effectiveFill)}" stroke="${escapeXml(fc.borderColor)}" stroke-width="1"/>`,
      `<text x="${(b.x + b.width * 0.5).toFixed(1)}" y="${(b.y + b.height * 0.5 + 3).toFixed(1)}" fill="${escapeXml(fc.textColor)}" font-family="sans-serif" font-size="9.5" font-weight="600" text-anchor="middle">${escapeXml(fc.label)}</text>`,
    );
  }
  parts.push("</svg>");
  return parts.join("");
}

export class LinearMapViewer {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private canvas: HTMLCanvasElement;
  private infoEl: HTMLElement;
  private digestBarEl: HTMLElement;
  private tooltipEl: HTMLElement;
  private viewStartBp: number;
  private viewEndBp: number;
  private lastRecordId: string | null;
  private lastLayout: LinearLayoutGeometry | null;
  private dragMode: "pan" | "select" | "feature" | "primer" | null;
  private dragStartX: number;
  private dragStartViewStart: number;
  private dragAnchorBp: number;
  private dragAnchorFeature: LinearFeatureItem | null;
  private dragAnchorPrimer: LinearPrimerItem | null;
  private hoveredEnzymeId: string | null;
  private rafPending: boolean;
  private unsubscribe: () => void;
  private resizeObserver: ResizeObserver | null;
  private zoomEventHandler: ((ev: Event) => void) | null;

  constructor(container: HTMLElement, store: WorkbenchStore) {
    this.container = container;
    this.store = store;
    this.viewStartBp = 0;
    this.viewEndBp = 5400;
    this.lastRecordId = null;
    this.lastLayout = null;
    this.dragMode = null;
    this.dragStartX = 0;
    this.dragStartViewStart = 0;
    this.dragAnchorBp = 0;
    this.dragAnchorFeature = null;
    this.dragAnchorPrimer = null;
    this.hoveredEnzymeId = null;
    this.rafPending = false;
    this.zoomEventHandler = null;

    this.container.innerHTML = "";
    this.container.classList.add("nkl-linear-viewer");

    const toolbar = document.createElement("div");
    toolbar.className = "nkl-subtoolbar";
    const zoomIn = this.makeBtn("+ Zoom", () => this.zoomBy(0.65));
    const zoomOut = this.makeBtn("- Zoom", () => this.zoomBy(1.45));
    const fitAll = this.makeBtn("Fit All", () => this.resetZoom());
    this.digestBarEl = document.createElement("span");
    this.digestBarEl.className = "nkl-armed-digest-bar";
    this.digestBarEl.style.display = "none";
    this.infoEl = document.createElement("span");
    this.infoEl.className = "nkl-inline-status";
    toolbar.append(zoomIn, zoomOut, fitAll, this.digestBarEl, this.infoEl);

    const wrap = document.createElement("div");
    wrap.className = "nkl-canvas-wrap";
    wrap.style.position = "relative";
    this.canvas = document.createElement("canvas");
    this.canvas.className = "nkl-canvas";
    this.tooltipEl = document.createElement("div");
    this.tooltipEl.className = "nkl-map-tooltip";
    this.tooltipEl.style.position = "absolute";
    this.tooltipEl.style.pointerEvents = "none";
    this.tooltipEl.style.display = "none";
    this.tooltipEl.style.padding = "4px 8px";
    this.tooltipEl.style.borderRadius = "6px";
    this.tooltipEl.style.fontSize = "11px";
    this.tooltipEl.style.fontWeight = "600";
    this.tooltipEl.style.background = "var(--surface, #0F172A)";
    this.tooltipEl.style.color = "var(--fg, #F8FAFC)";
    this.tooltipEl.style.border = "1px solid var(--border, #334155)";
    this.tooltipEl.style.boxShadow = "0 4px 12px rgba(0,0,0,0.22)";
    this.tooltipEl.style.zIndex = "20";
    wrap.append(this.canvas, this.tooltipEl);
    this.container.append(toolbar, wrap);

    this.attachEvents();
    this.unsubscribe = this.store.subscribe(() => this.scheduleDraw());
    this.resizeObserver =
      typeof ResizeObserver !== "undefined" ? new ResizeObserver(() => this.scheduleDraw()) : null;
    this.resizeObserver?.observe(wrap);
    this.scheduleDraw();
  }

  private makeBtn(text: string, onClick: () => void): HTMLButtonElement {
    const b = document.createElement("button");
    b.type = "button";
    b.className = "nkl-btn nkl-btn-sm";
    b.textContent = text;
    b.addEventListener("click", onClick);
    return b;
  }

  resetZoom(): void {
    const rec = this.store.getActiveConstruct();
    if (rec) {
      this.viewStartBp = 0;
      this.viewEndBp = rec.current.length;
      this.scheduleDraw();
    }
  }

  zoomToSelection(): void {
    const rec = this.store.getActiveConstruct();
    const sel = this.store.getState().selection;
    if (!rec || !sel) {
      return;
    }
    const s0 = Math.max(0, Math.min(sel[0], sel[1]));
    const e0 = Math.min(rec.current.length, Math.max(sel[0], sel[1]));
    const pad = Math.max(40, Math.round((e0 - s0) * 0.25));
    this.viewStartBp = Math.max(0, s0 - pad);
    this.viewEndBp = Math.min(rec.current.length, Math.max(this.viewStartBp + 20, e0 + pad));
    this.scheduleDraw();
  }

  private zoomBy(factor: number, centerFrac = 0.5): void {
    const rec = this.store.getActiveConstruct();
    if (!rec) {
      return;
    }
    const len = Math.max(1, rec.current.length);
    const curSpan = Math.max(20, this.viewEndBp - this.viewStartBp);
    const nextSpan = Math.max(20, Math.min(len, Math.round(curSpan * factor)));
    const centerBp = this.viewStartBp + curSpan * centerFrac;
    let s = Math.round(centerBp - nextSpan * centerFrac);
    s = Math.max(0, Math.min(len - nextSpan, s));
    this.viewStartBp = s;
    this.viewEndBp = Math.min(len, s + nextSpan);
    this.scheduleDraw();
  }

  private showTooltip(x: number, y: number, text: string): void {
    this.tooltipEl.textContent = text;
    this.tooltipEl.style.left = `${Math.max(6, Math.round(x + 12))}px`;
    this.tooltipEl.style.top = `${Math.max(6, Math.round(y - 28))}px`;
    this.tooltipEl.style.display = "block";
  }

  private hideTooltip(): void {
    this.tooltipEl.style.display = "none";
  }

  private attachEvents(): void {
    if (typeof window !== "undefined") {
      this.zoomEventHandler = (ev: Event) => {
        const detail = (ev as CustomEvent<{ action?: string }>).detail;
        if (detail?.action === "zoom_to_selection") {
          this.zoomToSelection();
        } else if (detail?.action === "reset_zoom") {
          this.resetZoom();
        }
      };
      window.addEventListener("nkl:linear-zoom", this.zoomEventHandler);
    }

    this.canvas.addEventListener(
      "wheel",
      (ev) => {
        ev.preventDefault();
        const rect = this.canvas.getBoundingClientRect();
        const frac = rect.width > 0 ? Math.max(0, Math.min(1, (ev.clientX - rect.left) / rect.width)) : 0.5;
        this.zoomBy(ev.deltaY < 0 ? 0.8 : 1.25, frac);
      },
      { passive: false },
    );

    this.canvas.addEventListener("mousedown", (ev) => {
      if (!this.lastLayout) {
        return;
      }
      const rect = this.canvas.getBoundingClientRect();
      const x = ev.clientX - rect.left;
      const y = ev.clientY - rect.top;

      if (ev.button === 1 || (ev.button === 0 && (ev.altKey || (ev.shiftKey && ev.altKey)))) {
        this.dragMode = "pan";
        this.dragStartX = x;
        this.dragStartViewStart = this.viewStartBp;
        return;
      }
      if (ev.button !== 0) {
        return;
      }

      const hit = hitTestLinearMap(this.lastLayout, x, y);
      if (!hit && (y < this.lastLayout.backboneY - 45 || y > this.lastLayout.backboneY + 45)) {
        this.dragMode = "pan";
        this.dragStartX = x;
        this.dragStartViewStart = this.viewStartBp;
        return;
      }
      if (hit?.kind === "enzyme") {
        const sStart = hit.callout.site_start;
        const sEnd = hit.callout.site_end;
        if (ev.shiftKey) {
          this.store.extendSelectionTo([sStart, sEnd]);
        } else {
          this.store.setSelection([sStart, sEnd], { recordSnapshot: true });
        }
        this.store.armDigestEnzyme(hit.enzyme, {
          additive: ev.ctrlKey || ev.metaKey,
        });
        return;
      }
      if (hit?.kind === "primer") {
        if (ev.shiftKey) {
          this.store.togglePrimerSelection(hit.primer.id, hit.primer.strand, { shiftExtend: true });
          return;
        }
        this.dragMode = "primer";
        this.dragAnchorPrimer = hit.primer;
        this.store.togglePrimerSelection(hit.primer.id, hit.primer.strand);
        return;
      }
      if (hit?.kind === "feature") {
        if (ev.shiftKey) {
          this.store.extendSelectionTo([hit.arrow.start_bp, hit.arrow.end_bp], {
            targetFeatureId: hit.arrow.feature_id,
          });
          return;
        }
        this.dragMode = "feature";
        this.dragAnchorFeature = hit.arrow;
        this.store.selectFeature(hit.arrow.feature_id, {
          additive: ev.ctrlKey || ev.metaKey,
          selection: [hit.arrow.start_bp, hit.arrow.end_bp],
        });
        return;
      }

      const bp = this.xToBp(x);
      if (ev.shiftKey) {
        const len = Math.max(1, this.lastLayout.sequenceLength);
        this.store.extendSelectionTo([bp, Math.min(len, bp + 1)]);
        return;
      }
      this.dragMode = "select";
      this.dragAnchorBp = bp;
      this.store.setSelection([bp, bp + 1], { recordSnapshot: true });
    });

    this.canvas.addEventListener("mousemove", (ev) => {
      if (!this.lastLayout) {
        return;
      }
      const rect = this.canvas.getBoundingClientRect();
      const x = ev.clientX - rect.left;
      const y = ev.clientY - rect.top;
      if (this.dragMode === "pan" && ((ev.buttons & 1) !== 0 || (ev.buttons & 4) !== 0)) {
        this.hideTooltip();
        this.canvas.style.cursor = "grabbing";
        const dx = x - this.dragStartX;
        const deltaBp = Math.round(dx / Math.max(0.0001, this.lastLayout.pxPerBp));
        const span = this.viewEndBp - this.viewStartBp;
        const len = Math.max(1, this.lastLayout.sequenceLength);
        const s = Math.max(0, Math.min(len - span, this.dragStartViewStart - deltaBp));
        this.viewStartBp = s;
        this.viewEndBp = s + span;
        this.scheduleDraw();
      } else if (this.dragMode === "feature" && this.dragAnchorFeature && (ev.buttons & 1) !== 0) {
        const hit = hitTestLinearMap(this.lastLayout, x, y);
        if (hit?.kind === "feature" && hit.arrow.feature_id !== this.dragAnchorFeature.feature_id) {
          const union = computeFeatureUnionInterval(
            { start: this.dragAnchorFeature.start_bp, end: this.dragAnchorFeature.end_bp },
            { start: hit.arrow.start_bp, end: hit.arrow.end_bp },
            this.lastLayout.sequenceLength,
            this.lastLayout.topology === "circular",
          );
          this.store.selectFeatureRange(
            [this.dragAnchorFeature.feature_id, hit.arrow.feature_id],
            union,
          );
        }
      } else if (this.dragMode === "primer" && this.dragAnchorPrimer && (ev.buttons & 1) !== 0) {
        const hit = hitTestLinearMap(this.lastLayout, x, y);
        if (hit?.kind === "primer" && hit.primer.strand !== this.dragAnchorPrimer.strand) {
          const fwd = this.dragAnchorPrimer.strand === 1 ? this.dragAnchorPrimer : hit.primer;
          const rev = this.dragAnchorPrimer.strand === -1 ? this.dragAnchorPrimer : hit.primer;
          this.store.selectPrimerPair(fwd.id, rev.id);
        }
      } else if (this.dragMode === "select" && (ev.buttons & 1) !== 0) {
        this.hideTooltip();
        const bp = this.xToBp(x);
        this.store.setSelection(
          [Math.min(this.dragAnchorBp, bp), Math.max(this.dragAnchorBp, bp) + 1],
          { updateAnchor: false },
        );
      } else {
        const hit = hitTestLinearMap(this.lastLayout, x, y);
        const nextHoverId = hit?.kind === "enzyme" ? hit.callout.id : null;
        if (nextHoverId !== this.hoveredEnzymeId) {
          this.hoveredEnzymeId = nextHoverId;
          this.scheduleDraw();
        }
        this.canvas.style.cursor = hit ? "pointer" : "crosshair";
        if (hit?.kind === "enzyme") {
          const text = `${hit.enzyme} · ${hit.site} · ${hit.bp + 1} bp · ${hit.overhangType} · ${hit.cutCount} cut(s)`;
          this.showTooltip(x, y, text);
          this.infoEl.textContent = text;
        } else if (hit?.kind === "primer") {
          const p = hit.primer;
          const tmText = p.tm != null ? ` · Tm ${p.tm.toFixed(1)}°C` : "";
          const tailText = p.tail_len > 0 ? ` · 5' tail +${p.tail_len} nt` : "";
          const text = `Primer ${p.name} (${p.strand === 1 ? "+" : "-"}) ${p.start_bp + 1}..${p.end_bp}${tmText}${tailText}`;
          this.showTooltip(x, y, text);
          this.infoEl.textContent = text;
        } else if (hit?.kind === "feature") {
          const f = hit.arrow;
          const text = `${f.label} (${f.feature_type}) · ${f.start_bp + 1}..${f.end_bp} bp`;
          this.showTooltip(x, y, text);
        } else {
          this.hideTooltip();
        }
      }
    });

    this.canvas.addEventListener("mouseleave", () => {
      if (this.hoveredEnzymeId !== null) {
        this.hoveredEnzymeId = null;
        this.scheduleDraw();
      }
      this.hideTooltip();
    });

    this.canvas.addEventListener("mouseup", () => {
      this.dragMode = null;
      this.dragAnchorFeature = null;
      this.dragAnchorPrimer = null;
    });

    this.canvas.addEventListener("contextmenu", (ev) => {
      ev.preventDefault();
      if (!this.lastLayout) {
        return;
      }
      const rect = this.canvas.getBoundingClientRect();
      const x = ev.clientX - rect.left;
      const y = ev.clientY - rect.top;
      const hit = hitTestLinearMap(this.lastLayout, x, y);
      const bp = hit ? hit.bp : this.xToBp(x);
      this.store.openContextMenu({
        x: ev.clientX,
        y: ev.clientY,
        constructId: this.lastLayout.sequenceId,
        bp,
        featureId: hit?.kind === "feature" ? hit.featureId : null,
        primerId: hit?.kind === "primer" ? hit.primerId : null,
        enzyme: hit?.kind === "enzyme" ? hit.enzyme : null,
        targetKind: hit ? hit.kind : "linear_canvas",
      });
    });
  }

  private xToBp(x: number): number {
    if (!this.lastLayout) {
      return 0;
    }
    const rel = (x - this.lastLayout.paddingX) / Math.max(0.0001, this.lastLayout.pxPerBp);
    return Math.max(0, Math.min(this.lastLayout.sequenceLength - 1, Math.round(this.lastLayout.viewStartBp + rel)));
  }

  private renderArmedDigestBar(armed: readonly string[]): void {
    if (armed.length === 0) {
      this.digestBarEl.style.display = "none";
      this.digestBarEl.innerHTML = "";
      return;
    }
    this.digestBarEl.style.display = "inline-flex";
    this.digestBarEl.style.alignItems = "center";
    this.digestBarEl.style.gap = "6px";
    this.digestBarEl.innerHTML = "";
    const badge = document.createElement("span");
    badge.className = "nkl-badge";
    badge.textContent = `Digest: ${armed.join(" + ")}`;
    const clearBtn = document.createElement("button");
    clearBtn.type = "button";
    clearBtn.className = "nkl-btn nkl-btn-xs";
    clearBtn.textContent = "Clear";
    clearBtn.addEventListener("click", () => this.store.clearArmedDigest());
    this.digestBarEl.append(badge, clearBtn);
  }

  scheduleDraw(): void {
    if (this.rafPending) {
      return;
    }
    this.rafPending = true;
    const raf =
      typeof requestAnimationFrame === "function"
        ? requestAnimationFrame
        : (fn: () => void) => setTimeout(fn, 0);
    raf(() => {
      this.rafPending = false;
      this.drawNow();
    });
  }

  drawNow(): void {
    const rec = this.store.getActiveConstruct();
    const wrap = this.canvas.parentElement;
    const width = Math.max(280, wrap?.clientWidth || 560);
    const height = Math.max(220, wrap?.clientHeight || 380);
    const dpr = typeof window !== "undefined" ? Math.min(2, window.devicePixelRatio || 1) : 1;

    if (this.canvas.width !== Math.floor(width * dpr) || this.canvas.height !== Math.floor(height * dpr)) {
      this.canvas.width = Math.floor(width * dpr);
      this.canvas.height = Math.floor(height * dpr);
      this.canvas.style.width = `${width}px`;
      this.canvas.style.height = `${height}px`;
    }
    const ctx = this.canvas.getContext("2d");
    if (!ctx) {
      return;
    }
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

    const state = this.store.getState();
    const dark = state.theme === "dark";
    this.renderArmedDigestBar(state.armedDigestEnzymes);

    if (!rec) {
      const styles = resolveLinearStyles(state.uiConfig, { darkTheme: dark });
      ctx.fillStyle = styles.canvasBg;
      ctx.fillRect(0, 0, width, height);
      return;
    }

    if (this.lastRecordId !== rec.id) {
      this.lastRecordId = rec.id;
      this.viewStartBp = 0;
      this.viewEndBp = rec.current.length;
    }
    this.viewEndBp = Math.min(rec.current.length, Math.max(this.viewStartBp + 1, this.viewEndBp));

    const specs = getEffectiveEnzymeSpecs(state.enzymeCatalog, state.enzymePreset);
    const cuts = state.layers.enzymes
      ? filterRestrictionCutsByPreset(scanRestrictionSitesClient(rec, specs), state.enzymePreset)
      : [];
    const provenanceSpans =
      state.mapColorMode === "ancestor_origin"
        ? state.pedigreeByConstruct[rec.id]?.provenanceSpans ?? computeClientProvenanceSpans(rec)
        : [];
    const layout = buildLinearLayoutGeometry(rec, this.viewStartBp, this.viewEndBp, width, height, {
      selection: state.selection,
      selectedFeatures: state.selectedFeatures,
      selectedPrimers: state.selectedPrimers,
      cutSites: cuts,
      showFeatures: state.layers.features,
      showEnzymes: state.layers.enzymes,
      showPrimers: state.layers.primers,
      uiConfig: state.uiConfig,
      darkTheme: dark,
      colorMode: state.mapColorMode,
      provenanceSpans,
      armedEnzymes: state.armedDigestEnzymes,
      hoveredEnzymeId: this.hoveredEnzymeId,
    });
    this.lastLayout = layout;
    this.infoEl.textContent = `Window: ${layout.viewStartBp + 1}..${layout.viewEndBp} bp (${rec.current.length.toLocaleString()} total) · Alt+Drag pan · Shift+Click extend · Drag select`;
    renderLinearMapCanvas(ctx, layout, { darkTheme: dark, uiConfig: state.uiConfig });
  }

  destroy(): void {
    this.unsubscribe();
    this.resizeObserver?.disconnect();
    if (typeof window !== "undefined" && this.zoomEventHandler) {
      window.removeEventListener("nkl:linear-zoom", this.zoomEventHandler);
    }
  }
}
