// High-speed polar circular plasmid geometry builder and 60-120 FPS Canvas 2D renderer.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type {
  CircularArcFeatureTS,
  EnzymeCalloutTS,
  PlacedLabelTS,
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
  computePrimerPairAmpliconInterval,
  isTechnicalInternalFeature,
  normalizeFeaturePaint,
  pickContrastingTextColor,
} from "../state/selection_math.ts";
import { createDefaultUiConfig, type WorkbenchStore } from "../state/store.ts";
import { computeClientProvenanceSpans } from "./history_dag.ts";
import {
  extractRecordSlice,
  filterRestrictionCutsByPreset,
  getEffectiveEnzymeSpecs,
  getRestrictionEnzymeSpec,
  hexToRgbaString,
  resolveFeatureDisplayColor,
  scanRestrictionSitesClient,
} from "./sequence_editor.ts";

export { computeContrastRatio, normalizeFeaturePaint, pickContrastingTextColor };

const DEG2RAD = Math.PI / 180;
const RAD2DEG = 180 / Math.PI;
const DEFAULT_CIRCULAR_UI_CONFIG = createDefaultUiConfig();

export interface CircularCutInput {
  enzyme: string;
  cut_bp: number;
  site_start?: number;
  site_end?: number;
  cut_count?: number;
  is_unique?: boolean;
  site?: string;
  overhang_type?: "5prime" | "3prime" | "blunt";
  cut_top?: number;
  cut_bottom?: number;
  strand?: 1 | -1;
}

export interface EnzymePillBox {
  x: number;
  y: number;
  width: number;
  height: number;
}

export interface CircularEnzymeCallout extends EnzymeCalloutTS {
  site_start: number;
  site_end: number;
  site: string;
  overhang_type: "5prime" | "3prime" | "blunt";
  cut_top: number;
  cut_bottom: number;
  strand: 1 | -1;
  leaderPoints: Point2DTS[];
  pillBbox: EnzymePillBox;
  visiblePill: boolean;
  armed: boolean;
}

export interface CircularFeatureCallout {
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
  pillBbox: EnzymePillBox;
  selected: boolean;
}

export interface CircularGcBin {
  startAngleRad: number;
  endAngleRad: number;
  gcFraction: number;
}

export interface CircularResolvedStyles {
  darkTheme: boolean;
  canvasBg: string;
  backboneStroke: string;
  ringStrokePx: number;
  featureArcWidthPx: number;
  enzymeTickPx: number;
  labelFontSizePx: number;
  maxVisibleLabels: number;
  colorMode: "feature_type" | "ancestor_origin";
  showGcRing: boolean;
  labelStyle: "radial" | "leader";
  selectionFillHex: string;
  enzymeColor: string;
  primerFwdColor: string;
  primerRevColor: string;
  primerSelectedColor: string;
  primerArrowWidthPx: number;
  showPrimerTails: boolean;
  showPrimerLabels: boolean;
  featureColors: Record<string, string>;
}

export interface CircularLayoutOptions {
  width?: number;
  height?: number;
  zoom?: number;
  rotationDeg?: number;
  panX?: number;
  panY?: number;
  backboneRadius?: number;
  trackWidth?: number;
  trackGap?: number;
  maxLanes?: number;
  selection?: [number, number] | null;
  selectedFeatures?: readonly string[];
  selectedPrimers?: { forwardId?: string | null; reverseId?: string | null };
  cutSites?: readonly CircularCutInput[];
  autoScanEnzymes?: boolean;
  darkTheme?: boolean;
  showFeatures?: boolean;
  showEnzymes?: boolean;
  showPrimers?: boolean;
  showGcRing?: boolean;
  labelStyle?: "radial" | "leader";
  ringStrokePx?: number;
  featureArcWidthPx?: number;
  enzymeTickPx?: number;
  labelFontSizePx?: number;
  maxVisibleLabels?: number;
  colorMode?: "feature_type" | "ancestor_origin";
  provenanceSpans?: readonly ProvenanceSpanTS[];
  ancestorPalette?: readonly string[];
  armedDigestEnzymes?: readonly string[];
  uiConfig?: UiConfigBundleTS;
  canvasBg?: string;
  backboneStroke?: string;
  selectionFillHex?: string;
  enzymeColor?: string;
  featureColors?: Readonly<Record<string, string>>;
  primerColors?: { fwd?: string; rev?: string; selected?: string };
  primerArrowWidthPx?: number;
  showPrimerTails?: boolean;
  showPrimerLabels?: boolean;
}

export interface CircularArcItem extends CircularArcFeatureTS {
  start_rad: number;
  end_rad: number;
  split_intervals: [number, number][];
  selected: boolean;
  effective_fill: string;
  text_color: "#0F172A" | "#FFFFFF";
  halo_color: string;
  label_mode: "curved" | "leader" | "hidden";
}

export interface CircularPrimerItem {
  id: string;
  name: string;
  sequence: string;
  start_bp: number;
  end_bp: number;
  strand: 1 | -1;
  tail_len: number;
  tm?: number | null;
  wraps_origin: boolean;
  start_angle_deg: number;
  end_angle_deg: number;
  radius: number;
  tipX: number;
  tipY: number;
  tailTipX: number;
  tailTipY: number;
  labelX: number;
  labelY: number;
  selected?: boolean;
  color?: string;
}

export interface CircularSelectionArc {
  startBp: number;
  endBp: number;
  wrapsOrigin: boolean;
  startAngleDeg: number;
  endAngleDeg: number;
  startRad: number;
  endRad: number;
}

export interface CircularLayoutGeometry {
  sequenceId: string;
  sequenceName: string;
  sequenceLength: number;
  topology: "linear" | "circular";
  width: number;
  height: number;
  cx: number;
  cy: number;
  rotationDeg: number;
  backboneRadius: number;
  arcs: CircularArcItem[];
  ticks: TickMarkTS[];
  cutTicks: CircularEnzymeCallout[];
  featureCallouts: CircularFeatureCallout[];
  primers: CircularPrimerItem[];
  labels: PlacedLabelTS[];
  selectionArc: CircularSelectionArc | null;
  gcBins: CircularGcBin[];
  styles: CircularResolvedStyles;
}

export type CircularMapHit =
  | {
      kind: "primer";
      id: string;
      name: string;
      bp: number;
      start_bp: number;
      end_bp: number;
      strand: 1 | -1;
      primer: CircularPrimerItem;
    }
  | {
      kind: "feature";
      id: string;
      feature_id: string;
      label: string;
      feature_type: string;
      bp: number;
      start_bp: number;
      end_bp: number;
      strand: 1 | -1;
      feature: CircularArcItem;
    }
  | {
      kind: "enzyme";
      enzyme: string;
      bp: number;
      site: string;
      overhang_type: "5prime" | "3prime" | "blunt";
      cut_count: number;
      is_unique: boolean;
      callout: CircularEnzymeCallout;
    };

export function bpToAngleDeg(bp: number, length: number, rotationDeg = 0): number {
  if (length <= 0) {
    return -90 + rotationDeg;
  }
  return (bp / length) * 360 - 90 + rotationDeg;
}

export function bpToAngleRad(bp: number, length: number, rotationDeg = 0): number {
  return bpToAngleDeg(bp, length, rotationDeg) * DEG2RAD;
}

export function angleRadToBp(angleRad: number, length: number, rotationDeg = 0): number {
  if (length <= 0) {
    return 0;
  }
  let deg = angleRad * RAD2DEG + 90 - rotationDeg;
  deg = ((deg % 360) + 360) % 360;
  return Math.floor((deg / 360) * length) % length;
}

export function pointToBp(
  x: number,
  y: number,
  cx: number,
  cy: number,
  length: number,
  rotationDeg = 0,
): number {
  return angleRadToBp(Math.atan2(y - cy, x - cx), length, rotationDeg);
}

/** Compute circular `[start, end)` drag selection supporting origin wraparound. */
export function computeCircularDragSelection(
  anchorBp: number,
  currentBp: number,
  length: number,
  preferShortestArc = true,
): [number, number] {
  if (length <= 0) {
    return [0, 0];
  }
  const a = ((anchorBp % length) + length) % length;
  const b = ((currentBp % length) + length) % length;
  if (a === b) {
    return [a, (a + 1) % length];
  }
  if (!preferShortestArc) {
    return [a, b];
  }
  const cwSpan = (b - a + length) % length;
  const ccwSpan = (a - b + length) % length;
  return cwSpan <= ccwSpan ? [a, b] : [b, a];
}

function splitCircularInterval(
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

function intervalsOverlap(a: [number, number], b: [number, number]): boolean {
  return a[0] < b[1] && b[0] < a[1];
}

function pickMajorTickStep(length: number): number {
  const candidates = [
    50, 100, 200, 250, 500, 1000, 2000, 2500, 5000, 10000, 20000, 50000,
  ];
  for (const step of candidates) {
    const count = length / step;
    if (count >= 5 && count <= 14) {
      return step;
    }
  }
  return Math.max(100, Math.round(length / 10));
}

function resolvePrimerTm(p: PrimerTS): number | null {
  const syn = p as PrimerTS & { tm_c?: number | null };
  if (typeof p.tm === "number" && Number.isFinite(p.tm)) {
    return p.tm;
  }
  if (typeof syn.tm_c === "number" && Number.isFinite(syn.tm_c)) {
    return syn.tm_c;
  }
  return null;
}

function resolveCircularStyles(options: CircularLayoutOptions): CircularResolvedStyles {
  const cfg = options.uiConfig ?? DEFAULT_CIRCULAR_UI_CONFIG;
  const cm = cfg.circular_map ?? DEFAULT_CIRCULAR_UI_CONFIG.circular_map;
  const pal = cfg.palettes ?? DEFAULT_CIRCULAR_UI_CONFIG.palettes;
  const prm = cfg.primers ?? DEFAULT_CIRCULAR_UI_CONFIG.primers;
  const dark = Boolean(options.darkTheme);

  const featureColors: Record<string, string> = {
    ...DEFAULT_CIRCULAR_UI_CONFIG.palettes.feature_colors,
    ...(pal.feature_colors ?? {}),
    ...(options.featureColors ?? {}),
  };

  return {
    darkTheme: dark,
    canvasBg:
      options.canvasBg ??
      (dark
        ? (pal.canvas_bg_dark || "#0f172a")
        : (pal.canvas_bg_light || "#ffffff")),
    backboneStroke:
      options.backboneStroke ??
      (dark
        ? (pal.backbone_stroke_dark || "#64748b")
        : (pal.backbone_stroke_light || "#334155")),
    ringStrokePx: options.ringStrokePx ?? cm.ring_stroke_px ?? 2.5,
    featureArcWidthPx:
      options.trackWidth ??
      options.featureArcWidthPx ??
      cm.feature_arc_width_px ??
      14.0,
    enzymeTickPx: options.enzymeTickPx ?? cm.enzyme_tick_px ?? 8.0,
    labelFontSizePx: options.labelFontSizePx ?? cm.label_font_size_px ?? 10.0,
    maxVisibleLabels: Math.max(1, options.maxVisibleLabels ?? cm.max_visible_labels ?? 48),
    colorMode: options.colorMode ?? cm.color_mode ?? "feature_type",
    showGcRing: options.showGcRing ?? cm.show_gc_ring ?? false,
    labelStyle: options.labelStyle ?? cm.label_style ?? "leader",
    selectionFillHex: options.selectionFillHex ?? pal.selection_fill_hex ?? "#0ea5e9",
    enzymeColor: options.enzymeColor ?? pal.enzyme_color ?? "#b91c1c",
    primerFwdColor: options.primerColors?.fwd ?? prm.fwd_color ?? "#0284c7",
    primerRevColor: options.primerColors?.rev ?? prm.rev_color ?? "#ea580c",
    primerSelectedColor: options.primerColors?.selected ?? prm.selected_color ?? "#22c55e",
    primerArrowWidthPx: options.primerArrowWidthPx ?? prm.arrow_width_px ?? 3,
    showPrimerTails: options.showPrimerTails ?? prm.show_5prime_tails ?? true,
    showPrimerLabels: options.showPrimerLabels ?? prm.show_labels ?? true,
    featureColors,
  };
}

function buildPolarArrowPath(
  cx: number,
  cy: number,
  rIn: number,
  rOut: number,
  startRad: number,
  endRad: number,
  strand: 1 | -1,
): string {
  const sweep = endRad - startRad;
  const rMid = (rIn + rOut) * 0.5;
  const tipAngleSpan = Math.min(Math.abs(sweep) * 0.38, 12 / Math.max(20, rMid));
  const rInStr = rIn.toFixed(1);
  const rOutStr = rOut.toFixed(1);

  if (strand === 1) {
    const shoulder = endRad - tipAngleSpan;
    const cosS = Math.cos(startRad);
    const sinS = Math.sin(startRad);
    const cosSh = Math.cos(shoulder);
    const sinSh = Math.sin(shoulder);
    const x1 = cx + rOut * cosS;
    const y1 = cy + rOut * sinS;
    const x2 = cx + rOut * cosSh;
    const y2 = cy + rOut * sinSh;
    const xt = cx + rMid * Math.cos(endRad);
    const yt = cy + rMid * Math.sin(endRad);
    const x3 = cx + rIn * cosSh;
    const y3 = cy + rIn * sinSh;
    const x4 = cx + rIn * cosS;
    const y4 = cy + rIn * sinS;
    const bodyLarge = Math.abs(shoulder - startRad) > Math.PI ? 1 : 0;
    return (
      `M${x1.toFixed(1)},${y1.toFixed(1)}` +
      `A${rOutStr},${rOutStr} 0 ${bodyLarge} 1 ${x2.toFixed(1)},${y2.toFixed(1)}` +
      `L${xt.toFixed(1)},${yt.toFixed(1)}` +
      `L${x3.toFixed(1)},${y3.toFixed(1)}` +
      `A${rInStr},${rInStr} 0 ${bodyLarge} 0 ${x4.toFixed(1)},${y4.toFixed(1)}Z`
    );
  }

  const shoulder = startRad + tipAngleSpan;
  const cosSh = Math.cos(shoulder);
  const sinSh = Math.sin(shoulder);
  const cosE = Math.cos(endRad);
  const sinE = Math.sin(endRad);
  const xt = cx + rMid * Math.cos(startRad);
  const yt = cy + rMid * Math.sin(startRad);
  const x1 = cx + rOut * cosSh;
  const y1 = cy + rOut * sinSh;
  const x2 = cx + rOut * cosE;
  const y2 = cy + rOut * sinE;
  const x3 = cx + rIn * cosE;
  const y3 = cy + rIn * sinE;
  const x4 = cx + rIn * cosSh;
  const y4 = cy + rIn * sinSh;
  const bodyLarge = Math.abs(endRad - shoulder) > Math.PI ? 1 : 0;
  return (
    `M${xt.toFixed(1)},${yt.toFixed(1)}` +
    `L${x1.toFixed(1)},${y1.toFixed(1)}` +
    `A${rOutStr},${rOutStr} 0 ${bodyLarge} 1 ${x2.toFixed(1)},${y2.toFixed(1)}` +
    `L${x3.toFixed(1)},${y3.toFixed(1)}` +
    `A${rInStr},${rInStr} 0 ${bodyLarge} 0 ${x4.toFixed(1)},${y4.toFixed(1)}Z`
  );
}

function computeCircularGcBins(
  record: SequenceRecordTS,
  length: number,
  rotationDeg: number,
  bucketCount = 120,
): CircularGcBin[] {
  if (length <= 0) return [];
  const count = Math.min(bucketCount, Math.max(12, length));
  const stepBp = length / count;
  const bins: CircularGcBin[] = [];
  for (let b = 0; b < count; b++) {
    const s = Math.floor(b * stepBp);
    const e = Math.max(s + 1, Math.min(length, Math.floor((b + 1) * stepBp)));
    const sampleStep = Math.max(1, Math.floor((e - s) / 16));
    const slice = extractRecordSlice(record, s, Math.min(e, s + sampleStep * 16));
    let gc = 0;
    let total = 0;
    for (let i = 0; i < slice.length; i++) {
      const ch = slice[i];
      if (ch === "G" || ch === "C" || ch === "g" || ch === "c") gc++;
      total++;
    }
    bins.push({
      startAngleRad: bpToAngleRad(s, length, rotationDeg),
      endAngleRad: bpToAngleRad(e, length, rotationDeg),
      gcFraction: total > 0 ? gc / total : 0.5,
    });
  }
  return bins;
}

/** Pure high-speed polar geometry layout for circular plasmids and constructs. */
export function buildCircularLayoutGeometry(
  record: SequenceRecordTS,
  options: CircularLayoutOptions = {},
): CircularLayoutGeometry {
  const styles = resolveCircularStyles(options);
  const width = options.width ?? 640;
  const height = options.height ?? 640;
  const zoom = Math.max(0.4, options.zoom ?? 1.0);
  const rotationDeg = options.rotationDeg ?? 0;
  const cx = width * 0.5 + (options.panX ?? 0);
  const cy = height * 0.5 + (options.panY ?? 0);
  const length = Math.max(1, record.current.length);
  const baseR = options.backboneRadius ?? Math.min(width, height) * 0.31;
  const backboneRadius = baseR * zoom;
  const trackWidth = Math.max(
    6,
    styles.featureArcWidthPx * Math.min(1.5, Math.sqrt(zoom)),
  );
  const trackGap = Math.max(2, (options.trackGap ?? 4) * Math.min(1.4, Math.sqrt(zoom)));
  const maxLanes = Math.max(1, options.maxLanes ?? 6);
  const selectedSet = new Set(options.selectedFeatures ?? []);
  const showFeatures =
    options.showFeatures ?? options.uiConfig?.circular_map?.show_features ?? true;
  const showEnzymes =
    options.showEnzymes ?? options.uiConfig?.circular_map?.show_enzymes ?? true;
  const showPrimers =
    options.showPrimers ?? options.uiConfig?.circular_map?.show_primers ?? true;

  const provenanceSpans =
    styles.colorMode === "ancestor_origin" && showFeatures && record.current.features.length > 0
      ? (options.provenanceSpans ??
        computeClientProvenanceSpans(
          record,
          options.ancestorPalette
            ? [...options.ancestorPalette]
            : options.uiConfig?.palettes?.ancestor_palette,
        ))
      : undefined;

  // Lane packing across split circular intervals
  const laneOccupied: Array<Array<[number, number]>> = [];
  const arcs: CircularArcItem[] = [];

  if (showFeatures) {
    const fontPxFeat = Math.max(8, styles.labelFontSizePx);
    for (let i = 0; i < record.current.features.length; i++) {
      const feat = record.current.features[i];
      if (isTechnicalInternalFeature(feat)) {
        continue;
      }
      const wrapsOrigin = record.topology === "circular" && feat.start > feat.end;
      const split = splitCircularInterval(feat.start, feat.end, length, record.topology);
      if (split.length === 0) {
        continue;
      }

      let chosenLane = 0;
      while (chosenLane < maxLanes) {
        const occ = laneOccupied[chosenLane];
        if (!occ) {
          laneOccupied[chosenLane] = [];
          break;
        }
        let collides = false;
        for (let sIdx = 0; sIdx < split.length && !collides; sIdx++) {
          const seg = split[sIdx];
          for (let oIdx = 0; oIdx < occ.length; oIdx++) {
            if (intervalsOverlap(seg, occ[oIdx])) {
              collides = true;
              break;
            }
          }
        }
        if (!collides) {
          break;
        }
        chosenLane++;
      }
      const lane = Math.min(chosenLane, maxLanes - 1);
      if (!laneOccupied[lane]) {
        laneOccupied[lane] = [];
      }
      for (const seg of split) {
        laneOccupied[lane].push(seg);
      }

      const outerRadius = Math.max(24, backboneRadius - 8 - lane * (trackWidth + trackGap));
      const innerRadius = Math.max(14, outerRadius - trackWidth);
      const spanBp = wrapsOrigin
        ? length - feat.start + feat.end
        : Math.max(1, feat.end - feat.start);
      const startAngleDeg = bpToAngleDeg(feat.start, length, rotationDeg);
      const endAngleDeg = startAngleDeg + (spanBp / length) * 360;
      const startRad = startAngleDeg * DEG2RAD;
      const endRad = endAngleDeg * DEG2RAD;
      const midRad = (startRad + endRad) * 0.5;
      const rMid = (innerRadius + outerRadius) * 0.5;
      const rawColor = resolveFeatureDisplayColor(
        feat,
        length,
        styles.featureColors,
        styles.colorMode,
        provenanceSpans,
      );
      const selected = selectedSet.has(feat.id);
      const paint = normalizeFeaturePaint(rawColor, styles.canvasBg, styles.darkTheme, selected ? 0.98 : 0.96);
      const labelText = (feat.label || feat.id).slice(0, 18);
      const sweep = Math.max(0.001, endRad - startRad);
      const approxTextW = Math.max(18, labelText.length * fontPxFeat * 0.68);
      const fitsCurvedInside = sweep * rMid >= approxTextW + 10;
      const labelMode: "curved" | "leader" | "hidden" = fitsCurvedInside
        ? "curved"
        : styles.labelStyle === "leader"
          ? "leader"
          : "hidden";

      arcs.push({
        id: `arc_${feat.id}_${i}`,
        feature_id: feat.id,
        label: labelText,
        feature_type: feat.type,
        start_bp: feat.start,
        end_bp: feat.end,
        strand: feat.strand,
        wraps_origin: wrapsOrigin,
        start_angle_deg: startAngleDeg,
        end_angle_deg: endAngleDeg,
        inner_radius: innerRadius,
        outer_radius: outerRadius,
        lane,
        color: paint.fillColor,
        effective_fill: paint.effectiveFill,
        text_color: paint.textColor,
        halo_color: paint.haloColor,
        label_mode: labelMode,
        stroke: selected ? "#F59E0B" : paint.isPaleNormalized ? paint.borderColor : styles.canvasBg,
        arrow_path_d: buildPolarArrowPath(cx, cy, innerRadius, outerRadius, startRad, endRad, feat.strand),
        midpoint: {
          x: cx + rMid * Math.cos(midRad),
          y: cy + rMid * Math.sin(midRad),
        },
        start_rad: startRad,
        end_rad: endRad,
        split_intervals: split,
        selected,
      });
    }
  }

  // Ruler tick marks (all using rotationDeg)
  const ticks: TickMarkTS[] = [];
  const majorStep = pickMajorTickStep(length);
  const minorStep = Math.max(10, Math.floor(majorStep / 2));
  for (let bp = 0; bp < length; bp += minorStep) {
    const isMajor = bp % majorStep === 0;
    const angDeg = bpToAngleDeg(bp, length, rotationDeg);
    const rad = angDeg * DEG2RAD;
    const r1 = backboneRadius - (isMajor ? 4 : 2);
    const r2 = backboneRadius + (isMajor ? 5 : 3);
    const cos = Math.cos(rad);
    const sin = Math.sin(rad);
    ticks.push({
      position_bp: bp,
      label: isMajor ? (bp === 0 ? "1" : String(bp)) : "",
      x1: cx + r1 * cos,
      y1: cy + r1 * sin,
      x2: cx + r2 * cos,
      y2: cy + r2 * sin,
      angle_deg: angDeg,
      is_major: isMajor,
    });
  }

  // Primers on outer rings with lane separation, directional tips, and 5' overhang flap geometry
  const primers: CircularPrimerItem[] = [];
  if (showPrimers) {
    const primerLaneOcc: Array<Array<[number, number]>> = [];
    for (const p of record.current.primers) {
      const wraps = record.topology === "circular" && p.start > p.end;
      const split = splitCircularInterval(p.start, p.end, length, record.topology);
      let pLane = 0;
      while (pLane < 4) {
        const occ = primerLaneOcc[pLane];
        if (!occ) {
          primerLaneOcc[pLane] = [];
          break;
        }
        let collides = false;
        for (const seg of split) {
          for (const o of occ) {
            if (intervalsOverlap(seg, o)) {
              collides = true;
              break;
            }
          }
          if (collides) break;
        }
        if (!collides) break;
        pLane++;
      }
      const lane = Math.min(pLane, 3);
      if (!primerLaneOcc[lane]) {
        primerLaneOcc[lane] = [];
      }
      for (const seg of split) {
        primerLaneOcc[lane].push(seg);
      }

      const radius = backboneRadius + 10 + lane * 8 + (p.strand === -1 ? 3 : 0);
      const spanBp = wraps ? length - p.start + p.end : Math.max(1, p.end - p.start);
      const startAngleDeg = bpToAngleDeg(p.start, length, rotationDeg);
      const endAngleDeg = startAngleDeg + (spanBp / length) * 360;
      const startRad = startAngleDeg * DEG2RAD;
      const endRad = endAngleDeg * DEG2RAD;
      const midRad = (startRad + endRad) * 0.5;

      const threePrimeRad = p.strand === 1 ? endRad : startRad;
      const fivePrimeRad = p.strand === 1 ? startRad : endRad;

      const tipX = cx + radius * Math.cos(threePrimeRad);
      const tipY = cy + radius * Math.sin(threePrimeRad);

      const anchor5X = cx + radius * Math.cos(fivePrimeRad);
      const anchor5Y = cy + radius * Math.sin(fivePrimeRad);
      const tailLen = Math.max(0, p.tail_len ?? 0);
      const flapLen = tailLen > 0 ? Math.min(26, 6 + tailLen * 1.25) : 0;
      const flapAngle = fivePrimeRad + (p.strand === 1 ? -0.45 : 0.45);
      const tailTipX = tailLen > 0 ? anchor5X + flapLen * Math.cos(flapAngle) : anchor5X;
      const tailTipY = tailLen > 0 ? anchor5Y + flapLen * Math.sin(flapAngle) : anchor5Y;

      const labelR = radius + 12 + (tailLen > 0 ? 4 : 0);
      const labelX = cx + labelR * Math.cos(midRad);
      const labelY = cy + labelR * Math.sin(midRad);

      const isSelected = Boolean(
        (p.strand === 1 && options.selectedPrimers?.forwardId === p.id) ||
          (p.strand === -1 && options.selectedPrimers?.reverseId === p.id),
      );

      primers.push({
        id: p.id,
        name: p.name,
        sequence: p.sequence ?? "",
        start_bp: p.start,
        end_bp: p.end,
        strand: p.strand,
        tail_len: tailLen,
        tm: resolvePrimerTm(p),
        wraps_origin: wraps,
        start_angle_deg: startAngleDeg,
        end_angle_deg: endAngleDeg,
        radius,
        tipX,
        tipY,
        tailTipX,
        tailTipY,
        labelX,
        labelY,
        selected: isSelected,
        color: isSelected
          ? styles.primerSelectedColor
          : p.strand === 1
            ? styles.primerFwdColor
            : styles.primerRevColor,
      });
    }
  }

  // Restriction cut ticks + outer callout pill bounding boxes (all using rotationDeg)
  const cutSource = !showEnzymes
    ? []
    : options.cutSites !== undefined
      ? options.cutSites
      : options.autoScanEnzymes
        ? scanRestrictionSitesClient(record)
        : [];

  const armedSet = new Set(
    (options.armedDigestEnzymes ?? []).map((e) => e.trim().toLowerCase()).filter(Boolean),
  );
  const cutTicks: CircularEnzymeCallout[] = [];
  const featureCallouts: CircularFeatureCallout[] = [];
  const labels: PlacedLabelTS[] = [];
  const cutR1 = backboneRadius;
  const cutR2 = backboneRadius + Math.max(4, styles.enzymeTickPx);
  const labelR = backboneRadius + Math.max(24, styles.enzymeTickPx + 20);
  const fontPx = Math.max(8, styles.labelFontSizePx);
  const pillH = Math.max(14, Math.round(fontPx + 6));
  const colorPrimary = styles.darkTheme ? "#E2E8F0" : "#0F172A";
  const maxVisible = styles.maxVisibleLabels;

  interface PillSlot {
    kind: "enzyme" | "feature";
    targetIdx: number;
    labelIdx: number;
    onRight: boolean;
    idealY: number;
    anchorX: number;
    pillW: number;
    tickEndX: number;
    tickEndY: number;
  }
  const rightSlots: PillSlot[] = [];
  const leftSlots: PillSlot[] = [];

  for (let i = 0; i < cutSource.length; i++) {
    const cut = cutSource[i];
    const spec = getRestrictionEnzymeSpec(cut.enzyme);
    const site = cut.site ?? spec?.site ?? "";
    const siteLen = Math.max(1, site.length || 6);
    const siteStart = typeof cut.site_start === "number" ? cut.site_start : cut.cut_bp;
    const siteEnd =
      typeof cut.site_end === "number"
        ? cut.site_end
        : record.topology === "circular"
          ? (siteStart + siteLen) % length
          : Math.min(length, siteStart + siteLen);
    const overhangType: "5prime" | "3prime" | "blunt" =
      cut.overhang_type ??
      (spec
        ? spec.cutTop < spec.cutBottom
          ? "5prime"
          : spec.cutTop > spec.cutBottom
            ? "3prime"
            : "blunt"
        : "blunt");
    const cutTop = cut.cut_top ?? spec?.cutTop ?? 0;
    const cutBottom = cut.cut_bottom ?? spec?.cutBottom ?? 0;
    const strand = cut.strand ?? 1;

    const angDeg = bpToAngleDeg(cut.cut_bp, length, rotationDeg);
    const rad = angDeg * DEG2RAD;
    const cos = Math.cos(rad);
    const sin = Math.sin(rad);
    const anchor: Point2DTS = { x: cx + cutR1 * cos, y: cy + cutR1 * sin };
    const tickEnd: Point2DTS = { x: cx + cutR2 * cos, y: cy + cutR2 * sin };
    const lblId = `cut_lbl_${i}`;
    const visiblePill = i < maxVisible;
    const isArmed = armedSet.has(cut.enzyme.toLowerCase());
    const text = `${cut.enzyme} (${cut.cut_bp + 1})`;
    const pillW = Math.max(46, Math.round(text.length * (fontPx * 0.58) + 12));
    const lx = cx + labelR * cos;
    const ly = cy + labelR * sin;
    const onRight = cos >= 0;
    const pillX = onRight ? lx : lx - pillW;
    const pillY = ly - pillH * 0.5;

    const callout: CircularEnzymeCallout = {
      id: `cut_${cut.enzyme}_${cut.cut_bp}_${i}`,
      enzyme: cut.enzyme,
      cut_bp: cut.cut_bp,
      site_start: siteStart,
      site_end: siteEnd,
      cut_count: cut.cut_count ?? 1,
      is_unique: cut.is_unique ?? false,
      angle_deg: angDeg,
      anchor,
      tick_end: tickEnd,
      label_id: lblId,
      site,
      overhang_type: overhangType,
      cut_top: cutTop,
      cut_bottom: cutBottom,
      strand,
      leaderPoints: [tickEnd, { x: lx, y: ly }],
      pillBbox: { x: pillX, y: pillY, width: pillW, height: pillH },
      visiblePill,
      armed: isArmed,
    };
    const calloutIdx = cutTicks.length;
    cutTicks.push(callout);

    if (visiblePill) {
      const labelIdx = labels.length;
      labels.push({
        id: lblId,
        text,
        kind: "enzyme",
        x: pillX,
        y: pillY,
        width: pillW,
        height: pillH,
        anchor_x: anchor.x,
        anchor_y: anchor.y,
        text_anchor: onRight ? "start" : "end",
        font_size: fontPx,
        font_family: "system-ui, sans-serif",
        font_weight: cut.is_unique || isArmed ? "bold" : "normal",
        color: cut.is_unique || isArmed ? styles.enzymeColor : colorPrimary,
        target_x: lx,
        target_y: ly,
        displacement_px: 0,
        hemisphere: onRight ? "right" : "left",
        source_id: cut.enzyme,
      });

      const slot: PillSlot = {
        kind: "enzyme",
        targetIdx: calloutIdx,
        labelIdx,
        onRight,
        idealY: ly,
        anchorX: lx,
        pillW,
        tickEndX: tickEnd.x,
        tickEndY: tickEnd.y,
      };
      if (onRight) {
        rightSlots.push(slot);
      } else {
        leftSlots.push(slot);
      }
    }
  }

  // External collision-free leader callouts for narrow circular features
  if (styles.labelStyle === "leader") {
    const featLeaderR = backboneRadius + Math.max(18, styles.enzymeTickPx + 14);
    for (let i = 0; i < arcs.length; i++) {
      const arc = arcs[i]!;
      if (arc.label_mode !== "leader") {
        continue;
      }
      if (labels.length >= maxVisible + 24) {
        break;
      }
      const midRad = (arc.start_rad + arc.end_rad) * 0.5;
      const cos = Math.cos(midRad);
      const sin = Math.sin(midRad);
      const anchor = arc.midpoint;
      const lx = cx + featLeaderR * cos;
      const ly = cy + featLeaderR * sin;
      const onRight = cos >= 0;
      const displayLabel = arc.label.length > 18 ? `${arc.label.slice(0, 17)}…` : arc.label;
      const pillW = Math.max(40, Math.round(displayLabel.length * (fontPx * 0.6) + 12));
      const pillX = onRight ? lx : lx - pillW;
      const pillY = ly - pillH * 0.5;
      const fcIdx = featureCallouts.length;
      const lblId = `feat_lbl_${arc.feature_id}_${i}`;
      featureCallouts.push({
        id: lblId,
        feature_id: arc.feature_id,
        label: displayLabel,
        feature_type: arc.feature_type,
        start_bp: arc.start_bp,
        end_bp: arc.end_bp,
        strand: arc.strand,
        fillColor: arc.color,
        effectiveFill: arc.effective_fill,
        borderColor: arc.stroke,
        textColor: arc.text_color,
        anchor,
        leaderPoints: [anchor, { x: lx, y: ly }],
        pillBbox: { x: pillX, y: pillY, width: pillW, height: pillH },
        selected: arc.selected,
      });
      const labelIdx = labels.length;
      labels.push({
        id: lblId,
        text: displayLabel,
        kind: "feature",
        x: pillX,
        y: pillY,
        width: pillW,
        height: pillH,
        anchor_x: anchor.x,
        anchor_y: anchor.y,
        text_anchor: onRight ? "start" : "end",
        font_size: fontPx,
        font_family: "system-ui, sans-serif",
        font_weight: arc.selected ? "bold" : "normal",
        color: arc.text_color,
        target_x: lx,
        target_y: ly,
        displacement_px: 0,
        hemisphere: onRight ? "right" : "left",
        source_id: arc.feature_id,
      });
      const slot: PillSlot = {
        kind: "feature",
        targetIdx: fcIdx,
        labelIdx,
        onRight,
        idealY: ly,
        anchorX: lx,
        pillW,
        tickEndX: anchor.x,
        tickEndY: anchor.y,
      };
      if (onRight) {
        rightSlots.push(slot);
      } else {
        leftSlots.push(slot);
      }
    }
  }

  // Fast O(K log K) hemisphere vertical de-overlapping on visible pills (enzymes + narrow feature leaders)
  const deoverlapHemisphere = (slots: PillSlot[]): void => {
    if (slots.length <= 1) return;
    slots.sort((a, b) => a.idealY - b.idealY);
    let prevBottom = -Infinity;
    for (let i = 0; i < slots.length; i++) {
      const s = slots[i]!;
      const top = Math.max(4, Math.min(height - pillH - 4, Math.max(s.idealY - pillH * 0.5, prevBottom + 2)));
      const centerY = top + pillH * 0.5;
      prevBottom = top + pillH;
      const lbl = labels[s.labelIdx]!;
      const pillX = Math.max(
        4,
        Math.min(width - s.pillW - 4, s.onRight ? s.anchorX : s.anchorX - s.pillW),
      );
      const leaderEndX = s.onRight ? pillX : pillX + s.pillW;
      if (s.kind === "enzyme") {
        const callout = cutTicks[s.targetIdx]!;
        callout.pillBbox = { x: pillX, y: top, width: s.pillW, height: pillH };
        callout.leaderPoints = [
          { x: s.tickEndX, y: s.tickEndY },
          { x: leaderEndX, y: centerY },
        ];
      } else {
        const fc = featureCallouts[s.targetIdx]!;
        fc.pillBbox = { x: pillX, y: top, width: s.pillW, height: pillH };
        fc.leaderPoints = [
          { x: s.tickEndX, y: s.tickEndY },
          { x: leaderEndX, y: centerY },
        ];
      }
      lbl.x = pillX;
      lbl.y = top;
      lbl.target_x = s.onRight ? pillX + 5 : pillX + s.pillW - 5;
      lbl.target_y = centerY;
      lbl.displacement_px = Math.abs(centerY - s.idealY);
    }
  };
  if (styles.labelStyle === "leader") {
    deoverlapHemisphere(rightSlots);
    deoverlapHemisphere(leftSlots);
  }

  // Selection arc (using rotationDeg)
  let selectionArc: CircularSelectionArc | null = null;
  if (options.selection) {
    const [rawS, rawE] = options.selection;
    const s = ((rawS % length) + length) % length;
    const e = rawE === length && rawS < length ? length : ((rawE % length) + length) % length;
    const wrapsOrigin = record.topology === "circular" && s > e;
    const spanBp = wrapsOrigin ? length - s + e : Math.max(1, e - s);
    const sDeg = bpToAngleDeg(s, length, rotationDeg);
    const eDeg = sDeg + (spanBp / length) * 360;
    selectionArc = {
      startBp: s,
      endBp: e,
      wrapsOrigin,
      startAngleDeg: sDeg,
      endAngleDeg: eDeg,
      startRad: sDeg * DEG2RAD,
      endRad: eDeg * DEG2RAD,
    };
  }

  const gcBins = styles.showGcRing
    ? computeCircularGcBins(record, length, rotationDeg)
    : [];

  return {
    sequenceId: record.id,
    sequenceName: record.name || record.id,
    sequenceLength: record.current.length,
    topology: record.topology,
    width,
    height,
    cx,
    cy,
    rotationDeg,
    backboneRadius,
    arcs,
    ticks,
    cutTicks,
    featureCallouts,
    primers,
    labels,
    selectionArc,
    gcBins,
    styles,
  };
}

export function buildCircularScene(
  record: SequenceRecordTS,
  optionsOrWidth: CircularLayoutOptions | number = {},
  height?: number,
  options?: CircularLayoutOptions,
): CircularLayoutGeometry {
  if (typeof optionsOrWidth === "number") {
    return buildCircularLayoutGeometry(record, {
      ...(options ?? {}),
      width: optionsOrWidth,
      height: height ?? optionsOrWidth,
    });
  }
  return buildCircularLayoutGeometry(record, optionsOrWidth);
}

function pointToSegmentDist(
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
    return Math.hypot(px - ax, py - ay);
  }
  const t = Math.max(0, Math.min(1, ((px - ax) * vx + (py - ay) * vy) / lenSq));
  return Math.hypot(px - (ax + t * vx), py - (ay + t * vy));
}

function pointInBox(x: number, y: number, box: EnzymePillBox, pad = 2): boolean {
  return (
    x >= box.x - pad &&
    x <= box.x + box.width + pad &&
    y >= box.y - pad &&
    y <= box.y + box.height + pad
  );
}

export function hitTestCircularFeature(
  layout: CircularLayoutGeometry,
  x: number,
  y: number,
): CircularArcItem | null {
  const dx = x - layout.cx;
  const dy = y - layout.cy;
  const r = Math.hypot(dx, dy);
  const clickDeg = Math.atan2(dy, dx) * RAD2DEG;

  for (const arc of layout.arcs) {
    if (r < arc.inner_radius - 3 || r > arc.outer_radius + 3) {
      continue;
    }
    const span = arc.end_angle_deg - arc.start_angle_deg;
    const rel = ((clickDeg - arc.start_angle_deg) % 360 + 360) % 360;
    if (rel <= span + 1.5 || rel >= 358.5) {
      return arc;
    }
  }
  return null;
}

export function hitTestCircularPrimer(
  geom: CircularLayoutGeometry,
  x: number,
  y: number,
  tolerance = 8,
): CircularPrimerItem | null {
  const dx = x - geom.cx;
  const dy = y - geom.cy;
  const r = Math.hypot(dx, dy);
  const clickDeg = Math.atan2(dy, dx) * RAD2DEG;

  let best: CircularPrimerItem | null = null;
  let bestDist = tolerance;

  for (const p of geom.primers) {
    const tipDist = Math.hypot(x - p.tipX, y - p.tipY);
    if (tipDist <= bestDist + 2) {
      bestDist = Math.max(0, tipDist - 2);
      best = p;
    }

    if (p.tail_len > 0) {
      const fivePrimeRad = (p.strand === 1 ? p.start_angle_deg : p.end_angle_deg) * DEG2RAD;
      const ax = geom.cx + p.radius * Math.cos(fivePrimeRad);
      const ay = geom.cy + p.radius * Math.sin(fivePrimeRad);
      const flapDist = pointToSegmentDist(x, y, ax, ay, p.tailTipX, p.tailTipY);
      if (flapDist <= bestDist) {
        bestDist = flapDist;
        best = p;
      }
    }

    const radialDiff = Math.abs(r - p.radius);
    if (radialDiff <= tolerance) {
      const span = p.end_angle_deg - p.start_angle_deg;
      const padDeg = Math.max(2.0, (tolerance / Math.max(20, p.radius)) * RAD2DEG);
      const rel = ((clickDeg - p.start_angle_deg) % 360 + 360) % 360;
      if ((rel <= span + padDeg || rel >= 360 - padDeg) && radialDiff <= bestDist) {
        bestDist = radialDiff;
        best = p;
      }
    }
  }

  return best;
}

export function hitTestCircularCut(
  layout: CircularLayoutGeometry,
  x: number,
  y: number,
  tolerancePx = 10,
): CircularEnzymeCallout | null {
  // 1. Check outer enzyme label pill bounding boxes first
  for (let i = 0; i < layout.cutTicks.length; i++) {
    const cut = layout.cutTicks[i];
    if (cut.visiblePill && pointInBox(x, y, cut.pillBbox, 2)) {
      return cut;
    }
  }
  // 2. Check tick segments & anchor endpoints
  let best: CircularEnzymeCallout | null = null;
  let bestDist = tolerancePx;
  for (let i = 0; i < layout.cutTicks.length; i++) {
    const cut = layout.cutTicks[i];
    const target = cut.tick_end ?? cut.anchor;
    const d = pointToSegmentDist(x, y, cut.anchor.x, cut.anchor.y, target.x, target.y);
    if (d <= bestDist) {
      bestDist = d;
      best = cut;
    }
  }
  return best;
}

export function hitTestCircularMap(
  layout: CircularLayoutGeometry,
  x: number,
  y: number,
  tolerancePx = 10,
): CircularMapHit | null {
  // 1. Outer enzyme pill hit test
  for (let i = 0; i < layout.cutTicks.length; i++) {
    const cut = layout.cutTicks[i];
    if (cut.visiblePill && pointInBox(x, y, cut.pillBbox, 2)) {
      return {
        kind: "enzyme",
        enzyme: cut.enzyme,
        bp: cut.cut_bp,
        site: cut.site,
        overhang_type: cut.overhang_type,
        cut_count: cut.cut_count,
        is_unique: cut.is_unique,
        callout: cut,
      };
    }
  }

  // 2. Primer hit test
  const primer = hitTestCircularPrimer(layout, x, y, tolerancePx);
  if (primer) {
    return {
      kind: "primer",
      id: primer.id,
      name: primer.name,
      bp: primer.start_bp,
      start_bp: primer.start_bp,
      end_bp: primer.end_bp,
      strand: primer.strand,
      primer,
    };
  }

  // 3. Enzyme tick segment hit test
  const cut = hitTestCircularCut(layout, x, y, tolerancePx);
  if (cut) {
    return {
      kind: "enzyme",
      enzyme: cut.enzyme,
      bp: cut.cut_bp,
      site: cut.site,
      overhang_type: cut.overhang_type,
      cut_count: cut.cut_count,
      is_unique: cut.is_unique,
      callout: cut,
    };
  }

  // 4. Feature arc or feature leader pill hit test
  const feat = hitTestCircularFeature(layout, x, y);
  if (feat) {
    return {
      kind: "feature",
      id: feat.feature_id,
      feature_id: feat.feature_id,
      label: feat.label,
      feature_type: feat.feature_type,
      bp: feat.start_bp,
      start_bp: feat.start_bp,
      end_bp: feat.end_bp,
      strand: feat.strand,
      feature: feat,
    };
  }
  for (const fc of layout.featureCallouts) {
    if (pointInBox(x, y, fc.pillBbox, 2)) {
      const arc = layout.arcs.find((a) => a.feature_id === fc.feature_id);
      if (arc) {
        return {
          kind: "feature",
          id: arc.feature_id,
          feature_id: arc.feature_id,
          label: arc.label,
          feature_type: arc.feature_type,
          bp: arc.start_bp,
          start_bp: arc.start_bp,
          end_bp: arc.end_bp,
          strand: arc.strand,
          feature: arc,
        };
      }
    }
  }

  return null;
}

export function renderCircularMapCanvas(
  ctx: CanvasRenderingContext2D,
  layout: CircularLayoutGeometry,
  options: { darkTheme?: boolean; uiConfig?: UiConfigBundleTS } = {},
): void {
  const styles = layout.styles;
  const dark = options.darkTheme ?? styles.darkTheme;
  const cfg = options.uiConfig;
  const canvasBg = cfg
    ? (dark ? cfg.palettes.canvas_bg_dark : cfg.palettes.canvas_bg_light)
    : styles.canvasBg;
  const backboneStroke = cfg
    ? (dark ? cfg.palettes.backbone_stroke_dark : cfg.palettes.backbone_stroke_light)
    : styles.backboneStroke;
  const ringStrokePx = cfg?.circular_map?.ring_stroke_px ?? styles.ringStrokePx;
  const selectionFillHex = cfg?.palettes?.selection_fill_hex ?? styles.selectionFillHex;
  const enzymeColor = cfg?.palettes?.enzyme_color ?? styles.enzymeColor;
  const labelFontPx = cfg?.circular_map?.label_font_size_px ?? styles.labelFontSizePx;
  const primerArrowW = cfg?.primers?.arrow_width_px ?? styles.primerArrowWidthPx;

  ctx.save();
  ctx.clearRect(0, 0, layout.width, layout.height);

  // Canvas background from TOML palette
  ctx.fillStyle = canvasBg;
  ctx.fillRect(0, 0, layout.width, layout.height);

  // Optional inner GC content ring
  if (layout.gcBins.length > 0 && layout.backboneRadius > 40) {
    const gcBaseR = Math.max(18, layout.backboneRadius - styles.featureArcWidthPx * 2 - 22);
    for (const bin of layout.gcBins) {
      const dev = (bin.gcFraction - 0.5) * 18;
      ctx.beginPath();
      ctx.arc(layout.cx, layout.cy, Math.max(8, gcBaseR + dev), bin.startAngleRad, bin.endAngleRad, false);
      ctx.strokeStyle = bin.gcFraction >= 0.5 ? "rgba(2, 132, 199, 0.55)" : "rgba(217, 119, 6, 0.55)";
      ctx.lineWidth = 3;
      ctx.stroke();
    }
  }

  // Selection sector wedge
  if (layout.selectionArc) {
    const sel = layout.selectionArc;
    ctx.save();
    ctx.beginPath();
    ctx.moveTo(layout.cx, layout.cy);
    ctx.arc(layout.cx, layout.cy, layout.backboneRadius + 14, sel.startRad, sel.endRad, false);
    ctx.closePath();
    ctx.fillStyle = hexToRgbaString(selectionFillHex, dark ? 0.2 : 0.16);
    ctx.fill();
    ctx.strokeStyle = selectionFillHex;
    ctx.lineWidth = 1.5;
    ctx.beginPath();
    ctx.arc(layout.cx, layout.cy, layout.backboneRadius + 4, sel.startRad, sel.endRad, false);
    ctx.stroke();
    ctx.restore();
  }

  // Backbone ring
  ctx.beginPath();
  ctx.arc(layout.cx, layout.cy, layout.backboneRadius, 0, Math.PI * 2);
  ctx.strokeStyle = backboneStroke;
  ctx.lineWidth = ringStrokePx;
  ctx.stroke();

  // Ticks & ruler coordinates (already rotated by layout.rotationDeg)
  ctx.font = `${Math.max(8, labelFontPx)}px system-ui, sans-serif`;
  ctx.fillStyle = dark ? "#94A3B8" : "#475569";
  ctx.strokeStyle = dark ? "#475569" : "#94A3B8";
  ctx.lineWidth = 1;
  for (const tick of layout.ticks) {
    ctx.beginPath();
    ctx.moveTo(tick.x1, tick.y1);
    ctx.lineTo(tick.x2, tick.y2);
    ctx.stroke();
    if (tick.is_major && tick.label && tick.angle_deg !== undefined && tick.angle_deg !== null) {
      const rad = tick.angle_deg * DEG2RAD;
      const lr = layout.backboneRadius + 15;
      const tx = layout.cx + lr * Math.cos(rad);
      const ty = layout.cy + lr * Math.sin(rad);
      ctx.textAlign = Math.cos(rad) >= 0.15 ? "left" : Math.cos(rad) <= -0.15 ? "right" : "center";
      ctx.textBaseline = "middle";
      ctx.fillText(tick.label, tx, ty);
    }
  }

  // Features (polar directional wedges)
  for (const arc of layout.arcs) {
    const rIn = arc.inner_radius;
    const rOut = arc.outer_radius;
    const rMid = (rIn + rOut) * 0.5;
    const sweep = arc.end_rad - arc.start_rad;
    const tipSpan = Math.min(Math.abs(sweep) * 0.35, 11 / Math.max(20, rMid));

    ctx.beginPath();
    if (arc.strand === 1) {
      const shoulder = arc.end_rad - tipSpan;
      ctx.arc(layout.cx, layout.cy, rOut, arc.start_rad, shoulder, false);
      ctx.lineTo(layout.cx + rMid * Math.cos(arc.end_rad), layout.cy + rMid * Math.sin(arc.end_rad));
      ctx.arc(layout.cx, layout.cy, rIn, shoulder, arc.start_rad, true);
    } else {
      const shoulder = arc.start_rad + tipSpan;
      ctx.moveTo(layout.cx + rMid * Math.cos(arc.start_rad), layout.cy + rMid * Math.sin(arc.start_rad));
      ctx.arc(layout.cx, layout.cy, rOut, shoulder, arc.end_rad, false);
      ctx.arc(layout.cx, layout.cy, rIn, arc.end_rad, shoulder, true);
    }
    ctx.closePath();
    ctx.fillStyle = arc.color;
    ctx.globalAlpha = arc.selected ? 0.98 : 0.96;
    ctx.fill();
    ctx.globalAlpha = 1;
    ctx.lineWidth = arc.selected ? 2.4 : arc.stroke !== canvasBg ? 1.4 : 1;
    ctx.strokeStyle = arc.selected ? "#F59E0B" : arc.stroke;
    ctx.stroke();

    if (arc.label_mode === "curved") {
      const labelText = arc.label.slice(0, 18);
      const fontSpec = `bold ${Math.max(8, labelFontPx)}px system-ui, sans-serif`;
      ctx.save();
      ctx.font = fontSpec;
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      const widths = Array.from(labelText).map((ch) => ctx.measureText(ch).width + 0.6);
      const totalWidthPx = widths.reduce((a, b) => a + b, 0);
      if (totalWidthPx <= sweep * rMid * 0.96) {
        const midRad = (arc.start_rad + arc.end_rad) * 0.5;
        const bottomHalf = Math.sin(midRad) > 0.15;
        const totalAngle = totalWidthPx / Math.max(12, rMid);
        let curAngle = bottomHalf ? midRad + totalAngle * 0.5 : midRad - totalAngle * 0.5;
        for (let ci = 0; ci < labelText.length; ci += 1) {
          const ch = labelText[ci]!;
          const cw = widths[ci]!;
          const stepRad = cw / Math.max(12, rMid);
          const charAngle = bottomHalf ? curAngle - stepRad * 0.5 : curAngle + stepRad * 0.5;
          curAngle = bottomHalf ? curAngle - stepRad : curAngle + stepRad;
          const gx = layout.cx + rMid * Math.cos(charAngle);
          const gy = layout.cy + rMid * Math.sin(charAngle);
          ctx.save();
          ctx.translate(gx, gy);
          ctx.rotate(charAngle + (bottomHalf ? -Math.PI * 0.5 : Math.PI * 0.5));
          ctx.strokeStyle = arc.halo_color;
          ctx.lineWidth = 2.4;
          ctx.lineJoin = "round";
          ctx.strokeText(ch, 0, 0);
          ctx.fillStyle = arc.text_color;
          ctx.fillText(ch, 0, 0);
          ctx.restore();
        }
      }
      ctx.restore();
    }
  }

  // External collision-free leader callouts for narrow features
  for (const fc of layout.featureCallouts) {
    if (fc.leaderPoints.length >= 2) {
      ctx.beginPath();
      ctx.moveTo(fc.leaderPoints[0]!.x, fc.leaderPoints[0]!.y);
      for (let k = 1; k < fc.leaderPoints.length; k += 1) {
        ctx.lineTo(fc.leaderPoints[k]!.x, fc.leaderPoints[k]!.y);
      }
      ctx.strokeStyle = fc.selected ? "#F59E0B" : dark ? "rgba(148,163,184,0.75)" : "rgba(51,65,85,0.65)";
      ctx.lineWidth = fc.selected ? 1.6 : 1;
      ctx.stroke();
    }
    const b = fc.pillBbox;
    ctx.fillStyle = fc.effectiveFill;
    ctx.strokeStyle = fc.selected ? "#F59E0B" : fc.borderColor;
    ctx.lineWidth = fc.selected ? 1.8 : 1.1;
    ctx.fillRect(b.x, b.y, b.width, b.height);
    ctx.strokeRect(b.x, b.y, b.width, b.height);

    ctx.fillStyle = fc.textColor;
    ctx.font = `${fc.selected ? "bold " : "600 "}${Math.max(8, labelFontPx)}px system-ui, sans-serif`;
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText(fc.label, b.x + b.width * 0.5, b.y + b.height * 0.5);
  }

  // Restriction cut ticks, leader lines, & outer pill callouts
  for (const cut of layout.cutTicks) {
    if (!cut.tick_end) continue;
    const isHighlight = cut.is_unique || cut.armed;
    const tickColor = isHighlight ? enzymeColor : dark ? "#94A3B8" : "#475569";

    ctx.beginPath();
    ctx.moveTo(cut.anchor.x, cut.anchor.y);
    ctx.lineTo(cut.tick_end.x, cut.tick_end.y);
    ctx.strokeStyle = tickColor;
    ctx.lineWidth = isHighlight ? 1.8 : 1;
    ctx.stroke();

    if (cut.visiblePill) {
      if (cut.leaderPoints.length >= 2) {
        ctx.beginPath();
        ctx.moveTo(cut.leaderPoints[0].x, cut.leaderPoints[0].y);
        for (let k = 1; k < cut.leaderPoints.length; k++) {
          ctx.lineTo(cut.leaderPoints[k].x, cut.leaderPoints[k].y);
        }
        ctx.strokeStyle = cut.armed ? enzymeColor : dark ? "rgba(148,163,184,0.65)" : "rgba(100,116,139,0.55)";
        ctx.lineWidth = cut.armed ? 1.4 : 0.9;
        ctx.stroke();
      }

      const b = cut.pillBbox;
      ctx.fillStyle = cut.armed
        ? hexToRgbaString(enzymeColor, 0.18)
        : dark
          ? "rgba(15, 23, 42, 0.88)"
          : "rgba(255, 255, 255, 0.92)";
      ctx.strokeStyle = cut.armed ? enzymeColor : cut.is_unique ? enzymeColor : dark ? "#475569" : "#CBD5E1";
      ctx.lineWidth = cut.armed ? 1.6 : 1;
      ctx.fillRect(b.x, b.y, b.width, b.height);
      ctx.strokeRect(b.x, b.y, b.width, b.height);

      ctx.fillStyle = cut.is_unique || cut.armed ? enzymeColor : dark ? "#E2E8F0" : "#0F172A";
      ctx.font = `${cut.is_unique || cut.armed ? "bold " : ""}${Math.max(8, labelFontPx)}px system-ui, sans-serif`;
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      ctx.fillText(`${cut.enzyme} (${cut.cut_bp + 1})`, b.x + b.width * 0.5, b.y + b.height * 0.5);
    }
  }

  // Primers (using rotation-aware precomputed start_angle_deg / end_angle_deg & TOML arrow_width_px)
  const baseShaftW = Math.max(1.5, Math.min(6, primerArrowW * 0.6));
  const headHalfW = Math.max(3.2, Math.min(8, primerArrowW * 0.72));
  for (let idx = 0; idx < layout.primers.length; idx++) {
    const p = layout.primers[idx];
    const sRad = p.start_angle_deg * DEG2RAD;
    const eRad = p.end_angle_deg * DEG2RAD;
    const strokeColor = p.color ?? (p.selected ? styles.primerSelectedColor : p.strand === 1 ? styles.primerFwdColor : styles.primerRevColor);

    if (p.selected) {
      ctx.beginPath();
      ctx.arc(layout.cx, layout.cy, p.radius, sRad, eRad, false);
      ctx.strokeStyle = hexToRgbaString(styles.primerSelectedColor, 0.35);
      ctx.lineWidth = baseShaftW + 4.5;
      ctx.stroke();
    }

    ctx.beginPath();
    ctx.arc(layout.cx, layout.cy, p.radius, sRad, eRad, false);
    ctx.strokeStyle = strokeColor;
    ctx.lineWidth = p.selected ? baseShaftW + 1 : baseShaftW;
    ctx.stroke();

    const threePrimeRad = p.strand === 1 ? eRad : sRad;
    const tx = p.strand === 1 ? -Math.sin(threePrimeRad) : Math.sin(threePrimeRad);
    const ty = p.strand === 1 ? Math.cos(threePrimeRad) : -Math.cos(threePrimeRad);
    const rx = Math.cos(threePrimeRad);
    const ry = Math.sin(threePrimeRad);
    const headLen = 6.5;
    ctx.beginPath();
    ctx.moveTo(p.tipX - tx * headLen + rx * headHalfW, p.tipY - ty * headLen + ry * headHalfW);
    ctx.lineTo(p.tipX, p.tipY);
    ctx.lineTo(p.tipX - tx * headLen - rx * headHalfW, p.tipY - ty * headLen - ry * headHalfW);
    ctx.strokeStyle = strokeColor;
    ctx.lineWidth = p.selected ? 2.6 : 2;
    ctx.stroke();

    if (styles.showPrimerTails && p.tail_len > 0) {
      const fivePrimeRad = p.strand === 1 ? sRad : eRad;
      const ax = layout.cx + p.radius * Math.cos(fivePrimeRad);
      const ay = layout.cy + p.radius * Math.sin(fivePrimeRad);
      ctx.beginPath();
      ctx.moveTo(ax, ay);
      ctx.lineTo(p.tailTipX, p.tailTipY);
      ctx.strokeStyle = strokeColor;
      ctx.lineWidth = 2;
      ctx.stroke();

      ctx.beginPath();
      ctx.arc(p.tailTipX, p.tailTipY, 2.2, 0, Math.PI * 2);
      ctx.fillStyle = strokeColor;
      ctx.fill();
    }

    if (styles.showPrimerLabels && idx < 24 && layout.backboneRadius >= 70) {
      ctx.save();
      ctx.fillStyle = strokeColor;
      ctx.font = `${p.selected ? "bold " : ""}${Math.max(8, labelFontPx)}px system-ui, sans-serif`;
      const midRad = (sRad + eRad) * 0.5;
      ctx.textAlign = Math.cos(midRad) >= 0.1 ? "left" : Math.cos(midRad) <= -0.1 ? "right" : "center";
      ctx.textBaseline = "middle";
      const suffix = p.tail_len > 0 ? ` (+${p.tail_len})` : "";
      ctx.fillText(`${p.name}${suffix}`, p.labelX, p.labelY);
      ctx.restore();
    }
  }

  // Center construct badge
  ctx.textAlign = "center";
  ctx.textBaseline = "middle";
  ctx.fillStyle = dark ? "#F8FAFC" : "#0F172A";
  ctx.font = "bold 14px system-ui, sans-serif";
  ctx.fillText(layout.sequenceName, layout.cx, layout.cy - 10);
  ctx.fillStyle = dark ? "#94A3B8" : "#475569";
  ctx.font = "12px ui-monospace, monospace";
  ctx.fillText(
    `${layout.sequenceLength.toLocaleString()} bp · ${layout.topology}`,
    layout.cx,
    layout.cy + 10,
  );

  // Expose live geometry & TOML style diagnostics for visual audits
  if (ctx.canvas) {
    const canvasAny = ctx.canvas as unknown as Record<string, unknown>;
    canvasAny.__nklLastGeometry = {
      viewMode: "circular",
      width: layout.width,
      height: layout.height,
      cx: layout.cx,
      cy: layout.cy,
      backboneRadius: layout.backboneRadius,
      featureCount: layout.arcs.length,
      primerCount: layout.primers.length,
      enzymeCount: layout.cutTicks.length,
      visibleLabelCount: layout.labels.length,
      arcs: layout.arcs.map((a) => ({
        feature_id: a.feature_id,
        type: a.feature_type,
        color: a.color,
        midpoint: a.midpoint,
      })),
      cutTicks: layout.cutTicks.map((c) => ({
        enzyme: c.enzyme,
        bp: c.cut_bp,
        site: c.site,
        pillBbox: c.pillBbox,
        visiblePill: c.visiblePill,
      })),
    };
    canvasAny.__nklLastStyles = {
      theme: dark ? "dark" : "light",
      canvasBg,
      backboneStroke,
      ringStrokePx,
      featureArcWidthPx: styles.featureArcWidthPx,
      enzymeTickPx: styles.enzymeTickPx,
      labelFontSizePx: labelFontPx,
      maxVisibleLabels: styles.maxVisibleLabels,
      colorMode: styles.colorMode,
      selectionFillHex,
      enzymeColor,
      primerFwdColor: styles.primerFwdColor,
      primerRevColor: styles.primerRevColor,
      primerSelectedColor: styles.primerSelectedColor,
      primerArrowWidthPx: primerArrowW,
      featureColors: styles.featureColors,
      renderedArcColors: layout.arcs.map((a) => a.color),
    };
  }

  ctx.restore();
}

export function renderCircularMap(
  ctx: CanvasRenderingContext2D,
  layout: CircularLayoutGeometry,
  options: { darkTheme?: boolean; uiConfig?: UiConfigBundleTS } = {},
): void {
  renderCircularMapCanvas(ctx, layout, options);
}

function escapeXml(text: string): string {
  return text
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

export function renderCircularMapSvg(layout: CircularLayoutGeometry): string {
  const s = layout.styles;
  const defs: string[] = [];
  const arcMarkup: string[] = [];
  for (let i = 0; i < layout.arcs.length; i++) {
    const arc = layout.arcs[i]!;
    arcMarkup.push(
      `<path d="${arc.arrow_path_d}" fill="${escapeXml(arc.color)}" fill-opacity="${arc.selected ? "0.98" : "0.96"}" stroke="${escapeXml(arc.stroke)}" stroke-width="${arc.selected ? "2" : "1.1"}"/>`,
    );
    if (arc.label_mode === "curved") {
      const rMid = (arc.inner_radius + arc.outer_radius) * 0.5;
      const midRad = (arc.start_rad + arc.end_rad) * 0.5;
      const bottomHalf = Math.sin(midRad) > 0.15;
      const a0 = bottomHalf ? arc.end_rad : arc.start_rad;
      const a1 = bottomHalf ? arc.start_rad : arc.end_rad;
      const x0 = layout.cx + rMid * Math.cos(a0);
      const y0 = layout.cy + rMid * Math.sin(a0);
      const x1 = layout.cx + rMid * Math.cos(a1);
      const y1 = layout.cy + rMid * Math.sin(a1);
      const largeArc = Math.abs(arc.end_rad - arc.start_rad) > Math.PI ? 1 : 0;
      const sweepFlag = bottomHalf ? 0 : 1;
      const pathId = `arc_tp_${i}`;
      defs.push(
        `<path id="${pathId}" d="M ${x0.toFixed(1)} ${y0.toFixed(1)} A ${rMid.toFixed(1)} ${rMid.toFixed(1)} 0 ${largeArc} ${sweepFlag} ${x1.toFixed(1)} ${y1.toFixed(1)}" />`,
      );
      arcMarkup.push(
        `<text font-family="system-ui, sans-serif" font-size="${s.labelFontSizePx}" font-weight="bold" fill="${escapeXml(arc.text_color)}" dominant-baseline="central"><textPath href="#${pathId}" startOffset="50%" text-anchor="middle">${escapeXml(arc.label.slice(0, 18))}</textPath></text>`,
      );
    }
  }
  const parts: string[] = [
    `<svg xmlns="http://www.w3.org/2000/svg" width="${layout.width}" height="${layout.height}" viewBox="0 0 ${layout.width} ${layout.height}">`,
    ...(defs.length > 0 ? [`<defs>${defs.join("")}</defs>`] : []),
    `<rect width="${layout.width}" height="${layout.height}" fill="${escapeXml(s.canvasBg)}"/>`,
    `<circle cx="${layout.cx}" cy="${layout.cy}" r="${layout.backboneRadius}" fill="none" stroke="${escapeXml(s.backboneStroke)}" stroke-width="${s.ringStrokePx}"/>`,
    ...arcMarkup,
  ];
  for (const fc of layout.featureCallouts) {
    if (fc.leaderPoints.length >= 2) {
      const pts = fc.leaderPoints.map((p) => `${p.x.toFixed(1)},${p.y.toFixed(1)}`).join(" ");
      parts.push(
        `<polyline points="${pts}" fill="none" stroke="${escapeXml(fc.borderColor)}" stroke-width="1"/>`,
      );
    }
    const b = fc.pillBbox;
    parts.push(
      `<rect x="${b.x.toFixed(1)}" y="${b.y.toFixed(1)}" width="${b.width}" height="${b.height}" rx="3" fill="${escapeXml(fc.effectiveFill)}" stroke="${escapeXml(fc.borderColor)}" stroke-width="1.1"/>`,
      `<text x="${(b.x + b.width * 0.5).toFixed(1)}" y="${(b.y + b.height * 0.5 + 3).toFixed(1)}" text-anchor="middle" font-family="system-ui, sans-serif" font-size="${s.labelFontSizePx}" font-weight="600" fill="${escapeXml(fc.textColor)}">${escapeXml(fc.label)}</text>`,
    );
  }
  for (const cut of layout.cutTicks) {
    if (!cut.tick_end) continue;
    const col = cut.is_unique || cut.armed ? s.enzymeColor : "#475569";
    parts.push(
      `<line x1="${cut.anchor.x.toFixed(1)}" y1="${cut.anchor.y.toFixed(1)}" x2="${cut.tick_end.x.toFixed(1)}" y2="${cut.tick_end.y.toFixed(1)}" stroke="${escapeXml(col)}" stroke-width="1.2"/>`,
    );
    if (cut.visiblePill) {
      const b = cut.pillBbox;
      parts.push(
        `<rect x="${b.x.toFixed(1)}" y="${b.y.toFixed(1)}" width="${b.width}" height="${b.height}" rx="3" fill="${escapeXml(s.canvasBg)}" stroke="${escapeXml(col)}" stroke-width="0.9"/>`,
        `<text x="${(b.x + b.width * 0.5).toFixed(1)}" y="${(b.y + b.height * 0.5 + 3).toFixed(1)}" text-anchor="middle" font-family="system-ui, sans-serif" font-size="${s.labelFontSizePx}" fill="${escapeXml(col)}">${escapeXml(cut.enzyme)} (${cut.cut_bp + 1})</text>`,
      );
    }
  }
  parts.push(
    `<text x="${layout.cx}" y="${layout.cy - 6}" text-anchor="middle" font-family="system-ui, sans-serif" font-size="14" font-weight="bold" fill="${s.darkTheme ? "#F8FAFC" : "#0F172A"}">${escapeXml(layout.sequenceName)}</text>`,
    `<text x="${layout.cx}" y="${layout.cy + 12}" text-anchor="middle" font-family="monospace" font-size="12" fill="${s.darkTheme ? "#94A3B8" : "#475569"}">${layout.sequenceLength.toLocaleString()} bp · ${layout.topology}</text>`,
    "</svg>",
  );
  return parts.join("");
}

export class CircularMapViewer {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private canvas: HTMLCanvasElement;
  private toolbarEl: HTMLElement;
  private cutsToggleBtn: HTMLButtonElement;
  private armedBadgeEl: HTMLElement;
  private tooltipEl: HTMLElement;
  private hoverEl: HTMLElement;
  private zoom: number;
  private panX: number;
  private panY: number;
  private isPanning: boolean;
  private panStartX: number;
  private panStartY: number;
  private rotationDeg: number;
  private showUniqueCutsOnly: boolean;
  private lastEnzymePreset: string;
  private lastLayout: CircularLayoutGeometry | null;
  private dragAnchorBp: number | null;
  private dragAnchorFeature: CircularArcItem | null;
  private dragAnchorPrimer: CircularPrimerItem | null;
  private rotatingWithAlt: boolean;
  private lastRotateAngle: number;
  private rafPending: boolean;
  private unsubscribe: () => void;
  private resizeObserver: ResizeObserver | null;

  constructor(container: HTMLElement, store: WorkbenchStore) {
    this.container = container;
    this.store = store;
    this.zoom = 1.0;
    this.panX = 0;
    this.panY = 0;
    this.isPanning = false;
    this.panStartX = 0;
    this.panStartY = 0;
    this.rotationDeg = 0;
    this.lastEnzymePreset = store.getState().enzymePreset;
    this.showUniqueCutsOnly = this.lastEnzymePreset === "unique" || this.lastEnzymePreset === "common_6";
    this.lastLayout = null;
    this.dragAnchorBp = null;
    this.dragAnchorFeature = null;
    this.dragAnchorPrimer = null;
    this.rotatingWithAlt = false;
    this.lastRotateAngle = 0;
    this.rafPending = false;

    this.container.innerHTML = "";
    this.container.classList.add("nkl-circular-viewer");

    this.toolbarEl = document.createElement("div");
    this.toolbarEl.className = "nkl-subtoolbar";

    const zoomIn = this.makeBtn("+ Zoom", () => {
      this.zoom = Math.min(4.0, this.zoom * 1.18);
      this.scheduleDraw();
    });
    const zoomOut = this.makeBtn("- Zoom", () => {
      this.zoom = Math.max(0.5, this.zoom / 1.18);
      this.scheduleDraw();
    });
    const resetView = this.makeBtn("Reset View", () => {
      this.zoom = 1.0;
      this.panX = 0;
      this.panY = 0;
      this.rotationDeg = 0;
      this.scheduleDraw();
    });
    const cutsToggle = this.makeBtn(
      this.showUniqueCutsOnly ? "Unique Cuts: ON" : "All Cuts",
      () => {
        this.showUniqueCutsOnly = !this.showUniqueCutsOnly;
        const nextPreset = this.showUniqueCutsOnly ? "unique" : "all";
        this.lastEnzymePreset = nextPreset;
        this.store.setEnzymePreset(nextPreset);
        cutsToggle.textContent = this.showUniqueCutsOnly ? "Unique Cuts: ON" : "All Cuts";
        this.scheduleDraw();
      },
    );
    this.cutsToggleBtn = cutsToggle;

    this.armedBadgeEl = document.createElement("span");
    this.armedBadgeEl.className = "nkl-armed-digest-bar";
    this.armedBadgeEl.hidden = true;
    this.armedBadgeEl.style.display = "none";
    this.armedBadgeEl.style.alignItems = "center";
    this.armedBadgeEl.style.gap = "4px";

    this.hoverEl = document.createElement("span");
    this.hoverEl.className = "nkl-inline-status";
    this.hoverEl.textContent = "Drag to select · Shift+Click extend · Alt+Drag rotate · Wheel zoom";
    this.toolbarEl.append(zoomIn, zoomOut, resetView, cutsToggle, this.armedBadgeEl, this.hoverEl);

    const canvasWrap = document.createElement("div");
    canvasWrap.className = "nkl-canvas-wrap";
    canvasWrap.style.position = "relative";
    this.canvas = document.createElement("canvas");
    this.canvas.className = "nkl-canvas";

    this.tooltipEl = document.createElement("div");
    this.tooltipEl.className = "nkl-map-tooltip";
    this.tooltipEl.style.position = "absolute";
    this.tooltipEl.style.pointerEvents = "none";
    this.tooltipEl.style.display = "none";
    this.tooltipEl.style.zIndex = "20";
    this.tooltipEl.style.padding = "4px 8px";
    this.tooltipEl.style.borderRadius = "5px";
    this.tooltipEl.style.border = "1px solid var(--border)";
    this.tooltipEl.style.background = "var(--surface)";
    this.tooltipEl.style.color = "var(--fg)";
    this.tooltipEl.style.fontSize = "11px";
    this.tooltipEl.style.boxShadow = "0 4px 14px rgba(15, 23, 42, 0.2)";
    this.tooltipEl.style.whiteSpace = "nowrap";

    canvasWrap.append(this.canvas, this.tooltipEl);

    this.container.append(this.toolbarEl, canvasWrap);
    this.attachEvents();

    this.unsubscribe = this.store.subscribe(() => this.scheduleDraw());
    this.resizeObserver =
      typeof ResizeObserver !== "undefined"
        ? new ResizeObserver(() => this.scheduleDraw())
        : null;
    this.resizeObserver?.observe(canvasWrap);
    this.scheduleDraw();
  }

  private makeBtn(text: string, onClick: () => void): HTMLButtonElement {
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = "nkl-btn nkl-btn-sm";
    btn.textContent = text;
    btn.addEventListener("click", onClick);
    return btn;
  }

  private canvasCoords(ev: MouseEvent): Point2DTS {
    const rect = this.canvas.getBoundingClientRect();
    return { x: ev.clientX - rect.left, y: ev.clientY - rect.top };
  }

  private hideTooltip(): void {
    this.tooltipEl.style.display = "none";
  }

  private showEnzymeTooltip(hit: Extract<CircularMapHit, { kind: "enzyme" }>, pt: Point2DTS): void {
    const overhangTxt =
      hit.overhang_type === "5prime"
        ? "5'-overhang"
        : hit.overhang_type === "3prime"
          ? "3'-overhang"
          : "blunt";
    const motif = hit.site || "—";
    this.tooltipEl.textContent = `${hit.enzyme} · ${motif} · ${hit.bp + 1} bp · ${overhangTxt} · ${hit.cut_count}x`;
    const maxW = this.lastLayout ? this.lastLayout.width - 180 : 400;
    const maxH = this.lastLayout ? this.lastLayout.height - 32 : 400;
    this.tooltipEl.style.left = `${Math.max(8, Math.min(maxW, Math.round(pt.x + 12)))}px`;
    this.tooltipEl.style.top = `${Math.max(8, Math.min(maxH, Math.round(pt.y + 12)))}px`;
    this.tooltipEl.style.display = "block";
  }

  private updateArmedBadge(): void {
    const armed = this.store.getState().armedDigestEnzymes;
    if (armed.length === 0) {
      this.armedBadgeEl.hidden = true;
      this.armedBadgeEl.style.display = "none";
      this.armedBadgeEl.innerHTML = "";
      return;
    }
    this.armedBadgeEl.hidden = false;
    this.armedBadgeEl.style.display = "inline-flex";
    this.armedBadgeEl.innerHTML =
      `<span class="nkl-badge">${armed.join(" + ")}</span>` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-armed-action="gel">Gel</button>` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-armed-action="clear" title="Clear armed digest">×</button>`;

    this.armedBadgeEl.querySelector('[data-armed-action="gel"]')?.addEventListener("click", () => {
      const rec = this.store.getActiveConstruct();
      if (!rec) return;
      const wanted = new Set(armed.map((e) => e.toLowerCase()));
      const cuts = scanRestrictionSitesClient(rec).filter((c) => wanted.has(c.enzyme.toLowerCase()));
      const len = Math.max(1, rec.current.length);
      const pts = Array.from(new Set(cuts.map((c) => c.cut_bp))).sort((a, b) => a - b);
      const sizes: number[] = [];
      if (pts.length === 0) {
        sizes.push(len);
      } else if (rec.topology === "circular") {
        if (pts.length === 1) sizes.push(len);
        else {
          for (let i = 0; i < pts.length; i++) {
            const a = pts[i];
            const b = pts[(i + 1) % pts.length];
            sizes.push(b > a ? b - a : len - a + b);
          }
        }
      } else {
        const all = [0, ...pts, len];
        for (let i = 0; i < all.length - 1; i++) {
          if (all[i + 1] > all[i]) sizes.push(all[i + 1] - all[i]);
        }
      }
      this.store.setDigestPreviewLanes([
        { id: "uncut", name: `${rec.name || rec.id} (uncut)`, fragmentSizesBp: [len] },
        { id: "armed_digest", name: armed.join("+"), fragmentSizesBp: sizes },
      ]);
      this.store.setActivePane("gel", "secondary");
    });
    this.armedBadgeEl.querySelector('[data-armed-action="clear"]')?.addEventListener("click", () => {
      this.store.clearArmedDigest();
    });
  }

  private attachEvents(): void {
    this.canvas.addEventListener(
      "wheel",
      (ev) => {
        ev.preventDefault();
        const factor = ev.deltaY < 0 ? 1.15 : 1 / 1.15;
        const newZoom = Math.max(0.35, Math.min(8.0, this.zoom * factor));
        const pt = this.canvasCoords(ev);
        const cx = (this.lastLayout?.width ?? 600) * 0.5 + this.panX;
        const cy = (this.lastLayout?.height ?? 600) * 0.5 + this.panY;
        this.panX -= (pt.x - cx) * (factor - 1);
        this.panY -= (pt.y - cy) * (factor - 1);
        this.zoom = newZoom;
        this.scheduleDraw();
      },
      { passive: false },
    );

    this.canvas.addEventListener("mouseleave", () => {
      this.hideTooltip();
    });

    this.canvas.addEventListener("mousedown", (ev) => {
      if (ev.button === 1 || (ev.shiftKey && ev.altKey)) {
        this.isPanning = true;
        this.panStartX = ev.clientX - this.panX;
        this.panStartY = ev.clientY - this.panY;
        return;
      }
      if (ev.button !== 0 || !this.lastLayout) {
        return;
      }
      const pt = this.canvasCoords(ev);
      if (ev.altKey) {
        this.rotatingWithAlt = true;
        this.lastRotateAngle = Math.atan2(pt.y - this.lastLayout.cy, pt.x - this.lastLayout.cx);
        return;
      }
      const hit = hitTestCircularMap(this.lastLayout, pt.x, pt.y);
      const seqLen = Math.max(1, this.lastLayout.sequenceLength);
      const isCirc = this.lastLayout.topology === "circular";

      const distCenter = Math.hypot(pt.x - this.lastLayout.cx, pt.y - this.lastLayout.cy);
      const rInner = Math.max(20, this.lastLayout.backboneRadius - 60);
      const rOuter = this.lastLayout.backboneRadius + 60;
      if (!hit && (distCenter < rInner || distCenter > rOuter)) {
        this.isPanning = true;
        this.panStartX = ev.clientX - this.panX;
        this.panStartY = ev.clientY - this.panY;
        return;
      }

      if (hit?.kind === "primer") {
        if (ev.shiftKey) {
          this.store.togglePrimerSelection(hit.id, hit.strand, { shiftExtend: true });
          return;
        }
        this.dragAnchorPrimer = hit.primer;
        this.store.togglePrimerSelection(hit.id, hit.strand);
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
        const armed = this.store.armDigestEnzyme(hit.enzyme, {
          additive: ev.ctrlKey || ev.metaKey,
        });
        this.hoverEl.textContent = `Armed digest: ${armed.join(" + ") || "none"}`;
        return;
      }
      if (hit?.kind === "feature") {
        if (ev.shiftKey) {
          this.store.extendSelectionTo([hit.start_bp, hit.end_bp], {
            targetFeatureId: hit.feature_id,
          });
          return;
        }
        this.dragAnchorFeature = hit.feature;
        this.store.selectFeature(hit.feature_id, {
          additive: ev.ctrlKey || ev.metaKey,
          selection: [hit.start_bp, hit.end_bp],
        });
        return;
      }

      const bp = pointToBp(
        pt.x,
        pt.y,
        this.lastLayout.cx,
        this.lastLayout.cy,
        seqLen,
        this.rotationDeg,
      );
      if (ev.shiftKey) {
        this.store.extendSelectionTo([bp, (bp + 1) % seqLen || Math.min(seqLen, bp + 1)]);
        return;
      }
      void isCirc;
      this.dragAnchorBp = bp;
      this.store.setSelection([bp, (bp + 1) % seqLen || Math.min(seqLen, bp + 1)], {
        recordSnapshot: true,
      });
    });

    this.canvas.addEventListener("mousemove", (ev) => {
      if (!this.lastLayout) {
        return;
      }
      if (this.isPanning) {
        if ((ev.buttons & 1) === 0 && (ev.buttons & 4) === 0) {
          this.isPanning = false;
        } else {
          this.hideTooltip();
          this.canvas.style.cursor = "grabbing";
          this.panX = ev.clientX - this.panStartX;
          this.panY = ev.clientY - this.panStartY;
          this.scheduleDraw();
          return;
        }
      }
      const pt = this.canvasCoords(ev);
      if (this.rotatingWithAlt && (ev.buttons & 1) !== 0) {
        this.hideTooltip();
        const ang = Math.atan2(pt.y - this.lastLayout.cy, pt.x - this.lastLayout.cx);
        this.rotationDeg += (ang - this.lastRotateAngle) * RAD2DEG;
        this.lastRotateAngle = ang;
        this.scheduleDraw();
        return;
      }
      if (this.dragAnchorFeature && (ev.buttons & 1) !== 0) {
        const hit = hitTestCircularMap(this.lastLayout, pt.x, pt.y);
        if (hit?.kind === "feature" && hit.feature_id !== this.dragAnchorFeature.feature_id) {
          const union = computeFeatureUnionInterval(
            { start: this.dragAnchorFeature.start_bp, end: this.dragAnchorFeature.end_bp },
            { start: hit.start_bp, end: hit.end_bp },
            this.lastLayout.sequenceLength,
            this.lastLayout.topology === "circular",
          );
          this.store.selectFeatureRange([this.dragAnchorFeature.feature_id, hit.feature_id], union);
        }
        return;
      }
      if (this.dragAnchorPrimer && (ev.buttons & 1) !== 0) {
        const hit = hitTestCircularMap(this.lastLayout, pt.x, pt.y);
        if (hit?.kind === "primer" && hit.strand !== this.dragAnchorPrimer.strand) {
          const fwd = this.dragAnchorPrimer.strand === 1 ? this.dragAnchorPrimer : hit.primer;
          const rev = this.dragAnchorPrimer.strand === -1 ? this.dragAnchorPrimer : hit.primer;
          this.store.selectPrimerPair(fwd.id, rev.id);
        }
        return;
      }
      if (this.dragAnchorBp !== null && (ev.buttons & 1) !== 0) {
        this.hideTooltip();
        const curBp = pointToBp(
          pt.x,
          pt.y,
          this.lastLayout.cx,
          this.lastLayout.cy,
          this.lastLayout.sequenceLength,
          this.rotationDeg,
        );
        const span = computeCircularDragSelection(
          this.dragAnchorBp,
          curBp,
          this.lastLayout.sequenceLength,
        );
        this.store.setSelection(span, { updateAnchor: false });
        return;
      }

      const hit = hitTestCircularMap(this.lastLayout, pt.x, pt.y);
      if (hit?.kind === "enzyme") {
        this.canvas.style.cursor = "pointer";
        this.showEnzymeTooltip(hit, pt);
        this.hoverEl.textContent = `${hit.enzyme} (${hit.site || "cut"}) @ ${hit.bp + 1} bp (${hit.cut_count}x)`;
        return;
      }
      this.hideTooltip();
      if (hit?.kind === "primer") {
        this.canvas.style.cursor = "pointer";
        const p = hit.primer;
        const tailInfo = p.tail_len > 0 ? `, +${p.tail_len}nt 5' tail` : "";
        const tmInfo = p.tm != null ? `, Tm ${p.tm.toFixed(1)}°C` : "";
        this.hoverEl.textContent = `Primer ${p.name} (${p.strand === 1 ? "+1" : "-1"}) [${p.start_bp + 1}..${p.end_bp}${tailInfo}${tmInfo}]`;
        return;
      }
      if (hit?.kind === "feature") {
        this.canvas.style.cursor = "pointer";
        const f = hit.feature;
        this.hoverEl.textContent = `${f.label} (${f.feature_type}) [${f.start_bp + 1}..${f.end_bp}]${f.wraps_origin ? " [origin-wrap]" : ""}`;
        return;
      }
      this.canvas.style.cursor = "crosshair";
      const bp = pointToBp(
        pt.x,
        pt.y,
        this.lastLayout.cx,
        this.lastLayout.cy,
        this.lastLayout.sequenceLength,
        this.rotationDeg,
      );
      this.hoverEl.textContent = `Cursor: ${bp + 1} bp`;
    });

    this.canvas.addEventListener("mouseup", () => {
      this.isPanning = false;
      this.dragAnchorBp = null;
      this.dragAnchorFeature = null;
      this.dragAnchorPrimer = null;
      this.rotatingWithAlt = false;
    });

    this.canvas.addEventListener("contextmenu", (ev) => {
      ev.preventDefault();
      if (!this.lastLayout) {
        return;
      }
      const rec = this.store.getActiveConstruct();
      if (!rec) {
        return;
      }
      const pt = this.canvasCoords(ev);
      const hit = hitTestCircularMap(this.lastLayout, pt.x, pt.y);
      const bp =
        hit?.kind === "enzyme"
          ? hit.bp
          : pointToBp(
              pt.x,
              pt.y,
              this.lastLayout.cx,
              this.lastLayout.cy,
              this.lastLayout.sequenceLength,
              this.rotationDeg,
            );
      this.store.openContextMenu({
        x: ev.clientX,
        y: ev.clientY,
        constructId: rec.id,
        bp,
        featureId: hit?.kind === "feature" ? hit.feature_id : null,
        primerId: hit?.kind === "primer" ? hit.id : null,
        enzyme: hit?.kind === "enzyme" ? hit.enzyme : null,
        targetKind: hit?.kind ?? "circular_canvas",
      });
    });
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
    this.updateArmedBadge();
    const rec = this.store.getActiveConstruct();
    const wrap = this.canvas.parentElement;
    const width = Math.max(280, wrap?.clientWidth || 560);
    const height = Math.max(280, wrap?.clientHeight || 480);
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
    const pal = state.uiConfig.palettes ?? DEFAULT_CIRCULAR_UI_CONFIG.palettes;
    const cm = state.uiConfig.circular_map ?? DEFAULT_CIRCULAR_UI_CONFIG.circular_map;
    const primersCfg = state.uiConfig.primers ?? DEFAULT_CIRCULAR_UI_CONFIG.primers;

    if (!rec) {
      ctx.fillStyle = dark ? (pal.canvas_bg_dark || "#0F172A") : (pal.canvas_bg_light || "#FFFFFF");
      ctx.fillRect(0, 0, width, height);
      ctx.fillStyle = dark ? "#94A3B8" : "#64748B";
      ctx.font = "14px system-ui, sans-serif";
      ctx.textAlign = "center";
      ctx.fillText("Load Demo Construct or open a workspace sequence", width * 0.5, height * 0.5);
      return;
    }

    if (state.enzymePreset !== this.lastEnzymePreset) {
      this.lastEnzymePreset = state.enzymePreset;
      this.showUniqueCutsOnly = state.enzymePreset === "unique";
      this.cutsToggleBtn.textContent = this.showUniqueCutsOnly
        ? "Unique Cuts: ON"
        : state.enzymePreset === "6_cutter" || state.enzymePreset === "common_6"
          ? "6-Cutters"
          : "All Cuts";
    }

    const showEnzymes = state.layers.enzymes && cm.show_enzymes !== false;
    const showFeatures = state.layers.features && cm.show_features !== false;
    const showPrimers =
      state.layers.primers && cm.show_primers !== false && primersCfg.show_on_circular !== false;

    const specs = getEffectiveEnzymeSpecs(state.enzymeCatalog, state.enzymePreset);
    const allCuts = showEnzymes ? scanRestrictionSitesClient(rec, specs) : [];
    const cuts = !showEnzymes
      ? []
      : this.showUniqueCutsOnly
        ? allCuts.filter((c) => c.is_unique)
        : filterRestrictionCutsByPreset(allCuts, state.enzymePreset);

    const colorMode = state.mapColorMode ?? cm.color_mode ?? "feature_type";
    const pedigreeEntry = state.pedigreeByConstruct[rec.id];
    const provenanceSpans =
      colorMode === "ancestor_origin"
        ? (pedigreeEntry?.provenanceSpans ??
          computeClientProvenanceSpans(rec, pal.ancestor_palette))
        : undefined;

    const layout = buildCircularLayoutGeometry(rec, {
      width,
      height,
      zoom: this.zoom,
      panX: this.panX,
      panY: this.panY,
      rotationDeg: this.rotationDeg,
      selection: state.selection,
      selectedFeatures: state.selectedFeatures,
      selectedPrimers: state.selectedPrimers,
      cutSites: cuts,
      darkTheme: dark,
      showFeatures,
      showEnzymes,
      showPrimers,
      uiConfig: state.uiConfig,
      colorMode,
      provenanceSpans,
      armedDigestEnzymes: state.armedDigestEnzymes,
      primerColors: {
        fwd: primersCfg.fwd_color,
        rev: primersCfg.rev_color,
        selected: primersCfg.selected_color,
      },
    });
    this.lastLayout = layout;
    renderCircularMapCanvas(ctx, layout, { darkTheme: dark, uiConfig: state.uiConfig });
  }

  destroy(): void {
    this.unsubscribe();
    this.resizeObserver?.disconnect();
  }
}
