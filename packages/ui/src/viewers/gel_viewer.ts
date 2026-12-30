// Virtual agarose gel electrophoresis layout engine and Canvas/SVG renderer.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type {
  BoundingBoxTS,
  FeatureTS,
  GelBandContextRef,
  GelBandTS,
  GelLaneTS,
  SequenceRecordTS,
} from "../generated/schemas.ts";
import type { DaemonClient } from "../api/client.ts";
import type { WorkbenchStore } from "../state/store.ts";
import {
  COMMON_RESTRICTION_ENZYMES,
  extractRecordSlice,
  getEffectiveEnzymeSpecs,
  scanRestrictionSitesClient,
} from "./sequence_editor.ts";

export const STANDARD_GEL_LADDERS: Readonly<Record<string, readonly number[]>> = {
  "1kb_plus": [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 750, 500, 250],
  "1kb": [10000, 8000, 6000, 5000, 4000, 3000, 2500, 2000, 1500, 1000, 750, 500, 250],
  "100bp": [1500, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100],
  lambda_hindiii: [23130, 9416, 6557, 4361, 2322, 2027, 564, 125],
};

const LADDER_BRIGHT_MARKERS = new Set<number>([5000, 3000, 1500, 1000, 500]);

export interface GelDigestLaneInput {
  id?: string;
  name: string;
  fragmentSizesBp: number[];
}

export interface VirtualGelOptions {
  width?: number;
  height?: number;
  gelPercent?: number;
  minBp?: number;
  maxBp?: number;
  laneWidth?: number;
  laneGap?: number;
  topMargin?: number;
  bottomMargin?: number;
  bandColor?: string;
}

export interface VirtualGelLayout {
  width: number;
  height: number;
  gelPercent: number;
  ladderName: string;
  chamber: BoundingBoxTS;
  lanes: GelLaneTS[];
}

export function resolveGelLadder(ladder: string | readonly number[]): {
  name: string;
  sizes: number[];
} {
  if (Array.isArray(ladder)) {
    const sizes = [...new Set(ladder.filter((n) => Number.isFinite(n) && n > 0).map((n) => Math.round(n)))].sort(
      (a, b) => b - a,
    );
    return { name: "custom", sizes };
  }
  const raw = String(ladder).trim();
  const low = raw.toLowerCase();
  const preset = STANDARD_GEL_LADDERS[low];
  if (preset) {
    return { name: low, sizes: [...preset] };
  }
  const parsed = raw
    .split(",")
    .map((p) => Number(p.trim()))
    .filter((n) => Number.isFinite(n) && n > 0)
    .map((n) => Math.round(n));
  if (parsed.length > 0) {
    return { name: "custom", sizes: [...new Set(parsed)].sort((a, b) => b - a) };
  }
  return { name: "1kb_plus", sizes: [...STANDARD_GEL_LADDERS["1kb_plus"]] };
}

/** Helling/Southern log-MW relative mobility in `[0.04, 0.96]`. */
export function hellingSouthernRf(
  sizeBp: number,
  gelPercent = 1.0,
  minBp = 100,
  maxBp = 15000,
): number {
  const lo = Math.max(10, minBp);
  const hi = Math.max(lo + 10, maxBp);
  const clamped = Math.min(Math.max(sizeBp, lo), hi);
  const denom = Math.log10(hi) - Math.log10(lo);
  const u = denom > 0 ? (Math.log10(hi) - Math.log10(clamped)) / denom : 0.5;
  const exponent = Math.max(0.55, 1.0 + 0.18 * (gelPercent - 1.0));
  const shaped = Math.pow(Math.max(0, Math.min(1, u)), exponent);
  return Number((0.04 + 0.92 * shaped).toFixed(5));
}

function formatBpCompact(bp: number): string {
  if (bp >= 1000 && bp % 1000 === 0) {
    return `${bp / 1000} kb`;
  }
  if (bp >= 1000 && bp % 500 === 0) {
    return `${(bp / 1000).toFixed(1)} kb`;
  }
  return `${bp} bp`;
}

/** Pure agarose gel lane & band geometry builder. */
export function buildVirtualGelLanes(
  digests: readonly GelDigestLaneInput[],
  ladder: string | readonly number[] | VirtualGelOptions = "1kb_plus",
  options: VirtualGelOptions = {},
): VirtualGelLayout {
  let resolvedLadderArg: string | readonly number[] = "1kb_plus";
  let opts: VirtualGelOptions = options;
  if (
    typeof ladder === "object" &&
    ladder !== null &&
    !Array.isArray(ladder)
  ) {
    const legacyOpts = ladder as VirtualGelOptions & {
      ladder?: string | readonly number[];
    };
    opts = { ...legacyOpts, ...options };
    resolvedLadderArg = legacyOpts.ladder ?? "1kb_plus";
  } else {
    resolvedLadderArg = ladder as string | readonly number[];
  }
  const resolvedLadder = resolveGelLadder(resolvedLadderArg);
  const gelPercent = Math.max(0.3, Math.min(4.0, opts.gelPercent ?? 1.0));
  const sampleBandColor = opts.bandColor || "#E2E8F0";

  let maxObserved = 15000;
  for (const s of resolvedLadder.sizes) {
    if (s > maxObserved) maxObserved = s;
  }
  for (const d of digests) {
    for (const s of d.fragmentSizesBp) {
      if (s > maxObserved) maxObserved = s;
    }
  }
  const minBp = opts.minBp ?? 100;
  const maxBp = opts.maxBp ?? maxObserved;

  const laneCount = 1 + digests.length;
  const laneWidth = opts.laneWidth ?? 64;
  const laneGap = opts.laneGap ?? 22;
  const topMargin = opts.topMargin ?? 62;
  const bottomMargin = opts.bottomMargin ?? 36;
  const padX = 56;
  const minWidth = padX * 2 + laneCount * laneWidth + Math.max(0, laneCount - 1) * laneGap;
  const width = Math.max(opts.width ?? 520, minWidth);
  const height = Math.max(260, opts.height ?? 420);

  const chamber: BoundingBoxTS = {
    x: 24,
    y: topMargin - 18,
    width: width - 48,
    height: height - topMargin - bottomMargin + 26,
  };
  const wellY = topMargin + 8;
  const travelTop = wellY + 14;
  const travelSpan = Math.max(80, height - bottomMargin - travelTop - 12);

  const lanes: GelLaneTS[] = [];
  const totalLanesWidth = laneCount * laneWidth + Math.max(0, laneCount - 1) * laneGap;
  const startX = chamber.x + Math.max(24, (chamber.width - totalLanesWidth) * 0.5);

  const buildLane = (
    laneIndex: number,
    id: string,
    name: string,
    isLadder: boolean,
    sizes: readonly number[],
  ): GelLaneTS => {
    const lx = startX + laneIndex * (laneWidth + laneGap);
    const maxFrag = sizes.reduce((acc, s) => Math.max(acc, s), 1);
    const sorted = [...sizes].filter((s) => s > 0).sort((a, b) => b - a);

    const bands: GelBandTS[] = sorted.map((sizeBp, bIdx) => {
      const rf = hellingSouthernRf(sizeBp, gelPercent, minBp, maxBp);
      const y = travelTop + rf * travelSpan;
      const intensity = isLadder
        ? LADDER_BRIGHT_MARKERS.has(sizeBp)
          ? 0.96
          : 0.72
        : Math.max(0.35, Math.min(1.0, 0.35 + 0.65 * Math.sqrt(sizeBp / maxFrag)));
      const bandHeight = isLadder && LADDER_BRIGHT_MARKERS.has(sizeBp) ? 4.5 : 3.5;

      return {
        id: `${id}_b${bIdx}`,
        size_bp: sizeBp,
        relative_mobility: rf,
        intensity: Number(intensity.toFixed(3)),
        x: lx + 6,
        y: Number(y.toFixed(2)),
        width: laneWidth - 12,
        height: bandHeight,
        color: isLadder ? "#38BDF8" : sampleBandColor,
        label: formatBpCompact(sizeBp),
        is_ladder: isLadder,
      };
    });

    return {
      id,
      lane_index: laneIndex,
      name,
      is_ladder: isLadder,
      x: lx,
      y: chamber.y + 8,
      width: laneWidth,
      height: chamber.height - 16,
      well_y: wellY,
      bands,
    };
  };

  lanes.push(buildLane(0, "lane_ladder", `Ladder (${resolvedLadder.name})`, true, resolvedLadder.sizes));
  for (let i = 0; i < digests.length; i++) {
    const d = digests[i];
    lanes.push(buildLane(i + 1, d.id || `lane_${i + 1}`, d.name, false, d.fragmentSizesBp));
  }

  return {
    width,
    height,
    gelPercent,
    ladderName: resolvedLadder.name,
    chamber,
    lanes,
  };
}

function escapeXml(text: string): string {
  return text
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&apos;");
}

export function renderVirtualGelCanvas(
  ctx: CanvasRenderingContext2D,
  layout: VirtualGelLayout,
  selectedBandId?: string | null,
): void {
  ctx.save();
  ctx.clearRect(0, 0, layout.width, layout.height);
  ctx.fillStyle = "#0B1120";
  ctx.fillRect(0, 0, layout.width, layout.height);

  // Chamber
  const ch = layout.chamber;
  ctx.fillStyle = "#0F172A";
  ctx.strokeStyle = "#334155";
  ctx.lineWidth = 1.5;
  ctx.fillRect(ch.x, ch.y, ch.width, ch.height);
  ctx.strokeRect(ch.x, ch.y, ch.width, ch.height);

  // Title header
  ctx.fillStyle = "#CBD5E1";
  ctx.font = "bold 12px system-ui, sans-serif";
  ctx.textAlign = "left";
  ctx.fillText(
    `Virtual Agarose Gel (${layout.gelPercent.toFixed(1)}% TAE · Ladder: ${layout.ladderName})`,
    ch.x + 8,
    ch.y - 10,
  );

  for (const lane of layout.lanes) {
    // Lane title above well
    ctx.fillStyle = lane.is_ladder ? "#38BDF8" : "#E2E8F0";
    ctx.font = "bold 10.5px system-ui, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(lane.name.slice(0, 14), lane.x + lane.width * 0.5, lane.well_y - 10);

    // Sample well
    ctx.fillStyle = "#1E293B";
    ctx.strokeStyle = "#475569";
    ctx.lineWidth = 1;
    ctx.fillRect(lane.x + 6, lane.well_y, lane.width - 12, 8);
    ctx.strokeRect(lane.x + 6, lane.well_y, lane.width - 12, 8);

    // Fluorescent bands
    for (const band of lane.bands) {
      const isSelected = Boolean(selectedBandId && band.id === selectedBandId);
      ctx.save();
      ctx.globalAlpha = band.intensity;
      ctx.fillStyle = isSelected ? "#FACC15" : band.color;
      ctx.shadowColor = isSelected ? "#FACC15" : band.color;
      ctx.shadowBlur = isSelected ? 11 : band.intensity > 0.85 ? 7 : 3;
      ctx.fillRect(band.x, band.y, band.width, band.height);
      if (isSelected) {
        ctx.globalAlpha = 1;
        ctx.strokeStyle = "#FEF08A";
        ctx.lineWidth = 1.2;
        ctx.strokeRect(band.x - 1, band.y - 1, band.width + 2, band.height + 2);
      }
      ctx.restore();

      // Ladder sizes on left; sample band sizes on right if sparse
      if (lane.is_ladder) {
        ctx.fillStyle = "#7DD3FC";
        ctx.font = "9px ui-monospace, monospace";
        ctx.textAlign = "right";
        ctx.textBaseline = "middle";
        ctx.fillText(band.label, lane.x + 2, band.y + band.height * 0.5);
      } else if (lane.bands.length <= 8) {
        ctx.fillStyle = isSelected ? "#FDE047" : "#94A3B8";
        ctx.font = "9px ui-monospace, monospace";
        ctx.textAlign = "left";
        ctx.textBaseline = "middle";
        ctx.fillText(band.label, lane.x + lane.width - 2, band.y + band.height * 0.5);
      }
    }
  }

  ctx.restore();

  const canvasObj = (ctx as unknown as { canvas?: Record<string, unknown> }).canvas;
  if (canvasObj) {
    canvasObj.__nklLastGeometry = {
      laneCount: layout.lanes.length,
      gelPercent: layout.gelPercent,
      ladderName: layout.ladderName,
    };
    canvasObj.__nklLastStyles = {
      gelBandColor: layout.lanes.find((l) => !l.is_ladder)?.bands[0]?.color ?? "#E2E8F0",
    };
  }
}

export function renderVirtualGelSvg(layout: VirtualGelLayout): string {
  const parts: string[] = [
    `<svg xmlns="http://www.w3.org/2000/svg" width="${layout.width}" height="${layout.height}" viewBox="0 0 ${layout.width} ${layout.height}">`,
    `<rect width="${layout.width}" height="${layout.height}" fill="#0B1120"/>`,
    `<rect x="${layout.chamber.x}" y="${layout.chamber.y}" width="${layout.chamber.width}" height="${layout.chamber.height}" fill="#0F172A" stroke="#334155" stroke-width="1.5"/>`,
    `<text x="${layout.chamber.x + 8}" y="${Math.max(14, layout.chamber.y - 10)}" fill="#CBD5E1" font-family="system-ui, sans-serif" font-size="12" font-weight="bold">Virtual Agarose Gel (${layout.gelPercent.toFixed(1)}% TAE · Ladder: ${escapeXml(layout.ladderName)})</text>`,
  ];
  for (const lane of layout.lanes) {
    parts.push(
      `<text x="${(lane.x + lane.width * 0.5).toFixed(1)}" y="${lane.well_y - 10}" text-anchor="middle" fill="${lane.is_ladder ? "#38BDF8" : "#E2E8F0"}" font-family="system-ui, sans-serif" font-size="10.5" font-weight="bold">${escapeXml(lane.name.slice(0, 18))}</text>`,
    );
    parts.push(
      `<rect x="${lane.x + 6}" y="${lane.well_y}" width="${lane.width - 12}" height="8" fill="#1E293B" stroke="#475569"/>`,
    );
    for (const band of lane.bands) {
      parts.push(
        `<rect x="${band.x}" y="${band.y}" width="${band.width}" height="${band.height}" fill="${band.color}" fill-opacity="${band.intensity}" data-lane="${escapeXml(lane.name)}" data-size-bp="${band.size_bp}" data-rf="${band.relative_mobility.toFixed(4)}"/>`,
      );
      if (lane.is_ladder) {
        parts.push(
          `<text x="${lane.x + 2}" y="${(band.y + band.height * 0.5 + 3).toFixed(1)}" text-anchor="end" fill="#7DD3FC" font-family="monospace" font-size="9">${escapeXml(band.label)}</text>`,
        );
      } else if (lane.bands.length <= 8) {
        parts.push(
          `<text x="${lane.x + lane.width - 2}" y="${(band.y + band.height * 0.5 + 3).toFixed(1)}" text-anchor="start" fill="#94A3B8" font-family="monospace" font-size="9">${escapeXml(band.label)}</text>`,
        );
      }
    }
  }
  parts.push("</svg>");
  return parts.join("");
}

export function computeClientDigestSizes(
  seqLen: number,
  topology: "linear" | "circular",
  cutPositions: number[],
): number[] {
  const sorted = [...new Set(cutPositions.filter((p) => p >= 0 && p < seqLen))].sort((a, b) => a - b);
  if (sorted.length === 0) {
    return seqLen > 0 ? [seqLen] : [];
  }
  if (topology === "linear") {
    const out: number[] = [];
    let prev = 0;
    for (const pos of sorted) {
      if (pos > prev) out.push(pos - prev);
      prev = pos;
    }
    if (seqLen > prev) out.push(seqLen - prev);
    return out;
  }
  const out: number[] = [];
  for (let i = 0; i < sorted.length; i++) {
    const cur = sorted[i];
    const nxt = sorted[(i + 1) % sorted.length];
    const sz = nxt > cur ? nxt - cur : seqLen - cur + nxt;
    if (sz > 0) out.push(sz);
  }
  return out;
}

export function hitTestGelBand(
  layout: VirtualGelLayout,
  x: number,
  y: number,
): { lane: GelLaneTS; band: GelBandTS; bandIndex: number } | null {
  for (const lane of layout.lanes) {
    for (let i = 0; i < lane.bands.length; i++) {
      const band = lane.bands[i];
      if (x >= band.x - 4 && x <= band.x + band.width + 4 && Math.abs(y - band.y) <= 7) {
        return { lane, band, bandIndex: i };
      }
    }
  }
  return null;
}

function shiftFeaturesForFragment(
  record: SequenceRecordTS,
  fragStart: number,
  fragEnd: number,
  fragLen: number,
): FeatureTS[] {
  const len = record.current.length;
  const out: FeatureTS[] = [];
  const wraps = fragStart > fragEnd;
  for (const feat of record.current.features) {
    if (feat.id === "__nkl_left_end" || feat.id === "__nkl_right_end") {
      continue;
    }
    const pushOverlap = (relS: number, relE: number, featLen: number) => {
      const ovS = Math.max(0, relS);
      const ovE = Math.min(fragLen, relE);
      if (ovE <= ovS) return;
      const isPartial = ovS > relS || ovE < relE;
      const nextQuals: Record<string, unknown> = { ...(feat.qualifiers ?? {}) };
      if (isPartial) {
        nextQuals.partial = true;
        nextQuals.nkl_split_parent_id = feat.id;
        nextQuals.nkl_split_orig_len = featLen;
      }
      out.push({
        ...feat,
        id: isPartial ? `${feat.id}_part` : `${feat.id}_frag`,
        start: ovS,
        end: ovE,
        qualifiers: nextQuals,
      });
    };

    if (!wraps) {
      if (feat.start <= feat.end) {
        pushOverlap(feat.start - fragStart, feat.end - fragStart, feat.end - feat.start);
      }
    } else if (feat.start <= feat.end) {
      const featLen = feat.end - feat.start;
      pushOverlap(feat.start - fragStart, feat.end - fragStart, featLen);
      const offset = len - fragStart;
      pushOverlap(offset + feat.start, offset + feat.end, featLen);
    }
  }
  if (out.length === 0 && fragLen > 0) {
    out.push({
      id: `gel_excised_${fragStart}_${fragEnd}`,
      type: "misc_feature",
      label: `Excised fragment (${fragLen} bp)`,
      start: 0,
      end: fragLen,
      strand: 1,
      qualifiers: {
        note: `Excised from ${record.name || record.id} [${fragStart + 1}..${fragEnd}]`,
      },
    });
  }
  return out;
}

function shiftPrimersForFragment(
  record: SequenceRecordTS,
  fragStart: number,
  fragEnd: number,
  fragLen: number,
): SequenceRecordTS["current"]["primers"] {
  const len = record.current.length;
  const wraps = fragStart > fragEnd;
  const out: SequenceRecordTS["current"]["primers"] = [];
  for (const p of record.current.primers ?? []) {
    if (p.start === 0 && p.end === 0) continue;
    if (!wraps) {
      if (p.start >= fragStart && p.end <= fragEnd) {
        out.push({ ...p, start: p.start - fragStart, end: p.end - fragStart });
      }
    } else if (p.start >= fragStart && p.end <= len) {
      out.push({ ...p, start: p.start - fragStart, end: p.end - fragStart });
    } else if (p.start >= 0 && p.end <= fragEnd) {
      const off = len - fragStart;
      if (off + p.end <= fragLen) {
        out.push({ ...p, start: off + p.start, end: off + p.end });
      }
    }
  }
  return out;
}

function shiftStructuresForFragment(
  record: SequenceRecordTS,
  fragStart: number,
  fragEnd: number,
  fragLen: number,
): SequenceRecordTS["current"]["structures_3d"] {
  const len = record.current.length;
  const wraps = fragStart > fragEnd;
  const out: SequenceRecordTS["current"]["structures_3d"] = [];
  for (const s of record.current.structures_3d ?? []) {
    if (!wraps) {
      const ovS = Math.max(0, s.dna_start - fragStart);
      const ovE = Math.min(fragLen, s.dna_end - fragStart);
      if (ovE > ovS) {
        out.push({ ...s, dna_start: ovS, dna_end: ovE });
      }
    } else {
      const ovS1 = Math.max(0, s.dna_start - fragStart);
      const ovE1 = Math.min(fragLen, s.dna_end - fragStart);
      if (ovE1 > ovS1) {
        out.push({ ...s, dna_start: ovS1, dna_end: ovE1 });
      }
      const off = len - fragStart;
      const ovS2 = Math.max(0, off + s.dna_start);
      const ovE2 = Math.min(fragLen, off + s.dna_end);
      if (ovE2 > ovS2) {
        out.push({ ...s, dna_start: ovS2, dna_end: ovE2 });
      }
    }
  }
  return out;
}

/** Extract an excised gel band as a standalone linear SequenceRecordTS construct. */
export function extractGelBandConstruct(
  record: SequenceRecordTS | null,
  bandRef: GelBandContextRef,
): SequenceRecordTS {
  const targetBp = Math.max(1, Math.round(bandRef.sizeBp));
  let fragSeq = "";
  let features: FeatureTS[] = [];
  let primers: SequenceRecordTS["current"]["primers"] = [];
  let structures3d: SequenceRecordTS["current"]["structures_3d"] = [];
  let spanStart = 0;
  let spanEnd = targetBp;

  if (record && record.current.length > 0) {
    const seqLen = record.current.length;
    const allSpecs = getEffectiveEnzymeSpecs(undefined, "all");
    const knownByLower = new Map(
      allSpecs.map((e) => [e.name.toLowerCase(), e.name]),
    );
    const tokens = bandRef.laneName
      .split(/[\s+,/&()]+/)
      .map((t) => knownByLower.get(t.toLowerCase()))
      .filter((v): v is string => Boolean(v));

    let matchedInterval: [number, number] | null = null;
    if (tokens.length > 0) {
      const wanted = new Set(tokens.map((e) => e.toLowerCase()));
      const cuts = scanRestrictionSitesClient(record, allSpecs)
        .filter((c) => wanted.has(c.enzyme.toLowerCase()))
        .map((c) => c.cut_bp);
      const sorted = [...new Set(cuts.filter((p) => p >= 0 && p < seqLen))].sort((a, b) => a - b);
      const intervals: Array<{ start: number; end: number; size: number }> = [];
      if (sorted.length === 0) {
        intervals.push({ start: 0, end: seqLen, size: seqLen });
      } else if (record.topology === "linear") {
        let prev = 0;
        for (const pos of sorted) {
          if (pos > prev) intervals.push({ start: prev, end: pos, size: pos - prev });
          prev = pos;
        }
        if (seqLen > prev) intervals.push({ start: prev, end: seqLen, size: seqLen - prev });
      } else {
        for (let i = 0; i < sorted.length; i++) {
          const cur = sorted[i];
          const nxt = sorted[(i + 1) % sorted.length];
          const sz = nxt > cur ? nxt - cur : seqLen - cur + nxt;
          if (sz > 0) intervals.push({ start: cur, end: nxt, size: sz });
        }
      }
      let bestDiff = Infinity;
      for (const iv of intervals) {
        const diff = Math.abs(iv.size - targetBp);
        if (diff < bestDiff) {
          bestDiff = diff;
          matchedInterval = [iv.start, iv.end];
        }
      }
      if (bestDiff > 24) {
        matchedInterval = null;
      }
    }

    if (matchedInterval) {
      spanStart = matchedInterval[0];
      spanEnd = matchedInterval[1];
      fragSeq = extractRecordSlice(record, spanStart, spanEnd);
      features = shiftFeaturesForFragment(record, spanStart, spanEnd, fragSeq.length);
      primers = shiftPrimersForFragment(record, spanStart, spanEnd, fragSeq.length);
      structures3d = shiftStructuresForFragment(record, spanStart, spanEnd, fragSeq.length);
    } else {
      const clamped = Math.min(seqLen, targetBp);
      spanStart = 0;
      spanEnd = clamped;
      fragSeq = extractRecordSlice(record, 0, clamped);
      features = shiftFeaturesForFragment(record, 0, clamped, fragSeq.length);
      primers = shiftPrimersForFragment(record, 0, clamped, fragSeq.length);
      structures3d = shiftStructuresForFragment(record, 0, clamped, fragSeq.length);
    }
  } else {
    fragSeq = "N".repeat(Math.min(100000, targetBp));
  }

  const baseName = (record?.name || record?.id || bandRef.laneName).replace(/[^a-zA-Z0-9._-]+/g, "_");
  const stamp = Date.now().toString(36);
  const newId = `${baseName}_${targetBp}bp_${stamp}`;

  return {
    schema: "nkl/1.0",
    id: newId,
    name: `${record?.name || bandRef.laneName} (${targetBp} bp)`,
    molecule: record?.molecule ?? "DNA",
    topology: "linear",
    head_op: null,
    current: {
      length: fragSeq.length,
      sha256: `gel_${newId}`,
      seq: fragSeq.length > 0 ? [fragSeq] : [],
      features,
      primers,
      structures_3d: structures3d,
      methylation: {},
      notes: `Extracted ${targetBp} bp band from lane "${bandRef.laneName}" (${spanStart + 1}..${spanEnd}).`,
    },
    ancestors: record
      ? {
          [record.id]: {
            name: record.name || record.id,
            topology: record.topology,
            length: record.current.length,
            origin: "gel_excision",
            seq: record.current.seq,
          },
        }
      : {},
    history: [],
  };
}

interface GelPresetSpec {
  id: string;
  label: string;
  enzymes: string[];
}

const GEL_PRESET_SPECS: readonly GelPresetSpec[] = [
  { id: "preset_uncut", label: "Uncut", enzymes: [] },
  { id: "preset_ecori", label: "EcoRI", enzymes: ["EcoRI"] },
  { id: "preset_hindiii", label: "HindIII", enzymes: ["HindIII"] },
  { id: "preset_ecori_xhoi", label: "EcoRI + XhoI", enzymes: ["EcoRI", "XhoI"] },
];

const GEL_PERCENT_OPTIONS: readonly number[] = [0.8, 1.0, 1.5, 2.0];
const GEL_LADDER_OPTIONS: readonly Array<{ value: "1kb_plus" | "100bp"; label: string }> = [
  { value: "1kb_plus", label: "Ladder: 1 kb Plus" },
  { value: "100bp", label: "Ladder: 100 bp" },
];

export class VirtualGelViewer {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private canvas: HTMLCanvasElement;
  private enzymeInputEl: HTMLInputElement;
  private ladderSelectEl: HTMLSelectElement;
  private percentSelectEl: HTMLSelectElement;
  private presetCheckboxes: Map<string, HTMLInputElement>;
  private readoutEl: HTMLElement;
  private statusEl: HTMLElement;
  private lastLayout: VirtualGelLayout | null;
  private selectedBandId: string | null;
  private selectedBandRef: { lane: GelLaneTS; band: GelBandTS; bandIndex: number } | null;
  private extractBtn: HTMLButtonElement;
  private lastExportedSvg: string;
  private unsubscribe: () => void;

  constructor(container: HTMLElement, store: WorkbenchStore, client: DaemonClient) {
    this.container = container;
    this.store = store;
    this.client = client;
    this.lastLayout = null;
    this.selectedBandId = null;
    this.selectedBandRef = null;
    this.lastExportedSvg = "";
    this.presetCheckboxes = new Map();

    this.container.innerHTML = "";
    this.container.classList.add("nkl-gel-viewer");

    const toolbar = document.createElement("div");
    toolbar.className = "nkl-subtoolbar nkl-gel-toolbar";

    const gelSettings = this.store.getState().gelSettings;

    this.percentSelectEl = document.createElement("select");
    this.percentSelectEl.className = "nkl-select nkl-gel-percent-select";
    this.percentSelectEl.setAttribute("aria-label", "Agarose gel percentage");
    for (const pct of GEL_PERCENT_OPTIONS) {
      const opt = document.createElement("option");
      opt.value = pct.toFixed(1);
      opt.textContent = `${pct.toFixed(1)}% Agarose`;
      opt.selected = Math.abs(gelSettings.percentAgarose - pct) < 0.05;
      this.percentSelectEl.appendChild(opt);
    }
    this.percentSelectEl.addEventListener("change", () => {
      const val = Number(this.percentSelectEl.value) || 1.0;
      this.store.setGelSettings({ percentAgarose: val });
    });

    this.ladderSelectEl = document.createElement("select");
    this.ladderSelectEl.className = "nkl-select nkl-gel-ladder-select";
    this.ladderSelectEl.setAttribute("aria-label", "Gel DNA ladder");
    for (const item of GEL_LADDER_OPTIONS) {
      const opt = document.createElement("option");
      opt.value = item.value;
      opt.textContent = item.label;
      opt.selected = item.value === gelSettings.ladder;
      this.ladderSelectEl.appendChild(opt);
    }
    this.ladderSelectEl.addEventListener("change", () => {
      const val = this.ladderSelectEl.value === "100bp" ? "100bp" : "1kb_plus";
      this.store.setGelSettings({ ladder: val });
    });

    const presetsGroup = document.createElement("div");
    presetsGroup.className = "nkl-gel-presets";
    for (const preset of GEL_PRESET_SPECS) {
      const lbl = document.createElement("label");
      lbl.className = "nkl-toggle-lbl nkl-gel-preset-chk";
      const chk = document.createElement("input");
      chk.type = "checkbox";
      chk.dataset.presetId = preset.id;
      chk.checked = preset.id === "preset_uncut";
      chk.addEventListener("change", () => this.applyPresetLanes());
      this.presetCheckboxes.set(preset.id, chk);
      lbl.append(chk, document.createTextNode(preset.label));
      presetsGroup.appendChild(lbl);
    }

    this.enzymeInputEl = document.createElement("input");
    this.enzymeInputEl.type = "text";
    this.enzymeInputEl.className = "nkl-input nkl-gel-enzyme-input";
    this.enzymeInputEl.value = "EcoRI, BamHI";
    this.enzymeInputEl.placeholder = "Custom enzymes (e.g. EcoRI, BamHI)";
    this.enzymeInputEl.setAttribute("aria-label", "Restriction enzymes");

    const previewBtn = document.createElement("button");
    previewBtn.type = "button";
    previewBtn.className = "nkl-btn nkl-btn-sm";
    previewBtn.textContent = "Preview Gel";
    previewBtn.addEventListener("click", () => this.runClientPreview());

    const digestBtn = document.createElement("button");
    digestBtn.type = "button";
    digestBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary";
    digestBtn.textContent = "Run Digest Tool";
    digestBtn.addEventListener("click", () => void this.runDaemonDigest());

    this.extractBtn = document.createElement("button");
    this.extractBtn.type = "button";
    this.extractBtn.className = "nkl-btn nkl-btn-sm nkl-gel-extract-btn";
    this.extractBtn.textContent = "Extract Band";
    this.extractBtn.disabled = true;
    this.extractBtn.addEventListener("click", () => this.extractSelectedBand());

    const exportSvgBtn = document.createElement("button");
    exportSvgBtn.type = "button";
    exportSvgBtn.className = "nkl-btn nkl-btn-sm nkl-gel-export-svg";
    exportSvgBtn.textContent = "Export SVG";
    exportSvgBtn.addEventListener("click", () => this.exportSvg());

    this.statusEl = document.createElement("span");
    this.statusEl.className = "nkl-inline-status";

    toolbar.append(
      this.percentSelectEl,
      this.ladderSelectEl,
      presetsGroup,
      this.enzymeInputEl,
      previewBtn,
      digestBtn,
      this.extractBtn,
      exportSvgBtn,
      this.statusEl,
    );

    this.readoutEl = document.createElement("div");
    this.readoutEl.className = "nkl-gel-band-readout";
    this.readoutEl.textContent = "Hover or click any gel band for bp, Rf, and relative intensity.";

    const wrap = document.createElement("div");
    wrap.className = "nkl-canvas-wrap";
    this.canvas = document.createElement("canvas");
    this.canvas.className = "nkl-canvas";
    this.canvas.addEventListener("mousemove", (ev) => this.handlePointerBand(ev, false));
    this.canvas.addEventListener("click", (ev) => this.handlePointerBand(ev, true));
    this.canvas.addEventListener("contextmenu", (ev) => {
      ev.preventDefault();
      const hit = this.hitTestBand(ev);
      if (!hit) {
        return;
      }
      this.selectedBandId = hit.band.id;
      this.selectedBandRef = hit;
      this.extractBtn.disabled = false;
      this.draw();
      const rec = this.store.getActiveConstruct();
      this.store.openContextMenu({
        x: ev.clientX,
        y: ev.clientY,
        constructId: rec?.id ?? null,
        bp: null,
        featureId: null,
        primerId: null,
        enzyme: null,
        targetKind: "gel_band",
        gelBand: {
          laneId: hit.lane.id,
          laneName: hit.lane.name,
          sizeBp: hit.band.size_bp,
          bandIndex: hit.bandIndex,
        },
      });
    });
    wrap.appendChild(this.canvas);
    this.container.append(toolbar, this.readoutEl, wrap);

    this.unsubscribe = this.store.subscribe(() => this.draw());
    this.draw();
  }

  private extractSelectedBand(): void {
    if (!this.selectedBandRef) {
      return;
    }
    const { lane, band, bandIndex } = this.selectedBandRef;
    const rec = this.store.getActiveConstruct();
    const extracted = extractGelBandConstruct(rec, {
      laneId: lane.id,
      laneName: lane.name,
      sizeBp: band.size_bp,
      bandIndex,
    });
    this.store.openConstruct(extracted, { activate: true, dirty: true });
    this.store.pushToast(`Extracted ${band.size_bp} bp fragment into "${extracted.name}".`, "success");
  }

  private hitTestBand(
    ev: MouseEvent,
  ): { lane: GelLaneTS; band: GelBandTS; bandIndex: number } | null {
    if (!this.lastLayout) return null;
    const rect = this.canvas.getBoundingClientRect();
    const x = ev.clientX - rect.left;
    const y = ev.clientY - rect.top;
    return hitTestGelBand(this.lastLayout, x, y);
  }

  private handlePointerBand(ev: MouseEvent, isClick: boolean): void {
    const hit = this.hitTestBand(ev);
    if (!hit) {
      if (isClick && this.selectedBandId !== null) {
        this.selectedBandId = null;
        this.selectedBandRef = null;
        this.extractBtn.disabled = true;
        this.readoutEl.textContent = "Hover or click any gel band for bp, Rf, and relative intensity.";
        this.draw();
      }
      return;
    }
    const { lane, band } = hit;
    const pctInt = Math.round(band.intensity * 100);
    const summary =
      `${lane.name} · ${band.size_bp.toLocaleString()} bp · ` +
      `Rf=${band.relative_mobility.toFixed(4)} · Intensity=${pctInt}% (${band.intensity.toFixed(3)})`;
    this.readoutEl.textContent = summary;
    this.statusEl.textContent = `${lane.name}: ${band.size_bp} bp (Rf=${band.relative_mobility.toFixed(3)})`;
    if (isClick) {
      this.selectedBandId = band.id;
      this.selectedBandRef = hit;
      this.extractBtn.disabled = false;
      this.draw();
    }
  }

  private computePresetLaneSizes(preset: GelPresetSpec): number[] {
    const rec = this.store.getActiveConstruct();
    if (!rec) return [];
    if (preset.enzymes.length === 0) {
      return [rec.current.length];
    }
    const wanted = new Set(preset.enzymes.map((e) => e.toLowerCase()));
    const allCuts = scanRestrictionSitesClient(rec, COMMON_RESTRICTION_ENZYMES);
    const cuts = allCuts.filter((c) => wanted.has(c.enzyme.toLowerCase()));
    return computeClientDigestSizes(
      rec.current.length,
      rec.topology,
      cuts.map((c) => c.cut_bp),
    );
  }

  private applyPresetLanes(): void {
    const rec = this.store.getActiveConstruct();
    if (!rec) return;
    const presetLanes: GelDigestLaneInput[] = [];
    for (const preset of GEL_PRESET_SPECS) {
      const chk = this.presetCheckboxes.get(preset.id);
      if (chk && chk.checked) {
        const sizes = this.computePresetLaneSizes(preset);
        if (sizes.length > 0) {
          presetLanes.push({
            id: preset.id,
            name: preset.id === "preset_uncut" ? `${rec.name || rec.id} (Uncut)` : preset.label,
            fragmentSizesBp: sizes,
          });
        }
      }
    }
    const existingCustom = this.store
      .getState()
      .digestPreviewLanes.filter((l) => !l.id.startsWith("preset_"));
    const combined = [...presetLanes, ...existingCustom].map((l) => ({
      id: l.id,
      name: l.name,
      fragmentSizesBp: [...l.fragmentSizesBp],
    }));
    this.store.setDigestPreviewLanes(combined);
    this.statusEl.textContent = `Active lanes: ${combined.length}`;
  }

  private runClientPreview(): void {
    const rec = this.store.getActiveConstruct();
    if (!rec) return;
    const names = this.enzymeInputEl.value
      .split(",")
      .map((s) => s.trim())
      .filter(Boolean);
    const wanted = new Set(names.map((n) => n.toLowerCase()));
    const allCuts = scanRestrictionSitesClient(rec, COMMON_RESTRICTION_ENZYMES);
    const cuts = allCuts.filter((c) => wanted.has(c.enzyme.toLowerCase()));
    const sizes = computeClientDigestSizes(
      rec.current.length,
      rec.topology,
      cuts.map((c) => c.cut_bp),
    );
    const existing = this.store
      .getState()
      .digestPreviewLanes.filter((l) => l.id !== "uncut" && l.id !== "digest");
    this.store.setDigestPreviewLanes([
      { id: "uncut", name: `${rec.id} (uncut)`, fragmentSizesBp: [rec.current.length] },
      { id: "digest", name: names.join("+") || "Digest", fragmentSizesBp: sizes },
      ...existing,
    ]);
    this.statusEl.textContent = `Previewed ${sizes.length} fragment(s): ${sizes.join(", ")} bp`;
  }

  private async runDaemonDigest(): Promise<void> {
    const rec = this.store.getActiveConstruct();
    if (!rec) return;
    const enzymes = this.enzymeInputEl.value
      .split(",")
      .map((s) => s.trim())
      .filter(Boolean);
    if (enzymes.length === 0) {
      this.statusEl.textContent = "Specify at least one enzyme.";
      return;
    }
    const gelSettings = this.store.getState().gelSettings;
    this.statusEl.textContent = "Running digest...";
    try {
      const res = await this.client.invokeTool(
        "digest",
        { record: rec, enzymes },
        { gel_percent: gelSettings.percentAgarose, ladder: gelSettings.ladder },
      );
      const frags = Array.isArray(res.output?.fragments)
        ? (res.output.fragments as Array<{ length?: number }>)
        : [];
      const sizes = frags.map((f) => Number(f.length ?? 0)).filter((n) => n > 0);
      const existing = this.store
        .getState()
        .digestPreviewLanes.filter((l) => l.id !== "uncut" && l.id !== "digest");
      this.store.setDigestPreviewLanes([
        { id: "uncut", name: `${rec.id} (uncut)`, fragmentSizesBp: [rec.current.length] },
        { id: "digest", name: enzymes.join("+"), fragmentSizesBp: sizes },
        ...existing,
      ]);
      this.statusEl.textContent = `Digest OK (${sizes.length} fragments)`;
    } catch (err) {
      this.runClientPreview();
      const msg = err instanceof Error ? err.message : String(err);
      this.statusEl.textContent = `Client preview (daemon: ${msg})`;
    }
  }

  exportSvg(): string {
    if (!this.lastLayout) {
      this.draw();
    }
    if (!this.lastLayout) return "";
    const svg = renderVirtualGelSvg(this.lastLayout);
    this.lastExportedSvg = svg;
    this.container.dataset.lastExportedSvg = svg;
    if (typeof document !== "undefined" && typeof URL !== "undefined" && typeof Blob !== "undefined") {
      try {
        const blob = new Blob([svg], { type: "image/svg+xml;charset=utf-8" });
        const url = URL.createObjectURL(blob);
        const link = document.createElement("a");
        link.href = url;
        link.download = "nuklain_virtual_gel.svg";
        link.style.display = "none";
        document.body?.appendChild(link);
        link.click();
        link.remove();
        setTimeout(() => URL.revokeObjectURL(url), 1000);
      } catch {
        // Headless DOM without Blob URL support
      }
    }
    this.statusEl.textContent = `Exported SVG (${svg.length} bytes)`;
    return svg;
  }

  draw(): void {
    const state = this.store.getState();
    const gelSettings = state.gelSettings;
    const pctStr = gelSettings.percentAgarose.toFixed(1);
    if (this.percentSelectEl.value !== pctStr) {
      const hasPctOption = Array.from(this.percentSelectEl.querySelectorAll("option")).some(
        (o) => o.value === pctStr,
      );
      if (!hasPctOption) {
        const opt = document.createElement("option");
        opt.value = pctStr;
        opt.textContent = `${pctStr}% Agarose`;
        this.percentSelectEl.appendChild(opt);
      }
      this.percentSelectEl.value = pctStr;
    }
    if (this.ladderSelectEl.value !== gelSettings.ladder) {
      this.ladderSelectEl.value = gelSettings.ladder;
    }

    const rec = this.store.getActiveConstruct();
    const wrap = this.canvas.parentElement;
    const width = Math.max(320, wrap?.clientWidth || 520);
    const height = Math.max(260, wrap?.clientHeight || 400);
    const dpr = typeof window !== "undefined" ? Math.min(2, window.devicePixelRatio || 1) : 1;

    if (this.canvas.width !== Math.floor(width * dpr) || this.canvas.height !== Math.floor(height * dpr)) {
      this.canvas.width = Math.floor(width * dpr);
      this.canvas.height = Math.floor(height * dpr);
      this.canvas.style.width = `${width}px`;
      this.canvas.style.height = `${height}px`;
    }
    const ctx = this.canvas.getContext("2d");
    if (!ctx) return;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

    const previewLanes = state.digestPreviewLanes;
    const digests: GelDigestLaneInput[] =
      previewLanes.length > 0
        ? previewLanes
        : rec
          ? [{ id: "uncut", name: rec.name || rec.id, fragmentSizesBp: [rec.current.length] }]
          : [];

    const layout = buildVirtualGelLanes(digests, gelSettings.ladder, {
      width,
      height,
      gelPercent: gelSettings.percentAgarose,
      bandColor: state.uiConfig?.palettes?.gel_band_color,
    });
    this.lastLayout = layout;
    renderVirtualGelCanvas(ctx, layout, this.selectedBandId);
  }

  destroy(): void {
    this.unsubscribe();
  }
}
