// Classic read-only 4-color ABIF Sanger chromatogram trace, Phred QC bar, and double-peak viewer.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { SequenceRecordTS } from "../generated/schemas.ts";
import { pickContrastingTextColor } from "../state/selection_math.ts";
import type { WorkbenchStore } from "../state/store.ts";

export interface AbifDoublePeakTS {
  pos: number;
  primary_base: string;
  secondary_base: string;
  iupac_call: string;
  ratio: number;
  phred: number;
  in_trimmed: boolean;
}

export interface AbifTraceDataTS {
  schema?: string;
  format: "ab1" | "scf" | "fastq" | string;
  sample_id: string;
  dye_order: string;
  basecalls: string;
  phred: number[];
  peak_locations: number[];
  trace_len: number;
  trim_start: number;
  trim_end: number;
  trace_a: number[];
  trace_c: number[];
  trace_g: number[];
  trace_t: number[];
  double_peaks: AbifDoublePeakTS[];
  iupac_sequence?: string;
  trimmed_sequence?: string;
}

export interface ChromatogramChannelCurve {
  channel: "A" | "C" | "G" | "T";
  color: string;
  points: Array<{ x: number; y: number }>;
}

export interface ChromatogramBaseColumn {
  pos: number;
  base: string;
  iupacBase: string;
  phred: number;
  x: number;
  trimmedOut: boolean;
  doublePeak: AbifDoublePeakTS | null;
  lowQuality: boolean;
  selected: boolean;
}

export interface ChromatogramStripGeometry {
  width: number;
  height: number;
  startBp: number;
  endBp: number;
  sampleStart: number;
  sampleEnd: number;
  plotTop: number;
  plotBottom: number;
  phredTop: number;
  phredBottom: number;
  channels: ChromatogramChannelCurve[];
  columns: ChromatogramBaseColumn[];
  discrepancyPositions: number[];
  trimShadeLeftWidth: number;
  trimShadeRightX: number;
  trimShadeRightWidth: number;
}

export const CHROMATOGRAM_CHANNEL_COLORS = {
  light: {
    A: "#16A34A",
    C: "#2563EB",
    G: "#1E293B",
    T: "#DC2626",
  },
  dark: {
    A: "#22C55E",
    C: "#60A5FA",
    G: "#E2E8F0",
    T: "#F87171",
  },
} as const;

function asNumberArray(raw: unknown): number[] {
  if (!Array.isArray(raw)) {
    return [];
  }
  return raw.map((v) => (typeof v === "number" && Number.isFinite(v) ? v : Number(v) || 0));
}

export function extractAbifTraceData(record: SequenceRecordTS | null): AbifTraceDataTS | null {
  if (!record) {
    return null;
  }
  const feat = record.current.features.find(
    (f) => f.id === "__nkl_abif_trace" || f.type === "abif_trace",
  );
  if (!feat || !feat.qualifiers) {
    return null;
  }
  const rawPayload = (feat.qualifiers as Record<string, unknown>).abif_trace;
  if (!rawPayload) {
    return null;
  }
  let parsed: unknown = rawPayload;
  if (typeof rawPayload === "string") {
    try {
      parsed = JSON.parse(rawPayload);
    } catch {
      return null;
    }
  }
  if (typeof parsed !== "object" || parsed === null) {
    return null;
  }
  const obj = parsed as Record<string, unknown>;
  const basecalls = typeof obj.basecalls === "string" ? obj.basecalls : record.current.seq.join("");
  const traceA = asNumberArray(obj.trace_a);
  const traceC = asNumberArray(obj.trace_c);
  const traceG = asNumberArray(obj.trace_g);
  const traceT = asNumberArray(obj.trace_t);
  const phred = asNumberArray(obj.phred);
  const peakLocations = asNumberArray(obj.peak_locations);
  const doublePeaksRaw = Array.isArray(obj.double_peaks) ? obj.double_peaks : [];
  const double_peaks: AbifDoublePeakTS[] = doublePeaksRaw
    .filter((d): d is Record<string, unknown> => typeof d === "object" && d !== null)
    .map((d) => ({
      pos: Number(d.pos) || 0,
      primary_base: String(d.primary_base ?? "?"),
      secondary_base: String(d.secondary_base ?? "?"),
      iupac_call: String(d.iupac_call ?? d.primary_base ?? "N"),
      ratio: Number(d.ratio) || 0,
      phred: Number(d.phred) || 0,
      in_trimmed: Boolean(d.in_trimmed ?? true),
    }));

  const maxTrace = Math.max(traceA.length, traceC.length, traceG.length, traceT.length);
  const traceLen = typeof obj.trace_len === "number" && obj.trace_len > 0 ? obj.trace_len : maxTrace;
  return {
    schema: typeof obj.schema === "string" ? obj.schema : "nklabif/1.0",
    format: typeof obj.format === "string" ? obj.format : "ab1",
    sample_id: typeof obj.sample_id === "string" ? obj.sample_id : record.name || record.id,
    dye_order: typeof obj.dye_order === "string" ? obj.dye_order : "GATC",
    basecalls,
    phred,
    peak_locations: peakLocations,
    trace_len: traceLen,
    trim_start: typeof obj.trim_start === "number" ? Math.max(0, obj.trim_start) : 0,
    trim_end:
      typeof obj.trim_end === "number" ? Math.max(0, Math.min(basecalls.length, obj.trim_end)) : basecalls.length,
    trace_a: traceA,
    trace_c: traceC,
    trace_g: traceG,
    trace_t: traceT,
    double_peaks,
    iupac_sequence: typeof obj.iupac_sequence === "string" ? obj.iupac_sequence : undefined,
    trimmed_sequence: typeof obj.trimmed_sequence === "string" ? obj.trimmed_sequence : undefined,
  };
}

export function listTraceDiscrepancies(trace: AbifTraceDataTS): number[] {
  const set = new Set<number>();
  for (const dp of trace.double_peaks) {
    if (dp.ratio >= 0.25 && dp.pos >= 0 && dp.pos < trace.basecalls.length) {
      set.add(dp.pos);
    }
  }
  for (let i = trace.trim_start; i < trace.trim_end && i < trace.phred.length; i += 1) {
    if ((trace.phred[i] ?? 0) < 20) {
      set.add(i);
    }
  }
  return Array.from(set).sort((a, b) => a - b);
}

export function stepDiscrepancyIndex(
  positions: readonly number[],
  currentBp: number,
  direction: 1 | -1,
): number | null {
  if (positions.length === 0) {
    return null;
  }
  if (direction === 1) {
    const found = positions.find((p) => p > currentBp);
    return found !== undefined ? found : positions[0]!;
  }
  for (let i = positions.length - 1; i >= 0; i -= 1) {
    if (positions[i]! < currentBp) {
      return positions[i]!;
    }
  }
  return positions[positions.length - 1]!;
}

export function buildChromatogramStripGeometry(
  trace: AbifTraceDataTS,
  options: {
    width?: number;
    height?: number;
    startBp?: number;
    visibleBases?: number;
    selectedBp?: number | null;
    theme?: "light" | "dark";
  } = {},
): ChromatogramStripGeometry {
  const width = Math.max(320, Math.round(options.width ?? 760));
  const height = Math.max(130, Math.round(options.height ?? 168));
  const totalBases = Math.max(1, trace.basecalls.length);
  const visibleBases = Math.max(12, Math.min(totalBases, Math.round(options.visibleBases ?? 55)));
  const startBp = Math.max(0, Math.min(Math.max(0, totalBases - visibleBases), Math.round(options.startBp ?? 0)));
  const endBp = Math.min(totalBases, startBp + visibleBases);
  const dark = options.theme === "dark";
  const palette = dark ? CHROMATOGRAM_CHANNEL_COLORS.dark : CHROMATOGRAM_CHANNEL_COLORS.light;

  const phredTop = 4;
  const phredBottom = 26;
  const baseHeaderY = 44;
  const plotTop = baseHeaderY + 6;
  const plotBottom = height - 14;
  const plotHeight = Math.max(24, plotBottom - plotTop);

  const peaks = trace.peak_locations;
  const rawTraceLen = Math.max(
    1,
    trace.trace_a.length,
    trace.trace_c.length,
    trace.trace_g.length,
    trace.trace_t.length,
  );
  const peakAt = (bpIdx: number): number => {
    if (peaks.length > 0) {
      const clamped = Math.max(0, Math.min(peaks.length - 1, bpIdx));
      return peaks[clamped] ?? Math.round((clamped / Math.max(1, totalBases - 1)) * (rawTraceLen - 1));
    }
    return Math.round(((bpIdx + 0.5) / totalBases) * (rawTraceLen - 1));
  };

  const scaleArr = rawTraceLen > 0 && trace.trace_len > 0 ? rawTraceLen / trace.trace_len : 1;
  const toSampleIdx = (peakLoc: number): number =>
    Math.max(0, Math.min(rawTraceLen - 1, peakLoc * scaleArr));
  const sampleSpanScaled = Math.max(
    1,
    toSampleIdx(peakAt(Math.max(startBp, endBp - 1)) + 8) - toSampleIdx(Math.max(0, peakAt(startBp) - 8)),
  );
  const s0Scaled = toSampleIdx(Math.max(0, peakAt(startBp) - 8));
  const s1Scaled = Math.min(rawTraceLen - 1, Math.ceil(s0Scaled + sampleSpanScaled));

  let maxSignal = 100;
  for (const arr of [trace.trace_a, trace.trace_c, trace.trace_g, trace.trace_t]) {
    for (let i = Math.floor(s0Scaled); i <= s1Scaled && i < arr.length; i += 1) {
      if ((arr[i] ?? 0) > maxSignal) {
        maxSignal = arr[i]!;
      }
    }
  }

  const xFromSample = (sampleIdx: number): number =>
    ((sampleIdx - s0Scaled) / Math.max(1, s1Scaled - s0Scaled)) * (width - 16) + 8;

  const buildChannel = (channel: "A" | "C" | "G" | "T", arr: number[]): ChromatogramChannelCurve => {
    const pts: Array<{ x: number; y: number }> = [];
    if (arr.length > 0) {
      const step = Math.max(1, Math.floor((s1Scaled - s0Scaled) / Math.max(160, width)));
      for (let idx = Math.floor(s0Scaled); idx <= s1Scaled && idx < arr.length; idx += step) {
        const val = Math.max(0, arr[idx] ?? 0);
        const y = plotBottom - (val / maxSignal) * plotHeight;
        pts.push({ x: Math.round(xFromSample(idx) * 10) / 10, y: Math.round(y * 10) / 10 });
      }
    }
    return { channel, color: palette[channel], points: pts };
  };

  const doublePeakByPos = new Map<number, AbifDoublePeakTS>();
  for (const dp of trace.double_peaks) {
    if (dp.ratio >= 0.25) {
      doublePeakByPos.set(dp.pos, dp);
    }
  }

  const columns: ChromatogramBaseColumn[] = [];
  const colSpacing = (width - 16) / Math.max(1, endBp - startBp);
  for (let pos = startBp; pos < endBp; pos += 1) {
    const peak = peakAt(pos);
    const x =
      peaks.length > 0
        ? xFromSample(toSampleIdx(peak))
        : 8 + (pos - startBp + 0.5) * colSpacing;
    const base = trace.basecalls[pos] ?? "N";
    const dp = doublePeakByPos.get(pos) ?? null;
    const phred = trace.phred[pos] ?? 30;
    columns.push({
      pos,
      base,
      iupacBase: dp ? dp.iupac_call : base,
      phred,
      x: Math.round(x * 10) / 10,
      trimmedOut: pos < trace.trim_start || pos >= trace.trim_end,
      doublePeak: dp,
      lowQuality: phred < 20,
      selected: options.selectedBp === pos,
    });
  }

  let trimShadeLeftWidth = 0;
  let trimShadeRightX = width;
  let trimShadeRightWidth = 0;
  if (trace.trim_start > startBp) {
    const cutCol = columns.find((c) => c.pos >= trace.trim_start);
    trimShadeLeftWidth = cutCol ? Math.max(0, cutCol.x - colSpacing * 0.45) : width;
  }
  if (trace.trim_end < endBp) {
    const cutCol = columns.find((c) => c.pos >= trace.trim_end);
    trimShadeRightX = cutCol ? Math.max(0, cutCol.x - colSpacing * 0.45) : 0;
    trimShadeRightWidth = Math.max(0, width - trimShadeRightX);
  }

  const sampleStart = Math.floor(s0Scaled);
  const sampleEnd = s1Scaled;
  return {
    width,
    height,
    startBp,
    endBp,
    sampleStart,
    sampleEnd,
    plotTop,
    plotBottom,
    phredTop,
    phredBottom,
    channels: [
      buildChannel("A", trace.trace_a),
      buildChannel("C", trace.trace_c),
      buildChannel("G", trace.trace_g),
      buildChannel("T", trace.trace_t),
    ],
    columns,
    discrepancyPositions: listTraceDiscrepancies(trace),
    trimShadeLeftWidth,
    trimShadeRightX,
    trimShadeRightWidth,
    // Keep unused var quiet for sampleSpan reference
  };
}

export function renderChromatogramCanvas(
  canvas: HTMLCanvasElement,
  geometry: ChromatogramStripGeometry,
  theme: "light" | "dark" = "light",
): void {
  const ctx = canvas.getContext("2d");
  if (!ctx) {
    return;
  }
  const dpr = typeof window !== "undefined" && window.devicePixelRatio ? Math.min(2, window.devicePixelRatio) : 1;
  const targetW = Math.round(geometry.width * dpr);
  const targetH = Math.round(geometry.height * dpr);
  if (canvas.width !== targetW || canvas.height !== targetH) {
    canvas.width = targetW;
    canvas.height = targetH;
  }
  ctx.save();
  ctx.scale(dpr, dpr);

  const bg = theme === "dark" ? "#0F172A" : "#FFFFFF";
  ctx.fillStyle = bg;
  ctx.fillRect(0, 0, geometry.width, geometry.height);

  // Shaded low-quality Mott/running trim ends
  ctx.fillStyle = theme === "dark" ? "rgba(15, 23, 42, 0.55)" : "rgba(148, 163, 184, 0.20)";
  if (geometry.trimShadeLeftWidth > 0) {
    ctx.fillRect(0, 0, geometry.trimShadeLeftWidth, geometry.height);
  }
  if (geometry.trimShadeRightWidth > 0) {
    ctx.fillRect(geometry.trimShadeRightX, 0, geometry.trimShadeRightWidth, geometry.height);
  }

  // Phred baseline + threshold line (Q20)
  const phredRange = Math.max(10, geometry.phredBottom - geometry.phredTop);
  const q20Y = geometry.phredBottom - (20 / 60) * phredRange;
  ctx.strokeStyle = theme === "dark" ? "rgba(148, 163, 184, 0.28)" : "rgba(148, 163, 184, 0.4)";
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.moveTo(0, q20Y);
  ctx.lineTo(geometry.width, q20Y);
  ctx.stroke();

  const barW = Math.max(
    3,
    Math.min(12, geometry.width / Math.max(1, geometry.columns.length * 1.45)),
  );
  for (const col of geometry.columns) {
    if (col.selected) {
      ctx.fillStyle = "rgba(245, 158, 11, 0.16)";
      ctx.fillRect(col.x - barW, 0, barW * 2, geometry.height);
    }
    const barH = Math.max(2, (Math.min(60, Math.max(0, col.phred)) / 60) * phredRange);
    ctx.fillStyle = col.lowQuality ? "#EF4444" : col.trimmedOut ? "#94A3B8" : "#0EA5E9";
    ctx.fillRect(col.x - barW * 0.45, geometry.phredBottom - barH, barW * 0.9, barH);
  }

  // Trace curves
  for (const ch of geometry.channels) {
    if (ch.points.length < 2) {
      continue;
    }
    ctx.save();
    ctx.strokeStyle = ch.color;
    ctx.lineWidth = 1.4;
    ctx.beginPath();
    ctx.moveTo(ch.points[0]!.x, ch.points[0]!.y);
    for (let i = 1; i < ch.points.length; i += 1) {
      ctx.lineTo(ch.points[i]!.x, ch.points[i]!.y);
    }
    ctx.stroke();
    ctx.restore();
  }

  // Basecalls + >=25% double-peak mismatch callout badges
  ctx.textAlign = "center";
  ctx.textBaseline = "middle";
  const baseColors = theme === "dark" ? CHROMATOGRAM_CHANNEL_COLORS.dark : CHROMATOGRAM_CHANNEL_COLORS.light;
  for (const col of geometry.columns) {
    if (col.doublePeak) {
      ctx.fillStyle = "#FEF08A";
      ctx.fillRect(col.x - 7, 29, 14, 15);
      ctx.strokeStyle = "#B45309";
      ctx.lineWidth = 1;
      ctx.strokeRect(col.x - 7, 29, 14, 15);
      ctx.fillStyle = pickContrastingTextColor("#FEF08A");
      ctx.font = "700 10px ui-monospace, monospace";
      ctx.fillText(col.iupacBase, col.x, 36.5);
    } else {
      const baseColor =
        baseColors[col.base.toUpperCase() as "A" | "C" | "G" | "T"] ??
        (theme === "dark" ? "#CBD5E1" : "#334155");
      ctx.fillStyle = baseColor;
      ctx.font = "600 10px ui-monospace, monospace";
      ctx.fillText(col.base, col.x, 36.5);
    }
    if (col.pos % 10 === 0) {
      ctx.fillStyle = theme === "dark" ? "#94A3B8" : "#64748B";
      ctx.font = "500 9px ui-monospace, monospace";
      ctx.fillText(String(col.pos + 1), col.x, geometry.height - 6);
    }
  }

  ctx.restore();
}

export function renderChromatogramSvg(
  geometry: ChromatogramStripGeometry,
  theme: "light" | "dark" = "light",
): string {
  const bg = theme === "dark" ? "#0F172A" : "#FFFFFF";
  const parts: string[] = [
    `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${geometry.width} ${geometry.height}" width="${geometry.width}" height="${geometry.height}" class="nkl-trace-svg">`,
    `<rect x="0" y="0" width="${geometry.width}" height="${geometry.height}" fill="${bg}" />`,
  ];
  if (geometry.trimShadeLeftWidth > 0) {
    parts.push(
      `<rect x="0" y="0" width="${geometry.trimShadeLeftWidth}" height="${geometry.height}" fill="rgba(148,163,184,0.2)" />`,
    );
  }
  if (geometry.trimShadeRightWidth > 0) {
    parts.push(
      `<rect x="${geometry.trimShadeRightX}" y="0" width="${geometry.trimShadeRightWidth}" height="${geometry.height}" fill="rgba(148,163,184,0.2)" />`,
    );
  }
  for (const ch of geometry.channels) {
    if (ch.points.length < 2) {
      continue;
    }
    const d = ch.points.map((p, idx) => `${idx === 0 ? "M" : "L"}${p.x},${p.y}`).join(" ");
    parts.push(`<path d="${d}" fill="none" stroke="${ch.color}" stroke-width="1.4" />`);
  }
  for (const col of geometry.columns) {
    const label = col.doublePeak ? col.iupacBase : col.base;
    parts.push(
      `<text x="${col.x}" y="38" text-anchor="middle" font-size="10" font-family="ui-monospace, monospace" fill="${col.doublePeak ? "#0F172A" : "#334155"}">${label}</text>`,
    );
  }
  parts.push("</svg>");
  return parts.join("");
}

export class TraceAlignmentViewer {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private windowStart = 0;
  private visibleBases = 55;
  private lastGeometry: ChromatogramStripGeometry | null = null;
  private unsub: (() => void) | null = null;
  private headerMetaEl: HTMLElement | null = null;
  private canvasEl: HTMLCanvasElement | null = null;

  constructor(container: HTMLElement, store: WorkbenchStore) {
    this.container = container;
    this.store = store;
    this.buildDom();
    this.unsub = this.store.subscribe(() => {
      this.syncWindowWithSelection();
      this.render();
    });
    this.syncWindowWithSelection();
    this.render();
  }

  private buildDom(): void {
    this.container.className = "nkl-trace-panel";
    this.container.innerHTML = "";

    const bar = document.createElement("div");
    bar.className = "nkl-trace-toolbar";

    this.headerMetaEl = document.createElement("span");
    this.headerMetaEl.className = "nkl-trace-meta";
    bar.appendChild(this.headerMetaEl);

    const actions = document.createElement("div");
    actions.className = "nkl-trace-actions";

    const makeBtn = (label: string, testId: string, onClick: () => void): HTMLButtonElement => {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "nkl-btn";
      btn.dataset.testid = testId;
      btn.textContent = label;
      btn.addEventListener("click", onClick);
      return btn;
    };

    actions.appendChild(makeBtn("◀ 25 bp", "trace-scroll-prev", () => this.pan(-25)));
    actions.appendChild(makeBtn("25 bp ▶", "trace-scroll-next", () => this.pan(25)));
    actions.appendChild(makeBtn("Prev Discrepancy", "trace-prev-discrepancy", () => this.jumpDiscrepancy(-1)));
    actions.appendChild(makeBtn("Next Discrepancy", "trace-next-discrepancy", () => this.jumpDiscrepancy(1)));

    bar.appendChild(actions);
    this.container.appendChild(bar);

    this.canvasEl = document.createElement("canvas");
    this.canvasEl.className = "nkl-trace-canvas";
    this.canvasEl.dataset.testid = "abif-chromatogram-canvas";
    this.canvasEl.addEventListener("click", (ev) => {
      if (!this.canvasEl || !this.lastGeometry) {
        return;
      }
      const rect = this.canvasEl.getBoundingClientRect();
      const x = ev.clientX - rect.left;
      let best: ChromatogramBaseColumn | null = null;
      let bestDist = Number.POSITIVE_INFINITY;
      for (const col of this.lastGeometry.columns) {
        const dist = Math.abs(col.x - x);
        if (dist < bestDist) {
          bestDist = dist;
          best = col;
        }
      }
      if (best) {
        this.store.setSelection([best.pos, best.pos + 1], { recordSnapshot: true });
        this.store.requestSequenceJump(best.pos);
      }
    });
    this.container.appendChild(this.canvasEl);
  }

  private pan(delta: number): void {
    const trace = extractAbifTraceData(this.store.getActiveConstruct());
    if (!trace) {
      return;
    }
    this.windowStart = Math.max(
      0,
      Math.min(Math.max(0, trace.basecalls.length - this.visibleBases), this.windowStart + delta),
    );
    this.render();
  }

  private jumpDiscrepancy(direction: 1 | -1): void {
    const trace = extractAbifTraceData(this.store.getActiveConstruct());
    if (!trace) {
      return;
    }
    const positions = listTraceDiscrepancies(trace);
    const cur = this.store.getState().selection?.[0] ?? this.windowStart;
    const nextPos = stepDiscrepancyIndex(positions, cur, direction);
    if (nextPos === null) {
      return;
    }
    this.windowStart = Math.max(0, Math.min(Math.max(0, trace.basecalls.length - this.visibleBases), nextPos - Math.floor(this.visibleBases / 2)));
    this.store.setSelection([nextPos, Math.min(trace.basecalls.length, nextPos + 1)], {
      recordSnapshot: true,
    });
    this.store.requestSequenceJump(nextPos);
    this.render();
  }

  private syncWindowWithSelection(): void {
    const state = this.store.getState();
    const trace = extractAbifTraceData(this.store.getActiveConstruct());
    if (!trace || !state.selection) {
      return;
    }
    const bp = state.selection[0];
    if (bp < this.windowStart || bp >= this.windowStart + this.visibleBases) {
      this.windowStart = Math.max(
        0,
        Math.min(Math.max(0, trace.basecalls.length - this.visibleBases), bp - Math.floor(this.visibleBases / 2)),
      );
    }
  }

  render(): void {
    const state = this.store.getState();
    const trace = extractAbifTraceData(this.store.getActiveConstruct());
    if (!trace) {
      this.container.style.display = "none";
      return;
    }
    this.container.style.display = "flex";
    const discrepancies = listTraceDiscrepancies(trace);
    const dblCount = trace.double_peaks.filter((d) => d.ratio >= 0.25).length;
    if (this.headerMetaEl) {
      this.headerMetaEl.textContent = `ABIF Chromatogram · ${trace.sample_id} · Dye ${trace.dye_order} · Trim ${trace.trim_start + 1}..${trace.trim_end} · Mixed peaks >=25%: ${dblCount} · Discrepancies: ${discrepancies.length}`;
    }
    const width = Math.max(480, Math.round(this.container.clientWidth || 760));
    const geom = buildChromatogramStripGeometry(trace, {
      width,
      height: 162,
      startBp: this.windowStart,
      visibleBases: this.visibleBases,
      selectedBp: state.selection?.[0] ?? null,
      theme: state.theme,
    });
    this.lastGeometry = geom;
    if (this.canvasEl) {
      this.canvasEl.style.width = `${geom.width}px`;
      this.canvasEl.style.height = `${geom.height}px`;
      renderChromatogramCanvas(this.canvasEl, geom, state.theme);
    }
  }

  destroy(): void {
    this.unsub?.();
    this.unsub = null;
  }
}
