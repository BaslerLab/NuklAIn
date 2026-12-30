// Pure WCAG color contrast, SantaLucia thermodynamics, and genomic interval selection helpers.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

export type SelectionRange = [number, number];

export interface NormalizedFeaturePaint {
  fillColor: string;
  effectiveFill: string;
  borderColor: string;
  textColor: "#0F172A" | "#FFFFFF";
  haloColor: string;
  isPaleNormalized: boolean;
}

export interface PolymerasePresetInfo {
  name: "Q5" | "Phusion" | "Taq" | "Platinum_II";
  naMm: number;
  mgMm: number;
  dntpMm: number;
  primerConcNm: number;
  extensionSecPerKb: number;
  adds3PrimeA: boolean;
  defaultTargetTm: number;
}

export interface SelectionSummaryMetrics {
  start0: number;
  end0: number;
  start1Based: number;
  end1Based: number;
  lengthBp: number;
  aaCount: number | null;
  gcPct: number;
  tmC: number | null;
  dnaPreview: string;
  overlappingFeatures: Array<{
    id: string;
    label: string;
    type: string;
    start: number;
    end: number;
    strand: number;
  }>;
}

export const POLYMERASE_PRESETS: Record<string, PolymerasePresetInfo> = {
  Q5: {
    name: "Q5",
    naMm: 50.0,
    mgMm: 2.0,
    dntpMm: 0.2,
    primerConcNm: 500.0,
    extensionSecPerKb: 20.0,
    adds3PrimeA: false,
    defaultTargetTm: 60.0,
  },
  Phusion: {
    name: "Phusion",
    naMm: 50.0,
    mgMm: 1.5,
    dntpMm: 0.2,
    primerConcNm: 500.0,
    extensionSecPerKb: 30.0,
    adds3PrimeA: false,
    defaultTargetTm: 60.0,
  },
  Taq: {
    name: "Taq",
    naMm: 50.0,
    mgMm: 1.5,
    dntpMm: 0.2,
    primerConcNm: 200.0,
    extensionSecPerKb: 60.0,
    adds3PrimeA: true,
    defaultTargetTm: 55.0,
  },
  Platinum_II: {
    name: "Platinum_II",
    naMm: 50.0,
    mgMm: 1.5,
    dntpMm: 0.2,
    primerConcNm: 200.0,
    extensionSecPerKb: 15.0,
    adds3PrimeA: true,
    defaultTargetTm: 60.0,
  },
};

export function isTechnicalInternalFeature(feat: { id?: string | null; type?: string | null }): boolean {
  return feat.id === "__nkl_abif_trace" || feat.type === "abif_trace";
}

const _PARSE_HEX_CACHE = new Map<string, { r: number; g: number; b: number } | null>();
const _LUM_CACHE = new Map<string, number>();
const _PAINT_CACHE = new Map<string, NormalizedFeaturePaint>();
const _MAX_PAINT_CACHE_ENTRIES = 512;

const _SRGB_LINEAR_LUT = (() => {
  const lut = new Float64Array(256);
  for (let i = 0; i < 256; i++) {
    const s = i / 255;
    lut[i] = s <= 0.04045 ? s / 12.92 : ((s + 0.055) / 1.055) ** 2.4;
  }
  return lut;
})();

export function parseHexColor(hex: string): { r: number; g: number; b: number } | null {
  const cached = _PARSE_HEX_CACHE.get(hex);
  if (cached !== undefined) {
    return cached;
  }
  const cleaned = hex.trim().replace(/^#/, "");
  let parsed: { r: number; g: number; b: number } | null = null;
  if (/^[0-9a-fA-F]{3}$/.test(cleaned)) {
    parsed = {
      r: parseInt(cleaned[0] + cleaned[0], 16),
      g: parseInt(cleaned[1] + cleaned[1], 16),
      b: parseInt(cleaned[2] + cleaned[2], 16),
    };
  } else if (/^[0-9a-fA-F]{6}$/.test(cleaned) || /^[0-9a-fA-F]{8}$/.test(cleaned)) {
    parsed = {
      r: parseInt(cleaned.slice(0, 2), 16),
      g: parseInt(cleaned.slice(2, 4), 16),
      b: parseInt(cleaned.slice(4, 6), 16),
    };
  }
  if (_PARSE_HEX_CACHE.size >= _MAX_PAINT_CACHE_ENTRIES) {
    _PARSE_HEX_CACHE.clear();
  }
  _PARSE_HEX_CACHE.set(hex, parsed);
  return parsed;
}

export function toHexColor(r: number, g: number, b: number): string {
  const clampByte = (v: number): string =>
    Math.max(0, Math.min(255, Math.round(v))).toString(16).padStart(2, "0");
  return `#${clampByte(r)}${clampByte(g)}${clampByte(b)}`;
}

export function blendHexColors(fgHex: string, bgHex: string, alpha: number): string {
  const fg = parseHexColor(fgHex);
  const bg = parseHexColor(bgHex) ?? { r: 255, g: 255, b: 255 };
  if (!fg) {
    return toHexColor(bg.r, bg.g, bg.b);
  }
  const a = Math.max(0, Math.min(1, alpha));
  return toHexColor(
    fg.r * a + bg.r * (1 - a),
    fg.g * a + bg.g * (1 - a),
    fg.b * a + bg.b * (1 - a),
  );
}

/**
 * Compute WCAG 2.1 sRGB relative luminance in [0, 1].
 */
export function computeRelativeLuminance(hex: string): number {
  const cached = _LUM_CACHE.get(hex);
  if (cached !== undefined) {
    return cached;
  }
  const rgb = parseHexColor(hex);
  if (!rgb) {
    return 0.5;
  }
  const lum =
    0.2126 * (_SRGB_LINEAR_LUT[rgb.r] ?? 0) +
    0.7152 * (_SRGB_LINEAR_LUT[rgb.g] ?? 0) +
    0.0722 * (_SRGB_LINEAR_LUT[rgb.b] ?? 0);
  if (_LUM_CACHE.size >= _MAX_PAINT_CACHE_ENTRIES) {
    _LUM_CACHE.clear();
  }
  _LUM_CACHE.set(hex, lum);
  return lum;
}

/**
 * Compute WCAG contrast ratio in [1, 21] between two hex colors.
 */
export function computeContrastRatio(fgHex: string, bgHex: string): number {
  const l1 = computeRelativeLuminance(fgHex);
  const l2 = computeRelativeLuminance(bgHex);
  const lighter = Math.max(l1, l2);
  const darker = Math.min(l1, l2);
  return (lighter + 0.05) / (darker + 0.05);
}

/**
 * Choose `#0F172A` or `#FFFFFF` maximizing WCAG contrast against `bgHex`.
 */
export function pickContrastingTextColor(bgHex: string): "#0F172A" | "#FFFFFF" {
  const darkRatio = computeContrastRatio("#0F172A", bgHex);
  const lightRatio = computeContrastRatio("#FFFFFF", bgHex);
  return darkRatio >= lightRatio ? "#0F172A" : "#FFFFFF";
}

/**
 * Normalize SnapGene pale/white fills on light canvases and guarantee WCAG >= 4.5:1 label readability.
 */
export function normalizeFeaturePaint(
  rawHex: string,
  canvasBg: string,
  darkTheme = false,
  fillAlpha = 0.96,
): NormalizedFeaturePaint {
  const cacheKey = `${rawHex}|${canvasBg}|${darkTheme ? 1 : 0}|${fillAlpha}`;
  const cached = _PAINT_CACHE.get(cacheKey);
  if (cached !== undefined) {
    return cached;
  }

  const parsed = parseHexColor(rawHex);
  let fillColor = parsed ? toHexColor(parsed.r, parsed.g, parsed.b) : "#64748B";
  const lum = computeRelativeLuminance(fillColor);
  let isPaleNormalized = false;
  let borderColor = fillColor;

  if (!darkTheme && lum > 0.88) {
    isPaleNormalized = true;
    fillColor = lum > 0.96 ? "#E2E8F0" : blendHexColors(fillColor, "#CBD5E1", 0.14);
    borderColor = "#334155";
  } else if (darkTheme && lum < 0.04) {
    isPaleNormalized = true;
    fillColor = blendHexColors(fillColor, "#64748B", 0.28);
    borderColor = "#94A3B8";
  } else {
    borderColor = darkTheme ? blendHexColors(fillColor, "#F8FAFC", 0.78) : blendHexColors(fillColor, "#0F172A", 0.72);
  }

  let effectiveFill = blendHexColors(fillColor, canvasBg, fillAlpha);
  let textColor = pickContrastingTextColor(effectiveFill);
  if (computeContrastRatio(textColor, effectiveFill) < 4.5) {
    // Nudge mid-tone dead-zone colors slightly away from the 0.198 luminance crossover.
    fillColor = darkTheme ? blendHexColors(fillColor, "#0F172A", 0.85) : blendHexColors(fillColor, "#FFFFFF", 0.88);
    effectiveFill = blendHexColors(fillColor, canvasBg, fillAlpha);
    textColor = pickContrastingTextColor(effectiveFill);
  }

  const haloColor = textColor === "#FFFFFF" ? "rgba(15, 23, 42, 0.72)" : "rgba(255, 255, 255, 0.86)";
  const result: NormalizedFeaturePaint = {
    fillColor,
    effectiveFill,
    borderColor,
    textColor,
    haloColor,
    isPaleNormalized,
  };
  if (_PAINT_CACHE.size >= _MAX_PAINT_CACHE_ENTRIES) {
    _PAINT_CACHE.clear();
  }
  _PAINT_CACHE.set(cacheKey, result);
  return result;
}

export function wrapCoord(bp: number, len: number): number {
  if (len <= 0) {
    return 0;
  }
  return ((Math.trunc(bp) % len) + len) % len;
}

export function intervalLength(start: number, end: number, len: number, isCircular: boolean): number {
  if (len <= 0) {
    return 0;
  }
  const s = wrapCoord(start, len);
  const e = wrapCoord(end, len);
  if (end === len && start === 0) {
    return len;
  }
  if (!isCircular) {
    return Math.max(0, Math.min(len, end) - Math.max(0, start));
  }
  if (s === e) {
    return start !== end ? len : 0;
  }
  return e > s ? e - s : len - s + e;
}

export function intervalContainsBp(
  bp: number,
  start: number,
  end: number,
  len: number,
  isCircular: boolean,
): boolean {
  if (len <= 0) {
    return false;
  }
  const p = wrapCoord(bp, len);
  if (!isCircular) {
    return p >= start && p < end;
  }
  if (start === 0 && end >= len) {
    return true;
  }
  const s = wrapCoord(start, len);
  const e = wrapCoord(end, len);
  if (s === e) {
    return start !== end;
  }
  return s < e ? p >= s && p < e : p >= s || p < e;
}

export function intervalContainsInterval(
  outerStart: number,
  outerEnd: number,
  innerStart: number,
  innerEnd: number,
  len: number,
  isCircular: boolean,
): boolean {
  const outerLen = intervalLength(outerStart, outerEnd, len, isCircular);
  const innerLen = intervalLength(innerStart, innerEnd, len, isCircular);
  if (innerLen === 0 || outerLen < innerLen) {
    return false;
  }
  if (outerLen >= len) {
    return true;
  }
  if (!isCircular) {
    return innerStart >= outerStart && innerEnd <= outerEnd;
  }
  const oS = wrapCoord(outerStart, len);
  const iS = wrapCoord(innerStart, len);
  const offset = (iS - oS + len) % len;
  return offset + innerLen <= outerLen;
}

export function extractIntervalSequence(
  sequence: string,
  start: number,
  end: number,
  isCircular: boolean,
): string {
  const len = sequence.length;
  if (len === 0) {
    return "";
  }
  if (!isCircular) {
    const s = Math.max(0, Math.min(len, Math.trunc(start)));
    const e = Math.max(s, Math.min(len, Math.trunc(end)));
    return sequence.slice(s, e);
  }
  if (start === 0 && end === len) {
    return sequence;
  }
  const s = wrapCoord(start, len);
  const e = wrapCoord(end, len);
  if (s === e) {
    return start !== end ? sequence.slice(s) + sequence.slice(0, s) : "";
  }
  return s < e ? sequence.slice(s, e) : sequence.slice(s) + sequence.slice(0, e);
}

export function reverseComplementDna(seq: string): string {
  const comp: Record<string, string> = {
    A: "T",
    T: "A",
    C: "G",
    G: "C",
    R: "Y",
    Y: "R",
    S: "S",
    W: "W",
    K: "M",
    M: "K",
    B: "V",
    V: "B",
    D: "H",
    H: "D",
    N: "N",
  };
  let out = "";
  for (let i = seq.length - 1; i >= 0; i -= 1) {
    const ch = seq[i]?.toUpperCase() ?? "N";
    out += comp[ch] ?? ch;
  }
  return out;
}

/**
 * Compute genomic union [start, end) covering both intervals A and B cleanly.
 * On circular plasmids, picks the shorter origin-respecting arc covering both A and B.
 */
export function computeFeatureUnionInterval(
  a: { start: number; end: number },
  b: { start: number; end: number },
  len: number,
  isCircular: boolean,
): SelectionRange {
  if (len <= 0) {
    return [0, 0];
  }
  if (!isCircular) {
    const s = Math.max(0, Math.min(a.start, b.start));
    const e = Math.min(len, Math.max(a.end, b.end));
    return [s, Math.max(s + 1, e)];
  }
  if (intervalContainsInterval(a.start, a.end, b.start, b.end, len, true)) {
    return [a.start, a.end];
  }
  if (intervalContainsInterval(b.start, b.end, a.start, a.end, len, true)) {
    return [b.start, b.end];
  }
  const candidates: Array<{ range: SelectionRange; length: number }> = [
    { range: [wrapCoord(a.start, len), b.end === len ? len : wrapCoord(b.end, len)], length: 0 },
    { range: [wrapCoord(b.start, len), a.end === len ? len : wrapCoord(a.end, len)], length: 0 },
  ];
  const valid = candidates
    .map((c) => ({
      range: c.range,
      length: intervalLength(c.range[0], c.range[1], len, true),
    }))
    .filter(
      (c) =>
        intervalContainsInterval(c.range[0], c.range[1], a.start, a.end, len, true) &&
        intervalContainsInterval(c.range[0], c.range[1], b.start, b.end, len, true),
    )
    .sort((x, y) => x.length - y.length);
  if (valid.length > 0) {
    return valid[0]!.range;
  }
  const nonWrapStart = Math.max(0, Math.min(a.start, b.start));
  const nonWrapEnd = Math.min(len, Math.max(a.end, b.end));
  return [nonWrapStart, nonWrapEnd];
}

/**
 * Compute oriented PCR amplicon interval `[fwd.start, rev.end)` for two opposite-strand primers.
 */
export function computePrimerPairAmpliconInterval(
  p1: { start: number; end: number; strand: number },
  p2: { start: number; end: number; strand: number },
  len: number,
  isCircular: boolean,
): SelectionRange | null {
  if (len <= 0) {
    return null;
  }
  if (p1.strand === p2.strand && p1.strand !== 0) {
    return null;
  }
  let fwd = p1;
  let rev = p2;
  if (p1.strand === -1 || p2.strand === 1) {
    fwd = p2;
    rev = p1;
  }
  if (!isCircular) {
    if (rev.end > fwd.start) {
      return [Math.max(0, fwd.start), Math.min(len, rev.end)];
    }
    return [Math.max(0, Math.min(p1.start, p2.start)), Math.min(len, Math.max(p1.end, p2.end))];
  }
  const s = wrapCoord(fwd.start, len);
  const e = rev.end === len ? len : wrapCoord(rev.end, len);
  return [s, e];
}

/**
 * Extend selection smoothly on Shift+Click from `anchor` to `target` across all viewers.
 */
export function computeUniversalShiftSelection(
  anchor: SelectionRange,
  target: SelectionRange,
  len: number,
  isCircular: boolean,
): SelectionRange {
  if (len <= 0) {
    return [0, 0];
  }
  const aObj = { start: anchor[0], end: anchor[1] };
  const tObj = { start: target[0], end: target[1] };
  return computeFeatureUnionInterval(aObj, tObj, len, isCircular);
}

const SANTALUCIA_1998_NN: Record<string, [number, number]> = {
  AA: [-7.9, -22.2],
  TT: [-7.9, -22.2],
  AT: [-7.2, -20.4],
  TA: [-7.2, -21.3],
  CA: [-8.5, -22.7],
  TG: [-8.5, -22.7],
  GT: [-8.4, -22.4],
  AC: [-8.4, -22.4],
  CT: [-7.8, -21.0],
  AG: [-7.8, -21.0],
  GA: [-8.2, -22.2],
  TC: [-8.2, -22.2],
  CG: [-10.6, -27.2],
  GC: [-9.8, -24.4],
  GG: [-8.0, -19.9],
  CC: [-8.0, -19.9],
};
const GAS_CONSTANT_CAL = 1.9872;
const DEAMBIGUATE_MAP: Record<string, string> = {
  R: "A",
  Y: "C",
  S: "G",
  W: "A",
  K: "G",
  M: "A",
  B: "C",
  D: "A",
  H: "A",
  V: "A",
  N: "A",
};

function sanitizeDnaForThermo(seq: string): string {
  const upper = seq.toUpperCase().replace(/[^A-Z]/g, "");
  let out = "";
  for (let i = 0; i < upper.length; i += 1) {
    const ch = upper[i]!;
    if (ch === "U") {
      out += "T";
    } else if (ch === "A" || ch === "C" || ch === "G" || ch === "T") {
      out += ch;
    } else {
      out += DEAMBIGUATE_MAP[ch] ?? "A";
    }
  }
  return out;
}

export function computeGcPct(seq: string): number {
  const clean = seq.toUpperCase().replace(/[^ACGTURYSWKMBDHVN]/g, "");
  if (clean.length === 0) {
    return 0;
  }
  let gc = 0;
  for (let i = 0; i < clean.length; i += 1) {
    const ch = clean[i]!;
    if (ch === "G" || ch === "C" || ch === "S") {
      gc += 1;
    }
  }
  return Math.round((gc / clean.length) * 1000) / 10;
}

function calcFreeMgMolar(mgMm: number, dntpMm: number): number {
  const mgM = Math.max(0, mgMm) * 1e-3;
  if (mgM === 0 || dntpMm <= 0) {
    return mgM;
  }
  const dntpM = dntpMm * 1e-3;
  const ka = 3.0e4;
  const disc = (ka * dntpM - ka * mgM + 1.0) ** 2 + 4.0 * ka * mgM;
  return Math.max(0, (-(ka * dntpM - ka * mgM + 1.0) + Math.sqrt(disc)) / (2.0 * ka));
}

/**
 * Pure SantaLucia (1998) + Owczarzy (2004/2008) primer Tm calculator matching Python `thermo.py`.
 */
export function computeSantaLuciaTm(
  seq: string,
  opts: {
    naMm?: number;
    mgMm?: number;
    dntpMm?: number;
    primerConcNm?: number;
    saltCorrection?: "owczarzy2008" | "owczarzy2004" | "santalucia1998";
    dmsoPct?: number;
  } = {},
): number {
  const clean = sanitizeDnaForThermo(seq);
  const n = clean.length;
  if (n < 2) {
    return 0;
  }
  const naMm = opts.naMm ?? 50.0;
  const mgMm = opts.mgMm ?? 2.0;
  const dntpMm = opts.dntpMm ?? 0.2;
  const primerConcNm = opts.primerConcNm ?? 500.0;
  const saltCorrection = opts.saltCorrection ?? "owczarzy2008";
  const dmsoShift = Math.max(0, opts.dmsoPct ?? 0) * -0.6;

  let dhKcal = 0;
  let dsCal = 0;
  for (let i = 0; i < n - 1; i += 1) {
    const pair = clean.slice(i, i + 2);
    const nn = SANTALUCIA_1998_NN[pair];
    if (nn) {
      dhKcal += nn[0];
      dsCal += nn[1];
    }
  }
  for (const terminal of [clean[0]!, clean[n - 1]!]) {
    if (terminal === "G" || terminal === "C") {
      dhKcal += 0.1;
      dsCal += -2.8;
    } else {
      dhKcal += 2.3;
      dsCal += 4.1;
    }
  }
  const isSelfComp = clean === reverseComplementDna(clean);
  if (isSelfComp) {
    dsCal += -1.4;
  }

  const dhCal = dhKcal * 1000.0;
  const ctM = Math.max(1e-12, primerConcNm * 1e-9);
  const effC = ctM / (isSelfComp ? 1.0 : 4.0);
  let gcCount = 0;
  for (let i = 0; i < n; i += 1) {
    if (clean[i] === "G" || clean[i] === "C") {
      gcCount += 1;
    }
  }
  const gcFrac = gcCount / n;

  const freeMgMm = Math.max(0, mgMm - dntpMm);
  const naEqMm = naMm + (freeMgMm > 0 ? 120.0 * Math.sqrt(freeMgMm) : 0);

  if (saltCorrection === "santalucia1998") {
    const naEqM = Math.max(1e-6, naEqMm * 1e-3);
    const dsCorr = dsCal + 0.368 * (n - 1) * Math.log(naEqM);
    const tmC = dhCal / (dsCorr + GAS_CONSTANT_CAL * Math.log(effC)) - 273.15 + dmsoShift;
    return Math.round(tmC * 10) / 10;
  }

  const tm1mInv = (dsCal + GAS_CONSTANT_CAL * Math.log(effC)) / dhCal;
  if (saltCorrection === "owczarzy2004") {
    const naEqM = Math.max(1e-6, naEqMm * 1e-3);
    const lnNa = Math.log(naEqM);
    const corr = (4.29 * gcFrac - 3.95) * 1e-5 * lnNa + 9.4e-6 * lnNa * lnNa;
    return Math.round((1.0 / (tm1mInv + corr) - 273.15 + dmsoShift) * 10) / 10;
  }

  const monM = Math.max(0, naMm) * 1e-3;
  const mgFree = calcFreeMgMolar(mgMm, dntpMm);
  if (mgFree <= 0) {
    const safeMon = Math.max(1e-6, monM);
    const lnNa = Math.log(safeMon);
    const corr = (4.29 * gcFrac - 3.95) * 1e-5 * lnNa + 9.4e-6 * lnNa * lnNa;
    return Math.round((1.0 / (tm1mInv + corr) - 273.15 + dmsoShift) * 10) / 10;
  }

  let a = 3.92;
  const b = -0.911;
  const c = 6.26;
  let d = 1.42;
  const e = -48.2;
  const f = 52.5;
  let g = 8.31;
  if (monM > 0) {
    const ratio = Math.sqrt(mgFree) / monM;
    if (ratio < 0.22) {
      const lnNa = Math.log(monM);
      const corr = (4.29 * gcFrac - 3.95) * 1e-5 * lnNa + 9.4e-6 * lnNa * lnNa;
      return Math.round((1.0 / (tm1mInv + corr) - 273.15 + dmsoShift) * 10) / 10;
    }
    if (ratio < 6.0) {
      const lnMon = Math.log(monM);
      a = 3.92 * (0.843 - 0.352 * Math.sqrt(monM) * lnMon);
      d = 1.42 * (1.279 - 4.03e-3 * lnMon - 8.03e-3 * lnMon * lnMon);
      g = 8.31 * (0.486 - 0.258 * lnMon + 5.25e-3 * lnMon * lnMon * lnMon);
    }
  }
  const lnMg = Math.log(mgFree);
  const corr =
    (a +
      b * lnMg +
      gcFrac * (c + d * lnMg) +
      (1.0 / (2.0 * Math.max(1, n - 1))) * (e + f * lnMg + g * lnMg * lnMg)) *
    1e-5;
  return Math.round((1.0 / (tm1mInv + corr) - 273.15 + dmsoShift) * 10) / 10;
}

export function computeRecommendedTa(
  tm1: number,
  tm2: number,
  polymerase: string,
  dmsoPct = 0,
): number {
  const lowTm = Math.min(tm1, tm2);
  const dmsoShift = Math.max(0, dmsoPct) * 0.6;
  let rawTa: number;
  if (polymerase === "Q5" || polymerase === "Phusion") {
    rawTa = Math.min(72.0, lowTm + 3.0) - dmsoShift;
  } else if (polymerase === "Platinum_II") {
    rawTa = 60.0 - dmsoShift;
  } else {
    rawTa = lowTm - 5.0 - dmsoShift;
  }
  return Math.round(Math.max(40.0, Math.min(75.0, rawTa)) * 10) / 10;
}

export function computeSelectionMetrics(
  sequence: string,
  selection: SelectionRange | null,
  features: ReadonlyArray<{
    id: string;
    label: string;
    type: string;
    start: number;
    end: number;
    strand: number;
  }>,
  isCircular: boolean,
  strand: 1 | -1 = 1,
): SelectionSummaryMetrics | null {
  if (!selection || sequence.length === 0) {
    return null;
  }
  const [start0, end0] = selection;
  const lengthBp = intervalLength(start0, end0, sequence.length, isCircular);
  if (lengthBp <= 0) {
    return null;
  }
  const rawDna = extractIntervalSequence(sequence, start0, end0, isCircular);
  const orientedDna = strand === -1 ? reverseComplementDna(rawDna) : rawDna;
  const gcPct = computeGcPct(orientedDna);
  const tmC = lengthBp >= 12 && lengthBp <= 60 ? computeSantaLuciaTm(orientedDna) : null;
  const end1Based =
    end0 === sequence.length
      ? sequence.length
      : end0 > start0
        ? end0
        : wrapCoord(end0 - 1, sequence.length) + 1;
  const start1Based = wrapCoord(start0, sequence.length) + 1;

  const visibleFeatures = features.filter((f) => !isTechnicalInternalFeature(f));
  const overlapping = visibleFeatures.filter((f) => {
    const fLen = intervalLength(f.start, f.end, sequence.length, isCircular);
    if (fLen <= 0) {
      return false;
    }
    return (
      intervalContainsBp(start0, f.start, f.end, sequence.length, isCircular) ||
      intervalContainsBp(f.start, start0, end0, sequence.length, isCircular) ||
      intervalContainsBp(wrapCoord(end0 - 1, sequence.length), f.start, f.end, sequence.length, isCircular)
    );
  });

  const insideCds = overlapping.some((f) => f.type === "cds" || f.type === "gene");
  const aaCount = lengthBp >= 3 && (lengthBp % 3 === 0 || insideCds) ? Math.floor(lengthBp / 3) : null;

  return {
    start0,
    end0,
    start1Based,
    end1Based,
    lengthBp,
    aaCount,
    gcPct,
    tmC,
    dnaPreview: orientedDna.slice(0, 250),
    overlappingFeatures: overlapping.slice(0, 12).map((f) => ({
      id: f.id,
      label: f.label,
      type: f.type,
      start: f.start,
      end: f.end,
      strand: f.strand,
    })),
  };
}
