// Row-virtualized sequence editor, IUPAC/CDS translator, motif finder, and inline seq_edit controls.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type {
  EnzymeCalloutTS,
  FeatureTS,
  LinearArrowFeatureTS,
  PrimerArrowTS,
  PrimerTS,
  ProvenanceSpanTS,
  SequenceRecordTS,
  UiConfigBundleTS,
} from "../generated/schemas.ts";
import type { DaemonClient, EnzymeCatalogEntryTS, EnzymeSetSummaryTS } from "../api/client.ts";
import {
  computeContrastRatio,
  computeFeatureUnionInterval,
  computePrimerPairAmpliconInterval,
  isTechnicalInternalFeature,
  normalizeFeaturePaint,
  pickContrastingTextColor,
} from "../state/selection_math.ts";
import {
  createDefaultUiConfig,
  type TranslationModeId,
  type WorkbenchStore,
} from "../state/store.ts";
import { computeClientProvenanceSpans } from "./history_dag.ts";
import { extractAbifTraceData, TraceAlignmentViewer } from "./trace_alignment_viewer.ts";

export { computeContrastRatio, normalizeFeaturePaint, pickContrastingTextColor };

const DEFAULT_SEQ_UI_CONFIG = createDefaultUiConfig();

export interface RestrictionEnzymeSpec {
  name: string;
  site: string;
  cutTop: number;
  cutBottom: number;
  damBlocked?: boolean;
  dcmBlocked?: boolean;
  cpgBlocked?: boolean;
  methylationRequired?: string;
}

export interface ClientRestrictionCut {
  enzyme: string;
  cut_bp: number;
  site_start: number;
  site_end: number;
  strand: 1 | -1;
  cut_count: number;
  is_unique: boolean;
  dam_blocked?: boolean;
  dcm_blocked?: boolean;
}

export const COMMON_RESTRICTION_ENZYMES: readonly RestrictionEnzymeSpec[] = [
  { name: "EcoRI", site: "GAATTC", cutTop: 1, cutBottom: 5 },
  { name: "BamHI", site: "GGATCC", cutTop: 1, cutBottom: 5 },
  { name: "HindIII", site: "AAGCTT", cutTop: 1, cutBottom: 5 },
  { name: "XhoI", site: "CTCGAG", cutTop: 1, cutBottom: 5, cpgBlocked: true },
  { name: "XbaI", site: "TCTAGA", cutTop: 1, cutBottom: 5, damBlocked: true },
  { name: "SpeI", site: "ACTAGT", cutTop: 1, cutBottom: 5 },
  { name: "PstI", site: "CTGCAG", cutTop: 5, cutBottom: 1 },
  { name: "KpnI", site: "GGTACC", cutTop: 5, cutBottom: 1 },
  { name: "SacI", site: "GAGCTC", cutTop: 5, cutBottom: 1 },
  { name: "SalI", site: "GTCGAC", cutTop: 1, cutBottom: 5, cpgBlocked: true },
  { name: "NotI", site: "GCGGCCGC", cutTop: 2, cutBottom: 6, cpgBlocked: true },
  { name: "NcoI", site: "CCATGG", cutTop: 1, cutBottom: 5 },
  { name: "NdeI", site: "CATATG", cutTop: 2, cutBottom: 4 },
  { name: "BsaI", site: "GGTCTC", cutTop: 7, cutBottom: 11, cpgBlocked: true },
  { name: "BsmBI", site: "CGTCTC", cutTop: 7, cutBottom: 11, cpgBlocked: true },
  { name: "BbsI", site: "GAAGAC", cutTop: 8, cutBottom: 12 },
  { name: "EcoRV", site: "GATATC", cutTop: 3, cutBottom: 3 },
  { name: "SmaI", site: "CCCGGG", cutTop: 3, cutBottom: 3, cpgBlocked: true },
];

export const STANDARD_CLONING_RESTRICTION_ENZYMES: readonly RestrictionEnzymeSpec[] = [
  ...COMMON_RESTRICTION_ENZYMES,
  { name: "BglII", site: "AGATCT", cutTop: 1, cutBottom: 5 },
  { name: "NheI", site: "GCTAGC", cutTop: 1, cutBottom: 5 },
  { name: "ApaI", site: "GGGCCC", cutTop: 5, cutBottom: 1, dcmBlocked: true, cpgBlocked: true },
  { name: "AgeI", site: "ACCGGT", cutTop: 1, cutBottom: 5, cpgBlocked: true },
  { name: "AvrII", site: "CCTAGG", cutTop: 1, cutBottom: 5 },
  { name: "BclI", site: "TGATCA", cutTop: 1, cutBottom: 5, damBlocked: true },
  { name: "BsiWI", site: "CGTACG", cutTop: 1, cutBottom: 5, cpgBlocked: true },
  { name: "BsrGI", site: "TGTACA", cutTop: 1, cutBottom: 5 },
  { name: "BstBI", site: "TTCGAA", cutTop: 2, cutBottom: 4, cpgBlocked: true },
  { name: "BstEII", site: "GGTNACC", cutTop: 1, cutBottom: 6 },
  { name: "ClaI", site: "ATCGAT", cutTop: 2, cutBottom: 4, damBlocked: true, cpgBlocked: true },
  { name: "EagI", site: "CGGCCG", cutTop: 1, cutBottom: 5, cpgBlocked: true },
  { name: "HpaI", site: "GTTAAC", cutTop: 3, cutBottom: 3 },
  { name: "MfeI", site: "CAATTG", cutTop: 1, cutBottom: 5 },
  { name: "MluI", site: "ACGCGT", cutTop: 1, cutBottom: 5, cpgBlocked: true },
  { name: "NsiI", site: "ATGCAT", cutTop: 5, cutBottom: 1 },
  { name: "SphI", site: "GCATGC", cutTop: 5, cutBottom: 1 },
  { name: "StuI", site: "AGGCCT", cutTop: 3, cutBottom: 3, dcmBlocked: true },
  { name: "ScaI", site: "AGTACT", cutTop: 3, cutBottom: 3 },
  { name: "PvuI", site: "CGATCG", cutTop: 4, cutBottom: 2, damBlocked: true, cpgBlocked: true },
  { name: "PvuII", site: "CAGCTG", cutTop: 3, cutBottom: 3 },
  { name: "SbfI", site: "CCTGCAGG", cutTop: 6, cutBottom: 2 },
  { name: "AscI", site: "GGCGCGCC", cutTop: 2, cutBottom: 6, cpgBlocked: true },
  { name: "PacI", site: "TTAATTAA", cutTop: 5, cutBottom: 3 },
  { name: "PmeI", site: "GTTTAAAC", cutTop: 4, cutBottom: 4 },
  { name: "SfiI", site: "GGCCNNNNNGGCC", cutTop: 8, cutBottom: 5, dcmBlocked: true, cpgBlocked: true },
  { name: "SwaI", site: "ATTTAAAT", cutTop: 4, cutBottom: 4 },
  { name: "SapI", site: "GCTCTTC", cutTop: 8, cutBottom: 11 },
  { name: "DpnI", site: "GATC", cutTop: 2, cutBottom: 2, methylationRequired: "dam" },
];

const _BUILTIN_ENZYME_SET_NAMES: Record<string, readonly string[]> = {
  standard_cloning: STANDARD_CLONING_RESTRICTION_ENZYMES.map((e) => e.name.toLowerCase()),
  standard: STANDARD_CLONING_RESTRICTION_ENZYMES.map((e) => e.name.toLowerCase()),
  mcs_polylinker: [
    "ecori", "saci", "kpni", "smai", "bamhi", "xbai", "sali", "psti", "sphi",
    "hindiii", "ncoi", "ndei", "nhei", "xhoi", "noti", "spei", "bglii", "ecorv",
  ],
  golden_gate_type_iis: [
    "bsai", "bsmbi", "bbsi", "sapi", "bspqi", "paqci", "btgzi", "esp3i", "bfuai", "aari",
  ],
  blunt_cutters: [
    "smai", "ecorv", "stui", "scai", "pvuii", "hpai", "pmei", "swai", "snabi", "nrui", "fspi", "bstz17i",
  ],
  rare_8_cutters: [
    "noti", "asci", "paci", "pmei", "sbfi", "sfii", "swai", "fsei", "sgrai", "asisi",
  ],
};

const _DYNAMIC_ENZYME_SET_NAMES: Map<string, Set<string>> = new Map(
  Object.entries(_BUILTIN_ENZYME_SET_NAMES).map(([k, list]) => [k, new Set(list)]),
);

export function setGlobalEnzymeSets(sets: readonly EnzymeSetSummaryTS[]): void {
  if (!Array.isArray(sets)) return;
  for (const s of sets) {
    if (!s.id || !Array.isArray(s.enzymes)) continue;
    _DYNAMIC_ENZYME_SET_NAMES.set(
      s.id.toLowerCase(),
      new Set(s.enzymes.map((e) => String(e).trim().toLowerCase()).filter(Boolean)),
    );
  }
}

const _ENZYME_SPEC_BY_NAME: Map<string, RestrictionEnzymeSpec> = new Map(
  STANDARD_CLONING_RESTRICTION_ENZYMES.map((e) => [e.name, e]),
);
const _ENZYME_SPEC_BY_LOWER: Map<string, RestrictionEnzymeSpec> = new Map(
  STANDARD_CLONING_RESTRICTION_ENZYMES.map((e) => [e.name.toLowerCase(), e]),
);
let _DYNAMIC_ENZYME_SPECS: RestrictionEnzymeSpec[] = [...STANDARD_CLONING_RESTRICTION_ENZYMES];
const _COMMON_ENZYME_NAMES = new Set(COMMON_RESTRICTION_ENZYMES.map((e) => e.name.toLowerCase()));
const _TYPE_IIS_ENZYME_NAMES = new Set([
  "bsai",
  "bsmbi",
  "bbsi",
  "sapi",
  "esp3i",
  "aari",
  "bmri",
  "eari",
  "bfui",
  "bfuai",
  "bspqi",
  "btgzi",
  "paqci",
]);

export function setGlobalEnzymeCatalog(entries: readonly EnzymeCatalogEntryTS[]): RestrictionEnzymeSpec[] {
  if (!Array.isArray(entries) || entries.length === 0) {
    return _DYNAMIC_ENZYME_SPECS;
  }
  const merged = new Map<string, RestrictionEnzymeSpec>();
  for (const base of STANDARD_CLONING_RESTRICTION_ENZYMES) {
    merged.set(base.name.toLowerCase(), base);
  }
  for (const entry of entries) {
    const cleanSite = (entry.site ?? "").toUpperCase().replace(/[^ACGTRYSWKMBDHVN]/g, "");
    if (!entry.name || cleanSite.length < 4) {
      continue;
    }
    const cutTop =
      typeof entry.cut_5 === "number"
        ? entry.cut_5
        : typeof entry.cut_top === "number"
          ? entry.cut_top
          : Math.floor(cleanSite.length / 2);
    const cutBottom =
      typeof entry.cut_3 === "number"
        ? entry.cut_3
        : typeof entry.cut_bottom === "number"
          ? entry.cut_bottom
          : cutTop;
    const baseSpec = merged.get(entry.name.toLowerCase());
    const spec: RestrictionEnzymeSpec = {
      name: entry.name,
      site: cleanSite,
      cutTop,
      cutBottom,
      damBlocked: Boolean(entry.dam_blocked ?? baseSpec?.damBlocked),
      dcmBlocked: Boolean(entry.dcm_blocked ?? baseSpec?.dcmBlocked),
      cpgBlocked: Boolean(entry.cpg_blocked ?? baseSpec?.cpgBlocked),
      methylationRequired: baseSpec?.methylationRequired,
    };
    merged.set(entry.name.toLowerCase(), spec);
    _ENZYME_SPEC_BY_NAME.set(spec.name, spec);
    _ENZYME_SPEC_BY_LOWER.set(spec.name.toLowerCase(), spec);
    if (entry.is_common) {
      _COMMON_ENZYME_NAMES.add(spec.name.toLowerCase());
    }
    if (entry.is_type_iis) {
      _TYPE_IIS_ENZYME_NAMES.add(spec.name.toLowerCase());
    }
  }
  _DYNAMIC_ENZYME_SPECS = Array.from(merged.values());
  return _DYNAMIC_ENZYME_SPECS;
}

export function getEffectiveEnzymeSpecs(
  catalog: readonly EnzymeCatalogEntryTS[] | undefined,
  preset: string,
): readonly RestrictionEnzymeSpec[] {
  if (catalog && catalog.length > 0 && _DYNAMIC_ENZYME_SPECS.length <= STANDARD_CLONING_RESTRICTION_ENZYMES.length) {
    setGlobalEnzymeCatalog(catalog);
  }
  const norm = preset.trim().toLowerCase();
  if (norm === "commercial" || norm === "all" || norm === "unique") {
    return _DYNAMIC_ENZYME_SPECS;
  }
  const namedSet = _DYNAMIC_ENZYME_SET_NAMES.get(norm);
  if (namedSet && namedSet.size > 0) {
    return _DYNAMIC_ENZYME_SPECS.filter((e) => namedSet.has(e.name.toLowerCase()));
  }
  if (norm === "common") {
    return _DYNAMIC_ENZYME_SPECS.filter((e) => _COMMON_ENZYME_NAMES.has(e.name.toLowerCase()));
  }
  if (norm === "type_iis") {
    return _DYNAMIC_ENZYME_SPECS.filter((e) => _TYPE_IIS_ENZYME_NAMES.has(e.name.toLowerCase()));
  }
  if (norm === "common_6" || norm === "6_cutter" || norm === "six_cutters") {
    return _DYNAMIC_ENZYME_SPECS.filter((e) => e.site.length === 6);
  }
  return _DYNAMIC_ENZYME_SPECS.filter((e) =>
    (_DYNAMIC_ENZYME_SET_NAMES.get("standard_cloning") ?? _COMMON_ENZYME_NAMES).has(e.name.toLowerCase()),
  );
}

export function getRestrictionEnzymeSpec(name: string): RestrictionEnzymeSpec | null {
  return _ENZYME_SPEC_BY_NAME.get(name) ?? _ENZYME_SPEC_BY_LOWER.get(name.trim().toLowerCase()) ?? null;
}

export function hexToRgbaString(hex: string, alpha: number): string {
  const clean = hex.trim().replace(/^#/, "");
  if (clean.length === 3) {
    const r = Number.parseInt(clean[0] + clean[0], 16);
    const g = Number.parseInt(clean[1] + clean[1], 16);
    const b = Number.parseInt(clean[2] + clean[2], 16);
    if (Number.isFinite(r) && Number.isFinite(g) && Number.isFinite(b)) {
      return `rgba(${r}, ${g}, ${b}, ${alpha})`;
    }
  } else if (clean.length === 6) {
    const r = Number.parseInt(clean.slice(0, 2), 16);
    const g = Number.parseInt(clean.slice(2, 4), 16);
    const b = Number.parseInt(clean.slice(4, 6), 16);
    if (Number.isFinite(r) && Number.isFinite(g) && Number.isFinite(b)) {
      return `rgba(${r}, ${g}, ${b}, ${alpha})`;
    }
  }
  return `rgba(14, 165, 233, ${alpha})`;
}

export function resolveFeatureDisplayColor(
  feat: FeatureTS,
  recordLengthOrFeatureColors: number | Readonly<Record<string, string>>,
  featureColorsArg?: Readonly<Record<string, string>>,
  colorMode: "feature_type" | "ancestor_origin" = "feature_type",
  provenanceSpans?: readonly ProvenanceSpanTS[],
): string {
  const recordLength = typeof recordLengthOrFeatureColors === "number" ? recordLengthOrFeatureColors : 1;
  const featureColors =
    typeof recordLengthOrFeatureColors === "object" && recordLengthOrFeatureColors !== null
      ? recordLengthOrFeatureColors
      : (featureColorsArg ?? DEFAULT_SEQ_UI_CONFIG.palettes.feature_colors);
  if (colorMode === "ancestor_origin" && provenanceSpans && provenanceSpans.length > 0) {
    const len = Math.max(1, recordLength);
    const mid =
      feat.start <= feat.end
        ? Math.floor((feat.start + feat.end) * 0.5)
        : Math.floor((feat.start + (len - feat.start + feat.end) * 0.5) % len);
    for (let i = 0; i < provenanceSpans.length; i++) {
      const sp = provenanceSpans[i];
      if (mid >= sp.start && mid < sp.end && sp.color) {
        return sp.color;
      }
    }
    for (let i = 0; i < provenanceSpans.length; i++) {
      const sp = provenanceSpans[i];
      if (feat.start < sp.end && feat.end > sp.start && sp.color) {
        return sp.color;
      }
    }
  }
  const qualColor = typeof feat.qualifiers?.color === "string" ? feat.qualifiers.color.trim() : "";
  if (qualColor) {
    return qualColor;
  }
  if (feat.color && feat.color.trim()) {
    return feat.color.trim();
  }
  return (
    featureColors[feat.type] ||
    featureColors[feat.type.toLowerCase()] ||
    featureColors.default ||
    DEFAULT_SEQ_UI_CONFIG.palettes.feature_colors.default ||
    "#475569"
  );
}

const _BASE_COMPLEMENT: Record<string, string> = {
  A: "T",
  T: "A",
  U: "A",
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

const _IUPAC_EXPAND: Record<string, readonly string[]> = {
  A: ["A"],
  C: ["C"],
  G: ["G"],
  T: ["T"],
  U: ["T"],
  R: ["A", "G"],
  Y: ["C", "T"],
  S: ["G", "C"],
  W: ["A", "T"],
  K: ["G", "T"],
  M: ["A", "C"],
  B: ["C", "G", "T"],
  D: ["A", "G", "T"],
  H: ["A", "C", "T"],
  V: ["A", "C", "G"],
  N: ["A", "C", "G", "T"],
};

const _IUPAC_SETS: Readonly<Record<string, ReadonlySet<string>>> = (() => {
  const out: Record<string, Set<string>> = {};
  for (const [k, vals] of Object.entries(_IUPAC_EXPAND)) {
    out[k] = new Set(vals);
  }
  return out;
})();

// NCBI Standard Genetic Code (Table 1)
const _BASES = ["T", "C", "A", "G"] as const;
const _STD_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";

export const STANDARD_CODON_TABLE: Readonly<Record<string, string>> = (() => {
  const map: Record<string, string> = {};
  let idx = 0;
  for (const b1 of _BASES) {
    for (const b2 of _BASES) {
      for (const b3 of _BASES) {
        map[b1 + b2 + b3] = _STD_AA[idx] ?? "X";
        idx++;
      }
    }
  }
  return map;
})();

const _BASE_COMPLEMENT_ALL: Record<string, string> = (() => {
  const tbl: Record<string, string> = Object.create(null);
  for (const [k, v] of Object.entries(_BASE_COMPLEMENT)) {
    tbl[k] = v;
    tbl[k.toLowerCase()] = v;
  }
  return tbl;
})();

const _DIRECT_CODON_AA: Record<string, string> = Object.create(null);
const _REV_CODON_AA: Record<string, string> = Object.create(null);
(() => {
  const rawLetters = ["A", "a", "C", "c", "G", "g", "T", "t", "U", "u"];
  const normBase = (ch: string): string => {
    const up = ch.toUpperCase();
    return up === "U" ? "T" : up;
  };
  for (const c1 of rawLetters) {
    const n1 = normBase(c1);
    const rc1 = _BASE_COMPLEMENT[n1]!;
    for (const c2 of rawLetters) {
      const n2 = normBase(c2);
      const rc2 = _BASE_COMPLEMENT[n2]!;
      for (const c3 of rawLetters) {
        const n3 = normBase(c3);
        const rc3 = _BASE_COMPLEMENT[n3]!;
        const key = c1 + c2 + c3;
        _DIRECT_CODON_AA[key] = STANDARD_CODON_TABLE[n1 + n2 + n3] ?? "X";
        _REV_CODON_AA[key] = STANDARD_CODON_TABLE[rc3 + rc2 + rc1] ?? "X";
      }
    }
  }
})();

export function complementBase(base: string): string {
  return _BASE_COMPLEMENT_ALL[base] ?? base.toUpperCase();
}

export function complementSeq(seq: string): string {
  const n = seq.length;
  const out = new Array<string>(n);
  for (let i = 0; i < n; i++) {
    const ch = seq[i] ?? "N";
    out[i] = _BASE_COMPLEMENT_ALL[ch] ?? ch.toUpperCase();
  }
  return out.join("");
}

export function reverseComplementSeq(seq: string): string {
  const n = seq.length;
  const out = new Array<string>(n);
  for (let i = 0; i < n; i++) {
    const ch = seq[n - 1 - i] ?? "N";
    out[i] = _BASE_COMPLEMENT_ALL[ch] ?? ch.toUpperCase();
  }
  return out.join("");
}

export function translateCodon(codon: string, stopSymbol = "*"): string {
  const fast = _DIRECT_CODON_AA[codon];
  if (fast !== undefined) {
    return fast === "*" ? stopSymbol : fast;
  }
  const norm = codon.toUpperCase().replace(/U/g, "T");
  if (norm.length !== 3) {
    return "X";
  }
  const direct = STANDARD_CODON_TABLE[norm];
  if (direct !== undefined) {
    return direct === "*" ? stopSymbol : direct;
  }
  const b1 = _IUPAC_EXPAND[norm[0] ?? ""];
  const b2 = _IUPAC_EXPAND[norm[1] ?? ""];
  const b3 = _IUPAC_EXPAND[norm[2] ?? ""];
  if (!b1 || !b2 || !b3) {
    return "X";
  }
  if (b1.length * b2.length * b3.length > 16) {
    return "X";
  }
  let resolved: string | null = null;
  for (const c1 of b1) {
    for (const c2 of b2) {
      for (const c3 of b3) {
        const aa = STANDARD_CODON_TABLE[c1 + c2 + c3];
        if (!aa) {
          return "X";
        }
        const mapped = aa === "*" ? stopSymbol : aa;
        if (resolved === null) {
          resolved = mapped;
        } else if (resolved !== mapped) {
          return "X";
        }
      }
    }
  }
  return resolved ?? "X";
}

export interface ReadingFrameTranslation {
  frame: number;
  strand: 1 | -1;
  protein: string;
  lengthNt: number;
  lengthAa: number;
  startBp: number;
  endBp: number;
  wrapsOrigin: boolean;
}

/** Translate requested reading frames (`[1]`, `[1,2,3]`, or `[1,2,3,-1,-2,-3]`). */
export function translateReadingFrames(
  seq: string,
  topology: "linear" | "circular",
  frames: readonly number[] = [1, 2, 3, -1, -2, -3],
  stopSymbol = "*",
): ReadingFrameTranslation[] {
  const clean = seq.toUpperCase().replace(/U/g, "T");
  const len = clean.length;
  const rcSeq = frames.some((f) => f < 0) ? reverseComplementSeq(clean) : "";
  const results: ReadingFrameTranslation[] = [];

  for (const frame of frames) {
    if (![1, 2, 3, -1, -2, -3].includes(frame)) {
      continue;
    }
    const strand: 1 | -1 = frame > 0 ? 1 : -1;
    const phase = (frame > 0 ? frame : -frame) - 1;
    const src = strand === 1 ? clean : rcSeq;

    let lengthNt = 0;
    let dna = "";
    if (len >= 3) {
      if (topology === "circular") {
        const nCodons = Math.floor(len / 3);
        lengthNt = nCodons * 3;
        if (phase + lengthNt <= len) {
          dna = src.slice(phase, phase + lengthNt);
        } else {
          const first = len - phase;
          dna = src.slice(phase) + src.slice(0, lengthNt - first);
        }
      } else {
        const nCodons = Math.max(0, Math.floor((len - phase) / 3));
        lengthNt = nCodons * 3;
        dna = src.slice(phase, phase + lengthNt);
      }
    }

    const aaChars: string[] = [];
    for (let i = 0; i < lengthNt; i += 3) {
      aaChars.push(translateCodon(dna.slice(i, i + 3), stopSymbol));
    }
    const protein = aaChars.join("");

    let startBp = 0;
    let endBp = 0;
    let wrapsOrigin = false;
    if (lengthNt > 0) {
      if (strand === 1) {
        startBp = topology === "circular" ? phase % len : phase;
        const rawEnd = startBp + lengthNt;
        if (topology === "circular") {
          endBp = rawEnd % len === 0 ? len : rawEnd % len;
          wrapsOrigin = startBp >= endBp && lengthNt < len;
          if (lengthNt === len && startBp > 0) {
            endBp = startBp;
            wrapsOrigin = true;
          }
        } else {
          endBp = rawEnd;
        }
      } else if (topology === "linear") {
        endBp = len - phase;
        startBp = endBp - lengthNt;
      } else {
        endBp = (len - phase) % len;
        if (endBp === 0) {
          endBp = len;
        }
        startBp = ((len - phase - lengthNt) % len + len) % len;
        wrapsOrigin = startBp > endBp || (lengthNt === len && startBp > 0);
      }
    }

    results.push({
      frame,
      strand,
      protein,
      lengthNt,
      lengthAa: protein.length,
      startBp,
      endBp,
      wrapsOrigin,
    });
  }
  return results;
}

/** Extract `[start, end)` from chunked `record.current.seq` in O(end - start) without full join. */
export function extractRecordSlice(
  record: SequenceRecordTS,
  startBp: number,
  endBp: number,
): string {
  const chunks = record.current.seq;
  const totalLen = record.current.length;
  const lo = Math.max(0, startBp);
  const hi = Math.min(totalLen, endBp);
  if (hi <= lo || chunks.length === 0) {
    return "";
  }

  // Fast path: standard 80-char chunks used by `SequenceRecord.from_sequence`
  const firstLen = chunks[0]?.length ?? 0;
  if (firstLen === 80 && (chunks.length === 1 || (chunks[1]?.length ?? 0) === 80)) {
    const startChunk = Math.floor(lo / 80);
    const endChunk = Math.floor((hi - 1) / 80);
    if (startChunk === endChunk) {
      return (chunks[startChunk] ?? "").slice(lo - startChunk * 80, hi - startChunk * 80);
    }
    const parts: string[] = [];
    for (let c = startChunk; c <= endChunk && c < chunks.length; c++) {
      const chunk = chunks[c] ?? "";
      const cStart = c * 80;
      const sliceFrom = c === startChunk ? lo - cStart : 0;
      const sliceTo = c === endChunk ? hi - cStart : chunk.length;
      parts.push(chunk.slice(sliceFrom, sliceTo));
    }
    return parts.join("");
  }

  // General chunk path
  const parts: string[] = [];
  let cursor = 0;
  for (let i = 0; i < chunks.length; i++) {
    const chunk = chunks[i] ?? "";
    const nextCursor = cursor + chunk.length;
    if (nextCursor > lo && cursor < hi) {
      const s = Math.max(0, lo - cursor);
      const e = Math.min(chunk.length, hi - cursor);
      parts.push(chunk.slice(s, e));
    }
    cursor = nextCursor;
    if (cursor >= hi) {
      break;
    }
  }
  return parts.join("");
}

function getCircularSliceForWindow(
  record: SequenceRecordTS,
  startBp: number,
  length: number,
): string {
  const totalLen = record.current.length;
  if (totalLen === 0 || length <= 0) {
    return "";
  }
  const normStart = ((startBp % totalLen) + totalLen) % totalLen;
  if (normStart + length <= totalLen) {
    return extractRecordSlice(record, normStart, normStart + length);
  }
  const first = extractRecordSlice(record, normStart, totalLen);
  const rem = length - first.length;
  return first + extractRecordSlice(record, 0, rem);
}

/** Build amino acid track string of length `rowLen` using an already-sliced window. */
function buildRowAaTrackFromWindow(
  totalLen: number,
  isCircular: boolean,
  rowStart: number,
  rowLen: number,
  frame: number,
  windowSeq: string,
  baseOffset: number,
): string {
  if (totalLen < 3 || rowLen <= 0) {
    return " ".repeat(Math.max(0, rowLen));
  }
  const strand: 1 | -1 = frame > 0 ? 1 : -1;
  const phase = (frame > 0 ? frame : -frame) - 1;
  const chars: string[] = new Array<string>(rowLen).fill(" ");

  if (strand === 1) {
    const circMaxModStart = isCircular ? Math.floor(totalLen / 3) * 3 : totalLen;
    for (let pos = rowStart; pos < rowStart + rowLen; pos++) {
      const mod = (((pos - phase) % 3) + 3) % 3;
      if (mod !== 0) {
        continue;
      }
      if (!isCircular && (pos < phase || pos + 3 > totalLen)) {
        continue;
      }
      if (isCircular && pos + 3 > totalLen && circMaxModStart <= pos - phase) {
        continue;
      }
      const idxInWin = pos - baseOffset;
      if (idxInWin < 0 || idxInWin + 3 > windowSeq.length) {
        continue;
      }
      const codon = windowSeq.slice(idxInWin, idxInWin + 3);
      const aa = _DIRECT_CODON_AA[codon] ?? translateCodon(codon);
      const col = pos - rowStart + 1;
      if (col >= 0 && col < rowLen) {
        chars[col] = aa;
      } else if (pos - rowStart >= 0 && pos - rowStart < rowLen) {
        chars[pos - rowStart] = aa;
      }
    }
  } else {
    for (let pos = rowStart; pos < rowStart + rowLen; pos++) {
      const dist = totalLen - phase - (pos + 3);
      if (!isCircular && (dist < 0 || pos < 0 || pos + 3 > totalLen)) {
        continue;
      }
      if (((dist % 3) + 3) % 3 !== 0) {
        continue;
      }
      const idxInWin = pos - baseOffset;
      if (idxInWin < 0 || idxInWin + 3 > windowSeq.length) {
        continue;
      }
      const fwdTriplet = windowSeq.slice(idxInWin, idxInWin + 3);
      const aa = _REV_CODON_AA[fwdTriplet] ?? translateCodon(reverseComplementSeq(fwdTriplet));
      const col = pos - rowStart + 1;
      if (col >= 0 && col < rowLen) {
        chars[col] = aa;
      } else if (pos - rowStart >= 0 && pos - rowStart < rowLen) {
        chars[pos - rowStart] = aa;
      }
    }
  }

  return chars.join("");
}

/** Build amino acid track string of length `rowLen` aligned with `[rowStart, rowEnd)`. */
function buildRowAaTrack(
  record: SequenceRecordTS,
  rowStart: number,
  rowLen: number,
  frame: number,
): string {
  const totalLen = record.current.length;
  if (totalLen < 3 || rowLen <= 0) {
    return " ".repeat(Math.max(0, rowLen));
  }
  const isCircular = record.topology === "circular";
  const winStart = rowStart - 2;
  const winLen = rowLen + 4;
  let windowSeq = "";
  let baseOffset = winStart;
  if (isCircular) {
    windowSeq = getCircularSliceForWindow(record, winStart, winLen);
  } else {
    const clampedStart = Math.max(0, winStart);
    baseOffset = clampedStart;
    windowSeq = extractRecordSlice(record, clampedStart, Math.min(totalLen, winStart + winLen));
  }
  return buildRowAaTrackFromWindow(
    totalLen,
    isCircular,
    rowStart,
    rowLen,
    frame,
    windowSeq,
    baseOffset,
  );
}

export interface CdsPhaseResidue {
  aa: string;
  featureId: string;
  frame: number;
  strand: 1 | -1;
}

const _CDS_PHASE_CACHE = new WeakMap<
  SequenceRecordTS,
  { key: string; map: Map<number, CdsPhaseResidue> }
>();

function buildCdsCacheKey(record: SequenceRecordTS): string {
  const cdsSig = record.current.features
    .filter((f) => f.type.toUpperCase() === "CDS")
    .map((f) => `${f.id}:${f.start}:${f.end}:${f.strand}:${String(f.qualifiers?.codon_start ?? 1)}`)
    .join("|");
  return `${record.current.sha256}:${record.topology}:${record.current.length}:${cdsSig}`;
}

/**
 * Map 0-based nucleotide center positions of CDS coding codons across all `CDS` features
 * (supporting `+1`, `-1`, and circular origin wraparound).
 */
export function buildCdsPhaseTranslations(
  record: SequenceRecordTS,
): Map<number, CdsPhaseResidue> {
  const key = buildCdsCacheKey(record);
  const cached = _CDS_PHASE_CACHE.get(record);
  if (cached && cached.key === key) {
    return cached.map;
  }

  const out = new Map<number, CdsPhaseResidue>();
  const totalLen = record.current.length;
  if (totalLen < 3) {
    _CDS_PHASE_CACHE.set(record, { key, map: out });
    return out;
  }

  const isCirc = record.topology === "circular";
  for (const feat of record.current.features) {
    if (feat.type.toUpperCase() !== "CDS") {
      continue;
    }
    const wraps = isCirc && feat.start > feat.end;
    const spanLen = wraps
      ? totalLen - feat.start + feat.end
      : Math.max(0, Math.min(totalLen, feat.end) - Math.max(0, feat.start));
    const rawCodonStart = Number(feat.qualifiers?.codon_start ?? 1);
    const offset =
      rawCodonStart === 2 || rawCodonStart === 3 ? rawCodonStart - 1 : 0;
    const codingLen = spanLen - offset;
    if (codingLen < 3) {
      continue;
    }

    const dna = wraps
      ? extractRecordSlice(record, feat.start, totalLen) +
        extractRecordSlice(record, 0, feat.end)
      : extractRecordSlice(
          record,
          Math.max(0, feat.start),
          Math.min(totalLen, feat.end),
        );
    if (dna.length - offset < 3) {
      continue;
    }

    const codonCount = Math.floor((dna.length - offset) / 3);
    if (feat.strand === 1) {
      for (let k = 0; k < codonCount; k++) {
        const idx = offset + k * 3;
        const codon = dna.slice(idx, idx + 3);
        const aa = translateCodon(codon);
        const p0 = isCirc ? (feat.start + idx) % totalLen : feat.start + idx;
        const p1 = isCirc ? (p0 + 1) % totalLen : p0 + 1;
        if (p1 >= 0 && p1 < totalLen && !out.has(p1)) {
          const frame = (p0 % 3) + 1;
          out.set(p1, { aa, featureId: feat.id, frame, strand: 1 });
        }
      }
    } else {
      for (let k = 0; k < codonCount; k++) {
        const revIdx = dna.length - 1 - offset - k * 3;
        if (revIdx - 2 < 0) {
          break;
        }
        const fwdTriplet = dna.slice(revIdx - 2, revIdx + 1);
        const revCodon = reverseComplementSeq(fwdTriplet);
        const aa = translateCodon(revCodon);
        const p0 = isCirc
          ? ((feat.start + revIdx) % totalLen + totalLen) % totalLen
          : feat.start + revIdx;
        const p1 = isCirc ? (p0 - 1 + totalLen) % totalLen : p0 - 1;
        if (p1 >= 0 && p1 < totalLen && !out.has(p1)) {
          const phase = ((totalLen - 1 - p0) % 3 + 3) % 3;
          const frame = -(phase + 1);
          out.set(p1, { aa, featureId: feat.id, frame, strand: -1 });
        }
      }
    }
  }

  _CDS_PHASE_CACHE.set(record, { key, map: out });
  return out;
}

export interface MotifSearchMatch {
  start: number;
  end: number;
  strand: 1 | -1;
}

const _IUPAC_QUERY_RE = /^[ACGTRYSWKMBDHVN]+$/;

function scanPatternMatches(
  searchStr: string,
  seqLen: number,
  pattern: string,
  strand: 1 | -1,
  out: MotifSearchMatch[],
): void {
  const qLen = pattern.length;
  const isExact = /^[ACGT]+$/.test(pattern);
  if (isExact) {
    let pos = 0;
    while (pos < seqLen) {
      const idx = searchStr.indexOf(pattern, pos);
      if (idx < 0 || idx >= seqLen) {
        break;
      }
      const rawEnd = idx + qLen;
      const end = rawEnd <= seqLen ? rawEnd : rawEnd % seqLen;
      out.push({ start: idx, end, strand });
      pos = idx + 1;
    }
    return;
  }

  const allowedPerPos: ReadonlySet<string>[] = [];
  for (let i = 0; i < qLen; i++) {
    const ch = pattern[i] ?? "N";
    allowedPerPos.push(_IUPAC_SETS[ch] ?? new Set([ch]));
  }
  const limit = searchStr.length - qLen + 1;
  const maxStart = Math.min(seqLen, limit);
  for (let i = 0; i < maxStart; i++) {
    let ok = true;
    for (let j = 0; j < qLen; j++) {
      const base = searchStr[i + j] ?? "";
      const set = allowedPerPos[j];
      if (!set.has(base) && base !== pattern[j]) {
        ok = false;
        break;
      }
    }
    if (ok) {
      const rawEnd = i + qLen;
      const end = rawEnd <= seqLen ? rawEnd : rawEnd % seqLen;
      out.push({ start: i, end, strand });
    }
  }
}

/** Search a DNA sequence for exact or degenerate IUPAC motifs on both strands. */
export function searchSequenceMotif(
  seq: string,
  query: string,
  circular = false,
): MotifSearchMatch[] {
  const cleanQuery = query.trim().toUpperCase().replace(/U/g, "T");
  if (!cleanQuery || seq.length === 0) {
    return [];
  }
  const cleanSeq = seq.toUpperCase().replace(/U/g, "T");
  const seqLen = cleanSeq.length;
  if (cleanQuery.length > seqLen) {
    return [];
  }

  const searchStr =
    circular && cleanQuery.length > 1
      ? cleanSeq + cleanSeq.slice(0, cleanQuery.length - 1)
      : cleanSeq;

  const matches: MotifSearchMatch[] = [];
  if (!_IUPAC_QUERY_RE.test(cleanQuery)) {
    let pos = 0;
    while (pos < seqLen) {
      const idx = searchStr.indexOf(cleanQuery, pos);
      if (idx < 0 || idx >= seqLen) {
        break;
      }
      const rawEnd = idx + cleanQuery.length;
      const end = rawEnd <= seqLen ? rawEnd : rawEnd % seqLen;
      matches.push({ start: idx, end, strand: 1 });
      pos = idx + 1;
    }
    return matches;
  }

  scanPatternMatches(searchStr, seqLen, cleanQuery, 1, matches);
  const rcQuery = reverseComplementSeq(cleanQuery);
  if (rcQuery !== cleanQuery) {
    scanPatternMatches(searchStr, seqLen, rcQuery, -1, matches);
  }

  matches.sort((a, b) => a.start - b.start || b.strand - a.strand);
  return matches;
}

function intervalSegments(
  start: number,
  end: number,
  length: number,
  topology: "linear" | "circular",
): Array<[number, number]> {
  if (length <= 0) {
    return [];
  }
  if (topology === "circular" && start > end) {
    return [
      [start, length],
      [0, end],
    ];
  }
  return [[Math.max(0, start), Math.min(length, end)]];
}

const _ENZYME_SCAN_CACHE = new WeakMap<SequenceRecordTS, Map<string, ClientRestrictionCut[]>>();

export function scanRestrictionSitesClient(
  record: SequenceRecordTS,
  enzymes: readonly RestrictionEnzymeSpec[] = COMMON_RESTRICTION_ENZYMES,
): ClientRestrictionCut[] {
  const len = record.current.length;
  if (len === 0 || enzymes.length === 0) {
    return [];
  }
  const cacheKey = `${record.current.sha256}:${record.topology}:${enzymes.length}:${enzymes.slice(0, 6).map((e) => e.name).join(",")}`;
  let recCache = _ENZYME_SCAN_CACHE.get(record);
  if (recCache) {
    const hit = recCache.get(cacheKey);
    if (hit) {
      return hit;
    }
  }

  const seq = record.current.seq.join("").toUpperCase().replace(/U/g, "T");
  const isCirc = record.topology === "circular";
  const maxSiteLen = enzymes.reduce((acc, e) => Math.max(acc, e.site.length), 0);
  const searchSeq = isCirc && maxSiteLen > 1 ? seq + seq.slice(0, maxSiteLen - 1) : seq;

  const rawHits: Array<{
    enzyme: string;
    siteStart: number;
    siteEnd: number;
    cutBp: number;
    strand: 1 | -1;
    damBlocked: boolean;
    dcmBlocked: boolean;
  }> = [];
  const counts = new Map<string, number>();

  const hasFlankingMotif = (siteStart: number, siteLen: number, motifStr: string): boolean => {
    const winStart = siteStart - 3;
    const winEnd = siteStart + siteLen + 3;
    let buf = "";
    for (let i = winStart; i < winEnd; i++) {
      if (isCirc) {
        buf += seq[((i % len) + len) % len];
      } else if (i >= 0 && i < len) {
        buf += seq[i];
      }
    }
    return buf.includes(motifStr);
  };

  const checkMethBlocked = (enz: RestrictionEnzymeSpec, found: number): { damBlocked: boolean; dcmBlocked: boolean } => {
    const damBlocked = Boolean(enz.damBlocked) && (enz.site.includes("GATC") || hasFlankingMotif(found, enz.site.length, "GATC"));
    const dcmBlocked =
      Boolean(enz.dcmBlocked) &&
      (enz.site.includes("CCAGG") ||
        enz.site.includes("CCTGG") ||
        hasFlankingMotif(found, enz.site.length, "CCAGG") ||
        hasFlankingMotif(found, enz.site.length, "CCTGG"));
    return { damBlocked, dcmBlocked };
  };

  const findMotifPositions = (pattern: string, limit: number): number[] => {
    const out: number[] = [];
    if (/^[ACGT]+$/.test(pattern)) {
      let pos = 0;
      while (pos < limit) {
        const found = searchSeq.indexOf(pattern, pos);
        if (found < 0 || found >= limit) {
          break;
        }
        out.push(found);
        pos = found + 1;
      }
      return out;
    }
    const regexStr = Array.from(pattern)
      .map((ch) => {
        const alts = _IUPAC_EXPAND[ch];
        return alts ? (alts.length === 1 ? alts[0] : `[${alts.join("")}]`) : ch;
      })
      .join("");
    const re = new RegExp(`(?=(${regexStr}))`, "g");
    let m: RegExpExecArray | null;
    while ((m = re.exec(searchSeq)) !== null) {
      if (m.index >= limit) {
        break;
      }
      out.push(m.index);
      if (m[0].length === 0) {
        re.lastIndex = m.index + 1;
      }
    }
    return out;
  };

  for (const enz of enzymes) {
    const motif = enz.site.toUpperCase();
    const rcMotif = reverseComplementSeq(motif);
    const isPalindrome = motif === rcMotif;
    const limit = isCirc ? len : len - motif.length + 1;

    for (const found of findMotifPositions(motif, limit)) {
      const cutBp = isCirc ? (((found + enz.cutTop) % len) + len) % len : found + enz.cutTop;
      const siteEnd = isCirc ? (found + motif.length) % len : found + motif.length;
      const mb = checkMethBlocked(enz, found);
      rawHits.push({ enzyme: enz.name, siteStart: found, siteEnd, cutBp, strand: 1, damBlocked: mb.damBlocked, dcmBlocked: mb.dcmBlocked });
      counts.set(enz.name, (counts.get(enz.name) ?? 0) + 1);
    }

    if (!isPalindrome) {
      const cutOffset = motif.length - enz.cutBottom;
      for (const found of findMotifPositions(rcMotif, limit)) {
        const cutBp = isCirc ? (((found + cutOffset) % len) + len) % len : found + cutOffset;
        const siteEnd = isCirc ? (found + motif.length) % len : found + motif.length;
        const mb = checkMethBlocked(enz, found);
        rawHits.push({ enzyme: enz.name, siteStart: found, siteEnd, cutBp, strand: -1, damBlocked: mb.damBlocked, dcmBlocked: mb.dcmBlocked });
        counts.set(enz.name, (counts.get(enz.name) ?? 0) + 1);
      }
    }
  }

  rawHits.sort((a, b) => a.cutBp - b.cutBp || a.enzyme.localeCompare(b.enzyme));
  const result: ClientRestrictionCut[] = rawHits.map((h) => {
    const count = counts.get(h.enzyme) ?? 1;
    return {
      enzyme: h.enzyme,
      cut_bp: h.cutBp,
      site_start: h.siteStart,
      site_end: h.siteEnd,
      strand: h.strand,
      cut_count: count,
      is_unique: count === 1,
      dam_blocked: h.damBlocked,
      dcm_blocked: h.dcmBlocked,
    };
  });

  if (!recCache) {
    recCache = new Map();
    _ENZYME_SCAN_CACHE.set(record, recCache);
  }
  recCache.set(cacheKey, result);
  return result;
}

export function filterRestrictionCutsByPreset(
  cuts: readonly ClientRestrictionCut[],
  preset: string,
): ClientRestrictionCut[] {
  const norm = preset.trim().toLowerCase();
  if (norm === "unique") {
    return cuts.filter((c) => c.is_unique);
  }
  const namedSet = _DYNAMIC_ENZYME_SET_NAMES.get(norm);
  if (namedSet && namedSet.size > 0) {
    return cuts.filter((c) => namedSet.has(c.enzyme.toLowerCase()));
  }
  if (norm === "common") {
    return cuts.filter((c) => _COMMON_ENZYME_NAMES.has(c.enzyme.toLowerCase()));
  }
  if (norm === "type_iis") {
    return cuts.filter((c) => _TYPE_IIS_ENZYME_NAMES.has(c.enzyme.toLowerCase()));
  }
  if (norm === "6_cutter" || norm === "common_6" || norm === "six_cutters") {
    return cuts.filter((c) => {
      const spec = _ENZYME_SPEC_BY_NAME.get(c.enzyme);
      return spec ? spec.site.length === 6 : true;
    });
  }
  return [...cuts];
}

export type TranslationMode =
  | "off"
  | "cds_only"
  | "1frame"
  | "3frame"
  | "6frame"
  | "three_frame"
  | "six_frame"
  | "none";

export function normalizeTranslationMode(
  mode: TranslationMode | TranslationModeId | string,
): "off" | "cds_only" | "1frame" | "3frame" | "6frame" {
  switch (mode) {
    case "none":
    case "off":
      return "off";
    case "cds_only":
      return "cds_only";
    case "1frame":
      return "1frame";
    case "three_frame":
    case "3frame":
      return "3frame";
    case "six_frame":
    case "6frame":
      return "6frame";
    default:
      return "3frame";
  }
}

export interface SequenceRowPrimerSpan {
  id: string;
  name: string;
  sequence: string;
  strand: 1 | -1;
  colStart: number;
  colEnd: number;
  bindStartBp: number;
  bindEndBp: number;
  tailLen: number;
  tailSeq: string;
  tm: number | null;
  has5PrimeTail: boolean;
  is5PrimeEndInRow: boolean;
  is3PrimeEndInRow: boolean;
  selected: boolean;
}

export interface SequenceRowCutMarker {
  enzyme: string;
  cutPos: number;
  siteStart: number;
  siteEnd: number;
  cutTop: number;
  cutBottom: number;
  overhangType: "5prime" | "3prime" | "blunt";
  col: number;
  siteColStart: number;
  siteColEnd: number;
  topCol: number;
  bottomCol: number;
  isUnique: boolean;
  strand: 1 | -1;
  damBlocked?: boolean;
  dcmBlocked?: boolean;
}

export interface SequenceRowMotifSpan {
  startBp: number;
  endBp: number;
  colStart: number;
  colEnd: number;
  strand: 1 | -1;
  active?: boolean;
}

export interface VirtualSequenceRow {
  row_index: number;
  start_bp: number;
  end_bp: number;
  forward_seq: string;
  complement_seq: string;
  aa_tracks: Record<number, string>;
  cdsAaRow: string;
  feature_spans: LinearArrowFeatureTS[];
  primer_spans: PrimerArrowTS[];
  primerSpans: SequenceRowPrimerSpan[];
  enzyme_cuts: EnzymeCalloutTS[];
  cutMarkers: SequenceRowCutMarker[];
  motifSpans: SequenceRowMotifSpan[];
  selection_span: [number, number] | null;
}

export interface SequenceRowBuildOptions {
  frames?: readonly number[];
  translationMode?: TranslationMode;
  selection?: [number, number] | null;
  cutSites?: readonly ClientRestrictionCut[];
  rowHeight?: number;
  charWidth?: number;
  charsPerRow?: number;
  startRow?: number;
  visibleRows?: number;
  motifQuery?: string;
  motifMatches?: readonly MotifSearchMatch[];
  activeMotifIndex?: number;
  selectedPrimers?: { forwardId?: string | null; reverseId?: string | null };
  showFeatures?: boolean;
  showEnzymes?: boolean;
  showPrimers?: boolean;
  showTranslations?: boolean;
  cdsMap?: Map<number, CdsPhaseResidue>;
  uiConfig?: UiConfigBundleTS;
  featureColors?: Readonly<Record<string, string>>;
  primerColors?: { fwd?: string; rev?: string; selected?: string };
  colorMode?: "feature_type" | "ancestor_origin";
  provenanceSpans?: readonly ProvenanceSpanTS[];
  ancestorPalette?: readonly string[];
}

export interface SequenceRowsWindow {
  totalRows: number;
  startRow: number;
  endRow: number;
  charsPerRow: number;
  rows: VirtualSequenceRow[];
}

function resolvePrimerTm(p: PrimerTS): number | null {
  const maybeSyn = p as PrimerTS & { tm_c?: number | null };
  if (typeof p.tm === "number" && Number.isFinite(p.tm)) {
    return p.tm;
  }
  if (typeof maybeSyn.tm_c === "number" && Number.isFinite(maybeSyn.tm_c)) {
    return maybeSyn.tm_c;
  }
  return null;
}

function framesFromOptions(options: SequenceRowBuildOptions): number[] {
  if (options.frames !== undefined) {
    return [...options.frames];
  }
  if (options.translationMode !== undefined) {
    const mode = normalizeTranslationMode(options.translationMode);
    switch (mode) {
      case "off":
      case "cds_only":
        return [];
      case "1frame":
        return [1];
      case "3frame":
        return [1, 2, 3];
      case "6frame":
        return [1, 2, 3, -1, -2, -3];
    }
  }
  return [1];
}

function computeCutTopBottom(
  cut: ClientRestrictionCut,
  totalLen: number,
  isCirc: boolean,
): { cutTop: number; cutBottom: number; overhangType: "5prime" | "3prime" | "blunt" } {
  const spec = _ENZYME_SPEC_BY_NAME.get(cut.enzyme);
  if (!spec || totalLen <= 0) {
    return { cutTop: cut.cut_bp, cutBottom: cut.cut_bp, overhangType: "blunt" };
  }
  const siteLen = spec.site.length;
  const rawTop =
    cut.strand === 1 ? cut.site_start + spec.cutTop : cut.site_start + (siteLen - spec.cutBottom);
  const rawBot =
    cut.strand === 1 ? cut.site_start + spec.cutBottom : cut.site_start + (siteLen - spec.cutTop);
  const cutTop = isCirc ? ((rawTop % totalLen) + totalLen) % totalLen : Math.max(0, Math.min(totalLen, rawTop));
  const cutBottom = isCirc ? ((rawBot % totalLen) + totalLen) % totalLen : Math.max(0, Math.min(totalLen, rawBot));
  const overhangType =
    spec.cutTop < spec.cutBottom ? "5prime" : spec.cutTop > spec.cutBottom ? "3prime" : "blunt";
  return { cutTop, cutBottom, overhangType };
}

/** Extract visible sequence rows `[viewStartRow, viewStartRow + visibleRows)` in O(visibleRows * charsPerRow). */
export function buildSequenceRows(
  record: SequenceRecordTS,
  options?: SequenceRowBuildOptions,
): SequenceRowsWindow;
export function buildSequenceRows(
  record: SequenceRecordTS,
  viewStartRow: number,
  visibleRows: number,
  charsPerRow?: number,
  options?: SequenceRowBuildOptions,
): SequenceRowsWindow;
export function buildSequenceRows(
  record: SequenceRecordTS,
  viewStartRowOrOptions: number | SequenceRowBuildOptions = 0,
  visibleRowsArg?: number,
  charsPerRowArg = 80,
  optionsArg: SequenceRowBuildOptions = {},
): SequenceRowsWindow {
  let options = optionsArg;
  let viewStartRow = 0;
  let visibleRows = 0;
  let charsPerRow = charsPerRowArg;

  if (typeof viewStartRowOrOptions === "object" && viewStartRowOrOptions !== null) {
    options = viewStartRowOrOptions;
    charsPerRow = options.charsPerRow ?? 80;
    viewStartRow = options.startRow ?? 0;
    const total = record.current.length === 0 ? 0 : Math.ceil(record.current.length / Math.max(10, Math.floor(charsPerRow)));
    visibleRows = options.visibleRows ?? total;
  } else {
    viewStartRow = viewStartRowOrOptions;
    const cprTmp = Math.max(10, Math.floor(charsPerRowArg));
    const total = record.current.length === 0 ? 0 : Math.ceil(record.current.length / cprTmp);
    visibleRows = visibleRowsArg ?? total;
  }

  const totalLen = record.current.length;
  const cpr = Math.max(10, Math.floor(charsPerRow));
  const totalRows = totalLen === 0 ? 0 : Math.ceil(totalLen / cpr);
  const startRow = Math.max(0, Math.min(totalRows, Math.floor(viewStartRow)));
  const endRow = Math.max(
    startRow,
    Math.min(totalRows, startRow + Math.max(0, Math.ceil(visibleRows))),
  );

  const showFeatures = options.showFeatures !== false;
  const showEnzymes = options.showEnzymes !== false;
  const showPrimers = options.showPrimers !== false;
  const showTranslations = options.showTranslations !== false;
  const frames = showTranslations ? framesFromOptions(options) : [];
  const rowHeight = options.rowHeight ?? 58;
  const charWidth = options.charWidth ?? 8.4;
  const selection = options.selection ?? null;
  const selSegments = selection
    ? intervalSegments(selection[0], selection[1], totalLen, record.topology)
    : [];
  const cuts = !showEnzymes
    ? []
    : options.cutSites !== undefined
      ? options.cutSites
      : [];

  const normMode =
    options.translationMode !== undefined
      ? normalizeTranslationMode(options.translationMode)
      : undefined;
  const needCdsMap =
    showTranslations &&
    (normMode === "cds_only" || options.cdsMap !== undefined || normMode === undefined);
  const cdsMap = needCdsMap
    ? (options.cdsMap ?? buildCdsPhaseTranslations(record))
    : null;

  const rows: VirtualSequenceRow[] = [];
  if (totalLen === 0 || endRow <= startRow) {
    return { totalRows, startRow, endRow, charsPerRow: cpr, rows };
  }

  const windowStartBp = startRow * cpr;
  const windowEndBp = Math.min(totalLen, endRow * cpr);
  const isCirc = record.topology === "circular";

  const overlappingFeatures: Array<{ feat: FeatureTS; segStart: number; segEnd: number }> = [];
  if (showFeatures) {
    for (const feat of record.current.features) {
      if (isTechnicalInternalFeature(feat)) {
        continue;
      }
      const segs = intervalSegments(feat.start, feat.end, totalLen, record.topology);
      for (const [s, e] of segs) {
        if (e > windowStartBp && s < windowEndBp) {
          overlappingFeatures.push({ feat, segStart: s, segEnd: e });
        }
      }
    }
  }

  const overlappingPrimers: Array<{
    primer: PrimerTS;
    segStart: number;
    segEnd: number;
    selected: boolean;
  }> = [];
  if (showPrimers) {
    for (const primer of record.current.primers) {
      const selected =
        (primer.strand === 1 && options.selectedPrimers?.forwardId === primer.id) ||
        (primer.strand === -1 && options.selectedPrimers?.reverseId === primer.id);
      const segs = intervalSegments(primer.start, primer.end, totalLen, record.topology);
      for (const [s, e] of segs) {
        if (e > windowStartBp && s < windowEndBp) {
          overlappingPrimers.push({ primer, segStart: s, segEnd: e, selected });
        }
      }
    }
  }

  const windowCuts: ClientRestrictionCut[] = [];
  for (const cut of cuts) {
    if (
      (cut.cut_bp >= windowStartBp && cut.cut_bp < windowEndBp) ||
      (cut.site_start >= windowStartBp && cut.site_start < windowEndBp)
    ) {
      windowCuts.push(cut);
    }
  }

  const motifMatches = options.motifMatches
    ? options.motifMatches
    : options.motifQuery && options.motifQuery.trim().length > 0
      ? searchSequenceMotif(record.current.seq.join(""), options.motifQuery, isCirc)
      : [];

  const overlappingMotifs: Array<{
    match: MotifSearchMatch;
    segStart: number;
    segEnd: number;
    active: boolean;
  }> = [];
  for (let i = 0; i < motifMatches.length; i++) {
    const m = motifMatches[i];
    const segs = intervalSegments(m.start, m.end, totalLen, record.topology);
    for (const [s, e] of segs) {
      if (e > windowStartBp && s < windowEndBp) {
        overlappingMotifs.push({
          match: m,
          segStart: s,
          segEnd: e,
          active: options.activeMotifIndex === i,
        });
      }
    }
  }

  const featureColors =
    options.featureColors ??
    options.uiConfig?.palettes?.feature_colors ??
    DEFAULT_SEQ_UI_CONFIG.palettes.feature_colors;
  const colorMode =
    options.colorMode ??
    options.uiConfig?.circular_map?.color_mode ??
    "feature_type";
  const provenanceSpans =
    colorMode === "ancestor_origin" && overlappingFeatures.length > 0
      ? (options.provenanceSpans ??
        computeClientProvenanceSpans(
          record,
          options.ancestorPalette
            ? [...options.ancestorPalette]
            : options.uiConfig?.palettes?.ancestor_palette,
        ))
      : undefined;
  const primerFwdColor =
    options.primerColors?.fwd ??
    options.uiConfig?.primers?.fwd_color ??
    DEFAULT_SEQ_UI_CONFIG.primers.fwd_color;
  const primerRevColor =
    options.primerColors?.rev ??
    options.uiConfig?.primers?.rev_color ??
    DEFAULT_SEQ_UI_CONFIG.primers.rev_color;

  const blankCprRow = " ".repeat(cpr);
  const needFrames = frames.length > 0 && totalLen >= 3;
  const windowGlobalSeq = needFrames && isCirc && windowEndBp + 2 > totalLen
    ? getCircularSliceForWindow(record, windowStartBp, windowEndBp - windowStartBp + 2)
    : extractRecordSlice(
        record,
        windowStartBp,
        needFrames ? Math.min(totalLen, windowEndBp + 2) : windowEndBp,
      );

  for (let rowIdx = startRow; rowIdx < endRow; rowIdx++) {
    const rStart = rowIdx * cpr;
    const rEnd = Math.min(totalLen, rStart + cpr);
    const localStart = rStart - windowStartBp;
    const localLen = rEnd - rStart;
    const fwd = windowGlobalSeq.slice(localStart, localStart + localLen);
    const comp = complementSeq(fwd);

    const aaTracks: Record<number, string> = {};
    for (const f of frames) {
      aaTracks[f] = buildRowAaTrackFromWindow(
        totalLen,
        isCirc,
        rStart,
        localLen,
        f,
        windowGlobalSeq,
        windowStartBp,
      );
    }

    let cdsAaRow = localLen === cpr ? blankCprRow : " ".repeat(localLen);
    if (cdsMap && cdsMap.size > 0) {
      const cdsChars = new Array<string>(fwd.length).fill(" ");
      let hasAny = false;
      for (let pos = rStart; pos < rEnd; pos++) {
        const res = cdsMap.get(pos);
        if (res) {
          cdsChars[pos - rStart] = res.aa;
          hasAny = true;
        }
      }
      if (hasAny) {
        cdsAaRow = cdsChars.join("");
      }
    }

    const rowFeatures: LinearArrowFeatureTS[] = [];
    for (const item of overlappingFeatures) {
      if (item.segEnd <= rStart || item.segStart >= rEnd) {
        continue;
      }
      const cStart = Math.max(rStart, item.segStart);
      const cEnd = Math.min(rEnd, item.segEnd);
      const x = (cStart - rStart) * charWidth;
      const w = Math.max(charWidth, (cEnd - cStart) * charWidth);
      const y = rowIdx * rowHeight;
      const h = 10;
      const color = resolveFeatureDisplayColor(
        item.feat,
        totalLen,
        featureColors,
        colorMode,
        provenanceSpans,
      );
      rowFeatures.push({
        id: `${item.feat.id}_r${rowIdx}`,
        feature_id: item.feat.id,
        label: item.feat.label || item.feat.id,
        feature_type: item.feat.type,
        start_bp: cStart,
        end_bp: cEnd,
        strand: item.feat.strand,
        lane: 0,
        x,
        y,
        width: w,
        height: h,
        color,
        stroke: "#1E293B",
        polygon_points: [
          { x, y },
          { x: x + w, y },
          { x: x + w, y: y + h },
          { x, y: y + h },
        ],
      });
    }

    const rowPrimers: PrimerArrowTS[] = [];
    const primerSpans: SequenceRowPrimerSpan[] = [];
    for (const item of overlappingPrimers) {
      if (item.segEnd <= rStart || item.segStart >= rEnd) {
        continue;
      }
      const p = item.primer;
      const cStart = Math.max(rStart, item.segStart);
      const cEnd = Math.min(rEnd, item.segEnd);
      const rawSeq = (p.sequence ?? "").toUpperCase();
      const tailLen = Math.max(0, p.tail_len ?? 0);
      const tailSeq = tailLen > 0 && rawSeq.length >= tailLen ? rawSeq.slice(0, tailLen) : "";
      const fivePrimeBp = p.strand === 1 ? p.start : (p.end - 1 + totalLen) % totalLen;
      const threePrimeBp = p.strand === 1 ? (p.end - 1 + totalLen) % totalLen : p.start;

      rowPrimers.push({
        id: `${p.id}_r${rowIdx}`,
        primer_id: p.id,
        name: p.name,
        start_bp: cStart,
        end_bp: cEnd,
        strand: p.strand,
        tm: resolvePrimerTm(p),
        tail_len: tailLen,
        color: p.strand === 1 ? primerFwdColor : primerRevColor,
        points: [],
        path_d: "",
        label_id: null,
      });

      primerSpans.push({
        id: p.id,
        name: p.name,
        sequence: rawSeq,
        strand: p.strand,
        colStart: cStart - rStart,
        colEnd: cEnd - rStart,
        bindStartBp: p.start,
        bindEndBp: p.end,
        tailLen,
        tailSeq,
        tm: resolvePrimerTm(p),
        has5PrimeTail: tailLen > 0,
        is5PrimeEndInRow: fivePrimeBp >= rStart && fivePrimeBp < rEnd,
        is3PrimeEndInRow: threePrimeBp >= rStart && threePrimeBp < rEnd,
        selected: item.selected,
      });
    }

    const rowCuts: EnzymeCalloutTS[] = [];
    const cutMarkers: SequenceRowCutMarker[] = [];
    for (const cut of windowCuts) {
      const anchorPos =
        cut.site_start >= rStart && cut.site_start < rEnd
          ? cut.site_start
          : cut.cut_bp >= rStart && cut.cut_bp < rEnd
            ? cut.cut_bp
            : -1;
      if (anchorPos >= 0) {
        const cx = (cut.cut_bp - rStart) * charWidth;
        const { cutTop, cutBottom, overhangType } = computeCutTopBottom(cut, totalLen, isCirc);
        rowCuts.push({
          id: `${cut.enzyme}_${cut.cut_bp}`,
          enzyme: cut.enzyme,
          cut_bp: cut.cut_bp,
          cut_count: cut.cut_count,
          is_unique: cut.is_unique,
          angle_deg: null,
          anchor: { x: cx, y: rowIdx * rowHeight },
          tick_end: null,
          label_id: cut.enzyme,
        });
        const siteSpanLen =
          cut.site_end > cut.site_start
            ? cut.site_end - cut.site_start
            : (getRestrictionEnzymeSpec(cut.enzyme)?.site.length ?? 6);
        const rawSiteStart = cut.site_start >= rStart && cut.site_start < rEnd ? cut.site_start : anchorPos;
        cutMarkers.push({
          enzyme: cut.enzyme,
          cutPos: cut.cut_bp >= rStart && cut.cut_bp < rEnd ? cut.cut_bp : rawSiteStart,
          siteStart: cut.site_start,
          siteEnd: cut.site_end > cut.site_start ? cut.site_end : Math.min(totalLen, cut.site_start + siteSpanLen),
          cutTop,
          cutBottom,
          overhangType,
          col: Math.max(0, Math.min(fwd.length - 1, (cut.cut_bp >= rStart && cut.cut_bp < rEnd ? cut.cut_bp : rawSiteStart) - rStart)),
          siteColStart: Math.max(0, rawSiteStart - rStart),
          siteColEnd: Math.min(fwd.length, Math.max(rawSiteStart - rStart + 1, rawSiteStart - rStart + siteSpanLen)),
          topCol: cutTop >= rStart && cutTop <= rEnd ? cutTop - rStart : Math.max(0, Math.min(fwd.length, rawSiteStart - rStart)),
          bottomCol: cutBottom >= rStart && cutBottom <= rEnd ? cutBottom - rStart : Math.max(0, Math.min(fwd.length, rawSiteStart - rStart)),
          isUnique: cut.is_unique,
          strand: cut.strand,
          damBlocked: Boolean(cut.dam_blocked),
          dcmBlocked: Boolean(cut.dcm_blocked),
        });
      }
    }

    const motifSpans: SequenceRowMotifSpan[] = [];
    for (const item of overlappingMotifs) {
      if (item.segEnd <= rStart || item.segStart >= rEnd) {
        continue;
      }
      const cStart = Math.max(rStart, item.segStart);
      const cEnd = Math.min(rEnd, item.segEnd);
      motifSpans.push({
        startBp: cStart,
        endBp: cEnd,
        colStart: cStart - rStart,
        colEnd: cEnd - rStart,
        strand: item.match.strand,
        active: item.active,
      });
    }

    let rowSel: [number, number] | null = null;
    for (const [s, e] of selSegments) {
      if (e > rStart && s < rEnd) {
        rowSel = [Math.max(rStart, s), Math.min(rEnd, e)];
        break;
      }
    }

    rows.push({
      row_index: rowIdx,
      start_bp: rStart,
      end_bp: rEnd,
      forward_seq: fwd,
      complement_seq: comp,
      aa_tracks: aaTracks,
      cdsAaRow,
      feature_spans: rowFeatures,
      primer_spans: rowPrimers,
      primerSpans,
      enzyme_cuts: rowCuts,
      cutMarkers,
      motifSpans,
      selection_span: rowSel,
    });
  }

  return {
    totalRows,
    startRow,
    endRow,
    charsPerRow: cpr,
    rows,
  };
}

export const computeSequenceRows = buildSequenceRows;

/**
 * Measure container width and snap available monospace columns down cleanly to multiples of 10 (min 20).
 */
export function computeAutoFitBasesPerRow(
  containerWidthPx: number,
  gutterWidthPx = 64,
  charWidthPx = 7.8,
): number {
  const usable = Math.max(80, containerWidthPx - Math.max(20, gutterWidthPx));
  const cols = Math.floor(usable / Math.max(4, charWidthPx));
  return Math.max(20, Math.min(1000, Math.floor(cols / 10) * 10));
}

export interface SequenceRowOffsetLayout {
  offsets: number[];
  heights: number[];
  totalHeight: number;
  findRowAtY: (yPx: number) => number;
}

/**
 * Compute O(totalRows + features + cuts) cumulative Y offsets accounting for 0-3 packed feature/enzyme lanes per row.
 */
export function computeSequenceRowOffsets(params: {
  totalLen: number;
  charsPerRow: number;
  features: readonly FeatureTS[];
  primers: readonly PrimerTS[];
  cuts: readonly ClientRestrictionCut[];
  topology: "linear" | "circular";
  lineStepPx: number;
  rowGapPx: number;
  hasRuler: boolean;
  showFeatures: boolean;
  showEnzymes: boolean;
  showPrimers: boolean;
  showComplementStrand: boolean;
  aaTrackCount: number;
  basePadPx?: number;
}): SequenceRowOffsetLayout {
  const totalLen = Math.max(0, params.totalLen);
  const cpr = Math.max(10, Math.floor(params.charsPerRow));
  const totalRows = totalLen === 0 ? 0 : Math.ceil(totalLen / cpr);
  if (totalRows === 0) {
    return {
      offsets: [],
      heights: [],
      totalHeight: 120,
      findRowAtY: () => 0,
    };
  }

  const featureLaneCounts = new Uint8Array(totalRows);
  if (params.showFeatures) {
    const rowBuckets: Array<Array<[number, number]>> = new Array(totalRows);
    for (const feat of params.features) {
      if (isTechnicalInternalFeature(feat)) {
        continue;
      }
      const segs = intervalSegments(feat.start, feat.end, totalLen, params.topology);
      for (const [s, e] of segs) {
        if (e <= s) {
          continue;
        }
        const r0 = Math.max(0, Math.floor(s / cpr));
        const r1 = Math.min(totalRows - 1, Math.floor((e - 1) / cpr));
        for (let r = r0; r <= r1; r += 1) {
          const rs = r * cpr;
          const re = Math.min(totalLen, rs + cpr);
          const cs = Math.max(0, s - rs);
          const ce = Math.min(re - rs, e - rs);
          if (ce > cs) {
            let bucket = rowBuckets[r];
            if (!bucket) {
              bucket = [];
              rowBuckets[r] = bucket;
            }
            bucket.push([cs, ce]);
          }
        }
      }
    }
    for (let r = 0; r < totalRows; r += 1) {
      const bucket = rowBuckets[r];
      if (!bucket || bucket.length === 0) {
        continue;
      }
      if (bucket.length === 1) {
        featureLaneCounts[r] = 1;
        continue;
      }
      bucket.sort((a, b) => a[0] - b[0] || b[1] - a[1]);
      const laneEnds: number[] = [];
      for (const [cs, ce] of bucket) {
        let placed = false;
        for (let l = 0; l < laneEnds.length; l += 1) {
          if (cs >= laneEnds[l]!) {
            laneEnds[l] = ce;
            placed = true;
            break;
          }
        }
        if (!placed && laneEnds.length < 3) {
          laneEnds.push(ce);
        }
      }
      featureLaneCounts[r] = laneEnds.length;
    }
  }

  const rowHasEnzymes = new Uint8Array(totalRows);
  if (params.showEnzymes) {
    for (const c of params.cuts) {
      const bp = c.site_start >= 0 && c.site_start < totalLen ? c.site_start : c.cut_bp;
      const r = Math.floor(bp / cpr);
      if (r >= 0 && r < totalRows) {
        rowHasEnzymes[r] = 1;
      }
    }
  }

  const rowFwdPrimer = new Uint8Array(totalRows);
  const rowRevPrimer = new Uint8Array(totalRows);
  if (params.showPrimers) {
    for (const p of params.primers) {
      const segs = intervalSegments(p.start, p.end, totalLen, params.topology);
      for (const [s, e] of segs) {
        if (e <= s) {
          continue;
        }
        const r0 = Math.max(0, Math.floor(s / cpr));
        const r1 = Math.min(totalRows - 1, Math.floor((e - 1) / cpr));
        for (let r = r0; r <= r1; r += 1) {
          if (p.strand === -1) {
            rowRevPrimer[r] = 1;
          } else {
            rowFwdPrimer[r] = 1;
          }
        }
      }
    }
  }

  const ls = params.lineStepPx;
  const fixedBase =
    (params.basePadPx ?? 24) +
    (params.hasRuler ? ls : 0) +
    ls +
    (params.showComplementStrand ? ls : 0) +
    params.aaTrackCount * ls +
    params.rowGapPx;
  const enzHeight = Math.round(ls * 1.45);
  const featLineHeight = ls + 3;

  const offsets = new Array<number>(totalRows);
  const heights = new Array<number>(totalRows);
  let y = 0;
  for (let r = 0; r < totalRows; r += 1) {
    const h =
      fixedBase +
      featureLaneCounts[r]! * featLineHeight +
      (rowHasEnzymes[r] ? enzHeight : 0) +
      (rowFwdPrimer[r] ? ls : 0) +
      (rowRevPrimer[r] ? ls : 0);
    offsets[r] = y;
    heights[r] = h;
    y += h;
  }

  const findRowAtY = (targetY: number): number => {
    let lo = 0;
    let hi = totalRows - 1;
    const clamped = Math.max(0, targetY);
    while (lo < hi) {
      const mid = (lo + hi + 1) >> 1;
      if (offsets[mid]! <= clamped) {
        lo = mid;
      } else {
        hi = mid - 1;
      }
    }
    return lo;
  };

  return {
    offsets,
    heights,
    totalHeight: Math.max(120, y),
    findRowAtY,
  };
}

export class SequenceEditorViewer {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private charsPerRow: number;
  private translationMode: TranslationMode;
  private showCuts: boolean;
  private scrollEl: HTMLElement | null;
  private spacerEl: HTMLElement | null;
  private viewportEl: HTMLElement | null;
  private seqInputEl: HTMLInputElement | null;
  private modeSelectEl: HTMLSelectElement | null;
  private colsSelectEl: HTMLSelectElement | null;
  private complementBtnEl: HTMLButtonElement | null;
  private motifNavWrapEl: HTMLElement | null;
  private motifBadgeEl: HTMLElement | null;
  private statusEl: HTMLElement | null;
  private unsubscribe: () => void;
  private resizeObserver: ResizeObserver | null;
  private rowHeightPx: number;
  private charWidthPx: number;
  private rowOffsetsLayout: SequenceRowOffsetLayout | null;
  private lastJumpNonce: number;
  private didInitialMountScroll: boolean;
  private isDraggingSelection: boolean;
  private dragMode: "sequence" | "feature" | "primer" | null;
  private dragAnchorBp: number | null;
  private dragAnchorFeatureId: string | null;
  private dragAnchorPrimerId: string | null;
  private activeDragPointerId: number | null;
  private dragRafId: number | null;
  private pendingDragSelection: [number, number] | null;
  private traceHostEl: HTMLElement | null;
  private traceViewer: TraceAlignmentViewer | null;
  private windowUpHandler: ((ev: Event) => void) | null;
  private motifIndex: number;
  private cachedMotifKey: string;
  private cachedMotifMatches: MotifSearchMatch[];

  constructor(container: HTMLElement, store: WorkbenchStore, client: DaemonClient) {
    this.container = container;
    this.store = store;
    this.client = client;
    const initState = this.store.getState();
    this.charsPerRow =
      initState.basesPerRowMode === "auto_fit_10"
        ? initState.autoFitBasesPerRow
        : initState.basesPerRow || initState.uiConfig.sequence_view?.bases_per_row || 80;
    this.translationMode = normalizeTranslationMode(
      initState.translationMode || initState.uiConfig.sequence_view?.translation_mode || "cds_only",
    );
    this.showCuts = true;
    this.scrollEl = null;
    this.spacerEl = null;
    this.viewportEl = null;
    this.seqInputEl = null;
    this.modeSelectEl = null;
    this.colsSelectEl = null;
    this.complementBtnEl = null;
    this.motifNavWrapEl = null;
    this.motifBadgeEl = null;
    this.statusEl = null;
    this.resizeObserver = null;
    this.rowHeightPx = 92;
    this.charWidthPx = 7.8;
    this.rowOffsetsLayout = null;
    this.lastJumpNonce = initState.sequenceJumpTarget?.nonce ?? 0;
    this.didInitialMountScroll = false;
    this.isDraggingSelection = false;
    this.dragMode = null;
    this.dragAnchorBp = null;
    this.dragAnchorFeatureId = null;
    this.dragAnchorPrimerId = null;
    this.activeDragPointerId = null;
    this.dragRafId = null;
    this.pendingDragSelection = null;
    this.traceHostEl = null;
    this.traceViewer = null;
    this.windowUpHandler = null;
    this.motifIndex = 0;
    this.cachedMotifKey = "";
    this.cachedMotifMatches = [];

    this.buildDom();
    this.unsubscribe = this.store.subscribe((nextState) => {
      if (this.isDraggingSelection) {
        this.updateVisibleSelectionInPlace(nextState);
        return;
      }
      this.renderRows();
      if (nextState.sequenceJumpTarget && nextState.sequenceJumpTarget.nonce !== this.lastJumpNonce) {
        this.lastJumpNonce = nextState.sequenceJumpTarget.nonce;
        this.scrollToBp(nextState.sequenceJumpTarget.bp, true);
      }
    });
    this.renderRows();
    if (initState.selection && !this.didInitialMountScroll) {
      this.didInitialMountScroll = true;
      const targetBp = initState.selection[0];
      if (typeof requestAnimationFrame === "function") {
        requestAnimationFrame(() => this.scrollToBp(targetBp, true));
      } else {
        this.scrollToBp(targetBp, true);
      }
    }
  }

  private getFramesForMode(): number[] {
    const norm = normalizeTranslationMode(this.translationMode);
    switch (norm) {
      case "off":
      case "cds_only":
        return [];
      case "1frame":
        return [1];
      case "3frame":
        return [1, 2, 3];
      case "6frame":
        return [1, 2, 3, -1, -2, -3];
    }
  }

  private computeRowHeightPx(hasPrimers: boolean, featureLanes = 0, hasRuler = true): number {
    const state = this.store.getState();
    const sv = state.uiConfig.sequence_view ?? DEFAULT_SEQ_UI_CONFIG.sequence_view;
    const primersCfg = state.uiConfig.primers ?? DEFAULT_SEQ_UI_CONFIG.primers;
    const fontSize = Math.max(10, sv.font_size_px ?? 13);
    const rowGap = Math.max(0, sv.row_gap_px ?? 6);
    const lineStep = Math.round(fontSize * 1.35);
    const norm = normalizeTranslationMode(this.translationMode);
    const showTrans = state.layers.translations;
    const aaCount = !showTrans
      ? 0
      : norm === "cds_only"
        ? 1
        : this.getFramesForMode().length;
    const showEnz = state.layers.enzymes && sv.show_enzymes && this.showCuts;
    const showPrm = state.layers.primers && primersCfg.show_on_sequence && hasPrimers;
    const rulerHeight = hasRuler ? lineStep : 0;
    const featHeight = featureLanes > 0 ? featureLanes * lineStep : 0;
    const compHeight = state.showComplementStrand ? lineStep : 0;
    const enzymeTrack = showEnz ? lineStep : 0;
    const primerTracks = showPrm ? lineStep * 2 : 0;
    return 24 + rulerHeight + featHeight + lineStep + compHeight + enzymeTrack + primerTracks + aaCount * lineStep + rowGap;
  }

  private buildDom(): void {
    this.container.innerHTML = "";
    this.container.classList.add("nkl-seq-editor");

    const toolbar = document.createElement("div");
    toolbar.className = "nkl-subtoolbar";

    const modeSelect = document.createElement("select");
    modeSelect.className = "nkl-select";
    modeSelect.setAttribute("aria-label", "Translation frames");
    for (const [val, label] of [
      ["off", "No Translation"],
      ["cds_only", "CDS Only"],
      ["1frame", "1-Frame (+1)"],
      ["3frame", "3-Frame (+1/+2/+3)"],
      ["6frame", "6-Frame (+1..+3 / -1..-3)"],
    ] as const) {
      const opt = document.createElement("option");
      opt.value = val;
      opt.textContent = label;
      opt.selected = val === normalizeTranslationMode(this.translationMode);
      modeSelect.appendChild(opt);
    }
    modeSelect.addEventListener("change", () => {
      this.translationMode = modeSelect.value as TranslationMode;
      this.store.setTranslationMode(this.translationMode as TranslationModeId);
      this.renderRows();
    });
    this.modeSelectEl = modeSelect;

    const colsSelect = document.createElement("select");
    colsSelect.className = "nkl-select";
    colsSelect.dataset.testid = "seq-cols-select";
    colsSelect.setAttribute("aria-label", "Bases per row");
    const autoOpt = document.createElement("option");
    autoOpt.value = "auto_fit_10";
    autoOpt.textContent = `Auto Fit (${this.charsPerRow} bp)`;
    autoOpt.selected = this.store.getState().basesPerRowMode === "auto_fit_10";
    colsSelect.appendChild(autoOpt);
    for (const n of [60, 80, 100, 120] as const) {
      const opt = document.createElement("option");
      opt.value = String(n);
      opt.textContent = `${n} bp/row`;
      opt.selected = this.store.getState().basesPerRowMode === "fixed" && n === this.charsPerRow;
      colsSelect.appendChild(opt);
    }
    colsSelect.addEventListener("change", () => {
      if (colsSelect.value === "auto_fit_10") {
        this.store.setBasesPerRowMode("auto_fit_10");
        this.recomputeAutoFitWidth();
        this.renderRows();
        return;
      }
      const val = Number(colsSelect.value);
      const valid: 60 | 80 | 100 | 120 =
        val === 60 || val === 80 || val === 100 || val === 120 ? val : 80;
      this.charsPerRow = valid;
      this.store.setBasesPerRow(valid, { mode: "fixed" });
      this.renderRows();
    });
    this.colsSelectEl = colsSelect;

    const compBtn = document.createElement("button");
    compBtn.type = "button";
    compBtn.className = "nkl-btn nkl-btn-sm nkl-seq-complement-toggle";
    compBtn.dataset.seqAction = "toggle-complement";
    compBtn.textContent = "3' Complement";
    compBtn.title = "Toggle 3'→5' complement strand visibility";
    compBtn.addEventListener("click", () => {
      const cur = this.store.getState().showComplementStrand;
      this.store.setShowComplementStrand(!cur);
    });
    this.complementBtnEl = compBtn;

    const seqInput = document.createElement("input");
    seqInput.type = "text";
    seqInput.className = "nkl-input nkl-seq-edit-input";
    seqInput.placeholder = "DNA bases for insert/replace (e.g. GAATTC)";
    seqInput.setAttribute("aria-label", "Edit DNA sequence");
    this.seqInputEl = seqInput;

    const btnInsert = this.makeBtn("Insert", () => void this.runSeqEdit("insert"));
    const btnReplace = this.makeBtn("Replace", () => void this.runSeqEdit("replace"));
    const btnDelete = this.makeBtn("Delete", () => void this.runSeqEdit("delete"));
    const btnOrigin = this.makeBtn("Set Origin", () => void this.runSeqEdit("set_origin"));
    const btnFlip = this.makeBtn("Flip (RevComp)", () => void this.runSeqEdit("revcomp"));

    const motifWrap = document.createElement("span");
    motifWrap.className = "nkl-seq-motif-nav";
    motifWrap.hidden = true;
    const prevMotifBtn = this.makeBtn("Prev", () => this.stepMotifMatch(-1));
    const motifBadge = document.createElement("span");
    motifBadge.className = "nkl-badge nkl-seq-motif-count";
    const nextMotifBtn = this.makeBtn("Next", () => this.stepMotifMatch(1));
    motifWrap.append(prevMotifBtn, motifBadge, nextMotifBtn);
    this.motifNavWrapEl = motifWrap;
    this.motifBadgeEl = motifBadge;

    const status = document.createElement("span");
    status.className = "nkl-inline-status";
    this.statusEl = status;

    toolbar.append(
      modeSelect,
      colsSelect,
      compBtn,
      seqInput,
      btnInsert,
      btnReplace,
      btnDelete,
      btnOrigin,
      btnFlip,
      motifWrap,
      status,
    );

    const traceHost = document.createElement("div");
    traceHost.className = "nkl-seq-trace-host";
    this.traceHostEl = traceHost;

    const scroll = document.createElement("div");
    scroll.className = "nkl-seq-scroll";
    scroll.addEventListener("scroll", () => {
      if (!this.isDraggingSelection) {
        this.renderRows();
      }
    }, { passive: true });

    const spacer = document.createElement("div");
    spacer.className = "nkl-seq-spacer";

    const viewport = document.createElement("div");
    viewport.className = "nkl-seq-viewport";

    spacer.appendChild(viewport);
    scroll.appendChild(spacer);
    this.container.append(toolbar, traceHost, scroll);

    this.scrollEl = scroll;
    this.spacerEl = spacer;
    this.viewportEl = viewport;
    this.traceViewer = new TraceAlignmentViewer(traceHost, this.store);

    this.attachScrollDragAndResizeListeners(scroll);
  }

  private measureCharWidthPx(): number {
    if (!this.scrollEl || typeof document === "undefined") {
      return 7.8;
    }
    const fontSize = Math.max(10, this.store.getState().uiConfig.sequence_view?.font_size_px ?? 13);
    try {
      const probe = document.createElement("span");
      probe.style.fontFamily = 'ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, "Liberation Mono", "Courier New", monospace';
      probe.style.fontSize = `${fontSize}px`;
      probe.style.letterSpacing = "0.04em";
      probe.style.position = "absolute";
      probe.style.visibility = "hidden";
      probe.style.whiteSpace = "pre";
      probe.textContent = "01234567890123456789";
      this.scrollEl.appendChild(probe);
      const rect = probe.getBoundingClientRect();
      this.scrollEl.removeChild(probe);
      if (rect && rect.width > 20) {
        this.charWidthPx = rect.width / 20;
        return this.charWidthPx;
      }
    } catch {
      // Fallback in headless DOM mocks without layout measurement.
    }
    this.charWidthPx = fontSize * 0.602;
    return this.charWidthPx;
  }

  private recomputeAutoFitWidth(): void {
    if (!this.scrollEl || this.store.getState().basesPerRowMode !== "auto_fit_10") {
      return;
    }
    const width = this.scrollEl.clientWidth;
    if (width <= 0) {
      return;
    }
    const cw = this.measureCharWidthPx();
    const fitted = computeAutoFitBasesPerRow(width, 64, cw);
    if (fitted !== this.store.getState().autoFitBasesPerRow) {
      this.store.setAutoFitBasesPerRow(fitted);
    }
  }

  private attachScrollDragAndResizeListeners(scroll: HTMLElement): void {
    if (typeof ResizeObserver !== "undefined") {
      this.resizeObserver = new ResizeObserver(() => {
        this.recomputeAutoFitWidth();
      });
      this.resizeObserver.observe(scroll);
    }
    this.recomputeAutoFitWidth();

    const handleMove = (clientX: number, clientY: number): void => {
      if (!this.isDraggingSelection) {
        return;
      }
      const rec = this.store.getActiveConstruct();
      if (!rec) {
        return;
      }
      if (this.dragMode === "sequence" && this.dragAnchorBp !== null) {
        const bp = this.resolveBpAcrossViewport(clientX, clientY);
        if (bp !== null) {
          const s = Math.min(this.dragAnchorBp, bp);
          const e = Math.max(this.dragAnchorBp, bp) + 1;
          this.pendingDragSelection = [s, e];
          if (this.dragRafId === null) {
            const flush = () => {
              this.dragRafId = null;
              if (this.pendingDragSelection) {
                const next = this.pendingDragSelection;
                this.pendingDragSelection = null;
                this.store.setSelection(next, { updateAnchor: false });
              }
            };
            if (typeof requestAnimationFrame === "function") {
              this.dragRafId = requestAnimationFrame(flush);
            } else {
              flush();
            }
          }
        }
        return;
      }
      const hitEl =
        typeof document !== "undefined" && typeof document.elementFromPoint === "function"
          ? (document.elementFromPoint(clientX, clientY) as HTMLElement | null)
          : null;
      if (this.dragMode === "feature" && this.dragAnchorFeatureId) {
        const featEl = hitEl?.closest?.("[data-feature-id]") as HTMLElement | null;
        const targetId = featEl?.dataset.featureId ?? null;
        if (targetId && targetId !== this.dragAnchorFeatureId) {
          const a = rec.current.features.find((f) => f.id === this.dragAnchorFeatureId);
          const b = rec.current.features.find((f) => f.id === targetId);
          if (a && b) {
            const union = computeFeatureUnionInterval(a, b, rec.current.length, rec.topology === "circular");
            this.store.selectFeatureRange([a.id, b.id], union);
          }
        }
        return;
      }
      if (this.dragMode === "primer" && this.dragAnchorPrimerId) {
        const primerEl = hitEl?.closest?.("[data-primer-id]") as HTMLElement | null;
        const targetId = primerEl?.dataset.primerId ?? null;
        if (targetId && targetId !== this.dragAnchorPrimerId) {
          const a = rec.current.primers.find((p) => p.id === this.dragAnchorPrimerId);
          const b = rec.current.primers.find((p) => p.id === targetId);
          if (a && b && a.strand !== b.strand) {
            const fwd = a.strand === 1 ? a : b;
            const rev = a.strand === -1 ? a : b;
            this.store.selectPrimerPair(fwd.id, rev.id);
          }
        }
      }
    };

    const finishDrag = (): void => {
      if (!this.isDraggingSelection) {
        return;
      }
      if (this.dragRafId !== null && typeof cancelAnimationFrame === "function") {
        cancelAnimationFrame(this.dragRafId);
        this.dragRafId = null;
      }
      if (this.pendingDragSelection) {
        const finalSel = this.pendingDragSelection;
        this.pendingDragSelection = null;
        this.store.setSelection(finalSel, { updateAnchor: false });
      }
      if (
        this.activeDragPointerId !== null &&
        typeof scroll.hasPointerCapture === "function" &&
        scroll.hasPointerCapture(this.activeDragPointerId)
      ) {
        scroll.releasePointerCapture(this.activeDragPointerId);
      }
      this.isDraggingSelection = false;
      this.dragMode = null;
      this.dragAnchorBp = null;
      this.dragAnchorFeatureId = null;
      this.dragAnchorPrimerId = null;
      this.activeDragPointerId = null;
      this.renderRows();
    };

    scroll.addEventListener("pointermove", (ev) => {
      handleMove(ev.clientX, ev.clientY);
    });
    scroll.addEventListener("mousemove", (ev) => {
      if ((ev.buttons & 1) === 0 && this.activeDragPointerId === null) {
        return;
      }
      handleMove(ev.clientX, ev.clientY);
    });
    scroll.addEventListener("pointerup", () => finishDrag());
    scroll.addEventListener("pointercancel", () => finishDrag());
    if (typeof window !== "undefined") {
      this.windowUpHandler = () => finishDrag();
      window.addEventListener("mouseup", this.windowUpHandler);
    }
  }

  private makeBtn(label: string, onClick: () => void): HTMLButtonElement {
    const b = document.createElement("button");
    b.type = "button";
    b.className = "nkl-btn nkl-btn-sm";
    b.textContent = label;
    b.addEventListener("click", onClick);
    return b;
  }

  private getMotifMatchesForRecord(rec: SequenceRecordTS, query: string): MotifSearchMatch[] {
    const clean = query.trim();
    if (!clean) {
      this.cachedMotifKey = "";
      this.cachedMotifMatches = [];
      return [];
    }
    const key = `${rec.id}:${rec.current.sha256}:${rec.topology}:${clean}`;
    if (key !== this.cachedMotifKey) {
      this.cachedMotifKey = key;
      this.cachedMotifMatches = searchSequenceMotif(
        rec.current.seq.join(""),
        clean,
        rec.topology === "circular",
      );
      this.motifIndex = 0;
    }
    return this.cachedMotifMatches;
  }

  private stepMotifMatch(delta: number): void {
    const rec = this.store.getActiveConstruct();
    if (!rec) {
      return;
    }
    const matches = this.getMotifMatchesForRecord(rec, this.store.getState().motifQuery);
    if (matches.length === 0) {
      return;
    }
    this.motifIndex = ((this.motifIndex + delta) % matches.length + matches.length) % matches.length;
    const hit = matches[this.motifIndex];
    this.store.setSelection([hit.start, hit.end], { recordSnapshot: true });
    this.scrollToBp(hit.start);
  }

  private async runSeqEdit(
    operation: "insert" | "delete" | "replace" | "set_origin" | "revcomp",
  ): Promise<void> {
    const rec = this.store.getActiveConstruct();
    if (!rec) {
      return;
    }
    const sel = this.store.getState().selection;
    const rawBases = (this.seqInputEl?.value ?? "").trim().toUpperCase();
    const input: Record<string, unknown> = { record: rec, operation, actor: "user" };

    if (operation === "insert") {
      if (!rawBases) {
        this.setStatus("Enter bases to insert.");
        return;
      }
      input.position = sel ? sel[0] : 0;
      input.sequence = rawBases;
    } else if (operation === "delete") {
      if (!sel) {
        this.setStatus("Select a span first.");
        return;
      }
      input.start = sel[0];
      input.end = sel[1];
    } else if (operation === "replace") {
      if (!sel || !rawBases) {
        this.setStatus("Select span & enter replacement DNA.");
        return;
      }
      input.start = sel[0];
      input.end = sel[1];
      input.sequence = rawBases;
    } else if (operation === "set_origin") {
      input.position = sel ? sel[0] : 0;
    } else if (operation === "revcomp" && sel) {
      input.start = sel[0];
      input.end = sel[1];
    }

    this.setStatus(`Running seq_edit (${operation})...`);
    try {
      const res = await this.client.invokeTool("seq_edit", input);
      const updated = res.output?.record as SequenceRecordTS | undefined;
      if (updated && updated.id) {
        this.store.updateConstruct(updated);
        this.setStatus(
          res.warnings.length > 0 ? `Updated (${res.warnings[0]})` : `Updated (${updated.head_op ?? "ok"})`,
        );
      }
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.setStatus(`Error: ${msg}`);
      this.store.pushError(msg);
    }
  }

  private setStatus(text: string): void {
    if (this.statusEl) {
      this.statusEl.textContent = text;
    }
  }

  scrollToBp(bp: number, center = true): void {
    if (!this.scrollEl) {
      return;
    }
    const row = Math.max(0, Math.floor(bp / Math.max(10, this.charsPerRow)));
    const rawY =
      this.rowOffsetsLayout && row < this.rowOffsetsLayout.offsets.length
        ? this.rowOffsetsLayout.offsets[row]!
        : row * this.rowHeightPx;
    const viewH = this.scrollEl.clientHeight || 420;
    this.scrollEl.scrollTop = center ? Math.max(0, rawY - Math.round(viewH * 0.3)) : rawY;
  }

  private resolveBpAcrossViewport(clientX: number, clientY: number): number | null {
    if (!this.viewportEl) {
      return null;
    }
    const rows = Array.from(this.viewportEl.querySelectorAll(".nkl-seq-row")) as HTMLElement[];
    if (rows.length === 0) {
      return null;
    }
    let chosenRow = rows[0]!;
    let bestDy = Number.POSITIVE_INFINITY;
    for (const rEl of rows) {
      const rect = rEl.getBoundingClientRect();
      if (clientY >= rect.top && clientY <= rect.bottom) {
        chosenRow = rEl;
        bestDy = 0;
        break;
      }
      const dy = clientY < rect.top ? rect.top - clientY : clientY - rect.bottom;
      if (dy < bestDy) {
        bestDy = dy;
        chosenRow = rEl;
      }
    }
    const rowStart = Number(chosenRow.dataset.rowStart ?? 0);
    const rowEnd = Number(chosenRow.dataset.rowEnd ?? rowStart);
    const rowLen = Math.max(1, rowEnd - rowStart);
    const fwdLine = chosenRow.querySelector(".nkl-seq-fwd") as HTMLElement | null;
    if (!fwdLine) {
      return null;
    }
    return this.resolveBpFromMouseEvent(
      { clientX } as MouseEvent,
      fwdLine,
      rowStart,
      rowLen,
    );
  }

  private updateVisibleSelectionInPlace(state = this.store.getState()): void {
    if (!this.viewportEl) {
      return;
    }
    const rec = this.store.getActiveConstruct();
    if (!rec) {
      return;
    }
    const pal = state.uiConfig.palettes ?? DEFAULT_SEQ_UI_CONFIG.palettes;
    const selectionBg = hexToRgbaString(pal.selection_fill_hex || "#0ea5e9", 0.28);
    const selSegments = state.selection
      ? intervalSegments(state.selection[0], state.selection[1], rec.current.length, rec.topology)
      : [];
    const motifMatches = this.getMotifMatchesForRecord(rec, state.motifQuery);
    const isCirc = rec.topology === "circular";

    this.viewportEl.querySelectorAll(".nkl-seq-row").forEach((node) => {
      const rowEl = node as HTMLElement;
      const rStart = Number(rowEl.dataset.rowStart ?? 0);
      const rEnd = Number(rowEl.dataset.rowEnd ?? 0);
      const seq = rowEl.dataset.rowSeq ?? "";
      const host = rowEl.querySelector(".nkl-seq-fwd-bases-host") as HTMLElement | null;
      if (!host || !seq) {
        return;
      }
      let rowSel: [number, number] | null = null;
      for (const [s, e] of selSegments) {
        if (e > rStart && s < rEnd) {
          rowSel = [Math.max(rStart, s), Math.min(rEnd, e)];
          break;
        }
      }
      const rowMotifs: SequenceRowMotifSpan[] = [];
      for (let i = 0; i < motifMatches.length; i += 1) {
        const m = motifMatches[i]!;
        const mSegs = intervalSegments(m.start, m.end, rec.current.length, isCirc ? "circular" : "linear");
        for (const [s, e] of mSegs) {
          if (e > rStart && s < rEnd) {
            const cStart = Math.max(rStart, s);
            const cEnd = Math.min(rEnd, e);
            rowMotifs.push({
              startBp: cStart,
              endBp: cEnd,
              colStart: cStart - rStart,
              colEnd: cEnd - rStart,
              strand: m.strand,
              active: i === this.motifIndex,
            });
          }
        }
      }
      host.innerHTML = renderHighlightedBases(seq, rStart, rowSel, rowMotifs, selectionBg);
    });
  }

  renderRows(): void {
    if (!this.scrollEl || !this.spacerEl || !this.viewportEl) {
      return;
    }

    const state = this.store.getState();
    const sv = state.uiConfig.sequence_view ?? DEFAULT_SEQ_UI_CONFIG.sequence_view;
    const pal = state.uiConfig.palettes ?? DEFAULT_SEQ_UI_CONFIG.palettes;
    const primersCfg = state.uiConfig.primers ?? DEFAULT_SEQ_UI_CONFIG.primers;
    const darkTheme = state.theme === "dark";
    const canvasBg = darkTheme ? "#0F172A" : "#FFFFFF";

    const fontSizePx = Math.max(10, sv.font_size_px ?? 13);
    const rowGapPx = Math.max(0, sv.row_gap_px ?? 6);
    const lineStepPx = Math.round(fontSizePx * 1.35);
    const showRuler = sv.show_ruler !== false;
    const selectionBg = hexToRgbaString(pal.selection_fill_hex || "#0ea5e9", 0.28);
    const enzymeColor = pal.enzyme_color || "#b91c1c";

    this.charsPerRow =
      state.basesPerRowMode === "auto_fit_10"
        ? state.autoFitBasesPerRow || 80
        : state.basesPerRow || sv.bases_per_row || this.charsPerRow;
    this.translationMode = normalizeTranslationMode(
      state.translationMode || sv.translation_mode || this.translationMode,
    );
    if (this.modeSelectEl && this.modeSelectEl.value !== this.translationMode) {
      this.modeSelectEl.value = this.translationMode;
    }
    if (this.colsSelectEl) {
      const autoOpt = this.colsSelectEl.querySelector('option[value="auto_fit_10"]') as HTMLOptionElement | null;
      if (autoOpt) {
        autoOpt.textContent = `Auto Fit (${this.charsPerRow} bp)`;
      }
      const desiredVal = state.basesPerRowMode === "auto_fit_10" ? "auto_fit_10" : String(this.charsPerRow);
      if (this.colsSelectEl.value !== desiredVal) {
        this.colsSelectEl.value = desiredVal;
      }
    }
    if (this.complementBtnEl) {
      if (state.showComplementStrand) {
        this.complementBtnEl.classList.add("is-active");
        this.complementBtnEl.classList.add("nkl-btn-primary");
      } else {
        this.complementBtnEl.classList.remove("is-active");
        this.complementBtnEl.classList.remove("nkl-btn-primary");
      }
      this.complementBtnEl.setAttribute("aria-pressed", state.showComplementStrand ? "true" : "false");
    }

    this.scrollEl.style.fontSize = `${fontSizePx}px`;

    const rec = this.store.getActiveConstruct();
    if (!rec) {
      if (this.motifNavWrapEl) {
        this.motifNavWrapEl.hidden = true;
      }
      this.rowOffsetsLayout = null;
      this.spacerEl.style.height = "120px";
      this.viewportEl.style.transform = "translateY(0px)";
      this.viewportEl.innerHTML =
        '<div class="nkl-empty">Open a construct or click "Load Demo Construct" to inspect sequence & translations.</div>';
      return;
    }

    const motifMatches = this.getMotifMatchesForRecord(rec, state.motifQuery);
    if (this.motifNavWrapEl && this.motifBadgeEl) {
      const hasQuery = state.motifQuery.trim().length > 0;
      this.motifNavWrapEl.hidden = !hasQuery;
      if (hasQuery) {
        this.motifBadgeEl.textContent =
          motifMatches.length > 0
            ? `${this.motifIndex + 1}/${motifMatches.length}`
            : "0 matches";
      }
    }

    const showEnzymes = state.layers.enzymes && sv.show_enzymes !== false && this.showCuts;
    const showFeatures = state.layers.features && sv.show_features !== false;
    const showPrimers = state.layers.primers && sv.show_primers !== false && primersCfg.show_on_sequence !== false;
    const hasPrimers = rec.current.primers.length > 0;
    const estFeatureLanes = showFeatures && rec.current.features.length > 0 ? 1 : 0;
    this.rowHeightPx = this.computeRowHeightPx(hasPrimers, estFeatureLanes, showRuler);

    const activeSpecs = getEffectiveEnzymeSpecs(state.enzymeCatalog, state.enzymePreset);
    let rawCuts = showEnzymes
      ? filterRestrictionCutsByPreset(scanRestrictionSitesClient(rec, activeSpecs), state.enzymePreset)
      : [];
    if (sv.enzyme_label_density === "unique_only") {
      rawCuts = rawCuts.filter((c) => c.is_unique);
    }

    const normMode = normalizeTranslationMode(this.translationMode);
    const frames = state.layers.translations ? this.getFramesForMode() : [];
    const showCdsTrack = state.layers.translations && normMode === "cds_only";
    const aaTrackCount = !state.layers.translations ? 0 : showCdsTrack ? 1 : frames.length;

    const layout = computeSequenceRowOffsets({
      totalLen: rec.current.length,
      charsPerRow: this.charsPerRow,
      features: rec.current.features,
      primers: rec.current.primers,
      cuts: rawCuts,
      topology: rec.topology,
      lineStepPx,
      rowGapPx,
      hasRuler: showRuler,
      showFeatures,
      showEnzymes,
      showPrimers,
      showComplementStrand: state.showComplementStrand,
      aaTrackCount,
      basePadPx: 24,
    });
    this.rowOffsetsLayout = layout;
    const totalRows = Math.ceil(rec.current.length / this.charsPerRow);
    this.spacerEl.style.height = `${layout.totalHeight}px`;

    const scrollTop = this.scrollEl.scrollTop;
    const viewHeight = this.scrollEl.clientHeight || 480;
    const startRow = Math.max(0, layout.findRowAtY(scrollTop) - 2);
    const endVisRow = Math.min(Math.max(0, totalRows - 1), layout.findRowAtY(scrollTop + viewHeight) + 2);
    const visibleCount = totalRows === 0 ? 0 : Math.max(1, endVisRow - startRow + 1);

    const colorMode = state.mapColorMode ?? "feature_type";
    const pedigreeEntry = state.pedigreeByConstruct[rec.id];
    const provenanceSpans =
      colorMode === "ancestor_origin"
        ? (pedigreeEntry?.provenanceSpans ??
          computeClientProvenanceSpans(rec, pal.ancestor_palette))
        : undefined;

    const win = buildSequenceRows(rec, startRow, visibleCount, this.charsPerRow, {
      translationMode: this.translationMode,
      selection: state.selection,
      cutSites: rawCuts,
      rowHeight: this.rowHeightPx,
      motifMatches,
      activeMotifIndex: this.motifIndex,
      selectedPrimers: state.selectedPrimers,
      showFeatures,
      showEnzymes,
      showPrimers,
      showTranslations: state.layers.translations,
      uiConfig: state.uiConfig,
      featureColors: pal.feature_colors,
      primerColors: {
        fwd: primersCfg.fwd_color,
        rev: primersCfg.rev_color,
        selected: primersCfg.selected_color,
      },
      colorMode,
      provenanceSpans,
      ancestorPalette: pal.ancestor_palette,
    });

    const startY = layout.offsets[win.startRow] ?? win.startRow * this.rowHeightPx;
    this.viewportEl.style.transform = `translateY(${startY}px)`;
    const frag = document.createDocumentFragment();
    const armedSet = new Set(state.armedDigestEnzymes.map((e) => e.toLowerCase()));

    for (const row of win.rows) {
      const rowHeight = layout.heights[row.row_index] ?? this.rowHeightPx;
      const rowEl = document.createElement("div");
      rowEl.className = "nkl-seq-row";
      rowEl.dataset.rowStart = String(row.start_bp);
      rowEl.dataset.rowEnd = String(row.end_bp);
      rowEl.dataset.rowSeq = row.forward_seq;
      rowEl.style.minHeight = `${Math.max(24, rowHeight - rowGapPx)}px`;
      rowEl.style.marginBottom = `${rowGapPx}px`;
      rowEl.style.fontSize = `${fontSizePx}px`;

      // Feature + enzyme + primer summary header strip
      const metaBar = document.createElement("div");
      metaBar.className = "nkl-seq-row-meta";
      const featTags = showFeatures
        ? row.feature_spans
            .slice(0, 4)
            .map((f) => {
              const paint = normalizeFeaturePaint(f.color, canvasBg, darkTheme, 0.92);
              return `<span class="nkl-seq-feat-pill" data-feature-id="${escapeHtml(f.feature_id)}" style="background:${paint.effectiveFill};border-color:${paint.borderColor};color:${paint.textColor};cursor:pointer">${escapeHtml(f.label)}</span>`;
            })
            .join("")
        : "";
      const maxCuts = sv.enzyme_label_density === "all" ? 12 : 4;
      const cutTags = showEnzymes
        ? row.cutMarkers
            .slice(0, maxCuts)
            .map((c) => {
              const isArmed = armedSet.has(c.enzyme.toLowerCase());
              const pillStyle = isArmed
                ? `border-color:${enzymeColor};background:${hexToRgbaString(enzymeColor, 0.14)};color:${enzymeColor};font-weight:700;cursor:pointer`
                : `border-color:${enzymeColor};color:${enzymeColor};cursor:pointer`;
              return `<span class="nkl-seq-cut-pill${isArmed ? " is-armed" : ""}" data-enzyme="${escapeHtml(c.enzyme)}" data-site-start="${c.siteStart}" data-site-end="${c.siteEnd}" data-cut-bp="${c.cutPos}" style="${pillStyle}" title="${escapeHtml(c.enzyme)} @ ${c.siteStart + 1}..${c.siteEnd} (${c.overhangType}) · Click to select motif & arm digest">${escapeHtml(c.enzyme)}:${c.cutPos + 1}</span>`;
            })
            .join("")
        : "";
      const coordHtml = showRuler
        ? `<span class="nkl-seq-coord">${row.start_bp + 1}..${row.end_bp}</span>`
        : "";
      metaBar.innerHTML = `${coordHtml}${featTags}${cutTags}`;
      metaBar.querySelectorAll(".nkl-seq-cut-pill").forEach((pill) => {
        pill.addEventListener("click", (ev) => {
          ev.stopPropagation();
          const el = pill as HTMLElement;
          const enzName = el.dataset.enzyme ?? "";
          const sStart = Number(el.dataset.siteStart ?? el.dataset.cutBp ?? row.start_bp);
          const sEnd = Number(el.dataset.siteEnd ?? sStart + 6);
          if (!enzName) return;
          if ((ev as MouseEvent).shiftKey) {
            this.store.extendSelectionTo([sStart, sEnd]);
          } else if (!(ev as MouseEvent).altKey) {
            this.store.setSelection([sStart, Math.max(sStart + 1, sEnd)], { recordSnapshot: true });
          }
          this.store.armDigestEnzyme(enzName, {
            additive: Boolean((ev as MouseEvent).ctrlKey || (ev as MouseEvent).metaKey),
          });
        });
      });
      metaBar.querySelectorAll(".nkl-seq-feat-pill").forEach((pill) => {
        pill.addEventListener("click", (ev) => {
          ev.stopPropagation();
          const fid = (pill as HTMLElement).dataset.featureId ?? "";
          const feat = rec.current.features.find((f) => f.id === fid);
          if (feat) {
            const mouseEv = ev as MouseEvent;
            if (mouseEv.shiftKey) {
              this.store.extendSelectionTo([feat.start, feat.end], { targetFeatureId: feat.id });
            } else {
              this.store.selectFeature(feat.id, {
                additive: mouseEv.ctrlKey || mouseEv.metaKey,
                selection: [feat.start, feat.end],
              });
            }
          }
        });
      });
      rowEl.appendChild(metaBar);

      // Base-aligned 10-bp ruler track
      if (showRuler) {
        const rulerLine = document.createElement("div");
        rulerLine.className = "nkl-seq-line nkl-seq-ruler-track";
        rulerLine.innerHTML = `<span class="nkl-seq-track-lbl">bp</span><span class="nkl-seq-bases">${renderRulerTrackText(row.start_bp, row.forward_seq.length)}</span>`;
        rowEl.appendChild(rulerLine);
      }

      // Base-aligned colored feature annotation lanes (packed up to 3 lanes)
      if (showFeatures && row.feature_spans.length > 0) {
        rowEl.appendChild(
          this.renderFeatureLanes(
            row.feature_spans,
            row.start_bp,
            row.forward_seq.length,
            state.selectedFeatures,
            canvasBg,
            darkTheme,
            rec,
          ),
        );
      }

      // Interactive base-aligned enzyme recognition & cleavage badge lane sits directly above 5' top DNA strand.

      // Base-aligned forward (+1) primers
      const fwdPrimers = row.primerSpans.filter((p) => p.strand === 1);
      if (showPrimers && fwdPrimers.length > 0) {
        rowEl.appendChild(this.renderPrimerTrackLine(fwdPrimers, row.forward_seq.length, 1, primersCfg, rec));
      }

      if (showEnzymes && row.cutMarkers.length > 0) {
        rowEl.appendChild(
          this.renderInteractiveEnzymeTrack(
            row.forward_seq,
            row.cutMarkers,
            armedSet,
            enzymeColor,
            rec,
            state.damDcmHostMode === "dam_plus",
          ),
        );
      }

      // DNA forward line (pointer-capture cross-row continuous drag without DOM wipe)
      const fwdLine = document.createElement("div");
      fwdLine.className = "nkl-seq-line nkl-seq-fwd";
      const lblEl = document.createElement("span");
      lblEl.className = "nkl-seq-track-lbl";
      lblEl.textContent = "5'";
      const fwdHost = document.createElement("span");
      fwdHost.className = "nkl-seq-fwd-bases-host";
      fwdHost.innerHTML = renderHighlightedBases(
        row.forward_seq,
        row.start_bp,
        row.selection_span,
        row.motifSpans,
        selectionBg,
      );
      fwdLine.append(lblEl, fwdHost);
      const startSequenceDrag = (ev: MouseEvent | PointerEvent): void => {
        if (ev.button !== 0) {
          return;
        }
        const bp = this.resolveBpFromMouseEvent(ev, fwdLine, row.start_bp, row.forward_seq.length);
        if (bp === null) {
          return;
        }
        if (ev.shiftKey) {
          this.store.extendSelectionTo([bp, bp + 1]);
          return;
        }
        this.isDraggingSelection = true;
        this.dragMode = "sequence";
        this.dragAnchorBp = bp;
        if ("pointerId" in ev && typeof ev.pointerId === "number" && this.scrollEl?.setPointerCapture) {
          try {
            this.scrollEl.setPointerCapture(ev.pointerId);
            this.activeDragPointerId = ev.pointerId;
          } catch {
            this.activeDragPointerId = null;
          }
        }
        this.store.setSelection([bp, bp + 1], { recordSnapshot: true });
      };
      if (typeof PointerEvent !== "undefined") {
        fwdLine.addEventListener("pointerdown", (ev) => startSequenceDrag(ev));
      } else {
        fwdLine.addEventListener("mousedown", (ev) => startSequenceDrag(ev));
      }
      rowEl.appendChild(fwdLine);

      // Complement line (ONLY rendered when state.showComplementStrand is true; default is false)
      if (state.showComplementStrand) {
        const compLine = document.createElement("div");
        compLine.className = "nkl-seq-line nkl-seq-comp";
        compLine.innerHTML = `<span class="nkl-seq-track-lbl">3'</span><span class="nkl-seq-bases">${escapeHtml(row.complement_seq)}</span>`;
        rowEl.appendChild(compLine);
      }

      // Base-aligned reverse (-1) primers
      const revPrimers = row.primerSpans.filter((p) => p.strand === -1);
      if (showPrimers && revPrimers.length > 0) {
        rowEl.appendChild(this.renderPrimerTrackLine(revPrimers, row.forward_seq.length, -1, primersCfg, rec));
      }

      // CDS-only translation track aligned under CDS bases
      if (showCdsTrack) {
        const cdsLine = document.createElement("div");
        cdsLine.className = "nkl-seq-line nkl-seq-aa is-cds";
        cdsLine.innerHTML = `<span class="nkl-seq-track-lbl">CDS</span><span class="nkl-seq-bases">${escapeHtml(row.cdsAaRow)}</span>`;
        rowEl.appendChild(cdsLine);
      }

      // 1/3/6-frame translation tracks
      for (const frame of frames) {
        const aaLine = document.createElement("div");
        aaLine.className = `nkl-seq-line nkl-seq-aa ${frame < 0 ? "is-rev" : "is-fwd"}`;
        const lbl = frame > 0 ? `+${frame}` : `${frame}`;
        aaLine.innerHTML = `<span class="nkl-seq-track-lbl">${lbl}</span><span class="nkl-seq-bases">${escapeHtml(row.aa_tracks[frame] ?? "")}</span>`;
        rowEl.appendChild(aaLine);
      }

      // Context menu (right-click) on sequence row
      rowEl.addEventListener("contextmenu", (ev) => {
        ev.preventDefault();
        const target = ev.target as HTMLElement | null;
        const primerEl = target?.closest?.("[data-primer-id]") as HTMLElement | null;
        const featEl = target?.closest?.("[data-feature-id]") as HTMLElement | null;
        const enzEl = target?.closest?.("[data-enzyme]") as HTMLElement | null;
        const bp =
          this.resolveBpFromMouseEvent(ev, fwdLine, row.start_bp, row.forward_seq.length) ??
          row.start_bp;
        const matchingFeat =
          featEl?.dataset.featureId ??
          row.feature_spans.find((f) => bp >= f.start_bp && bp < f.end_bp)?.feature_id ??
          null;
        const matchingPrimer =
          primerEl?.dataset.primerId ??
          row.primerSpans.find((p) => bp >= row.start_bp + p.colStart && bp < row.start_bp + p.colEnd)?.id ??
          null;
        const matchingEnzyme =
          enzEl?.dataset.enzyme ??
          row.cutMarkers.find((c) => bp >= c.siteStart && bp < c.siteEnd)?.enzyme ??
          row.cutMarkers.find((c) => Math.abs(c.cutPos - bp) <= 3)?.enzyme ??
          null;
        const targetKind = primerEl
          ? "primer"
          : enzEl
            ? "enzyme"
            : featEl
              ? "feature"
              : "sequence";

        this.store.openContextMenu({
          x: ev.clientX,
          y: ev.clientY,
          constructId: rec.id,
          bp,
          featureId: matchingFeat,
          primerId: matchingPrimer,
          enzyme: matchingEnzyme,
          targetKind,
        });
      });

      frag.appendChild(rowEl);
    }

    this.viewportEl.innerHTML = "";
    this.viewportEl.appendChild(frag);
  }

  private renderInteractiveEnzymeTrack(
    rowSeq: string,
    cuts: readonly SequenceRowCutMarker[],
    armedSet: Set<string>,
    enzymeColor: string,
    rec: SequenceRecordTS,
    enforceDamDcm = true,
  ): HTMLElement {
    const rowLen = rowSeq.length;
    const wrap = document.createElement("div");
    wrap.className = "nkl-seq-enzyme-lane-wrap";

    // 1. Dual-strand local stepped cleavage preview showing ONLY recognition sequence when armed/selected
    const armedMarkersInRow = cuts.filter((c) => armedSet.has(c.enzyme.toLowerCase()));
    if (armedMarkersInRow.length > 0) {
      const fullSeq = rec.current.seq.join("").toUpperCase();
      const seqLen = rec.current.length;
      const isCirc = rec.topology === "circular";
      const getBaseAt = (idx: number): string => {
        if (seqLen === 0) return "N";
        if (isCirc) return fullSeq[((idx % seqLen) + seqLen) % seqLen] || "N";
        if (idx < 0 || idx >= seqLen) return " ";
        return fullSeq[idx] || "N";
      };
      const prevLine = document.createElement("div");
      prevLine.className = "nkl-seq-line nkl-seq-enz-prev-line";
      const prevLbl = document.createElement("span");
      prevLbl.className = "nkl-seq-track-lbl";
      const cutPreviewEl = document.createElement("div");
      cutPreviewEl.className = "nkl-seq-enz-cut-preview";
      cutPreviewEl.dataset.testid = "enzyme-cut-preview";
      const previews: string[] = [];
      for (const c of armedMarkersInRow.slice(0, 3)) {
        // ONLY recognition sequence: strictly from c.siteStart to c.siteEnd (no flanking context)
        const winS = c.siteStart;
        const winE = c.siteEnd;
        const topParts: string[] = [];
        const botParts: string[] = [];
        for (let bp = winS; bp <= winE; bp++) {
          if (bp === c.cutTop) topParts.push('<span class="nkl-cut-glyph nkl-cut-top">▼</span>');
          if (bp === c.cutBottom) botParts.push('<span class="nkl-cut-glyph nkl-cut-bot">▲</span>');
          if (bp < winE) {
            const b = getBaseAt(bp);
            topParts.push(`<strong>${escapeHtml(b)}</strong>`);
            botParts.push(`<strong>${escapeHtml(complementSeq(b))}</strong>`);
          }
        }
        const ovLabel =
          c.overhangType === "blunt"
            ? "blunt"
            : `${c.overhangType === "5prime" ? "5'" : "3'"} sticky`;
        const mbBadge =
          enforceDamDcm && (c.damBlocked || c.dcmBlocked)
            ? ' <span class="nkl-enz-methyl-tag">Dam/Dcm blocked</span>'
            : "";
        previews.push(
          `<span class="nkl-cut-preview-card" data-enzyme="${escapeHtml(c.enzyme)}">` +
            `<span class="nkl-cut-preview-title">${escapeHtml(c.enzyme)} (${c.siteStart + 1}..${c.siteEnd} · ${ovLabel})${mbBadge}</span>` +
            `<code class="nkl-cut-preview-strands">` +
              `<span class="nkl-strand-line">5'-${topParts.join("")}-3'</span>` +
              `<span class="nkl-strand-line">3'-${botParts.join("")}-5'</span>` +
            `</code>` +
          `</span>`,
        );
      }
      cutPreviewEl.innerHTML = previews.join("");
      prevLine.append(prevLbl, cutPreviewEl);
      wrap.appendChild(prevLine);
    }

    // 2. The base-aligned enzyme track line
    const line = document.createElement("div");
    line.className = "nkl-seq-line nkl-seq-enzyme-lane";

    const lbl = document.createElement("span");
    lbl.className = "nkl-seq-track-lbl";
    lbl.textContent = "Enz";

    const basesWrap = document.createElement("span");
    basesWrap.className = "nkl-seq-bases nkl-seq-enzyme-bases";

    // Spacer guarantees basesWrap has identical monospace character metrics to 5' DNA line
    const spacer = document.createElement("span");
    spacer.className = "nkl-seq-bases-spacer";
    spacer.setAttribute("aria-hidden", "true");
    spacer.textContent = rowSeq;
    basesWrap.appendChild(spacer);

    // Top row: enzyme name badges positioned directly above where it cuts
    const denom = Math.max(1, rowLen);
    // Sort cuts by cut column to pack sub-lanes cleanly
    const sortedCuts = [...cuts].sort((a, b) => {
      const cutA = (a.topCol + a.bottomCol) * 0.5;
      const cutB = (b.topCol + b.bottomCol) * 0.5;
      return cutA - cutB || a.enzyme.localeCompare(b.enzyme);
    });
    const laneEnds: number[] = [];
    let maxLane = 0;

    for (const c of sortedCuts) {
      const cutCol = (c.topCol + c.bottomCol) * 0.5;
      const approxCols = Math.max(c.enzyme.length + 3, 6);
      const halfW = approxCols * 0.5;
      const startCol = cutCol - halfW;
      let subLane = 0;
      let placed = false;
      for (let l = 0; l < laneEnds.length; l++) {
        if (startCol >= laneEnds[l]!) {
          subLane = l;
          placed = true;
          break;
        }
      }
      if (!placed) {
        subLane = laneEnds.length;
      }
      laneEnds[subLane] = cutCol + halfW + 1;
      if (subLane > maxLane) maxLane = subLane;

      const isArmed = armedSet.has(c.enzyme.toLowerCase());
      const isMethylBlocked = enforceDamDcm && Boolean(c.damBlocked || c.dcmBlocked);
      const badge = document.createElement("button");
      badge.type = "button";
      badge.className = `nkl-seq-enz-badge${isArmed ? " is-armed" : ""}${isMethylBlocked ? " is-methyl-blocked" : ""}`;
      badge.dataset.enzyme = c.enzyme;
      badge.dataset.siteStart = String(c.siteStart);
      badge.dataset.siteEnd = String(c.siteEnd);
      badge.dataset.cutBp = String(c.cutPos);

      // Centered directly above where it cuts using percentage coordinates:
      const pct = (Math.max(0, Math.min(rowLen, cutCol)) / denom) * 100;
      badge.style.left = `${pct}%`;
      badge.style.top = `${subLane * 15}px`;
      badge.style.color = isArmed ? "#FFFFFF" : enzymeColor;
      badge.style.borderColor = enzymeColor;
      if (isArmed) {
        badge.style.background = enzymeColor;
      }
      const methylSup = isMethylBlocked
        ? '<sup class="nkl-enz-methyl" title="Blocked by Dam/Dcm methylation (switch to dam- host to digest)">M</sup>'
        : "";
      badge.innerHTML = `${escapeHtml(c.enzyme)}${c.isUnique ? "*" : ""}${methylSup}`;
      badge.title = `${c.enzyme} (${c.siteStart + 1}..${c.siteEnd}, ${c.overhangType}, cut ${c.cutPos + 1})${isMethylBlocked ? " [Dam/Dcm blocked]" : ""} · Click: select 1 · Ctrl+Click: multi-select`;
      badge.addEventListener("click", (ev) => {
        ev.stopPropagation();
        if (ev.shiftKey) {
          this.store.extendSelectionTo([c.siteStart, c.siteEnd]);
        } else {
          this.store.setSelection([c.siteStart, Math.max(c.siteStart + 1, c.siteEnd)], {
            recordSnapshot: true,
          });
        }
        this.store.armDigestEnzyme(c.enzyme, {
          additive: ev.ctrlKey || ev.metaKey,
        });
      });
      badge.addEventListener("contextmenu", (ev) => {
        ev.preventDefault();
        ev.stopPropagation();
        this.store.openContextMenu({
          x: ev.clientX,
          y: ev.clientY,
          constructId: rec.id,
          bp: c.siteStart,
          featureId: null,
          primerId: null,
          enzyme: c.enzyme,
          targetKind: "enzyme",
        });
      });
      basesWrap.appendChild(badge);
    }

    // 3. Crisp arrow cuts: top ▼ pointing down to 5' DNA, bottom ▲ for sticky ends, thin 1px connector
    const arrowTrackTop = (maxLane + 1) * 15 + 2;
    for (const c of cuts) {
      const topC = Math.max(0, Math.min(rowLen, c.topCol));
      const botC = Math.max(0, Math.min(rowLen, c.bottomCol));
      const isArmed = armedSet.has(c.enzyme.toLowerCase());
      const cutColor = isArmed ? "#dc2626" : enzymeColor;

      const topArrow = document.createElement("span");
      topArrow.className = "nkl-cut-tick-top";
      topArrow.style.left = `${(topC / denom) * 100}%`;
      topArrow.style.top = `${arrowTrackTop}px`;
      topArrow.style.color = cutColor;
      topArrow.textContent = "▼";
      basesWrap.appendChild(topArrow);

      if (topC !== botC) {
        // Sticky cut: bottom upward arrow ▲ and 1px overhang connector
        const minC = Math.min(topC, botC);
        const maxC = Math.max(topC, botC);
        const connector = document.createElement("span");
        connector.className = "nkl-cut-connector";
        connector.style.left = `${(minC / denom) * 100}%`;
        connector.style.width = `${((maxC - minC) / denom) * 100}%`;
        connector.style.top = `${arrowTrackTop + 5}px`;
        connector.style.background = cutColor;
        basesWrap.appendChild(connector);

        const botArrow = document.createElement("span");
        botArrow.className = "nkl-cut-tick-bot";
        botArrow.style.left = `${(botC / denom) * 100}%`;
        botArrow.style.top = `${arrowTrackTop + 2}px`;
        botArrow.style.color = cutColor;
        botArrow.textContent = "▲";
        basesWrap.appendChild(botArrow);
      }
    }

    basesWrap.style.height = `${arrowTrackTop + 14}px`;
    line.append(lbl, basesWrap);
    wrap.appendChild(line);
    return wrap;
  }

  private renderFeatureLanes(
    featureSpans: readonly LinearArrowFeatureTS[],
    rowStart: number,
    rowLen: number,
    selectedFeatures: readonly string[],
    canvasBg = "#FFFFFF",
    darkTheme = false,
    rec?: SequenceRecordTS | null,
  ): HTMLElement {
    const wrap = document.createElement("div");
    wrap.className = "nkl-seq-feature-lanes";

    const lanes = packFeatureLanes(featureSpans, rowStart, rowLen, 3);
    const selSet = new Set(selectedFeatures);
    const denom = Math.max(1, rowLen);

    for (let laneIdx = 0; laneIdx < lanes.length; laneIdx++) {
      const lane = lanes[laneIdx]!;
      const line = document.createElement("div");
      line.className = "nkl-seq-line nkl-seq-feature-line";

      const lbl = document.createElement("span");
      lbl.className = "nkl-seq-track-lbl";
      lbl.textContent = laneIdx === 0 ? "Feat" : "";

      const basesWrap = document.createElement("span");
      basesWrap.className = "nkl-seq-bases nkl-seq-feature-bases";
      const spacer = document.createElement("span");
      spacer.className = "nkl-seq-bases-spacer";
      spacer.setAttribute("aria-hidden", "true");
      spacer.textContent = " ".repeat(rowLen);
      basesWrap.appendChild(spacer);

      for (const feat of lane) {
        const cStart = Math.max(0, feat.start_bp - rowStart);
        const cEnd = Math.min(rowLen, feat.end_bp - rowStart);
        const spanLen = Math.max(1, cEnd - cStart);
        const isSelected = selSet.has(feat.feature_id);
        const paint = normalizeFeaturePaint(feat.color, canvasBg, darkTheme, isSelected ? 0.96 : 0.90);
        const btn = document.createElement("button");
        btn.type = "button";
        btn.className = `nkl-seq-feat-bar${isSelected ? " is-selected" : ""}`;
        btn.dataset.featureId = feat.feature_id;
        btn.style.left = `${(cStart / denom) * 100}%`;
        btn.style.width = `${(spanLen / denom) * 100}%`;
        btn.style.color = paint.textColor;
        btn.style.borderColor = paint.borderColor;
        btn.style.background = paint.effectiveFill;
        btn.title = `${feat.label} (${feat.feature_type}, ${feat.strand === -1 ? "-1" : "+1"}, ${feat.start_bp + 1}..${feat.end_bp})`;
        btn.textContent =
          feat.strand === -1
            ? `◀ ${feat.label}`
            : feat.strand === 1
              ? `${feat.label} ▶`
              : feat.label;

        const fullFeat = rec?.current.features.find((f) => f.id === feat.feature_id);
        const featRange: [number, number] = fullFeat ? [fullFeat.start, fullFeat.end] : [feat.start_bp, feat.end_bp];
        const onDown = (ev: MouseEvent | PointerEvent): void => {
          if (ev.button !== 0) {
            return;
          }
          ev.stopPropagation();
          if (ev.shiftKey) {
            this.store.extendSelectionTo(featRange, { targetFeatureId: feat.feature_id });
            return;
          }
          this.isDraggingSelection = true;
          this.dragMode = "feature";
          this.dragAnchorFeatureId = feat.feature_id;
          if ("pointerId" in ev && typeof ev.pointerId === "number" && this.scrollEl?.setPointerCapture) {
            try {
              this.scrollEl.setPointerCapture(ev.pointerId);
              this.activeDragPointerId = ev.pointerId;
            } catch {
              this.activeDragPointerId = null;
            }
          }
          this.store.selectFeature(feat.feature_id, {
            additive: ev.ctrlKey || ev.metaKey,
            selection: featRange,
          });
        };
        if (typeof PointerEvent !== "undefined") {
          btn.addEventListener("pointerdown", (ev) => onDown(ev));
        } else {
          btn.addEventListener("mousedown", (ev) => onDown(ev));
        }
        basesWrap.appendChild(btn);
      }

      line.append(lbl, basesWrap);
      wrap.appendChild(line);
    }

    return wrap;
  }

  private renderPrimerTrackLine(
    primers: readonly SequenceRowPrimerSpan[],
    rowLen: number,
    strand: 1 | -1,
    primersCfg: UiConfigBundleTS["primers"],
    rec?: SequenceRecordTS | null,
  ): HTMLElement {
    const line = document.createElement("div");
    line.className = `nkl-seq-line nkl-seq-primer-line ${strand === 1 ? "is-fwd" : "is-rev"}`;

    const lbl = document.createElement("span");
    lbl.className = "nkl-seq-track-lbl";
    lbl.textContent = strand === 1 ? "P+" : "P-";

    const basesWrap = document.createElement("span");
    basesWrap.className = "nkl-seq-bases nkl-seq-primer-bases";

    const sorted = [...primers].sort((a, b) => a.colStart - b.colStart);
    const chipColor = strand === 1 ? primersCfg.fwd_color : primersCfg.rev_color;
    let cursor = 0;
    for (const p of sorted) {
      if (p.colStart < cursor) {
        continue;
      }
      if (p.colStart > cursor) {
        basesWrap.appendChild(document.createTextNode(" ".repeat(p.colStart - cursor)));
      }
      const spanLen = Math.max(1, p.colEnd - p.colStart);
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = `nkl-seq-primer-chip ${strand === 1 ? "is-fwd" : "is-rev"}${p.selected ? " is-selected" : ""}`;
      btn.dataset.primerId = p.id;
      btn.dataset.strand = String(p.strand);
      btn.style.color = p.selected ? primersCfg.selected_color : chipColor;
      btn.style.borderColor = p.selected ? primersCfg.selected_color : chipColor;
      btn.title = `${p.name} (${p.strand === 1 ? "+1" : "-1"}, ${p.bindStartBp + 1}..${p.bindEndBp}${p.tailLen > 0 ? `, +${p.tailLen}nt 5' tail` : ""}${p.tm !== null ? `, Tm ${p.tm.toFixed(1)}°C` : ""})`;
      btn.textContent = primersCfg.show_labels !== false ? formatPrimerBarText(p, spanLen) : "─".repeat(spanLen);

      const startPrimerDrag = (ev: MouseEvent | PointerEvent): void => {
        if (ev.button !== 0) {
          return;
        }
        ev.stopPropagation();
        if (ev.shiftKey && rec) {
          const curPair = this.store.getState().selectedPrimers;
          const otherId = p.strand === 1 ? curPair.reverseId : curPair.forwardId;
          const other = otherId ? rec.current.primers.find((x) => x.id === otherId) : null;
          if (other && other.strand !== p.strand) {
            this.store.togglePrimerSelection(p.id, p.strand, { shiftExtend: true });
            return;
          }
          this.store.extendSelectionTo([p.bindStartBp, p.bindEndBp]);
          return;
        }
        this.isDraggingSelection = true;
        this.dragMode = "primer";
        this.dragAnchorPrimerId = p.id;
        if ("pointerId" in ev && typeof ev.pointerId === "number" && this.scrollEl?.setPointerCapture) {
          try {
            this.scrollEl.setPointerCapture(ev.pointerId);
            this.activeDragPointerId = ev.pointerId;
          } catch {
            this.activeDragPointerId = null;
          }
        }
        this.store.togglePrimerSelection(p.id, p.strand);
      };
      if (typeof PointerEvent !== "undefined") {
        btn.addEventListener("pointerdown", (ev) => startPrimerDrag(ev));
      } else {
        btn.addEventListener("mousedown", (ev) => startPrimerDrag(ev));
      }

      if (primersCfg.show_5prime_tails !== false && p.has5PrimeTail && p.is5PrimeEndInRow) {
        const tailFlag = document.createElement("span");
        tailFlag.className = `nkl-seq-primer-tail ${strand === 1 ? "is-left" : "is-right"}`;
        tailFlag.textContent = `5'+${p.tailLen}`;
        btn.appendChild(tailFlag);
      }

      basesWrap.appendChild(btn);
      cursor = p.colStart + spanLen;
    }
    if (cursor < rowLen) {
      basesWrap.appendChild(document.createTextNode(" ".repeat(rowLen - cursor)));
    }

    line.append(lbl, basesWrap);
    return line;
  }

  private resolveBpFromMouseEvent(
    ev: { clientX: number },
    lineEl: HTMLElement,
    rowStart: number,
    rowLen: number,
  ): number | null {
    const basesEl = (lineEl.querySelector(".nkl-seq-bases") ??
      lineEl.querySelector(".nkl-seq-fwd-bases-host")) as HTMLElement | null;
    if (!basesEl) {
      return null;
    }
    const rect = basesEl.getBoundingClientRect();
    if (rect.width <= 0) {
      return null;
    }
    const charW = rect.width / Math.max(1, rowLen);
    const col = Math.max(0, Math.min(rowLen - 1, Math.floor((ev.clientX - rect.left) / charW)));
    return rowStart + col;
  }

  destroy(): void {
    this.resizeObserver?.disconnect();
    this.resizeObserver = null;
    if (this.windowUpHandler && typeof window !== "undefined") {
      window.removeEventListener("mouseup", this.windowUpHandler);
      this.windowUpHandler = null;
    }
    this.traceViewer?.destroy();
    this.traceViewer = null;
    this.unsubscribe();
  }
}

function packFeatureLanes(
  spans: readonly LinearArrowFeatureTS[],
  rowStartBp: number,
  rowLen: number,
  maxLanes = 3,
): LinearArrowFeatureTS[][] {
  const sorted = [...spans].sort((a, b) => a.start_bp - b.start_bp || b.end_bp - a.end_bp);
  const lanes: LinearArrowFeatureTS[][] = [];
  const laneEnds: number[] = [];
  for (const span of sorted) {
    const cStart = Math.max(0, span.start_bp - rowStartBp);
    const cEnd = Math.min(rowLen, span.end_bp - rowStartBp);
    if (cEnd <= cStart) {
      continue;
    }
    let placed = false;
    for (let i = 0; i < lanes.length; i++) {
      if (cStart >= laneEnds[i]!) {
        lanes[i]!.push(span);
        laneEnds[i] = cEnd;
        placed = true;
        break;
      }
    }
    if (!placed && lanes.length < maxLanes) {
      lanes.push([span]);
      laneEnds.push(cEnd);
    }
  }
  return lanes;
}

function renderRulerTrackText(rowStartBp: number, rowLen: number): string {
  const chars = new Array<string>(rowLen).fill(" ");
  for (let col = 0; col < rowLen; col++) {
    const bp1 = rowStartBp + col + 1;
    if (col === 0 || bp1 % 10 === 0) {
      chars[col] = "|";
      const label = String(bp1);
      for (let k = 0; k < label.length && col + 1 + k < rowLen; k++) {
        if (chars[col + 1 + k] === " ") {
          chars[col + 1 + k] = label[k] ?? " ";
        }
      }
    }
  }
  return escapeHtml(chars.join(""));
}

function formatPrimerBarText(p: SequenceRowPrimerSpan, width: number): string {
  const arrow = p.strand === 1 ? (p.is3PrimeEndInRow ? "▶" : "═") : p.is3PrimeEndInRow ? "◀" : "═";
  if (width === 1) {
    return arrow;
  }
  const core = p.name.slice(0, Math.max(0, width - 2));
  const fillLen = Math.max(0, width - core.length - 1);
  if (p.strand === 1) {
    return core + "─".repeat(fillLen) + arrow;
  }
  return arrow + "─".repeat(fillLen) + core;
}

function renderCutMarkerTrack(rowLen: number, cuts: readonly SequenceRowCutMarker[]): string {
  const chars = new Array<string>(rowLen).fill(" ");
  for (const c of cuts) {
    const topC = Math.max(0, Math.min(rowLen - 1, c.topCol));
    const botC = Math.max(0, Math.min(rowLen - 1, c.bottomCol));
    if (topC === botC) {
      chars[topC] = "│";
    } else {
      const lo = Math.min(topC, botC);
      const hi = Math.max(topC, botC);
      chars[topC] = "▼";
      for (let k = lo + 1; k < hi; k++) {
        if (chars[k] === " ") {
          chars[k] = "─";
        }
      }
      chars[botC] = "▲";
    }
    const lblStart = Math.min(rowLen - c.enzyme.length, Math.max(0, c.col + 1));
    if (lblStart >= 0 && lblStart + c.enzyme.length <= rowLen) {
      let free = true;
      for (let k = 0; k < c.enzyme.length; k++) {
        if (chars[lblStart + k] !== " ") {
          free = false;
          break;
        }
      }
      if (free) {
        for (let k = 0; k < c.enzyme.length; k++) {
          chars[lblStart + k] = c.enzyme[k] ?? " ";
        }
      }
    }
  }
  return escapeHtml(chars.join(""));
}

function renderHighlightedBases(
  seq: string,
  rowStart: number,
  sel: [number, number] | null,
  motifs: readonly SequenceRowMotifSpan[],
  selectionBg = "rgba(14, 165, 233, 0.28)",
): string {
  const len = seq.length;
  if (!sel && motifs.length === 0) {
    return `<span class="nkl-seq-bases">${escapeHtml(seq)}</span>`;
  }
  const sIdx = sel ? Math.max(0, sel[0] - rowStart) : -1;
  const eIdx = sel ? Math.min(len, sel[1] - rowStart) : -1;
  const hasSel = sel !== null && eIdx > sIdx;
  const selStyle = ` style="background:${escapeHtml(selectionBg)}"`;

  if (motifs.length === 0 && hasSel) {
    const pre = escapeHtml(seq.slice(0, sIdx));
    const mid = escapeHtml(seq.slice(sIdx, eIdx));
    const post = escapeHtml(seq.slice(eIdx));
    return `<span class="nkl-seq-bases">${pre}<mark class="nkl-seq-sel"${selStyle}>${mid}</mark>${post}</span>`;
  }

  const motifMask = new Uint8Array(len);
  for (const m of motifs) {
    const flag = m.active ? 2 : 1;
    const lo = Math.max(0, m.colStart);
    const hi = Math.min(len, m.colEnd);
    for (let i = lo; i < hi; i++) {
      if (flag > motifMask[i]) {
        motifMask[i] = flag;
      }
    }
  }

  let out = '<span class="nkl-seq-bases">';
  let i = 0;
  while (i < len) {
    const inSel = hasSel && i >= sIdx && i < eIdx;
    const mFlag = motifMask[i];
    let j = i + 1;
    while (j < len) {
      const nextSel = hasSel && j >= sIdx && j < eIdx;
      if (nextSel !== inSel || motifMask[j] !== mFlag) {
        break;
      }
      j++;
    }
    const chunk = escapeHtml(seq.slice(i, j));
    if (inSel) {
      out += `<mark class="nkl-seq-sel${mFlag > 0 ? " is-motif" : ""}"${selStyle}>${chunk}</mark>`;
    } else if (mFlag === 2) {
      out += `<mark class="nkl-seq-motif is-active">${chunk}</mark>`;
    } else if (mFlag === 1) {
      out += `<mark class="nkl-seq-motif">${chunk}</mark>`;
    } else {
      out += chunk;
    }
    i = j;
  }
  out += "</span>";
  return out;
}

function escapeHtml(text: string): string {
  return text
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}
