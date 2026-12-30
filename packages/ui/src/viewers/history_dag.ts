// Interactive cloning History DAG, Subway Pedigree lineage, provenance spans, and wet-lab protocol exporter.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import {
  ATTRIBUTION,
  type CloningProtocolTS,
  type HistoryNodeTS,
  type PedigreeEdgeTS,
  type PedigreeGraphTS,
  type PedigreeNodeTS,
  type ProtocolStepTS,
  type ProvenanceSpanTS,
  type SequenceRecordTS,
} from "../generated/schemas.ts";
import type { DaemonClient } from "../api/client.ts";
import type { WorkbenchStore } from "../state/store.ts";

export const DEFAULT_PROVENANCE_PALETTE: readonly string[] = [
  "#2563eb",
  "#16a34a",
  "#d97706",
  "#7c3aed",
  "#0d9488",
  "#db2777",
  "#dc2626",
  "#0284c7",
];

export interface HistoryDagNodeLayout {
  op: string | null;
  label: string;
  tool: string;
  actor: "user" | "agent" | "pipeline";
  timestamp_utc: string | null;
  parents: string[];
  patchSummary: string;
  lane: number;
  depth: number;
  x: number;
  y: number;
  isRoot: boolean;
  isHead: boolean;
  onActiveBranch: boolean;
}

export interface HistoryDagEdgeLayout {
  fromOp: string | null;
  toOp: string;
  x1: number;
  y1: number;
  x2: number;
  y2: number;
  onActiveBranch: boolean;
}

export interface HistoryDagLayout {
  recordId: string;
  headOp: string | null;
  width: number;
  height: number;
  nodes: HistoryDagNodeLayout[];
  edges: HistoryDagEdgeLayout[];
}

export interface PedigreeSubwayNodeLayout {
  node: PedigreeNodeTS;
  column: number;
  row: number;
  x: number;
  y: number;
  width: number;
  height: number;
  color: string;
}

export interface PedigreeSubwayEdgeLayout {
  edge: PedigreeEdgeTS;
  x1: number;
  y1: number;
  x2: number;
  y2: number;
  color: string;
  dashed: boolean;
}

export interface PedigreeSubwayLayout {
  width: number;
  height: number;
  nodes: PedigreeSubwayNodeLayout[];
  edges: PedigreeSubwayEdgeLayout[];
}

const _COMP_MAP: Record<string, string> = {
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

function revCompDna(seq: string): string {
  let out = "";
  for (let i = seq.length - 1; i >= 0; i--) {
    const ch = seq[i] ?? "N";
    out += _COMP_MAP[ch] ?? ch;
  }
  return out;
}

const _PROVENANCE_CACHE = new WeakMap<
  SequenceRecordTS,
  Map<string, ProvenanceSpanTS[]>
>();

function findSubsequenceIntervals(
  targetSeq: string,
  ancSeq: string,
  topology: "linear" | "circular",
  minMatch: number,
): Array<[number, number]> {
  const tLen = targetSeq.length;
  const aLen = ancSeq.length;
  if (tLen === 0 || aLen < minMatch) {
    return [];
  }

  const k = Math.min(15, Math.max(4, minMatch));
  const kmerPositions = new Map<string, number[]>();
  for (let pos = 0; pos <= aLen - k; pos++) {
    const kmer = ancSeq.slice(pos, pos + k);
    let bucket = kmerPositions.get(kmer);
    if (!bucket) {
      bucket = [];
      kmerPositions.set(kmer, bucket);
    }
    bucket.push(pos);
  }

  const extendedTarget =
    topology === "circular"
      ? targetSeq + targetSeq.slice(0, Math.max(0, aLen - 1))
      : targetSeq;
  const rawSpans: Array<[number, number]> = [];
  const coveredPairs = new Set<string>();
  const tLimit = topology === "circular" ? tLen : tLen - k + 1;

  let i = 0;
  while (i < tLimit) {
    const seed = extendedTarget.slice(i, i + k);
    if (seed.length < k) {
      break;
    }
    const hits = kmerPositions.get(seed);
    if (!hits) {
      i++;
      continue;
    }

    let bestStart = -1;
    let bestEnd = -1;
    let bestLen = 0;
    for (let hIdx = 0; hIdx < hits.length; hIdx++) {
      const aPos = hits[hIdx];
      let left = 0;
      while (
        i - left > 0 &&
        aPos - left > 0 &&
        extendedTarget[i - left - 1] === ancSeq[aPos - left - 1]
      ) {
        left++;
      }
      let right = k;
      const maxR = Math.min(extendedTarget.length - i, aLen - aPos, tLen + left);
      while (
        right < maxR &&
        extendedTarget[i + right] === ancSeq[aPos + right]
      ) {
        right++;
      }
      const matchLen = right + left;
      if (matchLen >= minMatch && matchLen > bestLen) {
        bestLen = matchLen;
        bestStart = i - left;
        bestEnd = i + right;
      }
    }

    if (bestLen >= minMatch) {
      const sMod = bestStart % tLen;
      const eRaw = sMod + bestLen;
      if (eRaw <= tLen) {
        const key = `${sMod}:${eRaw}`;
        if (!coveredPairs.has(key)) {
          coveredPairs.add(key);
          rawSpans.push([sMod, eRaw]);
        }
      } else {
        const pairs: Array<[number, number]> = [
          [sMod, tLen],
          [0, Math.min(tLen, eRaw - tLen)],
        ];
        for (const p of pairs) {
          const key = `${p[0]}:${p[1]}`;
          if (p[1] > p[0] && !coveredPairs.has(key)) {
            coveredPairs.add(key);
            rawSpans.push(p);
          }
        }
      }
      i = Math.max(i + 1, bestEnd - k + 1);
    } else {
      i++;
    }
  }

  if (rawSpans.length === 0) {
    return [];
  }
  rawSpans.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
  const merged: Array<[number, number]> = [rawSpans[0]];
  for (let idx = 1; idx < rawSpans.length; idx++) {
    const [s, e] = rawSpans[idx];
    const last = merged[merged.length - 1];
    if (s <= last[1]) {
      last[1] = Math.max(last[1], e);
    } else {
      merged.push([s, e]);
    }
  }
  return merged;
}

function resolveSpanColor(
  sourceKey: string,
  label: string,
  palette: readonly string[],
  assigned: Map<string, string>,
): string {
  const colors = palette.length > 0 ? palette : DEFAULT_PROVENANCE_PALETTE;
  const key = `${sourceKey}:${label}`;
  const existing = assigned.get(key);
  if (existing) {
    return existing;
  }
  const color = colors[assigned.size % colors.length] ?? "#2563eb";
  assigned.set(key, color);
  return color;
}

type SpanCandidate = [
  number,
  number,
  string,
  string,
  "ancestor" | "insert" | "primer" | "edit",
];

function collectLigationSpans(
  record: SequenceRecordTS,
  seqLen: number,
): SpanCandidate[] {
  const history = record.history ?? [];
  for (let i = history.length - 1; i >= 0; i--) {
    const node = history[i];
    if (node.tool !== "ligation") {
      continue;
    }
    const rawFrags = node.params?.fragments;
    if (!Array.isArray(rawFrags)) {
      continue;
    }
    const parsed: Array<{ fid: string; flen: number }> = [];
    let total = 0;
    for (let idx = 0; idx < rawFrags.length; idx++) {
      const item = rawFrags[idx];
      if (!item || typeof item !== "object") {
        continue;
      }
      const obj = item as Record<string, unknown>;
      const fid = String(obj.id ?? `fragment_${idx + 1}`);
      const flen = Number(obj.length);
      if (Number.isInteger(flen) && flen > 0) {
        parsed.push({ fid, flen });
        total += flen;
      }
    }
    if (total === seqLen && parsed.length > 0) {
      const spans: SpanCandidate[] = [];
      let cursor = 0;
      for (const p of parsed) {
        spans.push([cursor, cursor + p.flen, p.fid, p.fid, "ancestor"]);
        cursor += p.flen;
      }
      return spans;
    }
  }
  return [];
}

function collectEditSpans(
  record: SequenceRecordTS,
  seqStr: string,
  seqLen: number,
): SpanCandidate[] {
  const spans: SpanCandidate[] = [];
  const history = record.history ?? [];
  for (const node of history) {
    if (node.tool !== "seq_edit" && node.tool !== "sdm") {
      continue;
    }
    const fwd = node.patch?.fwd ?? [];
    for (const op of fwd) {
      if (!op || typeof op !== "object") continue;
      if ("ins" in op && Array.isArray(op.ins) && op.ins.length === 2) {
        const pos = op.ins[0];
        const rawText = op.ins[1];
        const insSeq = String(rawText ?? "").replace(/\s+/g, "").toUpperCase();
        if (
          typeof pos === "number" &&
          Number.isInteger(pos) &&
          insSeq.length > 0 &&
          pos >= 0 &&
          pos <= seqLen - insSeq.length
        ) {
          if (seqStr.slice(pos, pos + insSeq.length) === insSeq) {
            spans.push([
              pos,
              pos + insSeq.length,
              node.op,
              `${node.tool}:${node.op} insert`,
              "insert",
            ]);
          }
        }
      } else if ("rep" in op && Array.isArray(op.rep) && op.rep.length === 3) {
        const start = op.rep[0];
        const rawText = op.rep[2];
        const repSeq = String(rawText ?? "").replace(/\s+/g, "").toUpperCase();
        if (
          typeof start === "number" &&
          Number.isInteger(start) &&
          repSeq.length > 0 &&
          start >= 0 &&
          start <= seqLen - repSeq.length
        ) {
          if (seqStr.slice(start, start + repSeq.length) === repSeq) {
            spans.push([
              start,
              start + repSeq.length,
              node.op,
              `${node.tool}:${node.op} edit`,
              "edit",
            ]);
          }
        }
      }
    }
  }
  return spans;
}

/**
 * Pure client-side provenance span calculator matching backend `compute_ancestor_provenance_spans`.
 * Maps `[0, length)` across `record` to source ancestors, inserts, primer tails, edits, and overlaps.
 */
export function computeClientProvenanceSpans(
  record: SequenceRecordTS,
  palette?: string[],
): ProvenanceSpanTS[] {
  const seqLen = record.current.length;
  if (seqLen <= 0) {
    return [];
  }

  const effectivePalette =
    palette && palette.length > 0 ? palette : [...DEFAULT_PROVENANCE_PALETTE];
  const cacheKey = `${record.current.sha256}:${record.topology}:${seqLen}:${(record.history ?? []).length}:${Object.keys(record.ancestors ?? {}).join(",")}:${effectivePalette.join(",")}`;
  let recCache = _PROVENANCE_CACHE.get(record);
  const cached = recCache?.get(cacheKey);
  if (cached) {
    return cached;
  }

  const assignedColors = new Map<string, string>();
  const selfLabel = record.name || record.id;
  const ancestors = record.ancestors ?? {};
  const history = record.history ?? [];
  const ancEntries = Object.entries(ancestors);

  if (ancEntries.length === 0 && history.length === 0) {
    const single: ProvenanceSpanTS[] = [
      {
        start: 0,
        end: seqLen,
        label: selfLabel,
        source_id: record.id,
        source_kind: "self",
        color: resolveSpanColor(record.id, selfLabel, effectivePalette, assignedColors),
        overlaps_with: [],
      },
    ];
    if (!recCache) {
      recCache = new Map();
      _PROVENANCE_CACHE.set(record, recCache);
    }
    recCache.set(cacheKey, single);
    return single;
  }

  const hits: SpanCandidate[] = [];
  const seqStr = (record.current.seq ?? []).join("").toUpperCase();
  const ligSpans = collectLigationSpans(record, seqLen);

  if (ligSpans.length > 0) {
    hits.push(...ligSpans);
  } else {
    for (const [ancKey, ancRef] of ancEntries) {
      if (!ancRef?.seq || ancRef.seq.length === 0) {
        continue;
      }
      const ancSeq = ancRef.seq.join("").toUpperCase();
      const minMatch = Math.min(18, Math.max(6, Math.floor(ancSeq.length / 2)));
      const candidates = [ancSeq];
      if (record.molecule === "DNA") {
        candidates.push(revCompDna(ancSeq));
      }
      const ancIntervals: Array<[number, number]> = [];
      for (const candSeq of candidates) {
        ancIntervals.push(
          ...findSubsequenceIntervals(seqStr, candSeq, record.topology, minMatch),
        );
      }
      if (ancIntervals.length > 0) {
        ancIntervals.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
        const merged: Array<[number, number]> = [ancIntervals[0]];
        for (let idx = 1; idx < ancIntervals.length; idx++) {
          const [s, e] = ancIntervals[idx];
          const last = merged[merged.length - 1];
          if (s <= last[1]) {
            last[1] = Math.max(last[1], e);
          } else {
            merged.push([s, e]);
          }
        }
        for (const [s, e] of merged) {
          hits.push([s, e, ancKey, ancRef.name || ancKey, "ancestor"]);
        }
      }
    }
  }

  // Fallback to feature source qualifiers when ancestor matching produced no hits
  if (hits.length === 0) {
    for (const feat of record.current.features ?? []) {
      const srcFrag = feat.qualifiers?.nkl_source_fragment;
      if (typeof srcFrag === "string" && srcFrag.trim()) {
        if (feat.start < feat.end) {
          hits.push([feat.start, feat.end, srcFrag, srcFrag, "ancestor"]);
        } else if (feat.start > feat.end) {
          hits.push([feat.start, seqLen, srcFrag, srcFrag, "ancestor"]);
          hits.push([0, feat.end, srcFrag, srcFrag, "ancestor"]);
        }
      }
    }
  }

  // Add PCR primer overhang tails when present
  const hasPcr = history.some((n) => n.tool === "pcr");
  if (hasPcr) {
    for (const primer of record.current.primers ?? []) {
      if ((primer.tail_len ?? 0) > 0) {
        let tS = 0;
        let tE = 0;
        if (primer.strand === 1) {
          tS = Math.max(0, primer.start);
          tE = Math.min(seqLen, primer.start + primer.tail_len);
        } else {
          tE = Math.min(seqLen, primer.end);
          tS = Math.max(0, tE - primer.tail_len);
        }
        if (tE > tS) {
          hits.push([tS, tE, primer.id, `primer:${primer.name}`, "primer"]);
        }
      }
    }
  }

  // Add explicit seq_edit / sdm insert/edit spans
  hits.push(...collectEditSpans(record, seqStr, seqLen));

  // Fallback ancestor if only history or ancestor refs without seq exist
  if (hits.length === 0) {
    if (ancEntries.length > 0) {
      const [firstKey, firstRef] = ancEntries[0];
      hits.push([0, seqLen, firstKey, firstRef.name || firstKey, "ancestor"]);
    } else {
      hits.push([0, seqLen, "__root__", selfLabel, "ancestor"]);
    }
  }

  const points = new Set<number>([0, seqLen]);
  for (const [s, e] of hits) {
    const sc = Math.max(0, Math.min(seqLen, s));
    const ec = Math.max(0, Math.min(seqLen, e));
    if (ec > sc) {
      points.add(sc);
      points.add(ec);
    }
  }

  const sortedPts = Array.from(points).sort((a, b) => a - b);
  const rawSegments: ProvenanceSpanTS[] = [];
  const fallbackId = history.length > 0 ? "__root__" : record.id;
  const fallbackLabel =
    (ancEntries.length > 0 && ligSpans.length === 0
      ? ancEntries[0][1].name
      : selfLabel) || selfLabel;

  for (let idx = 0; idx < sortedPts.length - 1; idx++) {
    const segS = sortedPts[idx];
    const segE = sortedPts[idx + 1];
    if (segE <= segS) continue;

    const covering = hits.filter((item) => item[0] <= segS && item[1] >= segE);
    const priorityEdits = covering.filter(
      (c) => c[4] === "primer" || c[4] === "insert" || c[4] === "edit",
    );
    const ancHits = covering.filter((c) => c[4] === "ancestor");

    let sid: string;
    let label: string;
    let skind: ProvenanceSpanTS["source_kind"];
    let overlaps: string[];

    if (priorityEdits.length > 0) {
      const chosen = priorityEdits[priorityEdits.length - 1];
      sid = chosen[2];
      label = chosen[3];
      skind = chosen[4];
      overlaps = ancHits.map((a) => a[3]);
    } else if (ancHits.length >= 2) {
      const uniqueNames: string[] = [];
      const uniqueIds: string[] = [];
      for (const a of ancHits) {
        if (!uniqueNames.includes(a[3])) uniqueNames.push(a[3]);
        if (!uniqueIds.includes(a[2])) uniqueIds.push(a[2]);
      }
      if (uniqueNames.length >= 2) {
        sid = uniqueIds.join("+");
        label = `${uniqueNames.join(" / ")} (overlap)`;
        skind = "overlap";
        overlaps = uniqueNames;
      } else {
        sid = uniqueIds[0];
        label = uniqueNames[0];
        skind = "ancestor";
        overlaps = [];
      }
    } else if (ancHits.length === 1) {
      sid = ancHits[0][2];
      label = ancHits[0][3];
      skind = "ancestor";
      overlaps = [];
    } else {
      sid = fallbackId;
      label = fallbackLabel;
      skind = "self";
      overlaps = [];
    }

    const color = resolveSpanColor(sid, label, effectivePalette, assignedColors);
    const prev = rawSegments[rawSegments.length - 1];
    if (
      prev &&
      prev.end === segS &&
      prev.source_id === sid &&
      prev.label === label &&
      prev.source_kind === skind &&
      prev.overlaps_with.length === overlaps.length &&
      prev.overlaps_with.every((v, k) => v === overlaps[k])
    ) {
      prev.end = segE;
    } else {
      rawSegments.push({
        start: segS,
        end: segE,
        label,
        source_id: sid,
        source_kind: skind,
        color,
        overlaps_with: overlaps,
      });
    }
  }

  if (!recCache) {
    recCache = new Map();
    _PROVENANCE_CACHE.set(record, recCache);
  }
  recCache.set(cacheKey, rawSegments);
  return rawSegments;
}

const _DISCARDED_PARAM_KEYS: readonly string[] = [
  "discarded_fragments",
  "discarded",
  "dropped_fragments",
  "excised_fragments",
  "unused_fragments",
  "unselected_fragments",
];

function extractDiscardedEntries(
  node: HistoryNodeTS,
): Array<{
  id: string;
  label: string;
  length: number | null;
  metadata: Record<string, unknown>;
}> {
  const entries: Array<{
    id: string;
    label: string;
    length: number | null;
    metadata: Record<string, unknown>;
  }> = [];
  const params = node.params ?? {};
  for (const key of _DISCARDED_PARAM_KEYS) {
    const raw = params[key];
    if (!raw) continue;
    const items = Array.isArray(raw) ? raw : [raw];
    for (let idx = 0; idx < items.length; idx++) {
      const item = items[idx];
      if (item && typeof item === "object" && !Array.isArray(item)) {
        const obj = item as Record<string, unknown>;
        const fragId = String(obj.id ?? obj.name ?? `${node.op}_discarded_${idx + 1}`);
        const label = String(obj.name ?? obj.label ?? fragId);
        const lenRaw = obj.length ?? obj.length_bp;
        const length = typeof lenRaw === "number" && Number.isInteger(lenRaw) ? lenRaw : null;
        entries.push({
          id: fragId,
          label,
          length,
          metadata: { ...obj },
        });
      } else {
        const text = String(item ?? "").trim();
        if (text) {
          entries.push({
            id: `${node.op}_discarded_${idx + 1}`,
            label: text,
            length: null,
            metadata: { source_key: key, value: text },
          });
        }
      }
    }
  }
  return entries;
}

/** Synthesize a `PedigreeGraphTS` from `record.ancestors` and `record.history` (offline fallback). */
export function buildClientPedigreeGraph(record: SequenceRecordTS): PedigreeGraphTS {
  const nodes: PedigreeNodeTS[] = [];
  const edges: PedigreeEdgeTS[] = [];
  const nodeIds = new Set<string>();

  const addNode = (node: PedigreeNodeTS): void => {
    if (!nodeIds.has(node.id)) {
      nodeIds.add(node.id);
      nodes.push(node);
    }
  };

  const ancestors = record.ancestors ?? {};
  const history = record.history ?? [];
  const ancEntries = Object.entries(ancestors);
  const needsRoot =
    ancEntries.length === 0 ||
    history.length === 0 ||
    history.some(
      (opNode) => !opNode.parents || opNode.parents.length === 0 || opNode.parents.includes("__root__"),
    );

  if (needsRoot) {
    addNode({
      id: "__root__",
      kind: "root",
      label: record.name || record.id,
      topology: record.topology,
      length: history.length === 0 ? record.current.length : null,
      params: {},
      metadata: {},
    });
  }

  for (const [ancKey, ancRef] of ancEntries) {
    addNode({
      id: ancKey,
      kind: "ancestor",
      label: ancRef.name || ancKey,
      topology: ancRef.topology,
      length: ancRef.length,
      params: {},
      metadata: { origin: ancRef.origin, has_seq: Boolean(ancRef.seq) },
    });
  }

  const opIds = new Set(history.map((n) => n.op));
  for (const opNode of history) {
    addNode({
      id: opNode.op,
      kind: "operation",
      label: `${opNode.op}: ${opNode.tool}`,
      tool: opNode.tool,
      actor: opNode.actor,
      op: opNode.op,
      params: { ...(opNode.params ?? {}) },
      metadata: { timestamp_utc: opNode.timestamp_utc ?? null },
    });

    const parents = opNode.parents && opNode.parents.length > 0 ? opNode.parents : ["__root__"];
    for (const parentId of parents) {
      let edgeKind: PedigreeEdgeTS["kind"];
      if (parentId === "__root__") {
        edgeKind = "root_to_op";
      } else if (parentId in ancestors) {
        edgeKind = "ancestor_to_op";
      } else if (opIds.has(parentId)) {
        edgeKind = "op_to_op";
      } else {
        addNode({
          id: parentId,
          kind: "ancestor",
          label: parentId,
          params: {},
          metadata: {},
        });
        edgeKind = "ancestor_to_op";
      }
      edges.push({
        source: parentId,
        target: opNode.op,
        kind: edgeKind,
        label: opNode.tool,
      });
    }

    const discarded = extractDiscardedEntries(opNode);
    for (let idx = 0; idx < discarded.length; idx++) {
      const disc = discarded[idx];
      const discId = `discarded:${opNode.op}:${idx + 1}`;
      addNode({
        id: discId,
        kind: "discarded_fragment",
        label: disc.label,
        length: disc.length,
        params: {},
        metadata: disc.metadata,
      });
      edges.push({
        source: opNode.op,
        target: discId,
        kind: "op_to_discarded",
        label: "discarded",
      });
    }
  }

  const productNodeId = `product:${record.id}`;
  addNode({
    id: productNodeId,
    kind: "product",
    label: record.name || record.id,
    topology: record.topology,
    length: record.current.length,
    op: record.head_op ?? null,
    params: {},
    metadata: { record_id: record.id, sha256: record.current.sha256 },
  });

  if (record.head_op && opIds.has(record.head_op)) {
    edges.push({
      source: record.head_op,
      target: productNodeId,
      kind: "op_to_product",
      label: "head",
    });
  } else if (history.length > 0) {
    edges.push({
      source: history[history.length - 1].op,
      target: productNodeId,
      kind: "op_to_product",
      label: "head",
    });
  } else {
    edges.push({
      source: "__root__",
      target: productNodeId,
      kind: "root_to_product",
      label: "active",
    });
  }

  return {
    record_id: record.id,
    record_name: record.name ?? null,
    head_op: record.head_op ?? null,
    nodes,
    edges,
  };
}

const _TOOL_COLORS: Record<string, string> = {
  pcr: "#0284c7",
  digest: "#dc2626",
  gibson: "#7c3aed",
  golden_gate: "#d97706",
  ligation: "#0d9488",
  seq_edit: "#2563eb",
  sdm: "#db2777",
};

/** Compute deterministic left-to-right Subway Pedigree layout for SVG rendering. */
export function buildPedigreeSubwayLayout(
  pedigree: PedigreeGraphTS,
  spans: readonly ProvenanceSpanTS[] = [],
): PedigreeSubwayLayout {
  const nodes = pedigree.nodes ?? [];
  const edges = pedigree.edges ?? [];

  const colorBySourceId = new Map<string, string>();
  for (const sp of spans) {
    if (!colorBySourceId.has(sp.source_id)) {
      colorBySourceId.set(sp.source_id, sp.color);
    }
  }

  const colMap = new Map<string, number>();
  for (const n of nodes) {
    if (n.kind === "root" || n.kind === "ancestor") {
      colMap.set(n.id, 0);
    }
  }

  // Longest-path topological column pass for operation/product/discarded nodes
  for (let pass = 0; pass < nodes.length + 2; pass++) {
    let changed = false;
    for (const e of edges) {
      const srcCol = colMap.get(e.source) ?? 0;
      const targetNode = nodes.find((n) => n.id === e.target);
      const minNext = targetNode?.kind === "discarded_fragment" ? srcCol : srcCol + 1;
      const prev = colMap.get(e.target) ?? 0;
      if (minNext > prev) {
        colMap.set(e.target, minNext);
        changed = true;
      }
    }
    if (!changed) break;
  }

  let maxOpCol = 0;
  for (const n of nodes) {
    if (n.kind !== "product" && n.kind !== "discarded_fragment") {
      maxOpCol = Math.max(maxOpCol, colMap.get(n.id) ?? 0);
    }
  }
  for (const n of nodes) {
    if (n.kind === "product") {
      colMap.set(n.id, Math.max(1, maxOpCol + 1));
    }
  }

  const colBuckets = new Map<number, PedigreeNodeTS[]>();
  for (const n of nodes) {
    const c = colMap.get(n.id) ?? 0;
    const list = colBuckets.get(c) ?? [];
    list.push(n);
    colBuckets.set(c, list);
  }

  const padX = 28;
  const padY = 28;
  const colGap = 196;
  const rowGap = 92;

  const laidOutNodes: PedigreeSubwayNodeLayout[] = [];
  const byId = new Map<string, PedigreeSubwayNodeLayout>();

  let maxCol = 0;
  let maxRows = 1;
  for (const [col, list] of colBuckets.entries()) {
    maxCol = Math.max(maxCol, col);
    maxRows = Math.max(maxRows, list.length);
  }

  for (const [col, list] of colBuckets.entries()) {
    list.sort((a, b) => {
      if (a.kind === "discarded_fragment" && b.kind !== "discarded_fragment") return 1;
      if (b.kind === "discarded_fragment" && a.kind !== "discarded_fragment") return -1;
      return a.id.localeCompare(b.id);
    });
    for (let row = 0; row < list.length; row++) {
      const n = list[row];
      const isDisc = n.kind === "discarded_fragment";
      const isProd = n.kind === "product";
      const isAnc = n.kind === "ancestor" || n.kind === "root";
      const w = isProd ? 132 : isAnc ? 136 : isDisc ? 132 : 148;
      const h = isProd ? 96 : isDisc ? 34 : isAnc ? 52 : 46;
      const x = padX + col * colGap;
      const y = padY + row * rowGap + (isProd ? 4 : 0);
      const color =
        colorBySourceId.get(n.id) ??
        (n.tool ? _TOOL_COLORS[n.tool] : undefined) ??
        (isProd ? "#0f172a" : isDisc ? "#94a3b8" : isAnc ? "#2563eb" : "#0284c7");

      const laid: PedigreeSubwayNodeLayout = {
        node: n,
        column: col,
        row,
        x,
        y,
        width: w,
        height: h,
        color,
      };
      laidOutNodes.push(laid);
      byId.set(n.id, laid);
    }
  }

  const laidOutEdges: PedigreeSubwayEdgeLayout[] = [];
  for (const e of edges) {
    const src = byId.get(e.source);
    const dst = byId.get(e.target);
    if (!src || !dst) continue;
    const sameCol = src.column === dst.column;
    const x1 = sameCol ? src.x + src.width * 0.5 : src.x + src.width;
    const y1 = sameCol ? src.y + src.height : src.y + src.height * 0.5;
    const x2 = sameCol ? dst.x + dst.width * 0.5 : dst.x;
    const y2 = sameCol ? dst.y : dst.y + dst.height * 0.5;
    laidOutEdges.push({
      edge: e,
      x1,
      y1,
      x2,
      y2,
      color: e.kind === "op_to_discarded" ? "#94a3b8" : src.color,
      dashed: e.kind === "op_to_discarded",
    });
  }

  return {
    width: Math.max(520, padX * 2 + maxCol * colGap + 170),
    height: Math.max(240, padY * 2 + maxRows * rowGap + 24),
    nodes: laidOutNodes,
    edges: laidOutEdges,
  };
}

/** Synthesize deterministic wet-lab cloning protocol + Markdown/HTML fallback when offline. */
export function buildClientCloningProtocol(
  record: SequenceRecordTS,
  spansInput?: ProvenanceSpanTS[],
): { protocol: CloningProtocolTS; markdown: string; html: string } {
  const spans = spansInput ?? computeClientProvenanceSpans(record);
  const history = record.history ?? [];
  const enzymeNames: string[] = [];
  for (const n of history) {
    const params = n.params ?? {};
    if (Array.isArray(params.enzymes)) {
      for (const e of params.enzymes) enzymeNames.push(String(e));
    }
    if (typeof params.enzyme === "string" && params.enzyme.trim()) {
      enzymeNames.push(params.enzyme.trim());
    }
  }
  const uniqueEnzymes = Array.from(new Set(enzymeNames.map((e) => e.trim()).filter(Boolean)));
  const enzymes: Record<string, unknown>[] = uniqueEnzymes.map((name) => ({
    name,
    site: "REBASE",
    overhang_type: "sticky/blunt",
    opt_temp_c: 37,
    heat_inactivation: "Per supplier",
  }));

  const primers: Record<string, unknown>[] = (record.current.primers ?? []).map((p) => ({
    id: p.id,
    name: p.name,
    sequence: (p.sequence || "").toUpperCase(),
    length_nt: (p.sequence || "").length,
    tm_c: typeof p.tm === "number" ? Number(p.tm.toFixed(2)) : null,
    tail_len: p.tail_len ?? 0,
    start: p.start,
    end: p.end,
    strand: p.strand,
  }));

  const colonyChecks: Record<string, unknown>[] = [];
  const fwdPrimers = (record.current.primers ?? []).filter((p) => p.strand === 1);
  const revPrimers = (record.current.primers ?? []).filter((p) => p.strand === -1);
  for (const fp of fwdPrimers) {
    for (const rp of revPrimers) {
      if (record.current.length <= 0) continue;
      if (record.topology === "linear" && rp.end <= fp.start) continue;
      const ampBp =
        record.topology === "circular"
          ? (((rp.end - fp.start - 1) % record.current.length) + record.current.length) %
              record.current.length +
            1
          : rp.end - fp.start;
      colonyChecks.push({
        pair_name: `${fp.name} + ${rp.name}`,
        fwd_primer: fp.name,
        rev_primer: rp.name,
        expected_amplicon_bp: ampBp,
        junction_covered: `[${fp.start}, ${rp.end})`,
      });
    }
  }
  if (colonyChecks.length === 0 && record.current.length > 0) {
    colonyChecks.push({
      pair_name: "Full-length / junction check",
      fwd_primer: primers[0]?.name ? String(primers[0].name) : "junction_fwd",
      rev_primer: primers[1]?.name ? String(primers[1].name) : "junction_rev",
      expected_amplicon_bp: record.current.length,
      junction_covered: `full construct (${record.topology})`,
    });
  }

  const steps: ProtocolStepTS[] =
    history.length > 0
      ? history.map((node, idx) => {
          const p = node.params ?? {};
          if (node.tool === "digest") {
            const enz = Array.isArray(p.enzymes) ? p.enzymes.join(" + ") : "restriction enzymes";
            return {
              step_number: idx + 1,
              op: node.op,
              tool: node.tool,
              title: `Restriction Digest (${enz})`,
              reaction_mix: [
                "1.0 ug construct DNA",
                "5.0 uL 10x Reaction Buffer",
                `1.0 uL each: ${enz}`,
                "Nuclease-free H2O to 50.0 uL",
              ],
              thermocycling_or_incubation: "Incubate 37°C for 30-60 min; heat-inactivate or gel-purify.",
              expected_products_bp: [record.current.length],
              notes: summarizePatch(node),
            };
          }
          if (node.tool === "pcr") {
            const amp = typeof p.amplicon_bp === "number" ? [p.amplicon_bp] : [];
            return {
              step_number: idx + 1,
              op: node.op,
              tool: node.tool,
              title: `PCR Amplification (${String(p.template_id ?? "template")})`,
              reaction_mix: [
                "1-10 ng template DNA",
                "25.0 uL 2x High-Fidelity PCR Master Mix",
                "2.5 uL 10 uM Forward primer",
                "2.5 uL 10 uM Reverse primer",
                "Nuclease-free H2O to 50.0 uL",
              ],
              thermocycling_or_incubation: "98°C 30s; 30x [98°C 10s, Ta 20s, 72°C 30s]; 72°C 2m.",
              expected_products_bp: amp,
              notes: summarizePatch(node),
            };
          }
          if (node.tool === "gibson") {
            return {
              step_number: idx + 1,
              op: node.op,
              tool: node.tool,
              title: "Isothermal Gibson / NEBuilder HiFi Assembly",
              reaction_mix: [
                "0.05 pmol vector backbone",
                "0.10-0.15 pmol insert fragment(s)",
                "10.0 uL 2x Gibson Assembly Master Mix",
                "Nuclease-free H2O to 20.0 uL",
              ],
              thermocycling_or_incubation: "50°C for 15-60 min; transform 2 uL into competent E. coli.",
              expected_products_bp: [record.current.length],
              notes: summarizePatch(node),
            };
          }
          if (node.tool === "golden_gate") {
            const enz = String(p.enzyme ?? "BsaI");
            return {
              step_number: idx + 1,
              op: node.op,
              tool: node.tool,
              title: `One-Pot Golden Gate Assembly (${enz})`,
              reaction_mix: [
                "75 ng backbone + equimolar donor parts",
                "2.0 uL 10x T4 DNA Ligase Buffer",
                `1.0 uL ${enz}`,
                "1.0 uL T4 DNA Ligase",
                "Nuclease-free H2O to 20.0 uL",
              ],
              thermocycling_or_incubation: "30x [37°C 5m, 16°C 5m]; 60°C 5m; transform into E. coli.",
              expected_products_bp: [record.current.length],
              notes: summarizePatch(node),
            };
          }
          return {
            step_number: idx + 1,
            op: node.op,
            tool: node.tool,
            title: `${node.tool} (${node.op})`,
            reaction_mix: [],
            thermocycling_or_incubation: "Verify construct sequence and junctions.",
            expected_products_bp: [record.current.length],
            notes: summarizePatch(node),
          };
        })
      : [
          {
            step_number: 1,
            op: "__root__",
            tool: "verification",
            title: `Construct Propagation & Colony Verification (${record.name || record.id})`,
            reaction_mix: [
              `1-10 ng ${record.name || record.id} DNA`,
              "Chemically competent E. coli or colony PCR master mix",
            ],
            thermocycling_or_incubation:
              "Verify construct identity by colony PCR or diagnostic digest and whole-plasmid sequencing.",
            expected_products_bp: [record.current.length],
            notes: `Topology=${record.topology}, length=${record.current.length} bp.`,
          },
        ];

  const name = record.name || record.id;
  const ancNames = Object.values(record.ancestors ?? {})
    .map((a) => a.name)
    .filter(Boolean);
  const ancPhrase = ancNames.length > 0 ? ` from parent constructs ${ancNames.join(", ")}` : "";
  const materials =
    `Construct \`${name}\` (${record.topology} ${record.molecule}, ${record.current.length} bp, ` +
    `SHA-256 \`${record.current.sha256.slice(0, 19)}...\`) was engineered${ancPhrase} across ${steps.length} documented workflow step(s). ` +
    `Assembled plasmids were transformed into chemically competent E. coli, screened by colony PCR/diagnostic digest, and sequence-verified.`;

  const protocol: CloningProtocolTS = {
    record_id: record.id,
    record_name: record.name ?? null,
    topology: record.topology,
    length_bp: record.current.length,
    sha256: record.current.sha256,
    steps,
    enzymes,
    primers,
    colony_pcr_checks: colonyChecks,
    materials_and_methods: materials,
    provenance_spans: spans,
    attribution: ATTRIBUTION,
  };

  const mdLines: string[] = [
    `# Cloning Protocol: ${name}`,
    "",
    ATTRIBUTION,
    "",
    `- **Construct ID:** \`${record.id}\``,
    `- **Topology:** \`${record.topology}\``,
    `- **Length:** \`${record.current.length}\` bp`,
    `- **SHA-256:** \`${record.current.sha256}\``,
    "",
    "## Materials & Methods — Plasmid Construction",
    "",
    materials,
    "",
    "## Wet-Lab Bench Reactions",
    "",
  ];
  for (const s of steps) {
    mdLines.push(`### Step ${s.step_number}: ${s.title} (\`${s.op}\` / \`${s.tool}\`)`, "");
    if (s.reaction_mix.length > 0) {
      mdLines.push("**Reaction Mix:**");
      for (const item of s.reaction_mix) mdLines.push(`- ${item}`);
      mdLines.push("");
    }
    if (s.thermocycling_or_incubation) {
      mdLines.push(`**Conditions:** ${s.thermocycling_or_incubation}`, "");
    }
    if (s.expected_products_bp.length > 0) {
      mdLines.push(`**Expected Product Size(s):** ${s.expected_products_bp.map((b) => `${b} bp`).join(", ")}`, "");
    }
  }
  const markdown = mdLines.join("\n");

  const html =
    `<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="utf-8" />\n` +
    `<title>Cloning Protocol — ${escapeHtml(name)}</title>\n` +
    `<style>body{font-family:system-ui,sans-serif;max-width:920px;margin:2rem auto;padding:0 1.5rem;line-height:1.55;color:#0f172a}` +
    `table{width:100%;border-collapse:collapse;margin:1rem 0}th,td{border:1px solid #cbd5e1;padding:.45rem .65rem;text-align:left}` +
    `th{background:#f8fafc}.step{border-left:3px solid #0284c7;padding-left:1rem;margin:1rem 0}</style>\n</head>\n<body>\n` +
    `<h1>Cloning Protocol: ${escapeHtml(name)}</h1>\n` +
    `<h2>Materials &amp; Methods</h2>\n<p>${escapeHtml(materials)}</p>\n` +
    `<h2>Wet-Lab Bench Reactions</h2>\n` +
    steps
      .map(
        (s) =>
          `<section class="step"><h3>Step ${s.step_number}: ${escapeHtml(s.title)}</h3>` +
          (s.reaction_mix.length > 0
            ? `<ul>${s.reaction_mix.map((m) => `<li>${escapeHtml(m)}</li>`).join("")}</ul>`
            : "") +
          `<p><strong>Conditions:</strong> ${escapeHtml(s.thermocycling_or_incubation)}</p></section>`,
      )
      .join("\n") +
    `\n<footer><p style="color:#64748b;font-size:0.85rem;margin-top:2rem;border-top:1px solid #cbd5e1;padding-top:0.75rem;">${escapeHtml(ATTRIBUTION)}</p></footer>\n</body>\n</html>\n`;

  return { protocol, markdown, html };
}

function summarizePatch(node: HistoryNodeTS): string {
  const fwd = node.patch?.fwd ?? [];
  if (fwd.length === 0) {
    return "no-op";
  }
  const parts: string[] = [];
  for (let i = 0; i < Math.min(3, fwd.length); i++) {
    const op = fwd[i];
    const key = Object.keys(op)[0] ?? "op";
    const val = op[key];
    if (key === "ins" && Array.isArray(val) && val.length >= 2) {
      parts.push(`+${String(val[1]).length}bp @${val[0]}`);
    } else if (key === "del" && Array.isArray(val) && val.length >= 2) {
      parts.push(`del[${val[0]}..${val[1]})`);
    } else if (key === "rep" && Array.isArray(val) && val.length >= 3) {
      parts.push(`rep[${val[0]}..${val[1]})`);
    } else if (key === "rot") {
      parts.push(`rot(${val})`);
    } else if (key === "feat_add" && typeof val === "object" && val !== null) {
      parts.push(`+feat:${String((val as Record<string, unknown>).id ?? "")}`);
    } else if (key === "feat_del") {
      parts.push(`-feat:${String(val)}`);
    } else {
      parts.push(key);
    }
  }
  if (fwd.length > 3) {
    parts.push(`+${fwd.length - 3} more`);
  }
  return parts.join(", ");
}

/** Compute deterministic branching DAG geometry for `record.history` + `__root__`. */
export function buildHistoryDagLayout(
  record: SequenceRecordTS,
  options: { nodeWidth?: number; rowGap?: number; laneGap?: number; padding?: number } = {},
): HistoryDagLayout {
  const pad = options.padding ?? 28;
  const rowGap = options.rowGap ?? 68;
  const laneGap = options.laneGap ?? 180;

  const byOp = new Map<string, HistoryNodeTS>();
  for (const node of record.history) {
    byOp.set(node.op, node);
  }

  const activeSet = new Set<string>();
  let cursor: string | null = record.head_op ?? null;
  const guard = new Set<string>();
  while (cursor && !guard.has(cursor)) {
    guard.add(cursor);
    activeSet.add(cursor);
    const n = byOp.get(cursor);
    cursor = n && n.parents.length > 0 ? n.parents[0] : null;
  }

  const depthMap = new Map<string, number>();
  const childrenCount = new Map<string, number>();
  const laneMap = new Map<string, number>();

  const nodes: HistoryDagNodeLayout[] = [
    {
      op: null,
      label: "__root__",
      tool: "initial",
      actor: "user",
      timestamp_utc: null,
      parents: [],
      patchSummary: `${record.current.length} bp initial ancestor`,
      lane: 0,
      depth: 0,
      x: pad,
      y: pad,
      isRoot: true,
      isHead: record.head_op === null || record.head_op === undefined,
      onActiveBranch: true,
    },
  ];

  let maxDepth = 0;
  let maxLane = 0;
  let nextBranchLane = 1;

  for (const h of record.history) {
    const primaryParent = h.parents[0] ?? "__root__";
    const parentDepth = primaryParent === "__root__" ? 0 : (depthMap.get(primaryParent) ?? 0);
    const depth = parentDepth + 1;
    depthMap.set(h.op, depth);
    if (depth > maxDepth) maxDepth = depth;

    const prevKids = childrenCount.get(primaryParent) ?? 0;
    childrenCount.set(primaryParent, prevKids + 1);
    const parentLane = primaryParent === "__root__" ? 0 : (laneMap.get(primaryParent) ?? 0);
    const lane = prevKids === 0 ? parentLane : nextBranchLane++;
    laneMap.set(h.op, lane);
    if (lane > maxLane) maxLane = lane;

    nodes.push({
      op: h.op,
      label: h.op,
      tool: h.tool,
      actor: h.actor,
      timestamp_utc: h.timestamp_utc ?? null,
      parents: h.parents,
      patchSummary: summarizePatch(h),
      lane,
      depth,
      x: pad + lane * laneGap,
      y: pad + depth * rowGap,
      isRoot: false,
      isHead: record.head_op === h.op,
      onActiveBranch: activeSet.has(h.op),
    });
  }

  const nodeLookup = new Map<string, HistoryDagNodeLayout>();
  for (const n of nodes) {
    nodeLookup.set(n.op ?? "__root__", n);
  }

  const edges: HistoryDagEdgeLayout[] = [];
  for (const h of record.history) {
    const target = nodeLookup.get(h.op);
    if (!target) continue;
    const parentKeys = h.parents.length > 0 ? h.parents : ["__root__"];
    for (const pKey of parentKeys) {
      const src = nodeLookup.get(pKey) ?? nodeLookup.get("__root__");
      if (!src) continue;
      edges.push({
        fromOp: src.op,
        toOp: h.op,
        x1: src.x + 12,
        y1: src.y + 18,
        x2: target.x + 12,
        y2: target.y + 18,
        onActiveBranch: target.onActiveBranch && src.onActiveBranch,
      });
    }
  }

  const width = Math.max(360, pad * 2 + (maxLane + 1) * laneGap + 180);
  const height = Math.max(220, pad * 2 + (maxDepth + 1) * rowGap + 20);

  return {
    recordId: record.id,
    headOp: record.head_op ?? null,
    width,
    height,
    nodes,
    edges,
  };
}

export interface HistoryNodeDiffSummary {
  baseOpId: string;
  compareOpId: string;
  lengthDeltaBp: number;
  addedFeatures: string[];
  removedFeatures: string[];
  addedPrimers: string[];
  removedPrimers: string[];
  opsBetween: HistoryNodeTS[];
}

function normalizeOpId(opId: string | null | undefined): string {
  const trimmed = typeof opId === "string" ? opId.trim() : "";
  return trimmed.length > 0 ? trimmed : "__root__";
}

function extractEntityId(val: unknown): string {
  if (typeof val === "object" && val !== null) {
    const rec = val as Record<string, unknown>;
    const candidate = rec.id ?? rec.label ?? rec.name;
    return candidate !== undefined && candidate !== null ? String(candidate) : "";
  }
  return val !== undefined && val !== null ? String(val) : "";
}

interface PatchStepDelta {
  lengthDeltaBp: number | null;
  featDelta: Map<string, number>;
  primerDelta: Map<string, number>;
}

function accumulateOpsDelta(ops: Record<string, unknown>[]): PatchStepDelta {
  let lengthDeltaBp: number | null = 0;
  const featDelta = new Map<string, number>();
  const primerDelta = new Map<string, number>();

  for (const op of ops) {
    if (!op || typeof op !== "object") continue;
    for (const key of Object.keys(op)) {
      const val = op[key];
      if (key === "ins" && Array.isArray(val) && val.length >= 2) {
        if (lengthDeltaBp !== null) {
          lengthDeltaBp += String(val[1] ?? "").length;
        }
      } else if (key === "del" && Array.isArray(val) && val.length >= 2) {
        const start = Number(val[0]);
        const end = Number(val[1]);
        if (Number.isFinite(start) && Number.isFinite(end) && end >= start) {
          if (lengthDeltaBp !== null) {
            lengthDeltaBp -= end - start;
          }
        } else {
          lengthDeltaBp = null;
        }
      } else if (key === "rep" && Array.isArray(val) && val.length >= 3) {
        const start = Number(val[0]);
        const end = Number(val[1]);
        const newSeqLen = String(val[2] ?? "").length;
        if (Number.isFinite(start) && Number.isFinite(end) && end >= start) {
          if (lengthDeltaBp !== null) {
            lengthDeltaBp += newSeqLen - (end - start);
          }
        } else {
          lengthDeltaBp = null;
        }
      } else if (key === "rot") {
        // Rotation preserves sequence length
      } else if (key === "feat_add") {
        const fid = extractEntityId(val);
        if (fid) featDelta.set(fid, (featDelta.get(fid) ?? 0) + 1);
      } else if (key === "feat_del") {
        const fid = extractEntityId(val);
        if (fid) featDelta.set(fid, (featDelta.get(fid) ?? 0) - 1);
      } else if (key === "primer_add") {
        const pid = extractEntityId(val);
        if (pid) primerDelta.set(pid, (primerDelta.get(pid) ?? 0) + 1);
      } else if (key === "primer_del") {
        const pid = extractEntityId(val);
        if (pid) primerDelta.set(pid, (primerDelta.get(pid) ?? 0) - 1);
      }
    }
  }

  return { lengthDeltaBp, featDelta, primerDelta };
}

function invertDelta(delta: PatchStepDelta): PatchStepDelta {
  const featDelta = new Map<string, number>();
  for (const [k, v] of delta.featDelta) {
    featDelta.set(k, -v);
  }
  const primerDelta = new Map<string, number>();
  for (const [k, v] of delta.primerDelta) {
    primerDelta.set(k, -v);
  }
  return {
    lengthDeltaBp: delta.lengthDeltaBp === null ? null : -delta.lengthDeltaBp,
    featDelta,
    primerDelta,
  };
}

function applyNodePatchDirection(node: HistoryNodeTS, direction: "fwd" | "rev"): PatchStepDelta {
  const fwd = Array.isArray(node.patch?.fwd) ? node.patch.fwd : [];
  const rev = Array.isArray(node.patch?.rev) ? node.patch.rev : [];
  const primaryOps = direction === "fwd" ? fwd : rev;
  const fallbackOps = direction === "fwd" ? rev : fwd;

  if (primaryOps.length > 0) {
    const primary = accumulateOpsDelta(primaryOps);
    if (primary.lengthDeltaBp !== null || fallbackOps.length === 0) {
      return primary;
    }
    const opp = accumulateOpsDelta(fallbackOps);
    return {
      lengthDeltaBp: opp.lengthDeltaBp === null ? null : -opp.lengthDeltaBp,
      featDelta: primary.featDelta,
      primerDelta: primary.primerDelta,
    };
  }

  if (fallbackOps.length > 0) {
    return invertDelta(accumulateOpsDelta(fallbackOps));
  }

  return {
    lengthDeltaBp: 0,
    featDelta: new Map<string, number>(),
    primerDelta: new Map<string, number>(),
  };
}

/**
 * Pure function inspecting `record.history` nodes & `patch.fwd`/`patch.rev`
 * to compute net length delta and feature/primer deltas between any two DAG nodes.
 */
export function computeHistoryNodeDiff(
  record: SequenceRecordTS,
  baseOpId: string,
  compareOpId: string,
): HistoryNodeDiffSummary {
  const normBase = normalizeOpId(baseOpId);
  const normCompare = normalizeOpId(compareOpId);

  const byOp = new Map<string, HistoryNodeTS>();
  for (const node of record.history) {
    byOp.set(node.op, node);
  }

  const lineageToRoot = (targetOp: string): string[] => {
    if (targetOp === "__root__" || !byOp.has(targetOp)) {
      return ["__root__"];
    }
    const revChain: string[] = [];
    const seen = new Set<string>();
    let cursor: string | null = targetOp;
    while (cursor && !seen.has(cursor)) {
      seen.add(cursor);
      const n = byOp.get(cursor);
      if (!n) break;
      revChain.push(n.op);
      cursor = n.parents.length > 0 ? n.parents[0] : null;
    }
    revChain.reverse();
    return ["__root__", ...revChain];
  };

  const pathA = lineageToRoot(normBase);
  const pathB = lineageToRoot(normCompare);

  let lcaIdx = 0;
  const maxPrefix = Math.min(pathA.length, pathB.length);
  while (lcaIdx + 1 < maxPrefix && pathA[lcaIdx + 1] === pathB[lcaIdx + 1]) {
    lcaIdx++;
  }

  let lengthDeltaBp = 0;
  const featNet = new Map<string, number>();
  const primerNet = new Map<string, number>();
  const opsBetween: HistoryNodeTS[] = [];

  const mergeStep = (step: PatchStepDelta): void => {
    if (step.lengthDeltaBp !== null) {
      lengthDeltaBp += step.lengthDeltaBp;
    }
    for (const [fid, d] of step.featDelta) {
      const next = (featNet.get(fid) ?? 0) + d;
      if (next === 0) featNet.delete(fid);
      else featNet.set(fid, next);
    }
    for (const [pid, d] of step.primerDelta) {
      const next = (primerNet.get(pid) ?? 0) + d;
      if (next === 0) primerNet.delete(pid);
      else primerNet.set(pid, next);
    }
  };

  for (let i = pathA.length - 1; i > lcaIdx; i--) {
    const node = byOp.get(pathA[i]);
    if (!node) continue;
    opsBetween.push(node);
    mergeStep(applyNodePatchDirection(node, "rev"));
  }

  for (let j = lcaIdx + 1; j < pathB.length; j++) {
    const node = byOp.get(pathB[j]);
    if (!node) continue;
    opsBetween.push(node);
    mergeStep(applyNodePatchDirection(node, "fwd"));
  }

  const addedFeatures: string[] = [];
  const removedFeatures: string[] = [];
  for (const [fid, net] of featNet) {
    if (net > 0) addedFeatures.push(fid);
    else if (net < 0) removedFeatures.push(fid);
  }

  const addedPrimers: string[] = [];
  const removedPrimers: string[] = [];
  for (const [pid, net] of primerNet) {
    if (net > 0) addedPrimers.push(pid);
    else if (net < 0) removedPrimers.push(pid);
  }

  return {
    baseOpId: normBase,
    compareOpId: normCompare,
    lengthDeltaBp,
    addedFeatures,
    removedFeatures,
    addedPrimers,
    removedPrimers,
    opsBetween,
  };
}

function copyText(text: string): void {
  if (typeof navigator !== "undefined" && navigator.clipboard?.writeText) {
    void navigator.clipboard.writeText(text).catch(() => {});
    return;
  }
  if (typeof document !== "undefined") {
    const ta = document.createElement("textarea");
    ta.value = text;
    ta.style.position = "fixed";
    ta.style.left = "-9999px";
    document.body?.appendChild(ta);
    ta.select();
    try {
      document.execCommand("copy");
    } catch {
      // Ignore unsupported environments
    }
    ta.remove();
  }
}

function downloadTextFile(filename: string, content: string, mimeType: string): void {
  if (typeof document === "undefined" || typeof URL === "undefined" || typeof Blob === "undefined") {
    return;
  }
  try {
    const blob = new Blob([content], { type: mimeType });
    const url = URL.createObjectURL(blob);
    const link = document.createElement("a");
    link.href = url;
    link.download = filename;
    link.style.display = "none";
    document.body?.appendChild(link);
    link.click();
    link.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  } catch {
    // Ignore headless environments lacking Blob URL support
  }
}

export class HistoryDagViewer {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private statusEl: HTMLElement;
  private dagModeBtn: HTMLButtonElement;
  private pedigreeModeBtn: HTMLButtonElement;
  private ancestorColorBtn: HTMLButtonElement;
  private protocolBtn: HTMLButtonElement;
  private diffControlsEl: HTMLElement;
  private bodyEl: HTMLElement;
  private diffCardEl: HTMLElement;
  private protocolDrawerEl: HTMLElement;
  private highlightedSourceId: string | null;
  private fetchedPedigreeKeys: Set<string>;
  private fetchedProtocolKeys: Set<string>;
  private unsubscribe: () => void;

  constructor(container: HTMLElement, store: WorkbenchStore, client: DaemonClient) {
    this.container = container;
    this.store = store;
    this.client = client;
    this.highlightedSourceId = null;
    this.fetchedPedigreeKeys = new Set();
    this.fetchedProtocolKeys = new Set();

    this.container.innerHTML = "";
    this.container.classList.add("nkl-history-viewer");
    this.container.style.position = "relative";

    const bar = document.createElement("div");
    bar.className = "nkl-subtoolbar";
    bar.style.flexWrap = "wrap";
    bar.style.gap = "6px";

    const title = document.createElement("span");
    title.className = "nkl-subtoolbar-title";
    title.textContent = "Cloning History & Pedigree";

    const modeGroup = document.createElement("div");
    modeGroup.className = "nkl-history-mode-toggle";
    modeGroup.style.display = "inline-flex";
    modeGroup.style.border = "1px solid var(--border)";
    modeGroup.style.borderRadius = "5px";
    modeGroup.style.overflow = "hidden";

    this.dagModeBtn = document.createElement("button");
    this.dagModeBtn.type = "button";
    this.dagModeBtn.className = "nkl-btn nkl-btn-sm";
    this.dagModeBtn.dataset.historyMode = "dag";
    this.dagModeBtn.textContent = "DAG";
    this.dagModeBtn.addEventListener("click", () => {
      this.store.setHistoryViewMode("dag");
    });

    this.pedigreeModeBtn = document.createElement("button");
    this.pedigreeModeBtn.type = "button";
    this.pedigreeModeBtn.className = "nkl-btn nkl-btn-sm";
    this.pedigreeModeBtn.dataset.historyMode = "pedigree";
    this.pedigreeModeBtn.textContent = "Pedigree";
    this.pedigreeModeBtn.addEventListener("click", () => {
      this.store.setHistoryViewMode("pedigree");
    });
    modeGroup.append(this.dagModeBtn, this.pedigreeModeBtn);

    this.ancestorColorBtn = document.createElement("button");
    this.ancestorColorBtn.type = "button";
    this.ancestorColorBtn.className = "nkl-btn nkl-btn-sm";
    this.ancestorColorBtn.dataset.historyAction = "toggle-ancestor-color";
    this.ancestorColorBtn.addEventListener("click", () => {
      const cur = this.store.getState().mapColorMode;
      this.store.setMapColorMode(cur === "ancestor_origin" ? "feature_type" : "ancestor_origin");
    });

    this.protocolBtn = document.createElement("button");
    this.protocolBtn.type = "button";
    this.protocolBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary";
    this.protocolBtn.dataset.historyAction = "open-protocol";
    this.protocolBtn.textContent = "Export Bench Protocol / Methods";
    this.protocolBtn.addEventListener("click", () => {
      this.store.setProtocolDrawerOpen(!this.store.getState().protocolDrawerOpen);
    });

    this.statusEl = document.createElement("span");
    this.statusEl.className = "nkl-inline-status";
    this.diffControlsEl = document.createElement("div");
    this.diffControlsEl.className = "nkl-dag-diff-controls";

    bar.append(
      title,
      modeGroup,
      this.ancestorColorBtn,
      this.protocolBtn,
      this.diffControlsEl,
      this.statusEl,
    );

    const workspace = document.createElement("div");
    workspace.className = "nkl-history-split";
    this.bodyEl = document.createElement("div");
    this.bodyEl.className = "nkl-history-body";
    this.diffCardEl = document.createElement("aside");
    this.diffCardEl.className = "nkl-dag-diff";
    workspace.append(this.bodyEl, this.diffCardEl);

    this.protocolDrawerEl = document.createElement("div");
    this.protocolDrawerEl.className = "nkl-protocol-drawer";
    this.protocolDrawerEl.hidden = true;

    this.container.append(bar, workspace, this.protocolDrawerEl);

    this.unsubscribe = this.store.subscribe(() => this.render());
    this.render();
  }

  private async checkout(targetOp: string | null): Promise<void> {
    const rec = this.store.getActiveConstruct();
    if (!rec) return;
    const t0 = performance.now();
    this.statusEl.textContent = `Checking out ${targetOp ?? "__root__"}...`;
    try {
      const res = await this.client.historyCheckout(rec, targetOp);
      const elapsed = performance.now() - t0;
      this.store.updateConstruct(res.record);
      this.statusEl.textContent = `Checked out ${res.record.head_op ?? "__root__"} in ${elapsed.toFixed(2)} ms`;
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.statusEl.textContent = `Checkout error: ${msg}`;
      this.store.pushError(msg);
    }
  }

  private async ensurePedigreeLoaded(rec: SequenceRecordTS): Promise<void> {
    const key = `${rec.id}:${rec.current.sha256}:${(rec.history ?? []).length}`;
    if (this.fetchedPedigreeKeys.has(key)) return;
    this.fetchedPedigreeKeys.add(key);
    try {
      const res = await this.client.getPedigree({ record: rec });
      if (res?.pedigree) {
        this.store.setPedigreeData(rec.id, {
          pedigree: res.pedigree,
          provenanceSpans: res.provenance_spans ?? computeClientProvenanceSpans(rec),
        });
      }
    } catch {
      // Offline / synthetic test fallback uses `buildClientPedigreeGraph` + `computeClientProvenanceSpans`
    }
  }

  private async ensureProtocolLoaded(rec: SequenceRecordTS, saveToWorkspace = true): Promise<void> {
    const key = `${rec.id}:${rec.current.sha256}:${(rec.history ?? []).length}`;
    if (!saveToWorkspace && this.fetchedProtocolKeys.has(key)) return;
    if (this.fetchedProtocolKeys.has(key) && this.store.getState().protocolByConstruct[rec.id]?.savedPath) return;
    this.fetchedProtocolKeys.add(key);
    try {
      const res = await this.client.getProtocol({
        record: rec,
        format: "md",
        save_to_workspace: saveToWorkspace,
      });
      if (res?.protocol) {
        let html = res.html ?? "";
        if (!html) {
          try {
            const htmlRes = await this.client.getProtocol({ record: rec, format: "html" });
            html = htmlRes.html ?? "";
          } catch {
            html = buildClientCloningProtocol(rec).html;
          }
        }
        this.store.setProtocolData(rec.id, {
          protocol: res.protocol,
          markdown: res.markdown ?? buildClientCloningProtocol(rec).markdown,
          html: html || buildClientCloningProtocol(rec).html,
          savedPath: res.saved_path ?? null,
        });
        if (res.saved_path) {
          void this.client
            .listWorkspaceFiles()
            .then((wf) => this.store.setWorkspaceMeta(wf.workspace_root, wf.files))
            .catch(() => {});
        }
      }
    } catch {
      const fallback = buildClientCloningProtocol(rec);
      this.store.setProtocolData(rec.id, fallback);
    }
  }

  private resolveValidOpId(rec: SequenceRecordTS, candidate: string | null): string | null {
    if (!candidate) return null;
    if (candidate === "__root__") return "__root__";
    for (const h of rec.history) {
      if (h.op === candidate) return candidate;
    }
    return null;
  }

  private renderDiffControls(rec: SequenceRecordTS, baseOp: string | null, compareOp: string | null): void {
    const options = [
      { value: "__root__", label: "__root__ (initial)" },
      ...rec.history.map((h) => ({
        value: h.op,
        label: `${h.op} (${h.tool})${rec.head_op === h.op ? " [HEAD]" : ""}`,
      })),
    ];

    const buildSelect = (role: "base" | "compare", labelText: string, selected: string | null): HTMLLabelElement => {
      const lbl = document.createElement("label");
      lbl.className = "nkl-dag-diff-select-lbl";
      lbl.textContent = `${labelText}: `;
      const sel = document.createElement("select");
      sel.className = "nkl-select nkl-select-sm";
      sel.dataset.diffSelect = role;

      const noneOpt = document.createElement("option");
      noneOpt.value = "";
      noneOpt.textContent = "(select)";
      sel.appendChild(noneOpt);

      for (const opt of options) {
        const el = document.createElement("option");
        el.value = opt.value;
        el.textContent = opt.label;
        if (selected === opt.value) el.selected = true;
        sel.appendChild(el);
      }

      sel.addEventListener("change", () => {
        const nextVal = sel.value ? sel.value : null;
        if (role === "base") {
          this.store.setHistoryDiff({ baseOpId: nextVal });
        } else {
          this.store.setHistoryDiff({ compareOpId: nextVal });
        }
      });
      lbl.appendChild(sel);
      return lbl;
    };

    this.diffControlsEl.innerHTML = "";
    const baseSel = buildSelect("base", "Base A", baseOp);
    const compareSel = buildSelect("compare", "Compare B", compareOp);

    const swapBtn = document.createElement("button");
    swapBtn.type = "button";
    swapBtn.className = "nkl-btn nkl-btn-sm";
    swapBtn.textContent = "Swap A↔B";
    swapBtn.disabled = !baseOp && !compareOp;
    swapBtn.addEventListener("click", () => {
      this.store.setHistoryDiff({ baseOpId: compareOp, compareOpId: baseOp });
    });

    const clearBtn = document.createElement("button");
    clearBtn.type = "button";
    clearBtn.className = "nkl-btn nkl-btn-sm";
    clearBtn.textContent = "Clear";
    clearBtn.disabled = !baseOp && !compareOp;
    clearBtn.addEventListener("click", () => {
      this.store.setHistoryDiff({ baseOpId: null, compareOpId: null });
    });

    this.diffControlsEl.append(baseSel, compareSel, swapBtn, clearBtn);
  }

  private renderDiffCard(
    rec: SequenceRecordTS,
    layout: HistoryDagLayout,
    baseOp: string | null,
    compareOp: string | null,
  ): void {
    const nodeByOp = new Map<string, HistoryDagNodeLayout>();
    for (const n of layout.nodes) {
      nodeByOp.set(n.op ?? "__root__", n);
    }

    const headOp = rec.head_op ?? "__root__";
    if (!baseOp && !compareOp) {
      const quickDisabled = rec.history.length === 0 ? " disabled" : "";
      this.diffCardEl.innerHTML =
        `<div class="nkl-dag-diff-empty">` +
        `<strong>Node Diff Inspector</strong>` +
        `<p>Pick <em>Base A</em> and <em>Compare B</em> (or click <strong>Set Base A</strong> / <strong>Compare B</strong> on any node) to inspect net sequence and annotation deltas.</p>` +
        `<button type="button" class="nkl-btn nkl-btn-sm" data-diff-quick="root-head"${quickDisabled}>Diff __root__ → HEAD</button>` +
        `</div>`;
      const quickBtn = this.diffCardEl.querySelector<HTMLButtonElement>('[data-diff-quick="root-head"]');
      quickBtn?.addEventListener("click", () => {
        this.store.setHistoryDiff({ baseOpId: "__root__", compareOpId: headOp });
      });
      return;
    }

    const effectiveBase = baseOp ?? "__root__";
    const effectiveCompare = compareOp ?? headOp;
    const diff = computeHistoryNodeDiff(rec, effectiveBase, effectiveCompare);
    const nodeA = nodeByOp.get(diff.baseOpId);
    const nodeB = nodeByOp.get(diff.compareOpId);

    const deltaSign = diff.lengthDeltaBp > 0 ? `+${diff.lengthDeltaBp}` : String(diff.lengthDeltaBp);
    const deltaClass = diff.lengthDeltaBp > 0 ? "is-pos" : diff.lengthDeltaBp < 0 ? "is-neg" : "is-zero";

    const renderChips = (items: string[], prefix: string, cls: string): string => {
      if (items.length === 0) return `<span class="nkl-dag-diff-none">None</span>`;
      return items
        .map((id) => `<span class="nkl-badge ${cls}">${escapeHtml(prefix + id)}</span>`)
        .join(" ");
    };

    const opBadgesHtml =
      diff.opsBetween.length > 0
        ? diff.opsBetween
            .map(
              (n) =>
                `<span class="nkl-badge nkl-dag-op-badge">${escapeHtml(n.op)} · ${escapeHtml(n.tool)}</span>`,
            )
            .join(" ")
        : `<span class="nkl-dag-diff-none">Identical node (0 ops)</span>`;

    this.diffCardEl.innerHTML =
      `<div class="nkl-dag-diff-hdr">` +
      `<span class="nkl-dag-diff-title">Diff: <code>${escapeHtml(diff.baseOpId)}</code> → <code>${escapeHtml(diff.compareOpId)}</code></span>` +
      `<span class="nkl-badge nkl-dag-delta ${deltaClass}">Length Δ: ${escapeHtml(deltaSign)} bp</span>` +
      `</div>` +
      `<div class="nkl-dag-diff-grid">` +
      `<div class="nkl-dag-diff-col">` +
      `<div class="nkl-dag-diff-col-hdr">Base A · <code>${escapeHtml(diff.baseOpId)}</code></div>` +
      `<div class="nkl-dag-diff-meta">${escapeHtml(nodeA?.tool ?? "unknown")} · ${escapeHtml(nodeA?.patchSummary ?? "")}</div>` +
      `<div class="nkl-dag-diff-row"><strong>Features −:</strong> ${renderChips(diff.removedFeatures, "-", "is-neg")}</div>` +
      `<div class="nkl-dag-diff-row"><strong>Primers −:</strong> ${renderChips(diff.removedPrimers, "-", "is-neg")}</div>` +
      `</div>` +
      `<div class="nkl-dag-diff-col">` +
      `<div class="nkl-dag-diff-col-hdr">Compare B · <code>${escapeHtml(diff.compareOpId)}</code></div>` +
      `<div class="nkl-dag-diff-meta">${escapeHtml(nodeB?.tool ?? "unknown")} · ${escapeHtml(nodeB?.patchSummary ?? "")}</div>` +
      `<div class="nkl-dag-diff-row"><strong>Features +:</strong> ${renderChips(diff.addedFeatures, "+", "is-pos")}</div>` +
      `<div class="nkl-dag-diff-row"><strong>Primers +:</strong> ${renderChips(diff.addedPrimers, "+", "is-pos")}</div>` +
      `</div>` +
      `</div>` +
      `<div class="nkl-dag-diff-ops">` +
      `<span class="nkl-dag-diff-ops-lbl">Ops Between (${diff.opsBetween.length}):</span> ${opBadgesHtml}` +
      `</div>`;
  }

  private renderPedigreeView(rec: SequenceRecordTS): void {
    this.diffControlsEl.innerHTML = "";
    void this.ensurePedigreeLoaded(rec);

    const state = this.store.getState();
    const cached = state.pedigreeByConstruct[rec.id];
    const palette = state.uiConfig.palettes.ancestor_palette;
    const pedigree = cached?.pedigree ?? buildClientPedigreeGraph(rec);
    const spans = cached?.provenanceSpans ?? computeClientProvenanceSpans(rec, palette);
    const layout = buildPedigreeSubwayLayout(pedigree, spans);
    const totalLen = Math.max(1, rec.current.length);

    const svgParts: string[] = [
      `<svg class="nkl-pedigree-svg" width="${layout.width}" height="${layout.height}" viewBox="0 0 ${layout.width} ${layout.height}" xmlns="http://www.w3.org/2000/svg">`,
    ];

    // Subway Bézier edges
    for (const edgeItem of layout.edges) {
      const mx = (edgeItem.x1 + edgeItem.x2) * 0.5;
      const my = (edgeItem.y1 + edgeItem.y2) * 0.5;
      const d =
        Math.abs(edgeItem.x2 - edgeItem.x1) < 4
          ? `M${edgeItem.x1},${edgeItem.y1} C${edgeItem.x1},${my} ${edgeItem.x2},${my} ${edgeItem.x2},${edgeItem.y2}`
          : `M${edgeItem.x1},${edgeItem.y1} C${mx},${edgeItem.y1} ${mx},${edgeItem.y2} ${edgeItem.x2},${edgeItem.y2}`;
      const dash = edgeItem.dashed ? ' stroke-dasharray="4 3"' : "";
      svgParts.push(
        `<path d="${d}" fill="none" stroke="${edgeItem.color}" stroke-width="${edgeItem.dashed ? 1.5 : 2.5}"${dash} opacity="0.88"/>`,
      );
    }

    // Subway station nodes
    for (const item of layout.nodes) {
      const n = item.node;
      const isHighlighted = this.highlightedSourceId !== null && this.highlightedSourceId === n.id;
      const sw = isHighlighted ? 3 : 1.8;
      const cx = item.x + item.width * 0.5;
      const cy = item.y + item.height * 0.5;

      if (n.kind === "product") {
        // Chimeric circular plasmid glyph showing provenance arcs
        const r = 28;
        const ringCy = item.y + 38;
        svgParts.push(
          `<g class="nkl-pedigree-node" data-node-id="${escapeHtml(n.id)}" data-node-kind="product" style="cursor:pointer">`,
          `<rect x="${item.x}" y="${item.y}" width="${item.width}" height="${item.height}" rx="10" fill="var(--surface, #ffffff)" stroke="${item.color}" stroke-width="${sw}"/>`,
          `<circle cx="${cx}" cy="${ringCy}" r="${r}" fill="none" stroke="#e2e8f0" stroke-width="7"/>`,
        );
        for (const sp of spans) {
          const spanLen = Math.max(1, sp.end - sp.start);
          if (spanLen >= totalLen - 1) {
            svgParts.push(
              `<circle cx="${cx}" cy="${ringCy}" r="${r}" fill="none" stroke="${sp.color}" stroke-width="7"/>`,
            );
          } else {
            const a1 = (sp.start / totalLen) * Math.PI * 2 - Math.PI / 2;
            const a2 = (sp.end / totalLen) * Math.PI * 2 - Math.PI / 2;
            const ax1 = cx + r * Math.cos(a1);
            const ay1 = ringCy + r * Math.sin(a1);
            const ax2 = cx + r * Math.cos(a2);
            const ay2 = ringCy + r * Math.sin(a2);
            const large = a2 - a1 > Math.PI ? 1 : 0;
            svgParts.push(
              `<path d="M${ax1.toFixed(1)},${ay1.toFixed(1)} A${r},${r} 0 ${large} 1 ${ax2.toFixed(1)},${ay2.toFixed(1)}" fill="none" stroke="${sp.color}" stroke-width="7"/>`,
            );
          }
        }
        svgParts.push(
          `<text x="${cx}" y="${ringCy + 3}" text-anchor="middle" font-size="9.5" font-weight="700" fill="var(--fg, #0f172a)">${escapeHtml((n.label || n.id).slice(0, 12))}</text>`,
          `<text x="${cx}" y="${item.y + item.height - 10}" text-anchor="middle" font-size="9" fill="var(--fg-muted, #475569)">${totalLen.toLocaleString()} bp · HEAD</text>`,
          `</g>`,
        );
      } else {
        const rx = n.kind === "operation" ? 16 : n.kind === "discarded_fragment" ? 8 : 10;
        const dash = n.kind === "discarded_fragment" ? ' stroke-dasharray="4 3"' : "";
        const subText =
          n.length != null
            ? `${n.length.toLocaleString()} bp${n.topology ? ` · ${n.topology}` : ""}`
            : n.tool || n.kind;
        svgParts.push(
          `<g class="nkl-pedigree-node" data-node-id="${escapeHtml(n.id)}" data-node-kind="${escapeHtml(n.kind)}"${n.op ? ` data-op="${escapeHtml(n.op)}"` : ""} style="cursor:pointer">`,
          `<rect x="${item.x}" y="${item.y}" width="${item.width}" height="${item.height}" rx="${rx}" fill="var(--surface, #ffffff)" stroke="${item.color}" stroke-width="${sw}"${dash}/>`,
          `<circle cx="${item.x + 12}" cy="${cy}" r="4.5" fill="${item.color}"/>`,
          `<text x="${item.x + 22}" y="${cy - 3}" font-size="10.5" font-weight="700" fill="var(--fg, #0f172a)">${escapeHtml(n.label.slice(0, 18))}</text>`,
          `<text x="${item.x + 22}" y="${cy + 11}" font-size="9" fill="var(--fg-muted, #475569)">${escapeHtml(subText.slice(0, 20))}</text>`,
          `</g>`,
        );
      }
    }
    svgParts.push("</svg>");

    // Chimerism horizontal bar
    const barSegments = spans
      .map((sp) => {
        const pct = Math.max(2, ((sp.end - sp.start) / totalLen) * 100);
        return (
          `<button type="button" class="nkl-pedigree-span-seg" data-span-source="${escapeHtml(sp.source_id)}" data-span-start="${sp.start}" data-span-end="${sp.end}" ` +
          `title="${escapeHtml(sp.label)} (${sp.start + 1}..${sp.end})" ` +
          `style="flex:${pct.toFixed(2)} 1 0;height:14px;border:none;cursor:pointer;background:${sp.color};opacity:${this.highlightedSourceId && this.highlightedSourceId !== sp.source_id ? "0.45" : "1"}"></button>`
        );
      })
      .join("");

    const wrap = document.createElement("div");
    wrap.className = "nkl-pedigree-canvas";
    wrap.style.display = "flex";
    wrap.style.flexDirection = "column";
    wrap.style.gap = "10px";
    wrap.innerHTML =
      `<div style="overflow:auto;border:1px solid var(--border);border-radius:6px;background:var(--bg);padding:6px">${svgParts.join("")}</div>` +
      `<div class="nkl-pedigree-chimerism" style="display:flex;flex-direction:column;gap:4px">` +
      `<div style="font-size:11px;font-weight:600;color:var(--fg-muted)">Construct Chimerism &amp; Provenance Spans (${spans.length})</div>` +
      `<div style="display:flex;gap:1px;border-radius:4px;overflow:hidden;border:1px solid var(--border)">${barSegments}</div>` +
      `</div>`;

    wrap.querySelectorAll("[data-node-id]").forEach((el) => {
      const nodeId = (el as HTMLElement).dataset.nodeId ?? "";
      const kind = (el as HTMLElement).dataset.nodeKind ?? "";
      const opId = (el as HTMLElement).dataset.op ?? null;
      el.addEventListener("mouseenter", () => {
        this.highlightedSourceId = nodeId;
        this.statusEl.textContent = `Pedigree ${kind}: ${nodeId}`;
      });
      el.addEventListener("click", () => {
        this.highlightedSourceId = nodeId;
        if (kind === "operation" && opId) {
          void this.checkout(opId);
          return;
        }
        const matchSpan = spans.find((s) => s.source_id === nodeId);
        if (matchSpan) {
          this.store.setSelection([matchSpan.start, matchSpan.end], { recordSnapshot: true });
          this.statusEl.textContent = `Selected provenance span ${matchSpan.label} [${matchSpan.start + 1}..${matchSpan.end}]`;
        }
      });
      el.addEventListener("contextmenu", (ev) => {
        if (!opId) return;
        ev.preventDefault();
        const me = ev as MouseEvent;
        this.store.openContextMenu({
          x: me.clientX,
          y: me.clientY,
          constructId: rec.id,
          bp: null,
          featureId: null,
          primerId: null,
          enzyme: null,
          targetKind: "history_node",
          historyOpId: opId,
        });
      });
    });

    wrap.querySelectorAll("[data-span-start]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const el = btn as HTMLElement;
        const s = Number(el.dataset.spanStart ?? "0");
        const e = Number(el.dataset.spanEnd ?? "0");
        this.highlightedSourceId = el.dataset.spanSource ?? null;
        if (e > s) {
          this.store.setSelection([s, e], { recordSnapshot: true });
        }
        this.render();
      });
    });

    this.bodyEl.innerHTML = "";
    this.bodyEl.appendChild(wrap);

    // Provenance spans inspector inside right aside
    const spanRows = spans
      .map((sp) => {
        const len = sp.end - sp.start;
        const pct = ((len / totalLen) * 100).toFixed(1);
        const activeStyle =
          this.highlightedSourceId === sp.source_id
            ? "background:color-mix(in srgb, var(--accent) 12%, var(--surface));border-color:var(--accent);"
            : "";
        return (
          `<button type="button" class="nkl-provenance-span-item" data-span-source="${escapeHtml(sp.source_id)}" data-span-start="${sp.start}" data-span-end="${sp.end}" ` +
          `style="display:flex;align-items:center;justify-content:space-between;gap:8px;width:100%;padding:6px 8px;border-radius:5px;border:1px solid var(--border);background:var(--surface);color:var(--fg);cursor:pointer;text-align:left;${activeStyle}">` +
          `<span style="display:flex;align-items:center;gap:6px"><span style="width:10px;height:10px;border-radius:3px;background:${sp.color};flex-shrink:0"></span>` +
          `<strong>${escapeHtml(sp.label)}</strong> <small class="nkl-badge">${escapeHtml(sp.source_kind)}</small></span>` +
          `<span style="font-family:var(--mono);font-size:11px;color:var(--fg-muted)">${sp.start + 1}..${sp.end} (${pct}%)</span>` +
          `</button>`
        );
      })
      .join("");

    this.diffCardEl.innerHTML =
      `<div class="nkl-dag-diff-hdr"><span class="nkl-dag-diff-title">Provenance Spans (${spans.length})</span>` +
      `<span class="nkl-badge">${pedigree.nodes.length} nodes · ${pedigree.edges.length} edges</span></div>` +
      `<div style="display:flex;flex-direction:column;gap:5px;margin-top:8px">${spanRows}</div>`;

    this.diffCardEl.querySelectorAll("[data-span-start]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const el = btn as HTMLElement;
        const s = Number(el.dataset.spanStart ?? "0");
        const e = Number(el.dataset.spanEnd ?? "0");
        this.highlightedSourceId = el.dataset.spanSource ?? null;
        if (e > s) {
          this.store.setSelection([s, e], { recordSnapshot: true });
          this.statusEl.textContent = `Highlighted provenance [${s + 1}..${e}]`;
        }
        this.render();
      });
    });
  }

  private renderProtocolDrawer(rec: SequenceRecordTS): void {
    const state = this.store.getState();
    if (!state.protocolDrawerOpen) {
      this.protocolDrawerEl.hidden = true;
      this.protocolDrawerEl.innerHTML = "";
      return;
    }

    void this.ensureProtocolLoaded(rec);
    const cached = state.protocolByConstruct[rec.id];
    const data = cached ?? buildClientCloningProtocol(rec);
    const savedPath = cached?.savedPath ?? null;
    const proto = data.protocol;
    const baseName = (proto.record_name || proto.record_id).replace(/[^A-Za-z0-9_.-]+/g, "_");

    this.protocolDrawerEl.hidden = false;
    this.protocolDrawerEl.style.position = "absolute";
    this.protocolDrawerEl.style.inset = "12px";
    this.protocolDrawerEl.style.zIndex = "30";
    this.protocolDrawerEl.style.background = "var(--surface)";
    this.protocolDrawerEl.style.border = "1px solid var(--border)";
    this.protocolDrawerEl.style.borderRadius = "8px";
    this.protocolDrawerEl.style.boxShadow = "0 16px 40px rgba(15,23,42,0.28)";
    this.protocolDrawerEl.style.display = "flex";
    this.protocolDrawerEl.style.flexDirection = "column";
    this.protocolDrawerEl.style.minHeight = "0";
    this.protocolDrawerEl.style.overflow = "hidden";

    const stepsHtml = proto.steps
      .map(
        (s) =>
          `<div style="border-left:3px solid var(--accent);padding:6px 10px;background:var(--bg);border-radius:4px;margin-bottom:8px">` +
          `<div><strong>Step ${s.step_number}: ${escapeHtml(s.title)}</strong> <span class="nkl-badge">${escapeHtml(s.op)}</span> <span class="nkl-badge">${escapeHtml(s.tool)}</span></div>` +
          (s.reaction_mix.length > 0
            ? `<ul style="margin:4px 0 4px 18px;font-size:12px">${s.reaction_mix.map((m) => `<li>${escapeHtml(m)}</li>`).join("")}</ul>`
            : "") +
          (s.thermocycling_or_incubation
            ? `<div style="font-size:12px"><strong>Conditions:</strong> ${escapeHtml(s.thermocycling_or_incubation)}</div>`
            : "") +
          (s.expected_products_bp.length > 0
            ? `<div style="font-size:12px"><strong>Expected Sizes:</strong> ${s.expected_products_bp.map((b) => `${b} bp`).join(", ")}</div>`
            : "") +
          `</div>`,
      )
      .join("");

    const enzRows = proto.enzymes
      .map(
        (e) =>
          `<tr><td><code>${escapeHtml(String(e.name ?? ""))}</code></td><td><code>${escapeHtml(String(e.site ?? "REBASE"))}</code></td><td>${escapeHtml(String(e.overhang_type ?? "—"))}</td><td>${escapeHtml(String(e.opt_temp_c ?? 37))}°C</td><td>${escapeHtml(String(e.heat_inactivation ?? "Per supplier"))}</td></tr>`,
      )
      .join("");

    const primerRows = proto.primers
      .map((p) => {
        const tm = typeof p.tm_c === "number" ? `${p.tm_c.toFixed(1)}°C` : "—";
        return `<tr><td><code>${escapeHtml(String(p.name ?? ""))}</code></td><td><code>${escapeHtml(String(p.sequence ?? ""))}</code></td><td>${escapeHtml(String(p.length_nt ?? ""))}</td><td>${tm}</td><td>${escapeHtml(String(p.tail_len ?? 0))}</td><td>${escapeHtml(String(p.strand ?? ""))}</td></tr>`;
      })
      .join("");

    const checkRows = proto.colony_pcr_checks
      .map(
        (c) =>
          `<tr><td>${escapeHtml(String(c.pair_name ?? ""))}</td><td><code>${escapeHtml(String(c.fwd_primer ?? ""))}</code></td><td><code>${escapeHtml(String(c.rev_primer ?? ""))}</code></td><td>${escapeHtml(String(c.expected_amplicon_bp ?? ""))} bp</td><td>${escapeHtml(String(c.junction_covered ?? ""))}</td></tr>`,
      )
      .join("");

    this.protocolDrawerEl.innerHTML =
      `<div style="display:flex;align-items:center;justify-content:space-between;gap:8px;padding:10px 12px;border-bottom:1px solid var(--border);background:var(--surface-alt)">` +
      `<div><strong>Bench Cloning Protocol &amp; Methods · ${escapeHtml(proto.record_name || proto.record_id)}</strong> ` +
      `<span class="nkl-badge">${proto.length_bp.toLocaleString()} bp · ${escapeHtml(proto.topology)}</span></div>` +
      `<div style="display:flex;align-items:center;gap:6px;flex-wrap:wrap">` +
      `<button type="button" class="nkl-btn nkl-btn-sm nkl-btn-primary" data-protocol-action="save-workspace">Save Protocol (.md)</button>` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-protocol-action="copy-md">Copy Markdown</button>` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-protocol-action="download-md">Download .md</button>` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-protocol-action="download-html">Download .html</button>` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-protocol-action="download-json">Download .json</button>` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-protocol-action="close">× Close</button>` +
      `</div></div>` +
      (savedPath
        ? `<div class="nkl-protocol-saved-banner" data-saved-path="${escapeHtml(savedPath)}" style="padding:6px 12px;font-size:12px;background:rgba(34,197,94,0.12);border-bottom:1px solid var(--border);color:var(--fg)">Saved to workspace: <code>${escapeHtml(savedPath)}</code></div>`
        : "") +
      `<div style="flex:1 1 auto;min-height:0;overflow:auto;padding:12px;display:flex;flex-direction:column;gap:12px">` +
      `<div><h4 style="margin:0 0 4px">Materials &amp; Methods</h4><p style="margin:0;font-size:12.5px;line-height:1.5">${escapeHtml(proto.materials_and_methods)}</p></div>` +
      `<div><h4 style="margin:0 0 6px">Wet-Lab Bench Reaction Steps (${proto.steps.length})</h4>${stepsHtml}</div>` +
      `<div><h4 style="margin:0 0 4px">Enzymes (${proto.enzymes.length})</h4><div class="nkl-table-wrap"><table class="nkl-table"><thead><tr><th>Enzyme</th><th>Site</th><th>Overhang</th><th>Temp</th><th>Inactivation</th></tr></thead><tbody>${enzRows || '<tr><td colspan="5">No restriction enzymes recorded.</td></tr>'}</tbody></table></div></div>` +
      `<div><h4 style="margin:0 0 4px">Primers (${proto.primers.length})</h4><div class="nkl-table-wrap"><table class="nkl-table"><thead><tr><th>Name</th><th>Sequence (5'→3')</th><th>Length</th><th>Tm</th><th>Tail</th><th>Strand</th></tr></thead><tbody>${primerRows || '<tr><td colspan="6">No primers recorded.</td></tr>'}</tbody></table></div></div>` +
      `<div><h4 style="margin:0 0 4px">Colony PCR Checks (${proto.colony_pcr_checks.length})</h4><div class="nkl-table-wrap"><table class="nkl-table"><thead><tr><th>Pair</th><th>Forward</th><th>Reverse</th><th>Expected</th><th>Junction</th></tr></thead><tbody>${checkRows || '<tr><td colspan="5">No colony PCR checks.</td></tr>'}</tbody></table></div></div>` +
      `</div>`;

    this.protocolDrawerEl
      .querySelector('[data-protocol-action="close"]')
      ?.addEventListener("click", () => this.store.setProtocolDrawerOpen(false));
    this.protocolDrawerEl
      .querySelector('[data-protocol-action="save-workspace"]')
      ?.addEventListener("click", () => {
        void (async () => {
          try {
            const relOut = `protocols/${baseName}_protocol.md`;
            const res = await this.client.getProtocol({
              record: rec,
              format: "md",
              save_to_workspace: true,
              output_path: relOut,
            });
            const writtenPath = res.saved_path ?? relOut;
            this.store.setProtocolData(rec.id, {
              protocol: res.protocol ?? data.protocol,
              markdown: res.markdown ?? data.markdown,
              html: res.html || data.html,
              savedPath: writtenPath,
            });
            this.store.pushToast(`Saved cloning protocol -> ${writtenPath}`, "ok");
            void this.client
              .listWorkspaceFiles()
              .then((wf) => this.store.setWorkspaceMeta(wf.workspace_root, wf.files))
              .catch(() => {});
          } catch (err) {
            const msg = err instanceof Error ? err.message : String(err);
            this.store.pushToast(`Failed to save protocol: ${msg}`, "error");
          }
        })();
      });
    this.protocolDrawerEl
      .querySelector('[data-protocol-action="copy-md"]')
      ?.addEventListener("click", () => {
        copyText(data.markdown);
        this.store.pushToast("Copied cloning protocol Markdown to clipboard.", "ok");
      });
    this.protocolDrawerEl
      .querySelector('[data-protocol-action="download-md"]')
      ?.addEventListener("click", () => {
        downloadTextFile(`${baseName}_protocol.md`, data.markdown, "text/markdown;charset=utf-8");
        this.store.pushToast(`Downloaded ${baseName}_protocol.md`, "ok");
      });
    this.protocolDrawerEl
      .querySelector('[data-protocol-action="download-html"]')
      ?.addEventListener("click", () => {
        downloadTextFile(`${baseName}_protocol.html`, data.html, "text/html;charset=utf-8");
        this.store.pushToast(`Downloaded ${baseName}_protocol.html`, "ok");
      });
    this.protocolDrawerEl
      .querySelector('[data-protocol-action="download-json"]')
      ?.addEventListener("click", () => {
        downloadTextFile(
          `${baseName}_protocol.json`,
          JSON.stringify(proto, null, 2),
          "application/json;charset=utf-8",
        );
        this.store.pushToast(`Downloaded ${baseName}_protocol.json`, "ok");
      });
  }

  render(): void {
    const state = this.store.getState();
    const isPedigree = state.historyViewMode === "pedigree";
    const setBtnFlags = (btn: HTMLButtonElement, active: boolean, primary = false): void => {
      if (active) {
        btn.classList.add("is-active");
        if (primary) btn.classList.add("nkl-btn-primary");
      } else {
        btn.classList.remove("is-active");
        if (primary) btn.classList.remove("nkl-btn-primary");
      }
    };
    setBtnFlags(this.dagModeBtn, !isPedigree, true);
    setBtnFlags(this.pedigreeModeBtn, isPedigree, true);

    const ancestorOn = state.mapColorMode === "ancestor_origin";
    this.ancestorColorBtn.textContent = `Color Map by Ancestor: ${ancestorOn ? "ON" : "OFF"}`;
    setBtnFlags(this.ancestorColorBtn, ancestorOn);
    setBtnFlags(this.protocolBtn, state.protocolDrawerOpen);

    const rec = this.store.getActiveConstruct();
    if (!rec) {
      this.diffControlsEl.innerHTML = "";
      this.bodyEl.innerHTML = '<div class="nkl-empty">No construct loaded.</div>';
      this.diffCardEl.innerHTML = "";
      this.protocolDrawerEl.hidden = true;
      return;
    }

    this.renderProtocolDrawer(rec);

    if (isPedigree) {
      this.renderPedigreeView(rec);
      return;
    }

    const diffState = state.historyDiff;
    const baseOp = this.resolveValidOpId(rec, diffState.baseOpId);
    const compareOp = this.resolveValidOpId(rec, diffState.compareOpId);

    this.renderDiffControls(rec, baseOp, compareOp);

    const layout = buildHistoryDagLayout(rec);
    const svgParts: string[] = [
      `<svg class="nkl-dag-svg" width="${layout.width}" height="${layout.height}" viewBox="0 0 ${layout.width} ${layout.height}">`,
    ];
    for (const e of layout.edges) {
      const midY = (e.y1 + e.y2) * 0.5;
      const stroke = e.onActiveBranch ? "#0EA5E9" : "#94A3B8";
      const sw = e.onActiveBranch ? 2.5 : 1.5;
      svgParts.push(
        `<path d="M${e.x1},${e.y1} C${e.x1},${midY} ${e.x2},${midY} ${e.x2},${e.y2}" fill="none" stroke="${stroke}" stroke-width="${sw}"/>`,
      );
    }
    svgParts.push("</svg>");

    const wrap = document.createElement("div");
    wrap.className = "nkl-dag-canvas";
    wrap.style.width = `${layout.width}px`;
    wrap.style.height = `${layout.height}px`;
    wrap.innerHTML = svgParts.join("");

    for (const node of layout.nodes) {
      const opKey = node.op ?? "__root__";
      const isBase = baseOp === opKey;
      const isCompare = compareOp === opKey;

      const nodeWrap = document.createElement("div");
      nodeWrap.className = "nkl-dag-node-wrap";
      nodeWrap.style.left = `${node.x}px`;
      nodeWrap.style.top = `${node.y}px`;

      const card = document.createElement("button");
      card.type = "button";
      card.className =
        `nkl-dag-node` +
        `${node.isHead ? " is-head" : ""}` +
        `${node.onActiveBranch ? " is-active-branch" : ""}` +
        `${isBase ? " is-diff-base" : ""}` +
        `${isCompare ? " is-diff-compare" : ""}`;
      card.dataset.op = opKey;
      card.innerHTML =
        `<span class="nkl-dag-dot"></span>` +
        `<span class="nkl-dag-meta">` +
        `<strong>${escapeHtml(node.label)}</strong> ` +
        `<span class="nkl-badge">${escapeHtml(node.tool)}</span>` +
        (node.isHead ? ` <span class="nkl-badge nkl-badge-head">HEAD</span>` : "") +
        (isBase ? ` <span class="nkl-badge nkl-badge-diff-a">A</span>` : "") +
        (isCompare ? ` <span class="nkl-badge nkl-badge-diff-b">B</span>` : "") +
        `<br/><small>${escapeHtml(node.patchSummary)}</small>` +
        `</span>`;
      card.addEventListener("click", () => void this.checkout(node.op));
      card.addEventListener("contextmenu", (ev) => {
        ev.preventDefault();
        this.store.openContextMenu({
          x: ev.clientX,
          y: ev.clientY,
          constructId: rec.id,
          bp: null,
          featureId: null,
          primerId: null,
          enzyme: null,
          targetKind: "history_node",
          historyOpId: opKey,
        });
      });

      const actions = document.createElement("div");
      actions.className = "nkl-dag-node-actions";

      const setABtn = document.createElement("button");
      setABtn.type = "button";
      setABtn.className = `nkl-btn nkl-btn-xs${isBase ? " is-active" : ""}`;
      setABtn.dataset.diffRole = "base";
      setABtn.dataset.op = opKey;
      setABtn.textContent = "Set Base A";
      setABtn.addEventListener("click", (ev) => {
        ev.stopPropagation();
        this.store.setHistoryDiff({
          baseOpId: opKey,
          compareOpId: compareOp ?? (rec.head_op ?? "__root__"),
        });
      });

      const setBBtn = document.createElement("button");
      setBBtn.type = "button";
      setBBtn.className = `nkl-btn nkl-btn-xs${isCompare ? " is-active" : ""}`;
      setBBtn.dataset.diffRole = "compare";
      setBBtn.dataset.op = opKey;
      setBBtn.textContent = "Compare B";
      setBBtn.addEventListener("click", (ev) => {
        ev.stopPropagation();
        this.store.setHistoryDiff({
          baseOpId: baseOp ?? "__root__",
          compareOpId: opKey,
        });
      });

      actions.append(setABtn, setBBtn);
      nodeWrap.append(card, actions);
      wrap.appendChild(nodeWrap);
    }

    this.bodyEl.innerHTML = "";
    this.bodyEl.appendChild(wrap);
    this.renderDiffCard(rec, layout, baseOp, compareOp);
  }

  destroy(): void {
    this.unsubscribe();
  }
}

function escapeHtml(text: string): string {
  return text
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}
