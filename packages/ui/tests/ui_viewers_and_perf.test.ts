// Unit, 1D<->3D round-trip, Fred reducer, dist verification, and Gate 7 <8ms performance tests.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import fs from "node:fs";
import path from "node:path";
import test from "node:test";
import { fileURLToPath } from "node:url";

import { DaemonClient } from "../src/api/client.ts";
import {
  cancelPendingFredPrompt,
  confirmPendingFredPrompt,
  createInitialFredState,
  preparePromptSubmission,
  reduceFredEvent,
} from "../src/components/fred/fred_dock.ts";
import {
  ATTRIBUTION,
  type FeatureTS,
  type HistoryNodeTS,
  type PrimerTS,
  type SequenceRecordTS,
} from "../src/generated/schemas.ts";
import { WorkbenchStore } from "../src/state/store.ts";
import { buildUiDist } from "../scripts/build_dist.ts";
import {
  bpToAngleDeg,
  buildCircularLayoutGeometry,
  computeCircularDragSelection,
  hitTestCircularFeature,
} from "../src/viewers/circular_map.ts";
import { buildVirtualGelLanes, hellingSouthernRf } from "../src/viewers/gel_viewer.ts";
import { buildHistoryDagLayout } from "../src/viewers/history_dag.ts";
import { buildLinearLayoutGeometry } from "../src/viewers/linear_map.ts";
import { dnaPosToResidue, residueToDnaCodon } from "../src/viewers/molstar_viewer.ts";
import {
  buildSequenceRows,
  translateCodon,
  translateReadingFrames,
} from "../src/viewers/sequence_editor.ts";

const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);
const UI_ROOT = path.resolve(__dirname, "..");

function chunkSequence(seq: string, width = 80): string[] {
  const out: string[] = [];
  for (let i = 0; i < seq.length; i += width) {
    out.push(seq.slice(i, i + width));
  }
  return out;
}

function makeSyntheticSequence(length: number, seedOffset = 0): string {
  const alphabet = "ATGCCGTAGCTGATCGATCGTAGCATCG";
  const parts: string[] = [];
  let len = 0;
  let i = seedOffset;
  while (len < length) {
    const chunk = alphabet.slice(i % alphabet.length) + alphabet;
    parts.push(chunk);
    len += chunk.length;
    i += 7;
  }
  return parts.join("").slice(0, length);
}

function makeSyntheticRecord(opts: {
  id: string;
  seq: string;
  topology?: "circular" | "linear";
  features?: FeatureTS[];
  primers?: PrimerTS[];
  structures_3d?: SequenceRecordTS["current"]["structures_3d"];
  history?: HistoryNodeTS[];
  head_op?: string | null;
}): SequenceRecordTS {
  return {
    schema_version: "1.0",
    id: opts.id,
    name: opts.id,
    molecule: "DNA",
    topology: opts.topology ?? "circular",
    created_utc: "2026-11-14T12:00:00Z",
    head_op: opts.head_op ?? (opts.history && opts.history.length > 0 ? opts.history[opts.history.length - 1].op : null),
    current: {
      seq: chunkSequence(opts.seq),
      length: opts.seq.length,
      sha256: `sha256:${"0".repeat(64)}`,
      features: opts.features ?? [],
      primers: opts.primers ?? [],
      structures_3d: opts.structures_3d ?? [],
    },
    history: opts.history ?? [],
  };
}

test("Gate 7 benchmark: 50,000 bp plasmid circular + linear + virtual sequence layout < 8 ms/frame", () => {
  const length = 50_000;
  const seq = makeSyntheticSequence(length);
  const features: FeatureTS[] = [];
  for (let i = 0; i < 59; i++) {
    const start = (i * 820 + 120) % (length - 600);
    const featLen = 380 + (i % 5) * 140;
    const types = ["CDS", "promoter", "terminator", "rep_origin", "rbs"];
    features.push({
      id: `nkl_syn_feat_${i}`,
      type: types[i % types.length],
      label: `Feat_${i}`,
      start,
      end: start + featLen,
      strand: i % 3 === 0 ? -1 : 1,
      qualifiers: {},
      provenance_op: null,
    });
  }
  // 60th feature spans origin 49,500 -> 420
  features.push({
    id: "nkl_syn_feat_origin",
    type: "rep_origin",
    label: "Ori_Wrap",
    start: 49_500,
    end: 420,
    strand: 1,
    qualifiers: {},
    provenance_op: null,
  });

  const primers: PrimerTS[] = [
    { id: "nkl_syn_p1", name: "Fwd_1", start: 400, end: 424, strand: 1, tm_c: 61.2, tail_len: 0 },
    { id: "nkl_syn_p2", name: "Rev_1", start: 1850, end: 1874, strand: -1, tm_c: 62.0, tail_len: 4 },
    { id: "nkl_syn_p3", name: "Fwd_2", start: 25400, end: 25422, strand: 1, tm_c: 59.8, tail_len: 0 },
    { id: "nkl_syn_p4", name: "Rev_2", start: 34200, end: 34224, strand: -1, tm_c: 60.5, tail_len: 0 },
  ];

  const cutSites = Array.from({ length: 80 }, (_, idx) => ({
    enzyme: `Enz_${idx % 16}`,
    cut_bp: Math.floor((idx * length) / 80),
    cut_count: idx % 16 === 0 ? 1 : 5,
    is_unique: idx % 16 === 0,
  }));

  const record = makeSyntheticRecord({
    id: "nkl_syn_perf_50kb",
    seq,
    topology: "circular",
    features,
    primers,
  });

  // Warmup JIT
  for (let w = 0; w < 5; w++) {
    buildCircularLayoutGeometry(record, {
      width: 820,
      height: 680,
      zoom: 1.0 + w * 0.02,
      rotationDeg: w * 4,
      selection: [1200, 3400],
      cutSites,
    });
    buildLinearLayoutGeometry(record, 0, 12000, 1100, 320, { selection: [1200, 3400], cutSites });
    buildSequenceRows(record, w * 10, 28, 80, { frames: [1, 2, 3, -1, -2, -3], selection: [1200, 3400] });
  }

  const frameTimesMs: number[] = [];
  const totalFrames = 100;
  for (let f = 0; f < totalFrames; f++) {
    const viewSpan = Math.max(1200, 20000 - f * 150);
    const viewStart = (f * 370) % (length - viewSpan);
    const viewEnd = viewStart + viewSpan;
    const startRow = Math.floor(viewStart / 80);

    const t0 = performance.now();
    const circ = buildCircularLayoutGeometry(record, {
      width: 820,
      height: 680,
      zoom: 1.0 + (f % 10) * 0.05,
      rotationDeg: (f * 3.6) % 360,
      selection: [viewStart, (viewStart + 1800) % length],
      cutSites,
    });
    const lin = buildLinearLayoutGeometry(record, viewStart, viewEnd, 1100, 320, {
      selection: [viewStart + 100, viewStart + 900],
      cutSites,
    });
    const seqWin = buildSequenceRows(record, startRow, 28, 80, {
      frames: [1, 2, 3, -1, -2, -3],
      selection: [viewStart + 100, viewStart + 900],
    });
    const dt = performance.now() - t0;

    assert.equal(circ.arcs.length, 60);
    assert.ok(lin.arrows.length > 0);
    assert.equal(seqWin.rows.length, 28);
    frameTimesMs.push(dt);
  }

  const sorted = [...frameTimesMs].sort((a, b) => a - b);
  const meanMs = frameTimesMs.reduce((a, b) => a + b, 0) / frameTimesMs.length;
  const p95Ms = sorted[Math.min(sorted.length - 1, Math.floor(sorted.length * 0.95))];
  const maxMs = sorted[sorted.length - 1];

  console.log(
    `[bench] 50,000 bp 100-frame combined layout: meanMs=${meanMs.toFixed(3)}, p95Ms=${p95Ms.toFixed(3)}, maxMs=${maxMs.toFixed(3)}`,
  );

  assert.ok(meanMs < 8.0, `Expected meanMs < 8.0 ms, got ${meanMs.toFixed(3)} ms`);
  assert.ok(p95Ms < 8.0, `Expected p95Ms < 8.0 ms, got ${p95Ms.toFixed(3)} ms`);
});

test("Circular map handles origin wraparound, radial lane stacking, hit-testing, and cross-origin drag selection", () => {
  const record = makeSyntheticRecord({
    id: "nkl_syn_circ_wrap",
    seq: makeSyntheticSequence(1000),
    topology: "circular",
    features: [
      {
        id: "f_wrap",
        type: "rep_origin",
        label: "OriWrap",
        start: 920,
        end: 110,
        strand: 1,
        qualifiers: {},
        provenance_op: null,
      },
      {
        id: "f_inner",
        type: "CDS",
        label: "MarkerA",
        start: 50,
        end: 300,
        strand: 1,
        qualifiers: {},
        provenance_op: null,
      },
      {
        id: "f_same_lane",
        type: "promoter",
        label: "PromB",
        start: 400,
        end: 600,
        strand: -1,
        qualifiers: {},
        provenance_op: null,
      },
    ],
  });

  const layout = buildCircularLayoutGeometry(record, {
    width: 600,
    height: 600,
    selection: [950, 40],
  });

  const wrapArc = layout.arcs.find((a) => a.feature_id === "f_wrap");
  assert.ok(wrapArc, "origin-wrapping arc should exist");
  assert.equal(wrapArc.wraps_origin, true);
  assert.deepEqual(wrapArc.split_intervals, [
    [920, 1000],
    [0, 110],
  ]);
  assert.ok(wrapArc.end_angle_deg > wrapArc.start_angle_deg);

  const markerArc = layout.arcs.find((a) => a.feature_id === "f_inner");
  const promArc = layout.arcs.find((a) => a.feature_id === "f_same_lane");
  assert.ok(markerArc && promArc);
  assert.notEqual(wrapArc.lane, markerArc.lane, "overlapping arcs must stack into distinct radial lanes");
  assert.equal(layout.selectionArc?.wrapsOrigin, true);

  // Hit-test midpoint of markerArc
  const midBp = 175;
  const midRad = (bpToAngleDeg(midBp, 1000) * Math.PI) / 180;
  const midR = (markerArc.inner_radius + markerArc.outer_radius) * 0.5;
  const hit = hitTestCircularFeature(
    layout,
    layout.cx + midR * Math.cos(midRad),
    layout.cy + midR * Math.sin(midRad),
  );
  assert.equal(hit?.feature_id, "f_inner");

  // Dragging across origin 970 -> 35 (65 bp shortest CW span)
  assert.deepEqual(computeCircularDragSelection(970, 35, 1000), [970, 35]);
  // Dragging backwards 35 -> 970 selects shortest arc [970, 35]
  assert.deepEqual(computeCircularDragSelection(35, 970, 1000), [970, 35]);
});

test("Linear map performs strict viewport culling for zoom sub-windows", () => {
  const record = makeSyntheticRecord({
    id: "nkl_syn_linear_cull",
    seq: makeSyntheticSequence(10_000),
    topology: "circular",
    features: [
      { id: "f_before", type: "promoter", label: "Before", start: 100, end: 500, strand: 1, qualifiers: {}, provenance_op: null },
      { id: "f_inside", type: "CDS", label: "Inside", start: 4300, end: 4700, strand: 1, qualifiers: {}, provenance_op: null },
      { id: "f_clip", type: "CDS", label: "Clipped", start: 4000, end: 4400, strand: -1, qualifiers: {}, provenance_op: null },
      { id: "f_after", type: "terminator", label: "After", start: 7000, end: 7300, strand: 1, qualifiers: {}, provenance_op: null },
    ],
  });

  const cutSites = [
    { enzyme: "EcoRI", cut_bp: 250, cut_count: 1, is_unique: true },
    { enzyme: "BamHI", cut_bp: 4550, cut_count: 1, is_unique: true },
    { enzyme: "XhoI", cut_bp: 8200, cut_count: 1, is_unique: true },
  ];

  const geom = buildLinearLayoutGeometry(record, 4200, 4800, 800, 260, { cutSites });
  const ids = geom.arrows.map((a) => a.feature_id).sort();
  assert.deepEqual(ids, ["f_clip", "f_inside"]);
  assert.equal(geom.cutTicks.length, 1);
  assert.equal(geom.cutTicks[0].enzyme, "BamHI");

  const clipped = geom.arrows.find((a) => a.feature_id === "f_clip");
  assert.ok(clipped);
  assert.ok(clipped.x >= geom.paddingX - 0.01);
});

test("1D codon <-> 3D residue round-trips accurately on +1, -1, and origin-wrapping circular CDSs", () => {
  const seq = makeSyntheticSequence(100);
  const record = makeSyntheticRecord({
    id: "nkl_syn_1d3d_test",
    seq,
    topology: "circular",
    features: [
      { id: "cds_fwd", type: "CDS", label: "FwdProt", start: 10, end: 31, strand: 1, qualifiers: {}, provenance_op: null },
      { id: "cds_rev", type: "CDS", label: "RevProt", start: 50, end: 71, strand: -1, qualifiers: {}, provenance_op: null },
      { id: "cds_wrap", type: "CDS", label: "WrapProt", start: 95, end: 17, strand: 1, qualifiers: {}, provenance_op: null },
    ],
    structures_3d: [
      {
        id: "nkl_syn_struct_fwd",
        source: "alphafold",
        chain: "A",
        residue_offset: 1,
        dna_start: 10,
        dna_end: 31,
      },
      {
        id: "nkl_syn_struct_rev",
        source: "pdb",
        chain: "B",
        residue_offset: 101,
        dna_start: 50,
        dna_end: 71,
      },
      {
        id: "nkl_syn_struct_wrap",
        source: "esmfold",
        chain: "C",
        residue_offset: 1,
        dna_start: 95,
        dna_end: 17,
      },
    ],
  });

  // 1) Forward strand (+1): residues 1..7 on chain A -> bp [10..31)
  for (let resSeq = 1; resSeq <= 7; resSeq++) {
    const codon = residueToDnaCodon(record, "A", resSeq);
    assert.ok(codon, `missing codon for A:${resSeq}`);
    assert.equal(codon.strand, 1);
    assert.equal(codon.wrapsOrigin, false);
    for (const bp of codon.dnaPositions) {
      const back = dnaPosToResidue(record, bp);
      assert.ok(back);
      assert.equal(back.chain, "A");
      assert.equal(back.resSeq, resSeq);
      assert.equal(back.key, `A:${resSeq}`);
    }
  }

  // 2) Reverse strand (-1): residues 101..107 on chain B -> bp [70..50] descending 5'->3'
  for (let resSeq = 101; resSeq <= 107; resSeq++) {
    const codon = residueToDnaCodon(record, "B", resSeq);
    assert.ok(codon, `missing codon for B:${resSeq}`);
    assert.equal(codon.strand, -1);
    if (resSeq === 101) {
      assert.deepEqual(codon.dnaPositions, [70, 69, 68]);
      assert.equal(codon.start, 68);
      assert.equal(codon.end, 71);
    }
    for (const bp of codon.dnaPositions) {
      const back = dnaPosToResidue(record, bp);
      assert.ok(back);
      assert.equal(back.chain, "B");
      assert.equal(back.resSeq, resSeq);
      assert.equal(back.strand, -1);
    }
  }

  // 3) Origin-wrapping (+1): span [95..100) + [0..17) = 22 bp -> 7 codons; resSeq 2 spans [98, 99, 0]!
  const wrapCodon = residueToDnaCodon(record, "C", 2);
  assert.ok(wrapCodon);
  assert.equal(wrapCodon.wrapsOrigin, true);
  assert.equal(wrapCodon.start, 98);
  assert.equal(wrapCodon.end, 1);
  assert.deepEqual(wrapCodon.dnaPositions, [98, 99, 0]);

  for (const bp of [98, 99, 0]) {
    const back = dnaPosToResidue(record, bp);
    assert.ok(back, `expected residue match for wrapping base ${bp}`);
    assert.equal(back.chain, "C");
    assert.equal(back.resSeq, 2);
    assert.equal(back.wrapsOrigin, true);
    assert.equal(back.codonStart, 98);
    assert.equal(back.codonEnd, 1);
  }
});

test("NCBI Table 1 1/3/6-frame translation and virtualized sequence row extraction", () => {
  assert.equal(translateCodon("ATG"), "M");
  assert.equal(translateCodon("TAA"), "*");
  assert.equal(translateCodon("UGG"), "W");
  assert.equal(translateCodon("GCN"), "A");
  assert.equal(translateCodon("NNN"), "X");

  // Forward ATG GCT AGC TGA -> MASE? Wait: TGA is stop (*) => MAS*
  // Reverse complement of ATGGCTAGCTGA is TCAGCTAGCCAT -> frame -1: S A S H
  const dna = "ATGGCTAGCTGA";
  const frames6 = translateReadingFrames(dna, "linear", [1, 2, 3, -1, -2, -3]);
  assert.equal(frames6.length, 6);
  const fPlus1 = frames6.find((f) => f.frame === 1);
  const fMinus1 = frames6.find((f) => f.frame === -1);
  assert.equal(fPlus1?.protein, "MAS*");
  assert.equal(fMinus1?.protein, "SASH");

  const longSeq = `${dna}${"CGTA".repeat(250)}`;
  const record = makeSyntheticRecord({
    id: "nkl_syn_seq_virt",
    seq: longSeq,
    topology: "circular",
  });
  const win = buildSequenceRows(record, 5, 4, 40, {
    frames: [1, 2, 3],
    selection: [210, 260],
  });
  assert.equal(win.rows.length, 4);
  assert.equal(win.rows[0].start_bp, 200);
  assert.equal(win.rows[0].end_bp, 240);
  assert.equal(win.rows[0].forward_seq.length, 40);
  assert.equal(win.rows[0].complement_seq.length, 40);
  assert.deepEqual(win.rows[0].selection_span, [210, 240]);
  assert.ok(win.rows[0].aa_tracks[1].trim().length > 0);
});

test("Virtual agarose gel Helling/Southern Rf and branching History DAG layout", () => {
  const rfLarge = hellingSouthernRf(10000, 1.0, 100, 15000);
  const rfMid = hellingSouthernRf(3000, 1.0, 100, 15000);
  const rfSmall = hellingSouthernRf(500, 1.0, 100, 15000);
  assert.ok(rfLarge < rfMid && rfMid < rfSmall, "smaller DNA fragments must migrate farther down the gel");

  const gel = buildVirtualGelLanes(
    [
      { name: "EcoRI", fragmentSizesBp: [1200, 4200] },
      { name: "EcoRI + XhoI", fragmentSizesBp: [800, 1200, 3400] },
    ],
    "1kb_plus",
  );
  assert.equal(gel.lanes.length, 3);
  assert.equal(gel.lanes[0].is_ladder, true);
  assert.equal(gel.lanes[1].bands[0].size_bp, 4200);
  assert.equal(gel.lanes[1].bands[1].size_bp, 1200);
  assert.ok(gel.lanes[1].bands[0].y < gel.lanes[1].bands[1].y);

  const histRecord = makeSyntheticRecord({
    id: "nkl_syn_dag_branch",
    seq: makeSyntheticSequence(400),
    head_op: "op_0003",
    history: [
      {
        op: "op_0001",
        parents: [],
        timestamp_utc: "2026-11-14T10:00:00Z",
        actor: "user",
        tool: "seq_edit",
        patch: { fwd: [{ ins: [10, "GAATTC"] }], rev: [{ del: [10, 16] }] },
      },
      {
        op: "op_0002",
        parents: ["op_0001"],
        timestamp_utc: "2026-11-14T10:01:00Z",
        actor: "agent",
        tool: "annotate_features",
        patch: { fwd: [{ feat_add: { id: "nkl_syn_f1" } }], rev: [{ feat_del: "nkl_syn_f1" }] },
      },
      {
        op: "op_0003",
        parents: ["op_0001"],
        timestamp_utc: "2026-11-14T10:02:00Z",
        actor: "agent",
        tool: "seq_edit",
        patch: { fwd: [{ rep: [20, 26, "CTCGAG"] }], rev: [{ rep: [20, 26, "AAAAAA"] }] },
      },
    ],
  });

  const dag = buildHistoryDagLayout(histRecord);
  assert.equal(dag.nodes.length, 4); // __root__ + 3 ops
  const root = dag.nodes.find((n) => n.isRoot);
  const op1 = dag.nodes.find((n) => n.op === "op_0001");
  const op2 = dag.nodes.find((n) => n.op === "op_0002");
  const op3 = dag.nodes.find((n) => n.op === "op_0003");
  assert.ok(root && op1 && op2 && op3);
  assert.equal(op3.isHead, true);
  assert.equal(op3.onActiveBranch, true);
  assert.equal(op1.onActiveBranch, true);
  assert.equal(op2.onActiveBranch, false);
  assert.notEqual(op2.lane, op3.lane, "sibling branch nodes should sit on separate lanes");
  assert.equal(dag.edges.length, 3);
});

test("FredDock reducer, autonomous & destructive confirmation gates, and checkpoint revert", async () => {
  // Pure state reducer check: Wave 4 defaults to autonomous tracked execution (`confirmDestructive = false`)
  const defaultFredState = createInitialFredState();
  assert.equal(defaultFredState.confirmDestructive, false);
  const autoDangerSub = preparePromptSubmission(defaultFredState, "Delete bases 10 to 40", 95);
  assert.equal(autoDangerSub.requiresConfirmation, false);
  assert.equal(autoDangerSub.dispatchPrompt, "Delete bases 10 to 40");

  // Explicit confirmation gate enabled
  let fredState = { ...createInitialFredState(), confirmDestructive: true };
  const safeSub = preparePromptSubmission(fredState, "Summarize open promoters", 100);
  assert.equal(safeSub.requiresConfirmation, false);
  assert.equal(safeSub.dispatchPrompt, "Summarize open promoters");
  fredState = safeSub.state;

  const dangerSub = preparePromptSubmission(fredState, "Delete bases 10 to 40", 110);
  assert.equal(dangerSub.requiresConfirmation, true);
  assert.equal(dangerSub.dispatchPrompt, null);
  assert.equal(dangerSub.state.pendingDestructivePrompt, "Delete bases 10 to 40");
  fredState = cancelPendingFredPrompt(dangerSub.state);
  assert.equal(fredState.pendingDestructivePrompt, null);

  const dangerSub2 = preparePromptSubmission(fredState, "Delete bases 10 to 40", 120);
  assert.equal(dangerSub2.requiresConfirmation, true);
  const confirmed = confirmPendingFredPrompt(dangerSub2.state, 125);
  assert.equal(confirmed.dispatchPrompt, "Delete bases 10 to 40");
  fredState = confirmed.state;

  fredState = reduceFredEvent(fredState, { type: "thinking_delta", delta: "Planning deletion..." }, 130);
  fredState = reduceFredEvent(
    fredState,
    {
      type: "tool_call_started",
      call_id: "call_1",
      tool_id: "seq_edit",
      arguments: { op: "delete", start: 10, end: 40 },
      step: 1,
    },
    131,
  );
  assert.equal(fredState.stepCards.length, 1);
  assert.equal(fredState.stepCards[0].status, "running");

  fredState = reduceFredEvent(
    fredState,
    {
      type: "tool_call_finished",
      call_id: "call_1",
      tool_id: "seq_edit",
      status: "ok",
      duration_ms: 14,
      result: { ok: true, output: { length: 370 } },
      step: 1,
    },
    145,
  );
  assert.equal(fredState.stepCards[0].status, "ok");
  assert.equal(fredState.stepCards[0].duration_ms, 14);

  fredState = reduceFredEvent(
    fredState,
    {
      type: "assistant_done",
      content: "Deleted bases [10..40).",
      checkpoint_id: "cp_0001",
      tool_calls_count: 1,
      steps: 1,
    },
    150,
  );
  assert.equal(fredState.streaming, false);
  assert.equal(fredState.checkpointId, "cp_0001");

  // Full WorkbenchStore + mocked DaemonClient revert check
  const origSeq = makeSyntheticSequence(400);
  const mutatedSeq = origSeq.slice(0, 10) + origSeq.slice(40);
  const origRecord = makeSyntheticRecord({ id: "nkl_syn_edit_01", seq: origSeq });
  const mutatedRecord = makeSyntheticRecord({ id: "nkl_syn_edit_01", seq: mutatedSeq });

  const store = new WorkbenchStore();
  store.openConstruct(origRecord, { makeActive: true });

  // Autonomous mode dispatches directly without confirmation modal
  const autonomousStore = store.prepareFredPrompt("Annotate promoter bases 1 to 20");
  assert.equal(autonomousStore.requiresConfirmation, false);
  assert.equal(autonomousStore.dispatchPrompt, "Annotate promoter bases 1 to 20");

  // Enable explicit destructive confirmation toggle and verify gate
  store.setConfirmDestructive(true);
  const firstAttempt = store.prepareFredPrompt("Delete bases 10 to 40");
  assert.equal(firstAttempt.requiresConfirmation, true);
  assert.equal(firstAttempt.dispatchPrompt, null);

  const confirmedStore = store.confirmPendingFredPrompt();
  assert.equal(confirmedStore.dispatchPrompt, "Delete bases 10 to 40");

  store.applyFredEvent({
    type: "tool_call_started",
    call_id: "call_store_1",
    tool_id: "seq_edit",
    arguments: { op: "delete", start: 10, end: 40 },
    step: 1,
  });
  store.applyFredEvent({
    type: "tool_call_finished",
    call_id: "call_store_1",
    tool_id: "seq_edit",
    status: "ok",
    duration_ms: 9,
    result: { ok: true, output: { record: mutatedRecord } },
    step: 1,
  });
  store.applyFredEvent({
    type: "assistant_done",
    content: "Applied deletion.",
    checkpoint_id: "cp_store_01",
    tool_calls_count: 1,
    steps: 1,
  });

  assert.equal(store.getActiveConstruct()?.current.length, 370);

  // Mock DaemonClient revert endpoint
  let revertCalledWithCp: string | null = null;
  const mockClient = new DaemonClient({
    baseUrl: "http://127.0.0.1:8765",
    token: "nkl_syn_tok_123",
    fetchImpl: async (_url, init) => {
      const body = JSON.parse(String(init?.body ?? "{}")) as { checkpoint_id?: string | null };
      revertCalledWithCp = body.checkpoint_id ?? null;
      return new Response(JSON.stringify({ ok: true, restored: [origRecord] }), {
        status: 200,
        headers: { "Content-Type": "application/json" },
      });
    },
  });

  await store.revertToPrePrompt(mockClient);
  assert.equal(revertCalledWithCp, "cp_store_01");
  assert.equal(store.getActiveConstruct()?.current.length, 400);

  // Also test local fallback revert without network client
  const storeOffline = new WorkbenchStore();
  storeOffline.openConstruct(origRecord, { makeActive: true });
  storeOffline.setConfirmDestructive(false);
  storeOffline.prepareFredPrompt("Replace nucleotides 10..20");
  storeOffline.applyFredEvent({
    type: "tool_call_finished",
    call_id: "call_off_1",
    tool_id: "seq_edit",
    status: "ok",
    duration_ms: 4,
    result: { ok: true, output: { record: mutatedRecord } },
    step: 1,
  });
  storeOffline.applyFredEvent({
    type: "assistant_done",
    content: "Offline mutation applied.",
    checkpoint_id: "cp_off_1",
    tool_calls_count: 1,
    steps: 1,
  });
  assert.equal(storeOffline.getActiveConstruct()?.current.length, 370);
  await storeOffline.revertToPrePrompt();
  assert.equal(storeOffline.getActiveConstruct()?.current.length, 400);
});

test("DaemonClient token resolution and packages/ui/dist bundle integrity + node --check", () => {
  const client = new DaemonClient({
    baseUrl: "http://127.0.0.1:8765/?token=nkl_syn_query_token",
  });
  assert.equal(client.baseUrl, "http://127.0.0.1:8765");
  assert.equal(client.getToken(), "nkl_syn_query_token");

  const g = globalThis as unknown as {
    window?: { __NUKLAIN_BOOTSTRAP__?: { token?: string } };
  };
  const prevWin = g.window;
  try {
    g.window = { __NUKLAIN_BOOTSTRAP__: { token: "nkl_syn_bootstrap_tok" } };
    const bootClient = new DaemonClient({ baseUrl: "http://127.0.0.1:8765" });
    assert.equal(bootClient.getToken(), "nkl_syn_bootstrap_tok");
  } finally {
    g.window = prevWin;
  }

  const distDir = path.join(UI_ROOT, "dist");
  const buildResult = buildUiDist(distDir);
  assert.ok(fs.existsSync(buildResult.indexPath), "dist/index.html must exist");
  assert.ok(fs.existsSync(buildResult.cssPath), "dist/assets/styles.css must exist");
  assert.ok(fs.existsSync(path.join(distDir, "assets", "app.js")), "dist/assets/app.js must exist");
  assert.ok(buildResult.jsFiles.length >= 10, "expected bundled ESM modules under dist/assets/");

  const html = fs.readFileSync(buildResult.indexPath, "utf-8");
  assert.ok(html.includes(ATTRIBUTION), "dist/index.html must include attribution");
  assert.ok(html.includes("./assets/styles.css"), "dist/index.html must link ./assets/styles.css");
  assert.ok(html.includes('id="nuklain-app"'), "dist/index.html must include #nuklain-app");
  assert.ok(html.includes("./assets/app.js"), "dist/index.html must load ./assets/app.js");

  for (const jsFile of buildResult.jsFiles) {
    assert.ok(fs.existsSync(jsFile), `missing JS file ${jsFile}`);
    execFileSync(process.execPath, ["--check", jsFile], { stdio: "pipe" });
  }
});
