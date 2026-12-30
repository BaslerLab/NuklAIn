// Wave 6 tests for WCAG contrast, SnapGene color normalization, curved/leader labels, continuous drag, universal Shift+Click, interactive enzyme lane, PCR Ta/DMSO, ABIF chromatogram viewer, context-menu fixes, and Fred doctor/selection chip.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import assert from "node:assert/strict";
import test from "node:test";

import { DaemonClient } from "../src/api/client.ts";
import { FredDockPanel } from "../src/components/fred/fred_dock.ts";
import { buildContextMenuDescriptor, SequenceContextMenu } from "../src/components/sequence/context_menu.ts";
import { exportPrimersToTsv, PrimerPcrBar } from "../src/components/sequence/primer_pcr_bar.ts";
import { formatSelectionHudSummary } from "../src/components/tabs/dock_workspace.ts";
import type { SequenceRecordTS } from "../src/generated/schemas.ts";
import {
  computeContrastRatio,
  computeFeatureUnionInterval,
  computePrimerPairAmpliconInterval,
  computeRecommendedTa,
  computeSantaLuciaTm,
  computeSelectionMetrics,
  computeUniversalShiftSelection,
  normalizeFeaturePaint,
  pickContrastingTextColor,
} from "../src/state/selection_math.ts";
import { WorkbenchStore } from "../src/state/store.ts";
import {
  buildCircularLayoutGeometry,
  CircularMapViewer,
  renderCircularMapCanvas,
  renderCircularMapSvg,
} from "../src/viewers/circular_map.ts";
import {
  buildLinearLayoutGeometry,
  renderLinearMapCanvas,
  renderLinearMapSvg,
} from "../src/viewers/linear_map.ts";
import {
  buildSequenceRows,
  COMMON_RESTRICTION_ENZYMES,
  computeAutoFitBasesPerRow,
  computeSequenceRowOffsets,
  filterRestrictionCutsByPreset,
  getEffectiveEnzymeSpecs,
  scanRestrictionSitesClient,
  SequenceEditorViewer,
  setGlobalEnzymeCatalog,
} from "../src/viewers/sequence_editor.ts";
import {
  buildChromatogramStripGeometry,
  extractAbifTraceData,
  listTraceDiscrepancies,
  renderChromatogramCanvas,
  renderChromatogramSvg,
  stepDiscrepancyIndex,
  TraceAlignmentViewer,
} from "../src/viewers/trace_alignment_viewer.ts";

class MiniClassList {
  private el: MiniEl;
  constructor(el: MiniEl) {
    this.el = el;
  }
  private asSet(): Set<string> {
    return new Set((this.el.className || "").split(/\s+/).filter(Boolean));
  }
  private commit(s: Set<string>): void {
    this.el.className = Array.from(s).join(" ");
  }
  add(...tokens: string[]): void {
    const s = this.asSet();
    for (const t of tokens) s.add(t);
    this.commit(s);
  }
  remove(...tokens: string[]): void {
    const s = this.asSet();
    for (const t of tokens) s.delete(t);
    this.commit(s);
  }
  toggle(token: string, force?: boolean): boolean {
    const s = this.asSet();
    const has = s.has(token);
    const next = force !== undefined ? force : !has;
    if (next) s.add(token);
    else s.delete(token);
    this.commit(s);
    return next;
  }
  contains(token: string): boolean {
    return this.asSet().has(token);
  }
}

class MiniCanvasCtx {
  fillStyles: string[] = [];
  texts: string[] = [];
  canvas: Record<string, unknown> = {};
  fillStyle = "#000000";
  strokeStyle = "#000000";
  globalAlpha = 1;
  lineWidth = 1;
  lineJoin = "miter";
  font = "10px sans-serif";
  textAlign = "left";
  textBaseline = "alphabetic";
  save() {}
  restore() {}
  scale() {}
  setTransform() {}
  translate() {}
  rotate() {}
  beginPath() {}
  closePath() {}
  moveTo() {}
  lineTo() {}
  arc() {}
  ellipse() {}
  quadraticCurveTo() {}
  bezierCurveTo() {}
  clearRect() {}
  fillRect() {
    this.fillStyles.push(String(this.fillStyle));
  }
  strokeRect() {}
  fill() {
    this.fillStyles.push(String(this.fillStyle));
  }
  stroke() {}
  measureText(txt: string) {
    return { width: txt.length * 6.2 };
  }
  fillText(txt: string) {
    this.texts.push(txt);
    this.fillStyles.push(String(this.fillStyle));
  }
  strokeText() {}
  setLineDash() {}
}

class MiniEl {
  tagName: string;
  className = "";
  id = "";
  children: MiniEl[] = [];
  parentElement: MiniEl | null = null;
  dataset: Record<string, string> = {};
  style: Record<string, unknown> = {
    setProperty(k: string, v: string) {
      this[k] = v;
    },
    removeProperty(k: string) {
      delete this[k];
    },
  };
  attributes: Record<string, string> = {};
  listeners: Record<string, Array<(ev: unknown) => void>> = {};
  hidden = false;
  disabled = false;
  checked = false;
  selected = false;
  value = "";
  type = "";
  textContent = "";
  _innerHTML = "";
  clientWidth = 760;
  clientHeight = 420;
  scrollTop = 0;
  scrollHeight = 1200;
  width = 760;
  height = 420;
  title = "";
  placeholder = "";
  rows = 3;
  min = "";
  max = "";
  step = "";
  rect = { left: 0, top: 0, width: 640, height: 280, right: 640, bottom: 280 };
  capturedPointers = new Set<number>();
  classList: MiniClassList;
  _ctx = new MiniCanvasCtx();

  constructor(tag: string) {
    this.tagName = String(tag).toUpperCase();
    this.classList = new MiniClassList(this);
  }
  get options(): MiniEl[] {
    return this.children.filter((c) => c.tagName === "OPTION");
  }
  get innerHTML(): string {
    return this._innerHTML;
  }
  set innerHTML(val: string) {
    this._innerHTML = String(val);
    this.children = [];
    // Stack-based HTML parser preserving nested buttons/spans/divs cleanly for DOM assertions
    const stack: MiniEl[] = [this];
    const tagRe = /<(\/?)([a-zA-Z0-9-]+)([^>]*)>/g;
    let m: RegExpExecArray | null;
    while ((m = tagRe.exec(this._innerHTML)) !== null) {
      const isClose = m[1] === "/";
      const tag = (m[2] ?? "").toUpperCase();
      if (isClose) {
        if (stack.length > 1) {
          stack.pop();
        }
        continue;
      }
      const attrs = m[3] ?? "";
      const selfClosing = /\/\s*$/.test(attrs) || tag === "INPUT" || tag === "BR" || tag === "HR";
      const child = new MiniEl(tag);
      const attrRe = /([a-zA-Z0-9_-]+)="([^"]*)"/g;
      let am: RegExpExecArray | null;
      while ((am = attrRe.exec(attrs)) !== null) {
        const k = am[1]!;
        const v = am[2]!;
        if (k === "class") {
          child.className = v;
        } else if (k === "style") {
          for (const decl of v.split(";")) {
            const [sk, sv] = decl.split(":");
            if (sk && sv) child.style[sk.trim()] = sv.trim();
          }
        } else if (k.startsWith("data-")) {
          const camel = k.slice(5).replace(/-([a-z])/g, (_, ch) => ch.toUpperCase());
          child.dataset[camel] = v;
        } else {
          child.attributes[k] = v;
        }
      }
      const parent = stack[stack.length - 1]!;
      child.parentElement = parent;
      parent.children.push(child);
      if (!selfClosing) {
        stack.push(child);
      }
    }
  }
  append(...nodes: Array<MiniEl | string>): void {
    for (const n of nodes) {
      this.appendChild(typeof n === "string" ? new MiniEl("#text") : n);
    }
  }
  appendChild(node: MiniEl): MiniEl {
    if (node.tagName === "#FRAG") {
      for (const ch of node.children) {
        this.appendChild(ch);
      }
      return node;
    }
    node.parentElement = this;
    this.children.push(node);
    return node;
  }
  insertBefore(node: MiniEl, ref: MiniEl | null): MiniEl {
    node.parentElement = this;
    const idx = ref ? this.children.indexOf(ref) : -1;
    if (idx >= 0) this.children.splice(idx, 0, node);
    else this.children.push(node);
    return node;
  }
  removeChild(node: MiniEl): MiniEl {
    this.children = this.children.filter((c) => c !== node);
    if (node.parentElement === this) node.parentElement = null;
    return node;
  }
  setAttribute(k: string, v: string): void {
    this.attributes[k] = String(v);
  }
  getAttribute(k: string): string | null {
    return this.attributes[k] ?? null;
  }
  addEventListener(type: string, fn: (ev: unknown) => void): void {
    (this.listeners[type] ??= []).push(fn);
  }
  removeEventListener(type: string, fn: (ev: unknown) => void): void {
    if (this.listeners[type]) {
      this.listeners[type] = this.listeners[type]!.filter((x) => x !== fn);
    }
  }
  dispatchEvent(ev: Record<string, unknown>): boolean {
    const type = String(ev.type || "");
    const eventObj = {
      type,
      target: this,
      currentTarget: this,
      stopPropagation: () => {},
      preventDefault: () => {},
      ...ev,
    };
    let cur: MiniEl | null = this;
    while (cur) {
      for (const fn of cur.listeners[type] ?? []) {
        fn(eventObj);
      }
      if (type === "pointerdown" || type === "mousedown" || type === "click") {
        cur = ev.bubbles ? cur.parentElement : null;
      } else {
        cur = ev.bubbles === false ? null : cur.parentElement;
      }
    }
    return true;
  }
  setPointerCapture(id: number): void {
    this.capturedPointers.add(id);
  }
  hasPointerCapture(id: number): boolean {
    return this.capturedPointers.has(id);
  }
  releasePointerCapture(id: number): void {
    this.capturedPointers.delete(id);
  }
  getBoundingClientRect() {
    return this.rect;
  }
  closest(sel: string): MiniEl | null {
    let cur: MiniEl | null = this;
    while (cur) {
      if (cur.matches(sel)) return cur;
      cur = cur.parentElement;
    }
    return null;
  }
  matches(sel: string): boolean {
    const trimmed = sel.trim();
    if (trimmed.startsWith(".")) {
      return trimmed.slice(1).split(".").every((c) => this.classList.contains(c));
    }
    const attrM = /^([a-zA-Z*]*)\[([^\]=]+)(?:="([^"]*)")?\]$/.exec(trimmed);
    if (attrM) {
      const tagOk = !attrM[1] || attrM[1] === "*" || this.tagName.toLowerCase() === attrM[1].toLowerCase();
      if (!tagOk) return false;
      const attrName = attrM[2]!;
      const wantVal = attrM[3];
      if (attrName.startsWith("data-")) {
        const camel = attrName.slice(5).replace(/-([a-z])/g, (_, ch) => ch.toUpperCase());
        const actual = this.dataset[camel];
        return wantVal !== undefined ? actual === wantVal : actual !== undefined;
      }
      if (attrName === "value") {
        return wantVal !== undefined ? this.value === wantVal : Boolean(this.value);
      }
      const actualAttr = this.attributes[attrName];
      return wantVal !== undefined ? actualAttr === wantVal : actualAttr !== undefined;
    }
    return this.tagName.toLowerCase() === trimmed.toLowerCase();
  }
  querySelectorAll(sel: string): MiniEl[] {
    const out: MiniEl[] = [];
    const walk = (n: MiniEl) => {
      for (const ch of n.children) {
        if (ch.matches(sel)) out.push(ch);
        walk(ch);
      }
    };
    walk(this);
    return out;
  }
  querySelector(sel: string): MiniEl | null {
    return this.querySelectorAll(sel)[0] ?? null;
  }
  getContext(): MiniCanvasCtx {
    return this._ctx;
  }
  focus(): void {}
  select(): void {}
  remove(): void {
    if (this.parentElement) {
      this.parentElement.children = this.parentElement.children.filter((c) => c !== this);
    }
  }
}

function withMiniDom<T>(root: MiniEl, fn: () => T): T {
  const g = globalThis as Record<string, unknown>;
  const prevDoc = g.document;
  const prevWin = g.window;
  const prevRaf = g.requestAnimationFrame;
  g.document = {
    documentElement: new MiniEl("html"),
    body: root,
    createElement: (t: string) => new MiniEl(t),
    createDocumentFragment: () => new MiniEl("#FRAG"),
    createTextNode: (t: string) => {
      const e = new MiniEl("#TEXT");
      e.textContent = t;
      return e;
    },
    querySelector: (s: string) => root.querySelector(s),
    querySelectorAll: (s: string) => root.querySelectorAll(s),
    addEventListener: () => {},
    removeEventListener: () => {},
    execCommand: () => true,
    elementFromPoint: () => null,
  };
  g.window = {
    innerWidth: 1280,
    innerHeight: 800,
    devicePixelRatio: 1,
    addEventListener: () => {},
    removeEventListener: () => {},
    dispatchEvent: () => true,
  };
  g.requestAnimationFrame = (cb: () => void) => {
    cb();
    return 1;
  };
  const restore = () => {
    g.document = prevDoc;
    g.window = prevWin;
    g.requestAnimationFrame = prevRaf;
  };
  try {
    const res = fn();
    if (res && typeof (res as unknown as { then?: unknown }).then === "function") {
      return (res as unknown as Promise<unknown>).finally(restore) as T;
    }
    restore();
    return res;
  } catch (err) {
    restore();
    throw err;
  }
}

function makeRichPlasmid(): SequenceRecordTS {
  // Build 4800 bp plasmid containing EcoRI (GAATTC at 100), BamHI (GGATCC at 200), BsaI (GGTCTC at 450),
  // SnapGene #ffffff promoter, #ffff00 terminator, narrow 30bp RBS, wide 900bp CDS, plus +1 / -1 primers.
  const baseUnit = "ATGCGTACGATGCTAGCTAGTCGATC";
  const chars = Array.from(baseUnit.repeat(Math.ceil(4800 / baseUnit.length)).slice(0, 4800));
  const poke = (pos: number, seq: string) => {
    for (let i = 0; i < seq.length && pos + i < chars.length; i += 1) {
      chars[pos + i] = seq[i]!;
    }
  };
  poke(100, "GAATTC");
  poke(200, "GGATCC");
  poke(450, "GGTCTC");
  poke(2400, "AAGCTTGATATC");
  const fullSeq = chars.join("");
  const seqRows: string[] = [];
  for (let i = 0; i < fullSeq.length; i += 80) {
    seqRows.push(fullSeq.slice(i, i + 80));
  }
  return {
    id: "pWave6_Test",
    name: "pWave6_Test",
    molecule: "DNA",
    topology: "circular",
    head_op: "op_init",
    current: {
      length: 4800,
      seq: seqRows,
      sha256: "deadbeef_wave6_test",
      features: [
        {
          id: "f_white_prom",
          start: 60,
          end: 180,
          strand: 1,
          type: "promoter",
          label: "P_snap_white",
          color: "#ffffff",
          qualifiers: { color: "#ffffff" },
        },
        {
          id: "f_yellow_term",
          start: 220,
          end: 310,
          strand: -1,
          type: "terminator",
          label: "T_snap_yellow",
          color: "#ffff00",
          qualifiers: { color: "#ffff00" },
        },
        {
          id: "f_short_rbs",
          start: 330,
          end: 354,
          strand: 1,
          type: "rbs",
          label: "RBS_short",
          color: "#ccffcc",
          qualifiers: { color: "#ccffcc" },
        },
        {
          id: "f_wide_cds",
          start: 600,
          end: 1800,
          strand: 1,
          type: "CDS",
          label: "mNeonGreen_CDS",
          color: "#0284c7",
          qualifiers: { color: "#0284c7" },
        },
        {
          id: "f_origin_wrap",
          start: 4650,
          end: 50,
          strand: 1,
          type: "origin",
          label: "pMB1_ori",
          color: "#9333ea",
          qualifiers: { color: "#9333ea" },
        },
      ],
      primers: [
        {
          id: "p_fwd_1",
          name: "p_fwd_1",
          start: 580,
          end: 605,
          strand: 1,
          sequence: fullSeq.slice(580, 605),
          tail_len: 0,
          tm: 61.5,
        },
        {
          id: "p_rev_1",
          name: "p_rev_1",
          start: 1780,
          end: 1805,
          strand: -1,
          sequence: fullSeq.slice(1780, 1805),
          tail_len: 0,
          tm: 62.0,
        },
      ],
      cuts: [],
      structures_3d: [],
    },
    history: [{ op: "op_init", parents: [], tool: "import", actor: "user", timestamp_utc: "2026-11-17T00:00:00Z", summary: "init" }],
    ancestors: {},
  } as unknown as SequenceRecordTS;
}

test("Wave 6 WCAG contrast helpers, SnapGene pale normalization, curved arc labels, and zero overlapping pills", () => {
  const colors = ["#ffffff", "#ffff00", "#ccffcc", "#0f172a", "#0284c7", "#e11d48"];
  assert.equal(pickContrastingTextColor("#ffffff"), "#0F172A");
  assert.equal(pickContrastingTextColor("#ffff00"), "#0F172A");
  assert.equal(pickContrastingTextColor("#ccffcc"), "#0F172A");
  assert.equal(pickContrastingTextColor("#0f172a"), "#FFFFFF");
  assert.equal(pickContrastingTextColor("#e11d48"), "#FFFFFF");
  for (const hex of colors) {
    const paint = normalizeFeaturePaint(hex, "#FFFFFF", false, 0.96);
    const ratio = computeContrastRatio(paint.textColor, paint.effectiveFill);
    assert.ok(ratio >= 4.5, `Expected WCAG contrast >= 4.5 for ${hex}, got ${ratio.toFixed(2)}`);
  }

  const whitePaint = normalizeFeaturePaint("#ffffff", "#FFFFFF", false, 0.96);
  assert.equal(whitePaint.isPaleNormalized, true);
  assert.equal(whitePaint.borderColor, "#334155");
  assert.notEqual(whitePaint.fillColor.toLowerCase(), "#ffffff");

  const rec = makeRichPlasmid();
  const cuts = scanRestrictionSitesClient(rec, COMMON_RESTRICTION_ENZYMES);
  const circ = buildCircularLayoutGeometry(rec, {
    width: 680,
    height: 680,
    cutSites: cuts,
    labelStyle: "leader",
    darkTheme: false,
  });
  const wideArc = circ.arcs.find((a) => a.feature_id === "f_wide_cds");
  assert.ok(wideArc, "Wide CDS arc should exist");
  assert.equal(wideArc.label_mode, "curved");
  assert.ok(computeContrastRatio(wideArc.text_color, wideArc.effective_fill) >= 4.5);

  const whiteArc = circ.arcs.find((a) => a.feature_id === "f_white_prom");
  assert.ok(whiteArc);
  assert.notEqual(whiteArc.color.toLowerCase(), "#ffffff");
  assert.equal(whiteArc.stroke, "#334155");

  const shortCallout = circ.featureCallouts.find((fc) => fc.feature_id === "f_short_rbs");
  assert.ok(shortCallout, "Narrow RBS should get collision-free external leader callout");
  assert.ok(computeContrastRatio(shortCallout.textColor, shortCallout.effectiveFill) >= 4.5);

  const circCtx = new MiniCanvasCtx();
  renderCircularMapCanvas(circCtx as unknown as CanvasRenderingContext2D, circ, { darkTheme: false });
  const circSvg = renderCircularMapSvg(circ);
  assert.ok(circSvg.includes("<textPath "), "Circular SVG should render curved textPath for wide arcs");

  // Long feature label (>18 chars) on wide arc caps consistently at 18 chars across geometry, Canvas, and SVG
  const longLabelRec = structuredClone(rec);
  longLabelRec.current.features.find((f) => f.id === "f_wide_cds")!.label = "LongPromoter_1234567890";
  const longCirc = buildCircularLayoutGeometry(longLabelRec, {
    width: 680,
    height: 680,
    cutSites: cuts,
    labelStyle: "leader",
    darkTheme: false,
  });
  const longWideArc = longCirc.arcs.find((a) => a.feature_id === "f_wide_cds")!;
  assert.equal(longWideArc.label_mode, "curved");
  assert.equal(longWideArc.label, "LongPromoter_12345");
  const longCtx = new MiniCanvasCtx();
  renderCircularMapCanvas(longCtx as unknown as CanvasRenderingContext2D, longCirc, { darkTheme: false });
  const canvasJoined = longCtx.texts.join("");
  assert.ok(canvasJoined.includes("LongPromoter_12345") && !canvasJoined.includes("67890"));
  const longSvg = renderCircularMapSvg(longCirc);
  assert.ok(longSvg.includes(">LongPromoter_12345</textPath>") && !longSvg.includes("67890</textPath>"));

  // Linear map non-overlapping enzyme pills + pale SnapGene normalization
  const denseCuts = Array.from({ length: 18 }, (_, i) => ({
    enzyme: `Enz${i}`,
    cut_bp: 100 + i * 2,
    site_start: 98 + i * 2,
    site_end: 104 + i * 2,
    is_unique: true,
    cut_count: 1,
    site: "GAATTC",
  }));
  const lin = buildLinearLayoutGeometry(rec, 0, rec.current.length, 640, 320, {
    cutSites: denseCuts,
    darkTheme: false,
  });
  const visPills = lin.cutTicks.filter((c) => c.visiblePill).map((c) => c.pillBbox);
  for (let i = 0; i < visPills.length; i += 1) {
    for (let j = i + 1; j < visPills.length; j += 1) {
      const a = visPills[i]!;
      const b = visPills[j]!;
      const overlaps = !(
        a.x + a.width <= b.x ||
        b.x + b.width <= a.x ||
        a.y + a.height <= b.y ||
        b.y + b.height <= a.y
      );
      assert.equal(overlaps, false, "Linear enzyme pills must never overlap");
    }
  }
  const linCtx = new MiniCanvasCtx();
  renderLinearMapCanvas(linCtx as unknown as CanvasRenderingContext2D, lin, { darkTheme: false });
  const linSvg = renderLinearMapSvg(lin);
  assert.ok(linSvg.includes("P_snap_white") || lin.featureCallouts.some((f) => f.feature_id === "f_white_prom"));
});

test("Wave 6 Feature-to-Feature union, Primer-to-Primer amplicon, universal Shift+Click, and Alt+Drag rotation", () => {
  const rec = makeRichPlasmid();
  const store = new WorkbenchStore();
  store.openConstruct(rec, { activate: true });

  // Feature-to-Feature union across normal interval & circular origin wrap
  const unionLinear = computeFeatureUnionInterval({ start: 60, end: 180 }, { start: 220, end: 310 }, 4800, true);
  assert.deepEqual(unionLinear, [60, 310]);
  const unionWrap = computeFeatureUnionInterval({ start: 4650, end: 50 }, { start: 60, end: 180 }, 4800, true);
  assert.deepEqual(unionWrap, [4650, 180]);

  // Primer-to-Primer amplicon computation & store toggle/selectPrimerPair
  const amp = computePrimerPairAmpliconInterval(
    { start: 580, end: 605, strand: 1 },
    { start: 1780, end: 1805, strand: -1 },
    4800,
    true,
  );
  assert.deepEqual(amp, [580, 1805]);

  store.togglePrimerSelection("p_fwd_1", 1);
  store.togglePrimerSelection("p_rev_1", -1);
  assert.deepEqual(store.getState().selectedPrimers, { forwardId: "p_fwd_1", reverseId: "p_rev_1" });
  assert.deepEqual(store.getState().selection, [580, 1805]);

  // Universal Click + Shift+Click range extension
  store.setSelection([100, 101], { recordSnapshot: true });
  const ext = store.extendSelectionTo([400, 401]);
  assert.deepEqual(ext, [100, 401]);
  assert.deepEqual(store.getState().selection, [100, 401]);

  // Universal Shift+Click across CircularMapViewer & Alt+Drag ring rotation
  const root = new MiniEl("div");
  withMiniDom(root, () => {
    const circViewer = new CircularMapViewer(root, store);
    const canvas = root.querySelector(".nkl-canvas")!;
    store.setSelection([10, 11], { recordSnapshot: true });
    // Shift+mousedown extends selection rather than starting rotation
    canvas.dispatchEvent({
      type: "mousedown",
      button: 0,
      shiftKey: true,
      altKey: false,
      clientX: 480,
      clientY: 220,
    });
    canvas.dispatchEvent({ type: "mouseup" });
    assert.ok(store.getState().selection !== null && store.getState().selection![1]! !== store.getState().selection![0]!);

    // Alt+Drag rotates plasmid without changing selection
    const beforeSel = store.getState().selection;
    canvas.dispatchEvent({
      type: "mousedown",
      button: 0,
      shiftKey: false,
      altKey: true,
      clientX: 420,
      clientY: 200,
    });
    canvas.dispatchEvent({
      type: "mousemove",
      buttons: 1,
      altKey: true,
      clientX: 420,
      clientY: 340,
    });
    canvas.dispatchEvent({ type: "mouseup" });
    assert.deepEqual(store.getState().selection, beforeSel);
    circViewer.destroy();
  });
});

test("Wave 6 SequenceEditorViewer pointer-capture drag without DOM wipe, Auto Fit 10 bp, auto-scroll, and interactive enzyme lane", () => {
  const rec = makeRichPlasmid();
  const store = new WorkbenchStore();
  store.openConstruct(rec, { activate: true });

  // Auto Fit (10 bp) snaps strictly to multiples of 10 >= 20
  assert.equal(computeAutoFitBasesPerRow(460, 76, 7.8), 40);
  assert.equal(computeAutoFitBasesPerRow(680, 76, 7.8), 70);
  assert.equal(computeAutoFitBasesPerRow(940, 76, 7.8), 110);
  assert.equal(computeAutoFitBasesPerRow(120, 76, 7.8), 20);

  // Cumulative rowOffsets accounts accurately for 0-3 packed feature lanes + enzyme tracks
  const cuts = scanRestrictionSitesClient(rec, COMMON_RESTRICTION_ENZYMES);
  const layout = computeSequenceRowOffsets({
    totalLen: rec.current.length,
    charsPerRow: 80,
    features: rec.current.features,
    primers: rec.current.primers,
    cuts,
    topology: rec.topology,
    lineStepPx: 18,
    rowGapPx: 6,
    hasRuler: true,
    showFeatures: true,
    showEnzymes: true,
    showPrimers: true,
    showComplementStrand: false,
    aaTrackCount: 1,
  });
  assert.equal(layout.offsets.length, Math.ceil(4800 / 80));
  assert.ok(layout.offsets[20]! > layout.offsets[0]!);
  assert.equal(layout.findRowAtY(layout.offsets[15]! + 2), 15);

  // Mount SequenceEditorViewer with pre-selected coordinate -> auto-scrolls on mount
  store.setSelection([1600, 1640]);
  const root = new MiniEl("div");
  withMiniDom(root, () => {
    const client = new DaemonClient({ baseUrl: "http://127.0.0.1:0", token: "tok" });
    const viewer = new SequenceEditorViewer(root, store, client);
    const scrollEl = root.querySelector(".nkl-seq-scroll")!;
    assert.ok(scrollEl.scrollTop > 0, "Mounting SequenceEditorViewer should auto-scroll to active selection");

    // Jump to Cut scrolls via requestSequenceJump
    store.requestSequenceJump(2400);
    const afterJumpTop = scrollEl.scrollTop;
    assert.ok(afterJumpTop > 0);

    // Interactive enzyme badge click selects exact [site_start, site_end) recognition motif
    store.requestSequenceJump(100);
    scrollEl.scrollTop = 0;
    viewer.renderRows();
    const enzBadge = root.querySelector(".nkl-seq-enz-badge");
    assert.ok(enzBadge, "Interactive enzyme badge should render above sequence row");
    const ss = Number(enzBadge.dataset.siteStart ?? 0);
    const se = Number(enzBadge.dataset.siteEnd ?? 0);
    assert.ok(se > ss, "Enzyme badge should expose exact [site_start, site_end)");
    enzBadge.dispatchEvent({ type: "click" });
    assert.deepEqual(store.getState().selection, [ss, se]);
    assert.ok(store.getState().armedDigestEnzymes.length >= 1);

    // Continuous drag keeps viewport DOM intact (NO innerHTML wipe during drag!)
    const firstFwdLine = root.querySelector(".nkl-seq-fwd")!;
    const basesEl = firstFwdLine.querySelector(".nkl-seq-bases")!;
    basesEl.rect = { left: 0, top: 0, width: 800, height: 18, right: 800, bottom: 18 };
    const viewport = root.querySelector(".nkl-seq-viewport")!;
    const rowsBefore = [...viewport.children];
    firstFwdLine.dispatchEvent({ type: "mousedown", button: 0, clientX: 50, clientY: 10 });
    scrollEl.dispatchEvent({ type: "mousemove", buttons: 1, clientX: 250, clientY: 10 });
    const rowsMidDrag = [...viewport.children];
    assert.equal(rowsMidDrag[0], rowsBefore[0], "Active sequence row node must remain mounted during drag");
    scrollEl.dispatchEvent({ type: "mouseup" });

    viewer.destroy();
  });
});

test("Wave 6 REBASE catalog hydration, IUPAC enzyme scan, SantaLucia Tm/Ta/DMSO, Oligo TSV, Mini-HUD, and WorkspaceContext", () => {
  const rec = makeRichPlasmid();
  // Inject BsaJI motif (CCATGG fits CCNNGG)
  const seqStr = rec.current.seq.join("");
  const modified = seqStr.slice(0, 800) + "CCGCGG" + seqStr.slice(806);
  rec.current.seq = [modified];
  rec.current.sha256 = "rebase_iupac_test";

  const hydrated = setGlobalEnzymeCatalog([
    { name: "BsaJI", site: "CCNNGG", cut_5: 1, cut_3: 5, overhang_type: "5prime", is_common: true },
  ]);
  const bsajiSpec = hydrated.find((e) => e.name === "BsaJI");
  assert.ok(bsajiSpec);
  const cuts = scanRestrictionSitesClient(rec, hydrated);
  const bsajiHit = cuts.find((c) => c.enzyme === "BsaJI" && c.site_start === 800);
  assert.ok(bsajiHit, "IUPAC degenerate site CCNNGG should match CCGCGG at pos 800");
  assert.equal(bsajiHit.site_end, 806);

  // REBASE preset alignment ("six_cutters" & "type_iis")
  const sixSpecs = getEffectiveEnzymeSpecs([], "six_cutters");
  assert.ok(sixSpecs.length > 0 && sixSpecs.every((s) => s.site.length === 6));
  const typeIisSpecs = getEffectiveEnzymeSpecs([], "type_iis");
  assert.ok(typeIisSpecs.some((s) => s.name === "BsaI"));
  const sixCuts = filterRestrictionCutsByPreset(cuts, "six_cutters");
  assert.ok(sixCuts.some((c) => c.enzyme === "EcoRI"));
  const typeIisCuts = filterRestrictionCutsByPreset(cuts, "type_iis");
  assert.ok(typeIisCuts.length > 0 && typeIisCuts.every((c) => c.enzyme === "BsaI"));

  // SantaLucia Tm & Polymerase Ta + DMSO shift
  const oligo = "ATGACCATGATTACGCCAAGC";
  const tmQ5 = computeSantaLuciaTm(oligo, { naMm: 50, mgMm: 2.0, dntpMm: 0.2, primerConcNm: 500 });
  const taQ5 = computeRecommendedTa(tmQ5, tmQ5 + 1.5, "Q5", 0);
  const taQ5Dmso = computeRecommendedTa(tmQ5, tmQ5 + 1.5, "Q5", 3);
  assert.ok(tmQ5 > 50 && tmQ5 < 75);
  assert.ok(Math.abs(taQ5 - taQ5Dmso - 1.8) < 0.25, "3% DMSO shifts Ta by -1.8 °C (-0.6 °C / % DMSO)");

  const tsv = exportPrimersToTsv(
    [{ id: "p1", name: "oLong", start: 0, end: 70, strand: 1, sequence: "A".repeat(68), tail_len: 40, tm: 66.4 }],
    "pWave6_Test",
  );
  assert.ok(tsv.includes("PAGE\t25nmol_Ultramer"));

  // Selection Mini-HUD formatting & WorkspaceContext enrichment
  const metrics = computeSelectionMetrics(modified, [599, 644], rec.current.features, true, 1)!;
  const hudStr = formatSelectionHudSummary(metrics, 1);
  assert.ok(hudStr.includes("600..644") && hudStr.includes("45 bp") && hudStr.includes("15 aa") && hudStr.includes("Tm "));

  const store = new WorkbenchStore();
  store.openConstruct(rec, { activate: true });
  store.togglePrimerSelection("p_fwd_1", 1);
  store.setSelection([100, 140], { selectionStrand: -1 });
  const wsCtx = store.toWorkspaceContext();
  assert.equal(wsCtx.selection_strand, -1);
  assert.equal(wsCtx.confirm_policy, "autonomous_tracked");
  assert.ok(wsCtx.open_records && typeof wsCtx.open_records === "object");
  const summary = wsCtx.selection_summary!;
  assert.equal(summary.start_1based, 101);
  assert.equal(summary.end_1based, 140);
  assert.equal(summary.length_bp, 40);
  const pDetails = wsCtx.selected_primer_details;
  assert.equal(pDetails.length, 1);
  assert.equal(pDetails[0]!.id, "p_fwd_1");
});

test("Wave 6 TraceAlignmentViewer 4-color ABIF chromatogram, double-peak discrepancy jump, and hiding __nkl_abif_trace", () => {
  const baseRec = makeRichPlasmid();
  const basecalls = "ACGTACGTACGTACGTACGTACGTACGTACGT";
  const traceLen = 320;
  const traceA = Array.from({ length: traceLen }, (_, i) => (i % 10 === 5 ? 900 : 80));
  const traceC = Array.from({ length: traceLen }, (_, i) => (i % 10 === 6 ? 850 : 60));
  const traceG = Array.from({ length: traceLen }, (_, i) => (i % 10 === 7 ? 880 : 50));
  const traceT = Array.from({ length: traceLen }, (_, i) => (i % 10 === 8 ? 870 : 40));
  const phred = Array.from({ length: basecalls.length }, (_, i) => (i < 4 || i > 27 ? 12 : 42));
  phred[15] = 16;
  const peakLoc = Array.from({ length: basecalls.length }, (_, i) => i * 10 + 5);

  const tracePayload = {
    schema: "nklabif/1.0",
    format: "ab1",
    sample_id: "Sanger_Read_F",
    dye_order: "GATC",
    basecalls,
    phred,
    peak_locations: peakLoc,
    trace_len: traceLen,
    trim_start: 4,
    trim_end: 28,
    trace_a: traceA,
    trace_c: traceC,
    trace_g: traceG,
    trace_t: traceT,
    double_peaks: [
      { pos: 12, primary_base: "A", secondary_base: "G", iupac_call: "R", ratio: 0.34, phred: 28, in_trimmed: true },
      { pos: 20, primary_base: "C", secondary_base: "T", iupac_call: "Y", ratio: 0.14, phred: 40, in_trimmed: true },
    ],
  };

  const traceRec: SequenceRecordTS = {
    ...baseRec,
    current: {
      ...baseRec.current,
      length: basecalls.length,
      seq: [basecalls],
      features: [
        ...baseRec.current.features,
        {
          id: "__nkl_abif_trace",
          start: 0,
          end: basecalls.length,
          strand: 1,
          type: "abif_trace",
          label: "Sanger Trace QC",
          color: "#000000",
          qualifiers: { abif_trace: tracePayload },
        } as unknown as SequenceRecordTS["current"]["features"][number],
      ],
    },
  };

  // __nkl_abif_trace must NOT clutter map arcs, linear arrows, or sequence feature tracks
  const circ = buildCircularLayoutGeometry(traceRec, { width: 420, height: 420 });
  assert.equal(circ.arcs.some((a) => a.feature_id === "__nkl_abif_trace"), false);
  const lin = buildLinearLayoutGeometry(traceRec, 0, basecalls.length, 420, 240);
  assert.equal(lin.arrows.some((a) => a.feature_id === "__nkl_abif_trace"), false);
  const rows = buildSequenceRows(traceRec, { charsPerRow: 40 });
  assert.equal(rows.rows.some((r) => r.feature_spans.some((f) => f.feature_id === "__nkl_abif_trace")), false);

  const extracted = extractAbifTraceData(traceRec)!;
  assert.ok(extracted);
  const discrepancies = listTraceDiscrepancies(extracted);
  assert.deepEqual(discrepancies, [12, 15], "Only >=25% double-peak (pos 12) and low-Q trimmed base (pos 15) flagged");
  assert.equal(stepDiscrepancyIndex(discrepancies, 5, 1), 12);
  assert.equal(stepDiscrepancyIndex(discrepancies, 12, 1), 15);
  assert.equal(stepDiscrepancyIndex(discrepancies, 15, -1), 12);

  const geom = buildChromatogramStripGeometry(extracted, { width: 640, height: 162, startBp: 0, visibleBases: 32, selectedBp: 12 });
  assert.equal(geom.channels.length, 4);
  const canvasEl = new MiniEl("canvas");
  renderChromatogramCanvas(canvasEl as unknown as HTMLCanvasElement, geom, "light");
  assert.ok(canvasEl._ctx.texts.includes("R"));
  const svg = renderChromatogramSvg(geom);
  assert.ok(svg.includes("<path d="));

  const store = new WorkbenchStore();
  store.openConstruct(traceRec, { activate: true });
  const root = new MiniEl("div");
  withMiniDom(root, () => {
    const viewer = new TraceAlignmentViewer(root, store);
    const nextBtn = root.querySelector('[data-testid="trace-next-discrepancy"]')!;
    nextBtn.dispatchEvent({ type: "click" });
    assert.deepEqual(store.getState().selection, [12, 13]);
    nextBtn.dispatchEvent({ type: "click" });
    assert.deepEqual(store.getState().selection, [15, 16]);
    viewer.destroy();
  });
});

test("Wave 6 context_menu bug fixes, PrimerPcrBar tool_id/polymerase forwarding, and Fred Selection Chip + Agent Doctor modal", async () => {
  const rec = makeRichPlasmid();
  const store = new WorkbenchStore();
  store.openConstruct(rec, { activate: true });
  store.setTools([
    { tool_id: "pcr", name: "PCR", summary: "PCR" },
    { tool_id: "digest", name: "Digest", summary: "Digest" },
  ] as unknown as WorkbenchStore["getState"] extends () => infer S
    ? S extends { tools: infer T }
      ? T
      : never
    : never);

  // Bug 1, 2, 3 in context_menu + Wave 6 actions
  store.setSelection([0, 30]);
  store.openContextMenu({
    x: 20,
    y: 20,
    constructId: rec.id,
    bp: 100,
    featureId: null,
    primerId: null,
    enzyme: "EcoRI",
    targetKind: "enzyme",
  });
  const enzDesc = buildContextMenuDescriptor(store.getState());
  assert.ok(enzDesc.items.some((i) => i.id === "select_recognition_site"));
  assert.ok(enzDesc.items.some((i) => i.id === "compatible_end_enzymes"));
  assert.ok(enzDesc.items.some((i) => i.id === "diagnostic_digest"));

  let calledToolIds: string[] = [];
  let calledDoctorAgents: string[] = [];
  let pcrSettingsSeen: Record<string, unknown> | null = null;
  let wizardCalls: Array<{ id: string; payload: Record<string, unknown> }> = [];
  let failPcrToolOnce = false;
  const mockClient = {
    invokeTool: async (toolId: string, _input: unknown, settings?: Record<string, unknown>) => {
      calledToolIds.push(toolId);
      if (toolId === "pcr") {
        pcrSettingsSeen = settings ?? {};
        if (failPcrToolOnce) {
          failPcrToolOnce = false;
          throw new Error("pcr tool unavailable; fallback to pcr_primer wizard");
        }
      }
      return {
        status: "ok",
        output: { record: rec, fragments: [{ length_bp: 1200 }, { length_bp: 3600 }] },
        warnings: [],
      };
    },
    runWizard: async (wizardId: string, payload: Record<string, unknown>) => {
      wizardCalls.push({ id: wizardId, payload });
      return {
        ok: true,
        constructs: [rec],
        artifacts: [],
      };
    },
    runAgentDoctor: async (agentName: string) => {
      calledDoctorAgents.push(agentName);
      return {
        agent: agentName,
        ready: false,
        binary_found: true,
        binary_path: "/usr/bin/agy",
        credentials_ok: false,
        credentials_detail: "OAuth session missing inside bwrap",
        mcp_ok: true,
        login_commands: ["agy", "export GEMINI_API_KEY=..."],
      };
    },
    listAgents: async () => ({ active_agent: "agy-flash", agents: [], count: 0 }),
  } as unknown as DaemonClient;

  const root = new MiniEl("div");
  await withMiniDom(root, async () => {
    // Test translate_region & inspect_primer_pcr & handleDigestEnzyme using t.tool_id
    const menu = new SequenceContextMenu(root, store, mockClient);
    (menu as unknown as {
      executeAction: (...args: unknown[]) => void;
    }).executeAction("translate_region", store.getState(), store.getState().contextMenu, rec, null, null, 0, 12, "ATGCGTACGATG");
    assert.ok(
      store.getState().toasts.some((t) => t.message.includes("Translated 4 aa") && t.message.includes("MRTM")),
      "translate_region must use frames[0].protein rather than undefined amino_acids",
    );

    const p1 = rec.current.primers[0]!;
    (menu as unknown as {
      executeAction: (...args: unknown[]) => void;
    }).executeAction("inspect_primer_pcr", store.getState(), store.getState().contextMenu, rec, null, p1, 0, 12, "");
    assert.equal(store.getState().layout.activePrimaryPane, "primers", 'Must switch to "primers", not "primer_pcr"');

    // start_gibson_soe opens registered "gibson_hifi" wizard ID (never "gibson")
    (menu as unknown as {
      executeAction: (...args: unknown[]) => void;
    }).executeAction("start_gibson_soe", store.getState(), store.getState().contextMenu, rec, null, null, 10, 80, "");
    assert.equal(store.getState().wizardHost.activeWizardId, "gibson_hifi");
    store.closeWizardHost();

    // PrimerPcrBar uses tool_id and forwards Polymerase, Ta, DMSO %, Tm/salt, cycles & phosphorylation
    const pcrHost = new MiniEl("div");
    const pcrBar = new PrimerPcrBar(pcrHost, store, mockClient);
    store.selectPrimerPair("p_fwd_1", "p_rev_1");
    store.setPcrSettings({
      polymerase: "Phusion",
      dmsoPct: 2.0,
      annealingTempMode: "manual",
      annealingTempC: 64.5,
      tmMethod: "santalucia1998",
      saltCorrection: "owczarzy2008",
      cycles: 32,
      phosphorylatePrimers: true,
    });
    const simBtn = pcrHost.querySelector('[data-testid="pcr-simulate-btn"]')!;
    simBtn.dispatchEvent({ type: "click" });
    await new Promise((r) => setTimeout(r, 10));
    assert.ok(calledToolIds.includes("pcr"));
    assert.equal(pcrSettingsSeen?.polymerase, "Phusion");
    assert.equal(pcrSettingsSeen?.dmso_pct, 2.0);
    assert.equal(pcrSettingsSeen?.annealing_temp_c, 64.5);
    assert.equal(pcrSettingsSeen?.tm_method, "santalucia1998");
    assert.equal(pcrSettingsSeen?.salt_correction, "owczarzy2008");
    assert.equal(pcrSettingsSeen?.cycles, 32);
    assert.equal(pcrSettingsSeen?.phosphorylate_primers, true);

    // When direct PCR tool fails, pcr_primer wizard fallback also receives full pcrToolSettings
    failPcrToolOnce = true;
    simBtn.dispatchEvent({ type: "click" });
    await new Promise((r) => setTimeout(r, 15));
    const pcrWizCall = wizardCalls.find((w) => w.id === "pcr_primer");
    assert.ok(pcrWizCall, "pcr_primer wizard fallback should be called");
    const wizPatch = pcrWizCall.payload.settings_patch as Record<string, unknown>;
    const wizInputs = pcrWizCall.payload.inputs as Record<string, unknown>;
    assert.equal(wizPatch?.polymerase, "Phusion");
    assert.equal(wizPatch?.annealing_temp_c, 64.5);
    assert.equal(wizPatch?.dmso_pct, 2.0);
    assert.equal(wizPatch?.tm_method, "santalucia1998");
    assert.equal(wizPatch?.salt_correction, "owczarzy2008");
    assert.equal(wizPatch?.cycles, 32);
    assert.equal(wizPatch?.phosphorylate_primers, true);
    assert.equal(wizInputs?.annealing_temp_c, 64.5);
    pcrBar.destroy();
    menu.destroy();

    // FredDockPanel dismissible Active Selection chip + Agent Connection & Login Setup modal
    const fredHost = new MiniEl("div");
    store.setAgents(
      [{ name: "agy-flash", label: "agy-flash", driver: "agy_cli", ready: false, detail: "Auth needed" } as never],
      "agy-flash",
    );
    store.setSelection([120, 180]);
    const fredPanel = new FredDockPanel(fredHost, store, mockClient, () => null);
    const chip = fredHost.querySelector('[data-testid="fred-selection-chip"]')!;
    assert.equal(chip.hidden, false);
    assert.ok(chip.innerHTML.includes("121..180"));
    const dismissBtn = chip.querySelector('[data-testid="fred-selection-chip-dismiss"]')!;
    dismissBtn.dispatchEvent({ type: "click" });
    assert.equal(store.getState().selectionChipDismissed, true);

    const setupBtn = fredHost.querySelector('[data-testid="fred-agent-setup-btn"]')!;
    setupBtn.dispatchEvent({ type: "click" });
    await new Promise((r) => setTimeout(r, 15));
    assert.ok(calledDoctorAgents.includes("agy-flash"));
    const modal = fredHost.querySelector('[data-testid="agent-doctor-modal"]');
    assert.ok(modal, "Agent Connection & Login Setup modal should open cleanly");
    const recheckBtn = fredHost.querySelector('[data-testid="agent-doctor-recheck"]')!;
    recheckBtn.dispatchEvent({ type: "click" });
    await new Promise((r) => setTimeout(r, 15));
    assert.equal(calledDoctorAgents.length, 2);
    fredPanel.destroy();
  });

  // applyFredEvent activates newly opened constructs even when another construct was already active,
  // and resolveConstructId matches stored constructPaths / stems.
  const store2 = new WorkbenchStore();
  store2.openConstruct(rec, { path: "pInitial.nkl", activate: true });
  const recSecond: SequenceRecordTS = {
    ...rec,
    id: "ligated_product",
    name: "pBAD24_Hcp2_only",
  };
  store2.applyFredEvent({
    type: "tool_call_finished",
    call_id: "call_open_1",
    tool_id: "ui_control",
    status: "ok",
    duration_ms: 1.5,
    step: 1,
    result: {
      output: {
        action: "open_construct",
        record: recSecond,
        resolved_path: "pBAD24.nkl",
      },
    },
  } as unknown as Parameters<WorkbenchStore["applyFredEvent"]>[0]);
  assert.equal(store2.getState().activeConstructId, "ligated_product");
  assert.equal(store2.getState().constructPaths.ligated_product, "pBAD24.nkl");

  store2.applyUiCommand({ action: "select_construct", construct_id: "pInitial" });
  assert.equal(store2.getState().activeConstructId, rec.id);
  store2.applyUiCommand({ action: "select_construct", construct_id: "pBAD24.nkl" });
  assert.equal(store2.getState().activeConstructId, "ligated_product");

  const recThird: SequenceRecordTS = {
    ...rec,
    id: "pThird",
    name: "pThird",
  };
  store2.applyFredEvent({ type: "construct_updated", record: recThird });
  assert.equal(store2.getState().activeConstructId, "pThird");
});
