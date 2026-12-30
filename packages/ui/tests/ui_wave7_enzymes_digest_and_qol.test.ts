// Wave 7 UI tests: standard 47-enzyme subset, Dam/Dcm badges, ch-aligned enzymes, cut preview, 1..N digest, inheritance & QoL.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import assert from "node:assert/strict";
import test from "node:test";

import { DaemonClient } from "../src/api/client.ts";
import { FredDockPanel } from "../src/components/fred/fred_dock.ts";
import { MenuBar } from "../src/components/shell/menu_bar.ts";
import { DockWorkspace, formatSelectionHudSummary } from "../src/components/tabs/dock_workspace.ts";
import type { SequenceRecordTS } from "../src/generated/schemas.ts";
import { computeSelectionMetrics } from "../src/state/selection_math.ts";
import { WorkbenchStore } from "../src/state/store.ts";
import { extractGelBandConstruct } from "../src/viewers/gel_viewer.ts";
import {
  COMMON_RESTRICTION_ENZYMES,
  STANDARD_CLONING_RESTRICTION_ENZYMES,
  scanRestrictionSitesClient,
  SequenceEditorViewer,
  setGlobalEnzymeSets,
} from "../src/viewers/sequence_editor.ts";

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
  fill() {}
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
  clientWidth = 820;
  clientHeight = 520;
  scrollTop = 0;
  scrollHeight = 1200;
  width = 820;
  height = 520;
  title = "";
  placeholder = "";
  rows = 3;
  min = "";
  max = "";
  step = "";
  rect = { left: 0, top: 0, width: 720, height: 360, right: 720, bottom: 360 };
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
    const stack: MiniEl[] = [this];
    const tagRe = /<(\/?)([a-zA-Z0-9-]+)([^>]*?)>|([^<]+)/g;
    let m: RegExpExecArray | null;
    while ((m = tagRe.exec(this._innerHTML)) !== null) {
      if (m[4] !== undefined) {
        const txt = m[4];
        for (const anc of stack) anc.textContent += txt;
        continue;
      }
      const isClose = m[1] === "/";
      const tag = (m[2] ?? "").toUpperCase();
      if (isClose) {
        if (stack.length > 1) stack.pop();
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
        if (k === "class") child.className = v;
        else if (k === "style") {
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
      if (!selfClosing) stack.push(child);
    }
  }
  append(...nodes: Array<MiniEl | string>): void {
    for (const n of nodes) {
      this.appendChild(typeof n === "string" ? new MiniEl("#text") : n);
    }
  }
  appendChild(node: MiniEl): MiniEl {
    if (node.tagName === "#FRAG") {
      for (const ch of node.children) this.appendChild(ch);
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
      for (const fn of cur.listeners[type] ?? []) fn(eventObj);
      cur = ev.bubbles === false ? null : cur.parentElement;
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

function makeWave7Construct(id = "pW7_Test", name = "pW7_Test"): SequenceRecordTS {
  // Embed EcoRI (GAATTC at 40), Dam-blocked XbaI (TCTAGATC at 90), BamHI (GGATCC at 160), HindIII (AAGCTT at 240)
  const chars = Array.from("ATGCGTACGATCGATGCTAGCATCGATCGATCGTAGCATCG".repeat(12).slice(0, 480));
  const poke = (pos: number, s: string) => {
    for (let i = 0; i < s.length && pos + i < chars.length; i += 1) chars[pos + i] = s[i]!;
  };
  poke(40, "GAATTC");
  poke(90, "TCTAGATC"); // XbaI site TCTAGA overlapping Dam GATC (92..96)
  poke(160, "GGATCC");
  poke(240, "AAGCTT");
  const full = chars.join("");
  const seqRows: string[] = [];
  for (let i = 0; i < full.length; i += 80) seqRows.push(full.slice(i, i + 80));
  return {
    id,
    name,
    molecule: "DNA",
    topology: "circular",
    current: {
      length: full.length,
      seq_sha256: "w7test",
      seq: seqRows,
      features: [
        {
          id: "cds_main",
          type: "CDS",
          label: "ReporterCDS",
          start: 100,
          end: 360,
          strand: 1,
          qualifiers: { codon_start: ["1"] },
        },
      ],
      primers: [
        {
          id: "int_primer",
          name: "IntPrimer",
          start: 180,
          end: 202,
          strand: 1,
          sequence: full.slice(180, 202),
        },
      ],
      structures_3d: [
        {
          id: "pdb_ref",
          source: "rcsb",
          accession: "1GFL",
          chain: "A",
          dna_start: 120,
          dna_end: 320,
          residue_offset: 1,
        },
      ],
    },
    history: {
      schema_version: 2,
      head: "n1",
      nodes: [
        {
          op_id: "n1",
          parent_ids: [],
          operation: "import",
          summary: "test plasmid",
          timestamp_utc: "2026-11-17T00:00:00Z",
          actor: "user",
          tool_id: "import",
          patch: { seq_ops: [], feature_ops: [], metadata_ops: [] },
        },
      ],
    },
  };
}

test("Wave 7 enzyme subset default (47), Dam/Dcm blocking badge, ch-aligned enzymes, cut preview, and 1..N digest", () => {
  const store = new WorkbenchStore();
  assert.equal(store.getState().enzymePreset, "standard_cloning");
  assert.equal(STANDARD_CLONING_RESTRICTION_ENZYMES.length, 47);

  // Register custom enzyme set dynamically and test preset switching
  setGlobalEnzymeSets([
    { id: "lab_custom", label: "Lab Custom", source: "custom", count: 2, enzymes: ["EcoRI", "HindIII"] },
  ]);

  const rec = makeWave7Construct();
  store.openConstruct(rec, { activate: true });

  // Dam/Dcm methylation awareness: XbaI overlapping GATC at 90..96 is flagged dam_blocked
  const damPlusCuts = scanRestrictionSitesClient(rec, COMMON_RESTRICTION_ENZYMES);
  const xbaCutPlus = damPlusCuts.find((c) => c.enzyme === "XbaI");
  assert.ok(xbaCutPlus);
  assert.equal(xbaCutPlus.dam_blocked, true);
  const ecoCut = damPlusCuts.find((c) => c.enzyme === "EcoRI");
  assert.ok(ecoCut);
  assert.equal(Boolean(ecoCut.dam_blocked), false);

  // Plain click replaces armed enzymes ([EcoRI] -> [BamHI]); Ctrl+Click (additive) arms 3+ enzymes
  store.armDigestEnzyme("EcoRI");
  assert.deepEqual(store.getState().armedDigestEnzymes, ["EcoRI"]);
  store.armDigestEnzyme("BamHI");
  assert.deepEqual(store.getState().armedDigestEnzymes, ["BamHI"]);
  store.armDigestEnzyme("EcoRI", { additive: true });
  store.armDigestEnzyme("HindIII", { additive: true });
  assert.deepEqual(store.getState().armedDigestEnzymes, ["BamHI", "EcoRI", "HindIII"]);
  store.disarmDigestEnzyme("EcoRI");
  assert.deepEqual(store.getState().armedDigestEnzymes, ["BamHI", "HindIII"]);

  // Mount SequenceEditorViewer -> verify ch-positioned badge, dam_plus -> dam_minus badge toggle, & local cleavage preview box
  const root = new MiniEl("div");
  withMiniDom(root, () => {
    store.armDigestEnzyme("EcoRI");
    store.setSelection([40, 46]); // select EcoRI site 40..46
    const viewer = new SequenceEditorViewer(root, store, new DaemonClient("http://127.0.0.1:8765"));
    const badges = root.querySelectorAll(".nkl-seq-enz-badge");
    assert.ok(badges.length > 0);
    assert.ok(badges.some((b) => String(b.style.left || "").endsWith("%") || String(b.style.left || "").endsWith("ch")));
    assert.ok(root.querySelectorAll(".nkl-enz-methyl").length > 0, "dam_plus should show M badge");

    const preview = root.querySelector(".nkl-seq-enz-cut-preview");
    assert.ok(preview, "Selecting/arming an enzyme site must show local 5'/3' dual-strand cut preview");
    const cards = root.querySelectorAll(".nkl-cut-preview-card");
    assert.ok(cards.length >= 1);

    // Switching to dam_minus clears the Dam/Dcm block indicator
    store.setDamDcmHostMode("dam_minus");
    assert.equal(root.querySelectorAll(".nkl-enz-methyl").length, 0);
    viewer.destroy();
  });

  // Virtual gel band excision inherits partial CDS + internal primer + 3D link
  const excised = extractGelBandConstruct(rec, {
    laneIndex: 1,
    laneName: "EcoRI+HindIII",
    sizeBp: 200,
    cutEnzymes: ["EcoRI", "HindIII"],
  });
  assert.equal(excised.topology, "linear");
  assert.ok(
    excised.current.features.some(
      (f) => f.type === "CDS" && Boolean(f.qualifiers && (f.qualifiers as Record<string, unknown>).partial),
    ),
  );
  assert.equal(excised.current.primers.length, 1);
  assert.equal(excised.current.structures_3d.length, 1);
});

test("Wave 7 Bonus QoL: duplicate tab disambiguation, Selection HUD 0/1-based + Copy, Fred thinking mode & file pills", () => {
  const store = new WorkbenchStore();
  const client = new DaemonClient("http://127.0.0.1:8765");

  const recA = makeWave7Construct("pBAD24_dir1", "pBAD24");
  const recB = makeWave7Construct("pBAD24_dir2", "pBAD24");
  store.openConstruct(recA, { activate: true, path: "dir1/pBAD24.dna" });
  store.openConstruct(recB, { activate: false, path: "dir2/pBAD24.dna" });

  // Selection HUD summary includes both 1-based and 0-based coordinates
  store.setSelection([99, 180], { selectionStrand: 1 });
  const metrics = computeSelectionMetrics(recA.current.seq.join(""), [99, 180], recA.current.features, true, 1)!;
  const hudSummary = formatSelectionHudSummary(metrics, 1);
  assert.ok(hudSummary.includes("100..180") && hudSummary.includes("[99, 180)"));

  const root = new MiniEl("div");
  withMiniDom(root, () => {
    // 1. MenuBar duplicate construct tab disambiguation
    const menuHost = new MiniEl("div");
    const menuBar = new MenuBar(menuHost, store, client, {
      onOpenSettings: () => {},
      onTriggerUpload: () => {},
      onSave: () => {},
    });
    const disambigs = menuHost.querySelectorAll(".nkl-tab-disambig");
    assert.ok(disambigs.length >= 1, "Duplicate open construct names should render disambiguation tags");
    assert.ok(disambigs.some((d) => d.textContent.includes("dir1/pBAD24.dna") || d._innerHTML.includes("dir1")));
    menuBar.destroy();

    // 2. DockWorkspace Selection HUD Copy + Design Primers buttons
    const wsHost = new MiniEl("div");
    const workspace = new DockWorkspace(wsHost, store, client);
    assert.ok(wsHost.querySelector('[data-hud-action="copy-seq"]'));
    assert.ok(wsHost.querySelector('[data-hud-action="copy-revcomp"]'));
    assert.ok(wsHost.querySelector('[data-hud-action="design-primers"]'));
    workspace.destroy();

    // 3. FredDockPanel Off|Fast|Auto|Deep selector, live elapsed timer, and clickable saved-file pills
    const fredHost = new MiniEl("div");
    const fredPanel = new FredDockPanel(fredHost, store, client, () => null);
    const switcher = fredHost.querySelector('[data-testid="fred-thinking-mode-switcher"]');
    assert.ok(switcher);
    const modeBtns = fredHost.querySelectorAll(".nkl-thinking-mode-btn");
    assert.equal(modeBtns.length, 4);
    const deepBtn = modeBtns.find((b) => b.dataset.thinkingMode === "deep");
    assert.ok(deepBtn);
    deepBtn.dispatchEvent({ type: "click", bubbles: true });
    assert.equal(store.getState().fred.thinkingMode, "deep");

    // Simulate streaming turn -> verify elapsed timer pill
    store.prepareFredPrompt("Clone insert");
    assert.ok(fredHost.querySelector('[data-testid="fred-elapsed-timer"]'));

    // Simulate completed tool call returning output_path -> verify clickable saved-file pill
    store.applyFredEvent({
      type: "tool_call_started",
      call_id: "tc_conv_1",
      tool_id: "convert",
      arguments: { output_path: "out/clone.dna" },
      step: 1,
    });
    store.applyFredEvent({
      type: "tool_call_finished",
      call_id: "tc_conv_1",
      tool_id: "convert",
      status: "ok",
      result: { output: { output_path: "out/clone.dna" } },
      duration_ms: 12,
      step: 1,
    });
    store.applyFredEvent({
      type: "assistant_done",
      content: "Saved clone.",
      steps: 1,
      tool_calls_count: 1,
      usage: {},
    });
    const pills = fredHost.querySelectorAll(".nkl-fred-file-pill");
    assert.equal(pills.length, 1);
    assert.equal(pills[0]!.dataset.savedPath, "out/clone.dna");
    fredPanel.destroy();
  });
});
