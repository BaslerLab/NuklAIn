// Wave 5 tests for TOML viewer rendering, 2-click enzyme pill digest, 9 context menus, O(N) markdown + DNA fold, pedigree provenance, pilot->scale helpers, and UI layout audit.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import assert from "node:assert/strict";
import test from "node:test";

import { renderFredMarkdown } from "../src/components/fred/markdown_render.ts";
import { buildContextMenuDescriptor } from "../src/components/sequence/context_menu.ts";
import { computeTwoClickDigestPreview } from "../src/components/sequence/digest_bar.ts";
import {
  extractFirstPilotTarget,
  isScalablePilotWizard,
} from "../src/components/wizards/wizard_host_modal.ts";
import { runUiAudit } from "../src/diagnostics/ui_inspector.ts";
import type {
  FeatureTS,
  PrimerTS,
  SequenceRecordTS,
  UiConfigBundleTS,
  WizardManifestTS,
} from "../src/generated/schemas.ts";
import {
  applyUiConfigToDocument,
  createDefaultUiConfig,
  WorkbenchStore,
} from "../src/state/store.ts";
import {
  buildCircularLayoutGeometry,
  hitTestCircularMap,
} from "../src/viewers/circular_map.ts";
import { extractGelBandConstruct } from "../src/viewers/gel_viewer.ts";
import {
  buildPedigreeSubwayLayout,
  computeClientProvenanceSpans,
} from "../src/viewers/history_dag.ts";
import {
  buildLinearLayoutGeometry,
  hitTestLinearMap,
} from "../src/viewers/linear_map.ts";
import {
  buildSequenceRows,
  resolveFeatureDisplayColor,
} from "../src/viewers/sequence_editor.ts";

function chunkSeq(seq: string, width = 80): string[] {
  const out: string[] = [];
  for (let i = 0; i < seq.length; i += width) {
    out.push(seq.slice(i, i + width));
  }
  return out;
}

function makeConstruct(opts?: {
  id?: string;
  topology?: "circular" | "linear";
  seq?: string;
  features?: FeatureTS[];
  primers?: PrimerTS[];
}): SequenceRecordTS {
  // Embed EcoRI (GAATTC) at offset 20 and BamHI (GGATCC) at offset 220 in a 420 bp plasmid
  const filler = "ATCGATCGTA".repeat(20);
  const rawSeq =
    opts?.seq ??
    `${filler.slice(0, 20)}GAATTC${filler.slice(0, 194)}GGATCC${filler.slice(0, 194)}`;
  const features: FeatureTS[] = opts?.features ?? [
    {
      id: "feat_cds_1",
      type: "CDS",
      label: "gfp",
      start: 40,
      end: 180,
      strand: 1,
      qualifiers: {},
    },
    {
      id: "feat_prom_1",
      type: "promoter",
      label: "Ptet",
      start: 240,
      end: 310,
      strand: 1,
      qualifiers: {},
    },
  ];
  const primers: PrimerTS[] = opts?.primers ?? [
    {
      id: "pr_fwd_1",
      name: "oNKL_F1",
      sequence: "GAATTCATGCGTAAAGGA",
      start: 20,
      end: 38,
      strand: 1,
      tail_len: 0,
      tm: 58.2,
    },
  ];
  return {
    schema: "nkl/1.0",
    id: opts?.id ?? "pNKL_Wave5_Test",
    name: "pNKL_Wave5_Test",
    molecule: "DNA",
    topology: opts?.topology ?? "circular",
    head_op: "op_0001",
    current: {
      length: rawSeq.length,
      sha256: "sha256:" + "a".repeat(64),
      seq: chunkSeq(rawSeq),
      features,
      primers,
      structures_3d: [],
      methylation: {},
      notes: null,
    },
    ancestors: {
      anc_vec: {
        name: "pVec_Parent",
        topology: "circular",
        length: 220,
        origin: "workspace:pVec_Parent.nkl",
        seq: chunkSeq(rawSeq.slice(0, 220)),
      },
      anc_ins: {
        name: "gfp_insert",
        topology: "linear",
        length: rawSeq.length - 220,
        origin: "workspace:gfp_insert.nkl",
        seq: chunkSeq(rawSeq.slice(220)),
      },
    },
    history: [
      {
        op: "op_0001",
        tool: "gibson",
        actor: "wizard",
        ts: "2026-11-16T12:00:00Z",
        parents: [],
        params: {
          overlaps_bp: 20,
          junctions: [220],
        },
        inputs: {},
        patch: { kind: "summary", delta_bp: 0, affected_ranges: [[0, rawSeq.length]] },
      },
    ],
  };
}

test("Wave 5 TOML defaults, live CSS vars, recolorFeatures, and ui_control actions", () => {
  const store = new WorkbenchStore();
  const initState = store.getState();
  assert.equal(initState.showComplementStrand, false);
  assert.equal(initState.layout.activityRailOpen, true);
  assert.equal(initState.layout.viewTabsPosition, "bottom");

  const rec = makeConstruct();
  store.openConstruct(rec);

  const bundle: UiConfigBundleTS = createDefaultUiConfig();
  bundle.palettes.feature_colors.CDS = "#e11d48";
  bundle.sequence_view.show_complement_strand = true;
  bundle.sequence_view.font_size_px = 15;
  bundle.circular_map.ring_stroke_px = 4;
  bundle.circular_map.feature_arc_width_px = 18;
  bundle.linear_map.lane_height_px = 26;
  bundle.linear_map.ruler_y_px = 54;

  const cssVars = new Map<string, string>();
  applyUiConfigToDocument(bundle, {
    style: {
      setProperty(k, v) {
        cssVars.set(k, v);
      },
    },
  });
  assert.equal(cssVars.get("--nkl-rail-width"), "44px");
  assert.equal(cssVars.get("--nkl-flyout-width"), "260px");
  assert.equal(cssVars.get("--nkl-seq-font-size"), "15px");
  assert.equal(cssVars.get("--nkl-selection-fill"), "#0ea5e9");

  store.applyUiConfig(bundle);
  assert.equal(store.getState().showComplementStrand, true);

  store.applyUiCommand({
    action: "color_features",
    construct_id: rec.id,
    feature_ids: ["feat_cds_1"],
    color: "#f97316",
  });
  const updatedRec = store.getActiveConstruct()!;
  assert.equal(updatedRec.current.features[0]!.qualifiers?.color, "#f97316");
  assert.equal(
    resolveFeatureDisplayColor(
      updatedRec.current.features[0]!,
      store.getState().uiConfig.palettes.feature_colors,
    ),
    "#f97316",
  );

  store.applyUiCommand({ action: "set_panel_visibility", panel: "fred_dock", visible: false });
  assert.equal(store.getState().layout.fredDockOpen, false);

  store.applyUiCommand({
    action: "open_bottom_tab",
    tab: "history",
  });
  assert.equal(store.getState().layout.activePrimaryPane, "history");

  store.applyUiCommand({
    action: "arm_digest",
    enzymes: ["EcoRI", "BamHI"],
  });
  assert.deepEqual(store.getState().armedDigestEnzymes, ["EcoRI", "BamHI"]);
});

test("100% TOML-driven circular, linear, and single-strand sequence layouts + enzyme pill hit-testing + 2-click digest", () => {
  const rec = makeConstruct();
  const cfg = createDefaultUiConfig();
  cfg.palettes.feature_colors.CDS = "#e11d48";
  cfg.circular_map.ring_stroke_px = 4.5;
  cfg.circular_map.feature_arc_width_px = 19;
  cfg.linear_map.lane_height_px = 28;
  cfg.linear_map.lane_gap_px = 9;
  cfg.linear_map.ruler_y_px = 58;

  const circ = buildCircularLayoutGeometry(rec, {
    width: 680,
    height: 680,
    uiConfig: cfg,
    autoScanEnzymes: true,
  });
  assert.equal(circ.styles.ringStrokePx, 4.5);
  assert.equal(circ.styles.featureArcWidthPx, 19);
  const cdsArc = circ.arcs.find((a) => a.feature_id === "feat_cds_1");
  assert.ok(cdsArc, "Expected CDS arc in circular layout");
  assert.equal(cdsArc.color.toLowerCase(), "#e11d48");

  const visiblePillCut = circ.cutTicks.find((c) => c.visiblePill);
  assert.ok(visiblePillCut, "Expected at least one visible enzyme pill on circular map");
  const pillCenterX = visiblePillCut.pillBbox.x + visiblePillCut.pillBbox.width * 0.5;
  const pillCenterY = visiblePillCut.pillBbox.y + visiblePillCut.pillBbox.height * 0.5;
  const circHit = hitTestCircularMap(circ, pillCenterX, pillCenterY);
  assert.ok(circHit && circHit.kind === "enzyme");
  assert.equal(circHit.enzyme, visiblePillCut.enzyme);

  const lin = buildLinearLayoutGeometry(rec, 0, rec.current.length, 900, 320, {
    uiConfig: cfg,
    autoScanEnzymes: true,
  });
  assert.equal(lin.styles.laneHeightPx, 28);
  assert.equal(lin.styles.laneGapPx, 9);
  assert.equal(lin.styles.rulerYPx, 58);
  const linPillCut = lin.cutTicks.find((c) => c.visiblePill);
  assert.ok(linPillCut, "Expected visible enzyme pill on linear map");
  const linHit = hitTestLinearMap(
    lin,
    linPillCut.pillBbox.x + linPillCut.pillBbox.width * 0.5,
    linPillCut.pillBbox.y + linPillCut.pillBbox.height * 0.5,
  );
  assert.ok(linHit && linHit.kind === "enzyme");
  assert.equal(linHit.enzyme, linPillCut.enzyme);

  // Sequence rows: default single strand vs complement toggled on
  const singleStrandRows = buildSequenceRows(rec, {
    charsPerRow: 60,
    showComplement: false,
  });
  assert.ok(singleStrandRows.rows.length > 0);
  const compRows = buildSequenceRows(rec, {
    charsPerRow: 60,
    showComplement: true,
  });
  assert.equal(compRows.rows[0]!.complement_seq.length, compRows.rows[0]!.forward_seq.length);

  // 2-click restriction digest preview on circular pNKL_Wave5_Test (EcoRI + BamHI -> 200 bp + 214 bp)
  const preview = computeTwoClickDigestPreview(rec, ["EcoRI", "BamHI"]);
  assert.equal(preview.ok, true);
  assert.equal(preview.cuts.length, 2);
  const totalBp = preview.fragmentSizesBp.reduce((acc, v) => acc + v, 0);
  assert.equal(totalBp, rec.current.length);
  assert.ok(preview.lanes.length >= 2);
});

test("All 9 context menus + gel band extraction + feature swatch recoloring", () => {
  const store = new WorkbenchStore();
  const rec = makeConstruct();
  store.openConstruct(rec);
  store.setSelection([20, 60]);

  const targets: Array<{
    targetKind:
      | "sequence"
      | "feature"
      | "primer"
      | "enzyme"
      | "circular_canvas"
      | "linear_canvas"
      | "gel_band"
      | "construct_tab"
      | "history_node";
    featureId?: string | null;
    primerId?: string | null;
    enzyme?: string | null;
    gelBand?: { laneId: string; laneName: string; sizeBp: number; bandIndex: number } | null;
    historyOpId?: string | null;
    constructTabId?: string | null;
  }> = [
    { targetKind: "sequence" },
    { targetKind: "feature", featureId: "feat_cds_1" },
    { targetKind: "primer", primerId: "pr_fwd_1" },
    { targetKind: "enzyme", enzyme: "EcoRI" },
    { targetKind: "circular_canvas" },
    { targetKind: "linear_canvas" },
    {
      targetKind: "gel_band",
      gelBand: { laneId: "lane_1", laneName: "EcoRI + BamHI", sizeBp: 200, bandIndex: 0 },
    },
    { targetKind: "construct_tab", constructTabId: rec.id },
    { targetKind: "history_node", historyOpId: "op_0001" },
  ];

  for (const t of targets) {
    store.openContextMenu({
      x: 120,
      y: 160,
      constructId: rec.id,
      bp: 25,
      featureId: t.featureId ?? null,
      primerId: t.primerId ?? null,
      enzyme: t.enzyme ?? null,
      targetKind: t.targetKind,
      gelBand: t.gelBand ?? null,
      historyOpId: t.historyOpId ?? null,
      constructTabId: t.constructTabId ?? null,
    });
    const desc = buildContextMenuDescriptor(store.getState());
    assert.equal(desc.targetKind, t.targetKind);
    assert.ok(desc.items.length >= 3, `Expected items for ${t.targetKind}`);
    if (t.targetKind === "feature") {
      const swatchItem = desc.items.find((it) => Array.isArray(it.swatches) && it.swatches.length > 0);
      assert.ok(swatchItem, "Feature context menu must include color swatches");
    }
  }

  const bandConstruct = extractGelBandConstruct(rec, {
    laneId: "lane_1",
    laneName: "EcoRI + BamHI",
    sizeBp: 200,
    bandIndex: 0,
  });
  assert.equal(bandConstruct.topology, "linear");
  assert.ok(bandConstruct.current.length > 0);
});

test("O(N) streaming markdown + inline DNA folding (<120 bp unfolded, >120 bp folded) + XSS safety", () => {
  const longDna = "ATGCGT".repeat(35); // 210 bp
  const t0 = performance.now();
  let html = "";
  for (let i = 0; i < 40; i++) {
    html = renderFredMarkdown(
      `### Step ${i}\nChecking region 10..200 bp and residue A:12.\n\n\`${longDna}\`\n\n| A | B |\n| :--- | ---: |\n| 1 | 2 |\n`,
      { maxInlineDnaBases: 120 },
    );
  }
  const elapsedMs = performance.now() - t0;
  assert.ok(elapsedMs < 150, `Expected fast O(N) markdown rendering, got ${elapsedMs.toFixed(2)} ms`);
  assert.ok(html.includes('class="nkl-dna-fold"'), "Expected long DNA folding details element");
  assert.ok(html.includes("210 bp"), "Expected folded DNA length summary");
  assert.ok(html.includes('class="nkl-coord-chip is-bp"'));
  assert.ok(html.includes('class="nkl-coord-chip is-residue"'));

  const xssHtml = renderFredMarkdown("<script>alert(1)</script> [bad](javascript:alert(2))");
  assert.ok(!xssHtml.includes("<script>"));
  assert.ok(!xssHtml.includes('href="javascript:'));
});

test("Pedigree provenance spans, Pilot->Scale helpers, and UI layout audit across 3 viewports", () => {
  const rec = makeConstruct();
  const spans = computeClientProvenanceSpans(rec);
  assert.ok(spans.length >= 2);
  const subLayout = buildPedigreeSubwayLayout({
    record_id: rec.id,
    record_name: rec.name ?? null,
    head_op: rec.head_op ?? null,
    nodes: [
      {
        id: "anc_vec",
        kind: "ancestor",
        label: "pVec_Parent",
        params: {},
        metadata: {},
      },
      {
        id: "op_0001",
        kind: "operation",
        label: "gibson",
        tool: "gibson",
        params: {},
        metadata: {},
      },
      {
        id: rec.id,
        kind: "product",
        label: rec.name ?? rec.id,
        length: rec.current.length,
        params: {},
        metadata: {},
      },
    ],
    edges: [
      { source: "anc_vec", target: "op_0001", kind: "ancestor_to_op", label: "backbone" },
      { source: "op_0001", target: rec.id, kind: "op_to_product", label: "assembled" },
    ],
  });
  assert.equal(subLayout.nodes.length, 3);
  assert.equal(subLayout.edges.length, 2);

  const scalableManifest: WizardManifestTS = {
    wizard_id: "genome_orf_library",
    title: "Genome ORF Library",
    category: "cloning",
    summary: "Design 96/384-well ORFs",
    estimated_seconds: 5,
    tags: ["batch", "library"],
    steps: [],
    fields: [],
    pipeline: [],
    outputs: [],
    attribution: "",
  };
  assert.equal(isScalablePilotWizard(scalableManifest), true);
  assert.equal(
    extractFirstPilotTarget({ target_orfs: "dnaA, recA\nfis" }),
    "dnaA",
  );

  // Toast expiry honors NotificationSettings & pause on hover
  const store = new WorkbenchStore();
  store.pushToast("Transient toast", "info");
  assert.equal(store.getState().toasts.length, 1);
  const toastId = store.getState().toasts[0]!.id;
  store.setToastPaused(toastId, true);
  store.pruneExpiredToasts(Date.now() + 60_000);
  assert.equal(store.getState().toasts.length, 1);
  store.setToastPaused(toastId, false);
  store.pruneExpiredToasts(Date.now() + 60_000);
  assert.equal(store.getState().toasts.length, 0);

  // Layout inspector across 1024x768, 1280x720, 1920x1080
  for (const vp of [
    { width: 1024, height: 768 },
    { width: 1280, height: 720 },
    { width: 1920, height: 1080 },
  ]) {
    const report = runUiAudit(null, store, vp);
    assert.equal(report.ok, true);
    assert.deepEqual(report.viewport, vp);
    assert.equal(report.clippedControls.length, 0);
  }
});

test("mountWorkbench mounts FredDockPanel, MenuBar, auto-hydrates workspace files, and renders viewers on construct load", async () => {
  class StubClassList {
    private el: StubEl;
    constructor(el: StubEl) {
      this.el = el;
    }
    private setOf(): Set<string> {
      return new Set((this.el.className || "").split(/\s+/).filter(Boolean));
    }
    private sync(s: Set<string>): void {
      this.el.className = Array.from(s).join(" ");
    }
    add(...names: string[]): void {
      const s = this.setOf();
      for (const n of names) s.add(n);
      this.sync(s);
    }
    remove(...names: string[]): void {
      const s = this.setOf();
      for (const n of names) s.delete(n);
      this.sync(s);
    }
    toggle(name: string, force?: boolean): boolean {
      const s = this.setOf();
      const has = s.has(name);
      const next = force !== undefined ? Boolean(force) : !has;
      if (next) s.add(name);
      else s.delete(name);
      this.sync(s);
      return next;
    }
    contains(name: string): boolean {
      return this.setOf().has(name);
    }
  }

  class StubEl {
    tagName: string;
    className = "";
    id = "";
    children: StubEl[] = [];
    parentElement: StubEl | null = null;
    dataset: Record<string, string | undefined> = {};
    style: Record<string, string> & {
      setProperty: (k: string, v: string) => void;
      removeProperty: (k: string) => void;
    };
    attributes: Record<string, string> = {};
    listeners: Record<string, Array<(ev: unknown) => void>> = {};
    hidden = false;
    disabled = false;
    checked = false;
    value = "";
    textContent = "";
    private _innerHTML = "";
    clientWidth = 640;
    clientHeight = 480;
    scrollWidth = 640;
    scrollHeight = 480;
    scrollTop = 0;
    width = 640;
    height = 480;
    classList: StubClassList;

    constructor(tag: string) {
      this.tagName = tag.toUpperCase();
      this.classList = new StubClassList(this);
      const st: Record<string, string> = {};
      const selfStyle = {
        setProperty(k: string, v: string) {
          st[k] = v;
        },
        removeProperty(k: string) {
          delete st[k];
        },
      };
      this.style = Object.assign(st, selfStyle) as StubEl["style"];
    }

    get innerHTML(): string {
      return this._innerHTML;
    }
    set innerHTML(v: string) {
      this._innerHTML = String(v);
      this.children = [];
    }
    get options(): StubEl[] {
      return this.children.filter((c) => c.tagName === "OPTION");
    }
    append(...nodes: Array<StubEl | string>): void {
      for (const n of nodes) {
        this.appendChild(typeof n === "string" ? new StubEl("#text") : n);
      }
    }
    appendChild(n: StubEl): StubEl {
      if (n.tagName === "#FRAG") {
        for (const c of n.children) this.appendChild(c);
        return n;
      }
      n.parentElement = this;
      this.children.push(n);
      return n;
    }
    insertBefore(n: StubEl, ref: StubEl): StubEl {
      n.parentElement = this;
      const idx = this.children.indexOf(ref);
      if (idx >= 0) this.children.splice(idx, 0, n);
      else this.children.push(n);
      return n;
    }
    removeChild(n: StubEl): StubEl {
      const idx = this.children.indexOf(n);
      if (idx >= 0) this.children.splice(idx, 1);
      return n;
    }
    remove(): void {
      if (this.parentElement) this.parentElement.removeChild(this);
    }
    setAttribute(k: string, v: string): void {
      this.attributes[k] = String(v);
    }
    getAttribute(k: string): string | null {
      return this.attributes[k] ?? null;
    }
    removeAttribute(k: string): void {
      delete this.attributes[k];
    }
    addEventListener(t: string, fn: (ev: unknown) => void): void {
      (this.listeners[t] ??= []).push(fn);
    }
    removeEventListener(t: string, fn: (ev: unknown) => void): void {
      if (this.listeners[t]) {
        this.listeners[t] = this.listeners[t].filter((x) => x !== fn);
      }
    }
    getBoundingClientRect() {
      return { left: 0, top: 0, right: this.clientWidth, bottom: this.clientHeight, width: this.clientWidth, height: this.clientHeight };
    }
    contains(other: StubEl | null): boolean {
      let cur = other;
      while (cur) {
        if (cur === this) return true;
        cur = cur.parentElement;
      }
      return false;
    }
    private matchesSimple(sel: string): boolean {
      const trimmed = sel.trim();
      if (trimmed.startsWith(".")) {
        const clsList = trimmed.slice(1).split(".");
        return clsList.every((c) => this.classList.contains(c));
      }
      return this.tagName.toLowerCase() === trimmed.toLowerCase();
    }
    querySelectorAll(sel: string): StubEl[] {
      const out: StubEl[] = [];
      const walk = (node: StubEl) => {
        for (const ch of node.children) {
          if (ch.matchesSimple(sel)) out.push(ch);
          walk(ch);
        }
      };
      walk(this);
      return out;
    }
    querySelector(sel: string): StubEl | null {
      return this.querySelectorAll(sel)[0] ?? null;
    }
    getContext() {
      return new Proxy(
        {},
        {
          get: (_t, p) =>
            p === "measureText" ? (s: string) => ({ width: String(s).length * 7 }) : () => {},
        },
      );
    }
  }

  const prevDoc = (globalThis as Record<string, unknown>).document;
  const prevWin = (globalThis as Record<string, unknown>).window;
  const prevWs = (globalThis as Record<string, unknown>).WebSocket;
  const prevFetch = (globalThis as Record<string, unknown>).fetch;

  const docEl = new StubEl("html");
  const root = new StubEl("div");
  root.id = "nuklain-app";

  try {
    (globalThis as Record<string, unknown>).document = {
      documentElement: docEl,
      body: new StubEl("body"),
      createElement: (tag: string) => new StubEl(tag),
      createElementNS: (_ns: string, tag: string) => new StubEl(tag),
      createDocumentFragment: () => new StubEl("#frag"),
      createTextNode: (txt: string) => {
        const e = new StubEl("#text");
        e.textContent = txt;
        return e;
      },
      getElementById: (id: string) => (id === "nuklain-app" ? root : null),
      addEventListener: () => {},
      removeEventListener: () => {},
      querySelector: (sel: string) => root.querySelector(sel),
      querySelectorAll: (sel: string) => root.querySelectorAll(sel),
    };
    (globalThis as Record<string, unknown>).window = {
      innerWidth: 1280,
      innerHeight: 800,
      devicePixelRatio: 1,
      addEventListener: () => {},
      removeEventListener: () => {},
      getComputedStyle: () => ({ display: "flex", visibility: "visible", opacity: "1", overflow: "auto", overflowX: "auto" }),
      __NUKLAIN_BOOTSTRAP__: { token: "nkl_test_boot_token" },
    };
    (globalThis as Record<string, unknown>).WebSocket = class {
      readyState = 1;
      onopen: ((ev: unknown) => void) | null = null;
      onclose: ((ev: unknown) => void) | null = null;
      onerror: ((ev: unknown) => void) | null = null;
      onmessage: ((ev: { data: unknown }) => void) | null = null;
      constructor() {
        const t = setTimeout(() => this.onopen?.({}), 5);
        (t as unknown as { unref?: () => void }).unref?.();
      }
      send(): void {}
      close(): void {}
    };
    (globalThis as Record<string, unknown>).fetch = async (url: string) => {
      const u = String(url);
      if (u.includes("/api/health")) {
        return new Response(JSON.stringify({ status: "ok", version: "0.5.0", attribution: "" }), { status: 200 });
      }
      if (u.includes("/api/workspace/files")) {
        return new Response(
          JSON.stringify({ workspace_root: "/tmp/ws", files: [{ path: "pTest.gb", size: 420, ext: "gb" }] }),
          { status: 200 },
        );
      }
      if (u.includes("/api/agents")) {
        return new Response(
          JSON.stringify({
            active_agent: "fred-local",
            agents: [
              {
                name: "fred-local",
                title: "Fred Local",
                description: "Local agent",
                driver: "openai_compat",
                sandbox: "direct",
                api_key_present: true,
                binary_available: true,
                wrapper_available: true,
                attach_mcp: true,
                workspace_mode: "active_workspace",
                subfolder: ".",
                ready: true,
              },
            ],
            count: 1,
          }),
          { status: 200 },
        );
      }
      if (u.includes("/api/ui/settings")) {
        return new Response(JSON.stringify({ settings: createDefaultUiConfig(), version: "5.0.0" }), { status: 200 });
      }
      return new Response(
        JSON.stringify({ tools: [], profiles: [], active_profile: "local_openai_compat", wizards: [] }),
        { status: 200 },
      );
    };

    const { mountWorkbench } = await import("../src/main.ts");
    const app = mountWorkbench(root as unknown as HTMLElement, {
      baseUrl: "http://127.0.0.1:8765",
      token: "nkl_test_boot_token",
    });

    await new Promise((r) => setTimeout(r, 40));

    // Verify Fred panel and all shell hosts are populated AND preserve their host flex classes
    const fredHost = root.querySelector(".nkl-fred-host");
    assert.ok(fredHost, "Fred host element must exist");
    assert.ok(fredHost.classList.contains("nkl-fred-dock"), "fredHost must preserve host class + nkl-fred-dock");
    assert.ok(fredHost.querySelector(".nkl-fred-header"), "Fred panel header must be rendered");
    assert.ok(fredHost.querySelector(".nkl-fred-timeline"), "Fred panel timeline must be rendered");
    assert.ok(fredHost.querySelector(".nkl-fred-composer"), "Fred panel composer must be rendered");

    const wsHost = root.querySelector(".nkl-workspace-host");
    assert.ok(wsHost && wsHost.classList.contains("nkl-workspace"), "workspaceHost must keep .nkl-workspace-host + .nkl-workspace");

    const expHost = root.querySelector(".nkl-explorer-host");
    assert.ok(expHost && expHost.classList.contains("nkl-explorer"), "explorerHost must keep .nkl-explorer-host + .nkl-explorer");

    const railHost = root.querySelector(".nkl-activity-rail-host");
    assert.ok(railHost && railHost.classList.contains("nkl-activity-rail"), "activityRailHost must keep both classes");

    const menuHost = root.querySelector(".nkl-menubar-host");
    assert.ok(menuHost && menuHost.classList.contains("nkl-menubar"), "menuHost must keep both classes");

    // Verify workspace files were automatically hydrated on boot without manual reload click
    assert.equal(app.store.getState().workspaceFiles.length, 1);
    assert.equal(app.store.getState().workspaceFiles[0]!.path, "pTest.gb");

    // Verify loading a circular construct renders CircularMapViewer inside single-pane Map view
    const rec = makeConstruct();
    app.store.openConstruct(rec, { activate: true });
    await new Promise((r) => setTimeout(r, 20));

    assert.equal(app.store.getState().layout.splitEnabled, false);
    assert.equal(app.store.getState().layout.activePrimaryPane, "map");

    const circViewer = wsHost.querySelector(".nkl-circular-viewer");
    assert.ok(circViewer, "CircularMapViewer must mount in Map view for circular DNA");
    assert.ok(circViewer.classList.contains("nkl-pane-body"), "Pane body must keep .nkl-pane-body flex class");

    // Switching topology to linear swaps Map dynamically to LinearMapViewer (no split)
    app.store.setConstructTopology(rec.id, "linear");
    await new Promise((r) => setTimeout(r, 20));
    const linViewer = wsHost.querySelector(".nkl-linear-viewer");
    assert.ok(linViewer, "LinearMapViewer must mount in Map view when topology becomes linear");
    assert.equal(wsHost.querySelector(".nkl-dock-sash"), null, "Main view must never split");

    // Switching primary tab to Sequence mounts annotated SequenceEditorViewer with ruler + feature lanes
    app.store.setActivePane("sequence", "primary");
    await new Promise((r) => setTimeout(r, 20));
    const seqViewer = wsHost.querySelector(".nkl-seq-editor");
    assert.ok(seqViewer, "SequenceEditorViewer must mount when switching to Sequence tab");
    assert.ok(seqViewer.classList.contains("nkl-pane-body"), "Sequence pane body must keep .nkl-pane-body flex class");
    assert.ok(seqViewer.querySelector(".nkl-seq-ruler-track"), "Sequence view must render 10-bp ruler track");
    assert.ok(seqViewer.querySelector(".nkl-seq-feature-lanes"), "Sequence view must render base-aligned feature lanes");

    // Verify sync_ack WS frame no longer throws 'Assignment to constant variable'
    app.store.applyFredEvent({
      type: "sync_ack",
      open_construct_ids: [rec.id],
    });
    assert.equal(app.store.getState().fred.syncedConstructHashes[rec.id], app.store.getActiveConstruct()!.current.sha256);

    // Verify stopping Fred during thinking preserves reasoning & ignores late chunks
    app.store.prepareFredPrompt("Test stop while thinking");
    app.store.applyFredEvent({ type: "reasoning_delta", text: "Evaluating cloning strategy...", step: 1 });
    assert.equal(app.store.getState().fred.streaming, true);
    app.store.applyFredEvent({ type: "stopped" });
    assert.equal(app.store.getState().fred.streaming, false);
    assert.equal(app.store.getState().fred.turnStopped, true);
    const lastMsg = app.store.getState().fred.messages[app.store.getState().fred.messages.length - 1]!;
    assert.equal(lastMsg.reasoning, "Evaluating cloning strategy...");
    assert.ok(lastMsg.content.includes("[Stopped by user]"));
    app.store.applyFredEvent({ type: "reasoning_delta", text: "Late trailing thought", step: 1 });
    app.store.applyFredEvent({ type: "assistant_done", content: "Cancelled.", steps: 0, tool_calls_count: 0 });
    assert.equal(app.store.getState().fred.streaming, false);

    app.destroy();
  } finally {
    (globalThis as Record<string, unknown>).document = prevDoc;
    (globalThis as Record<string, unknown>).window = prevWin;
    (globalThis as Record<string, unknown>).WebSocket = prevWs;
    (globalThis as Record<string, unknown>).fetch = prevFetch;
  }
});
