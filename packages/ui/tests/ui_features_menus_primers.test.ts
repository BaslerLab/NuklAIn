// Wave 4 tests for plain-text UI settings, closable panes, menus, command palette, unsafe save blocking, primer maps, 2-click PCR, CDS translation, motif search, and Fred Markdown chips.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import assert from "node:assert/strict";
import test, { afterEach } from "node:test";

import { DaemonClient } from "../src/api/client.ts";
import {
  bindCoordinateChips,
  renderFredMarkdown,
} from "../src/components/fred/markdown_render.ts";
import { estimatePrimerTm } from "../src/components/sequence/annotation_dialog.ts";
import { computePrimerPairAmplicon } from "../src/components/sequence/primer_pcr_bar.ts";
import {
  buildCommandPaletteItems,
  filterCommandPaletteItems,
  highlightMatchHtml,
} from "../src/components/shell/command_palette.ts";
import { isUnsafeSavePath } from "../src/components/shell/file_dialogs.ts";
import {
  executeMenuAction,
  WORKBENCH_MENUS,
} from "../src/components/shell/menu_bar.ts";
import { formatUiConfigTomlPreview } from "../src/components/shell/settings_modal.ts";
import type {
  FeatureTS,
  PrimerTS,
  SequenceRecordTS,
  Structure3DRefTS,
  UiConfigBundleTS,
} from "../src/generated/schemas.ts";
import {
  applyUiConfigToDocument,
  createDefaultUiConfig,
  isMolstarVisible,
  WorkbenchStore,
} from "../src/state/store.ts";
import {
  bpToAngleDeg,
  buildCircularLayoutGeometry,
  hitTestCircularPrimer,
} from "../src/viewers/circular_map.ts";
import {
  buildLinearLayoutGeometry,
  hitTestLinearPrimer,
} from "../src/viewers/linear_map.ts";
import {
  buildCdsPhaseTranslations,
  buildSequenceRows,
  COMMON_RESTRICTION_ENZYMES,
  reverseComplementSeq,
  scanRestrictionSitesClient,
  searchSequenceMotif,
} from "../src/viewers/sequence_editor.ts";

function chunkSeq(seq: string, width = 80): string[] {
  const out: string[] = [];
  for (let i = 0; i < seq.length; i += width) {
    out.push(seq.slice(i, i + width));
  }
  return out;
}

function makeSyntheticSeq(length: number, offset = 0): string {
  const motif = "AGCTGATCCGATGCTAGCTAGTCGATC";
  let out = "";
  let idx = offset;
  while (out.length < length) {
    const start = idx % motif.length;
    out += motif.slice(start) + motif;
    idx += 5;
  }
  return out.slice(0, length);
}

function makeSyntheticRecord(opts: {
  id: string;
  seq: string;
  name?: string;
  molecule?: "DNA" | "RNA" | "PROTEIN";
  topology?: "circular" | "linear";
  features?: FeatureTS[];
  primers?: PrimerTS[];
  structures_3d?: Structure3DRefTS[];
}): SequenceRecordTS {
  return {
    schema: "nkl/1.0",
    id: opts.id,
    name: opts.name ?? opts.id,
    molecule: opts.molecule ?? "DNA",
    topology: opts.topology ?? "circular",
    head_op: null,
    current: {
      length: opts.seq.length,
      sha256: `sha256:${opts.id.padEnd(64, "0").slice(0, 64)}`,
      seq: chunkSeq(opts.seq),
      features: opts.features ?? [],
      primers: opts.primers ?? [],
      structures_3d: opts.structures_3d ?? [],
      methylation: {},
      notes: null,
    },
    ancestors: {},
    history: [],
  };
}

function makeStubClient(): DaemonClient {
  return new DaemonClient({
    baseUrl: "http://127.0.0.1:8765",
    token: "nkl_syn_token",
    fetchImpl: async () =>
      new Response(JSON.stringify({ ok: true }), {
        status: 200,
        headers: { "Content-Type": "application/json" },
      }),
  });
}

// --- Lightweight local DOM shim for coordinate chip click + document CSS vars tests ---

interface ChipDatasetMap {
  [key: string]: string | undefined;
}

class MiniChipElement {
  tagName: string;
  className: string;
  dataset: ChipDatasetMap;
  parentElement: MiniChipElement | null;
  children: MiniChipElement[];
  scrollHeight: number;
  scrollTop: number;
  tabIndex: number;
  focused: boolean;
  private listeners: Map<string, Array<(ev: unknown) => void>>;

  constructor(tagName: string, className = "", dataset: ChipDatasetMap = {}) {
    this.tagName = tagName.toUpperCase();
    this.className = className;
    this.dataset = dataset;
    this.parentElement = null;
    this.children = [];
    this.scrollHeight = 1000;
    this.scrollTop = 0;
    this.tabIndex = -1;
    this.focused = false;
    this.listeners = new Map();
  }

  appendChild(child: MiniChipElement): MiniChipElement {
    child.parentElement = this;
    this.children.push(child);
    return child;
  }

  addEventListener(type: string, fn: (ev: unknown) => void): void {
    const arr = this.listeners.get(type) ?? [];
    arr.push(fn);
    this.listeners.set(type, arr);
  }

  removeEventListener(type: string, fn: (ev: unknown) => void): void {
    const arr = this.listeners.get(type);
    if (!arr) return;
    this.listeners.set(
      type,
      arr.filter((item) => item !== fn),
    );
  }

  closest(selector: string): MiniChipElement | null {
    const cls = selector.startsWith(".") ? selector.slice(1) : selector;
    let cur: MiniChipElement | null = this;
    while (cur) {
      if (cur.className.split(/\s+/).includes(cls)) {
        return cur;
      }
      cur = cur.parentElement;
    }
    return null;
  }

  focus(): void {
    this.focused = true;
  }

  scrollIntoView(): void {
    // no-op for headless test
  }

  dispatchClick(): void {
    const ev = { type: "click", target: this };
    let cur: MiniChipElement | null = this;
    while (cur) {
      const fns = cur.listeners.get("click") ?? [];
      for (const fn of fns) {
        fn(ev);
      }
      cur = cur.parentElement;
    }
  }
}

const gAny = globalThis as unknown as {
  document?: unknown;
};
const originalDocument = gAny.document;

afterEach(() => {
  if (originalDocument === undefined) {
    delete gAny.document;
  } else {
    gAny.document = originalDocument;
  }
});

test("Plain-text UI settings hot-reload CSS vars, WorkbenchStore state, and TOML preview", () => {
  const bundle: UiConfigBundleTS = createDefaultUiConfig();
  bundle.layout.explorer_width_px = 310;
  bundle.layout.fred_dock_width_px = 440;
  bundle.layout.fred_dock_position = "bottom";
  bundle.layout.fred_bottom_height_px = 300;
  bundle.layout.primary_pane = "linear";
  bundle.layout.secondary_pane = "gel";
  bundle.layout.split_enabled = true;
  bundle.layout.split_ratio = 0.55;
  bundle.fred.confirm_policy = "confirm_destructive";
  bundle.fred.active_profile = "nkl_syn_profile_qwen";
  bundle.sequence_view.translation_mode = "6frame";
  bundle.sequence_view.bases_per_row = 100;
  bundle.sequence_view.show_features = false;
  bundle.sequence_view.show_enzymes = true;
  bundle.sequence_view.show_primers = false;
  bundle.primers.fwd_color = "#118ab2";
  bundle.primers.rev_color = "#ef476f";
  bundle.palettes.accent_primary = "#06d6a0";

  const cssProps = new Map<string, string>();
  const fakeDocRoot = {
    style: {
      setProperty(name: string, value: string): void {
        cssProps.set(name, value);
      },
    },
  };

  const vars = applyUiConfigToDocument(bundle, fakeDocRoot);
  assert.equal(vars["--nkl-fred-width"], "440px");
  assert.equal(cssProps.get("--nkl-fred-width"), "440px");
  assert.equal(cssProps.get("--nkl-explorer-width"), "310px");
  assert.equal(cssProps.get("--nkl-fred-height"), "300px");
  assert.equal(cssProps.get("--nkl-accent-primary"), "#06d6a0");
  assert.equal(cssProps.get("--nkl-primer-fwd-color"), "#118ab2");
  assert.equal(cssProps.get("--nkl-primer-rev-color"), "#ef476f");

  const store = new WorkbenchStore();
  store.applyUiConfig(bundle, fakeDocRoot);
  const st = store.getState();

  assert.equal(st.layout.explorerWidthPx, 310);
  assert.equal(st.layout.fredDockWidthPx, 440);
  assert.equal(st.layout.fredDockMode, "bottom");
  assert.equal(st.layout.fredDockHeightPx, 300);
  assert.equal(st.layout.activePrimaryPane, "linear");
  assert.equal(st.layout.activeSecondaryPane, "gel");
  assert.equal(st.layout.splitRatio, 0.55);
  assert.equal(st.layers.features, false);
  assert.equal(st.layers.enzymes, true);
  assert.equal(st.layers.primers, false);
  assert.equal(st.translationMode, "6frame");
  assert.equal(st.basesPerRow, 100);
  assert.equal(st.fred.confirmDestructive, true);
  assert.equal(st.fred.activeProfile, "nkl_syn_profile_qwen");

  const toml = formatUiConfigTomlPreview(bundle);
  assert.ok(toml.includes("# configs/ui_settings.toml"));
  assert.ok(toml.includes("[layout]"));
  assert.ok(toml.includes("fred_dock_width_px = 440"));
  assert.ok(toml.includes("[fred]"));
  assert.ok(toml.includes('active_profile = "nkl_syn_profile_qwen"'));
  assert.ok(toml.includes("[sequence_view]"));
  assert.ok(toml.includes("bases_per_row = 100"));
  assert.ok(toml.includes("[primers]"));
  assert.ok(toml.includes("[circular_map]"));
  assert.ok(toml.includes("# configs/ui_palettes.toml"));
  assert.ok(toml.includes('accent_primary = "#06d6a0"'));
  assert.ok(toml.includes("[feature_colors]"));
  assert.ok(toml.includes("# configs/ui_keybindings.toml"));
  assert.ok(toml.includes("[bindings]"));
});

test("Auto-hiding and closable Mol* pane visibility & restore lifecycle", () => {
  const store = new WorkbenchStore();
  assert.equal(isMolstarVisible(store.getState()), false);

  // 1. Plain DNA plasmid without 3D coordinates hides Mol*
  const dnaPlasmid = makeSyntheticRecord({
    id: "nkl_syn_dna_only",
    seq: makeSyntheticSeq(600),
    molecule: "DNA",
    topology: "circular",
  });
  store.openConstruct(dnaPlasmid, { activate: true });
  assert.equal(isMolstarVisible(store.getState()), false);

  // 2. Construct with residues3d reveals Mol*
  store.openConstruct(dnaPlasmid, {
    activate: true,
    residues3d: [{ chain: "A", res_seq: 1, res_name: "MET", dna_start: 0, dna_end: 3 }],
  });
  assert.equal(isMolstarVisible(store.getState()), true);

  // 3. Construct with structures_3d reveals Mol*
  const dnaWithStruct3d = makeSyntheticRecord({
    id: "nkl_syn_with_struct3d",
    seq: makeSyntheticSeq(600),
    structures_3d: [
      {
        id: "nkl_syn_pdb_1",
        source: "synthetic_pdb",
        chain: "A",
        dna_start: 30,
        dna_end: 330,
        residue_offset: 1,
      },
    ],
  });
  store.openConstruct(dnaWithStruct3d, { activate: true });
  assert.equal(isMolstarVisible(store.getState()), true);

  // 4. PROTEIN construct reveals Mol*
  const proteinRec = makeSyntheticRecord({
    id: "nkl_syn_protein",
    seq: "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQ",
    molecule: "PROTEIN",
    topology: "linear",
  });
  store.openConstruct(proteinRec, { activate: true });
  assert.equal(isMolstarVisible(store.getState()), true);

  // 5. close_pane / hide_pane dismisses Mol* cleanly and switches primary pane away (single-pane UI)
  store.applyUiCommand({ action: "open_pane", pane: "molstar" });
  assert.equal(store.getState().layout.activePrimaryPane, "molstar");
  assert.equal(isMolstarVisible(store.getState()), true);

  store.applyUiCommand({ action: "close_pane", pane: "molstar" });
  assert.equal(isMolstarVisible(store.getState()), false);
  assert.equal(store.getState().layout.molstarDismissed, true);
  assert.notEqual(store.getState().layout.activePrimaryPane, "molstar");

  // Re-open and hide via alias hide_pane
  store.applyUiCommand({ action: "open_pane", pane: "molstar" });
  assert.equal(isMolstarVisible(store.getState()), true);
  assert.equal(store.getState().layout.activePrimaryPane, "molstar");

  store.applyUiCommand({ action: "hide_pane", pane: "molstar" });
  assert.equal(isMolstarVisible(store.getState()), false);
  assert.notEqual(store.getState().layout.activePrimaryPane, "molstar");

  // Restore again
  store.applyUiCommand({ action: "open_pane", pane: "molstar" });
  assert.equal(isMolstarVisible(store.getState()), true);
});

test("applyUiCommand dispatches construct, split, region, primers, wizard, help, layers, settings, layout, dock, and modals", () => {
  const store = new WorkbenchStore();
  const recA = makeSyntheticRecord({
    id: "nkl_syn_construct_a",
    name: "pSynAlpha",
    seq: makeSyntheticSeq(800),
    primers: [
      {
        id: "prm_f1",
        name: "SynFwd",
        sequence: makeSyntheticSeq(20),
        start: 40,
        end: 60,
        strand: 1,
        tail_len: 0,
        tm: 60.2,
      },
      {
        id: "prm_r1",
        name: "SynRev",
        sequence: makeSyntheticSeq(20, 3),
        start: 300,
        end: 320,
        strand: -1,
        tail_len: 0,
        tm: 59.8,
      },
    ],
  });
  const recB = makeSyntheticRecord({
    id: "nkl_syn_construct_b",
    name: "pSynBeta",
    seq: makeSyntheticSeq(900, 4),
  });
  store.openConstruct(recA, { activate: true });
  store.openConstruct(recB, { activate: false });

  // select_construct by name
  store.applyUiCommand({ action: "select_construct", construct_id: "pSynBeta" });
  assert.equal(store.getState().activeConstructId, "nkl_syn_construct_b");

  // select_construct back by ID
  store.applyUiCommand({ action: "select_construct", target: "nkl_syn_construct_a" });
  assert.equal(store.getState().activeConstructId, "nkl_syn_construct_a");

  // split_view
  store.applyUiCommand({
    action: "split_view",
    pane: "linear",
    secondary_pane: "gel",
    split_enabled: true,
    split_ratio: 0.48,
  });
  assert.equal(store.getState().layout.activePrimaryPane, "linear");
  assert.equal(store.getState().layout.activeSecondaryPane, "gel");
  assert.equal(store.getState().layout.splitEnabled, true);
  assert.equal(store.getState().layout.splitRatio, 0.48);

  // select_region
  store.applyUiCommand({ action: "select_region", start: 100, end: 250 });
  assert.deepEqual(store.getState().selection, [100, 250]);

  // select_primers by name and ID
  store.applyUiCommand({ action: "select_primers", fwd_primer: "SynFwd", rev_primer: "prm_r1" });
  assert.deepEqual(store.getState().selectedPrimers, {
    forwardId: "prm_f1",
    reverseId: "prm_r1",
  });

  // open_wizard (both with wizard_id + inputs and without wizard_id)
  store.applyUiCommand({ action: "open_wizard" });
  assert.equal(store.getState().layout.activeSecondaryPane, "wizards");
  store.applyUiCommand({
    action: "open_wizard",
    wizard_id: "pcr_primer",
    inputs: { template: "nkl_syn_construct_a" },
  });
  assert.equal(store.getState().wizardHost.open, true);
  assert.equal(store.getState().wizardHost.activeWizardId, "pcr_primer");
  assert.equal(store.getState().wizardHost.inputs.template, "nkl_syn_construct_a");

  // open_help
  store.applyUiCommand({ action: "open_help", doc_id: "overview" });
  assert.equal(store.getState().helpModal.open, true);
  assert.equal(store.getState().helpModal.activeDocId, "guide:quickstart");

  // toggle_layer incl. cds_aa & enzymes
  store.applyUiCommand({ action: "toggle_layer", layer: "cds_aa", visible: false });
  assert.equal(store.getState().layers.translations, false);
  assert.equal(store.getState().translationMode, "off");
  store.applyUiCommand({ action: "toggle_layer", layer: "cds_aa", visible: true });
  assert.equal(store.getState().layers.translations, true);
  assert.equal(store.getState().translationMode, "cds_only");
  store.applyUiCommand({ action: "toggle_layer", layer: "enzymes", visible: false });
  assert.equal(store.getState().layers.enzymes, false);

  // update_settings
  store.applyUiCommand({
    action: "update_settings",
    fred_dock_width_px: 510,
    fred_dock_position: "wide",
    split_ratio: 0.7,
  });
  assert.equal(store.getState().layout.fredDockWidthPx, 510);
  assert.equal(store.getState().layout.fredDockMode, "wide");
  assert.equal(store.getState().layout.splitRatio, 0.7);

  // set_layout
  store.applyUiCommand({ action: "set_layout", preset: "sequence_focus" });
  assert.equal(store.getState().layout.activePreset, "sequence_focus");
  assert.equal(store.getState().layout.activePrimaryPane, "sequence");
  assert.equal(store.getState().layout.splitEnabled, false);

  // toggle_dock
  store.applyUiCommand({ action: "toggle_dock", open: false });
  assert.equal(store.getState().layout.fredDockOpen, false);
  store.applyUiCommand({ action: "toggle_dock", open: true });
  assert.equal(store.getState().layout.fredDockOpen, true);

  // close_modal
  store.setCommandPaletteOpen(true);
  store.openJournalDrawer(true);
  store.openPlateHeatmap({ wells: [] }, "Test QC");
  store.applyUiCommand({ action: "close_modal" });
  assert.equal(store.getState().commandPaletteOpen, false);
  assert.equal(store.getState().helpModal.open, false);
  assert.equal(store.getState().wizardHost.open, false);
  assert.equal(store.getState().plateHeatmap.open, false);
  assert.equal(store.getState().journal.open, false);
});

test("WORKBENCH_MENUS, executeMenuAction, Command Palette ranking, and isUnsafeSavePath", () => {
  assert.deepEqual(
    WORKBENCH_MENUS.map((m) => m.label),
    ["File", "Edit", "View", "Cloning", "Tools", "Help"],
  );

  const store = new WorkbenchStore();
  const rec = makeSyntheticRecord({
    id: "nkl_syn_menu_rec",
    name: "pSynMenu",
    seq: makeSyntheticSeq(500),
  });
  store.openConstruct(rec, { path: "constructs/pSynMenu.nkl", activate: true });

  let settingsOpened = false;
  let uploadTriggered = false;
  let explorerFocused = false;
  const client = makeStubClient();
  const ctx = {
    store,
    client,
    onOpenSettings: () => {
      settingsOpened = true;
    },
    onTriggerUpload: () => {
      uploadTriggered = true;
    },
    onFocusExplorer: () => {
      explorerFocused = true;
    },
  };

  executeMenuAction("file.open_workspace", ctx);
  assert.equal(explorerFocused, true);
  executeMenuAction("file.upload_sequence", ctx);
  assert.equal(uploadTriggered, true);
  executeMenuAction("file.new_sequence", ctx);
  assert.equal(store.getState().fileDialogMode, "new_sequence");
  executeMenuAction("edit.add_primer", ctx);
  assert.equal(store.getState().annotationDialog.open, true);
  assert.equal(store.getState().annotationDialog.mode, "primer");
  executeMenuAction("edit.toggle_fred_confirm", ctx);
  assert.equal(store.getState().fred.confirmDestructive, true);
  executeMenuAction("view.toggle_theme", ctx);
  assert.equal(store.getState().theme, "dark");
  executeMenuAction("view.ui_settings", ctx);
  assert.equal(settingsOpened, true);
  executeMenuAction("cloning.golden_gate_moclo", ctx);
  assert.equal(store.getState().wizardHost.open, true);
  assert.equal(store.getState().wizardHost.activeWizardId, "golden_gate_moclo");
  executeMenuAction("tools.virtual_gel", ctx);
  assert.equal(store.getState().layout.activePrimaryPane, "gel");
  executeMenuAction("help.docs", ctx);
  assert.equal(store.getState().helpModal.open, true);
  assert.equal(store.getState().helpModal.activeDocId, "guide:quickstart");

  // Unknown menu ID produces warning toast cleanly
  executeMenuAction("nonexistent.action", ctx);
  assert.ok(store.getState().toasts.some((t) => t.level === "warning"));

  // Command palette items & ranking
  store.setWorkspaceMeta("/tmp/nkl_syn_ws", [
    { path: "constructs/pSynMenu.nkl", ext: ".nkl", size: 1200 },
    { path: "constructs/other_plasmid.nkl", ext: ".nkl", size: 2400 },
  ]);
  store.updateWizardHost({
    catalog: [
      {
        wizard_id: "gibson_hifi",
        title: "Gibson / HiFi Assembly",
        category: "cloning",
        summary: "Seamless multi-fragment assembly",
        version: "0.1.0",
        icon: "wand",
        driver: "builtin",
        handler: null,
        steps: [],
        fields: [],
        pipeline: [],
        outputs: [],
        tags: ["assembly"],
        examples: [],
      },
    ],
  });
  store.setTools([
    {
      tool_id: "pcr_amplify",
      category: "cloning",
      summary: "Simulate PCR amplification",
      version: "1.0",
      destructive: false,
      default_settings: {},
    },
  ]);

  const allItems = buildCommandPaletteItems(store, client);
  assert.ok(allItems.some((i) => i.id === "construct:nkl_syn_menu_rec"));
  assert.ok(allItems.some((i) => i.id === "file:constructs/other_plasmid.nkl"));
  assert.ok(allItems.some((i) => i.id === "wizard:gibson_hifi"));
  assert.ok(allItems.some((i) => i.id === "tool:pcr_amplify"));

  const pcrRanked = filterCommandPaletteItems(allItems, "pcr");
  assert.ok(pcrRanked.length >= 2);
  // Title starting with "pcr_amplify" scores +40 vs substring match +20
  assert.equal(pcrRanked[0]?.id, "tool:pcr_amplify");
  assert.ok(highlightMatchHtml("Gibson Assembly", "gib").includes("<mark"));
  assert.equal(filterCommandPaletteItems(allItems, "zzz_no_match_zzz").length, 0);

  // Unsafe save blocking
  const st = store.getState();
  assert.equal(isUnsafeSavePath("", st).blocked, true);
  assert.equal(isUnsafeSavePath("   ", st).blocked, true);
  assert.equal(isUnsafeSavePath("../outside.nkl", st).blocked, true);
  assert.equal(isUnsafeSavePath("sub/../../outside.nkl", st).blocked, true);
  assert.equal(isUnsafeSavePath("/etc/passwd.nkl", st).blocked, true);
  assert.equal(isUnsafeSavePath("C:/outside/plasmid.nkl", st).blocked, true);
  assert.equal(isUnsafeSavePath("examples/nkl_syn_out.nkl", st).blocked, true);
  assert.equal(isUnsafeSavePath(["Examp", "les/nkl_syn_out.nkl"].join(""), st).blocked, true);

  // Inside workspace root absolute path & clean relative path are allowed
  assert.equal(isUnsafeSavePath("/tmp/nkl_syn_ws/constructs/new_out.nkl", st).blocked, false);
  assert.equal(isUnsafeSavePath("constructs/new_out.nkl", st).blocked, false);

  // Collision with existing workspace file belonging to a different file warns without blocking
  const collision = isUnsafeSavePath("constructs/other_plasmid.nkl", st);
  assert.equal(collision.blocked, false);
  assert.match(collision.warning ?? "", /already exists/i);

  // Unknown extension warns
  const noExt = isUnsafeSavePath("constructs/mystery_file", st);
  assert.equal(noExt.blocked, false);
  assert.match(noExt.warning ?? "", /no standard extension/i);
});

test("Circular & linear primer geometry, 5' overhang flaps, hit-testing, 2-click PCR, and Tm", () => {
  const len = 1000;
  const seq = makeSyntheticSeq(len);
  const fwdBind = seq.slice(950, 970);
  const revBind = reverseComplementSeq(seq.slice(100, 120));
  const fwdTail = "GAATTC";
  const revTail = "ACCGTA";

  const fwdPrimer: PrimerTS = {
    id: "nkl_syn_pfwd",
    name: "Fwd_Tail",
    start: 950,
    end: 970,
    strand: 1,
    tail_len: fwdTail.length,
    sequence: fwdTail + fwdBind,
    tm: 62.4,
  };
  const revPrimer: PrimerTS = {
    id: "nkl_syn_prev",
    name: "Rev_Tail",
    start: 100,
    end: 120,
    strand: -1,
    tail_len: revTail.length,
    sequence: revTail + revBind,
    tm: 58.1,
  };
  const plainPrimer: PrimerTS = {
    id: "nkl_syn_pplain",
    name: "Plain_NoTail",
    start: 400,
    end: 425,
    strand: 1,
    tail_len: 0,
    sequence: seq.slice(400, 425),
    tm: 60.0,
  };
  const wrapPrimer: PrimerTS = {
    id: "nkl_syn_pwrap",
    name: "Wrap_Primer",
    start: 990,
    end: 12,
    strand: 1,
    tail_len: 4,
    sequence: "ATCG" + seq.slice(990, 1000) + seq.slice(0, 12),
    tm: 61.0,
  };

  const circRec = makeSyntheticRecord({
    id: "nkl_syn_pcr_circ",
    seq,
    topology: "circular",
    primers: [fwdPrimer, revPrimer, plainPrimer, wrapPrimer],
  });

  const cutSites = [{ enzyme: "EcoRI", cut_bp: 250, cut_count: 1, is_unique: true }];
  const g0 = buildCircularLayoutGeometry(circRec, {
    width: 500,
    height: 500,
    rotationDeg: 0,
    cutSites,
    selectedPrimers: { forwardId: fwdPrimer.id },
  });
  const g90 = buildCircularLayoutGeometry(circRec, {
    width: 500,
    height: 500,
    rotationDeg: 90,
    cutSites,
    selectedPrimers: { forwardId: fwdPrimer.id },
  });

  // Verify rotationDeg rotates BOTH primers and cuts by +90 deg
  const p0 = g0.primers.find((p) => p.id === fwdPrimer.id);
  const p90 = g90.primers.find((p) => p.id === fwdPrimer.id);
  assert.ok(p0 && p90);
  assert.equal(p0.selected, true);
  assert.ok(Math.abs((p90.start_angle_deg - p0.start_angle_deg) - 90) < 1e-6);
  assert.ok(Math.abs((p90.end_angle_deg - p0.end_angle_deg) - 90) < 1e-6);

  const dx0 = p0.tipX - g0.cx;
  const dy0 = p0.tipY - g0.cy;
  const dx90 = p90.tipX - g90.cx;
  const dy90 = p90.tipY - g90.cy;
  assert.ok(Math.abs(dx90 - -dy0) < 1e-5, "90 deg rotation maps (x, y) -> (-y, x)");
  assert.ok(Math.abs(dy90 - dx0) < 1e-5);

  assert.equal(g0.cutTicks.length, 1);
  assert.equal(g90.cutTicks.length, 1);
  assert.ok(Math.abs(((g90.cutTicks[0].angle_deg ?? 0) - (g0.cutTicks[0].angle_deg ?? 0)) - 90) < 1e-6);
  assert.ok(Math.abs((g90.cutTicks[0].anchor.x - g90.cx) - -(g0.cutTicks[0].anchor.y - g0.cy)) < 1e-5);

  // Verify 5' overhang flap geometry
  const p0FivePrimeRad = p0.start_angle_deg * (Math.PI / 180);
  const anchor5X = g0.cx + p0.radius * Math.cos(p0FivePrimeRad);
  const anchor5Y = g0.cy + p0.radius * Math.sin(p0FivePrimeRad);
  const flapDist = Math.hypot(p0.tailTipX - anchor5X, p0.tailTipY - anchor5Y);
  assert.ok(flapDist > 8, "5' overhang tail should extend outward from 5' anchor");

  const pPlain = g0.primers.find((p) => p.id === plainPrimer.id);
  assert.ok(pPlain);
  const plainFiveRad = pPlain.start_angle_deg * (Math.PI / 180);
  assert.ok(
    Math.hypot(
      pPlain.tailTipX - (g0.cx + pPlain.radius * Math.cos(plainFiveRad)),
      pPlain.tailTipY - (g0.cy + pPlain.radius * Math.sin(plainFiveRad)),
    ) < 1e-6,
    "primer without tail has tailTip equal to 5' anchor",
  );

  // Circular hit testing: tip, flap midpoint, arc body, and miss at center
  assert.equal(hitTestCircularPrimer(g0, p0.tipX, p0.tipY)?.id, fwdPrimer.id);
  assert.equal(
    hitTestCircularPrimer(g0, (anchor5X + p0.tailTipX) / 2, (anchor5Y + p0.tailTipY) / 2)?.id,
    fwdPrimer.id,
  );
  const pRev0 = g0.primers.find((p) => p.id === revPrimer.id);
  assert.ok(pRev0);
  const midRevRad = ((pRev0.start_angle_deg + pRev0.end_angle_deg) * 0.5) * (Math.PI / 180);
  assert.equal(
    hitTestCircularPrimer(
      g0,
      g0.cx + pRev0.radius * Math.cos(midRevRad),
      g0.cy + pRev0.radius * Math.sin(midRevRad),
    )?.id,
    revPrimer.id,
  );
  assert.equal(hitTestCircularPrimer(g0, g0.cx, g0.cy), null);

  // Verify origin-wrapping primer flag
  const pWrap = g0.primers.find((p) => p.id === wrapPrimer.id);
  assert.ok(pWrap && pWrap.wraps_origin);

  // Linear map geometry & hitTestLinearPrimer
  const linFwd: PrimerTS = { ...fwdPrimer, start: 120, end: 140, sequence: fwdTail + seq.slice(120, 140) };
  const linRev: PrimerTS = { ...revPrimer, start: 500, end: 520, sequence: revTail + reverseComplementSeq(seq.slice(500, 520)) };
  const linRec = makeSyntheticRecord({
    id: "nkl_syn_pcr_lin",
    seq,
    topology: "linear",
    primers: [linFwd, linRev],
  });
  const linGeom = buildLinearLayoutGeometry(linRec, 0, len, 900, 320, {
    selectedPrimers: { reverseId: linRev.id },
  });
  const lf = linGeom.primers.find((p) => p.id === linFwd.id);
  const lr = linGeom.primers.find((p) => p.id === linRev.id);
  assert.ok(lf && lr);
  assert.ok(lf.tailX < lf.x && lf.tailY < lf.y, "fwd 5' overhang flap goes left-up");
  assert.ok(lr.tailX > lr.x + lr.width && lr.tailY > lr.y, "rev 5' overhang flap goes right-down");
  assert.equal(lr.selected, true);

  assert.equal(hitTestLinearPrimer(linGeom, lf.x + lf.width * 0.5, lf.y)?.id, linFwd.id);
  assert.equal(hitTestLinearPrimer(linGeom, lr.tailX, lr.tailY)?.id, linRev.id);
  assert.equal(hitTestLinearPrimer(linGeom, 10, 300), null);

  // 2-Click PCR amplicon computation: circular origin-wrapping with 5' tails
  const circAmp = computePrimerPairAmplicon(circRec, fwdPrimer.id, revPrimer.id);
  assert.equal(circAmp.ok, true);
  assert.equal(circAmp.wrapsOrigin, true);
  assert.equal(circAmp.templateSpanBp, 170);
  assert.equal(circAmp.totalTailBp, 12);
  assert.equal(circAmp.ampliconLengthBp, 182);
  assert.equal(circAmp.minTm, 58.1);
  assert.equal(circAmp.deltaTm, 4.3);
  assert.equal(
    circAmp.previewSequence,
    fwdTail + seq.slice(950, 1000) + seq.slice(0, 120) + reverseComplementSeq(revTail),
  );

  // 2-Click PCR amplicon computation: linear
  const linAmp = computePrimerPairAmplicon(linRec, linFwd.id, linRev.id);
  assert.equal(linAmp.ok, true);
  assert.equal(linAmp.wrapsOrigin, false);
  assert.equal(linAmp.templateSpanBp, 400);
  assert.equal(linAmp.ampliconLengthBp, 412);
  assert.equal(
    linAmp.previewSequence,
    fwdTail + seq.slice(120, 520) + reverseComplementSeq(revTail),
  );

  // Divergent linear primers fail cleanly
  const badLinRec = makeSyntheticRecord({
    id: "nkl_syn_pcr_bad_lin",
    seq,
    topology: "linear",
    primers: [
      { ...linFwd, start: 600, end: 620 },
      { ...linRev, start: 200, end: 220 },
    ],
  });
  const badAmp = computePrimerPairAmplicon(badLinRec, linFwd.id, linRev.id);
  assert.equal(badAmp.ok, false);
  assert.match(badAmp.error ?? "", /diverge/i);

  // Primer Tm estimation
  assert.equal(estimatePrimerTm("ATG"), null);
  assert.equal(estimatePrimerTm("ATGCATGC"), 24); // Wallace rule for <14 nt: 4 AT * 2 + 4 GC * 4 = 24
  const tm50 = estimatePrimerTm("ATGGCTAGCGATCGATCGAT", 50);
  const tm150 = estimatePrimerTm("ATGGCTAGCGATCGATCGAT", 150);
  assert.ok(tm50 !== null && tm50 > 45 && tm50 < 75);
  assert.ok(tm150 !== null && tm150 > tm50, "higher Na+ raises salt-adjusted Tm");
  assert.ok(Math.abs(bpToAngleDeg(0, 1000, 90) - 0) < 1e-6);
});

test("CDS-phase translation (+1/-1/wraparound), IUPAC motif search, and sequence rows", () => {
  const chars72 = Array.from("C".repeat(72));
  const write72 = (pos: number, s: string): void => {
    for (let i = 0; i < s.length; i++) {
      chars72[(pos + i) % 72] = s[i];
    }
  };
  write72(6, "ATGGCTTAA"); // +1 CDS [6, 15): M at 7, A at 10, * at 13
  write72(18, "TTACAT"); // -1 CDS [18, 24): M at 22, * at 19
  write72(30, "GAATTC"); // EcoRI [30, 36) -> cutTop=1 => cutBp=31
  write72(37, "AACTC"); // -1 GARWT hit [37, 42)
  write72(42, "GATATC"); // EcoRV [42, 48) -> cutTop=3 => cutBp=45
  write72(48, "CTGCAG"); // PstI [48, 54) -> cutTop=5 => cutBp=53
  // Wrapping CDS [70, 7): 70..72 + 0..7 = 9 bp -> ATGGGTTGA
  write72(70, "ATGGGTTGA"); // M at 71, G at 2, * at 5

  const seq72 = chars72.join("");
  const rec = makeSyntheticRecord({
    id: "nkl_syn_cds_seq",
    seq: seq72,
    topology: "circular",
    features: [
      { id: "cds_fwd", type: "CDS", label: "FwdCDS", start: 6, end: 15, strand: 1, qualifiers: {} },
      { id: "cds_rev", type: "CDS", label: "RevCDS", start: 18, end: 24, strand: -1, qualifiers: {} },
      { id: "cds_wrap", type: "CDS", label: "WrapCDS", start: 70, end: 7, strand: 1, qualifiers: {} },
    ],
    primers: [
      {
        id: "prm_row_1",
        name: "RowFwd",
        start: 28,
        end: 38,
        strand: 1,
        tail_len: 4,
        sequence: "ACGT" + seq72.slice(28, 38),
        tm: 57.5,
      },
    ],
  });

  const cdsMap = buildCdsPhaseTranslations(rec);
  assert.equal(cdsMap.get(7)?.aa, "M");
  assert.equal(cdsMap.get(7)?.strand, 1);
  assert.equal(cdsMap.get(10)?.aa, "A");
  assert.equal(cdsMap.get(13)?.aa, "*");

  assert.equal(cdsMap.get(22)?.aa, "M");
  assert.equal(cdsMap.get(22)?.strand, -1);
  assert.equal(cdsMap.get(19)?.aa, "*");

  assert.equal(cdsMap.get(71)?.aa, "M");
  assert.equal(cdsMap.get(2)?.aa, "G");
  assert.equal(cdsMap.get(5)?.aa, "*");

  // IUPAC motif search across both strands and origin wraparound
  const motifArr = Array.from("C".repeat(72));
  motifArr[69] = "G";
  motifArr[70] = "A";
  motifArr[71] = "A";
  motifArr[0] = "A";
  motifArr[1] = "T";
  for (let i = 0; i < 5; i++) motifArr[20 + i] = "AACTC"[i];
  const motifDna = motifArr.join("");

  const circMatches = searchSequenceMotif(motifDna, "GARWT", true);
  assert.ok(circMatches.some((m) => m.strand === 1 && m.start === 69 && m.end === 2));
  assert.ok(circMatches.some((m) => m.strand === -1 && m.start === 20 && m.end === 25));

  const linMatches = searchSequenceMotif(motifDna, "GARWT", false);
  assert.equal(linMatches.some((m) => m.start === 69), false, "linear search must not wrap origin");
  assert.ok(linMatches.some((m) => m.strand === -1 && m.start === 20 && m.end === 25));

  // buildSequenceRows with aligned primerSpans, cdsAaRow, and cutMarkers
  const cuts = scanRestrictionSitesClient(rec, COMMON_RESTRICTION_ENZYMES);
  const win = buildSequenceRows(rec, {
    charsPerRow: 80,
    startRow: 0,
    visibleRows: 1,
    translationMode: "cds_only",
    cutSites: cuts,
    selectedPrimers: { forwardId: "prm_row_1" },
  });
  assert.equal(win.rows.length, 1);
  const row = win.rows[0];
  assert.equal(row.cdsAaRow[7], "M");
  assert.equal(row.cdsAaRow[22], "M");
  assert.equal(row.cdsAaRow[71], "M");
  assert.equal(row.cdsAaRow[2], "G");

  assert.equal(row.primerSpans.length, 1);
  const ps = row.primerSpans[0];
  assert.equal(ps.id, "prm_row_1");
  assert.equal(ps.colStart, 28);
  assert.equal(ps.colEnd, 38);
  assert.equal(ps.has5PrimeTail, true);
  assert.equal(ps.tailSeq, "ACGT");
  assert.equal(ps.is5PrimeEndInRow, true);
  assert.equal(ps.is3PrimeEndInRow, true);
  assert.equal(ps.selected, true);

  const ecoRi = row.cutMarkers.find((m) => m.enzyme === "EcoRI");
  const ecoRv = row.cutMarkers.find((m) => m.enzyme === "EcoRV");
  const pstI = row.cutMarkers.find((m) => m.enzyme === "PstI");
  assert.ok(ecoRi && ecoRv && pstI);
  assert.equal(ecoRi.overhangType, "5prime");
  assert.equal(ecoRi.cutTop, 31);
  assert.equal(ecoRi.cutBottom, 35);
  assert.equal(ecoRv.overhangType, "blunt");
  assert.equal(pstI.overhangType, "3prime");
});

test("Fred GFM Markdown XSS escaping, tables, coordinate chips, and bindCoordinateChips click sync", async () => {
  const md = [
    "# Summary",
    "",
    "<script>alert('xss')</script> <img src=x onerror=alert(1)>",
    "",
    "Bad link: [click](javascript:alert(1))",
    "",
    "Inspect region 120..450 and residue A:82, but keep https://example.org/120..450/A:82 un-chipped.",
    "",
    "| Region | Residue | Status |",
    "| :--- | :---: | ---: |",
    "| 120..450 | A:82 | OK |",
    "",
    "```text",
    "120..450 and A:82 inside fenced code must not become chips",
    "```",
  ].join("\n");

  const html = renderFredMarkdown(md);
  assert.equal(html.includes("<script>"), false);
  assert.equal(html.includes("<img"), false);
  assert.equal(html.includes('href="javascript:'), false);
  assert.ok(html.includes("[click](javascript:alert(1))"));
  assert.ok(html.includes('href="https://example.org/120..450/A:82"'));
  assert.ok(html.includes("&lt;script&gt;"));
  assert.ok(html.includes("&lt;img src=x onerror=alert(1)&gt;"));
  assert.ok(html.includes('<table class="nkl-md-table">'));
  assert.ok(html.includes('class="nkl-md-align-left"'));
  assert.ok(html.includes('class="nkl-md-align-center"'));
  assert.ok(html.includes('class="nkl-md-align-right"'));

  // Count emitted coordinate chips: 2 in paragraph + 2 in table (none in bare URL or fenced block)
  const bpMatches = html.match(/class="nkl-coord-chip is-bp"/g) ?? [];
  const resMatches = html.match(/class="nkl-coord-chip is-residue"/g) ?? [];
  assert.equal(bpMatches.length, 2);
  assert.equal(resMatches.length, 2);
  assert.ok(html.includes('data-bp-start="120" data-bp-end="450"'));
  assert.ok(html.includes('data-residue-ref="A:82" data-chain="A" data-res-seq="82"'));
  assert.ok(html.includes("120..450 and A:82 inside fenced code must not become chips"));

  // Ensure text inside HTML-like tag payload is escaped and never generates chips inside attributes
  const tagPayload = renderFredMarkdown('Note: <span title="120..450 A:82">safe</span>');
  assert.equal(tagPayload.includes("<span"), false);
  assert.ok(tagPayload.includes("&lt;span"));

  // bindCoordinateChips click synchronization with WorkbenchStore
  const seqScrollEl = new MiniChipElement("div", "nkl-seq-scroll");
  gAny.document = {
    querySelector: (sel: string) => (sel === ".nkl-seq-scroll" ? seqScrollEl : null),
  };

  const store = new WorkbenchStore();
  const rec = makeSyntheticRecord({
    id: "nkl_syn_chip_rec",
    seq: makeSyntheticSeq(600),
    structures_3d: [
      {
        id: "nkl_syn_pdb_chip",
        source: "synthetic",
        chain: "A",
        dna_start: 60,
        dna_end: 420,
        residue_offset: 1,
      },
    ],
  });
  store.openConstruct(rec, { activate: true });

  const root = new MiniChipElement("div", "nkl-fred-msg");
  const bpChip = new MiniChipElement("button", "nkl-coord-chip is-bp", {
    coordKind: "bp",
    bpStart: "120",
    bpEnd: "450",
  });
  const resChip = new MiniChipElement("button", "nkl-coord-chip is-residue", {
    coordKind: "residue",
    residueRef: "A:82",
    chain: "A",
    resSeq: "82",
  });
  root.appendChild(bpChip);
  root.appendChild(resChip);

  const unbind = bindCoordinateChips(root as unknown as HTMLElement, store);

  bpChip.dispatchClick();
  await new Promise((resolve) => setTimeout(resolve, 10));
  assert.deepEqual(store.getState().selection, [119, 450]);
  assert.equal(store.getState().layout.activePrimaryPane, "sequence");
  assert.equal(seqScrollEl.focused, true);
  assert.ok(seqScrollEl.scrollTop > 0);

  resChip.dispatchClick();
  // Residue A:82 with offset 1, dna_start 60 => codon index 81 => [60 + 81*3, 60 + 81*3 + 3) = [303, 306)
  assert.deepEqual(store.getState().highlightedResidues, ["A:82"]);
  assert.deepEqual(store.getState().selection, [303, 306]);
  assert.equal(store.getState().layout.activePrimaryPane, "molstar");

  // Unbind removes click listener
  unbind();
  store.setSelection(null);
  bpChip.dispatchClick();
  assert.equal(store.getState().selection, null);
});
