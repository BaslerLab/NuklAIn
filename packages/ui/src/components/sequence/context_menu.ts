// Context-sensitive right-click menu across all Workbench viewers, tabs, gels, and history nodes.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { DaemonClient } from "../../api/client.ts";
import type {
  ContextMenuTargetKind,
  FeatureTS,
  HistoryNodeTS,
  PrimerTS,
  SequenceRecordTS,
} from "../../generated/schemas.ts";
import type {
  ContextMenuState,
  WorkbenchState,
  WorkbenchStore,
} from "../../state/store.ts";
import { buildCircularScene, renderCircularMapSvg } from "../../viewers/circular_map.ts";
import {
  buildVirtualGelLanes,
  extractGelBandConstruct,
  hellingSouthernRf,
  renderVirtualGelSvg,
} from "../../viewers/gel_viewer.ts";
import { buildLinearScene, renderLinearMapSvg } from "../../viewers/linear_map.ts";
import {
  extractRecordSlice,
  getEffectiveEnzymeSpecs,
  getRestrictionEnzymeSpec,
  reverseComplementSeq,
  scanRestrictionSitesClient,
  translateReadingFrames,
} from "../../viewers/sequence_editor.ts";
import { estimatePrimerTm } from "./annotation_dialog.ts";
import { exportPrimersToTsv } from "./primer_pcr_bar.ts";

export interface ContextMenuSwatch {
  label: string;
  hex: string;
}

export interface ContextMenuItemDescriptor {
  id: string;
  label: string;
  shortcut?: string;
  danger?: boolean;
  disabled?: boolean;
  dividerBefore?: boolean;
  swatches?: ContextMenuSwatch[];
}

export interface ContextMenuDescriptor {
  targetKind: ContextMenuTargetKind;
  header: string;
  constructId: string | null;
  bp: number | null;
  featureId: string | null;
  primerId: string | null;
  enzyme: string | null;
  items: ContextMenuItemDescriptor[];
}

export const FEATURE_SWATCH_PALETTE: readonly ContextMenuSwatch[] = [
  { label: "CDS Blue", hex: "#2563EB" },
  { label: "Promoter Green", hex: "#059669" },
  { label: "Terminator Red", hex: "#DC2626" },
  { label: "Origin Amber", hex: "#D97706" },
  { label: "Primer Violet", hex: "#7C3AED" },
  { label: "RBS Teal", hex: "#0D9488" },
  { label: "Pink", hex: "#DB2777" },
  { label: "Slate", hex: "#64748B" },
];

function copyTextToClipboard(text: string): void {
  if (typeof navigator !== "undefined" && navigator.clipboard?.writeText) {
    void navigator.clipboard.writeText(text).catch(() => {});
    return;
  }
  if (typeof document !== "undefined") {
    const ta = document.createElement("textarea");
    ta.value = text;
    ta.style.position = "fixed";
    ta.style.left = "-9999px";
    document.body.appendChild(ta);
    ta.select();
    try {
      document.execCommand("copy");
    } catch {
      // Ignore unsupported environments
    }
    document.body.removeChild(ta);
  }
}

function downloadSvgArtifact(filename: string, svg: string): void {
  if (typeof document === "undefined" || typeof URL === "undefined" || typeof Blob === "undefined") {
    return;
  }
  try {
    const blob = new Blob([svg], { type: "image/svg+xml;charset=utf-8" });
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
    // Headless DOM without Blob URL support
  }
}

function computeClientFragmentSizes(
  rec: SequenceRecordTS,
  enzymeName: string,
): number[] {
  const len = Math.max(1, rec.current.length);
  const cuts = scanRestrictionSitesClient(rec)
    .filter((c) => c.enzyme.toLowerCase() === enzymeName.toLowerCase())
    .map((c) => ((c.cut_bp % len) + len) % len)
    .sort((a, b) => a - b);
  const unique = Array.from(new Set(cuts));
  if (unique.length === 0) {
    return [len];
  }
  if (rec.topology === "circular") {
    if (unique.length === 1) {
      return [len];
    }
    const sizes: number[] = [];
    for (let i = 0; i < unique.length; i++) {
      const a = unique[i];
      const b = unique[(i + 1) % unique.length];
      sizes.push(b > a ? b - a : len - a + b);
    }
    return sizes.sort((a, b) => b - a);
  }
  const pts = [0, ...unique, len];
  const sizes: number[] = [];
  for (let i = 0; i < pts.length - 1; i++) {
    const sz = pts[i + 1] - pts[i];
    if (sz > 0) {
      sizes.push(sz);
    }
  }
  return sizes.sort((a, b) => b - a);
}

function resolveSpanFromState(
  rec: SequenceRecordTS | null,
  state: WorkbenchState,
  feat: FeatureTS | null,
): [number, number] {
  if (!rec || rec.current.length === 0) {
    return [0, 0];
  }
  const len = rec.current.length;
  const ctx = state.contextMenu;
  if (state.selection && state.selection[0] !== state.selection[1]) {
    return [
      Math.max(0, Math.min(len - 1, state.selection[0])),
      Math.max(1, Math.min(len, state.selection[1])),
    ];
  }
  if (feat) {
    return [feat.start, feat.end];
  }
  const anchor = ctx.bp !== null ? Math.max(0, Math.min(len - 1, ctx.bp)) : 0;
  const end =
    rec.topology === "circular"
      ? (anchor + Math.min(24, len)) % len || Math.min(len, anchor + 24)
      : Math.min(len, anchor + Math.min(24, len - anchor));
  return [anchor, Math.max(anchor + 1, end)];
}

export function inferContextMenuTargetKind(state: WorkbenchState): ContextMenuTargetKind {
  const ctx = state.contextMenu;
  if (ctx.targetKind) {
    return ctx.targetKind;
  }
  if (ctx.gelBand) {
    return "gel_band";
  }
  if (ctx.historyOpId) {
    return "history_node";
  }
  if (ctx.constructTabId) {
    return "construct_tab";
  }
  if (ctx.primerId) {
    return "primer";
  }
  if (ctx.enzyme) {
    return "enzyme";
  }
  if (ctx.featureId) {
    return "feature";
  }
  return "sequence";
}

function findConstructForContext(state: WorkbenchState): SequenceRecordTS | null {
  const ctx = state.contextMenu;
  const targetId = ctx.constructTabId ?? ctx.constructId ?? state.activeConstructId;
  if (targetId) {
    const found = state.constructs.find((c) => c.id === targetId);
    if (found) {
      return found;
    }
  }
  return state.constructs.find((c) => c.id === state.activeConstructId) ?? state.constructs[0] ?? null;
}

/** Pure declarative descriptor builder covering all 9 NuklAIn context menu targets. */
export function buildContextMenuDescriptor(state: WorkbenchState): ContextMenuDescriptor {
  const ctx = state.contextMenu;
  const targetKind = inferContextMenuTargetKind(state);
  const rec = findConstructForContext(state);
  const feat =
    rec && ctx.featureId
      ? rec.current.features.find((f) => f.id === ctx.featureId) ?? null
      : null;
  const primer =
    rec && ctx.primerId
      ? rec.current.primers.find((p) => p.id === ctx.primerId) ?? null
      : null;
  const [selStart, selEnd] = resolveSpanFromState(rec, state, feat);
  const spanLen = rec
    ? rec.topology === "circular" && selStart > selEnd
      ? rec.current.length - selStart + selEnd
      : Math.max(0, selEnd - selStart)
    : 0;

  if (targetKind === "gel_band") {
    const gb = ctx.gelBand;
    const laneName = gb?.laneName ?? "Sample";
    const sizeBp = gb?.sizeBp ?? rec?.current.length ?? 0;
    return {
      targetKind,
      header: `Gel Band: ${laneName} · ${sizeBp.toLocaleString()} bp`,
      constructId: rec?.id ?? null,
      bp: ctx.bp,
      featureId: null,
      primerId: null,
      enzyme: null,
      items: [
        { id: "inspect_band", label: "Inspect Band Size", shortcut: `${sizeBp} bp` },
        {
          id: "extract_band",
          label: "Extract Fragment as New Construct",
          shortcut: "Linearize",
          disabled: sizeBp <= 0,
        },
        { id: "export_gel_svg", label: "Export Gel SVG", dividerBefore: true },
        { id: "diagnostic_digest", label: "Diagnostic Digest Comparison..." },
        { id: "ask_fred_band", label: "Ask Fred About Band" },
      ],
    };
  }

  if (targetKind === "history_node") {
    const opId = ctx.historyOpId ?? rec?.head_op ?? "head";
    const histNode = rec?.history.find((h) => h.op === opId);
    return {
      targetKind,
      header: histNode ? `History: ${histNode.tool} (${opId})` : `History Node: ${opId}`,
      constructId: rec?.id ?? null,
      bp: ctx.bp,
      featureId: null,
      primerId: null,
      enzyme: null,
      items: [
        { id: "checkout_node", label: "Checkout Node", shortcut: opId.slice(0, 12) },
        { id: "diff_against_head", label: "Diff Against Head" },
        { id: "inspect_provenance", label: "Inspect Provenance", dividerBefore: true },
      ],
    };
  }

  if (targetKind === "construct_tab") {
    const label = rec?.name || rec?.id || ctx.constructTabId || "Construct";
    return {
      targetKind,
      header: `Construct Tab: ${label}`,
      constructId: rec?.id ?? ctx.constructTabId ?? null,
      bp: null,
      featureId: null,
      primerId: null,
      enzyme: null,
      items: [
        { id: "rename_construct", label: "Rename Construct", disabled: !rec },
        { id: "duplicate_construct", label: "Duplicate Construct", disabled: !rec },
        { id: "start_gibson_soe", label: "Gibson / SOE-PCR Assembly...", dividerBefore: true, disabled: !rec },
        { id: "align_trace", label: "Align / Verify Plasmid Reads...", disabled: !rec },
        { id: "export_protocol", label: "Export Bench Protocol", dividerBefore: true, disabled: !rec },
        {
          id: "close_other_tabs",
          label: "Close Other Tabs",
          dividerBefore: true,
          disabled: state.constructs.length <= 1,
        },
        { id: "close_construct", label: "Close Construct", danger: true, disabled: !rec },
      ],
    };
  }

  if (targetKind === "feature" && feat) {
    return {
      targetKind,
      header: `${feat.type}: ${feat.label || feat.id}`,
      constructId: rec?.id ?? null,
      bp: feat.start,
      featureId: feat.id,
      primerId: null,
      enzyme: null,
      items: [
        { id: "select_feature", label: "Select Feature", shortcut: `${feat.start + 1}..${feat.end}` },
        { id: "edit_feature", label: "Edit Feature..." },
        {
          id: "recolor_feature",
          label: "Change Feature Color",
          swatches: [...FEATURE_SWATCH_PALETTE],
        },
        { id: "copy_dna", label: "Copy Sequence (5'→3')", shortcut: `${Math.abs(feat.end - feat.start)} bp`, dividerBefore: true },
        { id: "copy_rc", label: "Copy Reverse Complement", shortcut: "RC" },
        { id: "pcr_amplify", label: "PCR Amplify Feature...", dividerBefore: true },
        { id: "blast_selection", label: "BLAST Feature Sequence..." },
        { id: "silent_mutate", label: "Silent Mutate / Domesticate Enzyme..." },
        { id: "delete_feature", label: "Delete Feature", danger: true, dividerBefore: true },
        { id: "ask_fred_feature", label: "Ask Fred About Feature" },
      ],
    };
  }

  if (targetKind === "primer" && primer) {
    const isSelected =
      (primer.strand === 1 && state.selectedPrimers.forwardId === primer.id) ||
      (primer.strand === -1 && state.selectedPrimers.reverseId === primer.id);
    const primerSeq = primer.sequence || "";
    const primerTm = typeof primer.tm === "number" ? primer.tm : estimatePrimerTm(primerSeq);
    return {
      targetKind,
      header: `Primer: ${primer.name} (${primer.strand === 1 ? "+" : "-"})`,
      constructId: rec?.id ?? null,
      bp: primer.start,
      featureId: null,
      primerId: primer.id,
      enzyme: null,
      items: [
        {
          id: "toggle_primer",
          label: isSelected ? "Deselect Primer for PCR" : "Select Primer for PCR",
          shortcut: primer.strand === 1 ? "Fwd +" : "Rev -",
        },
        { id: "copy_primer_seq", label: "Copy Primer 5'→3'", shortcut: `${primerSeq.length} nt` },
        {
          id: "inspect_primer_pcr",
          label: "Inspect Tm & Pair PCR",
          shortcut: primerTm !== null ? `${primerTm.toFixed(1)}°C` : undefined,
        },
        { id: "reverse_pair_selection", label: "Reverse-Pair Selection" },
        { id: "pcr_amplify", label: "Simulate / Open PCR..." },
        { id: "export_oligo_tsv", label: "Export Oligo Order Sheet (.tsv)" },
        { id: "copy_rc", label: "Copy Reverse Complement", shortcut: "RC", dividerBefore: true },
        { id: "ask_fred_primer", label: "Ask Fred About Primer" },
      ],
    };
  }

  if (targetKind === "enzyme" && ctx.enzyme) {
    const enz = ctx.enzyme;
    const spec = getRestrictionEnzymeSpec(enz);
    const armedAlready = state.armedDigestEnzymes.some(
      (e) => e.toLowerCase() === enz.toLowerCase(),
    );
    return {
      targetKind,
      header: `Cut site: ${enz} @ ${(ctx.bp ?? 0) + 1} bp`,
      constructId: rec?.id ?? null,
      bp: ctx.bp,
      featureId: null,
      primerId: null,
      enzyme: enz,
      items: [
        { id: "select_recognition_site", label: "Select Recognition Site", shortcut: spec?.site ?? enz },
        { id: "jump_to_cut", label: "Jump to Cut Site", shortcut: `${(ctx.bp ?? 0) + 1} bp` },
        {
          id: "arm_digest",
          label: armedAlready ? `Armed: ${enz} (2-Click Digest)` : `Arm 2-Click Digest (${enz})`,
        },
        { id: "simulate_digest", label: `Simulate Virtual Digest (${enz})` },
        { id: "compatible_end_enzymes", label: "Compatible-End Enzymes..." },
        { id: "diagnostic_digest", label: "Diagnostic Digest...", dividerBefore: true },
        { id: "silent_mutate", label: `Silently Mutate Out ${enz} (SDM)` },
        {
          id: "copy_motif",
          label: "Copy Recognition Motif",
          shortcut: spec?.site ?? enz,
          dividerBefore: true,
        },
        { id: "ask_fred_enzyme", label: `Ask Fred About ${enz}` },
      ],
    };
  }

  if (targetKind === "circular_canvas") {
    const gcOn = state.uiConfig.circular_map.show_gc_ring;
    const ancOn = state.mapColorMode === "ancestor_origin";
    return {
      targetKind,
      header: `Circular Map @ ${((ctx.bp ?? 0) + 1).toLocaleString()} bp`,
      constructId: rec?.id ?? null,
      bp: ctx.bp,
      featureId: null,
      primerId: null,
      enzyme: null,
      items: [
        {
          id: "set_origin",
          label: "Set Origin Here",
          shortcut: `${(ctx.bp ?? 0) + 1} bp`,
          disabled: !rec || rec.topology !== "circular",
        },
        {
          id: "toggle_topology",
          label: rec?.topology === "circular" ? "Set Topology: Linear" : "Set Topology: Circular",
          disabled: !rec,
        },
        {
          id: "revcomp_construct",
          label: "Reverse-Complement Construct",
          disabled: !rec,
        },
        {
          id: "toggle_gc_ring",
          label: gcOn ? "Toggle GC Ring (Off)" : "Toggle GC Ring (On)",
          dividerBefore: true,
        },
        {
          id: "toggle_ancestor_color",
          label: ancOn ? "Toggle Ancestor Coloring (Off)" : "Toggle Ancestor Coloring (On)",
        },
        { id: "export_circular_svg", label: "Export Figure SVG", dividerBefore: true, disabled: !rec },
      ],
    };
  }

  if (targetKind === "linear_canvas") {
    const ancOn = state.mapColorMode === "ancestor_origin";
    return {
      targetKind,
      header: `Linear Map @ ${((ctx.bp ?? 0) + 1).toLocaleString()} bp`,
      constructId: rec?.id ?? null,
      bp: ctx.bp,
      featureId: null,
      primerId: null,
      enzyme: null,
      items: [
        { id: "zoom_to_selection", label: "Zoom to Selection", disabled: !state.selection },
        { id: "reset_zoom", label: "Reset Zoom" },
        {
          id: "toggle_topology",
          label: rec?.topology === "circular" ? "Set Topology: Linear" : "Set Topology: Circular",
          dividerBefore: true,
          disabled: !rec,
        },
        {
          id: "toggle_ancestor_color",
          label: ancOn ? "Toggle Ancestor Coloring (Off)" : "Toggle Ancestor Coloring (On)",
        },
        { id: "export_linear_svg", label: "Export Figure SVG", dividerBefore: true, disabled: !rec },
      ],
    };
  }

  // Default: sequence
  const seqHeader =
    ctx.bp !== null
      ? `Position: ${(ctx.bp + 1).toLocaleString()} bp · Sel ${selStart + 1}..${selEnd}`
      : `Selection ${selStart + 1}..${selEnd}`;
  const items: ContextMenuItemDescriptor[] = [
    { id: "copy_dna", label: "Copy Selection (5'→3')", shortcut: `${spanLen} bp`, disabled: spanLen === 0 },
    { id: "copy_rc", label: "Copy Reverse Complement", shortcut: "RC", disabled: spanLen === 0 },
    { id: "translate_region", label: "Translate Region", shortcut: "AA", disabled: spanLen < 3 },
    { id: "add_feature", label: "Add Feature Here...", dividerBefore: true, disabled: !rec },
    { id: "design_primer", label: "Design/Add Primer at Selection...", disabled: !rec },
    { id: "mutagenesis_sdm", label: "Mutate Codon (SDM)...", dividerBefore: true, disabled: !rec },
    { id: "silent_mutate", label: "Silent Mutate (SDM)...", disabled: !rec },
    { id: "pcr_amplify", label: "PCR Amplify Selection...", disabled: !rec },
    { id: "start_gibson_soe", label: "Gibson / SOE-PCR Wizard...", disabled: !rec },
    { id: "entry_vector_check", label: "Entry Vector Check...", disabled: !rec },
    { id: "blast_selection", label: "BLAST Selection...", dividerBefore: true, disabled: !rec || spanLen === 0 },
    { id: "align_trace", label: "Align Trace / Reads...", disabled: !rec },
    { id: "ask_fred_selection", label: "Ask Fred About Selection", dividerBefore: true },
  ];
  if (ctx.enzyme) {
    items.push({
      id: "simulate_digest",
      label: `Restriction Digest with ${ctx.enzyme}`,
      dividerBefore: true,
    });
  }
  return {
    targetKind: "sequence",
    header: seqHeader,
    constructId: rec?.id ?? null,
    bp: ctx.bp,
    featureId: feat?.id ?? null,
    primerId: primer?.id ?? null,
    enzyme: ctx.enzyme,
    items,
  };
}

function rotateCircularRecord(rec: SequenceRecordTS, originBp: number): SequenceRecordTS {
  const len = rec.current.length;
  if (len <= 1) {
    return rec;
  }
  const shift = ((originBp % len) + len) % len;
  if (shift === 0) {
    return rec;
  }
  const seq = rec.current.seq.join("");
  const rotatedSeq = seq.slice(shift) + seq.slice(0, shift);
  const wrapCoord = (bp: number): number => (((bp - shift) % len) + len) % len;
  const features: FeatureTS[] = rec.current.features.map((f) => ({
    ...f,
    start: wrapCoord(f.start),
    end: wrapCoord(f.end) || len,
  }));
  const primers: PrimerTS[] = rec.current.primers.map((p) => ({
    ...p,
    start: wrapCoord(p.start),
    end: wrapCoord(p.end) || len,
  }));
  const nextOp = `op_origin_${Date.now().toString(36)}`;
  const node: HistoryNodeTS = {
    op: nextOp,
    parents: rec.head_op ? [rec.head_op] : [],
    tool: "seq_edit",
    actor: "user",
    timestamp_utc: new Date().toISOString(),
    params: { operation: "set_origin", origin_bp: shift },
    patch: { fwd: [{ op: "rotate", shift_bp: shift }], rev: [{ op: "rotate", shift_bp: -shift }] },
  };
  return {
    ...rec,
    head_op: nextOp,
    current: {
      ...rec.current,
      seq: rotatedSeq ? [rotatedSeq] : [],
      features,
      primers,
    },
    history: [...rec.history, node],
  };
}

function reverseComplementRecord(rec: SequenceRecordTS): SequenceRecordTS {
  const len = rec.current.length;
  const rcSeq = reverseComplementSeq(rec.current.seq.join(""));
  const flipSpan = (s: number, e: number): [number, number] => [
    Math.max(0, len - e),
    Math.min(len, len - s),
  ];
  const features: FeatureTS[] = rec.current.features.map((f) => {
    const [ns, ne] = flipSpan(f.start, f.end);
    return { ...f, start: ns, end: ne, strand: f.strand === 1 ? -1 : 1 };
  });
  const primers: PrimerTS[] = rec.current.primers.map((p) => {
    const [ns, ne] = flipSpan(p.start, p.end);
    return { ...p, start: ns, end: ne, strand: p.strand === 1 ? -1 : 1 };
  });
  const nextOp = `op_rc_${Date.now().toString(36)}`;
  const node: HistoryNodeTS = {
    op: nextOp,
    parents: rec.head_op ? [rec.head_op] : [],
    tool: "seq_edit",
    actor: "user",
    timestamp_utc: new Date().toISOString(),
    params: { operation: "reverse_complement" },
    patch: { fwd: [{ op: "revcomp" }], rev: [{ op: "revcomp" }] },
  };
  return {
    ...rec,
    head_op: nextOp,
    current: {
      ...rec.current,
      seq: rcSeq ? [rcSeq] : [],
      features,
      primers,
    },
    history: [...rec.history, node],
  };
}

export class SequenceContextMenu {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private menuEl: HTMLElement;
  private lastOpenKey: string;
  private unsubscribe: () => void;
  private onKeyDown: (ev: KeyboardEvent) => void;
  private onPointerDown: (ev: MouseEvent) => void;

  constructor(container: HTMLElement, store: WorkbenchStore, client: DaemonClient) {
    this.container = container;
    this.store = store;
    this.client = client;
    this.lastOpenKey = "";

    this.menuEl = document.createElement("div");
    this.menuEl.className = "nkl-ctx-menu";
    this.menuEl.setAttribute("role", "menu");
    this.menuEl.style.display = "none";
    this.container.appendChild(this.menuEl);

    this.onKeyDown = (ev: KeyboardEvent) => {
      if (ev.key === "Escape" && this.store.getState().contextMenu.open) {
        this.store.closeContextMenu();
      }
    };
    this.onPointerDown = (ev: MouseEvent) => {
      if (!this.store.getState().contextMenu.open) {
        return;
      }
      const target = ev.target as Node | null;
      if (target && !this.menuEl.contains(target)) {
        this.store.closeContextMenu();
      }
    };

    if (typeof document !== "undefined") {
      document.addEventListener("keydown", this.onKeyDown);
      document.addEventListener("mousedown", this.onPointerDown);
    }

    this.unsubscribe = this.store.subscribe(() => this.render());
  }

  private sendToFred(prompt: string): void {
    this.store.setFredDockOpen(true);
    if (typeof document !== "undefined") {
      const textarea = document.querySelector(".nkl-fred-textarea") as HTMLTextAreaElement | null;
      if (textarea) {
        textarea.value = prompt;
        textarea.focus();
        textarea.dispatchEvent(new Event("input", { bubbles: true }));
      }
    }
    copyTextToClipboard(prompt);
    this.store.pushToast("Prompt loaded into Fred dock (and copied).", "info");
  }

  private makeItem(
    label: string,
    onClick: () => void,
    options: { shortcut?: string; danger?: boolean; disabled?: boolean } = {},
  ): HTMLButtonElement {
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = "nkl-ctx-item";
    btn.setAttribute("role", "menuitem");
    if (options.danger) {
      btn.classList.add("is-danger");
    }
    btn.disabled = Boolean(options.disabled);

    const lblSpan = document.createElement("span");
    lblSpan.className = "nkl-ctx-item-label";
    lblSpan.textContent = label;
    btn.appendChild(lblSpan);

    if (options.shortcut) {
      const meta = document.createElement("span");
      meta.className = "nkl-ctx-item-meta";
      meta.textContent = options.shortcut;
      btn.appendChild(meta);
    }

    btn.addEventListener("click", () => {
      onClick();
    });
    return btn;
  }

  private makeDivider(): HTMLElement {
    const div = document.createElement("div");
    div.className = "nkl-ctx-divider";
    div.setAttribute("role", "separator");
    return div;
  }

  private async handleDigestEnzyme(rec: SequenceRecordTS, enzyme: string): Promise<void> {
    this.store.closeContextMenu();
    const armed = this.store.getState().armedDigestEnzymes;
    const enzymes = armed.length >= 2 && armed.includes(enzyme) ? [...armed] : [enzyme];
    let fragmentSizes: number[] = [];
    const hasDigestTool = this.store.getState().tools.some((t) => t.tool_id === "digest");
    if (hasDigestTool) {
      try {
        const res = await this.client.invokeTool("digest", {
          record: rec,
          enzymes,
        });
        const fragments = res.output?.fragments as Array<{ length_bp?: number; length?: number }> | undefined;
        if (Array.isArray(fragments) && fragments.length > 0) {
          fragmentSizes = fragments
            .map((f) => Number(f.length_bp ?? f.length ?? 0))
            .filter((n) => Number.isFinite(n) && n > 0);
        }
      } catch {
        fragmentSizes = [];
      }
    }
    if (fragmentSizes.length === 0) {
      const len = Math.max(1, rec.current.length);
      const wanted = new Set(enzymes.map((e) => e.toLowerCase()));
      const cuts = scanRestrictionSitesClient(rec)
        .filter((c) => wanted.has(c.enzyme.toLowerCase()))
        .map((c) => ((c.cut_bp % len) + len) % len);
      const unique = Array.from(new Set(cuts)).sort((a, b) => a - b);
      if (unique.length === 0) {
        fragmentSizes = [len];
      } else if (enzymes.length === 1) {
        fragmentSizes = computeClientFragmentSizes(rec, enzymes[0]);
      } else if (rec.topology === "circular") {
        fragmentSizes = unique.map((cur, i) => {
          const nxt = unique[(i + 1) % unique.length];
          return nxt > cur ? nxt - cur : len - cur + nxt;
        });
      } else {
        const pts = [0, ...unique, len];
        for (let i = 0; i < pts.length - 1; i++) {
          if (pts[i + 1] > pts[i]) fragmentSizes.push(pts[i + 1] - pts[i]);
        }
      }
    }
    const label = enzymes.join(" + ");
    const laneId = `${rec.id}_${enzymes.join("_")}`;
    const existing = this.store.getState().digestPreviewLanes.filter((l) => l.id !== laneId);
    this.store.setDigestPreviewLanes([
      {
        id: laneId,
        name: `${rec.name || rec.id} (${label})`,
        fragmentSizesBp: fragmentSizes,
      },
      ...existing.slice(0, 3),
    ]);
    this.store.setActivePane("gel");
    this.store.pushToast(
      `${label} digest (${fragmentSizes.length} fragment${fragmentSizes.length === 1 ? "" : "s"}: ${fragmentSizes.join(", ")} bp)`,
      "ok",
    );
  }

  private async handleDeleteFeature(rec: SequenceRecordTS, feat: FeatureTS): Promise<void> {
    this.store.closeContextMenu();
    const toolIds = new Set(this.store.getState().tools.map((t) => t.tool_id));
    let updated: SequenceRecordTS | null = null;
    try {
      if (toolIds.has("feature_edit") && !toolIds.has("seq_edit")) {
        const res = await this.client.invokeTool("feature_edit", {
          record: rec,
          action: "remove",
          feature_id: feat.id,
        });
        updated = (res.output?.record as SequenceRecordTS | undefined) ?? null;
      } else {
        const res = await this.client.invokeTool("seq_edit", {
          record: rec,
          operation: "annotate",
          annotate_action: "remove",
          feature_id: feat.id,
        });
        updated = (res.output?.record as SequenceRecordTS | undefined) ?? null;
      }
    } catch {
      updated = null;
    }

    if (!updated) {
      const nextOp = `op_feat_del_${Date.now().toString(36)}`;
      const historyNode: HistoryNodeTS = {
        op: nextOp,
        parents: rec.head_op ? [rec.head_op] : [],
        tool: "seq_edit",
        actor: "user",
        timestamp_utc: new Date().toISOString(),
        params: {
          operation: "annotate",
          annotate_action: "remove",
          feature_id: feat.id,
        },
        patch: {
          fwd: [{ op: "feat_del", id: feat.id }],
          rev: [{ op: "feat_add", feature: feat }],
        },
      };
      updated = {
        ...rec,
        head_op: nextOp,
        current: {
          ...rec.current,
          features: rec.current.features.filter((f) => f.id !== feat.id),
        },
        history: [...rec.history, historyNode],
      };
    }

    this.store.updateConstruct(updated);
    this.store.pushToast(`Deleted feature "${feat.label || feat.id}"`, "info");
  }

  private executeAction(
    itemId: string,
    state: WorkbenchState,
    ctx: ContextMenuState,
    rec: SequenceRecordTS | null,
    feat: FeatureTS | null,
    primer: PrimerTS | null,
    selStart: number,
    selEnd: number,
    slice: string,
  ): void {
    const anchorBp = ctx.bp ?? selStart;

    switch (itemId) {
      case "copy_dna": {
        copyTextToClipboard(slice);
        this.store.closeContextMenu();
        this.store.pushToast(`Copied ${slice.length.toLocaleString()} bp (5'→3').`, "ok");
        return;
      }
      case "copy_rc": {
        const rc = reverseComplementSeq(slice);
        copyTextToClipboard(rc);
        this.store.closeContextMenu();
        this.store.pushToast(`Copied reverse complement (${rc.length.toLocaleString()} bp).`, "ok");
        return;
      }
      case "translate_region": {
        const frames = translateReadingFrames(slice, "linear", [1]);
        const aa = frames[0]?.protein ?? "";
        copyTextToClipboard(aa);
        this.store.closeContextMenu();
        this.store.pushToast(`Translated ${aa.length} aa (copied to clipboard): ${aa.slice(0, 32)}`, "ok");
        return;
      }
      case "add_feature": {
        this.store.closeContextMenu();
        this.store.openAnnotationDialog({
          mode: "feature",
          initialStart: selStart,
          initialEnd: selEnd,
          strand: 1,
          label: "",
          featureType: "misc_feature",
          featureId: null,
        });
        return;
      }
      case "design_primer": {
        if (!rec) return;
        const primerSpanEnd =
          slice.length >= 15 && slice.length <= 45
            ? selEnd
            : rec.topology === "circular"
              ? (selStart + Math.min(22, rec.current.length)) % rec.current.length ||
                Math.min(rec.current.length, selStart + 22)
              : Math.min(rec.current.length, selStart + 22);
        const oligo = extractRecordSlice(rec, selStart, primerSpanEnd);
        const tm = estimatePrimerTm(oligo);
        this.store.closeContextMenu();
        this.store.openAnnotationDialog({
          mode: "primer",
          initialStart: selStart,
          initialEnd: primerSpanEnd,
          strand: 1,
          primerName: `primer_${selStart + 1}_fwd`,
          tm,
        });
        return;
      }
      case "mutagenesis_sdm": {
        if (!rec) return;
        const enclosingCds = rec.current.features.find(
          (f) => f.type === "CDS" && anchorBp >= f.start && anchorBp < f.end,
        );
        this.store.closeContextMenu();
        this.store.openWizardHost("mutagenesis_3d", {
          inputs: {
            construct: rec.id,
            start_bp: selStart,
            end_bp: selEnd,
            position_bp: anchorBp,
            cds_feature_id: enclosingCds?.id ?? "",
          },
        });
        return;
      }
      case "pcr_amplify": {
        if (!rec) return;
        this.store.closeContextMenu();
        this.store.openWizardHost("pcr_primer", {
          inputs: {
            construct: rec.id,
            target_start: selStart,
            target_end: selEnd,
            start_bp: selStart,
            end_bp: selEnd,
          },
        });
        return;
      }
      case "ask_fred_selection": {
        this.store.closeContextMenu();
        this.sendToFred(
          `Inspect construct ${rec?.name || rec?.id || "active"} region ${selStart + 1}..${selEnd} (${slice.length} bp).`,
        );
        return;
      }
      case "select_feature": {
        if (feat) {
          this.store.selectFeature(feat.id, { selection: [feat.start, feat.end] });
        }
        this.store.closeContextMenu();
        return;
      }
      case "edit_feature": {
        if (!feat) return;
        this.store.closeContextMenu();
        this.store.openAnnotationDialog({
          mode: "feature",
          initialStart: feat.start,
          initialEnd: feat.end,
          strand: feat.strand,
          label: feat.label,
          featureType: feat.type,
          featureId: feat.id,
        });
        return;
      }
      case "delete_feature": {
        if (rec && feat) {
          void this.handleDeleteFeature(rec, feat);
        }
        return;
      }
      case "ask_fred_feature": {
        this.store.closeContextMenu();
        this.sendToFred(
          `Analyze feature "${feat?.label || feat?.id || ""}" (${feat?.type || ""}) on ${rec?.name || rec?.id || "construct"} at ${(feat?.start ?? 0) + 1}..${feat?.end ?? 0}.`,
        );
        return;
      }
      case "toggle_primer": {
        if (primer) {
          this.store.togglePrimerSelection(primer.id, primer.strand);
        }
        this.store.closeContextMenu();
        return;
      }
      case "copy_primer_seq": {
        if (primer) {
          const seq = primer.sequence || "";
          copyTextToClipboard(seq);
          this.store.pushToast(`Copied primer ${primer.name} (${seq.length} nt).`, "ok");
        }
        this.store.closeContextMenu();
        return;
      }
      case "inspect_primer_pcr": {
        if (primer) {
          const tm = typeof primer.tm === "number" ? primer.tm : estimatePrimerTm(primer.sequence || "");
          this.store.togglePrimerSelection(primer.id, primer.strand);
          this.store.setActivePane("primers");
          this.store.pushToast(
            `${primer.name}: ${(primer.sequence || "").length} nt · Tm=${tm != null ? `${tm.toFixed(1)}°C` : "N/A"}`,
            "info",
          );
        }
        this.store.closeContextMenu();
        return;
      }
      case "reverse_pair_selection": {
        if (rec && primer) {
          const opp = rec.current.primers.find((p) => p.strand !== primer.strand) ?? null;
          this.store.togglePrimerSelection(primer.id, primer.strand);
          if (opp) {
            this.store.togglePrimerSelection(opp.id, opp.strand);
          }
          this.store.setActivePane("primers");
        }
        this.store.closeContextMenu();
        return;
      }
      case "export_oligo_tsv": {
        if (rec && rec.current.primers.length > 0) {
          const tsv = exportPrimersToTsv(rec.current.primers, rec.name || rec.id);
          copyTextToClipboard(tsv);
          this.store.pushToast(
            `Copied ${rec.current.primers.length} primers as vendor Oligo Order .tsv.`,
            "ok",
          );
        }
        this.store.closeContextMenu();
        return;
      }
      case "ask_fred_primer": {
        this.store.closeContextMenu();
        this.sendToFred(
          `Evaluate primer ${primer?.name || ""} (5'-${primer?.sequence || ""}-3') on ${rec?.name || rec?.id || "construct"} for Tm, hairpins, and specificity.`,
        );
        return;
      }
      case "select_recognition_site":
      case "jump_to_cut": {
        const bp = ctx.bp ?? 0;
        let siteRange: [number, number] = [bp, rec ? Math.min(rec.current.length, bp + 6) : bp + 6];
        if (rec && ctx.enzyme) {
          const specs = getEffectiveEnzymeSpecs(state.enzymeCatalog, "all");
          const cuts = scanRestrictionSitesClient(rec, specs).filter(
            (c) => c.enzyme.toLowerCase() === ctx.enzyme!.toLowerCase(),
          );
          let nearest = cuts[0] ?? null;
          let bestDist = Number.POSITIVE_INFINITY;
          for (const c of cuts) {
            const d = Math.min(Math.abs(c.site_start - bp), Math.abs(c.cut_bp - bp));
            if (d < bestDist) {
              bestDist = d;
              nearest = c;
            }
          }
          if (nearest) {
            siteRange = [
              nearest.site_start,
              nearest.site_end > nearest.site_start
                ? nearest.site_end
                : Math.min(rec.current.length, nearest.site_start + (getRestrictionEnzymeSpec(ctx.enzyme)?.site.length ?? 6)),
            ];
          }
        }
        this.store.setSelection(siteRange, { recordSnapshot: true });
        if (itemId === "jump_to_cut") {
          this.store.requestSequenceJump(siteRange[0]);
          this.store.setActivePane("sequence");
        }
        this.store.closeContextMenu();
        return;
      }
      case "compatible_end_enzymes": {
        this.store.closeContextMenu();
        if (ctx.enzyme) {
          this.sendToFred(
            `Find compatible cohesive-end restriction enzymes for ${ctx.enzyme} on ${rec?.name || rec?.id || "active construct"} using enzyme_info.`,
          );
        }
        return;
      }
      case "diagnostic_digest": {
        this.store.closeContextMenu();
        this.store.setActivePane("enzymes", "secondary");
        if (ctx.enzyme) {
          this.store.armDigestEnzyme(ctx.enzyme);
        }
        this.sendToFred(
          `Suggest separating diagnostic restriction digests with gel controls for ${rec?.name || rec?.id || "active construct"}${ctx.enzyme ? ` featuring ${ctx.enzyme}` : ""}.`,
        );
        return;
      }
      case "silent_mutate": {
        this.store.closeContextMenu();
        if (rec) {
          const siteBp = anchorBp + 1;
          this.sendToFred(
            `Use silent_site / seq_edit on ${rec.name || rec.id} around ${ctx.enzyme ? `${ctx.enzyme} site at ${siteBp} bp` : `${selStart + 1}..${selEnd} bp`} to domesticate or watermark without altering any translated amino acid.`,
          );
        }
        return;
      }
      case "start_gibson_soe": {
        this.store.closeContextMenu();
        this.store.openWizardHost("gibson_hifi", {
          inputs: {
            construct: rec?.id ?? "",
            start_bp: selStart,
            end_bp: selEnd,
          },
        });
        return;
      }
      case "entry_vector_check": {
        this.store.closeContextMenu();
        this.store.openWizardHost("multistage_entry_vector", {
          inputs: {
            construct: rec?.id ?? "",
            insert_start: selStart,
            insert_end: selEnd,
          },
        });
        return;
      }
      case "blast_selection": {
        this.store.closeContextMenu();
        this.sendToFred(
          `Run local_blast / NCBI BLAST on the selected ${slice.length} bp region (${selStart + 1}..${selEnd}) of ${rec?.name || rec?.id || "construct"}.`,
        );
        return;
      }
      case "align_trace": {
        this.store.closeContextMenu();
        this.store.setActivePane("sequence");
        this.sendToFred(
          `Align sequencing trace / plasmid reads against ${rec?.name || rec?.id || "active construct"} using align.`,
        );
        return;
      }
      case "arm_digest": {
        if (ctx.enzyme) {
          const armed = this.store.armDigestEnzyme(ctx.enzyme);
          this.store.pushToast(`Armed digest enzymes: ${armed.join(" + ")}`, "info");
        }
        this.store.closeContextMenu();
        return;
      }
      case "simulate_digest": {
        if (rec && ctx.enzyme) {
          void this.handleDigestEnzyme(rec, ctx.enzyme);
        } else {
          this.store.closeContextMenu();
        }
        return;
      }
      case "copy_motif": {
        if (ctx.enzyme) {
          const spec = getRestrictionEnzymeSpec(ctx.enzyme);
          const motif = spec?.site ?? ctx.enzyme;
          copyTextToClipboard(motif);
          this.store.pushToast(`Copied ${ctx.enzyme} recognition motif (${motif}).`, "ok");
        }
        this.store.closeContextMenu();
        return;
      }
      case "ask_fred_enzyme": {
        this.store.closeContextMenu();
        this.sendToFred(
          `Check ${ctx.enzyme || "restriction enzyme"} cut sites and cloning compatibility on ${rec?.name || rec?.id || "construct"}.`,
        );
        return;
      }
      case "set_origin": {
        if (rec && rec.topology === "circular") {
          const rotated = rotateCircularRecord(rec, anchorBp);
          this.store.updateConstruct(rotated);
          this.store.pushToast(`Origin rotated to bp ${anchorBp + 1}.`, "ok");
        }
        this.store.closeContextMenu();
        return;
      }
      case "toggle_topology": {
        if (rec) {
          const nextTopo: "circular" | "linear" = rec.topology === "circular" ? "linear" : "circular";
          this.store.setConstructTopology(rec.id, nextTopo);
          this.store.pushToast(`Topology set to ${nextTopo} (${rec.name || rec.id}).`, "ok");
          void this.client
            .invokeTool("seq_edit", {
              record: rec,
              operation: "set_topology",
              topology: nextTopo,
            })
            .then((res) => {
              const updated = res.output?.record as SequenceRecordTS | undefined;
              if (updated && updated.id) {
                this.store.updateConstruct(updated);
              }
            })
            .catch(() => {});
        }
        this.store.closeContextMenu();
        return;
      }
      case "revcomp_construct": {
        if (rec) {
          const flipped = reverseComplementRecord(rec);
          this.store.updateConstruct(flipped);
          this.store.pushToast(`Reverse-complemented ${rec.name || rec.id}.`, "ok");
        }
        this.store.closeContextMenu();
        return;
      }
      case "toggle_gc_ring": {
        this.store.applyUiConfig({
          ...state.uiConfig,
          circular_map: {
            ...state.uiConfig.circular_map,
            show_gc_ring: !state.uiConfig.circular_map.show_gc_ring,
          },
        });
        this.store.closeContextMenu();
        return;
      }
      case "toggle_ancestor_color": {
        this.store.setMapColorMode(
          state.mapColorMode === "ancestor_origin" ? "feature_type" : "ancestor_origin",
        );
        this.store.closeContextMenu();
        return;
      }
      case "export_circular_svg": {
        if (rec) {
          const scene = buildCircularScene(rec, 640, 640, {
            uiConfig: state.uiConfig,
            darkTheme: state.theme === "dark",
            colorMode: state.mapColorMode,
          });
          const svg = renderCircularMapSvg(scene);
          downloadSvgArtifact(`${rec.id}_circular.svg`, svg);
          copyTextToClipboard(svg);
          this.store.pushToast(`Exported circular map SVG (${svg.length} bytes).`, "ok");
        }
        this.store.closeContextMenu();
        return;
      }
      case "zoom_to_selection": {
        this.store.setActivePane("linear");
        if (typeof window !== "undefined") {
          window.dispatchEvent(
            new CustomEvent("nkl:linear-zoom", { detail: { action: "zoom_to_selection" } }),
          );
        }
        this.store.closeContextMenu();
        return;
      }
      case "reset_zoom": {
        if (typeof window !== "undefined") {
          window.dispatchEvent(
            new CustomEvent("nkl:linear-zoom", { detail: { action: "reset_zoom" } }),
          );
        }
        this.store.closeContextMenu();
        return;
      }
      case "export_linear_svg": {
        if (rec) {
          const scene = buildLinearScene(rec, 0, rec.current.length, 920, 320, {
            uiConfig: state.uiConfig,
            darkTheme: state.theme === "dark",
            colorMode: state.mapColorMode,
          });
          const svg = renderLinearMapSvg(scene, {
            darkTheme: state.theme === "dark",
            uiConfig: state.uiConfig,
          });
          downloadSvgArtifact(`${rec.id}_linear.svg`, svg);
          copyTextToClipboard(svg);
          this.store.pushToast(`Exported linear map SVG (${svg.length} bytes).`, "ok");
        }
        this.store.closeContextMenu();
        return;
      }
      case "inspect_band": {
        const gb = ctx.gelBand;
        if (gb) {
          const rf = hellingSouthernRf(gb.sizeBp, state.gelSettings.percentAgarose);
          this.store.pushToast(
            `${gb.laneName}: ${gb.sizeBp.toLocaleString()} bp (Rf=${rf.toFixed(4)})`,
            "info",
          );
        }
        this.store.closeContextMenu();
        return;
      }
      case "extract_band": {
        const gb = ctx.gelBand;
        if (gb) {
          const extracted = extractGelBandConstruct(rec, gb);
          this.store.openConstruct(extracted, { activate: true, dirty: true });
          this.store.pushToast(`Extracted ${gb.sizeBp} bp fragment as "${extracted.name}".`, "ok");
        }
        this.store.closeContextMenu();
        return;
      }
      case "export_gel_svg": {
        const digests =
          state.digestPreviewLanes.length > 0
            ? state.digestPreviewLanes
            : rec
              ? [{ id: "uncut", name: rec.name || rec.id, fragmentSizesBp: [rec.current.length] }]
              : [];
        const layout = buildVirtualGelLanes(digests, state.gelSettings.ladder, {
          gelPercent: state.gelSettings.percentAgarose,
          bandColor: state.uiConfig.palettes?.gel_band_color,
        });
        const svg = renderVirtualGelSvg(layout);
        downloadSvgArtifact("nuklain_virtual_gel.svg", svg);
        copyTextToClipboard(svg);
        this.store.pushToast(`Exported virtual gel SVG (${svg.length} bytes).`, "ok");
        this.store.closeContextMenu();
        return;
      }
      case "ask_fred_band": {
        const gb = ctx.gelBand;
        this.store.closeContextMenu();
        this.sendToFred(
          `Explain the ${gb?.sizeBp ?? 0} bp gel band in lane "${gb?.laneName ?? "sample"}" for construct ${rec?.name || rec?.id || "active"}.`,
        );
        return;
      }
      case "rename_construct": {
        if (rec) {
          const proposed =
            typeof window !== "undefined" && typeof window.prompt === "function"
              ? window.prompt("Rename construct", rec.name || rec.id)
              : `${rec.name || rec.id}_renamed`;
          if (proposed && proposed.trim()) {
            this.store.updateConstruct({ ...rec, name: proposed.trim() });
            this.store.pushToast(`Renamed construct to "${proposed.trim()}".`, "ok");
          }
        }
        this.store.closeContextMenu();
        return;
      }
      case "duplicate_construct": {
        if (rec) {
          const dupId = `${rec.id}_copy_${Date.now().toString(36)}`;
          const dup: SequenceRecordTS = {
            ...rec,
            id: dupId,
            name: `${rec.name || rec.id} (Copy)`,
            ancestors: {
              ...(rec.ancestors ?? {}),
              [rec.id]: {
                name: rec.name || rec.id,
                topology: rec.topology,
                length: rec.current.length,
                origin: "duplicate",
                seq: rec.current.seq,
              },
            },
          };
          this.store.openConstruct(dup, { activate: true, dirty: true });
          this.store.pushToast(`Duplicated "${rec.name || rec.id}".`, "ok");
        }
        this.store.closeContextMenu();
        return;
      }
      case "export_protocol": {
        this.store.setActivePane("history");
        this.store.setProtocolDrawerOpen(true);
        this.store.closeContextMenu();
        return;
      }
      case "close_other_tabs": {
        if (rec) {
          for (const c of [...state.constructs]) {
            if (c.id !== rec.id) {
              this.store.closeConstruct(c.id);
            }
          }
        }
        this.store.closeContextMenu();
        return;
      }
      case "close_construct": {
        if (rec) {
          this.store.closeConstruct(rec.id);
        }
        this.store.closeContextMenu();
        return;
      }
      case "checkout_node": {
        const opId = ctx.historyOpId;
        if (opId) {
          this.store.setActivePane("history");
          if (typeof window !== "undefined") {
            window.dispatchEvent(
              new CustomEvent("nkl:history-node-action", {
                detail: { action: "checkout", opId, constructId: rec?.id ?? null },
              }),
            );
          }
        }
        this.store.closeContextMenu();
        return;
      }
      case "diff_against_head": {
        const opId = ctx.historyOpId;
        if (opId) {
          this.store.setHistoryDiff({ baseOpId: rec?.head_op ?? null, compareOpId: opId });
          this.store.setActivePane("history");
        }
        this.store.closeContextMenu();
        return;
      }
      case "inspect_provenance": {
        this.store.setHistoryViewMode("pedigree");
        this.store.setActivePane("history");
        this.store.closeContextMenu();
        return;
      }
      default: {
        this.store.closeContextMenu();
      }
    }
  }

  private positionPopup(x: number, y: number): void {
    const rect = this.menuEl.getBoundingClientRect();
    const w = rect.width > 0 ? rect.width : 240;
    const h = rect.height > 0 ? rect.height : 300;
    const vw = typeof window !== "undefined" ? window.innerWidth : 1280;
    const vh = typeof window !== "undefined" ? window.innerHeight : 800;
    const left = Math.max(8, Math.min(x, vw - w - 8));
    const top = Math.max(8, Math.min(y, vh - h - 8));
    this.menuEl.style.left = `${Math.round(left)}px`;
    this.menuEl.style.top = `${Math.round(top)}px`;
  }

  private render(): void {
    const state = this.store.getState();
    const ctx = state.contextMenu;
    if (!ctx.open) {
      if (this.menuEl.style.display !== "none") {
        this.menuEl.style.display = "none";
        this.lastOpenKey = "";
      }
      return;
    }

    const descriptor = buildContextMenuDescriptor(state);
    const rec = findConstructForContext(state);
    if (!rec && descriptor.targetKind !== "gel_band" && descriptor.targetKind !== "history_node") {
      this.menuEl.style.display = "none";
      return;
    }

    const openKey = `${descriptor.targetKind}:${ctx.x}:${ctx.y}:${rec?.id ?? ""}:${ctx.bp ?? ""}:${ctx.featureId ?? ""}:${ctx.primerId ?? ""}:${ctx.enzyme ?? ""}:${ctx.gelBand?.laneId ?? ""}:${ctx.gelBand?.sizeBp ?? ""}:${ctx.historyOpId ?? ""}:${ctx.constructTabId ?? ""}:${state.selection?.join(",") ?? ""}:${state.selectedPrimers.forwardId ?? ""}:${state.selectedPrimers.reverseId ?? ""}:${state.mapColorMode}:${state.uiConfig.circular_map.show_gc_ring}`;
    if (openKey === this.lastOpenKey && this.menuEl.style.display === "block") {
      return;
    }
    this.lastOpenKey = openKey;

    const feat =
      rec && ctx.featureId
        ? rec.current.features.find((f) => f.id === ctx.featureId) ?? null
        : null;
    const primer =
      rec && ctx.primerId
        ? rec.current.primers.find((p) => p.id === ctx.primerId) ?? null
        : null;
    const [selStart, selEnd] = resolveSpanFromState(rec, state, feat);
    const slice = rec
      ? rec.topology === "circular" && selStart > selEnd
        ? extractRecordSlice(rec, selStart, rec.current.length) + extractRecordSlice(rec, 0, selEnd)
        : extractRecordSlice(rec, selStart, selEnd)
      : "";

    this.menuEl.innerHTML = "";
    this.menuEl.dataset.targetKind = descriptor.targetKind;

    const header = document.createElement("div");
    header.className = "nkl-ctx-header";
    header.textContent = descriptor.header;
    this.menuEl.appendChild(header);

    for (const item of descriptor.items) {
      if (item.dividerBefore) {
        this.menuEl.appendChild(this.makeDivider());
      }
      if (item.swatches && item.swatches.length > 0) {
        const wrap = document.createElement("div");
        wrap.className = "nkl-ctx-swatch-group";
        const lbl = document.createElement("div");
        lbl.className = "nkl-ctx-item-label";
        lbl.style.fontSize = "11px";
        lbl.style.padding = "4px 10px 2px";
        lbl.style.opacity = "0.78";
        lbl.textContent = item.label;
        const row = document.createElement("div");
        row.className = "nkl-ctx-swatch-row";
        row.style.display = "flex";
        row.style.flexWrap = "wrap";
        row.style.gap = "5px";
        row.style.padding = "4px 10px 6px";
        for (const sw of item.swatches) {
          const btn = document.createElement("button");
          btn.type = "button";
          btn.className = "nkl-ctx-swatch";
          btn.dataset.color = sw.hex;
          btn.title = `${sw.label} (${sw.hex})`;
          btn.setAttribute("aria-label", `Color ${sw.label} ${sw.hex}`);
          btn.style.width = "16px";
          btn.style.height = "16px";
          btn.style.borderRadius = "3px";
          btn.style.border = "1px solid rgba(255,255,255,0.35)";
          btn.style.background = sw.hex;
          btn.style.cursor = "pointer";
          btn.addEventListener("click", () => {
            if (rec && feat) {
              this.store.recolorFeatures({
                constructId: rec.id,
                featureIds: [feat.id],
                color: sw.hex,
              });
              this.store.pushToast(
                `Recolored "${feat.label || feat.id}" to ${sw.label} (${sw.hex}).`,
                "ok",
              );
            }
            this.store.closeContextMenu();
          });
          row.appendChild(btn);
        }
        wrap.append(lbl, row);
        this.menuEl.appendChild(wrap);
        continue;
      }

      const btn = this.makeItem(
        item.label,
        () =>
          this.executeAction(
            item.id,
            state,
            ctx,
            rec,
            feat,
            primer,
            selStart,
            selEnd,
            slice,
          ),
        {
          shortcut: item.shortcut,
          danger: item.danger,
          disabled: item.disabled,
        },
      );
      btn.dataset.ctxAction = item.id;
      this.menuEl.appendChild(btn);
    }

    this.menuEl.style.display = "block";
    this.positionPopup(ctx.x, ctx.y);
  }

  destroy(): void {
    this.unsubscribe();
    if (typeof document !== "undefined") {
      document.removeEventListener("keydown", this.onKeyDown);
      document.removeEventListener("mousedown", this.onPointerDown);
    }
    this.menuEl.remove();
  }
}
