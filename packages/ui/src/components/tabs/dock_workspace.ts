// Dockview-compatible multi-tab & split-pane workbench, Enzymes/Primers/ActionSpec panels.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { SequenceRecordTS, ToolManifestSummaryTS } from "../../generated/schemas.ts";
import type { DaemonClient } from "../../api/client.ts";
import {
  computeSelectionMetrics,
  POLYMERASE_PRESETS,
  type SelectionSummaryMetrics,
} from "../../state/selection_math.ts";
import {
  DOCK_PANES,
  isMolstarVisible,
  type DockGroupId,
  type DockPaneId,
  type WorkbenchStore,
} from "../../state/store.ts";
import { LayerStripBar, PrimerPcrBar, RestrictionDigestBar } from "../sequence/index.ts";
import { exportPrimersToTsv } from "../sequence/primer_pcr_bar.ts";
import { isUnsafeSavePath, saveActiveConstructToPath } from "../shell/index.ts";
import { runConstructQcAudit } from "../shell/menu_bar.ts";
import { WizardGalleryPanel } from "../wizards/index.ts";
import { CircularMapViewer } from "../../viewers/circular_map.ts";
import { LinearMapViewer } from "../../viewers/linear_map.ts";
import {
  extractRecordSlice,
  getEffectiveEnzymeSpecs,
  reverseComplementSeq,
  scanRestrictionSitesClient,
  SequenceEditorViewer,
} from "../../viewers/sequence_editor.ts";

export function formatSelectionHudSummary(
  metrics: SelectionSummaryMetrics,
  strand: 1 | -1 = 1,
): string {
  const aaPart = metrics.aaCount !== null ? ` (${metrics.aaCount.toLocaleString()} aa)` : "";
  const tmPart = metrics.tmC !== null ? ` · Tm ${metrics.tmC.toFixed(1)}°C` : "";
  const strandPart = strand === -1 ? " (-1)" : "";
  const zeroBased = `[${metrics.start0}, ${metrics.end0})`;
  return `${metrics.start1Based.toLocaleString()}..${metrics.end1Based.toLocaleString()} ${zeroBased}${strandPart} · ${metrics.lengthBp.toLocaleString()} bp${aaPart} · GC ${metrics.gcPct.toFixed(1)}%${tmPart}`;
}
import { computeClientDigestSizes, VirtualGelViewer } from "../../viewers/gel_viewer.ts";
import { HistoryDagViewer } from "../../viewers/history_dag.ts";
import { MolstarStructureViewer } from "../../viewers/molstar_viewer.ts";

interface MountedPaneInstance {
  paneId: DockPaneId;
  root: HTMLElement;
  destroy: () => void;
}

const BOTTOM_VIEW_TABS: readonly { id: DockPaneId; shortLabel: string; ariaLabel: string }[] = [
  { id: "map", shortLabel: "Map", ariaLabel: "Map View" },
  { id: "sequence", shortLabel: "Sequence", ariaLabel: "Sequence & Translation" },
  { id: "enzymes", shortLabel: "Enzymes", ariaLabel: "Enzymes" },
  { id: "primers", shortLabel: "Primers", ariaLabel: "Primers" },
  { id: "gel", shortLabel: "Gel", ariaLabel: "Virtual Gel" },
  { id: "history", shortLabel: "History", ariaLabel: "History DAG" },
  { id: "molstar", shortLabel: "3D Mol*", ariaLabel: "3D Structure (Mol*)" },
];

function normalizeUnifiedPane(paneId: DockPaneId): DockPaneId {
  return paneId === "circular" || paneId === "linear" ? "map" : paneId;
}

export class DockWorkspace {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private layerStripEl: HTMLElement;
  private primerPcrEl: HTMLElement;
  private digestBarEl: HTMLElement;
  private layerStripBar: LayerStripBar;
  private primerPcrBar: PrimerPcrBar;
  private digestBar: RestrictionDigestBar;
  private canvasStackEl: HTMLElement;
  private emptyBannerEl: HTMLElement;
  private gridEl: HTMLElement;
  private primaryGroupEl: HTMLElement;
  private splitterEl: HTMLElement;
  private secondaryGroupEl: HTMLElement;
  private selectionHudEl: HTMLElement;
  private selectionHudStatsEl: HTMLElement;
  private bottomTabsEl: HTMLElement;
  private primaryMounted: MountedPaneInstance | null;
  private secondaryMounted: MountedPaneInstance | null;
  private unsubscribe: () => void;
  private lastLayoutKey: string;
  private lastTabsKey: string;
  private lastTabsPosition: "bottom" | "top";

  constructor(container: HTMLElement, store: WorkbenchStore, client: DaemonClient) {
    this.container = container;
    this.store = store;
    this.client = client;
    this.primaryMounted = null;
    this.secondaryMounted = null;
    this.lastLayoutKey = "";
    this.lastTabsKey = "";
    this.lastTabsPosition = "bottom";

    this.container.innerHTML = "";
    this.container.classList.add("nkl-workspace");

    // Contextual sequence strips (layer toggles, 2-click primer/PCR, 2-click digest bar)
    this.layerStripEl = document.createElement("div");
    this.layerStripBar = new LayerStripBar(this.layerStripEl, this.store, this.client);

    this.primerPcrEl = document.createElement("div");
    this.primerPcrBar = new PrimerPcrBar(this.primerPcrEl, this.store, this.client);

    this.digestBarEl = document.createElement("div");
    this.digestBar = new RestrictionDigestBar(this.digestBarEl, this.store, this.client);

    // Subtle non-blocking empty-canvas banner when no construct is open
    this.emptyBannerEl = document.createElement("div");
    this.emptyBannerEl.className = "nkl-empty-canvas-banner";
    const emptyText = document.createElement("span");
    emptyText.textContent =
      "No construct loaded — open a sequence from Files, use the Demo Construct, or ask Fred to build one.";
    const emptyActions = document.createElement("div");
    emptyActions.className = "nkl-empty-canvas-actions";
    const demoBtn = this.makeBtn("Load Demo Construct", () => void this.loadDemoConstruct(), true);
    const browseBtn = this.makeBtn("Browse Files", () => this.store.setActiveFlyout("explorer"));
    emptyActions.append(demoBtn, browseBtn);
    this.emptyBannerEl.append(emptyText, emptyActions);

    // Dockview split grid inside dedicated canvas stack
    this.canvasStackEl = document.createElement("div");
    this.canvasStackEl.className = "nkl-canvas-stack";

    this.gridEl = document.createElement("div");
    this.gridEl.className = "nkl-dock-grid is-vertical";

    this.primaryGroupEl = document.createElement("section");
    this.primaryGroupEl.className = "nkl-dock-group";
    this.primaryGroupEl.dataset.group = "primary";

    this.splitterEl = document.createElement("div");
    this.splitterEl.className = "nkl-dock-splitter is-vertical";
    this.splitterEl.title = "Drag to resize split panes";
    this.attachSplitterDrag();

    this.secondaryGroupEl = document.createElement("section");
    this.secondaryGroupEl.className = "nkl-dock-group";
    this.secondaryGroupEl.dataset.group = "secondary";

    this.gridEl.append(this.primaryGroupEl, this.splitterEl, this.secondaryGroupEl);
    this.canvasStackEl.append(this.emptyBannerEl, this.gridEl);

    // Live Selection Mini-HUD strip (1-based coords, length bp / aa, GC%, SantaLucia Tm + quick actions)
    this.selectionHudEl = document.createElement("div");
    this.selectionHudEl.className = "nkl-selection-hud";
    this.selectionHudEl.dataset.testid = "selection-mini-hud";
    this.selectionHudEl.hidden = true;
    this.selectionHudEl.style.display = "none";

    this.selectionHudStatsEl = document.createElement("span");
    this.selectionHudStatsEl.className = "nkl-selection-hud-stats";
    this.selectionHudStatsEl.dataset.testid = "selection-hud-stats";

    const hudActions = document.createElement("div");
    hudActions.className = "nkl-selection-hud-actions";

    const hudAddPrimer = this.makeBtn("+ Primer", () => this.handleHudAddPrimer());
    hudAddPrimer.dataset.hudAction = "add-primer";
    const hudPcr = this.makeBtn("PCR", () => this.handleHudPcr());
    hudPcr.dataset.hudAction = "pcr";
    const hudCopyFwd = this.makeBtn("Copy 5'→3'", () => this.handleHudCopySelection(false));
    hudCopyFwd.dataset.hudAction = "copy-seq";
    const hudCopyRc = this.makeBtn("Copy RevComp", () => this.handleHudCopySelection(true));
    hudCopyRc.dataset.hudAction = "copy-revcomp";
    const hudDesignPrimers = this.makeBtn("Design Primers", () => void this.handleHudDesignPrimers());
    hudDesignPrimers.dataset.hudAction = "design-primers";
    const hudBlast = this.makeBtn("BLAST", () => this.handleHudBlast());
    hudBlast.dataset.hudAction = "blast";
    const hudAskFred = this.makeBtn("Ask Fred", () => this.handleHudAskFred(), true);
    hudAskFred.dataset.hudAction = "ask-fred";

    hudActions.append(
      hudAddPrimer,
      hudPcr,
      hudCopyFwd,
      hudCopyRc,
      hudDesignPrimers,
      hudBlast,
      hudAskFred,
    );
    this.selectionHudEl.append(this.selectionHudStatsEl, hudActions);

    // Compact 32px bottom view switcher bar
    this.bottomTabsEl = document.createElement("nav");
    this.bottomTabsEl.className = "nkl-bottom-tabs";
    this.bottomTabsEl.setAttribute("aria-label", "Canvas View Switcher");

    this.container.append(
      this.layerStripEl,
      this.primerPcrEl,
      this.digestBarEl,
      this.canvasStackEl,
      this.selectionHudEl,
      this.bottomTabsEl,
    );

    this.unsubscribe = this.store.subscribe(() => this.syncFromStore());
    this.syncFromStore();
  }

  private makeBtn(text: string, onClick: () => void, primary = false): HTMLButtonElement {
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = primary ? "nkl-btn nkl-btn-sm nkl-btn-primary" : "nkl-btn nkl-btn-sm";
    btn.textContent = text;
    btn.addEventListener("click", onClick);
    return btn;
  }

  private getActiveSelectionMetrics(): SelectionSummaryMetrics | null {
    const state = this.store.getState();
    const rec = this.store.getActiveConstruct();
    if (!rec || !state.selection) {
      return null;
    }
    return computeSelectionMetrics(
      rec.current.seq.join(""),
      state.selection,
      rec.current.features,
      rec.topology === "circular",
      state.selectionStrand,
    );
  }

  private loadPromptIntoFred(prompt: string): void {
    this.store.setFredDockOpen(true);
    if (typeof document !== "undefined") {
      const textarea = document.querySelector(".nkl-fred-textarea") as HTMLTextAreaElement | null;
      if (textarea) {
        textarea.value = prompt;
        textarea.focus();
        textarea.dispatchEvent(new Event("input", { bubbles: true }));
      }
    }
    this.store.pushToast("Selection prompt loaded into Fred dock.", "info");
  }

  private handleHudAddPrimer(): void {
    const rec = this.store.getActiveConstruct();
    const metrics = this.getActiveSelectionMetrics();
    if (!rec || !metrics) {
      return;
    }
    const endBp = metrics.lengthBp >= 15 && metrics.lengthBp <= 60
      ? metrics.end0
      : Math.min(rec.current.length, metrics.start0 + 22);
    this.store.openAnnotationDialog({
      mode: "primer",
      initialStart: metrics.start0,
      initialEnd: endBp,
      strand: this.store.getState().selectionStrand,
      primerName: `primer_${metrics.start1Based}_${this.store.getState().selectionStrand === -1 ? "rev" : "fwd"}`,
      tm: metrics.tmC,
    });
  }

  private handleHudPcr(): void {
    const rec = this.store.getActiveConstruct();
    const metrics = this.getActiveSelectionMetrics();
    if (!rec || !metrics) {
      return;
    }
    this.store.openWizardHost("pcr_primer", {
      inputs: {
        construct: rec.id,
        target_start: metrics.start0,
        target_end: metrics.end0,
        start_bp: metrics.start0,
        end_bp: metrics.end0,
      },
    });
  }

  private handleHudBlast(): void {
    const rec = this.store.getActiveConstruct();
    const metrics = this.getActiveSelectionMetrics();
    if (!rec || !metrics) {
      return;
    }
    this.loadPromptIntoFred(
      `Run local_blast / NCBI BLAST on ${rec.name || rec.id} region ${metrics.start1Based}..${metrics.end1Based} (${metrics.lengthBp} bp).`,
    );
  }

  private handleHudAskFred(): void {
    const rec = this.store.getActiveConstruct();
    const metrics = this.getActiveSelectionMetrics();
    if (!rec || !metrics) {
      return;
    }
    this.loadPromptIntoFred(
      `Inspect ${rec.name || rec.id} selection ${metrics.start1Based}..${metrics.end1Based} (${metrics.lengthBp} bp, GC ${metrics.gcPct.toFixed(1)}%${metrics.tmC !== null ? `, Tm ${metrics.tmC.toFixed(1)}°C` : ""}).`,
    );
  }

  private syncSelectionHud(): void {
    const state = this.store.getState();
    const metrics = this.getActiveSelectionMetrics();
    if (!metrics) {
      this.selectionHudEl.hidden = true;
      this.selectionHudEl.style.display = "none";
      this.selectionHudStatsEl.textContent = "";
      return;
    }
    this.selectionHudEl.hidden = false;
    this.selectionHudEl.style.display = "flex";
    this.selectionHudStatsEl.textContent = formatSelectionHudSummary(metrics, state.selectionStrand);
  }

  private handleHudCopySelection(revComp: boolean): void {
    const active = this.store.getActiveConstruct();
    const sel = this.store.getState().selection;
    if (!active || !sel) return;
    const raw = extractRecordSlice(active, sel[0], sel[1]);
    const text = revComp ? reverseComplementSeq(raw) : raw;
    if (typeof navigator !== "undefined" && navigator.clipboard?.writeText) {
      void navigator.clipboard.writeText(text).catch(() => {});
    }
    this.store.pushToast(
      `Copied ${raw.length} bp (${revComp ? "RevComp 5'→3'" : "5'→3'"}) to clipboard.`,
      "ok",
    );
  }

  private async handleHudDesignPrimers(): Promise<void> {
    const active = this.store.getActiveConstruct();
    const sel = this.store.getState().selection;
    if (!active || !sel) return;
    try {
      const res = await this.client.invokeTool("primer_design", {
        record: active,
        target_start: sel[0],
        target_end: sel[1],
      });
      const outRec = res.output?.record as SequenceRecordTS | undefined;
      if (outRec && outRec.id && outRec.current) {
        this.store.openConstruct(outRec, { activate: true });
        this.store.setActivePane("primers");
        this.store.pushToast("Designed PCR primers for selected interval.", "ok");
        return;
      }
    } catch {
      // Fallback below when offline or daemon unavailable
    }
    this.loadPromptIntoFred(
      `Design PCR primers flanking ${sel[0] + 1}..${sel[1]} (${sel[1] - sel[0]} bp) on ${active.name || active.id}.`,
    );
  }

  private attachSplitterDrag(): void {
    this.splitterEl.addEventListener("mousedown", (ev) => {
      ev.preventDefault();
      const onMove = (moveEv: MouseEvent) => {
        const rect = this.gridEl.getBoundingClientRect();
        const isHoriz = this.store.getState().layout.splitOrientation === "horizontal";
        if (isHoriz) {
          if (rect.height <= 0) return;
          this.store.setSplitRatio((moveEv.clientY - rect.top) / rect.height);
        } else {
          if (rect.width <= 0) return;
          this.store.setSplitRatio((moveEv.clientX - rect.left) / rect.width);
        }
      };
      const onUp = () => {
        window.removeEventListener("mousemove", onMove);
        window.removeEventListener("mouseup", onUp);
      };
      window.addEventListener("mousemove", onMove);
      window.addEventListener("mouseup", onUp);
    });
  }

  async refreshWorkspaceFiles(): Promise<void> {
    try {
      const res = await this.client.listWorkspaceFiles();
      this.store.setWorkspaceMeta(res.workspace_root, res.files);
    } catch (err) {
      this.store.pushError(err instanceof Error ? err.message : String(err));
    }
  }

  async openSelectedWorkspaceFile(explicitPath?: string): Promise<void> {
    const state = this.store.getState();
    const path = explicitPath || state.workspaceFiles[0]?.path || "";
    if (!path) return;
    try {
      const res = await this.client.openSequence({ path });
      this.store.openConstruct(res.record, { path: res.path, activate: true });
    } catch (err) {
      this.store.pushError(err instanceof Error ? err.message : String(err));
    }
  }

  async loadDemoConstruct(): Promise<void> {
    try {
      const res = await this.client.openDemoSequence();
      this.store.openConstruct(res.record, {
        path: null,
        residues3d: res.residues_3d,
        activate: true,
      });
    } catch (err) {
      this.store.pushError(err instanceof Error ? err.message : String(err));
    }
  }

  async saveActiveConstruct(): Promise<void> {
    const rec = this.store.getActiveConstruct();
    if (!rec) return;
    const state = this.store.getState();
    const boundPath = state.constructPaths[rec.id] ?? null;
    if (!boundPath) {
      this.store.openFileDialog("save_as");
      return;
    }
    const safety = isUnsafeSavePath(boundPath, state);
    if (safety.blocked) {
      this.store.pushError(safety.reason || "Unsafe save path blocked.");
      this.store.pushToast(safety.reason || "Unsafe save path blocked.", "error");
      return;
    }
    await saveActiveConstructToPath(this.store, this.client, boundPath);
  }

  private renderBottomTabs(activePrimary: DockPaneId): void {
    const state = this.store.getState();
    const layout = state.layout;
    const visTabs = Array.isArray(layout.visibleBottomTabs) ? layout.visibleBottomTabs : [];
    const allowed = visTabs.length > 0 ? new Set(visTabs) : null;
    const effectivePrimary = normalizeUnifiedPane(activePrimary);
    const molstarVisible = isMolstarVisible(state);
    const tabsKey = JSON.stringify({
      show: layout.showBottomBar,
      pos: layout.viewTabsPosition,
      p: effectivePrimary,
      m: molstarVisible,
      vis: visTabs,
    });
    if (tabsKey === this.lastTabsKey) {
      return;
    }
    this.lastTabsKey = tabsKey;

    this.bottomTabsEl.hidden = !layout.showBottomBar;
    this.bottomTabsEl.dataset.position = layout.viewTabsPosition;
    if (layout.viewTabsPosition !== this.lastTabsPosition) {
      this.lastTabsPosition = layout.viewTabsPosition;
      if (layout.viewTabsPosition === "top") {
        this.container.insertBefore(this.bottomTabsEl, this.canvasStackEl);
      } else {
        this.container.appendChild(this.bottomTabsEl);
      }
    }

    this.bottomTabsEl.innerHTML = "";
    const leftGroup = document.createElement("div");
    leftGroup.className = "nkl-bottom-tabs-list";

    for (const tab of BOTTOM_VIEW_TABS) {
      if (allowed) {
        const tabAllowed =
          tab.id === "map"
            ? allowed.has("map") || allowed.has("circular") || allowed.has("linear")
            : allowed.has(tab.id);
        if (!tabAllowed) {
          continue;
        }
      }
      const isPrimary = effectivePrimary === tab.id;
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className =
        `nkl-bottom-tab${isPrimary ? " is-active" : ""}` +
        `${tab.id === "molstar" && !molstarVisible ? " is-dimmed" : ""}`;
      btn.dataset.pane = tab.id;
      btn.textContent = tab.shortLabel;
      btn.setAttribute("aria-label", tab.ariaLabel);
      btn.title = tab.ariaLabel;
      btn.addEventListener("click", () => {
        this.store.movePaneToGroup(tab.id, "primary");
        this.store.setActivePane(tab.id, "primary");
      });
      leftGroup.appendChild(btn);
    }

    this.bottomTabsEl.append(leftGroup);
  }

  private syncFromStore(): void {
    const state = this.store.getState();
    const layout = state.layout;
    this.syncSelectionHud();

    // Contextual layer & empty-canvas visibility
    this.layerStripEl.hidden = !layout.showLayerStrip;
    this.emptyBannerEl.hidden = state.constructs.length > 0;

    // Always render single non-split main view
    const effectivePrimary = normalizeUnifiedPane(layout.activePrimaryPane);
    const activeConstruct = this.store.getActiveConstruct();
    const activeTopology = activeConstruct?.topology ?? "circular";

    this.gridEl.className = "nkl-dock-grid is-vertical";
    this.splitterEl.className = "nkl-dock-splitter is-vertical";
    this.secondaryGroupEl.hidden = true;
    this.splitterEl.hidden = true;
    this.primaryGroupEl.style.flex = "1 1 100%";

    if (this.secondaryMounted) {
      this.secondaryMounted.destroy();
      this.secondaryMounted = null;
    }

    this.renderBottomTabs(effectivePrimary);

    const molstarVisible = isMolstarVisible(state);
    const layoutKey = JSON.stringify({
      p: effectivePrimary,
      topo: effectivePrimary === "map" ? activeTopology : "",
      m: molstarVisible,
    });
    if (layoutKey !== this.lastLayoutKey) {
      this.lastLayoutKey = layoutKey;
      this.renderPaneGroup(
        this.primaryGroupEl,
        "primary",
        effectivePrimary,
      );
    }
  }

  private renderPaneGroup(
    groupEl: HTMLElement,
    groupId: DockGroupId,
    activePane: DockPaneId,
  ): void {
    const effectiveActive: DockPaneId = DOCK_PANES.some((p) => p.id === activePane)
      ? normalizeUnifiedPane(activePane)
      : "map";

    groupEl.innerHTML = "";
    const body = document.createElement("div");
    body.className = "nkl-pane-body";
    groupEl.appendChild(body);

    const mounted = this.mountPaneViewer(effectiveActive, body);
    if (groupId === "primary") {
      this.primaryMounted?.destroy();
      this.primaryMounted = mounted;
    } else {
      this.secondaryMounted?.destroy();
      this.secondaryMounted = mounted;
    }
  }

  private mountPaneViewer(paneId: DockPaneId, host: HTMLElement): MountedPaneInstance {
    const normalized = normalizeUnifiedPane(paneId);
    switch (normalized) {
      case "map": {
        const active = this.store.getActiveConstruct();
        const isCircular = (active?.topology ?? "circular") === "circular";
        if (isCircular) {
          const v = new CircularMapViewer(host, this.store);
          return { paneId: "map", root: host, destroy: () => v.destroy() };
        }
        const v = new LinearMapViewer(host, this.store);
        return { paneId: "map", root: host, destroy: () => v.destroy() };
      }
      case "sequence": {
        const v = new SequenceEditorViewer(host, this.store, this.client);
        return { paneId: "sequence", root: host, destroy: () => v.destroy() };
      }
      case "gel": {
        const v = new VirtualGelViewer(host, this.store, this.client);
        return { paneId: "gel", root: host, destroy: () => v.destroy() };
      }
      case "history": {
        const v = new HistoryDagViewer(host, this.store, this.client);
        return { paneId: "history", root: host, destroy: () => v.destroy() };
      }
      case "molstar": {
        const v = new MolstarStructureViewer(host, this.store);
        return { paneId: "molstar", root: host, destroy: () => v.destroy() };
      }
      case "enzymes": {
        return this.mountEnzymesPane(host);
      }
      case "primers": {
        return this.mountPrimersPane(host);
      }
      case "tools": {
        return this.mountToolsPane(host);
      }
      case "wizards": {
        const v = new WizardGalleryPanel(host, this.store, this.client);
        return { paneId: "wizards", root: host, destroy: () => v.destroy() };
      }
      default: {
        const v = new CircularMapViewer(host, this.store);
        return { paneId: "map", root: host, destroy: () => v.destroy() };
      }
    }
  }

  private mountEnzymesPane(host: HTMLElement): MountedPaneInstance {
    host.className = "nkl-pane-body nkl-panel-pad";
    const filterInput = document.createElement("input");
    filterInput.type = "text";
    filterInput.className = "nkl-input";
    filterInput.placeholder = "Filter enzymes (e.g. EcoRI, BamHI)...";

    const uniqueOnly = document.createElement("input");
    uniqueOnly.type = "checkbox";
    uniqueOnly.checked = false;
    const uniqueLbl = document.createElement("label");
    uniqueLbl.className = "nkl-toggle-lbl";
    uniqueLbl.append(uniqueOnly, document.createTextNode("Unique cutters only"));

    const gelBtn = this.makeBtn("Preview Top 3 in Gel", () => {
      const rec = this.store.getActiveConstruct();
      if (!rec) return;
      const cuts = scanRestrictionSitesClient(rec);
      const uniqueEnz = [...new Set(cuts.filter((c) => c.is_unique).map((c) => c.enzyme))].slice(0, 3);
      const chosen = uniqueEnz.length > 0 ? uniqueEnz : [...new Set(cuts.map((c) => c.enzyme))].slice(0, 2);
      const chosenCuts = cuts.filter((c) => chosen.includes(c.enzyme));
      const sizes = computeClientDigestSizes(
        rec.current.length,
        rec.topology,
        chosenCuts.map((c) => c.cut_bp),
      );
      this.store.setDigestPreviewLanes([
        { id: "uncut", name: rec.id, fragmentSizesBp: [rec.current.length] },
        { id: "digest", name: chosen.join("+") || "Digest", fragmentSizesBp: sizes },
      ]);
      this.store.setActivePane("gel");
    }, true);

    const bar = document.createElement("div");
    bar.className = "nkl-subtoolbar";
    bar.append(filterInput, uniqueLbl, gelBtn);

    const tableWrap = document.createElement("div");
    tableWrap.className = "nkl-table-wrap";
    host.append(bar, tableWrap);

    const renderTable = () => {
      const rec = this.store.getActiveConstruct();
      if (!rec) {
        tableWrap.innerHTML = '<div class="nkl-empty">No construct loaded.</div>';
        return;
      }
      const q = filterInput.value.trim().toLowerCase();
      const st = this.store.getState();
      const specs = getEffectiveEnzymeSpecs(st.enzymeCatalog, st.enzymePreset);
      const cuts = scanRestrictionSitesClient(rec, specs).filter((c) => {
        if (uniqueOnly.checked && !c.is_unique) return false;
        if (q && !c.enzyme.toLowerCase().includes(q)) return false;
        return true;
      });
      const rowsHtml = cuts
        .map(
          (c) =>
            `<tr data-bp="${c.cut_bp}" data-site-start="${c.site_start}" data-site-end="${c.site_end}">` +
            `<td><strong>${escapeHtml(c.enzyme)}</strong></td>` +
            `<td>${c.cut_bp + 1}</td>` +
            `<td>${c.cut_count}x${c.is_unique ? ' <span class="nkl-badge">Unique</span>' : ""}</td>` +
            `<td>${c.strand === 1 ? "+1" : "-1"}</td>` +
            `</tr>`,
        )
        .join("");
      tableWrap.innerHTML =
        `<table class="nkl-table"><thead><tr><th>Enzyme</th><th>Cut (bp)</th><th>Cuts</th><th>Strand</th><th>Digest</th></tr></thead>` +
        `<tbody>${rowsHtml || '<tr><td colspan="5">No matching cut sites.</td></tr>'}</tbody></table>`;
      tableWrap.querySelectorAll("tr[data-bp]").forEach((tr) => {
        const enzymeName = tr.querySelector("strong")?.textContent ?? "";
        const td = document.createElement("td");
        if (enzymeName) {
          const armBtn = document.createElement("button");
          armBtn.type = "button";
          armBtn.className = "nkl-btn nkl-btn-sm";
          armBtn.textContent = "+ Digest";
          armBtn.addEventListener("click", (ev) => {
            ev.stopPropagation();
            this.store.armDigestEnzyme(enzymeName);
          });
          td.appendChild(armBtn);
        }
        tr.appendChild(td);
        tr.addEventListener("click", () => {
          const el = tr as HTMLElement;
          const sStart = Number(el.dataset.siteStart ?? el.dataset.bp ?? "0");
          const sEnd = Number(el.dataset.siteEnd ?? String(sStart + 6));
          this.store.setSelection([sStart, Math.max(sStart + 1, sEnd)], {
            recordSnapshot: true,
          });
        });
      });
    };

    filterInput.addEventListener("input", renderTable);
    uniqueOnly.addEventListener("change", renderTable);
    const unsub = this.store.subscribe(renderTable);
    renderTable();
    return { paneId: "enzymes", root: host, destroy: unsub };
  }

  private mountPrimersPane(host: HTMLElement): MountedPaneInstance {
    host.className = "nkl-pane-body nkl-panel-pad";
    const status = document.createElement("span");
    status.className = "nkl-inline-status";
    const designBtn = this.makeBtn("Design Primers for Selection", async () => {
      const rec = this.store.getActiveConstruct();
      const sel = this.store.getState().selection;
      if (!rec) return;
      const tStart = sel ? sel[0] : 0;
      const tEnd = sel ? sel[1] : Math.min(rec.current.length, 600);
      status.textContent = "Designing primers...";
      try {
        const res = await this.client.invokeTool("primer_design", {
          record: rec,
          mode: "pair",
          target_start: tStart,
          target_end: tEnd,
        });
        const updated = res.output?.record as SequenceRecordTS | undefined;
        if (updated && updated.id) {
          this.store.updateConstruct(updated);
          status.textContent = "Primers attached.";
        }
      } catch (err) {
        status.textContent = err instanceof Error ? err.message : String(err);
      }
    }, true);

    const polySelect = document.createElement("select");
    polySelect.className = "nkl-strip-select nkl-strip-select-sm";
    polySelect.setAttribute("aria-label", "PCR Polymerase");
    for (const key of Object.keys(POLYMERASE_PRESETS)) {
      const opt = document.createElement("option");
      opt.value = key;
      opt.textContent = key;
      polySelect.appendChild(opt);
    }
    polySelect.value = this.store.getState().pcrSettings.polymerase;
    polySelect.addEventListener("change", () => {
      this.store.setPcrSettings({
        polymerase: polySelect.value as "Q5" | "Phusion" | "Taq" | "Platinum_II",
      });
    });

    const exportTsvBtn = this.makeBtn("Export Oligo .tsv", () => {
      const rec = this.store.getActiveConstruct();
      if (!rec || rec.current.primers.length === 0) {
        status.textContent = "No primers to export.";
        return;
      }
      const tsv = exportPrimersToTsv(rec.current.primers, rec.name || rec.id);
      if (typeof navigator !== "undefined" && navigator.clipboard?.writeText) {
        void navigator.clipboard.writeText(tsv).catch(() => {});
      }
      status.textContent = `Copied ${rec.current.primers.length} oligo(s) to clipboard (.tsv).`;
    });

    const bar = document.createElement("div");
    bar.className = "nkl-subtoolbar";
    bar.append(designBtn, polySelect, exportTsvBtn, status);

    const tableWrap = document.createElement("div");
    tableWrap.className = "nkl-table-wrap";
    host.append(bar, tableWrap);

    const renderTable = () => {
      const rec = this.store.getActiveConstruct();
      if (!rec) {
        tableWrap.innerHTML = '<div class="nkl-empty">No construct loaded.</div>';
        return;
      }
      const rows = rec.current.primers
        .map(
          (p) =>
            `<tr data-start="${p.start}" data-end="${p.end}">` +
            `<td><strong>${escapeHtml(p.name)}</strong></td>` +
            `<td>${p.strand === 1 ? "+1" : "-1"}</td>` +
            `<td>${p.start + 1}..${p.end}</td>` +
            `<td>${p.tm !== undefined && p.tm !== null ? `${p.tm.toFixed(1)}°C` : "—"}</td>` +
            `<td><code>${escapeHtml(p.sequence)}</code></td>` +
            `</tr>`,
        )
        .join("");
      tableWrap.innerHTML =
        `<table class="nkl-table"><thead><tr><th>Name</th><th>Strand</th><th>Span</th><th>Tm</th><th>5'→3' Sequence</th></tr></thead>` +
        `<tbody>${rows || '<tr><td colspan="5">No primers attached.</td></tr>'}</tbody></table>`;
      tableWrap.querySelectorAll("tr[data-start]").forEach((tr) => {
        tr.addEventListener("click", () => {
          const s = Number((tr as HTMLElement).dataset.start || "0");
          const e = Number((tr as HTMLElement).dataset.end || "0");
          this.store.setSelection([s, e], { recordSnapshot: true });
        });
      });
    };

    const unsub = this.store.subscribe(renderTable);
    renderTable();
    return { paneId: "primers", root: host, destroy: unsub };
  }

  private mountToolsPane(host: HTMLElement): MountedPaneInstance {
    host.className = "nkl-pane-body nkl-panel-pad nkl-tools-pane";
    const select = document.createElement("select");
    select.className = "nkl-select";
    select.setAttribute("aria-label", "Select ActionSpec tool");

    const runBtn = this.makeBtn("Execute Tool", () => void executeSelected(), true);
    const top = document.createElement("div");
    top.className = "nkl-subtoolbar";
    top.append(select, runBtn);

    const metaEl = document.createElement("div");
    metaEl.className = "nkl-tool-meta";
    const formEl = document.createElement("div");
    formEl.className = "nkl-tool-form";
    const outputEl = document.createElement("pre");
    outputEl.className = "nkl-code-pre nkl-tool-output";
    outputEl.textContent = "Select a tool from `/api/tools` and execute.";

    host.append(top, metaEl, formEl, outputEl);

    let fieldValues: Record<string, unknown> = {};
    let attachActiveRecord = true;

    const getTools = (): ToolManifestSummaryTS[] => this.store.getState().tools;

    const renderToolList = () => {
      const tools = getTools();
      const key = tools.map((t) => t.tool_id).join(",");
      if (select.dataset.key === key) return;
      select.dataset.key = key;
      select.innerHTML = "";
      if (tools.length === 0) {
        const opt = document.createElement("option");
        opt.value = "";
        opt.textContent = "(Connect daemon to load /api/tools)";
        select.appendChild(opt);
        return;
      }
      for (const t of tools) {
        const opt = document.createElement("option");
        opt.value = t.tool_id;
        opt.textContent = `${t.tool_id} (${t.category} · ${t.ui_view})`;
        select.appendChild(opt);
      }
      renderSelectedForm();
    };

    const renderSelectedForm = () => {
      const tool = getTools().find((t) => t.tool_id === select.value) ?? getTools()[0];
      if (!tool) {
        metaEl.textContent = "No ActionSpec tools loaded.";
        formEl.innerHTML = "";
        return;
      }
      fieldValues = {};
      const cites = tool.scientific_sources
        .map((s) => `${s.title}${s.year ? ` (${s.year})` : ""}`)
        .join("; ");
      metaEl.innerHTML =
        `<div><strong>${escapeHtml(tool.tool_id)}</strong> v${escapeHtml(tool.version)} · ` +
        `<span class="nkl-badge">${escapeHtml(tool.ui_view)}</span></div>` +
        `<div class="nkl-muted">${escapeHtml(tool.summary)}</div>` +
        `<div class="nkl-muted"><small>Sources: ${escapeHtml(cites)}</small></div>`;

      formEl.innerHTML = "";
      const props = (tool.input_schema.properties ?? {}) as Record<string, Record<string, unknown>>;
      const required = new Set(
        Array.isArray(tool.input_schema.required) ? (tool.input_schema.required as string[]) : [],
      );

      if ("record" in props) {
        const recToggle = document.createElement("label");
        recToggle.className = "nkl-toggle-lbl";
        const cb = document.createElement("input");
        cb.type = "checkbox";
        cb.checked = attachActiveRecord;
        cb.addEventListener("change", () => {
          attachActiveRecord = cb.checked;
        });
        recToggle.append(cb, document.createTextNode("Use active construct as `record`"));
        formEl.appendChild(recToggle);
      }

      for (const [name, propSchema] of Object.entries(props)) {
        if (name === "record") continue;
        const row = document.createElement("div");
        row.className = "nkl-form-row";
        const lbl = document.createElement("label");
        lbl.textContent = `${name}${required.has(name) ? " *" : ""}`;
        const desc = typeof propSchema.description === "string" ? propSchema.description : "";

        const enumVals = Array.isArray(propSchema.enum) ? propSchema.enum : null;
        if (enumVals) {
          const sel = document.createElement("select");
          sel.className = "nkl-select";
          for (const v of enumVals) {
            const opt = document.createElement("option");
            opt.value = String(v);
            opt.textContent = String(v);
            sel.appendChild(opt);
          }
          if (propSchema.default !== undefined) {
            sel.value = String(propSchema.default);
            fieldValues[name] = propSchema.default;
          } else if (enumVals.length > 0) {
            fieldValues[name] = enumVals[0];
          }
          sel.addEventListener("change", () => {
            fieldValues[name] = sel.value;
          });
          row.append(lbl, sel);
        } else if (propSchema.type === "boolean") {
          const cb = document.createElement("input");
          cb.type = "checkbox";
          cb.checked = Boolean(propSchema.default);
          fieldValues[name] = cb.checked;
          cb.addEventListener("change", () => {
            fieldValues[name] = cb.checked;
          });
          row.append(lbl, cb);
        } else {
          const inp = document.createElement("input");
          inp.type = propSchema.type === "integer" || propSchema.type === "number" ? "number" : "text";
          inp.className = "nkl-input";
          inp.placeholder = desc;
          if (propSchema.default !== undefined && propSchema.default !== null) {
            inp.value = String(propSchema.default);
          }
          inp.addEventListener("input", () => {
            const raw = inp.value.trim();
            if (!raw) {
              delete fieldValues[name];
            } else if (propSchema.type === "integer" || propSchema.type === "number") {
              fieldValues[name] = Number(raw);
            } else if (propSchema.type === "array") {
              fieldValues[name] = raw.split(",").map((s) => s.trim()).filter(Boolean);
            } else {
              fieldValues[name] = raw;
            }
          });
          row.append(lbl, inp);
        }
        formEl.appendChild(row);
      }

      // Raw settings JSON field
      const settingsRow = document.createElement("div");
      settingsRow.className = "nkl-form-row";
      const sLbl = document.createElement("label");
      sLbl.textContent = "settings (JSON overrides)";
      const sInp = document.createElement("input");
      sInp.type = "text";
      sInp.className = "nkl-input";
      sInp.placeholder = '{"deterministic": true}';
      sInp.dataset.settingsJson = "1";
      settingsRow.append(sLbl, sInp);
      formEl.appendChild(settingsRow);
    };

    const executeSelected = async () => {
      const tool = getTools().find((t) => t.tool_id === select.value) ?? getTools()[0];
      if (!tool) return;
      const input: Record<string, unknown> = { ...fieldValues };
      const active = this.store.getActiveConstruct();
      const props = (tool.input_schema.properties ?? {}) as Record<string, unknown>;
      if ("record" in props && attachActiveRecord && active) {
        input.record = active;
      }
      if ("sequence" in props && !input.sequence && !input.record && active) {
        input.sequence = extractRecordSlice(active, 0, active.current.length);
      }
      let settings: Record<string, unknown> | null = null;
      const sInp = formEl.querySelector("input[data-settings-json]") as HTMLInputElement | null;
      if (sInp && sInp.value.trim()) {
        try {
          settings = JSON.parse(sInp.value) as Record<string, unknown>;
        } catch (err) {
          outputEl.textContent = `Invalid settings JSON: ${err instanceof Error ? err.message : String(err)}`;
          return;
        }
      }

      outputEl.textContent = `Executing ${tool.tool_id}...`;
      try {
        const res = await this.client.invokeTool(tool.tool_id, input, settings);
        outputEl.textContent = JSON.stringify(res, null, 2);
        const maybeRec = res.output?.record as SequenceRecordTS | undefined;
        if (maybeRec && maybeRec.id && maybeRec.current) {
          this.store.openConstruct(maybeRec, { activate: true });
        }
      } catch (err) {
        outputEl.textContent = `Error: ${err instanceof Error ? err.message : String(err)}`;
      }
    };

    select.addEventListener("change", renderSelectedForm);
    const unsub = this.store.subscribe(renderToolList);
    renderToolList();
    return { paneId: "tools", root: host, destroy: unsub };
  }

  destroy(): void {
    this.unsubscribe();
    this.layerStripBar.destroy();
    this.primerPcrBar.destroy();
    this.digestBar.destroy();
    this.primaryMounted?.destroy();
    this.secondaryMounted?.destroy();
  }
}

export class ConstructQcModal {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private unsubscribe: () => void;
  private selectedIssueIdx: number | null = null;
  private lastOpen = false;
  private lastRenderKey = "";
  private readonly onKeyDown: (ev: KeyboardEvent) => void;

  constructor(container: HTMLElement, store: WorkbenchStore, client: DaemonClient) {
    this.container = container;
    this.store = store;
    this.client = client;

    this.onKeyDown = (ev: KeyboardEvent) => {
      if (ev.key === "Escape" && this.store.getState().constructQc.open) {
        this.store.closeConstructQcModal();
      }
    };
    if (typeof window !== "undefined") {
      window.addEventListener("keydown", this.onKeyDown);
    }

    this.unsubscribe = this.store.subscribe(() => this.render());
    this.render();
  }

  render(): void {
    const state = this.store.getState();
    const qc = state.constructQc;

    if (!qc.open) {
      if (this.lastOpen || this.container.innerHTML !== "") {
        this.container.innerHTML = "";
      }
      this.container.className = "nkl-qc-modal-root";
      this.container.style.display = "none";
      this.lastOpen = false;
      this.lastRenderKey = "";
      this.selectedIssueIdx = null;
      return;
    }

    const active = this.store.getActiveConstruct();
    const constructLabel = active?.name || active?.id || qc.constructId || "Construct";
    const renderKey = JSON.stringify({
      open: qc.open,
      loading: qc.loading,
      error: qc.error,
      constructId: qc.constructId,
      constructLabel,
      summary: qc.summary,
      report: qc.report,
    });
    if (this.lastOpen && renderKey === this.lastRenderKey) {
      return;
    }
    this.lastRenderKey = renderKey;
    this.lastOpen = true;
    this.container.className = "nkl-modal-backdrop nkl-qc-backdrop is-open";
    this.container.style.display = "flex";

    let bodyHtml = "";
    if (qc.loading) {
      bodyHtml = `<div class="nkl-qc-loading">Running Construct QC Audit on <strong>${escapeHtml(constructLabel)}</strong>...</div>`;
    } else if (qc.error) {
      bodyHtml = `<div class="nkl-dialog-error">${escapeHtml(qc.error)}</div>`;
    } else if (qc.report) {
      const rep = qc.report;
      const counts = rep.summary_counts;
      const issuesHtml =
        rep.issues.length === 0
          ? `<div class="nkl-dialog-ok">No QC issues detected — construct passed all in-silico checks.</div>`
          : `<div class="nkl-table-wrap nkl-qc-table-wrap"><table class="nkl-table nkl-qc-issues-table"><thead><tr>` +
            `<th>Severity</th><th>Category</th><th>Span</th><th>Feature</th><th>Message</th>` +
            `</tr></thead><tbody>` +
            rep.issues
              .map((issue, idx) => {
                const isSel = this.selectedIssueIdx === idx;
                const spanLabel = `${issue.start + 1}..${issue.end} [${issue.start}, ${issue.end})`;
                return (
                  `<tr class="nkl-qc-issue-row${isSel ? " is-selected" : ""}" ` +
                  `data-qc-issue-index="${idx}" data-start="${issue.start}" data-end="${issue.end}" ` +
                  `data-feature-id="${escapeHtml(issue.feature_id ?? "")}" tabindex="0">` +
                  `<td><span class="nkl-qc-sev is-${escapeHtml(issue.severity)}">${escapeHtml(issue.severity.toUpperCase())}</span></td>` +
                  `<td><code>${escapeHtml(issue.category)}</code></td>` +
                  `<td><code>${escapeHtml(spanLabel)}</code></td>` +
                  `<td>${issue.feature_id ? escapeHtml(issue.feature_id) : "—"}</td>` +
                  `<td>${escapeHtml(issue.message)}</td>` +
                  `</tr>`
                );
              })
              .join("") +
            `</tbody></table></div>`;

      bodyHtml =
        `<div class="nkl-qc-summary-bar">` +
        `<span class="nkl-qc-status-pill is-${escapeHtml(rep.status)}">${escapeHtml(rep.status.toUpperCase())}</span>` +
        `<span class="nkl-qc-score">Score: <strong>${rep.score}/100</strong></span>` +
        `<span class="nkl-badge">Errors: ${counts.error}</span>` +
        `<span class="nkl-badge">Warnings: ${counts.warn}</span>` +
        `<span class="nkl-badge">Info: ${counts.info}</span>` +
        `<span class="nkl-badge">CDS Checked: ${counts.cds_checked ?? 0}</span>` +
        `</div>` +
        (qc.summary ? `<div class="nkl-dialog-meta">${escapeHtml(qc.summary)}</div>` : "") +
        `<div class="nkl-dialog-meta">Click any issue row to highlight its coordinates on the Map &amp; Sequence viewers.</div>` +
        issuesHtml;
    } else {
      bodyHtml = `<div class="nkl-empty">Click Re-run Audit to inspect the active construct.</div>`;
    }

    this.container.innerHTML =
      `<div class="nkl-modal nkl-qc-modal" role="dialog" aria-modal="true" aria-label="Construct QC Audit">` +
      `<div class="nkl-modal-header">` +
      `<div class="nkl-qc-header-title">` +
      `<h3 class="nkl-modal-title">Construct QC Audit</h3>` +
      `<span class="nkl-badge">${escapeHtml(constructLabel)}</span>` +
      `</div>` +
      `<div class="nkl-qc-header-actions">` +
      `<button type="button" class="nkl-btn nkl-btn-sm nkl-btn-primary" data-qc-action="rerun"${qc.loading ? " disabled" : ""}>Re-run Audit</button>` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-qc-action="copy"${!qc.report ? " disabled" : ""}>Copy JSON</button>` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-qc-action="close" aria-label="Close Construct QC">× Close</button>` +
      `</div>` +
      `</div>` +
      `<div class="nkl-modal-body">${bodyHtml}</div>` +
      `</div>`;

    this.container.onclick = (ev: MouseEvent) => {
      if (ev.target === this.container) {
        this.store.closeConstructQcModal();
      }
    };

    this.container
      .querySelector<HTMLButtonElement>('[data-qc-action="close"]')
      ?.addEventListener("click", () => this.store.closeConstructQcModal());

    this.container
      .querySelector<HTMLButtonElement>('[data-qc-action="rerun"]')
      ?.addEventListener("click", () => void runConstructQcAudit(this.store, this.client));

    this.container
      .querySelector<HTMLButtonElement>('[data-qc-action="copy"]')
      ?.addEventListener("click", () => {
        if (!qc.report) return;
        const jsonText = JSON.stringify(qc.report, null, 2);
        if (typeof navigator !== "undefined" && navigator.clipboard?.writeText) {
          void navigator.clipboard.writeText(jsonText).catch(() => {});
        }
        this.store.pushToast("Copied Construct QC JSON report to clipboard.", "ok");
      });

    this.container.querySelectorAll<HTMLElement>(".nkl-qc-issue-row").forEach((row) => {
      const selectIssue = () => {
        const idx = Number(row.dataset.qcIssueIndex ?? "-1");
        const start = Number(row.dataset.start ?? "0");
        const end = Number(row.dataset.end ?? "0");
        const fid = (row.dataset.featureId ?? "").trim();
        this.selectedIssueIdx = idx;
        this.store.setSelection([start, end], {
          recordSnapshot: true,
          ...(fid ? { selectedFeatures: [fid] } : {}),
        });
        this.store.requestSequenceJump(start);
        for (const r of this.container.querySelectorAll(".nkl-qc-issue-row")) {
          r.classList.toggle("is-selected", r === row);
        }
      };
      row.addEventListener("click", selectIssue);
      row.addEventListener("keydown", (ev) => {
        if (ev.key === "Enter" || ev.key === " ") {
          ev.preventDefault();
          selectIssue();
        }
      });
    });
  }

  destroy(): void {
    this.unsubscribe();
    if (typeof window !== "undefined") {
      window.removeEventListener("keydown", this.onKeyDown);
    }
    this.container.onclick = null;
    this.container.innerHTML = "";
  }
}

function escapeHtml(text: string): string {
  return text
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}
