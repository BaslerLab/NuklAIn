// Compact 36 px desktop menu bar, Open Construct switcher dropdown, and unified action dispatcher.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { DaemonClient, Residue3D } from "../../api/client.ts";
import type { SequenceRecordTS } from "../../generated/schemas.ts";
import type {
  ConstructQcReportTS,
  FredDockMode,
  WorkbenchState,
  WorkbenchStore,
} from "../../state/store.ts";

export function escapeHtml(text: string): string {
  return text
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");
}

export type MenuActionId =
  | "file.open_workspace"
  | "file.upload_sequence"
  | "file.new_sequence"
  | "file.paste_sequence"
  | "file.load_demo"
  | "file.save"
  | "file.save_as"
  | "file.close_tab"
  | "edit.undo_selection"
  | "edit.redo_selection"
  | "edit.add_feature"
  | "edit.add_primer"
  | "edit.journal_history"
  | "edit.toggle_fred_confirm"
  | "view.toggle_explorer"
  | "view.toggle_activity_rail"
  | "view.toggle_layer_strip"
  | "view.toggle_bottom_bar"
  | "view.toggle_status_footer"
  | "view.toggle_complement_strand"
  | "view.view_tabs_bottom"
  | "view.view_tabs_top"
  | "view.toggle_split"
  | "view.split_vertical"
  | "view.split_horizontal"
  | "view.preset_cloning"
  | "view.preset_sequence_focus"
  | "view.preset_structure_3d"
  | "view.preset_fred_wide"
  | "view.toggle_3d"
  | "view.toggle_fred_dock"
  | "view.fred_right"
  | "view.fred_bottom"
  | "view.fred_wide"
  | "view.toggle_theme"
  | "view.ui_settings"
  | "cloning.pcr"
  | "cloning.restriction_ligation"
  | "cloning.gibson_hifi"
  | "cloning.golden_gate_moclo"
  | "cloning.mutagenesis_3d"
  | "cloning.crispr_hdr"
  | "tools.tools_pane"
  | "tools.virtual_gel"
  | "tools.history_dag"
  | "tools.enzymes_pane"
  | "tools.primers_pane"
  | "tools.construct_qc_audit"
  | "tools.sequence_verification"
  | "tools.ht_campaign"
  | "help.command_palette"
  | "help.docs"
  | "help.wizards_guide"
  | "help.tools_ref"
  | "help.ui_settings";

export interface MenuEntrySpec {
  id: MenuActionId;
  label: string;
  shortcut?: string;
  dividerBefore?: boolean;
  isChecked?: (state: WorkbenchState) => boolean;
}

export interface MenuGroupSpec {
  id: string;
  label: string;
  entries: readonly MenuEntrySpec[];
}

export const WORKBENCH_MENUS: readonly MenuGroupSpec[] = [
  {
    id: "file",
    label: "File",
    entries: [
      { id: "file.open_workspace", label: "Open Workspace File...", shortcut: "Ctrl+O" },
      { id: "file.upload_sequence", label: "Upload / Drop Sequence..." },
      { id: "file.new_sequence", label: "New Sequence...", dividerBefore: true },
      { id: "file.paste_sequence", label: "Paste Sequence..." },
      { id: "file.load_demo", label: "Load Demo Construct" },
      { id: "file.save", label: "Save", shortcut: "Ctrl+S", dividerBefore: true },
      { id: "file.save_as", label: "Save As..." },
      { id: "file.close_tab", label: "Close Active Tab", dividerBefore: true },
    ],
  },
  {
    id: "edit",
    label: "Edit",
    entries: [
      { id: "edit.undo_selection", label: "Undo Selection" },
      { id: "edit.redo_selection", label: "Redo Selection" },
      { id: "edit.add_feature", label: "Add Feature...", dividerBefore: true },
      { id: "edit.add_primer", label: "Add Primer..." },
      { id: "edit.journal_history", label: "Journal Undo History...", shortcut: "Ctrl+Z", dividerBefore: true },
      {
        id: "edit.toggle_fred_confirm",
        label: "Fred Confirmation Gate",
        isChecked: (s) => s.fred.confirmDestructive,
      },
    ],
  },
  {
    id: "view",
    label: "View",
    entries: [
      {
        id: "view.toggle_explorer",
        label: "Toggle Files Flyout",
        isChecked: (s) => s.layout.activeFlyout === "explorer",
      },
      {
        id: "view.toggle_activity_rail",
        label: "Toggle Activity Rail",
        shortcut: "Ctrl+B",
        isChecked: (s) => s.layout.activityRailOpen,
      },
      {
        id: "view.toggle_layer_strip",
        label: "Toggle Layer Strip",
        isChecked: (s) => s.layout.showLayerStrip,
      },
      {
        id: "view.toggle_bottom_bar",
        label: "Toggle View Tabs Bar",
        isChecked: (s) => s.layout.showBottomBar,
      },
      {
        id: "view.toggle_status_footer",
        label: "Toggle Status Footer",
        isChecked: (s) => s.layout.showStatusFooter,
      },
      {
        id: "view.toggle_complement_strand",
        label: "Show Complement 3' Strand",
        shortcut: "Alt+C",
        isChecked: (s) => s.showComplementStrand,
      },
      {
        id: "view.view_tabs_bottom",
        label: "View Tabs: Bottom",
        dividerBefore: true,
        isChecked: (s) => s.layout.viewTabsPosition === "bottom",
      },
      {
        id: "view.view_tabs_top",
        label: "View Tabs: Top",
        isChecked: (s) => s.layout.viewTabsPosition === "top",
      },
      {
        id: "view.preset_cloning",
        label: "Preset: Map & Cloning",
        dividerBefore: true,
        isChecked: (s) => s.layout.activePreset === "cloning",
      },
      {
        id: "view.preset_sequence_focus",
        label: "Preset: Sequence Focus",
        isChecked: (s) => s.layout.activePreset === "sequence_focus",
      },
      {
        id: "view.preset_structure_3d",
        label: "Preset: 3D Structure",
        isChecked: (s) => s.layout.activePreset === "structure_3d",
      },
      {
        id: "view.preset_fred_wide",
        label: "Preset: Fred Wide",
        isChecked: (s) => s.layout.activePreset === "fred_wide",
      },
      {
        id: "view.toggle_3d",
        label: "Toggle 3D Structure (Mol*)",
        dividerBefore: true,
        isChecked: (s) => s.layout.activePrimaryPane === "molstar",
      },
      {
        id: "view.toggle_fred_dock",
        label: "Toggle Fred Copilot",
        shortcut: "Ctrl+J",
        dividerBefore: true,
        isChecked: (s) => s.layout.fredDockOpen,
      },
      {
        id: "view.fred_right",
        label: "Fred Dock: Right",
        isChecked: (s) => s.layout.fredDockOpen && s.layout.fredDockMode === "right",
      },
      {
        id: "view.fred_bottom",
        label: "Fred Dock: Bottom",
        isChecked: (s) => s.layout.fredDockOpen && s.layout.fredDockMode === "bottom",
      },
      {
        id: "view.fred_wide",
        label: "Fred Dock: Wide",
        shortcut: "Ctrl+Shift+F",
        isChecked: (s) => s.layout.fredDockOpen && s.layout.fredDockMode === "wide",
      },
      {
        id: "view.toggle_theme",
        label: "Toggle Dark / Light Theme",
        dividerBefore: true,
        isChecked: (s) => s.theme === "dark",
      },
      { id: "view.ui_settings", label: "UI Settings..." },
    ],
  },
  {
    id: "cloning",
    label: "Cloning",
    entries: [
      { id: "cloning.pcr", label: "2-Click PCR", shortcut: "Ctrl+Shift+P" },
      { id: "cloning.restriction_ligation", label: "Restriction Digest & Ligation" },
      { id: "cloning.gibson_hifi", label: "Gibson / HiFi Assembly" },
      { id: "cloning.golden_gate_moclo", label: "Golden Gate / MoClo" },
      { id: "cloning.mutagenesis_3d", label: "3D Site-Directed Mutagenesis", dividerBefore: true },
      { id: "cloning.crispr_hdr", label: "CRISPR HDR" },
    ],
  },
  {
    id: "tools",
    label: "Tools",
    entries: [
      { id: "tools.tools_pane", label: "Switch to Tools Pane" },
      { id: "tools.virtual_gel", label: "Virtual Gel" },
      { id: "tools.history_dag", label: "History DAG" },
      { id: "tools.enzymes_pane", label: "Enzymes Pane", dividerBefore: true },
      { id: "tools.primers_pane", label: "Primers Pane" },
      { id: "tools.construct_qc_audit", label: "Run Construct QC Audit", dividerBefore: true },
      { id: "tools.sequence_verification", label: "Sequence Verification Wizard", dividerBefore: true },
      { id: "tools.ht_campaign", label: "96/384-Well Plate Campaign" },
    ],
  },
  {
    id: "help",
    label: "Help",
    entries: [
      { id: "help.command_palette", label: "Command Palette", shortcut: "Ctrl+K" },
      { id: "help.docs", label: "Documentation & Shortcuts", shortcut: "F1", dividerBefore: true },
      { id: "help.wizards_guide", label: "Wizards Guide" },
      { id: "help.tools_ref", label: "Tools Reference" },
      { id: "help.ui_settings", label: "Toggle UI Settings", dividerBefore: true },
    ],
  },
];

export interface MenuBarOptions {
  onOpenSettings?: () => void;
  onTriggerUpload?: () => void;
  onSave?: () => Promise<void> | void;
}

export interface MenuExecutionContext extends MenuBarOptions {
  store: WorkbenchStore;
  client: DaemonClient;
  onFocusExplorer?: () => void;
}

async function runDefaultSave(ctx: MenuExecutionContext): Promise<void> {
  if (ctx.onSave) {
    await ctx.onSave();
    return;
  }
  const active = ctx.store.getActiveConstruct();
  if (!active) {
    ctx.store.pushToast("No active construct to save.", "warning");
    return;
  }
  const existingPath = ctx.store.getState().constructPaths[active.id];
  if (!existingPath || !existingPath.trim()) {
    ctx.store.openFileDialog("save_as");
    return;
  }
  try {
    const res = await ctx.client.saveSequence(active, existingPath);
    ctx.store.markConstructSaved(active.id, res.path);
    ctx.store.pushToast(`Saved ${active.name || active.id} -> ${res.path}`, "ok");
    void ctx.client
      .listWorkspaceFiles()
      .then((wf) => ctx.store.setWorkspaceMeta(wf.workspace_root, wf.files))
      .catch(() => {});
  } catch (err) {
    const msg = err instanceof Error ? err.message : String(err);
    ctx.store.pushError(msg);
    ctx.store.pushToast(msg, "error");
  }
}

async function runLoadDemo(ctx: MenuExecutionContext): Promise<void> {
  try {
    const res = await ctx.client.openDemoSequence();
    ctx.store.openConstruct(res.record, {
      path: null,
      residues3d: (res as { residues_3d?: Residue3D[] }).residues_3d ?? [],
      activate: true,
      dirty: false,
    });
    ctx.store.pushToast(`Loaded demo construct ${res.record.name || res.record.id}`, "ok");
  } catch (err) {
    const msg = err instanceof Error ? err.message : String(err);
    ctx.store.pushError(msg);
    ctx.store.pushToast(msg, "error");
  }
}

function toggleMolstarVisibility(store: WorkbenchStore): void {
  const layout = store.getState().layout;
  if (layout.activePrimaryPane === "molstar") {
    store.setActivePane("map", "primary");
    return;
  }
  store.setActivePane("molstar", "primary");
}

function focusExplorerSearch(ctx: MenuExecutionContext): void {
  ctx.store.setActiveFlyout("explorer");
  if (ctx.onFocusExplorer) {
    ctx.onFocusExplorer();
    return;
  }
  if (typeof document !== "undefined") {
    const input = document.querySelector(".nkl-explorer-search") as HTMLInputElement | null;
    input?.focus();
  }
}

function triggerUploadInput(ctx: MenuExecutionContext): void {
  if (ctx.onTriggerUpload) {
    ctx.onTriggerUpload();
    return;
  }
  ctx.store.setActiveFlyout("explorer");
  if (typeof document !== "undefined") {
    const input = document.querySelector(".nkl-explorer-file-input") as HTMLInputElement | null;
    input?.click();
  }
}

export async function runConstructQcAudit(
  store: WorkbenchStore,
  client: DaemonClient,
): Promise<void> {
  const active = store.getActiveConstruct();
  if (!active) {
    store.pushToast("No active construct loaded for Construct QC Audit.", "warning");
    return;
  }
  store.setConstructQcLoading(active.id);
  try {
    const res = await client.invokeTool("seq_inspect", {
      record: active,
      action: "audit_construct",
    });
    const output = (res.output ?? {}) as Record<string, unknown>;
    const rawReport = output.qc_report as ConstructQcReportTS | undefined;
    if (!rawReport || typeof rawReport !== "object" || !Array.isArray(rawReport.issues)) {
      throw new Error("seq_inspect(audit_construct) did not return a valid qc_report.");
    }
    const summary = typeof output.summary === "string" ? output.summary : null;
    store.setConstructQcResult(active.id, rawReport, summary);
    const toastLevel =
      rawReport.status === "fail" ? "error" : rawReport.status === "warn" ? "warning" : "ok";
    store.pushToast(
      `QC Audit (${rawReport.status.toUpperCase()} · ${rawReport.score}/100): ${rawReport.summary_counts.total} issue(s)`,
      toastLevel,
    );
  } catch (err) {
    const msg = err instanceof Error ? err.message : String(err);
    store.setConstructQcError(active.id, msg);
    store.pushError(msg);
    store.pushToast(`Construct QC Audit failed: ${msg}`, "error");
  }
}

function openSettingsModal(ctx: MenuExecutionContext): void {
  if (ctx.onOpenSettings) {
    ctx.onOpenSettings();
  } else {
    ctx.store.pushToast("Settings modal callback is not mounted.", "info");
  }
}

const MENU_DISPATCH_TABLE: Record<string, (ctx: MenuExecutionContext) => void | Promise<void>> = {
  "file.open_workspace": (ctx) => focusExplorerSearch(ctx),
  "file.upload_sequence": (ctx) => triggerUploadInput(ctx),
  "file.new_sequence": (ctx) => ctx.store.openFileDialog("new_sequence"),
  "file.paste_sequence": (ctx) => ctx.store.openFileDialog("paste_sequence"),
  "file.load_demo": (ctx) => runLoadDemo(ctx),
  "file.save": (ctx) => runDefaultSave(ctx),
  "file.save_as": (ctx) => ctx.store.openFileDialog("save_as"),
  "file.close_tab": (ctx) => {
    const active = ctx.store.getActiveConstruct();
    if (active) {
      ctx.store.closeConstruct(active.id);
    }
  },
  "edit.undo_selection": (ctx) => {
    if (!ctx.store.undoSelection()) {
      ctx.store.pushToast("Nothing to undo in selection history.", "info");
    }
  },
  "edit.redo_selection": (ctx) => {
    if (!ctx.store.redoSelection()) {
      ctx.store.pushToast("Nothing to redo in selection history.", "info");
    }
  },
  "edit.add_feature": (ctx) => ctx.store.openAnnotationDialog({ mode: "feature" }),
  "edit.add_primer": (ctx) => ctx.store.openAnnotationDialog({ mode: "primer" }),
  "edit.journal_history": (ctx) => ctx.store.openJournalDrawer(true),
  "edit.toggle_fred_confirm": (ctx) => {
    ctx.store.setConfirmDestructive(!ctx.store.getState().fred.confirmDestructive);
  },
  "view.toggle_explorer": (ctx) => {
    const cur = ctx.store.getState().layout.activeFlyout;
    ctx.store.setActiveFlyout(cur === "explorer" ? null : "explorer");
  },
  "view.toggle_activity_rail": (ctx) => {
    ctx.store.setActivityRailOpen(!ctx.store.getState().layout.activityRailOpen);
  },
  "view.toggle_layer_strip": (ctx) => {
    ctx.store.setShowLayerStrip(!ctx.store.getState().layout.showLayerStrip);
  },
  "view.toggle_bottom_bar": (ctx) => {
    ctx.store.setShowBottomBar(!ctx.store.getState().layout.showBottomBar);
  },
  "view.toggle_status_footer": (ctx) => {
    ctx.store.setShowStatusFooter(!ctx.store.getState().layout.showStatusFooter);
  },
  "view.toggle_complement_strand": (ctx) => {
    ctx.store.setShowComplementStrand(!ctx.store.getState().showComplementStrand);
  },
  "view.view_tabs_bottom": (ctx) => ctx.store.setViewTabsPosition("bottom"),
  "view.view_tabs_top": (ctx) => ctx.store.setViewTabsPosition("top"),
  "view.preset_cloning": (ctx) => ctx.store.applyLayoutPreset("cloning"),
  "view.preset_sequence_focus": (ctx) => ctx.store.applyLayoutPreset("sequence_focus"),
  "view.preset_structure_3d": (ctx) => ctx.store.applyLayoutPreset("structure_3d"),
  "view.preset_fred_wide": (ctx) => ctx.store.applyLayoutPreset("fred_wide"),
  "view.toggle_3d": (ctx) => toggleMolstarVisibility(ctx.store),
  "view.toggle_fred_dock": (ctx) => {
    ctx.store.setFredDockOpen(!ctx.store.getState().layout.fredDockOpen);
  },
  "view.fred_right": (ctx) => ctx.store.setFredDockMode("right"),
  "view.fred_bottom": (ctx) => ctx.store.setFredDockMode("bottom"),
  "view.fred_wide": (ctx) => ctx.store.setFredDockMode("wide"),
  "view.toggle_theme": (ctx) => ctx.store.toggleTheme(),
  "view.ui_settings": (ctx) => openSettingsModal(ctx),
  "cloning.pcr": (ctx) => ctx.store.openWizardHost("pcr_primer"),
  "cloning.restriction_ligation": (ctx) => ctx.store.openWizardHost("restriction_ligation"),
  "cloning.gibson_hifi": (ctx) => ctx.store.openWizardHost("gibson_hifi"),
  "cloning.golden_gate_moclo": (ctx) => ctx.store.openWizardHost("golden_gate_moclo"),
  "cloning.mutagenesis_3d": (ctx) => ctx.store.openWizardHost("mutagenesis_3d"),
  "cloning.crispr_hdr": (ctx) => ctx.store.openWizardHost("crispr_hdr"),
  "tools.tools_pane": (ctx) => ctx.store.setActivePane("tools", "primary"),
  "tools.virtual_gel": (ctx) => ctx.store.setActivePane("gel", "primary"),
  "tools.history_dag": (ctx) => ctx.store.setActivePane("history", "primary"),
  "tools.enzymes_pane": (ctx) => ctx.store.setActivePane("enzymes", "primary"),
  "tools.primers_pane": (ctx) => ctx.store.setActivePane("primers", "primary"),
  "tools.construct_qc_audit": (ctx) => runConstructQcAudit(ctx.store, ctx.client),
  "tools.sequence_verification": (ctx) => ctx.store.openWizardHost("sequence_verification"),
  "tools.ht_campaign": (ctx) => ctx.store.openWizardHost("high_throughput_campaign"),
  "help.command_palette": (ctx) => ctx.store.setCommandPaletteOpen(true),
  "help.docs": (ctx) => ctx.store.openHelpModal("guide:quickstart"),
  "help.wizards_guide": (ctx) => ctx.store.openHelpModal("wizards:index"),
  "help.tools_ref": (ctx) => ctx.store.openHelpModal("tools:index"),
  "help.ui_settings": (ctx) => openSettingsModal(ctx),
};

export function executeMenuAction(
  actionId: string,
  ctx: MenuExecutionContext,
): void | Promise<void> {
  const handler = MENU_DISPATCH_TABLE[actionId];
  if (!handler) {
    ctx.store.pushToast(`Unknown menu action: ${actionId}`, "warning");
    return;
  }
  return handler(ctx);
}

export class MenuBar {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private opts: MenuBarOptions;
  private openMenuId: string | null;
  private switcherOpen: boolean;
  private menusWrapEl: HTMLElement;
  private switcherWrapEl: HTMLElement;
  private actionsWrapEl: HTMLElement;
  private unsubscribe: () => void;
  private docClickHandler: (ev: MouseEvent) => void;
  private docKeyHandler: (ev: KeyboardEvent) => void;

  constructor(
    container: HTMLElement,
    store: WorkbenchStore,
    client: DaemonClient,
    opts?: MenuBarOptions,
  ) {
    this.container = container;
    this.store = store;
    this.client = client;
    this.opts = opts ?? {};
    this.openMenuId = null;
    this.switcherOpen = false;

    this.container.innerHTML = "";
    this.container.classList.add("nkl-menubar");

    const brandEl = document.createElement("div");
    brandEl.className = "nkl-menubar-brand";
    brandEl.innerHTML = `<span class="nkl-brand-logo">NuklAIn</span>`;

    this.menusWrapEl = document.createElement("nav");
    this.menusWrapEl.className = "nkl-menubar-menus";
    this.menusWrapEl.setAttribute("aria-label", "Workbench menus");

    this.switcherWrapEl = document.createElement("div");
    this.switcherWrapEl.className = "nkl-construct-switcher";
    this.switcherWrapEl.setAttribute("aria-label", "Open Construct Switcher");

    this.actionsWrapEl = document.createElement("div");
    this.actionsWrapEl.className = "nkl-menubar-actions";

    this.container.append(brandEl, this.menusWrapEl, this.switcherWrapEl, this.actionsWrapEl);

    this.docClickHandler = (ev: MouseEvent) => {
      const target = ev.target as Node | null;
      let changed = false;
      if (this.openMenuId && (!target || !this.menusWrapEl.contains(target))) {
        this.openMenuId = null;
        changed = true;
      }
      if (this.switcherOpen && (!target || !this.switcherWrapEl.contains(target))) {
        this.switcherOpen = false;
        changed = true;
      }
      if (changed) {
        this.renderMenus();
        this.renderConstructSwitcher();
      }
    };

    this.docKeyHandler = (ev: KeyboardEvent) => {
      if (ev.key === "Escape" && (this.openMenuId || this.switcherOpen)) {
        this.openMenuId = null;
        this.switcherOpen = false;
        this.renderMenus();
        this.renderConstructSwitcher();
      }
    };

    if (typeof document !== "undefined") {
      document.addEventListener("click", this.docClickHandler);
      document.addEventListener("keydown", this.docKeyHandler);
    }

    this.unsubscribe = this.store.subscribe(() => this.syncFromStore());
    this.syncFromStore();
  }

  private getExecutionContext(): MenuExecutionContext {
    return {
      store: this.store,
      client: this.client,
      onOpenSettings: this.opts.onOpenSettings,
      onTriggerUpload: this.opts.onTriggerUpload,
      onSave: this.opts.onSave,
    };
  }

  private syncFromStore(): void {
    this.renderMenus();
    this.renderConstructSwitcher();
    this.renderQuickActions();
  }

  private openConstructTabContextMenu(ev: MouseEvent, rec: SequenceRecordTS): void {
    ev.preventDefault();
    ev.stopPropagation();
    this.store.openContextMenu({
      x: ev.clientX,
      y: ev.clientY,
      constructId: rec.id,
      bp: null,
      featureId: null,
      primerId: null,
      enzyme: null,
      targetKind: "construct_tab",
      constructTabId: rec.id,
    });
  }

  private renderMenus(): void {
    const state = this.store.getState();
    this.menusWrapEl.innerHTML = "";

    for (const menu of WORKBENCH_MENUS) {
      const itemWrap = document.createElement("div");
      itemWrap.className = "nkl-menu-item";

      const isOpen = this.openMenuId === menu.id;
      const trigger = document.createElement("button");
      trigger.type = "button";
      trigger.className = `nkl-menu-trigger${isOpen ? " is-open" : ""}`;
      trigger.textContent = menu.label;
      if (menu.id === "file") {
        trigger.title = "Workspaces & File operations";
      }
      trigger.setAttribute("aria-haspopup", "menu");
      trigger.setAttribute("aria-expanded", isOpen ? "true" : "false");

      trigger.addEventListener("click", (ev) => {
        ev.stopPropagation();
        this.switcherOpen = false;
        this.openMenuId = this.openMenuId === menu.id ? null : menu.id;
        this.renderMenus();
        this.renderConstructSwitcher();
      });

      trigger.addEventListener("mouseenter", () => {
        if (this.openMenuId && this.openMenuId !== menu.id) {
          this.openMenuId = menu.id;
          this.renderMenus();
        }
      });

      itemWrap.appendChild(trigger);

      if (isOpen) {
        const dropdown = document.createElement("div");
        dropdown.className = "nkl-menu-dropdown";
        dropdown.setAttribute("role", "menu");

        for (const entry of menu.entries) {
          if (entry.dividerBefore) {
            const sep = document.createElement("div");
            sep.className = "nkl-menu-divider";
            dropdown.appendChild(sep);
          }

          const btn = document.createElement("button");
          btn.type = "button";
          btn.className = "nkl-menu-entry";
          btn.setAttribute("role", "menuitem");
          btn.dataset.actionId = entry.id;

          const checked = entry.isChecked ? entry.isChecked(state) : false;
          const checkMark = entry.isChecked ? (checked ? "✓" : "") : "";

          btn.innerHTML =
            `<span class="nkl-menu-check">${escapeHtml(checkMark)}</span>` +
            `<span class="nkl-menu-label">${escapeHtml(entry.label)}</span>` +
            (entry.shortcut
              ? `<kbd class="nkl-menu-shortcut">${escapeHtml(entry.shortcut)}</kbd>`
              : "");

          btn.addEventListener("click", (ev) => {
            ev.stopPropagation();
            this.openMenuId = null;
            this.renderMenus();
            void executeMenuAction(entry.id, this.getExecutionContext());
          });

          dropdown.appendChild(btn);
        }

        itemWrap.appendChild(dropdown);
      }

      this.menusWrapEl.appendChild(itemWrap);
    }
  }

  private renderConstructSwitcher(): void {
    const state = this.store.getState();
    const constructs = state.constructs;
    const active = this.store.getActiveConstruct();
    const ctx = this.getExecutionContext();

    this.switcherWrapEl.innerHTML = "";

    if (constructs.length === 0 || !active) {
      const demoBtn = document.createElement("button");
      demoBtn.type = "button";
      demoBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary nkl-switcher-demo-btn";
      demoBtn.textContent = "Open Demo";
      demoBtn.title = "Load built-in demo construct";
      demoBtn.addEventListener("click", () => void executeMenuAction("file.load_demo", ctx));

      const countBadge = document.createElement("span");
      countBadge.className = "nkl-construct-count-badge";
      countBadge.textContent = "0";
      countBadge.title = "Open constructs";

      const addBtn = document.createElement("button");
      addBtn.type = "button";
      addBtn.className = "nkl-btn nkl-btn-sm nkl-switcher-add-btn";
      addBtn.textContent = "+";
      addBtn.title = "Upload or create sequence";
      addBtn.setAttribute("aria-label", "Add construct");
      addBtn.addEventListener("click", () => void executeMenuAction("file.upload_sequence", ctx));

      this.switcherWrapEl.append(demoBtn, countBadge, addBtn);
      return;
    }

    const nameCounts = new Map<string, number>();
    for (const rec of constructs) {
      const displayName = (rec.name || rec.id).trim();
      nameCounts.set(displayName, (nameCounts.get(displayName) ?? 0) + 1);
    }
    const formatDisambigTag = (rec: { id: string; name?: string | null }): string => {
      const displayName = (rec.name || rec.id).trim();
      if ((nameCounts.get(displayName) ?? 0) <= 1) return "";
      const relPath = state.constructPaths[rec.id];
      const tag = relPath ? relPath.split("/").slice(-2).join("/") : rec.id;
      return ` <span class="nkl-tab-disambig" title="${escapeHtml(relPath ?? rec.id)}">(${escapeHtml(tag)})</span>`;
    };

    const isDirty = Boolean(state.dirtyConstructIds[active.id]);
    const activePill = document.createElement("div");
    activePill.className = "nkl-construct-tab is-active";
    activePill.dataset.constructId = active.id;
    activePill.addEventListener("contextmenu", (ev) => this.openConstructTabContextMenu(ev, active));

    const tabBtn = document.createElement("button");
    tabBtn.type = "button";
    tabBtn.className = "nkl-construct-tab-btn";
    tabBtn.setAttribute("aria-haspopup", "listbox");
    tabBtn.setAttribute("aria-expanded", this.switcherOpen ? "true" : "false");
    tabBtn.title = "Switch open construct (Right-click for tab actions)";
    tabBtn.innerHTML =
      `<span class="nkl-topo-pill">${active.topology === "circular" ? "CIRC" : "LIN"}</span>` +
      `<span class="nkl-construct-tab-name">${escapeHtml(active.name || active.id)}${formatDisambigTag(active)}${
        isDirty ? ' <span class="nkl-dirty-dot" title="Unsaved changes">●</span>' : ""
      }</span>` +
      `<small>${active.current.length.toLocaleString()} bp</small>` +
      `<span class="nkl-construct-count-badge">${constructs.length}</span>` +
      `<span class="nkl-switcher-caret">▾</span>`;
    tabBtn.addEventListener("click", (ev) => {
      ev.stopPropagation();
      this.openMenuId = null;
      this.switcherOpen = !this.switcherOpen;
      this.renderMenus();
      this.renderConstructSwitcher();
    });
    tabBtn.addEventListener("contextmenu", (ev) => this.openConstructTabContextMenu(ev, active));

    const addBtn = document.createElement("button");
    addBtn.type = "button";
    addBtn.className = "nkl-construct-add-btn";
    addBtn.textContent = "+";
    addBtn.title = "Upload sequence file";
    addBtn.setAttribute("aria-label", "Upload sequence");
    addBtn.addEventListener("click", (ev) => {
      ev.stopPropagation();
      void executeMenuAction("file.upload_sequence", ctx);
    });

    activePill.append(tabBtn, addBtn);
    this.switcherWrapEl.appendChild(activePill);

    if (this.switcherOpen) {
      const dropdown = document.createElement("div");
      dropdown.className = "nkl-construct-dropdown";
      dropdown.setAttribute("role", "listbox");
      dropdown.setAttribute("aria-label", "Open constructs");

      for (const rec of constructs) {
        const current = rec.id === active.id;
        const dirty = Boolean(state.dirtyConstructIds[rec.id]);
        const row = document.createElement("div");
        row.className = `nkl-construct-tab nkl-construct-dropdown-item${current ? " is-current" : ""}`;
        row.dataset.constructId = rec.id;
        row.setAttribute("aria-current", current ? "true" : "false");
        row.addEventListener("contextmenu", (ev) => this.openConstructTabContextMenu(ev, rec));

        const selectBtn = document.createElement("button");
        selectBtn.type = "button";
        selectBtn.className = "nkl-construct-tab-btn";
        selectBtn.innerHTML =
          `<span class="nkl-topo-pill">${rec.topology === "circular" ? "CIRC" : "LIN"}</span>` +
          `<span class="nkl-construct-tab-name">${escapeHtml(rec.name || rec.id)}${formatDisambigTag(rec)}${
            dirty ? ' <span class="nkl-dirty-dot">●</span>' : ""
          }</span>` +
          `<small>${rec.current.length.toLocaleString()} bp</small>`;
        selectBtn.addEventListener("click", (ev) => {
          ev.stopPropagation();
          this.store.setActiveConstruct(rec.id);
          this.switcherOpen = false;
          this.renderConstructSwitcher();
        });
        selectBtn.addEventListener("contextmenu", (ev) => this.openConstructTabContextMenu(ev, rec));

        const closeBtn = document.createElement("button");
        closeBtn.type = "button";
        closeBtn.className = "nkl-construct-close";
        closeBtn.textContent = "×";
        closeBtn.setAttribute("aria-label", `Close ${rec.id}`);
        closeBtn.addEventListener("click", (ev) => {
          ev.stopPropagation();
          this.store.closeConstruct(rec.id);
        });

        row.append(selectBtn, closeBtn);
        dropdown.appendChild(row);
      }

      const sep = document.createElement("div");
      sep.className = "nkl-menu-divider";
      dropdown.appendChild(sep);

      const footerActions: Array<{ label: string; action: MenuActionId }> = [
        { label: "+ Upload Sequence...", action: "file.upload_sequence" },
        { label: "+ New Sequence...", action: "file.new_sequence" },
        { label: "Load Demo Construct", action: "file.load_demo" },
      ];
      for (const act of footerActions) {
        const btn = document.createElement("button");
        btn.type = "button";
        btn.className = "nkl-menu-entry";
        btn.textContent = act.label;
        btn.addEventListener("click", (ev) => {
          ev.stopPropagation();
          this.switcherOpen = false;
          this.renderConstructSwitcher();
          void executeMenuAction(act.action, ctx);
        });
        dropdown.appendChild(btn);
      }

      this.switcherWrapEl.appendChild(dropdown);
    }
  }

  private renderQuickActions(): void {
    const state = this.store.getState();
    this.actionsWrapEl.innerHTML = "";

    const ctx = this.getExecutionContext();
    const specs: { id: string; label: string; active?: boolean; title: string; onClick: () => void }[] = [
      {
        id: "workspaces",
        label: "Workspaces",
        active: state.layout.activeFlyout === "explorer",
        title: "Toggle Workspace Files flyout",
        onClick: () => {
          const cur = this.store.getState().layout.activeFlyout;
          this.store.setActiveFlyout(cur === "explorer" ? null : "explorer");
        },
      },
      {
        id: "wizards",
        label: "Wizards",
        active: state.wizardHost.open,
        title: "Open guided cloning wizards",
        onClick: () => this.store.openWizardHost(null),
      },
      {
        id: "palette",
        label: "⌘K",
        active: state.commandPaletteOpen,
        title: "Open Command Palette (Ctrl+K)",
        onClick: () => this.store.setCommandPaletteOpen(true),
      },
      {
        id: "settings",
        label: "Settings",
        title: "Open plain-text UI Settings",
        onClick: () => openSettingsModal(ctx),
      },
      {
        id: "fred",
        label: "Fred",
        active: state.layout.fredDockOpen,
        title: "Toggle Fred Copilot dock (Ctrl+J)",
        onClick: () => this.store.setFredDockOpen(!this.store.getState().layout.fredDockOpen),
      },
    ];

    for (const spec of specs) {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = `nkl-btn nkl-btn-sm nkl-quick-btn${spec.active ? " is-active" : ""}`;
      btn.textContent = spec.label;
      btn.title = spec.title;
      btn.dataset.quickAction = spec.id;
      btn.addEventListener("click", spec.onClick);
      this.actionsWrapEl.appendChild(btn);
    }
  }

  destroy(): void {
    this.unsubscribe();
    if (typeof document !== "undefined") {
      document.removeEventListener("click", this.docClickHandler);
      document.removeEventListener("keydown", this.docKeyHandler);
    }
    this.container.innerHTML = "";
  }
}

export type { FredDockMode };
