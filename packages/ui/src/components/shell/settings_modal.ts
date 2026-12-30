// Plain-text UI & TOML settings modal with live controls, TOML/JSON preview, and Journal undo link.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { DaemonClient } from "../../api/client.ts";
import type { UiConfigBundleTS } from "../../generated/schemas.ts";
import { DOCK_PANES, type WorkbenchStore } from "../../state/store.ts";
import { escapeHtml } from "./menu_bar.ts";

export type SettingsTabId =
  | "layout"
  | "fred"
  | "fred_guards"
  | "sequence_view"
  | "primers"
  | "pcr"
  | "circular_map"
  | "linear_map"
  | "notifications"
  | "palettes"
  | "keybindings";

const SETTINGS_TABS: readonly { id: SettingsTabId; label: string }[] = [
  { id: "layout", label: "Layout" },
  { id: "fred", label: "Fred Autonomy" },
  { id: "fred_guards", label: "Fred Guards" },
  { id: "sequence_view", label: "Sequence View" },
  { id: "primers", label: "Primers" },
  { id: "pcr", label: "PCR & Cloning" },
  { id: "circular_map", label: "Circular Map" },
  { id: "linear_map", label: "Linear Map" },
  { id: "notifications", label: "Notifications" },
  { id: "palettes", label: "Palettes" },
  { id: "keybindings", label: "Keybindings" },
];

function extractBundle(res: unknown): UiConfigBundleTS | null {
  if (typeof res !== "object" || res === null) {
    return null;
  }
  const obj = res as { settings?: UiConfigBundleTS; bundle?: UiConfigBundleTS };
  return obj.settings ?? obj.bundle ?? null;
}

function tomlVal(v: unknown): string {
  if (typeof v === "string") {
    return JSON.stringify(v);
  }
  if (typeof v === "number" || typeof v === "boolean") {
    return String(v);
  }
  if (Array.isArray(v)) {
    return `[${v.map((item) => tomlVal(item)).join(", ")}]`;
  }
  return JSON.stringify(v);
}

function renderTomlSection(name: string, obj: Record<string, unknown>): string {
  const lines = [`[${name}]`];
  for (const [k, v] of Object.entries(obj)) {
    lines.push(`${k} = ${tomlVal(v)}`);
  }
  return lines.join("\n");
}

export function formatUiConfigTomlPreview(bundle: UiConfigBundleTS): string {
  const parts: string[] = [
    "# configs/ui_settings.toml",
    renderTomlSection("layout", bundle.layout as unknown as Record<string, unknown>),
    renderTomlSection("fred", bundle.fred as unknown as Record<string, unknown>),
    ...(bundle.fred_guards
      ? [renderTomlSection("fred_guards", bundle.fred_guards as unknown as Record<string, unknown>)]
      : []),
    renderTomlSection("sequence_view", bundle.sequence_view as unknown as Record<string, unknown>),
    renderTomlSection("primers", bundle.primers as unknown as Record<string, unknown>),
    ...(bundle.pcr
      ? [renderTomlSection("pcr", bundle.pcr as unknown as Record<string, unknown>)]
      : []),
    renderTomlSection("circular_map", bundle.circular_map as unknown as Record<string, unknown>),
    ...(bundle.linear_map
      ? [renderTomlSection("linear_map", bundle.linear_map as unknown as Record<string, unknown>)]
      : []),
    ...(bundle.notifications
      ? [renderTomlSection("notifications", bundle.notifications as unknown as Record<string, unknown>)]
      : []),
    "",
    "# configs/ui_palettes.toml",
    `surface_bg = ${tomlVal(bundle.palettes.surface_bg)}`,
    `surface_panel = ${tomlVal(bundle.palettes.surface_panel)}`,
    `text_primary = ${tomlVal(bundle.palettes.text_primary)}`,
    `accent_primary = ${tomlVal(bundle.palettes.accent_primary)}`,
    `enzyme_color = ${tomlVal(bundle.palettes.enzyme_color)}`,
    `gel_band_color = ${tomlVal(bundle.palettes.gel_band_color)}`,
    `plate_pass_color = ${tomlVal(bundle.palettes.plate_pass_color)}`,
    `plate_warn_color = ${tomlVal(bundle.palettes.plate_warn_color)}`,
    `plate_fail_color = ${tomlVal(bundle.palettes.plate_fail_color)}`,
    ...(bundle.palettes.dark_surface_bg !== undefined
      ? [
          `dark_surface_bg = ${tomlVal(bundle.palettes.dark_surface_bg)}`,
          `dark_surface_panel = ${tomlVal(bundle.palettes.dark_surface_panel)}`,
          `dark_text_primary = ${tomlVal(bundle.palettes.dark_text_primary)}`,
          `canvas_bg_light = ${tomlVal(bundle.palettes.canvas_bg_light)}`,
          `canvas_bg_dark = ${tomlVal(bundle.palettes.canvas_bg_dark)}`,
          `backbone_stroke_light = ${tomlVal(bundle.palettes.backbone_stroke_light)}`,
          `backbone_stroke_dark = ${tomlVal(bundle.palettes.backbone_stroke_dark)}`,
          `selection_fill_hex = ${tomlVal(bundle.palettes.selection_fill_hex)}`,
          `ancestor_palette = ${tomlVal(bundle.palettes.ancestor_palette ?? [])}`,
        ]
      : []),
    renderTomlSection("feature_colors", bundle.palettes.feature_colors),
    "",
    "# configs/ui_keybindings.toml",
    renderTomlSection("bindings", bundle.keybindings.bindings),
  ];
  return parts.join("\n\n");
}

export class UiSettingsModal {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private modalOpen: boolean;
  private activeTab: SettingsTabId;
  private previewMode: "toml" | "json";
  private draft: UiConfigBundleTS;
  private loading: boolean;
  private saving: boolean;
  private statusMsg: string | null;
  private errorMsg: string | null;
  private tabsEl: HTMLElement | null;
  private formEl: HTMLElement | null;
  private previewEl: HTMLElement | null;
  private statusEl: HTMLElement | null;
  private docKeyHandler: (ev: KeyboardEvent) => void;

  constructor(container: HTMLElement, store: WorkbenchStore, client: DaemonClient) {
    this.container = container;
    this.store = store;
    this.client = client;
    this.modalOpen = false;
    this.activeTab = "layout";
    this.previewMode = "toml";
    this.draft = structuredClone(this.store.getState().uiConfig);
    this.loading = false;
    this.saving = false;
    this.statusMsg = null;
    this.errorMsg = null;
    this.tabsEl = null;
    this.formEl = null;
    this.previewEl = null;
    this.statusEl = null;

    this.docKeyHandler = (ev: KeyboardEvent) => {
      if (ev.key === "Escape" && this.modalOpen) {
        this.close();
      }
    };
    if (typeof document !== "undefined") {
      document.addEventListener("keydown", this.docKeyHandler);
    }
  }

  isOpen(): boolean {
    return this.modalOpen;
  }

  open(initialTab?: SettingsTabId): void {
    if (initialTab) {
      this.activeTab = initialTab;
    }
    this.modalOpen = true;
    const st = this.store.getState();
    this.draft = structuredClone(st.uiConfig);
    if (!this.draft.sequence_view.bases_per_row_mode) {
      this.draft.sequence_view.bases_per_row_mode = st.basesPerRowMode;
    }
    if (!this.draft.pcr) {
      this.draft.pcr = {
        polymerase: st.pcrSettings.polymerase,
        annealing_temp_mode: st.pcrSettings.annealingTempMode,
        annealing_temp_c: st.pcrSettings.annealingTempC ?? null,
        dmso_pct: st.pcrSettings.dmsoPct,
        tm_method: st.pcrSettings.tmMethod,
        salt_correction: st.pcrSettings.saltCorrection,
        na_mm: st.pcrSettings.naMm,
        mg_mm: st.pcrSettings.mgMm,
        dntp_mm: st.pcrSettings.dntpMm,
        primer_conc_nm: st.pcrSettings.primerConcNm,
        cycles: st.pcrSettings.cycles,
        phosphorylate_primers: st.pcrSettings.phosphorylatePrimers,
      };
    }
    this.statusMsg = null;
    this.errorMsg = null;
    this.renderShell();
    this.renderTabs();
    this.renderActiveTab();
    this.renderPreview();
    void this.fetchFreshSettings();
  }

  close(): void {
    if (!this.modalOpen && this.container.innerHTML === "") {
      return;
    }
    this.modalOpen = false;
    this.container.innerHTML = "";
    this.tabsEl = null;
    this.formEl = null;
    this.previewEl = null;
    this.statusEl = null;
  }

  private async fetchFreshSettings(): Promise<void> {
    this.loading = true;
    this.updateStatusBanner();
    try {
      const res = await this.client.getUiSettings();
      const bundle = extractBundle(res);
      if (bundle) {
        this.draft = structuredClone(bundle);
        this.store.applyUiConfig(bundle);
        if (this.modalOpen) {
          this.renderActiveTab();
          this.renderPreview();
        }
      }
    } catch (err) {
      this.errorMsg = `Loaded local snapshot (daemon unreachable: ${err instanceof Error ? err.message : String(err)})`;
    } finally {
      this.loading = false;
      if (this.modalOpen) {
        this.updateStatusBanner();
      }
    }
  }

  private async applyAndSave(): Promise<void> {
    this.saving = true;
    this.errorMsg = null;
    this.statusMsg = "Saving plain-text TOML configuration...";
    this.updateStatusBanner();

    const draftExtra = this.draft as unknown as Record<string, unknown>;
    const patch: Record<string, unknown> = {
      layout: this.draft.layout,
      fred: this.draft.fred,
      fred_guards: this.draft.fred_guards,
      sequence_view: this.draft.sequence_view,
      primers: this.draft.primers,
      ...(draftExtra.pcr ? { pcr: draftExtra.pcr } : {}),
      circular_map: this.draft.circular_map,
      linear_map: this.draft.linear_map,
      notifications: this.draft.notifications,
      palettes: this.draft.palettes,
      keybindings: this.draft.keybindings,
    };

    try {
      const updated = await this.client.patchUiSettings(patch, {
        actor: "ui",
        summary: "Update plain-text UI settings via Settings modal",
      });
      const bundle = extractBundle(updated) ?? this.draft;
      this.draft = structuredClone(bundle);
      this.store.applyUiConfig(bundle);
      this.statusMsg = "Saved to configs/ui_*.toml (recorded in ChangeJournal).";
      this.store.pushToast("UI settings saved to TOML.", "ok");
      this.renderPreview();
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.errorMsg = `Failed to save settings: ${msg}`;
      this.statusMsg = null;
      this.store.pushError(this.errorMsg);
      this.store.pushToast(this.errorMsg, "error");
    } finally {
      this.saving = false;
      if (this.modalOpen) {
        this.updateStatusBanner();
      }
    }
  }

  private async resetDefaults(): Promise<void> {
    this.saving = true;
    this.errorMsg = null;
    this.statusMsg = "Resetting UI settings to defaults...";
    this.updateStatusBanner();
    try {
      const updated = await this.client.resetUiSettings();
      const bundle = extractBundle(updated);
      if (bundle) {
        this.draft = structuredClone(bundle);
        this.store.applyUiConfig(bundle);
        this.renderActiveTab();
        this.renderPreview();
      }
      this.statusMsg = "Reset plain-text UI TOML settings to defaults.";
      this.store.pushToast("Reset UI settings to defaults.", "ok");
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.errorMsg = `Reset failed: ${msg}`;
      this.statusMsg = null;
      this.store.pushError(this.errorMsg);
      this.store.pushToast(this.errorMsg, "error");
    } finally {
      this.saving = false;
      if (this.modalOpen) {
        this.updateStatusBanner();
      }
    }
  }

  private renderShell(): void {
    this.container.innerHTML = "";

    const backdrop = document.createElement("div");
    backdrop.className = "nkl-modal-backdrop";
    backdrop.addEventListener("click", (ev) => {
      if (ev.target === backdrop) {
        this.close();
      }
    });

    const modal = document.createElement("div");
    modal.className = "nkl-modal nkl-settings-modal";
    modal.setAttribute("role", "dialog");
    modal.setAttribute("aria-modal", "true");
    modal.setAttribute("aria-label", "Plain-Text UI Settings");

    const header = document.createElement("div");
    header.className = "nkl-modal-header";
    header.innerHTML = `<h3 class="nkl-modal-title">UI &amp; TOML Settings</h3>`;

    const closeBtn = document.createElement("button");
    closeBtn.type = "button";
    closeBtn.className = "nkl-btn nkl-btn-sm";
    closeBtn.textContent = "×";
    closeBtn.setAttribute("aria-label", "Close Settings");
    closeBtn.addEventListener("click", () => this.close());
    header.appendChild(closeBtn);

    const tabsEl = document.createElement("div");
    tabsEl.className = "nkl-settings-tabs";

    const statusEl = document.createElement("div");
    statusEl.className = "nkl-settings-status";

    const split = document.createElement("div");
    split.className = "nkl-settings-split";

    const formEl = document.createElement("div");
    formEl.className = "nkl-settings-form";

    const previewWrap = document.createElement("div");
    previewWrap.className = "nkl-settings-preview-wrap";

    const previewHead = document.createElement("div");
    previewHead.className = "nkl-settings-preview-head";
    const previewTitle = document.createElement("strong");
    previewTitle.textContent = "Live Plain-Text Preview";
    const modeBtns = document.createElement("div");
    modeBtns.className = "nkl-settings-preview-modes";

    const tomlBtn = document.createElement("button");
    tomlBtn.type = "button";
    tomlBtn.className = "nkl-btn nkl-btn-sm";
    tomlBtn.textContent = "TOML";
    tomlBtn.addEventListener("click", () => {
      this.previewMode = "toml";
      this.renderPreview();
    });

    const jsonBtn = document.createElement("button");
    jsonBtn.type = "button";
    jsonBtn.className = "nkl-btn nkl-btn-sm";
    jsonBtn.textContent = "JSON";
    jsonBtn.addEventListener("click", () => {
      this.previewMode = "json";
      this.renderPreview();
    });

    modeBtns.append(tomlBtn, jsonBtn);
    previewHead.append(previewTitle, modeBtns);

    const previewEl = document.createElement("pre");
    previewEl.className = "nkl-settings-preview-code";

    previewWrap.append(previewHead, previewEl);
    split.append(formEl, previewWrap);

    const footer = document.createElement("div");
    footer.className = "nkl-modal-footer nkl-settings-footer";

    const undoHint = document.createElement("div");
    undoHint.className = "nkl-settings-undo-hint";
    undoHint.innerHTML =
      `<span>Every save writes an atomic ChangeJournal transaction.</span> `;
    const journalBtn = document.createElement("button");
    journalBtn.type = "button";
    journalBtn.className = "nkl-btn nkl-btn-sm";
    journalBtn.textContent = "Undo Last Setting Change (Journal)";
    journalBtn.addEventListener("click", () => {
      this.close();
      this.store.openJournalDrawer(true);
    });
    undoHint.appendChild(journalBtn);

    const footerActions = document.createElement("div");
    footerActions.className = "nkl-settings-footer-actions";

    const resetBtn = document.createElement("button");
    resetBtn.type = "button";
    resetBtn.className = "nkl-btn";
    resetBtn.textContent = "Reset Defaults";
    resetBtn.addEventListener("click", () => void this.resetDefaults());

    const cancelBtn = document.createElement("button");
    cancelBtn.type = "button";
    cancelBtn.className = "nkl-btn";
    cancelBtn.textContent = "Close";
    cancelBtn.addEventListener("click", () => this.close());

    const applyBtn = document.createElement("button");
    applyBtn.type = "button";
    applyBtn.className = "nkl-btn nkl-btn-primary";
    applyBtn.textContent = "Apply & Save to TOML";
    applyBtn.addEventListener("click", () => void this.applyAndSave());

    footerActions.append(resetBtn, cancelBtn, applyBtn);
    footer.append(undoHint, footerActions);

    modal.append(header, tabsEl, statusEl, split, footer);
    backdrop.appendChild(modal);
    this.container.appendChild(backdrop);

    this.tabsEl = tabsEl;
    this.statusEl = statusEl;
    this.formEl = formEl;
    this.previewEl = previewEl;
  }

  private updateStatusBanner(): void {
    if (!this.statusEl) {
      return;
    }
    if (this.errorMsg) {
      this.statusEl.innerHTML = `<div class="nkl-dialog-warning">${escapeHtml(this.errorMsg)}</div>`;
      return;
    }
    if (this.loading) {
      this.statusEl.innerHTML = `<div class="nkl-muted">Syncing settings from daemon...</div>`;
      return;
    }
    if (this.statusMsg) {
      this.statusEl.innerHTML = `<div class="nkl-dialog-ok">${escapeHtml(this.statusMsg)}</div>`;
      return;
    }
    this.statusEl.innerHTML = "";
  }

  private renderTabs(): void {
    if (!this.tabsEl) {
      return;
    }
    this.tabsEl.innerHTML = "";
    for (const tab of SETTINGS_TABS) {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = `nkl-settings-tab${this.activeTab === tab.id ? " is-active" : ""}`;
      btn.dataset.tab = tab.id;
      btn.textContent = tab.label;
      btn.addEventListener("click", () => {
        this.activeTab = tab.id;
        this.renderTabs();
        this.renderActiveTab();
      });
      this.tabsEl.appendChild(btn);
    }
  }

  private renderPreview(): void {
    if (!this.previewEl) {
      return;
    }
    this.previewEl.textContent =
      this.previewMode === "toml"
        ? formatUiConfigTomlPreview(this.draft)
        : JSON.stringify(this.draft, null, 2);
  }

  private makeCheck(label: string, checked: boolean, onChange: (next: boolean) => void): HTMLElement {
    const row = document.createElement("label");
    row.className = "nkl-toggle-lbl nkl-settings-check";
    const input = document.createElement("input");
    input.type = "checkbox";
    input.checked = checked;
    input.addEventListener("change", () => {
      onChange(input.checked);
      this.renderPreview();
    });
    const span = document.createElement("span");
    span.textContent = label;
    row.append(input, span);
    return row;
  }

  private makeNumber(
    label: string,
    value: number,
    min: number,
    max: number,
    step: number,
    onChange: (next: number) => void,
  ): HTMLElement {
    const row = document.createElement("label");
    row.className = "nkl-field";
    const span = document.createElement("span");
    span.textContent = label;
    const input = document.createElement("input");
    input.type = "number";
    input.className = "nkl-input";
    input.min = String(min);
    input.max = String(max);
    input.step = String(step);
    input.value = String(value);
    input.addEventListener("input", () => {
      const num = Number(input.value);
      if (Number.isFinite(num)) {
        onChange(num);
        this.renderPreview();
      }
    });
    row.append(span, input);
    return row;
  }

  private makeSelect(
    label: string,
    value: string,
    options: readonly string[],
    onChange: (next: string) => void,
  ): HTMLElement {
    const row = document.createElement("label");
    row.className = "nkl-field";
    const span = document.createElement("span");
    span.textContent = label;
    const select = document.createElement("select");
    select.className = "nkl-select";
    for (const optVal of options) {
      const opt = document.createElement("option");
      opt.value = optVal;
      opt.textContent = optVal;
      if (optVal === value) {
        opt.selected = true;
      }
      select.appendChild(opt);
    }
    select.addEventListener("change", () => {
      onChange(select.value);
      this.renderPreview();
    });
    row.append(span, select);
    return row;
  }

  private makeColor(label: string, value: string, onChange: (next: string) => void): HTMLElement {
    const row = document.createElement("label");
    row.className = "nkl-field";
    const span = document.createElement("span");
    span.textContent = label;
    const wrap = document.createElement("div");
    wrap.className = "nkl-color-field";
    const picker = document.createElement("input");
    picker.type = "color";
    picker.value = /^#[0-9a-fA-F]{6}$/.test(value) ? value : "#0284c7";
    const text = document.createElement("input");
    text.type = "text";
    text.className = "nkl-input";
    text.value = value;
    picker.addEventListener("input", () => {
      text.value = picker.value;
      onChange(picker.value);
      this.renderPreview();
    });
    text.addEventListener("input", () => {
      const trimmed = text.value.trim();
      if (/^#[0-9a-fA-F]{6}$/.test(trimmed)) {
        picker.value = trimmed;
      }
      onChange(trimmed);
      this.renderPreview();
    });
    wrap.append(picker, text);
    row.append(span, wrap);
    return row;
  }

  private renderActiveTab(): void {
    if (!this.formEl) {
      return;
    }
    this.formEl.innerHTML = "";
    const paneIds = DOCK_PANES.map((p) => p.id);

    if (this.activeTab === "layout") {
      const l = this.draft.layout;
      l.split_enabled = false;
      const selectablePanes = paneIds.filter((id) => id !== "circular" && id !== "linear");
      const effectivePrimary =
        l.primary_pane === "circular" || l.primary_pane === "linear" ? "map" : l.primary_pane;
      const grid = document.createElement("div");
      grid.className = "nkl-form-grid";
      grid.append(
        this.makeNumber("Explorer width (px)", l.explorer_width_px, 180, 480, 10, (v) => {
          l.explorer_width_px = v;
        }),
        this.makeNumber("Flyout width (px)", l.flyout_width_px, 180, 480, 10, (v) => {
          l.flyout_width_px = v;
        }),
        this.makeNumber("Activity rail width (px)", l.activity_rail_width_px, 36, 72, 2, (v) => {
          l.activity_rail_width_px = Math.round(v);
        }),
        this.makeNumber("Fred dock width (px)", l.fred_dock_width_px, 260, 920, 10, (v) => {
          l.fred_dock_width_px = v;
        }),
        this.makeNumber("Fred bottom height (px)", l.fred_bottom_height_px, 160, 560, 10, (v) => {
          l.fred_bottom_height_px = v;
        }),
        this.makeSelect("Fred dock position", l.fred_dock_position, ["right", "bottom", "wide"], (v) => {
          l.fred_dock_position = v as "right" | "bottom" | "wide";
        }),
        this.makeSelect("View tabs position", l.view_tabs_position, ["bottom", "top"], (v) => {
          l.view_tabs_position = v as "bottom" | "top";
        }),
        this.makeSelect("Primary view", effectivePrimary, selectablePanes, (v) => {
          l.primary_pane = v;
        }),
      );
      const checks = document.createElement("div");
      checks.className = "nkl-settings-checks";
      checks.append(
        this.makeCheck("Auto-hide Mol* when no 3D structure", l.auto_hide_molstar_when_empty, (v) => {
          l.auto_hide_molstar_when_empty = v;
        }),
        this.makeCheck("Show left activity rail", l.show_activity_rail, (v) => {
          l.show_activity_rail = v;
        }),
        this.makeCheck("Show sequence layer strip", l.show_layer_strip, (v) => {
          l.show_layer_strip = v;
        }),
        this.makeCheck("Show 24px status footer", l.show_status_footer, (v) => {
          l.show_status_footer = v;
        }),
        this.makeCheck("Fred assistant dock open", l.fred_dock_open, (v) => {
          l.fred_dock_open = v;
        }),
      );
      this.formEl.append(grid, checks);
      return;
    }

    if (this.activeTab === "fred") {
      const f = this.draft.fred;
      const profileNames = Array.from(
        new Set([
          f.active_profile,
          ...this.store.getState().fred.profiles.map((p) => p.name),
        ].filter(Boolean)),
      );
      const grid = document.createElement("div");
      grid.className = "nkl-form-grid";
      grid.append(
        this.makeSelect(
          "Confirmation policy",
          f.confirm_policy,
          ["autonomous_tracked", "confirm_destructive", "read_only"],
          (v) => {
            f.confirm_policy = v as "autonomous_tracked" | "confirm_destructive" | "read_only";
          },
        ),
        this.makeSelect("Default dock mode", f.default_dock_mode, ["right", "bottom", "wide"], (v) => {
          f.default_dock_mode = v as "right" | "bottom" | "wide";
        }),
        this.makeNumber("Max tool steps per turn", f.max_tool_steps, 1, 128, 1, (v) => {
          f.max_tool_steps = Math.round(v);
        }),
        this.makeSelect("Active LLM profile", f.active_profile, profileNames, (v) => {
          f.active_profile = v;
        }),
      );
      const checks = document.createElement("div");
      checks.className = "nkl-settings-checks";
      checks.append(
        this.makeCheck("Show reasoning / thinking trace", f.show_thinking_trace, (v) => {
          f.show_thinking_trace = v;
        }),
        this.makeCheck("Stream markdown responses", f.stream_markdown, (v) => {
          f.stream_markdown = v;
        }),
      );
      this.formEl.append(grid, checks);
      return;
    }

    if (this.activeTab === "fred_guards") {
      const fg = this.draft.fred_guards;
      const grid = document.createElement("div");
      grid.className = "nkl-form-grid";
      grid.append(
        this.makeNumber("Max inline DNA bases", fg.max_inline_dna_bases, 40, 1000, 10, (v) => {
          fg.max_inline_dna_bases = Math.round(v);
        }),
        this.makeNumber("Max thinking chars", fg.max_thinking_chars, 500, 50000, 500, (v) => {
          fg.max_thinking_chars = Math.round(v);
        }),
        this.makeNumber("Max context tokens", fg.max_context_tokens, 2048, 256000, 1024, (v) => {
          fg.max_context_tokens = Math.round(v);
        }),
        this.makeNumber("Max identical errors", fg.max_identical_errors, 1, 10, 1, (v) => {
          fg.max_identical_errors = Math.round(v);
        }),
        this.makeNumber("Chunk stall timeout (s)", fg.chunk_stall_timeout_s ?? 45, 5, 300, 5, (v) => {
          fg.chunk_stall_timeout_s = v;
        }),
      );
      const checks = document.createElement("div");
      checks.className = "nkl-settings-checks";
      checks.append(
        this.makeCheck("Abort on repeated n-gram loops", fg.repeat_ngram_abort, (v) => {
          fg.repeat_ngram_abort = v;
        }),
      );
      this.formEl.append(grid, checks);
      return;
    }

    if (this.activeTab === "sequence_view") {
      const sv = this.draft.sequence_view;
      const curRowMode =
        sv.bases_per_row_mode === "fixed" || sv.bases_per_row_mode === "auto_fit_10"
          ? sv.bases_per_row_mode
          : this.store.getState().basesPerRowMode;
      const grid = document.createElement("div");
      grid.className = "nkl-form-grid";
      grid.append(
        this.makeSelect(
          "Translation mode",
          sv.translation_mode,
          ["off", "cds_only", "1frame", "3frame", "6frame"],
          (v) => {
            sv.translation_mode = v as "off" | "cds_only" | "1frame" | "3frame" | "6frame";
          },
        ),
        this.makeSelect(
          "Row wrap mode",
          curRowMode,
          ["auto_fit_10", "fixed"],
          (v) => {
            const nextMode = v === "fixed" ? "fixed" : "auto_fit_10";
            sv.bases_per_row_mode = nextMode;
            this.store.setBasesPerRowMode(nextMode);
          },
        ),
        this.makeSelect("Fixed bases per row", String(sv.bases_per_row), ["60", "80", "100", "120"], (v) => {
          sv.bases_per_row = Number(v);
        }),
        this.makeSelect(
          "Enzyme label density",
          sv.enzyme_label_density,
          ["compact", "all", "unique_only"],
          (v) => {
            sv.enzyme_label_density = v as "compact" | "all" | "unique_only";
          },
        ),
        this.makeNumber("Font size (px)", sv.font_size_px, 10, 22, 1, (v) => {
          sv.font_size_px = Math.round(v);
        }),
        this.makeNumber("Row gap (px)", sv.row_gap_px, 2, 24, 1, (v) => {
          sv.row_gap_px = Math.round(v);
        }),
      );
      const checks = document.createElement("div");
      checks.className = "nkl-settings-checks";
      checks.append(
        this.makeCheck("Show complement strand (3'←5')", sv.show_complement_strand, (v) => {
          sv.show_complement_strand = v;
        }),
        this.makeCheck("Show features", sv.show_features, (v) => {
          sv.show_features = v;
        }),
        this.makeCheck("Show enzymes", sv.show_enzymes, (v) => {
          sv.show_enzymes = v;
        }),
        this.makeCheck("Show primers", sv.show_primers, (v) => {
          sv.show_primers = v;
        }),
        this.makeCheck("Show bp ruler", sv.show_ruler, (v) => {
          sv.show_ruler = v;
        }),
      );
      this.formEl.append(grid, checks);
      return;
    }

    if (this.activeTab === "primers") {
      const p = this.draft.primers;
      const grid = document.createElement("div");
      grid.className = "nkl-form-grid";
      grid.append(
        this.makeColor("Forward primer color", p.fwd_color, (v) => {
          p.fwd_color = v;
        }),
        this.makeColor("Reverse primer color", p.rev_color, (v) => {
          p.rev_color = v;
        }),
        this.makeColor("Selected primer color", p.selected_color, (v) => {
          p.selected_color = v;
        }),
        this.makeNumber("Arrow width (px)", p.arrow_width_px, 1, 24, 0.5, (v) => {
          p.arrow_width_px = v;
        }),
      );
      const checks = document.createElement("div");
      checks.className = "nkl-settings-checks";
      checks.append(
        this.makeCheck("Show on Circular Map", p.show_on_circular, (v) => {
          p.show_on_circular = v;
        }),
        this.makeCheck("Show on Linear Map", p.show_on_linear, (v) => {
          p.show_on_linear = v;
        }),
        this.makeCheck("Show on Sequence Editor", p.show_on_sequence, (v) => {
          p.show_on_sequence = v;
        }),
        this.makeCheck("Show 5' overhangs / tails", p.show_5prime_tails, (v) => {
          p.show_5prime_tails = v;
        }),
        this.makeCheck("Show primer labels", p.show_labels, (v) => {
          p.show_labels = v;
        }),
      );
      this.formEl.append(grid, checks);
      return;
    }

    if (this.activeTab === "pcr") {
      if (!this.draft.pcr) {
        const cur = this.store.getState().pcrSettings;
        this.draft.pcr = {
          polymerase: cur.polymerase,
          annealing_temp_mode: cur.annealingTempMode,
          annealing_temp_c: cur.annealingTempC ?? null,
          dmso_pct: cur.dmsoPct,
          tm_method: cur.tmMethod,
          salt_correction: cur.saltCorrection,
          na_mm: cur.naMm,
          mg_mm: cur.mgMm,
          dntp_mm: cur.dntpMm,
          primer_conc_nm: cur.primerConcNm,
          cycles: cur.cycles,
          phosphorylate_primers: cur.phosphorylatePrimers,
        };
      }
      const pcr = this.draft.pcr;
      const grid = document.createElement("div");
      grid.className = "nkl-form-grid";
      grid.append(
        this.makeSelect(
          "Polymerase preset",
          pcr.polymerase,
          ["Q5", "Phusion", "Taq", "Platinum_II"],
          (v) => {
            const poly = v as "Q5" | "Phusion" | "Taq" | "Platinum_II";
            pcr.polymerase = poly;
            this.store.setPcrSettings({ polymerase: poly });
          },
        ),
        this.makeSelect(
          "Annealing temp (Ta) mode",
          pcr.annealing_temp_mode,
          ["auto", "manual"],
          (v) => {
            const mode = v === "manual" ? "manual" : "auto";
            pcr.annealing_temp_mode = mode;
            this.store.setPcrSettings({ annealingTempMode: mode });
          },
        ),
        this.makeNumber(
          "Manual Ta (°C)",
          Number(pcr.annealing_temp_c ?? 60),
          40,
          75,
          0.5,
          (v) => {
            pcr.annealing_temp_c = v;
            this.store.setPcrSettings({ annealingTempC: v });
          },
        ),
        this.makeNumber("DMSO (%)", Number(pcr.dmso_pct ?? 0), 0, 10, 0.5, (v) => {
          pcr.dmso_pct = v;
          this.store.setPcrSettings({ dmsoPct: v });
        }),
        this.makeSelect(
          "Tm formula",
          pcr.tm_method,
          ["santalucia1998", "breslauer1986"],
          (v) => {
            const tm = v as "santalucia1998" | "breslauer1986";
            pcr.tm_method = tm;
            this.store.setPcrSettings({ tmMethod: tm });
          },
        ),
        this.makeSelect(
          "Salt correction",
          pcr.salt_correction,
          ["owczarzy2008", "owczarzy2004", "santalucia1998"],
          (v) => {
            const sc = v as "owczarzy2008" | "owczarzy2004" | "santalucia1998";
            pcr.salt_correction = sc;
            this.store.setPcrSettings({ saltCorrection: sc });
          },
        ),
        this.makeNumber("PCR cycles", Number(pcr.cycles ?? 30), 10, 45, 1, (v) => {
          pcr.cycles = Math.round(v);
          this.store.setPcrSettings({ cycles: Math.round(v) });
        }),
      );
      const checks = document.createElement("div");
      checks.className = "nkl-settings-checks";
      checks.append(
        this.makeCheck("5'-Phosphorylate PCR primers", Boolean(pcr.phosphorylate_primers), (v) => {
          pcr.phosphorylate_primers = v;
          this.store.setPcrSettings({ phosphorylatePrimers: v });
        }),
      );
      this.formEl.append(grid, checks);
      return;
    }

    if (this.activeTab === "circular_map") {
      const cm = this.draft.circular_map;
      const grid = document.createElement("div");
      grid.className = "nkl-form-grid";
      grid.append(
        this.makeSelect("Label callout style", cm.label_style, ["leader", "radial"], (v) => {
          cm.label_style = v as "leader" | "radial";
        }),
        this.makeSelect("Feature color mode", cm.color_mode, ["feature_type", "ancestor_origin"], (v) => {
          cm.color_mode = v as "feature_type" | "ancestor_origin";
        }),
        this.makeNumber("Backbone stroke (px)", cm.ring_stroke_px, 1, 10, 0.5, (v) => {
          cm.ring_stroke_px = v;
        }),
        this.makeNumber("Feature arc width (px)", cm.feature_arc_width_px, 4, 28, 1, (v) => {
          cm.feature_arc_width_px = Math.round(v);
        }),
        this.makeNumber("Enzyme tick length (px)", cm.enzyme_tick_px, 4, 30, 1, (v) => {
          cm.enzyme_tick_px = Math.round(v);
        }),
        this.makeNumber("Label font size (px)", cm.label_font_size_px, 8, 18, 0.5, (v) => {
          cm.label_font_size_px = v;
        }),
        this.makeNumber("Max visible labels", cm.max_visible_labels, 4, 120, 2, (v) => {
          cm.max_visible_labels = Math.round(v);
        }),
      );
      const checks = document.createElement("div");
      checks.className = "nkl-settings-checks";
      checks.append(
        this.makeCheck("Show features track", cm.show_features, (v) => {
          cm.show_features = v;
        }),
        this.makeCheck("Show enzyme cut callouts", cm.show_enzymes, (v) => {
          cm.show_enzymes = v;
        }),
        this.makeCheck("Show primers track", cm.show_primers, (v) => {
          cm.show_primers = v;
        }),
        this.makeCheck("Show GC content ring", cm.show_gc_ring, (v) => {
          cm.show_gc_ring = v;
        }),
      );
      this.formEl.append(grid, checks);
      return;
    }

    if (this.activeTab === "linear_map") {
      const lm = this.draft.linear_map;
      const grid = document.createElement("div");
      grid.className = "nkl-form-grid";
      grid.append(
        this.makeNumber("Lane height (px)", lm.lane_height_px, 8, 48, 1, (v) => {
          lm.lane_height_px = Math.round(v);
        }),
        this.makeNumber("Lane gap (px)", lm.lane_gap_px, 2, 24, 1, (v) => {
          lm.lane_gap_px = Math.round(v);
        }),
        this.makeNumber("Ruler vertical offset (px)", lm.ruler_y_px, 20, 120, 2, (v) => {
          lm.ruler_y_px = Math.round(v);
        }),
        this.makeSelect("Feature color mode", lm.color_mode, ["feature_type", "ancestor_origin"], (v) => {
          lm.color_mode = v as "feature_type" | "ancestor_origin";
        }),
      );
      this.formEl.appendChild(grid);
      return;
    }

    if (this.activeTab === "notifications") {
      const n = this.draft.notifications;
      const grid = document.createElement("div");
      grid.className = "nkl-form-grid";
      grid.append(
        this.makeSelect("Toast position", n.position, ["bottom-right", "top-right"], (v) => {
          n.position = v as "bottom-right" | "top-right";
        }),
        this.makeNumber("Info / OK timeout (ms)", n.info_timeout_ms, 500, 30000, 250, (v) => {
          n.info_timeout_ms = Math.round(v);
        }),
        this.makeNumber("Warning timeout (ms)", n.warning_timeout_ms, 500, 60000, 250, (v) => {
          n.warning_timeout_ms = Math.round(v);
        }),
        this.makeNumber("Error timeout (ms)", n.error_timeout_ms, 1000, 120000, 500, (v) => {
          n.error_timeout_ms = Math.round(v);
        }),
        this.makeNumber("Max visible toasts", n.max_visible, 1, 10, 1, (v) => {
          n.max_visible = Math.round(v);
        }),
      );
      const checks = document.createElement("div");
      checks.className = "nkl-settings-checks";
      checks.append(
        this.makeCheck("Auto-dismiss notifications", n.auto_dismiss, (v) => {
          n.auto_dismiss = v;
        }),
        this.makeCheck("Pause auto-dismiss on hover", n.pause_on_hover, (v) => {
          n.pause_on_hover = v;
        }),
      );
      this.formEl.append(grid, checks);
      return;
    }

    if (this.activeTab === "palettes") {
      const pal = this.draft.palettes;
      const grid = document.createElement("div");
      grid.className = "nkl-form-grid";
      grid.append(
        this.makeColor("Surface background", pal.surface_bg, (v) => {
          pal.surface_bg = v;
        }),
        this.makeColor("Panel surface", pal.surface_panel, (v) => {
          pal.surface_panel = v;
        }),
        this.makeColor("Primary text", pal.text_primary, (v) => {
          pal.text_primary = v;
        }),
        this.makeColor("Dark surface background", pal.dark_surface_bg, (v) => {
          pal.dark_surface_bg = v;
        }),
        this.makeColor("Dark panel surface", pal.dark_surface_panel, (v) => {
          pal.dark_surface_panel = v;
        }),
        this.makeColor("Dark primary text", pal.dark_text_primary, (v) => {
          pal.dark_text_primary = v;
        }),
        this.makeColor("Canvas bg (light)", pal.canvas_bg_light, (v) => {
          pal.canvas_bg_light = v;
        }),
        this.makeColor("Canvas bg (dark)", pal.canvas_bg_dark, (v) => {
          pal.canvas_bg_dark = v;
        }),
        this.makeColor("Backbone stroke (light)", pal.backbone_stroke_light, (v) => {
          pal.backbone_stroke_light = v;
        }),
        this.makeColor("Backbone stroke (dark)", pal.backbone_stroke_dark, (v) => {
          pal.backbone_stroke_dark = v;
        }),
        this.makeColor("Selection fill", pal.selection_fill_hex, (v) => {
          pal.selection_fill_hex = v;
        }),
        this.makeColor("Primary accent", pal.accent_primary, (v) => {
          pal.accent_primary = v;
        }),
        this.makeColor("Enzyme callout", pal.enzyme_color, (v) => {
          pal.enzyme_color = v;
        }),
        this.makeColor("Gel band color", pal.gel_band_color, (v) => {
          pal.gel_band_color = v;
        }),
        this.makeColor("Plate QC pass", pal.plate_pass_color, (v) => {
          pal.plate_pass_color = v;
        }),
        this.makeColor("Plate QC warn", pal.plate_warn_color, (v) => {
          pal.plate_warn_color = v;
        }),
        this.makeColor("Plate QC fail", pal.plate_fail_color, (v) => {
          pal.plate_fail_color = v;
        }),
      );

      const ancTitle = document.createElement("h4");
      ancTitle.className = "nkl-settings-subhead";
      ancTitle.textContent = "Ancestor Provenance Palette";
      const ancGrid = document.createElement("div");
      ancGrid.className = "nkl-form-grid";
      const ancPalette = pal.ancestor_palette ?? [];
      for (let i = 0; i < ancPalette.length; i++) {
        ancGrid.appendChild(
          this.makeColor(`Ancestor #${i + 1}`, ancPalette[i]!, (v) => {
            ancPalette[i] = v;
            pal.ancestor_palette = ancPalette;
          }),
        );
      }

      const featTitle = document.createElement("h4");
      featTitle.className = "nkl-settings-subhead";
      featTitle.textContent = "Feature Type Colors";
      const featGrid = document.createElement("div");
      featGrid.className = "nkl-form-grid";
      for (const [ftype, fcolor] of Object.entries(pal.feature_colors)) {
        featGrid.appendChild(
          this.makeColor(ftype, fcolor, (v) => {
            pal.feature_colors[ftype] = v;
          }),
        );
      }

      this.formEl.append(grid, ancTitle, ancGrid, featTitle, featGrid);
      return;
    }

    // keybindings
    const kb = this.draft.keybindings.bindings;
    const kbGrid = document.createElement("div");
    kbGrid.className = "nkl-form-grid";
    for (const [action, shortcut] of Object.entries(kb)) {
      const row = document.createElement("label");
      row.className = "nkl-field";
      const span = document.createElement("span");
      span.textContent = action;
      const input = document.createElement("input");
      input.type = "text";
      input.className = "nkl-input";
      input.value = shortcut;
      input.addEventListener("input", () => {
        kb[action] = input.value;
        this.renderPreview();
      });
      row.append(span, input);
      kbGrid.appendChild(row);
    }
    this.formEl.appendChild(kbGrid);
  }

  destroy(): void {
    this.close();
    if (typeof document !== "undefined") {
      document.removeEventListener("keydown", this.docKeyHandler);
    }
  }
}
