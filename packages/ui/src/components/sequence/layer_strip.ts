// SnapGene-style layer toggle strip, translation mode, bases/row, and quick motif search bar.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { DaemonClient, EnzymeSetSummaryTS } from "../../api/client.ts";
import type { SequenceRecordTS } from "../../generated/schemas.ts";
import type { LayerVisibilityState, TranslationModeId, WorkbenchStore } from "../../state/store.ts";
import {
  normalizeTranslationMode,
  searchSequenceMotif,
  setGlobalEnzymeSets,
  type MotifSearchMatch,
} from "../../viewers/sequence_editor.ts";

type LayerPillKey = "features" | "enzymes" | "primers" | "orfs" | "crispr";

interface LayerPillDef {
  key: LayerPillKey;
  label: string;
  title: string;
  iconSvg: string;
}

const LAYER_PILLS: readonly LayerPillDef[] = [
  {
    key: "features",
    label: "Features",
    title: "Toggle annotated sequence features",
    iconSvg:
      '<svg width="13" height="13" viewBox="0 0 16 16" fill="none" aria-hidden="true"><path d="M2 5h8l4 3-4 3H2V5z" stroke="currentColor" stroke-width="1.5" stroke-linejoin="round"/></svg>',
  },
  {
    key: "enzymes",
    label: "Enzymes",
    title: "Toggle restriction enzyme cut sites",
    iconSvg:
      '<svg width="13" height="13" viewBox="0 0 16 16" fill="none" aria-hidden="true"><circle cx="4.5" cy="4.5" r="2" stroke="currentColor" stroke-width="1.4"/><circle cx="4.5" cy="11.5" r="2" stroke="currentColor" stroke-width="1.4"/><path d="M6.2 5.7L14 12M6.2 10.3L14 4" stroke="currentColor" stroke-width="1.4" stroke-linecap="round"/></svg>',
  },
  {
    key: "primers",
    label: "Primers",
    title: "Toggle oligonucleotide primers",
    iconSvg:
      '<svg width="13" height="13" viewBox="0 0 16 16" fill="none" aria-hidden="true"><path d="M2 9h10l-3-3M2 9l0-4" stroke="currentColor" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round"/></svg>',
  },
  {
    key: "orfs",
    label: "ORFs",
    title: "Toggle open reading frames",
    iconSvg:
      '<svg width="13" height="13" viewBox="0 0 16 16" fill="none" aria-hidden="true"><rect x="2" y="4" width="12" height="8" rx="2" stroke="currentColor" stroke-width="1.4"/><path d="M5 8h6" stroke="currentColor" stroke-width="1.4" stroke-linecap="round"/></svg>',
  },
  {
    key: "crispr",
    label: "CRISPR",
    title: "Toggle CRISPR gRNA / PAM annotations",
    iconSvg:
      '<svg width="13" height="13" viewBox="0 0 16 16" fill="none" aria-hidden="true"><path d="M3 4c3 0 3 8 6 8s3-8 4-8M3 12c3 0 3-8 6-8s3 8 4 8" stroke="currentColor" stroke-width="1.3" stroke-linecap="round"/></svg>',
  },
];

const DEFAULT_ENZYME_PRESETS: ReadonlyArray<readonly [string, string]> = [
  ["standard_cloning", "Standard ~50 (47)"],
  ["unique", "Unique cutters"],
  ["mcs_polylinker", "MCS Polylinker (18)"],
  ["golden_gate_type_iis", "Golden Gate Type IIS (10)"],
  ["blunt_cutters", "Blunt Cutters (12)"],
  ["rare_8_cutters", "8-bp Rare Cutters (10)"],
  ["six_cutters", "All 6-cutters"],
  ["type_iis", "All Type IIS"],
  ["all", "Comprehensive REBASE"],
];

function normalizePresetValue(preset: string, knownSetIds: readonly string[] = []): string {
  const clean = preset.trim();
  const low = clean.toLowerCase();
  if (low === "common_6" || low === "6_cutter" || low === "six_cutters") {
    return "six_cutters";
  }
  if (low === "standard" || low === "standard_cloning") {
    return "standard_cloning";
  }
  if (
    low === "unique" ||
    low === "type_iis" ||
    low === "common" ||
    low === "all" ||
    low === "commercial" ||
    low === "mcs_polylinker" ||
    low === "golden_gate_type_iis" ||
    low === "blunt_cutters" ||
    low === "rare_8_cutters"
  ) {
    return low === "commercial" ? "all" : low;
  }
  const matched = knownSetIds.find((id) => id.toLowerCase() === low);
  if (matched) {
    return matched;
  }
  return "standard_cloning";
}

export class LayerStripBar {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient | null;
  private rootEl: HTMLElement;
  private topologyBtn: HTMLButtonElement;
  private pillButtons: Map<LayerPillKey, HTMLButtonElement>;
  private enzymePresetSelect: HTMLSelectElement;
  private customEnzBtn: HTMLButtonElement;
  private damDcmBtn: HTMLButtonElement;
  private customModalBackdrop: HTMLElement | null;
  private lastSetsKey: string;
  private translationSelect: HTMLSelectElement;
  private basesSelect: HTMLSelectElement;
  private motifInput: HTMLInputElement;
  private motifClearBtn: HTMLButtonElement;
  private motifBadgeEl: HTMLElement;
  private motifMatchIndex: number;
  private cachedRec: SequenceRecordTS | null;
  private cachedQuery: string;
  private cachedMatches: MotifSearchMatch[];
  private unsubscribe: () => void;

  constructor(container: HTMLElement, store: WorkbenchStore, client?: DaemonClient | null) {
    this.container = container;
    this.store = store;
    this.client = client ?? null;
    this.pillButtons = new Map();
    this.motifMatchIndex = 0;
    this.cachedRec = null;
    this.cachedQuery = "";
    this.cachedMatches = [];

    this.container.innerHTML = "";
    this.rootEl = document.createElement("div");
    this.rootEl.className = "nkl-layer-strip";
    this.rootEl.setAttribute("role", "toolbar");
    this.rootEl.setAttribute("aria-label", "Sequence layers and display controls");

    // Layer pills (+ topology pill & enzyme preset select)
    const pillsGroup = document.createElement("div");
    pillsGroup.className = "nkl-layer-group";

    this.topologyBtn = document.createElement("button");
    this.topologyBtn.type = "button";
    this.topologyBtn.className = "nkl-layer-pill nkl-topology-pill";
    this.topologyBtn.dataset.action = "toggle-topology";
    this.topologyBtn.title = "Switch active sequence topology (Circular <-> Linear)";
    this.topologyBtn.textContent = "⟳ Circular";
    this.topologyBtn.addEventListener("click", () => {
      void this.handleToggleTopology();
    });
    pillsGroup.appendChild(this.topologyBtn);

    this.enzymePresetSelect = document.createElement("select");
    this.enzymePresetSelect.className = "nkl-strip-select nkl-strip-select-sm";
    this.enzymePresetSelect.title = "Restriction enzyme filter preset (.txt sets or full REBASE)";
    this.enzymePresetSelect.setAttribute("aria-label", "Enzyme preset");
    this.customModalBackdrop = null;
    this.lastSetsKey = "";
    this.populateEnzymePresetOptions([]);
    this.enzymePresetSelect.addEventListener("change", () => {
      this.store.setEnzymePreset(this.enzymePresetSelect.value);
      if (!this.store.getState().layers.enzymes) {
        this.store.setLayerVisibility({ enzymes: true });
      }
    });

    this.customEnzBtn = document.createElement("button");
    this.customEnzBtn.type = "button";
    this.customEnzBtn.className = "nkl-layer-pill nkl-layer-pill-xs";
    this.customEnzBtn.dataset.action = "custom-enzyme-list";
    this.customEnzBtn.textContent = "+ .txt";
    this.customEnzBtn.title = "Paste or upload custom restriction enzyme .txt list";
    this.customEnzBtn.addEventListener("click", () => {
      this.store.setCustomEnzymeModalOpen(true);
    });

    this.damDcmBtn = document.createElement("button");
    this.damDcmBtn.type = "button";
    this.damDcmBtn.className = "nkl-layer-pill nkl-layer-pill-xs";
    this.damDcmBtn.dataset.action = "toggle-dam-dcm";
    this.damDcmBtn.textContent = "dam+";
    this.damDcmBtn.title = "Toggle E. coli Dam/Dcm methylation sensitivity (dam+ vs dam-/dcm- host)";
    this.damDcmBtn.addEventListener("click", () => {
      const cur = this.store.getState().damDcmHostMode;
      this.store.setDamDcmHostMode(cur === "dam_plus" ? "dam_minus" : "dam_plus");
    });

    for (const def of LAYER_PILLS) {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "nkl-layer-pill";
      btn.dataset.layer = def.key;
      btn.title = def.title;
      btn.innerHTML = `${def.iconSvg}<span>${def.label}</span>`;
      btn.addEventListener("click", () => {
        const cur = this.store.getState().layers[def.key];
        const partial: Partial<LayerVisibilityState> = { [def.key]: !cur };
        this.store.setLayerVisibility(partial);
      });
      this.pillButtons.set(def.key, btn);
      pillsGroup.appendChild(btn);
      if (def.key === "enzymes") {
        pillsGroup.append(this.enzymePresetSelect, this.damDcmBtn, this.customEnzBtn);
      }
    }

    // Translations & Bases/Row selectors
    const viewGroup = document.createElement("div");
    viewGroup.className = "nkl-layer-group";

    const txLabel = document.createElement("label");
    txLabel.className = "nkl-strip-field";
    const txSpan = document.createElement("span");
    txSpan.className = "nkl-strip-label";
    txSpan.textContent = "AA";
    this.translationSelect = document.createElement("select");
    this.translationSelect.className = "nkl-strip-select";
    this.translationSelect.title = "Amino acid translation track mode";
    this.translationSelect.setAttribute("aria-label", "Translation mode");
    for (const [val, label] of [
      ["off", "Off"],
      ["cds_only", "CDS only"],
      ["1frame", "1-frame (+1)"],
      ["3frame", "3-frame"],
      ["6frame", "6-frame"],
    ]) {
      const opt = document.createElement("option");
      opt.value = val;
      opt.textContent = label;
      this.translationSelect.appendChild(opt);
    }
    this.translationSelect.addEventListener("change", () => {
      const nextMode = this.translationSelect.value as TranslationModeId;
      this.store.setTranslationMode(nextMode);
      if (nextMode !== "off" && !this.store.getState().layers.translations) {
        this.store.setLayerVisibility({ translations: true });
      }
    });
    txLabel.append(txSpan, this.translationSelect);

    const basesLabel = document.createElement("label");
    basesLabel.className = "nkl-strip-field";
    const basesSpan = document.createElement("span");
    basesSpan.className = "nkl-strip-label";
    basesSpan.textContent = "Row";
    this.basesSelect = document.createElement("select");
    this.basesSelect.className = "nkl-strip-select nkl-strip-select-sm";
    this.basesSelect.title = "Bases per sequence row";
    this.basesSelect.setAttribute("aria-label", "Bases per row");
    const autoFitOpt = document.createElement("option");
    autoFitOpt.value = "auto_fit_10";
    autoFitOpt.textContent = "Auto Fit (10 bp)";
    this.basesSelect.appendChild(autoFitOpt);
    for (const bpCount of [60, 80, 100, 120] as const) {
      const opt = document.createElement("option");
      opt.value = String(bpCount);
      opt.textContent = `${bpCount} bp`;
      this.basesSelect.appendChild(opt);
    }
    this.basesSelect.addEventListener("change", () => {
      if (this.basesSelect.value === "auto_fit_10") {
        this.store.setBasesPerRowMode("auto_fit_10");
        return;
      }
      const parsed = Number(this.basesSelect.value);
      if (parsed === 60 || parsed === 80 || parsed === 100 || parsed === 120) {
        this.store.setBasesPerRow(parsed, { mode: "fixed" });
      }
    });
    basesLabel.append(basesSpan, this.basesSelect);
    viewGroup.append(txLabel, basesLabel);

    // Quick Motif Search + match badge
    const motifGroup = document.createElement("div");
    motifGroup.className = "nkl-layer-group nkl-motif-group";

    this.motifInput = document.createElement("input");
    this.motifInput.type = "search";
    this.motifInput.className = "nkl-motif-input";
    this.motifInput.placeholder = "Find motif (e.g. GAATTC / NGG)...";
    this.motifInput.setAttribute("aria-label", "Quick motif search");
    this.motifInput.addEventListener("input", () => {
      this.motifMatchIndex = 0;
      this.store.setMotifQuery(this.motifInput.value);
    });
    this.motifInput.addEventListener("keydown", (ev) => {
      if (ev.key === "Enter" && this.cachedMatches.length > 0) {
        ev.preventDefault();
        const step = ev.shiftKey ? -1 : 1;
        this.motifMatchIndex =
          (this.motifMatchIndex + step + this.cachedMatches.length) % this.cachedMatches.length;
        const m = this.cachedMatches[this.motifMatchIndex];
        this.store.setSelection([m.start, m.end], { recordSnapshot: true });
        this.syncMotifBadge();
      } else if (ev.key === "Escape" && this.motifInput.value) {
        ev.preventDefault();
        this.store.setMotifQuery("");
      }
    });

    this.motifBadgeEl = document.createElement("span");
    this.motifBadgeEl.className = "nkl-motif-badge";
    this.motifBadgeEl.title = "Motif matches across both strands (Enter to jump)";
    this.motifBadgeEl.textContent = "";

    this.motifClearBtn = document.createElement("button");
    this.motifClearBtn.type = "button";
    this.motifClearBtn.className = "nkl-btn nkl-btn-sm nkl-motif-clear";
    this.motifClearBtn.textContent = "×";
    this.motifClearBtn.title = "Clear motif search";
    this.motifClearBtn.style.display = "none";
    this.motifClearBtn.addEventListener("click", () => {
      this.store.setMotifQuery("");
      this.motifInput.focus();
    });

    motifGroup.append(this.motifInput, this.motifBadgeEl, this.motifClearBtn);

    this.rootEl.append(pillsGroup, viewGroup, motifGroup);
    this.container.appendChild(this.rootEl);

    this.syncFromStore();
    this.unsubscribe = this.store.subscribe(() => this.syncFromStore());
  }

  private getMotifMatches(rec: SequenceRecordTS | null, query: string): MotifSearchMatch[] {
    const trimmed = query.trim();
    if (!rec || !trimmed) {
      this.cachedRec = rec;
      this.cachedQuery = "";
      this.cachedMatches = [];
      return this.cachedMatches;
    }
    if (this.cachedRec === rec && this.cachedQuery === trimmed) {
      return this.cachedMatches;
    }
    this.cachedRec = rec;
    this.cachedQuery = trimmed;
    const fullSeq = Array.isArray(rec.current.seq) ? rec.current.seq.join("") : "";
    this.cachedMatches = searchSequenceMotif(
      fullSeq,
      trimmed,
      rec.topology === "circular",
    );
    return this.cachedMatches;
  }

  private syncMotifBadge(): void {
    const query = this.store.getState().motifQuery.trim();
    if (!query) {
      this.motifBadgeEl.textContent = "";
      this.motifBadgeEl.classList.remove("has-matches", "no-matches");
      this.motifClearBtn.style.display = "none";
      return;
    }
    this.motifClearBtn.style.display = "inline-flex";
    const count = this.cachedMatches.length;
    if (count === 0) {
      this.motifBadgeEl.textContent = "0 hits";
      this.motifBadgeEl.classList.remove("has-matches");
      this.motifBadgeEl.classList.add("no-matches");
    } else {
      const idx = (this.motifMatchIndex % count) + 1;
      this.motifBadgeEl.textContent = `${idx}/${count}`;
      this.motifBadgeEl.classList.add("has-matches");
      this.motifBadgeEl.classList.remove("no-matches");
    }
  }

  private populateEnzymePresetOptions(sets: readonly EnzymeSetSummaryTS[]): void {
    const key = sets.map((s) => `${s.id}:${s.count ?? ""}`).join("|");
    if (key === this.lastSetsKey && this.enzymePresetSelect.options.length > 0) {
      return;
    }
    this.lastSetsKey = key;
    if (sets.length > 0) {
      setGlobalEnzymeSets(sets);
    }
    this.enzymePresetSelect.innerHTML = "";
    const seen = new Set<string>();
    for (const [val, label] of DEFAULT_ENZYME_PRESETS) {
      seen.add(val);
      const opt = document.createElement("option");
      opt.value = val;
      opt.textContent = label;
      this.enzymePresetSelect.appendChild(opt);
    }
    for (const s of sets) {
      if (seen.has(s.id)) {
        const existingOpt = this.enzymePresetSelect.querySelector(
          `option[value="${s.id}"]`,
        ) as HTMLOptionElement | null;
        if (existingOpt && s.label) {
          existingOpt.textContent = s.label;
        }
        continue;
      }
      seen.add(s.id);
      const opt = document.createElement("option");
      opt.value = s.id;
      opt.textContent = s.label || `${s.id} (${s.count ?? "?"})`;
      this.enzymePresetSelect.appendChild(opt);
    }
  }

  private renderCustomEnzymeModal(open: boolean): void {
    if (!open || typeof document === "undefined") {
      if (this.customModalBackdrop) {
        this.customModalBackdrop.remove();
        this.customModalBackdrop = null;
      }
      return;
    }
    if (this.customModalBackdrop) {
      return;
    }
    const backdrop = document.createElement("div");
    backdrop.className = "nkl-modal-backdrop";
    backdrop.dataset.testid = "custom-enzyme-modal";
    backdrop.addEventListener("click", (ev) => {
      if (ev.target === backdrop) {
        this.store.setCustomEnzymeModalOpen(false);
      }
    });

    const card = document.createElement("div");
    card.className = "nkl-modal-card nkl-modal-card-sm";
    card.innerHTML =
      `<div class="nkl-modal-head"><h3>Custom Enzyme List (.txt)</h3>` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-role="close">×</button></div>` +
      `<div class="nkl-modal-body">` +
      `<div class="nkl-form-grid">` +
      `<label class="nkl-field"><span>List Name</span><input type="text" class="nkl-input" data-field="name" placeholder="lab_bench_set" /></label>` +
      `<label class="nkl-field"><span>Upload .txt File (optional)</span><input type="file" class="nkl-input" accept=".txt,text/plain" data-field="file" /></label>` +
      `<label class="nkl-field"><span>Enzyme Names (one per line or comma-separated)</span>` +
      `<textarea class="nkl-textarea" rows="6" data-field="text" placeholder="EcoRI&#10;BamHI&#10;HindIII&#10;XhoI&#10;NdeI"></textarea></label>` +
      `</div>` +
      `<div class="nkl-dialog-error" data-role="error" hidden></div>` +
      `</div>` +
      `<div class="nkl-modal-footer">` +
      `<button type="button" class="nkl-btn" data-role="cancel">Cancel</button>` +
      `<button type="button" class="nkl-btn nkl-btn-primary" data-role="save">Save & Activate</button>` +
      `</div>`;

    const nameIn = card.querySelector('[data-field="name"]') as HTMLInputElement;
    const fileIn = card.querySelector('[data-field="file"]') as HTMLInputElement;
    const textIn = card.querySelector('[data-field="text"]') as HTMLTextAreaElement;
    const errEl = card.querySelector('[data-role="error"]') as HTMLElement;
    const saveBtn = card.querySelector('[data-role="save"]') as HTMLButtonElement;

    fileIn.addEventListener("change", () => {
      const f = fileIn.files?.[0];
      if (!f) return;
      if (!nameIn.value.trim()) {
        nameIn.value = f.name.replace(/\.txt$/i, "");
      }
      void f.text().then((txt) => {
        textIn.value = txt;
      });
    });

    card.querySelector('[data-role="close"]')?.addEventListener("click", () => {
      this.store.setCustomEnzymeModalOpen(false);
    });
    card.querySelector('[data-role="cancel"]')?.addEventListener("click", () => {
      this.store.setCustomEnzymeModalOpen(false);
    });
    saveBtn.addEventListener("click", async () => {
      const rawName = nameIn.value.trim();
      const rawText = textIn.value;
      if (!rawName || !rawText.trim()) {
        errEl.textContent = "Provide both a list name and at least one enzyme name.";
        errEl.hidden = false;
        return;
      }
      if (!this.client || !this.client.hasToken()) {
        errEl.textContent = "Daemon connection with bearer token required to save custom .txt sets.";
        errEl.hidden = false;
        return;
      }
      saveBtn.disabled = true;
      try {
        const res = await this.client.saveCustomEnzymeSet({ name: rawName, text: rawText });
        if (Array.isArray(res.sets)) {
          setGlobalEnzymeSets(res.sets);
          this.store.setEnzymeSets(res.sets);
        }
        if (res.set?.id) {
          this.store.setEnzymePreset(res.set.id);
          this.store.setLayerVisibility({ enzymes: true });
        }
        const warnUnknown = res.unknown_tokens?.length
          ? ` (ignored unknown: ${res.unknown_tokens.join(", ")})`
          : "";
        this.store.pushToast(`Saved enzyme set '${res.set?.id ?? rawName}'${warnUnknown}`, "ok");
        this.store.setCustomEnzymeModalOpen(false);
      } catch (err) {
        errEl.textContent = err instanceof Error ? err.message : String(err);
        errEl.hidden = false;
      } finally {
        saveBtn.disabled = false;
      }
    });

    backdrop.appendChild(card);
    document.body.appendChild(backdrop);
    this.customModalBackdrop = backdrop;
  }

  private syncFromStore(): void {
    const state = this.store.getState();
    for (const [key, btn] of this.pillButtons) {
      const active = Boolean(state.layers[key]);
      btn.classList.toggle("active", active);
      btn.setAttribute("aria-pressed", active ? "true" : "false");
    }

    this.populateEnzymePresetOptions(state.enzymeSets);
    const presetVal = normalizePresetValue(
      state.enzymePreset,
      state.enzymeSets.map((s) => s.id),
    );
    if (this.enzymePresetSelect.value !== presetVal) {
      this.enzymePresetSelect.value = presetVal;
    }
    this.enzymePresetSelect.disabled = !state.layers.enzymes;
    const isDamMinus = state.damDcmHostMode === "dam_minus";
    this.damDcmBtn.textContent = isDamMinus ? "dam-" : "dam+";
    this.damDcmBtn.classList.toggle("active", isDamMinus);
    this.damDcmBtn.setAttribute("aria-pressed", isDamMinus ? "true" : "false");
    this.renderCustomEnzymeModal(state.customEnzymeModalOpen);

    const txVal = state.layers.translations ? normalizeTranslationMode(state.translationMode) : "off";
    if (this.translationSelect.value !== txVal) {
      this.translationSelect.value = txVal;
    }

    const autoOpt = this.basesSelect.querySelector('option[value="auto_fit_10"]') as HTMLOptionElement | null;
    if (autoOpt) {
      autoOpt.textContent = `Auto Fit (${state.autoFitBasesPerRow} bp)`;
    }
    const basesVal =
      state.basesPerRowMode === "auto_fit_10" ? "auto_fit_10" : String(state.basesPerRow);
    if (this.basesSelect.value !== basesVal) {
      this.basesSelect.value = basesVal;
    }

    if (this.motifInput.value !== state.motifQuery) {
      this.motifInput.value = state.motifQuery;
    }

    const activeRec = this.store.getActiveConstruct();
    if (activeRec) {
      const isCirc = activeRec.topology === "circular";
      this.topologyBtn.disabled = false;
      this.topologyBtn.textContent = isCirc ? "⟳ Circular" : "━ Linear";
      this.topologyBtn.classList.toggle("active", isCirc);
      this.topologyBtn.classList.toggle("is-linear", !isCirc);
      this.topologyBtn.setAttribute("aria-pressed", isCirc ? "true" : "false");
    } else {
      this.topologyBtn.disabled = true;
      this.topologyBtn.textContent = "— Topology";
      this.topologyBtn.classList.remove("active", "is-linear");
      this.topologyBtn.setAttribute("aria-pressed", "false");
    }

    this.getMotifMatches(activeRec, state.motifQuery);
    this.syncMotifBadge();
  }

  private async handleToggleTopology(): Promise<void> {
    const rec = this.store.getActiveConstruct();
    if (!rec) {
      return;
    }
    const nextTopo: "circular" | "linear" = rec.topology === "circular" ? "linear" : "circular";
    this.store.setConstructTopology(rec.id, nextTopo);
    this.store.pushToast(
      `Topology switched to ${nextTopo} (${rec.name || rec.id})`,
      "info",
    );
    if (this.client) {
      try {
        const res = await this.client.invokeTool("seq_edit", {
          record: rec,
          operation: "set_topology",
          topology: nextTopo,
        });
        const updated = res.output?.record as SequenceRecordTS | undefined;
        if (updated && updated.id) {
          this.store.updateConstruct(updated);
        }
      } catch {
        // Optimistic store state stays intact if offline
      }
    }
  }

  destroy(): void {
    this.unsubscribe();
    this.container.innerHTML = "";
  }
}
