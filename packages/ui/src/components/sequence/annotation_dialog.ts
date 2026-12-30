// Feature creation/editing and Primer binding/design modal dialog with live salt-adjusted Tm estimate.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { DaemonClient } from "../../api/client.ts";
import type {
  FeatureTS,
  HistoryNodeTS,
  PrimerTS,
  SequenceRecordTS,
} from "../../generated/schemas.ts";
import type { AnnotationDialogState, WorkbenchStore } from "../../state/store.ts";
import {
  extractRecordSlice,
  reverseComplementSeq,
} from "../../viewers/sequence_editor.ts";

const FEATURE_TYPES: readonly string[] = [
  "CDS",
  "promoter",
  "terminator",
  "rep_origin",
  "rbs",
  "regulatory",
  "primer_bind",
  "protein_bind",
  "gene",
  "misc_feature",
];

const DEFAULT_TYPE_COLORS: Record<string, string> = {
  CDS: "#2563EB",
  promoter: "#059669",
  terminator: "#DC2626",
  rep_origin: "#D97706",
  rbs: "#0D9488",
  regulatory: "#10B981",
  primer_bind: "#7C3AED",
  protein_bind: "#9333EA",
  gene: "#1D4ED8",
  misc_feature: "#64748B",
};

function cleanDna(seq: string): string {
  return seq.toUpperCase().replace(/[^ACGT]/g, "");
}

/** Simple salt-adjusted DNA oligonucleotide melting temperature estimate (°C). */
export function estimatePrimerTm(oligoSeq: string, naMm = 50): number | null {
  const dna = cleanDna(oligoSeq);
  if (dna.length < 4) {
    return null;
  }
  let a = 0;
  let t = 0;
  let g = 0;
  let c = 0;
  for (let i = 0; i < dna.length; i++) {
    const ch = dna[i];
    if (ch === "A") a++;
    else if (ch === "T") t++;
    else if (ch === "G") g++;
    else if (ch === "C") c++;
  }
  const n = a + t + g + c;
  if (n < 4) {
    return null;
  }
  if (n < 14) {
    return Math.round((2 * (a + t) + 4 * (g + c)) * 10) / 10;
  }
  const saltM = Math.max(1e-4, naMm / 1000);
  const tm = 81.5 + 16.6 * Math.log10(saltM) + 41 * ((g + c) / n) - 500 / n;
  return Math.round(tm * 10) / 10;
}

function computeGcPercent(seq: string): number {
  const dna = cleanDna(seq);
  if (dna.length === 0) {
    return 0;
  }
  let gc = 0;
  for (let i = 0; i < dna.length; i++) {
    if (dna[i] === "G" || dna[i] === "C") {
      gc++;
    }
  }
  return Math.round((gc / dna.length) * 1000) / 10;
}

export class AnnotationDialog {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private backdropEl: HTMLElement;
  private dialogEl: HTMLElement;
  private lastOpenKey: string;
  private currentMode: "feature" | "primer";
  private unsubscribe: () => void;
  private onKeyDown: (ev: KeyboardEvent) => void;

  constructor(container: HTMLElement, store: WorkbenchStore, client: DaemonClient) {
    this.container = container;
    this.store = store;
    this.client = client;
    this.lastOpenKey = "";
    this.currentMode = "feature";

    this.backdropEl = document.createElement("div");
    this.backdropEl.className = "nkl-ann-backdrop";
    this.backdropEl.style.display = "none";
    this.backdropEl.addEventListener("mousedown", (ev) => {
      if (ev.target === this.backdropEl) {
        this.store.closeAnnotationDialog();
      }
    });

    this.dialogEl = document.createElement("div");
    this.dialogEl.className = "nkl-ann-dialog";
    this.dialogEl.setAttribute("role", "dialog");
    this.dialogEl.setAttribute("aria-modal", "true");
    this.backdropEl.appendChild(this.dialogEl);
    this.container.appendChild(this.backdropEl);

    this.onKeyDown = (ev: KeyboardEvent) => {
      if (ev.key === "Escape" && this.store.getState().annotationDialog.open) {
        this.store.closeAnnotationDialog();
      }
    };
    if (typeof document !== "undefined") {
      document.addEventListener("keydown", this.onKeyDown);
    }

    this.render();
    this.unsubscribe = this.store.subscribe(() => this.render());
  }

  private render(): void {
    const state = this.store.getState();
    const dlg = state.annotationDialog;
    if (!dlg.open) {
      if (this.backdropEl.style.display !== "none") {
        this.backdropEl.style.display = "none";
        this.lastOpenKey = "";
      }
      return;
    }

    const rec = this.store.getActiveConstruct();
    if (!rec) {
      this.backdropEl.style.display = "none";
      return;
    }

    const openKey = `${rec.id}:${dlg.mode}:${dlg.initialStart}:${dlg.initialEnd}:${dlg.strand}:${dlg.featureId ?? ""}:${dlg.label}:${dlg.featureType}:${dlg.primerName}`;
    if (openKey === this.lastOpenKey && this.backdropEl.style.display === "flex") {
      return;
    }
    this.lastOpenKey = openKey;
    this.currentMode = dlg.mode;
    this.buildForm(rec, dlg);
    this.backdropEl.style.display = "flex";
  }

  private buildForm(rec: SequenceRecordTS, dlg: AnnotationDialogState): void {
    const len = Math.max(1, rec.current.length);
    const isEditingFeature = Boolean(dlg.featureId);
    const existingFeat = isEditingFeature
      ? rec.current.features.find((f) => f.id === dlg.featureId) ?? null
      : null;

    this.dialogEl.innerHTML = "";

    const header = document.createElement("div");
    header.className = "nkl-ann-header";
    const titleEl = document.createElement("h3");
    titleEl.className = "nkl-ann-title";
    titleEl.textContent = isEditingFeature
      ? `Edit Feature (${existingFeat?.label || dlg.featureId})`
      : this.currentMode === "primer"
        ? "Bind / Add Oligonucleotide Primer"
        : "Annotate Sequence Feature";
    const closeBtn = document.createElement("button");
    closeBtn.type = "button";
    closeBtn.className = "nkl-btn nkl-btn-sm";
    closeBtn.textContent = "×";
    closeBtn.setAttribute("aria-label", "Close annotation dialog");
    closeBtn.addEventListener("click", () => this.store.closeAnnotationDialog());
    header.append(titleEl, closeBtn);

    // Mode tabs (for new annotations)
    const modeBar = document.createElement("div");
    modeBar.className = "nkl-ann-tabs";
    const featTab = document.createElement("button");
    featTab.type = "button";
    featTab.className = `nkl-ann-tab ${this.currentMode === "feature" ? "active" : ""}`;
    featTab.textContent = "Feature";
    featTab.addEventListener("click", () => {
      if (this.currentMode !== "feature") {
        this.currentMode = "feature";
        this.buildForm(rec, { ...dlg, mode: "feature" });
      }
    });
    const primerTab = document.createElement("button");
    primerTab.type = "button";
    primerTab.className = `nkl-ann-tab ${this.currentMode === "primer" ? "active" : ""}`;
    primerTab.textContent = "Primer";
    primerTab.disabled = isEditingFeature;
    primerTab.addEventListener("click", () => {
      if (this.currentMode !== "primer" && !isEditingFeature) {
        this.currentMode = "primer";
        this.buildForm(rec, { ...dlg, mode: "primer" });
      }
    });
    modeBar.append(featTab, primerTab);

    const form = document.createElement("form");
    form.className = "nkl-ann-form";

    // Common coordinate + strand row
    const coordGrid = document.createElement("div");
    coordGrid.className = "nkl-ann-grid-3";

    const startInput = document.createElement("input");
    startInput.type = "number";
    startInput.min = "0";
    startInput.max = String(Math.max(0, len - 1));
    startInput.value = String(Math.max(0, Math.min(len - 1, dlg.initialStart)));
    startInput.className = "nkl-ann-input";

    const endInput = document.createElement("input");
    endInput.type = "number";
    endInput.min = "1";
    endInput.max = String(len);
    endInput.value = String(Math.max(1, Math.min(len, dlg.initialEnd)));
    endInput.className = "nkl-ann-input";

    const strandSelect = document.createElement("select");
    strandSelect.className = "nkl-ann-input";
    for (const [val, text] of [
      ["1", "+1 (Forward)"],
      ["-1", "-1 (Reverse)"],
    ]) {
      const opt = document.createElement("option");
      opt.value = val;
      opt.textContent = text;
      strandSelect.appendChild(opt);
    }
    strandSelect.value = String(dlg.strand);

    coordGrid.append(
      this.wrapField("Start (0-based bp)", startInput),
      this.wrapField("End (exclusive bp)", endInput),
      this.wrapField("Strand", strandSelect),
    );
    form.appendChild(coordGrid);

    const errorEl = document.createElement("div");
    errorEl.className = "nkl-ann-error";
    errorEl.style.display = "none";

    // Mode-specific fields
    let labelInput: HTMLInputElement | null = null;
    let typeSelect: HTMLSelectElement | null = null;
    let colorInput: HTMLInputElement | null = null;
    let primerNameInput: HTMLInputElement | null = null;
    let tailInput: HTMLInputElement | null = null;
    let bindSeqInput: HTMLTextAreaElement | null = null;
    let tmPreviewEl: HTMLElement | null = null;

    if (this.currentMode === "feature") {
      const row = document.createElement("div");
      row.className = "nkl-ann-grid-2";

      labelInput = document.createElement("input");
      labelInput.type = "text";
      labelInput.className = "nkl-ann-input";
      labelInput.placeholder = "e.g. sfGFP, bla (AmpR), pTac";
      labelInput.value = dlg.label || existingFeat?.label || "";

      typeSelect = document.createElement("select");
      typeSelect.className = "nkl-ann-input";
      const allTypes = new Set(FEATURE_TYPES);
      if (dlg.featureType) allTypes.add(dlg.featureType);
      if (existingFeat?.type) allTypes.add(existingFeat.type);
      for (const ft of allTypes) {
        const opt = document.createElement("option");
        opt.value = ft;
        opt.textContent = ft;
        typeSelect.appendChild(opt);
      }
      typeSelect.value = dlg.featureType || existingFeat?.type || "misc_feature";

      colorInput = document.createElement("input");
      colorInput.type = "color";
      colorInput.className = "nkl-ann-color";
      colorInput.value =
        existingFeat?.color ||
        DEFAULT_TYPE_COLORS[typeSelect.value] ||
        "#64748B";
      typeSelect.addEventListener("change", () => {
        if (colorInput && typeSelect) {
          colorInput.value = DEFAULT_TYPE_COLORS[typeSelect.value] || "#64748B";
        }
      });

      row.append(
        this.wrapField("Feature Label", labelInput),
        this.wrapField("Feature Type", typeSelect),
      );
      form.append(row, this.wrapField("Color", colorInput));
    } else {
      primerNameInput = document.createElement("input");
      primerNameInput.type = "text";
      primerNameInput.className = "nkl-ann-input";
      primerNameInput.placeholder = "e.g. oMB_01_fwd";
      primerNameInput.value =
        dlg.primerName || `primer_${Number(startInput.value) + 1}_${strandSelect.value === "-1" ? "rev" : "fwd"}`;

      tailInput = document.createElement("input");
      tailInput.type = "text";
      tailInput.className = "nkl-ann-input nkl-mono-input";
      tailInput.placeholder = "Optional 5' overhang tail (e.g. GCGAATTC)";
      tailInput.value = "";

      bindSeqInput = document.createElement("textarea");
      bindSeqInput.rows = 2;
      bindSeqInput.className = "nkl-ann-input nkl-mono-input";
      bindSeqInput.setAttribute("spellcheck", "false");

      const syncBindingSeq = (): void => {
        if (!bindSeqInput) return;
        const s = Math.max(0, Math.min(len - 1, Number(startInput.value) || 0));
        const e = Math.max(1, Math.min(len, Number(endInput.value) || len));
        const rawSlice =
          rec.topology === "circular" && s > e
            ? extractRecordSlice(rec, s, len) + extractRecordSlice(rec, 0, e)
            : extractRecordSlice(rec, s, e);
        bindSeqInput.value = strandSelect.value === "-1" ? reverseComplementSeq(rawSlice) : rawSlice;
      };
      syncBindingSeq();

      tmPreviewEl = document.createElement("div");
      tmPreviewEl.className = "nkl-ann-tm-preview";

      const updateTmPreview = (): void => {
        if (!tmPreviewEl || !bindSeqInput || !tailInput) return;
        const bindSeq = cleanDna(bindSeqInput.value);
        const tailSeq = cleanDna(tailInput.value);
        const fullSeq = `${tailSeq}${bindSeq}`;
        const bindTm = estimatePrimerTm(bindSeq);
        const fullTm = estimatePrimerTm(fullSeq);
        const gc = computeGcPercent(bindSeq);
        const tmStr = bindTm !== null ? `${bindTm.toFixed(1)}°C` : "—";
        const fullTmStr =
          tailSeq.length > 0 && fullTm !== null ? ` (full ${fullTm.toFixed(1)}°C)` : "";
        tmPreviewEl.textContent = `Oligo: ${fullSeq.length} nt (${bindSeq.length} bind + ${tailSeq.length} 5' tail) · GC ${gc.toFixed(1)}% · Salt Tm (50 mM Na+): ${tmStr}${fullTmStr}`;
      };
      updateTmPreview();

      startInput.addEventListener("input", () => {
        syncBindingSeq();
        updateTmPreview();
      });
      endInput.addEventListener("input", () => {
        syncBindingSeq();
        updateTmPreview();
      });
      strandSelect.addEventListener("change", () => {
        syncBindingSeq();
        updateTmPreview();
      });
      tailInput.addEventListener("input", updateTmPreview);
      bindSeqInput.addEventListener("input", updateTmPreview);

      form.append(
        this.wrapField("Primer Name", primerNameInput),
        this.wrapField("5' Overhang Tail (optional)", tailInput),
        this.wrapField("3' Template-Binding Sequence (5'→3')", bindSeqInput),
        tmPreviewEl,
      );
    }

    form.appendChild(errorEl);

    const footer = document.createElement("div");
    footer.className = "nkl-ann-footer";
    const cancelBtn = document.createElement("button");
    cancelBtn.type = "button";
    cancelBtn.className = "nkl-btn";
    cancelBtn.textContent = "Cancel";
    cancelBtn.addEventListener("click", () => this.store.closeAnnotationDialog());

    const saveBtn = document.createElement("button");
    saveBtn.type = "submit";
    saveBtn.className = "nkl-btn nkl-btn-primary";
    saveBtn.textContent = isEditingFeature
      ? "Save Feature"
      : this.currentMode === "primer"
        ? "Add Primer"
        : "Add Feature";

    footer.append(cancelBtn, saveBtn);
    form.appendChild(footer);

    form.addEventListener("submit", (ev) => {
      ev.preventDefault();
      const s = Math.floor(Number(startInput.value));
      const e = Math.floor(Number(endInput.value));
      const strand: 1 | -1 = strandSelect.value === "-1" ? -1 : 1;

      if (!Number.isFinite(s) || !Number.isFinite(e) || s < 0 || s >= len || e < 1 || e > len) {
        errorEl.textContent = `Coordinates must lie within 0..${len}.`;
        errorEl.style.display = "block";
        return;
      }
      if (rec.topology === "linear" && s >= e) {
        errorEl.textContent = "Linear construct coordinates require Start < End.";
        errorEl.style.display = "block";
        return;
      }

      if (this.currentMode === "feature") {
        const label = (labelInput?.value ?? "").trim() || `${typeSelect?.value || "feature"}_${s + 1}`;
        const fType = (typeSelect?.value ?? "misc_feature").trim() || "misc_feature";
        const color = colorInput?.value || DEFAULT_TYPE_COLORS[fType] || "#64748B";
        saveBtn.disabled = true;
        void this.commitFeature(rec, {
          featureId: dlg.featureId,
          start: s,
          end: e,
          strand,
          label,
          featureType: fType,
          color,
          existingFeat,
        }).finally(() => {
          saveBtn.disabled = false;
        });
      } else {
        const pName = (primerNameInput?.value ?? "").trim() || `primer_${s + 1}`;
        const tailSeq = cleanDna(tailInput?.value ?? "");
        const bindSeq = cleanDna(bindSeqInput?.value ?? "");
        const fullSeq = `${tailSeq}${bindSeq}`;
        if (bindSeq.length < 8) {
          errorEl.textContent = "Primer binding sequence must be at least 8 nt.";
          errorEl.style.display = "block";
          return;
        }
        const tm = estimatePrimerTm(bindSeq);
        saveBtn.disabled = true;
        void this.commitPrimer(rec, {
          name: pName,
          sequence: fullSeq,
          start: s,
          end: e,
          strand,
          tailLen: tailSeq.length,
          tm,
        }).finally(() => {
          saveBtn.disabled = false;
        });
      }
    });

    this.dialogEl.append(header, modeBar, form);
  }

  private wrapField(label: string, control: HTMLElement): HTMLElement {
    const wrap = document.createElement("label");
    wrap.className = "nkl-ann-field";
    const span = document.createElement("span");
    span.className = "nkl-ann-label";
    span.textContent = label;
    wrap.append(span, control);
    return wrap;
  }

  private async commitFeature(
    rec: SequenceRecordTS,
    params: {
      featureId: string | null;
      start: number;
      end: number;
      strand: 1 | -1;
      label: string;
      featureType: string;
      color: string;
      existingFeat: FeatureTS | null;
    },
  ): Promise<void> {
    const isEdit = Boolean(params.featureId);
    const toolIds = new Set(this.store.getState().tools.map((t) => t.id));
    let updated: SequenceRecordTS | null = null;

    try {
      if (toolIds.has("feature_edit") && !toolIds.has("seq_edit")) {
        const res = await this.client.invokeTool("feature_edit", {
          record: rec,
          action: isEdit ? "update" : "add",
          feature_id: params.featureId,
          start: params.start,
          end: params.end,
          strand: params.strand,
          label: params.label,
          type: params.featureType,
          color: params.color,
        });
        updated = (res.output?.record as SequenceRecordTS | undefined) ?? null;
      } else if (toolIds.has("annotate") && !toolIds.has("seq_edit")) {
        const res = await this.client.invokeTool("annotate", {
          record: rec,
          feature_id: params.featureId,
          start: params.start,
          end: params.end,
          strand: params.strand,
          label: params.label,
          feature_type: params.featureType,
          color: params.color,
        });
        updated = (res.output?.record as SequenceRecordTS | undefined) ?? null;
      } else {
        const res = await this.client.invokeTool("seq_edit", {
          record: rec,
          operation: "annotate",
          annotate_action: isEdit ? "update" : "add",
          feature_id: params.featureId ?? undefined,
          start: params.start,
          end: params.end,
          strand: params.strand,
          feature_type: params.featureType,
          feature_label: params.label,
          feature_color: params.color,
        });
        updated = (res.output?.record as SequenceRecordTS | undefined) ?? null;
      }
    } catch {
      updated = null;
    }

    if (!updated) {
      const nextOp = `op_feat_${Date.now().toString(36)}`;
      const featId = params.featureId ?? `feat_${Date.now().toString(36)}`;
      const nextFeature: FeatureTS = {
        id: featId,
        start: params.start,
        end: params.end,
        strand: params.strand,
        type: params.featureType,
        label: params.label,
        color: params.color,
        qualifiers: params.existingFeat?.qualifiers ?? {},
      };
      const fwdOps: Record<string, unknown>[] = [];
      const revOps: Record<string, unknown>[] = [];
      if (isEdit && params.existingFeat) {
        fwdOps.push({ op: "feat_del", id: params.existingFeat.id });
        fwdOps.push({ op: "feat_add", feature: nextFeature });
        revOps.push({ op: "feat_del", id: nextFeature.id });
        revOps.push({ op: "feat_add", feature: params.existingFeat });
      } else {
        fwdOps.push({ op: "feat_add", feature: nextFeature });
        revOps.push({ op: "feat_del", id: nextFeature.id });
      }
      const nextFeatures = isEdit
        ? rec.current.features.map((f) => (f.id === featId ? nextFeature : f))
        : [...rec.current.features, nextFeature];
      const historyNode: HistoryNodeTS = {
        op: nextOp,
        parents: rec.head_op ? [rec.head_op] : [],
        tool: "seq_edit",
        actor: "user",
        timestamp_utc: new Date().toISOString(),
        params: {
          operation: "annotate",
          annotate_action: isEdit ? "update" : "add",
          feature_id: featId,
          start: params.start,
          end: params.end,
          label: params.label,
          type: params.featureType,
        },
        patch: { fwd: fwdOps, rev: revOps },
      };
      updated = {
        ...rec,
        head_op: nextOp,
        current: {
          ...rec.current,
          features: nextFeatures,
        },
        history: [...rec.history, historyNode],
      };
    }

    this.store.updateConstruct(updated);
    this.store.setLayerVisibility({ features: true });
    this.store.closeAnnotationDialog();
    this.store.pushToast(
      `${isEdit ? "Updated" : "Added"} feature "${params.label}".`,
      "ok",
    );
  }

  private async commitPrimer(
    rec: SequenceRecordTS,
    params: {
      name: string;
      sequence: string;
      start: number;
      end: number;
      strand: 1 | -1;
      tailLen: number;
      tm: number | null;
    },
  ): Promise<void> {
    const newPrimer: PrimerTS = {
      id: `primer_${Date.now().toString(36)}`,
      name: params.name,
      sequence: params.sequence,
      start: params.start,
      end: params.end,
      strand: params.strand,
      tail_len: params.tailLen,
      tm: params.tm,
    };

    const toolIds = new Set(this.store.getState().tools.map((t) => t.tool_id));
    let updated: SequenceRecordTS | null = null;
    if (toolIds.has("seq_edit")) {
      try {
        const res = await this.client.invokeTool("seq_edit", {
          record: rec,
          operation: "add_primer",
          primer_id: newPrimer.id,
          primer_name: newPrimer.name,
          primer_sequence: newPrimer.sequence,
          start: newPrimer.start,
          end: newPrimer.end,
          strand: newPrimer.strand,
        });
        updated = (res.output?.record as SequenceRecordTS | undefined) ?? null;
      } catch {
        updated = null;
      }
    } else if (toolIds.has("feature_edit")) {
      try {
        const res = await this.client.invokeTool("feature_edit", {
          record: rec,
          kind: "primer",
          primer: newPrimer,
        });
        updated = (res.output?.record as SequenceRecordTS | undefined) ?? null;
      } catch {
        updated = null;
      }
    }

    if (!updated) {
      const nextOp = `op_primer_${Date.now().toString(36)}`;
      const historyNode: HistoryNodeTS = {
        op: nextOp,
        parents: rec.head_op ? [rec.head_op] : [],
        tool: "annotate",
        actor: "user",
        timestamp_utc: new Date().toISOString(),
        params: {
          kind: "primer",
          name: newPrimer.name,
          start: newPrimer.start,
          end: newPrimer.end,
          strand: newPrimer.strand,
          tail_len: newPrimer.tail_len,
          tm: newPrimer.tm,
        },
        patch: { fwd: [], rev: [] },
      };
      updated = {
        ...rec,
        head_op: nextOp,
        current: {
          ...rec.current,
          primers: [...rec.current.primers, newPrimer],
        },
        history: [...rec.history, historyNode],
      };
    }

    this.store.updateConstruct(updated);
    this.store.setLayerVisibility({ primers: true });
    this.store.closeAnnotationDialog();
    const tmMsg = params.tm !== null ? ` (Tm ${params.tm.toFixed(1)}°C)` : "";
    this.store.pushToast(`Added primer "${params.name}"${tmMsg}.`, "ok");
  }

  destroy(): void {
    this.unsubscribe();
    if (typeof document !== "undefined") {
      document.removeEventListener("keydown", this.onKeyDown);
    }
    this.backdropEl.remove();
  }
}
