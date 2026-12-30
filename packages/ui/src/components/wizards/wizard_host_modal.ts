// Interactive 4-step Wizard Host modal: Inputs, Settings, Dry-Run Preview QC, and Commit & Inspect.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { DaemonClient, WizardInvokePayload } from "../../api/client.ts";
import type {
  SequenceRecordTS,
  WizardDefinitionTS,
  WizardFieldSpecTS,
  WizardManifestTS,
  WizardRunResultTS,
} from "../../generated/schemas.ts";
import {
  isSequenceRecordLike,
  type DigestGelLaneSpec,
  type WorkbenchStore,
} from "../../state/store.ts";
import {
  buildVirtualGelLanes,
  renderVirtualGelSvg,
  type GelDigestLaneInput,
} from "../../viewers/gel_viewer.ts";

const HOST_STEPS = [
  { id: "inputs", label: "1. Inputs & Construct" },
  { id: "settings", label: "2. Method Settings" },
  { id: "preview", label: "3. Preview QC" },
  { id: "commit", label: "4. Commit & Inspect" },
] as const;

interface ParsedResultTable {
  title: string;
  columns: string[];
  rows: Record<string, unknown>[];
}

function extractSampleGelLanes(rawLanes: Record<string, unknown>[]): DigestGelLaneSpec[] {
  const lanes: DigestGelLaneSpec[] = [];
  for (let i = 0; i < rawLanes.length; i++) {
    const raw = rawLanes[i];
    if (!raw || typeof raw !== "object") continue;
    if (raw.is_ladder === true) continue;
    const rawName = String(raw.name ?? `Sample ${i + 1}`);
    if (raw.is_ladder === undefined && /^ladder$/i.test(rawName.trim())) continue;

    const sizes: number[] = [];
    const candidateArrays = [raw.fragmentSizesBp, raw.fragment_sizes_bp, raw.sizes];
    for (const arr of candidateArrays) {
      if (Array.isArray(arr)) {
        for (const item of arr) {
          const n = Number(item);
          if (Number.isFinite(n) && n > 0) sizes.push(Math.round(n));
        }
        break;
      }
    }

    if (sizes.length === 0 && Array.isArray(raw.bands)) {
      for (const band of raw.bands) {
        if (typeof band === "number" && Number.isFinite(band) && band > 0) {
          sizes.push(Math.round(band));
        } else if (band && typeof band === "object") {
          const b = band as Record<string, unknown>;
          const n = Number(b.size_bp ?? b.size ?? b.bp ?? b.length_bp);
          if (Number.isFinite(n) && n > 0) sizes.push(Math.round(n));
        }
      }
    }

    lanes.push({
      id: typeof raw.id === "string" && raw.id.trim() ? raw.id.trim() : `wizard_lane_${i + 1}`,
      name: rawName,
      fragmentSizesBp: sizes,
    });
  }
  return lanes;
}

function normalizeResultTable(raw: Record<string, unknown>, idx: number): ParsedResultTable | null {
  if (!raw || typeof raw !== "object") return null;
  const title = typeof raw.title === "string" && raw.title.trim()
    ? raw.title.trim()
    : typeof raw.name === "string" && raw.name.trim()
      ? raw.name.trim()
      : `Result Table ${idx + 1}`;

  const rawRows = Array.isArray(raw.rows)
    ? raw.rows
    : Array.isArray(raw.data)
      ? raw.data
      : [];
  const rows: Record<string, unknown>[] = [];
  for (const r of rawRows) {
    if (r && typeof r === "object" && !Array.isArray(r)) {
      rows.push(r as Record<string, unknown>);
    }
  }

  let columns: string[] = [];
  if (Array.isArray(raw.columns) && raw.columns.length > 0) {
    columns = raw.columns.map((c) =>
      typeof c === "object" && c !== null
        ? String((c as Record<string, unknown>).key ?? (c as Record<string, unknown>).id ?? (c as Record<string, unknown>).label ?? "")
        : String(c),
    ).filter(Boolean);
  }
  if (columns.length === 0 && rows.length > 0) {
    const colSet = new Set<string>();
    for (const r of rows.slice(0, 10)) {
      for (const k of Object.keys(r)) colSet.add(k);
    }
    columns = Array.from(colSet);
  }

  if (columns.length === 0 && rows.length === 0) return null;
  return { title, columns, rows };
}

function formatExampleLabel(ex: Record<string, unknown>, index: number): string {
  const label = ex.label ?? ex.title ?? ex.name ?? ex.summary;
  if (typeof label === "string" && label.trim()) return label.trim();
  return `Preset ${index + 1}`;
}

const SCALABLE_WIZARD_IDS = new Set([
  "genome_orf_library",
  "high_throughput_pcr_plate",
  "high_throughput_campaign",
  "allelic_exchange_knockout",
  "crispr_knockout_library",
]);

const SCALABLE_TAGS = new Set([
  "batch",
  "library",
  "high_throughput",
  "96_well",
  "pilot",
  "scalable",
  "orf",
]);

/** Returns true for multi-target / batch / library wizards that support 2-stage Pilot -> Scale execution. */
export function isScalablePilotWizard(manifest: WizardManifestTS): boolean {
  if (!manifest) return false;
  if (SCALABLE_WIZARD_IDS.has(manifest.wizard_id)) return true;
  if (/batch|library|plate|campaign|knockout|orf/i.test(manifest.wizard_id)) {
    return true;
  }
  const tags = manifest.tags ?? [];
  for (const tag of tags) {
    if (SCALABLE_TAGS.has(String(tag).toLowerCase())) {
      return true;
    }
  }
  for (const f of manifest.fields ?? []) {
    if (
      /^(pilot_target|target_genes|target_orfs|targets|gene_list|plate_targets|locus_tags|orfs)$/i.test(
        f.id,
      ) ||
      (f.type === "textarea" && /target|gene|orf|locus|plate/i.test(f.id))
    ) {
      return true;
    }
  }
  return false;
}

export function extractFirstPilotTarget(inputs: Record<string, unknown>): string | null {
  const explicit = inputs.pilot_target;
  if (typeof explicit === "string" && explicit.trim()) {
    return explicit.trim();
  }
  const listKeys = [
    "target_genes",
    "target_orfs",
    "targets",
    "gene_list",
    "plate_targets",
    "locus_tags",
    "orfs",
    "target_locus",
  ];
  for (const k of listKeys) {
    const raw = inputs[k];
    if (Array.isArray(raw) && raw.length > 0) {
      const first = String(raw[0]).trim();
      if (first) return first;
    } else if (typeof raw === "string" && raw.trim()) {
      const first = raw
        .split(/[\s,;\n\r]+/)
        .map((s) => s.trim())
        .find((s) => s.length > 0);
      if (first) return first;
    }
  }
  return null;
}

export class WizardHostModal {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private unsubscribe: () => void;
  private hydratingWizardId: string | null = null;
  private lastHydratedWizardId: string | null = null;
  private lastPilotWizardId: string | null = null;
  private pilotTargetOverride = "";
  private suppressInputRerender = false;
  private renderedKey = "";
  private forceRefreshTick = 0;
  private readonly onKeyDown: (ev: KeyboardEvent) => void;

  constructor(container: HTMLElement, store: WorkbenchStore, client: DaemonClient) {
    this.container = container;
    this.store = store;
    this.client = client;

    this.onKeyDown = (ev: KeyboardEvent) => {
      const state = this.store.getState();
      if (ev.key === "Escape" && state.wizardHost.open && !state.plateHeatmap.open) {
        this.store.closeWizardHost();
      }
    };
    if (typeof window !== "undefined") {
      window.addEventListener("keydown", this.onKeyDown);
    }

    this.unsubscribe = this.store.subscribe(() => this.render());
    this.render();
  }

  private buildInitialInputs(
    manifest: WizardManifestTS,
    existing: Record<string, unknown>,
  ): Record<string, unknown> {
    const next: Record<string, unknown> = { ...existing };
    const state = this.store.getState();
    const activeMatch = state.activeConstructId
      ? state.constructs.find((c) => c.id === state.activeConstructId)
      : undefined;
    const defaultConstructId = activeMatch?.id ?? state.constructs[0]?.id ?? "";

    for (const field of manifest.fields ?? []) {
      const current = next[field.id];
      const missing = current === undefined || current === null || current === "";
      if (missing) {
        if (field.type === "construct" && defaultConstructId) {
          next[field.id] = defaultConstructId;
        } else if (field.default !== undefined && field.default !== null) {
          next[field.id] = Array.isArray(field.default) ? [...field.default] : field.default;
        } else if (field.type === "boolean") {
          next[field.id] = false;
        } else if (field.type === "multiselect") {
          next[field.id] = [];
        }
      }
    }
    return next;
  }

  private async hydrateWizard(wizardId: string): Promise<void> {
    if (this.hydratingWizardId === wizardId) return;
    this.hydratingWizardId = wizardId;
    this.store.updateWizardHost({ busy: true, error: null });

    try {
      const detail: WizardDefinitionTS = await this.client.getWizard(wizardId);
      const currentHost = this.store.getState().wizardHost;
      if (currentHost.activeWizardId !== wizardId) return;

      const mergedInputs = this.buildInitialInputs(detail.manifest, currentHost.inputs);
      const isSwitchedWizard = this.lastHydratedWizardId !== wizardId;
      this.lastHydratedWizardId = wizardId;
      if (isSwitchedWizard) {
        this.lastPilotWizardId = null;
        this.pilotTargetOverride = "";
      }

      this.forceRefreshTick++;
      this.store.updateWizardHost({
        definition: detail,
        inputs: mergedInputs,
        settingsPatch: isSwitchedWizard ? {} : currentHost.settingsPatch,
        busy: false,
        error: null,
      });
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      if (this.store.getState().wizardHost.activeWizardId === wizardId) {
        this.store.updateWizardHost({ busy: false, error: msg });
      }
      this.store.pushError(`Failed to load wizard "${wizardId}": ${msg}`);
    } finally {
      if (this.hydratingWizardId === wizardId) {
        this.hydratingWizardId = null;
      }
    }
  }

  private buildPayload(def: WizardDefinitionTS): WizardInvokePayload {
    const state = this.store.getState();
    const rawInputs = state.wizardHost.inputs;
    const sanitizedInputs: Record<string, unknown> = {};

    const fieldById = new Map<string, WizardFieldSpecTS>();
    for (const f of def.manifest.fields ?? []) {
      fieldById.set(f.id, f);
    }

    for (const [key, val] of Object.entries(rawInputs)) {
      const spec = fieldById.get(key);
      if (val === undefined || val === null) continue;
      if ((spec?.type === "number" || spec?.type === "integer") && typeof val === "string") {
        const trimmed = val.trim();
        if (!trimmed) continue;
        const parsed = spec.type === "integer" ? Number.parseInt(trimmed, 10) : Number(trimmed);
        if (Number.isFinite(parsed)) {
          sanitizedInputs[key] = parsed;
        }
        continue;
      }
      if (typeof val === "string" && val === "" && spec && !spec.required) {
        continue;
      }
      sanitizedInputs[key] = val;
    }

    const openRecords: Record<string, SequenceRecordTS> = {};
    for (const c of state.constructs) {
      openRecords[c.id] = c;
    }

    return {
      inputs: sanitizedInputs,
      settings_overrides: { ...state.wizardHost.settingsPatch },
      open_records: openRecords,
      active_construct_id: state.activeConstructId,
    };
  }

  private async saveSettingsToToml(def: WizardDefinitionTS): Promise<void> {
    const wizardId = def.manifest.wizard_id;
    const patch = { ...this.store.getState().wizardHost.settingsPatch };
    this.store.updateWizardHost({ busy: true, error: null });
    try {
      const updated = await this.client.patchWizardSettings(wizardId, patch);
      this.forceRefreshTick++;
      this.store.updateWizardHost({
        definition: updated,
        settingsPatch: {},
        busy: false,
        error: null,
      });
      const txNote = updated.tx_id ? ` (tx ${updated.tx_id})` : "";
      this.store.pushToast(`Saved defaults for ${def.manifest.title}${txNote}`, "ok");
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.updateWizardHost({ busy: false, error: msg });
      this.store.pushError(`Failed to save wizard settings: ${msg}`);
    }
  }

  private async runPreview(def: WizardDefinitionTS): Promise<void> {
    const wizardId = def.manifest.wizard_id;
    const payload = this.buildPayload(def);
    this.store.updateWizardHost({ busy: true, error: null, currentStepIndex: 2 });
    try {
      const res = await this.client.previewWizard(wizardId, payload);
      this.forceRefreshTick++;
      this.store.updateWizardHost({
        previewResult: res,
        busy: false,
        error: res.status === "error" ? res.summary : null,
      });
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.updateWizardHost({ busy: false, error: msg });
      this.store.pushError(`Preview failed: ${msg}`);
    }
  }

  private async executeCommit(def: WizardDefinitionTS): Promise<void> {
    const wizardId = def.manifest.wizard_id;
    const payload = this.buildPayload(def);
    this.store.updateWizardHost({ busy: true, error: null, currentStepIndex: 3 });
    try {
      const res = await this.client.runWizard(wizardId, payload);

      let openedCount = 0;
      for (const rawRec of res.constructs ?? []) {
        if (isSequenceRecordLike(rawRec)) {
          this.store.openConstruct(rawRec as SequenceRecordTS, {
            activate: openedCount === 0,
            dirty: true,
          });
          openedCount++;
        }
      }

      const sampleLanes = extractSampleGelLanes(res.gel_lanes ?? []);
      if (sampleLanes.length > 0) {
        this.store.setDigestPreviewLanes(sampleLanes);
      }

      this.forceRefreshTick++;
      this.store.updateWizardHost({
        runResult: res,
        busy: false,
        error: res.status === "error" ? res.summary : null,
      });

      this.store.pushToast(
        `${def.manifest.title} committed (${openedCount} construct${openedCount === 1 ? "" : "s"})`,
        res.status === "error" ? "error" : res.status === "warning" ? "warning" : "ok",
      );
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.updateWizardHost({ busy: false, error: msg });
      this.store.pushError(`Execution failed: ${msg}`);
    }
  }

  private resolvePilotTarget(def: WizardDefinitionTS): string | null {
    if (this.pilotTargetOverride.trim()) {
      return this.pilotTargetOverride.trim();
    }
    const state = this.store.getState();
    return extractFirstPilotTarget(state.wizardHost.inputs);
  }

  private isPilotReady(
    def: WizardDefinitionTS,
    previewResult: WizardRunResultTS | null,
  ): boolean {
    if (!previewResult || previewResult.status === "error") {
      return false;
    }
    if (previewResult.pilot_report && typeof previewResult.pilot_report === "object") {
      return true;
    }
    return this.lastPilotWizardId === def.manifest.wizard_id;
  }

  private async runPilotOne(def: WizardDefinitionTS): Promise<void> {
    const wizardId = def.manifest.wizard_id;
    const base = this.buildPayload(def);
    const pilotTarget = this.resolvePilotTarget(def);
    const payload: WizardInvokePayload = {
      ...base,
      mode: "pilot_one",
      pilot_target: pilotTarget,
    };
    this.store.updateWizardHost({ busy: true, error: null, currentStepIndex: 2 });
    try {
      const res = await this.client.previewWizard(wizardId, payload);
      this.lastPilotWizardId = res.status !== "error" ? wizardId : null;
      this.forceRefreshTick++;
      this.store.updateWizardHost({
        previewResult: res,
        busy: false,
        error: res.status === "error" ? res.summary : null,
      });
      this.store.pushToast(
        `Pilot 1 Target${pilotTarget ? ` (${pilotTarget})` : ""}: ${res.status}`,
        res.status === "error" ? "error" : res.status === "warning" ? "warning" : "ok",
      );
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.updateWizardHost({ busy: false, error: msg });
      this.store.pushError(`Pilot 1 Target failed: ${msg}`);
    }
  }

  private async runBatchScale(def: WizardDefinitionTS): Promise<void> {
    const wizardId = def.manifest.wizard_id;
    const base = this.buildPayload(def);
    const pilotTarget = this.resolvePilotTarget(def);
    const payload: WizardInvokePayload = {
      ...base,
      mode: "batch_scale",
      pilot_target: pilotTarget,
    };
    this.store.updateWizardHost({ busy: true, error: null, currentStepIndex: 3 });
    try {
      const res = await this.client.runWizard(wizardId, payload);

      let openedCount = 0;
      for (const rawRec of res.constructs ?? []) {
        if (isSequenceRecordLike(rawRec)) {
          this.store.openConstruct(rawRec as SequenceRecordTS, {
            activate: openedCount === 0,
            dirty: true,
          });
          openedCount++;
        }
      }

      const sampleLanes = extractSampleGelLanes(res.gel_lanes ?? []);
      if (sampleLanes.length > 0) {
        this.store.setDigestPreviewLanes(sampleLanes);
      }

      this.forceRefreshTick++;
      this.store.updateWizardHost({
        runResult: res,
        busy: false,
        error: res.status === "error" ? res.summary : null,
      });

      this.store.pushToast(
        `${def.manifest.title} batch scaled (${openedCount} construct${openedCount === 1 ? "" : "s"})`,
        res.status === "error" ? "error" : res.status === "warning" ? "warning" : "ok",
      );
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.updateWizardHost({ busy: false, error: msg });
      this.store.pushError(`Batch scale failed: ${msg}`);
    }
  }

  private renderPilotQcGate(
    container: HTMLElement,
    def: WizardDefinitionTS,
    previewResult: WizardRunResultTS | null,
    busy: boolean,
  ): void {
    const ready = this.isPilotReady(def, previewResult);
    const gate = document.createElement("div");
    gate.className = `nkl-wizard-pilot-gate${ready ? " is-ready" : ""}`;
    gate.style.border = "1px solid var(--border, #334155)";
    gate.style.borderRadius = "8px";
    gate.style.padding = "10px 12px";
    gate.style.margin = "8px 0";
    gate.style.background = "var(--surface-alt, rgba(15, 23, 42, 0.45))";

    const hdr = document.createElement("div");
    hdr.style.display = "flex";
    hdr.style.justifyContent = "space-between";
    hdr.style.alignItems = "center";
    hdr.style.gap = "8px";
    hdr.innerHTML =
      `<strong>Stage 1 → Stage 2 Pilot QC Inspection Gate</strong>` +
      `<span class="nkl-badge ${ready ? "is-status-ok" : "is-status-warning"}">${ready ? "Pilot Verified" : "Awaiting Pilot"}</span>`;
    gate.appendChild(hdr);

    if (!ready) {
      const hint = document.createElement("p");
      hint.className = "nkl-muted";
      hint.style.margin = "6px 0";
      hint.textContent =
        "Run Stage 1 (Pilot 1 Target) to verify primer Tm, hairpin Tm, and amplicon / junction reading frames before unlocking Stage 2 scaling.";
      gate.appendChild(hint);
    } else if (previewResult) {
      const report = (previewResult.pilot_report ?? {}) as Record<string, unknown>;
      const rows: string[] = [];
      const targetName =
        typeof report.pilot_target === "string"
          ? report.pilot_target
          : this.resolvePilotTarget(def) ?? "1st target";
      rows.push(`Target: ${escapeHtml(targetName)}`);

      if (typeof report.assembled_length_bp === "number") {
        rows.push(`Amplicon / Construct: ${report.assembled_length_bp} bp`);
      } else if (typeof report.plasmid_bp === "number") {
        rows.push(`KO Plasmid: ${report.plasmid_bp} bp`);
      } else if (typeof report.ko_band_bp === "number" && typeof report.wt_band_bp === "number") {
        rows.push(`Colony PCR WT/KO: ${report.wt_band_bp} bp / ${report.ko_band_bp} bp`);
      }

      if (typeof report.in_frame_ok === "boolean") {
        rows.push(
          `Reading Frame: ${report.in_frame_ok ? "In-frame OK" : "Frame mismatch"} (stops=${String(report.internal_stops ?? 0)})`,
        );
      }

      const primers = report.primers as Record<string, Record<string, unknown>> | undefined;
      if (primers && typeof primers === "object") {
        for (const [role, p] of Object.entries(primers)) {
          if (!p || typeof p !== "object") continue;
          const tmVal = p.tm_c ?? p.full_tm_c ?? p.tm;
          const hpVal = p.hairpin_tm_c ?? p.hairpin_tm;
          const dgVal = p.homodimer_dg;
          if (tmVal !== undefined || hpVal !== undefined) {
            const tmTxt = typeof tmVal === "number" ? `Tm ${tmVal.toFixed(1)}°C` : `Tm ${String(tmVal ?? "?")}`;
            const hpTxt =
              typeof hpVal === "number" ? `Hairpin ${hpVal.toFixed(1)}°C` : hpVal !== undefined ? `Hairpin ${String(hpVal)}` : "";
            const dgTxt = typeof dgVal === "number" ? `ΔG ${dgVal.toFixed(1)}` : "";
            rows.push(
              `${escapeHtml(String(p.name ?? role))}: ${[tmTxt, hpTxt, dgTxt].filter(Boolean).join(" · ")}`,
            );
          }
        }
      }

      for (const [k, v] of Object.entries(previewResult.metrics ?? {})) {
        if (/tm|hairpin|amplicon|length|band|qc|stop|frame/i.test(k)) {
          rows.push(`${escapeHtml(k)}: ${escapeHtml(String(v))}`);
        }
      }

      const list = document.createElement("div");
      list.className = "nkl-wizard-pilot-metrics";
      list.style.display = "flex";
      list.style.flexWrap = "wrap";
      list.style.gap = "6px";
      list.style.margin = "6px 0";
      for (const txt of rows) {
        const badge = document.createElement("span");
        badge.className = "nkl-badge";
        badge.innerHTML = txt;
        list.appendChild(badge);
      }
      gate.appendChild(list);

      if (
        typeof report.five_prime_junction_aa === "string" ||
        typeof report.three_prime_junction_aa === "string"
      ) {
        const jDiv = document.createElement("div");
        jDiv.className = "nkl-mono";
        jDiv.style.fontSize = "11px";
        jDiv.style.marginBottom = "6px";
        jDiv.textContent = `5' Jxn: ${String(report.five_prime_junction_aa ?? "")}  |  3' Jxn: ${String(report.three_prime_junction_aa ?? "")}`;
        gate.appendChild(jDiv);
      }
    }

    const scaleBtn = document.createElement("button");
    scaleBtn.type = "button";
    scaleBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary";
    scaleBtn.dataset.wizardAction = "batch-scale";
    scaleBtn.disabled = !ready || busy;
    scaleBtn.textContent = busy ? "Scaling Batch..." : "Scale to All Targets";
    scaleBtn.addEventListener("click", () => {
      void this.runBatchScale(def);
    });
    gate.appendChild(scaleBtn);

    container.appendChild(gate);
  }

  private applyExamplePreset(def: WizardDefinitionTS, exampleIdx: number): void {
    const examples = def.manifest.examples ?? [];
    const ex = examples[exampleIdx];
    if (!ex || typeof ex !== "object") return;

    const fieldIds = new Set((def.manifest.fields ?? []).map((f) => f.id));
    const source =
      ex.inputs && typeof ex.inputs === "object" && !Array.isArray(ex.inputs)
        ? (ex.inputs as Record<string, unknown>)
        : ex;

    const nextInputs: Record<string, unknown> = { ...this.store.getState().wizardHost.inputs };
    for (const [k, v] of Object.entries(source)) {
      if (
        !fieldIds.has(k) &&
        (k === "name" || k === "label" || k === "title" || k === "description" || k === "summary")
      ) {
        continue;
      }
      nextInputs[k] = Array.isArray(v) ? [...v] : v;
    }

    this.forceRefreshTick++;
    this.store.updateWizardHost({ inputs: nextInputs, error: null });
  }

  private setFieldInputValue(fieldId: string, value: unknown): void {
    const prev = this.store.getState().wizardHost.inputs;
    this.suppressInputRerender = true;
    try {
      this.store.updateWizardHost({
        inputs: { ...prev, [fieldId]: value },
      });
    } finally {
      this.suppressInputRerender = false;
    }
  }

  private setSettingPatchValue(key: string, value: unknown, defaultValue: unknown): void {
    const prev = { ...this.store.getState().wizardHost.settingsPatch };
    if (value === defaultValue) {
      delete prev[key];
    } else {
      prev[key] = value;
    }
    this.suppressInputRerender = true;
    try {
      this.store.updateWizardHost({ settingsPatch: prev });
    } finally {
      this.suppressInputRerender = false;
    }
  }

  private buildStep1InputsDom(def: WizardDefinitionTS, inputs: Record<string, unknown>): HTMLElement {
    const wrap = document.createElement("div");
    wrap.className = "nkl-wizard-step-body";

    const fields = def.manifest.fields ?? [];
    if (fields.length === 0) {
      wrap.innerHTML = `<div class="nkl-empty">This wizard requires no input fields. Proceed to Settings or Preview.</div>`;
    } else {
      const form = document.createElement("div");
      form.className = "nkl-wizard-form-grid";

      const state = this.store.getState();
      const openConstructs = state.constructs;
      const workspaceFiles = state.workspaceFiles;

      for (const field of fields) {
        const row = document.createElement("div");
        row.className = `nkl-wizard-field is-type-${field.type}`;
        row.dataset.fieldId = field.id;

        const labelEl = document.createElement("label");
        labelEl.className = "nkl-wizard-field-label";
        labelEl.htmlFor = `nkl-wiz-in-${field.id}`;
        labelEl.innerHTML =
          `<span>${escapeHtml(field.label)}</span>` +
          (field.required ? ` <span class="nkl-wizard-req" title="Required">*</span>` : "");
        row.appendChild(labelEl);

        const rawVal = inputs[field.id] !== undefined ? inputs[field.id] : field.default;

        if (field.type === "boolean") {
          const chkWrap = document.createElement("label");
          chkWrap.className = "nkl-wizard-check-row";
          const cb = document.createElement("input");
          cb.type = "checkbox";
          cb.id = `nkl-wiz-in-${field.id}`;
          cb.checked = Boolean(rawVal);
          cb.addEventListener("change", () => this.setFieldInputValue(field.id, cb.checked));
          const span = document.createElement("span");
          span.textContent = field.help || "Enabled";
          chkWrap.append(cb, span);
          row.appendChild(chkWrap);
        } else if (field.type === "textarea") {
          const ta = document.createElement("textarea");
          ta.id = `nkl-wiz-in-${field.id}`;
          ta.className = "nkl-input nkl-wizard-textarea";
          ta.rows = 4;
          ta.value = rawVal === undefined || rawVal === null ? "" : String(rawVal);
          ta.addEventListener("input", () => this.setFieldInputValue(field.id, ta.value));
          row.appendChild(ta);
        } else if (field.type === "sequence_list") {
          const ta = document.createElement("textarea");
          ta.id = `nkl-wiz-in-${field.id}`;
          ta.className = "nkl-input nkl-wizard-textarea";
          ta.rows = 4;
          ta.placeholder = "Construct IDs, DNA sequences, or FASTA entries (newline or comma separated)";
          ta.value = Array.isArray(rawVal)
            ? rawVal.map((x) => String(x)).join("\n")
            : rawVal === undefined || rawVal === null
              ? ""
              : String(rawVal);
          ta.addEventListener("input", () => this.setFieldInputValue(field.id, ta.value));
          row.appendChild(ta);

          if (openConstructs.length > 0) {
            const helperRow = document.createElement("div");
            helperRow.className = "nkl-wizard-seqlist-helper";
            const addSel = document.createElement("select");
            addSel.className = "nkl-select nkl-select-sm";
            const placeholderOpt = document.createElement("option");
            placeholderOpt.value = "";
            placeholderOpt.textContent = "+ Insert open construct...";
            addSel.appendChild(placeholderOpt);
            for (const c of openConstructs) {
              const opt = document.createElement("option");
              opt.value = c.id;
              opt.textContent = `${c.name ?? c.id} (${c.current.length} bp)`;
              addSel.appendChild(opt);
            }
            addSel.addEventListener("change", () => {
              if (!addSel.value) return;
              const existingLines = ta.value
                .split(/[\n,]+/)
                .map((s) => s.trim())
                .filter(Boolean);
              existingLines.push(addSel.value);
              ta.value = existingLines.join("\n");
              this.setFieldInputValue(field.id, ta.value);
              addSel.value = "";
            });
            helperRow.appendChild(addSel);
            row.appendChild(helperRow);
          }
        } else if (field.type === "select") {
          const sel = document.createElement("select");
          sel.id = `nkl-wiz-in-${field.id}`;
          sel.className = "nkl-select";
          if (!field.required) {
            const emptyOpt = document.createElement("option");
            emptyOpt.value = "";
            emptyOpt.textContent = "(none)";
            sel.appendChild(emptyOpt);
          }
          const curStr = rawVal === undefined || rawVal === null ? "" : String(rawVal);
          const opts = [...(field.options ?? [])];
          if (curStr && !opts.includes(curStr)) opts.unshift(curStr);
          for (const optVal of opts) {
            const opt = document.createElement("option");
            opt.value = optVal;
            opt.textContent = optVal;
            if (curStr === optVal) opt.selected = true;
            sel.appendChild(opt);
          }
          sel.addEventListener("change", () => this.setFieldInputValue(field.id, sel.value));
          row.appendChild(sel);
        } else if (field.type === "multiselect") {
          const box = document.createElement("div");
          box.id = `nkl-wiz-in-${field.id}`;
          box.className = "nkl-wizard-multiselect";
          const selectedSet = new Set(
            Array.isArray(rawVal)
              ? rawVal.map((v) => String(v))
              : typeof rawVal === "string" && rawVal.trim()
                ? rawVal.split(",").map((s) => s.trim())
                : [],
          );
          for (const optVal of field.options ?? []) {
            const chip = document.createElement("label");
            chip.className = "nkl-wizard-check-chip";
            const cb = document.createElement("input");
            cb.type = "checkbox";
            cb.checked = selectedSet.has(optVal);
            cb.addEventListener("change", () => {
              if (cb.checked) selectedSet.add(optVal);
              else selectedSet.delete(optVal);
              this.setFieldInputValue(field.id, Array.from(selectedSet));
            });
            chip.append(cb, document.createTextNode(optVal));
            box.appendChild(chip);
          }
          row.appendChild(box);
        } else if (field.type === "construct") {
          const sel = document.createElement("select");
          sel.id = `nkl-wiz-in-${field.id}`;
          sel.className = "nkl-select";
          const curStr = rawVal === undefined || rawVal === null ? "" : String(rawVal);

          const blankOpt = document.createElement("option");
          blankOpt.value = "";
          blankOpt.textContent =
            openConstructs.length > 0 ? "(Select open construct...)" : "(No open constructs loaded)";
          sel.appendChild(blankOpt);

          let matched = false;
          for (const c of openConstructs) {
            const opt = document.createElement("option");
            opt.value = c.id;
            opt.textContent = `${c.name ?? c.id} (${c.current.length} bp, ${c.topology})`;
            if (curStr === c.id) {
              opt.selected = true;
              matched = true;
            }
            sel.appendChild(opt);
          }
          if (curStr && !matched) {
            const customOpt = document.createElement("option");
            customOpt.value = curStr;
            customOpt.textContent = `Custom / Unopened: ${curStr}`;
            customOpt.selected = true;
            sel.appendChild(customOpt);
          }

          sel.addEventListener("change", () => this.setFieldInputValue(field.id, sel.value));
          row.appendChild(sel);
        } else if (field.type === "file") {
          const fileGroup = document.createElement("div");
          fileGroup.className = "nkl-wizard-file-group";
          const curStr = rawVal === undefined || rawVal === null ? "" : String(rawVal);

          const sel = document.createElement("select");
          sel.className = "nkl-select";
          const manualOpt = document.createElement("option");
          manualOpt.value = "";
          manualOpt.textContent =
            workspaceFiles.length > 0 ? "(Choose workspace file...)" : "(No workspace files indexed)";
          sel.appendChild(manualOpt);
          for (const f of workspaceFiles) {
            const opt = document.createElement("option");
            opt.value = f.path;
            opt.textContent = `${f.path} (${f.size} B)`;
            if (curStr === f.path) opt.selected = true;
            sel.appendChild(opt);
          }

          const pathInput = document.createElement("input");
          pathInput.type = "text";
          pathInput.id = `nkl-wiz-in-${field.id}`;
          pathInput.className = "nkl-input";
          pathInput.placeholder = "Or enter workspace relative path...";
          pathInput.value = curStr;

          sel.addEventListener("change", () => {
            if (sel.value) {
              pathInput.value = sel.value;
              this.setFieldInputValue(field.id, sel.value);
            }
          });
          pathInput.addEventListener("input", () => {
            this.setFieldInputValue(field.id, pathInput.value);
          });

          fileGroup.append(sel, pathInput);
          row.appendChild(fileGroup);
        } else if (field.type === "number" || field.type === "integer") {
          const numInput = document.createElement("input");
          numInput.type = "number";
          numInput.id = `nkl-wiz-in-${field.id}`;
          numInput.className = "nkl-input";
          numInput.step =
            field.step !== undefined && field.step !== null
              ? String(field.step)
              : field.type === "integer"
                ? "1"
                : "any";
          if (field.min !== undefined && field.min !== null) numInput.min = String(field.min);
          if (field.max !== undefined && field.max !== null) numInput.max = String(field.max);
          numInput.value = rawVal === undefined || rawVal === null ? "" : String(rawVal);
          numInput.addEventListener("input", () => {
            const raw = numInput.value.trim();
            if (!raw) {
              this.setFieldInputValue(field.id, "");
              return;
            }
            const parsed = field.type === "integer" ? Number.parseInt(raw, 10) : Number(raw);
            this.setFieldInputValue(field.id, Number.isFinite(parsed) ? parsed : raw);
          });
          row.appendChild(numInput);
        } else {
          const textInput = document.createElement("input");
          textInput.type = "text";
          textInput.id = `nkl-wiz-in-${field.id}`;
          textInput.className = "nkl-input";
          textInput.value = rawVal === undefined || rawVal === null ? "" : String(rawVal);
          textInput.addEventListener("input", () => this.setFieldInputValue(field.id, textInput.value));
          row.appendChild(textInput);
        }

        if (field.help && field.type !== "boolean") {
          const helpEl = document.createElement("div");
          helpEl.className = "nkl-wizard-field-help";
          helpEl.textContent = field.help;
          row.appendChild(helpEl);
        }

        form.appendChild(row);
      }

      wrap.appendChild(form);
    }

    const footer = document.createElement("div");
    footer.className = "nkl-wizard-step-footer";
    const nextBtn = document.createElement("button");
    nextBtn.type = "button";
    nextBtn.className = "nkl-btn nkl-btn-primary";
    nextBtn.textContent = "Next: Method Settings →";
    nextBtn.addEventListener("click", () => {
      this.store.updateWizardHost({ currentStepIndex: 1 });
    });
    const quickPreviewBtn = document.createElement("button");
    quickPreviewBtn.type = "button";
    quickPreviewBtn.className = "nkl-btn";
    quickPreviewBtn.textContent = "Skip to Dry Run Preview →";
    quickPreviewBtn.addEventListener("click", () => {
      void this.runPreview(def);
    });
    footer.append(quickPreviewBtn, nextBtn);
    wrap.appendChild(footer);

    return wrap;
  }

  private buildStep2SettingsDom(
    def: WizardDefinitionTS,
    settingsPatch: Record<string, unknown>,
  ): HTMLElement {
    const wrap = document.createElement("div");
    wrap.className = "nkl-wizard-step-body";

    const schemaMap = (def.settings_schema ?? {}) as Record<string, Record<string, unknown>>;
    const keys = Array.from(
      new Set([...Object.keys(def.settings ?? {}), ...Object.keys(schemaMap)]),
    );

    if (keys.length === 0) {
      wrap.innerHTML = `<div class="nkl-empty">No configurable method settings defined for this wizard.</div>`;
    } else {
      const form = document.createElement("div");
      form.className = "nkl-wizard-form-grid";

      for (const key of keys) {
        const schema = schemaMap[key] ?? {};
        const defaultVal = def.settings?.[key];
        const currentVal = key in settingsPatch ? settingsPatch[key] : defaultVal;
        const unit = typeof schema.unit === "string" ? schema.unit : "";
        const labelText =
          typeof schema.label === "string" && schema.label.trim() ? schema.label.trim() : key;
        const schemaType =
          typeof schema.type === "string"
            ? schema.type
            : typeof currentVal === "boolean"
              ? "boolean"
              : typeof currentVal === "number"
                ? Number.isInteger(currentVal)
                  ? "integer"
                  : "number"
                : Array.isArray(currentVal)
                  ? "array"
                  : "string";

        const row = document.createElement("div");
        row.className = "nkl-wizard-field";
        row.dataset.settingKey = key;

        const lbl = document.createElement("label");
        lbl.className = "nkl-wizard-field-label";
        lbl.htmlFor = `nkl-wiz-set-${key}`;
        lbl.innerHTML =
          `<span>${escapeHtml(labelText)}</span>` +
          (unit ? ` <span class="nkl-badge">${escapeHtml(unit)}</span>` : "") +
          (key in settingsPatch ? ` <span class="nkl-badge is-modified">Modified</span>` : "");
        row.appendChild(lbl);

        const options = Array.isArray(schema.options)
          ? schema.options.map((o) => String(o))
          : null;

        if (schemaType === "boolean") {
          const chkWrap = document.createElement("label");
          chkWrap.className = "nkl-wizard-check-row";
          const cb = document.createElement("input");
          cb.type = "checkbox";
          cb.id = `nkl-wiz-set-${key}`;
          cb.checked = Boolean(currentVal);
          cb.addEventListener("change", () => {
            this.setSettingPatchValue(key, cb.checked, defaultVal);
          });
          chkWrap.append(cb, document.createTextNode(String(schema.description ?? "Enabled")));
          row.appendChild(chkWrap);
        } else if (options && options.length > 0) {
          const sel = document.createElement("select");
          sel.id = `nkl-wiz-set-${key}`;
          sel.className = "nkl-select";
          const curStr = currentVal === undefined || currentVal === null ? "" : String(currentVal);
          for (const optVal of options) {
            const opt = document.createElement("option");
            opt.value = optVal;
            opt.textContent = optVal;
            if (curStr === optVal) opt.selected = true;
            sel.appendChild(opt);
          }
          sel.addEventListener("change", () => {
            this.setSettingPatchValue(key, sel.value, defaultVal);
          });
          row.appendChild(sel);
        } else if (schemaType === "integer" || schemaType === "number") {
          const numInput = document.createElement("input");
          numInput.type = "number";
          numInput.id = `nkl-wiz-set-${key}`;
          numInput.className = "nkl-input";
          numInput.step =
            schema.step !== undefined && schema.step !== null
              ? String(schema.step)
              : schemaType === "integer"
                ? "1"
                : "any";
          if (schema.min !== undefined && schema.min !== null) numInput.min = String(schema.min);
          if (schema.max !== undefined && schema.max !== null) numInput.max = String(schema.max);
          numInput.value = currentVal === undefined || currentVal === null ? "" : String(currentVal);
          numInput.addEventListener("input", () => {
            const raw = numInput.value.trim();
            if (!raw) return;
            const parsed =
              schemaType === "integer" ? Number.parseInt(raw, 10) : Number(raw);
            if (Number.isFinite(parsed)) {
              this.setSettingPatchValue(key, parsed, defaultVal);
            }
          });
          row.appendChild(numInput);
        } else {
          const textInput = document.createElement("input");
          textInput.type = "text";
          textInput.id = `nkl-wiz-set-${key}`;
          textInput.className = "nkl-input";
          textInput.value = Array.isArray(currentVal)
            ? currentVal.join(", ")
            : currentVal === undefined || currentVal === null
              ? ""
              : String(currentVal);
          textInput.addEventListener("input", () => {
            const val = schemaType === "array"
              ? textInput.value.split(",").map((s) => s.trim()).filter(Boolean)
              : textInput.value;
            this.setSettingPatchValue(key, val, defaultVal);
          });
          row.appendChild(textInput);
        }

        if (typeof schema.description === "string" && schema.description && schemaType !== "boolean") {
          const desc = document.createElement("div");
          desc.className = "nkl-wizard-field-help";
          desc.textContent = schema.description;
          row.appendChild(desc);
        }

        form.appendChild(row);
      }

      wrap.appendChild(form);
    }

    const footer = document.createElement("div");
    footer.className = "nkl-wizard-step-footer";

    const backBtn = document.createElement("button");
    backBtn.type = "button";
    backBtn.className = "nkl-btn";
    backBtn.textContent = "← Back: Inputs";
    backBtn.addEventListener("click", () => {
      this.store.updateWizardHost({ currentStepIndex: 0 });
    });

    const saveTomlBtn = document.createElement("button");
    saveTomlBtn.type = "button";
    saveTomlBtn.className = "nkl-btn";
    saveTomlBtn.dataset.wizardAction = "save-toml";
    saveTomlBtn.disabled = Object.keys(settingsPatch).length === 0;
    saveTomlBtn.textContent = "Save Defaults to TOML";
    saveTomlBtn.addEventListener("click", () => {
      void this.saveSettingsToToml(def);
    });

    const nextBtn = document.createElement("button");
    nextBtn.type = "button";
    nextBtn.className = "nkl-btn nkl-btn-primary";
    nextBtn.textContent = "Next: Preview QC →";
    nextBtn.addEventListener("click", () => {
      this.store.updateWizardHost({ currentStepIndex: 2 });
    });

    footer.append(backBtn, saveTomlBtn, nextBtn);
    wrap.appendChild(footer);
    return wrap;
  }

  private renderResultSection(
    container: HTMLElement,
    res: WizardRunResultTS,
    mode: "preview" | "commit",
  ): void {
    const gelSettings = this.store.getState().gelSettings;

    const statusHdr = document.createElement("div");
    statusHdr.className = "nkl-wizard-result-hdr";
    statusHdr.innerHTML =
      `<span class="nkl-badge is-status-${escapeHtml(res.status)}">${escapeHtml(res.status.toUpperCase())}</span> ` +
      `<span class="nkl-badge">${res.duration_ms.toFixed(1)} ms</span>` +
      (mode === "commit" && res.tx_id
        ? ` <span class="nkl-badge nkl-wizard-tx-badge" data-tx-id="${escapeHtml(res.tx_id)}">ChangeJournal tx_id: ${escapeHtml(res.tx_id)}</span>`
        : "") +
      `<p class="nkl-wizard-result-summary">${escapeHtml(res.summary || "Completed.")}</p>`;
    container.appendChild(statusHdr);

    // Metrics pills
    const metricEntries = Object.entries(res.metrics ?? {});
    if (metricEntries.length > 0) {
      const metricsBar = document.createElement("div");
      metricsBar.className = "nkl-wizard-metrics";
      for (const [k, v] of metricEntries) {
        const pill = document.createElement("span");
        pill.className = "nkl-badge nkl-wizard-metric-pill";
        pill.textContent = `${k}: ${typeof v === "object" ? JSON.stringify(v) : String(v)}`;
        metricsBar.appendChild(pill);
      }
      container.appendChild(metricsBar);
    }

    // QC / step warning badges
    const warnings: string[] = [];
    if (res.status === "warning" && res.summary) {
      warnings.push(res.summary);
    }
    for (const log of res.step_logs ?? []) {
      if (log && typeof log === "object") {
        const wList = (log as Record<string, unknown>).warnings;
        if (Array.isArray(wList)) {
          for (const w of wList) warnings.push(String(w));
        }
        const status = (log as Record<string, unknown>).status;
        const msg = (log as Record<string, unknown>).message;
        if ((status === "warning" || status === "error") && typeof msg === "string" && msg) {
          warnings.push(msg);
        }
      }
    }
    if (warnings.length > 0) {
      const warnBar = document.createElement("div");
      warnBar.className = "nkl-wizard-warnings";
      for (const w of warnings) {
        const badge = document.createElement("span");
        badge.className = "nkl-badge is-status-warning";
        badge.textContent = w;
        warnBar.appendChild(badge);
      }
      container.appendChild(warnBar);
    }

    // Action strip for Plate QC, Virtual Gel, and ChangeJournal Undo
    const sampleLanes = extractSampleGelLanes(res.gel_lanes ?? []);
    const hasPlate = Boolean(res.plate_heatmap && typeof res.plate_heatmap === "object");
    const hasTx = mode === "commit" && Boolean(res.tx_id);

    if (hasPlate || (mode === "commit" && sampleLanes.length > 0) || hasTx) {
      const actionStrip = document.createElement("div");
      actionStrip.className = "nkl-wizard-result-actions";

      if (hasPlate && res.plate_heatmap) {
        const plateBtn = document.createElement("button");
        plateBtn.type = "button";
        plateBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary";
        plateBtn.dataset.wizardAction = "open-plate";
        plateBtn.textContent = "Open 96/384-Well Plate QC";
        plateBtn.addEventListener("click", () => {
          if (res.plate_heatmap) {
            this.store.openPlateHeatmap(
              res.plate_heatmap,
              `${res.wizard_id} Plate QC`,
            );
          }
        });
        actionStrip.appendChild(plateBtn);
      }

      if (mode === "commit" && sampleLanes.length > 0) {
        const gelBtn = document.createElement("button");
        gelBtn.type = "button";
        gelBtn.className = "nkl-btn nkl-btn-sm";
        gelBtn.dataset.wizardAction = "view-gel";
        gelBtn.textContent = `View Virtual Gel (${sampleLanes.length} lanes)`;
        gelBtn.addEventListener("click", () => {
          this.store.setDigestPreviewLanes(sampleLanes);
          const group = this.store.getState().layout.paneGroups.gel ?? "secondary";
          if (group === "secondary" && this.store.getState().layout.secondaryHidden) {
            this.store.setSecondaryHidden(false);
          }
          this.store.setActivePane("gel", group);
          this.store.closeWizardHost();
        });
        actionStrip.appendChild(gelBtn);
      }

      if (hasTx) {
        const undoBtn = document.createElement("button");
        undoBtn.type = "button";
        undoBtn.className = "nkl-btn nkl-btn-sm";
        undoBtn.dataset.wizardAction = "undo-journal";
        undoBtn.textContent = "Undo in Journal";
        undoBtn.addEventListener("click", () => {
          this.store.openJournalDrawer(true);
          this.store.closeWizardHost();
        });
        actionStrip.appendChild(undoBtn);
      }

      container.appendChild(actionStrip);
    }

    // Preview / result gel bands
    if (sampleLanes.length > 0) {
      const gelBox = document.createElement("div");
      gelBox.className = "nkl-wizard-gel-preview";
      const gelInputs: GelDigestLaneInput[] = sampleLanes.map((l) => ({
        name: l.name,
        fragmentSizesBp: l.fragmentSizesBp,
      }));
      const layout = buildVirtualGelLanes(gelInputs, gelSettings.ladder, {
        gelPercent: gelSettings.percentAgarose,
        bandColor: this.store.getState().uiConfig?.palettes?.gel_band_color,
        width: 520,
        height: 220,
      });
      gelBox.innerHTML =
        `<div class="nkl-wizard-section-title">Virtual Gel Bands (${sampleLanes.length} sample lane${sampleLanes.length === 1 ? "" : "s"})</div>` +
        renderVirtualGelSvg(layout);
      container.appendChild(gelBox);
    }

    // Tables
    const tables = res.tables ?? [];
    for (let tIdx = 0; tIdx < tables.length; tIdx++) {
      const parsed = normalizeResultTable(tables[tIdx], tIdx);
      if (!parsed) continue;
      const tableWrap = document.createElement("div");
      tableWrap.className = "nkl-wizard-table-wrap";
      const maxRows = 50;
      const visibleRows = parsed.rows.slice(0, maxRows);
      tableWrap.innerHTML =
        `<div class="nkl-wizard-section-title">${escapeHtml(parsed.title)} (${parsed.rows.length} rows)</div>` +
        `<div class="nkl-wizard-table-scroll"><table class="nkl-table">` +
        `<thead><tr>${parsed.columns.map((c) => `<th>${escapeHtml(c)}</th>`).join("")}</tr></thead>` +
        `<tbody>${visibleRows
          .map(
            (r) =>
              `<tr>${parsed.columns
                .map((c) => {
                  const val = r[c];
                  const txt = val === undefined || val === null ? "" : typeof val === "object" ? JSON.stringify(val) : String(val);
                  return `<td>${escapeHtml(txt)}</td>`;
                })
                .join("")}</tr>`,
          )
          .join("")}</tbody>` +
        `</table></div>`;
      container.appendChild(tableWrap);
    }

    // Artifacts list
    if (Array.isArray(res.artifacts) && res.artifacts.length > 0) {
      const artBox = document.createElement("div");
      artBox.className = "nkl-wizard-artifacts";
      artBox.innerHTML =
        `<div class="nkl-wizard-section-title">Artifacts (${res.artifacts.length})</div>` +
        `<ul>${res.artifacts
          .map((a) => {
            const path = typeof a.path === "string" ? a.path : JSON.stringify(a);
            const label = typeof a.title === "string" ? `${a.title}: ` : "";
            return `<li>${escapeHtml(label)}<code>${escapeHtml(path)}</code></li>`;
          })
          .join("")}</ul>`;
      container.appendChild(artBox);
    }
  }

  private buildStep3PreviewDom(
    def: WizardDefinitionTS,
    previewResult: WizardRunResultTS | null,
    busy: boolean,
  ): HTMLElement {
    const wrap = document.createElement("div");
    wrap.className = "nkl-wizard-step-body";

    const scalable = isScalablePilotWizard(def.manifest);

    const bar = document.createElement("div");
    bar.className = "nkl-wizard-action-bar";

    const runPreviewBtn = document.createElement("button");
    runPreviewBtn.type = "button";
    runPreviewBtn.className = scalable ? "nkl-btn" : "nkl-btn nkl-btn-primary";
    runPreviewBtn.dataset.wizardAction = "run-preview";
    runPreviewBtn.disabled = busy;
    runPreviewBtn.textContent = busy ? "Running Preview..." : "Run Preview (Dry Run)";
    runPreviewBtn.addEventListener("click", () => {
      void this.runPreview(def);
    });
    bar.appendChild(runPreviewBtn);

    if (scalable) {
      const pilotInput = document.createElement("input");
      pilotInput.type = "text";
      pilotInput.className = "nkl-input nkl-input-sm";
      pilotInput.dataset.wizardPilotInput = "true";
      pilotInput.placeholder = this.resolvePilotTarget(def) ?? "1st target (auto)";
      pilotInput.value = this.pilotTargetOverride;
      pilotInput.style.maxWidth = "170px";
      pilotInput.setAttribute("aria-label", "Pilot target locus or gene");
      pilotInput.addEventListener("input", () => {
        this.pilotTargetOverride = pilotInput.value;
      });

      const pilotBtn = document.createElement("button");
      pilotBtn.type = "button";
      pilotBtn.className = "nkl-btn nkl-btn-primary";
      pilotBtn.dataset.wizardAction = "pilot-one";
      pilotBtn.disabled = busy;
      pilotBtn.textContent = busy ? "Piloting..." : "Pilot 1 Target";
      pilotBtn.addEventListener("click", () => {
        void this.runPilotOne(def);
      });

      bar.append(pilotInput, pilotBtn);
    }
    wrap.appendChild(bar);

    if (scalable) {
      this.renderPilotQcGate(wrap, def, previewResult, busy);
    }

    if (previewResult) {
      this.renderResultSection(wrap, previewResult, "preview");
    } else if (!scalable) {
      const hint = document.createElement("div");
      hint.className = "nkl-empty";
      hint.textContent =
        "Click Run Preview (Dry Run) to simulate products, QC metrics, tables, and virtual gel bands without mutating the workspace.";
      wrap.appendChild(hint);
    }

    const footer = document.createElement("div");
    footer.className = "nkl-wizard-step-footer";
    const backBtn = document.createElement("button");
    backBtn.type = "button";
    backBtn.className = "nkl-btn";
    backBtn.textContent = "← Back: Settings";
    backBtn.addEventListener("click", () => {
      this.store.updateWizardHost({ currentStepIndex: 1 });
    });

    const nextBtn = document.createElement("button");
    nextBtn.type = "button";
    nextBtn.className = "nkl-btn nkl-btn-primary";
    nextBtn.textContent = "Next: Commit & Inspect →";
    nextBtn.addEventListener("click", () => {
      this.store.updateWizardHost({ currentStepIndex: 3 });
    });
    footer.append(backBtn, nextBtn);
    wrap.appendChild(footer);

    return wrap;
  }

  private buildStep4CommitDom(
    def: WizardDefinitionTS,
    runResult: WizardRunResultTS | null,
    busy: boolean,
  ): HTMLElement {
    const wrap = document.createElement("div");
    wrap.className = "nkl-wizard-step-body";

    const scalable = isScalablePilotWizard(def.manifest);
    const previewResult = this.store.getState().wizardHost.previewResult;

    const bar = document.createElement("div");
    bar.className = "nkl-wizard-action-bar";

    if (scalable) {
      const pilotBtn = document.createElement("button");
      pilotBtn.type = "button";
      pilotBtn.className = "nkl-btn";
      pilotBtn.dataset.wizardAction = "pilot-one";
      pilotBtn.disabled = busy;
      pilotBtn.textContent = busy ? "Piloting..." : "Pilot 1 Target";
      pilotBtn.addEventListener("click", () => {
        void this.runPilotOne(def);
      });
      bar.appendChild(pilotBtn);
    }

    const commitBtn = document.createElement("button");
    commitBtn.type = "button";
    commitBtn.className = "nkl-btn nkl-btn-primary";
    commitBtn.dataset.wizardAction = "execute-commit";
    commitBtn.disabled = busy;
    commitBtn.textContent = busy ? "Executing..." : "Execute & Commit";
    commitBtn.addEventListener("click", () => {
      void this.executeCommit(def);
    });
    bar.appendChild(commitBtn);
    wrap.appendChild(bar);

    if (scalable) {
      this.renderPilotQcGate(wrap, def, previewResult, busy);
    }

    if (runResult) {
      this.renderResultSection(wrap, runResult, "commit");

      const constructs = (runResult.constructs ?? []).filter(isSequenceRecordLike) as SequenceRecordTS[];
      if (constructs.length > 0) {
        const openedBox = document.createElement("div");
        openedBox.className = "nkl-wizard-opened-constructs";
        openedBox.innerHTML = `<div class="nkl-wizard-section-title">Opened Constructs (${constructs.length})</div>`;
        const chipList = document.createElement("div");
        chipList.className = "nkl-wizard-construct-chips";
        for (const c of constructs) {
          const btn = document.createElement("button");
          btn.type = "button";
          btn.className = "nkl-btn nkl-btn-sm";
          btn.textContent = `${c.name ?? c.id} (${c.current.length} bp)`;
          btn.addEventListener("click", () => {
            this.store.setActiveConstruct(c.id);
            this.store.closeWizardHost();
          });
          chipList.appendChild(btn);
        }
        openedBox.appendChild(chipList);
        wrap.appendChild(openedBox);
      }
    } else {
      const hint = document.createElement("div");
      hint.className = "nkl-empty";
      hint.textContent =
        "Click Execute & Commit to materialize constructs, record a reversible ChangeJournal transaction, and load gel / plate QC outputs.";
      wrap.appendChild(hint);
    }

    const footer = document.createElement("div");
    footer.className = "nkl-wizard-step-footer";
    const backBtn = document.createElement("button");
    backBtn.type = "button";
    backBtn.className = "nkl-btn";
    backBtn.textContent = "← Back: Preview QC";
    backBtn.addEventListener("click", () => {
      this.store.updateWizardHost({ currentStepIndex: 2 });
    });

    const closeBtn = document.createElement("button");
    closeBtn.type = "button";
    closeBtn.className = "nkl-btn";
    closeBtn.textContent = "Done";
    closeBtn.addEventListener("click", () => {
      this.store.closeWizardHost();
    });
    footer.append(backBtn, closeBtn);
    wrap.appendChild(footer);

    return wrap;
  }

  render(): void {
    const state = this.store.getState();
    const host = state.wizardHost;

    if (!host.open) {
      if (this.renderedKey !== "closed") {
        this.container.innerHTML = "";
        this.renderedKey = "closed";
      }
      this.container.className = "nkl-wizard-modal-root";
      this.container.style.display = "none";
      return;
    }

    this.container.className = "nkl-wizard-modal-root is-open";
    this.container.style.display = "flex";

    const activeId = host.activeWizardId;
    const defMatches = Boolean(host.definition && host.definition.manifest.wizard_id === activeId);

    if (activeId && !defMatches && this.hydratingWizardId !== activeId) {
      void this.hydrateWizard(activeId);
    }

    if (this.suppressInputRerender) {
      // Preserve focus inside active input while updating the Save Defaults disabled flag in Step 2
      const saveBtn = this.container.querySelector<HTMLButtonElement>('[data-wizard-action="save-toml"]');
      if (saveBtn) {
        saveBtn.disabled = Object.keys(host.settingsPatch).length === 0 || host.busy;
      }
      return;
    }

    const constructsKey = state.constructs.map((c) => c.id).join(",");
    const filesKey = String(state.workspaceFiles.length);
    const nextRenderKey = [
      activeId ?? "",
      defMatches ? host.definition?.manifest.version ?? "" : "loading",
      String(host.currentStepIndex),
      String(host.busy),
      host.error ?? "",
      constructsKey,
      filesKey,
      String(this.forceRefreshTick),
      JSON.stringify(host.inputs),
      JSON.stringify(host.settingsPatch),
      host.previewResult ? String(host.previewResult.duration_ms) + host.previewResult.status : "noprev",
      host.runResult ? String(host.runResult.tx_id ?? "") + host.runResult.status : "norun",
    ].join("|");

    if (nextRenderKey === this.renderedKey && this.container.childElementCount > 0) {
      return;
    }
    this.renderedKey = nextRenderKey;

    this.container.innerHTML = "";

    const card = document.createElement("div");
    card.className = "nkl-wizard-modal-card";
    card.setAttribute("role", "dialog");
    card.setAttribute("aria-modal", "true");

    this.container.onclick = (ev: MouseEvent) => {
      if (ev.target === this.container) {
        this.store.closeWizardHost();
      }
    };

    const def = defMatches ? host.definition : null;
    const manifest = def?.manifest ?? null;
    const stepIndex = Math.max(0, Math.min(HOST_STEPS.length - 1, host.currentStepIndex));

    // Header
    const hdr = document.createElement("div");
    hdr.className = "nkl-wizard-modal-hdr";

    const titleGroup = document.createElement("div");
    titleGroup.className = "nkl-wizard-title-group";
    titleGroup.innerHTML =
      `<strong class="nkl-wizard-modal-title">${escapeHtml(manifest?.title ?? activeId ?? "Wizard")}</strong>` +
      (manifest
        ? ` <span class="nkl-badge nkl-wizard-cat-badge is-cat-${escapeHtml(manifest.category)}">${escapeHtml(manifest.category)}</span>` +
          ` <span class="nkl-badge">v${escapeHtml(manifest.version || "0.1.0")}</span>`
        : "");

    const hdrActions = document.createElement("div");
    hdrActions.className = "nkl-wizard-hdr-actions";

    if (manifest && Array.isArray(manifest.examples) && manifest.examples.length > 0 && def) {
      const exSel = document.createElement("select");
      exSel.className = "nkl-select nkl-select-sm nkl-wizard-example-select";
      exSel.setAttribute("aria-label", "Example preset");
      const ph = document.createElement("option");
      ph.value = "";
      ph.textContent = "Fill Example Preset...";
      exSel.appendChild(ph);
      for (let i = 0; i < manifest.examples.length; i++) {
        const opt = document.createElement("option");
        opt.value = String(i);
        opt.textContent = formatExampleLabel(manifest.examples[i], i);
        exSel.appendChild(opt);
      }
      exSel.addEventListener("change", () => {
        if (!exSel.value) return;
        const idx = Number.parseInt(exSel.value, 10);
        if (Number.isInteger(idx)) {
          this.applyExamplePreset(def, idx);
        }
        exSel.value = "";
      });
      hdrActions.appendChild(exSel);
    }

    const closeBtn = document.createElement("button");
    closeBtn.type = "button";
    closeBtn.className = "nkl-btn nkl-btn-sm";
    closeBtn.dataset.wizardAction = "close";
    closeBtn.setAttribute("aria-label", "Close Wizard");
    closeBtn.textContent = "× Close";
    closeBtn.addEventListener("click", () => this.store.closeWizardHost());
    hdrActions.appendChild(closeBtn);

    hdr.append(titleGroup, hdrActions);
    card.appendChild(hdr);

    // 4-step stepper
    const stepper = document.createElement("nav");
    stepper.className = "nkl-wizard-stepper";
    stepper.setAttribute("aria-label", "Wizard steps");
    for (let i = 0; i < HOST_STEPS.length; i++) {
      const step = HOST_STEPS[i];
      const stepBtn = document.createElement("button");
      stepBtn.type = "button";
      stepBtn.className = `nkl-wizard-step-tab${i === stepIndex ? " is-active" : ""}${i < stepIndex ? " is-done" : ""}`;
      stepBtn.dataset.stepIndex = String(i);
      stepBtn.textContent = step.label;
      stepBtn.addEventListener("click", () => {
        this.store.updateWizardHost({ currentStepIndex: i });
      });
      stepper.appendChild(stepBtn);
    }
    card.appendChild(stepper);

    if (host.error) {
      const errBanner = document.createElement("div");
      errBanner.className = "nkl-wizard-error-banner";
      errBanner.textContent = host.error;
      card.appendChild(errBanner);
    }

    const body = document.createElement("div");
    body.className = "nkl-wizard-modal-body";

    if (!def) {
      body.innerHTML = `<div class="nkl-empty">${host.busy ? "Loading wizard definition..." : "No wizard definition loaded."}</div>`;
    } else if (stepIndex === 0) {
      body.appendChild(this.buildStep1InputsDom(def, host.inputs));
    } else if (stepIndex === 1) {
      body.appendChild(this.buildStep2SettingsDom(def, host.settingsPatch));
    } else if (stepIndex === 2) {
      body.appendChild(this.buildStep3PreviewDom(def, host.previewResult, host.busy));
    } else {
      body.appendChild(this.buildStep4CommitDom(def, host.runResult, host.busy));
    }

    card.appendChild(body);
    this.container.appendChild(card);
  }

  destroy(): void {
    this.unsubscribe();
    if (typeof window !== "undefined") {
      window.removeEventListener("keydown", this.onKeyDown);
    }
    this.container.onclick = null;
  }
}

function escapeHtml(text: string): string {
  return text
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}
