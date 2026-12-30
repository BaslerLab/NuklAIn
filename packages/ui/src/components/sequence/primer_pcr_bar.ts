// 2-Click Primer Pair selection & PCR simulation bar.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { DaemonClient } from "../../api/client.ts";
import type { PrimerTS, SequenceRecordTS } from "../../generated/schemas.ts";
import {
  computeGcPct,
  computeRecommendedTa,
  computeSantaLuciaTm,
  POLYMERASE_PRESETS,
} from "../../state/selection_math.ts";
import type { WorkbenchStore } from "../../state/store.ts";
import {
  extractRecordSlice,
  reverseComplementSeq,
} from "../../viewers/sequence_editor.ts";

export function exportPrimersToTsv(
  primers: readonly PrimerTS[],
  constructName = "construct",
): string {
  const header = "Name\tSequence_5to3\tLength_nt\tTm_C\tGC_pct\tPurification\tScale\tNotes";
  const rows = primers.map((p) => {
    const seq = (p.sequence ?? "").toUpperCase();
    const len = seq.length;
    const gc = computeGcPct(seq);
    const tmVal = typeof p.tm === "number" ? p.tm : len >= 2 ? computeSantaLuciaTm(seq) : 0;
    const purif = len > 60 ? "PAGE" : "Desalted";
    const scale = len > 60 ? "25nmol_Ultramer" : "25nmol";
    const note = len > 60 ? `>60 nt (${constructName})` : constructName;
    return `${p.name || p.id}\t${seq}\t${len}\t${tmVal.toFixed(1)}\t${gc.toFixed(1)}\t${purif}\t${scale}\t${note}`;
  });
  return [header, ...rows].join("\n");
}

export interface PrimerPairAmpliconPreview {
  ok: boolean;
  error?: string;
  ampliconLengthBp: number;
  templateSpanBp: number;
  totalTailBp: number;
  forwardPrimer: PrimerTS;
  reversePrimer: PrimerTS;
  minTm: number | null;
  deltaTm: number | null;
  wrapsOrigin: boolean;
  previewSequence: string;
}

function emptyPrimerStub(id: string, strand: 1 | -1): PrimerTS {
  return {
    id,
    name: id,
    start: 0,
    end: 0,
    strand,
    sequence: "",
    tail_len: 0,
    tm: null,
  };
}

function resolvePrimerTm(p: PrimerTS): number | null {
  if (typeof p.tm === "number" && Number.isFinite(p.tm)) {
    return p.tm;
  }
  const alt = (p as { tm_c?: number | null }).tm_c;
  return typeof alt === "number" && Number.isFinite(alt) ? alt : null;
}

function extractFivePrimeTail(
  record: SequenceRecordTS,
  primer: PrimerTS,
): string {
  const tailLen = Math.max(0, primer.tail_len ?? 0);
  if (tailLen === 0) {
    return "";
  }
  const rawSeq = (primer.sequence ?? "").toUpperCase();
  const bindLen = extractRecordSlice(record, primer.start, primer.end).length;
  if (rawSeq.length >= tailLen && rawSeq.length >= bindLen + tailLen) {
    return rawSeq.slice(0, tailLen);
  }
  if (rawSeq.length >= tailLen && bindLen === 0) {
    return rawSeq.slice(0, tailLen);
  }
  return "N".repeat(tailLen);
}

/** Pure calculator computing PCR amplicon size, origin-wrap span, 5' tails, Tm stats, and sequence preview. */
export function computePrimerPairAmplicon(
  record: SequenceRecordTS,
  forwardId: string,
  reverseId: string,
): PrimerPairAmpliconPreview {
  const primers = record.current.primers ?? [];
  const fwd = primers.find((p) => p.id === forwardId);
  const rev = primers.find((p) => p.id === reverseId);

  if (!fwd || !rev) {
    return {
      ok: false,
      error: !fwd && !rev
        ? "Select both forward (+) and reverse (-) primers."
        : !fwd
          ? `Forward primer '${forwardId}' not found.`
          : `Reverse primer '${reverseId}' not found.`,
      ampliconLengthBp: 0,
      templateSpanBp: 0,
      totalTailBp: 0,
      forwardPrimer: fwd ?? emptyPrimerStub(forwardId, 1),
      reversePrimer: rev ?? emptyPrimerStub(reverseId, -1),
      minTm: null,
      deltaTm: null,
      wrapsOrigin: false,
      previewSequence: "",
    };
  }

  if (fwd.strand !== 1 || rev.strand !== -1) {
    return {
      ok: false,
      error: "Forward primer must be on (+) strand and reverse primer on (-) strand.",
      ampliconLengthBp: 0,
      templateSpanBp: 0,
      totalTailBp: 0,
      forwardPrimer: fwd,
      reversePrimer: rev,
      minTm: null,
      deltaTm: null,
      wrapsOrigin: false,
      previewSequence: "",
    };
  }

  const len = Math.max(1, record.current.length);
  const fStart = ((fwd.start % len) + len) % len;
  const rEnd = ((rev.end % len) + len) % len;

  let templateSeq = "";
  let templateSpanBp = 0;
  let wrapsOrigin = false;

  if (record.topology === "linear") {
    if (fwd.start >= rev.end) {
      return {
        ok: false,
        error: "Primers diverge on linear template (forward 5' must precede reverse 5').",
        ampliconLengthBp: 0,
        templateSpanBp: 0,
        totalTailBp: 0,
        forwardPrimer: fwd,
        reversePrimer: rev,
        minTm: null,
        deltaTm: null,
        wrapsOrigin: false,
        previewSequence: "",
      };
    }
    templateSpanBp = rev.end - fwd.start;
    templateSeq = extractRecordSlice(record, fwd.start, rev.end);
  } else {
    if (fStart < rEnd) {
      wrapsOrigin = false;
      templateSpanBp = rEnd - fStart;
      templateSeq = extractRecordSlice(record, fStart, rEnd);
    } else {
      wrapsOrigin = true;
      templateSpanBp = len - fStart + rEnd;
      templateSeq = extractRecordSlice(record, fStart, len) + extractRecordSlice(record, 0, rEnd);
    }
  }

  if (templateSpanBp <= 0) {
    return {
      ok: false,
      error: "Selected primers yield an empty template region.",
      ampliconLengthBp: 0,
      templateSpanBp: 0,
      totalTailBp: 0,
      forwardPrimer: fwd,
      reversePrimer: rev,
      minTm: null,
      deltaTm: null,
      wrapsOrigin,
      previewSequence: "",
    };
  }

  const fwdTail = extractFivePrimeTail(record, fwd);
  const revTail5to3 = extractFivePrimeTail(record, rev);
  const revTailRc = revTail5to3 ? reverseComplementSeq(revTail5to3) : "";
  const totalTailBp = (fwd.tail_len ?? 0) + (rev.tail_len ?? 0);
  const previewSequence = `${fwdTail}${templateSeq}${revTailRc}`;
  const ampliconLengthBp = templateSpanBp + totalTailBp;

  const fwdTm = resolvePrimerTm(fwd);
  const revTm = resolvePrimerTm(rev);
  let minTm: number | null = null;
  let deltaTm: number | null = null;
  if (fwdTm !== null && revTm !== null) {
    minTm = Math.round(Math.min(fwdTm, revTm) * 10) / 10;
    deltaTm = Math.round(Math.abs(fwdTm - revTm) * 10) / 10;
  } else {
    minTm = fwdTm ?? revTm;
  }

  return {
    ok: true,
    ampliconLengthBp,
    templateSpanBp,
    totalTailBp,
    forwardPrimer: fwd,
    reversePrimer: rev,
    minTm,
    deltaTm,
    wrapsOrigin,
    previewSequence,
  };
}

export class PrimerPcrBar {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private rootEl: HTMLElement;
  private fwdSelect: HTMLSelectElement;
  private revSelect: HTMLSelectElement;
  private polymeraseSelect: HTMLSelectElement;
  private taModeSelect: HTMLSelectElement;
  private taInput: HTMLInputElement;
  private dmsoInput: HTMLInputElement;
  private statsEl: HTMLElement;
  private clearBtn: HTMLButtonElement;
  private simulateBtn: HTMLButtonElement;
  private wizardBtn: HTMLButtonElement;
  private exportTsvBtn: HTMLButtonElement;
  private lastPrimersKey: string;
  private busy: boolean;
  private unsubscribe: () => void;

  constructor(container: HTMLElement, store: WorkbenchStore, client: DaemonClient) {
    this.container = container;
    this.store = store;
    this.client = client;
    this.lastPrimersKey = "";
    this.busy = false;

    this.container.innerHTML = "";
    this.rootEl = document.createElement("div");
    this.rootEl.className = "nkl-pcr-bar";
    this.rootEl.setAttribute("role", "region");
    this.rootEl.setAttribute("aria-label", "2-Click Primer Pair PCR");

    const titleEl = document.createElement("span");
    titleEl.className = "nkl-pcr-title";
    titleEl.textContent = "PCR Pair";

    const fwdLabel = document.createElement("label");
    fwdLabel.className = "nkl-pcr-field";
    const fwdTag = document.createElement("span");
    fwdTag.className = "nkl-pcr-tag nkl-pcr-tag-fwd";
    fwdTag.textContent = "Fwd (+)";
    this.fwdSelect = document.createElement("select");
    this.fwdSelect.className = "nkl-strip-select";
    this.fwdSelect.setAttribute("aria-label", "Forward primer");
    this.fwdSelect.addEventListener("change", () => {
      const nextId = this.fwdSelect.value || null;
      const curId = this.store.getState().selectedPrimers.forwardId;
      if (nextId === null && curId) {
        this.store.togglePrimerSelection(curId, 1);
      } else if (nextId && nextId !== curId) {
        this.store.togglePrimerSelection(nextId, 1);
      }
    });
    fwdLabel.append(fwdTag, this.fwdSelect);

    const revLabel = document.createElement("label");
    revLabel.className = "nkl-pcr-field";
    const revTag = document.createElement("span");
    revTag.className = "nkl-pcr-tag nkl-pcr-tag-rev";
    revTag.textContent = "Rev (-)";
    this.revSelect = document.createElement("select");
    this.revSelect.className = "nkl-strip-select";
    this.revSelect.setAttribute("aria-label", "Reverse primer");
    this.revSelect.addEventListener("change", () => {
      const nextId = this.revSelect.value || null;
      const curId = this.store.getState().selectedPrimers.reverseId;
      if (nextId === null && curId) {
        this.store.togglePrimerSelection(curId, -1);
      } else if (nextId && nextId !== curId) {
        this.store.togglePrimerSelection(nextId, -1);
      }
    });
    revLabel.append(revTag, this.revSelect);

    const polyLabel = document.createElement("label");
    polyLabel.className = "nkl-pcr-field";
    const polyTag = document.createElement("span");
    polyTag.className = "nkl-pcr-tag";
    polyTag.textContent = "Pol";
    this.polymeraseSelect = document.createElement("select");
    this.polymeraseSelect.className = "nkl-strip-select nkl-strip-select-sm";
    this.polymeraseSelect.dataset.testid = "pcr-polymerase-select";
    this.polymeraseSelect.setAttribute("aria-label", "PCR Polymerase");
    for (const key of Object.keys(POLYMERASE_PRESETS)) {
      const opt = document.createElement("option");
      opt.value = key;
      opt.textContent = key;
      this.polymeraseSelect.appendChild(opt);
    }
    this.polymeraseSelect.addEventListener("change", () => {
      this.store.setPcrSettings({
        polymerase: this.polymeraseSelect.value as "Q5" | "Phusion" | "Taq" | "Platinum_II",
      });
    });
    polyLabel.append(polyTag, this.polymeraseSelect);

    const taLabel = document.createElement("label");
    taLabel.className = "nkl-pcr-field";
    const taTag = document.createElement("span");
    taTag.className = "nkl-pcr-tag";
    taTag.textContent = "Ta°C";
    this.taModeSelect = document.createElement("select");
    this.taModeSelect.className = "nkl-strip-select nkl-strip-select-sm";
    this.taModeSelect.dataset.testid = "pcr-ta-mode";
    this.taModeSelect.setAttribute("aria-label", "Annealing temperature mode");
    for (const [val, txt] of [
      ["auto", "Auto"],
      ["manual", "Manual"],
    ]) {
      const opt = document.createElement("option");
      opt.value = val;
      opt.textContent = txt;
      this.taModeSelect.appendChild(opt);
    }
    this.taInput = document.createElement("input");
    this.taInput.type = "number";
    this.taInput.className = "nkl-input nkl-pcr-num-input";
    this.taInput.dataset.testid = "pcr-ta-input";
    this.taInput.min = "40";
    this.taInput.max = "75";
    this.taInput.step = "0.5";
    this.taInput.setAttribute("aria-label", "Annealing temperature °C");
    this.taModeSelect.addEventListener("change", () => {
      const mode = this.taModeSelect.value === "manual" ? "manual" : "auto";
      this.store.setPcrSettings({
        annealingTempMode: mode,
        annealingTempC: mode === "manual" ? Number(this.taInput.value) || 60 : null,
      });
    });
    this.taInput.addEventListener("change", () => {
      const num = Number(this.taInput.value);
      if (Number.isFinite(num)) {
        this.store.setPcrSettings({
          annealingTempMode: "manual",
          annealingTempC: Math.max(40, Math.min(75, num)),
        });
      }
    });
    taLabel.append(taTag, this.taModeSelect, this.taInput);

    const dmsoLabel = document.createElement("label");
    dmsoLabel.className = "nkl-pcr-field";
    const dmsoTag = document.createElement("span");
    dmsoTag.className = "nkl-pcr-tag";
    dmsoTag.textContent = "DMSO%";
    this.dmsoInput = document.createElement("input");
    this.dmsoInput.type = "number";
    this.dmsoInput.className = "nkl-input nkl-pcr-num-input";
    this.dmsoInput.dataset.testid = "pcr-dmso-input";
    this.dmsoInput.min = "0";
    this.dmsoInput.max = "10";
    this.dmsoInput.step = "0.5";
    this.dmsoInput.setAttribute("aria-label", "DMSO percentage");
    this.dmsoInput.addEventListener("change", () => {
      const num = Number(this.dmsoInput.value);
      this.store.setPcrSettings({
        dmsoPct: Number.isFinite(num) ? Math.max(0, Math.min(10, num)) : 0,
      });
    });
    dmsoLabel.append(dmsoTag, this.dmsoInput);

    this.statsEl = document.createElement("span");
    this.statsEl.className = "nkl-pcr-stats";

    const actions = document.createElement("div");
    actions.className = "nkl-pcr-actions";

    this.clearBtn = document.createElement("button");
    this.clearBtn.type = "button";
    this.clearBtn.className = "nkl-btn nkl-btn-sm";
    this.clearBtn.textContent = "Clear";
    this.clearBtn.addEventListener("click", () => this.store.clearPrimerSelection());

    this.simulateBtn = document.createElement("button");
    this.simulateBtn.type = "button";
    this.simulateBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary";
    this.simulateBtn.dataset.testid = "pcr-simulate-btn";
    this.simulateBtn.textContent = "Simulate PCR";
    this.simulateBtn.addEventListener("click", () => {
      void this.handleSimulatePcr();
    });

    this.wizardBtn = document.createElement("button");
    this.wizardBtn.type = "button";
    this.wizardBtn.className = "nkl-btn nkl-btn-sm";
    this.wizardBtn.textContent = "Open PCR Wizard...";
    this.wizardBtn.addEventListener("click", () => this.handleOpenWizard());

    this.exportTsvBtn = document.createElement("button");
    this.exportTsvBtn.type = "button";
    this.exportTsvBtn.className = "nkl-btn nkl-btn-sm";
    this.exportTsvBtn.dataset.testid = "pcr-export-tsv";
    this.exportTsvBtn.textContent = "Export .tsv";
    this.exportTsvBtn.title = "Export vendor Oligo Order Sheet (.tsv)";
    this.exportTsvBtn.addEventListener("click", () => this.handleExportOligoTsv());

    actions.append(this.clearBtn, this.simulateBtn, this.exportTsvBtn, this.wizardBtn);
    this.rootEl.append(titleEl, fwdLabel, revLabel, polyLabel, taLabel, dmsoLabel, this.statsEl, actions);
    this.container.appendChild(this.rootEl);

    this.syncFromStore();
    this.unsubscribe = this.store.subscribe(() => this.syncFromStore());
  }

  private getPrimerSequenceForTool(record: SequenceRecordTS, primer: PrimerTS): string {
    if (primer.sequence && primer.sequence.trim().length > 0) {
      return primer.sequence.trim().toUpperCase();
    }
    const len = record.current.length;
    const slice =
      record.topology === "circular" && primer.start > primer.end
        ? extractRecordSlice(record, primer.start, len) + extractRecordSlice(record, 0, primer.end)
        : extractRecordSlice(record, primer.start, primer.end);
    return primer.strand === -1 ? reverseComplementSeq(slice) : slice;
  }

  private handleOpenWizard(): void {
    const rec = this.store.getActiveConstruct();
    const sel = this.store.getState().selectedPrimers;
    const fwd = rec?.current.primers.find((p) => p.id === sel.forwardId) ?? null;
    const rev = rec?.current.primers.find((p) => p.id === sel.reverseId) ?? null;
    this.store.openWizardHost("pcr_primer", {
      inputs: {
        construct: rec?.id ?? "",
        forward_primer_id: fwd?.id ?? "",
        reverse_primer_id: rev?.id ?? "",
        fwd_primer: rec && fwd ? this.getPrimerSequenceForTool(rec, fwd) : "",
        rev_primer: rec && rev ? this.getPrimerSequenceForTool(rec, rev) : "",
      },
    });
  }

  private handleExportOligoTsv(): void {
    const rec = this.store.getActiveConstruct();
    if (!rec || rec.current.primers.length === 0) {
      this.store.pushToast("No primers on active construct to export.", "warning");
      return;
    }
    const tsv = exportPrimersToTsv(rec.current.primers, rec.name || rec.id);
    if (typeof navigator !== "undefined" && navigator.clipboard?.writeText) {
      void navigator.clipboard.writeText(tsv).catch(() => {});
    }
    if (typeof document !== "undefined" && typeof Blob !== "undefined" && typeof URL !== "undefined") {
      try {
        const blob = new Blob([tsv], { type: "text/tab-separated-values;charset=utf-8" });
        const url = URL.createObjectURL(blob);
        const a = document.createElement("a");
        a.href = url;
        a.download = `${rec.id}_oligo_order.tsv`;
        a.click();
        URL.revokeObjectURL(url);
      } catch {
        // Clipboard copy above already succeeded
      }
    }
    const longCount = rec.current.primers.filter((p) => (p.sequence ?? "").length > 60).length;
    this.store.pushToast(
      `Exported ${rec.current.primers.length} primers to ${rec.id}_oligo_order.tsv${longCount > 0 ? ` (${longCount} Ultramer >60 nt)` : ""}.`,
      "ok",
    );
  }

  private async handleSimulatePcr(): Promise<void> {
    if (this.busy) {
      return;
    }
    const rec = this.store.getActiveConstruct();
    const state = this.store.getState();
    const { forwardId, reverseId } = state.selectedPrimers;
    if (!rec || !forwardId || !reverseId) {
      return;
    }

    const preview = computePrimerPairAmplicon(rec, forwardId, reverseId);
    if (!preview.ok) {
      this.store.pushToast(preview.error ?? "Invalid primer pair.", "warning");
      return;
    }

    const fwdSeq = this.getPrimerSequenceForTool(rec, preview.forwardPrimer);
    const revSeq = this.getPrimerSequenceForTool(rec, preview.reversePrimer);
    const productName = `${rec.name}_PCR_${preview.ampliconLengthBp}bp`;
    const pcrCfg = state.pcrSettings;
    const preset = POLYMERASE_PRESETS[pcrCfg.polymerase] ?? POLYMERASE_PRESETS.Q5;
    const fwdTm = computeSantaLuciaTm(fwdSeq, {
      naMm: preset.naMm,
      mgMm: preset.mgMm,
      dntpMm: preset.dntpMm,
      primerConcNm: preset.primerConcNm,
    });
    const revTm = computeSantaLuciaTm(revSeq, {
      naMm: preset.naMm,
      mgMm: preset.mgMm,
      dntpMm: preset.dntpMm,
      primerConcNm: preset.primerConcNm,
    });
    const resolvedTa =
      pcrCfg.annealingTempMode === "manual" && pcrCfg.annealingTempC !== null
        ? pcrCfg.annealingTempC
        : computeRecommendedTa(fwdTm, revTm, pcrCfg.polymerase, pcrCfg.dmsoPct);

    this.busy = true;
    this.simulateBtn.disabled = true;
    this.simulateBtn.textContent = "Running PCR...";

    const pcrToolSettings: Record<string, unknown> = {
      polymerase: pcrCfg.polymerase,
      dmso_pct: pcrCfg.dmsoPct,
      tm_method: pcrCfg.tmMethod,
      salt_correction: pcrCfg.saltCorrection,
      cycles: pcrCfg.cycles,
      phosphorylate_primers: pcrCfg.phosphorylatePrimers,
      ...(pcrCfg.annealingTempMode === "manual" && pcrCfg.annealingTempC !== null
        ? { annealing_temp_c: pcrCfg.annealingTempC }
        : {}),
    };

    try {
      let outRecord: SequenceRecordTS | null = null;
      const toolIds = new Set(state.tools.map((t) => t.tool_id));
      const preferredTool =
        toolIds.has("pcr_amplify") && !toolIds.has("pcr") ? "pcr_amplify" : "pcr";

      try {
        const res = await this.client.invokeTool(
          preferredTool,
          preferredTool === "pcr"
            ? {
                record: rec,
                fwd_primer: fwdSeq,
                rev_primer: revSeq,
                product_name: productName,
              }
            : {
                record: rec,
                fwd_primer: fwdSeq,
                rev_primer: revSeq,
                forward_primer: preview.forwardPrimer,
                reverse_primer: preview.reversePrimer,
                product_name: productName,
              },
          pcrToolSettings,
        );
        const maybeRec =
          (res.output?.record as SequenceRecordTS | undefined) ??
          (res.output?.amplicon as SequenceRecordTS | undefined) ??
          null;
        if (maybeRec && typeof maybeRec.id === "string") {
          outRecord = maybeRec;
        }
      } catch (toolErr) {
        if (preferredTool !== "pcr_amplify" && toolIds.has("pcr_amplify")) {
          const altRes = await this.client.invokeTool(
            "pcr_amplify",
            {
              record: rec,
              forward_primer_id: forwardId,
              reverse_primer_id: reverseId,
              product_name: productName,
            },
            pcrToolSettings,
          );
          outRecord = (altRes.output?.record as SequenceRecordTS | undefined) ?? null;
        } else {
          const wizRes = await this.client.runWizard("pcr_primer", {
            inputs: {
              construct: rec.id,
              fwd_primer: fwdSeq,
              rev_primer: revSeq,
              product_name: productName,
              ...pcrToolSettings,
            },
            settings_patch: pcrToolSettings,
          });
          const first = wizRes.constructs?.[0];
          if (first && typeof first.id === "string") {
            outRecord = first as unknown as SequenceRecordTS;
          } else {
            throw toolErr;
          }
        }
      }

      if (outRecord) {
        this.store.openConstruct(outRecord, { activate: true });
        const existingLanes = this.store.getState().digestPreviewLanes.filter(
          (l) => l.id !== outRecord!.id,
        );
        this.store.setDigestPreviewLanes([
          {
            id: outRecord.id,
            name: `${outRecord.name} (PCR)`,
            fragmentSizesBp: [outRecord.current.length],
          },
          ...existingLanes.slice(0, 3),
        ]);
        this.store.pushToast(
          `PCR amplicon ${outRecord.name} (${outRecord.current.length.toLocaleString()} bp · ${pcrCfg.polymerase} Ta=${resolvedTa.toFixed(1)}°C${pcrCfg.dmsoPct > 0 ? `, ${pcrCfg.dmsoPct}% DMSO` : ""}) generated.`,
          "ok",
        );
      } else {
        this.store.pushToast("PCR simulation finished without returning a construct.", "warning");
      }
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.pushError(`PCR simulation failed: ${msg}`);
    } finally {
      this.busy = false;
      this.simulateBtn.textContent = "Simulate PCR";
      this.syncFromStore();
    }
  }

  private repopulatePrimerSelects(rec: SequenceRecordTS | null): void {
    const primers = rec?.current.primers ?? [];
    const nextKey = rec
      ? `${rec.id}:${primers.map((p) => `${p.id}|${p.name}|${p.strand}|${p.start}-${p.end}|${p.tail_len}`).join(",")}`
      : "none";
    if (nextKey === this.lastPrimersKey) {
      return;
    }
    this.lastPrimersKey = nextKey;

    const rebuild = (selectEl: HTMLSelectElement, strand: 1 | -1, placeholder: string): void => {
      selectEl.innerHTML = "";
      const emptyOpt = document.createElement("option");
      emptyOpt.value = "";
      emptyOpt.textContent = placeholder;
      selectEl.appendChild(emptyOpt);

      for (const p of primers) {
        if (p.strand !== strand) {
          continue;
        }
        const opt = document.createElement("option");
        opt.value = p.id;
        const tm = resolvePrimerTm(p);
        const tmSuffix = tm !== null ? ` (${tm.toFixed(1)}°C)` : "";
        const tailSuffix = (p.tail_len ?? 0) > 0 ? ` +${p.tail_len}` : "";
        opt.textContent = `${p.name}${tailSuffix}${tmSuffix}`;
        selectEl.appendChild(opt);
      }
    };

    rebuild(this.fwdSelect, 1, "— Select Fwd —");
    rebuild(this.revSelect, -1, "— Select Rev —");
  }

  private syncFromStore(): void {
    const state = this.store.getState();
    const rec = this.store.getActiveConstruct();
    const sel = state.selectedPrimers;
    const pcrCfg = state.pcrSettings;
    if (this.polymeraseSelect.value !== pcrCfg.polymerase) {
      this.polymeraseSelect.value = pcrCfg.polymerase;
    }
    if (this.taModeSelect.value !== pcrCfg.annealingTempMode) {
      this.taModeSelect.value = pcrCfg.annealingTempMode;
    }
    if (this.dmsoInput.value !== String(pcrCfg.dmsoPct)) {
      this.dmsoInput.value = String(pcrCfg.dmsoPct);
    }
    this.taInput.disabled = pcrCfg.annealingTempMode === "auto";
    const hasPrimers = Boolean(rec && rec.current.primers.length > 0);
    const hasSelection = Boolean(sel.forwardId || sel.reverseId);

    if (!rec || (!hasPrimers && !hasSelection)) {
      this.rootEl.style.display = "none";
      return;
    }
    this.rootEl.style.display = "flex";

    this.repopulatePrimerSelects(rec);

    const fwdVal = sel.forwardId ?? "";
    const revVal = sel.reverseId ?? "";
    if (this.fwdSelect.value !== fwdVal) {
      this.fwdSelect.value = fwdVal;
    }
    if (this.revSelect.value !== revVal) {
      this.revSelect.value = revVal;
    }

    this.clearBtn.disabled = !hasSelection;
    this.exportTsvBtn.disabled = !hasPrimers;
    this.statsEl.classList.remove("is-error", "is-warn");

    if (sel.forwardId && sel.reverseId) {
      const preview = computePrimerPairAmplicon(rec, sel.forwardId, sel.reverseId);
      if (preview.ok) {
        const preset = POLYMERASE_PRESETS[pcrCfg.polymerase] ?? POLYMERASE_PRESETS.Q5;
        const fSeq = this.getPrimerSequenceForTool(rec, preview.forwardPrimer);
        const rSeq = this.getPrimerSequenceForTool(rec, preview.reversePrimer);
        const fTm = preview.forwardPrimer.tm ?? computeSantaLuciaTm(fSeq, preset);
        const rTm = preview.reversePrimer.tm ?? computeSantaLuciaTm(rSeq, preset);
        const autoTa = computeRecommendedTa(fTm, rTm, pcrCfg.polymerase, pcrCfg.dmsoPct);
        const shownTa =
          pcrCfg.annealingTempMode === "manual" && pcrCfg.annealingTempC !== null
            ? pcrCfg.annealingTempC
            : autoTa;
        if (pcrCfg.annealingTempMode === "auto" || this.taInput.value === "") {
          this.taInput.value = String(shownTa);
        }
        const tailTxt =
          preview.totalTailBp > 0
            ? ` (${preview.templateSpanBp.toLocaleString()} + ${preview.totalTailBp} nt tails)`
            : "";
        const wrapTxt = preview.wrapsOrigin ? " · wraps origin" : "";
        const tmTxt =
          preview.minTm !== null ? ` · min Tm ${preview.minTm.toFixed(1)}°C` : "";
        const dtmTxt =
          preview.deltaTm !== null ? ` · ΔTm ${preview.deltaTm.toFixed(1)}°C` : "";
        const taTxt = ` · Ta ${shownTa.toFixed(1)}°C (${pcrCfg.polymerase})`;
        this.statsEl.textContent = `${preview.ampliconLengthBp.toLocaleString()} bp${tailTxt}${wrapTxt}${tmTxt}${dtmTxt}${taTxt}`;
        if (preview.deltaTm !== null && preview.deltaTm > 5.0) {
          this.statsEl.classList.add("is-warn");
        }
        this.simulateBtn.disabled = this.busy;
      } else {
        this.statsEl.textContent = preview.error ?? "Incompatible primer pair";
        this.statsEl.classList.add("is-error");
        this.simulateBtn.disabled = true;
      }
    } else if (sel.forwardId || sel.reverseId) {
      const chosenId = sel.forwardId ?? sel.reverseId;
      const chosen = rec.current.primers.find((p) => p.id === chosenId);
      const side = sel.forwardId ? "reverse (-)" : "forward (+)";
      this.statsEl.textContent = chosen
        ? `${chosen.name} selected — pick a ${side} primer`
        : `Select a ${side} primer`;
      this.simulateBtn.disabled = true;
    } else {
      this.statsEl.textContent = `${rec.current.primers.length} primers available — click 2 on map or pick Fwd/Rev`;
      this.simulateBtn.disabled = true;
    }
  }

  destroy(): void {
    this.unsubscribe();
    this.container.innerHTML = "";
  }
}
