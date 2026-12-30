// Interactive 96-well and 384-well Plate QC Heatmap SVG renderer, CSV exporter, and modal.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { WorkbenchStore } from "../../state/store.ts";

export interface PlateWellDatum {
  well: string;
  row: number;
  col: number;
  status: "ok" | "warning" | "error" | "empty";
  label?: string;
  metric?: number | string;
  identity_pct?: number;
  coverage?: number;
  tm?: number;
  construct_id?: string;
  notes?: string;
}

interface NormalizedPlate {
  format: 96 | 384;
  rows: number;
  cols: number;
  wells: PlateWellDatum[];
  wellByCode: Map<string, PlateWellDatum>;
}

const STATUS_COLORS: Record<PlateWellDatum["status"], string> = {
  ok: "#16a34a",
  warning: "#d97706",
  error: "#dc2626",
  empty: "#334155",
};

const STATUS_LABELS: Record<PlateWellDatum["status"], string> = {
  ok: "Passed",
  warning: "Warning",
  error: "Failed",
  empty: "Empty",
};

function rowIndexToLetter(rowIdx: number): string {
  return String.fromCharCode(65 + Math.max(0, Math.min(25, rowIdx)));
}

function normalizeWellStatus(raw: unknown): PlateWellDatum["status"] {
  const s = typeof raw === "string" ? raw.trim().toLowerCase() : "";
  if (s === "ok" || s === "pass" || s === "passed" || s === "success" || s === "valid") {
    return "ok";
  }
  if (s === "warning" || s === "warn" || s === "caution") {
    return "warning";
  }
  if (s === "error" || s === "fail" || s === "failed" || s === "invalid") {
    return "error";
  }
  return "empty";
}

function toFiniteNumber(raw: unknown): number | undefined {
  if (typeof raw === "number" && Number.isFinite(raw)) return raw;
  if (typeof raw === "string" && raw.trim() !== "") {
    const parsed = Number(raw);
    if (Number.isFinite(parsed)) return parsed;
  }
  return undefined;
}

function toOptionalString(raw: unknown): string | undefined {
  if (typeof raw === "string") {
    const t = raw.trim();
    return t.length > 0 ? t : undefined;
  }
  return undefined;
}

function parseRawWellCoords(
  raw: Record<string, unknown>,
  fallbackKey?: string,
): { row: number; col: number } | null {
  const wellStr = typeof raw.well === "string" ? raw.well.trim() : fallbackKey ?? "";
  const match = /^([A-Za-z])\s*0*(\d+)$/.exec(wellStr);
  if (match) {
    const row = match[1].toUpperCase().charCodeAt(0) - 65;
    const col = Number.parseInt(match[2], 10) - 1;
    if (row >= 0 && row < 26 && col >= 0) {
      return { row, col };
    }
  }

  let rowIdx: number | null = null;
  if (typeof raw.row === "string" && /^[A-Za-z]$/.test(raw.row.trim())) {
    rowIdx = raw.row.trim().toUpperCase().charCodeAt(0) - 65;
  } else if (typeof raw.row === "number" && Number.isInteger(raw.row) && raw.row >= 0) {
    rowIdx = raw.row;
  }

  let colIdx: number | null = null;
  if (typeof raw.col === "number" && Number.isInteger(raw.col) && raw.col >= 0) {
    // String row hints backend 1-based col (`row: "A", col: 1`); numeric row matches 0-based `PlateWellDatum`
    if (typeof raw.row === "string" && raw.col >= 1) {
      colIdx = raw.col - 1;
    } else {
      colIdx = raw.col;
    }
  } else if (typeof raw.col === "string" && /^\d+$/.test(raw.col.trim())) {
    const parsed = Number.parseInt(raw.col.trim(), 10);
    colIdx = typeof raw.row === "string" && parsed >= 1 ? parsed - 1 : parsed;
  }

  if (rowIdx !== null && colIdx !== null && rowIdx >= 0 && colIdx >= 0) {
    return { row: rowIdx, col: colIdx };
  }
  return null;
}

function normalizePlateData(plateData: Record<string, unknown> | null | undefined): NormalizedPlate {
  const data = plateData ?? {};
  const rawFormat = data.plate_format ?? data.format ?? data.plate_size ?? data.plateSize;
  const rawRowsMeta = data.rows;
  const rawColsMeta = data.cols;

  const rawEntries: Array<{ key?: string; rec: Record<string, unknown> }> = [];
  if (Array.isArray(data.wells)) {
    for (const item of data.wells) {
      if (item && typeof item === "object") {
        rawEntries.push({ rec: item as Record<string, unknown> });
      }
    }
  } else if (data.wells && typeof data.wells === "object") {
    for (const [key, item] of Object.entries(data.wells as Record<string, unknown>)) {
      if (item && typeof item === "object") {
        rawEntries.push({ key, rec: item as Record<string, unknown> });
      }
    }
  }

  let is384 =
    rawFormat === 384 ||
    rawFormat === "384" ||
    rawFormat === "384-well" ||
    (Array.isArray(rawRowsMeta) && rawRowsMeta.length > 8) ||
    (Array.isArray(rawColsMeta) && rawColsMeta.length > 12) ||
    (typeof rawRowsMeta === "number" && rawRowsMeta > 8) ||
    (typeof rawColsMeta === "number" && rawColsMeta > 12) ||
    rawEntries.length > 96;

  const parsedWells: PlateWellDatum[] = [];
  for (const entry of rawEntries) {
    const coords = parseRawWellCoords(entry.rec, entry.key);
    if (!coords) continue;
    if (coords.row >= 8 || coords.col >= 12) {
      is384 = true;
    }
    const r = coords.row;
    const c = coords.col;
    const code = `${rowIndexToLetter(r)}${c + 1}`;
    const rec = entry.rec;

    const metricRaw = rec.metric ?? rec.score;
    const metric: number | string | undefined =
      typeof metricRaw === "number" || typeof metricRaw === "string" ? metricRaw : undefined;

    const constructId = toOptionalString(rec.construct_id ?? rec.construct ?? rec.construct_name);
    const label = toOptionalString(rec.label ?? rec.construct_name ?? rec.edit ?? constructId);
    let notes = toOptionalString(rec.notes ?? rec.message);
    if (!notes && rec.junction_ok === false) {
      notes = "Junction check flagged";
    }
    if (!notes && typeof rec.edit === "string" && rec.edit.trim() && rec.edit.trim() !== label) {
      notes = rec.edit.trim();
    }

    parsedWells.push({
      well: code,
      row: r,
      col: c,
      status: normalizeWellStatus(rec.status),
      label,
      metric,
      identity_pct: toFiniteNumber(rec.identity_pct ?? rec.identity),
      coverage: toFiniteNumber(rec.coverage),
      tm: toFiniteNumber(rec.tm),
      construct_id: constructId,
      notes,
    });
  }

  const format: 96 | 384 = is384 ? 384 : 96;
  const rows = format === 384 ? 16 : 8;
  const cols = format === 384 ? 24 : 12;

  const wellByCode = new Map<string, PlateWellDatum>();
  for (const pw of parsedWells) {
    if (pw.row >= 0 && pw.row < rows && pw.col >= 0 && pw.col < cols) {
      wellByCode.set(pw.well, pw);
    }
  }

  const grid: PlateWellDatum[] = [];
  for (let r = 0; r < rows; r++) {
    for (let c = 0; c < cols; c++) {
      const code = `${rowIndexToLetter(r)}${c + 1}`;
      const existing = wellByCode.get(code);
      if (existing) {
        grid.push(existing);
      } else {
        const emptyDatum: PlateWellDatum = {
          well: code,
          row: r,
          col: c,
          status: "empty",
        };
        wellByCode.set(code, emptyDatum);
        grid.push(emptyDatum);
      }
    }
  }

  return { format, rows, cols, wells: grid, wellByCode };
}

function buildWellTooltip(w: PlateWellDatum): string {
  const parts: string[] = [`${w.well} (${STATUS_LABELS[w.status]})`];
  if (w.label) parts.push(w.label);
  if (w.metric !== undefined) parts.push(`metric: ${String(w.metric)}`);
  if (w.identity_pct !== undefined) parts.push(`id: ${w.identity_pct.toFixed(1)}%`);
  if (w.coverage !== undefined) parts.push(`cov: ${w.coverage.toFixed(1)}%`);
  if (w.tm !== undefined) parts.push(`Tm: ${w.tm.toFixed(1)}°C`);
  if (w.notes) parts.push(w.notes);
  return parts.join(" · ");
}

/**
 * Pure deterministic SVG renderer supporting both 96-well (8x12 A..H / 1..12)
 * and 384-well (16x24 A..P / 1..24) plates with `data-well` and `data-status` attributes.
 */
export function renderPlateHeatmapSvg(
  plateData: Record<string, unknown>,
  opts: { width?: number; height?: number } = {},
): string {
  const plate = normalizePlateData(plateData);
  const width = Math.max(240, Math.round(opts.width ?? (plate.format === 384 ? 760 : 560)));
  const height = Math.max(160, Math.round(opts.height ?? (plate.format === 384 ? 480 : 360)));

  const padLeft = 36;
  const padTop = 32;
  const padRight = 18;
  const padBottom = 18;

  const gridW = width - padLeft - padRight;
  const gridH = height - padTop - padBottom;
  const cellW = gridW / plate.cols;
  const cellH = gridH / plate.rows;
  const radius = Math.max(3, Math.min(cellW, cellH) * 0.36);

  const parts: string[] = [
    `<svg xmlns="http://www.w3.org/2000/svg" class="nkl-plate-svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" data-plate-format="${plate.format}" role="img" aria-label="${plate.format}-well plate QC heatmap">`,
    `<rect x="1" y="1" width="${width - 2}" height="${height - 2}" rx="10" fill="#0f172a" stroke="#334155" stroke-width="1.5"/>`,
    `<rect x="${padLeft - 4}" y="${padTop - 4}" width="${gridW + 8}" height="${gridH + 8}" rx="6" fill="#1e293b" stroke="#334155" stroke-width="1"/>`,
  ];

  const colFontSize = plate.format === 384 ? 9 : 11;
  for (let c = 0; c < plate.cols; c++) {
    const cx = padLeft + (c + 0.5) * cellW;
    parts.push(
      `<text x="${cx.toFixed(1)}" y="${(padTop - 11).toFixed(1)}" text-anchor="middle" fill="#94a3b8" font-family="ui-monospace, monospace" font-size="${colFontSize}">${c + 1}</text>`,
    );
  }

  for (let r = 0; r < plate.rows; r++) {
    const cy = padTop + (r + 0.5) * cellH + 3.5;
    parts.push(
      `<text x="${(padLeft - 14).toFixed(1)}" y="${cy.toFixed(1)}" text-anchor="middle" fill="#94a3b8" font-family="ui-monospace, monospace" font-size="${colFontSize}">${rowIndexToLetter(r)}</text>`,
    );
  }

  for (const w of plate.wells) {
    const cx = padLeft + (w.col + 0.5) * cellW;
    const cy = padTop + (w.row + 0.5) * cellH;
    const fill = STATUS_COLORS[w.status];
    const stroke = w.status === "empty" ? "#475569" : "#e2e8f0";
    const strokeWidth = w.status === "empty" ? 1 : 1.2;
    const title = buildWellTooltip(w);

    parts.push(
      `<circle class="nkl-plate-well" cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="${radius.toFixed(1)}" ` +
        `fill="${fill}" stroke="${stroke}" stroke-width="${strokeWidth}" ` +
        `data-well="${escapeHtml(w.well)}" data-row="${w.row}" data-col="${w.col}" data-status="${w.status}" ` +
        `tabindex="0" aria-label="${escapeHtml(title)}">` +
        `<title>${escapeHtml(title)}</title>` +
        `</circle>`,
    );
  }

  parts.push("</svg>");
  return parts.join("");
}

function csvCell(value: unknown): string {
  const str = value === undefined || value === null ? "" : String(value);
  if (/[",\r\n]/.test(str)) {
    return `"${str.replace(/"/g, '""')}"`;
  }
  return str;
}

/** Export a 96-well or 384-well QC plate dictionary into deterministic CSV text. */
export function plateToCsv(plateData: Record<string, unknown>): string {
  const plate = normalizePlateData(plateData);
  const lines: string[] = [
    "well,row,col,status,label,construct_id,metric,identity_pct,coverage,tm,notes",
  ];
  for (const w of plate.wells) {
    lines.push(
      [
        csvCell(w.well),
        csvCell(rowIndexToLetter(w.row)),
        csvCell(w.col + 1),
        csvCell(w.status),
        csvCell(w.label),
        csvCell(w.construct_id),
        csvCell(w.metric),
        csvCell(w.identity_pct),
        csvCell(w.coverage),
        csvCell(w.tm),
        csvCell(w.notes),
      ].join(","),
    );
  }
  return lines.join("\n");
}

export class PlateHeatmapModal {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private unsubscribe: () => void;
  private selectedWellCode: string | null = null;
  private lastPlateRef: Record<string, unknown> | null = null;
  private lastOpen = false;
  private readonly onKeyDown: (ev: KeyboardEvent) => void;

  constructor(container: HTMLElement, store: WorkbenchStore) {
    this.container = container;
    this.store = store;

    this.onKeyDown = (ev: KeyboardEvent) => {
      if (ev.key === "Escape" && this.store.getState().plateHeatmap.open) {
        this.store.closePlateHeatmap();
      }
    };
    if (typeof window !== "undefined") {
      window.addEventListener("keydown", this.onKeyDown);
    }

    this.unsubscribe = this.store.subscribe(() => this.render());
    this.render();
  }

  private renderWellInspector(
    inspectorEl: HTMLElement,
    plate: NormalizedPlate,
    wellCode: string | null,
  ): void {
    const datum = wellCode ? plate.wellByCode.get(wellCode) : undefined;
    if (!datum) {
      const firstPopulated = plate.wells.find((w) => w.status !== "empty");
      if (!firstPopulated) {
        inspectorEl.innerHTML =
          `<div class="nkl-plate-inspector-empty">Hover or click any well to inspect QC metrics.</div>`;
        return;
      }
      inspectorEl.innerHTML =
        `<div class="nkl-plate-inspector-empty">Hover or click any well (e.g. <strong>${escapeHtml(firstPopulated.well)}</strong>) to inspect detailed QC metrics.</div>`;
      return;
    }

    const openConstructs = this.store.getState().constructs;
    const matchedConstructId =
      datum.construct_id && openConstructs.some((c) => c.id === datum.construct_id)
        ? datum.construct_id
        : null;

    const metricRows: Array<[string, string]> = [];
    if (datum.label) metricRows.push(["Label", datum.label]);
    if (datum.construct_id) metricRows.push(["Construct", datum.construct_id]);
    if (datum.metric !== undefined) metricRows.push(["Score / Metric", String(datum.metric)]);
    if (datum.identity_pct !== undefined) metricRows.push(["Identity", `${datum.identity_pct.toFixed(1)}%`]);
    if (datum.coverage !== undefined) metricRows.push(["Coverage", `${datum.coverage.toFixed(1)}%`]);
    if (datum.tm !== undefined) metricRows.push(["Tm", `${datum.tm.toFixed(1)} °C`]);
    if (datum.notes) metricRows.push(["Notes", datum.notes]);

    inspectorEl.innerHTML =
      `<div class="nkl-plate-inspector-hdr">` +
      `<strong>Well ${escapeHtml(datum.well)}</strong> ` +
      `<span class="nkl-badge is-status-${datum.status}">${escapeHtml(STATUS_LABELS[datum.status])}</span>` +
      `</div>` +
      (metricRows.length > 0
        ? `<dl class="nkl-plate-inspector-dl">` +
          metricRows
            .map(([k, v]) => `<dt>${escapeHtml(k)}</dt><dd>${escapeHtml(v)}</dd>`)
            .join("") +
          `</dl>`
        : `<div class="nkl-plate-inspector-empty">Empty well — no sample mapped.</div>`) +
      (matchedConstructId
        ? `<div class="nkl-plate-inspector-actions"><button type="button" class="nkl-btn nkl-btn-sm" data-open-construct="${escapeHtml(matchedConstructId)}">Inspect Construct</button></div>`
        : "");

    const openBtn = inspectorEl.querySelector<HTMLButtonElement>("[data-open-construct]");
    openBtn?.addEventListener("click", () => {
      if (matchedConstructId) {
        this.store.setActiveConstruct(matchedConstructId);
        this.store.closePlateHeatmap();
      }
    });
  }

  private downloadCsv(title: string, plateData: Record<string, unknown>): void {
    const csv = plateToCsv(plateData);
    const safeName = title.toLowerCase().replace(/[^a-z0-9]+/g, "_").replace(/^_|_$/g, "") || "plate_qc";
    if (typeof Blob !== "undefined" && typeof URL !== "undefined" && typeof document !== "undefined") {
      try {
        const blob = new Blob([csv], { type: "text/csv;charset=utf-8" });
        const url = URL.createObjectURL(blob);
        const link = document.createElement("a");
        link.href = url;
        link.download = `${safeName}.csv`;
        document.body.appendChild(link);
        link.click();
        link.remove();
        URL.revokeObjectURL(url);
      } catch {
        // Headless fallback handled below via toast
      }
    }
    this.store.pushToast(`Exported ${safeName}.csv`, "ok");
  }

  render(): void {
    const state = this.store.getState().plateHeatmap;

    if (state.plateData !== this.lastPlateRef) {
      this.selectedWellCode = null;
      this.lastPlateRef = state.plateData;
    }

    if (!state.open || !state.plateData) {
      if (this.lastOpen || this.container.innerHTML !== "") {
        this.container.innerHTML = "";
      }
      this.container.className = "nkl-plate-modal-root";
      this.container.style.display = "none";
      this.lastOpen = false;
      return;
    }

    this.lastOpen = true;
    this.container.className = "nkl-plate-modal-root is-open";
    this.container.style.display = "flex";

    const plate = normalizePlateData(state.plateData);
    let okCount = 0;
    let warnCount = 0;
    let errCount = 0;
    let emptyCount = 0;
    for (const w of plate.wells) {
      if (w.status === "ok") okCount++;
      else if (w.status === "warning") warnCount++;
      else if (w.status === "error") errCount++;
      else emptyCount++;
    }

    const svg = renderPlateHeatmapSvg(state.plateData);

    this.container.innerHTML =
      `<div class="nkl-plate-modal-card" role="dialog" aria-modal="true" aria-label="${escapeHtml(state.title)}">` +
      `<div class="nkl-plate-modal-hdr">` +
      `<div class="nkl-plate-modal-title-wrap">` +
      `<strong class="nkl-plate-modal-title">${escapeHtml(state.title || "Plate QC Heatmap")}</strong>` +
      `<span class="nkl-badge">${plate.format}-Well</span>` +
      `</div>` +
      `<div class="nkl-plate-modal-actions">` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-plate-action="csv">Download CSV</button>` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-plate-action="close" aria-label="Close Plate QC">× Close</button>` +
      `</div>` +
      `</div>` +
      `<div class="nkl-plate-summary-bar">` +
      `<span class="nkl-badge is-status-ok">Passed: ${okCount}</span>` +
      `<span class="nkl-badge is-status-warning">Warning: ${warnCount}</span>` +
      `<span class="nkl-badge is-status-error">Failed: ${errCount}</span>` +
      `<span class="nkl-badge is-status-empty">Empty: ${emptyCount}</span>` +
      `<span class="nkl-plate-legend">` +
      `<span class="nkl-plate-legend-dot is-ok"></span> Passed ` +
      `<span class="nkl-plate-legend-dot is-warning"></span> Warning ` +
      `<span class="nkl-plate-legend-dot is-error"></span> Failed ` +
      `<span class="nkl-plate-legend-dot is-empty"></span> Empty` +
      `</span>` +
      `</div>` +
      `<div class="nkl-plate-modal-body">` +
      `<div class="nkl-plate-svg-wrap">${svg}</div>` +
      `<aside class="nkl-plate-inspector"></aside>` +
      `</div>` +
      `</div>`;

    const backdropClick = (ev: MouseEvent) => {
      if (ev.target === this.container) {
        this.store.closePlateHeatmap();
      }
    };
    this.container.onclick = backdropClick;

    const closeBtn = this.container.querySelector<HTMLButtonElement>('[data-plate-action="close"]');
    closeBtn?.addEventListener("click", () => this.store.closePlateHeatmap());

    const csvBtn = this.container.querySelector<HTMLButtonElement>('[data-plate-action="csv"]');
    csvBtn?.addEventListener("click", () => {
      if (state.plateData) {
        this.downloadCsv(state.title || "plate_qc", state.plateData);
      }
    });

    const inspectorEl = this.container.querySelector<HTMLElement>(".nkl-plate-inspector");
    const svgWrap = this.container.querySelector<HTMLElement>(".nkl-plate-svg-wrap");

    if (inspectorEl) {
      this.renderWellInspector(inspectorEl, plate, this.selectedWellCode);
    }

    if (svgWrap && inspectorEl) {
      svgWrap.addEventListener("mouseover", (ev) => {
        const target = (ev.target as Element | null)?.closest("[data-well]");
        const wellCode = target?.getAttribute("data-well");
        if (wellCode) {
          this.renderWellInspector(inspectorEl, plate, wellCode);
        }
      });

      svgWrap.addEventListener("mouseleave", () => {
        this.renderWellInspector(inspectorEl, plate, this.selectedWellCode);
      });

      svgWrap.addEventListener("click", (ev) => {
        const target = (ev.target as Element | null)?.closest("[data-well]");
        const wellCode = target?.getAttribute("data-well");
        if (wellCode) {
          this.selectedWellCode = wellCode;
          for (const el of svgWrap.querySelectorAll("[data-well]")) {
            el.classList.toggle("is-selected", el.getAttribute("data-well") === wellCode);
          }
          this.renderWellInspector(inspectorEl, plate, wellCode);
        }
      });
    }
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
