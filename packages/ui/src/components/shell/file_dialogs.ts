// Modal dialogs for New Sequence, Paste Sequence, and Save As with workspace safety checks.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { DaemonClient, Residue3D } from "../../api/client.ts";
import type { WorkbenchState, WorkbenchStore } from "../../state/store.ts";
import { readBlobAsBase64 } from "./file_explorer.ts";
import { escapeHtml } from "./menu_bar.ts";

export interface SavePathCheck {
  blocked: boolean;
  reason?: string;
  warning?: string;
}

const KNOWN_SAVE_EXTS = [
  ".nkl",
  ".nkl.gz",
  ".json",
  ".gb",
  ".gbk",
  ".genbank",
  ".fa",
  ".fasta",
  ".fna",
  ".embl",
  ".gff3",
];

function hasKnownSaveExt(normPath: string): boolean {
  const low = normPath.toLowerCase();
  return KNOWN_SAVE_EXTS.some((ext) => low.endsWith(ext));
}

export function isUnsafeSavePath(pathStr: string, state: WorkbenchState): SavePathCheck {
  const raw = pathStr.trim();
  if (!raw) {
    return { blocked: true, reason: "Save path must not be empty." };
  }
  if (/[\x00-\x1f]/.test(raw)) {
    return { blocked: true, reason: "Save path contains invalid control characters." };
  }

  let norm = raw.replace(/\\/g, "/");
  const rootNorm = state.workspaceRoot.trim().replace(/\\/g, "/").replace(/\/+$/, "");

  const isAbs = norm.startsWith("/") || /^[A-Za-z]:\//.test(norm);
  if (isAbs) {
    if (rootNorm && rootNorm !== "." && norm.startsWith(`${rootNorm}/`)) {
      norm = norm.slice(rootNorm.length + 1);
    } else {
      return {
        blocked: true,
        reason: "Absolute paths outside the workspace root are forbidden.",
      };
    }
  }

  const segments = norm.split("/").filter((seg) => seg.length > 0 && seg !== ".");
  if (segments.length === 0) {
    return { blocked: true, reason: "Save path must name a target file." };
  }
  if (segments.some((seg) => seg === "..")) {
    return {
      blocked: true,
      reason: "Path traversal (`..`) outside workspace root is forbidden.",
    };
  }
  if (segments.some((seg) => seg.toLowerCase() === "examples")) {
    return {
      blocked: true,
      reason: "Saving into `Examples/` is forbidden (read-only fixtures).",
    };
  }

  const normalizedRel = segments.join("/");
  const activeId = state.activeConstructId ?? state.constructs[0]?.id ?? null;
  const boundPath = activeId ? (state.constructPaths[activeId] ?? null) : null;
  const normalizedBound = boundPath ? boundPath.replace(/\\/g, "/").replace(/^\.\//, "") : null;

  const existingMatch = state.workspaceFiles.some(
    (f) => f.path.replace(/\\/g, "/").replace(/^\.\//, "") === normalizedRel,
  );
  if (existingMatch && normalizedRel !== normalizedBound) {
    return {
      blocked: false,
      warning: `Target "${normalizedRel}" already exists in the workspace and belongs to another file.`,
    };
  }
  if (!hasKnownSaveExt(normalizedRel)) {
    return {
      blocked: false,
      warning: `Path "${normalizedRel}" has no standard extension (.nkl, .gb, .fa, .embl); select an explicit format below.`,
    };
  }
  return { blocked: false };
}

export async function saveActiveConstructToPath(
  store: WorkbenchStore,
  client: DaemonClient,
  targetPath: string,
  format?: string,
): Promise<boolean> {
  const active = store.getActiveConstruct();
  if (!active) {
    const msg = "No active construct to save.";
    store.pushError(msg);
    store.pushToast(msg, "warning");
    return false;
  }

  const check = isUnsafeSavePath(targetPath, store.getState());
  if (check.blocked) {
    const msg = check.reason ?? "Unsafe save path.";
    store.pushError(msg);
    store.pushToast(msg, "error");
    return false;
  }

  try {
    const res = await client.saveSequence(active, targetPath.trim(), format || null);
    store.markConstructSaved(active.id, res.path);
    store.pushToast(`Saved ${active.name || active.id} -> ${res.path}`, "ok");
    void client
      .listWorkspaceFiles()
      .then((wf) => store.setWorkspaceMeta(wf.workspace_root, wf.files))
      .catch(() => {});
    return true;
  } catch (err) {
    const msg = err instanceof Error ? err.message : String(err);
    store.pushError(`Save failed: ${msg}`);
    store.pushToast(`Save failed: ${msg}`, "error");
    return false;
  }
}

async function computeSha256Label(seqUpper: string): Promise<string> {
  const subtle = (globalThis as unknown as { crypto?: Crypto }).crypto?.subtle;
  if (subtle && typeof TextEncoder !== "undefined") {
    try {
      const bytes = new TextEncoder().encode(seqUpper);
      const digest = await subtle.digest("SHA-256", bytes);
      const hex = Array.from(new Uint8Array(digest))
        .map((b) => b.toString(16).padStart(2, "0"))
        .join("");
      return `sha256:${hex}`;
    } catch {
      // Fallback below when WebCrypto digest is unavailable
    }
  }
  return `sha256:${"0".repeat(64)}`;
}

function chunkSequence80(seq: string): string[] {
  if (!seq) {
    return [];
  }
  const chunks: string[] = [];
  for (let i = 0; i < seq.length; i += 80) {
    chunks.push(seq.slice(i, i + 80));
  }
  return chunks;
}

function sanitizeConstructId(rawName: string): string {
  const cleaned = rawName
    .trim()
    .replace(/[^A-Za-z0-9_.-]+/g, "_")
    .replace(/^_+|_+$/g, "");
  return cleaned || `construct_${Date.now()}`;
}

function replaceExtension(filePath: string, format: string): string {
  if (!format || format === "auto") {
    return filePath;
  }
  const extMap: Record<string, string> = {
    nkl: ".nkl",
    "nkl.gz": ".nkl.gz",
    snapgene: ".dna",
    dna: ".dna",
    gb: ".gb",
    genbank: ".gb",
    fa: ".fasta",
    fasta: ".fasta",
    embl: ".embl",
    opencloning: ".oc.json",
  };
  const nextExt = extMap[format];
  if (!nextExt) {
    return filePath;
  }
  const trimmed = filePath.trim();
  if (!trimmed) {
    return `construct${nextExt}`;
  }
  const stripped = trimmed.replace(/\.(nkl\.gz|oc\.json|nkl|json|dna|rna|prot|gbk?|genbank|fasta|fna|fa|embl)$/i, "");
  return `${stripped}${nextExt}`;
}

export class FileDialogsModal {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private renderedMode: null | "new_sequence" | "paste_sequence" | "save_as";
  private renderedConstructId: string | null;
  private unsubscribe: () => void;
  private docKeyHandler: (ev: KeyboardEvent) => void;

  constructor(container: HTMLElement, store: WorkbenchStore, client: DaemonClient) {
    this.container = container;
    this.store = store;
    this.client = client;
    this.renderedMode = null;
    this.renderedConstructId = null;

    this.docKeyHandler = (ev: KeyboardEvent) => {
      if (ev.key === "Escape" && this.store.getState().fileDialogMode !== null) {
        this.store.closeFileDialog();
      }
    };
    if (typeof document !== "undefined") {
      document.addEventListener("keydown", this.docKeyHandler);
    }

    this.unsubscribe = this.store.subscribe(() => this.syncFromStore());
    this.syncFromStore();
  }

  private syncFromStore(): void {
    const state = this.store.getState();
    const mode = state.fileDialogMode;
    const activeId = this.store.getActiveConstruct()?.id ?? null;

    if (mode === null) {
      if (this.renderedMode !== null || this.container.innerHTML !== "") {
        this.container.innerHTML = "";
      }
      this.renderedMode = null;
      this.renderedConstructId = null;
      return;
    }

    if (mode === this.renderedMode && activeId === this.renderedConstructId) {
      return;
    }
    this.renderedMode = mode;
    this.renderedConstructId = activeId;

    if (mode === "new_sequence") {
      this.renderNewSequenceDialog();
    } else if (mode === "paste_sequence") {
      this.renderPasteSequenceDialog();
    } else {
      this.renderSaveAsDialog();
    }
  }

  private createDialogFrame(titleText: string): {
    backdrop: HTMLElement;
    modal: HTMLElement;
    body: HTMLElement;
    footer: HTMLElement;
  } {
    this.container.innerHTML = "";
    const backdrop = document.createElement("div");
    backdrop.className = "nkl-modal-backdrop";
    backdrop.addEventListener("click", (ev) => {
      if (ev.target === backdrop) {
        this.store.closeFileDialog();
      }
    });

    const modal = document.createElement("div");
    modal.className = "nkl-modal nkl-file-dialog-modal";
    modal.setAttribute("role", "dialog");
    modal.setAttribute("aria-modal", "true");
    modal.setAttribute("aria-label", titleText);

    const header = document.createElement("div");
    header.className = "nkl-modal-header";
    header.innerHTML = `<h3 class="nkl-modal-title">${escapeHtml(titleText)}</h3>`;

    const closeBtn = document.createElement("button");
    closeBtn.type = "button";
    closeBtn.className = "nkl-btn nkl-btn-sm";
    closeBtn.textContent = "×";
    closeBtn.setAttribute("aria-label", "Close dialog");
    closeBtn.addEventListener("click", () => this.store.closeFileDialog());
    header.appendChild(closeBtn);

    const body = document.createElement("div");
    body.className = "nkl-modal-body";

    const footer = document.createElement("div");
    footer.className = "nkl-modal-footer";

    modal.append(header, body, footer);
    backdrop.appendChild(modal);
    this.container.appendChild(backdrop);

    return { backdrop, modal, body, footer };
  }

  private renderNewSequenceDialog(): void {
    const { body, footer } = this.createDialogFrame("New Sequence Construct");

    body.innerHTML =
      `<div class="nkl-form-grid">` +
      `<label class="nkl-field"><span>Construct Name</span><input type="text" class="nkl-input" data-field="name" value="new_construct" /></label>` +
      `<label class="nkl-field"><span>Molecule</span><select class="nkl-select" data-field="molecule"><option value="DNA" selected>DNA</option><option value="RNA">RNA</option><option value="PROTEIN">PROTEIN</option></select></label>` +
      `<label class="nkl-field"><span>Topology</span><select class="nkl-select" data-field="topology"><option value="circular" selected>circular</option><option value="linear">linear</option></select></label>` +
      `<label class="nkl-field"><span>Blank Length (bp / aa)</span><input type="number" class="nkl-input" data-field="length" min="1" max="500000" value="1000" /></label>` +
      `</div>` +
      `<label class="nkl-field"><span>Optional Raw Bases / Residues (overrides blank length if non-empty)</span>` +
      `<textarea class="nkl-textarea" data-field="bases" rows="5" placeholder="ATGCGATCGTAGC... (leave empty for blank N/X scaffold)"></textarea></label>` +
      `<div class="nkl-dialog-error" data-role="error" hidden></div>`;

    const cancelBtn = document.createElement("button");
    cancelBtn.type = "button";
    cancelBtn.className = "nkl-btn";
    cancelBtn.textContent = "Cancel";
    cancelBtn.addEventListener("click", () => this.store.closeFileDialog());

    const createBtn = document.createElement("button");
    createBtn.type = "button";
    createBtn.className = "nkl-btn nkl-btn-primary";
    createBtn.textContent = "Create Construct";

    const errEl = body.querySelector('[data-role="error"]') as HTMLElement;
    const nameInput = body.querySelector('[data-field="name"]') as HTMLInputElement;
    const molSelect = body.querySelector('[data-field="molecule"]') as HTMLSelectElement;
    const topoSelect = body.querySelector('[data-field="topology"]') as HTMLSelectElement;
    const lenInput = body.querySelector('[data-field="length"]') as HTMLInputElement;
    const basesInput = body.querySelector('[data-field="bases"]') as HTMLTextAreaElement;

    molSelect.addEventListener("change", () => {
      if (molSelect.value === "PROTEIN") {
        topoSelect.value = "linear";
      }
    });

    createBtn.addEventListener("click", () => {
      void (async () => {
        errEl.hidden = true;
        const name = nameInput.value.trim() || "new_construct";
        const id = sanitizeConstructId(name);
        const molecule = (molSelect.value as "DNA" | "RNA" | "PROTEIN") || "DNA";
        const topology =
          molecule === "PROTEIN"
            ? "linear"
            : ((topoSelect.value as "circular" | "linear") || "circular");
        const rawBases = basesInput.value.replace(/\s+/g, "").toUpperCase();
        let sequence = rawBases;
        if (!sequence) {
          const parsedLen = Math.max(1, Math.min(500_000, Number(lenInput.value) || 1000));
          const filler = molecule === "PROTEIN" ? "X" : "N";
          sequence = filler.repeat(parsedLen);
        }

        createBtn.disabled = true;
        try {
          const sha256 = await computeSha256Label(sequence);
          const nklDoc = {
            schema: "nkl/1.0",
            id,
            name,
            molecule,
            topology,
            current: {
              length: sequence.length,
              sha256,
              seq: chunkSequence80(sequence),
              features: [],
              primers: [],
              structures_3d: [],
            },
            ancestors: {},
            history: [],
          };
          const jsonText = JSON.stringify(nklDoc, null, 2);
          let res;
          if (typeof this.client.importConstruct === "function") {
            res = await this.client.importConstruct({
              content: jsonText,
              format: "nkl",
              name,
            });
          } else {
            const bytes = new TextEncoder().encode(jsonText);
            res = await this.client.openSequenceBase64({
              filename: `${id}.nkl`,
              content_base64: readBlobAsBase64(bytes),
              format: "nkl",
            });
          }
          const residues3d = (res as { residues_3d?: Residue3D[] }).residues_3d;
          this.store.openConstruct(res.record, {
            path: null,
            dirty: true,
            activate: true,
            residues3d,
          });
          this.store.pushToast(`Created ${name} (${sequence.length.toLocaleString()} bp)`, "ok");
          this.store.closeFileDialog();
        } catch (err) {
          errEl.textContent = err instanceof Error ? err.message : String(err);
          errEl.hidden = false;
        } finally {
          createBtn.disabled = false;
        }
      })();
    });

    footer.append(cancelBtn, createBtn);
    nameInput.focus();
  }

  private renderPasteSequenceDialog(): void {
    const { body, footer } = this.createDialogFrame("Paste / Import Sequence");

    body.innerHTML =
      `<div class="nkl-form-grid">` +
      `<label class="nkl-field"><span>Construct Name (optional)</span><input type="text" class="nkl-input" data-field="name" placeholder="pasted_construct" /></label>` +
      `<label class="nkl-field"><span>Format</span><select class="nkl-select" data-field="format">` +
      `<option value="auto" selected>auto-detect</option>` +
      `<option value="fasta">FASTA</option>` +
      `<option value="genbank">GenBank</option>` +
      `<option value="nkl">NKL JSON (.nkl)</option>` +
      `<option value="embl">EMBL</option>` +
      `</select></label>` +
      `</div>` +
      `<label class="nkl-field"><span>Sequence Content (raw bases, FASTA, GenBank, or NKL JSON)</span>` +
      `<textarea class="nkl-textarea nkl-mono-textarea" data-field="content" rows="10" placeholder=">my_plasmid&#10;ATGCGATCG..."></textarea></label>` +
      `<div class="nkl-dialog-error" data-role="error" hidden></div>`;

    const cancelBtn = document.createElement("button");
    cancelBtn.type = "button";
    cancelBtn.className = "nkl-btn";
    cancelBtn.textContent = "Cancel";
    cancelBtn.addEventListener("click", () => this.store.closeFileDialog());

    const importBtn = document.createElement("button");
    importBtn.type = "button";
    importBtn.className = "nkl-btn nkl-btn-primary";
    importBtn.textContent = "Import Sequence";

    const errEl = body.querySelector('[data-role="error"]') as HTMLElement;
    const nameInput = body.querySelector('[data-field="name"]') as HTMLInputElement;
    const fmtSelect = body.querySelector('[data-field="format"]') as HTMLSelectElement;
    const contentArea = body.querySelector('[data-field="content"]') as HTMLTextAreaElement;

    importBtn.addEventListener("click", () => {
      void (async () => {
        errEl.hidden = true;
        const content = contentArea.value;
        if (!content.trim()) {
          errEl.textContent = "Please paste sequence text, FASTA, GenBank, or NKL JSON.";
          errEl.hidden = false;
          return;
        }
        const fmt = fmtSelect.value === "auto" ? null : fmtSelect.value;
        const name = nameInput.value.trim() || null;

        importBtn.disabled = true;
        try {
          let res;
          if (typeof this.client.importConstruct === "function") {
            res = await this.client.importConstruct({ content, format: fmt, name });
          } else {
            const ext = fmt === "genbank" ? "gb" : fmt === "fasta" ? "fa" : fmt === "embl" ? "embl" : "nkl";
            const bytes = new TextEncoder().encode(content);
            res = await this.client.openSequenceBase64({
              filename: `${sanitizeConstructId(name || "pasted")}.${ext}`,
              content_base64: readBlobAsBase64(bytes),
              format: fmt,
            });
          }
          const residues3d = (res as { residues_3d?: Residue3D[] }).residues_3d;
          this.store.openConstruct(res.record, {
            path: null,
            dirty: true,
            activate: true,
            residues3d,
          });
          this.store.pushToast(
            `Imported ${res.record.name || res.record.id} (${res.record.current.length.toLocaleString()} bp)`,
            "ok",
          );
          this.store.closeFileDialog();
        } catch (err) {
          errEl.textContent = err instanceof Error ? err.message : String(err);
          errEl.hidden = false;
        } finally {
          importBtn.disabled = false;
        }
      })();
    });

    footer.append(cancelBtn, importBtn);
    contentArea.focus();
  }

  private renderSaveAsDialog(): void {
    const { body, footer } = this.createDialogFrame("Save Construct As");
    const active = this.store.getActiveConstruct();
    if (!active) {
      body.innerHTML = `<p class="nkl-muted">No active construct is open to save.</p>`;
      const okBtn = document.createElement("button");
      okBtn.type = "button";
      okBtn.className = "nkl-btn";
      okBtn.textContent = "Close";
      okBtn.addEventListener("click", () => this.store.closeFileDialog());
      footer.appendChild(okBtn);
      return;
    }

    const state = this.store.getState();
    const initialPath = state.constructPaths[active.id] || `${sanitizeConstructId(active.id)}.nkl`;

    body.innerHTML =
      `<div class="nkl-dialog-meta">Saving construct <strong>${escapeHtml(active.name || active.id)}</strong> (${active.current.length.toLocaleString()} bp)</div>` +
      `<div class="nkl-form-grid">` +
      `<label class="nkl-field"><span>Workspace Target Path</span><input type="text" class="nkl-input" data-field="path" /></label>` +
      `<label class="nkl-field"><span>Format</span><select class="nkl-select" data-field="format">` +
      `<option value="nkl">NKL JSON (.nkl) — full history</option>` +
      `<option value="snapgene">SnapGene DNA (.dna) — with history</option>` +
      `<option value="gb">GenBank (.gb) — annotations &amp; history</option>` +
      `<option value="fasta">FASTA (.fasta) — sequence only</option>` +
      `<option value="embl">EMBL (.embl)</option>` +
      `<option value="opencloning">OpenCloning JSON (.oc.json) — lineage</option>` +
      `<option value="nkl.gz">Compressed NKL (.nkl.gz)</option>` +
      `</select></label>` +
      `</div>` +
      `<div class="nkl-dialog-error" data-role="error" hidden></div>` +
      `<div class="nkl-dialog-warning" data-role="warning" hidden></div>` +
      `<label class="nkl-toggle-lbl" data-role="overwrite-wrap" hidden><input type="checkbox" data-field="overwrite" /> <span>Confirm overwriting existing workspace file</span></label>`;

    const pathInput = body.querySelector('[data-field="path"]') as HTMLInputElement;
    const fmtSelect = body.querySelector('[data-field="format"]') as HTMLSelectElement;
    const errEl = body.querySelector('[data-role="error"]') as HTMLElement;
    const warnEl = body.querySelector('[data-role="warning"]') as HTMLElement;
    const overwriteWrap = body.querySelector('[data-role="overwrite-wrap"]') as HTMLElement;
    const overwriteChk = body.querySelector('[data-field="overwrite"]') as HTMLInputElement;

    pathInput.value = initialPath;
    if (/\.(dna|rna|prot)$/i.test(initialPath)) {
      fmtSelect.value = "snapgene";
    } else if (/\.gbk?$/i.test(initialPath) || /\.genbank$/i.test(initialPath)) {
      fmtSelect.value = "gb";
    } else if (/\.(fa|fasta|fna)$/i.test(initialPath)) {
      fmtSelect.value = "fasta";
    } else if (/\.oc\.json$/i.test(initialPath)) {
      fmtSelect.value = "opencloning";
    } else if (/\.embl$/i.test(initialPath)) {
      fmtSelect.value = "embl";
    } else if (/\.nkl\.gz$/i.test(initialPath)) {
      fmtSelect.value = "nkl.gz";
    } else {
      fmtSelect.value = "nkl";
    }

    const cancelBtn = document.createElement("button");
    cancelBtn.type = "button";
    cancelBtn.className = "nkl-btn";
    cancelBtn.textContent = "Cancel";
    cancelBtn.addEventListener("click", () => this.store.closeFileDialog());

    const saveBtn = document.createElement("button");
    saveBtn.type = "button";
    saveBtn.className = "nkl-btn nkl-btn-primary";
    saveBtn.textContent = "Save File";

    const validatePath = () => {
      const check = isUnsafeSavePath(pathInput.value, this.store.getState());
      if (check.blocked) {
        errEl.textContent = check.reason ?? "Invalid save path.";
        errEl.hidden = false;
        warnEl.hidden = true;
        overwriteWrap.hidden = true;
        saveBtn.disabled = true;
        return;
      }
      errEl.hidden = true;
      if (check.warning) {
        warnEl.textContent = check.warning;
        warnEl.hidden = false;
        const needsOverwriteAck = check.warning.includes("already exists");
        overwriteWrap.hidden = !needsOverwriteAck;
        saveBtn.disabled = needsOverwriteAck && !overwriteChk.checked;
      } else {
        warnEl.hidden = true;
        overwriteWrap.hidden = true;
        saveBtn.disabled = false;
      }
    };

    fmtSelect.addEventListener("change", () => {
      pathInput.value = replaceExtension(pathInput.value, fmtSelect.value);
      overwriteChk.checked = false;
      validatePath();
    });
    pathInput.addEventListener("input", () => {
      overwriteChk.checked = false;
      validatePath();
    });
    overwriteChk.addEventListener("change", validatePath);

    saveBtn.addEventListener("click", () => {
      void (async () => {
        saveBtn.disabled = true;
        const ok = await saveActiveConstructToPath(
          this.store,
          this.client,
          pathInput.value,
          fmtSelect.value,
        );
        if (ok) {
          this.store.closeFileDialog();
        } else {
          validatePath();
        }
      })();
    });

    footer.append(cancelBtn, saveBtn);
    validatePath();
    pathInput.focus();
  }

  destroy(): void {
    this.unsubscribe();
    if (typeof document !== "undefined") {
      document.removeEventListener("keydown", this.docKeyHandler);
    }
    this.container.innerHTML = "";
  }
}
