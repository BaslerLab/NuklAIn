// Bidirectional 1D<->3D codon/residue mapping and 60 FPS Mol*/Canvas 3D viewer.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { SequenceRecordTS, Structure3DRefTS } from "../generated/schemas.ts";
import type { Residue3D } from "../api/client.ts";
import type { WorkbenchStore } from "../state/store.ts";

export interface ResidueMappingMatch {
  structureId: string;
  source: string;
  chain: string;
  resSeq: number;
  codonIndex: number;
  codonOffset: number;
  strand: 1 | -1;
  codonStart: number;
  codonEnd: number;
  wrapsOrigin: boolean;
  key: string;
}

export interface CodonMappingMatch {
  structureId: string;
  source: string;
  chain: string;
  resSeq: number;
  strand: 1 | -1;
  start: number;
  end: number;
  wrapsOrigin: boolean;
  dnaPositions: [number, number, number];
}

function positiveMod(val: number, modulus: number): number {
  return ((val % modulus) + modulus) % modulus;
}

function resolveStructureStrand(
  record: SequenceRecordTS,
  ref: Structure3DRefTS,
  strandOverride?: -1 | 1,
): -1 | 1 {
  if (strandOverride === 1 || strandOverride === -1) {
    return strandOverride;
  }
  const maybeExt = ref as Structure3DRefTS & { strand?: -1 | 1 };
  if (maybeExt.strand === 1 || maybeExt.strand === -1) {
    return maybeExt.strand;
  }
  for (const f of record.current.features) {
    if (f.start === ref.dna_start && f.end === ref.dna_end) {
      return f.strand;
    }
    if (f.id === ref.id || f.qualifiers?.structure_id === ref.id) {
      return f.strand;
    }
  }
  for (const f of record.current.features) {
    if (f.type.toUpperCase() === "CDS" && f.start === ref.dna_start) {
      return f.strand;
    }
  }
  return 1;
}

function computeSpanLength(
  dnaStart: number,
  dnaEnd: number,
  seqLen: number,
  topology: "linear" | "circular",
): number {
  if (seqLen <= 0) {
    return 0;
  }
  if (topology === "circular" && dnaStart > dnaEnd) {
    return seqLen - dnaStart + dnaEnd;
  }
  return Math.max(0, Math.min(seqLen, dnaEnd) - Math.max(0, dnaStart));
}

function isPosInStructureInterval(
  pos: number,
  dnaStart: number,
  dnaEnd: number,
  seqLen: number,
  topology: "linear" | "circular",
): boolean {
  if (topology === "circular" && dnaStart > dnaEnd) {
    return pos >= dnaStart || pos < dnaEnd;
  }
  return pos >= dnaStart && pos < dnaEnd;
}

/** Map a 0-based 1D DNA coordinate to the corresponding 3D residue (`chain:resSeq`). */
export function dnaPosToResidue(
  record: SequenceRecordTS,
  dnaPos: number,
  strandOverride?: -1 | 1,
): ResidueMappingMatch | null {
  const seqLen = record.current.length;
  if (seqLen <= 0 || record.current.structures_3d.length === 0) {
    return null;
  }
  const isCirc = record.topology === "circular";
  const normPos = isCirc ? positiveMod(dnaPos, seqLen) : dnaPos;
  if (!isCirc && (normPos < 0 || normPos >= seqLen)) {
    return null;
  }

  for (const ref of record.current.structures_3d) {
    if (!isPosInStructureInterval(normPos, ref.dna_start, ref.dna_end, seqLen, record.topology)) {
      continue;
    }
    const spanLen = computeSpanLength(ref.dna_start, ref.dna_end, seqLen, record.topology);
    const codonCount = Math.floor(spanLen / 3);
    if (codonCount <= 0) {
      continue;
    }
    const strand = resolveStructureStrand(record, ref, strandOverride);

    if (strand === 1) {
      const offsetBp = isCirc
        ? positiveMod(normPos - ref.dna_start, seqLen)
        : normPos - ref.dna_start;
      if (offsetBp < 0 || offsetBp >= codonCount * 3) {
        continue;
      }
      const codonIndex = Math.floor(offsetBp / 3);
      const codonOffset = offsetBp % 3;
      const codonStart = isCirc
        ? positiveMod(ref.dna_start + codonIndex * 3, seqLen)
        : ref.dna_start + codonIndex * 3;
      const rawEnd = codonStart + 3;
      const wrapsOrigin = isCirc && rawEnd > seqLen;
      const codonEnd = wrapsOrigin ? rawEnd % seqLen : rawEnd;
      const resSeq = ref.residue_offset + codonIndex;
      return {
        structureId: ref.id,
        source: ref.source,
        chain: ref.chain,
        resSeq,
        codonIndex,
        codonOffset,
        strand,
        codonStart,
        codonEnd,
        wrapsOrigin,
        key: `${ref.chain}:${resSeq}`,
      };
    } else {
      // -1 strand reads 5'->3' downward from (dna_end - 1) toward dna_start
      const distFromEnd = isCirc
        ? positiveMod(ref.dna_end - 1 - normPos, seqLen)
        : ref.dna_end - 1 - normPos;
      if (distFromEnd < 0 || distFromEnd >= codonCount * 3) {
        continue;
      }
      const codonIndex = Math.floor(distFromEnd / 3);
      const codonOffset = distFromEnd % 3;
      const codonStart = isCirc
        ? positiveMod(ref.dna_end - (codonIndex + 1) * 3, seqLen)
        : ref.dna_end - (codonIndex + 1) * 3;
      const rawEnd = codonStart + 3;
      const wrapsOrigin = isCirc && rawEnd > seqLen;
      const codonEnd = wrapsOrigin ? rawEnd % seqLen : rawEnd;
      const resSeq = ref.residue_offset + codonIndex;
      return {
        structureId: ref.id,
        source: ref.source,
        chain: ref.chain,
        resSeq,
        codonIndex,
        codonOffset,
        strand,
        codonStart,
        codonEnd,
        wrapsOrigin,
        key: `${ref.chain}:${resSeq}`,
      };
    }
  }

  return null;
}

/** Map a 3D residue `(chain, resSeq)` back to its 3-bp DNA codon span `[start, end)`. */
export function residueToDnaCodon(
  record: SequenceRecordTS,
  chain: string,
  resSeq: number,
  strandOverride?: -1 | 1,
): CodonMappingMatch | null {
  const seqLen = record.current.length;
  if (seqLen <= 0 || record.current.structures_3d.length === 0) {
    return null;
  }
  const isCirc = record.topology === "circular";

  for (const ref of record.current.structures_3d) {
    if (ref.chain !== chain) {
      continue;
    }
    const spanLen = computeSpanLength(ref.dna_start, ref.dna_end, seqLen, record.topology);
    const codonCount = Math.floor(spanLen / 3);
    const codonIndex = resSeq - ref.residue_offset;
    if (codonIndex < 0 || codonIndex >= codonCount) {
      continue;
    }
    const strand = resolveStructureStrand(record, ref, strandOverride);

    if (strand === 1) {
      const codonStart = isCirc
        ? positiveMod(ref.dna_start + codonIndex * 3, seqLen)
        : ref.dna_start + codonIndex * 3;
      const rawEnd = codonStart + 3;
      const wrapsOrigin = isCirc && rawEnd > seqLen;
      const codonEnd = wrapsOrigin ? rawEnd % seqLen : rawEnd;
      const dnaPositions: [number, number, number] = isCirc
        ? [codonStart, positiveMod(codonStart + 1, seqLen), positiveMod(codonStart + 2, seqLen)]
        : [codonStart, codonStart + 1, codonStart + 2];
      return {
        structureId: ref.id,
        source: ref.source,
        chain: ref.chain,
        resSeq,
        strand,
        start: codonStart,
        end: codonEnd,
        wrapsOrigin,
        dnaPositions,
      };
    } else {
      const codonStart = isCirc
        ? positiveMod(ref.dna_end - (codonIndex + 1) * 3, seqLen)
        : ref.dna_end - (codonIndex + 1) * 3;
      const rawEnd = codonStart + 3;
      const wrapsOrigin = isCirc && rawEnd > seqLen;
      const codonEnd = wrapsOrigin ? rawEnd % seqLen : rawEnd;
      const dnaPositions: [number, number, number] = isCirc
        ? [
            positiveMod(ref.dna_end - 1 - codonIndex * 3, seqLen),
            positiveMod(ref.dna_end - 2 - codonIndex * 3, seqLen),
            positiveMod(ref.dna_end - 3 - codonIndex * 3, seqLen),
          ]
        : [
            ref.dna_end - 1 - codonIndex * 3,
            ref.dna_end - 2 - codonIndex * 3,
            ref.dna_end - 3 - codonIndex * 3,
          ];
      return {
        structureId: ref.id,
        source: ref.source,
        chain: ref.chain,
        resSeq,
        strand,
        start: codonStart,
        end: codonEnd,
        wrapsOrigin,
        dnaPositions,
      };
    }
  }
  return null;
}

export interface ProjectedResidue3D {
  residue: Residue3D;
  screenX: number;
  screenY: number;
  depth: number;
  radius: number;
  highlighted: boolean;
  index: number;
}

export function projectResidues3D(
  residues: readonly Residue3D[],
  width: number,
  height: number,
  yawRad: number,
  pitchRad: number,
  zoom: number,
  highlightedKeys: ReadonlySet<string>,
): ProjectedResidue3D[] {
  if (residues.length === 0) {
    return [];
  }
  let cx3 = 0;
  let cy3 = 0;
  let cz3 = 0;
  for (const r of residues) {
    cx3 += r.x;
    cy3 += r.y;
    cz3 += r.z;
  }
  const invN = 1 / residues.length;
  cx3 *= invN;
  cy3 *= invN;
  cz3 *= invN;

  const cosY = Math.cos(yawRad);
  const sinY = Math.sin(yawRad);
  const cosP = Math.cos(pitchRad);
  const sinP = Math.sin(pitchRad);

  const scale = Math.min(width, height) * 0.0175 * zoom;
  const cameraDist = 75;
  const halfW = width * 0.5;
  const halfH = height * 0.5;

  const projected: ProjectedResidue3D[] = [];
  for (let i = 0; i < residues.length; i++) {
    const r = residues[i];
    const rx = r.x - cx3;
    const ry = r.y - cy3;
    const rz = r.z - cz3;

    // Yaw around Y
    const x1 = rx * cosY + rz * sinY;
    const z1 = -rx * sinY + rz * cosY;
    // Pitch around X
    const y2 = ry * cosP - z1 * sinP;
    const z2 = ry * sinP + z1 * cosP;

    const persp = cameraDist / Math.max(12, cameraDist - z2);
    const sx = halfW + x1 * scale * persp;
    const sy = halfH + y2 * scale * persp;
    const key = `${r.chain}:${r.resSeq}`;
    const highlighted = highlightedKeys.has(key);

    projected.push({
      residue: r,
      screenX: sx,
      screenY: sy,
      depth: z2,
      radius: Math.max(2.5, (highlighted ? 6.8 : 4.2) * persp),
      highlighted,
      index: i,
    });
  }
  return projected;
}

function escapeHtml(text: string): string {
  return text
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

function spectrumColor(frac: number): string {
  const hue = Math.round(220 - frac * 200);
  return `hsl(${hue}, 82%, 56%)`;
}

const CHAIN_PALETTE = ["#38BDF8", "#34D399", "#F472B6", "#A78BFA", "#FB923C", "#FACC15"];

type MolstarColorTheme = "spectrum" | "chain" | "depth" | "highlight";

const THEME_LABELS: Record<MolstarColorTheme, string> = {
  spectrum: "Theme: Spectrum",
  chain: "Theme: Chain",
  depth: "Theme: Depth",
  highlight: "Theme: Focus",
};

const THEME_ORDER: readonly MolstarColorTheme[] = ["spectrum", "chain", "depth", "highlight"];

function parsePdbCaAtoms(rawText: string): Residue3D[] {
  const out: Residue3D[] = [];
  const lines = rawText.split(/\r?\n/);
  for (const line of lines) {
    if (!(line.startsWith("ATOM  ") || line.startsWith("HETATM"))) continue;
    const atomName = line.slice(12, 16).trim();
    if (atomName !== "CA") continue;
    const resName = line.slice(17, 20).trim() || "UNK";
    const chain = line.slice(21, 22).trim() || "A";
    const resSeq = Number.parseInt(line.slice(22, 26).trim(), 10);
    const x = Number.parseFloat(line.slice(30, 38).trim());
    const y = Number.parseFloat(line.slice(38, 46).trim());
    const z = Number.parseFloat(line.slice(46, 54).trim());
    if (Number.isFinite(resSeq) && Number.isFinite(x) && Number.isFinite(y) && Number.isFinite(z)) {
      out.push({ x, y, z, resSeq, resName, chain });
    }
  }
  return out;
}

export class MolstarStructureViewer {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private canvas: HTMLCanvasElement;
  private molstarMountEl: HTMLElement;
  private emptyOverlayEl: HTMLElement;
  private linkerDrawerEl: HTMLElement;
  private residueBarEl: HTMLElement;
  private chainBadgeEl: HTMLElement;
  private themePillBtn: HTMLButtonElement;
  private mutateBtn: HTMLButtonElement;
  private hideBtn: HTMLButtonElement;
  private infoEl: HTMLElement;
  private colorTheme: MolstarColorTheme;
  private linkerOpen: boolean;
  private yawRad: number;
  private pitchRad: number;
  private zoom: number;
  private dragging: boolean;
  private dragMoved: boolean;
  private suppressNextClick: boolean;
  private lastX: number;
  private lastY: number;
  private projected: ProjectedResidue3D[];
  private rafPending: boolean;
  private molstarMountedForId: string | null;
  private unsubscribe: () => void;
  private resizeObserver: ResizeObserver | null;

  constructor(container: HTMLElement, store: WorkbenchStore) {
    this.container = container;
    this.store = store;
    this.colorTheme = "spectrum";
    this.linkerOpen = false;
    this.yawRad = 0.55;
    this.pitchRad = 0.35;
    this.zoom = 1.0;
    this.dragging = false;
    this.dragMoved = false;
    this.suppressNextClick = false;
    this.lastX = 0;
    this.lastY = 0;
    this.projected = [];
    this.rafPending = false;
    this.molstarMountedForId = null;

    this.container.innerHTML = "";
    this.container.classList.add("nkl-molstar-viewer");

    const bar = document.createElement("div");
    bar.className = "nkl-subtoolbar nkl-molstar-hdr";

    const titleEl = document.createElement("span");
    titleEl.className = "nkl-subtoolbar-title";
    titleEl.textContent = "3D Structure (Mol*)";

    this.chainBadgeEl = document.createElement("span");
    this.chainBadgeEl.className = "nkl-badge nkl-molstar-chain-badge";
    this.chainBadgeEl.textContent = "No 3D link";

    this.themePillBtn = document.createElement("button");
    this.themePillBtn.type = "button";
    this.themePillBtn.className = "nkl-btn nkl-btn-sm nkl-molstar-theme-pill";
    this.themePillBtn.textContent = THEME_LABELS[this.colorTheme];
    this.themePillBtn.title = "Cycle 3D coloring theme";
    this.themePillBtn.addEventListener("click", () => {
      const idx = THEME_ORDER.indexOf(this.colorTheme);
      this.colorTheme = THEME_ORDER[(idx + 1) % THEME_ORDER.length] ?? "spectrum";
      this.themePillBtn.textContent = THEME_LABELS[this.colorTheme];
      this.scheduleDraw();
    });

    const resetBtn = document.createElement("button");
    resetBtn.type = "button";
    resetBtn.className = "nkl-btn nkl-btn-sm";
    resetBtn.textContent = "Reset Camera";
    resetBtn.addEventListener("click", () => {
      this.yawRad = 0.55;
      this.pitchRad = 0.35;
      this.zoom = 1.0;
      this.scheduleDraw();
    });

    this.mutateBtn = document.createElement("button");
    this.mutateBtn.type = "button";
    this.mutateBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary nkl-molstar-mutate-btn";
    this.mutateBtn.textContent = "Mutate Selected Residue (SDM)...";
    this.mutateBtn.disabled = true;
    this.mutateBtn.addEventListener("click", () => this.openSdmWizard());

    this.infoEl = document.createElement("span");
    this.infoEl.className = "nkl-inline-status";
    this.infoEl.textContent = "Drag to orbit · Wheel to zoom · Click residue for 1D↔3D sync";

    this.hideBtn = document.createElement("button");
    this.hideBtn.type = "button";
    this.hideBtn.className = "nkl-btn nkl-btn-sm nkl-molstar-hide-btn";
    this.hideBtn.textContent = "Hide 3D ×";
    this.hideBtn.title = "Hide 3D Structure panel";
    this.hideBtn.addEventListener("click", () => this.hideMolstarPane());

    bar.append(
      titleEl,
      this.chainBadgeEl,
      this.themePillBtn,
      resetBtn,
      this.mutateBtn,
      this.infoEl,
      this.hideBtn,
    );

    const stage = document.createElement("div");
    stage.className = "nkl-canvas-wrap nkl-molstar-stage";
    this.molstarMountEl = document.createElement("div");
    this.molstarMountEl.className = "nkl-molstar-plugin-mount";
    this.molstarMountEl.hidden = true;
    this.canvas = document.createElement("canvas");
    this.canvas.className = "nkl-canvas";

    this.emptyOverlayEl = document.createElement("div");
    this.emptyOverlayEl.className = "nkl-molstar-empty";
    this.emptyOverlayEl.hidden = true;

    this.linkerDrawerEl = document.createElement("div");
    this.linkerDrawerEl.className = "nkl-molstar-linker";
    this.linkerDrawerEl.hidden = true;

    stage.append(this.molstarMountEl, this.canvas, this.emptyOverlayEl);

    this.residueBarEl = document.createElement("div");
    this.residueBarEl.className = "nkl-molstar-residue-bar";

    this.container.append(bar, stage, this.residueBarEl);
    this.attachEvents();

    this.unsubscribe = this.store.subscribe(() => this.onStoreChange());
    this.resizeObserver =
      typeof ResizeObserver !== "undefined" ? new ResizeObserver(() => this.scheduleDraw()) : null;
    this.resizeObserver?.observe(stage);
    this.onStoreChange();
  }

  private hideMolstarPane(): void {
    this.store.applyUiCommand({ action: "hide_pane", pane: "molstar" });
    const after = this.store.getState().layout;
    if (
      after.paneGroups.molstar === "secondary" &&
      after.activeSecondaryPane === "molstar" &&
      !after.secondaryHidden
    ) {
      this.store.setSecondaryHidden(true);
    } else if (after.activePrimaryPane === "molstar") {
      this.store.setActivePane("circular", "primary");
    }
  }

  private collectHighlightedResidueKeys(): Set<string> {
    const state = this.store.getState();
    const rec = this.store.getActiveConstruct();
    const highlightSet = new Set<string>(state.highlightedResidues);
    if (rec && state.selection) {
      const [s, e] = state.selection;
      const len = rec.current.length;
      const span =
        rec.topology === "circular" && s > e
          ? len - s + e
          : Math.max(0, Math.min(len, e) - Math.max(0, s));
      const maxProbe = Math.min(span, 900);
      for (let off = 0; off < maxProbe; off += 3) {
        const bp = rec.topology === "circular" ? (s + off) % len : s + off;
        const m = dnaPosToResidue(rec, bp);
        if (m) highlightSet.add(m.key);
      }
      if (span <= 3) {
        const m = dnaPosToResidue(rec, s);
        if (m) highlightSet.add(m.key);
      }
    }
    return highlightSet;
  }

  private openSdmWizard(): void {
    const rec = this.store.getActiveConstruct();
    const state = this.store.getState();
    if (!rec) return;
    const highlighted = this.collectHighlightedResidueKeys();
    const primaryResidue = state.highlightedResidues[0] ?? [...highlighted][0] ?? null;
    let resSeq: number | undefined;
    let codonStart: number | undefined = state.selection?.[0];
    if (primaryResidue) {
      const parts = primaryResidue.split(":");
      const chain = parts.length > 1 ? parts[0] : "A";
      const parsedNum = Number.parseInt(parts.length > 1 ? parts[1] : parts[0], 10);
      if (Number.isFinite(parsedNum)) {
        resSeq = parsedNum;
        const codon = residueToDnaCodon(rec, chain, parsedNum);
        if (codon && codonStart === undefined) {
          codonStart = codon.start;
        }
      }
    }
    this.store.openWizardHost("mutagenesis_3d", {
      inputs: {
        construct: rec.id,
        ...(primaryResidue ? { residue: primaryResidue } : {}),
        ...(codonStart !== undefined ? { position_bp: codonStart, mutation_pos: codonStart } : {}),
        ...(resSeq !== undefined ? { residue_index: resSeq } : {}),
      },
    });
  }

  private selectResidue(chain: string, resSeq: number, resName = "RES"): void {
    const rec = this.store.getActiveConstruct();
    if (!rec) return;
    const resKey = `${chain}:${resSeq}`;
    const codon = residueToDnaCodon(rec, chain, resSeq);
    this.store.highlightResidues(
      [resKey],
      codon ? [codon.start, codon.end] : undefined,
    );
    this.infoEl.textContent = codon
      ? `Picked ${resName} ${resKey} -> DNA [${codon.start + 1}..${codon.end}]`
      : `Picked ${resName} ${resKey}`;
  }

  private openResidueContextMenu(
    clientX: number,
    clientY: number,
    chain: string,
    resSeq: number,
  ): void {
    const rec = this.store.getActiveConstruct();
    if (!rec) return;
    const codon = residueToDnaCodon(rec, chain, resSeq);
    this.store.openContextMenu({
      x: clientX,
      y: clientY,
      constructId: rec.id,
      bp: codon ? codon.start : (this.store.getState().selection?.[0] ?? null),
      featureId: null,
      primerId: null,
      enzyme: null,
    });
  }

  private renderEmptyOverlay(rec: SequenceRecordTS | null, residues: readonly Residue3D[]): void {
    if (rec && residues.length > 0) {
      this.emptyOverlayEl.hidden = true;
      return;
    }
    this.emptyOverlayEl.hidden = false;
    const title = rec
      ? `No 3D Cα coordinates linked to ${escapeHtml(rec.name || rec.id)}`
      : "No active construct selected";
    const hint = rec
      ? "Attach PDB Cα coordinates to a coding sequence or open the Tools pane to fold/link a 3D structure."
      : "Open a construct or load the Demo Construct to explore 1D↔3D codon-to-residue mapping.";

    this.emptyOverlayEl.innerHTML =
      `<div class="nkl-molstar-empty-card">` +
      `<div class="nkl-molstar-empty-title">${title}</div>` +
      `<div class="nkl-molstar-empty-hint">${hint}</div>` +
      `<div class="nkl-molstar-empty-actions">` +
      `<button type="button" class="nkl-btn nkl-btn-sm nkl-btn-primary" data-action="link-3d">Link / Fold 3D Structure...</button>` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-action="hide-3d">Hide 3D Panel ×</button>` +
      `</div>` +
      `</div>`;

    const linkBtn = this.emptyOverlayEl.querySelector('[data-action="link-3d"]');
    linkBtn?.addEventListener("click", () => {
      this.linkerOpen = !this.linkerOpen;
      this.renderLinkerDrawer(rec);
    });
    const hideBtn = this.emptyOverlayEl.querySelector('[data-action="hide-3d"]');
    hideBtn?.addEventListener("click", () => this.hideMolstarPane());

    if (this.linkerOpen) {
      this.emptyOverlayEl.querySelector(".nkl-molstar-empty-card")?.appendChild(this.linkerDrawerEl);
      this.renderLinkerDrawer(rec);
    }
  }

  private renderLinkerDrawer(rec: SequenceRecordTS | null): void {
    this.linkerDrawerEl.hidden = !this.linkerOpen;
    if (!this.linkerOpen) return;

    const cds = rec?.current.features.find((f) => f.type.toUpperCase() === "CDS");
    this.linkerDrawerEl.innerHTML =
      `<div class="nkl-molstar-linker-row">` +
      `<label class="nkl-muted">Paste PDB ATOM (CA) lines or jump to Tools:</label>` +
      `<textarea class="nkl-input nkl-molstar-pdb-input" rows="3" placeholder="ATOM      2  CA  MET A   1      ..."></textarea>` +
      `<div class="nkl-molstar-empty-actions">` +
      `<button type="button" class="nkl-btn nkl-btn-sm nkl-btn-primary" data-action="attach-pdb"${rec ? "" : " disabled"}>Attach Cα Coordinates</button>` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-action="open-tools">Open Tools Pane</button>` +
      `</div>` +
      `</div>`;

    const attachBtn = this.linkerDrawerEl.querySelector('[data-action="attach-pdb"]');
    const pdbInput = this.linkerDrawerEl.querySelector(".nkl-molstar-pdb-input") as HTMLTextAreaElement | null;
    attachBtn?.addEventListener("click", () => {
      if (!rec || !pdbInput) return;
      const parsed = parsePdbCaAtoms(pdbInput.value);
      if (parsed.length === 0) {
        this.store.pushToast("No valid PDB CA ATOM lines found.", "warning");
        return;
      }
      const chain = parsed[0]?.chain ?? "A";
      const dnaStart = cds ? cds.start : 0;
      const dnaEnd = cds ? cds.end : Math.min(rec.current.length, parsed.length * 3);
      const updated: SequenceRecordTS = {
        ...rec,
        current: {
          ...rec.current,
          structures_3d: [
            ...rec.current.structures_3d,
            {
              id: `pdb_ca_${Date.now()}`,
              source: "pdb",
              chain,
              dna_start: dnaStart,
              dna_end: dnaEnd,
              residue_offset: parsed[0]?.resSeq ?? 1,
            },
          ],
        },
      };
      this.linkerOpen = false;
      this.store.openConstruct(updated, { residues3d: parsed, activate: true });
      this.store.pushToast(`Linked ${parsed.length} Cα residues on chain ${chain}.`, "ok");
    });

    const toolsBtn = this.linkerDrawerEl.querySelector('[data-action="open-tools"]');
    toolsBtn?.addEventListener("click", () => {
      this.store.setActivePane("tools");
    });
  }

  private renderResidueBar(
    rec: SequenceRecordTS | null,
    residues: readonly Residue3D[],
    highlightSet: ReadonlySet<string>,
  ): void {
    this.residueBarEl.innerHTML = "";
    if (!rec || residues.length === 0) {
      this.residueBarEl.hidden = true;
      return;
    }
    this.residueBarEl.hidden = false;

    const picked: Residue3D[] = [];
    const seen = new Set<string>();
    for (const r of residues) {
      const k = `${r.chain}:${r.resSeq}`;
      if (highlightSet.has(k) && !seen.has(k)) {
        seen.add(k);
        picked.push(r);
      }
    }
    const stride = Math.max(1, Math.floor(residues.length / 8));
    for (let i = 0; i < residues.length && picked.length < 10; i += stride) {
      const r = residues[i];
      const k = `${r.chain}:${r.resSeq}`;
      if (!seen.has(k)) {
        seen.add(k);
        picked.push(r);
      }
    }

    for (const r of picked) {
      const key = `${r.chain}:${r.resSeq}`;
      const isLit = highlightSet.has(key);
      const card = document.createElement("button");
      card.type = "button";
      card.className = `nkl-molstar-res-card${isLit ? " is-highlighted" : ""}`;
      card.dataset.residue = key;
      card.textContent = `${r.resName} ${key}`;
      card.title = `Click to sync DNA codon · Right-click for context menu`;
      card.addEventListener("click", () => this.selectResidue(r.chain, r.resSeq, r.resName));
      card.addEventListener("contextmenu", (ev) => {
        ev.preventDefault();
        this.openResidueContextMenu(ev.clientX, ev.clientY, r.chain, r.resSeq);
      });
      this.residueBarEl.appendChild(card);
    }
  }

  private tryMountExternalMolstar(rec: SequenceRecordTS): boolean {
    const g = globalThis as unknown as {
      window?: {
        molstar?: {
          Viewer?: {
            create?: (el: HTMLElement, opts?: Record<string, unknown>) => Promise<unknown>;
          };
        };
      };
    };
    const createFn = g.window?.molstar?.Viewer?.create;
    if (typeof createFn !== "function") {
      return false;
    }
    if (this.molstarMountedForId === rec.id) {
      return true;
    }
    this.molstarMountedForId = rec.id;
    this.molstarMountEl.hidden = false;
    this.canvas.hidden = true;
    this.emptyOverlayEl.hidden = true;
    void createFn(this.molstarMountEl, { layoutIsExpanded: false, layoutShowControls: false }).catch(
      () => {
        this.molstarMountEl.hidden = true;
        this.canvas.hidden = false;
      },
    );
    return true;
  }

  private onStoreChange(): void {
    const rec = this.store.getActiveConstruct();
    const residues = this.store.getActiveResidues3d();
    const highlightSet = this.collectHighlightedResidueKeys();

    if (rec && residues.length > 0) {
      const chains = [...new Set(residues.map((r) => r.chain))];
      this.chainBadgeEl.textContent = `${rec.name || rec.id} · Chain ${chains.join(",")} (${residues.length} Cα)`;
    } else if (rec) {
      this.chainBadgeEl.textContent = `${rec.name || rec.id} · No 3D link`;
    } else {
      this.chainBadgeEl.textContent = "No construct";
    }

    this.mutateBtn.disabled = !rec || highlightSet.size === 0;
    this.renderResidueBar(rec, residues, highlightSet);

    if (rec && this.tryMountExternalMolstar(rec)) {
      return;
    }
    this.molstarMountEl.hidden = true;
    this.canvas.hidden = false;
    this.renderEmptyOverlay(rec, residues);
    this.scheduleDraw();
  }

  private attachEvents(): void {
    this.canvas.addEventListener(
      "wheel",
      (ev) => {
        ev.preventDefault();
        const factor = ev.deltaY < 0 ? 1.12 : 1 / 1.12;
        this.zoom = Math.max(0.35, Math.min(4.0, this.zoom * factor));
        this.scheduleDraw();
      },
      { passive: false },
    );

    this.canvas.addEventListener("mousedown", (ev) => {
      if (ev.button !== 0) return;
      this.dragging = true;
      this.dragMoved = false;
      this.suppressNextClick = false;
      this.lastX = ev.clientX;
      this.lastY = ev.clientY;
    });

    this.canvas.addEventListener("mousemove", (ev) => {
      if (this.dragging && (ev.buttons & 1) !== 0) {
        const dx = ev.clientX - this.lastX;
        const dy = ev.clientY - this.lastY;
        if (Math.abs(dx) > 2 || Math.abs(dy) > 2) {
          this.dragMoved = true;
        }
        this.yawRad += dx * 0.01;
        this.pitchRad = Math.max(-1.45, Math.min(1.45, this.pitchRad + dy * 0.01));
        this.lastX = ev.clientX;
        this.lastY = ev.clientY;
        this.scheduleDraw();
        return;
      }

      const hit = this.hitTestResidue(ev);
      if (hit) {
        this.infoEl.textContent = `Residue ${hit.residue.resName} ${hit.residue.chain}:${hit.residue.resSeq}`;
      }
    });

    this.canvas.addEventListener("mouseup", (ev) => {
      if (ev.button !== 0) return;
      const wasDrag = this.dragMoved;
      this.dragging = false;
      if (wasDrag) {
        this.suppressNextClick = true;
        return;
      }
      const hit = this.hitTestResidue(ev);
      if (!hit) {
        return;
      }
      this.suppressNextClick = true;
      this.selectResidue(hit.residue.chain, hit.residue.resSeq, hit.residue.resName);
    });

    this.canvas.addEventListener("click", (ev) => {
      if (this.suppressNextClick) {
        this.suppressNextClick = false;
        return;
      }
      const hit = this.hitTestResidue(ev);
      if (!hit) return;
      this.selectResidue(hit.residue.chain, hit.residue.resSeq, hit.residue.resName);
    });

    this.canvas.addEventListener("contextmenu", (ev) => {
      ev.preventDefault();
      const hit = this.hitTestResidue(ev);
      const rec = this.store.getActiveConstruct();
      if (!rec) return;
      if (hit) {
        this.openResidueContextMenu(
          ev.clientX,
          ev.clientY,
          hit.residue.chain,
          hit.residue.resSeq,
        );
      } else {
        this.store.openContextMenu({
          x: ev.clientX,
          y: ev.clientY,
          constructId: rec.id,
          bp: this.store.getState().selection?.[0] ?? null,
          featureId: null,
          primerId: null,
          enzyme: null,
        });
      }
    });
  }

  private hitTestResidue(ev: MouseEvent): ProjectedResidue3D | null {
    const rect = this.canvas.getBoundingClientRect();
    const x = ev.clientX - rect.left;
    const y = ev.clientY - rect.top;
    let best: ProjectedResidue3D | null = null;
    let bestDepth = -Infinity;
    for (const p of this.projected) {
      const d = Math.hypot(x - p.screenX, y - p.screenY);
      if (d <= p.radius + 5 && p.depth > bestDepth) {
        bestDepth = p.depth;
        best = p;
      }
    }
    return best;
  }

  private resolveResidueColor(
    p: ProjectedResidue3D,
    totalCount: number,
    minDepth: number,
    maxDepth: number,
    chains: readonly string[],
  ): string {
    if (p.highlighted) {
      return "#FACC15";
    }
    switch (this.colorTheme) {
      case "chain": {
        const idx = Math.max(0, chains.indexOf(p.residue.chain));
        return CHAIN_PALETTE[idx % CHAIN_PALETTE.length] ?? "#38BDF8";
      }
      case "depth": {
        const span = Math.max(1e-3, maxDepth - minDepth);
        const norm = Math.max(0, Math.min(1, (p.depth - minDepth) / span));
        const light = Math.round(32 + norm * 42);
        return `hsl(198, 80%, ${light}%)`;
      }
      case "highlight": {
        return "#475569";
      }
      case "spectrum":
      default: {
        const nRes = Math.max(1, totalCount - 1);
        return spectrumColor(p.index / nRes);
      }
    }
  }

  scheduleDraw(): void {
    if (this.rafPending) return;
    this.rafPending = true;
    const raf =
      typeof requestAnimationFrame === "function"
        ? requestAnimationFrame
        : (fn: () => void) => setTimeout(fn, 0);
    raf(() => {
      this.rafPending = false;
      this.drawNow();
    });
  }

  drawNow(): void {
    const wrap = this.canvas.parentElement;
    const width = Math.max(260, wrap?.clientWidth || 440);
    const height = Math.max(240, wrap?.clientHeight || 400);
    const dpr = typeof window !== "undefined" ? Math.min(2, window.devicePixelRatio || 1) : 1;

    if (this.canvas.width !== Math.floor(width * dpr) || this.canvas.height !== Math.floor(height * dpr)) {
      this.canvas.width = Math.floor(width * dpr);
      this.canvas.height = Math.floor(height * dpr);
      this.canvas.style.width = `${width}px`;
      this.canvas.style.height = `${height}px`;
    }
    const ctx = this.canvas.getContext("2d");
    if (!ctx) return;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

    const state = this.store.getState();
    const rec = this.store.getActiveConstruct();
    const residues = this.store.getActiveResidues3d();

    ctx.fillStyle = state.theme === "dark" ? "#090E1A" : "#0F172A";
    ctx.fillRect(0, 0, width, height);

    if (!rec || residues.length === 0) {
      this.projected = [];
      return;
    }

    const highlightSet = this.collectHighlightedResidueKeys();
    const proj = projectResidues3D(
      residues,
      width,
      height,
      this.yawRad,
      this.pitchRad,
      this.zoom,
      highlightSet,
    );
    this.projected = proj;

    const chains = [...new Set(residues.map((r) => r.chain))];
    let minDepth = Infinity;
    let maxDepth = -Infinity;
    for (const p of proj) {
      if (p.depth < minDepth) minDepth = p.depth;
      if (p.depth > maxDepth) maxDepth = p.depth;
    }

    // Draw backbone segments first (sorted back-to-front by midpoint depth)
    const segments: Array<{ a: ProjectedResidue3D; b: ProjectedResidue3D; depth: number }> = [];
    for (let i = 0; i + 1 < proj.length; i++) {
      const a = proj[i];
      const b = proj[i + 1];
      if (a.residue.chain === b.residue.chain) {
        segments.push({ a, b, depth: (a.depth + b.depth) * 0.5 });
      }
    }
    segments.sort((u, v) => u.depth - v.depth);

    ctx.lineCap = "round";
    for (const seg of segments) {
      const lit = seg.a.highlighted || seg.b.highlighted;
      ctx.beginPath();
      ctx.moveTo(seg.a.screenX, seg.a.screenY);
      ctx.lineTo(seg.b.screenX, seg.b.screenY);
      ctx.strokeStyle = lit
        ? "#FACC15"
        : this.resolveResidueColor(seg.a, proj.length, minDepth, maxDepth, chains);
      ctx.lineWidth = lit ? 4.2 : 2.6;
      ctx.stroke();
    }

    // Draw C-alpha spheres back-to-front
    const sortedSpheres = [...proj].sort((a, b) => a.depth - b.depth);
    for (const p of sortedSpheres) {
      ctx.beginPath();
      ctx.arc(p.screenX, p.screenY, p.radius, 0, Math.PI * 2);
      ctx.fillStyle = this.resolveResidueColor(p, proj.length, minDepth, maxDepth, chains);
      ctx.fill();
      if (p.highlighted) {
        ctx.strokeStyle = "#FFFFFF";
        ctx.lineWidth = 1.6;
        ctx.stroke();
      }
    }

    // Highlighted label callout
    const firstHighlighted = sortedSpheres.filter((p) => p.highlighted).pop();
    if (firstHighlighted) {
      const r = firstHighlighted.residue;
      ctx.fillStyle = "#FEF08A";
      ctx.font = "bold 11px ui-monospace, monospace";
      ctx.textAlign = "left";
      ctx.fillText(
        `${r.resName} ${r.chain}:${r.resSeq}`,
        firstHighlighted.screenX + 9,
        firstHighlighted.screenY - 6,
      );
    }

    ctx.fillStyle = "#94A3B8";
    ctx.font = "11px ui-monospace, monospace";
    ctx.textAlign = "left";
    ctx.fillText(
      `Chain ${chains.join(",")} · ${residues.length} Cα residues · ${highlightSet.size} synced`,
      12,
      height - 12,
    );
  }

  destroy(): void {
    this.unsubscribe();
    this.resizeObserver?.disconnect();
  }
}
