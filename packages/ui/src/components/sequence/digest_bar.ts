// 2-Click restriction digest preview calculator and contextual Digest Bar component.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { DaemonClient } from "../../api/client.ts";
import type { SequenceRecordTS } from "../../generated/schemas.ts";
import type { DigestGelLaneSpec, WorkbenchStore } from "../../state/store.ts";
import { computeClientDigestSizes } from "../../viewers/gel_viewer.ts";
import {
  COMMON_RESTRICTION_ENZYMES,
  getEffectiveEnzymeSpecs,
  scanRestrictionSitesClient,
  type RestrictionEnzymeSpec,
} from "../../viewers/sequence_editor.ts";

export interface CustomDigestSiteSpec {
  name?: string;
  enzyme?: string;
  site?: string;
  cutTop?: number;
  cutBottom?: number;
  cut_bp?: number;
  strand?: 1 | -1;
}

export type CustomDigestSitesInput =
  | readonly (RestrictionEnzymeSpec | CustomDigestSiteSpec)[]
  | Readonly<Record<string, RestrictionEnzymeSpec | CustomDigestSiteSpec | string>>;

export interface DigestCutDetail {
  enzyme: string;
  cut_bp: number;
  site_start: number;
  site_end: number;
  strand: 1 | -1;
}

export interface DigestPreviewResult {
  ok: boolean;
  error?: string;
  recordId: string;
  topology: "linear" | "circular";
  lengthBp: number;
  enzymes: string[];
  cutCount: number;
  cuts: DigestCutDetail[];
  fragmentSizesBp: number[];
  lanes: DigestGelLaneSpec[];
}

function parseInlineEnzymeSpec(raw: string): RestrictionEnzymeSpec | null {
  if (!raw.includes(":")) {
    return null;
  }
  const parts = raw.split(":").map((p) => p.trim());
  if (parts.length !== 2 && parts.length !== 4) {
    return null;
  }
  const name = parts[0] ?? "";
  const site = (parts[1] ?? "").toUpperCase().replace(/U/g, "T");
  if (!name || !site || !/^[ACGTRYSWKMBDHVN]+$/.test(site)) {
    return null;
  }
  const cutTop = parts.length === 4 ? Number.parseInt(parts[2] ?? "", 10) : Math.floor(site.length / 2);
  const cutBottom =
    parts.length === 4 ? Number.parseInt(parts[3] ?? "", 10) : Math.floor(site.length / 2);
  if (!Number.isFinite(cutTop) || !Number.isFinite(cutBottom)) {
    return null;
  }
  return { name, site, cutTop, cutBottom };
}

function collectCustomSpecs(
  customSites?: CustomDigestSitesInput,
): { specs: RestrictionEnzymeSpec[]; explicitCuts: DigestCutDetail[] } {
  const specs: RestrictionEnzymeSpec[] = [];
  const explicitCuts: DigestCutDetail[] = [];
  if (!customSites) {
    return { specs, explicitCuts };
  }

  const pushItem = (fallbackName: string, item: RestrictionEnzymeSpec | CustomDigestSiteSpec | string) => {
    if (typeof item === "string") {
      const site = item.trim().toUpperCase().replace(/U/g, "T");
      if (fallbackName && site) {
        specs.push({
          name: fallbackName,
          site,
          cutTop: Math.floor(site.length / 2),
          cutBottom: Math.floor(site.length / 2),
        });
      }
      return;
    }
    const name = ("name" in item && item.name ? item.name : "enzyme" in item && item.enzyme ? item.enzyme : fallbackName).trim();
    if (!name) {
      return;
    }
    if (typeof item.site === "string" && item.site.trim()) {
      const site = item.site.trim().toUpperCase().replace(/U/g, "T");
      specs.push({
        name,
        site,
        cutTop: typeof item.cutTop === "number" ? item.cutTop : Math.floor(site.length / 2),
        cutBottom: typeof item.cutBottom === "number" ? item.cutBottom : Math.floor(site.length / 2),
      });
    } else if ("cut_bp" in item && typeof item.cut_bp === "number" && Number.isFinite(item.cut_bp)) {
      explicitCuts.push({
        enzyme: name,
        cut_bp: item.cut_bp,
        site_start: item.cut_bp,
        site_end: item.cut_bp,
        strand: item.strand === -1 ? -1 : 1,
      });
    }
  };

  if (Array.isArray(customSites)) {
    for (const entry of customSites) {
      pushItem("", entry);
    }
  } else {
    for (const [key, val] of Object.entries(customSites)) {
      pushItem(key, val);
    }
  }
  return { specs, explicitCuts };
}

/**
 * Pure 2-click restriction digest preview calculator.
 * Scans armed enzymes across common REBASE specs and optional custom sites,
 * computing cut coordinates, sorted fragment sizes, and virtual gel lanes.
 */
export function computeTwoClickDigestPreview(
  record: SequenceRecordTS,
  armedEnzymes: readonly string[],
  customSites?: CustomDigestSitesInput,
): DigestPreviewResult {
  const len = Math.max(0, record.current.length);
  const enzymes: string[] = [];
  const seenLower = new Set<string>();
  for (const raw of armedEnzymes) {
    const clean = raw.trim();
    if (!clean) continue;
    const inline = parseInlineEnzymeSpec(clean);
    const displayName = inline ? inline.name : clean;
    const low = displayName.toLowerCase();
    if (!seenLower.has(low)) {
      seenLower.add(low);
      enzymes.push(displayName);
    }
  }

  const uncutLane: DigestGelLaneSpec = {
    id: `${record.id}_uncut`,
    name: `${record.name || record.id} (Uncut)`,
    fragmentSizesBp: len > 0 ? [len] : [],
  };

  if (enzymes.length === 0 || len === 0) {
    return {
      ok: false,
      error: len === 0 ? "Construct sequence is empty." : "Arm 1 or 2 restriction enzymes to preview digest.",
      recordId: record.id,
      topology: record.topology,
      lengthBp: len,
      enzymes,
      cutCount: 0,
      cuts: [],
      fragmentSizesBp: len > 0 ? [len] : [],
      lanes: len > 0 ? [uncutLane] : [],
    };
  }

  const specByLower = new Map<string, RestrictionEnzymeSpec>();
  for (const spec of COMMON_RESTRICTION_ENZYMES) {
    specByLower.set(spec.name.toLowerCase(), spec);
  }
  for (const spec of getEffectiveEnzymeSpecs(undefined, "all")) {
    specByLower.set(spec.name.toLowerCase(), spec);
  }
  const { specs: customSpecs, explicitCuts } = collectCustomSpecs(customSites);
  for (const spec of customSpecs) {
    specByLower.set(spec.name.toLowerCase(), spec);
  }
  for (const raw of armedEnzymes) {
    const inline = parseInlineEnzymeSpec(raw.trim());
    if (inline) {
      specByLower.set(inline.name.toLowerCase(), inline);
    }
  }

  const activeSpecs: RestrictionEnzymeSpec[] = [];
  for (const name of enzymes) {
    const found = specByLower.get(name.toLowerCase());
    if (found) {
      activeSpecs.push(found);
    }
  }

  const scanned = activeSpecs.length > 0 ? scanRestrictionSitesClient(record, activeSpecs) : [];
  const wantedLower = new Set(enzymes.map((e) => e.toLowerCase()));
  const cuts: DigestCutDetail[] = [];
  const seenCutKey = new Set<string>();

  for (const hit of scanned) {
    if (!wantedLower.has(hit.enzyme.toLowerCase())) continue;
    const normCut = ((hit.cut_bp % len) + len) % len;
    const k = `${hit.enzyme.toLowerCase()}@${normCut}`;
    if (!seenCutKey.has(k)) {
      seenCutKey.add(k);
      cuts.push({
        enzyme: hit.enzyme,
        cut_bp: normCut,
        site_start: hit.site_start,
        site_end: hit.site_end,
        strand: hit.strand,
      });
    }
  }

  for (const hit of explicitCuts) {
    if (!wantedLower.has(hit.enzyme.toLowerCase())) continue;
    const normCut = ((hit.cut_bp % len) + len) % len;
    const k = `${hit.enzyme.toLowerCase()}@${normCut}`;
    if (!seenCutKey.has(k)) {
      seenCutKey.add(k);
      cuts.push({
        enzyme: hit.enzyme,
        cut_bp: normCut,
        site_start: hit.site_start,
        site_end: hit.site_end,
        strand: hit.strand,
      });
    }
  }

  cuts.sort((a, b) => a.cut_bp - b.cut_bp || a.enzyme.localeCompare(b.enzyme));

  const rawSizes = computeClientDigestSizes(
    len,
    record.topology,
    cuts.map((c) => c.cut_bp),
  );
  const fragmentSizesBp = [...rawSizes].sort((a, b) => b - a);
  const digestLabel = enzymes.join(" + ");
  const digestLane: DigestGelLaneSpec = {
    id: `${record.id}_digest_${enzymes.join("_")}`,
    name: `${record.name || record.id} (${digestLabel})`,
    fragmentSizesBp,
  };

  return {
    ok: true,
    recordId: record.id,
    topology: record.topology,
    lengthBp: len,
    enzymes,
    cutCount: cuts.length,
    cuts,
    fragmentSizesBp,
    lanes: [uncutLane, digestLane],
  };
}

export class RestrictionDigestBar {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private rootEl: HTMLElement;
  private enzymesWrapEl: HTMLElement;
  private statsEl: HTMLElement;
  private gelBtn: HTMLButtonElement;
  private ligateBtn: HTMLButtonElement;
  private clearBtn: HTMLButtonElement;
  private busy: boolean;
  private unsubscribe: () => void;
  private openFragBtn: HTMLButtonElement;
  private saveFragBtn: HTMLButtonElement;
  private saveFmtSelect: HTMLSelectElement;
  private fragSelectEl: HTMLSelectElement;
  private fragTableWrapEl: HTMLElement;

  constructor(container: HTMLElement, store: WorkbenchStore, client: DaemonClient) {
    this.container = container;
    this.store = store;
    this.client = client;
    this.busy = false;

    this.container.innerHTML = "";
    this.rootEl = document.createElement("div");
    this.rootEl.className = "nkl-digest-bar";
    this.rootEl.setAttribute("role", "region");
    this.rootEl.setAttribute("aria-label", "2-Click Restriction Digest");

    const titleEl = document.createElement("span");
    titleEl.className = "nkl-digest-title";
    titleEl.textContent = "Digest Armed";

    this.enzymesWrapEl = document.createElement("div");
    this.enzymesWrapEl.className = "nkl-digest-enzymes";

    this.statsEl = document.createElement("span");
    this.statsEl.className = "nkl-digest-stats";

    const actionsEl = document.createElement("div");
    actionsEl.className = "nkl-digest-actions";

    this.gelBtn = document.createElement("button");
    this.gelBtn.type = "button";
    this.gelBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary nkl-digest-gel-btn";
    this.gelBtn.textContent = "Simulate Gel";
    this.gelBtn.addEventListener("click", () => this.handleSimulateGel());

    this.ligateBtn = document.createElement("button");
    this.ligateBtn.type = "button";
    this.ligateBtn.className = "nkl-btn nkl-btn-sm nkl-digest-ligate-btn";
    this.ligateBtn.textContent = "Cut & Ligate";
    this.ligateBtn.addEventListener("click", () => void this.handleCutAndLigate());

    this.openFragBtn = document.createElement("button");
    this.openFragBtn.type = "button";
    this.openFragBtn.className = "nkl-btn nkl-btn-sm nkl-digest-open-frag-btn";
    this.openFragBtn.textContent = "Open Fragment";
    this.openFragBtn.title = "Digest and open the selected linear restriction fragment as a tab";
    this.openFragBtn.addEventListener("click", () => void this.handleOpenSelectedFragment());

    this.fragSelectEl = document.createElement("select");
    this.fragSelectEl.className = "nkl-strip-select nkl-strip-select-sm nkl-digest-frag-select";
    this.fragSelectEl.setAttribute("aria-label", "Select digest fragment");

    this.saveFmtSelect = document.createElement("select");
    this.saveFmtSelect.className = "nkl-strip-select nkl-strip-select-sm nkl-digest-fmt-select";
    this.saveFmtSelect.setAttribute("aria-label", "Fragment export format");
    for (const [val, label] of [
      ["nkl", ".nkl (Full)"],
      ["snapgene", ".dna (SnapGene)"],
      ["gb", ".gb (GenBank)"],
      ["fasta", ".fasta"],
    ]) {
      const opt = document.createElement("option");
      opt.value = val;
      opt.textContent = label;
      this.saveFmtSelect.appendChild(opt);
    }

    this.saveFragBtn = document.createElement("button");
    this.saveFragBtn.type = "button";
    this.saveFragBtn.className = "nkl-btn nkl-btn-sm nkl-digest-save-frag-btn";
    this.saveFragBtn.textContent = "Save Fragment(s)...";
    this.saveFragBtn.title = "Save digested fragment(s) to workspace with inherited annotations";
    this.saveFragBtn.addEventListener("click", () => void this.handleSaveFragments());

    this.clearBtn = document.createElement("button");
    this.clearBtn.type = "button";
    this.clearBtn.className = "nkl-btn nkl-btn-sm nkl-digest-clear-btn";
    this.clearBtn.textContent = "Clear";
    this.clearBtn.addEventListener("click", () => this.store.clearArmedDigest());

    this.fragTableWrapEl = document.createElement("div");
    this.fragTableWrapEl.className = "nkl-digest-frag-table";

    actionsEl.append(
      this.gelBtn,
      this.ligateBtn,
      this.fragSelectEl,
      this.openFragBtn,
      this.saveFmtSelect,
      this.saveFragBtn,
      this.clearBtn,
    );
    this.rootEl.append(titleEl, this.enzymesWrapEl, this.statsEl, actionsEl, this.fragTableWrapEl);
    this.container.appendChild(this.rootEl);

    this.unsubscribe = this.store.subscribe(() => this.syncFromStore());
    this.syncFromStore();
  }

  private handleSimulateGel(): void {
    const rec = this.store.getActiveConstruct();
    const armed = this.store.getState().armedDigestEnzymes;
    if (!rec || armed.length === 0) {
      return;
    }
    const preview = computeTwoClickDigestPreview(rec, armed);
    this.store.setDigestPreviewLanes(preview.lanes);
    this.store.setActivePane("gel");
    const fragText = preview.fragmentSizesBp.map((bp) => `${bp.toLocaleString()} bp`).join(", ");
    this.store.pushToast(
      `Virtual Gel: ${preview.enzymes.join(" + ")} -> ${preview.fragmentSizesBp.length} fragment(s) (${fragText})`,
      "ok",
    );
  }

  private async handleCutAndLigate(): Promise<void> {
    if (this.busy) {
      return;
    }
    const rec = this.store.getActiveConstruct();
    const armed = this.store.getState().armedDigestEnzymes;
    if (!rec || armed.length === 0) {
      return;
    }
    const preview = computeTwoClickDigestPreview(rec, armed);
    this.busy = true;
    this.ligateBtn.disabled = true;
    this.ligateBtn.textContent = "Digesting...";

    try {
      const res = await this.client.invokeTool("digest", {
        record: rec,
        enzymes: preview.enzymes,
      });
      const out = (res.output ?? {}) as Record<string, unknown>;
      const frags = Array.isArray(out.fragments)
        ? (out.fragments as Array<{ length?: number; length_bp?: number; record?: SequenceRecordTS }>)
        : [];
      const sizes = frags
        .map((f) => Number(f.length ?? f.length_bp ?? 0))
        .filter((n) => Number.isFinite(n) && n > 0)
        .sort((a, b) => b - a);
      const effectiveSizes = sizes.length > 0 ? sizes : preview.fragmentSizesBp;
      this.store.setDigestPreviewLanes([
        {
          id: `${rec.id}_uncut`,
          name: `${rec.name || rec.id} (Uncut)`,
          fragmentSizesBp: [rec.current.length],
        },
        {
          id: `${rec.id}_digest_${preview.enzymes.join("_")}`,
          name: `${rec.name || rec.id} (${preview.enzymes.join(" + ")})`,
          fragmentSizesBp: effectiveSizes,
        },
      ]);
      const fragSummary = effectiveSizes.map((s) => `${s.toLocaleString()} bp`).join(", ");
      this.store.pushToast(
        `Digest complete (${preview.enzymes.join(" + ")}): ${effectiveSizes.length} fragment(s) [${fragSummary}]`,
        "ok",
      );
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.setDigestPreviewLanes(preview.lanes);
      this.store.pushToast(
        `Client digest preview ready (${preview.fragmentSizesBp.map((s) => `${s.toLocaleString()} bp`).join(", ")}; daemon: ${msg})`,
        "warning",
      );
    } finally {
      this.busy = false;
      this.ligateBtn.textContent = "Cut & Ligate";
      this.syncFromStore();
    }
  }

  private async handleOpenSelectedFragment(explicitIdx?: number): Promise<void> {
    if (this.busy) {
      return;
    }
    const rec = this.store.getActiveConstruct();
    const armed = this.store.getState().armedDigestEnzymes;
    if (!rec || armed.length === 0) {
      return;
    }
    const preview = computeTwoClickDigestPreview(rec, armed);
    const wantedIdx = explicitIdx ?? Number(this.fragSelectEl.value || 0);
    this.busy = true;
    this.openFragBtn.disabled = true;
    this.openFragBtn.textContent = "Opening...";

    try {
      const res = await this.client.invokeTool("digest", {
        record: rec,
        enzymes: preview.enzymes,
      });
      const out = (res.output ?? {}) as Record<string, unknown>;
      const frags = Array.isArray(out.fragments)
        ? (out.fragments as Array<{ length?: number; length_bp?: number; record?: SequenceRecordTS }>)
        : [];
      const sorted = [...frags].sort(
        (a, b) => Number(b.length ?? b.length_bp ?? 0) - Number(a.length ?? a.length_bp ?? 0),
      );
      const chosen = sorted[wantedIdx] ?? sorted.find((f) => Boolean(f.record));
      const topRec = chosen?.record;
      if (topRec) {
        const linearRec: SequenceRecordTS = { ...topRec, topology: "linear" };
        this.store.openConstruct(linearRec, { activate: true, dirty: true });
        this.store.setActivePane("map", "primary");
        this.store.pushToast(
          `Opened linear digest fragment ${linearRec.name || linearRec.id} (${linearRec.current.length.toLocaleString()} bp)`,
          "ok",
        );
      } else {
        this.store.pushToast("No digested fragment record returned.", "warning");
      }
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.pushToast(`Digest fragment failed: ${msg}`, "error");
    } finally {
      this.busy = false;
      this.openFragBtn.textContent = "Open Fragment";
      this.syncFromStore();
    }
  }

  private async handleSaveFragments(): Promise<void> {
    if (this.busy) {
      return;
    }
    const rec = this.store.getActiveConstruct();
    const armed = this.store.getState().armedDigestEnzymes;
    if (!rec || armed.length === 0) {
      return;
    }
    const preview = computeTwoClickDigestPreview(rec, armed);
    const fmt = this.saveFmtSelect.value || "nkl";
    const ext = fmt === "snapgene" ? ".dna" : `.${fmt}`;
    const stem = `${rec.id}_${preview.enzymes.join("_")}`;
    this.busy = true;
    this.saveFragBtn.disabled = true;
    this.saveFragBtn.textContent = "Saving...";
    try {
      const res = await this.client.invokeTool("digest", {
        record: rec,
        enzymes: preview.enzymes,
      });
      const out = (res.output ?? {}) as Record<string, unknown>;
      const frags = Array.isArray(out.fragments)
        ? (out.fragments as Array<{ length?: number; record?: SequenceRecordTS }>)
        : [];
      const validFrags = frags.filter((f) => Boolean(f.record));
      if (validFrags.length === 0) {
        this.store.pushToast("No fragment records available to save.", "warning");
        return;
      }
      const savedPaths: string[] = [];
      for (let i = 0; i < validFrags.length; i++) {
        const fragRec = validFrags[i]!.record!;
        const bp = fragRec.current.length;
        const outPath = `${stem}_frag${i + 1}_${bp}bp${ext}`;
        const saved = await this.client.saveSequence({
          record: fragRec,
          path: outPath,
          format: fmt,
        });
        savedPaths.push(saved.path || outPath);
      }
      const wf = await this.client.listWorkspaceFiles().catch(() => null);
      if (wf) {
        this.store.setWorkspaceMeta(wf.workspace_root, wf.files);
      }
      this.store.pushToast(
        `Saved ${savedPaths.length} fragment(${fmt}): ${savedPaths.join(", ")}`,
        "ok",
      );
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.pushToast(`Save fragments failed: ${msg}`, "error");
    } finally {
      this.busy = false;
      this.saveFragBtn.textContent = "Save Fragment(s)...";
      this.syncFromStore();
    }
  }

  private syncFromStore(): void {
    const state = this.store.getState();
    const armed = state.armedDigestEnzymes;
    if (armed.length === 0) {
      this.rootEl.hidden = true;
      this.rootEl.style.display = "none";
      return;
    }
    this.rootEl.hidden = false;
    this.rootEl.style.display = "flex";

    const rec = this.store.getActiveConstruct();
    this.enzymesWrapEl.innerHTML = "";
    const preview = rec ? computeTwoClickDigestPreview(rec, armed) : null;

    for (const enz of armed) {
      const cuts = preview ? preview.cuts.filter((c) => c.enzyme.toLowerCase() === enz.toLowerCase()) : [];
      const chip = document.createElement("button");
      chip.type = "button";
      chip.className = "nkl-digest-chip";
      chip.dataset.enzyme = enz;
      const posLabel =
        cuts.length === 0
          ? "0 cuts"
          : cuts.length <= 2
            ? cuts.map((c) => `${c.cut_bp + 1}`).join(",")
            : `${cuts.length} cuts`;
      chip.textContent = `${enz} (${posLabel}) ×`;
      chip.title = `Click to remove ${enz} from digest`;
      chip.addEventListener("click", () => this.store.disarmDigestEnzyme(enz));
      this.enzymesWrapEl.appendChild(chip);
    }

    if (!rec || !preview) {
      this.statsEl.textContent = "No active construct loaded.";
      this.gelBtn.disabled = true;
      this.ligateBtn.disabled = true;
      this.openFragBtn.disabled = true;
      this.saveFragBtn.disabled = true;
      this.fragSelectEl.innerHTML = "";
      this.fragTableWrapEl.innerHTML = "";
      return;
    }

    this.gelBtn.disabled = false;
    this.ligateBtn.disabled = this.busy;
    this.openFragBtn.disabled = this.busy;
    this.saveFragBtn.disabled = this.busy;

    const prevFragIdx = this.fragSelectEl.value;
    this.fragSelectEl.innerHTML = "";
    preview.fragmentSizesBp.forEach((bp, idx) => {
      const opt = document.createElement("option");
      opt.value = String(idx);
      opt.textContent = `#${idx + 1}: ${bp.toLocaleString()} bp`;
      this.fragSelectEl.appendChild(opt);
    });
    if (prevFragIdx && Number(prevFragIdx) < preview.fragmentSizesBp.length) {
      this.fragSelectEl.value = prevFragIdx;
    }

    if (preview.cutCount === 0) {
      this.statsEl.textContent = `No cut sites found (${rec.current.length.toLocaleString()} bp ${rec.topology})`;
    } else if (preview.cutCount === 1 && rec.topology === "circular") {
      this.statsEl.textContent = `1 cut (linearized): ${preview.fragmentSizesBp[0]?.toLocaleString() ?? rec.current.length} bp`;
    } else {
      const frags = preview.fragmentSizesBp.map((bp) => `${bp.toLocaleString()} bp`).join(" + ");
      this.statsEl.textContent = `${preview.fragmentSizesBp.length} fragments: ${frags}`;
    }

    this.fragTableWrapEl.innerHTML = "";
    if (preview.cuts.length > 0 && preview.fragmentSizesBp.length > 1) {
      for (let i = 0; i < Math.min(8, preview.fragmentSizesBp.length); i++) {
        const bp = preview.fragmentSizesBp[i]!;
        const pill = document.createElement("button");
        pill.type = "button";
        pill.className = "nkl-digest-frag-pill";
        pill.textContent = `Frag #${i + 1}: ${bp.toLocaleString()} bp`;
        pill.title = "Open this digested fragment in a new linear tab (retains annotations & primers)";
        pill.addEventListener("click", () => void this.handleOpenSelectedFragment(i));
        this.fragTableWrapEl.appendChild(pill);
      }
    }
  }

  destroy(): void {
    this.unsubscribe();
    this.container.innerHTML = "";
  }
}
