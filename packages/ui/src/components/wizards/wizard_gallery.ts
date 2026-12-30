// Wizard Gallery panel for browsing, filtering, and launching guided cloning and QC wizards.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { DaemonClient } from "../../api/client.ts";
import type { WizardDefinitionTS, WizardManifestTS } from "../../generated/schemas.ts";
import type { WorkbenchStore } from "../../state/store.ts";

const WIZARD_CATEGORIES = [
  "all",
  "cloning",
  "pcr",
  "editing",
  "verification",
  "campaign",
  "custom",
] as const;

type CategoryFilter = (typeof WIZARD_CATEGORIES)[number];

const CATEGORY_LABELS: Record<CategoryFilter, string> = {
  all: "All",
  cloning: "Cloning",
  pcr: "PCR",
  editing: "Editing",
  verification: "Verification",
  campaign: "Campaign",
  custom: "Custom",
};

function normalizeCatalogItem(raw: unknown): WizardManifestTS | null {
  if (!raw || typeof raw !== "object") return null;
  const obj = raw as Record<string, unknown>;
  const nested =
    obj.manifest && typeof obj.manifest === "object"
      ? (obj.manifest as Record<string, unknown>)
      : null;

  const src = nested ? { ...obj, ...nested } : obj;
  const wizardId = typeof src.wizard_id === "string" ? src.wizard_id.trim() : "";
  if (!wizardId) return null;

  const rawCat = typeof src.category === "string" ? src.category.trim().toLowerCase() : "custom";
  const category: WizardManifestTS["category"] =
    rawCat === "cloning" ||
    rawCat === "pcr" ||
    rawCat === "editing" ||
    rawCat === "verification" ||
    rawCat === "campaign" ||
    rawCat === "custom"
      ? rawCat
      : "custom";

  const rawDriver = typeof src.driver === "string" ? src.driver.trim() : "builtin";
  const driver: WizardManifestTS["driver"] = rawDriver === "pipeline" ? "pipeline" : "builtin";

  return {
    wizard_id: wizardId,
    title: typeof src.title === "string" && src.title.trim() ? src.title.trim() : wizardId,
    category,
    summary: typeof src.summary === "string" ? src.summary : "",
    version: typeof src.version === "string" && src.version.trim() ? src.version.trim() : "0.1.0",
    icon: typeof src.icon === "string" ? src.icon : "wand",
    driver,
    handler: typeof src.handler === "string" ? src.handler : null,
    steps: Array.isArray(src.steps) ? (src.steps as WizardManifestTS["steps"]) : [],
    fields: Array.isArray(src.fields) ? (src.fields as WizardManifestTS["fields"]) : [],
    pipeline: Array.isArray(src.pipeline) ? (src.pipeline as WizardManifestTS["pipeline"]) : [],
    outputs: Array.isArray(src.outputs) ? (src.outputs as WizardManifestTS["outputs"]) : [],
    tags: Array.isArray(src.tags) ? src.tags.map((t) => String(t)) : [],
    examples: Array.isArray(src.examples) ? (src.examples as WizardManifestTS["examples"]) : [],
  };
}

export class WizardGalleryPanel {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private unsubscribe: () => void;
  private activeCategory: CategoryFilter = "all";
  private query = "";
  private loadingCatalog = false;
  private initialFetchAttempted = false;
  private destroyed = false;
  private loadError: string | null = null;
  private tabsEl: HTMLElement;
  private statusEl: HTMLElement;
  private gridEl: HTMLElement;
  private refreshBtn: HTMLButtonElement;

  constructor(container: HTMLElement, store: WorkbenchStore, client: DaemonClient) {
    this.container = container;
    this.store = store;
    this.client = client;

    this.container.innerHTML = "";
    this.container.classList.add("nkl-wizard-gallery");

    const header = document.createElement("div");
    header.className = "nkl-subtoolbar nkl-wizard-gallery-hdr";

    const title = document.createElement("span");
    title.className = "nkl-subtoolbar-title";
    title.textContent = "Wizards Gallery";

    const searchInput = document.createElement("input");
    searchInput.type = "search";
    searchInput.className = "nkl-input nkl-input-sm nkl-wizard-search";
    searchInput.placeholder = "Filter wizards...";
    searchInput.setAttribute("aria-label", "Filter wizards");
    searchInput.addEventListener("input", () => {
      this.query = searchInput.value.trim().toLowerCase();
      this.renderCards();
    });

    this.refreshBtn = document.createElement("button");
    this.refreshBtn.type = "button";
    this.refreshBtn.className = "nkl-btn nkl-btn-sm";
    this.refreshBtn.textContent = "Refresh";
    this.refreshBtn.addEventListener("click", () => {
      void this.refreshCatalog();
    });

    this.statusEl = document.createElement("span");
    this.statusEl.className = "nkl-inline-status";

    header.append(title, searchInput, this.refreshBtn, this.statusEl);

    this.tabsEl = document.createElement("div");
    this.tabsEl.className = "nkl-wizard-category-tabs";
    for (const cat of WIZARD_CATEGORIES) {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = `nkl-wizard-cat-tab${cat === this.activeCategory ? " is-active" : ""}`;
      btn.dataset.category = cat;
      btn.textContent = CATEGORY_LABELS[cat];
      btn.addEventListener("click", () => {
        this.activeCategory = cat;
        this.renderTabs();
        this.renderCards();
      });
      this.tabsEl.appendChild(btn);
    }

    this.gridEl = document.createElement("div");
    this.gridEl.className = "nkl-wizard-card-grid";

    this.container.append(header, this.tabsEl, this.gridEl);

    this.unsubscribe = this.store.subscribe(() => {
      this.renderTabs();
      this.renderCards();
    });

    this.render();
    if (this.store.getState().wizardHost.catalog.length === 0) {
      this.initialFetchAttempted = true;
      void this.refreshCatalog();
    }
  }

  async refreshCatalog(): Promise<void> {
    if (this.loadingCatalog) return;
    this.loadingCatalog = true;
    this.loadError = null;
    this.refreshBtn.disabled = true;
    this.statusEl.textContent = "Loading wizards...";
    this.renderCards();

    try {
      const res = await this.client.listWizards();
      const rawList = Array.isArray(res?.wizards) ? res.wizards : [];
      const catalog: WizardManifestTS[] = [];
      for (const raw of rawList) {
        const normalized = normalizeCatalogItem(raw);
        if (normalized) catalog.push(normalized);
      }
      this.store.updateWizardHost({ catalog, error: null });
      this.statusEl.textContent = `${catalog.length} wizard${catalog.length === 1 ? "" : "s"} available`;
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.loadError = msg;
      this.statusEl.textContent = `Load error: ${msg}`;
      this.store.pushError(`Failed to load wizards: ${msg}`);
    } finally {
      this.loadingCatalog = false;
      if (!this.destroyed) {
        this.refreshBtn.disabled = false;
        this.renderTabs();
        this.renderCards();
      }
    }
  }

  private async launchWizard(wizardId: string): Promise<void> {
    this.store.openWizardHost(wizardId, { inputs: {}, definition: null });
    this.store.updateWizardHost({ settingsPatch: {} });

    // If WizardHostModal is already mounted it may initiate hydration synchronously inside openWizardHost
    const afterOpen = this.store.getState().wizardHost;
    if (
      (afterOpen.definition && afterOpen.definition.manifest.wizard_id === wizardId) ||
      afterOpen.busy
    ) {
      return;
    }

    this.store.updateWizardHost({ busy: true, error: null });
    try {
      const detail: WizardDefinitionTS = await this.client.getWizard(wizardId);
      if (this.store.getState().wizardHost.activeWizardId === wizardId) {
        this.store.updateWizardHost({
          definition: detail,
          busy: false,
          error: null,
        });
      }
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      if (this.store.getState().wizardHost.activeWizardId === wizardId) {
        this.store.updateWizardHost({ busy: false, error: msg });
      }
      this.store.pushError(`Failed to open wizard "${wizardId}": ${msg}`);
    }
  }

  private getNormalizedCatalog(): WizardManifestTS[] {
    const raw = this.store.getState().wizardHost.catalog;
    const out: WizardManifestTS[] = [];
    for (const item of raw) {
      const norm = normalizeCatalogItem(item);
      if (norm) out.push(norm);
    }
    return out;
  }

  private renderTabs(): void {
    const catalog = this.getNormalizedCatalog();
    const counts = new Map<CategoryFilter, number>();
    counts.set("all", catalog.length);
    for (const item of catalog) {
      counts.set(item.category, (counts.get(item.category) ?? 0) + 1);
    }

    for (const el of this.tabsEl.querySelectorAll<HTMLButtonElement>(".nkl-wizard-cat-tab")) {
      const cat = el.dataset.category as CategoryFilter | undefined;
      if (!cat) continue;
      const n = counts.get(cat) ?? 0;
      el.textContent = `${CATEGORY_LABELS[cat]} (${n})`;
      el.classList.toggle("is-active", cat === this.activeCategory);
    }
  }

  private renderCards(): void {
    const catalog = this.getNormalizedCatalog();
    if (
      catalog.length === 0 &&
      !this.loadingCatalog &&
      !this.initialFetchAttempted
    ) {
      this.initialFetchAttempted = true;
      void this.refreshCatalog();
    }

    if (this.loadingCatalog && catalog.length === 0) {
      this.gridEl.innerHTML = `<div class="nkl-empty">Loading wizard catalog...</div>`;
      return;
    }

    if (this.loadError && catalog.length === 0) {
      this.gridEl.innerHTML =
        `<div class="nkl-empty">` +
        `Failed to load wizards: ${escapeHtml(this.loadError)} ` +
        `<button type="button" class="nkl-btn nkl-btn-sm" data-retry-catalog="1">Retry</button>` +
        `</div>`;
      this.gridEl
        .querySelector<HTMLButtonElement>('[data-retry-catalog="1"]')
        ?.addEventListener("click", () => void this.refreshCatalog());
      return;
    }

    const filtered = catalog.filter((w) => {
      if (this.activeCategory !== "all" && w.category !== this.activeCategory) {
        return false;
      }
      if (!this.query) return true;
      const hay = `${w.wizard_id} ${w.title} ${w.summary} ${w.category} ${(w.tags ?? []).join(" ")}`.toLowerCase();
      return hay.includes(this.query);
    });

    if (filtered.length === 0) {
      this.gridEl.innerHTML = `<div class="nkl-empty">No wizards match the current filter.</div>`;
      return;
    }

    this.gridEl.innerHTML = "";
    for (const w of filtered) {
      const card = document.createElement("article");
      card.className = "nkl-wizard-card";
      card.dataset.wizardId = w.wizard_id;
      card.dataset.category = w.category;

      const stepCount = Array.isArray(w.steps) && w.steps.length > 0 ? w.steps.length : 4;
      const tagsHtml = (w.tags ?? [])
        .slice(0, 6)
        .map((tag) => `<span class="nkl-badge nkl-wizard-tag">${escapeHtml(tag)}</span>`)
        .join(" ");

      card.innerHTML =
        `<div class="nkl-wizard-card-hdr">` +
        `<strong class="nkl-wizard-card-title">${escapeHtml(w.title)}</strong>` +
        `<div class="nkl-wizard-card-badges">` +
        `<span class="nkl-badge nkl-wizard-cat-badge is-cat-${escapeHtml(w.category)}">${escapeHtml(w.category)}</span>` +
        `<span class="nkl-badge nkl-wizard-ver-badge">v${escapeHtml(w.version || "0.1.0")}</span>` +
        `</div>` +
        `</div>` +
        `<p class="nkl-wizard-card-summary">${escapeHtml(w.summary || "Guided workflow")}</p>` +
        (tagsHtml ? `<div class="nkl-wizard-card-tags">${tagsHtml}</div>` : "") +
        `<div class="nkl-wizard-card-ftr">` +
        `<span class="nkl-wizard-step-count">${stepCount} step${stepCount === 1 ? "" : "s"}</span>` +
        `<button type="button" class="nkl-btn nkl-btn-sm nkl-btn-primary" data-launch-wizard="${escapeHtml(w.wizard_id)}">Launch Wizard</button>` +
        `</div>`;

      const launchBtn = card.querySelector<HTMLButtonElement>("[data-launch-wizard]");
      launchBtn?.addEventListener("click", () => {
        void this.launchWizard(w.wizard_id);
      });

      this.gridEl.appendChild(card);
    }

    if (!this.loadingCatalog && !this.loadError) {
      this.statusEl.textContent = `${filtered.length} / ${catalog.length} shown`;
    }
  }

  render(): void {
    if (this.destroyed) {
      return;
    }
    this.renderTabs();
    this.renderCards();
  }

  destroy(): void {
    this.destroyed = true;
    this.unsubscribe();
  }
}

function escapeHtml(text: string): string {
  return text
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}
