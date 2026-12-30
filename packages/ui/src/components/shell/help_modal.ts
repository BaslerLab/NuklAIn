// Searchable Documentation & Keyboard Shortcuts modal backed by /api/docs/* with offline fallback.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type {
  DaemonClient,
  DocPageResponse,
  DocsIndexItem,
  DocsIndexResponse,
} from "../../api/client.ts";
import { ATTRIBUTION } from "../../generated/schemas.ts";
import type { WorkbenchStore } from "../../state/store.ts";
import { escapeHtml } from "./menu_bar.ts";

function formatInlineMarkdown(escapedLine: string): string {
  return escapedLine
    .replace(/`([^`]+)`/g, '<code class="nkl-md-code">$1</code>')
    .replace(/\*\*([^*]+)\*\*/g, "<strong>$1</strong>")
    .replace(/\*([^*]+)\*/g, "<em>$1</em>");
}

function isTableSeparatorLine(line: string): boolean {
  const trimmed = line.trim();
  if (!trimmed.includes("|")) {
    return false;
  }
  const cells = trimmed
    .replace(/^\|/, "")
    .replace(/\|$/, "")
    .split("|");
  return cells.length > 0 && cells.every((c) => /^\s*:?-{2,}:?\s*$/.test(c));
}

function splitTableCells(line: string): string[] {
  return line
    .trim()
    .replace(/^\|/, "")
    .replace(/\|$/, "")
    .split("|")
    .map((c) => c.trim());
}

export function renderMarkdownSafe(markdown: string): string {
  const lines = markdown.replace(/\r\n/g, "\n").split("\n");
  const out: string[] = [];
  let i = 0;

  while (i < lines.length) {
    const line = lines[i] ?? "";
    const trimmed = line.trim();

    if (!trimmed) {
      i += 1;
      continue;
    }

    // Fenced code block
    if (trimmed.startsWith("```")) {
      const lang = trimmed.slice(3).trim();
      const codeLines: string[] = [];
      i += 1;
      while (i < lines.length && !(lines[i] ?? "").trim().startsWith("```")) {
        codeLines.push(escapeHtml(lines[i] ?? ""));
        i += 1;
      }
      if (i < lines.length) {
        i += 1;
      }
      out.push(
        `<pre class="nkl-md-pre"${lang ? ` data-lang="${escapeHtml(lang)}"` : ""}><code>${codeLines.join("\n")}</code></pre>`,
      );
      continue;
    }

    // Headings
    const headingMatch = /^(#{1,4})\s+(.+)$/.exec(trimmed);
    if (headingMatch) {
      const level = headingMatch[1]?.length ?? 1;
      const text = formatInlineMarkdown(escapeHtml(headingMatch[2] ?? ""));
      out.push(`<h${level} class="nkl-md-h${level}">${text}</h${level}>`);
      i += 1;
      continue;
    }

    // Table
    if (
      trimmed.includes("|") &&
      i + 1 < lines.length &&
      isTableSeparatorLine(lines[i + 1] ?? "")
    ) {
      const headers = splitTableCells(line);
      i += 2;
      const rows: string[][] = [];
      while (i < lines.length && (lines[i] ?? "").trim().includes("|")) {
        rows.push(splitTableCells(lines[i] ?? ""));
        i += 1;
      }
      const headHtml = headers
        .map((h) => `<th>${formatInlineMarkdown(escapeHtml(h))}</th>`)
        .join("");
      const bodyHtml = rows
        .map(
          (r) =>
            `<tr>${r.map((c) => `<td>${formatInlineMarkdown(escapeHtml(c))}</td>`).join("")}</tr>`,
        )
        .join("");
      out.push(
        `<div class="nkl-md-table-wrap"><table class="nkl-md-table"><thead><tr>${headHtml}</tr></thead><tbody>${bodyHtml}</tbody></table></div>`,
      );
      continue;
    }

    // Unordered list
    if (/^[-*]\s+/.test(trimmed)) {
      const items: string[] = [];
      while (i < lines.length && /^[-*]\s+/.test((lines[i] ?? "").trim())) {
        const text = (lines[i] ?? "").trim().replace(/^[-*]\s+/, "");
        items.push(`<li>${formatInlineMarkdown(escapeHtml(text))}</li>`);
        i += 1;
      }
      out.push(`<ul class="nkl-md-list">${items.join("")}</ul>`);
      continue;
    }

    // Ordered list
    if (/^\d+\.\s+/.test(trimmed)) {
      const items: string[] = [];
      while (i < lines.length && /^\d+\.\s+/.test((lines[i] ?? "").trim())) {
        const text = (lines[i] ?? "").trim().replace(/^\d+\.\s+/, "");
        items.push(`<li>${formatInlineMarkdown(escapeHtml(text))}</li>`);
        i += 1;
      }
      out.push(`<ol class="nkl-md-list">${items.join("")}</ol>`);
      continue;
    }

    // Paragraph
    const paraLines: string[] = [];
    while (i < lines.length) {
      const cur = (lines[i] ?? "").trim();
      if (
        !cur ||
        cur.startsWith("```") ||
        /^#{1,4}\s+/.test(cur) ||
        /^[-*]\s+/.test(cur) ||
        /^\d+\.\s+/.test(cur)
      ) {
        break;
      }
      paraLines.push(formatInlineMarkdown(escapeHtml(cur)));
      i += 1;
    }
    out.push(`<p class="nkl-md-p">${paraLines.join(" ")}</p>`);
  }

  return out.join("");
}

const DEFAULT_SHORTCUTS: Record<string, string> = {
  command_palette: "Ctrl+K",
  open_file: "Ctrl+O",
  save_file: "Ctrl+S",
  find_motif: "Ctrl+F",
  run_pcr_wizard: "Ctrl+Shift+P",
  toggle_fred_wide: "Ctrl+Shift+F",
  undo_fred_tx: "Ctrl+Z",
  help_docs: "F1",
};

const BUILTIN_INDEX_ITEMS: readonly DocsIndexItem[] = [
  {
    id: "guide:quickstart",
    category: "guide",
    title: "NuklAIn Workbench Quickstart",
    summary: "Open/create constructs, 2-click PCR, cloning wizards, and Fred Copilot.",
  },
  {
    id: "guide:shortcuts",
    category: "guide",
    title: "Keyboard Shortcuts Reference",
    summary: "All configurable keyboard shortcuts from configs/ui_keybindings.toml.",
  },
  {
    id: "wizards:index",
    category: "wizard",
    title: "Wizards Guide",
    summary: "Index of guided cloning, mutagenesis, CRISPR HDR, and verification wizards.",
  },
  {
    id: "tools:index",
    category: "tool",
    title: "Tools Reference",
    summary: "Index of deterministic molecular biology and analysis tools.",
  },
];

export class HelpModal {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private cachedIndex: DocsIndexResponse | null;
  private pageCache: Map<string, DocPageResponse>;
  private indexLoading: boolean;
  private indexError: string | null;
  private pageLoadingId: string | null;
  private pageError: string | null;
  private wasOpen: boolean;
  private searchInputEl: HTMLInputElement | null;
  private sidebarListEl: HTMLElement | null;
  private articleEl: HTMLElement | null;
  private unsubscribe: () => void;
  private docKeyHandler: (ev: KeyboardEvent) => void;

  constructor(container: HTMLElement, store: WorkbenchStore, client: DaemonClient) {
    this.container = container;
    this.store = store;
    this.client = client;
    this.cachedIndex = null;
    this.pageCache = new Map();
    this.indexLoading = false;
    this.indexError = null;
    this.pageLoadingId = null;
    this.pageError = null;
    this.wasOpen = false;
    this.searchInputEl = null;
    this.sidebarListEl = null;
    this.articleEl = null;

    this.docKeyHandler = (ev: KeyboardEvent) => {
      if (ev.key === "Escape" && this.store.getState().helpModal.open) {
        this.store.closeHelpModal();
      }
    };
    if (typeof document !== "undefined") {
      document.addEventListener("keydown", this.docKeyHandler);
    }

    this.unsubscribe = this.store.subscribe(() => this.syncFromStore());
    this.syncFromStore();
  }

  private syncFromStore(): void {
    const help = this.store.getState().helpModal;
    if (!help.open) {
      if (this.wasOpen || this.container.innerHTML !== "") {
        this.container.innerHTML = "";
        this.searchInputEl = null;
        this.sidebarListEl = null;
        this.articleEl = null;
      }
      this.wasOpen = false;
      return;
    }

    if (!this.wasOpen) {
      this.wasOpen = true;
      this.renderShell();
      if (!this.cachedIndex && !this.indexLoading) {
        void this.loadDocsIndex();
      }
    }

    if (this.searchInputEl && this.searchInputEl.value !== help.query) {
      this.searchInputEl.value = help.query;
    }
    this.ensureActiveDocLoaded(help.activeDocId);
    this.renderSidebar();
    this.renderArticle();
  }

  private async loadDocsIndex(): Promise<void> {
    this.indexLoading = true;
    this.indexError = null;
    this.renderSidebar();
    try {
      const idx = await this.client.getDocsIndex();
      this.cachedIndex = idx;
    } catch (err) {
      this.indexError = err instanceof Error ? err.message : String(err);
    } finally {
      this.indexLoading = false;
      if (this.store.getState().helpModal.open) {
        this.renderSidebar();
        this.renderArticle();
      }
    }
  }

  private isSyntheticDocId(docId: string): boolean {
    return docId === "guide:shortcuts" || docId === "wizards:index" || docId === "tools:index";
  }

  private ensureActiveDocLoaded(docId: string): void {
    if (!docId || this.isSyntheticDocId(docId)) {
      return;
    }
    if (this.pageCache.has(docId) || this.pageLoadingId === docId) {
      return;
    }
    void this.loadDocPage(docId);
  }

  private async loadDocPage(docId: string): Promise<void> {
    this.pageLoadingId = docId;
    this.pageError = null;
    this.renderArticle();
    try {
      const page = await this.client.getDocPage(docId);
      this.pageCache.set(docId, page);
    } catch (err) {
      this.pageError = err instanceof Error ? err.message : String(err);
    } finally {
      if (this.pageLoadingId === docId) {
        this.pageLoadingId = null;
      }
      if (this.store.getState().helpModal.open) {
        this.renderArticle();
      }
    }
  }

  private getAllIndexItems(): DocsIndexItem[] {
    const merged = new Map<string, DocsIndexItem>();
    for (const item of BUILTIN_INDEX_ITEMS) {
      merged.set(item.id, item);
    }
    if (this.cachedIndex) {
      for (const item of this.cachedIndex.items) {
        merged.set(item.id, item);
      }
    } else {
      for (const wiz of this.store.getState().wizardHost.catalog) {
        const id = `wizard:${wiz.wizard_id}`;
        merged.set(id, {
          id,
          category: "wizard",
          title: `${wiz.title} (${wiz.wizard_id})`,
          summary: wiz.summary,
        });
      }
      for (const tool of this.store.getState().tools) {
        const id = `tool:${tool.tool_id}`;
        merged.set(id, {
          id,
          category: "tool",
          title: `Tool: ${tool.tool_id}`,
          summary: tool.summary,
        });
      }
    }
    return Array.from(merged.values());
  }

  private renderShell(): void {
    this.container.innerHTML = "";

    const backdrop = document.createElement("div");
    backdrop.className = "nkl-modal-backdrop";
    backdrop.addEventListener("click", (ev) => {
      if (ev.target === backdrop) {
        this.store.closeHelpModal();
      }
    });

    const modal = document.createElement("div");
    modal.className = "nkl-modal nkl-help-modal";
    modal.setAttribute("role", "dialog");
    modal.setAttribute("aria-modal", "true");
    modal.setAttribute("aria-label", "Documentation and Shortcuts");

    const header = document.createElement("div");
    header.className = "nkl-modal-header";
    header.innerHTML = `<h3 class="nkl-modal-title">Documentation &amp; Shortcuts</h3>`;

    const headerBtns = document.createElement("div");
    headerBtns.className = "nkl-help-header-btns";

    const refreshBtn = document.createElement("button");
    refreshBtn.type = "button";
    refreshBtn.className = "nkl-btn nkl-btn-sm";
    refreshBtn.textContent = "Refresh Docs";
    refreshBtn.addEventListener("click", () => {
      this.pageCache.clear();
      void this.loadDocsIndex();
    });

    const closeBtn = document.createElement("button");
    closeBtn.type = "button";
    closeBtn.className = "nkl-btn nkl-btn-sm";
    closeBtn.textContent = "×";
    closeBtn.setAttribute("aria-label", "Close Help");
    closeBtn.addEventListener("click", () => this.store.closeHelpModal());

    headerBtns.append(refreshBtn, closeBtn);
    header.appendChild(headerBtns);

    const body = document.createElement("div");
    body.className = "nkl-help-layout";

    const sidebar = document.createElement("aside");
    sidebar.className = "nkl-help-sidebar";

    const searchInput = document.createElement("input");
    searchInput.type = "search";
    searchInput.className = "nkl-input nkl-help-search";
    searchInput.placeholder = "Search guides, wizards, tools...";
    searchInput.value = this.store.getState().helpModal.query;
    searchInput.addEventListener("input", () => {
      const cur = this.store.getState().helpModal;
      this.store.openHelpModal(cur.activeDocId, searchInput.value);
    });

    const listEl = document.createElement("div");
    listEl.className = "nkl-help-list";

    sidebar.append(searchInput, listEl);

    const articleEl = document.createElement("article");
    articleEl.className = "nkl-help-article";

    body.append(sidebar, articleEl);
    modal.append(header, body);
    backdrop.appendChild(modal);
    this.container.appendChild(backdrop);

    this.searchInputEl = searchInput;
    this.sidebarListEl = listEl;
    this.articleEl = articleEl;
  }

  private renderSidebar(): void {
    if (!this.sidebarListEl) {
      return;
    }
    const { activeDocId, query } = this.store.getState().helpModal;
    const needle = query.trim().toLowerCase();
    const items = this.getAllIndexItems().filter((item) => {
      if (!needle) {
        return true;
      }
      return (
        item.title.toLowerCase().includes(needle) ||
        item.category.toLowerCase().includes(needle) ||
        (item.summary ?? "").toLowerCase().includes(needle) ||
        item.id.toLowerCase().includes(needle)
      );
    });

    this.sidebarListEl.innerHTML = "";
    if (this.indexLoading) {
      const loading = document.createElement("div");
      loading.className = "nkl-muted";
      loading.textContent = "Loading documentation index...";
      this.sidebarListEl.appendChild(loading);
    }

    if (items.length === 0) {
      const empty = document.createElement("div");
      empty.className = "nkl-muted";
      empty.textContent = "No matching documentation entries.";
      this.sidebarListEl.appendChild(empty);
      return;
    }

    for (const item of items) {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = `nkl-help-nav-item${item.id === activeDocId ? " is-active" : ""}`;
      btn.dataset.docId = item.id;
      btn.innerHTML =
        `<span class="nkl-help-cat">${escapeHtml(item.category)}</span>` +
        `<span class="nkl-help-item-title">${escapeHtml(item.title)}</span>`;
      btn.addEventListener("click", () => {
        this.pageError = null;
        this.store.openHelpModal(item.id, this.store.getState().helpModal.query);
      });
      this.sidebarListEl.appendChild(btn);
    }
  }

  private getKeybindings(): Record<string, string> {
    if (this.cachedIndex?.keybindings && Object.keys(this.cachedIndex.keybindings).length > 0) {
      return this.cachedIndex.keybindings;
    }
    const fromStore = this.store.getState().uiConfig.keybindings.bindings;
    if (fromStore && Object.keys(fromStore).length > 0) {
      return fromStore;
    }
    return DEFAULT_SHORTCUTS;
  }

  private renderShortcutsCardHtml(): string {
    const bindings = this.getKeybindings();
    const rows = Object.entries(bindings)
      .map(
        ([action, shortcut]) =>
          `<tr><td><code>${escapeHtml(action)}</code></td><td><kbd class="nkl-kbd">${escapeHtml(shortcut)}</kbd></td></tr>`,
      )
      .join("");
    return (
      `<section class="nkl-shortcuts-card">` +
      `<h4>Keyboard Shortcuts Quick Reference</h4>` +
      `<table class="nkl-md-table"><thead><tr><th>Action</th><th>Shortcut</th></tr></thead><tbody>${rows}</tbody></table>` +
      `</section>`
    );
  }

  private renderArticle(): void {
    if (!this.articleEl) {
      return;
    }
    const { activeDocId } = this.store.getState().helpModal;
    const allItems = this.getAllIndexItems();

    if (activeDocId === "guide:shortcuts") {
      this.articleEl.innerHTML =
        `<div class="nkl-md-body">` +
        `<h1 class="nkl-md-h1">Keyboard Shortcuts</h1>` +
        `<p class="nkl-md-p">Shortcuts are loaded from <code>configs/ui_keybindings.toml</code> and can be customized in UI Settings.</p>` +
        this.renderShortcutsCardHtml() +
        `<p class="nkl-muted">${escapeHtml(this.cachedIndex?.attribution ?? ATTRIBUTION)}</p>` +
        `</div>`;
      return;
    }

    if (activeDocId === "wizards:index") {
      const wizardItems = allItems.filter((it) => it.category === "wizard" && it.id !== "wizards:index");
      const listHtml =
        wizardItems.length > 0
          ? wizardItems
              .map(
                (w) =>
                  `<div class="nkl-help-card">` +
                  `<strong>${escapeHtml(w.title)}</strong>` +
                  `<p>${escapeHtml(w.summary ?? "")}</p>` +
                  `<div class="nkl-help-card-actions">` +
                  `<button type="button" class="nkl-btn nkl-btn-sm" data-open-doc="${escapeHtml(w.id)}">Read Guide</button>` +
                  `<button type="button" class="nkl-btn nkl-btn-sm nkl-btn-primary" data-launch-wizard="${escapeHtml(w.id.replace(/^wizard:/, ""))}">Launch Wizard</button>` +
                  `</div></div>`,
              )
              .join("")
          : `<p class="nkl-muted">No wizard docs available yet (daemon offline).</p>`;
      this.articleEl.innerHTML =
        `<div class="nkl-md-body"><h1 class="nkl-md-h1">Cloning &amp; Assay Wizards Guide</h1><div class="nkl-help-cards">${listHtml}</div></div>`;
      this.bindArticleActions();
      return;
    }

    if (activeDocId === "tools:index") {
      const toolItems = allItems.filter((it) => it.category === "tool" && it.id !== "tools:index");
      const listHtml =
        toolItems.length > 0
          ? toolItems
              .map(
                (t) =>
                  `<div class="nkl-help-card">` +
                  `<strong>${escapeHtml(t.title)}</strong>` +
                  `<p>${escapeHtml(t.summary ?? "")}</p>` +
                  `<div class="nkl-help-card-actions">` +
                  `<button type="button" class="nkl-btn nkl-btn-sm" data-open-doc="${escapeHtml(t.id)}">Read Reference</button>` +
                  `</div></div>`,
              )
              .join("")
          : `<p class="nkl-muted">No tool docs available yet (daemon offline).</p>`;
      this.articleEl.innerHTML =
        `<div class="nkl-md-body"><h1 class="nkl-md-h1">Molecular Biology Tools Reference</h1><div class="nkl-help-cards">${listHtml}</div></div>`;
      this.bindArticleActions();
      return;
    }

    if (this.pageLoadingId === activeDocId) {
      this.articleEl.innerHTML = `<div class="nkl-loading">Loading <code>${escapeHtml(activeDocId)}</code>...</div>`;
      return;
    }

    const cachedPage = this.pageCache.get(activeDocId);
    if (cachedPage) {
      const extraCard =
        activeDocId === "guide:quickstart" ? this.renderShortcutsCardHtml() : "";
      this.articleEl.innerHTML =
        `<div class="nkl-md-body">${renderMarkdownSafe(cachedPage.markdown)}${extraCard}</div>`;
      return;
    }

    // Offline / fallback view
    const errNote = this.pageError || this.indexError;
    this.articleEl.innerHTML =
      `<div class="nkl-md-body">` +
      `<h1 class="nkl-md-h1">NuklAIn Workbench Reference (Offline Fallback)</h1>` +
      (errNote
        ? `<div class="nkl-dialog-warning">Daemon docs unavailable: ${escapeHtml(errNote)}</div>`
        : "") +
      `<p class="nkl-md-p">Use the File menu or Explorer drag-and-drop to open constructs, 2-click primers for PCR, or open Wizards for cloning workflows.</p>` +
      this.renderShortcutsCardHtml() +
      `<p class="nkl-muted">${escapeHtml(ATTRIBUTION)}</p>` +
      `</div>`;
  }

  private bindArticleActions(): void {
    if (!this.articleEl) {
      return;
    }
    const docBtns = this.articleEl.querySelectorAll("[data-open-doc]");
    for (const btn of Array.from(docBtns)) {
      btn.addEventListener("click", () => {
        const docId = (btn as HTMLElement).dataset.openDoc;
        if (docId) {
          this.store.openHelpModal(docId, this.store.getState().helpModal.query);
        }
      });
    }
    const wizBtns = this.articleEl.querySelectorAll("[data-launch-wizard]");
    for (const btn of Array.from(wizBtns)) {
      btn.addEventListener("click", () => {
        const wizId = (btn as HTMLElement).dataset.launchWizard;
        if (wizId) {
          this.store.closeHelpModal();
          this.store.openWizardHost(wizId);
        }
      });
    }
  }

  destroy(): void {
    this.unsubscribe();
    if (typeof document !== "undefined") {
      document.removeEventListener("keydown", this.docKeyHandler);
    }
    this.container.innerHTML = "";
    this.searchInputEl = null;
    this.sidebarListEl = null;
    this.articleEl = null;
  }
}
