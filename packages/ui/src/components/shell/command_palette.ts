// Filterable Ctrl+K command palette across menu actions, constructs, workspace files, tools, and wizards.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { DaemonClient, Residue3D } from "../../api/client.ts";
import type { WorkbenchStore } from "../../state/store.ts";
import {
  escapeHtml,
  executeMenuAction,
  type MenuBarOptions,
  type MenuExecutionContext,
  WORKBENCH_MENUS,
} from "./menu_bar.ts";

export interface PaletteItem {
  id: string;
  category: string;
  title: string;
  subtitle?: string;
  shortcut?: string;
  run: () => void | Promise<void>;
}

export function buildCommandPaletteItems(
  store: WorkbenchStore,
  client: DaemonClient,
  opts?: MenuBarOptions,
): PaletteItem[] {
  const items: PaletteItem[] = [];
  const state = store.getState();
  const ctx: MenuExecutionContext = {
    store,
    client,
    onOpenSettings: opts?.onOpenSettings,
    onTriggerUpload: opts?.onTriggerUpload,
    onSave: opts?.onSave,
  };

  for (const menu of WORKBENCH_MENUS) {
    for (const entry of menu.entries) {
      const subtitle =
        entry.id === "tools.construct_qc_audit"
          ? "Tools action · CDS frame, homopolymer, GC, repeat, Type IIS & methylation QC"
          : `${menu.label} action`;
      items.push({
        id: `menu:${entry.id}`,
        category: menu.label,
        title: entry.label,
        subtitle,
        shortcut: entry.shortcut,
        run: () => executeMenuAction(entry.id, ctx),
      });
    }
  }

  for (const rec of state.constructs) {
    const label = rec.name || rec.id;
    const isDirty = Boolean(state.dirtyConstructIds[rec.id]);
    items.push({
      id: `construct:${rec.id}`,
      category: "Construct",
      title: `Switch to ${label}`,
      subtitle: `${rec.topology} · ${rec.molecule} · ${rec.current.length.toLocaleString()} bp${isDirty ? " · unsaved" : ""}`,
      run: () => store.setActiveConstruct(rec.id),
    });
  }

  for (const f of state.workspaceFiles) {
    items.push({
      id: `file:${f.path}`,
      category: "Workspace File",
      title: f.path,
      subtitle: `${f.ext || "file"} · ${formatFileSize(f.size)}`,
      run: async () => {
        try {
          const res = await client.openSequence({ path: f.path });
          const residues3d = (res as { residues_3d?: Residue3D[] }).residues_3d;
          store.openConstruct(res.record, {
            path: res.path ?? f.path,
            dirty: false,
            activate: true,
            residues3d,
          });
          store.pushToast(`Opened ${f.path}`, "ok");
        } catch (err) {
          const msg = err instanceof Error ? err.message : String(err);
          store.pushError(msg);
          store.pushToast(msg, "error");
        }
      },
    });
  }

  for (const wiz of state.wizardHost.catalog) {
    items.push({
      id: `wizard:${wiz.wizard_id}`,
      category: "Wizard",
      title: wiz.title,
      subtitle: `${wiz.category} · ${wiz.summary}`,
      run: () => store.openWizardHost(wiz.wizard_id),
    });
  }

  for (const tool of state.tools) {
    items.push({
      id: `tool:${tool.tool_id}`,
      category: "Tool",
      title: tool.tool_id,
      subtitle: `${tool.category} · ${tool.summary}`,
      run: () => {
        store.setActivePane("tools", "secondary");
        store.pushToast(`Switched to Tools pane (${tool.tool_id})`, "info");
      },
    });
  }

  return items;
}

function formatFileSize(bytes: number): string {
  if (bytes < 1024) {
    return `${bytes} B`;
  }
  if (bytes < 1024 * 1024) {
    return `${(bytes / 1024).toFixed(1)} KB`;
  }
  return `${(bytes / (1024 * 1024)).toFixed(1)} MB`;
}

function scoreItem(item: PaletteItem, tokens: string[]): number {
  if (tokens.length === 0) {
    return 1;
  }
  const titleLow = item.title.toLowerCase();
  const catLow = item.category.toLowerCase();
  const subLow = (item.subtitle ?? "").toLowerCase();
  const combined = `${catLow} ${titleLow} ${subLow} ${(item.shortcut ?? "").toLowerCase()}`;

  let score = 0;
  for (const tok of tokens) {
    if (!combined.includes(tok)) {
      return -1;
    }
    if (titleLow.startsWith(tok)) {
      score += 40;
    } else if (titleLow.includes(tok)) {
      score += 20;
    } else if (catLow.includes(tok)) {
      score += 10;
    } else {
      score += 5;
    }
  }
  return score;
}

export function filterCommandPaletteItems(
  items: readonly PaletteItem[],
  query: string,
): PaletteItem[] {
  const tokens = query
    .trim()
    .toLowerCase()
    .split(/\s+/)
    .filter(Boolean);
  if (tokens.length === 0) {
    return [...items];
  }

  const scored: { item: PaletteItem; score: number; index: number }[] = [];
  for (let i = 0; i < items.length; i += 1) {
    const item = items[i];
    if (!item) {
      continue;
    }
    const s = scoreItem(item, tokens);
    if (s >= 0) {
      scored.push({ item, score: s, index: i });
    }
  }
  scored.sort((a, b) => (b.score !== a.score ? b.score - a.score : a.index - b.index));
  return scored.map((entry) => entry.item);
}

export function highlightMatchHtml(text: string, query: string): string {
  const trimmed = query.trim();
  if (!trimmed) {
    return escapeHtml(text);
  }
  const tokens = Array.from(
    new Set(
      trimmed
        .toLowerCase()
        .split(/\s+/)
        .filter((t) => t.length > 0),
    ),
  );
  if (tokens.length === 0) {
    return escapeHtml(text);
  }

  const lower = text.toLowerCase();
  const matched = new Array<boolean>(text.length).fill(false);
  for (const tok of tokens) {
    let idx = lower.indexOf(tok);
    while (idx >= 0) {
      for (let i = idx; i < idx + tok.length && i < matched.length; i += 1) {
        matched[i] = true;
      }
      idx = lower.indexOf(tok, idx + tok.length);
    }
  }

  const parts: string[] = [];
  let cursor = 0;
  while (cursor < text.length) {
    const isHit = Boolean(matched[cursor]);
    let end = cursor + 1;
    while (end < text.length && Boolean(matched[end]) === isHit) {
      end += 1;
    }
    const chunk = escapeHtml(text.slice(cursor, end));
    parts.push(isHit ? `<mark class="nkl-palette-mark">${chunk}</mark>` : chunk);
    cursor = end;
  }
  return parts.join("");
}

export class CommandPaletteModal {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private opts: MenuBarOptions;
  private query: string;
  private activeIndex: number;
  private wasOpen: boolean;
  private unsubscribe: () => void;
  private searchInputEl: HTMLInputElement | null;
  private listEl: HTMLElement | null;

  constructor(
    container: HTMLElement,
    store: WorkbenchStore,
    client: DaemonClient,
    opts?: MenuBarOptions,
  ) {
    this.container = container;
    this.store = store;
    this.client = client;
    this.opts = opts ?? {};
    this.query = "";
    this.activeIndex = 0;
    this.wasOpen = false;
    this.searchInputEl = null;
    this.listEl = null;

    this.unsubscribe = this.store.subscribe(() => this.syncFromStore());
    this.syncFromStore();
  }

  private getFilteredItems(): PaletteItem[] {
    const all = buildCommandPaletteItems(this.store, this.client, this.opts);
    return filterCommandPaletteItems(all, this.query);
  }

  private syncFromStore(): void {
    const isOpen = this.store.getState().commandPaletteOpen;
    if (!isOpen) {
      if (this.wasOpen || this.container.innerHTML !== "") {
        this.container.innerHTML = "";
        this.searchInputEl = null;
        this.listEl = null;
      }
      this.wasOpen = false;
      return;
    }

    if (!this.wasOpen) {
      this.wasOpen = true;
      this.query = "";
      this.activeIndex = 0;
      this.renderShell();
      this.renderResults();
      this.searchInputEl?.focus();
    } else {
      this.renderResults();
    }
  }

  private renderShell(): void {
    this.container.innerHTML = "";

    const backdrop = document.createElement("div");
    backdrop.className = "nkl-modal-backdrop nkl-palette-backdrop";
    backdrop.addEventListener("click", (ev) => {
      if (ev.target === backdrop) {
        this.store.setCommandPaletteOpen(false);
      }
    });

    const modal = document.createElement("div");
    modal.className = "nkl-modal nkl-palette-modal";
    modal.setAttribute("role", "dialog");
    modal.setAttribute("aria-modal", "true");
    modal.setAttribute("aria-label", "Command Palette");

    const header = document.createElement("div");
    header.className = "nkl-palette-header";

    const input = document.createElement("input");
    input.type = "search";
    input.className = "nkl-input nkl-palette-input";
    input.placeholder = "Type a command, construct, workspace file, tool, or wizard...";
    input.setAttribute("aria-label", "Filter commands");
    input.value = this.query;

    input.addEventListener("input", () => {
      this.query = input.value;
      this.activeIndex = 0;
      this.renderResults();
    });

    input.addEventListener("keydown", (ev) => {
      const filtered = this.getFilteredItems();
      if (ev.key === "ArrowDown") {
        ev.preventDefault();
        if (filtered.length > 0) {
          this.activeIndex = (this.activeIndex + 1) % filtered.length;
          this.renderResults();
        }
      } else if (ev.key === "ArrowUp") {
        ev.preventDefault();
        if (filtered.length > 0) {
          this.activeIndex = (this.activeIndex - 1 + filtered.length) % filtered.length;
          this.renderResults();
        }
      } else if (ev.key === "Enter") {
        ev.preventDefault();
        const chosen = filtered[this.activeIndex];
        if (chosen) {
          this.executeItem(chosen);
        }
      } else if (ev.key === "Escape") {
        ev.preventDefault();
        this.store.setCommandPaletteOpen(false);
      }
    });

    const closeBtn = document.createElement("button");
    closeBtn.type = "button";
    closeBtn.className = "nkl-btn nkl-btn-sm";
    closeBtn.textContent = "Esc";
    closeBtn.addEventListener("click", () => this.store.setCommandPaletteOpen(false));

    header.append(input, closeBtn);

    const list = document.createElement("div");
    list.className = "nkl-palette-list";
    list.setAttribute("role", "listbox");

    const footer = document.createElement("div");
    footer.className = "nkl-palette-footer";
    footer.innerHTML =
      `<span><kbd>↑</kbd><kbd>↓</kbd> Navigate</span>` +
      `<span><kbd>Enter</kbd> Run</span>` +
      `<span><kbd>Esc</kbd> Close</span>`;

    modal.append(header, list, footer);
    backdrop.appendChild(modal);
    this.container.appendChild(backdrop);

    this.searchInputEl = input;
    this.listEl = list;
  }

  private renderResults(): void {
    if (!this.listEl) {
      return;
    }
    const filtered = this.getFilteredItems();
    if (this.activeIndex >= filtered.length) {
      this.activeIndex = Math.max(0, filtered.length - 1);
    }

    this.listEl.innerHTML = "";
    if (filtered.length === 0) {
      const empty = document.createElement("div");
      empty.className = "nkl-palette-empty";
      empty.textContent = `No matches for "${this.query.trim()}".`;
      this.listEl.appendChild(empty);
      return;
    }

    const capped = filtered.slice(0, 80);
    for (let i = 0; i < capped.length; i += 1) {
      const item = capped[i];
      if (!item) {
        continue;
      }
      const row = document.createElement("button");
      row.type = "button";
      row.className = `nkl-palette-item${i === this.activeIndex ? " is-active" : ""}`;
      row.setAttribute("role", "option");
      row.setAttribute("aria-selected", i === this.activeIndex ? "true" : "false");

      row.innerHTML =
        `<span class="nkl-palette-cat">${escapeHtml(item.category)}</span>` +
        `<span class="nkl-palette-main">` +
        `<span class="nkl-palette-title">${highlightMatchHtml(item.title, this.query)}</span>` +
        (item.subtitle
          ? `<span class="nkl-palette-sub">${highlightMatchHtml(item.subtitle, this.query)}</span>`
          : "") +
        `</span>` +
        (item.shortcut
          ? `<kbd class="nkl-palette-shortcut">${escapeHtml(item.shortcut)}</kbd>`
          : "");

      row.addEventListener("mouseenter", () => {
        if (this.activeIndex !== i) {
          this.activeIndex = i;
          this.updateActiveRowClass();
        }
      });

      row.addEventListener("click", () => this.executeItem(item));
      this.listEl.appendChild(row);
    }
  }

  private updateActiveRowClass(): void {
    if (!this.listEl) {
      return;
    }
    const rows = this.listEl.querySelectorAll(".nkl-palette-item");
    for (let i = 0; i < rows.length; i += 1) {
      const row = rows[i];
      if (!row) {
        continue;
      }
      const isAct = i === this.activeIndex;
      row.classList.toggle("is-active", isAct);
      row.setAttribute("aria-selected", isAct ? "true" : "false");
    }
  }

  private executeItem(item: PaletteItem): void {
    this.store.setCommandPaletteOpen(false);
    void Promise.resolve(item.run()).catch((err) => {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.pushError(msg);
      this.store.pushToast(msg, "error");
    });
  }

  destroy(): void {
    this.unsubscribe();
    this.container.innerHTML = "";
    this.searchInputEl = null;
    this.listEl = null;
  }
}
