// 44 px Left Activity Rail and collapsible Flyout (Files, Tools, Wizards, Agents, Journal, Settings).
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { DaemonClient, Residue3D, WorkspaceFileEntry } from "../../api/client.ts";
import type { SequenceRecordTS } from "../../generated/schemas.ts";
import type { ActivityFlyoutId, WorkbenchStore } from "../../state/store.ts";
import { executeJournalTxRevert } from "../fred/journal_drawer.ts";
import { escapeHtml } from "./menu_bar.ts";

const B64_ALPHABET = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

export function readBlobAsBase64(bytes: Uint8Array): string {
  if (bytes.length === 0) {
    return "";
  }
  const chunks: string[] = [];
  let i = 0;
  const len = bytes.length;
  while (i + 2 < len) {
    const b0 = bytes[i] ?? 0;
    const b1 = bytes[i + 1] ?? 0;
    const b2 = bytes[i + 2] ?? 0;
    const triple = (b0 << 16) | (b1 << 8) | b2;
    chunks.push(
      B64_ALPHABET[(triple >>> 18) & 0x3f] +
        B64_ALPHABET[(triple >>> 12) & 0x3f] +
        B64_ALPHABET[(triple >>> 6) & 0x3f] +
        B64_ALPHABET[triple & 0x3f],
    );
    i += 3;
  }
  const rem = len - i;
  if (rem === 1) {
    const b0 = bytes[i] ?? 0;
    chunks.push(
      B64_ALPHABET[(b0 >>> 2) & 0x3f] + B64_ALPHABET[(b0 & 0x03) << 4] + "==",
    );
  } else if (rem === 2) {
    const b0 = bytes[i] ?? 0;
    const b1 = bytes[i + 1] ?? 0;
    const pair = (b0 << 8) | b1;
    chunks.push(
      B64_ALPHABET[(pair >>> 10) & 0x3f] +
        B64_ALPHABET[(pair >>> 4) & 0x3f] +
        B64_ALPHABET[(pair & 0x0f) << 2] +
        "=",
    );
  }
  return chunks.join("");
}

export async function fileToBase64(file: File): Promise<string> {
  const buf = await file.arrayBuffer();
  return readBlobAsBase64(new Uint8Array(buf));
}

export async function uploadSequenceFile(
  file: File,
  client: DaemonClient,
  store: WorkbenchStore,
): Promise<SequenceRecordTS | null> {
  try {
    const contentBase64 = await fileToBase64(file);
    const res = await client.openSequenceBase64({
      filename: file.name,
      content_base64: contentBase64,
    });
    const residues3d = (res as { residues_3d?: Residue3D[] }).residues_3d;
    store.openConstruct(res.record, {
      path: null,
      dirty: true,
      activate: true,
      residues3d,
    });
    store.pushToast(
      `Loaded ${file.name} (${res.record.current.length.toLocaleString()} bp, unsaved local copy)`,
      "ok",
    );
    void client
      .listWorkspaceFiles()
      .then((wf) => store.setWorkspaceMeta(wf.workspace_root, wf.files))
      .catch(() => {});
    return res.record;
  } catch (err) {
    const msg = err instanceof Error ? err.message : String(err);
    store.pushError(`Upload failed for ${file.name}: ${msg}`);
    store.pushToast(`Upload failed for ${file.name}: ${msg}`, "error");
    return null;
  }
}

export interface WorkspaceFolderGroup {
  folder: string;
  files: WorkspaceFileEntry[];
}

export function groupWorkspaceFiles(
  files: readonly WorkspaceFileEntry[],
  query = "",
): WorkspaceFolderGroup[] {
  const needle = query.trim().toLowerCase();
  const byFolder = new Map<string, WorkspaceFileEntry[]>();

  for (const file of files) {
    if (needle && !file.path.toLowerCase().includes(needle)) {
      continue;
    }
    const norm = file.path.replace(/\\/g, "/");
    const slashIdx = norm.lastIndexOf("/");
    const folder = slashIdx >= 0 ? norm.slice(0, slashIdx) : ".";
    const existing = byFolder.get(folder);
    if (existing) {
      existing.push(file);
    } else {
      byFolder.set(folder, [file]);
    }
  }

  return Array.from(byFolder.entries())
    .sort(([a], [b]) => a.localeCompare(b))
    .map(([folder, groupFiles]) => ({
      folder,
      files: [...groupFiles].sort((a, b) => a.path.localeCompare(b.path)),
    }));
}

function formatBytes(bytes: number): string {
  if (bytes < 1024) {
    return `${bytes} B`;
  }
  if (bytes < 1024 * 1024) {
    return `${(bytes / 1024).toFixed(1)} KB`;
  }
  return `${(bytes / (1024 * 1024)).toFixed(1)} MB`;
}

function basenameOf(filePath: string): string {
  const norm = filePath.replace(/\\/g, "/");
  const idx = norm.lastIndexOf("/");
  return idx >= 0 ? norm.slice(idx + 1) : norm;
}

export interface FileExplorerOptions {
  railContainer?: HTMLElement | null;
  onOpenSettings?: () => void;
}

interface ActivityRailItemSpec {
  id: ActivityFlyoutId;
  label: string;
  shortLabel: string;
  title: string;
  iconSvg: string;
}

const ACTIVITY_RAIL_ITEMS: readonly ActivityRailItemSpec[] = [
  {
    id: "explorer",
    label: "Files",
    shortLabel: "Files",
    title: "Workspace Files, Wizards & Agents",
    iconSvg:
      '<svg width="16" height="16" viewBox="0 0 16 16" fill="none" aria-hidden="true"><path d="M2 3.5h4.5l1.5 1.5H14v8H2v-9.5z" stroke="currentColor" stroke-width="1.4" stroke-linejoin="round"/></svg>',
  },
  {
    id: "tools",
    label: "Tools",
    shortLabel: "Tools",
    title: "ActionSpec Bioinformatics Tools",
    iconSvg:
      '<svg width="16" height="16" viewBox="0 0 16 16" fill="none" aria-hidden="true"><path d="M9.8 2.4a3.4 3.4 0 0 0-4.2 4.2L2.4 9.8a1.4 1.4 0 0 0 2 2l3.2-3.2a3.4 3.4 0 0 0 4.2-4.2l-1.9 1.9-1.8-.4-.4-1.8 2.1-1.7z" stroke="currentColor" stroke-width="1.35" stroke-linejoin="round"/></svg>',
  },
  {
    id: "wizards",
    label: "Wizards",
    shortLabel: "Wiz",
    title: "Guided Cloning & Genome Wizards",
    iconSvg:
      '<svg width="16" height="16" viewBox="0 0 16 16" fill="none" aria-hidden="true"><path d="M3 13l7-7M9.5 3.5l3 3M5 2v2M2 5h2M12 10v2M10 12h2" stroke="currentColor" stroke-width="1.4" stroke-linecap="round"/></svg>',
  },
  {
    id: "agents",
    label: "Agents",
    shortLabel: "Agent",
    title: "Declarative .md Agents & Runners",
    iconSvg:
      '<svg width="16" height="16" viewBox="0 0 16 16" fill="none" aria-hidden="true"><rect x="3" y="4" width="10" height="8" rx="2.5" stroke="currentColor" stroke-width="1.4"/><circle cx="6.2" cy="8" r="1" fill="currentColor"/><circle cx="9.8" cy="8" r="1" fill="currentColor"/><path d="M8 2v2" stroke="currentColor" stroke-width="1.4" stroke-linecap="round"/></svg>',
  },
  {
    id: "journal",
    label: "Journal",
    shortLabel: "Log",
    title: "ChangeJournal Transaction Undo",
    iconSvg:
      '<svg width="16" height="16" viewBox="0 0 16 16" fill="none" aria-hidden="true"><circle cx="8" cy="8" r="5.5" stroke="currentColor" stroke-width="1.4"/><path d="M8 5v3.2l2.2 1.4" stroke="currentColor" stroke-width="1.4" stroke-linecap="round"/></svg>',
  },
  {
    id: "settings",
    label: "Settings",
    shortLabel: "Conf",
    title: "Quick View Toggles & UI TOML Settings",
    iconSvg:
      '<svg width="16" height="16" viewBox="0 0 16 16" fill="none" aria-hidden="true"><circle cx="8" cy="8" r="2.2" stroke="currentColor" stroke-width="1.4"/><path d="M8 2v1.6M8 12.4V14M2 8h1.6M12.4 8H14M3.8 3.8l1.1 1.1M11.1 11.1l1.1 1.1M12.2 3.8l-1.1 1.1M4.9 11.1l-1.1 1.1" stroke="currentColor" stroke-width="1.3" stroke-linecap="round"/></svg>',
  },
];

const DEFAULT_QUICK_WIZARDS: ReadonlyArray<{ wizard_id: string; title: string }> = [
  { wizard_id: "pcr_primer", title: "2-Click PCR & Primers" },
  { wizard_id: "restriction_ligation", title: "Restriction & Ligation" },
  { wizard_id: "gibson_hifi", title: "Gibson / HiFi Assembly" },
  { wizard_id: "golden_gate_moclo", title: "Golden Gate / MoClo" },
  { wizard_id: "genome_orf_library", title: "Whole-Genome ORF Library" },
];

export class FileExplorerSidebar {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private opts: FileExplorerOptions;
  private railContainer: HTMLElement | null;
  private headerTitleEl: HTMLElement;
  private headerBtnsEl: HTMLElement;
  private searchWrapEl: HTMLElement;
  private searchInput: HTMLInputElement;
  private fileInput: HTMLInputElement;
  private dropOverlayEl: HTMLElement;
  private scrollBodyEl: HTMLElement;
  private filterText: string;
  private collapsedFolders: Set<string>;
  private dragDepth: number;
  private filesLoadingStarted: boolean;
  private journalLoadingStarted: boolean;
  private agentsLoadingStarted: boolean;
  private unsubscribe: () => void;
  private onDragEnterBound: (ev: DragEvent) => void;
  private onDragOverBound: (ev: DragEvent) => void;
  private onDragLeaveBound: (ev: DragEvent) => void;
  private onDropBound: (ev: DragEvent) => void;

  constructor(
    container: HTMLElement,
    store: WorkbenchStore,
    client: DaemonClient,
    opts?: FileExplorerOptions,
  ) {
    this.container = container;
    this.store = store;
    this.client = client;
    this.opts = opts ?? {};
    this.railContainer = this.opts.railContainer ?? null;
    this.filterText = "";
    this.collapsedFolders = new Set();
    this.dragDepth = 0;
    this.filesLoadingStarted = false;
    this.journalLoadingStarted = false;
    this.agentsLoadingStarted = false;

    this.container.innerHTML = "";
    this.container.classList.add("nkl-explorer");

    const header = document.createElement("div");
    header.className = "nkl-explorer-header";

    this.headerTitleEl = document.createElement("span");
    this.headerTitleEl.className = "nkl-explorer-title";
    this.headerTitleEl.textContent = "Files";

    this.headerBtnsEl = document.createElement("div");
    this.headerBtnsEl.className = "nkl-explorer-header-btns";

    header.append(this.headerTitleEl, this.headerBtnsEl);

    this.searchWrapEl = document.createElement("div");
    this.searchWrapEl.className = "nkl-explorer-search-wrap";

    this.searchInput = document.createElement("input");
    this.searchInput.type = "search";
    this.searchInput.className = "nkl-input nkl-explorer-search";
    this.searchInput.placeholder = "Filter...";
    this.searchInput.setAttribute("aria-label", "Filter flyout items");
    this.searchInput.addEventListener("input", () => {
      this.filterText = this.searchInput.value;
      this.renderFlyoutContent();
    });
    this.searchWrapEl.appendChild(this.searchInput);

    this.fileInput = document.createElement("input");
    this.fileInput.type = "file";
    this.fileInput.multiple = true;
    this.fileInput.accept =
      ".dna,.gb,.gbk,.genbank,.fa,.fasta,.fna,.embl,.nkl,.nkl.gz,.pdb,.cif,.mmcif,.ab1,.abi,.scf,.fastq,.fq";
    this.fileInput.className = "nkl-explorer-file-input";
    this.fileInput.hidden = true;
    this.fileInput.addEventListener("change", () => {
      const files = this.fileInput.files ? Array.from(this.fileInput.files) : [];
      this.fileInput.value = "";
      if (files.length > 0) {
        void this.handleFiles(files);
      }
    });

    this.scrollBodyEl = document.createElement("div");
    this.scrollBodyEl.className = "nkl-explorer-scroll nkl-flyout-body";

    this.dropOverlayEl = document.createElement("div");
    this.dropOverlayEl.className = "nkl-dropzone";
    this.dropOverlayEl.hidden = true;
    this.dropOverlayEl.innerHTML =
      `<div class="nkl-dropzone-card">` +
      `<strong>Drop Sequence / Trace / Structure Files</strong>` +
      `<span>.nkl, .nkl.gz, .gb, .fa, .dna, .embl, .ab1, .fastq, .pdb, .cif</span>` +
      `</div>`;

    this.container.append(
      header,
      this.searchWrapEl,
      this.fileInput,
      this.scrollBodyEl,
      this.dropOverlayEl,
    );

    this.onDragEnterBound = (ev: DragEvent) => {
      ev.preventDefault();
      this.dragDepth += 1;
      this.dropOverlayEl.hidden = false;
      this.dropOverlayEl.classList.add("is-active");
    };
    this.onDragOverBound = (ev: DragEvent) => {
      ev.preventDefault();
      if (ev.dataTransfer) {
        ev.dataTransfer.dropEffect = "copy";
      }
      this.dropOverlayEl.hidden = false;
      this.dropOverlayEl.classList.add("is-active");
    };
    this.onDragLeaveBound = (ev: DragEvent) => {
      ev.preventDefault();
      this.dragDepth = Math.max(0, this.dragDepth - 1);
      if (this.dragDepth === 0) {
        this.dropOverlayEl.hidden = true;
        this.dropOverlayEl.classList.remove("is-active");
      }
    };
    this.onDropBound = (ev: DragEvent) => {
      ev.preventDefault();
      this.dragDepth = 0;
      this.dropOverlayEl.hidden = true;
      this.dropOverlayEl.classList.remove("is-active");
      const files = ev.dataTransfer?.files ? Array.from(ev.dataTransfer.files) : [];
      if (files.length > 0) {
        void this.handleFiles(files);
      }
    };

    this.container.addEventListener("dragenter", this.onDragEnterBound);
    this.container.addEventListener("dragover", this.onDragOverBound);
    this.container.addEventListener("dragleave", this.onDragLeaveBound);
    this.container.addEventListener("drop", this.onDropBound);

    this.unsubscribe = this.store.subscribe(() => this.syncFromStore());
    this.syncFromStore();
  }

  triggerUploadDialog(): void {
    this.fileInput.click();
  }

  async refreshWorkspace(): Promise<void> {
    try {
      const res = await this.client.listWorkspaceFiles();
      this.store.setWorkspaceMeta(res.workspace_root, res.files);
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.pushError(msg);
      this.store.pushToast(msg, "error");
    }
  }

  async refreshAgents(): Promise<void> {
    try {
      const res = await this.client.listAgents();
      this.store.setAgents(res.agents, res.active_agent);
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.pushError(msg);
    }
  }

  private async activateAgent(agentName: string): Promise<void> {
    this.store.setActiveAgent(agentName);
    this.store.setFredDockOpen(true);
    try {
      const res = await this.client.selectAgent(agentName);
      if (res.active_agent) {
        this.store.setActiveAgent(res.active_agent);
      }
      this.store.pushToast(`Activated agent: ${res.active_agent || agentName}`, "ok");
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.pushError(msg);
    }
  }

  private async handleFiles(files: File[]): Promise<void> {
    for (const file of files) {
      await uploadSequenceFile(file, this.client, this.store);
    }
  }

  private async openWorkspaceFile(filePath: string): Promise<void> {
    try {
      const res = await this.client.openSequence({ path: filePath });
      const residues3d = (res as { residues_3d?: Residue3D[] }).residues_3d;
      this.store.openConstruct(res.record, {
        path: res.path ?? filePath,
        dirty: false,
        activate: true,
        residues3d,
      });
      this.store.pushToast(`Opened ${filePath}`, "ok");
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.pushError(msg);
      this.store.pushToast(msg, "error");
    }
  }

  private renderActivityRail(): void {
    if (!this.railContainer) {
      return;
    }
    const layout = this.store.getState().layout;
    const railOpen = layout.activityRailOpen;
    this.railContainer.hidden = !railOpen;
    this.railContainer.classList.toggle("is-collapsed", !railOpen);
    if (!railOpen) {
      this.railContainer.style.display = "none";
      this.railContainer.style.width = "0px";
      return;
    }
    const railW = Math.max(36, Math.min(96, layout.activityRailWidthPx || 44));
    this.railContainer.classList.add("nkl-activity-rail");
    this.railContainer.style.display = "flex";
    this.railContainer.style.width = `${railW}px`;
    this.railContainer.style.flex = `0 0 ${railW}px`;
    this.railContainer.innerHTML = "";

    for (const item of ACTIVITY_RAIL_ITEMS) {
      const active = layout.activeFlyout === item.id;
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = `nkl-rail-btn${active ? " is-active" : ""}`;
      btn.dataset.flyout = item.id;
      btn.title = item.title;
      btn.setAttribute("aria-label", item.label);
      btn.setAttribute("aria-pressed", active ? "true" : "false");
      btn.innerHTML =
        `<span class="nkl-rail-icon">${item.iconSvg}</span>` +
        `<span class="nkl-rail-lbl">${escapeHtml(item.shortLabel)}</span>`;
      btn.addEventListener("click", () => {
        const cur = this.store.getState().layout.activeFlyout;
        this.store.setActiveFlyout(cur === item.id ? null : item.id);
      });
      this.railContainer.appendChild(btn);
    }
  }

  private syncFromStore(): void {
    this.renderActivityRail();

    const state = this.store.getState();
    const layout = state.layout;
    const activeFlyout = layout.activeFlyout;
    const isOpen = activeFlyout !== null;

    this.container.hidden = !isOpen;
    this.container.classList.toggle("is-collapsed", !isOpen);
    if (!isOpen) {
      this.container.style.display = "none";
      this.container.style.width = "0px";
      return;
    }

    if (!this.container.classList.contains("nkl-explorer-host")) {
      this.container.style.display = "flex";
      this.container.style.width = `${layout.flyoutWidthPx || layout.explorerWidthPx || 260}px`;
    }
    this.renderHeaderControls(activeFlyout);
    this.renderFlyoutContent();
  }

  private renderHeaderControls(flyout: ActivityFlyoutId): void {
    const labels: Record<ActivityFlyoutId, string> = {
      explorer: "Files",
      tools: "Tools",
      wizards: "Wizards",
      agents: "Agents",
      journal: "Journal",
      settings: "Settings",
    };
    this.headerTitleEl.textContent = labels[flyout];
    this.headerBtnsEl.innerHTML = "";

    if (flyout === "explorer") {
      const refreshBtn = document.createElement("button");
      refreshBtn.type = "button";
      refreshBtn.className = "nkl-btn nkl-btn-sm";
      refreshBtn.textContent = "↻";
      refreshBtn.title = "Refresh workspace files";
      refreshBtn.addEventListener("click", () => void this.refreshWorkspace());

      const uploadBtn = document.createElement("button");
      uploadBtn.type = "button";
      uploadBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary";
      uploadBtn.textContent = "Upload";
      uploadBtn.title = "Upload sequence or 3D structure file";
      uploadBtn.addEventListener("click", () => this.triggerUploadDialog());
      this.headerBtnsEl.append(refreshBtn, uploadBtn);
    } else if (flyout === "agents") {
      const refreshBtn = document.createElement("button");
      refreshBtn.type = "button";
      refreshBtn.className = "nkl-btn nkl-btn-sm";
      refreshBtn.textContent = "↻";
      refreshBtn.title = "Refresh .md agents";
      refreshBtn.addEventListener("click", () => void this.refreshAgents());
      this.headerBtnsEl.appendChild(refreshBtn);
    } else if (flyout === "settings") {
      const modalBtn = document.createElement("button");
      modalBtn.type = "button";
      modalBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary";
      modalBtn.textContent = "TOML...";
      modalBtn.title = "Open full UI & TOML Settings";
      modalBtn.addEventListener("click", () => this.opts.onOpenSettings?.());
      this.headerBtnsEl.appendChild(modalBtn);
    }

    const collapseBtn = document.createElement("button");
    collapseBtn.type = "button";
    collapseBtn.className = "nkl-btn nkl-btn-sm";
    collapseBtn.textContent = "×";
    collapseBtn.title = "Collapse flyout";
    collapseBtn.setAttribute("aria-label", "Collapse flyout");
    collapseBtn.addEventListener("click", () => this.store.setActiveFlyout(null));
    this.headerBtnsEl.appendChild(collapseBtn);

    const showSearch = flyout === "explorer" || flyout === "tools" || flyout === "wizards" || flyout === "agents";
    this.searchWrapEl.hidden = !showSearch;
    this.searchWrapEl.style.display = showSearch ? "" : "none";
  }

  private renderFlyoutContent(): void {
    const state = this.store.getState();
    const flyout = state.layout.activeFlyout;
    if (!flyout) {
      return;
    }

    this.scrollBodyEl.innerHTML = "";
    const needle = this.filterText.trim().toLowerCase();

    if (flyout === "explorer") {
      this.renderExplorerFlyout(needle);
      return;
    }
    if (flyout === "tools") {
      this.renderToolsFlyout(needle);
      return;
    }
    if (flyout === "wizards") {
      this.renderWizardsFlyout(needle);
      return;
    }
    if (flyout === "agents") {
      this.renderAgentsFlyout(needle);
      return;
    }
    if (flyout === "journal") {
      this.renderJournalFlyout();
      return;
    }
    this.renderSettingsFlyout();
  }

  private renderExplorerFlyout(needle: string): void {
    const state = this.store.getState();
    if (state.workspaceFiles.length === 0 && !this.filesLoadingStarted && this.client.hasToken()) {
      this.filesLoadingStarted = true;
      void this.refreshWorkspace();
    }

    // 1. Workspace Files
    const filesSection = document.createElement("section");
    filesSection.className = "nkl-explorer-section";
    const filesHead = document.createElement("div");
    filesHead.className = "nkl-explorer-section-title";
    filesHead.innerHTML =
      `<span>Workspace Files</span>` +
      `<span class="nkl-badge">${state.workspaceFiles.length}</span>`;
    filesSection.appendChild(filesHead);

    const groups = groupWorkspaceFiles(state.workspaceFiles, this.filterText);
    if (groups.length === 0) {
      const empty = document.createElement("div");
      empty.className = "nkl-explorer-empty";
      empty.textContent =
        state.workspaceFiles.length === 0
          ? "No workspace sequence files found"
          : "No workspace files match filter";
      filesSection.appendChild(empty);
    } else {
      for (const group of groups) {
        const folderWrap = document.createElement("div");
        folderWrap.className = "nkl-explorer-folder";

        const isCollapsed = this.collapsedFolders.has(group.folder) && !needle;
        const folderBtn = document.createElement("button");
        folderBtn.type = "button";
        folderBtn.className = "nkl-explorer-folder-btn";
        const folderLabel = group.folder === "." ? "/ (workspace root)" : group.folder;
        folderBtn.innerHTML =
          `<span class="nkl-folder-caret">${isCollapsed ? "▸" : "▾"}</span>` +
          `<span class="nkl-folder-name">${escapeHtml(folderLabel)}</span>` +
          `<span class="nkl-badge">${group.files.length}</span>`;
        folderBtn.addEventListener("click", () => {
          if (this.collapsedFolders.has(group.folder)) {
            this.collapsedFolders.delete(group.folder);
          } else {
            this.collapsedFolders.add(group.folder);
          }
          this.renderFlyoutContent();
        });
        folderWrap.appendChild(folderBtn);

        if (!isCollapsed) {
          const treeList = document.createElement("div");
          treeList.className = "nkl-explorer-list";
          for (const f of group.files) {
            const fileBtn = document.createElement("button");
            fileBtn.type = "button";
            fileBtn.className = "nkl-explorer-file-btn";
            fileBtn.dataset.filePath = f.path;
            fileBtn.title = `${f.path} (${formatBytes(f.size)})`;
            fileBtn.innerHTML =
              `<span class="nkl-ext-pill">${escapeHtml(f.ext || "file")}</span>` +
              `<span class="nkl-explorer-name">${escapeHtml(basenameOf(f.path))}</span>` +
              `<span class="nkl-explorer-meta">${escapeHtml(formatBytes(f.size))}</span>`;
            fileBtn.addEventListener("click", () => void this.openWorkspaceFile(f.path));
            treeList.appendChild(fileBtn);
          }
          folderWrap.appendChild(treeList);
        }
        filesSection.appendChild(folderWrap);
      }
    }
    this.scrollBodyEl.appendChild(filesSection);

    // 2. Quick Wizards Launch alongside Workspace Files
    const wizList =
      state.wizardHost.catalog.length > 0
        ? state.wizardHost.catalog.slice(0, 5)
        : DEFAULT_QUICK_WIZARDS;
    const wizSection = document.createElement("section");
    wizSection.className = "nkl-explorer-section";
    const wizHead = document.createElement("div");
    wizHead.className = "nkl-explorer-section-title";
    wizHead.innerHTML = `<span>Quick Wizards</span><span class="nkl-badge">${wizList.length}</span>`;
    wizSection.appendChild(wizHead);

    const wizWrap = document.createElement("div");
    wizWrap.className = "nkl-explorer-list";
    for (const wiz of wizList) {
      if (needle && !wiz.title.toLowerCase().includes(needle) && !wiz.wizard_id.toLowerCase().includes(needle)) {
        continue;
      }
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "nkl-explorer-file-btn";
      btn.dataset.wizardId = wiz.wizard_id;
      btn.innerHTML =
        `<span class="nkl-ext-pill">WIZ</span>` +
        `<span class="nkl-explorer-name">${escapeHtml(wiz.title)}</span>`;
      btn.addEventListener("click", () => this.store.openWizardHost(wiz.wizard_id));
      wizWrap.appendChild(btn);
    }
    wizSection.appendChild(wizWrap);
    this.scrollBodyEl.appendChild(wizSection);

    // 3. .md Agents Quick List alongside Workspace Files
    const agents = state.fred.agents;
    const agentSection = document.createElement("section");
    agentSection.className = "nkl-explorer-section";
    const agentHead = document.createElement("div");
    agentHead.className = "nkl-explorer-section-title";
    agentHead.innerHTML = `<span>.md Agents</span><span class="nkl-badge">${agents.length}</span>`;
    agentSection.appendChild(agentHead);

    const agentList = document.createElement("div");
    agentList.className = "nkl-explorer-list";
    if (agents.length === 0) {
      const empty = document.createElement("div");
      empty.className = "nkl-explorer-empty";
      empty.textContent = `Active: ${state.fred.activeAgent}`;
      agentList.appendChild(empty);
    } else {
      for (const ag of agents) {
        if (needle && !ag.name.toLowerCase().includes(needle) && !ag.title.toLowerCase().includes(needle)) {
          continue;
        }
        const isCurrent = ag.name === state.fred.activeAgent;
        const btn = document.createElement("button");
        btn.type = "button";
        btn.className = `nkl-explorer-file-btn${isCurrent ? " is-active" : ""}`;
        btn.dataset.agentName = ag.name;
        btn.innerHTML =
          `<span class="nkl-ext-pill">${ag.ready ? "OK" : "OFF"}</span>` +
          `<span class="nkl-explorer-name">${escapeHtml(ag.name)}</span>` +
          `<span class="nkl-explorer-meta">${escapeHtml(ag.driver === "cli_agent" ? ag.sandbox : "api")}</span>`;
        btn.addEventListener("click", () => void this.activateAgent(ag.name));
        agentList.appendChild(btn);
      }
    }
    agentSection.appendChild(agentList);
    this.scrollBodyEl.appendChild(agentSection);
  }

  private renderToolsFlyout(needle: string): void {
    const tools = this.store.getState().tools.filter((t) => {
      if (!needle) return true;
      return (
        t.tool_id.toLowerCase().includes(needle) ||
        t.category.toLowerCase().includes(needle) ||
        t.summary.toLowerCase().includes(needle)
      );
    });

    const sec = document.createElement("section");
    sec.className = "nkl-explorer-section";
    const head = document.createElement("div");
    head.className = "nkl-explorer-section-title";
    head.innerHTML = `<span>ActionSpec Tools</span><span class="nkl-badge">${tools.length}</span>`;
    sec.appendChild(head);

    const openPaneBtn = document.createElement("button");
    openPaneBtn.type = "button";
    openPaneBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary";
    openPaneBtn.textContent = "Open Tools Runner Pane";
    openPaneBtn.addEventListener("click", () => this.store.setActivePane("tools", "secondary"));
    sec.appendChild(openPaneBtn);

    if (tools.length === 0) {
      const empty = document.createElement("div");
      empty.className = "nkl-explorer-empty";
      empty.textContent = "No matching tools loaded.";
      sec.appendChild(empty);
    } else {
      const list = document.createElement("div");
      list.className = "nkl-explorer-list";
      for (const tool of tools) {
        const btn = document.createElement("button");
        btn.type = "button";
        btn.className = "nkl-explorer-file-btn";
        btn.title = tool.summary;
        btn.innerHTML =
          `<span class="nkl-ext-pill">${escapeHtml(tool.category.slice(0, 5))}</span>` +
          `<span class="nkl-explorer-name">${escapeHtml(tool.tool_id)}</span>` +
          `<span class="nkl-explorer-meta">${escapeHtml(tool.ui_view)}</span>`;
        btn.addEventListener("click", () => {
          this.store.setActivePane("tools", "secondary");
          this.store.pushToast(`Selected tool ${tool.tool_id}`, "info");
        });
        list.appendChild(btn);
      }
      sec.appendChild(list);
    }
    this.scrollBodyEl.appendChild(sec);
  }

  private renderWizardsFlyout(needle: string): void {
    const catalog = this.store.getState().wizardHost.catalog;
    const filtered = catalog.filter((w) => {
      if (!needle) return true;
      return (
        w.title.toLowerCase().includes(needle) ||
        w.wizard_id.toLowerCase().includes(needle) ||
        w.category.toLowerCase().includes(needle)
      );
    });

    const sec = document.createElement("section");
    sec.className = "nkl-explorer-section";
    const head = document.createElement("div");
    head.className = "nkl-explorer-section-title";
    head.innerHTML = `<span>Cloning Wizards</span><span class="nkl-badge">${filtered.length}</span>`;
    sec.appendChild(head);

    const galleryBtn = document.createElement("button");
    galleryBtn.type = "button";
    galleryBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary";
    galleryBtn.textContent = "Open Wizard Gallery";
    galleryBtn.addEventListener("click", () => this.store.setActivePane("wizards", "secondary"));
    sec.appendChild(galleryBtn);

    const list = document.createElement("div");
    list.className = "nkl-explorer-list";
    const items =
      filtered.length > 0
        ? filtered.map((w) => ({ id: w.wizard_id, title: w.title, cat: w.category }))
        : DEFAULT_QUICK_WIZARDS.map((w) => ({ id: w.wizard_id, title: w.title, cat: "cloning" }));

    for (const wiz of items) {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "nkl-explorer-file-btn";
      btn.dataset.wizardId = wiz.id;
      btn.innerHTML =
        `<span class="nkl-ext-pill">${escapeHtml(wiz.cat.slice(0, 5))}</span>` +
        `<span class="nkl-explorer-name">${escapeHtml(wiz.title)}</span>`;
      btn.addEventListener("click", () => this.store.openWizardHost(wiz.id));
      list.appendChild(btn);
    }
    sec.appendChild(list);
    this.scrollBodyEl.appendChild(sec);
  }

  private renderAgentsFlyout(needle: string): void {
    const state = this.store.getState();
    const agents = state.fred.agents;
    if (agents.length === 0 && !this.agentsLoadingStarted && this.client.hasToken()) {
      this.agentsLoadingStarted = true;
      void this.refreshAgents();
    }

    const sec = document.createElement("section");
    sec.className = "nkl-explorer-section";
    const head = document.createElement("div");
    head.className = "nkl-explorer-section-title";
    head.innerHTML = `<span>.md Agents</span><span class="nkl-badge">${agents.length}</span>`;
    sec.appendChild(head);

    const filtered = agents.filter((a) => {
      if (!needle) return true;
      return (
        a.name.toLowerCase().includes(needle) ||
        a.title.toLowerCase().includes(needle) ||
        a.description.toLowerCase().includes(needle)
      );
    });

    if (filtered.length === 0) {
      const empty = document.createElement("div");
      empty.className = "nkl-explorer-empty";
      empty.textContent = `Active agent: ${state.fred.activeAgent}`;
      sec.appendChild(empty);
    } else {
      const list = document.createElement("div");
      list.className = "nkl-explorer-list";
      for (const ag of filtered) {
        const isCurrent = ag.name === state.fred.activeAgent;
        const card = document.createElement("div");
        card.className = `nkl-flyout-agent-card${isCurrent ? " is-active" : ""}`;
        card.innerHTML =
          `<div class="nkl-flyout-agent-head">` +
          `<strong>${escapeHtml(ag.name)}</strong>` +
          `<span class="nkl-badge ${ag.ready ? "is-status-ok" : "is-status-error"}">${ag.ready ? "ready" : "offline"}</span>` +
          `</div>` +
          `<div class="nkl-flyout-agent-meta">${escapeHtml(ag.driver)} · ${escapeHtml(ag.sandbox)}</div>` +
          `<div class="nkl-flyout-agent-desc">${escapeHtml(ag.description || ag.title)}</div>`;
        const useBtn = document.createElement("button");
        useBtn.type = "button";
        useBtn.className = `nkl-btn nkl-btn-sm${isCurrent ? " nkl-btn-primary" : ""}`;
        useBtn.textContent = isCurrent ? "Active" : "Switch Agent";
        useBtn.addEventListener("click", () => void this.activateAgent(ag.name));
        card.appendChild(useBtn);
        list.appendChild(card);
      }
      sec.appendChild(list);
    }
    this.scrollBodyEl.appendChild(sec);
  }

  private renderJournalFlyout(): void {
    const state = this.store.getState();
    const entries = state.journal.entries;
    if (entries.length === 0 && !state.journal.loading && !this.journalLoadingStarted && this.client.hasToken()) {
      this.journalLoadingStarted = true;
      void this.client
        .listJournal(20, true)
        .then((res) => this.store.setJournalState({ entries: res.entries, loading: false, error: null }))
        .catch(() => {});
    }

    const sec = document.createElement("section");
    sec.className = "nkl-explorer-section";
    const head = document.createElement("div");
    head.className = "nkl-explorer-section-title";
    head.innerHTML = `<span>ChangeJournal</span><span class="nkl-badge">${entries.length}</span>`;
    sec.appendChild(head);

    const openDrawerBtn = document.createElement("button");
    openDrawerBtn.type = "button";
    openDrawerBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary";
    openDrawerBtn.textContent = "Open Full Journal Drawer";
    openDrawerBtn.addEventListener("click", () => this.store.openJournalDrawer(true));
    sec.appendChild(openDrawerBtn);

    if (entries.length === 0) {
      const empty = document.createElement("div");
      empty.className = "nkl-explorer-empty";
      empty.textContent = "No ChangeJournal transactions yet.";
      sec.appendChild(empty);
    } else {
      const list = document.createElement("div");
      list.className = "nkl-explorer-list";
      for (const entry of entries.slice(0, 15)) {
        const row = document.createElement("div");
        row.className = "nkl-flyout-journal-row";
        row.innerHTML =
          `<div class="nkl-flyout-agent-head">` +
          `<code>${escapeHtml(entry.tx_id)}</code>` +
          `<span class="nkl-badge">${entry.reverted ? "reverted" : entry.actor}</span>` +
          `</div>` +
          `<div class="nkl-flyout-agent-desc">${escapeHtml(entry.summary)}</div>`;
        if (!entry.reverted) {
          const revBtn = document.createElement("button");
          revBtn.type = "button";
          revBtn.className = "nkl-btn nkl-btn-xs nkl-btn-warn";
          revBtn.textContent = "Revert";
          revBtn.addEventListener("click", () => {
            void executeJournalTxRevert(entry.tx_id, this.store, this.client).catch((err) => {
              this.store.pushToast(err instanceof Error ? err.message : String(err), "error");
            });
          });
          row.appendChild(revBtn);
        }
        list.appendChild(row);
      }
      sec.appendChild(list);
    }
    this.scrollBodyEl.appendChild(sec);
  }

  private renderSettingsFlyout(): void {
    const state = this.store.getState();
    const layout = state.layout;
    const sec = document.createElement("section");
    sec.className = "nkl-explorer-section";

    const addCheck = (label: string, checked: boolean, onChange: (next: boolean) => void) => {
      const lbl = document.createElement("label");
      lbl.className = "nkl-toggle-lbl nkl-settings-check";
      const cb = document.createElement("input");
      cb.type = "checkbox";
      cb.checked = checked;
      cb.addEventListener("change", () => onChange(cb.checked));
      const span = document.createElement("span");
      span.textContent = label;
      lbl.append(cb, span);
      sec.appendChild(lbl);
    };

    addCheck("Dark Theme", state.theme === "dark", (v) =>
      this.store.setTheme(v ? "dark" : "light"),
    );
    addCheck("Show Complement 3' Strand", state.showComplementStrand, (v) =>
      this.store.setShowComplementStrand(v),
    );
    addCheck(
      "Color Maps by Ancestor Origin",
      state.mapColorMode === "ancestor_origin",
      (v) => this.store.setMapColorMode(v ? "ancestor_origin" : "feature_type"),
    );
    addCheck("Show Layer Strip", layout.showLayerStrip, (v) =>
      this.store.setShowLayerStrip(v),
    );
    addCheck("Show View Tabs Bar", layout.showBottomBar, (v) =>
      this.store.setShowBottomBar(v),
    );
    addCheck("Show Status Footer", layout.showStatusFooter, (v) =>
      this.store.setShowStatusFooter(v),
    );
    addCheck(
      "View Tabs at Bottom",
      layout.viewTabsPosition === "bottom",
      (v) => this.store.setViewTabsPosition(v ? "bottom" : "top"),
    );
    addCheck(
      "Horizontal Split (Stacked)",
      layout.splitOrientation === "horizontal",
      (v) => this.store.setSplitOrientation(v ? "horizontal" : "vertical"),
    );
    addCheck("Confirm Destructive Fred Edits", state.fred.confirmDestructive, (v) =>
      this.store.setConfirmDestructive(v),
    );

    const openModalBtn = document.createElement("button");
    openModalBtn.type = "button";
    openModalBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary";
    openModalBtn.textContent = "Edit & Save Plain-Text TOML...";
    openModalBtn.addEventListener("click", () => this.opts.onOpenSettings?.());
    sec.appendChild(openModalBtn);

    this.scrollBodyEl.appendChild(sec);
  }

  destroy(): void {
    this.unsubscribe();
    this.container.removeEventListener("dragenter", this.onDragEnterBound);
    this.container.removeEventListener("dragover", this.onDragOverBound);
    this.container.removeEventListener("dragleave", this.onDragLeaveBound);
    this.container.removeEventListener("drop", this.onDropBound);
    this.container.innerHTML = "";
    if (this.railContainer) {
      this.railContainer.innerHTML = "";
    }
  }
}
