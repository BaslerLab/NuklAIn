// ChangeJournal slide-over drawer with 1-click multi-file/config/construct transaction rollback.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { DaemonClient, JournalRevertResponse } from "../../api/client.ts";
import type { JournalEntryTS, JournalMutationTS } from "../../generated/schemas.ts";
import type { WorkbenchStore } from "../../state/store.ts";
import { escapeMarkdownHtml } from "./markdown_render.ts";

const JOURNAL_REFRESH_TTL_MS = 4000;

function formatMutationKindLabel(kind: string): string {
  switch (kind) {
    case "construct_op":
    case "construct":
      return "construct";
    case "config_edit":
    case "ui_config":
      return "ui_config";
    case "file_write":
      return "file_write";
    case "file_delete":
      return "file_delete";
    case "wizard_run":
      return "wizard_run";
    default:
      return kind || "mutation";
  }
}

function isConfigMutation(mutation: JournalMutationTS): boolean {
  const kind = String(mutation.kind);
  return kind === "config_edit" || kind === "ui_config";
}

function isConstructCreationMutation(mutation: JournalMutationTS): boolean {
  const kind = String(mutation.kind);
  return (
    (kind === "construct_op" || kind === "construct") &&
    Boolean(mutation.construct_id) &&
    !mutation.before_construct
  );
}

function sortEntriesNewestFirst(entries: JournalEntryTS[]): JournalEntryTS[] {
  return entries
    .map((entry, idx) => ({ entry, idx, ts: Date.parse(entry.timestamp) }))
    .sort((a, b) => {
      if (Number.isFinite(a.ts) && Number.isFinite(b.ts) && a.ts !== b.ts) {
        return b.ts - a.ts;
      }
      return a.idx - b.idx;
    })
    .map((item) => item.entry);
}

function formatJournalTimestamp(raw: string): string {
  const ms = Date.parse(raw);
  if (!Number.isFinite(ms)) {
    return raw;
  }
  const d = new Date(ms);
  const pad = (n: number) => String(n).padStart(2, "0");
  return `${d.getUTCFullYear()}-${pad(d.getUTCMonth() + 1)}-${pad(d.getUTCDate())} ${pad(d.getUTCHours())}:${pad(d.getUTCMinutes())}:${pad(d.getUTCSeconds())} UTC`;
}

/**
 * Execute an atomic ChangeJournal revert on the daemon and synchronize open constructs,
 * UI config settings (if modified), workspace file listing, and journal entries in the store.
 */
export async function executeJournalTxRevert(
  txId: string,
  store: WorkbenchStore,
  client: DaemonClient,
  options: {
    fallbackMutations?: JournalMutationTS[];
    refreshJournal?: boolean;
  } = {},
): Promise<JournalRevertResponse> {
  const res = await client.revertJournalTx(txId);
  const mutations = res.entry?.mutations ?? options.fallbackMutations ?? [];
  const returnedRecords = Array.isArray(res.open_records) ? res.open_records : [];
  const returnedIds = new Set(returnedRecords.map((r) => r.id));

  for (const rec of returnedRecords) {
    store.openConstruct(rec, { activate: false, dirty: false });
  }
  for (const mutation of mutations) {
    if (
      isConstructCreationMutation(mutation) &&
      mutation.construct_id &&
      !returnedIds.has(mutation.construct_id)
    ) {
      store.closeConstruct(mutation.construct_id);
    }
  }

  if (mutations.some(isConfigMutation)) {
    try {
      const uiRes = await client.getUiSettings();
      store.applyUiConfig(uiRes.settings);
    } catch {
      if (res.ui_settings) {
        store.applyUiConfig(res.ui_settings);
      }
    }
  }

  try {
    const wf = await client.listWorkspaceFiles();
    store.setWorkspaceMeta(wf.workspace_root, wf.files);
  } catch {
    // Ignore workspace listing failures in partial/offline contexts
  }

  if (options.refreshJournal ?? true) {
    try {
      const jRes = await client.listJournal(50, true);
      store.setJournalState({ entries: jRes.entries, loading: false, error: null });
    } catch {
      // Keep successful revert result even if list refresh fails
    }
  }

  const summary = res.entry?.summary || txId;
  store.pushToast(`Reverted ${txId}: ${summary}`, "ok");
  return res;
}

export class JournalDrawer {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private unsubscribe: () => void;
  private lastOpen: boolean;
  private lastLoadedAtMs: number;
  private lastFetchedTxId: string | null;
  private fetching: boolean;
  private revertingTxId: string | null;
  private expandedTxIds: Set<string>;
  private lastRenderKey: string;
  private keydownHandler: ((ev: KeyboardEvent) => void) | null;

  constructor(container: HTMLElement, store: WorkbenchStore, client: DaemonClient) {
    this.container = container;
    this.store = store;
    this.client = client;
    this.lastOpen = false;
    this.lastLoadedAtMs = 0;
    this.lastFetchedTxId = null;
    this.fetching = false;
    this.revertingTxId = null;
    this.expandedTxIds = new Set();
    this.lastRenderKey = "";
    this.keydownHandler = null;

    this.container.className = "nkl-journal-host";
    this.container.hidden = true;

    if (typeof document !== "undefined" && typeof document.addEventListener === "function") {
      this.keydownHandler = (ev: KeyboardEvent) => {
        if (ev.key === "Escape" && this.store.getState().journal.open) {
          this.store.closeJournalDrawer();
        }
      };
      document.addEventListener("keydown", this.keydownHandler);
    }

    this.unsubscribe = this.store.subscribe(() => this.onStoreChange());
    this.onStoreChange();
  }

  private onStoreChange(): void {
    const state = this.store.getState();
    const isOpen = state.journal.open;
    const becameOpen = isOpen && !this.lastOpen;
    this.lastOpen = isOpen;

    if (isOpen && !this.fetching && !state.journal.loading) {
      const stale =
        this.lastLoadedAtMs === 0 ||
        Date.now() - this.lastLoadedAtMs > JOURNAL_REFRESH_TTL_MS ||
        state.fred.latestTxId !== this.lastFetchedTxId;
      if (becameOpen && (state.journal.entries.length === 0 || stale)) {
        void this.refreshJournal(false);
      }
    }

    this.render();
  }

  async refreshJournal(force = true): Promise<void> {
    if (this.fetching) {
      return;
    }
    if (
      !force &&
      this.lastLoadedAtMs > 0 &&
      Date.now() - this.lastLoadedAtMs <= JOURNAL_REFRESH_TTL_MS &&
      this.store.getState().fred.latestTxId === this.lastFetchedTxId
    ) {
      return;
    }
    this.fetching = true;
    this.store.setJournalState({ loading: true, error: null });
    try {
      const res = await this.client.listJournal(50, true);
      this.lastLoadedAtMs = Date.now();
      this.lastFetchedTxId = this.store.getState().fred.latestTxId;
      this.store.setJournalState({
        entries: res.entries,
        loading: false,
        error: null,
      });
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.setJournalState({
        loading: false,
        error: msg,
      });
    } finally {
      this.fetching = false;
      this.render();
    }
  }

  private async handleRevertTx(entry: JournalEntryTS): Promise<void> {
    if (this.revertingTxId !== null || entry.status === "reverted") {
      return;
    }
    this.revertingTxId = entry.tx_id;
    this.render(true);
    try {
      await executeJournalTxRevert(entry.tx_id, this.store, this.client, {
        fallbackMutations: entry.mutations,
        refreshJournal: true,
      });
      this.lastLoadedAtMs = Date.now();
      this.lastFetchedTxId = this.store.getState().fred.latestTxId;
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.setJournalState({ error: msg });
      this.store.pushToast(`Failed to revert ${entry.tx_id}: ${msg}`, "error");
    } finally {
      this.revertingTxId = null;
      this.render(true);
    }
  }

  private renderMutationHtml(m: JournalMutationTS): string {
    const kindLabel = formatMutationKindLabel(String(m.kind));
    const targetParts: string[] = [];
    if (m.path) {
      targetParts.push(`<code>${escapeMarkdownHtml(m.path)}</code>`);
    }
    if (m.construct_id) {
      targetParts.push(`construct <code>${escapeMarkdownHtml(m.construct_id)}</code>`);
    }
    if (m.before_sha256 || m.after_sha256) {
      const beforeShort = m.before_sha256 ? m.before_sha256.slice(0, 10) : "∅";
      const afterShort = m.after_sha256 ? m.after_sha256.slice(0, 10) : "∅";
      targetParts.push(`<code>${escapeMarkdownHtml(beforeShort)} → ${escapeMarkdownHtml(afterShort)}</code>`);
    }
    const targetHtml = targetParts.length > 0 ? targetParts.join(" · ") : (m.existed_before ? "modified" : "created");
    const detailKeys = Object.keys(m.detail ?? {});
    const detailHtml =
      detailKeys.length > 0
        ? `<pre class="nkl-code-pre nkl-journal-detail-pre">${escapeMarkdownHtml(JSON.stringify(m.detail, null, 2).slice(0, 800))}</pre>`
        : "";

    return (
      `<div class="nkl-journal-mutation-item">` +
      `<div class="nkl-journal-mutation-row">` +
      `<span class="nkl-journal-mutation-kind" data-mutation-kind="${escapeMarkdownHtml(String(m.kind))}">${escapeMarkdownHtml(kindLabel)}</span>` +
      `<span class="nkl-journal-mutation-target">${targetHtml}</span>` +
      `</div>` +
      detailHtml +
      `</div>`
    );
  }

  render(force = false): void {
    const journal = this.store.getState().journal;
    if (!journal.open) {
      this.container.hidden = true;
      if (this.lastRenderKey !== "closed") {
        this.lastRenderKey = "closed";
        this.container.innerHTML = "";
      }
      return;
    }

    const renderKey = JSON.stringify({
      open: journal.open,
      loading: journal.loading,
      error: journal.error,
      reverting: this.revertingTxId,
      entries: journal.entries.map((e) => [e.tx_id, e.status, e.reverted_at ?? ""]),
    });
    if (!force && renderKey === this.lastRenderKey) {
      return;
    }
    this.lastRenderKey = renderKey;
    this.container.hidden = false;
    this.container.innerHTML = "";

    const backdrop = document.createElement("div");
    backdrop.className = "nkl-journal-backdrop";
    backdrop.addEventListener("click", () => this.store.closeJournalDrawer());

    const drawer = document.createElement("aside");
    drawer.className = "nkl-journal-drawer";
    drawer.setAttribute("role", "dialog");
    drawer.setAttribute("aria-modal", "true");
    drawer.setAttribute("aria-label", "Change Journal & Transaction Undo");

    // Header
    const header = document.createElement("div");
    header.className = "nkl-journal-header";

    const titleWrap = document.createElement("div");
    titleWrap.className = "nkl-journal-title-wrap";
    const title = document.createElement("strong");
    title.textContent = "Change Journal";
    const countBadge = document.createElement("span");
    countBadge.className = "nkl-badge";
    countBadge.textContent = `${journal.entries.length} tx`;
    titleWrap.append(title, countBadge);

    const actions = document.createElement("div");
    actions.className = "nkl-journal-actions";

    const refreshBtn = document.createElement("button");
    refreshBtn.type = "button";
    refreshBtn.className = "nkl-btn nkl-btn-sm";
    refreshBtn.textContent = journal.loading ? "Refreshing..." : "Refresh";
    refreshBtn.disabled = journal.loading;
    refreshBtn.addEventListener("click", () => void this.refreshJournal(true));

    const closeBtn = document.createElement("button");
    closeBtn.type = "button";
    closeBtn.className = "nkl-btn nkl-btn-sm";
    closeBtn.textContent = "×";
    closeBtn.setAttribute("aria-label", "Close Change Journal");
    closeBtn.addEventListener("click", () => this.store.closeJournalDrawer());

    actions.append(refreshBtn, closeBtn);
    header.append(titleWrap, actions);
    drawer.appendChild(header);

    if (journal.error) {
      const errEl = document.createElement("div");
      errEl.className = "nkl-journal-error";
      errEl.textContent = journal.error;
      drawer.appendChild(errEl);
    }

    const listEl = document.createElement("div");
    listEl.className = "nkl-journal-list";

    const sortedEntries = sortEntriesNewestFirst(journal.entries);
    if (journal.loading && sortedEntries.length === 0) {
      const loadingEl = document.createElement("div");
      loadingEl.className = "nkl-loading";
      loadingEl.textContent = "Loading journal transactions...";
      listEl.appendChild(loadingEl);
    } else if (sortedEntries.length === 0) {
      const emptyEl = document.createElement("div");
      emptyEl.className = "nkl-journal-empty";
      emptyEl.textContent =
        "No committed transactions yet. Edits to constructs, workspace files, wizards, and UI settings appear here for 1-click rollback.";
      listEl.appendChild(emptyEl);
    } else {
      for (const entry of sortedEntries) {
        const card = document.createElement("div");
        card.className = `nkl-journal-entry is-${entry.status}`;
        card.dataset.txId = entry.tx_id;

        const entryHead = document.createElement("div");
        entryHead.className = "nkl-journal-entry-head";

        const meta = document.createElement("div");
        meta.className = "nkl-journal-entry-meta";

        const statusPill = document.createElement("span");
        statusPill.className = `nkl-journal-status is-${entry.status}`;
        statusPill.textContent = entry.status;

        const txCode = document.createElement("code");
        txCode.className = "nkl-journal-tx";
        txCode.textContent = entry.tx_id;

        const actorSpan = document.createElement("span");
        actorSpan.className = "nkl-journal-actor";
        actorSpan.textContent = entry.actor;

        const timeSpan = document.createElement("span");
        timeSpan.className = "nkl-journal-time";
        timeSpan.textContent = formatJournalTimestamp(entry.timestamp);
        timeSpan.title = entry.timestamp;

        meta.append(statusPill, txCode, actorSpan, timeSpan);

        const revertBtn = document.createElement("button");
        revertBtn.type = "button";
        revertBtn.className = "nkl-btn nkl-btn-sm nkl-btn-warn nkl-journal-revert-btn";
        const isRevertingThis = this.revertingTxId === entry.tx_id;
        revertBtn.textContent =
          entry.status === "reverted"
            ? "Reverted"
            : isRevertingThis
              ? "Reverting..."
              : "Revert Tx";
        revertBtn.disabled = entry.status === "reverted" || this.revertingTxId !== null;
        revertBtn.addEventListener("click", () => void this.handleRevertTx(entry));

        entryHead.append(meta, revertBtn);

        const summaryEl = document.createElement("div");
        summaryEl.className = "nkl-journal-summary";
        summaryEl.textContent = entry.summary;

        card.append(entryHead, summaryEl);

        if (entry.mutations.length > 0) {
          const details = document.createElement("details");
          details.className = "nkl-journal-mutations";
          details.open = this.expandedTxIds.has(entry.tx_id);
          details.addEventListener("toggle", () => {
            if (details.open) {
              this.expandedTxIds.add(entry.tx_id);
            } else {
              this.expandedTxIds.delete(entry.tx_id);
            }
          });

          const summary = document.createElement("summary");
          const kinds = Array.from(
            new Set(entry.mutations.map((m) => formatMutationKindLabel(String(m.kind)))),
          ).join(", ");
          summary.textContent = `Mutations (${entry.mutations.length}): ${kinds}`;
          details.appendChild(summary);

          const body = document.createElement("div");
          body.className = "nkl-journal-mutations-body";
          body.innerHTML = entry.mutations.map((m) => this.renderMutationHtml(m)).join("");
          details.appendChild(body);
          card.appendChild(details);
        }

        listEl.appendChild(card);
      }
    }

    drawer.appendChild(listEl);
    this.container.append(backdrop, drawer);
  }

  destroy(): void {
    this.unsubscribe();
    if (
      this.keydownHandler &&
      typeof document !== "undefined" &&
      typeof document.removeEventListener === "function"
    ) {
      document.removeEventListener("keydown", this.keydownHandler);
      this.keydownHandler = null;
    }
  }
}
