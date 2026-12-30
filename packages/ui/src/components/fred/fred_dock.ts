// Chronological live streaming Fred Copilot dock, .md agent picker, rAF batching, token budget, and delta-sync.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type {
  AgentDoctorReport,
  DaemonClient,
  FredWsController,
  FredWsStatus,
} from "../../api/client.ts";
import type { FredStreamEventTS, SequenceRecordTS } from "../../generated/schemas.ts";
import { computeSelectionMetrics } from "../../state/selection_math.ts";
import {
  cancelPendingFredPrompt,
  confirmPendingFredPrompt,
  createInitialFredState,
  isPotentiallyDestructivePrompt,
  preparePromptSubmission,
  reduceFredStreamEvent,
  startFredPromptTurn,
  type FredChatEntry,
  type FredDockMode,
  type FredDockState,
  type FredStepCard,
  type FredStepStatus,
  type FredThinkingMode,
  type FredUiCommandRecord,
  type PromptSubmissionDecision,
  type WorkbenchStore,
} from "../../state/store.ts";
import { executeJournalTxRevert } from "./journal_drawer.ts";
import {
  bindCoordinateChips,
  escapeMarkdownHtml,
  renderFredMarkdown,
} from "./markdown_render.ts";

export {
  cancelPendingFredPrompt,
  confirmPendingFredPrompt,
  createInitialFredState,
  isPotentiallyDestructivePrompt,
  preparePromptSubmission,
  reduceFredStreamEvent,
  startFredPromptTurn,
};
export type {
  FredChatEntry,
  FredDockState,
  FredStepCard,
  FredStepStatus,
  FredUiCommandRecord,
  PromptSubmissionDecision,
};

export const reduceFredEvent = reduceFredStreamEvent;

interface QuickActionSpec {
  id: string;
  label: string;
  prompt?: string;
  onAction?: () => void;
}

/**
 * Respond to WebSocket `sync_ack.missing_construct_ids` by uploading only the
 * constructs the daemon reported missing or hash-mismatched via `POST /api/constructs/sync`.
 */
export async function syncMissingConstructsForAck(
  event: FredStreamEventTS | { type: string; missing_construct_ids?: unknown },
  store: WorkbenchStore,
  client: DaemonClient,
): Promise<string[]> {
  if (event.type !== "sync_ack") {
    return [];
  }
  const missingRaw = (event as { missing_construct_ids?: unknown }).missing_construct_ids;
  if (!Array.isArray(missingRaw) || missingRaw.length === 0) {
    return [];
  }
  const missingSet = new Set(missingRaw.map((id) => String(id)));
  const state = store.getState();
  const missingRecords: Record<string, SequenceRecordTS> = {};
  for (const rec of state.constructs) {
    if (missingSet.has(rec.id)) {
      missingRecords[rec.id] = rec;
    }
  }
  if (Object.keys(missingRecords).length === 0) {
    return [];
  }
  const res = await client.syncConstructs({
    construct_hashes: store.getConstructHashes(),
    open_records: missingRecords,
    active_construct_id: state.activeConstructId,
    context: store.toWorkspaceContext(),
  });
  if (Array.isArray(res.open_construct_ids) && res.open_construct_ids.length > 0) {
    store.applyFredEvent({
      type: "sync_ack",
      open_construct_ids: res.open_construct_ids,
    });
  }
  return res.open_construct_ids ?? [];
}

function formatWsBadgeLabel(status: FredWsStatus): string {
  switch (status) {
    case "open":
      return "open";
    case "connecting":
      return "connecting";
    case "error":
      return "error";
    case "closed":
    default:
      return "closed";
  }
}

function formatUiCommandPill(cmd: Record<string, unknown>): string {
  const action = typeof cmd.action === "string" ? cmd.action : "ui_action";
  const target =
    typeof cmd.pane === "string"
      ? cmd.pane
      : typeof cmd.view_mode === "string"
        ? cmd.view_mode
        : typeof cmd.wizard_id === "string"
          ? cmd.wizard_id
          : typeof cmd.construct_id === "string"
            ? cmd.construct_id
            : typeof cmd.doc_id === "string"
              ? cmd.doc_id
              : typeof cmd.layer === "string"
                ? cmd.layer
                : typeof cmd.target === "string"
                  ? cmd.target
                  : "";

  switch (action) {
    case "open_pane":
    case "switch_pane":
      return target ? `UI: opened ${target}` : "UI: switched pane";
    case "close_pane":
      return target ? `UI: closed ${target}` : "UI: closed pane";
    case "split_view":
      return "UI: updated split view";
    case "select_construct":
      return target ? `UI: selected ${target}` : "UI: selected construct";
    case "highlight_range":
    case "select_region": {
      const start = typeof cmd.start === "number" ? cmd.start + 1 : null;
      const end = typeof cmd.end === "number" ? cmd.end : null;
      return start !== null && end !== null
        ? `UI: highlighted ${start}..${end}`
        : "UI: highlighted range";
    }
    case "select_features": {
      const count = Array.isArray(cmd.feature_ids) ? cmd.feature_ids.length : 0;
      return `UI: selected ${count} feature(s)`;
    }
    case "select_primers":
      return "UI: selected primers";
    case "open_wizard":
      return target ? `UI: wizard launched (${target})` : "UI: wizard launched";
    case "open_help":
      return target ? `UI: opened help (${target})` : "UI: opened help";
    case "set_layout": {
      const preset =
        typeof cmd.preset === "string"
          ? cmd.preset
          : typeof cmd.fred_dock_position === "string"
            ? cmd.fred_dock_position
            : "";
      return preset ? `UI: layout ${preset}` : "UI: updated layout";
    }
    case "toggle_layer":
      return target ? `UI: toggled ${target}` : "UI: toggled layer";
    case "toggle_dock":
      return cmd.open === false ? "UI: collapsed dock" : "UI: opened dock";
    case "update_settings":
      return "UI: settings updated";
    default:
      return target
        ? `UI: ${action.replace(/_/g, " ")} (${target})`
        : `UI: ${action.replace(/_/g, " ")}`;
  }
}

export class FredDockPanel {
  private container: HTMLElement;
  private store: WorkbenchStore;
  private client: DaemonClient;
  private getWs: () => FredWsController | null;
  private agentSelect: HTMLSelectElement;
  private agentBadgeEl: HTMLElement;
  private agentSetupBtnEl: HTMLButtonElement;
  private profileSelect: HTMLSelectElement;
  private wsBadgeEl: HTMLElement;
  private budgetPillEl: HTMLElement;
  private modeBtns: Map<FredDockMode, HTMLButtonElement>;
  private thinkingModeBtns: Map<FredThinkingMode, HTMLButtonElement>;
  private elapsedTimerId: ReturnType<typeof setInterval> | null;
  private timelineEl: HTMLElement;
  private guardBannerEl: HTMLElement;
  private selectionChipEl: HTMLElement;
  private statusHudEl: HTMLElement;
  private doctorModalHostEl: HTMLElement;
  private doctorReport: AgentDoctorReport | null;
  private doctorBusy: boolean;
  private doctorError: string | null;
  private lastDoctorAgent: string | null;
  private lastAutoDoctorErr: string;
  private revertBtn: HTMLButtonElement;
  private stopBtn: HTMLButtonElement;
  private confirmToggle: HTMLInputElement;
  private reasoningToggle: HTMLInputElement;
  private maxStepsSelect: HTMLSelectElement;
  private promptInput: HTMLTextAreaElement;
  private sendBtn: HTMLButtonElement;
  private unsubscribe: () => void;
  private unbindChips: () => void;

  private showReasoning: boolean;
  private lastStoreReasoningPref: boolean;
  private expandedReasoningIds: Set<string>;
  private stepCardOpenMap: Map<string, boolean>;
  private revertedTxIds: Set<string>;
  private revertingTurn: boolean;
  private lastTimelineKey: string;
  private lastMessageCount: number;
  private pendingRafId: number | null;
  private pendingTimeoutId: ReturnType<typeof setTimeout> | null;
  private destroyed: boolean;

  constructor(
    container: HTMLElement,
    store: WorkbenchStore,
    client: DaemonClient,
    getWs: () => FredWsController | null,
  ) {
    this.container = container;
    this.store = store;
    this.client = client;
    this.getWs = getWs;

    const initialFred = this.store.getState().fred;
    this.showReasoning = initialFred.showReasoningTrace;
    this.lastStoreReasoningPref = initialFred.showReasoningTrace;
    this.expandedReasoningIds = new Set();
    this.stepCardOpenMap = new Map();
    this.revertedTxIds = new Set();
    this.revertingTurn = false;
    this.lastTimelineKey = "";
    this.lastMessageCount = 0;
    this.pendingRafId = null;
    this.pendingTimeoutId = null;
    this.elapsedTimerId = null;
    this.destroyed = false;
    this.thinkingModeBtns = new Map();
    this.doctorReport = null;
    this.doctorBusy = false;
    this.doctorError = null;
    this.lastDoctorAgent = null;
    this.lastAutoDoctorErr = "";

    this.container.innerHTML = "";
    this.container.classList.add("nkl-fred-dock");

    // Header
    const header = document.createElement("div");
    header.className = "nkl-fred-header";

    const titleWrap = document.createElement("div");
    titleWrap.className = "nkl-fred-title-wrap";
    const title = document.createElement("strong");
    title.textContent = "Fred Copilot";
    this.wsBadgeEl = document.createElement("span");
    this.wsBadgeEl.className = "nkl-fred-ws-badge";
    this.agentBadgeEl = document.createElement("span");
    this.agentBadgeEl.className = "nkl-fred-agent-badge";
    this.agentSetupBtnEl = document.createElement("button");
    this.agentSetupBtnEl.type = "button";
    this.agentSetupBtnEl.className = "nkl-btn nkl-btn-sm nkl-fred-setup-btn";
    this.agentSetupBtnEl.dataset.testid = "fred-agent-setup-btn";
    this.agentSetupBtnEl.textContent = "Setup / Doctor";
    this.agentSetupBtnEl.title = "Inspect CLI agent binaries, OAuth/API credentials, and /mcp connection";
    this.agentSetupBtnEl.addEventListener("click", () => {
      const target = this.store.getState().fred.activeAgent || "agy-flash";
      this.openDoctorWizard(target);
    });
    titleWrap.append(title, this.wsBadgeEl, this.agentBadgeEl, this.agentSetupBtnEl);

    const headerActions = document.createElement("div");
    headerActions.className = "nkl-fred-header-actions";

    this.agentSelect = document.createElement("select");
    this.agentSelect.className = "nkl-select nkl-select-sm nkl-fred-agent-select";
    this.agentSelect.setAttribute("aria-label", "Active Agent");
    this.agentSelect.title = "Select .md agent runner";
    this.agentSelect.addEventListener("change", () => void this.handleAgentSwitch());

    this.profileSelect = document.createElement("select");
    this.profileSelect.className = "nkl-select nkl-select-sm nkl-fred-profile-select";
    this.profileSelect.setAttribute("aria-label", "Fred LLM profile");
    this.profileSelect.addEventListener("change", () => void this.handleProfileSwitch());

    // Dock mode switcher pills (Right / Bottom / Wide)
    const modeSwitcher = document.createElement("div");
    modeSwitcher.className = "nkl-dock-mode-switcher";
    modeSwitcher.setAttribute("role", "group");
    modeSwitcher.setAttribute("aria-label", "Fred dock layout mode");
    this.modeBtns = new Map();
    const modes: ReadonlyArray<{ mode: FredDockMode; label: string }> = [
      { mode: "right", label: "Right" },
      { mode: "bottom", label: "Bottom" },
      { mode: "wide", label: "Wide" },
    ];
    for (const spec of modes) {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "nkl-dock-mode-btn";
      btn.dataset.dockMode = spec.mode;
      btn.textContent = spec.label;
      btn.addEventListener("click", () => this.switchDockMode(spec.mode));
      this.modeBtns.set(spec.mode, btn);
      modeSwitcher.appendChild(btn);
    }

    const journalBtn = document.createElement("button");
    journalBtn.type = "button";
    journalBtn.className = "nkl-btn nkl-btn-sm nkl-fred-journal-btn";
    journalBtn.textContent = "Journal";
    journalBtn.title = "Open Change Journal for 1-click transaction rollback";
    journalBtn.addEventListener("click", () => this.store.openJournalDrawer(true));

    const closeBtn = document.createElement("button");
    closeBtn.type = "button";
    closeBtn.className = "nkl-btn nkl-btn-sm nkl-fred-close-btn";
    closeBtn.textContent = "×";
    closeBtn.title = "Collapse Fred Copilot";
    closeBtn.setAttribute("aria-label", "Collapse Fred Copilot");
    closeBtn.addEventListener("click", () => this.store.setFredDockOpen(false));

    const thinkingSwitcher = document.createElement("div");
    thinkingSwitcher.className = "nkl-thinking-mode-switcher";
    thinkingSwitcher.setAttribute("role", "group");
    thinkingSwitcher.setAttribute("aria-label", "Fred thinking mode");
    thinkingSwitcher.dataset.testid = "fred-thinking-mode-switcher";
    const thinkingSpecs: readonly { id: FredThinkingMode; label: string; title: string }[] = [
      { id: "off", label: "Off", title: "Disable chain-of-thought reasoning" },
      { id: "fast", label: "Fast", title: "Short low-budget thinking" },
      { id: "auto", label: "Auto", title: "Balanced adaptive thinking (default)" },
      { id: "deep", label: "Deep", title: "Full deep multi-step reasoning" },
    ];
    for (const tm of thinkingSpecs) {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "nkl-thinking-mode-btn";
      btn.dataset.thinkingMode = tm.id;
      btn.textContent = tm.label;
      btn.title = tm.title;
      btn.addEventListener("click", () => {
        this.store.setFredThinkingMode(tm.id);
        this.getWs()?.setThinkingMode(tm.id);
      });
      this.thinkingModeBtns.set(tm.id, btn);
      thinkingSwitcher.appendChild(btn);
    }

    headerActions.append(
      this.agentSelect,
      this.profileSelect,
      thinkingSwitcher,
      modeSwitcher,
      journalBtn,
      closeBtn,
    );
    header.append(titleWrap, headerActions);

    // Autonomy, Token Budget & Trace Controls Row
    const controls = document.createElement("div");
    controls.className = "nkl-fred-controls";

    const togglesGroup = document.createElement("div");
    togglesGroup.className = "nkl-fred-controls-left";

    const confirmLbl = document.createElement("label");
    confirmLbl.className = "nkl-toggle-lbl";
    this.confirmToggle = document.createElement("input");
    this.confirmToggle.type = "checkbox";
    this.confirmToggle.checked = initialFred.confirmDestructive;
    this.confirmToggle.addEventListener("change", () => {
      this.store.setConfirmDestructive(this.confirmToggle.checked);
    });
    const confirmSpan = document.createElement("span");
    confirmSpan.textContent = "Confirm";
    confirmLbl.append(this.confirmToggle, confirmSpan);

    const reasoningLbl = document.createElement("label");
    reasoningLbl.className = "nkl-toggle-lbl";
    this.reasoningToggle = document.createElement("input");
    this.reasoningToggle.type = "checkbox";
    this.reasoningToggle.checked = this.showReasoning;
    this.reasoningToggle.addEventListener("change", () => {
      this.showReasoning = this.reasoningToggle.checked;
      const maybeStore = this.store as unknown as {
        setShowReasoningTrace?: (visible: boolean) => void;
      };
      if (typeof maybeStore.setShowReasoningTrace === "function") {
        maybeStore.setShowReasoningTrace(this.showReasoning);
      }
      this.render(true);
    });
    const reasoningSpan = document.createElement("span");
    reasoningSpan.textContent = "Thinking";
    reasoningLbl.append(this.reasoningToggle, reasoningSpan);

    this.maxStepsSelect = document.createElement("select");
    this.maxStepsSelect.className = "nkl-select nkl-select-xs nkl-fred-steps-select";
    this.maxStepsSelect.title = "Maximum tool calls allowed per turn";
    this.maxStepsSelect.setAttribute("aria-label", "Maximum tool calls per turn");
    for (const stepCount of [12, 25, 50, 75, 100]) {
      const opt = document.createElement("option");
      opt.value = String(stepCount);
      opt.textContent = `${stepCount} steps`;
      if (stepCount === (initialFred.maxSteps || 50)) {
        opt.selected = true;
      }
      this.maxStepsSelect.appendChild(opt);
    }
    this.maxStepsSelect.addEventListener("change", () => {
      this.store.setFredMaxSteps(Number(this.maxStepsSelect.value));
    });

    this.budgetPillEl = document.createElement("span");
    this.budgetPillEl.className = "nkl-fred-budget-pill";
    this.budgetPillEl.title = "Estimated context token usage vs fred_guards.max_context_tokens";

    togglesGroup.append(confirmLbl, reasoningLbl, this.maxStepsSelect, this.budgetPillEl);

    const actionBtns = document.createElement("div");
    actionBtns.className = "nkl-fred-controls-actions";

    this.revertBtn = document.createElement("button");
    this.revertBtn.type = "button";
    this.revertBtn.className = "nkl-btn nkl-btn-sm nkl-btn-warn";
    this.revertBtn.textContent = "Undo Last Turn";
    this.revertBtn.title = "Revert last Fred turn via ChangeJournal Tx or checkpoint";
    this.revertBtn.addEventListener("click", () => void this.handleRevert());

    this.stopBtn = document.createElement("button");
    this.stopBtn.type = "button";
    this.stopBtn.className = "nkl-btn nkl-btn-sm nkl-fred-stop-btn";
    this.stopBtn.textContent = "Stop";
    this.stopBtn.title = "Immediately cancel active generation";
    this.stopBtn.addEventListener("click", () => this.handleStop());

    const resetBtn = document.createElement("button");
    resetBtn.type = "button";
    resetBtn.className = "nkl-btn nkl-btn-sm";
    resetBtn.textContent = "Reset";
    resetBtn.addEventListener("click", () => this.handleReset());

    actionBtns.append(this.revertBtn, this.stopBtn, resetBtn);
    controls.append(togglesGroup, actionBtns);

    // Timeline
    this.timelineEl = document.createElement("div");
    this.timelineEl.className = "nkl-fred-timeline";
    this.unbindChips = bindCoordinateChips(this.timelineEl, this.store);

    // Destructive confirmation banner
    this.guardBannerEl = document.createElement("div");
    this.guardBannerEl.className = "nkl-fred-guard";
    this.guardBannerEl.hidden = true;

    // Dismissible Active Selection chip above Fred's prompt composer
    this.selectionChipEl = document.createElement("div");
    this.selectionChipEl.className = "nkl-fred-selection-chip";
    this.selectionChipEl.dataset.testid = "fred-selection-chip";
    this.selectionChipEl.hidden = true;
    this.selectionChipEl.style.display = "none";

    // Dedicated Turn Status HUD banner above composer
    this.statusHudEl = document.createElement("div");
    this.statusHudEl.className = "nkl-fred-status-hud";
    this.statusHudEl.dataset.testid = "fred-status-hud";

    // Agent Connection & Login Setup modal host
    this.doctorModalHostEl = document.createElement("div");
    this.doctorModalHostEl.className = "nkl-fred-doctor-host";

    // Input composer
    const composer = document.createElement("div");
    composer.className = "nkl-fred-composer";
    this.promptInput = document.createElement("textarea");
    this.promptInput.className = "nkl-fred-textarea";
    this.promptInput.rows = 3;
    this.promptInput.placeholder =
      "Ask Fred via tools (handles only, no raw DNA) to annotate, design primers, edit, or inspect 3D...";
    this.promptInput.addEventListener("keydown", (ev) => {
      if (ev.key === "Enter" && !ev.shiftKey) {
        ev.preventDefault();
        this.submitPrompt();
      }
    });

    const composerBtns = document.createElement("div");
    composerBtns.className = "nkl-fred-composer-btns";
    const hintSpan = document.createElement("span");
    hintSpan.className = "nkl-fred-composer-hint";
    hintSpan.textContent = "Enter to send · Shift+Enter newline";

    this.sendBtn = document.createElement("button");
    this.sendBtn.type = "button";
    this.sendBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary";
    this.sendBtn.textContent = "Send";
    this.sendBtn.addEventListener("click", () => this.submitPrompt());

    composerBtns.append(hintSpan, this.sendBtn);
    composer.append(this.promptInput, composerBtns);

    this.container.append(
      header,
      controls,
      this.timelineEl,
      this.guardBannerEl,
      this.selectionChipEl,
      this.statusHudEl,
      composer,
      this.doctorModalHostEl,
    );

    this.unsubscribe = this.store.subscribe(() => this.handleStoreUpdate());
    this.render(true);
  }

  private cancelScheduledTimelineRender(): void {
    if (this.pendingRafId !== null && typeof cancelAnimationFrame === "function") {
      cancelAnimationFrame(this.pendingRafId);
    }
    if (this.pendingTimeoutId !== null) {
      clearTimeout(this.pendingTimeoutId);
    }
    this.pendingRafId = null;
    this.pendingTimeoutId = null;
  }

  private scheduleTimelineRender(): void {
    if (this.destroyed || this.pendingRafId !== null || this.pendingTimeoutId !== null) {
      return;
    }
    if (typeof requestAnimationFrame === "function") {
      this.pendingRafId = requestAnimationFrame(() => {
        this.pendingRafId = null;
        if (!this.destroyed) {
          this.renderTimeline(false);
        }
      });
    } else {
      this.pendingTimeoutId = setTimeout(() => {
        this.pendingTimeoutId = null;
        if (!this.destroyed) {
          this.renderTimeline(false);
        }
      }, 0);
    }
  }

  private handleStoreUpdate(): void {
    if (this.destroyed) {
      return;
    }
    this.syncControls();
    if (this.store.getState().fred.streaming) {
      this.scheduleTimelineRender();
    } else {
      this.cancelScheduledTimelineRender();
      this.renderTimeline(false);
    }
  }

  private switchDockMode(mode: FredDockMode): void {
    const state = this.store.getState();
    this.store.setFredDockMode(mode);
    if (mode === "wide") {
      this.store.setFredDockWidthPx(Math.max(state.layout.fredDockWidthPx, 520));
    } else if (mode === "bottom") {
      this.store.setFredDockHeightPx(Math.max(state.layout.fredDockHeightPx, 240));
    } else if (state.layout.fredDockWidthPx >= 500) {
      const configured = state.uiConfig.layout.fred_dock_width_px || 380;
      this.store.setFredDockWidthPx(configured);
    }
  }

  private async handleAgentSwitch(): Promise<void> {
    const agent = this.agentSelect.value;
    if (!agent) {
      return;
    }
    this.store.setActiveAgent(agent);
    const ws = this.getWs();
    if (ws && ws.isOpen()) {
      try {
        ws.setAgent(agent);
      } catch {
        // Ignore transient WS send error; HTTP selectAgent also syncs server state
      }
    }
    try {
      const res = await this.client.selectAgent(agent);
      if (res.active_agent) {
        this.store.setActiveAgent(res.active_agent);
      }
      this.store.pushToast(`Switched agent -> ${res.active_agent || agent}`, "info");
      const summary = this.store.getState().fred.agents.find((a) => a.name === agent);
      if (summary && !summary.ready) {
        this.openDoctorWizard(agent);
      }
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      this.store.pushError(msg);
    }
  }

  private openDoctorWizard(agentName: string): void {
    this.lastDoctorAgent = agentName;
    this.store.openAgentDoctorModal(agentName);
    void this.runDoctorProbe(agentName);
  }

  private async runDoctorProbe(agentName: string): Promise<void> {
    if (this.doctorBusy) {
      return;
    }
    this.doctorBusy = true;
    this.doctorError = null;
    this.renderDoctorModal();
    try {
      const report = await this.client.runAgentDoctor(agentName);
      this.doctorReport = report;
      if (report.ready) {
        void this.client
          .listAgents()
          .then((res) => this.store.setAgents(res.agents ?? [], res.active_agent))
          .catch(() => {});
      }
    } catch (err) {
      this.doctorError = err instanceof Error ? err.message : String(err);
      this.doctorReport = null;
    } finally {
      this.doctorBusy = false;
      this.renderDoctorModal();
    }
  }

  private renderDoctorModal(): void {
    const modalState = this.store.getState().agentDoctorModal;
    if (!modalState.open) {
      this.doctorModalHostEl.innerHTML = "";
      return;
    }
    const agentName = modalState.agentName || this.store.getState().fred.activeAgent || "agy-flash";
    const isAgy = agentName.toLowerCase().includes("agy");
    const defaultCommands = isAgy
      ? [
          "agy   # Sign in interactively in your host terminal (OAuth cannot run inside headless bwrap)",
          "export GEMINI_API_KEY=\"<your-key>\"   # Alternative headless API key mode",
          `nkl agent doctor ${agentName}`,
        ]
      : [
          "cat <<'EOF' >> ~/.opencode-secrets\nLLM_PLATFORM_API_KEY=<your-key>\nEOF",
          `nkl agent doctor ${agentName}`,
        ];
    const report = this.doctorReport;
    const cmds =
      report?.login_commands && report.login_commands.length > 0
        ? report.login_commands
        : defaultCommands;
    const checksHtml = report?.checks?.length
      ? report.checks
          .map(
            (chk) =>
              `<div class="nkl-doctor-check ${chk.ok ? "is-ok" : "is-fail"}">` +
              `<span>${chk.ok ? "✓" : "✗"} <strong>${escapeMarkdownHtml(chk.name)}</strong></span>` +
              `<span class="nkl-muted">${escapeMarkdownHtml(chk.detail ?? "")}</span>` +
              `</div>`,
          )
          .join("")
      : report
        ? `<div class="nkl-doctor-check ${report.binary_found ? "is-ok" : "is-fail"}"><span>${report.binary_found ? "✓" : "✗"} Binary</span><span>${escapeMarkdownHtml(report.binary_path ?? "not found")}</span></div>` +
          `<div class="nkl-doctor-check ${report.credentials_ok ? "is-ok" : "is-fail"}"><span>${report.credentials_ok ? "✓" : "✗"} Credentials</span><span>${escapeMarkdownHtml(report.credentials_detail ?? (report.credentials_ok ? "ready" : "missing login / key"))}</span></div>` +
          `<div class="nkl-doctor-check ${report.mcp_ok ? "is-ok" : "is-fail"}"><span>${report.mcp_ok ? "✓" : "✗"} /mcp Handshake</span><span>${report.mcp_ok ? "reachable" : "not verified"}</span></div>`
        : "";

    const remediationHtml =
      report?.remediation && report.remediation.length > 0
        ? `<ul class="nkl-doctor-notes">${report.remediation.map((r) => `<li>${escapeMarkdownHtml(r)}</li>`).join("")}</ul>`
        : `<p class="nkl-muted">Interactive OAuth/browser logins cannot prompt inside headless <code>bwrap</code>. Run setup in your host terminal once, then click Re-check Agent.</p>`;

    this.doctorModalHostEl.innerHTML =
      `<div class="nkl-modal-backdrop" data-testid="agent-doctor-modal">` +
      `<div class="nkl-modal nkl-doctor-modal">` +
      `<div class="nkl-modal-head"><strong>Agent Connection &amp; Login Setup · ${escapeMarkdownHtml(agentName)}</strong>` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-doctor-action="close">×</button></div>` +
      `<div class="nkl-doctor-status">${
        this.doctorBusy
          ? `<span class="nkl-badge">Checking ${escapeMarkdownHtml(agentName)} via POST /api/agents/${escapeMarkdownHtml(agentName)}/doctor...</span>`
          : this.doctorError
            ? `<div class="nkl-dialog-warning">${escapeMarkdownHtml(this.doctorError)}</div>`
            : report?.ready
              ? `<div class="nkl-dialog-ok">Agent <strong>${escapeMarkdownHtml(agentName)}</strong> is ready and authenticated.</div>`
              : `<div class="nkl-dialog-warning">Agent <strong>${escapeMarkdownHtml(agentName)}</strong> requires authentication or host setup before running turns.</div>`
      }</div>` +
      `<div class="nkl-doctor-checks">${checksHtml}</div>` +
      `${remediationHtml}` +
      `<div class="nkl-doctor-cmds">${cmds
        .map(
          (cmd, idx) =>
            `<div class="nkl-doctor-cmd-row"><code>${escapeMarkdownHtml(cmd)}</code><button type="button" class="nkl-btn nkl-btn-sm" data-copy-cmd="${idx}">Copy</button></div>`,
        )
        .join("")}</div>` +
      `<div class="nkl-modal-foot">` +
      `<button type="button" class="nkl-btn nkl-btn-sm nkl-btn-primary" data-testid="agent-doctor-recheck" data-doctor-action="recheck">${this.doctorBusy ? "Checking..." : "Re-check Agent"}</button>` +
      `<button type="button" class="nkl-btn nkl-btn-sm" data-doctor-action="close">Close</button>` +
      `</div></div></div>`;

    this.doctorModalHostEl.querySelectorAll('[data-doctor-action="close"]').forEach((btn) => {
      btn.addEventListener("click", () => this.store.closeAgentDoctorModal());
    });
    this.doctorModalHostEl
      .querySelector('[data-doctor-action="recheck"]')
      ?.addEventListener("click", () => void this.runDoctorProbe(agentName));
    this.doctorModalHostEl.querySelectorAll("[data-copy-cmd]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const idx = Number((btn as HTMLElement).dataset.copyCmd ?? "0");
        const cmdText = cmds[idx] ?? "";
        if (cmdText && typeof navigator !== "undefined" && navigator.clipboard?.writeText) {
          void navigator.clipboard.writeText(cmdText).catch(() => {});
        }
        this.store.pushToast("Setup command copied to clipboard.", "ok");
      });
    });
  }

  private async handleProfileSwitch(): Promise<void> {
    const profile = this.profileSelect.value;
    if (!profile) {
      return;
    }
    const ws = this.getWs();
    if (ws && ws.isOpen()) {
      ws.setProfile(profile);
      return;
    }
    try {
      const res = await this.client.setFredProfile(profile);
      this.store.setFredActiveProfile(res.active_profile);
    } catch (err) {
      this.store.pushError(err instanceof Error ? err.message : String(err));
    }
  }

  private submitQuickPrompt(prompt: string): void {
    this.promptInput.value = prompt;
    this.submitPrompt();
  }

  private submitPrompt(): void {
    const text = this.promptInput.value.trim();
    if (!text) {
      return;
    }
    const decision = this.store.prepareFredPrompt(text);
    if (decision.requiresConfirmation) {
      return;
    }
    if (decision.dispatchPrompt !== null) {
      this.promptInput.value = "";
      this.dispatchPromptOverWs(decision.dispatchPrompt);
    }
  }

  private dispatchPromptOverWs(prompt: string): void {
    const ws = this.getWs();
    if (!ws) {
      this.store.applyFredEvent({
        type: "error",
        detail: "Fred WebSocket is not connected (connect to `nuklain-daemon` with a valid token).",
      });
      return;
    }
    const state = this.store.getState();
    const constructHashes = this.store.getConstructHashes();
    const synced = state.fred.syncedConstructHashes;
    const deltaOpenRecords: Record<string, SequenceRecordTS> = {};
    for (const rec of state.constructs) {
      if (synced[rec.id] !== rec.current.sha256) {
        deltaOpenRecords[rec.id] = rec;
      }
    }
    try {
      ws.sendPrompt(prompt, {
        context: this.store.toWorkspaceContext(),
        auto_checkpoint: true,
        construct_hashes: constructHashes,
        agent: state.fred.activeAgent,
        thinking_mode: state.fred.thinkingMode,
        max_steps: state.fred.maxSteps || 50,
        ...(Object.keys(deltaOpenRecords).length > 0
          ? { open_records: deltaOpenRecords }
          : {}),
      });
    } catch (err) {
      this.store.applyFredEvent({
        type: "error",
        detail: err instanceof Error ? err.message : String(err),
      });
    }
  }

  private handleStop(): void {
    this.store.applyFredEvent({ type: "stopped" });
    const ws = this.getWs();
    if (ws && ws.isOpen()) {
      try {
        ws.stop();
      } catch {
        // Ignore WS send failure; out-of-band POST still runs
      }
    }
    void this.client.stopFred().catch(() => {});
  }

  private handleReset(): void {
    this.expandedReasoningIds.clear();
    this.stepCardOpenMap.clear();
    const ws = this.getWs();
    if (ws && ws.isOpen()) {
      ws.reset();
    } else {
      this.store.applyFredEvent({ type: "reset_ok" });
    }
    void this.client.resetFred().catch(() => {});
  }

  private async handleRevert(): Promise<void> {
    if (this.revertingTurn) {
      return;
    }
    const fred = this.store.getState().fred;
    const ws = this.getWs();
    const txId = fred.latestTxId;

    if (txId && !this.revertedTxIds.has(txId)) {
      this.revertingTurn = true;
      this.render(true);
      try {
        const res = await executeJournalTxRevert(txId, this.store, this.client, {
          refreshJournal: this.store.getState().journal.open,
        });
        this.revertedTxIds.add(txId);
        if (!ws || !ws.isOpen()) {
          this.store.applyFredEvent({
            type: "journal_reverted",
            tx_id: txId,
            entry: res.entry,
          });
        }
        return;
      } catch (err) {
        if (!fred.checkpointId) {
          const msg = err instanceof Error ? err.message : String(err);
          this.store.pushError(msg);
          this.store.pushToast(`Undo failed for ${txId}: ${msg}`, "error");
          return;
        }
      } finally {
        this.revertingTurn = false;
        this.render(true);
      }
    }

    const cpId = fred.checkpointId;
    if (ws && ws.isOpen()) {
      const recordMap: Record<string, SequenceRecordTS> = {};
      for (const r of this.store.getState().constructs) {
        recordMap[r.id] = r;
      }
      ws.revert(cpId, recordMap);
      return;
    }
    try {
      await this.store.revertToPrePrompt(this.client.hasToken() ? this.client : undefined);
    } catch (err) {
      this.store.pushError(err instanceof Error ? err.message : String(err));
    }
  }

  private renderStepCardEl(card: FredStepCard, defaultCollapsed: boolean): HTMLElement {
    const cardEl = document.createElement("div");
    cardEl.className = `nkl-step-card is-${card.status}`;

    const isOpen = this.stepCardOpenMap.has(card.call_id)
      ? Boolean(this.stepCardOpenMap.get(card.call_id))
      : !defaultCollapsed && !card.collapsed;

    const headBtn = document.createElement("button");
    headBtn.type = "button";
    headBtn.className = "nkl-step-head";
    headBtn.setAttribute("aria-expanded", isOpen ? "true" : "false");
    const durText = card.duration_ms !== null ? `${card.duration_ms.toFixed(1)} ms` : "running...";
    headBtn.innerHTML =
      `<span class="nkl-step-badge is-${escapeMarkdownHtml(card.status)}">${escapeMarkdownHtml(card.status)}</span>` +
      `<strong class="nkl-step-tool">${escapeMarkdownHtml(card.tool_id)}</strong>` +
      `<span class="nkl-step-meta">step ${card.step} · ${escapeMarkdownHtml(durText)}</span>`;
    headBtn.addEventListener("click", () => {
      const nextOpen = !isOpen;
      this.stepCardOpenMap.set(card.call_id, nextOpen);
      if (this.store.getState().fred.stepCards.some((c) => c.call_id === card.call_id)) {
        this.store.toggleStepCardCollapsed(card.call_id);
      }
      this.render(true);
    });
    cardEl.appendChild(headBtn);

    if (isOpen) {
      const body = document.createElement("div");
      body.className = "nkl-step-body";
      const argsPre = document.createElement("pre");
      argsPre.className = "nkl-code-pre";
      argsPre.textContent = `args: ${JSON.stringify(card.arguments, null, 2)}`;
      body.appendChild(argsPre);

      if (card.error) {
        const errDiv = document.createElement("div");
        errDiv.className = "nkl-step-error";
        errDiv.textContent = card.error;
        body.appendChild(errDiv);
      } else if (card.result) {
        const resPre = document.createElement("pre");
        resPre.className = "nkl-code-pre";
        resPre.textContent = `result: ${JSON.stringify(card.result, null, 2).slice(0, 1400)}`;
        body.appendChild(resPre);
      }
      cardEl.appendChild(body);
    }

    return cardEl;
  }

  private renderReasoningDetails(
    id: string,
    reasoningText: string,
    maxInlineDnaBases: number,
    options: { streaming?: boolean; defaultOpen?: boolean } = {},
  ): HTMLElement {
    const details = document.createElement("details");
    details.className = `nkl-fred-reasoning${options.streaming ? " is-streaming" : ""}`;
    const open = this.expandedReasoningIds.has(id) || Boolean(options.defaultOpen);
    details.open = open;
    details.addEventListener("toggle", () => {
      if (details.open) {
        this.expandedReasoningIds.add(id);
      } else {
        this.expandedReasoningIds.delete(id);
      }
    });

    const summary = document.createElement("summary");
    summary.className = "nkl-fred-reasoning-summary";
    summary.textContent = options.streaming
      ? "Thinking trace (streaming...)"
      : "Thinking trace";

    const body = document.createElement("div");
    body.className = "nkl-fred-reasoning-body";
    body.innerHTML = renderFredMarkdown(reasoningText, { maxInlineDnaBases });

    details.append(summary, body);
    return details;
  }

  private renderUiCommandsPills(commands: ReadonlyArray<Record<string, unknown>>): HTMLElement {
    const wrap = document.createElement("div");
    wrap.className = "nkl-fred-ui-pills";
    for (const cmd of commands) {
      const pill = document.createElement("span");
      pill.className = "nkl-fred-ui-pill";
      pill.textContent = formatUiCommandPill(cmd);
      wrap.appendChild(pill);
    }
    return wrap;
  }

  private renderSavedFilePills(cards: ReadonlyArray<FredStepCard>): HTMLElement | null {
    const paths = new Set<string>();
    const pathKeys = ["output_path", "resolved_path", "protocol_path", "saved_path"] as const;
    for (const card of cards) {
      if ((card.status !== "ok" && card.status !== "warning") || !card.result) continue;
      const resObj = card.result as Record<string, unknown>;
      const outObj =
        resObj.output && typeof resObj.output === "object"
          ? (resObj.output as Record<string, unknown>)
          : resObj;
      for (const k of pathKeys) {
        const val = outObj[k];
        if (typeof val === "string" && val.trim().length > 0) {
          paths.add(val.trim());
        }
      }
    }
    if (paths.size === 0) return null;

    const seqExtRe = /\.(nkl|nkl\.gz|dna|gb|gbk|genbank|fa|fasta|fna|embl|oc\.json)$/i;
    const wrap = document.createElement("div");
    wrap.className = "nkl-fred-file-pills";
    wrap.dataset.testid = "fred-saved-file-pills";

    for (const savedPath of paths) {
      const base = savedPath.split("/").pop() || savedPath;
      const isSeq = seqExtRe.test(savedPath);
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "nkl-fred-file-pill";
      btn.dataset.savedPath = savedPath;
      btn.textContent = isSeq ? `Open ${base}` : `Saved: ${savedPath}`;
      btn.title = savedPath;
      btn.addEventListener("click", () => {
        if (isSeq) {
          void this.client
            .openSequence({ path: savedPath })
            .then((res) => {
              this.store.openConstruct(res.record, {
                activate: true,
                path: res.resolved_path || savedPath,
              });
              this.store.pushToast(`Opened ${savedPath}`, "ok");
            })
            .catch((err) => {
              this.store.pushError(String(err));
            });
        } else {
          this.store.setActiveFlyout("explorer");
          this.store.pushToast(`Saved in workspace: ${savedPath}`, "info");
        }
      });
      wrap.appendChild(btn);
    }
    return wrap;
  }

  private renderEmptyState(): HTMLElement {
    const empty = document.createElement("div");
    empty.className = "nkl-empty nkl-fred-empty";

    const desc = document.createElement("p");
    desc.className = "nkl-fred-empty-text";
    desc.textContent =
      "Fred sees your active construct, selection, open tabs, and 3D residues. Ask a question or start from a quick action:";
    empty.appendChild(desc);

    const quickActions: readonly QuickActionSpec[] = [
      {
        id: "annotate",
        label: "Annotate Active Construct",
        prompt:
          "Annotate features, promoters, CDSs, terminators, and origins on the active construct.",
      },
      {
        id: "primers",
        label: "Design Cloning Primers",
        prompt:
          "Design PCR amplification primers with Tm and secondary-structure QC for the active construct.",
      },
      {
        id: "wizards",
        label: "Open Wizard Gallery",
        onAction: () => this.store.openWizardHost(null),
      },
      {
        id: "workspace",
        label: "Summarize Workspace",
        prompt: "Summarize the open constructs, selection, and workspace files.",
      },
    ];

    const pillsWrap = document.createElement("div");
    pillsWrap.className = "nkl-fred-quick-actions";
    for (const qa of quickActions) {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "nkl-btn nkl-btn-sm nkl-fred-quick-pill";
      btn.dataset.quickAction = qa.id;
      btn.textContent = qa.label;
      btn.addEventListener("click", () => {
        if (qa.onAction) {
          qa.onAction();
        } else if (qa.prompt) {
          this.submitQuickPrompt(qa.prompt);
        }
      });
      pillsWrap.appendChild(btn);
    }
    empty.appendChild(pillsWrap);
    return empty;
  }

  private syncControls(): void {
    const state = this.store.getState();
    const fred = state.fred;
    const layout = state.layout;

    // Clean collapse when closed or width <= 0
    const collapsed = !layout.fredDockOpen || layout.fredDockWidthPx <= 0;
    this.container.hidden = collapsed;
    this.container.classList.toggle("is-collapsed", collapsed);
    if (!this.container.classList.contains("nkl-fred-host")) {
      if (collapsed) {
        this.container.style.display = "none";
        this.container.style.width = "0px";
      } else {
        this.container.style.display = "flex";
        this.container.style.width = "";
      }
    }

    if (fred.showReasoningTrace !== this.lastStoreReasoningPref) {
      this.lastStoreReasoningPref = fred.showReasoningTrace;
      this.showReasoning = fred.showReasoningTrace;
    }

    for (const msg of fred.messages) {
      if (msg.role === "system" && msg.txId) {
        this.revertedTxIds.add(msg.txId);
      }
    }

    const dockMode = layout.fredDockMode;
    this.container.dataset.dockMode = dockMode;
    this.container.classList.toggle("is-mode-right", dockMode === "right");
    this.container.classList.toggle("is-mode-bottom", dockMode === "bottom");
    this.container.classList.toggle("is-mode-wide", dockMode === "wide");
    for (const [mode, btn] of this.modeBtns.entries()) {
      const active = mode === dockMode;
      btn.classList.toggle("is-active", active);
      btn.setAttribute("aria-pressed", active ? "true" : "false");
    }

    for (const [tMode, btn] of this.thinkingModeBtns.entries()) {
      const active = tMode === fred.thinkingMode;
      btn.classList.toggle("is-active", active);
      btn.setAttribute("aria-pressed", active ? "true" : "false");
    }

    if (fred.streaming && fred.turnStartedAtMs !== null) {
      if (this.elapsedTimerId === null) {
        this.elapsedTimerId = setInterval(() => {
          if (this.destroyed) {
            this.stopElapsedTimer();
            return;
          }
          const curFred = this.store.getState().fred;
          if (!curFred.streaming || curFred.turnStartedAtMs === null) {
            this.stopElapsedTimer();
            return;
          }
          const elapsedEl = this.timelineEl.querySelector(".nkl-fred-elapsed");
          if (elapsedEl) {
            const secs = Math.max(0, (Date.now() - curFred.turnStartedAtMs) / 1000);
            elapsedEl.textContent = `Thinking (${secs.toFixed(1)}s)...`;
          }
          const hudTimer = this.statusHudEl.querySelector(".nkl-fred-hud-timer");
          if (hudTimer) {
            const secs = Math.max(0, (Date.now() - curFred.turnStartedAtMs) / 1000);
            hudTimer.textContent = `${secs.toFixed(1)}s`;
          }
        }, 250);
        if (
          typeof this.elapsedTimerId === "object" &&
          this.elapsedTimerId !== null &&
          "unref" in this.elapsedTimerId
        ) {
          (this.elapsedTimerId as { unref: () => void }).unref();
        }
      }
    } else {
      this.stopElapsedTimer();
    }

    // .md Agent Picker dropdown + readiness badge
    const agentItems =
      fred.agents.length > 0
        ? fred.agents.map((a) => ({
            name: a.name,
            label: `${a.name} (${a.ready ? "ready" : "unavailable"})`,
            ready: a.ready,
            driver: a.driver,
          }))
        : [
            {
              name: fred.activeAgent || "fred-local",
              label: fred.activeAgent || "fred-local",
              ready: true,
              driver: "openai_compat",
            },
          ];
    const curAgentOpts = Array.from(this.agentSelect.options)
      .map((o) => `${o.value}:${o.textContent}`)
      .join(",");
    const nextAgentOpts = agentItems.map((a) => `${a.name}:${a.label}`).join(",");
    if (curAgentOpts !== nextAgentOpts) {
      this.agentSelect.innerHTML = "";
      for (const a of agentItems) {
        const opt = document.createElement("option");
        opt.value = a.name;
        opt.textContent = a.label;
        this.agentSelect.appendChild(opt);
      }
    }
    if (agentItems.some((a) => a.name === fred.activeAgent)) {
      this.agentSelect.value = fred.activeAgent;
    }
    const activeAgentObj = agentItems.find((a) => a.name === this.agentSelect.value);
    const agentReady = activeAgentObj ? activeAgentObj.ready : true;
    this.agentBadgeEl.textContent = agentReady ? "ready" : "offline";
    this.agentBadgeEl.className = `nkl-fred-agent-badge ${agentReady ? "is-ready" : "is-unavailable"}`;
    this.agentSetupBtnEl.classList.toggle("nkl-btn-danger", !agentReady);

    // Dismissible Active Selection chip above Fred's prompt box
    const activeRec = this.store.getActiveConstruct();
    const selMetrics =
      activeRec && state.selection && !state.selectionChipDismissed
        ? computeSelectionMetrics(
            activeRec.current.seq.join(""),
            state.selection,
            activeRec.current.features,
            activeRec.topology === "circular",
            state.selectionStrand,
          )
        : null;
    if (selMetrics) {
      this.selectionChipEl.hidden = false;
      this.selectionChipEl.style.display = "flex";
      const chipText = `Active Selection: ${selMetrics.start1Based.toLocaleString()}..${selMetrics.end1Based.toLocaleString()} (${selMetrics.lengthBp.toLocaleString()} bp · GC ${selMetrics.gcPct.toFixed(1)}%)`;
      this.selectionChipEl.innerHTML =
        `<span class="nkl-fred-selection-chip-text">${escapeMarkdownHtml(chipText)}</span>` +
        `<button type="button" class="nkl-fred-selection-chip-dismiss" data-testid="fred-selection-chip-dismiss" aria-label="Dismiss active selection context">×</button>`;
      this.selectionChipEl
        .querySelector('[data-testid="fred-selection-chip-dismiss"]')
        ?.addEventListener("click", () => this.store.dismissSelectionChip());
    } else {
      this.selectionChipEl.hidden = true;
      this.selectionChipEl.style.display = "none";
      this.selectionChipEl.innerHTML = "";
    }

    // Auto-surface setup doctor when a CLI turn fails on auth/credentials/unavailable error
    const errText = fred.lastError ?? "";
    if (
      errText &&
      errText !== this.lastAutoDoctorErr &&
      /(auth|login|credential|keyring|token|unavailable|AgentAuthRequired)/i.test(errText)
    ) {
      this.lastAutoDoctorErr = errText;
      this.openDoctorWizard(fred.activeAgent || "agy-flash");
    } else if (
      state.agentDoctorModal.open &&
      state.agentDoctorModal.agentName !== this.lastDoctorAgent &&
      !this.doctorBusy
    ) {
      this.lastDoctorAgent = state.agentDoctorModal.agentName;
      if (state.agentDoctorModal.agentName) {
        void this.runDoctorProbe(state.agentDoctorModal.agentName);
      }
    }
    this.renderDoctorModal();

    // Profile dropdown
    const profileNames =
      fred.profiles.length > 0
        ? fred.profiles.map((p) => ({ name: p.name, label: `${p.name} (${p.model})` }))
        : [{ name: fred.activeProfile, label: fred.activeProfile }];
    const currentOpts = Array.from(this.profileSelect.options)
      .map((o) => o.value)
      .join(",");
    const nextOpts = profileNames.map((p) => p.name).join(",");
    if (currentOpts !== nextOpts) {
      this.profileSelect.innerHTML = "";
      for (const p of profileNames) {
        const opt = document.createElement("option");
        opt.value = p.name;
        opt.textContent = p.label;
        this.profileSelect.appendChild(opt);
      }
    }
    this.profileSelect.value = fred.activeProfile;

    // WS badge & Token budget pill
    this.wsBadgeEl.textContent = formatWsBadgeLabel(fred.wsStatus);
    this.wsBadgeEl.className = `nkl-fred-ws-badge is-${fred.wsStatus}`;
    this.wsBadgeEl.dataset.wsStatus = fred.wsStatus;

    const maxTokens = Math.max(1, state.uiConfig.fred_guards?.max_context_tokens ?? 48000);
    const usedTokens = Math.max(0, fred.estimatedContextTokens);
    const ratio = usedTokens / maxTokens;
    this.budgetPillEl.textContent = `${usedTokens.toLocaleString()} / ${maxTokens.toLocaleString()} tok`;
    this.budgetPillEl.dataset.tokensUsed = String(usedTokens);
    this.budgetPillEl.dataset.tokensMax = String(maxTokens);
    this.budgetPillEl.className = `nkl-fred-budget-pill${
      ratio >= 0.92 ? " is-danger" : ratio >= 0.75 ? " is-warn" : ""
    }`;

    this.confirmToggle.checked = fred.confirmDestructive;
    this.reasoningToggle.checked = this.showReasoning;
    if (this.maxStepsSelect && String(fred.maxSteps || 50) !== this.maxStepsSelect.value) {
      this.maxStepsSelect.value = String(fred.maxSteps || 50);
    }

    const hasRevertableTx = Boolean(fred.latestTxId && !this.revertedTxIds.has(fred.latestTxId));
    this.revertBtn.disabled = this.revertingTurn || (!hasRevertableTx && !fred.checkpointId);
    this.revertBtn.textContent = this.revertingTurn ? "Undoing..." : "Undo Last Turn";
    this.stopBtn.disabled = !fred.streaming;
    this.stopBtn.classList.toggle("is-streaming", fred.streaming);
    this.sendBtn.disabled = fred.streaming;

    // Destructive confirmation banner
    if (fred.pendingDestructivePrompt !== null) {
      this.guardBannerEl.hidden = false;
      this.guardBannerEl.innerHTML = "";
      const msg = document.createElement("div");
      msg.className = "nkl-fred-guard-text";
      msg.textContent = `Confirm mutating prompt: "${fred.pendingDestructivePrompt}"`;
      const btns = document.createElement("div");
      btns.className = "nkl-fred-guard-btns";
      const okBtn = document.createElement("button");
      okBtn.type = "button";
      okBtn.className = "nkl-btn nkl-btn-sm nkl-btn-primary";
      okBtn.textContent = "Confirm & Run";
      okBtn.addEventListener("click", () => {
        const d = this.store.confirmPendingFredPrompt();
        if (d.dispatchPrompt !== null) {
          this.promptInput.value = "";
          this.dispatchPromptOverWs(d.dispatchPrompt);
        }
      });
      const cancelBtn = document.createElement("button");
      cancelBtn.type = "button";
      cancelBtn.className = "nkl-btn nkl-btn-sm";
      cancelBtn.textContent = "Cancel";
      cancelBtn.addEventListener("click", () => this.store.cancelPendingFredPrompt());
      btns.append(okBtn, cancelBtn);
      this.guardBannerEl.append(msg, btns);
    } else {
      this.guardBannerEl.hidden = true;
    }
    this.syncStatusHud();
  }

  private syncStatusHud(): void {
    const fred = this.store.getState().fred;
    const isStreaming = fred.streaming;
    const runningCard = fred.stepCards.find((c) => c.status === "running");
    const elapsedSecs =
      fred.turnStartedAtMs !== null
        ? Math.max(0, (Date.now() - fred.turnStartedAtMs) / 1000).toFixed(1)
        : null;

    this.statusHudEl.innerHTML = "";

    const left = document.createElement("div");
    left.className = "nkl-fred-status-hud-left";

    const badge = document.createElement("span");
    const dot = document.createElement("span");
    dot.className = "nkl-fred-hud-dot";
    badge.appendChild(dot);

    const detail = document.createElement("span");
    detail.className = "nkl-fred-hud-detail";

    const right = document.createElement("div");
    right.className = "nkl-fred-status-hud-right";

    if (isStreaming) {
      if (runningCard) {
        badge.className = "nkl-fred-hud-badge is-tool";
        badge.append(document.createTextNode(`TOOL: ${runningCard.tool_id}`));
        detail.textContent = `Executing step ${runningCard.step}...`;
      } else if (fred.currentStreamingText) {
        badge.className = "nkl-fred-hud-badge is-generating";
        badge.append(document.createTextNode("GENERATING"));
        detail.textContent = "Streaming response...";
      } else {
        badge.className = "nkl-fred-hud-badge is-thinking";
        badge.append(document.createTextNode("THINKING"));
        detail.textContent = fred.currentReasoningText
          ? "Reasoning & planning..."
          : `Connecting to ${fred.activeProfile || "model"}...`;
      }

      if (elapsedSecs !== null) {
        const timer = document.createElement("span");
        timer.className = "nkl-fred-hud-timer";
        timer.dataset.testid = "fred-hud-timer";
        timer.textContent = `${elapsedSecs}s`;
        right.appendChild(timer);
      }

      const hudStop = document.createElement("button");
      hudStop.type = "button";
      hudStop.className = "nkl-btn nkl-btn-xs nkl-btn-danger";
      hudStop.textContent = "Stop";
      hudStop.title = "Cancel active turn";
      hudStop.addEventListener("click", () => this.handleStop());
      right.appendChild(hudStop);
    } else if (fred.lastError) {
      badge.className = "nkl-fred-hud-badge is-error";
      badge.append(document.createTextNode("ERROR"));
      detail.textContent = fred.lastError;
    } else if (fred.turnStopped) {
      badge.className = "nkl-fred-hud-badge is-stopped";
      badge.append(document.createTextNode("STOPPED"));
      detail.textContent = "Turn stopped by user";
    } else {
      badge.className = "nkl-fred-hud-badge is-ready";
      badge.append(document.createTextNode("READY"));
      detail.textContent = "Agent idle · Ready for your prompt";
    }

    left.append(badge, detail);
    this.statusHudEl.append(left, right);

    this.promptInput.disabled = isStreaming;
    this.promptInput.classList.toggle("is-busy", isStreaming);
    if (isStreaming) {
      this.promptInput.placeholder = "Fred is working... Please wait or click Stop to cancel.";
    } else {
      this.promptInput.placeholder =
        "Ask Fred via tools (handles only, no raw DNA) to annotate, design primers, edit, or inspect 3D...";
    }
  }

  private renderTimeline(forceTimeline: boolean): void {
    const state = this.store.getState();
    const fred = state.fred;
    const maxInlineDnaBases = state.uiConfig.fred_guards?.max_inline_dna_bases ?? 120;

    const lastMsg = fred.messages[fred.messages.length - 1];
    const lastTurnAlreadyArchived =
      !fred.streaming &&
      lastMsg?.role === "assistant" &&
      !fred.currentStreamingText &&
      !fred.currentReasoningText &&
      fred.uiCommands.length === 0;

    const timelineKey = JSON.stringify({
      showReasoning: this.showReasoning,
      maxInlineDnaBases,
      streaming: fred.streaming,
      streamLen: fred.currentStreamingText.length,
      reasonLen: fred.currentReasoningText.length,
      lastErr: fred.lastError,
      msgCount: fred.messages.length,
      lastMsgId: lastMsg?.id ?? "",
      cards: fred.stepCards.map((c) => [c.call_id, c.status, c.collapsed, c.duration_ms]),
      uiCmds: fred.uiCommands.length,
      openCards: Array.from(this.stepCardOpenMap.entries()),
      archived: lastTurnAlreadyArchived,
    });

    if (!forceTimeline && timelineKey === this.lastTimelineKey) {
      return;
    }
    this.lastTimelineKey = timelineKey;

    const prevDistFromBottom =
      this.timelineEl.scrollHeight - this.timelineEl.scrollTop - this.timelineEl.clientHeight;
    const wasNearBottom = prevDistFromBottom <= 48 || fred.messages.length !== this.lastMessageCount;
    this.lastMessageCount = fred.messages.length;

    this.timelineEl.innerHTML = "";
    const hasActiveLiveItems =
      !lastTurnAlreadyArchived &&
      (fred.streaming ||
        Boolean(fred.currentStreamingText) ||
        Boolean(fred.currentReasoningText) ||
        fred.stepCards.length > 0 ||
        fred.uiCommands.length > 0);

    if (fred.messages.length === 0 && !hasActiveLiveItems && !fred.lastError) {
      this.timelineEl.appendChild(this.renderEmptyState());
      return;
    }

    for (const msg of fred.messages) {
      const msgEl = document.createElement("div");
      msgEl.className = `nkl-fred-msg is-${msg.role}`;
      msgEl.dataset.messageId = msg.id;

      const roleHead = document.createElement("div");
      roleHead.className = "nkl-fred-msg-head";
      const roleSpan = document.createElement("span");
      roleSpan.className = "nkl-fred-msg-role";
      roleSpan.textContent = msg.role === "assistant" ? "FRED" : msg.role.toUpperCase();
      roleHead.appendChild(roleSpan);

      if (msg.txId) {
        const txBtn = document.createElement("button");
        txBtn.type = "button";
        txBtn.className = "nkl-fred-tx-pill";
        txBtn.textContent = msg.txId;
        txBtn.title = "Inspect transaction in Change Journal";
        txBtn.addEventListener("click", () => this.store.openJournalDrawer(true));
        roleHead.appendChild(txBtn);
      } else if (msg.checkpointId) {
        const cpSpan = document.createElement("span");
        cpSpan.className = "nkl-fred-msg-meta";
        cpSpan.textContent = msg.checkpointId;
        roleHead.appendChild(cpSpan);
      }
      msgEl.appendChild(roleHead);

      if (msg.role === "assistant") {
        if (this.showReasoning && msg.reasoning) {
          msgEl.appendChild(
            this.renderReasoningDetails(`msg_${msg.id}`, msg.reasoning, maxInlineDnaBases, {
              streaming: false,
              defaultOpen: false,
            }),
          );
        }

        if (msg.toolCalls && msg.toolCalls.length > 0) {
          const stepsWrap = document.createElement("div");
          stepsWrap.className = "nkl-fred-steps";
          for (const card of msg.toolCalls) {
            stepsWrap.appendChild(this.renderStepCardEl(card, true));
          }
          msgEl.appendChild(stepsWrap);
        }

        if (msg.uiCommands && msg.uiCommands.length > 0) {
          msgEl.appendChild(this.renderUiCommandsPills(msg.uiCommands));
        }

        if (msg.toolCalls && msg.toolCalls.length > 0) {
          const savedPills = this.renderSavedFilePills(msg.toolCalls);
          if (savedPills) {
            msgEl.appendChild(savedPills);
          }
        }

        const body = document.createElement("div");
        body.className = "nkl-fred-msg-body nkl-md-root";
        body.innerHTML = renderFredMarkdown(msg.content, { maxInlineDnaBases });
        msgEl.appendChild(body);

        const footer = document.createElement("div");
        footer.className = "nkl-fred-msg-footer";
        const parts: string[] = ['<span class="nkl-check-icon">✓</span> Turn complete'];
        if (typeof msg.steps === "number") {
          parts.push(`${msg.steps} step${msg.steps === 1 ? "" : "s"}`);
        }
        if (typeof msg.toolCallsCount === "number" && msg.toolCallsCount > 0) {
          parts.push(`${msg.toolCallsCount} tool call${msg.toolCallsCount === 1 ? "" : "s"}`);
        }
        footer.innerHTML = parts.join(" · ");
        msgEl.appendChild(footer);
      } else {
        const body = document.createElement("div");
        body.className = "nkl-fred-msg-body nkl-fred-plain-body";
        body.textContent = msg.content;
        msgEl.appendChild(body);
      }

      this.timelineEl.appendChild(msgEl);
    }

    if (hasActiveLiveItems) {
      const liveTurn = document.createElement("div");
      liveTurn.className = "nkl-fred-msg is-assistant is-streaming";

      const liveHead = document.createElement("div");
      liveHead.className = "nkl-fred-msg-head";
      const liveRole = document.createElement("span");
      liveRole.className = "nkl-fred-msg-role";
      liveRole.textContent = fred.streaming ? "FRED (streaming)" : "FRED";
    if (fred.streaming && fred.turnStartedAtMs !== null) {
      const secs = Math.max(0, (Date.now() - fred.turnStartedAtMs) / 1000);
      const elapsedSpan = document.createElement("span");
      elapsedSpan.className = "nkl-fred-elapsed";
      elapsedSpan.dataset.testid = "fred-elapsed-timer";
      elapsedSpan.textContent = `Thinking (${secs.toFixed(1)}s)...`;
      liveRole.appendChild(elapsedSpan);
    }
      liveHead.appendChild(liveRole);
      if (fred.streaming) {
        const inlineStop = document.createElement("button");
        inlineStop.type = "button";
        inlineStop.className = "nkl-btn nkl-btn-danger nkl-fred-inline-stop";
        inlineStop.textContent = "Stop";
        inlineStop.setAttribute("aria-label", "Stop Fred while thinking");
        inlineStop.addEventListener("click", () => {
          this.handleStop();
        });
        liveHead.appendChild(inlineStop);
      }
      liveTurn.appendChild(liveHead);

      if (this.showReasoning && fred.currentReasoningText) {
        liveTurn.appendChild(
          this.renderReasoningDetails("live_reasoning", fred.currentReasoningText, maxInlineDnaBases, {
            streaming: fred.streaming,
            defaultOpen: true,
          }),
        );
      }

      if (fred.stepCards.length > 0) {
        const stepsWrap = document.createElement("div");
        stepsWrap.className = "nkl-fred-steps";
        for (const card of fred.stepCards) {
          stepsWrap.appendChild(this.renderStepCardEl(card, false));
        }
        liveTurn.appendChild(stepsWrap);
      }

      if (fred.uiCommands.length > 0) {
        liveTurn.appendChild(
          this.renderUiCommandsPills(fred.uiCommands.map((rec) => rec.command)),
        );
      }

      if (fred.currentStreamingText) {
        const streamBody = document.createElement("div");
        streamBody.className = "nkl-fred-msg-body nkl-md-root";
        streamBody.innerHTML = renderFredMarkdown(fred.currentStreamingText, {
          maxInlineDnaBases,
        });
        liveTurn.appendChild(streamBody);
      } else if (!fred.currentReasoningText && fred.stepCards.length === 0) {
        const livePlaceholder = document.createElement("div");
        livePlaceholder.className = "nkl-fred-live-placeholder";
        livePlaceholder.innerHTML =
          '<span class="nkl-fred-hud-dot" style="background:#ca8a04;animation:nkl-pulse 1.2s infinite ease-in-out"></span> Waiting for model response...';
        liveTurn.appendChild(livePlaceholder);
      }

      this.timelineEl.appendChild(liveTurn);
    }

    if (fred.lastError) {
      const errEl = document.createElement("div");
      errEl.className = "nkl-fred-error";
      errEl.textContent = fred.lastError;
      this.timelineEl.appendChild(errEl);
    }

    if (wasNearBottom || fred.streaming) {
      this.timelineEl.scrollTop = this.timelineEl.scrollHeight;
    }
  }

  render(forceTimeline = false): void {
    this.syncControls();
    this.renderTimeline(forceTimeline);
  }

  private stopElapsedTimer(): void {
    if (this.elapsedTimerId !== null) {
      clearInterval(this.elapsedTimerId);
      this.elapsedTimerId = null;
    }
  }

  destroy(): void {
    this.destroyed = true;
    this.stopElapsedTimer();
    this.cancelScheduledTimelineRender();
    this.unbindChips();
    this.unsubscribe();
  }
}
