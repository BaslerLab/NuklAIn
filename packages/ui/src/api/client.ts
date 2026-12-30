// Typed HTTP and WebSocket client for the NuklAIn localhost sidecar daemon.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type {
  AgentStatusSummaryTS,
  CloningProtocolTS,
  FredStreamEventTS,
  JournalEntryTS,
  LLMProfileSummaryTS,
  PedigreeGraphTS,
  ProvenanceSpanTS,
  SequenceRecordTS,
  ToolManifestSummaryTS,
  UiConfigBundleTS,
  WizardDefinitionTS,
  WizardManifestTS,
  WizardRunResultTS,
  WorkspaceContextTS,
} from "../generated/schemas.ts";

export interface BootstrapPayload {
  token?: string;
  version?: string;
  attribution?: string;
}

export interface Residue3D {
  x: number;
  y: number;
  z: number;
  resSeq: number;
  resName: string;
  chain: string;
}

export interface HealthResponse {
  status: string;
  version: string;
  attribution: string;
}

export interface ToolListResponse {
  tools: ToolManifestSummaryTS[];
  count: number;
}

export interface ToolInvokeResponse {
  tool_id: string;
  status: "ok" | "warning";
  output: Record<string, unknown>;
  effective_settings: Record<string, unknown>;
  settings_sha256: string;
  warnings: string[];
}

export interface WorkspaceFileEntry {
  path: string;
  size: number;
  ext: string;
}

export interface WorkspaceFilesResponse {
  workspace_root: string;
  files: WorkspaceFileEntry[];
}

export interface SequenceOpenRequest {
  path?: string | null;
  content?: string | null;
  content_base64?: string | null;
  filename?: string | null;
  format?: string | null;
  name?: string | null;
}

export interface UiSettingsResponse {
  settings: UiConfigBundleTS;
  version: string;
}

export interface UiCommandResponse {
  status: string;
  output: Record<string, unknown>;
  ui_command?: Record<string, unknown>;
  settings?: UiConfigBundleTS | null;
}

export interface WizardListResponse {
  wizards: WizardManifestTS[];
  count: number;
}

export interface WizardDetailResponse extends WizardDefinitionTS {
  readme_markdown?: string;
}

export interface WizardSettingsPatchResponse extends WizardDetailResponse {
  tx_id?: string;
}

export interface WizardInvokePayload {
  inputs?: Record<string, unknown>;
  settings_overrides?: Record<string, unknown>;
  settings_patch?: Record<string, unknown>;
  open_records?: Record<string, SequenceRecordTS>;
  active_construct_id?: string | null;
  out_dir?: string | null;
  mode?: "preview" | "pilot_one" | "run" | "batch_scale";
  pilot_target?: string | null;
}

export interface DocsIndexItem {
  id: string;
  category: string;
  title: string;
  summary?: string;
}

export interface DocsIndexResponse {
  items: DocsIndexItem[];
  keybindings: Record<string, string>;
  attribution: string;
}

export interface DocPageResponse {
  id: string;
  category: string;
  title: string;
  markdown: string;
}

export interface JournalListResponse {
  entries: JournalEntryTS[];
  count: number;
}

export interface JournalRevertResponse {
  entry: JournalEntryTS;
  ui_settings: UiConfigBundleTS;
  open_records: SequenceRecordTS[];
}

export interface SequenceOpenResponse {
  record: SequenceRecordTS;
  path: string | null;
}

export interface SequenceSaveResponse {
  id: string;
  path: string;
  sha256: string;
}

export interface DemoSequenceResponse {
  record: SequenceRecordTS;
  residues_3d: Residue3D[];
}

export interface HistoryCheckoutResponse {
  record: SequenceRecordTS;
}

export interface FredProfilesResponse {
  default_profile: string;
  active_profile: string;
  profiles: LLMProfileSummaryTS[];
}

export interface FredProfileSetResponse {
  active_profile: string;
  model: string;
}

export interface FredCheckpointResponse {
  checkpoint_id: string;
}

export interface FredRevertResponse {
  restored: SequenceRecordTS[];
}

export interface FredStopResponse {
  stopped: boolean;
}

export interface FredResetResponse {
  reset: boolean;
}

export interface ConstructSyncRequest {
  construct_hashes?: Record<string, string>;
  open_records?: Record<string, SequenceRecordTS> | SequenceRecordTS[];
  replace?: boolean;
  active_construct_id?: string | null;
  context?: WorkspaceContextTS | Record<string, unknown>;
}

export interface ConstructSyncResponse {
  open_construct_ids: string[];
  missing_construct_ids: string[];
}

export interface AgentsListResponse {
  active_agent: string;
  agents: AgentStatusSummaryTS[];
  count: number;
}

export interface AgentSelectResponse {
  type: "agent_set";
  active_agent: string;
  driver: string;
}

export interface AgentRunResponse {
  agent: string;
  done: Record<string, unknown>;
  events: Record<string, unknown>[];
}

export interface AgentDoctorCheck {
  name: string;
  ok: boolean;
  detail?: string;
}

export interface AgentDoctorReport {
  agent?: string;
  name?: string;
  ready: boolean;
  binary_found?: boolean;
  binary_path?: string | null;
  credentials_ok?: boolean;
  credentials_detail?: string;
  bwrap_ok?: boolean;
  mcp_ok?: boolean;
  checks?: AgentDoctorCheck[];
  remediation?: string[];
  login_commands?: string[];
  detail?: string;
  [key: string]: unknown;
}

export type FredThinkingMode = "off" | "fast" | "auto" | "deep";

export interface EnzymeCatalogEntryTS {
  name: string;
  site: string;
  cut_5?: number;
  cut_3?: number;
  cut_top?: number;
  cut_bottom?: number;
  overhang_type?: string;
  overhang?: string;
  overhang_seq?: string;
  compatible_with?: string[];
  min_5prime_flank_bp?: number;
  recommended_clamp_seq?: string;
  opt_temp_c?: number;
  heat_inactivation?: string;
  buffers?: Record<string, unknown>;
  is_common?: boolean;
  is_type_iis?: boolean;
  dam_blocked?: boolean;
  dcm_blocked?: boolean;
  cpg_blocked?: boolean;
}

export interface EnzymesCatalogResponse {
  preset: string;
  count: number;
  enzymes: EnzymeCatalogEntryTS[];
}

export interface EnzymeSetSummaryTS {
  id: string;
  label: string;
  description?: string;
  source: string;
  count: number | null;
  enzymes?: string[];
  unknown_tokens?: string[];
  path?: string;
}

export interface EnzymeSetsListResponse {
  sets: EnzymeSetSummaryTS[];
  virtual_presets: EnzymeSetSummaryTS[];
}

export interface EnzymeSetSaveResponse {
  saved: boolean;
  set: EnzymeSetSummaryTS | null;
  unknown_tokens: string[];
  sets: EnzymeSetSummaryTS[];
}

export interface HistoryPedigreeResponse {
  pedigree: PedigreeGraphTS;
  provenance_spans: ProvenanceSpanTS[];
}

export interface HistoryProtocolResponse {
  protocol: CloningProtocolTS;
  markdown: string;
  html: string;
  saved_path?: string | null;
}

export interface UiLiveStateResponse {
  workspace_root: string;
  active_construct_id: string | null;
  active_agent: string;
  open_constructs: Record<string, unknown>[];
  ui_context: Record<string, unknown>;
  ui_settings: UiConfigBundleTS;
}

export interface UiDiagnosticsResponse {
  stored?: boolean;
  diagnostics?: Record<string, unknown>;
  [key: string]: unknown;
}

export interface WebSocketLike {
  readonly readyState: number;
  onopen: ((ev: unknown) => void) | null;
  onclose: ((ev: unknown) => void) | null;
  onerror: ((ev: unknown) => void) | null;
  onmessage: ((ev: { data: unknown }) => void) | null;
  send(data: string): void;
  close(code?: number, reason?: string): void;
}

export type FetchLike = (input: string, init?: RequestInit) => Promise<Response>;
export type WebSocketFactory = (url: string) => WebSocketLike;

export interface DaemonClientOptions {
  baseUrl?: string;
  token?: string;
  fetchImpl?: FetchLike;
  webSocketFactory?: WebSocketFactory;
}

export type FredWsStatus = "connecting" | "open" | "closed" | "error";

export interface FredPromptOptions {
  context?: WorkspaceContextTS | Record<string, unknown>;
  auto_checkpoint?: boolean;
  records?: SequenceRecordTS[];
  open_records?: Record<string, SequenceRecordTS> | SequenceRecordTS[];
  construct_hashes?: Record<string, string>;
  agent?: string | null;
  thinking_mode?: FredThinkingMode;
  max_steps?: number;
}

export class DaemonApiError extends Error {
  status: number;
  detail: unknown;

  constructor(status: number, message: string, detail?: unknown) {
    super(message);
    this.name = "DaemonApiError";
    this.status = status;
    this.detail = detail;
  }
}

export function resolveDaemonToken(
  explicitToken?: string,
  explicitBaseUrl?: string,
): string {
  if (explicitToken && explicitToken.trim()) {
    return explicitToken.trim();
  }
  const g = globalThis as unknown as {
    window?: { __NUKLAIN_BOOTSTRAP__?: BootstrapPayload };
    location?: { search?: string };
  };
  const bootToken = g.window?.__NUKLAIN_BOOTSTRAP__?.token;
  if (typeof bootToken === "string" && bootToken.trim()) {
    return bootToken.trim();
  }
  const search = g.location?.search;
  if (typeof search === "string" && search.length > 0) {
    const params = new URLSearchParams(search);
    const qTok = params.get("token");
    if (qTok && qTok.trim()) {
      return qTok.trim();
    }
  }
  if (explicitBaseUrl && explicitBaseUrl.includes("?")) {
    try {
      const parsed = new URL(explicitBaseUrl, "http://127.0.0.1");
      const urlTok = parsed.searchParams.get("token");
      if (urlTok && urlTok.trim()) {
        return urlTok.trim();
      }
    } catch {
      // Ignore malformed URL hints
    }
  }
  return "";
}

export function resolveDaemonBaseUrl(explicitBaseUrl?: string): string {
  if (explicitBaseUrl && explicitBaseUrl.trim()) {
    const raw = explicitBaseUrl.trim();
    if (raw.includes("?") || raw.includes("#")) {
      try {
        const parsed = new URL(raw);
        const path = parsed.pathname === "/" ? "" : parsed.pathname.replace(/\/+$/, "");
        return `${parsed.origin}${path}`;
      } catch {
        // Fall back to string strip
      }
    }
    return raw.replace(/\/+$/, "");
  }
  const g = globalThis as unknown as {
    location?: { origin?: string; protocol?: string };
  };
  const proto = g.location?.protocol;
  const origin = g.location?.origin;
  if ((proto === "http:" || proto === "https:") && origin) {
    return origin.replace(/\/+$/, "");
  }
  return "http://127.0.0.1:8765";
}

export class FredWsController {
  private ws: WebSocketLike;
  private status: FredWsStatus;
  private eventListeners: Set<(event: FredStreamEventTS) => void>;
  private statusListeners: Set<(status: FredWsStatus) => void>;
  private pendingFrames: string[];

  constructor(ws: WebSocketLike) {
    this.ws = ws;
    this.status = ws.readyState === 1 ? "open" : "connecting";
    this.eventListeners = new Set();
    this.statusListeners = new Set();
    this.pendingFrames = [];

    this.ws.onopen = () => {
      this.setStatus("open");
      const queued = this.pendingFrames.splice(0, this.pendingFrames.length);
      for (const frame of queued) {
        this.ws.send(frame);
      }
    };

    this.ws.onclose = () => {
      this.setStatus("closed");
    };

    this.ws.onerror = () => {
      this.setStatus("error");
    };

    this.ws.onmessage = (ev: { data: unknown }) => {
      const raw = typeof ev.data === "string" ? ev.data : String(ev.data ?? "");
      if (!raw) {
        return;
      }
      try {
        const parsed = JSON.parse(raw) as FredStreamEventTS;
        for (const listener of this.eventListeners) {
          listener(parsed);
        }
      } catch (err) {
        const msg = err instanceof Error ? err.message : String(err);
        for (const listener of this.eventListeners) {
          listener({ type: "error", detail: `Invalid WS JSON frame: ${msg}` });
        }
      }
    };
  }

  private setStatus(next: FredWsStatus): void {
    this.status = next;
    for (const listener of this.statusListeners) {
      listener(next);
    }
  }

  private sendJson(payload: Record<string, unknown>): void {
    const encoded = JSON.stringify(payload);
    if (this.ws.readyState === 1) {
      this.ws.send(encoded);
      return;
    }
    if (this.status === "connecting") {
      this.pendingFrames.push(encoded);
      return;
    }
    throw new Error(`Fred WebSocket is not open (status=${this.status}).`);
  }

  getStatus(): FredWsStatus {
    return this.status;
  }

  isOpen(): boolean {
    return this.ws.readyState === 1;
  }

  onEvent(listener: (event: FredStreamEventTS) => void): () => void {
    this.eventListeners.add(listener);
    return () => {
      this.eventListeners.delete(listener);
    };
  }

  onStatusChange(listener: (status: FredWsStatus) => void): () => void {
    this.statusListeners.add(listener);
    return () => {
      this.statusListeners.delete(listener);
    };
  }

  sendPrompt(prompt: string, options: FredPromptOptions = {}): void {
    const payload: Record<string, unknown> = {
      type: "prompt",
      prompt,
      auto_checkpoint: options.auto_checkpoint ?? true,
    };
    if (options.context !== undefined) {
      payload.context = options.context;
    }
    if (options.records !== undefined) {
      payload.records = options.records;
    }
    if (options.open_records !== undefined) {
      payload.open_records = options.open_records;
    }
    if (options.construct_hashes !== undefined) {
      payload.construct_hashes = options.construct_hashes;
    }
    if (options.agent !== undefined && options.agent !== null) {
      payload.agent = options.agent;
    }
    if (options.thinking_mode !== undefined) {
      payload.thinking_mode = options.thinking_mode;
    }
    if (options.max_steps !== undefined) {
      payload.max_steps = options.max_steps;
    }
    this.sendJson(payload);
  }

  syncState(payload: {
    open_records?: Record<string, SequenceRecordTS> | SequenceRecordTS[];
    construct_hashes?: Record<string, string>;
    active_construct_id: string | null;
    context?: WorkspaceContextTS | Record<string, unknown>;
    replace?: boolean;
  }): void {
    this.sendJson({
      type: "sync_state",
      open_records: payload.open_records ?? undefined,
      construct_hashes: payload.construct_hashes ?? undefined,
      active_construct_id: payload.active_construct_id,
      context: payload.context ?? undefined,
      replace: payload.replace ?? false,
    });
  }

  stop(): void {
    this.sendJson({ type: "stop" });
  }

  reset(): void {
    this.sendJson({ type: "reset" });
  }

  setProfile(profile: string): void {
    this.sendJson({ type: "set_profile", profile });
  }

  setAgent(agent: string): void {
    this.sendJson({ type: "set_agent", agent });
  }

  setThinkingMode(thinking_mode: FredThinkingMode): void {
    this.sendJson({ type: "set_thinking_mode", thinking_mode });
  }

  revert(
    checkpointId?: string | null,
    records?: Record<string, SequenceRecordTS> | null,
  ): void {
    const payload: Record<string, unknown> = { type: "revert" };
    if (checkpointId !== undefined) {
      payload.checkpoint_id = checkpointId;
    }
    if (records !== undefined && records !== null) {
      payload.records = records;
    }
    this.sendJson(payload);
  }

  ping(): void {
    this.sendJson({ type: "ping" });
  }

  close(code?: number, reason?: string): void {
    this.ws.close(code, reason);
  }
}

export class DaemonClient {
  readonly baseUrl: string;
  private token: string;
  private fetchImpl: FetchLike;
  private webSocketFactory: WebSocketFactory;

  constructor(options: DaemonClientOptions = {}) {
    this.baseUrl = resolveDaemonBaseUrl(options.baseUrl);
    this.token = resolveDaemonToken(options.token, options.baseUrl);
    this.fetchImpl =
      options.fetchImpl ??
      ((input: string, init?: RequestInit) => globalThis.fetch(input, init));
    this.webSocketFactory =
      options.webSocketFactory ??
      ((url: string) => {
        const Ctor = (globalThis as unknown as { WebSocket: new (u: string) => WebSocketLike })
          .WebSocket;
        return new Ctor(url);
      });
  }

  getToken(): string {
    return this.token;
  }

  setToken(token: string): void {
    this.token = token.trim();
  }

  hasToken(): boolean {
    return this.token.length > 0;
  }

  private async requestJson<T>(
    method: string,
    path: string,
    body?: unknown,
    requireAuth = true,
  ): Promise<T> {
    const headers: Record<string, string> = {
      Accept: "application/json",
    };
    if (requireAuth && this.token) {
      headers.Authorization = `Bearer ${this.token}`;
    }
    const init: RequestInit = { method, headers };
    if (body !== undefined) {
      headers["Content-Type"] = "application/json";
      init.body = JSON.stringify(body);
    }

    const url = `${this.baseUrl}${path.startsWith("/") ? path : `/${path}`}`;
    const res = await this.fetchImpl(url, init);
    const text = await res.text();
    let parsed: unknown = null;
    if (text) {
      try {
        parsed = JSON.parse(text);
      } catch {
        parsed = text;
      }
    }
    if (!res.ok) {
      const detail =
        typeof parsed === "object" && parsed !== null && "detail" in parsed
          ? (parsed as { detail: unknown }).detail
          : parsed;
      const msg =
        typeof detail === "string"
          ? detail
          : `Daemon HTTP ${res.status} on ${method} ${path}`;
      throw new DaemonApiError(res.status, msg, detail);
    }
    return parsed as T;
  }

  health(): Promise<HealthResponse> {
    return this.requestJson<HealthResponse>("GET", "/api/health", undefined, false);
  }

  listTools(): Promise<ToolListResponse> {
    return this.requestJson<ToolListResponse>("GET", "/api/tools");
  }

  invokeTool(
    toolId: string,
    input: Record<string, unknown>,
    settings?: Record<string, unknown> | null,
    options?: { settings_file?: string | null; surface?: "gui" | "cli" | "mcp" | "fred" | "campaign" | "python" },
  ): Promise<ToolInvokeResponse> {
    return this.requestJson<ToolInvokeResponse>(
      "POST",
      `/api/tools/${encodeURIComponent(toolId)}`,
      {
        input,
        settings: settings ?? null,
        settings_file: options?.settings_file ?? null,
        surface: options?.surface ?? "gui",
      },
    );
  }

  listWorkspaceFiles(): Promise<WorkspaceFilesResponse> {
    return this.requestJson<WorkspaceFilesResponse>("GET", "/api/workspace/files");
  }

  openSequence(req: SequenceOpenRequest): Promise<SequenceOpenResponse> {
    return this.requestJson<SequenceOpenResponse>("POST", "/api/sequences/open", req);
  }

  saveSequence(
    record: SequenceRecordTS,
    path: string,
    format?: string | null,
  ): Promise<SequenceSaveResponse> {
    return this.requestJson<SequenceSaveResponse>("POST", "/api/sequences/save", {
      record,
      path,
      format: format ?? null,
    });
  }

  openDemoSequence(): Promise<DemoSequenceResponse> {
    return this.requestJson<DemoSequenceResponse>("POST", "/api/sequences/demo", {});
  }

  historyCheckout(
    recordOrId: SequenceRecordTS | string,
    targetOpId: string | null = null,
  ): Promise<HistoryCheckoutResponse> {
    const body =
      typeof recordOrId === "string"
        ? { record_id: recordOrId, target_op_id: targetOpId }
        : { record: recordOrId, target_op_id: targetOpId };
    return this.requestJson<HistoryCheckoutResponse>("POST", "/api/history/checkout", body);
  }

  listFredProfiles(): Promise<FredProfilesResponse> {
    return this.requestJson<FredProfilesResponse>("GET", "/api/fred/profiles");
  }

  setFredProfile(profile: string): Promise<FredProfileSetResponse> {
    return this.requestJson<FredProfileSetResponse>("POST", "/api/fred/profile", { profile });
  }

  checkpointFred(
    records?: SequenceRecordTS[] | null,
    label = "manual",
  ): Promise<FredCheckpointResponse> {
    return this.requestJson<FredCheckpointResponse>("POST", "/api/fred/checkpoint", {
      records: records ?? null,
      label,
    });
  }

  revertFred(
    checkpointId?: string | null,
    records?: Record<string, SequenceRecordTS> | null,
  ): Promise<FredRevertResponse> {
    return this.requestJson<FredRevertResponse>("POST", "/api/fred/revert", {
      checkpoint_id: checkpointId ?? null,
      records: records ?? null,
    });
  }

  openSequenceBase64(req: {
    filename: string;
    content_base64: string;
    format?: string | null;
  }): Promise<SequenceOpenResponse> {
    return this.requestJson<SequenceOpenResponse>("POST", "/api/sequences/open", req);
  }

  importConstruct(req: SequenceOpenRequest): Promise<SequenceOpenResponse> {
    return this.requestJson<SequenceOpenResponse>("POST", "/api/constructs/import", req);
  }

  getUiSettings(): Promise<UiSettingsResponse> {
    return this.requestJson<UiSettingsResponse>("GET", "/api/ui/settings");
  }

  patchUiSettings(
    patch: Record<string, unknown>,
    options: { actor?: string; summary?: string } = {},
  ): Promise<UiSettingsResponse> {
    return this.requestJson<UiSettingsResponse>("PATCH", "/api/ui/settings", {
      patch,
      actor: options.actor ?? "ui",
      summary: options.summary ?? "Update plain-text UI settings",
    });
  }

  resetUiSettings(): Promise<UiSettingsResponse> {
    return this.requestJson<UiSettingsResponse>("POST", "/api/ui/settings/reset", {});
  }

  sendUiCommand(payload: Record<string, unknown>): Promise<UiCommandResponse> {
    return this.requestJson<UiCommandResponse>("POST", "/api/ui/command", payload);
  }

  listWizards(category?: string): Promise<WizardListResponse> {
    const query = category ? `?category=${encodeURIComponent(category)}` : "";
    return this.requestJson<WizardListResponse>("GET", `/api/wizards${query}`);
  }

  getWizard(wizardId: string): Promise<WizardDetailResponse> {
    return this.requestJson<WizardDetailResponse>(
      "GET",
      `/api/wizards/${encodeURIComponent(wizardId)}`,
    );
  }

  patchWizardSettings(
    wizardId: string,
    patch: Record<string, unknown>,
  ): Promise<WizardSettingsPatchResponse> {
    return this.requestJson<WizardSettingsPatchResponse>(
      "PATCH",
      `/api/wizards/${encodeURIComponent(wizardId)}/settings`,
      patch,
    );
  }

  previewWizard(
    wizardId: string,
    payload: WizardInvokePayload = {},
  ): Promise<WizardRunResultTS> {
    return this.requestJson<WizardRunResultTS>(
      "POST",
      `/api/wizards/${encodeURIComponent(wizardId)}/preview`,
      payload,
    );
  }

  runWizard(
    wizardId: string,
    payload: WizardInvokePayload = {},
  ): Promise<WizardRunResultTS> {
    return this.requestJson<WizardRunResultTS>(
      "POST",
      `/api/wizards/${encodeURIComponent(wizardId)}/run`,
      payload,
    );
  }

  getDocsIndex(): Promise<DocsIndexResponse> {
    return this.requestJson<DocsIndexResponse>("GET", "/api/docs/index");
  }

  getDocPage(id: string): Promise<DocPageResponse> {
    return this.requestJson<DocPageResponse>(
      "GET",
      `/api/docs/page?id=${encodeURIComponent(id)}`,
    );
  }

  listJournal(limit = 30, includeReverted = true): Promise<JournalListResponse> {
    return this.requestJson<JournalListResponse>(
      "GET",
      `/api/journal?limit=${encodeURIComponent(String(limit))}&include_reverted=${includeReverted ? "true" : "false"}`,
    );
  }

  revertJournalTx(txId: string): Promise<JournalRevertResponse> {
    return this.requestJson<JournalRevertResponse>(
      "POST",
      `/api/journal/${encodeURIComponent(txId)}/revert`,
      {},
    );
  }

  stopFred(): Promise<FredStopResponse> {
    return this.requestJson<FredStopResponse>("POST", "/api/fred/stop", {});
  }

  resetFred(): Promise<FredResetResponse> {
    return this.requestJson<FredResetResponse>("POST", "/api/fred/reset", {});
  }

  syncConstructs(payload: ConstructSyncRequest): Promise<ConstructSyncResponse> {
    return this.requestJson<ConstructSyncResponse>("POST", "/api/constructs/sync", payload);
  }

  listAgents(): Promise<AgentsListResponse> {
    return this.requestJson<AgentsListResponse>("GET", "/api/agents");
  }

  selectAgent(agent: string): Promise<AgentSelectResponse> {
    return this.requestJson<AgentSelectResponse>("POST", "/api/agents/select", { agent });
  }

  runAgent(
    agentName: string,
    prompt: string,
    sandbox?: "bwrap" | "direct",
  ): Promise<AgentRunResponse> {
    const body: Record<string, unknown> = { prompt };
    if (sandbox !== undefined) {
      body.sandbox = sandbox;
    }
    return this.requestJson<AgentRunResponse>(
      "POST",
      `/api/agents/${encodeURIComponent(agentName)}/run`,
      body,
    );
  }

  runAgentDoctor(agentName: string): Promise<AgentDoctorReport> {
    return this.requestJson<AgentDoctorReport>(
      "POST",
      `/api/agents/${encodeURIComponent(agentName)}/doctor`,
      {},
    );
  }

  listEnzymes(preset: string = "all"): Promise<EnzymesCatalogResponse> {
    return this.requestJson<EnzymesCatalogResponse>(
      "GET",
      `/api/enzymes?preset=${encodeURIComponent(preset)}`,
    );
  }

  listEnzymeSets(): Promise<EnzymeSetsListResponse> {
    return this.requestJson<EnzymeSetsListResponse>("GET", "/api/enzymes/sets");
  }

  saveCustomEnzymeSet(payload: {
    name: string;
    text: string;
    description?: string;
  }): Promise<EnzymeSetSaveResponse> {
    return this.requestJson<EnzymeSetSaveResponse>("POST", "/api/enzymes/sets", payload);
  }

  getPedigree(payload: {
    record?: SequenceRecordTS;
    record_id?: string;
  }): Promise<HistoryPedigreeResponse> {
    return this.requestJson<HistoryPedigreeResponse>("POST", "/api/history/pedigree", payload);
  }

  getProtocol(payload: {
    record?: SequenceRecordTS;
    record_id?: string;
    format?: "md" | "html" | "json";
    save_to_workspace?: boolean;
    output_path?: string;
  }): Promise<HistoryProtocolResponse> {
    return this.requestJson<HistoryProtocolResponse>("POST", "/api/history/protocol", {
      format: "md",
      ...payload,
    });
  }

  getUiState(): Promise<UiLiveStateResponse> {
    return this.requestJson<UiLiveStateResponse>("GET", "/api/ui/state");
  }

  getUiDiagnostics(): Promise<Record<string, unknown>> {
    return this.requestJson<Record<string, unknown>>("GET", "/api/ui/diagnostics");
  }

  postUiDiagnostics(diagnostics: Record<string, unknown>): Promise<UiDiagnosticsResponse> {
    return this.requestJson<UiDiagnosticsResponse>("POST", "/api/ui/diagnostics", diagnostics);
  }

  buildFredWsUrl(): string {
    const wsBase = this.baseUrl.replace(/^http:/i, "ws:").replace(/^https:/i, "wss:");
    const q = this.token ? `?token=${encodeURIComponent(this.token)}` : "";
    return `${wsBase}/ws/fred${q}`;
  }

  connectFredWs(): FredWsController {
    const ws = this.webSocketFactory(this.buildFredWsUrl());
    return new FredWsController(ws);
  }
}
