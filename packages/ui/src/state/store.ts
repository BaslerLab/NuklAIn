// Observable workbench state store, Dockview layout model, and Fred reducer.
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
import type {
  DaemonClient,
  EnzymeCatalogEntryTS,
  EnzymeSetSummaryTS,
  FredThinkingMode,
  FredWsStatus,
  Residue3D,
  WorkspaceFileEntry,
} from "../api/client.ts";
import {
  computeFeatureUnionInterval,
  computePrimerPairAmpliconInterval,
  computeSelectionMetrics,
  computeUniversalShiftSelection,
  isTechnicalInternalFeature,
} from "./selection_math.ts";

export type DockPaneId =
  | "map"
  | "circular"
  | "linear"
  | "sequence"
  | "enzymes"
  | "primers"
  | "gel"
  | "history"
  | "molstar"
  | "tools"
  | "wizards";

export type DockGroupId = "primary" | "secondary";

export interface DockPaneDescriptor {
  id: DockPaneId;
  title: string;
  shortLabel: string;
}

export const DOCK_PANES: readonly DockPaneDescriptor[] = [
  { id: "map", title: "Map View", shortLabel: "Map" },
  { id: "circular", title: "Circular Map", shortLabel: "Circular" },
  { id: "linear", title: "Linear Map", shortLabel: "Linear" },
  { id: "sequence", title: "Sequence & Translation", shortLabel: "Sequence" },
  { id: "enzymes", title: "Enzymes", shortLabel: "Enzymes" },
  { id: "primers", title: "Primers", shortLabel: "Primers" },
  { id: "gel", title: "Virtual Gel", shortLabel: "Virtual Gel" },
  { id: "history", title: "History DAG", shortLabel: "History" },
  { id: "molstar", title: "3D Structure (Mol*)", shortLabel: "3D Mol*" },
  { id: "tools", title: "Tools", shortLabel: "Tools" },
  { id: "wizards", title: "Wizards", shortLabel: "Wizards" },
];

export type FredDockMode = "right" | "bottom" | "wide";

export type LayoutPresetId = "cloning" | "sequence_focus" | "structure_3d" | "fred_wide";

export type TranslationModeId =
  | "off"
  | "cds_only"
  | "1frame"
  | "3frame"
  | "6frame"
  | "three_frame"
  | "six_frame"
  | "none";

export type ActivityFlyoutId =
  | "explorer"
  | "tools"
  | "wizards"
  | "agents"
  | "journal"
  | "settings";

export interface DockLayoutState {
  splitEnabled: boolean;
  splitRatio: number;
  activePrimaryPane: DockPaneId;
  activeSecondaryPane: DockPaneId;
  paneGroups: Record<DockPaneId, DockGroupId>;
  fredDockOpen: boolean;
  fredDockWidthPx: number;
  explorerOpen: boolean;
  explorerWidthPx: number;
  fredDockMode: FredDockMode;
  fredDockHeightPx: number;
  secondaryHidden: boolean;
  activePreset: LayoutPresetId;
  autoHideMolstarWhenEmpty: boolean;
  molstarExplicitlyShown: boolean;
  molstarDismissed: boolean;
  viewTabsPosition: "bottom" | "top";
  splitOrientation: "vertical" | "horizontal";
  activityRailOpen: boolean;
  activeFlyout: ActivityFlyoutId | null;
  activityRailWidthPx: number;
  flyoutWidthPx: number;
  showLayerStrip: boolean;
  showBottomBar: boolean;
  showStatusFooter: boolean;
  visibleBottomTabs: string[];
}

export type FredStepStatus = "running" | "ok" | "warning" | "error";

export interface FredStepCard {
  call_id: string;
  tool_id: string;
  arguments: Record<string, unknown>;
  step: number;
  status: FredStepStatus;
  startedAtMs: number;
  duration_ms: number | null;
  result: Record<string, unknown> | null;
  error: string | null;
  collapsed: boolean;
}

export interface FredUiCommandRecord {
  command: Record<string, unknown>;
  step: number;
  timestampMs: number;
}

export interface FredChatEntry {
  id: string;
  role: "user" | "assistant" | "system";
  content: string;
  reasoning?: string;
  toolCalls?: FredStepCard[];
  uiCommands?: Record<string, unknown>[];
  steps?: number;
  toolCallsCount?: number;
  checkpointId?: string | null;
  txId?: string | null;
}

export interface FredDockState {
  profiles: LLMProfileSummaryTS[];
  activeProfile: string;
  agents: AgentStatusSummaryTS[];
  activeAgent: string;
  thinkingMode: FredThinkingMode;
  maxSteps: number;
  turnStartedAtMs: number | null;
  wsStatus: FredWsStatus;
  streaming: boolean;
  turnStopped?: boolean;
  currentStreamingText: string;
  currentReasoningText: string;
  messages: FredChatEntry[];
  stepCards: FredStepCard[];
  uiCommands: FredUiCommandRecord[];
  showReasoningTrace: boolean;
  confirmDestructive: boolean;
  pendingDestructivePrompt: string | null;
  checkpointId: string | null;
  latestTxId: string | null;
  lastError: string | null;
  estimatedContextTokens: number;
  syncedConstructHashes: Record<string, string>;
}

export interface LayerVisibilityState {
  features: boolean;
  enzymes: boolean;
  primers: boolean;
  orfs: boolean;
  translations: boolean;
  crispr: boolean;
}

export interface PrimerSelectionPair {
  forwardId: string | null;
  reverseId: string | null;
}

export interface WizardHostState {
  open: boolean;
  catalog: WizardManifestTS[];
  activeWizardId: string | null;
  definition: WizardDefinitionTS | null;
  currentStepIndex: number;
  inputs: Record<string, unknown>;
  settingsPatch: Record<string, unknown>;
  previewResult: WizardRunResultTS | null;
  runResult: WizardRunResultTS | null;
  busy: boolean;
  error: string | null;
}

export interface PlateHeatmapModalState {
  open: boolean;
  title: string;
  plateData: Record<string, unknown> | null;
}

export interface HelpModalState {
  open: boolean;
  activeDocId: string;
  query: string;
}

export type ContextMenuTargetKind =
  | "sequence"
  | "feature"
  | "primer"
  | "enzyme"
  | "circular_canvas"
  | "linear_canvas"
  | "gel_band"
  | "construct_tab"
  | "history_node";

export interface GelBandContextRef {
  laneId: string;
  laneName: string;
  sizeBp: number;
  bandIndex: number;
}

export interface ContextMenuState {
  open: boolean;
  x: number;
  y: number;
  constructId: string | null;
  bp: number | null;
  featureId: string | null;
  primerId: string | null;
  enzyme: string | null;
  targetKind?: ContextMenuTargetKind;
  gelBand?: GelBandContextRef | null;
  historyOpId?: string | null;
  constructTabId?: string | null;
}

export interface AnnotationDialogState {
  open: boolean;
  mode: "feature" | "primer";
  initialStart: number;
  initialEnd: number;
  strand: 1 | -1;
  label: string;
  featureType: string;
  featureId: string | null;
  primerName: string;
  tm: number | null;
}

export interface JournalDrawerState {
  open: boolean;
  entries: JournalEntryTS[];
  loading: boolean;
  error: string | null;
}

export interface WorkbenchToast {
  id: string;
  level: "info" | "ok" | "warning" | "error";
  message: string;
  createdAtMs?: number;
  timeoutMs?: number;
  paused?: boolean;
}

export interface DigestGelLaneSpec {
  id: string;
  name: string;
  fragmentSizesBp: number[];
}

export interface SelectionSnapshot {
  constructId: string | null;
  selection: [number, number] | null;
  selectedFeatures: string[];
  highlightedResidues: string[];
}

export type BasesPerRowMode = "auto_fit_10" | "fixed";

export interface PcrSettingsState {
  polymerase: "Q5" | "Phusion" | "Taq" | "Platinum_II";
  annealingTempMode: "auto" | "manual";
  annealingTempC: number | null;
  dmsoPct: number;
  tmMethod: "santalucia1998" | "breslauer1986";
  saltCorrection: "owczarzy2008" | "owczarzy2004" | "santalucia1998";
  naMm: number;
  mgMm: number;
  dntpMm: number;
  primerConcNm: number;
  cycles: number;
  phosphorylatePrimers: boolean;
}

export interface AgentDoctorModalState {
  open: boolean;
  agentName: string | null;
}

export interface ConstructQcIssueTS {
  severity: "error" | "warn" | "info";
  category: string;
  start: number;
  end: number;
  feature_id: string | null;
  message: string;
}

export interface ConstructQcReportTS {
  status: "pass" | "warn" | "fail";
  score: number;
  summary_counts: {
    error: number;
    warn: number;
    info: number;
    total: number;
    cds_checked?: number;
    by_category?: Record<string, number>;
  };
  cds_checks?: Array<Record<string, unknown>>;
  issues: ConstructQcIssueTS[];
}

export interface ConstructQcModalState {
  open: boolean;
  loading: boolean;
  error: string | null;
  constructId: string | null;
  report: ConstructQcReportTS | null;
  summary: string | null;
}

export interface WorkbenchState {
  theme: "light" | "dark";
  workspaceRoot: string;
  workspaceFiles: WorkspaceFileEntry[];
  tools: ToolManifestSummaryTS[];
  enzymeCatalog: EnzymeCatalogEntryTS[];
  enzymeSets: EnzymeSetSummaryTS[];
  damDcmHostMode: "dam_plus" | "dam_minus";
  customEnzymeModalOpen: boolean;
  constructs: SequenceRecordTS[];
  constructPaths: Record<string, string | null>;
  dirtyConstructIds: Record<string, boolean>;
  activeConstructId: string | null;
  residues3dByConstruct: Record<string, Residue3D[]>;
  selection: [number, number] | null;
  selectionAnchor: [number, number] | null;
  selectionStrand: 1 | -1;
  selectionChipDismissed: boolean;
  sequenceJumpTarget: { bp: number; nonce: number } | null;
  selectedFeatures: string[];
  highlightedResidues: string[];
  recentErrors: string[];
  digestPreviewLanes: DigestGelLaneSpec[];
  uiConfig: UiConfigBundleTS;
  layers: LayerVisibilityState;
  translationMode: TranslationModeId;
  basesPerRow: number;
  basesPerRowMode: BasesPerRowMode;
  autoFitBasesPerRow: number;
  enzymePreset: string;
  motifQuery: string;
  showComplementStrand: boolean;
  mapColorMode: "feature_type" | "ancestor_origin";
  armedDigestEnzymes: string[];
  pcrSettings: PcrSettingsState;
  historyViewMode: "dag" | "pedigree";
  protocolDrawerOpen: boolean;
  pedigreeByConstruct: Record<
    string,
    { pedigree: PedigreeGraphTS; provenanceSpans: ProvenanceSpanTS[] }
  >;
  protocolByConstruct: Record<
    string,
    { protocol: CloningProtocolTS; markdown: string; html: string; savedPath?: string | null }
  >;
  pendingFetchRequest: { provider: string; accession: string } | null;
  pendingExportRequest: {
    constructId: string | null;
    view: string;
    format: "svg" | "png" | "jpg" | "pdf";
    outputPath: string | null;
  } | null;
  selectedPrimers: PrimerSelectionPair;
  gelSettings: { percentAgarose: number; ladder: "1kb_plus" | "100bp" };
  historyDiff: { baseOpId: string | null; compareOpId: string | null };
  commandPaletteOpen: boolean;
  fileDialogMode: null | "new_sequence" | "paste_sequence" | "save_as";
  helpModal: HelpModalState;
  wizardHost: WizardHostState;
  plateHeatmap: PlateHeatmapModalState;
  contextMenu: ContextMenuState;
  annotationDialog: AnnotationDialogState;
  journal: JournalDrawerState;
  agentDoctorModal: AgentDoctorModalState;
  constructQc: ConstructQcModalState;
  toasts: WorkbenchToast[];
  layout: DockLayoutState;
  fred: FredDockState;
}

const DESTRUCTIVE_PROMPT_RE =
  /\b(delete|remove|drop|erase|truncate|overwrite|save|write|insert|replace|mutate|edit|flip|revcomp|reverse[- ]complement|set_origin|rotate|digest|cut|ligate|assemble|revert|restore|modify|modify_seq)\b/i;

export function isPotentiallyDestructivePrompt(prompt: string): boolean {
  return DESTRUCTIVE_PROMPT_RE.test(prompt);
}

export function createDefaultUiConfig(): UiConfigBundleTS {
  return {
    layout: {
      explorer_width_px: 260,
      fred_dock_width_px: 380,
      fred_dock_position: "right",
      fred_bottom_height_px: 260,
      primary_pane: "map",
      secondary_pane: "sequence",
      split_enabled: false,
      split_ratio: 0.62,
      auto_hide_molstar_when_empty: true,
      visible_panes: [
        "map",
        "sequence",
        "enzymes",
        "primers",
        "gel",
        "history",
      ],
      view_tabs_position: "bottom",
      split_orientation: "vertical",
      show_activity_rail: true,
      activity_rail_width_px: 44,
      flyout_width_px: 260,
      show_layer_strip: true,
      show_status_footer: true,
      fred_dock_open: true,
      visible_bottom_tabs: [
        "map",
        "sequence",
        "enzymes",
        "primers",
        "gel",
        "history",
        "molstar",
      ],
    },
    fred: {
      confirm_policy: "autonomous_tracked",
      show_thinking_trace: true,
      stream_markdown: true,
      default_dock_mode: "right",
      max_tool_steps: 16,
      active_profile: "local_openai_compat",
      thinking_mode: "auto",
    },
    sequence_view: {
      translation_mode: "cds_only",
      show_primers: true,
      show_enzymes: true,
      show_features: true,
      show_ruler: true,
      bases_per_row: 80,
      bases_per_row_mode: "auto_fit_10",
      enzyme_label_density: "compact",
      show_complement_strand: false,
      font_size_px: 13,
      row_gap_px: 6,
    },
    primers: {
      show_on_circular: true,
      show_on_linear: true,
      show_on_sequence: true,
      show_5prime_tails: true,
      show_labels: true,
      fwd_color: "#0284c7",
      rev_color: "#ea580c",
      selected_color: "#22c55e",
      arrow_width_px: 3,
    },
    pcr: {
      polymerase: "Q5",
      annealing_temp_mode: "auto",
      annealing_temp_c: null,
      dmso_pct: 0,
      tm_method: "santalucia1998",
      salt_correction: "owczarzy2008",
      na_mm: 50,
      mg_mm: 2,
      dntp_mm: 0.2,
      primer_conc_nm: 500,
      cycles: 30,
      phosphorylate_primers: false,
    },
    circular_map: {
      show_primers: true,
      show_enzymes: true,
      show_features: true,
      show_gc_ring: false,
      label_style: "leader",
      ring_stroke_px: 2.5,
      feature_arc_width_px: 14.0,
      enzyme_tick_px: 8.0,
      label_font_size_px: 10.0,
      max_visible_labels: 48,
      color_mode: "feature_type",
    },
    linear_map: {
      lane_height_px: 20,
      lane_gap_px: 6,
      ruler_y_px: 48,
      color_mode: "feature_type",
    },
    notifications: {
      auto_dismiss: true,
      info_timeout_ms: 4000,
      warning_timeout_ms: 6500,
      error_timeout_ms: 10000,
      max_visible: 3,
      pause_on_hover: true,
      position: "bottom-right",
    },
    fred_guards: {
      max_inline_dna_bases: 120,
      max_thinking_chars: 32000,
      max_context_tokens: 48000,
      max_identical_errors: 2,
      repeat_ngram_abort: true,
      chunk_stall_timeout_s: 45.0,
    },
    palettes: {
      feature_colors: {
        promoter: "#16a34a",
        CDS: "#2563eb",
        origin: "#9333ea",
        rep_origin: "#0284c7",
        terminator: "#dc2626",
        resistance: "#d97706",
        tag: "#0891b2",
        primer_bind: "#7c3aed",
        crispr_site: "#e11d48",
        misc_feature: "#64748b",
        rbs: "#ea580c",
        gene: "#ca8a04",
        regulatory: "#0d9488",
        protein_bind: "#db2777",
        default: "#475569",
      },
      surface_bg: "#f8fafc",
      surface_panel: "#ffffff",
      text_primary: "#0f172a",
      accent_primary: "#0284c7",
      enzyme_color: "#b91c1c",
      gel_band_color: "#22d3ee",
      plate_pass_color: "#22c55e",
      plate_warn_color: "#f59e0b",
      plate_fail_color: "#ef4444",
      dark_surface_bg: "#0b1120",
      dark_surface_panel: "#0f172a",
      dark_text_primary: "#e2e8f0",
      canvas_bg_light: "#ffffff",
      canvas_bg_dark: "#0f172a",
      backbone_stroke_light: "#334155",
      backbone_stroke_dark: "#64748b",
      selection_fill_hex: "#0ea5e9",
      ancestor_palette: [
        "#2563eb",
        "#16a34a",
        "#7c3aed",
        "#d97706",
        "#db2777",
        "#0d9488",
        "#dc2626",
        "#4f46e5",
      ],
    },
    keybindings: {
      bindings: {
        command_palette: "Ctrl+K",
        open_file: "Ctrl+O",
        save_file: "Ctrl+S",
        find_motif: "Ctrl+F",
        run_pcr_wizard: "Ctrl+Shift+P",
        toggle_fred_wide: "Ctrl+Shift+F",
        undo_fred_tx: "Ctrl+Z",
        help_docs: "F1",
        open_help: "F1",
        toggle_fred: "Ctrl+J",
        toggle_fred_dock: "Ctrl+J",
        toggle_activity_rail: "Ctrl+B",
        toggle_complement_strand: "Alt+C",
        undo_last_tx: "Ctrl+Z",
        open_pcr_wizard: "Ctrl+Shift+P",
      },
    },
    version: "5.0.0",
  };
}

export interface CssVarTarget {
  style?: {
    setProperty(name: string, value: string): void;
  };
}

export function applyUiConfigToDocument(
  bundle: UiConfigBundleTS,
  root?: CssVarTarget | null,
): Record<string, string> {
  const vars: Record<string, string> = {
    "--nkl-fred-width": `${bundle.layout.fred_dock_width_px}px`,
    "--nkl-explorer-width": `${bundle.layout.explorer_width_px}px`,
    "--nkl-fred-height": `${bundle.layout.fred_bottom_height_px}px`,
    "--nkl-rail-width": `${bundle.layout.activity_rail_width_px ?? 44}px`,
    "--nkl-flyout-width": `${bundle.layout.flyout_width_px ?? 260}px`,
    "--nkl-seq-font-size": `${bundle.sequence_view?.font_size_px ?? 13}px`,
    "--nkl-seq-row-gap": `${bundle.sequence_view?.row_gap_px ?? 6}px`,
    "--nkl-font-scale": "1",
    "--nkl-surface-bg": bundle.palettes.surface_bg,
    "--nkl-surface-panel": bundle.palettes.surface_panel,
    "--nkl-text-primary": bundle.palettes.text_primary,
    "--nkl-accent-primary": bundle.palettes.accent_primary,
    "--nkl-enzyme-color": bundle.palettes.enzyme_color,
    "--nkl-gel-band-color": bundle.palettes.gel_band_color,
    "--nkl-plate-pass-color": bundle.palettes.plate_pass_color,
    "--nkl-plate-warn-color": bundle.palettes.plate_warn_color,
    "--nkl-plate-fail-color": bundle.palettes.plate_fail_color,
    "--nkl-dark-surface-bg": bundle.palettes.dark_surface_bg ?? "#0b1120",
    "--nkl-dark-surface-panel": bundle.palettes.dark_surface_panel ?? "#0f172a",
    "--nkl-dark-text-primary": bundle.palettes.dark_text_primary ?? "#e2e8f0",
    "--nkl-canvas-bg-light": bundle.palettes.canvas_bg_light ?? "#ffffff",
    "--nkl-canvas-bg-dark": bundle.palettes.canvas_bg_dark ?? "#0f172a",
    "--nkl-backbone-stroke-light": bundle.palettes.backbone_stroke_light ?? "#334155",
    "--nkl-backbone-stroke-dark": bundle.palettes.backbone_stroke_dark ?? "#64748b",
    "--nkl-selection-fill": bundle.palettes.selection_fill_hex ?? "#0ea5e9",
    "--nkl-primer-fwd-color": bundle.primers.fwd_color,
    "--nkl-primer-rev-color": bundle.primers.rev_color,
    "--nkl-primer-selected-color": bundle.primers.selected_color,
  };
  const g = globalThis as unknown as { document?: { documentElement?: CssVarTarget } };
  const target = root ?? g.document?.documentElement ?? null;
  if (target?.style && typeof target.style.setProperty === "function") {
    for (const [k, v] of Object.entries(vars)) {
      target.style.setProperty(k, v);
    }
  }
  return vars;
}

export function createInitialFredState(): FredDockState {
  return {
    profiles: [],
    activeProfile: "local_openai_compat",
    agents: [],
    activeAgent: "fred-local",
    thinkingMode: "auto",
    maxSteps: 50,
    turnStartedAtMs: null,
    wsStatus: "closed",
    streaming: false,
    turnStopped: false,
    currentStreamingText: "",
    currentReasoningText: "",
    messages: [],
    stepCards: [],
    uiCommands: [],
    showReasoningTrace: true,
    confirmDestructive: false,
    pendingDestructivePrompt: null,
    checkpointId: null,
    latestTxId: null,
    lastError: null,
    estimatedContextTokens: 0,
    syncedConstructHashes: {},
  };
}

export function createInitialDockLayout(): DockLayoutState {
  return {
    splitEnabled: false,
    splitRatio: 0.62,
    activePrimaryPane: "map",
    activeSecondaryPane: "sequence",
    paneGroups: {
      map: "primary",
      circular: "primary",
      linear: "primary",
      sequence: "primary",
      enzymes: "primary",
      primers: "primary",
      gel: "primary",
      history: "primary",
      molstar: "primary",
      tools: "primary",
      wizards: "primary",
    },
    fredDockOpen: true,
    fredDockWidthPx: 380,
    explorerOpen: true,
    explorerWidthPx: 260,
    fredDockMode: "right",
    fredDockHeightPx: 260,
    secondaryHidden: true,
    activePreset: "cloning",
    autoHideMolstarWhenEmpty: true,
    molstarExplicitlyShown: false,
    molstarDismissed: false,
    viewTabsPosition: "bottom",
    splitOrientation: "vertical",
    activityRailOpen: true,
    activeFlyout: "explorer",
    activityRailWidthPx: 44,
    flyoutWidthPx: 260,
    showLayerStrip: true,
    showBottomBar: true,
    showStatusFooter: true,
    visibleBottomTabs: [
      "map",
      "sequence",
      "enzymes",
      "primers",
      "gel",
      "history",
      "molstar",
    ],
  };
}

export function createInitialWorkbenchState(): WorkbenchState {
  const uiConfig = createDefaultUiConfig();
  return {
    theme: "light",
    workspaceRoot: ".",
    workspaceFiles: [],
    tools: [],
    enzymeCatalog: [],
    enzymeSets: [],
    damDcmHostMode: "dam_plus",
    customEnzymeModalOpen: false,
    constructs: [],
    constructPaths: {},
    dirtyConstructIds: {},
    activeConstructId: null,
    residues3dByConstruct: {},
    selection: null,
    selectionAnchor: null,
    selectionStrand: 1,
    selectionChipDismissed: false,
    sequenceJumpTarget: null,
    selectedFeatures: [],
    highlightedResidues: [],
    recentErrors: [],
    digestPreviewLanes: [],
    uiConfig,
    layers: {
      features: true,
      enzymes: true,
      primers: true,
      orfs: false,
      translations: true,
      crispr: true,
    },
    translationMode: "cds_only",
    basesPerRow: 80,
    basesPerRowMode: "auto_fit_10",
    autoFitBasesPerRow: 80,
    enzymePreset: "standard_cloning",
    motifQuery: "",
    showComplementStrand: false,
    mapColorMode: "feature_type",
    armedDigestEnzymes: [],
    pcrSettings: {
      polymerase: "Q5",
      annealingTempMode: "auto",
      annealingTempC: null,
      dmsoPct: 0,
      tmMethod: "santalucia1998",
      saltCorrection: "owczarzy2008",
      naMm: 50,
      mgMm: 2.0,
      dntpMm: 0.2,
      primerConcNm: 500,
      cycles: 30,
      phosphorylatePrimers: false,
    },
    historyViewMode: "dag",
    protocolDrawerOpen: false,
    pedigreeByConstruct: {},
    protocolByConstruct: {},
    pendingFetchRequest: null,
    pendingExportRequest: null,
    selectedPrimers: { forwardId: null, reverseId: null },
    gelSettings: { percentAgarose: 1.0, ladder: "1kb_plus" },
    historyDiff: { baseOpId: null, compareOpId: null },
    commandPaletteOpen: false,
    fileDialogMode: null,
    helpModal: { open: false, activeDocId: "guide:quickstart", query: "" },
    wizardHost: {
      open: false,
      catalog: [],
      activeWizardId: null,
      definition: null,
      currentStepIndex: 0,
      inputs: {},
      settingsPatch: {},
      previewResult: null,
      runResult: null,
      busy: false,
      error: null,
    },
    plateHeatmap: { open: false, title: "Plate QC Heatmap", plateData: null },
    contextMenu: {
      open: false,
      x: 0,
      y: 0,
      constructId: null,
      bp: null,
      featureId: null,
      primerId: null,
      enzyme: null,
    },
    annotationDialog: {
      open: false,
      mode: "feature",
      initialStart: 0,
      initialEnd: 100,
      strand: 1,
      label: "",
      featureType: "misc_feature",
      featureId: null,
      primerName: "",
      tm: null,
    },
    journal: { open: false, entries: [], loading: false, error: null },
    agentDoctorModal: { open: false, agentName: null },
    constructQc: {
      open: false,
      loading: false,
      error: null,
      constructId: null,
      report: null,
      summary: null,
    },
    toasts: [],
    layout: createInitialDockLayout(),
    fred: createInitialFredState(),
  };
}

export function isMolstarVisible(state: WorkbenchState): boolean {
  if (state.layout.molstarExplicitlyShown || state.layout.activePrimaryPane === "molstar") {
    return true;
  }
  if (state.layout.molstarDismissed) {
    return false;
  }
  if (!state.layout.autoHideMolstarWhenEmpty) {
    return true;
  }
  const active =
    (state.activeConstructId
      ? state.constructs.find((c) => c.id === state.activeConstructId)
      : undefined) ?? state.constructs[0];
  if (!active) {
    return false;
  }
  const residues = state.residues3dByConstruct[active.id];
  if (Array.isArray(residues) && residues.length > 0) {
    return true;
  }
  if (Array.isArray(active.current.structures_3d) && active.current.structures_3d.length > 0) {
    return true;
  }
  if ((active.molecule || "").toUpperCase() === "PROTEIN") {
    return true;
  }
  return active.current.features.some(
    (f) => f.type === "structure" || f.type === "domain",
  );
}

export interface PromptSubmissionDecision {
  state: FredDockState;
  dispatchPrompt: string | null;
  requiresConfirmation: boolean;
}

export function preparePromptSubmission(
  state: FredDockState,
  rawPrompt: string,
  nowMs = Date.now(),
): PromptSubmissionDecision {
  const prompt = rawPrompt.trim();
  if (!prompt) {
    return { state, dispatchPrompt: null, requiresConfirmation: false };
  }
  if (state.confirmDestructive && isPotentiallyDestructivePrompt(prompt)) {
    return {
      state: {
        ...state,
        pendingDestructivePrompt: prompt,
        lastError: null,
      },
      dispatchPrompt: null,
      requiresConfirmation: true,
    };
  }
  return {
    state: startFredPromptTurn(state, prompt, nowMs),
    dispatchPrompt: prompt,
    requiresConfirmation: false,
  };
}

export function startFredPromptTurn(
  state: FredDockState,
  prompt: string,
  nowMs = Date.now(),
): FredDockState {
  const entry: FredChatEntry = {
    id: `user_${nowMs}_${state.messages.length}`,
    role: "user",
    content: prompt,
  };
  return {
    ...state,
    streaming: true,
    turnStopped: false,
    turnStartedAtMs: nowMs,
    currentStreamingText: "",
    currentReasoningText: "",
    stepCards: [],
    uiCommands: [],
    pendingDestructivePrompt: null,
    lastError: null,
    messages: [...state.messages, entry],
  };
}

export function confirmPendingFredPrompt(
  state: FredDockState,
  nowMs = Date.now(),
): PromptSubmissionDecision {
  const pending = state.pendingDestructivePrompt;
  if (!pending) {
    return { state, dispatchPrompt: null, requiresConfirmation: false };
  }
  return {
    state: startFredPromptTurn(state, pending, nowMs),
    dispatchPrompt: pending,
    requiresConfirmation: false,
  };
}

export function cancelPendingFredPrompt(state: FredDockState): FredDockState {
  if (state.pendingDestructivePrompt === null) {
    return state;
  }
  return {
    ...state,
    pendingDestructivePrompt: null,
  };
}

function estimateTokensFromFredState(state: FredDockState): number {
  let chars = state.currentStreamingText.length + state.currentReasoningText.length;
  for (const m of state.messages) {
    chars += (m.content?.length ?? 0) + (m.reasoning?.length ?? 0);
  }
  for (const c of state.stepCards) {
    chars += (c.tool_id?.length ?? 0) + 64;
  }
  return Math.max(0, Math.ceil(chars / 4));
}

export function reduceFredStreamEvent(
  state: FredDockState,
  event: FredStreamEventTS,
  nowMs = Date.now(),
): FredDockState {
  switch (event.type) {
    case "thinking_delta": {
      if (state.turnStopped) {
        return state;
      }
      const next: FredDockState = {
        ...state,
        streaming: true,
        currentStreamingText: state.currentStreamingText + event.delta,
        lastError: null,
      };
      return { ...next, estimatedContextTokens: estimateTokensFromFredState(next) };
    }
    case "reasoning_delta": {
      if (state.turnStopped) {
        return state;
      }
      const chunk = event.text || event.delta || "";
      const next: FredDockState = {
        ...state,
        streaming: true,
        currentReasoningText: state.currentReasoningText + chunk,
        lastError: null,
      };
      return { ...next, estimatedContextTokens: estimateTokensFromFredState(next) };
    }
    case "ui_command": {
      const nextCmds = [
        ...state.uiCommands,
        {
          command: event.command ?? {},
          step: event.step ?? 0,
          timestampMs: nowMs,
        },
      ];
      return {
        ...state,
        uiCommands: nextCmds,
      };
    }
    case "ui_settings_updated": {
      return state;
    }
    case "journal_tx": {
      return {
        ...state,
        latestTxId: event.tx_id,
      };
    }
    case "journal_reverted": {
      const note: FredChatEntry = {
        id: `journal_revert_${nowMs}_${state.messages.length}`,
        role: "system",
        content: `Reverted ChangeJournal transaction ${event.tx_id}: ${event.entry.summary}`,
        txId: event.tx_id,
      };
      return {
        ...state,
        messages: [...state.messages, note],
      };
    }
    case "sync_ack": {
      return state;
    }
    case "tool_call_started": {
      if (state.turnStopped) {
        return state;
      }
      const card: FredStepCard = {
        call_id: event.call_id,
        tool_id: event.tool_id,
        arguments: event.arguments ?? {},
        step: event.step,
        status: "running",
        startedAtMs: nowMs,
        duration_ms: null,
        result: null,
        error: null,
        collapsed: false,
      };
      const existingIdx = state.stepCards.findIndex((c) => c.call_id === event.call_id);
      const nextCards =
        existingIdx >= 0
          ? state.stepCards.map((c, idx) => (idx === existingIdx ? card : c))
          : [...state.stepCards, card];
      return {
        ...state,
        streaming: true,
        stepCards: nextCards,
      };
    }
    case "tool_call_finished": {
      if (state.turnStopped) {
        return state;
      }
      let matched = false;
      const nextCards = state.stepCards.map((card) => {
        if (card.call_id !== event.call_id) {
          return card;
        }
        matched = true;
        return {
          ...card,
          status: event.status,
          duration_ms: event.duration_ms,
          result: event.result ?? null,
          error: event.error ?? null,
        };
      });
      if (!matched) {
        nextCards.push({
          call_id: event.call_id,
          tool_id: event.tool_id,
          arguments: {},
          step: event.step,
          status: event.status,
          startedAtMs: nowMs,
          duration_ms: event.duration_ms,
          result: event.result ?? null,
          error: event.error ?? null,
          collapsed: false,
        });
      }
      return {
        ...state,
        stepCards: nextCards,
      };
    }
    case "assistant_done": {
      if (state.turnStopped) {
        return state;
      }
      const text = (event.content || state.currentStreamingText).trim();
      const reasoning = state.currentReasoningText.trim();
      const assistantEntry: FredChatEntry = {
        id: `assistant_${nowMs}_${state.messages.length}`,
        role: "assistant",
        content: text || "(completed)",
        reasoning: reasoning || undefined,
        toolCalls: state.stepCards.length > 0 ? [...state.stepCards] : undefined,
        uiCommands:
          state.uiCommands.length > 0
            ? state.uiCommands.map((c) => c.command)
            : undefined,
        steps: event.steps,
        toolCallsCount: event.tool_calls_count,
        checkpointId: event.checkpoint_id ?? null,
        txId: event.tx_id ?? state.latestTxId ?? null,
      };
      const nextDone: FredDockState = {
        ...state,
        streaming: false,
        turnStopped: false,
        turnStartedAtMs: null,
        currentStreamingText: "",
        currentReasoningText: "",
        uiCommands: [],
        checkpointId: event.checkpoint_id ?? state.checkpointId,
        latestTxId: event.tx_id ?? state.latestTxId,
        messages: [...state.messages, assistantEntry],
      };
      return { ...nextDone, estimatedContextTokens: estimateTokensFromFredState(nextDone) };
    }
    case "stopped": {
      if (!state.streaming && state.turnStopped) {
        return state;
      }
      const partial = state.currentStreamingText.trim();
      const reasoning = state.currentReasoningText.trim();
      const updatedCards: FredStepCard[] = state.stepCards.map((c) =>
        c.status === "running"
          ? { ...c, status: "error", error: c.error ?? "Stopped by user" }
          : c,
      );
      const hasContent = partial.length > 0 || reasoning.length > 0 || updatedCards.length > 0;
      const nextMessages: FredChatEntry[] = hasContent
        ? [
            ...state.messages,
            {
              id: `assistant_stopped_${nowMs}_${state.messages.length}`,
              role: "assistant" as const,
              content: partial ? `${partial}\n\n[Stopped by user]` : "[Stopped by user]",
              reasoning: reasoning || undefined,
              toolCalls: updatedCards.length > 0 ? [...updatedCards] : undefined,
            },
          ]
        : [
            ...state.messages,
            {
              id: `assistant_stopped_${nowMs}_${state.messages.length}`,
              role: "assistant" as const,
              content: "[Stopped by user]",
            },
          ];
      return {
        ...state,
        streaming: false,
        turnStopped: true,
        turnStartedAtMs: null,
        currentStreamingText: "",
        currentReasoningText: "",
        messages: nextMessages,
        stepCards: updatedCards,
      };
    }
    case "reset_ok": {
      return {
        ...state,
        streaming: false,
        turnStopped: false,
        turnStartedAtMs: null,
        currentStreamingText: "",
        currentReasoningText: "",
        messages: [],
        stepCards: [],
        uiCommands: [],
        pendingDestructivePrompt: null,
        lastError: null,
        estimatedContextTokens: 0,
      };
    }
    case "profile_set": {
      return {
        ...state,
        activeProfile: event.profile,
      };
    }
    case "agent_set": {
      return {
        ...state,
        activeAgent: event.active_agent,
      };
    }
    case "reverted": {
      const restoredIds = event.restored.map((r) => r.id).join(", ");
      const note: FredChatEntry = {
        id: `revert_${nowMs}_${state.messages.length}`,
        role: "system",
        content: restoredIds
          ? `Reverted ${restoredIds} to pre-prompt checkpoint${event.checkpoint_id ? ` (${event.checkpoint_id})` : ""}.`
          : "Reverted to pre-prompt checkpoint.",
        checkpointId: event.checkpoint_id ?? null,
      };
      return {
        ...state,
        streaming: false,
        checkpointId: null,
        messages: [...state.messages, note],
      };
    }
    case "error": {
      return {
        ...state,
        streaming: false,
        turnStopped: false,
        turnStartedAtMs: null,
        lastError: event.detail,
      };
    }
    case "pong": {
      return state;
    }
    default: {
      const anyEv = event as { type?: string; thinking_mode?: string };
      if (anyEv.type === "thinking_mode_changed" && anyEv.thinking_mode) {
        const tm = anyEv.thinking_mode as FredThinkingMode;
        if (tm === "off" || tm === "fast" || tm === "auto" || tm === "deep") {
          return { ...state, thinkingMode: tm };
        }
      }
      return state;
    }
  }
}

export function isSequenceRecordLike(value: unknown): value is SequenceRecordTS {
  if (typeof value !== "object" || value === null) {
    return false;
  }
  const obj = value as Record<string, unknown>;
  return (
    typeof obj.id === "string" &&
    typeof obj.current === "object" &&
    obj.current !== null &&
    Array.isArray((obj.current as Record<string, unknown>).seq) &&
    typeof (obj.current as Record<string, unknown>).length === "number"
  );
}

export class WorkbenchStore {
  private state: WorkbenchState;
  private listeners: Set<(state: WorkbenchState) => void>;
  private selectionUndoStack: SelectionSnapshot[];
  private selectionRedoStack: SelectionSnapshot[];
  private localCheckpoints: Record<string, SequenceRecordTS[]>;

  constructor(initial?: Partial<WorkbenchState>) {
    this.state = {
      ...createInitialWorkbenchState(),
      ...initial,
    };
    this.listeners = new Set();
    this.selectionUndoStack = [];
    this.selectionRedoStack = [];
    this.localCheckpoints = {};
  }

  getState(): WorkbenchState {
    return this.state;
  }

  subscribe(listener: (state: WorkbenchState) => void): () => void {
    this.listeners.add(listener);
    return () => {
      this.listeners.delete(listener);
    };
  }

  private commit(next: WorkbenchState): void {
    this.state = next;
    for (const listener of this.listeners) {
      listener(this.state);
    }
  }

  getActiveConstruct(): SequenceRecordTS | null {
    if (!this.state.activeConstructId) {
      return this.state.constructs[0] ?? null;
    }
    return (
      this.state.constructs.find((c) => c.id === this.state.activeConstructId) ??
      this.state.constructs[0] ??
      null
    );
  }

  getActiveResidues3d(): Residue3D[] {
    const active = this.getActiveConstruct();
    if (!active) {
      return [];
    }
    return this.state.residues3dByConstruct[active.id] ?? [];
  }

  setTheme(theme: "light" | "dark"): void {
    if (this.state.theme === theme) {
      return;
    }
    this.commit({ ...this.state, theme });
  }

  toggleTheme(): void {
    this.setTheme(this.state.theme === "light" ? "dark" : "light");
  }

  setWorkspaceMeta(workspaceRoot: string, files: WorkspaceFileEntry[]): void {
    this.commit({
      ...this.state,
      workspaceRoot,
      workspaceFiles: files,
    });
  }

  setTools(tools: ToolManifestSummaryTS[]): void {
    this.commit({ ...this.state, tools });
  }

  setEnzymeCatalog(enzymeCatalog: EnzymeCatalogEntryTS[]): void {
    this.commit({ ...this.state, enzymeCatalog });
  }

  openConstruct(
    record: SequenceRecordTS,
    options: { path?: string | null; residues3d?: Residue3D[]; activate?: boolean; makeActive?: boolean; dirty?: boolean } = {},
  ): void {
    const existsIdx = this.state.constructs.findIndex((c) => c.id === record.id);
    const nextConstructs =
      existsIdx >= 0
        ? this.state.constructs.map((c, idx) => (idx === existsIdx ? record : c))
        : [...this.state.constructs, record];

    const nextPaths = { ...this.state.constructPaths };
    if (options.path !== undefined) {
      nextPaths[record.id] = options.path;
    } else if (!(record.id in nextPaths)) {
      nextPaths[record.id] = null;
    }

    const nextDirty = { ...this.state.dirtyConstructIds };
    if (options.dirty !== undefined) {
      nextDirty[record.id] = options.dirty;
    } else if (existsIdx >= 0 && options.path === undefined) {
      nextDirty[record.id] = true;
    } else if (!(record.id in nextDirty)) {
      nextDirty[record.id] = false;
    }

    const nextResidues = { ...this.state.residues3dByConstruct };
    if (options.residues3d !== undefined) {
      nextResidues[record.id] = options.residues3d;
    }

    const shouldActivate = options.activate ?? options.makeActive ?? true;
    const activeConstructId = shouldActivate
      ? record.id
      : (this.state.activeConstructId ?? record.id);
    const has3dCoords = Array.isArray(options.residues3d) && options.residues3d.length > 0;

    this.commit({
      ...this.state,
      constructs: nextConstructs,
      constructPaths: nextPaths,
      dirtyConstructIds: nextDirty,
      residues3dByConstruct: nextResidues,
      activeConstructId,
      selection: shouldActivate ? null : this.state.selection,
      selectionAnchor: shouldActivate ? null : this.state.selectionAnchor,
      selectionChipDismissed: shouldActivate ? false : this.state.selectionChipDismissed,
      selectedFeatures: shouldActivate ? [] : this.state.selectedFeatures,
      highlightedResidues: shouldActivate ? [] : this.state.highlightedResidues,
      layout: has3dCoords
        ? { ...this.state.layout, molstarDismissed: false }
        : this.state.layout,
    });
  }

  markConstructSaved(id: string, path?: string | null): void {
    const nextPaths = { ...this.state.constructPaths };
    if (path !== undefined) {
      nextPaths[id] = path;
    }
    const nextDirty = { ...this.state.dirtyConstructIds, [id]: false };
    this.commit({
      ...this.state,
      constructPaths: nextPaths,
      dirtyConstructIds: nextDirty,
    });
  }

  updateConstruct(record: SequenceRecordTS, residues3d?: Residue3D[]): void {
    this.openConstruct(record, {
      residues3d,
      activate: this.state.activeConstructId === record.id || this.state.activeConstructId === null,
    });
  }

  setConstructTopology(constructId: string, topology: "circular" | "linear"): void {
    const target = this.state.constructs.find((c) => c.id === constructId);
    if (!target || target.topology === topology) {
      return;
    }
    const seqLen = target.current.length;
    const nextFeatures =
      topology === "linear"
        ? target.current.features.map((feat) =>
            feat.start > feat.end ? { ...feat, end: seqLen } : feat,
          )
        : target.current.features;
    const updated: SequenceRecordTS = {
      ...target,
      topology,
      current: {
        ...target.current,
        features: nextFeatures,
      },
    };
    this.openConstruct(updated, {
      activate: this.state.activeConstructId === updated.id,
      dirty: true,
    });
  }

  closeConstruct(id: string): void {
    const nextConstructs = this.state.constructs.filter((c) => c.id !== id);
    const nextPaths = { ...this.state.constructPaths };
    delete nextPaths[id];
    const nextDirty = { ...this.state.dirtyConstructIds };
    delete nextDirty[id];
    const nextResidues = { ...this.state.residues3dByConstruct };
    delete nextResidues[id];

    let nextActive = this.state.activeConstructId;
    if (nextActive === id) {
      nextActive = nextConstructs[0]?.id ?? null;
    }
    this.commit({
      ...this.state,
      constructs: nextConstructs,
      constructPaths: nextPaths,
      dirtyConstructIds: nextDirty,
      residues3dByConstruct: nextResidues,
      activeConstructId: nextActive,
      selection: nextActive === this.state.activeConstructId ? this.state.selection : null,
      selectedFeatures: nextActive === this.state.activeConstructId ? this.state.selectedFeatures : [],
      highlightedResidues:
        nextActive === this.state.activeConstructId ? this.state.highlightedResidues : [],
    });
  }

  setActiveConstruct(id: string): void {
    if (!this.state.constructs.some((c) => c.id === id)) {
      return;
    }
    if (this.state.activeConstructId === id) {
      return;
    }
    this.pushSelectionSnapshot();
    this.commit({
      ...this.state,
      activeConstructId: id,
      selection: null,
      selectedFeatures: [],
      highlightedResidues: [],
    });
  }

  pushSelectionSnapshot(): void {
    this.selectionUndoStack.push({
      constructId: this.state.activeConstructId,
      selection: this.state.selection ? [this.state.selection[0], this.state.selection[1]] : null,
      selectedFeatures: [...this.state.selectedFeatures],
      highlightedResidues: [...this.state.highlightedResidues],
    });
    if (this.selectionUndoStack.length > 50) {
      this.selectionUndoStack.shift();
    }
    this.selectionRedoStack = [];
  }

  undoSelection(): boolean {
    const snap = this.selectionUndoStack.pop();
    if (!snap) {
      return false;
    }
    this.selectionRedoStack.push({
      constructId: this.state.activeConstructId,
      selection: this.state.selection ? [this.state.selection[0], this.state.selection[1]] : null,
      selectedFeatures: [...this.state.selectedFeatures],
      highlightedResidues: [...this.state.highlightedResidues],
    });
    this.commit({
      ...this.state,
      activeConstructId: snap.constructId ?? this.state.activeConstructId,
      selection: snap.selection,
      selectedFeatures: snap.selectedFeatures,
      highlightedResidues: snap.highlightedResidues,
    });
    return true;
  }

  redoSelection(): boolean {
    const snap = this.selectionRedoStack.pop();
    if (!snap) {
      return false;
    }
    this.selectionUndoStack.push({
      constructId: this.state.activeConstructId,
      selection: this.state.selection ? [this.state.selection[0], this.state.selection[1]] : null,
      selectedFeatures: [...this.state.selectedFeatures],
      highlightedResidues: [...this.state.highlightedResidues],
    });
    this.commit({
      ...this.state,
      activeConstructId: snap.constructId ?? this.state.activeConstructId,
      selection: snap.selection,
      selectedFeatures: snap.selectedFeatures,
      highlightedResidues: snap.highlightedResidues,
    });
    return true;
  }

  setSelection(
    selection: [number, number] | null,
    options: {
      highlightedResidues?: string[];
      selectedFeatures?: string[];
      recordSnapshot?: boolean;
      selectionAnchor?: [number, number] | null;
      selectionStrand?: 1 | -1;
      updateAnchor?: boolean;
      preserveChipDismissed?: boolean;
    } = {},
  ): void {
    if (options.recordSnapshot) {
      this.pushSelectionSnapshot();
    }
    const nextAnchor =
      options.selectionAnchor !== undefined
        ? options.selectionAnchor
        : options.updateAnchor !== false && selection !== null
          ? selection
          : selection === null
            ? null
            : this.state.selectionAnchor;
    this.commit({
      ...this.state,
      selection,
      selectionAnchor: nextAnchor,
      selectionStrand: options.selectionStrand ?? this.state.selectionStrand,
      selectionChipDismissed:
        options.preserveChipDismissed === true ? this.state.selectionChipDismissed : false,
      highlightedResidues:
        options.highlightedResidues !== undefined
          ? options.highlightedResidues
          : this.state.highlightedResidues,
      selectedFeatures:
        options.selectedFeatures !== undefined
          ? options.selectedFeatures
          : this.state.selectedFeatures,
    });
  }

  selectFeature(
    featureId: string | null,
    options: {
      additive?: boolean;
      selection?: [number, number] | null;
      highlightedResidues?: string[];
      selectionAnchor?: [number, number] | null;
      selectionStrand?: 1 | -1;
    } = {},
  ): void {
    this.pushSelectionSnapshot();
    let nextFeatures: string[];
    if (featureId === null) {
      nextFeatures = [];
    } else if (options.additive) {
      const exists = this.state.selectedFeatures.includes(featureId);
      nextFeatures = exists
        ? this.state.selectedFeatures.filter((id) => id !== featureId)
        : [...this.state.selectedFeatures, featureId];
    } else {
      nextFeatures = [featureId];
    }
    const nextSelection =
      options.selection !== undefined ? options.selection : this.state.selection;
    const nextAnchor =
      options.selectionAnchor !== undefined
        ? options.selectionAnchor
        : nextSelection ?? this.state.selectionAnchor;
    this.commit({
      ...this.state,
      selectedFeatures: nextFeatures,
      selection: nextSelection,
      selectionAnchor: nextAnchor,
      selectionStrand: options.selectionStrand ?? this.state.selectionStrand,
      selectionChipDismissed: false,
      highlightedResidues:
        options.highlightedResidues !== undefined
          ? options.highlightedResidues
          : this.state.highlightedResidues,
    });
  }

  selectFeatureRange(
    featureIds: string[],
    selection: [number, number] | null,
    options: { anchor?: [number, number] | null; strand?: 1 | -1; recordSnapshot?: boolean } = {},
  ): void {
    if (options.recordSnapshot) {
      this.pushSelectionSnapshot();
    }
    this.commit({
      ...this.state,
      selectedFeatures: Array.from(new Set(featureIds)),
      selection,
      selectionAnchor: options.anchor !== undefined ? options.anchor : selection,
      selectionStrand: options.strand ?? this.state.selectionStrand,
      selectionChipDismissed: false,
    });
  }

  extendSelectionTo(
    target: [number, number],
    options: {
      targetFeatureId?: string | null;
      targetStrand?: 1 | -1;
      recordSnapshot?: boolean;
    } = {},
  ): [number, number] {
    const active = this.getActiveConstruct();
    if (!active || active.current.length <= 0) {
      this.setSelection(target, { recordSnapshot: options.recordSnapshot });
      return target;
    }
    if (options.recordSnapshot !== false) {
      this.pushSelectionSnapshot();
    }
    const anchor = this.state.selectionAnchor ?? this.state.selection ?? target;
    const union = computeUniversalShiftSelection(
      anchor,
      target,
      active.current.length,
      active.topology === "circular",
    );
    const nextFeatures = [...this.state.selectedFeatures];
    if (options.targetFeatureId && !nextFeatures.includes(options.targetFeatureId)) {
      nextFeatures.push(options.targetFeatureId);
    }
    this.commit({
      ...this.state,
      selection: union,
      selectionAnchor: anchor,
      selectionStrand: options.targetStrand ?? this.state.selectionStrand,
      selectionChipDismissed: false,
      selectedFeatures: nextFeatures,
    });
    return union;
  }

  dismissSelectionChip(): void {
    if (this.state.selectionChipDismissed) {
      return;
    }
    this.commit({ ...this.state, selectionChipDismissed: true });
  }

  requestSequenceJump(bp: number): void {
    const active = this.getActiveConstruct();
    const len = active?.current.length ?? 0;
    const clampedBp = len > 0 ? Math.max(0, Math.min(len - 1, Math.trunc(bp))) : Math.max(0, Math.trunc(bp));
    const nonce = (this.state.sequenceJumpTarget?.nonce ?? 0) + 1;
    this.commit({
      ...this.state,
      sequenceJumpTarget: { bp: clampedBp, nonce },
    });
  }

  highlightResidues(residues: string[], selectionOverride?: [number, number] | null): void {
    this.pushSelectionSnapshot();
    this.commit({
      ...this.state,
      highlightedResidues: [...residues],
      selection: selectionOverride !== undefined ? selectionOverride : this.state.selection,
    });
  }

  clearSelection(): void {
    this.pushSelectionSnapshot();
    this.commit({
      ...this.state,
      selection: null,
      selectionAnchor: null,
      selectedFeatures: [],
      highlightedResidues: [],
    });
  }

  setDigestPreviewLanes(lanes: DigestGelLaneSpec[]): void {
    this.commit({
      ...this.state,
      digestPreviewLanes: lanes,
    });
  }

  pushError(message: string): void {
    const next = [message, ...this.state.recentErrors].slice(0, 10);
    this.commit({ ...this.state, recentErrors: next });
  }

  setActivePane(paneId: DockPaneId, group?: DockGroupId): void {
    const layout = this.state.layout;
    const resolvedGroup =
      group ?? (layout.splitEnabled ? layout.paneGroups[paneId] : "primary");
    const nextGroups = { ...layout.paneGroups, [paneId]: resolvedGroup };
    const nextLayout: DockLayoutState = {
      ...layout,
      paneGroups: nextGroups,
      secondaryHidden: resolvedGroup === "secondary" ? false : layout.secondaryHidden,
      activePrimaryPane: resolvedGroup === "primary" ? paneId : layout.activePrimaryPane,
      activeSecondaryPane: resolvedGroup === "secondary" ? paneId : layout.activeSecondaryPane,
      molstarExplicitlyShown:
        paneId === "molstar" ? true : layout.molstarExplicitlyShown,
      molstarDismissed:
        paneId === "molstar" ? false : layout.molstarDismissed,
    };
    this.commit({ ...this.state, layout: nextLayout });
  }

  movePaneToGroup(paneId: DockPaneId, targetGroup: DockGroupId): void {
    const layout = this.state.layout;
    const nextGroups = { ...layout.paneGroups, [paneId]: targetGroup };
    const primaryPanes = DOCK_PANES.filter((p) => nextGroups[p.id] === "primary").map((p) => p.id);
    const secondaryPanes = DOCK_PANES.filter((p) => nextGroups[p.id] === "secondary").map((p) => p.id);
    const nextPrimary =
      targetGroup === "primary"
        ? paneId
        : primaryPanes.includes(layout.activePrimaryPane)
          ? layout.activePrimaryPane
          : (primaryPanes[0] ?? "circular");
    const nextSecondary =
      targetGroup === "secondary"
        ? paneId
        : secondaryPanes.includes(layout.activeSecondaryPane)
          ? layout.activeSecondaryPane
          : (secondaryPanes[0] ?? "molstar");

    this.commit({
      ...this.state,
      layout: {
        ...layout,
        splitEnabled: secondaryPanes.length > 0 ? layout.splitEnabled : false,
        paneGroups: nextGroups,
        activePrimaryPane: nextPrimary,
        activeSecondaryPane: nextSecondary,
      },
    });
  }

  toggleSplit(): void {
    const layout = this.state.layout;
    const nextSplit = !layout.splitEnabled;
    let nextGroups = { ...layout.paneGroups };
    let nextSecondary = layout.activeSecondaryPane;
    if (nextSplit) {
      const hasSecondary = DOCK_PANES.some((p) => nextGroups[p.id] === "secondary");
      if (!hasSecondary) {
        const fallback = layout.activePrimaryPane === "molstar" ? "sequence" : "molstar";
        nextGroups[fallback] = "secondary";
        nextSecondary = fallback;
      }
    }
    this.commit({
      ...this.state,
      layout: {
        ...layout,
        splitEnabled: nextSplit,
        paneGroups: nextGroups,
        activeSecondaryPane: nextSecondary,
      },
    });
  }

  setSplitRatio(ratio: number): void {
    const clamped = Math.min(0.8, Math.max(0.25, ratio));
    this.commit({
      ...this.state,
      layout: { ...this.state.layout, splitRatio: clamped },
    });
  }

  setFredDockOpen(open: boolean): void {
    this.commit({
      ...this.state,
      layout: { ...this.state.layout, fredDockOpen: open },
    });
  }

  setExplorerOpen(open: boolean): void {
    const curFlyout = this.state.layout.activeFlyout;
    const nextFlyout = open ? "explorer" : curFlyout === "explorer" ? null : curFlyout;
    this.commit({
      ...this.state,
      layout: {
        ...this.state.layout,
        explorerOpen: open,
        activeFlyout: nextFlyout,
      },
    });
  }

  setExplorerWidthPx(widthPx: number): void {
    if (widthPx <= 0) {
      this.commit({
        ...this.state,
        layout: {
          ...this.state.layout,
          explorerOpen: false,
          activeFlyout:
            this.state.layout.activeFlyout === "explorer"
              ? null
              : this.state.layout.activeFlyout,
        },
      });
      return;
    }
    const clamped = Math.min(600, Math.max(160, Math.round(widthPx)));
    this.commit({
      ...this.state,
      layout: {
        ...this.state.layout,
        explorerOpen: true,
        explorerWidthPx: clamped,
        flyoutWidthPx: clamped,
      },
    });
  }

  setFredDockMode(mode: FredDockMode): void {
    this.commit({
      ...this.state,
      layout: {
        ...this.state.layout,
        fredDockOpen: true,
        fredDockMode: mode,
      },
    });
  }

  setFredDockWidthPx(widthPx: number): void {
    if (widthPx <= 0) {
      this.setFredDockOpen(false);
      return;
    }
    const clamped = Math.min(920, Math.max(220, Math.round(widthPx)));
    this.commit({
      ...this.state,
      layout: {
        ...this.state.layout,
        fredDockOpen: true,
        fredDockWidthPx: clamped,
      },
    });
  }

  setFredDockHeightPx(heightPx: number): void {
    const clamped = Math.min(560, Math.max(160, Math.round(heightPx)));
    this.commit({
      ...this.state,
      layout: { ...this.state.layout, fredDockHeightPx: clamped },
    });
  }

  setSecondaryHidden(hidden: boolean): void {
    this.commit({
      ...this.state,
      layout: {
        ...this.state.layout,
        secondaryHidden: hidden,
        splitEnabled: hidden ? false : this.state.layout.splitEnabled,
      },
    });
  }

  applyLayoutPreset(preset: LayoutPresetId): void {
    const base = this.state.layout;
    let next: DockLayoutState;
    switch (preset) {
      case "sequence_focus":
        next = {
          ...base,
          activePreset: preset,
          explorerOpen: false,
          splitEnabled: false,
          secondaryHidden: true,
          activePrimaryPane: "sequence",
          paneGroups: { ...base.paneGroups, sequence: "primary" },
          fredDockOpen: true,
          fredDockMode: "right",
          molstarExplicitlyShown: false,
        };
        break;
      case "structure_3d":
        next = {
          ...base,
          activePreset: preset,
          explorerOpen: true,
          splitEnabled: false,
          secondaryHidden: true,
          activePrimaryPane: "molstar",
          paneGroups: { ...base.paneGroups, molstar: "primary" },
          fredDockOpen: true,
          fredDockMode: "right",
          molstarExplicitlyShown: true,
          molstarDismissed: false,
        };
        break;
      case "fred_wide":
        next = {
          ...base,
          activePreset: preset,
          explorerOpen: true,
          splitEnabled: false,
          secondaryHidden: true,
          activePrimaryPane: "map",
          paneGroups: { ...base.paneGroups, map: "primary" },
          fredDockOpen: true,
          fredDockMode: "wide",
          fredDockWidthPx: Math.max(base.fredDockWidthPx, 520),
          molstarExplicitlyShown: false,
        };
        break;
      case "cloning":
      default:
        next = {
          ...base,
          activePreset: "cloning",
          explorerOpen: true,
          splitEnabled: false,
          secondaryHidden: true,
          activePrimaryPane: "map",
          paneGroups: { ...base.paneGroups, map: "primary" },
          fredDockOpen: true,
          fredDockMode: "right",
          molstarExplicitlyShown: false,
        };
        break;
    }
    this.commit({ ...this.state, layout: next });
  }

  applyUiConfig(bundle: UiConfigBundleTS, cssRoot?: CssVarTarget | null): void {
    applyUiConfigToDocument(bundle, cssRoot);
    const seqMode = bundle.sequence_view.translation_mode;
    const rawBases = bundle.sequence_view.bases_per_row;
    const validBases =
      typeof rawBases === "number" && Number.isFinite(rawBases) && rawBases >= 20 && rawBases <= 200
        ? Math.max(20, Math.floor(rawBases / 10) * 10)
        : 80;
    const rawMode = bundle.sequence_view?.bases_per_row_mode;
    const nextBasesMode: BasesPerRowMode =
      rawMode === "fixed" || rawMode === "auto_fit_10"
        ? rawMode
        : rawBases !== 80
          ? "fixed"
          : this.state.basesPerRowMode;
    const pcrObj =
      bundle.pcr && typeof bundle.pcr === "object"
        ? (bundle.pcr as unknown as Record<string, unknown>)
        : null;
    const nextPcr: PcrSettingsState = pcrObj
      ? {
          polymerase:
            pcrObj.polymerase === "Q5" ||
            pcrObj.polymerase === "Phusion" ||
            pcrObj.polymerase === "Taq" ||
            pcrObj.polymerase === "Platinum_II"
              ? pcrObj.polymerase
              : this.state.pcrSettings.polymerase,
          annealingTempMode:
            pcrObj.annealing_temp_mode === "manual" || pcrObj.annealing_temp_mode === "auto"
              ? pcrObj.annealing_temp_mode
              : this.state.pcrSettings.annealingTempMode,
          annealingTempC:
            typeof pcrObj.annealing_temp_c === "number"
              ? pcrObj.annealing_temp_c
              : pcrObj.annealing_temp_c === null
                ? null
                : this.state.pcrSettings.annealingTempC,
          dmsoPct:
            typeof pcrObj.dmso_pct === "number" ? pcrObj.dmso_pct : this.state.pcrSettings.dmsoPct,
          tmMethod:
            pcrObj.tm_method === "breslauer1986" || pcrObj.tm_method === "santalucia1998"
              ? pcrObj.tm_method
              : this.state.pcrSettings.tmMethod,
          saltCorrection:
            pcrObj.salt_correction === "owczarzy2004" ||
            pcrObj.salt_correction === "santalucia1998" ||
            pcrObj.salt_correction === "owczarzy2008"
              ? pcrObj.salt_correction
              : this.state.pcrSettings.saltCorrection,
          naMm: typeof pcrObj.na_mm === "number" ? pcrObj.na_mm : this.state.pcrSettings.naMm,
          mgMm: typeof pcrObj.mg_mm === "number" ? pcrObj.mg_mm : this.state.pcrSettings.mgMm,
          dntpMm: typeof pcrObj.dntp_mm === "number" ? pcrObj.dntp_mm : this.state.pcrSettings.dntpMm,
          primerConcNm:
            typeof pcrObj.primer_conc_nm === "number"
              ? pcrObj.primer_conc_nm
              : this.state.pcrSettings.primerConcNm,
          cycles: typeof pcrObj.cycles === "number" ? pcrObj.cycles : this.state.pcrSettings.cycles,
          phosphorylatePrimers:
            typeof pcrObj.phosphorylate_primers === "boolean"
              ? pcrObj.phosphorylate_primers
              : this.state.pcrSettings.phosphorylatePrimers,
        }
      : this.state.pcrSettings;
    const nextConfirm = bundle.fred.confirm_policy === "confirm_destructive";
    const nextPrimary = DOCK_PANES.some((p) => p.id === bundle.layout.primary_pane)
      ? (bundle.layout.primary_pane as DockPaneId)
      : this.state.layout.activePrimaryPane;
    const nextSecondary = DOCK_PANES.some((p) => p.id === bundle.layout.secondary_pane)
      ? (bundle.layout.secondary_pane as DockPaneId)
      : this.state.layout.activeSecondaryPane;
    const nextGroups = { ...this.state.layout.paneGroups };
    nextGroups[nextPrimary] = "primary";
    if (nextSecondary !== nextPrimary) {
      nextGroups[nextSecondary] = "secondary";
    }
    const nextShowComplement =
      typeof bundle.sequence_view.show_complement_strand === "boolean"
        ? bundle.sequence_view.show_complement_strand
        : this.state.showComplementStrand;
    const nextColorMode =
      bundle.circular_map?.color_mode ??
      bundle.linear_map?.color_mode ??
      this.state.mapColorMode;

    this.commit({
      ...this.state,
      uiConfig: bundle,
      translationMode: seqMode,
      basesPerRow: validBases,
      basesPerRowMode: nextBasesMode,
      pcrSettings: nextPcr,
      showComplementStrand: nextShowComplement,
      mapColorMode: nextColorMode,
      layers: {
        ...this.state.layers,
        features: bundle.sequence_view.show_features,
        enzymes: bundle.sequence_view.show_enzymes,
        primers: bundle.sequence_view.show_primers,
        translations: seqMode !== "off",
      },
      layout: {
        ...this.state.layout,
        paneGroups: nextGroups,
        explorerWidthPx: bundle.layout.explorer_width_px,
        fredDockWidthPx: bundle.layout.fred_dock_width_px,
        fredDockMode: bundle.layout.fred_dock_position,
        fredDockHeightPx: bundle.layout.fred_bottom_height_px,
        fredDockOpen:
          typeof bundle.layout.fred_dock_open === "boolean"
            ? bundle.layout.fred_dock_open
            : this.state.layout.fredDockOpen,
        splitEnabled: bundle.layout.split_enabled,
        splitRatio: bundle.layout.split_ratio,
        splitOrientation: bundle.layout.split_orientation ?? this.state.layout.splitOrientation,
        viewTabsPosition: bundle.layout.view_tabs_position ?? this.state.layout.viewTabsPosition,
        activityRailOpen:
          typeof bundle.layout.show_activity_rail === "boolean"
            ? bundle.layout.show_activity_rail
            : this.state.layout.activityRailOpen,
        activityRailWidthPx:
          bundle.layout.activity_rail_width_px ?? this.state.layout.activityRailWidthPx,
        flyoutWidthPx: bundle.layout.flyout_width_px ?? this.state.layout.flyoutWidthPx,
        showLayerStrip:
          typeof bundle.layout.show_layer_strip === "boolean"
            ? bundle.layout.show_layer_strip
            : this.state.layout.showLayerStrip,
        showStatusFooter:
          typeof bundle.layout.show_status_footer === "boolean"
            ? bundle.layout.show_status_footer
            : this.state.layout.showStatusFooter,
        visibleBottomTabs: Array.isArray(bundle.layout.visible_bottom_tabs)
          ? [...bundle.layout.visible_bottom_tabs]
          : this.state.layout.visibleBottomTabs,
        activePrimaryPane: nextPrimary,
        activeSecondaryPane: nextSecondary,
        autoHideMolstarWhenEmpty: bundle.layout.auto_hide_molstar_when_empty,
      },
      fred: {
        ...this.state.fred,
        activeProfile: bundle.fred.active_profile || this.state.fred.activeProfile,
        thinkingMode: bundle.fred.thinking_mode ?? this.state.fred.thinkingMode,
        showReasoningTrace: bundle.fred.show_thinking_trace,
        confirmDestructive: nextConfirm,
      },
    });
  }

  setShowComplementStrand(showComplementStrand: boolean): void {
    this.commit({
      ...this.state,
      showComplementStrand,
      uiConfig: {
        ...this.state.uiConfig,
        sequence_view: {
          ...this.state.uiConfig.sequence_view,
          show_complement_strand: showComplementStrand,
        },
      },
    });
  }

  setMapColorMode(mapColorMode: "feature_type" | "ancestor_origin"): void {
    this.commit({
      ...this.state,
      mapColorMode,
      uiConfig: {
        ...this.state.uiConfig,
        circular_map: {
          ...this.state.uiConfig.circular_map,
          color_mode: mapColorMode,
        },
        linear_map: {
          ...this.state.uiConfig.linear_map,
          color_mode: mapColorMode,
        },
      },
    });
  }

  setActivityRailOpen(activityRailOpen: boolean): void {
    this.commit({
      ...this.state,
      layout: { ...this.state.layout, activityRailOpen },
    });
  }

  setActiveFlyout(flyout: ActivityFlyoutId | null): void {
    this.commit({
      ...this.state,
      layout: {
        ...this.state.layout,
        activeFlyout: flyout,
        explorerOpen: flyout === "explorer",
      },
    });
  }

  setShowLayerStrip(showLayerStrip: boolean): void {
    this.commit({
      ...this.state,
      layout: { ...this.state.layout, showLayerStrip },
    });
  }

  setShowBottomBar(showBottomBar: boolean): void {
    this.commit({
      ...this.state,
      layout: { ...this.state.layout, showBottomBar },
    });
  }

  setShowStatusFooter(showStatusFooter: boolean): void {
    this.commit({
      ...this.state,
      layout: { ...this.state.layout, showStatusFooter },
    });
  }

  setViewTabsPosition(viewTabsPosition: "bottom" | "top"): void {
    this.commit({
      ...this.state,
      layout: { ...this.state.layout, viewTabsPosition },
    });
  }

  setSplitOrientation(splitOrientation: "vertical" | "horizontal"): void {
    this.commit({
      ...this.state,
      layout: { ...this.state.layout, splitOrientation },
    });
  }

  armDigestEnzyme(enzyme: string, options: { additive?: boolean } = {}): string[] {
    const clean = enzyme.trim();
    if (!clean) return [...this.state.armedDigestEnzymes];
    const current = this.state.armedDigestEnzymes;
    let next: string[];
    if (options.additive) {
      next = current.includes(clean)
        ? current.filter((e) => e !== clean)
        : [...current, clean];
    } else {
      next = [clean];
    }
    this.commit({
      ...this.state,
      armedDigestEnzymes: next,
    });
    return next;
  }

  disarmDigestEnzyme(enzyme: string): string[] {
    const clean = enzyme.trim();
    if (!clean) return [...this.state.armedDigestEnzymes];
    const next = this.state.armedDigestEnzymes.filter((e) => e !== clean);
    if (next.length === this.state.armedDigestEnzymes.length) {
      return next;
    }
    this.commit({
      ...this.state,
      armedDigestEnzymes: next,
    });
    return next;
  }

  setArmedDigestEnzymes(enzymes: string[]): void {
    const seen = new Set<string>();
    const cleaned: string[] = [];
    for (const raw of enzymes) {
      const clean = raw.trim();
      if (!clean || seen.has(clean.toLowerCase())) continue;
      seen.add(clean.toLowerCase());
      cleaned.push(clean);
    }
    this.commit({
      ...this.state,
      armedDigestEnzymes: cleaned,
    });
  }

  clearArmedDigest(): void {
    if (this.state.armedDigestEnzymes.length === 0) return;
    this.commit({
      ...this.state,
      armedDigestEnzymes: [],
    });
  }

  recolorFeatures(options: {
    constructId?: string | null;
    featureIds?: string[];
    featureType?: string | null;
    color: string;
  }): void {
    const color = options.color.trim();
    if (!color) return;
    const targetCid = options.constructId
      ? (this.resolveConstructId(options.constructId) ?? this.state.activeConstructId)
      : this.state.activeConstructId;
    const wantedIds = new Set((options.featureIds ?? []).map((x) => x.trim().toLowerCase()).filter(Boolean));
    const wantedType = options.featureType ? options.featureType.trim().toLowerCase() : null;

    const nextConstructs = this.state.constructs.map((rec) => {
      if (targetCid && rec.id !== targetCid) {
        return rec;
      }
      let touched = false;
      const nextFeatures = rec.current.features.map((feat) => {
        const matchId =
          wantedIds.size > 0 &&
          (wantedIds.has(feat.id.toLowerCase()) || wantedIds.has(feat.label.toLowerCase()));
        const matchType = wantedType !== null && feat.type.toLowerCase() === wantedType;
        if (!matchId && !matchType) {
          return feat;
        }
        touched = true;
        return {
          ...feat,
          qualifiers: {
            ...(feat.qualifiers ?? {}),
            color,
          },
        };
      });
      if (!touched) return rec;
      return {
        ...rec,
        current: {
          ...rec.current,
          features: nextFeatures,
        },
      };
    });

    let nextPalettes = this.state.uiConfig.palettes;
    if (options.featureType && options.featureType.trim()) {
      const ftKey = options.featureType.trim();
      nextPalettes = {
        ...nextPalettes,
        feature_colors: {
          ...nextPalettes.feature_colors,
          [ftKey]: color,
        },
      };
    }

    this.commit({
      ...this.state,
      constructs: nextConstructs,
      uiConfig: {
        ...this.state.uiConfig,
        palettes: nextPalettes,
      },
    });
  }

  setAgents(agents: AgentStatusSummaryTS[], activeAgent?: string): void {
    this.commit({
      ...this.state,
      fred: {
        ...this.state.fred,
        agents: [...agents],
        activeAgent: activeAgent ?? this.state.fred.activeAgent,
      },
    });
  }

  setActiveAgent(activeAgent: string): void {
    this.commit({
      ...this.state,
      fred: {
        ...this.state.fred,
        activeAgent,
      },
    });
  }

  setHistoryViewMode(historyViewMode: "dag" | "pedigree"): void {
    this.commit({ ...this.state, historyViewMode });
  }

  setProtocolDrawerOpen(protocolDrawerOpen: boolean): void {
    this.commit({ ...this.state, protocolDrawerOpen });
  }

  setPedigreeData(
    constructId: string,
    data: { pedigree: PedigreeGraphTS; provenanceSpans: ProvenanceSpanTS[] },
  ): void {
    this.commit({
      ...this.state,
      pedigreeByConstruct: {
        ...this.state.pedigreeByConstruct,
        [constructId]: data,
      },
    });
  }

  setProtocolData(
    constructId: string,
    data: { protocol: CloningProtocolTS; markdown: string; html: string; savedPath?: string | null },
  ): void {
    this.commit({
      ...this.state,
      protocolByConstruct: {
        ...this.state.protocolByConstruct,
        [constructId]: data,
      },
    });
  }

  clearPendingFetchRequest(): void {
    if (!this.state.pendingFetchRequest) return;
    this.commit({ ...this.state, pendingFetchRequest: null });
  }

  clearPendingExportRequest(): void {
    if (!this.state.pendingExportRequest) return;
    this.commit({ ...this.state, pendingExportRequest: null });
  }

  getConstructHashes(): Record<string, string> {
    const out: Record<string, string> = {};
    for (const rec of this.state.constructs) {
      out[rec.id] = rec.current.sha256;
    }
    return out;
  }

  setLayerVisibility(partial: Partial<LayerVisibilityState>): void {
    this.commit({
      ...this.state,
      layers: { ...this.state.layers, ...partial },
    });
  }

  setTranslationMode(translationMode: TranslationModeId): void {
    this.commit({ ...this.state, translationMode });
  }

  setBasesPerRow(basesPerRow: number, options: { mode?: BasesPerRowMode } = {}): void {
    const snapped = Math.max(20, Math.min(1000, Math.floor(basesPerRow / 10) * 10));
    const basesPerRowMode = options.mode ?? "fixed";
    this.commit({
      ...this.state,
      basesPerRow: snapped,
      basesPerRowMode,
    });
  }

  setBasesPerRowMode(basesPerRowMode: BasesPerRowMode): void {
    if (this.state.basesPerRowMode === basesPerRowMode) {
      return;
    }
    this.commit({ ...this.state, basesPerRowMode });
  }

  setAutoFitBasesPerRow(cols: number): void {
    const snapped = Math.max(20, Math.min(1000, Math.floor(cols / 10) * 10));
    if (this.state.autoFitBasesPerRow === snapped) {
      return;
    }
    this.commit({ ...this.state, autoFitBasesPerRow: snapped });
  }

  getEffectiveBasesPerRow(): number {
    return this.state.basesPerRowMode === "auto_fit_10"
      ? this.state.autoFitBasesPerRow
      : this.state.basesPerRow;
  }

  setPcrSettings(partial: Partial<PcrSettingsState>): void {
    this.commit({
      ...this.state,
      pcrSettings: { ...this.state.pcrSettings, ...partial },
    });
  }

  openAgentDoctorModal(agentName: string | null = null): void {
    this.commit({
      ...this.state,
      agentDoctorModal: {
        open: true,
        agentName: agentName ?? this.state.fred.activeAgent,
      },
    });
  }

  closeAgentDoctorModal(): void {
    if (!this.state.agentDoctorModal.open) {
      return;
    }
    this.commit({
      ...this.state,
      agentDoctorModal: { ...this.state.agentDoctorModal, open: false },
    });
  }

  openConstructQcModal(): void {
    this.commit({
      ...this.state,
      constructQc: {
        ...this.state.constructQc,
        open: true,
      },
    });
  }

  closeConstructQcModal(): void {
    if (!this.state.constructQc.open) {
      return;
    }
    this.commit({
      ...this.state,
      constructQc: {
        ...this.state.constructQc,
        open: false,
      },
    });
  }

  setConstructQcLoading(constructId: string): void {
    this.commit({
      ...this.state,
      constructQc: {
        open: true,
        loading: true,
        error: null,
        constructId,
        report:
          this.state.constructQc.constructId === constructId
            ? this.state.constructQc.report
            : null,
        summary:
          this.state.constructQc.constructId === constructId
            ? this.state.constructQc.summary
            : null,
      },
    });
  }

  setConstructQcResult(
    constructId: string,
    report: ConstructQcReportTS,
    summary: string | null = null,
  ): void {
    this.commit({
      ...this.state,
      constructQc: {
        open: true,
        loading: false,
        error: null,
        constructId,
        report,
        summary,
      },
    });
  }

  setConstructQcError(constructId: string | null, error: string): void {
    this.commit({
      ...this.state,
      constructQc: {
        ...this.state.constructQc,
        open: true,
        loading: false,
        constructId,
        error,
      },
    });
  }

  setEnzymePreset(enzymePreset: string): void {
    this.commit({ ...this.state, enzymePreset });
  }

  setEnzymeSets(enzymeSets: EnzymeSetSummaryTS[]): void {
    this.commit({ ...this.state, enzymeSets: [...enzymeSets] });
  }

  setDamDcmHostMode(damDcmHostMode: "dam_plus" | "dam_minus"): void {
    this.commit({ ...this.state, damDcmHostMode });
  }

  setCustomEnzymeModalOpen(customEnzymeModalOpen: boolean): void {
    this.commit({ ...this.state, customEnzymeModalOpen });
  }

  setFredThinkingMode(thinkingMode: FredThinkingMode): void {
    this.commit({
      ...this.state,
      fred: {
        ...this.state.fred,
        thinkingMode,
      },
      uiConfig: {
        ...this.state.uiConfig,
        fred: {
          ...this.state.uiConfig.fred,
          thinking_mode: thinkingMode,
        },
      },
    });
  }

  setFredMaxSteps(maxSteps: number): void {
    const valid = Math.max(1, Math.min(200, Math.round(maxSteps)));
    this.commit({
      ...this.state,
      fred: {
        ...this.state.fred,
        maxSteps: valid,
      },
    });
  }

  setMotifQuery(motifQuery: string): void {
    this.commit({ ...this.state, motifQuery });
  }

  togglePrimerSelection(
    primerId: string,
    strand?: 1 | -1,
    options: { autoSelectAmplicon?: boolean; shiftExtend?: boolean } = {},
  ): void {
    const active = this.getActiveConstruct();
    const resolvedStrand: 1 | -1 =
      strand ??
      ((active?.current.primers.find((p) => p.id === primerId)?.strand === -1 ? -1 : 1) as 1 | -1);
    const cur = this.state.selectedPrimers;
    const next: PrimerSelectionPair = { ...cur };
    if (resolvedStrand === 1) {
      next.forwardId = cur.forwardId === primerId && !options.shiftExtend ? null : primerId;
    } else {
      next.reverseId = cur.reverseId === primerId && !options.shiftExtend ? null : primerId;
    }

    let nextSelection = this.state.selection;
    let nextAnchor = this.state.selectionAnchor;
    let nextStrand = this.state.selectionStrand;
    const clickedPrimer = active?.current.primers.find((p) => p.id === primerId) ?? null;

    if (options.autoSelectAmplicon !== false && active) {
      const fwd = next.forwardId
        ? active.current.primers.find((p) => p.id === next.forwardId) ?? null
        : null;
      const rev = next.reverseId
        ? active.current.primers.find((p) => p.id === next.reverseId) ?? null
        : null;
      if (fwd && rev) {
        const amp = computePrimerPairAmpliconInterval(
          fwd,
          rev,
          active.current.length,
          active.topology === "circular",
        );
        if (amp) {
          nextSelection = amp;
          nextAnchor = amp;
          nextStrand = 1;
        }
      } else if (clickedPrimer) {
        nextSelection = [clickedPrimer.start, clickedPrimer.end];
        nextAnchor = [clickedPrimer.start, clickedPrimer.end];
        nextStrand = clickedPrimer.strand === -1 ? -1 : 1;
      }
    }

    this.commit({
      ...this.state,
      selectedPrimers: next,
      selection: nextSelection,
      selectionAnchor: nextAnchor,
      selectionStrand: nextStrand,
      selectionChipDismissed: false,
    });
  }

  selectPrimerPair(forwardId: string | null, reverseId: string | null): void {
    const active = this.getActiveConstruct();
    const next: PrimerSelectionPair = { forwardId, reverseId };
    let nextSelection = this.state.selection;
    let nextAnchor = this.state.selectionAnchor;
    let nextStrand = this.state.selectionStrand;
    if (active) {
      const fwd = forwardId ? active.current.primers.find((p) => p.id === forwardId) ?? null : null;
      const rev = reverseId ? active.current.primers.find((p) => p.id === reverseId) ?? null : null;
      if (fwd && rev) {
        const amp = computePrimerPairAmpliconInterval(
          fwd,
          rev,
          active.current.length,
          active.topology === "circular",
        );
        if (amp) {
          nextSelection = amp;
          nextAnchor = amp;
          nextStrand = 1;
        }
      } else if (fwd || rev) {
        const p = (fwd ?? rev)!;
        nextSelection = [p.start, p.end];
        nextAnchor = [p.start, p.end];
        nextStrand = p.strand === -1 ? -1 : 1;
      }
    }
    this.commit({
      ...this.state,
      selectedPrimers: next,
      selection: nextSelection,
      selectionAnchor: nextAnchor,
      selectionStrand: nextStrand,
      selectionChipDismissed: false,
    });
  }

  clearPrimerSelection(): void {
    this.commit({
      ...this.state,
      selectedPrimers: { forwardId: null, reverseId: null },
    });
  }

  setGelSettings(partial: Partial<{ percentAgarose: number; ladder: "1kb_plus" | "100bp" }>): void {
    this.commit({
      ...this.state,
      gelSettings: { ...this.state.gelSettings, ...partial },
    });
  }

  setHistoryDiff(partial: Partial<{ baseOpId: string | null; compareOpId: string | null }>): void {
    this.commit({
      ...this.state,
      historyDiff: { ...this.state.historyDiff, ...partial },
    });
  }

  setCommandPaletteOpen(open: boolean): void {
    this.commit({ ...this.state, commandPaletteOpen: open });
  }

  openFileDialog(mode: "new_sequence" | "paste_sequence" | "save_as"): void {
    this.commit({ ...this.state, fileDialogMode: mode });
  }

  closeFileDialog(): void {
    this.commit({ ...this.state, fileDialogMode: null });
  }

  openHelpModal(activeDocId = "guide:quickstart", query = ""): void {
    this.commit({
      ...this.state,
      helpModal: { open: true, activeDocId, query },
    });
  }

  closeHelpModal(): void {
    this.commit({
      ...this.state,
      helpModal: { ...this.state.helpModal, open: false },
    });
  }

  openWizardHost(
    wizardId: string | null,
    options: {
      inputs?: Record<string, unknown>;
      catalog?: WizardManifestTS[];
      definition?: WizardDefinitionTS | null;
    } = {},
  ): void {
    const nextWizardId = wizardId ?? this.state.wizardHost.activeWizardId;
    const switchedWizard =
      wizardId !== null && wizardId !== this.state.wizardHost.activeWizardId;
    this.commit({
      ...this.state,
      wizardHost: {
        ...this.state.wizardHost,
        open: true,
        activeWizardId: nextWizardId,
        catalog: options.catalog ?? this.state.wizardHost.catalog,
        definition:
          options.definition !== undefined
            ? options.definition
            : switchedWizard
              ? null
              : this.state.wizardHost.definition,
        currentStepIndex: 0,
        inputs: options.inputs
          ? { ...options.inputs }
          : switchedWizard
            ? {}
            : this.state.wizardHost.inputs,
        settingsPatch: switchedWizard ? {} : this.state.wizardHost.settingsPatch,
        previewResult: null,
        runResult: null,
        error: null,
      },
    });
  }

  updateWizardHost(partial: Partial<WizardHostState>): void {
    this.commit({
      ...this.state,
      wizardHost: { ...this.state.wizardHost, ...partial },
    });
  }

  closeWizardHost(): void {
    this.commit({
      ...this.state,
      wizardHost: { ...this.state.wizardHost, open: false },
    });
  }

  openPlateHeatmap(plateData: Record<string, unknown>, title = "Plate QC Heatmap"): void {
    this.commit({
      ...this.state,
      plateHeatmap: { open: true, title, plateData },
    });
  }

  closePlateHeatmap(): void {
    this.commit({
      ...this.state,
      plateHeatmap: { ...this.state.plateHeatmap, open: false },
    });
  }

  openContextMenu(ctx: Omit<ContextMenuState, "open">): void {
    this.commit({
      ...this.state,
      contextMenu: { ...ctx, open: true },
    });
  }

  closeContextMenu(): void {
    if (!this.state.contextMenu.open) {
      return;
    }
    this.commit({
      ...this.state,
      contextMenu: { ...this.state.contextMenu, open: false },
    });
  }

  openAnnotationDialog(partial: Partial<Omit<AnnotationDialogState, "open">> = {}): void {
    const sel = this.state.selection;
    this.commit({
      ...this.state,
      annotationDialog: {
        ...this.state.annotationDialog,
        open: true,
        initialStart: partial.initialStart ?? (sel ? sel[0] : 0),
        initialEnd: partial.initialEnd ?? (sel ? sel[1] : 100),
        mode: partial.mode ?? "feature",
        strand: partial.strand ?? 1,
        label: partial.label ?? "",
        featureType: partial.featureType ?? "misc_feature",
        featureId: partial.featureId ?? null,
        primerName: partial.primerName ?? "",
        tm: partial.tm ?? null,
      },
    });
  }

  closeAnnotationDialog(): void {
    this.commit({
      ...this.state,
      annotationDialog: { ...this.state.annotationDialog, open: false },
    });
  }

  openJournalDrawer(open = true): void {
    this.commit({
      ...this.state,
      journal: { ...this.state.journal, open },
    });
  }

  closeJournalDrawer(): void {
    this.commit({
      ...this.state,
      journal: { ...this.state.journal, open: false },
    });
  }

  setJournalState(partial: Partial<JournalDrawerState>): void {
    this.commit({
      ...this.state,
      journal: { ...this.state.journal, ...partial },
    });
  }

  pushToast(message: string, level: "info" | "ok" | "warning" | "error" = "info"): void {
    const notif = this.state.uiConfig.notifications;
    const timeoutMs =
      level === "error"
        ? (notif?.error_timeout_ms ?? 10000)
        : level === "warning"
          ? (notif?.warning_timeout_ms ?? 6500)
          : (notif?.info_timeout_ms ?? 4000);
    const maxVisible = notif?.max_visible ?? 3;
    const id = `toast_${Date.now()}_${this.state.toasts.length}`;
    const entry: WorkbenchToast = {
      id,
      level,
      message,
      createdAtMs: Date.now(),
      timeoutMs,
      paused: false,
    };
    const next = [...this.state.toasts, entry].slice(-Math.max(1, maxVisible));
    this.commit({ ...this.state, toasts: next });
  }

  setToastPaused(id: string, paused: boolean): void {
    const next = this.state.toasts.map((t) => (t.id === id ? { ...t, paused } : t));
    this.commit({ ...this.state, toasts: next });
  }

  pruneExpiredToasts(nowMs = Date.now()): void {
    const notif = this.state.uiConfig.notifications;
    if (notif && notif.auto_dismiss === false) {
      return;
    }
    const next = this.state.toasts.filter((t) => {
      if (t.paused) return true;
      const created = t.createdAtMs ?? nowMs;
      const ttl = t.timeoutMs ?? (t.level === "error" ? 10000 : t.level === "warning" ? 6500 : 4000);
      return nowMs - created < ttl;
    });
    if (next.length !== this.state.toasts.length) {
      this.commit({ ...this.state, toasts: next });
    }
  }

  dismissToast(id: string): void {
    this.commit({
      ...this.state,
      toasts: this.state.toasts.filter((t) => t.id !== id),
    });
  }

  private resolveConstructId(target: unknown): string | null {
    if (typeof target !== "string" || !target.trim() || target.trim().toLowerCase() === "active") {
      return null;
    }
    const raw = target.trim();
    const exact = this.state.constructs.find((c) => c.id === raw);
    if (exact) {
      return exact.id;
    }
    const low = raw.toLowerCase();
    const byName = this.state.constructs.find((c) => (c.name || "").toLowerCase() === low);
    if (byName) {
      return byName.id;
    }
    const stripExt = (val: string): string =>
      val.replace(/\.(?:nkl\.gz|oc\.json|genbank|fastq|fasta|nkl|dna|gbk|gb|embl|fa|fna|ab1|abi|scf|fq)$/i, "");
    const rawBase = raw.split(/[\\/]/).pop() || raw;
    const rawStemLow = stripExt(rawBase).toLowerCase();
    const byPathExact = this.state.constructs.find((c) => {
      const p = (this.state.constructPaths[c.id] || "").trim();
      if (!p) return false;
      const pBase = p.split(/[\\/]/).pop() || p;
      return (
        p.toLowerCase() === low ||
        pBase.toLowerCase() === rawBase.toLowerCase() ||
        stripExt(pBase).toLowerCase() === rawStemLow
      );
    });
    if (byPathExact) {
      return byPathExact.id;
    }
    if (rawStemLow.length >= 2) {
      const prefixMatches = this.state.constructs.filter((c) => {
        const p = (this.state.constructPaths[c.id] || "").trim();
        const pBase = p ? p.split(/[\\/]/).pop() || p : "";
        const cNameLow = (c.name || "").toLowerCase();
        const cIdLow = c.id.toLowerCase();
        return (
          (pBase && stripExt(pBase).toLowerCase().startsWith(rawStemLow)) ||
          cNameLow.startsWith(rawStemLow) ||
          cIdLow.startsWith(rawStemLow)
        );
      });
      if (prefixMatches.length === 1) {
        return prefixMatches[0].id;
      }
    }
    return null;
  }

  applyUiCommand(command: Record<string, unknown>): void {
    const action = typeof command.action === "string" ? command.action : "";
    const isDockPane = (val: unknown): val is DockPaneId =>
      typeof val === "string" && DOCK_PANES.some((p) => p.id === val);

    if (typeof command.construct_id === "string" && action !== "select_construct") {
      const matched = this.resolveConstructId(command.construct_id);
      if (matched) {
        this.setActiveConstruct(matched);
      }
    }

    switch (action) {
      case "select_construct": {
        const rawTarget =
          typeof command.construct_id === "string"
            ? command.construct_id
            : typeof command.target === "string"
              ? command.target
              : null;
        const resolved = this.resolveConstructId(rawTarget);
        if (resolved) {
          this.setActiveConstruct(resolved);
        }
        break;
      }
      case "open_pane":
      case "switch_pane":
      case "show_pane": {
        const rawPane =
          typeof command.pane === "string"
            ? command.pane
            : typeof command.view_mode === "string"
              ? command.view_mode
              : typeof command.target === "string"
                ? command.target
                : null;
        if (rawPane === "fred") {
          this.setFredDockOpen(true);
        } else if (rawPane === "explorer") {
          this.setExplorerOpen(true);
        } else if (rawPane === "secondary") {
          this.setSecondaryHidden(false);
          this.commit({ ...this.state, layout: { ...this.state.layout, splitEnabled: true, secondaryHidden: false } });
        } else if (rawPane === "molstar") {
          const group: DockGroupId = command.group === "secondary" ? "secondary" : "primary";
          this.setActivePane("molstar", group);
          this.commit({
            ...this.state,
            layout: {
              ...this.state.layout,
              splitEnabled: group === "secondary" ? true : false,
              secondaryHidden: group === "secondary" ? false : true,
              molstarExplicitlyShown: true,
              molstarDismissed: false,
            },
          });
        } else if (isDockPane(rawPane)) {
          const explicitGroup: DockGroupId | undefined =
            command.group === "primary" || command.group === "secondary"
              ? command.group
              : undefined;
          this.setActivePane(rawPane, explicitGroup);
        }

        if (isDockPane(command.secondary_pane)) {
          this.setActivePane(command.secondary_pane, "secondary");
          this.commit({
            ...this.state,
            layout: {
              ...this.state.layout,
              splitEnabled: true,
              secondaryHidden: false,
              molstarExplicitlyShown:
                command.secondary_pane === "molstar" ? true : this.state.layout.molstarExplicitlyShown,
              molstarDismissed:
                command.secondary_pane === "molstar" ? false : this.state.layout.molstarDismissed,
            },
          });
        }
        if (typeof command.split_enabled === "boolean") {
          this.commit({
            ...this.state,
            layout: {
              ...this.state.layout,
              splitEnabled: command.split_enabled,
              secondaryHidden: !command.split_enabled,
            },
          });
        }
        if (typeof command.split_ratio === "number") {
          this.setSplitRatio(command.split_ratio);
        }
        break;
      }
      case "close_pane":
      case "hide_pane": {
        const rawPane =
          typeof command.pane === "string"
            ? command.pane
            : typeof command.target === "string"
              ? command.target
              : null;
        if (rawPane === "fred") {
          this.setFredDockOpen(false);
        } else if (rawPane === "explorer") {
          this.setExplorerOpen(false);
        } else if (rawPane === "secondary") {
          this.setSecondaryHidden(true);
        } else if (rawPane === "molstar") {
          const l = this.state.layout;
          const fallbackSecondary: DockPaneId = l.activePrimaryPane === "sequence" ? "gel" : "sequence";
          const nextSecondary = l.activeSecondaryPane === "molstar" ? fallbackSecondary : l.activeSecondaryPane;
          const nextPrimary = l.activePrimaryPane === "molstar" ? "circular" : l.activePrimaryPane;
          const nextGroups = { ...l.paneGroups };
          if (nextSecondary !== l.activeSecondaryPane) {
            nextGroups[nextSecondary] = "secondary";
          }
          if (nextPrimary !== l.activePrimaryPane) {
            nextGroups[nextPrimary] = "primary";
          }
          this.commit({
            ...this.state,
            layout: {
              ...l,
              paneGroups: nextGroups,
              activePrimaryPane: nextPrimary,
              activeSecondaryPane: nextSecondary,
              molstarExplicitlyShown: false,
              molstarDismissed: true,
            },
          });
        } else if (isDockPane(rawPane)) {
          const l = this.state.layout;
          if (l.activeSecondaryPane === rawPane) {
            const alt: DockPaneId =
              l.activePrimaryPane === "sequence" ? "circular" : "sequence";
            this.setActivePane(alt, "secondary");
          } else if (l.activePrimaryPane === rawPane) {
            const alt: DockPaneId = rawPane === "circular" ? "sequence" : "circular";
            this.setActivePane(alt, "primary");
          }
        }
        break;
      }
      case "split_view": {
        const splitEnabled =
          typeof command.split_enabled === "boolean" ? command.split_enabled : true;
        const nextPrimary = isDockPane(command.pane)
          ? command.pane
          : this.state.layout.activePrimaryPane;
        const nextSecondary = isDockPane(command.secondary_pane)
          ? command.secondary_pane
          : this.state.layout.activeSecondaryPane;
        const nextGroups = { ...this.state.layout.paneGroups };
        nextGroups[nextPrimary] = "primary";
        if (nextSecondary !== nextPrimary) {
          nextGroups[nextSecondary] = "secondary";
        }
        const splitRatio =
          typeof command.split_ratio === "number"
            ? Math.min(0.8, Math.max(0.25, command.split_ratio))
            : this.state.layout.splitRatio;
        this.commit({
          ...this.state,
          layout: {
            ...this.state.layout,
            splitEnabled,
            secondaryHidden: !splitEnabled,
            splitRatio,
            paneGroups: nextGroups,
            activePrimaryPane: nextPrimary,
            activeSecondaryPane: nextSecondary,
            molstarExplicitlyShown:
              nextPrimary === "molstar" || nextSecondary === "molstar"
                ? true
                : this.state.layout.molstarExplicitlyShown,
            molstarDismissed:
              nextPrimary === "molstar" || nextSecondary === "molstar"
                ? false
                : this.state.layout.molstarDismissed,
          },
        });
        break;
      }
      case "select_region":
      case "highlight_range": {
        const start = typeof command.start === "number" ? command.start : null;
        const end = typeof command.end === "number" ? command.end : null;
        if (start !== null && end !== null) {
          this.setSelection([start, end], { recordSnapshot: true });
        }
        break;
      }
      case "select_primers": {
        const active = this.getActiveConstruct();
        const resolvePrimerId = (needle: unknown): string | null => {
          if (typeof needle !== "string" || !needle.trim()) return null;
          const raw = needle.trim();
          if (!active) return raw;
          const byId = active.current.primers.find((p) => p.id === raw);
          if (byId) return byId.id;
          const low = raw.toLowerCase();
          const byName = active.current.primers.find((p) => p.name.toLowerCase() === low);
          return byName ? byName.id : raw;
        };
        const forwardId = resolvePrimerId(command.fwd_primer ?? command.forward_id) ?? this.state.selectedPrimers.forwardId;
        const reverseId = resolvePrimerId(command.rev_primer ?? command.reverse_id) ?? this.state.selectedPrimers.reverseId;
        this.commit({
          ...this.state,
          selectedPrimers: { forwardId, reverseId },
        });
        break;
      }
      case "select_features": {
        if (Array.isArray(command.feature_ids)) {
          const ids = command.feature_ids.map((x) => String(x));
          this.commit({ ...this.state, selectedFeatures: ids });
        }
        break;
      }
      case "open_wizard": {
        const wid =
          typeof command.wizard_id === "string"
            ? command.wizard_id
            : typeof command.target === "string"
              ? command.target
              : null;
        const inputs =
          typeof command.inputs === "object" && command.inputs !== null
            ? (command.inputs as Record<string, unknown>)
            : typeof command.prefill === "object" && command.prefill !== null
              ? (command.prefill as Record<string, unknown>)
              : undefined;
        if (wid) {
          this.openWizardHost(wid, { inputs });
        } else {
          this.setActivePane("wizards", "secondary");
        }
        break;
      }
      case "open_plate_heatmap": {
        const plateData =
          typeof command.plate_heatmap === "object" && command.plate_heatmap !== null
            ? (command.plate_heatmap as Record<string, unknown>)
            : null;
        if (plateData) {
          const title = typeof command.title === "string" ? command.title : "Plate QC Heatmap";
          this.openPlateHeatmap(plateData, title);
        }
        break;
      }
      case "open_help": {
        const rawDoc =
          typeof command.doc_id === "string"
            ? command.doc_id
            : typeof command.help_topic === "string"
              ? command.help_topic
              : typeof command.target === "string"
                ? command.target
                : "guide:quickstart";
        const docId = rawDoc === "overview" ? "guide:quickstart" : rawDoc;
        this.openHelpModal(docId);
        break;
      }
      case "set_layout": {
        const preset = typeof command.preset === "string" ? command.preset : null;
        if (
          preset === "cloning" ||
          preset === "sequence_focus" ||
          preset === "structure_3d" ||
          preset === "fred_wide"
        ) {
          this.applyLayoutPreset(preset);
        }
        const dockMode = typeof command.fred_dock_position === "string" ? command.fred_dock_position : null;
        if (dockMode === "right" || dockMode === "bottom" || dockMode === "wide") {
          this.setFredDockMode(dockMode);
        }
        break;
      }
      case "update_settings": {
        if (typeof command.ui_settings === "object" && command.ui_settings !== null) {
          const bundle = command.ui_settings as UiConfigBundleTS;
          if (bundle.layout && bundle.fred && bundle.palettes) {
            this.applyUiConfig(bundle);
          }
        }
        if (typeof command.fred_dock_width_px === "number") {
          this.setFredDockWidthPx(command.fred_dock_width_px);
        }
        if (
          command.fred_dock_position === "right" ||
          command.fred_dock_position === "bottom" ||
          command.fred_dock_position === "wide"
        ) {
          this.setFredDockMode(command.fred_dock_position);
        }
        if (typeof command.split_enabled === "boolean") {
          this.commit({
            ...this.state,
            layout: {
              ...this.state.layout,
              splitEnabled: command.split_enabled,
              secondaryHidden: !command.split_enabled,
            },
          });
        }
        if (typeof command.split_ratio === "number") {
          this.setSplitRatio(command.split_ratio);
        }
        break;
      }
      case "toggle_layer": {
        const layer =
          typeof command.layer === "string"
            ? command.layer
            : typeof command.target === "string"
              ? command.target
              : "";
        if (layer === "cds_aa") {
          const visible =
            typeof command.visible === "boolean"
              ? command.visible
              : !this.state.layers.translations;
          this.setLayerVisibility({ translations: visible });
          this.setTranslationMode(visible ? "cds_only" : "off");
        } else if (
          layer === "features" ||
          layer === "enzymes" ||
          layer === "primers" ||
          layer === "orfs" ||
          layer === "translations" ||
          layer === "crispr"
        ) {
          const visible =
            typeof command.visible === "boolean" ? command.visible : !this.state.layers[layer];
          this.setLayerVisibility({ [layer]: visible });
        }
        break;
      }
      case "toggle_dock": {
        const open = typeof command.open === "boolean" ? command.open : !this.state.layout.fredDockOpen;
        this.setFredDockOpen(open);
        break;
      }
      case "close_modal": {
        this.closeCommandPaletteAndModals();
        break;
      }
      case "color_features": {
        const color = typeof command.color === "string" ? command.color : "";
        const featureIds = Array.isArray(command.feature_ids)
          ? command.feature_ids.map((x) => String(x))
          : [];
        const featureType =
          typeof command.feature_type === "string" ? command.feature_type : null;
        const constructId =
          typeof command.construct_id === "string" ? command.construct_id : null;
        if (color) {
          this.recolorFeatures({ constructId, featureIds, featureType, color });
        }
        break;
      }
      case "set_panel_visibility": {
        const panel = typeof command.panel === "string" ? command.panel : "";
        const visible = typeof command.visible === "boolean" ? command.visible : true;
        if (panel === "fred_dock") {
          this.setFredDockOpen(visible);
        } else if (panel === "activity_rail") {
          this.setActivityRailOpen(visible);
        } else if (panel === "flyout" || panel === "explorer") {
          this.setExplorerOpen(visible);
        } else if (panel === "layer_strip") {
          this.setShowLayerStrip(visible);
        } else if (panel === "bottom_bar") {
          this.setShowBottomBar(visible);
        } else if (panel === "footer" || panel === "status_footer") {
          this.setShowStatusFooter(visible);
        } else if (panel === "secondary") {
          this.setSecondaryHidden(!visible);
        }
        break;
      }
      case "open_bottom_tab": {
        const tab =
          typeof command.tab === "string"
            ? command.tab
            : typeof command.pane === "string"
              ? command.pane
              : "";
        if (isDockPane(tab)) {
          const split =
            typeof command.split_enabled === "boolean" ? command.split_enabled : false;
          this.setActivePane(tab, split ? "secondary" : "primary");
          if (split) {
            this.commit({
              ...this.state,
              layout: {
                ...this.state.layout,
                splitEnabled: true,
                secondaryHidden: false,
              },
            });
          }
        }
        break;
      }
      case "arm_digest": {
        const enzymes = Array.isArray(command.enzymes)
          ? command.enzymes.map((e) => String(e))
          : [];
        if (enzymes.length > 0) {
          this.setArmedDigestEnzymes(enzymes);
        }
        break;
      }
      case "export_figure": {
        const view = typeof command.view === "string" ? command.view : "circular";
        const fmt =
          command.format === "svg" ||
          command.format === "png" ||
          command.format === "jpg" ||
          command.format === "pdf"
            ? command.format
            : "svg";
        const outputPath =
          typeof command.output_path === "string" ? command.output_path : null;
        const constructId =
          typeof command.construct_id === "string" ? command.construct_id : this.state.activeConstructId;
        this.commit({
          ...this.state,
          pendingExportRequest: { constructId, view, format: fmt, outputPath },
        });
        break;
      }
      case "fetch_and_open": {
        if (isSequenceRecordLike(command.record)) {
          this.openConstruct(command.record, { activate: true });
        } else if (typeof command.provider === "string" && typeof command.accession === "string") {
          this.commit({
            ...this.state,
            pendingFetchRequest: {
              provider: command.provider,
              accession: command.accession,
            },
          });
        }
        break;
      }
      case "refresh_view":
      case "get_state":
      case "get_settings": {
        break;
      }
      default:
        break;
    }
  }

  closeCommandPaletteAndModals(): void {
    this.commit({
      ...this.state,
      commandPaletteOpen: false,
      fileDialogMode: null,
      helpModal: { ...this.state.helpModal, open: false },
      wizardHost: { ...this.state.wizardHost, open: false },
      plateHeatmap: { ...this.state.plateHeatmap, open: false },
      contextMenu: { ...this.state.contextMenu, open: false },
      annotationDialog: { ...this.state.annotationDialog, open: false },
      journal: { ...this.state.journal, open: false },
      constructQc: { ...this.state.constructQc, open: false },
    });
  }

  setFredProfiles(profiles: LLMProfileSummaryTS[], activeProfile: string): void {
    this.commit({
      ...this.state,
      fred: {
        ...this.state.fred,
        profiles,
        activeProfile,
      },
    });
  }

  setFredActiveProfile(activeProfile: string): void {
    this.commit({
      ...this.state,
      fred: {
        ...this.state.fred,
        activeProfile,
      },
    });
  }

  setFredWsStatus(wsStatus: FredWsStatus): void {
    this.commit({
      ...this.state,
      fred: {
        ...this.state.fred,
        wsStatus,
      },
    });
  }

  setConfirmDestructive(confirmDestructive: boolean): void {
    this.commit({
      ...this.state,
      fred: {
        ...this.state.fred,
        confirmDestructive,
        pendingDestructivePrompt: confirmDestructive
          ? this.state.fred.pendingDestructivePrompt
          : null,
      },
    });
  }

  toggleStepCardCollapsed(callId: string): void {
    const nextCards = this.state.fred.stepCards.map((c) =>
      c.call_id === callId ? { ...c, collapsed: !c.collapsed } : c,
    );
    this.commit({
      ...this.state,
      fred: { ...this.state.fred, stepCards: nextCards },
    });
  }

  prepareFredPrompt(rawPrompt: string): PromptSubmissionDecision {
    const decision = preparePromptSubmission(this.state.fred, rawPrompt);
    if (decision.dispatchPrompt !== null && this.state.constructs.length > 0) {
      this.localCheckpoints.__pending__ = this.state.constructs.map((c) =>
        structuredClone(c),
      );
    }
    this.commit({
      ...this.state,
      fred: decision.state,
    });
    return decision;
  }

  confirmPendingFredPrompt(): PromptSubmissionDecision {
    const decision = confirmPendingFredPrompt(this.state.fred);
    if (decision.dispatchPrompt !== null && this.state.constructs.length > 0) {
      this.localCheckpoints.__pending__ = this.state.constructs.map((c) =>
        structuredClone(c),
      );
    }
    this.commit({
      ...this.state,
      fred: decision.state,
    });
    return decision;
  }

  cancelPendingFredPrompt(): void {
    this.commit({
      ...this.state,
      fred: cancelPendingFredPrompt(this.state.fred),
    });
  }

  applyFredEvent(event: FredStreamEventTS): void {
    let nextFred = reduceFredStreamEvent(this.state.fred, event);
    let nextConstructs = this.state.constructs;
    let nextPaths = this.state.constructPaths;
    let nextActiveId = this.state.activeConstructId;
    let nextDigestLanes = this.state.digestPreviewLanes;

    if (event.type === "tool_call_finished" && event.result) {
      const output = event.result.output;
      if (typeof output === "object" && output !== null) {
        const outObj = output as Record<string, unknown>;
        const maybeRec = outObj.record;
        const toolOp =
          typeof outObj.operation === "string" ? outObj.operation : "";
        const isTransientSlice =
          event.tool_id === "seq_edit" &&
          toolOp === "slice" &&
          !(typeof outObj.output_path === "string" && outObj.output_path.trim());
        if (isSequenceRecordLike(maybeRec) && !isTransientSlice) {
          const exists = nextConstructs.some((c) => c.id === maybeRec.id);
          nextConstructs = exists
            ? nextConstructs.map((c) => (c.id === maybeRec.id ? maybeRec : c))
            : [...nextConstructs, maybeRec];
          if (typeof outObj.resolved_path === "string" && outObj.resolved_path.trim()) {
            nextPaths = { ...nextPaths, [maybeRec.id]: outObj.resolved_path.trim() };
          }
          const shouldActivate =
            nextActiveId === null ||
            maybeRec.id === nextActiveId ||
            event.tool_id === "ui_control" ||
            event.tool_id === "ligation" ||
            event.tool_id === "gibson" ||
            event.tool_id === "golden_gate" ||
            event.tool_id === "soe_pcr";
          if (shouldActivate) {
            nextActiveId = maybeRec.id;
          }
        }
        const wizardResult = outObj.result;
        if (typeof wizardResult === "object" && wizardResult !== null) {
          const wr = wizardResult as Record<string, unknown>;
          const wizConstructs = wr.constructs;
          if (Array.isArray(wizConstructs)) {
            for (const item of wizConstructs) {
              if (isSequenceRecordLike(item)) {
                const exists = nextConstructs.some((c) => c.id === item.id);
                nextConstructs = exists
                  ? nextConstructs.map((c) => (c.id === item.id ? item : c))
                  : [...nextConstructs, item];
                nextActiveId = item.id;
              }
            }
          }
          if (Array.isArray(wr.gel_lanes) && wr.gel_lanes.length > 0) {
            const parsed: DigestGelLaneSpec[] = [];
            for (let idx = 0; idx < wr.gel_lanes.length; idx++) {
              const raw = wr.gel_lanes[idx];
              if (typeof raw !== "object" || raw === null) continue;
              const lane = raw as Record<string, unknown>;
              if (lane.is_ladder === true) continue;
              const sizes = lane.fragment_sizes_bp ?? lane.fragmentSizesBp ?? lane.sizes_bp;
              if (!Array.isArray(sizes) || sizes.length === 0) continue;
              const nums = sizes.map((v) => Number(v)).filter((v) => Number.isFinite(v) && v > 0);
              if (nums.length === 0) continue;
              parsed.push({
                id: typeof lane.id === "string" ? lane.id : `wiz_lane_${idx + 1}`,
                name: typeof lane.name === "string" ? lane.name : `Lane ${idx + 1}`,
                fragmentSizesBp: nums,
              });
            }
            if (parsed.length > 0) {
              nextDigestLanes = parsed;
            }
          }
        }
      }
    } else if (event.type === "assistant_done" && event.checkpoint_id) {
      const pending = this.localCheckpoints.__pending__;
      if (pending) {
        this.localCheckpoints[event.checkpoint_id] = pending;
        delete this.localCheckpoints.__pending__;
      }
    } else if (event.type === "reverted" && Array.isArray(event.restored)) {
      nextConstructs = this.mergeRestoredConstructs(nextConstructs, event.restored);
    } else if (event.type === "construct_updated" && isSequenceRecordLike(event.record)) {
      const updated = event.record;
      const exists = nextConstructs.some((c) => c.id === updated.id);
      nextConstructs = exists
        ? nextConstructs.map((c) => (c.id === updated.id ? updated : c))
        : [...nextConstructs, updated];
      const shouldActivate = (event as { activate?: boolean }).activate !== false;
      if (shouldActivate || nextActiveId === null) {
        nextActiveId = updated.id;
      }
    } else if (event.type === "sync_ack") {
      const syncedHashes: Record<string, string> = { ...nextFred.syncedConstructHashes };
      for (const rec of nextConstructs) {
        if (event.open_construct_ids.includes(rec.id)) {
          syncedHashes[rec.id] = rec.current.sha256;
        }
      }
      nextFred = { ...nextFred, syncedConstructHashes: syncedHashes };
    }

    this.commit({
      ...this.state,
      constructs: nextConstructs,
      constructPaths: nextPaths,
      activeConstructId: nextActiveId,
      digestPreviewLanes: nextDigestLanes,
      fred: nextFred,
    });

    if (event.type === "ui_command" && event.command) {
      this.applyUiCommand(event.command);
    } else if (event.type === "ui_settings_updated" && event.settings) {
      this.applyUiConfig(event.settings as unknown as UiConfigBundleTS);
    }
  }

  private mergeRestoredConstructs(
    existing: SequenceRecordTS[],
    restored: SequenceRecordTS[],
  ): SequenceRecordTS[] {
    const byId = new Map<string, SequenceRecordTS>();
    for (const r of restored) {
      byId.set(r.id, r);
    }
    const merged = existing.map((rec) => byId.get(rec.id) ?? rec);
    for (const r of restored) {
      if (!merged.some((m) => m.id === r.id)) {
        merged.push(r);
      }
    }
    return merged;
  }

  async revertToPrePrompt(client?: DaemonClient): Promise<SequenceRecordTS[]> {
    const cpId = this.state.fred.checkpointId;
    if (client) {
      const recordMap: Record<string, SequenceRecordTS> = {};
      for (const rec of this.state.constructs) {
        recordMap[rec.id] = rec;
      }
      const res = await client.revertFred(cpId, recordMap);
      this.applyFredEvent({
        type: "reverted",
        checkpoint_id: cpId,
        restored: res.restored,
      });
      return res.restored;
    }

    const fallback =
      (cpId ? this.localCheckpoints[cpId] : undefined) ??
      this.localCheckpoints.__pending__ ??
      [];
    if (fallback.length === 0) {
      throw new Error("No pre-prompt checkpoint available to revert.");
    }
    const restored = fallback.map((r) => structuredClone(r));
    this.applyFredEvent({
      type: "reverted",
      checkpoint_id: cpId,
      restored,
    });
    return restored;
  }

  toWorkspaceContext(): WorkspaceContextTS {
    const active = this.getActiveConstruct();
    const metrics = active
      ? computeSelectionMetrics(
          active.current.seq.join(""),
          this.state.selection,
          active.current.features,
          active.topology === "circular",
          this.state.selectionStrand,
        )
      : null;

    const selectedPrimerDetails: Array<{
      id: string;
      name: string;
      sequence: string;
      binding_sequence: string | null;
      start: number;
      end: number;
      strand: number;
      tm: number | null;
    }> = [];
    if (active) {
      for (const pid of [this.state.selectedPrimers.forwardId, this.state.selectedPrimers.reverseId]) {
        if (!pid) {
          continue;
        }
        const p = active.current.primers.find((item) => item.id === pid);
        if (!p) {
          continue;
        }
        selectedPrimerDetails.push({
          id: p.id,
          name: p.name,
          sequence: p.sequence,
          binding_sequence: p.binding_sequence ?? null,
          start: p.start,
          end: p.end,
          strand: p.strand,
          tm: p.tm ?? null,
        });
      }
    }

    const baseContext: WorkspaceContextTS = {
      workspace_root: this.state.workspaceRoot,
      open_constructs: this.state.constructs.map((rec) => ({
        id: rec.id,
        name: rec.name ?? null,
        molecule: rec.molecule,
        topology: rec.topology,
        length: rec.current.length,
        head_op: rec.head_op ?? null,
        feature_count: rec.current.features.filter((f) => !isTechnicalInternalFeature(f)).length,
      })),
      open_records: {},
      active_construct_id: this.state.activeConstructId,
      selection: this.state.selection,
      selection_1based: this.state.selection
        ? `${this.state.selection[0] + 1}..${this.state.selection[1]}`
        : null,
      selection_strand: this.state.selectionStrand,
      selection_summary: metrics
        ? {
            start_1based: metrics.start1Based,
            end_1based: metrics.end1Based,
            length_bp: metrics.lengthBp,
            gc_pct: metrics.gcPct,
            dna_preview: metrics.dnaPreview,
            overlapping_features: metrics.overlappingFeatures,
          }
        : null,
      selected_primer_details: selectedPrimerDetails,
      selected_features: [...this.state.selectedFeatures],
      highlighted_residues: [...this.state.highlightedResidues],
      recent_errors: [...this.state.recentErrors],
      confirm_policy: this.state.uiConfig.fred.confirm_policy,
      ui_state: {
        active_primary_pane: this.state.layout.activePrimaryPane,
        active_secondary_pane: this.state.layout.activeSecondaryPane,
        fred_dock_mode: this.state.layout.fredDockMode,
        translation_mode: this.state.translationMode,
        bases_per_row: this.getEffectiveBasesPerRow(),
        bases_per_row_mode: this.state.basesPerRowMode,
        show_complement_strand: this.state.showComplementStrand,
        map_color_mode: this.state.mapColorMode,
        armed_digest_enzymes: [...this.state.armedDigestEnzymes],
        active_agent: this.state.fred.activeAgent,
        show_activity_rail: this.state.layout.activityRailOpen,
        active_flyout: this.state.layout.activeFlyout,
        layers: { ...this.state.layers },
        selected_primers: { ...this.state.selectedPrimers },
        pcr_settings: { ...this.state.pcrSettings },
      },
    };
    return baseContext;
  }
}
