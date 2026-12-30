# Wave 5 Implementation Record — UI Polish, TOML Controls, Pedigree & Protocol Export, Whole-Genome Pilot-to-Scale, and Agentic MCP Integration

[Development Progress Dashboard](../dev_history/progress.md) · [Architecture & Swarm Plan](../dev_history/plan.md) · [Wave 4 UI & Wizards Plan](../dev_history/ui_plan.md) · [Wave 0 Record](wave_0.md) · [Wave 1 Record](wave_1.md) · [Wave 2 Record](wave_2.md) · [Wave 3 Record](wave_3.md) · [Wave 4 Record](wave_4_ui.md) · [Agentic & MCP Guide](../agentic_mcp_guide.md) · [Repository README](../../README.md)

---

## 1. Wave 5 Summary & Six Core Pillars

Wave 5 elevates the **NuklAIn** workbench from a single-construct UI and tool server into a customizable, multi-agent, high-throughput cloning platform verified end-to-end across workflows `B11`–`B15` and an automated visual/settings audit cycle:

| Pillar | Scope | Primary Modules / Files |
| --- | --- | --- |
| **1. Plain-Text UI Customization** | Hot-reloadable TOML config (`ui_settings.toml`, `ui_palettes.toml`, `ui_keybindings.toml`), 7-tab Settings modal with live TOML/JSON preview, & `PATCH /api/ui/settings` WS sync | `packages/core/src/nuklain/ui_config.py`, `configs/ui_*.toml`, `packages/ui/src/components/shell/settings_modal.ts` |
| **2. Compact Workbench & Context Actions** | Collapsible activity rail (`44 px`) + left flyout + Fred dock, compact `24 px` toolbar strips, `9` right-click context targets, hidden-by-default complement strand (`Alt+C`), toast hover-pause auto-dismiss, & 2-click enzyme digest | `packages/ui/src/state/store.ts`, `packages/ui/src/components/sequence/context_menu.ts`, `packages/ui/src/styles/workbench.css` |
| **3. Pedigree Subway & Wet-Lab Protocol Export** | Multi-parent `AncestorRef` / `HistoryNode` subway DAG, sequence provenance color spans, sibling node diffing, and Markdown/HTML/JSON cloning protocol export | `packages/core/src/nuklain/history/protocol.py`, `packages/ui/src/viewers/history_dag.ts`, `POST /api/history/{pedigree,protocol}` |
| **4. Pilot-to-Scale Whole-Genome ORF Library Wizard** | Two-stage `pilot_one` QC -> `batch_scale` cloning (`1,000+` CDS target scaling), declarative N/C-terminal modifiers, reading-frame checks, `96`/`384`-well `plate_heatmap`, & `ChangeJournal` revert | `configs/wizards/genome_orf_library/`, `packages/core/src/nuklain/wizards/handlers.py`, `nkl wizard run ... --pilot/--scale` |
| **5. Live `--attach-ui` MCP, Agent Switcher & Hardening** | `nkl mcp --attach-ui` daemon discovery & construct name/`"active"` resolution, `6` declarative `.md` agents (`bwrap` subfolder isolation), `POST /api/fred/stop`, SHA-256 delta sync, `.nuklain/blobs/` & `.nuklain/crashes.jsonl` | `packages/core/src/nuklain/mcp/server.py`, `packages/core/src/nuklain/agents/`, `packages/core/src/nuklain/daemon/server.py` |
| **6. Visual Audit Cycle & `B11`–`B15` E2E Verification** | Ephemeral daemon + Node v22 TypeScript harness (`1024x768`, `1280x720`, `1920x1080`) + optional Playwright check (`nkl ui audit`) and deterministic E2E tests `B11`–`B15` | `scripts/ui_visual_cycle.py`, `tests/e2e/test_wave5_workflows_b11_b15.py` |

---

## 2. Plain-Text UI & Palette Controls

- **`configs/ui_settings.toml`**: `[layout]`, `[fred]`, `[sequence_view]`, `[primers]`, `[circular_map]`, `[linear_map]`, `[notifications]`, and `[fred_guards]` sections loaded into `UiConfigBundle`.
- **`configs/ui_palettes.toml`**: Light/dark surface tokens, backbone strokes, selection highlight hex, `ancestor_palette` list, and `[feature_colors]` per feature type (`CDS`, `promoter`, `terminator`, `rep_origin`, `primer_bind`, `misc_feature`, `rbs`, `gene`, `regulatory`, `protein_bind`, `default`).
- **`configs/ui_keybindings.toml`**: `[bindings]` mapping shortcuts (`Ctrl+K` palette, `Ctrl+J` Fred dock, `Ctrl+B` activity rail, `Alt+C` complement strand, `Ctrl+Z` undo transaction, `F1` help).
- Live updates via `PATCH /api/ui/settings`, `POST /api/ui/settings/reset`, or the `ui_control` tool (`update_settings`) broadcast `ui_settings_updated` over WebSocket so `WorkbenchStore.applyUiConfig` updates CSS custom properties (`--nkl-*`) and viewer state in real time.

---

## 3. Compact Workbench Chrome, Context Menus & 2-Click Digest

- **Collapsible Drawers & Compact Layout**: Default layout configures `activity_rail_width_px = 44`, `flyout_width_px = 260`, `fred_dock_width_px = 380` (with `"right"`, `"bottom"`, and `"wide"` dock modes), `24 px` compact controls inside `.nkl-layer-strip` and `.nkl-pcr-bar`, and clean workspace expansion when flyout or Fred dock widths collapse to `0 px`.
- **9 Context-Menu Targets (`context_menu.ts`)**: `sequence`, `feature`, `primer`, `enzyme`, `circular_canvas`, `linear_canvas`, `gel_band`, `history_node`, and `construct_tab` each expose contextual actions (`Edit`, `PCR`, `Arm Digest`, `Copy`, `Inspect`, `Export`, `Checkout`).
- **Complement Strand & Notifications**: `sequence_view.show_complement_strand` defaults to `false` for higher vertical sequence density and toggles live via settings or `Alt+C`. Toast notifications enforce `auto_dismiss = true`, `info_timeout_ms = 4000`, `warning_timeout_ms = 6500`, `error_timeout_ms = 10000`, `max_visible = 3`, and `pause_on_hover = true`.
- **2-Click Enzyme Digest**: Arming two restriction sites in circular/linear/sequence views or via `ui_control(action="arm_digest")` invokes deterministic `digest` simulation and virtual agarose gel fragment prediction.

---

## 4. Pedigree Subway, Provenance Spans & Wet-Lab Protocol Export

- **Pedigree & Provenance (`POST /api/history/pedigree`)**: Walks parent `AncestorRef` and `HistoryNode` edges (`build_construct_pedigree`, `compute_ancestor_provenance_spans`) to render multi-parent subway tracks in `history_dag.ts` alongside sequence origin intervals and sibling node diffing (`computeHistoryNodeDiff`).
- **Wet-Lab Protocol Export (`POST /api/history/protocol`)**: `build_cloning_protocol` and `export_cloning_protocol` generate deterministic Materials & Methods prose, per-step `reaction_mix` tables, incubation/thermocycling parameters, enzyme/primer tables, and predicted colony PCR amplicon checks in `markdown`, `html` (with full attribution header), and `json` — also exposed via CLI `--pedigree` and `--protocol`.

---

## 5. Whole-Genome Pilot-to-Scale Library Cloning (`genome_orf_library`)

- **Stage A (`--pilot` / `mode="pilot_one"`)**: Clones one representative target (`pilot_target`) into a linearized entry or expression backbone (`gibson`, `golden_gate`, or `restriction_ligation`), returning `pilot_report` with 5'/3' DNA & amino-acid junction translations, `in_frame_ok`, internal stop counts, internal enzyme site checks, and Primer3 thermodynamic QC.
- **Stage B (`--scale` / `mode="batch_scale"`)**: Scales across large multi-ORF sets (including `1,000`-CDS benchmarks verified in `tests/wizards/test_wizard_genome_orf_library.py`) with declarative modifiers (`normalize_alt_start_to_atg`, `strip_start_codon`, `strip_stop_codon`, `n_terminal_adapter`), `96`-/`384`-well `plate_heatmap`, primer ordering TSV exports, full parent pedigree DAGs, and atomic `ChangeJournal` rollback.

---

## 6. Agentic Integration, Live `--attach-ui` MCP & Visual Audit

- **Live UI Bridge (`nkl mcp --attach-ui`)**: Discovers `.nuklain/daemon.json`, routes all `21` registered tool calls through `/api/mcp/call`, resolves open constructs by ID, display name, or `"active"`, and pushes `construct_updated` / `ui_command` broadcasts over WebSocket. See the [Agentic & MCP Integration Guide](../agentic_mcp_guide.md) for configuration details.
- **Declarative Agent Switcher (`GET /api/agents`, `POST /api/agents/select`, `POST /api/agents/{name}/run`)**: Switches seamlessly between `fred-local`, `fred-cloud`, `agy-flash`, `agy-pro`, `opencode-local`, `opencode-scicore`, or workspace-local `.nuklain/agents/*.md` agents, enforcing subfolder `bwrap` confinement for CLI workers.
- **Out-of-Band Stop & Delta Sync**: `POST /api/fred/stop` aborts long-running turns (`stopped` + `assistant_done`), while `POST /api/constructs/sync` and WS `sync_state` exchange `construct_hashes` to skip unchanged records.
- **Blob Sidecars & Crash Log**: Tool outputs exceeding `32,768` bytes offload to `.nuklain/blobs/` while agent/daemon exceptions capture safely to `.nuklain/crashes.jsonl`.
- **Visual Audit Cycle (`scripts/ui_visual_cycle.py`, `nkl ui audit`)**: Launches an ephemeral authenticated daemon in an isolated workspace, tests `GET/PATCH/POST /api/ui/settings(/reset)` + `/api/ui/diagnostics`, runs the Node v22 TypeScript workbench/viewer audit across `1024x768`, `1280x720`, and `1920x1080` (`clippedControls == 0`, `offscreenControls == 0`, `overlappingInteractivePairs == 0`, `zeroSizedVisiblePanes == 0`), verifies flyout/dock collapse expansion and hover-paused toast expiry, and supports optional Playwright Chromium checks when installed.

---

**Attribution:** Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
