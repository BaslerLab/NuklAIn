# NuklAIn — Development Progress & Wave Log

[Architecture & Swarm Plan](plan.md) · [Wave 4 UI & Wizards Plan](ui_plan.md) · [Wave 5 Record](../waves/wave_5.md) · [Wave 6 Record](../waves/wave_6.md) · [Wave 6 Plan](wave6_plan.md) · [Wave 7 Record](../waves/wave_7.md) · [Wave 7 Plan](wave7_plan.md) · [Multi-Stage Cloning Guide](../multistage_cloning_guide.md) · [Agentic & MCP Guide](../agentic_mcp_guide.md) · [Repository README](../../README.md) · [Wave 0 Record](../waves/wave_0.md) · [Wave 1 Record](../waves/wave_1.md) · [Wave 2 Record](../waves/wave_2.md) · [Wave 3 Record](../waves/wave_3.md) · [Wave 4 Record](../waves/wave_4_ui.md) · [Contributing Guide](../../CONTRIBUTING.md) · [Security Policy](../../SECURITY.md)

---

## Wave Roadmap Overview

| Wave | Phase & Scope | Status | Detailed Wave Log |
| :---: | :--- | :--- | :--- |
| **Wave 0** | Pixi Bootstrap (`linux-64` & `win-64`), Identity Lock, Contract Spine & CI Gates | `COMPLETED` | [docs/waves/wave_0.html](../waves/wave_0.md) |
| **Wave 1** | Core History DAG & Pluggable Storage, Multi-Format I/O (`sgffp` + INSDC/GFF3/OC), Registry, CLI, MCP, Fred & Daemon | `COMPLETED` | [docs/waves/wave_1.html](../waves/wave_1.md) |
| **Wave 2** | 13 New Built-In Tools (`16` total + `example_gc_window`), Declarative `configs/*.toml`, Batch Campaign Engine & Headless Figures | `COMPLETED` | [docs/waves/wave_2.html](../waves/wave_2.md) |
| **Wave 3** | Fast Tauri v2 + Browser Workbench UI, Fred Prompt Dock, Mol\* / 3D Sync, E2E Suite & v1.0 Release | `COMPLETED` | [docs/waves/wave_3.html](../waves/wave_3.md) |
| **Wave 4** | Plain-Text UI Configs, 8 Extensible TOML Wizards, `ChangeJournal` + `bwrap` Sandbox, Autonomous CLI/UI Fred & `T1`–`T24` Workbench Overhaul | `COMPLETED` | [docs/waves/wave_4_ui.html](../waves/wave_4_ui.md) |
| **Wave 5** | Plain-Text TOML UI Live Controls, Compact Chrome & 9 Context Menus, 2-Click Digest, Pedigree Subway & Protocol Export, Pilot-to-Scale 1,000-CDS ORF Library Wizard, Live `--attach-ui` MCP + `.md` Agent Switcher + `nkl ui audit` & `B11`–`B15` | `COMPLETED` | [docs/waves/wave_5.html](../waves/wave_5.md) |
| **Wave 6** | Smart Wet-Lab Cloning (`enzyme_info`, `soe_pcr`, Multi-Stage Entry Vectors, `align`, Sanger `.ab1`/Nanopore, Combined Connectors), PCR `Tm`/`Ta` Controls, Contrast & Selection UI, Fred Skills/Calibrated Guards/Qwen Profiles, `opencode`/`agy` Fixes & `B16`–`B22` | `COMPLETED` | [docs/waves/wave_6.html](../waves/wave_6.md) |
| **Wave 7** | Unified `<36 KB` Ergonomic Schemas, Strict Validation & Aliases, `off\|fast\|auto\|deep` Thinking Modes, Dynamic Port Fallback, 47-Enzyme Default `.txt` Sets, `ch`-Grid Enzyme UI, `1..N` Digest & Fragment Saver, Full Partial/Primer/3D Inheritance, `pBAD` Vectors + Bonus QoL (`W7-B1`–`W7-B5`) & 12-Task Cross-Model Benchmark | `COMPLETED` | [docs/waves/wave_7.html](../waves/wave_7.md) |
| **Wave 8 (`v0.2.0`)** | Architecture Rethinking (`nuklain.resources`, `tools._common`, `wizards/impl/`, `daemon/routes/`), `codon_optimize`, Sequencing Primer-Walk, Construct QC Audit + UI, Isolated Installer (`install.sh`/`install.ps1`) & Standalone Bundle, v0.2.0 Release & Staging Refresh | `COMPLETED` | [CHANGELOG.html](../../CHANGELOG.md) |

---

## Wave 0 — Pixi Bootstrap & Contract Spine (`COMPLETED`)

Full details and file inventory are recorded in [Wave 0 Completion Record](../waves/wave_0.md).

- **Baseline Commit:** `ed2eba8` (`Wave 0: NuklAIn contract spine, Pixi lock, and CI gates`, `47 files changed, 9909 insertions(+)`)
- **Environment:** Pixi lock (`pixi.lock`) resolved on `linux-64` and `win-64` (Python `3.12.*`, `nodejs >=20,<23`, `pnpm >=9`).
- **Contract Spine:** 14 typed Python source files in `packages/core/src/nuklain/` (`identity.py`, `config.py`, `model/`, `registry/spec.py`, `storage/protocols.py`, skeleton `cli/app.py` and `daemon/server.py`) plus auto-generated `packages/ui/src/generated/schemas.ts`.
- **Verified Baseline Gates:**
  - `pytest tests/unit/test_wave0_spine.py`: **5/5 passing**
  - `mypy --strict packages/core/src/nuklain`: **14/14 source files clean**
  - `ruff check`, `scripts/md_to_html.py --check`, and `scripts/check_attribution_and_docs.py` (attribution + zero-leak): **passing**

---

## Wave 1 — Core Engine, Multi-Format I/O, CLI, MCP, Fred & Daemon (`COMPLETED` · `[Wave 1 Verified]`)

Wave 1 executed across disjoint worker ownership pods and passed full integrated Bio-QA verification (`#21`, details in [Wave 1 Completion & Verification Record](../waves/wave_1.md)):

### 1. `@core-storage` — History DAG, Pluggable Storage & `.nkl` Serializer (`VERIFIED` · `#13`)

- [x] `packages/core/src/nuklain/history/` (`__init__.py`, `dag.py`): immutable forward/reverse delta engine (`apply_patch_fwd`, `apply_patch_rev`, `record_operation`, `checkout_state` < 1 ms across 50 ops on 10 kb plasmid, `diff_states`, `diff_ops`) covering `ins`, `del`, `rep`, `rot`, `feat_add`, `feat_del`.
- [x] `packages/core/src/nuklain/io/nkl_json.py`: Record-Compact Deterministic JSON (`dumps_nkl`, `loads_nkl`, `save_nkl`, `load_nkl`) with `.nkl`/`.nkl.gz` (`mtime=0`), 80-col `current.seq` chunks, omitted defaults/`None`, and deterministic single-line sorted records.
- [x] `packages/core/src/nuklain/storage/`: `InlineHistoryStore`, `SQLiteHistoryStore` (WAL + SHA-256 ancestor deduplication), `HybridHistoryStore` (with `embed_full_history`), `JsonlLogStore` (size rotation + backup count), `SQLiteLogStore` (WAL + `query`, `get_run`, `stats_by_tool` p50/p95, `prune` + vacuum), and `factory.py` reading `configs/storage.toml` & `configs/logging.toml` (`storage/protocols.py` untouched).
- [x] Tests & Audit (`#13`): `tests/unit/test_history_and_storage.py` (7 unit) & `tests/property/test_circular_and_dag.py` (3 Hypothesis property) + 5 Wave 0 tests = **15 passed, 0 skipped**; `ruff check`, `mypy --strict` (`10` source files), and `check_attribution_and_docs.py` (`119` files) **PASSED**.

### 2. `@format-io` — Multi-Format Sequence I/O, `convert`/`seq_edit` & Anonymous `Examples/` Suite (`VERIFIED` · `#16`)

- [x] `packages/core/src/nuklain/io/` (`__init__.py`, `dispatch.py`, `fasta.py`, `genbank.py`, `embl.py`, `gff3.py`, `opencloning.py`, `snapgene_io.py`): lossless `load_sequence` / `save_sequence` across `.nkl`/`.nkl.gz` (via `nuklain.io.nkl_json`), SnapGene `.dna`/`.rna`/`.prot` (`sgffp`), GenBank/EMBL (origin-spanning `join(complement(...))`), FASTA/multi-FASTA, GFF3, OpenCloning `.oc.json`, and TSV/CSV export (`io/nkl_json.py` untouched).
- [x] Built-in 5-file tools: `packages/core/src/nuklain/tools/convert/` (`cli_name = "convert"`) and `packages/core/src/nuklain/tools/seq_edit/` (`cli_name = "edit"`), each with `manifest.toml`, 4-section `README.md` + `README.html`, `schema.py`, `tool.py` (`SPEC`), and unit tests.
- [x] `tests/fixtures/` (`6` synthetic public fixtures) & `tests/unit/test_examples_anonymous.py` (confidentiality-audited: numeric indices only, cleans temp files, logs/stores zero filenames/metadata).
- [x] Audit (`#16`, `32` owned files): `ruff check` & `mypy --strict` (`20` source files) **PASSED**; `pytest` **12 passed, 0 skipped** (`6` convert, `5` seq_edit incl. Hypothesis, `1` anonymous `Examples/` round-trip); `md_to_html.py --check` (`2/2`) & `check_attribution_and_docs.py` (`124` files) **PASSED**.

### 3. `@surface-fred` — Registry, ExecutionRecorder, CLI, MCP, Fred Agent & Daemon (`VERIFIED` · `#18`, `#19`)

- [x] `packages/core/src/nuklain/registry/` (`loader.py`, `recorder.py`, `__init__.py`): dynamic 5-file tool/plugin auto-discovery, `ToolRegistry`, and `run_tool` with 4-layer `ConfigResolver` precedence, `redact_secrets`, and deterministic `replay_spec` (`registry/spec.py` untouched; wired to `storage.factory.create_log_store`).
- [x] Built-in 5-file `logs` tool (`packages/core/src/nuklain/tools/logs/` — `tail`, `stats`, `show`, `replay`) and reference plugin `plugins/example_gc_window/` (deterministic sliding circular/linear GC fraction; `tools/__init__.py` untouched).
- [x] `packages/core/src/nuklain/cli/` (`app.py`, `auto_typer.py`, `commands_core.py`): dynamic Typer commands + `about`, `inspect`, `history`, `logs`, `docs`, `plugin`, `fred`, `mcp`, `ui`, `daemon` (preserving `--version` & attribution epilog; `NO_STANDALONE_FRED_OK` — `nkl`, `nuklain`, `nuklain-daemon` only).
- [x] `packages/core/src/nuklain/mcp/server.py`: `create_mcp_server(registry)` using `mcp.server.mcpserver.MCPServer`, registering all `ActionSpec` tools, `nuklain://docs/<tool_id>` resources, and `logs_query`/`logs_stats`/`logs_replay`.
- [x] `packages/core/src/nuklain/agent/fred.py` & `packages/core/src/nuklain/daemon/server.py`: OpenAI-compatible `FredAgent` (`configs/llm_profiles.toml`, `configs/prompts/fred_system.md`, keyring/env API keys, typed async step events, `checkpoint`/`revert` DAG undo) and FastAPI localhost daemon with ephemeral bearer token (`/api/health`, `/api/tools`, `/ws/fred`).
- [x] Tests & Smoke Checks (`#18`, `#19`): `15 passed, 0 skipped` across `test_logs.py`, `test_example_gc_window.py`, `test_surfaces_and_fred.py`, and `test_five_path_determinism.py`; `nkl docs logs --json`, `nkl example-gc-window --help`, `nkl plugin list --all --json` (`4` tools), and `nkl plugin check --json` (`ok: true`) passed.

### 4. `@verifier` — Independent Read-Only Bio-QA Audit (`VERIFIED` · `#21`)

- [x] Audited `@core-storage` isolation (`12` owned files) and gates (`#13`: `15 passed`).
- [x] Audited `@format-io` isolation (`32` owned files), confidentiality, and gates (`#16`: `12 passed`).
- [x] Audited `@surface-fred` ownership, 5-file contracts, `NO_STANDALONE_FRED_OK` (`13` CLI commands in `nkl --help`), and cross-module integration (`storage.factory`, `history.dag`, `io.dispatch`, `io.nkl_json`) (`#19`, `#21`).
- [x] Post-`#20` `[Wave 1 Verified]` gates (`#21`): `ruff check packages scripts tests plugins` **PASSED**; `mypy --strict packages/core/src/nuklain` (`54` source files) & `+ plugins` (`60` source files) **PASSED**; `pytest -v` **42 passed, 0 failed, 0 skipped in 4.71s** (1 Hypothesis warning); `md_to_html.py --check` (`13` files) & `check_attribution_and_docs.py` (`124` files) **PASSED**.

---

## Wave 2 — Remaining Built-In Tools, Campaign Engine & Headless Figures (`COMPLETED` · `[Wave 2 Verified]`)

Wave 2 completed across 8 audited worker pods (`@renderer`, `@primers-pcr`, `@prot-translate`, `@cut-join`, `@motif-fetch`, `@motif-qa`, `@assembly-pod`, `@campaign-pod`) and passed full integrated Bio-QA verification (`#80`, details in [Wave 2 Completion & Verification Record](../waves/wave_2.md)):

- [x] **All 13 Wave 2 Built-In 5-File Tools** (`packages/core/src/nuklain/tools/` — `16` total built-in tools + `example_gc_window` = `17` registry entries, `20` MCP tools):
  - [x] `translate` (`nkl translate` — 1/3/6-frame, annotated CDS, circular origin-wrapping ORF scan, all 27 official assigned NCBI genetic codes 1–33)
  - [x] `protein_props` (`nkl protein` — ExPASy average/monoisotopic MW, Bjellqvist pI, Pace `A280` reduced/cystine, GRAVY, aliphaticity, instability, protease cuts)
  - [x] `digest` (`nkl digest` — REBASE `+1`/`-1` IUPAC cut & Dam/Dcm/CpG/DpnI methylation filtering, terminal overhang metadata, Helling/Southern virtual agarose gel prediction)
  - [x] `primer_design` (`nkl primers` — `pair`/`overhang`/`sdm` modes, SantaLucia 1998 / Owczarzy 2004–2008 `Tm`, `primer3` hairpins/dimers/3′-stability QC)
  - [x] `pcr` (`nkl pcr` — 3′-anchored linear & circular origin-wrapping PCR, feature inheritance, off-target scan, DAG provenance)
  - [x] `ligation` (`nkl ligate` — sticky-end, blunt, 5′-phosphate, Klenow fill, directional ring closure, multi-parent DAG provenance)
  - [x] `gibson` (`nkl gibson` — terminal k-mer overlap graph solver, optional tail primer design, reading-frame check, multi-parent DAG provenance)
  - [x] `golden_gate` (`nkl golden-gate` — Type IIS `BsaI`/`BsmBI`/`BbsI`/`SapI`/`PaqCI` scar-free ring closure, silent CDS domestication, offline Potapov/Pryor fidelity & MoClo/YTK syntax check)
  - [x] `crispr_design` (`nkl crispr` — circular/linear PAM scan, Doench-inspired scorer, 0–3 bp mismatch indexer, `BbsI`/`BsaI`/`BsmBI`/`SapI` oligos, circular `hdr_arm_bp` homology arms)
  - [x] `annotate` (`nkl annotate` — fast k-mer seed index, banded extension & 6-frame translated interval matcher across TOML/FASTA libraries)
  - [x] `connectors` (`nkl fetch` & `nkl blast` — offline-fixture & mock-transport `httpx` clients for NCBI, UniProt, RCSB PDB, AlphaFold DB & BLAST with SHA-256 cache & `Structure3DRef`)
  - [x] `render_figure` (`nkl render` — headless deterministic `svg`/`png`/`jpg`/`pdf` (`invariant=1`) export across `circular`, `linear`, `sequence`, and `gel` views)
  - [x] `campaign_run` (`nkl campaign run` — 5-file wrapper for `.nklplan.toml` multi-construct batch cloning campaigns)
- [x] **Declarative Scientific Configs (`configs/`):** `enzymes/` (`rebase_commercial.toml`, `lab_freezer_sample.toml`), `features/` (`plasmid_core.toml`, `crispr_elements.toml`), `cloning_standards/` (`polymerases.toml`, `moclo_ytk.toml`), `figure_presets/` (`publication_light.toml`, `snapgene_classic.toml`, `compact_qc.toml`, `gel_default.toml`), `connectors/endpoints.toml`.
- [x] **High-Throughput Campaign Engine (`packages/core/src/nuklain/pipeline/` + `cli/commands_core.py`):** `.nklplan.toml` Pydantic validator (`CampaignPlan`), deterministic `ProcessPoolExecutor` index-sorted execution (`run_campaign`), `.nkl`/`.dna`/`.gb` outputs, `primers_order.tsv`, `campaign_qc.tsv`, `campaign_manifest.json`, and `campaign_report.{md,html}` (`nkl campaign run`, `nkl blast`).
- [x] **Headless Renderer (`packages/core/src/nuklain/render/`):** JSON `FigureSceneGraph`, `PlacedLabel`, `LayoutDiagnostics`, angular/swimlane collision-free label placer (`layout_diagnostics.collisions == 0`), virtual gel renderer, and deterministic exporters.
- [x] **Wave 2 Exit Gate (`#80`):** `pytest -v -W error` **208 passed in 61.44s** (`0` failed, `0` skipped, `0` warnings); `ruff check` clean; `mypy --strict` clean (`141` source files); `nkl plugin check --json` `ok: true` (`17` entries); `20` MCP tools; Gate 2 gold checks, Gate 3 5-path parity, Gate 4 250-clone `workers=1` vs `workers=8` SHA-256 determinism (`.nkl` & `.dna`), and Gate 7 `collisions == 0` across all 4 presets x 4 views **PASSED**.

---

## Wave 3 — Fast Tauri v2 + Browser Workbench UI, Fred Prompt Dock, Mol\* / 3D Sync & v1.0 Release (`COMPLETED` · `[Wave 3 Verified]`)

Wave 3 executed across 4 audited implementation pods (`@daemon-bridge`, `@ui-workbench`, `@desktop-bundle`, `@e2e-suite`) and passed full integrated QA verification (`#98`, details in [Wave 3 Completion & Verification Record](../waves/wave_3.md)):

- [x] **Daemon/UI IPC Bridge & TS Schema Codegen (`@daemon-bridge` · `#85`):** Extended `scripts/generate_ts_schemas.py` -> `packages/ui/src/generated/schemas.ts` (zero post-codegen drift), added `daemon/ui_assets.py`, workspace/sequence/history/Fred REST+WS routes + static bundle hosting in `daemon/server.py`, `nkl ui` wiring, and 7 unit tests (`tests/unit/test_daemon_ui_bridge.py`).
- [x] **Offline TypeScript Workbench UI & Chrome (`packages/ui/` · `@ui-workbench` · `#91`):** Framework-free strict TypeScript ESM workbench (`DaemonClient`, `FredWsController`, `WorkbenchStore` with 9 Dockview-compatible split panes) built with zero external runtime dependencies via `packages/ui/scripts/build_dist.ts` into `packages/ui/dist/` (`13 JS modules checked`; `package.json`/`tsconfig.json`/`vite.config.ts` included).
- [x] **60–120 FPS Viewers & Bidirectional 1D `<->` 3D Sync (`packages/ui/src/viewers/` · `#91`):** Canvas/SVG Circular Map (`start > end` origin wrap split & drag), viewport-culled Linear Map, row-virtualized Sequence & NCBI Table 1 1/3/6-frame Translation editor + inline `seq_edit`, Helling-Southern Virtual Gel, interactive History DAG, and `molstar_viewer.ts` (`dnaPosToResidue`/`residueToDnaCodon` + `window.molstar` & Canvas 3D fallback; `8/8` Node tests passed).
- [x] **Dockable Fred Prompt Window (`packages/ui/src/components/fred/fred_dock.ts` · `#91`):** Live WebSocket reasoning & collapsible tool step cards (`duration_ms`), mid-run **Stop** button, destructive-write confirmation guard, and one-click **Revert** to pre-prompt state via the History DAG.
- [x] **Tauri v2 Native Shell, Bundling & GitHub v1.0 Prep (`packages/desktop/`, `.github/` · `@desktop-bundle` · `#90`):** Rust sidecar manager (`127.0.0.1:0` + 32B CSPRNG Bearer token + `/api/health` poll + deterministic child cleanup) targeting Windows 11 `.msi`/`.exe` & Linux `.AppImage`/`.deb`, `build_sidecar.py` & `bundle_desktop.py` (`--check` `ok`), `CITATION.cff`, `CONTRIBUTING.{md,html}`, `.github/ISSUE_TEMPLATE/`, `.github/PULL_REQUEST_TEMPLATE.{md,html}`, `.github/workflows/{ci,release,docs}.yml`, and `pixi.toml` tasks (`build-ui`, `build-desktop`, `ui`; `4` unit tests passed).
- [x] **Wave 3 Exit Gate (`@e2e-suite` `#94` & `@verifier` `#98`):** Live `uvicorn` HTTP+WS + Node v22 E2E test (`tests/e2e/test_ui_and_fred_e2e.py`) and `@playwright/test` spec (`tests/e2e/playwright/ui.spec.ts`), Gate 7 50,000 bp 100-frame benchmark (`meanMs=1.665`, `p95Ms=2.573`, `maxMs=3.780` `< 8.0 ms/frame`), `mypy --strict` **`148` files clean**, `ruff check` clean, and full suite **`220 passed in 69.44s`** (`0` failed, `0` skipped, `0` warnings).

---

## Wave 4 — UI Overhaul, Extensible Wizards & Autonomous Fred (`COMPLETED` · `[Wave 4 Verified]`)

Wave 4 executed across parallel backend/UI/verification subagent phases (`1A`–`1C`, Phase 2 Spine, `3A`–`3D`, `4A`–`4B`) per [Wave 4 UI & Wizards Plan](ui_plan.md) (full details in [Wave 4 Completion & Verification Record](../waves/wave_4_ui.md)):

- [x] **Plain-Text UI Config, `ChangeJournal` & `bwrap` Sandbox (`1A`):** Externalized all UI defaults, palettes, and keybindings to `configs/ui_settings.toml`, `configs/ui_palettes.toml`, and `configs/ui_keybindings.toml` via `nuklain.ui_config`, added atomic reversible `ChangeJournal` transactions across files, TOML configs, constructs, and wizard runs (`nuklain.journal`), and wrapped workspace subprocess execution in `configs/sandbox.toml` / `nuklain.sandbox` (`bwrap`).
- [x] **Extensible TOML Wizard Engine & 8 Dedicated Wizards (`1B`):** Implemented `nuklain.wizards` (`registry.py`, `schema.py`, `engine.py`, `handlers.py`) + **8 directory-based wizards** under `configs/wizards/` (`pcr_primer`, `restriction_ligation`, `gibson_hifi`, `golden_gate_moclo`, `mutagenesis_3d`, `crispr_hdr`, `sequence_verification`, `high_throughput_campaign`), verified independently per wizard (`8/8` `nkl wizard check` + custom zero-code TOML wizard extensibility test).
- [x] **Autonomous Fred, `ConstructResolver` & 3 New 5-File Tools (`1C` + Phase 2 Spine):** Added `ConstructResolver`, 3 new 5-file built-in tools (`ui_control`, `wizard_run`, `workspace_ops` -> **19** built-in tools + `example_gc_window` = **20** `ActionSpec` entries, **23** MCP tools + **22** resources + `nuklain://wizards/{wizard_id}`), default `autonomous_tracked` policy + separated thinking traces + step-limit synthesis in `FredAgent`, Daemon HTTP/WS endpoints, and CLI commands (`nkl fred --once`/`--undo-last`, `nkl wizard`, `nkl journal`).
- [x] **Workbench UI Overhaul (`packages/ui/` · `3A`–`3D`):** Built desktop Menu Bar, `Ctrl+K` Command Palette, Explorer sidebar, multi-format binary/text file upload & drag-drop + safe Save-As, SnapGene-style Layer Strip, rotation-fixed Circular/Linear primers with 5' overhang tails & 2-click PCR bar, CDS-phase Sequence Editor + IUPAC search + context menus, auto-hiding/closable Mol\* 3D pane, Multi-Lane Virtual Gel, History DAG node diff, 4-step Wizard Gallery/Host modal, 96/384-well Plate QC Heatmap, and chronological resizable Fred Dock (`Right`/`Bottom`/`Wide`, collapsible `<details>` Reasoning, GFM Markdown tables, clickable coordinate chips, Journal Undo drawer).
- [x] **Biologist Workflows (`B1`–`B10`) & Live `Qwen/Qwen3.6-35B-A3B-FP8` Verification (`4A`–`4B`):** Passed **19/19** automated Node UI tests (50,000 bp `meanMs=1.763, p95Ms=2.389, maxMs=3.385`), **10/10** `B1`–`B10` E2E tests (`test_biologist_workflows_b1_b10.py`), live `nkl fred --once` + `--undo-last` CLI run against `http://127.0.0.1:8000/v1`, and live `127.0.0.1:8766` browser workbench inspection.

---

## Wave 5 — UI Polish, TOML Controls, Pedigree & Protocol Export, Whole-Genome Scaling & Agentic MCP (`COMPLETED` · `[Wave 5 Verified]`)

Full implementation and test record in [Wave 5 Completion Record](../waves/wave_5.md) and [Agentic & MCP Integration Guide](../agentic_mcp_guide.md):

- [x] **Live Plain-Text UI Controls & Compact Workbench (`ui_settings.toml` / `ui_palettes.toml` / `ui_keybindings.toml`):** Added 7-tab `settings_modal.ts` with live TOML/JSON preview and `PATCH /api/ui/settings` / `POST /api/ui/settings/reset` WebSocket sync (`ui_settings_updated`), compact `44 px` rail / `24 px` toolbar strips / collapsible flyout & Fred dock, `9` context-menu targets (`context_menu.ts`), hidden-by-default complement strand (`Alt+C`), hover-paused auto-dismissing toast queue, and 2-click restriction enzyme digest (`arm_digest`).
- [x] **Cloning Pedigree Subway, Provenance & Wet-Lab Protocol Export:** Added multi-parent `AncestorRef` / `HistoryNode` subway visualization + provenance coloring (`compute_ancestor_provenance_spans`, `computeHistoryNodeDiff`, `POST /api/history/pedigree`) and deterministic Markdown/HTML/JSON bench protocol export with reaction mixes, primers, and colony PCR checks (`history/protocol.py`, `POST /api/history/protocol`, `--pedigree`/`--protocol`).
- [x] **Whole-Genome Pilot-to-Scale ORF Library (`genome_orf_library`) & Expanded Wizard Roster:** Expanded registry to **12** wizards and **21** tool plugins (`seq_inspect` + **24** MCP tools / **25** direct resources), adding Stage A `--pilot` single-ORF frame/Primer3 QC and Stage B `--scale` library assembly across `1,000+` CDSs with `96`/`384`-well `plate_heatmap` and atomic `ChangeJournal` rollback.
- [x] **Live `--attach-ui` MCP Bridge, Declarative `.md` Agents & Hardening:** Added `nkl mcp --attach-ui` daemon discovery & construct resolution by ID/name/`"active"`, **6** declarative `.md` agents (`fred-local`, `fred-cloud`, `agy-flash`, `agy-pro`, `opencode-local`, `opencode-scicore`) with `bwrap` subfolder isolation (`nkl agent`, `POST /api/agents/select`), out-of-band `POST /api/fred/stop`, SHA-256 delta `construct_hashes` sync (`POST /api/constructs/sync` + WS `sync_state`), `.nuklain/blobs/` (`32,768` B) offloading, and `.nuklain/crashes.jsonl` telemetry.
- [x] **Automated Visual Audit & E2E Workflows (`B11`–`B15`):** Verified `scripts/ui_visual_cycle.py` / `nkl ui audit` (`3/3` viewports: `1024x768`, `1280x720`, `1920x1080`, `0` clipped/offscreen/overlapping/zero-sized panes, live `#e11d48` CDS & complement sync, collapse expansion, and toast expiry), **19/19** TypeScript UI tests (`50,000 bp meanMs=2.166, p95Ms=3.196, maxMs=10.297`), and **25/25** Wave 5 wizard/unit/`B11`–`B15` E2E tests (`5/5` `test_wave5_workflows_b11_b15.py`).

---

## Wave 6 — Smart Wet-Lab Cloning, Multi-Stage Entry Vectors, Sanger/Alignment, Bio-Connectors, Fred Skills & UI Polish (`COMPLETED` · `[Wave 6 Verified]`)

Full implementation and verification record in [Wave 6 Completion Record](../waves/wave_6.md), [Multi-Stage Cloning Guide](../multistage_cloning_guide.md), and [Wave 6 Architecture & Implementation Plan](wave6_plan.md):

- [x] **Phase 6.0 — REBASE `enzyme_info`, Linkers/Tags, Bundled Vectors & Extended Schemas:** Merged `Bio.Restriction.CommOnly` (**623** commercial enzymes) with curated flank/buffer/compatibility TOML metadata in `enzyme_info` (`nkl enzyme-info`) + `GET /api/enzymes` (`all=623`, `common=62`, `unique=623`, `six_cutters=322`, `type_iis=108`); added `configs/features/linkers_tags.toml` and **36** standard offline plasmids under `configs/vectors/`; extended `LLMProfile`, `WorkspaceContext`, and `pcr/schema.py` + regenerated `packages/ui/src/generated/schemas.ts`.
- [x] **Phase 6.1 — PCR `Tm`/`Ta` Physics, Primer v2, `soe_pcr`, Multi-Frag `gibson` & End Hacks:** Upgraded `polymerases.toml` + `pcr` (`recommended_ta_c`, DMSO `-0.6 °C / %`, cycling table, 5'-OH / 3'-A `HistoryNode.params`); added `min_5prime_flank_bp` warnings in `digest`, auto 5' clamps + off-target screen + `end_stability_dg` + 3' snapback + `primer3_core` + `check_pool` in `primer_design` v2; built `soe_pcr` (2–8 fragments + `soe_pcr` wizard); upgraded `gibson` (`2–8` part UI wizard + 50 °C ssDNA hairpin + >=16 bp repeat screen); implemented `seq_edit(operation="silent_site")` CDS domestication/watermarks & vendor Oligo `.tsv`/`.csv` export (`10/10` `test_wave6_enzymes_pcr_primers.py`).
- [x] **Phase 6.2 — Multi-Stage Entry-Vector Intelligence & Quantitative Bench Protocols:** Implemented `cloning_strategy` (`nkl strategy`), `configs/wizards/multistage_entry_vector/` 4-step wizard (`14/14` `nkl wizard check`), and `docs/multistage_cloning_guide.{md,html}`; added `digest(action="suggest_diagnostic")` (`Uncut`, `Parental (-)`, `Wrong-Orientation (-)`, `Positive (+)` control lanes); upgraded `history/protocol.py` with numeric `Ta °C`, enzyme `opt_temp_c`, `DpnI`, `pmol -> ng -> µL` pipetting tables, all excised bands, gel %/ladder, and 5 wet-lab controls (`7/7` `test_wave6_multistage_cloning.py`, `32/32` `tests/wizards/`).
- [x] **Phase 6.3 — Alignment (`align`), Classic Sanger `.ab1`, Nanopore QC & Combined Connectors:** Built `io/abif.py` (`FWO_1` 4-channel trace mapping, Mott trim, >=25% double-peak alerts) and registered `.ab1`/`.abi`/`.scf`/`.fastq` across `io/dispatch.py` & `/api/sequences/open`; built `align` (`pairwise`, `msa`, `verify_plasmid` for Sanger contigs + rotated Nanopore `.fastq`, `4/4` `test_wave6_align_sanger_nanopore.py`); upgraded `connectors` (`vector_library`, `addgene`, `ncbi` `esearch`/locus `efetch`, `ensembl` REST, and `<1 s` offline `local_blast`, `5/5` `test_wave6_connectors.py`).
- [x] **Phase 6.4 — Fred Skills, Calibrated Guards, Qwen Profiles & `opencode`/`agy` Fixes:** Added **8** progressive-disclosure `configs/skills/*/SKILL.{md,html}` playbooks + `load_skill` + lean `fred_system.md`; calibrated sliding-window `ReasoningLoopGuard` across `<think>`, prose, and `synthesis` + `ToolCycleGuard` + `chunk_stall_timeout_s`; added Qwen3.6/3.8 sampling presets in `configs/llm_profiles.toml`; upgraded `/mcp` Streamable HTTP (`Mcp-Session-Id` + `GET` SSE/JSON + `DELETE`), `OPENCODE_CONFIG_CONTENT` named-agent `permission`/`tools`, `--format json`/`stream-json` parsers, `nkl-agy-bwrap.sh` `~/.gemini/config/mcp_config.json` + D-Bus/OAuth/`GEMINI_API_KEY`, `nkl agent doctor` (`6/6` agents), and UI Setup modal (`8/8` `test_wave6_fred_guards_skills_agents.py`).
- [x] **Phase 6.5 — Workbench UI Contrast, Selection Gestures, 10 bp Wrap, Enzyme Track & Chromatogram Viewer:** Enforced WCAG >=4.5:1 `pickContrastingTextColor` + normalized `#ffffff`/`#ffff00` SnapGene fills/borders, curved arc labels & `leader` callouts, non-overlapping Linear enzyme pills, pointer-capture sequence drag, Feature->Feature & Primer->Primer & universal `Shift+Click` (`Alt+Drag` rotation), Live Selection Mini-HUD, Fred Selection Chip, `Map -> Sequence` auto-scroll, `"Auto Fit (10 bp)"` `ResizeObserver`, interactive `[site_start, site_end)` enzyme track, PCR `Ta`/`DMSO` bar, `TraceAlignmentViewer`, and `context_menu.ts` fixes (**41** TS files typechecked, **35** ESM JS modules built, **31/31** Node UI tests passed).
- [x] **Phase 6.6 — Verification Suite, WCAG Visual Audit, `B16`–`B22` E2E & Docs Sync:** Passed `nkl ui audit` WCAG >=4.5:1 SnapGene contrast check (`whiteOnWhiteCount: 0`, `minContrastRatio: 4.54` across 3 viewports), **7/7** `B16`–`B22` E2E workflows (`tests/e2e/test_wave6_workflows_b16_b22.py`), `md_to_html.py --check`, `check_attribution_and_docs.py`, `ruff`, `mypy --strict` (**199** source files), `nkl plugin check` (**25/25** tools, **28** MCP tools), `nkl wizard check` (**14/14**), and full `pytest -q` (**380 passed, 0 failed, 0 skipped**).

---

## Wave 7 — Agentic Ergonomics, Thinking Modes, SnapGene Enzyme UX, Resilient Port Binding & Annotation Inheritance (`COMPLETED` · `[Wave 7 Verified]`)

Full implementation and live 12-task cross-model empirical benchmark recorded in [Wave 7 Completion Record](../waves/wave_7.md), [Wave 7 Plan](wave7_plan.md), and [docs/waves/wave7_bench_results.json](../waves/wave7_bench_results.json):

- [x] **Track A (`W7-A1`–`W7-A9`): Unified `<36 KB` Schemas, Strict Validation & Thinking Modes:** Slimmed `FredAgent` (**23,339 chars**) and `/mcp` (**21,412 bytes**, `-89.4%`) to a unified handle-only ergonomic contract; enabled strict unknown-key rejection with `Valid input fields:` hints & `.nuklain/execution.jsonl` audit trails + `ChangeJournal` pre-overwrite backups; added safe alias normalizer, workspace/vector auto-load, ephemeral `product_id` handle pooling, additive record merges (preventing stale/slice/background tab overwrites), recalibrated `ReasoningLoopGuard`, `off|fast|auto|deep` thinking modes (`configs/llm_profiles.toml`, `fred.py`, `NUKLAIN_THINKING_MODE`, HTTP-400 strip fallback), `581`-word `fred_system.md` + Golden Tool Recipes, and `scripts/bench_fred_tasks.py` (`nkl fred-bench`).
- [x] **Track B (`W7-Q1`–`W7-Q5`): Dynamic Ports, Curated Enzyme `.txt` Sets, `ch`-Grid Enzyme UX & Full Inheritance:** Added `daemon/net.py` dynamic port binding (`8765..8796` + OS `0`) with `/api/health` workspace checks; curated **47-enzyme** `standard_cloning.txt` default + 4 specialty `.txt` sets & custom `.txt` upload (`GET/POST /api/enzymes/sets`); upgraded `SequenceEditorViewer` (`ch`-aligned badges above `5'` DNA, `dam+`/`dam-` `ᴹ` badges, local dual-strand `5'/3'` cleavage preview); separated `Click` single vs `Ctrl/Cmd+Click` `1..N` multi-enzyme digest + multi-fragment saver; unified `model/inheritance.py` (`partial`, CDS `codon_start`, internal primers, `Structure3DRef` `residue_offset`, 5'-tail RE sites) across `pcr`, `slice`, `digest`, `soe_pcr`, `golden_gate`, and Virtual Gel band extraction.
- [x] **Bonus QoL (`W7-B1`–`W7-B5`) & Footer Attribution:** Added bundled circular `pBAD24`, `pBAD18`, `pBAD33`, and `pETDuet_1` (**40** total vectors); duplicate construct tab disambiguation; dual `1-based / 0-based` Selection HUD + `Copy 5'→3'`, `Copy RevComp`, `Design Primers`; `Off | Fast | Auto | Deep` Fred header toggle + live elapsed timer + clickable `.nkl-fred-file-pills`; enforced **footer-only** attribution across `.md`, `.html`, and exported protocols.
- [x] **Cross-Model Empirical Benchmark (`B1`–`B12`):** `local:off` **10/12 (`8.76s`)**, `local:fast` **10/12 (`8.14s`)**, `local:auto` **11/12 (`12.39s`)**, `local:deep` **11/12 (`23.60s`)**, `scicore:auto` **11/12 (`15.39s`)**, plus live `opencode-local:auto` (`2/2` on `B1,B3`) and `/mcp` CLI telemetry checks.

---

## Wave 8 — v0.2.0 Architecture Rethinking, New Cloning/QC Features & Portable Distribution (`COMPLETED`)

Full release notes are published in [CHANGELOG](../../CHANGELOG.md).

- [x] **R1 — Centralized Resource & Monolith Refactoring:** Added `nuklain.resources` (workspace > env > repo > `_data` resolution) and `nuklain.tools._common` (unified manifest + path helpers across 16 tools); decomposed `wizards/handlers.py` into `wizards/impl/*.py` and `daemon/server.py` into `daemon/routes/*.py` behind full compatibility facades; fixed `ruff` `I001`, `md_to_html.py` ignore dirs, `"0.1.0"` fallbacks, and `packages/ui/package.json` test coverage.
- [x] **R2 — New Domain Features:** Implemented `codon_optimize` (`nkl codon-optimize` + `configs/cloning_standards/codon_tables.toml` for 5 hosts with 100% AA invariance), `primer_design` `mode="sequencing"` (bidirectional/sense Sanger primer-walk with flanking junctions & coverage reporting), and `seq_inspect` `action="audit_construct"` + UI Construct QC Audit drawer with click-to-highlight coordinate sync.
- [x] **R3 — User-Friendly Installation & Standalone Bundles:** Built pure-stdlib PEP 427 wheel/sdist packaging (`scripts/build_package.py`), isolated folder installers (`install.sh`, `install.ps1`, `scripts/install_nuklain.py`), and relocatable standalone portable bundles (`scripts/build_standalone.py`), verified outside the repo root under `env -i`.
- [x] **R4 & R5 — Testing, Version Bump & Staging Refresh:** Bumped project version to `0.2.0`, updated `REPO_URL` (`https://github.com/BaslerLab/NuklAIn`), added `tests/unit/test_release_v020.py` + `scripts/refresh_github_staging.py`, scrubbed `~` paths, and verified both root and `github_repo_staging/`.

---

## 8-Gate CI Verification Scorecard (`plan.md` §9)

| Gate | Description | Target Wave(s) | Current Status |
| :---: | :--- | :--- | :--- |
| **1** | Circular-Origin Rotation Invariance (`Hypothesis`) | Wave 1–8 | `VERIFIED` |
| **2** | Biochemical & Thermodynamic Gold Suite (`Tm`, `ΔG`, MW, pI, REBASE, Potapov/Pryor, Codon Opt) | Wave 2, Wave 6–8 (`47`-enzyme default + `623` catalog, 5 codon hosts) | `VERIFIED` |
| **3** | 5-Path Determinism & Override Matrix (`CLI`, `--settings`, Override, `MCP`, Campaign) | Wave 1–8 | `VERIFIED` |
| **4** | Multi-Worker Batch Determinism (`campaign_250`, `--workers 1` vs `--workers 8` SHA-256) | Wave 2–8 | `VERIFIED` |
| **5** | Multi-Format & History Round-Trip (`.nkl`/`.dna`/INSDC/GFF3/OC/`.ab1`/`.scf`/`.fastq`) | Wave 1–8 | `VERIFIED` |
| **6** | Attribution (Footer-Only Docs), HTML Sync, Doctests & Zero-Leak Check | Wave 0–8 | `VERIFIED` |
| **7** | Visual Layout Collisions (`collisions == 0`), WCAG >=4.5:1 Contrast & `< 8 ms` UI Budget | Wave 2–8 (`render_figure`, UI/E2E, `nkl ui audit`) | `VERIFIED` (`collisions == 0`, `whiteOnWhiteCount: 0`, `minContrastRatio: 4.54`, 3-viewport `nkl ui audit` PASS, 50 kb UI `< 8.0 ms/frame`) |
| **8** | Fred Agent, Thinking Modes, Guards, Strict MCP/Tool Validation & Cross-Model Bench | Wave 1–8 (`36/36` UI tests, `425` pytest tests, `nkl fred-bench` `11/12` on `local:auto`, `deep`, & `scicore:auto`) | `VERIFIED` |

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
