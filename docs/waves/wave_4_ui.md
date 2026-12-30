# NuklAIn — Wave 4 Completion & Verification Record (UI Overhaul, Extensible Wizards & Autonomous Fred)

[Development Progress Dashboard](../dev_history/progress.md) · [Architecture & Swarm Plan](../dev_history/plan.md) · [Wave 4 UI & Wizards Plan](../dev_history/ui_plan.md) · [Wave 0 Record](wave_0.md) · [Wave 1 Record](wave_1.md) · [Wave 2 Record](wave_2.md) · [Wave 3 Record](wave_3.md) · [Wave 5 Record](wave_5.md) · [Agentic & MCP Guide](../agentic_mcp_guide.md) · [Repository README](../../README.md)

---

## Summary

- **Wave:** Wave 4 — Plain-Text UI Configuration, Atomic `ChangeJournal` & `bwrap` Sandbox, Extensible TOML Wizard Engine (`8` Wizards), Autonomous CLI/UI Fred Copilot, Workbench Overhaul (`T1`–`T24`), and Biologist E2E Verification (`B1`–`B10`)
- **Status:** `COMPLETED` (`[Wave 4 Verified]`)
- **Execution Architecture:**
  - **Phase 0:** Audited live MCP (`nkl mcp`), live `Qwen/Qwen3.6-35B-A3B-FP8` Fred chat, and live `nkl ui` workbench; authored visual plan [ui_plan.md](../dev_history/ui_plan.md) with embedded SVG mockups across **24 UI & Agent tasks (`T1`–`T24`)** and **10 end-to-end biologist workflows (`B1`–`B10`)**.
  - **Phase 1 (`1A`, `1B`, `1C`) & Phase 2 Spine:** Implemented plain-text UI TOML configs, `ChangeJournal`, `WorkspaceSandbox` (`bwrap`), `nuklain.wizards` engine + 8 wizard directories, `ConstructResolver`, 3 new 5-file tools (`ui_control`, `wizard_run`, `workspace_ops`), autonomous `FredAgent`, Daemon API routes, MCP resources/tools, CLI commands (`nkl wizard`, `nkl journal`, `nkl fred --once`/`--undo-last`), and TypeScript schema codegen (`packages/ui/src/generated/schemas.ts`).
  - **Phase 3 (`3.0`, `3A`, `3B`, `3C`, `3D`):** Upgraded `DaemonClient` + `WorkbenchStore` and rebuilt the offline strict TypeScript UI workbench (`35` TypeScript source files bundled to `31` ESM JS modules in `packages/ui/dist/`).
  - **Phase 4 (`4A`, `4B` & Live Verification):** Authored independent TS feature/wizard/QC suites (`19/19` passing), standalone pytest suites for all 8 wizards + zero-code custom TOML extensibility, and `B1`–`B10` E2E biologist workflows (`10/10` passing); verified live `Qwen/Qwen3.6-35B-A3B-FP8` CLI + `ChangeJournal` rollback and live `127.0.0.1:8766` browser workbench inspection.

---

## Track Deliverables (`T1`–`T24` across Tracks `A`–`G`)

### Track A — Plain-Text UI Config, Atomic `ChangeJournal` & `bwrap` Sandbox (`1A`)
- **Plain-Text UI Configuration (`configs/ui_settings.toml`, `configs/ui_palettes.toml`, `configs/ui_keybindings.toml`):**
  - Externalizes theme polarity, typography, canvas fonts, default layer/enzyme filters, pane split ratios, dock docking mode/width (`Right` | `Bottom` | `Wide`), `auto_hide_molstar_when_empty = true`, Fred confirmation policy (`autonomous_tracked`), feature/primer palettes, and keyboard shortcuts (`Ctrl+K`, `F1`, `Ctrl+O`, `Ctrl+Shift+S`).
  - Parsed and validated by `packages/core/src/nuklain/ui_config.py` with atomic TOML serialization, live hot-reload over `/api/ui/settings`, and single-click reset to defaults.
- **Atomic Workspace Time-Machine (`packages/core/src/nuklain/journal/`):**
  - Records committed transactions (`tx_<timestamp>_<id>`) spanning file writes/overwrites/deletions, TOML config mutations, open sequence record snapshots, and wizard executions (`record_wizard_run`).
  - Supports single-transaction or last-turn atomic revert via `POST /api/journal/{tx_id}/revert`, the UI **Journal Undo** drawer, `nkl journal undo`, and `nkl fred --undo-last`.
- **Kernel Namespace Sandbox (`configs/sandbox.toml`, `packages/core/src/nuklain/sandbox/`):**
  - Wraps workspace subprocess execution inside Bubblewrap (`bwrap`) with `--ro-bind` system/environment paths, writable `--bind` restricted to the active workspace, tmpfs masking of private directories, working directory/path-traversal checks, and transparent nested-namespace fallback telemetry when kernel user namespaces are restricted.

### Track B — Extensible TOML Wizard Engine & 8 Dedicated Wizards (`1B`)
- **Engine & Contract (`packages/core/src/nuklain/wizards/`):**
  - `registry.py`, `schema.py`, `engine.py`, and `handlers.py` load directory-based wizard packages (`wizard.toml` + `settings.toml` + `README.md` + `README.html`) across `configs/wizards/`, `plugins/wizards/`, and `.nuklain/wizards/`, exposing dry-run `preview()` (no disk/journal side effects) and journaled `run()`.
  - Verified that drop-in custom wizards defined purely via TOML + Markdown files execute end-to-end with zero Python or TypeScript edits (`tests/wizards/test_custom_toml_wizard_extensibility.py`).
- **8 Built-In Dedicated Cloning & Screening Wizards (`configs/wizards/*`):**
  1. `pcr_primer` — Thermodynamic primer design / 5' tailing / existing-pair PCR simulation & virtual gel QC.
  2. `restriction_ligation` — Dual-parent digest, fragment selection, sticky/blunt/Klenow compatibility check, ligation & screening gel.
  3. `gibson_hifi` — Multi-fragment homology overlap design/QC, tail primer synthesis & junction reading-frame validation.
  4. `golden_gate_moclo` — Type IIS (`BsaI`/`BsmBI`/`BbsI`/`BpiI`/`Esp3I`) scar-free ring closure, Potapov/Pryor fidelity scoring, MoClo syntax check & silent domestication hints.
  5. `mutagenesis_3d` — Overlapping or back-to-back SDM primer design (`codon_swap`, DNA edits, saturation scan) with 1D `<->` 3D Mol* coordinate mapping.
  6. `crispr_hdr` — SpCas9/Cas12a PAM & off-target ranking, Type IIS annealed oligo generation, asymmetric HDR donor templates with silent PAM-blocking mutations & genotyping PCR primers.
  7. `sequence_verification` — Circular origin-wrapping & reverse-complement alignment of `.ab1`/FASTA reads/contigs with SNP/indel calling and coverage gap reporting (`numpy.int64` coordinate conversion fixed in `handlers.py` so SNP variants serialize cleanly over JSON/HTTP).
  8. `high_throughput_campaign` — Combinatorial `vectors x inserts x edits` batched assembly, 96/384-well plate layout, interactive QC heatmap & cherry-pick/primer order TSV/CSV exports.

### Track C — Autonomous Fred, `ConstructResolver` & 3 New 5-File Tools (`1C` & Phase 2 Spine)
- **`ConstructResolver` (`packages/core/src/nuklain/daemon/construct_resolver.py`):** Translates open construct IDs, active construct defaults, workspace file paths, and inline `SequenceRecord` payloads across tools and wizards so Fred no longer hits missing-path errors on unsaved/in-memory constructs.
- **3 New Built-In 5-File Tools (`packages/core/src/nuklain/tools/`):**
  - `ui_control`: Controls open/close panes, split layouts, construct selection, base-range highlights, primer selection, wizard prefill/launch, help topics, track layers, and plain-text UI TOML settings across Fred, CLI, and MCP.
  - `wizard_run`: Lists, describes, previews, and executes any discovered TOML wizard with workspace/journal tracking.
  - `workspace_ops`: Sandboxed workspace file listing, reading, safe writing/deletion, confined shell execution (`bwrap`), and `ChangeJournal` history/revert.
- **Fred & CLI/MCP/Daemon Integration (`agent/fred.py`, `daemon/server.py`, `mcp/server.py`, `cli/commands_core.py`):**
  - Total registry now spans **20 `ActionSpec` tools** (`19` built-in tools + `example_gc_window`) and **23 MCP tools** + **22 MCP resources** (`nuklain://docs/*`, `nuklain://ui/settings`, `nuklain://wizards`) + template `nuklain://wizards/{wizard_id}`.
  - Defaults `FredAgent` to `autonomous_tracked` with isolated reasoning trace events, guaranteed final synthesis on max-step termination, live `ui_command` / `ui_settings_updated` / `journal_tx` WebSocket events, CLI one-shot `nkl fred "<prompt>" --once` / `--undo-last`, `nkl wizard {list,describe,check,run}`, and `nkl journal {list,undo}`.

### Tracks D–G — Overhauled Workbench UI (`packages/ui/src/`, `3A`–`3D`)
- **Shell, Menus & Safe File Management (`components/shell/`):** Desktop menu bar (`File`, `Edit`, `View`, `Cloning`, `Tools`, `Help`), `Ctrl+K` fuzzy Command Palette, interactive Explorer sidebar, multi-format text + base64 binary upload/drag-and-drop & New Sequence/Accession dialogs, safe Save-As guards preventing fixture overwrites, Settings TOML hot-reload modal, and offline searchable Help/Shortcuts modal.
- **Interactive Maps, Clickable Primers & CDS Sequence Editor (`viewers/`, `components/sequence/`):** SnapGene-style Layer Strip (`Features`, `Enzymes`, `Primers`, `ORFs`, `CRISPR` + enzyme cut filters), rotation-synchronized circular & linear primers with 5' overhang flaps and hit-testing, **2-Click PCR bar** launching live PCR amplicon child tabs, row-virtualized Sequence Editor with aligned `primer_spans`, `cds_only` AA track, IUPAC motif search, right-click context actions, and feature/primer annotation modal.
- **Closable 3D Viewer, Multi-Lane Gel, History Diff & Dedicated Wizard UI (`viewers/`, `components/wizards/`):** Auto-hiding and closable (`×`) Mol* 3D pane, multi-lane Helling/Southern virtual agarose gel, History DAG node diffing across sibling branches, searchable **Wizard Gallery**, 4-step **Wizard Host Modal** (Inputs -> Settings -> Preview QC -> Results/Commit), and interactive 96/384-well **Plate QC Heatmap** with CSV export.
- **Chronological Fred Dock & Undo Drawer (`components/fred/`):** Resizable `Right | Bottom | Wide` dock modes, chronological assistant/tool cards, collapsible `<details>` Reasoning trace, sanitized GFM Markdown tables (`markdown_render.ts`), clickable coordinate/residue chips synced to 1D/3D viewers, and **Journal Undo** drawer.

---

## Verification Summary (Unit, Wizard, UI, `B1`–`B10` & Live `Qwen3.6` Checks)

- **Contract & Build Gates:**
  - `nkl plugin check`: **20/20** tool/plugin 5-file contracts valid (`manifest.toml`, `README.{md,html}`, `schema.py`, `tool.py`, `tests/`).
  - `nkl wizard check`: **8/8** wizard directory contracts valid (`wizard.toml`, `settings.toml`, `README.{md,html}`).
  - `pnpm --dir packages/ui typecheck` & `build`: **35** strict offline TypeScript modules typechecked cleanly and compiled to **31** verified ESM JS modules in `packages/ui/dist/`.
- **Automated TypeScript UI Suite (`pnpm --dir packages/ui test`):**
  - **19 passed, 0 failed** across `ui_viewers_and_perf.test.ts`, `ui_features_menus_primers.test.ts`, and `ui_wizards_and_plate_qc.test.ts` (50,000 bp 100-frame layout benchmark `meanMs = 1.763`, `p95Ms = 2.389`, `maxMs = 3.385`, `< 8.0 ms/frame`).
- **Biologist Workflows E2E Suite (`tests/e2e/test_biologist_workflows_b1_b10.py`):**
  - **10/10 passing** (`B1`–`B10`) via real FastAPI daemon routes, codecs, wizard/tool engines, `ChangeJournal`, and OpenAI SSE mock `FredAgent` in isolated temporary workspaces with synthetic `nkl_syn_*` constructs.
- **Live `Qwen/Qwen3.6-35B-A3B-FP8` CLI + Browser Verification:**
  - **CLI (`nkl fred ... --once` + `--undo-last`):** Connected live to `http://127.0.0.1:8000/v1`, inspected synthetic `pSynReporter.nkl` and `syn_insert.fa`, executed `digest` and `pcr` (`732 bp` amplicon), wrote `live_summary.md` (`2,771` bytes), and cleanly reverted `tx_20261115013912_b5b8717b` via `nkl fred --undo-last`.
  - **Live Browser Workbench (`http://127.0.0.1:8766/`):** Verified top Desktop Menu Bar, Explorer file opening (`pSynReporter.nkl`), Layer Strip toggles, auto-hidden 3D Mol* pane, `Ctrl+K` Command Palette, `Help -> Documentation & Shortcuts`, clickable primers + 2-Click `Simulate PCR`, 4-step `pcr_primer` wizard (`Preview` + `Execute`), `Right/Bottom/Wide` dock modes, live streamed `Qwen/Qwen3.6-35B-A3B-FP8` `ui_control` highlight + collapsible Reasoning trace + rendered HTML table, and `Journal Undo` transaction listing.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
