# NuklAIn — Wave 3 Completion & Verification Record

[Development Progress Dashboard](../dev_history/progress.md) · [Architecture & Swarm Plan](../dev_history/plan.md) · [Wave 0 Record](wave_0.md) · [Wave 1 Record](wave_1.md) · [Wave 2 Record](wave_2.md) · [Wave 5 Record](wave_5.md) · [Agentic & MCP Guide](../agentic_mcp_guide.md) · [Repository README](../../README.md)

---

## Summary

- **Wave:** Wave 3 — Daemon/UI IPC Bridge, Offline TypeScript Workbench UI, Fred Prompt Dock, Mol\* / 3D Sync, Tauri v2 Desktop Wrapper, E2E Suite & v1.0 Release Prep
- **Status:** `COMPLETED` (`[Wave 3 Verified]` · `#98`)
- **Audited Worker Pods:**
  - **Stage 1 (`daemon-bridge`, `#85`):** Daemon/UI HTTP + WebSocket routes, static UI dist serving, and Pydantic-to-TypeScript schema codegen.
  - **Stage 2A (`ui-workbench`, `#91`):** Offline-first TypeScript workbench UI, 60–120 FPS Canvas/SVG viewers, bidirectional 1D `<->` 3D viewer, and live Fred prompt dock.
  - **Stage 2B (`desktop-bundle`, `#90`):** Tauri v2 native desktop shell, sidecar/bundle scripts, CI/release/docs GitHub workflows, templates, `CITATION.cff`, `CONTRIBUTING.md`, and Pixi tasks.
  - **Stage 3 (`e2e-suite`, `#94`):** Live localhost `uvicorn` HTTP+WS + Node v22 TypeScript E2E test suite and Playwright spec.
  - **Integrated QA (`@verifier`, `#98`):** Read-only 11-check verification across Python, TypeScript/Node, Tauri metadata, HTML docs, attribution, and confidentiality gates.

---

## Stage 1 — Daemon/UI IPC Bridge & TS Schema Codegen (`daemon-bridge` · `#85`)

- **`scripts/generate_ts_schemas.py` & `packages/ui/src/generated/schemas.ts`:**
  - Preserved `ATTRIBUTION`, `SEQUENCE_RECORD_SCHEMA`, and `EXECUTION_LOG_RECORD_SCHEMA`.
  - Added `WORKSPACE_CONTEXT_SCHEMA`, `FIGURE_SCENE_GRAPH_SCHEMA`, and `LLM_PROFILE_SCHEMA`, emitting typed TS interfaces (`FeatureTS`, `PrimerTS`, `Structure3DRefTS`, `HistoryPatchTS`, `HistoryNodeTS`, `AncestorRefTS`, `CurrentStateTS`, `SequenceRecordTS`, `OpenedConstructSummaryTS`, `WorkspaceContextTS`, `ScientificSourceTS`, `ToolManifestSummaryTS`, `LLMProfileSummaryTS`, `ThinkingDeltaEventTS`, `ToolCallStartedEventTS`, `ToolCallFinishedEventTS`, `AssistantDoneEventTS`, `FredStreamEventTS`, `FigureSceneGraphTS`, and geometry sub-interfaces). Verified direct Node `--experimental-strip-types` import.
- **`packages/core/src/nuklain/daemon/ui_assets.py`:**
  - Added `resolve_ui_dist_dir` (`NUKLAIN_UI_DIST` override or `packages/ui/dist`) and `ensure_ui_dist` (automated stale/missing rebuild via `node --no-warnings --experimental-strip-types packages/ui/scripts/build_dist.ts`).
- **`packages/core/src/nuklain/daemon/server.py` & `packages/core/src/nuklain/cli/commands_core.py`:**
  - Preserved `GET /api/health`, `GET /api/tools`, `POST /api/tools/{tool_id}`, and `WS /ws/fred` while adding `bootstrap_browser_token: bool = False`, shared `open_records` / `record_paths`, and lazy `_get_or_create_fred_agent()`.
  - Added Bearer-protected routes: `GET /api/workspace/files` (depth `<= 3`, skipping `Examples/` and caches), `POST /api/sequences/open` & `POST /api/sequences/save` (HTTP `403` on traversal or `Examples/`), `POST /api/sequences/demo` (synthetic 5,400 bp circular `nkl_syn_workbench` with 7 features including origin-spanning `syn_reg_origin`, 2 primers, `Structure3DRef`, 240 `residues_3d` C-alpha dicts, and 2 `HistoryNode`s), `POST /api/history/checkout`, `GET /api/fred/profiles` (redacted, zero secrets), `POST /api/fred/profile`, `POST /api/fred/checkpoint`, and `POST /api/fred/revert`.
  - Extended `/ws/fred` with `set_profile`, `revert`, and `auto_checkpoint` on `prompt`, and mounted `GET /` (injecting `window.__NUKLAIN_BOOTSTRAP__` with `Cache-Control: no-store` only for `bootstrap_browser_token=True` or valid `?token=`) and `GET /assets/{asset_path:path}`.
  - Updated `nkl ui` (`ui_cmd`) to invoke `ensure_ui_dist()`, enable loopback token bootstrap when local, open `http://{host}:{port}/` with `--browser`, and print sidecar connection info on `--no-server`.
  - Verified by `tests/unit/test_daemon_ui_bridge.py` (7 unit tests; `15 passed` combined with `test_surfaces_and_fred.py`).

---

## Stage 2A — Offline Workbench UI, 60–120 FPS Viewers & Fred Dock (`ui-workbench` · `#91`)

- **Build & Packaging (`packages/ui/`):**
  - Authored strict, zero-external-runtime-dependency TypeScript (`@nuklain/ui`, alongside `package.json`, `tsconfig.json`, `vite.config.ts`, `index.html`, and `README.{md,html}`), compiled via `packages/ui/scripts/build_dist.ts` using Node v22 `stripTypeScriptTypes` into `packages/ui/dist/{index.html,assets/app.js,assets/esm/**/*.js,assets/styles.css}` (`13` emitted JS modules checked cleanly with `node --check`).
- **Typed Transport & Workspace Store (`src/api/client.ts`, `src/state/store.ts`):**
  - Implemented `DaemonClient`, `FredWsController`, bootstrap/`?token=` resolution, and `WorkbenchStore` managing 9 Dockview-compatible panes (`Circular Map`, `Linear Map`, `Sequence & Translation`, `Enzymes`, `Primers`, `Virtual Gel`, `History DAG`, `3D Structure (Mol*)`, `Tools`), split workspace tabs, Fred streaming reducer, checkpoints/revert, and selection undo/redo.
- **High-FPS Viewers (`src/viewers/`):**
  - `circular_map.ts`: Canvas 2D polar arcs with origin-wraparound (`start > end`) splitting, radial lanes, restriction-cut/tick marks, hit-testing, and cross-origin drag selection.
  - `linear_map.ts`: Viewport-culled linear feature/primer tracks engineered for `< 8 ms/frame` 50 kb plasmid pan/zoom.
  - `sequence_editor.ts`: Virtualized chunk-slicing sequence track with reverse complement, NCBI Table 1 1/3/6-frame translation, and inline `seq_edit` operations (`insert`, `delete`, `replace`, `set_origin`, `flip`).
  - `gel_viewer.ts`: Helling-Southern semi-log mobility agarose gel SVG/Canvas viewer.
  - `history_dag.ts`: Branching cloning lineage DAG with instant `/api/history/checkout` restore.
  - `molstar_viewer.ts`: Exact bidirectional `dnaPosToResidue` and `residueToDnaCodon` across `+1`/`-1` strands and circular origin wraparound, binding `window.molstar` when available with a built-in interactive Canvas 3D C-alpha backbone/sphere fallback renderer.
- **Workbench Chrome & Fred Prompt Dock (`src/components/`, `src/styles/workbench.css`, `src/main.ts`):**
  - Implemented `tabs/dock_workspace.ts` (split workspace tabs, sequence picker, dynamic `ActionSpec` tool runner) and `fred/fred_dock.ts` (streaming reasoning, collapsible live tool step cards with `duration_ms`, mid-run **Stop** button, destructive-write confirmation guard, and one-click **Revert** via History DAG).
  - Verified by `packages/ui/tests/ui_viewers_and_perf.test.ts` (**8/8** Node tests passing).

---

## Stage 2B — Tauri v2 Desktop Shell, Governance & GitHub v1.0 Prep (`desktop-bundle` · `#90`)

- **Tauri v2 Native Wrapper (`packages/desktop/src-tauri/`):**
  - Configured `Cargo.toml`, `build.rs`, and `tauri.conf.json` (`productName = "NuklAIn"`, `identifier = "ch.unibas.biozentrum.basler.nuklain"`, `1400x900` window, installer targets `["msi", "nsis", "appimage", "deb"]`, `externalBin = ["binaries/nuklain-daemon"]`, minimal `capabilities/default.json` permissions).
  - Implemented `src/main.rs` and `src/lib.rs`: binds `127.0.0.1:0` ephemeral port, generates a 256-bit (32-byte) CSPRNG URL-safe Bearer token, spawns `nuklain-daemon`, polls `GET /api/health`, navigates WebView to `http://127.0.0.1:<port>/?token=<token>`, and cleanly terminates the child daemon on exit.
  - Generated deterministic RGBA PNG (`32x32`, `128x128`, `256x256`) and Windows `icon.ico` assets.
- **Sidecar & Bundle Orchestration (`packages/desktop/scripts/`, `packages/desktop/README.{md,html}`):**
  - `build_sidecar.py` (`--target`, `--check`, `--dry-run`, `--mode {auto,pyinstaller,wrapper}`, `--out-dir`) supporting PyInstaller standalone binaries and Pixi/Python `nkl daemon` launcher wrappers.
  - `bundle_desktop.py` (`--check`, `--dry-run`, `--build`, `--skip-ui-build`) validating UI dist, sidecar readiness, icons, capabilities, and Tauri configuration.
  - Verified by `tests/unit/test_desktop_and_release.py` (**4 passed**).
- **CI, Release, Docs Workflows & Repository Governance:**
  - `.github/ISSUE_TEMPLATE/{bug_report,feature_request}.yml` and `.github/PULL_REQUEST_TEMPLATE.{md,html}`
  - `.github/workflows/ci.yml` (`ubuntu-latest` + `windows-latest` matrix running `pixi run check`, `pixi run test`, `pixi run build-desktop`)
  - `.github/workflows/release.yml` (tag `v*.*.*` multi-platform Python wheel/sdist + Win11 `msi`/`exe` + Linux `AppImage`/`deb` builds with SHA-256 checksums)
  - `.github/workflows/docs.yml` (static HTML verification & GitHub Pages deployment)
  - `CITATION.cff`, `CONTRIBUTING.{md,html}`, and updated `pixi.toml` tasks (`check`, `test`, `docs`, `nkl`, `ui`, `build-ui`, `build-desktop`).

---

## Stage 3 — Full-Stack Live E2E Suite & Playwright Spec (`e2e-suite` · `#94`)

- **`tests/e2e/test_ui_and_fred_e2e.py`:**
  - Boots an ephemeral localhost `uvicorn.Server` with `bootstrap_browser_token=True` and mocked OpenAI SSE streaming (`httpx.MockTransport`), then executes a real Node v22 TypeScript E2E client importing `packages/ui/src/` modules directly:
    - Fetches `GET /` (verifying `ATTRIBUTION` and `window.__NUKLAIN_BOOTSTRAP__`), `GET /assets/app.js`, and `GET /assets/styles.css`.
    - Loads `/api/sequences/demo` (`nkl_syn_workbench`, 5,400 bp, 240 `residues_3d`), executes live `POST /api/tools/digest` (`EcoRI`, `BamHI` -> `[2758, 1166, 763, 643, 70]`, sum = 5,400 bp), and runs `POST /api/history/checkout` (`op_0001` in **`4.241 ms`** `< 5.0 ms`).
    - Verifies bidirectional 1D `<->` 3D mapping (`residueToDnaCodon(record, "A", 42)` -> `723..726`; `dnaPosToResidue(record, 724)` -> `A:42`).
    - Drives live `WS /ws/fred` `seq_edit` (`toolDurationMs = 1.704 ms`, `checkpoint_id`), tests mid-run `stop` -> `stopped`, and calls `POST /api/fred/revert` verifying bit-for-bit UI store + on-disk `.nkl` sequence/SHA-256/`head_op` restoration.
    - Runs 100-frame 50,000 bp / 60-feature plasmid pan/zoom benchmark (`meanMs = 1.63`, `p95Ms = 2.39`, `maxMs = 3.692`).
- **`tests/e2e/playwright/ui.spec.ts`:** Typed `@playwright/test` browser spec covering pane switching, 1D/3D selection sync, live Fred streaming/Stop/Revert controls, and `< 8 ms/frame` pan/zoom check (`stripTypeScriptTypes` + `node --check` verified).

---

## Integrated Wave 3 Verification Results (`#98`)

| Check | Command | Observed Result (`#98`) |
| :---: | :--- | :--- |
| **1. TS Schema Codegen** | `python -B scripts/generate_ts_schemas.py` | Exit `0`; zero drift vs `packages/ui/src/generated/schemas.ts` (SHA-256 `c2805126ea986ec3a76fdcd6a05b69c70a060acfe061d5a0b4f3974953641176`) |
| **2. UI Bundle Build** | `node --no-warnings --experimental-strip-types packages/ui/scripts/build_dist.ts` | Exit `0`; built `packages/ui/dist` (`13 JS modules checked` cleanly; `ui.spec.ts` stripped cleanly to `8,166` chars) |
| **3. UI Viewers & Gate 7 Perf** | `node --no-warnings --experimental-strip-types --test packages/ui/tests/ui_viewers_and_perf.test.ts` | Exit `0`; **`8/8` passed** (`2313.79 ms`); 50,000 bp 100-frame render **`meanMs=1.665`**, **`p95Ms=2.573`**, **`maxMs=3.780`** (`< 8.0 ms/frame`) |
| **4. Desktop Wrapper Check** | `python -B packages/desktop/scripts/bundle_desktop.py --check` | Exit `0`; `status: "ok"`, `errors: []`, `identifier: "ch.unibas.biozentrum.basler.nuklain"`, `icons_ok: true`, `sidecar_ready: true`, `ui_dist_present: true` *(native Rust/PyInstaller/Tauri CLI compile executes in CI/release workflows where `cargo` is installed)* |
| **5. Full Test Suite (`pytest`)** | `python -B -m pytest -v -W error` | Exit `0`; **`220 passed in 69.44s`** (`0` failed, `0` skipped, `0` warnings across unit, property, parity, batch, render, and E2E suites) |
| **6. Ruff Lint** | `ruff check packages scripts tests plugins` | Exit `0`; `All checks passed!` |
| **7. Strict Typecheck** | `mypy --strict` across `packages/core/src/nuklain`, `plugins`, `packages/desktop/scripts`, Wave 3 tests & `generate_ts_schemas.py` | Exit `0`; **`Success: no issues found in 148 source files`** |
| **8. CLI & Plugin Checks** | `nkl plugin check --json` & `nkl ui --no-server` | Exit `0`; all **`17`** entries `ok: true`; `nkl ui --no-server` prints valid sidecar target |
| **9. HTML Sync Check** | `python -B scripts/md_to_html.py --check` | Exit `0`; `29` Markdown file(s) synced cleanly *(extended post-report with `wave_3.md`)* |
| **10. Attribution & Zero-Leak** | `python -B scripts/check_attribution_and_docs.py` | Exit `0`; `312` repository file(s) verified cleanly across `.py`/`.ts`/`.rs`/`.md`/`.html`/`.yml`/`.toml`/`.cff`/`.css` |
| **11. `.gitignore` Boundaries** | `git check-ignore -v packages/ui/dist Examples .nuklain` | Confirmed build artifacts, private fixtures, and local caches remain strictly excluded from Git tracking |

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
