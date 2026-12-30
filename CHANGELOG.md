# Changelog

All notable changes to **NuklAIn** are documented in this file.

## [0.2.0] — 2026-12-30

### Architecture & Structural Improvements (`R1`)
- **Centralized Resource & Bundle Resolution (`nuklain.resources`):** Introduced deterministic 4-tier resource resolution (`workspace_root` > environment override > `find_repo_root()` > bundled `_data/`) across core modules (`configs/`, `docs/`, `README.md`, `plugins/`, and `packages/ui/dist/`), enabling wheel, isolated-folder, and standalone installations to run outside a git checkout.
- **Shared Tool Path & Manifest Spine (`nuklain.tools._common`):** Consolidated `load_tool_manifest`, `resolve_tool_input_path`, and `resolve_tool_output_path` across all 16 file-handling tools, eliminating 32 duplicated path-resolution helpers and enforcing uniform workspace boundary safety.
- **Modularized Monoliths (`wizards/impl/` & `daemon/routes/`):** Decomposed the 7,848-line `wizards/handlers.py` into focused domain modules (`_shared.py`, `cloning_basic.py`, `assembly.py`, `mutagenesis_crispr.py`, `verification_campaign.py`, `library_scale.py`) and decomposed the 3,410-line `daemon/server.py` into route modules (`_deps.py`, `files_sequences.py`, `tools_mcp.py`, `wizards_journal.py`, `agents_enzymes.py`, `fred_ws.py`), preserving full backward-compatible facade exports.
- **Hygiene & Test Scope Fixes:** Replaced hardcoded `"0.1.0"` version fallbacks in `agent/fred.py` and `tools/connectors/tool.py` with `nuklain.__version__`, aligned `scripts/md_to_html.py` ignore directories, removed `.pixi`-specific node assumptions in E2E tests, and wired all 7 TypeScript UI test suites (`tests/ui_*.test.ts`) into `packages/ui/package.json`.

### New Molecular Biology & Workbench Features (`R2`)
- **Multi-Host Codon Optimizer (`codon_optimize` / `nkl codon-optimize`):** Added a 5-file built-in tool backed by `configs/cloning_standards/codon_tables.toml` supporting 5 host organisms (`ecoli_k12`, `human`, `s_cerevisiae`, `cho`, `insect_sf9` plus `yeast_sc` alias), DNA CDS optimization & protein back-translation, restriction site and motif avoidance, homopolymer limiting, sliding GC-window smoothing, 100% amino-acid invariance verification, and immutable `HistoryNode` provenance.
- **Sequencing Primer-Walk Mode (`primer_design` `mode="sequencing"`):** Added tiled bidirectional/sense Sanger sequencing primer-walk design across inserts, cloning junctions, and circular templates with Primer3 thermodynamics, hairpin/dimer/off-target screening, coverage percentage (`sequencing_coverage_pct`), uncovered interval reporting, and vendor oligo TSV export.
- **In-Silico Construct QC Audit (`seq_inspect` `action="audit_construct"` + UI Integration):** Added comprehensive construct QC auditing (CDS frame/start/premature-stop/terminal-stop checks including circular origin-wrapping CDSs, homopolymer runs, extreme GC windows, exact direct/inverted repeats, Type IIS domestication sites, and Dam/Dcm methylation advisories) with a Construct QC modal/drawer accessible from the UI `Tools` menu and `Ctrl+K` Command Palette featuring click-to-highlight coordinate sync.

### User-Friendly Installation & Standalone Distribution (`R3`)
- **Self-Contained Wheel & Sdist Builder (`scripts/build_package.py`):** Configured `packages/core/pyproject.toml` and added a stdlib PEP 427 `.whl` / `.tar.gz` builder bundling `nuklain/_data/{configs,ui_dist,plugins,docs,README.md,identity.toml}` alongside all 5-file tool contracts and tests.
- **Isolated Folder Installer (`install.sh`, `install.ps1`, `scripts/install_nuklain.py`):** Added cross-platform one-step installation into an isolated directory (`~/.local/share/nuklain` on POSIX, `%LOCALAPPDATA%\NuklAIn` on Windows) supporting `uv`, `python -m venv`, and offline wheelhouse/site-packages provisioning with relative-path launchers (`nkl`, `nuklain`, `nuklain-daemon`) and `uninstall.sh`.
- **Relocatable Standalone Portable Bundle (`scripts/build_standalone.py`):** Added portable bundle packaging (`dir`, `.tar.gz`, optional `.zip`/`.pyz`) embedding Python 3.12, `nuklain`, runtime dependencies, and bundled `_data/` assets that execute under `env -i` outside any checkout.

### Testing & Release Engineering (`R4`, `R5`)
- **Expanded Automated Verification:** Added unit, UI, workflow, packaging, and release verification suites (`test_architecture_r1.py`, `test_codon_optimize.py`, `test_primer_design.py`, `test_seq_inspect.py`, `ui_v020_features.test.ts`, `test_v020_workflows.py`, `test_installation_and_standalone.py`, and `test_release_v020.py`).
- **GitHub Release & Staging Automation (`scripts/refresh_github_staging.py`):** Added deterministic local staging sync into `github_repo_staging/` with strict artifact/workflow exclusions, `~` scrubbing, HTML regeneration, and full verification inside the staged tree.

## [0.1.0] — 2025-11-23

- Initial NuklAIn release covering Waves 0–7: core History DAG and `.nkl` format, multi-format sequence I/O, 24 built-in molecular biology and agentic tools, 15 cloning/QC wizards, declarative `.md` agents, Fred AI copilot, TypeScript Workbench UI, and Tauri v2 desktop shell.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
