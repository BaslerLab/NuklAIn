# NuklAIn

**NuklAIn** is a fast, deterministic, AI-collaborative workbench for DNA, RNA, and protein sequence manipulation, cloning campaign design, and structural/sequence analysis across CLI (`nkl` / `nuklain`), MCP (`nuklain`), Python API, and a Tauri v2 + TypeScript desktop/browser interface — featuring **`Fred`**, an interactive OpenAI-compatible molecular biology copilot honoring Frederick Sanger.

### Screenshots

![NuklAIn Workbench — Circular Plasmid Map and Fred Copilot](docs/images/workbench_map_fred.png)

| Sequence Editor & Translation | Virtual Agarose Gel | Cloning Pedigree & Provenance |
| :---: | :---: | :---: |
| ![Sequence Editor with aligned restriction cuts and translation](docs/images/sequence_editor_enzymes.png) | ![Virtual Agarose Gel with 1kb+ ladder and digest lanes](docs/images/virtual_gel.png) | ![Multi-parent cloning history and ancestor provenance spans](docs/images/cloning_pedigree.png) |

### What's New in v0.2.0

- **Pixi-Free Installation & Portable Bundles:** One-step isolated folder installers (`install.sh` / `install.ps1`), self-contained PEP 427 wheel/sdist (`scripts/build_package.py`), and relocatable standalone bundles (`scripts/build_standalone.py`).
- **Multi-Host Codon Optimization (`nkl codon-optimize`):** Optimize DNA CDSs or back-translate proteins across 5 hosts (`ecoli_k12`, `human`, `s_cerevisiae`, `cho`, `insect_sf9`) with RE/motif & homopolymer removal, GC-window smoothing, 100% amino-acid invariance, and provenance tracking.
- **Sanger Sequencing Primer-Walk (`primer_design` `mode="sequencing"`):** Tile bidirectional or sense-only sequencing primers across inserts, junctions, and circular origins with `primer3` QC, coverage %, uncovered intervals, and TSV export.
- **In-Silico Construct QC Audit (`seq_inspect` `audit_construct` + UI Modal):** Score CDS integrity (including origin-wrapping CDSs), homopolymers, extreme GC windows, repeats, Type IIS domestication sites, and Dam/Dcm methylation — with click-to-highlight sync in the Workbench UI (`Tools` menu / `Ctrl+K`).
- **Modular Core & Resource Spine:** Centralized 4-tier resource resolution (`nuklain.resources`), unified tool path helpers (`nuklain.tools._common`), and modularized `wizards/impl/` and `daemon/routes/` packages (see [CHANGELOG](CHANGELOG.md)).

## Quick Installation (v0.2.0)

### Option A — Isolated Folder Installer (`install.sh` / `install.ps1`)

Install NuklAIn into a dedicated isolated folder (`~/.local/share/nuklain` on Linux/macOS, `%LOCALAPPDATA%\NuklAIn` on Windows) without modifying system Python or requiring Pixi, then launch the UI:

```bash
# POSIX (Linux / macOS)
./install.sh --link-dir ~/.local/bin
nkl ui --browser

# Offline / wheelhouse install into a custom directory
./install.sh --prefix ~/apps/nuklain --mode offline --wheelhouse dist/python

# Windows (PowerShell)
.\install.ps1 -LinkDir "$env:LOCALAPPDATA\Microsoft\WindowsApps"
nkl ui --browser
```

### Option B — Relocatable Standalone Bundle or Python Wheel

```bash
# Build self-contained PEP 427 wheel & sdist (bundles configs, UI, docs, plugins)
python3 scripts/build_package.py

# Install directly via uv or pip
uv tool install dist/python/nuklain-0.2.0-py3-none-any.whl
# or: pip install dist/python/nuklain-0.2.0-py3-none-any.whl

# Build a relocatable standalone archive (runs without system Python or Pixi)
python3 scripts/build_standalone.py --archive tar.gz
```

## Developer Quickstart (`Pixi`, CLI, UI, Fred, Campaigns & MCP)

```bash
# Install environment & verify lint, strict types, attribution, docs, and test suite
pixi install
pixi run check
pixi run test
pixi run docs

# Unified CLI (`nkl` / `nuklain`) & built-in tool documentation
pixi run nkl -- --help
pixi run nkl -- docs translate

# Launch interactive browser UI workbench (`packages/ui/`) or run the automated visual audit
pixi run nkl -- ui --browser        # or: pixi run ui
pixi run nkl -- ui audit --json

# Run Fred copilot or inspect/execute declarative Markdown agents (`configs/agents/*.md`)
pixi run nkl -- fred --once "Inspect construct and suggest Gibson primers"
pixi run nkl -- fred --undo-last
pixi run nkl -- agent list

# Discover, validate, pilot/scale, and inspect ChangeJournal transactions
pixi run nkl -- wizard list
pixi run nkl -- wizard check
pixi run nkl -- wizard run genome_orf_library --pilot --workspace . --json
pixi run nkl -- journal list

# Run a deterministic parallel cloning campaign (.nklplan.toml)
pixi run nkl -- campaign run campaign.nklplan.toml --workers 8 --json

# Start the Model Context Protocol (MCP) server (standalone or attached to live UI daemon)
pixi run nkl -- mcp --transport stdio
pixi run nkl -- mcp --attach-ui --workspace .

# Build the offline UI bundle and validate the Tauri v2 desktop wrapper & sidecar
pixi run build-ui
pixi run build-desktop
```

## Built-In CLI Subcommands (`nkl` / `nuklain`)

NuklAIn exposes **25 built-in tools** plus the **`example_gc_window`** reference plugin (`26` `ActionSpec` entries; `29` MCP tools, `30` direct MCP resources, plus `nuklain://docs/{tool_id}` and `nuklain://wizards/{wizard_id}` via `nkl mcp`), **15 extensible cloning/verification wizards**, and **6 declarative `.md` agents** under a unified CLI, TOML `--settings`, MCP, and Python API surface:

| Group | CLI Commands | Capabilities |
| :--- | :--- | :--- |
| **Sequence, I/O & Provenance** | `inspect`, `seq-inspect`, `convert`, `edit`, `history`, `translate`, `protein`, `annotate`, `codon-optimize` | Lossless `.nkl`/`.nkl.gz`/SnapGene/GenBank/EMBL/FASTA/GFF3/OpenCloning/`.ab1`/`.scf`/`.fastq` I/O, bounded `seq_inspect` + Construct QC audit (`audit_construct`), circular sequence edits, pedigree subway & wet-lab protocol export (`--pedigree`/`--protocol`), 27 NCBI genetic codes (`1–33`), ExPASy `MW`/`pI`/Pace `A280`/proteases, k-mer plasmid annotation, 5-host `codon-optimize` |
| **Enzymes, Primers & Cloning** | `digest`, `enzyme-info`, `primers`, `pcr`, `ligate`, `gibson`, `golden-gate`, `soe-pcr`, `strategy`, `crispr`, `align` | REBASE & Dam/Dcm/CpG/`DpnI` digests + gel prediction, 623-enzyme catalog (`enzyme-info`), SantaLucia/Owczarzy/`primer3` primers (`pair`/`overhang`/`sdm`/`check_pool`/`sequencing` primer-walk), 3′-anchored PCR, sticky/blunt/Klenow ligation, Gibson overlap solver, Type IIS Golden Gate + Potapov/Pryor fidelity & domestication, SOE-PCR, multi-stage entry-vector strategies, CRISPR PAM/oligo/HDR design, pairwise/MSA/plasmid verification alignment |
| **Connectors, Figures & Batch** | `fetch`, `blast`, `render`, `campaign run` | Offline-cached NCBI/UniProt/PDB/AlphaFold DB/Ensembl/Addgene/BLAST connectors, zero-collision headless `svg`/`pdf`/`png`/`jpg` maps & gels, parallel `.nklplan.toml` batch campaigns |
| **Copilot, Agents, Wizards & UI** | `fred`, `agent`, `ui`, `ui-control`, `wizard`, `wizard-run`, `workspace-ops`, `journal`, `mcp`, `logs`, `docs`, `plugin`, `daemon`, `about`, `example-gc-window` | Autonomous **Fred** + declarative `.md` agents (`nkl agent`, `bwrap` isolation), compact TOML-configured Workbench UI + Construct QC Audit modal + `nkl ui audit`, 15 cloning/screening wizards (`--pilot`/`--scale`), `ChangeJournal` `--undo-last`, live `nkl mcp --attach-ui`, structured log replay (`nkl logs replay`), localhost IPC daemon |

## Batch Cloning Campaign Quickstart (`.nklplan.toml`)

Define a deterministic multi-construct campaign (`schema = "nklplan/1.0"`):

```toml
schema = "nklplan/1.0"
campaign_name = "nkl_syn_campaign_demo"
seed = 0
workers = 8

[inputs]
backbone = "vectors/nkl_syn_backbone.nkl"
inserts = "libraries/nkl_syn_inserts.fasta"

[backbone_prep]
method = "digest"
enzymes = ["NdeI", "XhoI"]
keep_fragment = "largest"

[assembly]
method = "gibson"
overlap_bp = 25

[primer_settings]
target_tm = 60.0
polymerase = "Q5"
plate_format = "384"

[outputs]
dir = "out/nkl_syn_campaign/"
formats = ["nkl", "dna", "gb"]
export_primers_tsv = true
export_qc_tsv = true
export_summary_report = true
```

Run it deterministically across worker pools:

```bash
pixi run nkl -- campaign run campaign.nklplan.toml --workers 8 --json
```

Outputs include `constructs/<insert_id>.{nkl,dna,gb}` (preserving full cloning DAG provenance), `primers_order.tsv` (96/384-well plate layout), `campaign_qc.tsv`, `campaign_manifest.json`, and `campaign_report.{md,html}`.

## Architecture & Key Formats

- **Native Sequence File (`.nkl` / `.nkl.gz`):** Record-compact deterministic JSON (`schema: "nkl/1.0"`) with 80-column chunked sequences, content-addressed `ancestors`, and an immutable forward/reverse provenance `history` DAG.
- **Declarative Cloning Campaigns (`.nklplan.toml`):** Deterministic multi-worker Gibson, Golden Gate, PCR, digest, and ligation campaigns for hundreds of constructs (`schema: "nklplan/1.0"`).
- **Unified Tool & Plugin Contract:** Every tool under `packages/core/src/nuklain/tools/` and `plugins/` exposes a 5-file contract (`manifest.toml`, `README.md` + `README.html`, `schema.py`, `tool.py`, `tests/`) with strict 4-layer configuration precedence (`Defaults < configs/*.toml < --settings < CLI/MCP`).
- **Fred Copilot, `ChangeJournal` & `bwrap` Sandbox:** Interactive assistant accessible inside the desktop UI and via `nkl fred`, configured through `configs/prompts/fred_system.md`, `configs/llm_profiles.toml`, and `configs/sandbox.toml`. Defaults to reversible `autonomous_tracked` execution backed by atomic `ChangeJournal` transactions (`nkl journal`, 1-click Undo).
- **Plain-Text UI Settings & Extensible TOML Wizards:** Workbench defaults, palettes, and shortcuts live in `configs/ui_settings.toml`, `configs/ui_palettes.toml`, and `configs/ui_keybindings.toml`; 15 built-in multi-step cloning/QC wizards live in `configs/wizards/` (`wizard.toml`, `settings.toml`, `README.{md,html}`), and custom TOML wizards drop cleanly into `plugins/wizards/` or `.nuklain/wizards/`.
- **Self-Contained Packaging & Resource Resolution:** `nuklain.resources` resolves configs, bundled UI assets, docs, and plugins deterministically across editable checkouts, wheel installs (`nuklain/_data/`), isolated folder installs (`install.sh` / `install.ps1`), and relocatable standalone bundles (`scripts/build_standalone.py`).

## Documentation

- [Release Changelog (v0.2.0)](CHANGELOG.md)
- [Future Development Roadmap & Coding-Agent Guide](docs/future_development.md) ([HTML](docs/future_development.html))
- [Agentic & MCP Integration Guide (`nkl fred`, `nkl agent`, `nkl mcp --attach-ui`)](docs/agentic_mcp_guide.md)
- [Multi-Stage Cloning Guide](docs/multistage_cloning_guide.md)
- [Workbench UI Architecture (`@nuklain/ui`)](packages/ui/README.md)
- [Desktop Wrapper & Release Packaging (`Tauri v2`)](packages/desktop/README.md)
- [Development History & Wave Log](docs/dev_history/progress.md) ([Plan](docs/dev_history/plan.md) · [UI Plan](docs/dev_history/ui_plan.md) · [Wave 0](docs/waves/wave_0.md) · [Wave 1](docs/waves/wave_1.md) · [Wave 2](docs/waves/wave_2.md) · [Wave 3](docs/waves/wave_3.md) · [Wave 4](docs/waves/wave_4_ui.md) · [Wave 5](docs/waves/wave_5.md) · [Wave 6](docs/waves/wave_6.md) · [Wave 7](docs/waves/wave_7.md))
- [Contributing Guide](CONTRIBUTING.md)
- [Security & Credential Policy](SECURITY.md)

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
