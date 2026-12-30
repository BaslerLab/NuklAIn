# NuklAIn — Wave 2 Completion & Verification Record

[Development Progress Dashboard](../dev_history/progress.md) · [Architecture & Swarm Plan](../dev_history/plan.md) · [Wave 0 Record](wave_0.md) · [Wave 1 Record](wave_1.md) · [Wave 5 Record](wave_5.md) · [Agentic & MCP Guide](../agentic_mcp_guide.md) · [Repository README](../../README.md)

---

## Summary

- **Wave:** Wave 2 — Remaining Built-In Tools, Declarative Configs, Batch Campaign Engine & Headless Figures
- **Status:** `COMPLETED` (`[Wave 2 Verified]` · `#80`)
- **Audited Worker Pods:** `renderer` (`#28`/`#29`), `primers-pcr` (`#33`/`#36`), `prot-translate` (`#41`/`#42`), `cut-join` (`#47`/`#48`), `motif-fetch` (`#49`/`#50`), `motif-qa` (`#70`/`#71`), `assembly-pod` (`#72`/`#73`), `campaign-pod` (`#78`/`#79`), plus integrated Bio-QA verification (`#80`).
- **Registered Surface Footprint:** `16` built-in 5-file tools (`3` Wave 1 + `13` Wave 2) + `1` reference plugin (`example_gc_window`) = `17` registry entries; `20` MCP tools (`17` registry + `logs_query`, `logs_replay`, `logs_stats`); `27` `nkl` CLI top-level commands/groups.

---

## Wave 2 Tool Inventory (13 New Built-In 5-File Tools)

Every tool implements the strict 5-file contract (`__init__.py`, `manifest.toml` with `[[scientific_sources]]`, 4-section `README.md` + `README.html`, `schema.py`, `tool.py` exporting `SPEC: ActionSpec`, `tests/`), zero `InputModel`/`SettingsModel` field overlap, and 4-layer `ConfigResolver` precedence:

| Tool ID | CLI Command | UI View | Key Capabilities Delivered | Audited Pod |
| :--- | :--- | :--- | :--- | :--- |
| `primer_design` | `nkl primers` | `table` | `pair` (incl. origin-wrapping circular targets), `overhang` (`binding_tm` & `full_tm`), and `sdm` modes; SantaLucia (1998) / Breslauer + Owczarzy (2004/2008) salt corrections + `primer3` hairpin/dimer/3′-stability QC | `@primers-pcr` (`#36`) |
| `pcr` | `nkl pcr` | `sequence_edit` | 3′-anchored hybridization scan across linear & circular templates, productive amplicon extraction, feature remapping, off-target scanning, `HistoryNode(tool="pcr")` provenance | `@primers-pcr` (`#36`) |
| `digest` | `nkl digest` | `gel` | Circular/linear `+1`/`-1` IUPAC scan, Dam/Dcm/CpG/DpnI methylation filtering, terminal overhang metadata (`left_end`/`right_end`), Helling/Southern virtual agarose gel prediction | `@cut-join` (`#48`) |
| `ligation` | `nkl ligate` | `sequence_edit` | Sticky-end Watson-Crick complementarity, `allow_blunt`, `require_5_phosphate`, `allow_klenow_fill`, `circular_only` ring closure, multi-parent DAG provenance | `@cut-join` (`#48`) |
| `gibson` | `nkl gibson` | `sequence_edit` | Terminal k-mer suffix-prefix overlap graph solver (`min_overlap_bp`/`max_overlap_bp`), optional homology-tail primer generation, `check_frame`, multi-parent DAG provenance | `@assembly-pod` (`#73`) |
| `golden_gate` | `nkl golden-gate` | `sequence_edit` | Type IIS cleavage (`BsaI`, `BsmBI`, `BbsI`, `SapI`, `PaqCI`), scar-free overhang ring closure, silent CDS domestication (`suggest_domestication`), offline Potapov/Pryor fidelity & MoClo/YTK syntax check | `@assembly-pod` (`#73`) |
| `crispr_design` | `nkl crispr` | `table` | Circular/linear `+1`/`-1` IUPAC PAM scanner (`SpCas9_NGG`, `SaCas9`, `Cas12a_TTTV`, `custom`), Doench-inspired scorer, 0–3 bp local mismatch indexer, `BbsI`/`BsaI`/`BsmBI`/`SapI` oligos, circular `hdr_arm_bp` homology arms | `@motif-qa` (`#71`) |
| `translate` | `nkl translate` | `table` | 1/3/6-frame, annotated `CDS`, and circular origin-wrapping `ORF` modes across all 27 official assigned NCBI genetic codes (`1–33`) | `@prot-translate` (`#42`) |
| `protein_props` | `nkl protein` | `table` | ExPASy average & monoisotopic MW (`±0.01 Da`), Bjellqvist pI (`±0.02`), Pace `A280` (reduced/cystine), GRAVY, aromaticity, aliphaticity, instability index, protease cleavage sites | `@prot-translate` (`#42`) |
| `annotate` | `nkl annotate` | `sequence_edit` | Fast k-mer seed indexing + banded extension + 6-frame translated interval matcher across linear/circular templates using TOML/FASTA feature libraries | `@motif-fetch` (`#50`) |
| `connectors` | `nkl fetch` / `nkl blast` | `json` | Offline-fixture & mock-transport `httpx` clients for `ncbi`, `uniprot`, `rcsb_pdb`, `alphafold_db`, and `ncbi_blast` with SHA-256 disk cache and `Structure3DRef` population | `@motif-fetch` (`#50`) |
| `render_figure` | `nkl render` | `figure` | Headless deterministic `circular`, `linear`, `sequence`, and `gel` views exported to `svg`, `png`, `jpg`, and `pdf` (`invariant=1`) with `layout_diagnostics.collisions == 0` | `@renderer` (`#29`) |
| `campaign_run` | `nkl campaign run` | `table` | Declarative `.nklplan.toml` parallel `ProcessPoolExecutor` campaign runner exporting `.nkl`/`.dna`/`.gb` constructs, `primers_order.tsv`, `campaign_qc.tsv`, `campaign_manifest.json`, and `campaign_report.{md,html}` | `@campaign-pod` (`#79`) |

---

## Core Engines & Declarative Configs Added

### 1. Declarative Scientific Configurations (`configs/` — 11 New TOML Files)

- `configs/cloning_standards/polymerases.toml` (`Q5`, `Phusion`, `Taq`, `Platinum_II` thermodynamic & extension presets)
- `configs/cloning_standards/moclo_ytk.toml` (MoClo L0/L1 and YTK L0/L1 overhang grammars + offline deterministic Potapov 2018 / Pryor 2020 4-nt & 3-nt ligation fidelity dataset)
- `configs/enzymes/rebase_commercial.toml` & `configs/enzymes/lab_freezer_sample.toml` (commercial Type II & Type IIS recognition/cut/overhang/methylation catalog + freezer subset)
- `configs/features/plasmid_core.toml` & `configs/features/crispr_elements.toml` (curated promoters/RBS/terminators/ORIs/markers/tags/protease motifs + Cas PAMs & sgRNA scaffolds)
- `configs/connectors/endpoints.toml` (provider REST endpoints, timeouts, rate limits, cache TTLs)
- `configs/figure_presets/{publication_light,snapgene_classic,compact_qc,gel_default}.toml` (styling, radii, track spacing, and collision solver parameters)

### 2. Batch Campaign Engine, Headless Renderer & CLI Wiring

- `packages/core/src/nuklain/pipeline/{__init__,schema,engine}.py`: `.nklplan.toml` (`schema = "nklplan/1.0"`) validator (`CampaignPlan`), picklable worker execution via `ProcessPoolExecutor` sorted strictly by `input_index`, and timestamp-free/UUID-free deterministic outputs.
- `packages/core/src/nuklain/render/{__init__,scene_graph,layout_solver,svg_writer,gel_renderer,exporter}.py`: Pydantic v2 `FigureSceneGraph`, `PlacedLabel`, `LayoutDiagnostics`, collision-free angular & linear swimlane label solver with pairwise AABB overlap check, virtual agarose gel renderer, and deterministic `svg`/`png`/`jpg`/`pdf` (`invariant=1`) exporters.
- `packages/core/src/nuklain/cli/commands_core.py`: updated `RESERVED_CLI_NAMES` and mounted `nkl campaign run` and `nkl blast` delegating through `ExecutionRecorder`.

---

## Integrated Wave 2 Verification & Gate Results (`#80`)

| Gate / Check | Observed Command & Result (`#80`) |
| :--- | :--- |
| **Full Test Suite (`pytest`)** | `python -B -m pytest -v -W error` -> **208 passed in 61.44s** (`collected 208 items`, `0` failed, `0` skipped, `0` warnings) |
| **Gate 1 — Circular Rotation Invariance** | `Hypothesis` rotation tests passing across `primer_design`, `pcr`, `digest`, `crispr_design`, `translate`, `annotate`, `gibson`, `golden_gate` |
| **Gate 2 — Biochemical & Gold Checks** | Primer3/SantaLucia/Owczarzy `Tm` (`±0.2 °C`) & `ΔG` (`±0.2 kcal/mol`), ExPASy ProtParam `MW` (`±0.01 Da`) / `pI` (`±0.02`) / Pace `A280` / proteases, REBASE overhangs & Dam/Dcm/`DpnI`, Potapov/Pryor fidelity & CDS domestication passing |
| **Gate 3 — 5-Path Determinism & Override** | `tests/parity/test_wave2_five_path_parity.py` + per-tool 4-path parity tests passing (`CLI` == `--settings` == `MCPServer` == `.nklplan.toml` Campaign + CLI override precedence) |
| **Gate 4 — 250-Clone Batch Determinism** | `tests/batch/test_campaign_250_determinism.py` passing (`workers=1` vs `workers=8` bit-identical SHA-256 across 250 `.nkl`, 250 `.dna`, `primers_order.tsv`, `campaign_qc.tsv`, `campaign_manifest.json` for Gibson & Golden Gate) |
| **Gate 5 — Format & Anonymous `Examples/`** | `tests/unit/test_examples_anonymous.py` passing non-skipped with zero filename/content leaks |
| **Gate 6 — Lint, Types, Docs & Attribution** | `ruff check packages scripts tests plugins`: **All checks passed!** · `mypy --strict packages/core/src/nuklain plugins`: **141 source files clean** · `md_to_html.py --check`: **26 Markdown file(s) up to date** *(pre-`wave_2.md`; **27** post-sync)* · `check_attribution_and_docs.py`: **266 repository file(s) OK** *(pre-`wave_2.md`; **268** post-sync)* |
| **Gate 7 — Render Collisions & Magic Bytes** | `tests/render/test_render_collisions_and_formats.py`: dense 50-feature plasmid `layout_diagnostics.collisions == 0` across all 4 presets x 4 views + byte-identical `svg`/`png`/`jpg`/`pdf` (`invariant=1`) |
| **CLI & MCP Discovery** | `nkl plugin check --json`: `ok: true` across all **17** entries (`16` built-in tools + `example_gc_window`); `create_mcp_server().list_tools()`: **20** registered tools; `nkl --help`, `nkl docs campaign_run`, `nkl campaign run --help`, `nkl blast --help` exit `0` |

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
