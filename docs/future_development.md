# NuklAIn Future Development Roadmap & Coding-Agent Guide

This document is a comprehensive, implementation-ready guide for the next coding agent working on **NuklAIn** (baseline: **v0.2.0**). It synthesizes a 2024–2026 online landscape survey of molecular cloning, plasmid design, genome editing, sequencing QC, protein engineering, and AI/MCP-assisted biology tools, maps those opportunities against NuklAIn's actual v0.2.0 codebase, and provides concrete architectural blueprints and acceptance tests across **Tiers 1–4**.

---

## 1. Coding-Agent Operating Rules & Architectural Invariants

Before implementing any feature in this guide, preserve all NuklAIn engineering contracts:

1. **5-File Tool & Plugin Contract:** Every new built-in tool under `packages/core/src/nuklain/tools/<tool_id>/` (and plugin under `plugins/<tool_id>/`) MUST provide:
   - `manifest.toml` (with non-empty `scientific_sources` citing canonical methods/literature)
   - `README.md` + regenerated `README.html` (covering Purpose/Scope/Overview, Scientific basis, Settings, and Runnable Examples)
   - `schema.py` (`InputModel`, `SettingsModel`, `OutputModel` using strict Pydantic v2 models)
   - `tool.py` (exporting `SPEC: ActionSpec` and deterministic `execute(inp, settings, ctx)`)
   - `tests/` (unit tests verifying concrete inputs, edge cases, and determinism)
2. **4-Tier Configuration & Resource Resolution:** Never hardcode repository-root paths. Always resolve configs, UI assets, docs, and plugins through `nuklain.resources` (`workspace_root` > env override > `find_repo_root()` > bundled `_data/`) so wheel, isolated-folder (`install.sh` / `install.ps1`), and standalone bundles (`scripts/build_standalone.py`) continue working outside a git checkout.
3. **Unified Tool Path & Manifest Helpers:** Use `load_tool_manifest`, `resolve_tool_input_path`, and `resolve_tool_output_path` from `nuklain.tools._common` for all file-handling tools to preserve workspace boundary safety and null-byte rejection.
4. **Coordinate & Provenance Invariants:**
   - Represent all sequence spans as 0-based half-open `[start, end)` intervals via `CircularInterval` so circular origin-wrapping constructs behave invariantly under rotation.
   - Emit immutable forward/reverse `HistoryNode` patches (never mutate source constructs in place without provenance) and preserve `AncestorRef` lineage and `model/inheritance.py` qualifiers.
   - Route destructive/write actions executed by Fred or wizards through `ChangeJournal` so 1-click Undo (`nkl journal`, `nkl fred --undo-last`) remains intact.
5. **Original Implementation Only:** Implement all core algorithms originally or on top of established installed libraries (`Biopython`, `primer3-py`, `sgffp`, `resvg-py`, `reportlab`, `pydantic`, `fastapi`, etc.). **Never** copy core logic from external open-source applications.
6. **Confidentiality, Attribution & GitHub Hygiene:**
   - Never commit private workspace files, user home paths, API keys, or local scratch data.
   - End every `.md` / `.html` doc with the repository's footer-only attribution line and keep `.html` mirrors synced via `scripts/md_to_html.py`.
   - When preparing a release for GitHub, use `scripts/refresh_github_staging.py` so `github_repo_staging/` stays clean and excluded files remain omitted.
7. **Schema & UI Synchronization:** Whenever adding or modifying tool schemas, regenerate `packages/ui/src/generated/schemas.ts`, keep Fred/MCP compact tool budgets lean, and ensure new features expose clean `CLI` + `MCP` + `UI` (when user-facing) + `Fred` surfaces.

### Canonical Local Verification Commands

```bash
# Static checks, typing, attribution, and HTML mirror sync
ruff check packages scripts tests plugins
mypy --strict packages/core/src/nuklain plugins
python -B scripts/check_attribution_and_docs.py
python -B scripts/md_to_html.py --check

# Python tests (unit, integration, wizard, E2E)
python -m pytest -q

# UI offline typecheck, dist build, and Node test suites
cd packages/ui
node --no-warnings --experimental-strip-types scripts/typecheck_offline.ts
node --no-warnings --experimental-strip-types scripts/build_dist.ts
node --no-warnings --experimental-strip-types --test tests/*.test.ts
```

---

## 2. NuklAIn v0.2.0 Baseline & Partial-UI Gap Audit

### Already Strong (Do Not Rebuild)
- **25 built-in tools** (+ `example_gc_window` reference plugin) covering `digest` (REBASE + Dam/Dcm/CpG/`DpnI` + virtual gel), `enzyme_info` (623-enzyme catalog), `primer_design` (`pair`, `overhang`, `sdm`, `check_pool`, `sequencing`), `pcr`, `ligation`, `gibson`, `golden_gate` (Potapov/Pryor fidelity + domestication), `soe_pcr`, `cloning_strategy`, `crispr_design`, `codon_optimize` (5 hosts, 100% AA invariance), `align` (pairwise, MSA, Sanger `.ab1`/`.scf`, Nanopore circular permutation QC), `seq_inspect` (incl. `audit_construct` + UI Construct QC modal), `seq_edit` (incl. `silent_site`), `translate` (27 NCBI genetic codes), `protein_props`, `annotate`, `connectors`, `render_figure`, `campaign_run` (`.nklplan.toml`), `convert`, `wizard_run`, `workspace_ops`, `ui_control`, and `logs`.
- **15 extensible TOML wizards** (`configs/wizards/`), **6 declarative `.md` agents** (`configs/agents/`), **Fred** copilot with `ChangeJournal` undo and `bwrap` sandboxing, **live `nkl mcp --attach-ui`**, **modular `wizards/impl/` and `daemon/routes/`**, **Pixi-free isolated installers** (`install.sh` / `install.ps1`), self-contained PEP 427 wheels (`scripts/build_package.py`), and relocatable standalone bundles (`scripts/build_standalone.py`).

### Existing Backend Engines Missing Direct UI or Polish (Highest-ROI Gaps)

| Area | Current v0.2.0 State | Specific Gap to Close |
| :--- | :--- | :--- |
| `codon_optimize` | Full 5-file tool + `codon_optimization_synthesis` wizard | No direct modal or right-click CDS action in `packages/ui/src/components/shell/menu_bar.ts` or `context_menu.ts`. |
| `primer_design` (`mode="sequencing"`) | Full tiled Sanger primer-walk backend + TSV export | Not wired into `packages/ui/src/components/sequence/primer_pcr_bar.ts`, `menu_bar.ts`, or `context_menu.ts`. |
| `molstar_viewer.ts` | Bidirectional 1D↔3D codon/residue mapping + `mutagenesis_3d` handoff | `packages/ui/package.json` bundles no offline WebGL Mol\* runtime; falls back to Canvas offline. |
| `trace_alignment_viewer.ts` | Read-only 4-color ABIF trace, Phred QC, trim bounds, double-peak markers | No click-to-edit IUPAC base calls, draggable trim handles, or indel deconvolution chart. |
| `connectors` | Per-call `offline_fixture` + local caching | No global Strict Offline Mode kill-switch (`--offline` / `configs/network.toml` / UI toggle). |
| `crispr_design` | PAM scanner, Doench-style score, local mismatch index, cloning oligos, raw `HdrArms` | No automatic silent PAM/seed-blocking HDR edits, no Base Editing (`CBE`/`ABE`), no Prime Editing (`pegRNA`), no genome-wide off-target check. |
| `nkl mcp` | Production stdio & `--attach-ui` server | No one-command client registration (`nkl mcp install`) and no persistent lab-profile memory (`LAB.md` / `USER.md`). |

---

## 3. Online Tool Landscape Reference (2024–2026)

| Category | Tool / Platform | Link | Signature Feature(s) Inspiring NuklAIn |
| :--- | :--- | :--- | :--- |
| Commercial Desktop | SnapGene 8.0–9.0 | https://www.snapgene.com | Centralized Primer Databases (v9.0), Live Project Search, Multi-File Info Table, bulk actions, map rotation, editable Sanger consensus traces, Gateway/TOPO/TA/In-Fusion. |
| Commercial Cloud | Benchling (+ Model Hub) | https://www.benchling.com | Model Hub running Boltz-2, Chai-1, and AlphaFold 2 natively on sequences; batch gRNA across 160+ genomes; closed-loop vendor ordering/ingest. |
| Commercial Desktop | Geneious Prime / Biologics | https://www.geneious.com | One-Step Multiple Insertion Point Cloning; whole-molecule mAb/fAb/scFv/VHH antibody analytics & germline DBs; built-in FastQC tab. |
| Classic Free | ApE (A Plasmid Editor) | https://jorgensen.biology.utah.edu/wayned/ape/ | Ultra-fast Boolean enzyme filters (cuts vector, not insert, filtered by lab freezer list); instant trace jump; color-rich `.ape` GenBank dialect. |
| Classic Free | Unipro UGENE | https://ugene.net | Visual Workflow Designer; native BAM/SAM assembly browser; local BLAST & phylogenetics; integrated 3D viewer. |
| Commercial Desktop | MacVector | https://macvector.com | AutoLign Sanger contig assembly, presentation-grade maps, multiplex primers. |
| Commercial Desktop | CLC Main Workbench | https://digitalinsights.qiagen.com | Enterprise plugin manager and high-throughput sequence workflows. |
| Open / AI-Native | pStash | https://github.com/jameshyojaelee/pStash | Local-first Tauri workbench; 25+ formats incl. `.ape`; Strict Offline Mode toggle; vault + one-command MCP agent onboarding; base editing & HDR donors. |
| Open / AI-Native | PlasmidLab | https://plasmidlab.com | Free local desktop editor (`.dna`, `.gb`, `.ab1`) with BYO-key AI agent calling deterministic native functions. |
| Open / AI-Native | SeqBench (+ SeqBench-GPT) | https://seqbench.com | Browser workbench with deterministic code-enforced verification gates preventing invalid LLM-suggested maps. |
| Open / AI-Native | OpenCloning (ShareYourCloning) | https://opencloning.org · https://github.com/manulera/OpenCloning | Open `.oc.json` provenance graph (already supported by NuklAIn), Gateway/CRISPR HDR simulation, eLabFTW integration. |
| Embeddable UI | OpenVectorEditor (OVE) | https://github.com/TeselaGen/openVectorEditor | MIT-licensed interactive vector editor component. |
| Embeddable UI | SeqViz | https://github.com/Lattice-Automation/seqviz | Fast circular/linear plasmid viewer with colorblind-safe palettes and SVG/PNG export. |
| Enterprise LabOS | TeselaGen | https://teselagen.com | Dynamic construct validation rulesets and inventory part-reuse to cut synthesis cost. |
| Enterprise LabOS | LatchBio | https://latch.bio | Code-free GUI bioinformatics pipelines and `benchmarks.bio`. |
| Enterprise LabOS | Scispot | https://scispot.com | GLUE instrument middleware and LIMS/ELN plasmid lineage tracking. |
| AI / MCP Agent | BenchAid (HMS) | https://github.com/farnunglab/benchaid | `reactor_cli.py` (buffer/stock math), `complex_cli.py` (multi-protein stoichiometry), `plasmidsaurus_cli.py` (API ingest), `USER.md`/`LAB.md` persistent lab context. |
| AI / MCP Agent | Biomni | https://biomni.stanford.edu | 150+ biomedical tools with MCP orchestration and cloning benchmarks. |
| AI / MCP Agent | ClawBio | https://clawbio.ai | Versioned, peer-validated local agent skills with checksums and audit trails. |
| AI / MCP Agent | BioMCP | https://biomcp.org | 40+ biomedical DB connectors and `biomcp mcp-config --client ...` one-command registration. |
| Cloning & Math | NEBuilder | https://nebuilder.neb.com | Industry-standard Gibson/HiFi assembly primer design. |
| Cloning & Math | NEBridge Golden Gate | https://goldengate.neb.com | Type IIS assembly and Ligase Fidelity overhang screening. |
| Cloning & Math | NEBioCalculator | https://nebiocalculator.neb.com | Daily mass↔pmol, insert:vector ligation ratio, oligo dilution, and molarity math. |
| Optimization | DNA Chisel | https://edinburgh-genome-foundry.github.io/DnaChisel/ | Hard-constraint vs. soft-objective DNA sequence optimization. |
| Combinatorial | j5 / DIVA | https://j5.jbei.org | Cost-minimized PCR-vs-synthesis combinatorial cloning design. |
| Genome Editing | CHOPCHOP | https://chopchop.cbu.uib.no | Organism-wide CRISPR/Cas9/Cas12a/CRISPRi/a guide ranking. |
| Genome Editing | CRISPOR | https://crispor.gi.ucsc.edu | Genome-wide off-target scoring, primer flanking, and efficiency predictions. |
| Genome Editing | Broad CRISPick | https://portals.broadinstitute.org/gppx/crispick/public | High-throughput library gRNA picking across mammalian genomes. |
| Genome Editing | PrimeDesign / PRIDICT | https://primedesign.pinellolab.partners.org | Prime Editing `pegRNA` (PBS, RT template, PE3/PE3b nicking guide) design. |
| Genome Editing | BE-Hive | https://www.crisprbehive.design | CBE/ABE base-editing window outcome and bystander mutation prediction. |
| Primers & Assays | NCBI Primer-BLAST | https://www.ncbi.nlm.nih.gov/tools/primer-blast/ | Genome-wide primer specificity and exon-exon junction spanning RT-qPCR. |
| Primers & Assays | IDT OligoAnalyzer | https://www.idtdna.com/calc/analyzer | Hairpin, self-dimer, and hetero-dimer $\Delta G$ thermodynamic profiling. |
| Isothermal | PrimerExplorer (LAMP) | https://primerexplorer.jp/e/ | 4–6 primer LAMP assay design for isothermal amplification. |
| Editing QC | Synthego ICE | https://ice.synthego.com | Sanger `.ab1` indel deconvolution (editing % and frameshift KO score). |
| Editing QC | TIDE | https://tide.nki.nl | Classic trace-decomposition algorithm for CRISPR indel spectrum estimation. |
| Sequencing QC | Plasmidsaurus | https://www.plasmidsaurus.com | Whole-plasmid Nanopore QC bundles and interactive HTML maps. |
| Auto-Annotation | pLannotate | https://github.com/barricklab/pLannotate | Automated plasmid annotation + standalone interactive HTML plasmid map reports. |
| NGS Editing QC | CRISPResso2 | https://github.com/pinellolab/CRISPResso2 | Amplicon NGS editing/HDR/base-editing allele frequency quantification. |
| Protein Folding | Boltz-2 | https://github.com/jwohlwend/boltz | Open-weight all-atom biomolecular structure co-folding & affinity prediction. |
| Protein Domains | InterPro / Pfam | https://www.ebi.ac.uk/interpro/ | Protein family, domain, and active-site annotation. |
| Signal / TM | SignalP / DeepTMHMM (DTU) | https://services.healthtech.dtu.dk | Signal peptide cleavage site and transmembrane topology prediction. |
| Registry | SynBioHub (SBOL3) | https://synbiohub.org | Standards-based synthetic biology parts repository (SBOL3). |
| Automation | Plateo | https://github.com/Edinburgh-Genome-Foundry/Plateo | Plate-map manipulation, transfer plans, and liquid-handler picklists. |
| Automation | Opentrons | https://opentrons.com | OT-2 / Flex Python Protocol API v2 robotic liquid handling. |
| Protocols | Protocols.io | https://www.protocols.io | Shareable, versioned wet-lab protocol exchange. |
| ELN | eLabFTW | https://www.elabftw.net | Open-source academic ELN widely adopted across European/Swiss institutes. |

---

## 4. Detailed Implementation Blueprints (Tiers 1–4)

Complexity guide: **S** = 1–3 days · **M** = 1–2 weeks · **L** = 2–5 weeks · **XL** = 1–2+ months.

---

### Tier 1 — High-Impact Quick Wins (Build Directly on v0.2.0 Engines)

#### 1.1 UI Wiring for `codon_optimize` & `primer_design` (`mode="sequencing"`) — **S**
- **Goal & Inspiration:** Expose two flagship v0.2.0 backend engines directly to mouse-first bench biologists (SnapGene / Benchling parity).
- **Target Files:**
  - `packages/ui/src/components/shell/menu_bar.ts`
  - `packages/ui/src/components/shell/context_menu.ts`
  - `packages/ui/src/components/sequence/primer_pcr_bar.ts`
  - New lightweight modals/drawers in `packages/ui/src/components/wizards/` or `packages/ui/src/components/sequence/`
  - Daemon routes: reuse existing `/api/tools/call` (or `/api/mcp/call`) in `packages/core/src/nuklain/daemon/routes/tools_mcp.py`
- **How to Implement:**
  1. Add **Tools → Codon Optimize CDS…** and right-click CDS context action *"Codon Optimize CDS…"* opening a modal populated with host selector (`ecoli_k12`, `human`, `s_cerevisiae`, `cho`, `insect_sf9`), forbidden RE/motifs, max homopolymer, GC window bounds, and live preview showing old vs. new CAI, GC%, changed codons, and verified 100% AA identity before applying a `HistoryNode`.
  2. Add **Sequencing Primer-Walk…** to `primer_pcr_bar.ts`, `menu_bar.ts` (`Cloning`/`Primers`), and right-click selection/feature context menu, calling `primer_design` with `mode="sequencing"`, displaying `sequencing_coverage_pct`, highlighting `uncovered_intervals` on the sequence/circular map, and offering 1-click vendor TSV download.
  3. Register both commands in the `Ctrl+K` Command Palette.
- **Verification:** Add Node UI tests in `packages/ui/tests/` verifying menu/context wiring, request payload shapes, coordinate highlighting for uncovered intervals, and modal apply/cancel flows.

#### 1.2 One-Command Agent Onboarding (`nkl mcp install`) + Lab Memory (`LAB.md`) — **S**
- **Goal & Inspiration:** Zero-friction external MCP setup (pStash, BioMCP `biomcp mcp-config --client ...`) plus persistent lab context (BenchAid `USER.md`/`LAB.md`, ClawBio skill discipline).
- **Target Files:**
  - `packages/core/src/nuklain/cli/commands_core.py` (or new `cli/mcp_install.py`)
  - `packages/core/src/nuklain/agent/fred.py` & `configs/prompts/fred_system.md`
  - Optional template: `configs/prompts/lab_profile_template.md`
- **How to Implement:**
  1. Implement `nkl mcp install --client <claude-code|cursor|codex|antigravity|all> [--workspace <dir>] [--attach-ui] [--dry-run]`:
     - Detect the active executable (`shutil.which("nkl")` or `sys.executable -m nuklain`).
     - Safely merge (never clobber unrelated servers!) the `nuklain` stdio MCP entry into each client's documented JSON/TOML config path, writing a `.bak` backup before modification.
     - Support `--dry-run` (prints diff only) and `--uninstall`.
  2. Support optional workspace lab profile (`.nuklain/lab_profile.md` or `LAB.md` at workspace root) loaded cleanly into `Fred`'s system context (and exposed as an MCP resource `nuklain://workspace/lab_profile`) specifying default host organism, polymerase, preferred assembly method, freezer enzyme set, and oligo vendor.
- **Verification:** Unit tests using `tmp_path` fake client config directories verifying idempotent merge, backup creation, preservation of existing MCP servers, `--dry-run` read-only safety, `--uninstall`, and `LAB.md` injection into Fred's prompt.

#### 1.3 Global Strict Offline Mode — **S**
- **Goal & Inspiration:** Hard network privacy guarantee (pStash "Strict offline mode") for pharma, biotech, and air-gapped academic labs.
- **Target Files:**
  - `configs/network.toml` (new, bundled via `nuklain.resources`)
  - `packages/core/src/nuklain/resources.py` (or new `packages/core/src/nuklain/network_policy.py`)
  - `packages/core/src/nuklain/tools/connectors/tool.py`
  - `packages/core/src/nuklain/agent/fred.py` (allow `127.0.0.1` / `localhost` loopback LLMs while blocking remote endpoints)
  - `packages/core/src/nuklain/daemon/routes/tools_mcp.py` + `packages/ui/src/components/shell/` status-bar toggle
- **How to Implement:**
  1. Add `strict_offline: bool = false` and `allow_loopback_llm: bool = true` in `configs/network.toml`, overridable via `NUKLAIN_OFFLINE=1`, CLI `--offline`, or UI Settings toggle.
  2. Enforce a single `ensure_network_allowed(url, purpose)` guard inside `connectors` and outbound HTTP clients (`httpx`/`urllib`), raising a clear `OfflineModeBlockedError` listing the local cache/fixture fallback.
  3. Show a crisp status-bar badge (`Offline` / `Online`) in the Workbench UI that toggles `strict_offline` via `PATCH /api/ui/settings`.
- **Verification:** Unit tests mocking `httpx` verifying zero outbound socket/client calls when `strict_offline=True`, while local cached fixtures and `127.0.0.1` loopback endpoints still work when `allow_loopback_llm=True`.

#### 1.4 Wet-Lab Bench Calculator & Reaction Mix Builder (`nkl calc` / `bench_calc`) — **M**
- **Goal & Inspiration:** Eliminate constant browser jumps to NEBioCalculator and BenchAid (`reactor_cli.py`, `complex_cli.py`).
- **Target Files:**
  - New 5-file tool: `packages/core/src/nuklain/tools/bench_calc/` (`manifest.toml`, `README.{md,html}`, `schema.py`, `tool.py`, `tests/`)
  - CLI command: `nkl calc` (wired via registry)
  - UI drawer/modal accessible from `Tools → Bench Calculator…` and `Ctrl+K`
- **How to Implement:**
  1. Support actions:
     - `mass_pmol`: dsDNA/ssDNA/RNA length (bp/nt) + ng ↔ pmol using exact molecular weight constants (617.96 g/mol/bp dsDNA + configurable override).
     - `assembly_mix`: Gibson / HiFi / Golden Gate / sticky- or blunt-ligation insert:vector molar ratio → ng and µL pipetting table (accepting `construct_id` / fragment handles directly from `.nkl` records or `HistoryNode` products!).
     - `pcr_master_mix`: reaction count + overage % (default 10%), polymerase buffer, dNTPs, primers, template, DMSO, nuclease-free water.
     - `oligo_resuspend`: dry nmol → target stock µM volume + working dilution table.
     - `dilution`: $C_1 V_1 = C_2 V_2$ and multi-step serial dilutions.
     - `protein_complex`: multi-subunit stoichiometry using MWs pulled from `protein_props` or FASTA/CDS features.
     - `buffer_recipe`: common lab buffers/antibiotic stocks from a curated `configs/lab_recipes.toml`.
  2. Emit both structured JSON (for MCP/Fred) and formatted Markdown/TSV pipetting checklists with exact units.
- **Verification:** Gold-value unit tests comparing calculations against published reference equations (e.g., 1000 bp dsDNA 1 pmol ≈ 617.96 ng; 3:1 molar ratio for 5 kb vector + 1 kb insert; overage arithmetic; `protein_complex` equimolar masses) plus end-to-end test resolving fragment lengths from `.nkl` constructs.

#### 1.5 ApE (`.ape`) Format Support & Boolean Lab-Freezer Enzyme Filters — **S**
- **Goal & Inspiration:** ApE compatibility and instant freezer-box enzyme filtering (ApE, pStash).
- **Target Files:**
  - `packages/core/src/nuklain/io/genbank.py` & `packages/core/src/nuklain/io/dispatch.py`
  - `packages/core/src/nuklain/tools/convert/schema.py` & `tool.py`
  - `packages/core/src/nuklain/tools/enzyme_info/tool.py` & `configs/enzymes/`
  - `packages/ui/src/components/sequence/digest_bar.ts`
- **How to Implement:**
  1. Register `.ape` extension as a GenBank dialect in `io/dispatch.py` preserving ApE-specific feature qualifiers (`ApEinfo_fwdcolor`, `ApEinfo_revcolor`, `ApEinfo_label`, `ApEinfo_graphicformat`) and mapping `color` cleanly on round-trip import/export.
  2. Add Boolean enzyme filtering to `enzyme_info` / `digest` (`cuts_all`, `non_cutters_in` for backbone vs. insert screening) plus a user-editable `lab_freezer_enzymes.txt` preset in `configs/enzymes/`.
  3. Add a compact filter bar in `digest_bar.ts`: *"Unique in Vector"*, *"Does Not Cut Insert"*, *"In My Freezer"*.
- **Verification:** Round-trip `.ape` → `.nkl` → `.ape` test preserving sequence, topology, origin-wrapping features, and `ApEinfo_fwdcolor`; Boolean filter test verifying exact set intersection/difference on multi-construct fixtures.

#### 1.6 Vendor Synthesis Complexity Pre-Screen & Auto-Repair Loop — **M**
- **Goal & Inspiration:** Twist / IDT gBlock & eBlock / GenScript synthesis rules + DNA Chisel constraint-based optimization.
- **Target Files:**
  - `configs/cloning_standards/synthesis_vendors.toml` (new, declarative thresholds)
  - `packages/core/src/nuklain/tools/seq_inspect/tool.py` (`audit_construct`)
  - `packages/core/src/nuklain/tools/codon_optimize/tool.py`
  - `packages/core/src/nuklain/tools/cloning_strategy/tool.py`
- **How to Implement:**
  1. Encode vendor profiles (`twist_clonal`, `twist_fragment`, `idt_gblock`, `idt_eblock`, `genscript_gene`) in TOML: global GC bounds, local 50-bp/100-bp GC extremes, max homopolymer length, direct/inverted repeat length & Tm, terminal 5'/3' hairpins, and fragment length tiers.
  2. Add optional `vendor_profile` argument to `seq_inspect(action="audit_construct")` returning pass/fail/warning per rule plus offending `[start, end)` intervals.
  3. Add an optional `repair_for_vendor` iterative pass in `codon_optimize` that synonymously re-optimizes failing CDS windows (preserving 100% translated AA invariance) until vendor checks pass or `max_iters` is reached.
- **Verification:** Construct fixtures triggering each vendor rule (GC spike, repeat, homopolymer) verifying exact flagging and confirming `codon_optimize(repair_for_vendor=...)` reduces violations to zero while keeping identical translated protein sequence.

#### 1.7 Gateway (BP / LR) & TA / TOPO Cloning Modes — **M**
- **Goal & Inspiration:** SnapGene, OpenCloning, NEB legacy/academic cloning completeness.
- **Target Files:**
  - `configs/cloning_standards/att_sites.toml` (new: `attB1–B4`, `attP1–P4`, `attL1–L4`, `attR1–R4`, core recombination box)
  - `packages/core/src/nuklain/tools/recombine/` (new 5-file tool) or new actions in `ligation`
  - Two TOML wizards under `configs/wizards/` (`gateway_bplr`, `topo_ta_cloning`)
- **How to Implement:**
  1. Implement deterministic `attB × attP → attL + attR` (BP Clonase) and `attL × attR → attB + attP` (LR Clonase) recombination preserving orientation across multi-site Gateway (2-, 3-, 4-fragment), checking `ccdB` counterselection loss on the expression product, and generating `HistoryNode(op="gateway_bp" | "gateway_lr")`.
  2. Implement TA / TOPO capture (`3'-A` PCR overhang into linearized `3'-T` vector or blunt Zero-Blunt TOPO), outputting both sense and antisense candidate products with diagnostic orientation primers.
  3. Expose in CLI, MCP, and `cloning_strategy` fallback solver.
- **Verification:** Unit tests verifying exact `att` junction sequences, multi-site LR product ordering, `ccdB` warning emission, and circular-origin invariance on both Gateway and TOPO products.

#### 1.8 CRISPR Silent PAM-Blocking HDR Donors & Base Editing (`CBE`/`ABE`) — **M**
- **Goal & Inspiration:** CRISPOR, BE-Hive, pStash.
- **Target Files:**
  - `packages/core/src/nuklain/tools/crispr_design/schema.py` & `tool.py`
  - `configs/features/crispr_elements.toml` (add base-editor window presets: `BE4max`, `ABE8e`, `evoAPOBEC1`, `SpRY-BE`)
  - `configs/wizards/crispr_hdr/`
- **How to Implement:**
  1. Extend `crispr_design` with `mode: "knockout" | "hdr" | "base_edit"`:
     - In `hdr` mode, given a target edit coordinate/allele and optional CDS annotation, automatically propose synonymous codon changes disrupting the PAM (`NGG`→`NAG`/`NGA`/etc., preferring non-cutting) or PAM-proximal seed positions (positions 1–5) while respecting host codon bias (`codon_tables.toml`) and avoiding forbidden cloning sites. Output complete ssODN (with strand-orientation advice) and dsDNA donor records.
     - In `base_edit` mode, scan targetable `C` (CBE: `C→T`) or `A` (ABE: `A→G`) bases inside each editor's activity window (e.g., positions 4–8 of spacer), rank guides by desired edit vs. bystander edits, and compute exact codon/amino-acid consequences (silent/missense/nonsense/start-loss/splice) using `nuklain.tools.translate.codon_tables`.
- **Verification:** Test cases verifying: (a) PAM-blocking HDR donors never alter the intended protein sequence outside the desired edit, (b) CBE/ABE correctly classify pure vs. bystander-containing windows and exact stop-codon introduction (`CAG`/`CAA`/`CGA`/`TGG` on reverse strand), and (c) origin-wrapping circular loci match rotated inputs.

---

### Tier 2 — Major Differentiating Wet-Lab & Editing Features

#### 2.1 Offline Sanger CRISPR Indel Deconvolution (ICE / TIDE-Style) — **L**
- **Goal & Inspiration:** Synthego ICE, TIDE/TIDER, DECODR, Tracy.
- **Target Files:**
  - `packages/core/src/nuklain/tools/align/crispr_quant.py` (new module, invoked via `align` `action="deconvolve_indels"` or dedicated tool)
  - `packages/ui/src/components/sequence/trace_alignment_viewer.ts`
- **How to Implement:**
  1. Reuse NuklAIn's existing ABIF 4-channel trace reader (`io/abif.py`) and Mott trimming to align a wild-type (control) `.ab1` trace and an edited `.ab1` trace upstream of the sgRNA cut site.
  2. Downstream of the cut window, construct the shifted trace design matrix $X$ representing indel offsets $k \in [-20, +20]$ bp (or configurable range) from the WT peak profile across all 4 fluorescence channels, and solve bounded non-negative least squares (`min ||X w - y||_2^2, w >= 0`) using a clean pure-Python/NumPy-free active-set or projected coordinate-descent NNLS solver (so no extra heavy dependency is required!).
  3. Report per-indel percentage, total editing efficiency (%), out-of-frame knockout score (%), $R^2$ goodness-of-fit, WT baseline contamination, and QC warnings for low trace quality or poor alignment before the cut site.
  4. Render an inline SVG indel-spectrum bar chart and fit-residual plot in `trace_alignment_viewer.ts`.
- **Verification:** Synthetic 4-channel ABIF trace fixtures mixing known indel proportions (e.g., 50% WT + 30% `-1 bp` + 20% `+1 bp`, plus noisy traces and negative controls 100% WT), asserting recovered frequencies within ±5% absolute error and $R^2 \ge 0.90$ on clean mixtures.

#### 2.2 Interactive Sanger Trace Editing & Plasmidsaurus `.zip`/API Ingest — **M**
- **Goal & Inspiration:** SnapGene 8.2, ApE, Tracy, BenchAid (`plasmidsaurus_cli.py`).
- **Target Files:**
  - `packages/ui/src/components/sequence/trace_alignment_viewer.ts`
  - `packages/core/src/nuklain/daemon/routes/files_sequences.py`
  - `packages/core/src/nuklain/tools/connectors/tool.py` (Plasmidsaurus `.zip` local importer + opt-in API fetch guarded by Strict Offline Mode)
- **How to Implement:**
  1. Upgrade `trace_alignment_viewer.ts` so users can drag left/right quality-trim handles, click a trace base to override its IUPAC call (stored as a non-destructive edit overlay), jump directly between mismatches / double-peak alerts, and click **"Apply Consensus Edit"** to commit a validated `HistoryNode` on the reference construct.
  2. Add a local Plasmidsaurus/whole-plasmid Nanopore `.zip` archive unpacker that automatically locates `.fasta`/`.fastq`/`.gbk` outputs and invokes `align(action="verify_plasmid")` with circular permutation recovery and a clear PASS/FAIL diff card.
- **Verification:** UI test covering trim handle adjustment, manual base override state, mismatch jump cycling, and commit payload; Python test ingesting a synthetic Plasmidsaurus `.zip` archive containing a rotated plasmid FASTQ with 1 known SNP and verifying exact coordinate reporting.

#### 2.3 Workspace-Wide Centralized Primer DB, Local Construct Vault & Multi-File Table — **L**
- **Goal & Inspiration:** SnapGene 8.1–9.0 headline upgrades, TeselaGen part reuse, pStash vault.
- **Target Files:**
  - New package `packages/core/src/nuklain/vault/` (`index.py` managing `.nuklain/vault.db` SQLite FTS5/indexed tables, `search.py`, `primer_reuse.py`)
  - CLI: `nkl vault index|search|primers|table`
  - `packages/core/src/nuklain/tools/primer_design/tool.py` & `campaign_run/tool.py` (optional `check_vault_primers=True`)
  - UI: Workspace Vault panel (Multi-File Info Table + Live Sequence/Feature/Primer Search + Bulk Annotate)
- **How to Implement:**
  1. Index all workspace sequence files (`.nkl`, `.dna`, `.gb`, `.ape`, `.fasta`) incrementally by SHA-256 hash storing metadata (`name`, `length`, `topology`, `resistance_markers`, `features`, `primers`, `modified_at`).
  2. Support exact/reverse-complement subsequence search, feature-name FTS search, and primer lookup across the entire lab folder in milliseconds.
  3. Wire `primer_reuse.py` into `primer_design` and `campaign_run` so NuklAIn flags matching oligos already sitting in the lab's primer database before recommending a new vendor order.
- **Verification:** Tests indexing 50+ mixed-format constructs, asserting incremental re-index skips unchanged hashes, reverse-complement subsequence search finds hits across circular origins, and `primer_design` reuses an exact matching vault primer.

#### 2.4 Prime Editing (`pegRNA` + PE3/PE3b) & Cas12a Multiplex Array Designer — **M**
- **Goal & Inspiration:** PrimeDesign, PRIDICT, CRISPick.
- **Target Files:**
  - `packages/core/src/nuklain/tools/crispr_design/prime_edit.py` & `multiplex.py`
  - `packages/core/src/nuklain/tools/crispr_design/schema.py` & `tool.py`
- **How to Implement:**
  1. Given a desired substitution, small insertion, or deletion and a flanking window: locate SpCas9 `NGG` nicking spacers, compute reverse-complement **PBS** (default 10–15 nt) and **RT template** (covering edit + 7–15 nt homology), screen against poly-T terminators and PBS–RT scaffold complementarity, optionally append `tevopreQ1`/`tmpknot` epegRNA 3'-stability motifs, and pick **PE3 / PE3b** secondary nicking guides (preferring PE3b edit-specific nicking when feasible).
  2. Add Cas12a crRNA array builder outputting ordered Golden Gate/Gibson-compatible multiplex repeat-spacer oligos.
- **Verification:** Verify exact reverse-complement PBS+RTT sequences recreate the intended edited locus upon in-silico reverse transcription for SNP, insertion, and deletion test cases, plus circular-origin invariance.

#### 2.5 RT-qPCR (SYBR / TaqMan + Exon-Exon Junction) & Isothermal (LAMP/RPA) Primers — **M–L**
- **Goal & Inspiration:** NCBI Primer-BLAST, IDT OligoAnalyzer, PrimerExplorer.
- **Target Files:**
  - `packages/core/src/nuklain/tools/primer_design/` (new modes `qpcr_sybr`, `qpcr_taqman`, `lamp`, `rpa`)
- **How to Implement:**
  1. **`qpcr_sybr` / `qpcr_taqman`:** Restrict amplicons to 70–200 bp, enforce Primer3 thermodynamic bounds (60 °C primers, 68–70 °C TaqMan internal probe with no 5'-G and C ≥ G), and accept optional GFF3/Ensembl exon boundary intervals to require at least one primer spanning an exon-exon junction (or flanking a large intron).
  2. **`lamp`:** Design 4 core primers (`F3`, `B3`, `FIP = F1c+F2`, `BIP = B1c+B2`) plus optional loop primers (`LF`, `LB`) with region spacing/GC/Tm constraints.
  3. **`rpa`:** Design 30–35 nt primers targeting 100–250 bp amplicons avoiding excessive hairpins and low-complexity tails.
- **Verification:** Test fixtures with multi-exon transcript annotations asserting junction-spanning qPCR primer placement, no 5'-G on TaqMan probes, and exact `FIP`/`BIP` composite sequence construction for LAMP.

#### 2.6 Genome-Wide Primer & gRNA Off-Target Specificity Screening — **L**
- **Goal & Inspiration:** Primer-BLAST, CRISPOR, CHOPCHOP, Benchling.
- **Target Files:**
  - `packages/core/src/nuklain/tools/connectors/tool.py` (optional remote Primer-BLAST hook, gated by Strict Offline Mode)
  - New `packages/core/src/nuklain/tools/primer_design/offtarget.py` & `crispr_design/offtarget.py`
- **How to Implement:**
  1. Support local indexed reference genomes via optional external binaries (`blastn`, `minimap2`, or `bowtie2`) discovered cleanly on `PATH`, falling back to NuklAIn's pure-Python k-mer pigeonhole seed index for smaller genomes (bacterial chromosomes/plasmids).
  2. Compute exact primer-pair amplicon predictions (oriented pairs within max product size) and CFD/mismatch-weighted gRNA off-target scores with genomic coordinates and overlapping annotated genes.
- **Verification:** Unit tests on a synthetic multi-contig bacterial genome fixture asserting detection of exact and 1–2 mismatch off-target amplicons/sites, clean graceful fallback when optional binaries are absent, and Strict Offline Mode enforcement for remote Primer-BLAST.

#### 2.7 DMS / Site-Saturation Mutagenesis Library Designer (`NNK`/`NNS`/`22c-trick`/DIMPLE) — **M**
- **Goal & Inspiration:** DIMPLE, Kille et al. 22c-trick, Twist oligo pools.
- **Target Files:**
  - New 5-file tool `packages/core/src/nuklain/tools/dms_library/`
  - Optional hook from `configs/wizards/mutagenesis_3d/` and `campaign_run`
- **How to Implement:**
  1. Accept a target CDS + residue range (or binding-pocket residue list from `structures_3d`) and scheme (`NNK`, `NNS`, `22c_trick` using `NDT`/`VMA`/`TGG` for 22 codons encoding all 20 AAs with zero stops, or `single_codon_per_aa` host-optimized oligo pools).
  2. Emit vendor-ready primer/oligo-pool TSVs, library size & 95%/99% colony-screening coverage calculator ($N = -\ln(1-P) \cdot M$ for uniform pools), and optional Golden Gate tiling fragments for long genes (DIMPLE-style).
- **Verification:** Assert exact codon coverage (all 20 amino acids present, 0 stop codons for `22c_trick` and `single_codon_per_aa`), frame preservation across every variant, and exact deterministic TSV output.

---

### Tier 3 — Protein/3D & Visual Workbench Upgrades

#### 3.1 Bundled Offline WebGL Mol\* Viewer + Live 3D Feature/Mutation Painting — **M**
- **Goal & Inspiration:** Benchling Model Hub, UGENE, RCSB Mol\*.
- **Target Files:**
  - `packages/ui/src/components/sequence/molstar_viewer.ts`
  - `packages/ui/package.json` & `packages/ui/scripts/build_dist.ts`
  - `scripts/build_package.py` & `scripts/build_standalone.py`
- **How to Implement:**
  1. Bundle either a self-contained Mol\* build or lightweight `3Dmol.js` asset under `packages/ui/dist/vendor/` (respecting offline builds and reasonable wheel size; keep the existing Canvas fallback if WebGL is unavailable).
  2. Paint pLDDT confidence (AlphaFold/Boltz convention), annotated domains, active sites, `audit_construct` liabilities, and selected 1D residues directly onto the 3D cartoon/surface with bidirectional hover/click sync.
- **Verification:** Offline UI build check verifying no remote CDN `<script>` dependency, bundle-size budget check, and Node/E2E test confirming 1D↔3D residue selection round-trips cleanly.

#### 3.2 UniProt / InterPro / Pfam / SignalP / TM Auto-Annotation Sync — **M**
- **Goal & Inspiration:** InterProScan, UniProt REST, SignalP 6.0, DeepTMHMM.
- **Target Files:**
  - `packages/core/src/nuklain/tools/connectors/tool.py`
  - `packages/core/src/nuklain/tools/annotate/tool.py`
- **How to Implement:**
  1. Extend `connectors` with cached `interpro` domain lookups (plus optional SignalP/TM heuristic offline fallback via Kyte-Doolittle hydropathy + von Heijne-like N-terminal hydrophobic signal heuristics clearly tagged as `predicted_heuristic`).
  2. Project amino-acid ranges `[aa_start, aa_end)` accurately back onto plasmid CDS nucleotide intervals `[start, end)` (handling `-1` strand and origin-wrapping CDSs via `CircularInterval`) as typed `Feature` annotations linked to `structures_3d`.
- **Verification:** Fixture-backed offline tests for `+1`, `-1`, and origin-wrapping CDSs verifying exact `3 * aa_offset` nucleotide projection and Strict Offline Mode fallback behavior.

#### 3.3 Standalone Interactive HTML Plasmid Share-Card Export — **S–M**
- **Goal & Inspiration:** Plasmidsaurus / pLannotate standalone `.html` maps, SeqViz.
- **Target Files:**
  - `packages/core/src/nuklain/tools/render_figure/` (add `format="html"`)
  - `packages/ui/src/components/shell/menu_bar.ts` (`File → Export Interactive HTML Map…`)
- **How to Implement:**
  1. Emit a **single zero-external-dependency `.html` file** containing an embedded SVG circular/linear plasmid map, vanilla inline JS for hover tooltips, zoom/pan, searchable feature/primer table, `audit_construct` QC badge, and cloning pedigree summary.
  2. Escape all user metadata safely against XSS and preserve the footer attribution line.
- **Verification:** Test opening the generated HTML string in Node/Playwright with zero network requests, verifying XSS escaping of `<script>` in feature labels and interactive feature filtering.

#### 3.4 Protein Developability, Solubility & Antibody/VHH Numbering Module — **M–L**
- **Goal & Inspiration:** Geneious Biologics 2025–26, CamSol, Protein-Sol, ANARCI/AbNumber.
- **Target Files:**
  - `packages/core/src/nuklain/tools/protein_props/schema.py` & `tool.py`
- **How to Implement:**
  1. Add pure-Python **developability liability scanning** (100% offline): deamidation (`NG`, `NS`), isomerization (`DG`, `DS`), oxidation (`M`, `W`), N-glycosylation (`N-X-S/T`, `X≠P`), unpaired cysteines, clipping (`DP`), and sliding hydropathy/charge/aggregation-prone window scores.
  2. Add an optional `anarci` plugin hook (degrading gracefully if absent) for IMGT/Kabat/Chothia CDR1–3 annotation on scFv/VHH/mAb chains.
- **Verification:** Unit tests on known peptide motifs verifying exact 1-based residue positions and graceful handling when optional `anarci` is not installed.

#### 3.5 SnapGene 9 / Geneious UI Polish (Map Rotation, Multi-Insertion Cloning, Side-by-Side Diff) — **M**
- **Goal & Inspiration:** SnapGene 9.0, Geneious Prime 2025–26.
- **Target Files:**
  - `packages/ui/src/components/sequence/circular_map.ts`
  - `packages/core/src/nuklain/tools/gibson/tool.py` & `golden_gate/tool.py`
  - `packages/ui/src/components/sequence/` (new side-by-side construct diff view backed by `align`)
- **How to Implement:**
  1. Add visual origin rotation / "Set Origin Here" (both view-only and committed `HistoryNode` coordinate rotation) in `circular_map.ts`.
  2. Support multi-locus simultaneous insertion points in `gibson` / `golden_gate` (`inserts_by_locus`) so one reaction inserts 2+ cassettes at distinct cut sites.
  3. Add a compact side-by-side construct diff panel highlighting SNPs, indels, added/deleted features, and CDS AA changes.
- **Verification:** Origin rotation invariance test confirming identical circular digest/translation after rotation; multi-locus assembly test producing exact expected plasmid; UI diff view rendering test.

#### 3.6 Local Physical Inventory & Freezer Box Map — **M–L**
- **Goal & Inspiration:** Scispot, Benchling, JBEI-ICE.
- **Target Files:**
  - Extend `packages/core/src/nuklain/vault/` (tables: `boxes`, `slots`, `stocks`, `oligo_tubes`)
  - UI Freezer Box Grid view (`9×9` / `96-well` matrix) with CSV/TSV import-export
- **How to Implement:**
  1. Link `.nkl` construct IDs and vault primers to physical coordinates (`Box-3:C4`), strain genotype, antibiotic resistance, concentration, volume, and date/owner notes.
  2. Keep everything strictly local in `.nuklain/vault.db` with atomic JSON/CSV backup export.
- **Verification:** CRUD + CSV round-trip unit tests including duplicate-slot conflict rejection and construct-to-stock linkage lookups.

---

### Tier 4 — Strategic Ecosystem & Biofoundry Moonshots

#### 4.1 Liquid-Handler Export (Opentrons OT-2/Flex & Beckman Echo Picklists) — **L**
- **Goal & Inspiration:** Plateo, DNA Cauldron, Opentrons Python Protocol API v2, Echo acoustic CSV picklists.
- **Target Files:**
  - `packages/core/src/nuklain/tools/campaign_run/` (`[automation]` section in `.nklplan.toml`)
- **How to Implement:**
  1. Compute dead-volume-aware source/destination transfer plans from `.nklplan.toml` assembly reactions.
  2. Emit validated **Echo CSV picklists** (2.5 nL droplet rounding) and standalone **Opentrons API v2 Python scripts** + SVG deck layout diagrams, honoring tip/volume bounds and reagent plate maps.
- **Verification:** Validate transfer conservation (total aspirated == total dispensed + dead volume), droplet rounding, and syntax-check/dry-run generated Opentrons scripts.

#### 4.2 Pluggable Co-Folding Connectors (`Boltz-2` / `Chai-1` / `ESMFold`) — **L**
- **Goal & Inspiration:** Benchling Model Hub (2025–2026), Boltz-2, Chai-1, ESMFold.
- **Target Files:**
  - `packages/core/src/nuklain/tools/connectors/` (new `fold` provider interface) + `configs/folding.toml`
- **How to Implement:**
  1. Define a pluggable backend protocol supporting local CLI/GPU subprocesses (e.g., user-installed `boltz` / `chai`) or self-hosted HTTP servers (respecting Strict Offline Mode for remote hosts).
  2. Save output `.cif`/`.pdb` + pLDDT/PAE metadata into the workspace and attach a `Structure3DRef` automatically to the source `.nkl` CDS for immediate viewing in `molstar_viewer.ts`.
- **Verification:** Mocked subprocess and HTTP adapter tests verifying schema validation, pLDDT extraction, `.nkl` `Structure3DRef` attachment, and Strict Offline Mode gating.

#### 4.3 Amplicon NGS Editing & Pool QC (CRISPResso2-Style) — **L–XL**
- **Goal & Inspiration:** CRISPResso2, Geneious FastQC tab.
- **Target Files:**
  - New 5-file tool `packages/core/src/nuklain/tools/amplicon_quant/`
- **How to Implement:**
  1. Stream FASTQ reads (paired-end optional) with Phred QC filtering, align against the reference amplicon window centered on the sgRNA/base-edit/HDR site, classify reads (`WT`, `NHEJ_indel`, `HDR`, `base_edit`, `ambiguous`), and emit allele frequency TSV + summary HTML/SVG plot.
- **Verification:** Synthetic FASTQ datasets with exact ground-truth allele mixtures asserting exact classification counts and deterministic output.

#### 4.4 Open Standards & ELN Bridges (`SBOL3` / `SynBioHub`, `eLabFTW`, `Protocols.io`) — **L**
- **Goal & Inspiration:** SynBioHub, OpenCloning + eLabFTW, Protocols.io.
- **Target Files:**
  - `packages/core/src/nuklain/io/sbol3.py` (JSON-LD/RDF subset for parts/designs)
  - `packages/core/src/nuklain/tools/connectors/` (`synbiohub`, `elabftw` opt-in API adapters)
  - `packages/core/src/nuklain/history/protocol.py` (Protocols.io JSON export)
- **How to Implement:**
  1. Keep API credentials strictly in OS keyring / env vars (never in repo/config files) and enforce Strict Offline Mode.
  2. Map `.nkl` constructs and `HistoryNode` wet-lab protocols cleanly onto eLabFTW experiment payloads (high adoption in European/Swiss academia) and SBOL3 `Component`/`Sequence` entities.
- **Verification:** Offline fixture tests covering SBOL3 export/import round-trip, Protocols.io JSON schema validation, and mocked eLabFTW API request construction with secret redaction.

#### 4.5 Opt-In Biosafety Screening Gate & Expanded `nkl fred-bench` — **M–L**
- **Goal & Inspiration:** IGSC screening practices, LatchBio `benchmarks.bio`, SeqBench-GPT verification gates.
- **Target Files:**
  - `packages/core/src/nuklain/agent/guards.py` & `scripts/bench_fred_tasks.py`
- **How to Implement:**
  1. Add an opt-in pluggable sequence-screening hook (disabled or local-manifest-only by default, zero telemetry) invoked prior to vendor order exports.
  2. Expand `nkl fred-bench` with new multi-step tasks exercising `codon_optimize`, `sequencing` primer-walk, `audit_construct`, `bench_calc`, and `crispr_design` base/HDR editing, tracking tool-call efficiency and zero guard regressions.
- **Verification:** Mock screening hook tests (pass/flag/block behaviors) and deterministic benchmark-harness unit tests.

---

## 5. Recommended Phased Release Roadmap

### Release `v0.3.0` — "Zero-Jump Everyday Bench & Vault"
*Goal: Eliminate the top daily reasons wet-lab biologists leave NuklAIn, lower switching friction from SnapGene/ApE, and drive organic sharing.*
1. **Track A (UI & Onboarding — Quick Wins):** `1.1` (`codon_optimize` & `sequencing` UI modals) → `1.2` (`nkl mcp install` + `LAB.md`) → `1.3` (Strict Offline Mode).
2. **Track B (Bench Math & Cloning Completeness):** `1.4` (`bench_calc` / `nkl calc`) → `1.5` (`.ape` + lab-freezer Boolean enzyme filters) → `1.6` (vendor synthesis complexity + auto-repair) → `1.7` (Gateway BP/LR & TA/TOPO).
3. **Track C (Vault, Traces & Sharing):** `3.3` (Standalone Interactive HTML Share-Cards) → `2.2` (Editable Sanger traces + Plasmidsaurus `.zip` ingest) → `2.3` (SQLite Primer DB & local construct vault).

### Release `v0.4.0` — "Precision Editing & 1D↔3D Protein Engineering"
*Goal: Deliver flagship scientific capabilities unmatched by legacy local desktop plasmid editors.*
1. **Track A (Precision Genome Editing):** `1.8` (silent PAM-blocking HDR + CBE/ABE base editing) → `2.4` (Prime Editing `pegRNA` + Cas12a multiplex) → `2.1` (Offline Sanger ICE/TIDE indel deconvolution) → `2.6` (genome-wide off-target screening).
2. **Track B (1D↔3D Protein Engineering):** `3.1` (bundled offline WebGL Mol\* + 3D painting) → `3.2` (UniProt/InterPro/SignalP/TM auto-annotation) → `2.7` (DMS / `22c-trick` libraries) → `3.4` (protein developability & antibody CDRs).
3. **Track C (Ecosystem & Scale):** `2.5` (qPCR/TaqMan & LAMP/RPA) → `3.5` (map rotation, multi-locus insertion, diff view) → `3.6` (freezer box inventory) → `4.1`–`4.5` (Opentrons/Echo, Boltz-2/ESMFold, amplicon NGS, SBOL3/eLabFTW, biosafety/benchmarking).

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
