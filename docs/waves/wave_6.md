# Wave 6 Implementation Record — Smart Wet-Lab Cloning, Multi-Stage Entry Vectors, Sanger/Alignment, Bio-Connectors, Calibrated Fred Skills & UI Polish

[Development Progress Dashboard](../dev_history/progress.md) · [Wave 6 Plan](../dev_history/wave6_plan.md) · [Multi-Stage Cloning Guide](../multistage_cloning_guide.md) · [Agentic & MCP Guide](../agentic_mcp_guide.md) · [Architecture & Swarm Plan](../dev_history/plan.md) · [Wave 0 Record](wave_0.md) · [Wave 1 Record](wave_1.md) · [Wave 2 Record](wave_2.md) · [Wave 3 Record](wave_3.md) · [Wave 4 Record](wave_4_ui.md) · [Wave 5 Record](wave_5.md) · [Repository README](../../README.md)

---

## 1. Wave 6 Summary & Six Core Pillars

Wave 6 resolves all ten empirical live-testing diagnostics (`W6-DIAG-01`–`W6-DIAG-10` documented in [Wave 6 Plan](../dev_history/wave6_plan.md)) and extends **NuklAIn** across **six unified pillars**, verified end-to-end across **41** dedicated Wave 6 unit/E2E tests (`B16`–`B22`), **31** Node TypeScript UI tests, the 3-viewport WCAG visual audit (`nkl ui audit`), and **380** total passing repository tests:

| Pillar | Scope | Primary Modules / Configs |
| :--- | :--- | :--- |
| **1. Smart Wet-Lab Cloning, PCR `Tm`/`Ta` & Multi-Stage Entry Vectors** | Authoritative REBASE DB (`623` enzymes) + `enzyme_info` + `GET /api/enzymes`; 2–8 part `soe_pcr` + wizard; 2–8 part `gibson` + 50 °C hairpin & >=16 bp repeat checks; full PCR `Tm`/`Ta`/DMSO/5'-OH physics; silent `seq_edit(operation="silent_site")` domestication/watermarks; `cloning_strategy` + `multistage_entry_vector` wizard + [guide](../multistage_cloning_guide.md); `suggest_diagnostic` gel ranker; quantitative `history/protocol.py` + `.tsv`/`.csv` oligo exports | `tools/{enzyme_info,soe_pcr,cloning_strategy}/`, `tools/{digest,pcr,gibson,ligation,seq_edit}/`, `configs/features/linkers_tags.toml`, `configs/wizards/{soe_pcr,multistage_entry_vector,gibson_hifi}/`, `history/protocol.py` |
| **2. Primer Design v2 (`primer_design`)** | Template-wide 8-bp 3'-anchor off-target screening, scored 3'-pentamer `end_stability_dg` + chimeric 5'-tail snapback checks, selectable `"nuklain_thal"` / `"primer3_core"` engines, auto 5' RE clamps, and N×N `check_pool` QC | `packages/core/src/nuklain/tools/primer_design/{schema,thermo,tool}.py` |
| **3. Sequence Alignment, Classic `.ab1` + Nanopore QC & Bio-Connectors** | Circular/strand-aware `align` (`pairwise`, `msa`, `verify_plasmid`), `io/abif.py` (`FWO_1` `DATA9–12` + Mott trim + >=25% double-peak alerts), `.ab1`/`.abi`/`.scf`/`.fastq` I/O & upload, **36** bundled vectors (`configs/vectors/`), `addgene`, `ncbi` `esearch`/locus `efetch`, `ensembl` REST, and `<1 s` offline `local_blast` | `packages/core/src/nuklain/io/abif.py`, `tools/align/`, `tools/connectors/`, `configs/vectors/` |
| **4. Workbench UI Contrast, Selection Gestures, 10 bp Auto-Fit & Trace Strip** | WCAG >=4.5:1 `pickContrastingTextColor` + normalized `#ffffff`/`#ffff00` SnapGene fills/borders, curved arc text & `leader` callouts, non-overlapping Linear pills, pointer-capture drag, Feature->Feature & Primer->Primer & universal `Shift+Click` (`Alt+Drag` rotation), Live Selection Mini-HUD, `Map -> Sequence` auto-scroll, `"Auto Fit (10 bp)"` `ResizeObserver`, interactive `[site_start, site_end)` enzyme track, PCR `Ta`/`DMSO` bar, `TraceAlignmentViewer`, and `context_menu.ts` fixes | `packages/ui/src/state/{selection_math,store}.ts`, `packages/ui/src/viewers/{circular_map,linear_map,sequence_editor,trace_alignment_viewer}.ts`, `packages/ui/src/components/` |
| **5. Progressive Fred Skills, Calibrated Guards & Qwen Sampling** | Streamlined `fred_system.md` + **8** `configs/skills/*/SKILL.{md,html}` playbooks via `load_skill`, 3,000-char sliding-window 48-char n-gram + >=0.85 Jaccard `ReasoningLoopGuard` across `<think>`, prose, and `synthesis`, `ToolCycleGuard`, `chunk_stall_timeout_s`, and `LLMProfile` `top_p`/`presence_penalty`/`extra_body` tuned for Qwen3.6/3.8 | `configs/skills/*/SKILL.md`, `configs/prompts/fred_system.md`, `configs/llm_profiles.toml`, `packages/core/src/nuklain/agent/{fred,guards,skills}.py` |
| **6. External CLI Agents (`opencode`/`agy`), Streamable HTTP `/mcp` & `nkl agent doctor`** | Spec-compliant `/mcp` (`Mcp-Session-Id`, `GET` SSE/JSON, `DELETE`), `OPENCODE_CONFIG_CONTENT` named-agent `permission`/`tools` + `--format json` parser, `nkl-agy-bwrap.sh` `~/.gemini/config/mcp_config.json` merge + writable OAuth / D-Bus / `GEMINI_API_KEY` + `--output-format stream-json`, `<1 s` `AgentAuthRequired` abort, `nkl agent doctor`, & UI Connection/Login Setup modal | `daemon/server.py`, `agents/{doctor,runner,schema}.py`, `scripts/agents/nkl-{agy,opencode}-bwrap.sh`, `cli/commands_core.py` |

---

## 2. Wet-Lab Cloning, PCR Physics, Strategy & Quantitative Protocols

- **Unified REBASE Commercial DB & `enzyme_info` (`packages/core/src/nuklain/tools/enzyme_info/` · `nkl enzyme-info`):**
  - `digest/enzymes.py` merges `Bio.Restriction.CommOnly` (**623** commercial enzymes) with curated flank, clamp, buffer %, methylation, and compatibility metadata in `configs/enzymes/rebase_commercial.toml`, exposed across `all` (**623**), `common` (**62**), `unique` (**623**), `six_cutters` (**322**), and `type_iis` (**108**) presets on `GET /api/enzymes`.
  - `enzyme_info` implements `lookup`, `search_motif`, `compatible_ends` (with hybrid scar detection e.g. `BamHI`+`BglII` -> `GGATCT`), `isoschizomers`, `non_cutters`, `unique_cutters`, and `flank_check`.
- **PCR `Tm`/`Ta` Physics & Terminal End Tracking:**
  - `configs/cloning_standards/polymerases.toml` and `pcr` implement polymerase-specific `recommended_ta_c` rules, `-0.6 °C / % DMSO` shifts, cycling parameters, `tm_tolerance_c` warnings, and 5'-OH (`phosphorylated=False`) / 3'-A terminal end metadata recorded in `HistoryNode.params` (`left_end`/`right_end`).
  - `digest` warns when cutting linear DNA within `< min_5prime_flank_bp` (e.g., `NdeI` `< 7 bp`), `primer_design` auto-prepends REBASE 5' clamps + optional `in_frame` spacers, and `ligation` rejects unphosphorylated 5'-OH amplicons against rSAP-dephosphorylated vectors with explicit `T4 PNK` / RE digestion remediation and `DpnI` circular-template advisories.
- **2–8 Fragment `soe_pcr`, `gibson` v2 & `silent_site` Domestication:**
  - `soe_pcr` (`nkl soe-pcr`) + `configs/wizards/soe_pcr/` assemble 2–8 fragments with `configs/features/linkers_tags.toml` linkers/proteases/tags (`GGGGS`, `GGGGS2`, `GGGGS3`, `EAAAK2`, `GSG`, `TEV`, `HRV_3C`, `Factor_Xa`, `His6`..`mCherry`), 2N cross-dimer checks, Stage 1/2 simulation, merged CDS frame checks, virtual gel lanes, and vendor `.tsv`/`.csv` oligo sheets.
  - `gibson` v2 + `configs/wizards/gibson_hifi/` expand to 2–8 ordered parts (`dsdna`, `pcr`, `gblock`, `ssdna_oligo`), 50 °C ssDNA junction hairpin screening (`ΔG < -4.0 kcal/mol`), >=16 bp internal repeat collision detection, and NEB HiFi kinetics (`15 min`/`1:2` for 2–3 parts vs `60 min`/`1:1` for 4–8 parts).
  - `seq_edit(operation="silent_site")` performs synonymous CDS domestication (`BsaI`, `EcoRI`, etc.) and diagnostic restriction watermarking using E. coli / standard codon usage tables with guaranteed zero amino-acid change.
- **Multi-Stage Entry Vectors & Quantitative Protocols:**
  - `cloning_strategy` (`nkl strategy`) + `configs/wizards/multistage_entry_vector/` compare Direct 1-Stage, 2-Stage Entry Vector (`BsaI`/`SapI`/`BsmBI` with `sfGFP`/`lacZ` dropout and `<=35 nt` insert primers), and Hierarchical 2-Stage routes with `>60 nt` tier-jump economics and break-even $N^*$ calculation.
  - `digest(action="suggest_diagnostic")` ranks top diagnostic combinations with pre-populated `Uncut`, `Parental (-)`, `Wrong-Orientation (-)`, and `Positive (+)` control lanes, and `history/protocol.py` outputs numeric `Ta °C`, enzyme `opt_temp_c` sequential digests, `DpnI` notes, `pmol -> ng -> µL` pipetting tables, all excised bands, gel agarose %/ladder, and the 5 mandatory wet-lab controls.

---

## 3. Alignment, Sanger `.ab1`/Nanopore QC & Bio-Connectors

- **Classic Binary ABIF/SCF/FASTQ Support (`packages/core/src/nuklain/io/abif.py`):** Maps `FWO_1` dye wheel order dynamically onto `DATA9–12` trace channels, computes Mott Phred quality trimming bounds, flags >=25% secondary double peaks with IUPAC calls, attaches compact `__nkl_abif_trace` payloads without bloating `SequenceRecord.current.seq`, and registers `.ab1`/`.abi`/`.scf`/`.fastq` across `io/dispatch.py` and `/api/sequences/open`.
- **Standalone `align` Tool (`packages/core/src/nuklain/tools/align/` · `nkl align`):** Supports circular origin-wrapping & strand-aware `pairwise` alignment with CDS codon/frame impact classification (`synonymous`, `missense`, `nonsense`, `frameshift`), 2–50 sequence `msa` with conservation scores & IUPAC consensus, and `verify_plasmid` for both multi-read Sanger `.ab1` contigs and circularly permuted Nanopore `.fastq`/`.fasta` whole-plasmid assemblies.
- **Combined Bio-Connectors (`configs/vectors/` & `tools/connectors/`):** Ships **36** curated offline plasmid `.nkl` records in `configs/vectors/` (`vectors_index.toml`), `addgene` public + `ADDGENE_API_KEY` REST v1 support, `ncbi` `esearch`/`esummary`/sub-locus `efetch` preserving feature offsets, `ensembl` REST symbol/sequence/overlap lookup, and `<1 s` offline `local_blast` (`blastn`/`blastp`/`tblastn`/`blastx`/`tblastx`).

---

## 4. Workbench UI Polish, Fred Architecture & External CLI Agents

- **UI Contrast, Gestures, Wrapping & Traces (`packages/ui/`):**
  - `selection_math.ts` + `circular_map.ts` + `linear_map.ts` + `sequence_editor.ts` guarantee WCAG >=4.5:1 label contrast, pale/white SnapGene normalization (`#334155` slate border + tinted fill), curved arc labels, external `leader` callouts, and collision-free Linear enzyme pills.
  - Pointer-capture sequence drag preserves active DOM rows (`requestAnimationFrame` coalesced); Feature-to-Feature drag, Primer-to-Primer amplicon selection, and universal `Click` + `Shift+Click` work across Map/Linear/Sequence (`Alt+Drag` map rotation); `DockWorkspace` adds the Live Selection Mini-HUD (`bp`, `aa`, `GC%`, `Tm`) and `FredDockPanel` adds the dismissible `Active Selection` chip; `SequenceEditorViewer` adds `Map -> Sequence` auto-scroll, `"Auto Fit (10 bp)"` `ResizeObserver` wrapping, and clickable enzyme badges aligned over `[site_start, site_end)`.
  - `PrimerPcrBar` & `[pcr]` Settings expose Polymerase, `Ta (°C)` Auto/Manual, and `DMSO %`; `TraceAlignmentViewer` renders synchronized 4-color ABIF chromatograms with discrepancy stepping; all 3 `context_menu.ts` / `primer_pcr_bar.ts` regressions are resolved.
- **Fred Skills, Calibrated Guards & `opencode`/`agy` Integration:**
  - Compact `configs/prompts/fred_system.md` pairs with **8** progressive-disclosure playbooks under `configs/skills/*/SKILL.{md,html}` loaded via `load_skill`.
  - `ReasoningLoopGuard` (`3,000`-char sliding window, `48`-char n-grams, >=0.85 consecutive-sentence Jaccard across `<think>`, visible prose, and `synthesis`), `ToolCycleGuard`, and `chunk_stall_timeout_s` (`45.0s`) prevent runaway loops without false-tripping complex 25,000+ char cloning traces; `LLMProfile` forwards Qwen3.6/3.8 sampling presets (`temperature = 0.6`, `top_p = 0.95`, `extra_body = { top_k = 20, ... }`).
  - `/mcp` implements Streamable HTTP `Mcp-Session-Id` + `GET` SSE/JSON + `DELETE` lifecycle alongside `OPENCODE_CONFIG_CONTENT` named-agent `permission`/`tools`, `--format json` / `--output-format stream-json` NDJSON parsers, `nkl-agy-bwrap.sh` `~/.gemini/config/mcp_config.json` + writable OAuth / D-Bus / `GEMINI_API_KEY` handling, `<1 s` `AgentAuthRequired` abort, `nkl agent doctor` + `/api/agents/*/doctor`, and the UI Connection/Login Setup modal.

---

## 5. Verification Results (All 9 CI Gates Passing)

Executed cleanly after final edits using ``:

| Gate | Command / Scope | Observed Result |
| :---: | :--- | :--- |
| **1** | `generate_ts_schemas.py` & `typecheck_offline.ts` & `build_dist.ts` | **PASS** — `41` TS source files typechecked; `35` ESM JS modules built cleanly into `packages/ui/dist/` |
| **2** | `md_to_html.py` & `md_to_html.py --check` | **PASS** — All Markdown/HTML docs in sync |
| **3** | `check_attribution_and_docs.py` | **PASS** — Attribution, 5-file contracts (`25` tools), and zero-leak confidentiality clean |
| **4** | `ruff check packages/core/src tests scripts` | **PASS** — Zero lint errors |
| **5** | `mypy --strict packages/core/src/nuklain` | **PASS** — `0` issues across **199** source files |
| **6** | `node --experimental-strip-types --test packages/ui/tests/*.test.ts` | **PASS** — **31/31** UI tests passing (Gate 7 `50 kb` benchmark `< 8.0 ms/frame`) |
| **7** | `nkl plugin check --json`, `nkl wizard check`, `nkl agent check --json`, `nkl agent doctor --json` | **PASS** — **25/25** tool/plugin contracts, **14/14** wizards, **6/6** agents valid; `doctor` JSON verified across all 6 agents |
| **8** | `nkl ui audit --json` | **PASS** — `ok: true`, `wcag_contrast_verified: true`, `whiteOnWhiteCount: 0`, `minContrastRatio: 4.54`, `0` clipped/offscreen/overlapping controls across `1024x768`, `1280x720`, `1920x1080` |
| **9** | `pytest -q` (entire repository suite) | **PASS** — **380 passed, 0 failed, 0 skipped** (including **41** Wave 6 unit & `B16`–`B22` E2E tests: `10` enzymes/PCR/primers/SOE, `7` multistage/wizards/protocols, `4` align/Sanger/Nanopore, `5` connectors/vectors/`local_blast`, `8` Fred/guards/skills/agents, and `7` `B16`–`B22` live E2E workflows) |

---

**Attribution:** Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
