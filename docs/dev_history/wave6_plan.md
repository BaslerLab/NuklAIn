# NuklAIn — Wave 6 Smart Wet-Lab Cloning, Multi-Stage Entry Vectors, Sanger/Alignment, Bio-Connectors, Calibrated Fred Skills & UI Polish Plan

[Architecture & Swarm Plan](plan.md) · [Wave 4 UI & Wizards Plan](ui_plan.md) · [Wave 5 Plan](wave5_plan.md) · [Development Progress & Wave Log](progress.md) · [Repository README](../../README.md) · [Wave 0](../waves/wave_0.md) · [Wave 1](../waves/wave_1.md) · [Wave 2](../waves/wave_2.md) · [Wave 3](../waves/wave_3.md) · [Wave 4](../waves/wave_4_ui.md) · [Wave 5](../waves/wave_5.md) · [Wave 6 Record](../waves/wave_6.md)

> [!NOTE]
> **Document Status:** `COMPLETED` (`[Wave 6 Verified]`) — All 6 pillars (`Phase 6.0` – `Phase 6.6`) are implemented and verified across **41** Wave 6 unit/E2E (`B16`–`B22`) tests, **31** UI tests, `nkl ui audit`, and **380** total repository tests. See [Wave 6 Completion Record](../waves/wave_6.md) and [progress.html](progress.md).

---

## 1. Executive Summary, Scope Cutline & Six Unified Pillars

Live testing of Wave 5 exposed concrete friction across wet-lab cloning design, restriction enzyme lookup, PCR melting/annealing control, multi-fragment/multi-stage planning, plasmid map legibility, sequence selection ergonomics, Qwen `<think>` loop guards, and external `opencode` / `agy` MCP agent attachment. **Wave 6** resolves every root cause and extends NuklAIn's cloning, alignment, sequencing QC, and autonomous agent stack in one unified wave across **six integrated pillars**:

1. **Smart Wet-Lab Cloning, PCR `Tm`/`Ta` Controls & Zero-Hallucination REBASE DB (`enzyme_info`, `soe_pcr`, `cloning_strategy`, `pcr`/`gibson`/`digest`/`ligation` upgrades):** Authoritative Biopython `Bio.Restriction` (~600+ commercial enzymes) catalog + `/api/enzymes` bridge; 2–8 fragment Overlap Extension PCR (`soe_pcr`); 2–8 fragment Gibson UI + ssDNA overhang hairpin checks; full PCR `Tm`/`Ta`/ion/DMSO parameters across `polymerases.toml`, `pcr`, and UI; 5'-flank cleavage clamps & 5'-OH PCR phosphorylation physics; silent restriction site domestication & SDM watermarks; **complete Multi-Stage / Entry-Vector Intelligence** (`cloning_strategy` tool + `multistage_entry_vector` 4-step wizard + `multistage_cloning` Fred skill + `docs/multistage_cloning_guide.{md,html}`); diagnostic control-digest ranker (`Positive`, `Parental (-)`, `Wrong Orientation (-)`, `Uncut`); quantitative `history/protocol.py` bench sheets; Fusion Linkers & Tags library; and vendor-ready Oligo Order Sheet `.tsv`/`.csv` export.
2. **Primer Design v2 (`primer_design` Specificity, 3' ΔG, `primer3_core` & Pool QC):** Template-wide off-target mispriming screen inside candidate scoring, 3'-pentamer `end_stability_dg` thresholds + 3'-end snapback check on chimeric tails, selectable `"nuklain_thal" | "primer3_core"` (`primer3.bindings.design_primers`) engines, and N×N `check_pool` cross-dimer QC.
3. **Sequence Alignment, Classic Sanger `.ab1` + Nanopore QC & Combined Bio-Connectors (`align`, `io/abif.py`, `connectors`):** Circular/strand-aware pairwise + MSA tool (`align`), whole-plasmid Nanopore circular permutation verification, classic `.ab1`/`.abi`/`.scf`/`.fastq` loader with `FWO_1` 4-channel trace curves (`DATA9–12`), Phred trim, and `>=25%` double-peak detection, plus ~36 bundled offline lab vectors (`configs/vectors/`), `addgene` connector, `ncbi` `esearch`/`esummary`/sub-locus `efetch`, `ensembl` REST, and `<1 s` local `local_blast` alongside remote `ncbi_blast`.
4. **Workbench UI Contrast, Selection Gestures, Auto-Fit Wrapping, Enzyme Track & Context Menus:** WCAG `>=4.5:1` luminance auto-contrast & `#ffffff` SnapGene feature borders/tints + curved/leader map labels; container pointer-capture drag + Feature-to-Feature + Primer-to-Primer + `Click`/`Shift+Click` selection + Live Selection Mini-HUD (`bp`, `aa`, `GC%`, `Tm`) + rich Fred selection context chip; `Map -> Sequence` auto-scroll; responsive `"Auto Fit (10 bp)"` `ResizeObserver` wrapping; interactive clickable restriction enzyme lane above `site_start..site_end`; PCR `Tm`/`Ta` bar controls; classic synchronized Chromatogram Strip viewer; and fixed, action-rich context menus.
5. **Progressive-Disclosure Fred Skills, Calibrated Loop Guards & Qwen Precision Profiles:** Modular `configs/skills/*/SKILL.md` playbooks via `load_skill`; sliding-window 48-char n-gram + consecutive-sentence Jaccard `ReasoningLoopGuard` across `<think>`, visible prose, and `synthesis`, plus `ToolCycleGuard` and inter-chunk stall timeout; and `LLMProfile` sampling fields (`top_p`, `presence_penalty`, `frequency_penalty`, `extra_body`) tuned for Qwen3.6/Qwen3.8.
6. **External CLI Agent Fixes (`opencode` & `agy`), MCP `2025-03-26` Streamable HTTP & `nkl agent doctor`:** Spec-compliant `/mcp` (`GET` SSE/`405` + `Mcp-Session-Id`) + stdio `--attach-ui`, named-subagent `OPENCODE_CONFIG_CONTENT` `permission`/`tools` allowlists + `--format json` NDJSON parsing, `nkl-agy-bwrap.sh` `~/.gemini/config/mcp_config.json` staging + D-Bus keyring / writable OAuth + `--output-format stream-json` parsing, and interactive 1-click CLI Auth & Connection Doctor.

```mermaid
flowchart LR
  UI["Workbench UI (Map Contrast, Pointer Gestures, 10bp Auto-Fit, Enzyme Track, Trace Strip)"]
  WS["WebSocket /ws/fred & Rich SelectionContext"]
  FRED["Fred Copilot (configs/skills/*.md, Windowed Loop/Cycle Guards, Qwen Profiles)"]
  AGENTS["External CLI Agents (opencode --format json, agy stream-json, nkl agent doctor)"]
  MCP["Daemon Streamable HTTP /mcp & nkl mcp --attach-ui"]
  TOOLS["Biology Core (enzyme_info, soe_pcr, cloning_strategy, align, pcr Tm/Ta, primer_design v2, gibson, digest, ligation, seq_edit, seq_inspect)"]
  DATA["Bio Data & I/O (Bio.Restriction REBASE, ABIF .ab1, configs/vectors/, Addgene, NCBI esearch/locus, Ensembl, local_blast)"]

  UI <-->|"Sync State, Selection, Live Mini-HUD, Enzyme/Primer Bars"| WS
  WS <--> FRED
  AGENTS <-->|"JSON-RPC 2.0 + Bearer/Session"| MCP
  MCP <--> TOOLS
  FRED <--> TOOLS
  TOOLS <--> DATA
```

### Explicit Scope Cutline (What Is Included vs. Excluded)
- **Included (All in Unified Wave 6):** Every user requirement above, all 5 approved bonus upgrades (whole-plasmid Nanopore circular verification, silent restriction domestication/watermarks, live selection `Tm`/GC/AA Mini-HUD, `configs/features/linkers_tags.toml` fusion guardrails, vendor Oligo Order Sheet `.tsv`/`.csv` export), PCR `Tm`/`Ta` settings, classic read-only Sanger `.ab1` chromatogram visualization + double-peak caller, complete Multi-Stage/Entry-Vector tool + wizard + skill + guide, and combined offline vector library + Addgene + NCBI `esearch`/locus + Ensembl + local/remote BLAST.
- **Out of Scope / Excluded by Design:**
  - **Lab Freezer Inventory (`configs/lab_inventory.toml`):** Explicitly **excluded** per user decision — `enzyme_info` and `digest(action="suggest_diagnostic")` rank across the commercial REBASE catalog (`Bio.Restriction`) and existing workspace files without requiring a freezer stock database.
  - **Destructive / Manual Trace Base-Overwriting Editor:** Sanger support uses the classic read-only chromatogram trace + automated Phred trimming + `>=25%` double-peak heterozygous/mixed-colony caller + discrepancy jumper without manual chromatogram curve/base painting bloat.

---

## 2. Empirical Root-Cause Post-Mortem (`W6-DIAG-01` – `W6-DIAG-10`)

Inspecting the live Wave 5 codebase pinpointed the exact mechanical causes behind every symptom observed during interactive testing:

| ID | Observed Live-Test Symptom | Verified Codebase Root Cause | Wave 6 Permanent Fix |
| :--- | :--- | :--- | :--- |
| **`W6-DIAG-01`** | **Local/SciCORE Qwen models loop in `<think>`** | `configs/llm_profiles.toml:10,19` sets `temperature = 0.0` on `Qwen/Qwen3.6-35B-A3B-FP8` and `Qwen3.8-Flash-Next-FP8`; `LLMProfile` (`fred.py:52-64`) omits `top_p`, `presence_penalty`, `frequency_penalty`, and `extra_body` (`top_k`, `min_p`, `repetition_penalty`, `chat_template_kwargs`). | Add sampling & `extra_body` fields to `LLMProfile`; ship tuned Qwen presets (`temperature = 0.6`, `top_p = 0.95`, `top_k = 20`, `presence_penalty = 0.0` for thinking; `enable_thinking = false` optional synthesis/fast profile). |
| **`W6-DIAG-02`** | **Loop guard false-positives OR misses real stalls** | `ReasoningLoopGuard` (`guards.py:582-651`) counts *global* 24-char n-grams (`max_repeats = 5`), tripping on normal construct/enzyme repetition across 10k+ chars, while visible prose (`fred.py:1406`), `fred.synthesis` (`1714`), and repeating non-error tool calls (`A -> B -> A -> B`) are unguarded. | Switch to sliding-window (`3,000`-char) 48-char n-gram + consecutive-sentence Jaccard similarity across `<think>`, visible prose, and `synthesis`; add `ToolCycleGuard` and `chunk_stall_timeout_s`. |
| **`W6-DIAG-03`** | **Map labels unreadable ("white on white")** | `circular_map.ts:1260,1268` and `linear_map.ts:1060,1068` hardcode `#FFFFFF` text, spill unrotated labels beyond 14 px arcs, ignore `label_style = "leader"` for features, and inherit `#ffffff`/`#ffff00` SnapGene colors (`sequence_editor.ts:119-125`). | Compute WCAG sRGB luminance per feature background (`#0F172A` vs `#FFFFFF` + halo), replace `#ffffff`/pale fills on light canvases with soft tinted fill + slate border, add curved arc text + external feature `leader` callouts. |
| **`W6-DIAG-04`** | **Fred cannot see dragged selection; cannot drag features/primers or `Shift+Click`** | `sequence_editor.ts:1982-2005,2084` wipes `viewportEl.innerHTML = ""` inside `renderRows()` on every `mousemove`; `circular_map.ts:1723-1755` & `linear_map.ts:1356-1382` hijack `Shift` for rotation/pan and exit early on features/primers; `WorkspaceContext` (`fred.py:87`) sends only bare `[start, end]` ints. | Container-level pointer-capture selection drag + lightweight highlight paint; Feature-to-Feature & Primer-to-Primer drag; universal `Click` + `Shift+Click` (`Alt+Drag` map rotation); inject DNA slice `<=250 bp`, strand, and selected feature/primer names into `WorkspaceContext` + Fred selection chip. |
| **`W6-DIAG-05`** | **Switching `Map -> Sequence` doesn't jump to selection; wrapping fixed at 60/80/100/120** | `dock_workspace.ts:374-376` recreates `SequenceEditorViewer` on tab switch, and its constructor (`sequence_editor.ts:1439-1468`) never calls `scrollToBp`; `estFeatureLanes = 1` (`1814`) causes variable-row scroll drift; `colsSelect` (`1539-1557`) hardcodes multiples of 20. | Scroll smoothly to active `selection[0]` on Sequence viewer mount and selection jumps; track variable per-row height sums; add `"Auto Fit (10 bp)"` `ResizeObserver` wrapping to the widest 10-bp multiple without clipping. |
| **`W6-DIAG-06`** | **Enzymes only cover 18 sites; `Sequence` cut selection off; ASCII track unclickable** | `sequence_editor.ts:41-60` hardcodes 18 enzymes (while installed `Bio.Restriction` goes unused); line `1916` selects `[bp, bp + site.length)` using `cut_bp` instead of `site_start`; `.nkl-seq-cut-line` (`1958-1964`) is static text with no click/right-click handlers. | Hydrate UI enzyme list from `/api/enzymes` (`Bio.Restriction` + TOML metadata); render clickable enzyme pills directly over `[site_start, site_end)` with staggered `5' ▼` / `3' ▲` cut ticks; select exact `[site_start, site_end)` on click. |
| **`W6-DIAG-07`** | **Context menu & PCR bar silent bugs** | `context_menu.ts:828` reads `.amino_acids` instead of `.protein`; `961,977` call `setActivePane("primer_pcr")` instead of `"primers"`; `683` and `primer_pcr_bar.ts:357` check `t.id` instead of `t.tool_id` on `ToolManifestSummaryTS`. | Fix all three property names in `context_menu.ts` & `primer_pcr_bar.ts`, add regression assertions, and expand context menus with PCR, cloning, BLAST, alignment, and enzyme-removal actions. |
| **`W6-DIAG-08`** | **PCR lacks `Tm`/`Ta` settings; unmodified PCR ends falsely 5'-P & unpadded ends cut** | `pcr/schema.py:80-109` has no `Tm`/`Ta`/ion/DMSO parameters; `pcr/tool.py:785-800` & `digest/tool.py:141-144` default missing terminal features to `phosphorylated=True`; `digest/enzymes.py:345-360` ignores proximity to linear DNA ends. | Add complete `Tm`/`Ta`/DMSO/5'-P settings to `pcr` & UI; attach `TerminalEnd(overhang_type="blunt"\|"3prime_A", phosphorylated=False)` to PCR amplicons; model `min_5prime_flank_bp` cleavage penalties and auto leader clamps. |
| **`W6-DIAG-09`** | **`opencode` connects without usable tools & streams raw formatting artifacts** | `server.py:2259` `GET /mcp` returns JSON instead of SSE/`405` (expected by MCP `2025-03-26`); `runner.py:52-72` sets top-level `mcp.nuklain` without named-agent `permission: {"nuklain*": "allow"}` or `tools`; CLI wrapper lacks `--format json` event parsing. | Implement Streamable HTTP `Mcp-Session-Id` + `GET /mcp` SSE/`405` + stdio `--attach-ui`, inject `permission`/`tools` per agent in `OPENCODE_CONFIG_CONTENT`, and parse `opencode run --format json` NDJSON into clean tool cards & prose. |
| **`W6-DIAG-10`** | **`agy` asks for console login inside daemon & misplaces `mcp_config.json`** | `nkl-agy-bwrap.sh:100-185` writes `.agents/mcp_config.json` instead of `~/.gemini/config/mcp_config.json`, drops `/run/user/$UID/bus` D-Bus keyring access via `--clearenv`, and mounts OAuth token files read-only. | Write `${SANDBOX_HOME}/.gemini/config/mcp_config.json`, forward D-Bus session socket / staged writable OAuth state (plus `GEMINI_API_KEY` mode), parse `--output-format stream-json`, and add `nkl agent doctor` + UI login setup wizard. |

---

## 3. Pillar 1 — Wet-Lab Cloning Engine, PCR `Tm`/`Ta`, Bench Hacks, Multi-Stage Entry Vectors & Quantitative Protocols

### 3.1 Authoritative REBASE Catalog (`enzyme_info` 5-File Tool + `/api/enzymes`)
- **Single Source of Truth (`packages/core/src/nuklain/tools/digest/enzymes.py` + `configs/enzymes/rebase_commercial.toml`):**
  - Merge `Bio.Restriction.CommOnly` (~600+ publicly documented REBASE Type II & Type IIS enzymes already available offline via `biopython>=1.84`) with curated metadata overrides from `configs/enzymes/rebase_commercial.toml` (`min_5prime_flank_bp`, `recommended_clamp_seq`, `rcutsmart_activity_pct`, `heat_inactivation_temp_c`, `heat_inactivation_min`, `opt_temp_c`, `dam_blocked`, `dcm_blocked`, `cpg_blocked`, `methylation_required`, `star_activity_notes`, `compatible_cohesive_enzymes`, `isoschizomers`).
  - Cache the merged enzyme registry in memory with deterministic sorting and `sha256` catalog versioning; expose `GET /api/enzymes` (with `preset=common|unique|six_cutters|type_iis|all` filtering) so frontend viewers replace their hardcoded 18-enzyme array (`COMMON_RESTRICTION_ENZYMES`).
- **New 5-File Tool `enzyme_info` (`packages/core/src/nuklain/tools/enzyme_info/` · CLI `nkl enzyme-info`):**
  - Actions:
    1. `lookup`: Exact recognition site (5'→3'), top/bottom cut indices, overhang type & sticky bases, methylation sensitivity, heat inactivation, optimal temperature, buffer activity, and minimum 5' flanking cleavage bases.
    2. `search_motif`: Find all commercial REBASE enzymes matching a given overhang (`GATC`), scar (`GGATCT`), or subsequence.
    3. `compatible_ends`: Given enzyme `X` (e.g. `BamHI`), list all compatible cohesive-end partners (`BglII`, `BclI`, `MboI`) noting whether cross-ligation destroys (`GGATCT`) or preserves the site.
    4. `isoschizomers`: List same-site/same-cut vs neoschizomer alternatives (useful for Dam/Dcm bypass or heat-inactivatable swaps like `Sau3AI` vs `MboI`).
    5. `non_cutters` / `unique_cutters`: Filter commercial enzymes with `0` or `1` cuts across one or more open `construct_id`s (or inside/outside specified CDS regions).
    6. `flank_check`: Check whether a linear construct's terminal restriction sites meet `min_5prime_flank_bp` and suggest minimal low-dimer 5' leader bases if not.
  - **Zero-Hallucination Rule:** Fred's prompt and skills explicitly instruct Fred to **always** query `enzyme_info` or `digest` rather than recalling recognition sequences or compatible overhangs from weights.

### 3.2 Overlap Extension PCR (`soe_pcr` 5-File Tool + `configs/wizards/soe_pcr/`)
- **Tool (`packages/core/src/nuklain/tools/soe_pcr/` · CLI `nkl soe-pcr`):** Supports **2–8 fragments** (`FragmentSpec`: `construct_id` / `record` / `input_path`, optional `[start, end)` extraction interval, `strand`, optional `linker_id` or `spacer_seq` inserted in-frame between adjacent parts).
- **2-Stage Chimeric Primer & Extension Solver:**
  1. Computes outer primers (`F_1`, `R_N`) using `primer_design` v2 with polymerase-matched `target_tm`.
  2. At each internal junction $(k, k+1)$, optimizes overlap length (`18–36 bp` by default, split symmetrically across left/right halves) to equalize overlap duplex `Tm` (`target_overlap_tm = 60.0 °C ± 2.5 °C`), match template-annealing core `Tm`s, enforce 3' GC clamps where available, avoid junction hairpins (`max_hairpin_tm`), and check $2N$-primer cross-dimers (`min_dimer_dg >= -6.0 kcal/mol`).
  3. **In-Silico Two-Stage Simulation:** Simulates Stage 1 individual amplicons (`F_k + R_k`) -> denature/re-anneal junction overlaps (`overlap_tm` QC) -> Stage 2 overlap extension + outer-primer (`F_1 + R_N`) full-length amplification.
  4. **Lineage & QC Outputs:** Produces intermediate Stage 1 fragment records (optional), the spliced linear final product (`topology="linear"`, full multi-parent `AncestorRef` + `HistoryNode(tool="soe_pcr")` DAG), predicted agarose gel lanes (**Ladder + Stage 1 fragments + Stage 2 spliced product**), reading-frame / stop-codon check across fused CDS junctions, and a complete 2-stage thermocycler protocol.
- **Wizard (`configs/wizards/soe_pcr/`):** 4-step UI/CLI wizard for assembling 2–8 amplicons/linkers (domain fusions, scarless swaps, multi-fragment inserts) with live junction-translation preview, Stage 1/2 primer table, and gel preview.

### 3.3 Multi-Fragment Gibson / NEBuilder HiFi (`gibson` + `configs/wizards/gibson_hifi/`, 2–8 Fragments)
- **Tool Upgrades (`packages/core/src/nuklain/tools/gibson/`):**
  - Keep existing `2..N` bitmask DFS overlap graph solver and add explicit support for **bridged ssDNA oligo / dsDNA gBlock inserts** mixed with linearized vector backbones and PCR fragments (`2–8+` parts).
  - Add **single-stranded 5'-exonuclease chewed-back overhang folding (`calc_hairpin` at reaction `50.0 °C`)**: warn when an engineered overlap forms a stable hairpin (`ΔG < -4.0 kcal/mol`) that stalls annealed strand invasion!
  - Screen against **internal homologous repeat collisions** (>= 16 bp shared homology elsewhere in the pool that can cause deletion/misassembly) and auto-apply NEB fragment-count kinetics (`2–3` fragments: `20 bp` overlap, `15 min` at `50 °C`; `4–8` fragments: `25–40 bp` overlap, `60 min` at `50 °C`, recommended `1:1` vector:insert molar ratio for 4+ parts vs `1:2` for 2–3 parts).
- **Wizard Upgrade (`configs/wizards/gibson_hifi/`):** Replace the 2-slot vector+insert form with an **ordered 2–8 fragment builder** (add/reorder/reverse parts, pick whole construct or extracted feature/interval per slot, inspect each junction overlap length/Tm/hairpin/frame before assembly).

### 3.4 Complete PCR Melting & Annealing Temperature (`Tm` / `Ta`) Settings
Every PCR calculation and UI surface gains explicit, consistent thermodynamic and cycling controls:
1. **`configs/cloning_standards/polymerases.toml`:** Add per-polymerase cycling rules (`denat_temp_c`, `initial_denat_sec`, `cycle_denat_sec`, `extension_temp_c`, `final_extension_min`, `ta_rule`: `"neb_q5_lower_plus_3_cap_72"` | `"phusion_lower_plus_3_cap_72"` | `"taq_lower_minus_5"`, `default_dmso_pct`, `fidelity_relative_taq`).
2. **`packages/core/src/nuklain/tools/pcr/schema.py` & `tool.py`:**
   - Extend `SettingsModel` with: `target_tm_c: float = 60.0`, `annealing_temp_c: float | None = None` (manual override; `None` = auto-compute polymerase-specific `recommended_ta_c`), `min_binding_tm_c: float = 48.0`, `max_tm_diff_c: float = 5.0`, `tm_tolerance_c: float = 5.0`, `tm_method` (`"santalucia1998"` | `"breslauer1986"`), `salt_correction` (`"owczarzy2008"` | `"owczarzy2004"` | `"santalucia1998"`), `na_mm: float = 50.0`, `mg_mm: float = 2.0`, `dntp_mm: float = 0.2`, `primer_conc_nm: float = 500.0`, `dmso_pct: float = 0.0` (with NEB `−0.6 °C / % DMSO` adjustment), `cycles: int = 30`, and `phosphorylate_primers: bool = False`.
   - Extend `OutputModel` with `fwd_binding.tm`, `rev_binding.tm`, `recommended_ta_c`, `effective_ta_c`, `tm_diff_c`, `thermocycler_program` (initial denaturation, 30–35 cycles `[denat °C / anneal °C / ext °C & s]`, final extension, hold `4 °C`), and pass/warn flags when `abs(effective_ta_c - min(fwd_tm, rev_tm)) > tm_tolerance_c`.
3. **UI (`configs/ui_settings.toml` `[pcr]`, `primer_pcr_bar.ts`, `Primers` dock pane, `pcr_primer` & `soe_pcr` wizards):**
   - Expose polymerase dropdown (`Q5`, `Phusion`, `Taq`, `Platinum_II`), target/annealing `Ta (°C)` numeric input (with `Auto` badge showing polymerase formula), `ΔTm` tolerance, and `[Na+]`/`[Mg2+]`/`DMSO %` advanced popover directly on the `PrimerPcrBar`, `Primers` pane, and Settings modal!

### 3.5 Clever Bench Hacks, End-Compatibility Physics & Silent Site Engineering
- **Fix PCR Terminal Phosphorylation & Sticky/Blunt Physics (`pcr/tool.py`, `digest/tool.py`, `ligation/tool.py`):**
  - Unmodified synthetic PCR primers carry **5'-OH**, not 5'-P! Attach `__nkl_left_end` / `__nkl_right_end` (`TerminalEnd(overhang_type="blunt"|"3prime_A", overhang_seq="A"|"", phosphorylated=settings.phosphorylate_primers, enzyme=None)`) on every `pcr` output record.
  - When attempting `ligation` between an unphosphorylated PCR amplicon and a **rSAP/CIP-dephosphorylated** vector, `ends_compatible` properly rejects ligation and explains: *"Both fragment ends lack 5'-phosphate — digest PCR product to expose 5'-P overhangs OR treat PCR/vector with T4 PNK"*.
- **NEB 5'-Flanking Base Enforcement & Auto Leader Clamps:**
  - `digest/enzymes.py` checks linear terminal proximity against `min_5prime_flank_bp`: cutting within `< min_5prime_flank_bp` of a linear DNA end emits a high-severity cleavage-efficiency warning (e.g. `NdeI` at `pos = 0..6` cuts `< 10%` without `>= 6–8 bp` 5' extra bases!).
  - `primer_design` gains optional `fwd_enzyme` / `rev_enzyme` inputs that look up `enzyme_info`, prepend the recognition motif + minimal non-hairpin 5' leader clamp (`recommended_clamp_seq`), and optionally preserve translation frame across the restriction site (`in_frame = True`).
- **Compatible-End Directionality & Bench Tricks (`digest` / `ligation` / Fred skill):**
  - Auto-highlight directional non-compatible double digests (`e.g. NcoI + XhoI`) vs single-cutter/compatible-end swaps (`BamHI` + `BglII` -> `GGATCT` hybrid scar resistant to both enzymes, plus **`DpnI` digest** reminder after PCR from a Dam+ plasmid template to destroy methylated parental vector!).
- **Silent Restriction Site Engineering (`seq_edit(operation="silent_site")` + `primer_design`):**
  - Given a CDS feature, exhaustively evaluates single-codon synonymous substitutions to either **(a) Domesticate** (silently destroy an unwanted internal `BsaI`/`BsmBI`/`BamHI`/`EcoRI` site blocking Golden Gate or restriction cloning), or **(b) Watermark** (silently introduce or remove a diagnostic restriction site within 1–2 nt for cheap digest screening of SDM/assemblies), scoring E. coli / user-specified codon usage weights (`configs/features/` codon tables).
- **Fusion Linkers & Tags Guardrail Library (`configs/features/linkers_tags.toml`):**
  - Curated DNA + amino-acid sequences for flexible/rigid linkers (`(GGGGS)1..3`, `EAAAK2`, `GSG`), protease cleavage sites (`TEV`, `HRV-3C`, `Factor Xa`), and terminal tags (`His6`, `His8`, `Strep-II`, `3xFLAG`, `HA`, `Myc`, `sfGFP`, `mCherry`), used by `soe_pcr`, `gibson`, and Fred to check junction reading frame, stop-codon stripping/preservation, and steric-linker recommendations.

### 3.6 Multi-Stage / Entry-Vector Intelligence (All 4 Options + Dedicated Documentation)
Implemented across **all four complementary layers** as requested:
1. **`cloning_strategy` 5-File Tool (`packages/core/src/nuklain/tools/cloning_strategy/` · CLI `nkl strategy`):**
   - Accepts destination vector(s), insert part(s), optional linker/tag IDs, planned variant count `n_variants` (`>=1`), and oligo pricing model (desalt `<=60 nt` ~`\$0.25/nt`, PAGE/purified `61–90 nt` ~`\$0.75/nt`, Ultramer `91–200 nt` ~`\$1.40/nt`, synthetic gene fragment `>200 bp` ~`\$0.08/bp`).
   - Compares up to 3 candidate architectures:
     - **Route A — Direct 1-Stage Assembly (Gibson / SOE-PCR / RE):** Total oligo nt, synthesis tier upgrades (>60 nt overhang penalty), bench steps, turnaround time, and failure risks (long overhang hairpins/SNPs).
     - **Route B — 2-Stage Entry Vector -> Type IIS Destination (`BsaI` / `SapI` Dropout Cassette):** Designs a reusable **Entry Vector** carrying common promoter/tag/linker/terminator elements + Type IIS `lacZ`/`sfGFP` dropout cassette once, reducing per-variant insert primers to short `<=35 nt` universal overhangs.
     - **Route C — Hierarchical 2-Stage Sub-Assembly:** Splits 5–8+ fragment constructs or toxic/repetitive parts into two clean 3–4 fragment assemblies before final integration.
   - Outputs structured comparison matrix + exact break-even `breakeven_variants` $N^*$, total cost curve, and ready-to-execute sub-plans (never mutating constructs automatically until executed).
2. **Dedicated `multistage_entry_vector` 4-Step Wizard (`configs/wizards/multistage_entry_vector/`):**
   - Step 1: Select destination backbone + common flanking tags/linkers/promoters + target cloning method (`BsaI` MoClo, `SapI`, or Gibson-to-Entry).
   - Step 2: Provide initial insert + `planned_variants` count (`1..96`) and compare Route A vs Route B cost/oligo-tier dashboard live.
   - Step 3: Preview **Stage 1 Entry Vector** map (showing dropout marker & Type IIS overhangs) + **Stage 2 Recombined Construct** + junction translations.
   - Step 4: Generate both constructs in the workspace with full linked `AncestorRef`/`HistoryNode` pedigree + two-stage wet-lab protocol + oligo order sheet.
3. **Fred `multistage_cloning` Skill (`configs/skills/multistage_cloning/SKILL.md`):**
   - Teaches Fred when long chimeric primers (`>60 nt`) or iterative cloning series (`>=3` variants / multi-domain sweeps) trigger `cloning_strategy` analysis and how to present the trade-off transparently.
4. **Thorough Documentation (`docs/multistage_cloning_guide.{md,html}` + Tool/Wizard `README.{md,html}`):**
   - Dedicated user & protocol guide covering break-even math, Type IIS entry-vector cassette architecture, golden-gate dropout screening, two-stage DAG pedigree, and worked examples (`nkl strategy`, wizard, and Fred).

### 3.7 Diagnostic Digest Planner (`digest(action="suggest_diagnostic")`), Quantitative Protocols & Oligo Sheet
- **Diagnostic Digest Planner (`packages/core/src/nuklain/tools/digest/tool.py`):**
  - Compares `assembled_record` against `parental_records` (empty/parental vector, single-insert wrong-orientation isomer, and `uncut` reference; optional multi-enzyme single/double cuts).
  - Scores candidate enzyme sets across: **(1) minimum band size `>= 180 bp`**, **(2) pairwise band separation ratio `>= 1.25x`**, **(3) minimum unique diagnostic delta vs negative/wrong-orientation controls (`>= 100 bp` or distinct band count)**, and **(4) compatible buffer & optimal temperature match**.
  - Returns top-5 ranked combinations with all **control lanes pre-populated** (`Ladder | Uncut | Parental/Empty (-) | Wrong-Orientation (-) | Positive Clone (+)`) ready to push to `gel_viewer` and `history/protocol.py`.
- **Quantitative Bench Protocol Overhaul (`packages/core/src/nuklain/history/protocol.py`):**
  - Replaces static boilerplate with:
    - Exact **PCR Thermocycler Table**: Initial denaturation, cycles (`denat °C`, polymerase-computed `anneal °C` with DMSO offset, exact `ceil(kb * extension_sec_per_kb)`), final extension.
    - Exact **Digestion Conditions**: Actual `opt_temp_c` (`25 °C` `SmaI`, `55 °C` `BsmBI`, `37 °C` standard), `DpnI` template removal step when parental vector is methylated plasmid DNA, and `heat_inactivation_temp_c` / column cleanup.
    - **Molar Mass & DNA Stock Pipetting Table**: Converts `pmol` targets (`100 ng` backbone + `1:2` / `1:3` molar ratio insert masses computed from exact construct lengths) and optional user stock concentrations (`ng/µL`) into `µL` volumes.
    - **Virtual Gel & Control Bands**: Selects `0.8%` (`>3 kb`), `1.2%`, or `1.8%` (`<500 bp`) agarose + DNA ladder, lists **all** digest bands (both desired backbone/insert AND excised stuffer/byproduct fragments!), and appends a mandatory **Wet-Lab Controls Box** (`PCR Water NTC`, `Vector-Only Self-Ligation / Uncut Control`, `Parental Digest (-)` vs `Positive Clone (+)`).
- **Vendor-Ready Oligo Order Sheet Export (`primer_design` / `soe_pcr` / `cloning_strategy` / UI Export):**
  - Exports standardized `.tsv`/`.csv` order sheets formatted for **IDT**, **Eurofins**, **Microsynth**, or **Twist** (`Name`, `Sequence_5_to_3`, `Length_nt`, `Scale_nmol`, `Purification`, `5prime_Mod`, `Notes/Cost_Tier_Warning`), flagging any oligo `>60 nt` (ultramer/PAGE upgrade warning).

---

## 4. Pillar 2 — Primer Design v2 (`primer_design` Specificity, 3' ΔG, `primer3_core` & Pool QC)

- **Template-Wide Off-Target Mispriming Screen (`primer_design/tool.py`):**
  - Indexes the template (plus optional `background_construct_ids` such as host/vector backbone) on both strands using a fast 8-bp 3'-anchor k-mer index (`<= 2` mismatches allowed across body, strict 3'-pentamer duplex check via `calc_end_stability`).
  - Secondary 3'-anchored matches inject a heavy penalty (`+40.0`) and `qc_passed = False` warning listing off-target coordinates, preventing mispriming primers *during* selection rather than only warning later in `pcr`.
- **3'-End Stability & Chimeric 3' Snapback Scoring (`thermo.py` & `tool.py`):**
  - Actively weights existing `end_stability_dg` in `_score_candidate`: penalizes 3' pentamer `ΔG < -9.5 kcal/mol` (3' GC clamp mispriming risk) and `> -5.0 kcal/mol` (weak 3' A/T priming failure).
  - For overhang / Gibson / SOE primers (`tail_len > 0`), evaluates **full-primer intramolecular folding (`full_hairpin_tm`, `full_hairpin_dg`)** specifically catching 3'-terminal bases base-pairing back onto their own 5' homology/restriction tail!
- **Selectable Design Engine & N×N Pool QC (`primer_design/schema.py` & `tool.py`):**
  - Add `SettingsModel.engine: Literal["nuklain_thal", "primer3_core"] = "nuklain_thal"`:
    - `"nuklain_thal"`: Enhanced sliding-window + Thal thermodynamic scanner (best for exact fixed junctions like SDM/Gibson/overhang clamping).
    - `"primer3_core"`: Delegates unconstrained regions to `primer3.bindings.design_primers` directly with NuklAIn salt/buffer parameters, then validates with unified off-target & QC reports.
  - Add `mode = "check_pool"`: Computes pairwise `calc_heterodimer` and homodimer matrices across `2..32` existing primers (`PrimerPoolMatrix`) before multiplex PCR, colony pooling, or multi-fragment SOE-PCR.

---

## 5. Pillar 3 — Sequence Alignment (`align`), Classic Sanger `.ab1` + Nanopore QC & Bio-Connectors

### 5.1 Standalone `align` 5-File Tool (`packages/core/src/nuklain/tools/align/` · CLI `nkl align`)
- **Mode 1 — `pairwise` (Circular & Strand-Aware Read/Construct Alignment):**
  - Automatically handles circular templates (`ref + ref` doubling across `origin = 0`) and tests both `+1` / `-1` strands via `Bio.Align.PairwiseAligner` (semi-global or global/local).
  - Reports alignment identity %, coverage, orientation, mapped `[ref_start, ref_end)`, full CIGAR/variant list (`SNP`, `ins`, `del`, homopolymer), and **amino-acid / frame impact** on every overlapping CDS feature (`synonymous`, `missense`, `nonsense`, `frameshift`).
- **Mode 2 — `msa` (Multi-Sequence Alignment & Consensus, 2–50 Sequences):**
  - Progressive center-star / pairwise-guided multiple alignment over `Bio.Align` producing gapped aligned rows, per-column conservation score, gap-aware IUPAC consensus `SequenceRecord`, and pairwise identity matrix.
- **Mode 3 — `verify_plasmid` (Classic Sanger Multi-Read + Nanopore Whole-Plasmid Permutation Verifier):**
  - **Sanger contig assembly:** Aligns multiple `.ab1`/`.fasta`/`.fastq` forward + reverse reads against active plasmid reference, builds per-base coverage & quality tracks, surfaces ABIF secondary-peak alerts, and highlights unverified gaps (`coverage == 0`).
  - **Whole-plasmid Nanopore (`Plasmidsaurus` `.fastq`/`.fasta`):** Finds anchor rotation offset & strand automatically (`circularly permuted`), rotates the de-novo plasmid assembly onto the reference coordinate system without breaking, and reports exact SNP/indel/insertion-element diffs + overall `PASS / FAIL` verdict.

### 5.2 Classic Sanger `.ab1` Binary Parser (`packages/core/src/nuklain/io/abif.py`)
- Uses `Bio.SeqIO.read(path, "abi")` + ABIF tag parser for:
  - Basecalls (`PBAS2` / `PBAS1`) & per-base Phred quality (`PCON2` / `PCON1`).
  - Channel filter wheel order (`FWO_1`, dynamically mapping `DATA9..12` to `G`, `A`, `T`, `C` regardless of instrument dye order!).
  - Peak trace positions (`PLOC2` / `PLOC1`), downsampled normalized chromatogram arrays (`trace_a`, `trace_c`, `trace_g`, `trace_t`) cached compactly on `SequenceRecord` trace sidecar JSON (so trace files never bloat LLM prompts!).
  - Automated Mott/running-mean quality trimming bounds (`trim_start`, `trim_end`) and **heterozygous / mixed-colony secondary peak detector**: flags bases where `(second_highest_peak / primary_peak) >= secondary_peak_ratio` (default `0.25`) within trimmed high-signal regions as IUPAC ambiguity calls (`R/Y/S/W/K/M`) in QC reports.
- Registers `.ab1`, `.abi`, `.scf`, and `.fastq` in `io/dispatch.py` and `/api/sequences/open` + drag-and-drop file explorer (auto-pairing with active plasmid construct if a reference is open).

### 5.3 Combined Bio-Connectors (`configs/vectors/` + `packages/core/src/nuklain/tools/connectors/`)
Combines all four sources under unified `connectors` (`nkl fetch`, `nkl blast`) with disk SHA-256 caching and offline test fixtures:
1. **Bundled Standard Vector Library (~36 Curated Offline Backbones in `configs/vectors/`):**
   - Curated GenBank/NKL plasmid library + `vectors_index.toml` (`provider = "vector_library"`, search by name/origin/resistance/promoter/tag) spanning ~36 permissive standard lab vectors (`pUC19`, `pBR322`, `pET-28a(+)`, `pET-21b(+)`, `pGEX-4T-1`, `pACYC184`, `pBluescript II SK(+)`, `pGEM-T Easy`, `pCold I`, `pMAL-c5X`, `pcDNA3.1(+)`, `pLentiCRISPR v2`, `pX330`, `pBabe-puro`, `pRS316`, `pRS426`, yeast/bacterial shuttle & fluorescent backbone series).
2. **`addgene` Connector:**
   - Supports Addgene plasmid IDs (e.g. `"50005"`) via public Addgene plasmid sequence/GenBank endpoints (respecting optional `ADDGENE_API_KEY` env var if configured for full REST v1 JSON metadata/features), auto-converting into annotated `SequenceRecord` tabs with attribution/origin URL stored cleanly in qualifiers/provenance.
3. **`ncbi` Search + Locus + `ensembl` Upgrade:**
   - **NCBI `esearch` + `esummary`**: Search genes, coding regions, or bacterial/eukaryotic genomes by organism + keyword/gene symbol (`connectors(provider="ncbi", action="search", query="Vibrio cholerae recA")`), then `fetch` either full accession or **targeted chromosomal locus slice** (`seq_start`, `seq_stop`, `flank_bp`) with intact GenBank features (`gbwithparts` / `ft`).
   - **Ensembl REST (`provider="ensembl"`):** Gene/transcript/coding/protein sequence & GFF feature fetch (`lookup/symbol`, `sequence/id`, `overlap/id`), matching what `fred_system.md` already advertises!
4. **Dual `local_blast` + `ncbi_blast` Workflow:**
   - Keep remote NCBI QBlast (`provider="ncbi_blast"`) for web homology searches (with explicit network-approval / offline-cache handling).
   - Add **`provider="local_blast"`** (`< 1 s`, zero internet needed): Uses local `blastn`/`tblastn`/`blastp` when installed OR deterministic Python translated/nucleotide k-mer seed + `Bio.Align.PairwiseAligner` smith-waterman fallback against any downloaded chromosome/genome `.gb`/`.fa` in the workspace — returning exact coordinates `(hit_start, hit_end, strand, evalue_est, pct_identity)` so Fred can chain *"find ortholog of gene X in genome Y -> extract ±1 kb flanking locus -> design primers -> clone into vector"* in seconds!

---

## 6. Pillar 4 — Workbench UI Polish (Map Contrast, Selection Gestures, Mini-HUD, Fit-10bp Wrap, Enzymes & Context Menus)

1. **Readable Plasmid & Linear Map Typography (`circular_map.ts`, `linear_map.ts`, `sequence_editor.ts`):**
   - Implement `pickContrastingTextColor(bgHex)` using WCAG sRGB relative luminance ($L > 0.42 \to$ `#0F172A`, else `#FFFFFF`) + thin matching outline halo on all map canvas & SVG feature labels and `.nkl-seq-feat-bar` sequence pills.
   - Normalize pale/white feature fills (`#ffffff`, `#ffffcc`, luminance $> 0.88$) on light canvases into a high-visibility tinted fill (`alpha 0.16` over `#e2e8f0` or `stroke = #334155`) so imported SnapGene `#ffffff` promoters/terminators remain legible!
   - Render curved arc-aligned text inside wide features (`sweep * rMid >= textWidth + 10 px`) and implement collision-free **external `leader` callouts** (`label_style = "leader"`) for short circular/linear features (replacing raw overflow and truncated labels).
   - Sync Linear Map enzyme pill collision rows so no pill overlaps fallback coordinates (`showPillLabel = false` when every lane collides unless explicitly hovered/armed, rather than stamping overlapping pills!).
2. **Continuous Drag, Feature-to-Feature, Primer-to-Primer & Universal `Shift+Click` (`sequence_editor.ts`, `circular_map.ts`, `linear_map.ts`, `store.ts`):**
   - **Sequence drag stability:** Attach `pointermove` / `pointerup` with `setPointerCapture` on `scrollEl`/`fwdLine`, compute base coordinate cleanly across rows, and apply lightweight `.is-selected` highlight updates without tearing down active DOM nodes mid-drag (`requestAnimationFrame` coalesced).
   - **Feature-to-Feature & Primer-to-Primer Selection:**
     - Mousedown on feature $A$ and dragging to feature $B$ selects the spanned genomic union `[min(A.start, B.start), max(A.end, B.end))` (respecting shortest/oriented circular wrap across origin!).
     - Mousedown/dragging or clicking forward primer $P_+$ and reverse primer $P_-$ sets BOTH `selectedPrimers` AND selects the oriented PCR amplicon `[P_+.start, P_-.end)` cleanly.
   - **Universal `Click` + `Shift+Click`:** Clicking anchor point/feature/primer $A$, then `Shift+Click` on point/feature/primer $B$ extends `selection` from `anchor -> B` consistently across **Map**, **Linear**, and **Sequence** viewers. Move Circular Map manual ring rotation cleanly to `Alt+Drag` (or toolbar rotation knob), freeing `Shift+Click` for biology selection!
3. **`Map -> Sequence` Auto-Scroll & Live Selection Mini-HUD (`dock_workspace.ts`, `sequence_editor.ts`, `fred_dock.ts`):**
   - Track exact cumulative per-row Y offsets (`rowOffsets[]`) in `SequenceEditorViewer` (fixing `estFeatureLanes = 1` drift when `packFeatureLanes` stacks 2–3 lanes). When `SequenceEditorViewer` mounts or handles `Jump to Selection` / `Jump to Cut`, automatically scroll to `state.selection[0]` centered comfortably in the viewport.
   - Add a **Live Selection Mini-HUD** in the workbench sub-status bar showing active selection `start..end`, `length bp` (`length/3 aa` if divisible by 3 or inside CDS), `GC%`, and SantaLucia `Tm °C` (for `12–60 bp` primer-length spans) plus 1-click `+ Primer`, `PCR`, `BLAST`, and `Ask Fred` buttons.
   - Enrich `WorkspaceContext` (`store.toWorkspaceContext()` -> `fred.py:WorkspaceContext`) with `selection_strand`, structured `selection_summary` (`1-based coords`, `length_bp`, `gc_pct`, `dna_preview` capped `<= 250 bp`, `overlapping_features`), and resolved `selected_primer_details`, and display a dismissible `"Active Selection: 1,241..1,285 (45 bp)"` context pill above Fred's input box.
4. **Responsive `"Auto Fit (10 bp)"` Sequence Wrapping (`sequence_editor.ts`, `store.ts`, `ui_settings.toml`):**
   - Add `basesPerRowMode: "auto_fit_10" | "fixed"` and change default `bases_per_row` wrapping to `"auto_fit_10"`: `ResizeObserver` on `.nkl-seq-scroll` measures content width minus gutter/padding, divides by monospace glyph width (`charWidthPx`), and snaps down cleanly to `Math.max(20, Math.floor(cols / 10) * 10)` (e.g. `50`, `70`, `90`, `110`, `130 bp/row` — fitting left-to-right cleanly in 10-bp columns!), while keeping `60 / 80 / 100 / 120` manual overrides in the dropdown.
5. **Interactive Restriction Enzyme Track Directly Above Cut Sequence & Expanded Context Menus (`sequence_editor.ts`, `context_menu.ts`):**
   - Replace the static plain-text `✂` line with an interactive DOM lane directly above the `5'` sequence line: each enzyme badge sits horizontally aligned over `[site_start, site_end)`, draws staggered top (`5' ▼`) and bottom (`3' ▲`) cleavage ticks accurately over the sequence bases, and highlights/arms on click — selecting the **exact recognition motif `[site_start, site_end)`** (fixing the `cut_bp` bug!).
   - Right-clicking an enzyme pill on Map or Sequence opens the `enzyme` context menu (`Select Recognition Site`, `Arm 2-Click Digest`, `Find Compatible-End Enzymes`, `Use in Diagnostic Digest`, `Lookup in enzyme_info`, `Silently Mutate Out (SDM)`).
   - Fix all 3 context-menu bugs (`translate_region` `.protein`, `"primers"` pane ID, `tool_id` check on `digest`) and add workflow actions across `sequence`, `feature`, `primer`, `enzyme`, `gel_band`, and `construct_tab`: `PCR Amplify Selection`, `Design Overlapping Primer`, `Start Gibson / SOE-PCR Wizard`, `Start Entry-Vector Check`, `BLAST Selection (Local / NCBI)`, `Align Read / .ab1 Trace`, `Convert Strand / Silent Mutate`.

---

## 7. Pillar 5 — Fred Architecture: Progressive-Disclosure Skills, Calibrated Guards & Qwen Profiles

### 7.1 Modular Fred Skills (`configs/skills/*/SKILL.md` + `load_skill` Tool)
- Keep [configs/prompts/fred_system.md](../../configs/prompts/fred_system.md) lean (`< 1,200` tokens): tool routing summary + injected Skills index `(name, 1-line description)`.
- Add 8 curated Markdown skills under `configs/skills/<skill_id>/SKILL.md` (with mandatory attribution banner & `.html` companions) + built-in `load_skill(skill_id)` tool (and optional intent pre-hint):
  1. `soe_and_gibson_design` — 2–8 fragment SOE-PCR & Gibson assembly playbook (hairpins, linkers, extension temperatures).
  2. `multistage_cloning` — Direct vs Entry-Vector cost/oligo threshold decision rules (`>60 nt` or `>=3` variants -> `cloning_strategy`).
  3. `restriction_end_hacks` — Compatible-end pairs (`BamHI`+`BglII`), `DpnI`, rSAP/T4 PNK phosphorylation rules, and 5'-flanking cleavage clamps (`enzyme_info`).
  4. `diagnostic_digest_and_controls` — Choosing separating diagnostic enzymes and mandatory bench controls (`Uncut`, `Parental (-)`, `Wrong-Orientation`, `NTC`).
  5. `wetlab_protocol_writer` — Writing quantitative cycling tables (`Ta °C`, stock `µL` mixes, gel %, controls) grounded strictly in `seq_inspect(action="export_protocol")`.
  6. `homolog_blast_to_clone` — End-to-end genome mining (`ncbi` `esearch`/locus or `local_blast` -> extract CDS -> `align` -> design primers with clamps -> assemble).
  7. `sanger_and_nanopore_qc` — Diagnosing `.ab1` mixed peaks, frameshifts, coverage holes, and rotated Plasmidsaurus Nanopore consensus diffs.
  8. `primer_qc_and_mutagenesis` — Q5 back-to-back vs QuikChange SDM, silent diagnostic watermarks, and off-target / 3' ΔG screening.

### 7.2 Calibrated Guards & Anti-Stall Architecture (`agent/guards.py` & `agent/fred.py`)
- **Replace Global 24-Char Trigger with Sliding-Window Loop Guard:**
  - `ReasoningLoopGuard`: Keep a `3,000`-char rolling window, raise default n-gram size to `ngram_len = 48`, require `max_repeats = 4` *within that local window* (eliminating long-trace false positives!), and add **consecutive-sentence / clause Jaccard similarity (`>= 0.85` across 3 consecutive turns/sentences)** so paraphrased model loops (e.g. `"Wait, let me re-check X... Wait, I should re-verify X..."`) are caught cleanly even when exact characters vary!
  - Apply the calibrated loop guard consistently to **three** currently unguarded streams: (1) `<think>` / `reasoning_delta`, (2) visible `ThinkingDeltaEvent` assistant prose, and (3) the final `fred.synthesis` pass!
- **Add `ToolCycleGuard` & Stream Stall Timeout:**
  - Tracks normalized `(tool_id, canonical_args)` across steps inside a turn: after 2 identical non-error calls OR an `A -> B -> A -> B` 2-step oscillation cycle (`>= 3` repeats), injects a one-shot remediation hint directing Fred to change strategy (`read_tool_docs`, different arguments, or synthesize); if it still repeats, stops cleanly before hitting `max_steps`.
  - Add per-chunk `chunk_stall_timeout_s` (configurable in `configs/ui_settings.toml` `[fred_guards]`, default `45.0s`) on `__anext__()` so hung inference servers abort cleanly with user-visible recovery rather than hanging indefinitely.

### 7.3 Tuned Qwen Sampling Presets (`LLMProfile` + `configs/llm_profiles.toml`)
- Extend `LLMProfile` (`agent/fred.py:52-64`) with `top_p: float | None = None`, `presence_penalty: float | None = None`, `frequency_penalty: float | None = None`, `seed: int | None = None`, `synthesis_enable_thinking: bool | None = None`, and `extra_body: dict[str, Any] = Field(default_factory=dict)` (forwarded selectively via `extra_body` to OpenAI-compatible vLLM/SGLang endpoints for `top_k`, `min_p`, `repetition_penalty`, and `chat_template_kwargs`, while keeping standard `openai` / `gemini` / `openrouter` requests clean).
- Update `configs/llm_profiles.toml` examples:
  - `local_openai_compat` (`Qwen/Qwen3.6-35B-A3B-FP8`): `temperature = 0.6`, `top_p = 0.95`, `presence_penalty = 0.0`, `extra_body = { top_k = 20, min_p = 0.0, repetition_penalty = 1.0 }`.
  - `scicore_openai_compat` (`Qwen3.8-Flash-Next-FP8`): `temperature = 0.6`, `top_p = 0.95`, `presence_penalty = 0.0`, `extra_body = { top_k = 20, min_p = 0.0, repetition_penalty = 1.0 }`.
  - Add documented example profile `local_qwen_fast_tools`: `temperature = 0.2`, `top_p = 0.85`, `presence_penalty = 0.0`, `extra_body = { top_k = 20, chat_template_kwargs = { enable_thinking = false } }` for ultra-fast deterministic tool calls without thinking overhead.

---

## 8. Pillar 6 — External CLI Agents (`opencode` & `agy` MCP Attachment, Streaming & Auth Doctor)

### 8.1 `opencode` Live Tool Attachment & Clean Formatting
1. **Spec-Compliant Streamable HTTP `/mcp` (`daemon/server.py`):**
   - Return `Mcp-Session-Id` header on `POST /mcp` (`initialize` and subsequent calls) and update `GET /mcp` to honor `Accept: text/event-stream` with an open SSE heartbeat stream (or return `405 Method Not Allowed` with `Allow: POST` when non-SSE JSON probe is not expected by modern OpenCode 1.x/2.x clients), plus accept both `/mcp` and `/mcp/`.
   - **Stdio Bridge Option:** Allow `OPENCODE_CONFIG_CONTENT` / `opencode` to alternatively attach via `type: "local"` running `.pixi/envs/default/bin/nkl mcp --attach-ui --workspace <ws>` if HTTP transport is restricted in a given environment.
2. **Named-Agent MCP Permissions (`agents/runner.py:build_opencode_config_content`):**
   - Emit both MCP server keys compatible with OpenCode (`mcp.nuklain` with `"type": "remote"` + `"timeout": 15000`), top-level `"permission": {"nuklain*": "allow"}`, **and** `"agent": {agent_arg: {"permission": {"nuklain*": "allow"}, "tools": {"nuklain*": true}}}` so subagents like `opencode-local` and `opencode-scicore` inherit NuklAIn MCP tools even when custom agent `.md` definitions restrict default tools!
   - Also auto-generate a scoped workspace system addendum pointing the subagent explicitly to `nuklain_seq_inspect`, `nuklain_enzyme_info`, `nuklain_ui_control`, etc.
3. **Clean Event Parsing (`agents/runner.py` + `nkl-opencode-bwrap.sh`):**
   - Append `--format json` to `opencode run` when streaming back to Fred; parse OpenCode NDJSON events (`tool_use`, `tool_result`, `text`, `reasoning`, `error`) cleanly into `ToolCallStartedEvent`, `ToolCallFinishedEvent`, `ReasoningDeltaEvent`, and clean `ThinkingDeltaEvent` Markdown (stripping raw ANSI escape codes and box-drawing TUI borders!).

### 8.2 `agy` Auth Wizard / Credential Forwarding, MCP Path Fix & Streaming
1. **Fix `mcp_config.json` Destination (`scripts/agents/nkl-agy-bwrap.sh`):**
   - Merge active NuklAIn `/mcp` entry into **`${SANDBOX_HOME}/.gemini/config/mcp_config.json`** (and keep workspace `.agents/mcp_config.json` synced), preserving existing user servers inside the sandbox tmpfs without mutating host `~/.gemini/config/mcp_config.json`! Notice Antigravity CLI docs specify `"url"` (Streamable HTTP) and `"headers": {"Authorization": "Bearer ..."}` without putting tokens only in URL query strings.
2. **Credential & Auth Handling in Bwrap:**
   - When `sandbox = "bwrap"`, forward `DBUS_SESSION_BUS_ADDRESS` + bind `/run/user/$(id -u)/bus` (or `/run/user/$UID/keyring`) when present and `allow_dbus_keyring = true` (or copy host `.gemini/antigravity-cli` auth state into a writable sandbox tmpfs overlay rather than read-only bind so OAuth token refresh doesn't fail with `EROFS`!), **AND** forward `GEMINI_API_KEY` cleanly when configured for headless API-key mode!
   - Use `--output-format stream-json` inside `nkl-agy-bwrap.sh` and parse Antigravity CLI NDJSON events into NuklAIn tool cards and Markdown inside `FredAgent.stream_turn`.
   - Set a clear non-hanging auth timeout/detector: if `agy` outputs an interactive login prompt (`"Please login"` / `"Visit https://"` / non-TTY OAuth prompt), terminate immediately with a structured `AgentAuthRequired` message rather than waiting 180s for timeout!
3. **`nkl agent doctor` & UI "Agent Auth & Connection Setup" Modal:**
   - Add `nkl agent doctor [name] --json` + `POST /api/agents/{name}/doctor` endpoint checking: (1) binary path resolved, (2) credentials present (OAuth files / D-Bus keyring reachability / `LLM_PLATFORM_API_KEY` / `GEMINI_API_KEY`), (3) dry-run `bwrap` check, and (4) live `/mcp` handshake.
   - Surface a **"Connection / Login Setup"** wizard modal in Fred's Dock whenever `agy-flash` / `agy-pro` / `opencode-*` isn't ready: gives exact copy-paste host terminal setup commands (`agy` login or `GEMINI_API_KEY` / `~/.opencode-secrets` / Linux credential staging steps), explains why interactive login cannot run inside headless bwrap, and offers a 1-click **"Re-check Agent"** probe.

---

## 9. Comprehensive Multi-Layer Verification & Test Matrix ("Knowing Things Work")

Every Wave 6 capability requires automated, deterministic verification beyond static lint:

### 9.1 Cloning Physics, Enzyme REBASE, PCR `Tm`/`Ta`, Primer v2, SOE-PCR & Protocols
- `tests/unit/test_wave6_enzymes_pcr_primers.py`:
  - **`enzyme_info` & REBASE truth:** Verify `EcoRI`, `BamHI`, `BglII`, `NdeI`, `NotI`, `BsaI`, `BsmBI`, `SmaI` match `Bio.Restriction` canonical recognition sites, cut offsets, `min_5prime_flank_bp`, compatible overhangs (`BamHI` <-> `BglII`), and non-cutters on a test plasmid. Verify Fred prompt integration never allows enzyme guesses without calling `enzyme_info`/`digest`.
  - **PCR `Tm`/`Ta` & 5'-OH physics:** Verify Q5 vs Phusion vs Taq `recommended_ta_c` calculations, `−0.6 °C / % DMSO` shift, `tm_tolerance_c` warning when user sets mismatched `annealing_temp_c`, and that unmodified `pcr` products carry `phosphorylated=False` (failing vector ligation with rSAP vector until T4 PNK or RE cleavage).
  - **Cleavage near linear ends:** Assert `digest` warns on an unpadded terminal `NdeI` (`pos=0`) site and passes after `primer_design` prepends `recommended_clamp_seq`.
  - **Primer Design v2:** Construct a plasmid containing a homologous repeat near `target_start` -> verify `primer_design` v2 (`nuklain_thal` and `primer3_core`) rejects off-target candidates, rejects 3' tail snapback hairpins (`hairpin_tm > max_hairpin_tm`), enforces `end_stability_dg` bounds, and detects cross-dimers in `mode="check_pool"`.
  - **SOE-PCR (2, 4, 8 fragments) & Silent Sites:** Assemble 2-fragment, 4-fragment, and 8-fragment SOE-PCR constructs (with `configs/features/linkers_tags.toml` `(GGGGS)3` linker), verify exact reading-frame preservation, multi-parent `HistoryNode` DAG, intermediate + spliced gel bands; test `silent_site` CDS domestication removing `BsaI` without changing a single translated amino acid!
  - **Diagnostic Digest & Quantitative Protocols:** Rank diagnostic enzymes distinguishing Positive vs Empty/Parental vs Wrong-Orientation isomers (`min spacing >= 1.25x`), verify `export_protocol` outputs numeric `Ta °C`, fragment `ng` from `pmol`, actual enzyme `opt_temp_c` (`25 °C` `SmaI`), all excised byproduct bands, NTC + parental controls, and vendor Oligo Order `.tsv` flagging `>60 nt` primers.

### 9.2 Multi-Stage / Entry-Vector Cost Break-Even, Wizard & Docs
- `tests/unit/test_wave6_multistage_cloning.py`:
  - Assert `cloning_strategy` computes exact total nt, `>60 nt` synthesis tier jump, and break-even $N^*$ where Direct 1-Stage (`85 nt` Ultramer tails × $N$ inserts) becomes more expensive than a 2-Stage `BsaI` Entry Vector (`N <= 2` prefers Direct; `N >= 4` prefers 2-Stage Entry Vector).
  - Run `multistage_entry_vector` wizard end-to-end creating Stage 1 Entry Vector + Stage 2 Recombined Construct, verifying full linked pedigree DAG, 2-stage protocol, and `docs/multistage_cloning_guide.{md,html}` contract checks.

### 9.3 Classic Sanger `.ab1`, Nanopore Circular Verification & `align` Tool
- `tests/unit/test_wave6_align_sanger_nanopore.py`:
  - **Synthetic binary ABIF `.ab1` generator fixture:** Construct valid binary ABIF records with permuted `FWO_1` (`"CGAT"` vs `"GATC"`), `DATA9–12` Gaussian trace peaks, `PLOC2`, and `PCON2` Phred profiles; test low-Q end trimming, **mixed/heterozygous secondary peak (`30%` second channel -> ambiguous call alert; `15%` noise -> ignored)**, and `+1`/`-1` circular alignment across `origin = 0` discovering SNPs/1-bp indels/frameshifts.
  - **Whole-plasmid Nanopore:** Permute a 6 kb synthetic plasmid sequence cyclically by `+1,847 bp`, reverse-complement it, inject 1 SNP + 1 transposon-like 12 bp insertion, export as `.fastq`, and assert `align(mode="verify_plasmid")` recovers rotation offset `1847`, `-1` strand, and both exact mutations on native reference coordinates.
  - **MSA consensus:** Align 5 orthologous variants with gaps and assert conserved consensus and pairwise identity matrix.

### 9.4 Combined Bio-Connectors (Offline Vectors, Addgene, NCBI Search/Locus, Ensembl & Local BLAST)
- `tests/unit/test_wave6_connectors.py`:
  - Query `configs/vectors/` (~36 standard plasmids) by resistance, origin, and promoter and open into `SequenceRecord` with intact features.
  - Mock `httpx.MockTransport` fixtures testing `addgene` (with and without `ADDGENE_API_KEY`), `ncbi` (`esearch` + `esummary` + `seq_start..seq_stop` locus extraction preserving offset features), `ensembl` gene/sequence/annotation fetch, and offline `<1 s` `local_blast` finding a homologous protein ortholog (`tblastn`) inside a 200 kb multi-contig bacterial chromosome fixture and chaining directly to `primer_design`.

### 9.5 Fred Skills, Calibrated Guards, Qwen Profiles & `opencode`/`agy` Harness
- `tests/unit/test_wave6_fred_guards_skills_agents.py`:
  - **Guard Calibration Matrix:** Replay 10 benign `25,000`-char complex cloning `<think>` traces containing valid plasmid/enzyme repetition -> assert **`0` false-positive loop breaks**; replay `<think>` repetition, visible prose repetition, `synthesis` repetition, `A <-> B` oscillating tool cycles, and stalled async stream iterators -> assert **`100%` catch within configured window**.
  - **Qwen Sampling Params & `load_skill`:** Inspect mocked `AsyncOpenAI` request kwargs confirming `temperature=0.6`, `top_p=0.95`, `presence_penalty=0.0`, and `extra_body={"top_k": 20, ...}` on Qwen profiles; verify compact base prompt stays small while `load_skill("multistage_cloning")` hydrates detailed skill guidance on demand.
  - **Live `/mcp` + `opencode` / `agy` Runner:** Assert `GET /mcp` SSE/`405` + `Mcp-Session-Id`, `build_opencode_config_content` sets named-agent `permission` + `tools`, NDJSON parsers extract clean Markdown & tool cards from `opencode --format json` and `agy --output-format stream-json`, auth prompt early-abort works in `< 1 s`, and `nkl agent doctor --json` diagnoses missing vs ready setups accurately.

### 9.6 UI Contrast WCAG Gate, Selection Gestures & `B16`–`B22` E2E Workflows
- **Node UI Unit Tests (`packages/ui/tests/ui_wave6_*.test.ts`):**
  - `pickContrastingTextColor` WCAG `>= 4.5:1` ratio across `#ffffff`, `#ffff00`, `#ccffcc`, `#0f172a`, `#0284c7`, `#e11d48`.
  - Feature-to-Feature drag, Primer-to-Primer amplicon selection, `Click` + `Shift+Click` across Map/Linear/Sequence (`Alt+Drag` rotation), pointer drag without DOM tear-down loss, `Map -> Sequence` auto-scroll offset math with multi-lane features, `"Auto Fit (10 bp)"` responsive resize math, enzyme `[site_start, site_end)` click selection, live selection Mini-HUD (`Tm`/`GC%`), Fred `SelectionContext` enrichment, and 4-color ABIF chromatogram strip canvas rendering.
- **Upgraded `nkl ui audit` (`scripts/ui_visual_cycle.py`):**
  - Load a construct containing `#ffffff` and `#ffff00` SnapGene features and assert every rendered feature label pill/arc & sequence badge passes computed foreground/background contrast `>= 4.5:1` (`white-on-white == 0`) alongside zero clipped/offscreen controls at `1024x768`, `1280x720`, and `1920x1080`.
- **7 New End-to-End Biologist Workflows (`tests/e2e/test_wave6_workflows_b16_b22.py`):**
  - **`B16`**: 4-fragment SOE-PCR with `(GGGGS)3` linker -> Stage 1 & Stage 2 simulation -> quantitative protocol + Microsynth oligo order TSV export.
  - **`B17`**: 5-fragment Gibson vs 2-Stage Type IIS Entry Vector (`cloning_strategy`) -> execute `multistage_entry_vector` for 5 variants -> verify linked pedigree & oligo cost savings.
  - **`B18`**: `local_blast` bacterial homolog hunt -> extract ±500 bp locus -> silent CDS internal `BsaI` domestication -> Q5 PCR (`Ta` with 3% DMSO, `phosphorylate_primers=False`) -> directional digest with 5' leader clamps -> `suggest_diagnostic` gel with `Uncut`, `Parental (-)`, `Wrong-Orientation (-)`, and `Positive (+)` lanes.
  - **`B19`**: Classic `.ab1` forward/reverse trace verification flagging a synthetic 30% mixed-colony peak + circularly permuted Nanopore `.fastq` plasmid QC catching 1 SNP + 1 indel.
  - **`B20`**: Full UI workbench flow (render plasmid with `#ffffff` SnapGene features -> verify contrast -> Feature->Feature & `Shift+Click` selection -> switch to `Sequence` verifying auto-scroll & `Auto Fit 10 bp` wrap -> click interactive enzyme lane selecting motif -> simulate PCR via `PrimerPcrBar` `Ta` setting -> inspect Chromatogram strip).
  - **`B21`**: Mocked Qwen Fred turn with active dragged selection -> verifies `SelectionContext` arrives -> loads skill via `load_skill` -> survives benign long thinking trace without false positive -> trips cleanly on `A <-> B` tool cycle -> sends expected `extra_body` params.
  - **`B22`**: Full daemon `/mcp` Streamable HTTP + mock `opencode` (`--format json`) and `agy` (`--output-format stream-json`) subagents inspecting/modifying an active construct live + `nkl agent doctor --json`.

---

## 10. Phased Execution Roadmap & Tracking Checklist (`Phase 6.0` – `Phase 6.6`)

### Phase 6.0 — Enzyme Registry, Linkers, Bundled Vectors & Core Schemas (`foundation`)
- [x] Merge `Bio.Restriction.CommOnly` (~600+ REBASE commercial enzymes) + `configs/enzymes/rebase_commercial.toml` metadata (`min_5prime_flank_bp`, `recommended_clamp_seq`, buffer %, compatibility, heat inactivation).
- [x] Build `enzyme_info` 5-file tool (`packages/core/src/nuklain/tools/enzyme_info/`) + `GET /api/enzymes` daemon endpoint.
- [x] Create `configs/features/linkers_tags.toml` curated fusion linkers/tags + E. coli/universal codon usage table.
- [x] Curate ~36 standard permissive plasmids under `configs/vectors/` (`vectors_index.toml`).
- [x] Extend `LLMProfile`, `WorkspaceContext` (`selection_strand`, `selection_summary`, `selected_primer_details`), and `pcr/schema.py` (`Tm`/`Ta`/ion/DMSO/5'-P/thermocycler settings) + regenerate `packages/ui/src/generated/schemas.ts`.

### Phase 6.1 — Wet-Lab Cloning Engine, PCR `Tm`/`Ta`, Primer v2 & Silent Site Engineering (`cloning-core`)
- [x] Upgrade `polymerases.toml` (`ta_rule`, cycling temps) & `pcr/tool.py` (`recommended_ta_c`, `thermocycler_program`, 5'-OH `__nkl_left_end`/`__nkl_right_end` attachment).
- [x] Upgrade `digest` (`min_5prime_flank_bp` warnings, `suggest_diagnostic` multi-control ranker) & `ligation` (5'-OH vs rSAP rejection hints, compatible-end hybrid scars).
- [x] Upgrade `primer_design` to v2 (template-wide off-target screening during selection, `end_stability_dg` + chimeric 3' snapback checks, `"nuklain_thal" | "primer3_core"`, `check_pool`, auto 5' RE leader clamps).
- [x] Build `soe_pcr` 5-file tool + `configs/wizards/soe_pcr/` wizard (2–8 fragments, Stage 1/2 simulation, linker support, multi-parent DAG).
- [x] Upgrade `gibson` (`2–8` part wizard UI, chewed-back ssDNA 50 °C hairpin check, internal repeat screen).
- [x] Implement `seq_edit(operation="silent_site")` CDS domestication & SDM restriction watermarking + vendor Oligo Order Sheet exporter (`.tsv`/`.csv` + `>60 nt` alert).

### Phase 6.2 — Multi-Stage Entry-Vector Intelligence & Quantitative Bench Protocols (`strategy-protocols`)
- [x] Build `cloning_strategy` 5-file tool (`packages/core/src/nuklain/tools/cloning_strategy/` · Direct vs 2-Stage Entry Vector vs Hierarchical cost/tier/risk optimizer + $N^*$ break-even).
- [x] Build `configs/wizards/multistage_entry_vector/` 4-step UI/CLI wizard (`Stage 1 Entry Vector` + `Stage 2 Recombined Construct` + live variant cost table).
- [x] Upgrade `history/protocol.py` (polymerase-calculated `Ta °C`, enzyme `opt_temp_c`, `DpnI`, `pmol -> ng -> µL` pipetting tables, excised digest bands, agarose %/ladder, mandatory NTC/parental/uncut controls).
- [x] Author & render `docs/multistage_cloning_guide.{md,html}` plus full tool & wizard `README.{md,html}` docs.

### Phase 6.3 — Alignment (`align`), Classic Sanger `.ab1`, Nanopore QC & Combined Connectors (`align-connectors`)
- [x] Implement `packages/core/src/nuklain/io/abif.py` (`FWO_1` 4-channel trace mapping, Phred trim, `>=25%` double-peak detector) and register `.ab1`/`.abi`/`.scf`/`.fastq` in `io/dispatch.py` & `/api/sequences/open`.
- [x] Build `align` 5-file tool (`packages/core/src/nuklain/tools/align/` · `pairwise` circular/strand-aware, `msa` 2–50 sequences, `verify_plasmid` Sanger contig + rotated Nanopore QC).
- [x] Upgrade `connectors` (`vector_library`, `addgene` public + `ADDGENE_API_KEY`, `ncbi` `esearch`/`esummary`/sub-locus `efetch`, `ensembl` REST, and `<1 s` offline `local_blast` alongside `ncbi_blast`).

### Phase 6.4 — Fred Skills, Calibrated Guards, Qwen Profiles & `opencode`/`agy` Fixes (`agents-fred`)
- [x] Create 8 `configs/skills/*/SKILL.md` playbooks + `load_skill` tool and streamline `configs/prompts/fred_system.md`.
- [x] Calibrate `ReasoningLoopGuard` (sliding 3k window, 48-char n-gram, consecutive-sentence Jaccard across `<think>`, prose, and `synthesis`), add `ToolCycleGuard` & `chunk_stall_timeout_s`.
- [x] Forward `top_p`, `presence_penalty`, `frequency_penalty`, and `extra_body` in `FredAgent` and configure tuned Qwen3.6/3.8 presets in `configs/llm_profiles.toml`.
- [x] Make `/mcp` MCP `2025-03-26` Streamable HTTP compliant + fix `OPENCODE_CONFIG_CONTENT` named-agent `permission`/`tools` + parse `opencode run --format json` NDJSON.
- [x] Fix `nkl-agy-bwrap.sh` `~/.gemini/config/mcp_config.json` path, D-Bus keyring / writable OAuth staging + `GEMINI_API_KEY` support, `--output-format stream-json` parsing, early login prompt detection, `nkl agent doctor`, and UI "Agent Connection & Login Setup" modal.

### Phase 6.5 — Workbench UI Polish, Chromatogram Strip & Bug Fixes (`ui-workbench`)
- [x] Fix map contrast (`pickContrastingTextColor` WCAG `>=4.5:1`, pale/white SnapGene feature normalization, curved arc labels, external feature `leader` callouts, non-overlapping Linear Map enzyme pills).
- [x] Implement pointer-capture continuous sequence drag, Feature-to-Feature drag, Primer-to-Primer amplicon selection, universal `Click` + `Shift+Click` (`Alt+Drag` map rotation), Live Selection Mini-HUD (`bp`, `aa`, `GC%`, `Tm`), and Fred Selection Chip.
- [x] Add `Map -> Sequence` auto-scroll on tab mount & Cut jumps (with cumulative variable lane heights) + `"Auto Fit (10 bp)"` `ResizeObserver` wrapping.
- [x] Replace ASCII `✂` track with interactive clickable enzyme badges directly over `[site_start, site_end)` + staggered `5' ▼`/`3' ▲` cut ticks hydrated from `/api/enzymes`.
- [x] Add `Polymerase` / `Ta (°C)` / `DMSO %` controls to `PrimerPcrBar`, `Primers` pane, and `[pcr]` Settings modal; build classic synchronized 4-color `TraceAlignmentViewer` chromatogram strip; fix `context_menu.ts` & `primer_pcr_bar.ts` bugs and expand context actions + `build_dist.ts`.

### Phase 6.6 — Verification Gates, Visual WCAG Audit, `B16`–`B22` E2E & HTML Docs Sync (`qa-e2e`)
- [x] Implement unit test suites (`test_wave6_enzymes_pcr_primers.py`, `test_wave6_multistage_cloning.py`, `test_wave6_align_sanger_nanopore.py`, `test_wave6_connectors.py`, `test_wave6_fred_guards_skills_agents.py`, `ui_wave6_*.test.ts`).
- [x] Upgrade `scripts/ui_visual_cycle.py` (`nkl ui audit`) to enforce WCAG `>=4.5:1` label contrast on `#ffffff`/`#ffff00` SnapGene features across 3 viewports.
- [x] Implement & pass `tests/e2e/test_wave6_workflows_b16_b22.py` (`B16`–`B22`).
- [x] Render all `.md` -> `.html` docs via `scripts/md_to_html.py`, verify `md_to_html.py --check`, `check_attribution_and_docs.py`, `ruff`, `mypy --strict`, Node UI tests, `nkl plugin check --self-test`, `nkl wizard check`, `nkl agent doctor`, and full `pytest -q` (zero failures).

---

**Attribution:** Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
