# NuklAIn — Wave 7 Agentic Reliability, Ergonomic Tool Contracts, Restriction Enzyme UX, Resilient Port Binding & Annotation Inheritance Plan

[Development Progress Dashboard](progress.md) · [Wave 7 Completion Record](../waves/wave_7.md) · [Architecture & Swarm Plan](plan.md) · [Wave 4 UI & Wizards Plan](ui_plan.md) · [Wave 5 Plan](wave5_plan.md) · [Wave 6 Plan](wave6_plan.md) · [Repository README](../../README.md) · [Wave 0](../waves/wave_0.md) · [Wave 1](../waves/wave_1.md) · [Wave 2](../waves/wave_2.md) · [Wave 3](../waves/wave_3.md) · [Wave 4](../waves/wave_4_ui.md) · [Wave 5](../waves/wave_5.md) · [Wave 6](../waves/wave_6.md) · [Wave 7](../waves/wave_7.md)

> [!NOTE]
> **Document Status:** `COMPLETED — [Wave 7 Verified]` — Full implementation, automated Python/UI test verification, visual WCAG audit, and live 12-task cross-model empirical benchmark recorded in [docs/waves/wave_7.html](../waves/wave_7.md) and [docs/waves/wave7_bench_results.json](../waves/wave7_bench_results.json).

---

## 1. Executive Summary & Two-Track Architecture

Wave 6 delivered NuklAIn's full deterministic cloning, REBASE enzyme lookup, multi-fragment `soe_pcr` / `gibson` assembly, multi-stage `cloning_strategy`, Sanger `.ab1` trace QC, and `opencode` / `agy` MCP attachment engine. Yet both live telemetry from `.nuklain/execution.jsonl` (`[125]`–`[189]`) and our 11-run empirical benchmark of `FredAgent` on local `Qwen/Qwen3.6-35B-A3B-FP8` show why everyday workflows still stumble: **model-facing tool ergonomics, schema/output sizing, guard calibration, UI-sync safety, and day-to-day enzyme & port QoL polish**.

**Wave 7** bridges that gap across **two tightly coupled tracks**:

1. **Track A — Agentic Reliability, Speed & Unified Tool Ergonomics (`W7-A1` – `W7-A9`):**
   - Replaces both the **over-pruned 12,689-char `FredAgent` schema** (which stripped `target_start`, `target_end`, `fwd_enzyme`, `rev_enzyme`, `output_path`, and `fragments`) and the **bloated 201,342-byte (`/mcp`) raw Pydantic schema dump** (which lacked `construct_id` and returned uncompacted 68 KB blobs) with **one unified ~26–34 KB ergonomic contract** backed by handle-only compaction, strict unknown-parameter rejection across all surfaces (`gui`, `cli`, `fred`, `mcp`, `python`), and full debug logging.
   - Fixes false-positive loop/error breakers (`ReasoningLoopGuard`, `RepeatErrorBreaker`), adds small-model damage guards (mass-deletion guard, circular whole-plasmid primer guard, pre-write backups, construct-ID consistency), auto-loads workspace & vector-library constructs on first reference, adds missing micro-actions (`add_primer`, boolean `query_features`, `2,500 bp` window), and configures **`Off` | `Fast` | `Auto` | `Deep`** thinking modes in `configs/llm_profiles.toml` + external CLIs (`agy --effort`, `opencode` options) — benchmarked across **12 tasks (`B1`–`B12`)** comparing Local Qwen, SciCORE, `agy-flash`, and `agy-pro`.
2. **Track B — Workbench Quality-of-Life, Restriction Enzyme UX & Annotation Inheritance (`W7-Q1` – `W7-Q5` + Bonus `W7-B1` – `W7-B5`):**
   - Delivers **conflict-free dynamic port binding** (`8765..8796` + ephemeral OS fallback with smart workspace instance reuse).
   - Ships **curated default restriction enzyme sets** (`standard_cloning.txt`, **47 core cloning workhorses**) and supports **user-curated plain-text `.txt` enzyme lists** editable from disk or the UI.
   - Upgrades sequence and map **enzyme visualization** to true monospace `ch`-grid alignment directly above the `5'` DNA strand, crisp inter-base cut marks, local dual-strand stepped cleavage diagrams (`5'-G▾AATTC-3'` / `3'-CTTAA▴G-5'`) when an enzyme is selected, and accurate map tick anchors.
   - Replaces click-accumulation with **standard `Click` (select single enzyme) vs `Ctrl/Cmd+Click` (toggle `1..N` enzymes without a 2-enzyme cap)** plus a multi-fragment **Virtual Digest Bar & Fragment Saver** (`.nkl`, `.dna`, `.gb`, `.fasta`).
   - Unifies **full partial-feature, primer, and 3D-structure inheritance** across `pcr`, `digest`, `seq_edit(slice)`, `soe_pcr`, `golden_gate`, and Virtual Gel band extraction, implements all five bonus QoL upgrades (`W7-B1`–`W7-B5`), and simplifies documentation attribution to page footers only.

```mermaid
flowchart LR
  UI["Workbench UI (ch-Grid Enzymes, Click/Ctrl+Click Digest, Save Dialog, Reasoning Pill)"]
  PORT["Port & Session Manager (Reuse Healthy Daemon or Probe 8765..8796 + Ephemeral Fallback)"]
  WS["WebSocket /ws/fred & Safe Diff-Aware Sync (No Slice/Parallel Clobbering)"]
  ROUTER["Adaptive Thinking Router (Fast / Auto / Deep + Loop Fallback Retry)"]
  SCHEMA["Unified Ergonomic Schema & Alias Layer (~26 KB, Construct Handles, Strict Unknown-Key Errors)"]
  RESOLVER["Auto-Loading Construct & Ephemeral Fragment Resolver (Workspace + configs/vectors/)"]
  TOOLS["Biology Core (project_interval_annotations, seq_edit add_primer, seq_inspect 2.5kb/OR, Enzyme .txt Sets)"]
  AGENTS["External CLI Agents (agy, opencode via Slim /mcp) & Native FredAgent"]

  UI <--> PORT
  UI <-->|"Selection, Context, Frag Saver"| WS
  WS <--> ROUTER
  AGENTS <-->|"Same Handle Contract + Compact Outputs"| SCHEMA
  ROUTER <--> SCHEMA
  SCHEMA <--> RESOLVER
  RESOLVER <--> TOOLS
  TOOLS -->|"Safe Active vs Background Broadcast"| WS
```

---

## 2. Empirical Error Forensics & Live 8-Task Fred Benchmark Results

### 2.1 Historical Telemetry Audit (`.nuklain/crashes.jsonl` & `.nuklain/execution.jsonl*`)

Inspecting all live daemon/agent runs across `mcp`, `fred`, `gui`, and `cli` surfaces revealed seven concrete failure patterns already hitting real user sessions:

1. **Massive `/mcp` Schema & Uncompacted Record Bloat (`[125]`–`[189]`):**
   - `server.py` (`tools/list`, lines `2546–2555`) serialized raw Pydantic `model_json_schema()` for all 25 tools totaling **201,342 bytes (~57.5k tokens)** while **omitting `construct_id`** from every tool schema (even though `_run_mcp_tool_call` runs `resolve_construct_inputs`!).
   - `/mcp` `tools/call` (lines `2557–2572`) returned uncompacted `json.dumps(res_dict)`, dumping **68,629-byte** `pBAD24_Hcp2_only` JSON (with 4 ancestors and full chunked DNA) into context. Both `opencode-local` and `agy` then streamed all ~69 KB of `SequenceRecord` JSON token-by-token inside tool arguments across **17 calls** (`19–27 s` per call).
2. **Silent Parameter Dropping (`[127]`, `[128]`, `[130]`):**
   - Lost in the 201 KB schema, `opencode-local` passed `{"fwd_start": 1842, "fwd_end": 1862, "rev_start": 2703, "rev_end": 2723, "path": "pBAD24.nkl", "product_name": "AmpR_bla"}` to `primer_design`, whose `InputModel` (`extra="ignore"`) silently discarded every key, defaulted to `[0, 6271)`, and designed wrong whole-plasmid primers. Similarly, `annotate` silently ignored `{"position": 1830, "window": 40}` and ran a **16.5 s** full-plasmid scan.
   - Prior `FredAgent` calls similarly passed camelCase `annealingTempC` to `pcr`, which was silently ignored.
3. **Read-Only / Background Outputs Hijacking the Active UI (`[131]`–`[132]`, `[133]`–`[185]`):**
   - `seq_edit(operation="slice")` kept `record.id = "ligated_product"`, and `_sync_tool_output_to_ui` (`server.py:1133–1176`) overwrote the live 6,271 bp circular plasmid in the browser with a **40 bp linear snippet**.
   - Every reference lookup (`pUC19`, `pKD4`, `pcr` test runs) switched `active_construct_id`, thrashing the UI view repeatedly (including an out-of-order switch back to `pKD4` after a 7.3 s `annotate` finished).
4. **Parallel Calls with Stale Snapshots Clobbering Edits (`[182]`–`[189]`, `[156]`–`[157]`):**
   - Three parallel `primer_design` calls from `agy` on `pUC19` carried the initial 0-primer snapshot; each response overwrote `open_records["pUC19"]`, wiping out previously saved `ampR` and `lacZ_alpha` primers.
   - Parallel `seq_edit(annotate)` calls using `pBAD24_Hcp2_only` coordinates (`2693..2713`) accidentally passed `pKD4` (`2,626` bp) in `record`, corrupting `pKD4` on `[156]` and raising `ValueError: Interval [2693, 2713) out of bounds` on `[157]`.
5. **`primer_bind` Feature vs First-Class `Primer` Object Mismatch (`[165]`–`[169]`):**
   - `seq_edit(annotate, feature_type="primer_bind")` creates a `Feature` only, not a `Primer` in `record.current.primers`, leaving the UI Primers track and `seq_inspect(inspect_window)` primer counters empty.
6. **`query_features` Boolean Substring Trap (`[167]`):**
   - `seq_inspect(query_features)` (`tool.py:235–246`) checked literal `q_low in haystack`, returning **0 matches** for `"bla_fwd_primer OR bla_rev_primer OR primer_bind"`.
7. **Repeated Crash Patterns in `.nuklain/crashes.jsonl`:**
   - `seq_inspect(inspect_window)` exceeding `max_window_bp = 300` (2× on 861 bp `AmpR`), `inspect_window` missing `start`/`end` (2×), `workspace_ops(run_command)` missing `argv` (2×), `workspace_ops(read_file, "configs/vectors/pBAD24.nkl")` missing stock vector (1×).

### 2.2 Live 8-Task Graduated Benchmark (`Qwen/Qwen3.6-35B-A3B-FP8`)

We benchmarked `FredAgent` end-to-end inside isolated `/tmp` workspaces across 8 realistic wet-lab tasks on `local_openai_compat` (`enable_thinking=True`), plus a 3-task speed/reliability comparison on `local_qwen_fast_tools` (`enable_thinking=False`) — **11 live runs total**:

| Task ID | Tier & Realistic User Goal | `local_openai_compat` (`enable_thinking=True`) | `local_qwen_fast_tools` (`enable_thinking=False`) | Primary Root Cause Observed |
| :--- | :--- | :--- | :--- | :--- |
| **`B1_open_inspect`** | **Tier 1 (Easy):** Open `pUC19`, report exact length/topology, MCS unique cutters (`2080..2150`), and `AmpR` coords/strand | **FAIL** · `73.4 s` · `2` steps · `0` tools (`err=0`) | **PASS** · **`10.8 s`** · `7` steps · `6` tools (`err=0`) | False-positive `ReasoningLoopGuard` (`48-char pattern repeated 4 times within 3000-char window`) aborted `<think>` before Step 1 emitted its first tool call! |
| **`B2_selection_cds_qc`** | **Tier 1 (Easy-Med):** Inspect active map selection `[614, 1325)` on `pBAD24_Hcp2_only.dna`, identify protein, AA length, internal stops, internal `BamHI` | **PASS** · `38.9 s` · `3` steps · `2` tools (`digest`, `translate`) | — | Solved accurately (`msfGFP`, 238 aa, 0 stops, no `BamHI`), but spent `38.7 s` in `<think>` vs `0.19 s` tool runtime. |
| **`B3_tailed_pcr_export`** | **Tier 2 (Medium):** Design `EcoRI`/`HindIII`-tailed Q5 primers for `lacZ_alpha` (`2102..2315`) on `pUC19`, run `pcr`, export `lacZ_amplicon.fasta` | **FAIL** · `52.6 s` · `3` steps · `1` tool (`seq_inspect`) | **FAIL** · `47.7 s` · `15` steps · `15` tools (`err=2`) | Thinking profile killed by `ReasoningLoopGuard`. Fast profile couldn't see `target_start`/`target_end`/`fwd_enzyme` in pruned `primer_design` schema (`mode='pair'` only), read raw `.nuklain/blobs/*.json`, then called `seq_edit(operation="revcomp", sequence="...")` which **reverse-complemented the entire `pUC19` plasmid in place**, spending the rest of its steps failing to undo (`history_restore` -> `op_0000`)! |
| **`B4_bamhi_compatible_hack`** | **Tier 2 (Medium):** Look up commercial enzymes compatible with `BamHI` via REBASE and explain hybrid scar recutting | **PASS** · **`9.9 s`** · `2` steps · `1` tool (`enzyme_info`) | — | Clean 1-shot `enzyme_info(action="compatible_ends", enzyme="BamHI")` returning `BglII`, `BclI`, `MboI`, and `GGATCT` hybrid scar analysis. |
| **`B5_directional_clone_and_diag`** | **Tier 3 (Hard):** Clone `KanR` (`1276..2092`) from `pKD4` into `pUC19` (`EcoRI`/`BamHI`), save circular `pUC19_KanR.nkl`, suggest diagnostic digest | **FAIL** · `97.5 s` · `9` steps · `14` tools (`err=4`) | **FAIL** · `4.6 s` · `2` steps · `2` tools (`err=2`) | **4 compounding bugs:** (1) `workspace_ops(list_files, path=abs_ws)` threw `PermissionError`; (2) `ui_control(open_construct, "pKD4.nkl")` failed because `.nkl` suffix wasn't stripped for vector library; (3) `primer_design` failed on `background_construct_ids=["pUC19"]` in `/tmp` workspace, and Fred guessed `start`/`end` instead of pruned `target_start`/`target_end` (silently ignored!); (4) on fast profile, 2 parallel `seq_inspect` calls on unloaded vectors tripped `RepeatErrorBreaker` on Step 1! |
| **`B6_soe_pcr_fusion`** | **Tier 3 (Hard):** 2-fragment `soe_pcr` fusing `lacZ_alpha` (`2102..2312` on `pUC19`) + `GGGGS` linker + `KanR` (`1276..2092` on `pKD4`) -> `lacZ_KanR_fusion.nkl` | **FAIL (TIMEOUT)** · `110.0 s` · `7` tools (`err=1`) | — | `seq_inspect(inspect_window, 1276..2092)` failed (`816 bp > max_window_bp 300`), forcing 3-chunk manual read (`1276..1576..1876..2092`), then Qwen timed out manually calculating primer/linker bases in `<think>` instead of calling `soe_pcr` (`fragments` and linker params were pruned from schema!). |
| **`B7_multistage_strategy`** | **Tier 4 (Strategy):** Quantitatively compare 1-stage Gibson vs 2-stage `pUC19` entry vector for 24 × 2.4 kb SDM variants into `pET28a` | **PASS** · **`20.6 s`** · `2` steps · `2` tools (`load_skill`, `cloning_strategy`) | — | Loaded `multistage_cloning` skill + ran `cloning_strategy` in parallel on Step 1; produced exact oligo nt & cost comparison (`\$1,006` direct vs `1,908 nt` / `\$1,186` entry vector). |
| **`B8_export_snapgene_and_protocol`** | **Tier 2–3 (Workflow/I/O):** Export `pBAD24_Hcp2_only.dna` as `verified_construct.dna` and write wet-lab protocol `protocols/hcp2_protocol.md` | **FAIL** · `11.4 s` · `4` steps · `4` tools (`err=2`) | — | Pruned `convert` schema hid `output_path` (overwrote input file instead of `verified_construct.dna`); pruned `seq_inspect` `action` enum hid `export_protocol`; Fred tried `workspace_ops.read_file` on `.dna`, tripping `RepeatErrorBreaker` + `ReasoningLoopGuard` on the repeated 77-char temp path! |

> [!WARNING]
> **Headline Quantitative Finding:** Default `local_openai_compat` solved **37.5% (`3/8`)** with **3 guard/timeout aborts**, while `local_qwen_fast_tools` solved **`B1` in `10.8 s`** (vs `73.4 s` fail) yet still hit **2/3 failures** purely from **over-pruned parameter schemas (`12,689` chars hiding `target_start`, `fwd_enzyme`, `output_path`, `fragments`, `export_protocol`)** and **per-call `RepeatErrorBreaker` trips on parallel calls**.

### 2.3 Catalog of 12 Verified Agentic Root Causes (`W7-DIAG-01` – `W7-DIAG-12`)

| ID | Root Cause | Code Location | Observed Impact |
| :--- | :--- | :--- | :--- |
| **`W7-DIAG-01`** | **Over-pruned `build_compact_agent_tools` schema** (`14,500`-char cliff drops `properties` to `<= 4` keys & strips enums) | `packages/core/src/nuklain/agent/guards.py:292–430` | `primer_design` shows only `['construct_id', 'input_path', 'sequence', 'mode']`; `convert` hides `output_path`; `soe_pcr` hides `fragments`; `seq_inspect` hides `export_protocol`. |
| **`W7-DIAG-02`** | **Bloated uncompacted `/mcp` `tools/list` (`201 KB`) & `tools/call` (`69 KB`)** | `packages/core/src/nuklain/daemon/server.py:2546–2572` | External CLI agents (`opencode`, `agy`) burn ~57k tokens on schemas, lack `construct_id` in `inputSchema`, and re-stream 69 KB JSON per call (`19–27 s`/call). |
| **`W7-DIAG-03`** | **Silent Pydantic `extra="ignore"` parameter dropping** | All `schema.py` `InputModel` classes + `fred.py` / `server.py` | Unknown/aliased keys (`fwd_start`, `start`/`end`, `path`, `annealingTempC`) silently vanish, running wrong whole-plasmid defaults (`0..6271` primers, full-plasmid `annotate`). |
| **`W7-DIAG-04`** | **Aggressive `ReasoningLoopGuard` false positives (`48`-char window `>= 4`)** | `packages/core/src/nuklain/agent/guards.py:582–690`, `fred.py:1640–1760` | Normal `<think>` reasoning over coordinate tables or repeated long file paths/errors trips the guard and aborts the turn with no fallback. |
| **`W7-DIAG-05`** | **`RepeatErrorBreaker` counts parallel sibling calls across one step** | `packages/core/src/nuklain/agent/guards.py` & `fred.py` | Calling `seq_inspect` on `pKD4` + `pUC19` in parallel in Step 1 trips the breaker before the model sees the first error. |
| **`W7-DIAG-06`** | **Live UI overwritten by `slice`, background vectors, and stale parallel records** | `server.py:1133–1176`, `seq_edit/tool.py:420` | `slice` keeps parent `id` and replaces plasmid view with 40 bp snippet; parallel `primer_design` overwrites earlier primers; `pUC19`/`pKD4` reads flip active tabs. |
| **`W7-DIAG-07`** | **Tools don't auto-load workspace files or `configs/vectors/` without prior open** | `construct_resolver.py:112–166`, `ui_control/tool.py`, `primer_design/tool.py` | `open_construct("pKD4.nkl")` fails on `.nkl` suffix; `background_construct_ids=["pUC19"]` fails in external workspaces; `digest` fragments aren't registered by ID for `ligation`. |
| **`W7-DIAG-08`** | **`seq_edit(revcomp)` flips whole plasmid when `sequence` is passed** | `packages/core/src/nuklain/tools/seq_edit/tool.py:595–640` | Passing `construct_id="pUC19", operation="revcomp", sequence="CAGTTC..."` ignores `sequence` and reverse-complements all 2,769 bp of `pUC19`! |
| **`W7-DIAG-09`** | **Missing `add_primer` & boolean `OR` in `query_features` & small `300 bp` window** | `seq_inspect/tool.py:210–289`, `seq_edit/schema.py` | Cannot attach custom oligos as `Primer` objects via `seq_edit`; `"A OR B"` returns 0 matches; reading 800+ bp ORFs forces multi-step pagination. |
| **`W7-DIAG-10`** | **`workspace_ops` rejects valid workspace absolute paths & blob peeking** | `packages/core/src/nuklain/sandbox.py` / `guards.py` | `workspace_ops(list_files, path=str(workspace_root))` raises `PermissionError`; `.nuklain/blobs/<sha>.json` references leak into LLM context, inviting `read_file` abuse. |
| **`W7-DIAG-11`** | **`always-on <think>` wastes `35–90 s` on simple inspection/cloning turns** | `configs/llm_profiles.toml`, `fred.py` | `enable_thinking=True` takes `7.3×` longer on simple tasks (`B1`) and times out trying to do primer arithmetic manually in `<think>` (`B6`). |
| **`W7-DIAG-12`** | **Missing `pBAD24` stock vector + duplicate `id="ligated_product"` collisions** | `configs/vectors/` & workspace `.nkl` files | `configs/vectors/` lacks `pBAD24`; saved `.nkl` products reuse generic `ligated_product` ID across distinct workspace files. |

---

## 3. Track A — Agentic Reliability, Speed & Unified Tool Ergonomics (`W7-A1` – `W7-A9`)

### `W7-A1` · Unified Ergonomic Agent Schema (`~26 KB`) for Both `FredAgent` & `/mcp`
- **Raise Compact Schema Budget (`36,000` chars ≈ `9k` tokens):** Refactor `build_compact_agent_tools(registry)` (`packages/core/src/nuklain/agent/guards.py`) so all 27 tools keep their real top-level domain properties, `enum` action lists, and 1-sentence descriptions without hitting the brutal `<= 4`-property cliff:
  - Always strip recursive heavyweight `$defs` (`SequenceRecord`, `AncestorRef`, `HistoryNode`, `CurrentState`) and replace `record` with **`construct_id: string`** (and `record_ids: string[]` for multi-fragment tools).
  - Explicitly keep high-value parameters on every tool: `primer_design` (`mode`, `target_start`, `target_end`, `fwd_enzyme`, `rev_enzyme`, `fwd_tail`, `rev_tail`, `flank_bp`, `name_prefix`, `polymerase`, `background_construct_ids`, `output_path`), `convert` (`construct_id`, `input_path`, `to_format`, `output_path`), `seq_inspect` (full `action` enum incl. `export_protocol`, `start`, `end`, `query`, `feature_type`, `output_path`, `format`), `soe_pcr` (`fragments`, `record_ids`, `output_path`, `product_name`), `workspace_ops` (`action`, `path`, `content`, `argv`, `pattern`, `limit`).
  - Verify `len(json.dumps(tools))` stays cleanly inside `24,000–35,000` chars (`< 7%` of `Qwen3.6`'s `131,072` context).
- **Serve the Same Ergonomic Schema & Compaction on `/mcp` (`daemon/server.py`):**
  - Update `tools/list` (`server.py:2546`) to return the slimmed ergonomic `inputSchema` (removing 170 KB of raw `SequenceRecord` JSON schema while adding `construct_id` / `record_ids` + flat optional `settings`), cutting `/mcp` schema footprint from **201,342 bytes -> < 36,000 bytes (~85% reduction)**.
  - Update `tools/call` (`server.py:2557`) to pass outputs through `compact_tool_result_for_llm()` before returning MCP text content, and scrub `.nuklain/blobs/<sha>.json` references from `compact_tool_result_for_llm` (replacing raw `SequenceRecord` payloads with handle summaries `{construct_id, name, length, topology, sha256, feature_count, primer_count, head_op}` + explicit tip *"Reference this construct by construct_id='<id>' in subsequent tool calls"*).

### `W7-A2` · Strict Validation Across All Surfaces, Full Debug Logging & Small-Model Damage Guards
- **Strict Validation & Full Debug Logging (`packages/core/src/nuklain/registry/recorder.py`, `packages/core/src/nuklain/agent/fred.py`):**
  - Inside `ExecutionRecorder.run_tool`, validate that `raw_input_dict` and `settings_overrides` contain **no unknown keys** beyond `spec.input_model` / `spec.settings_model` (`InvalidToolArgumentError` -> logged as `status="validation_error"` in `.nuklain/execution.jsonl` across `gui`, `cli`, `fred`, `mcp`, and `python`), preserving complete debug traces of every malformed call (and logging pre-recorder `AgentGuardBlocked` blocks in `FredAgent` too).
- **Ergonomic Alias Normalizer (`construct_resolver.py`, invoked on `fred` & `mcp` before `run_tool`):**
  - Maps unambiguous aliases: `path` -> `input_path`, `start`/`end` -> `target_start`/`target_end` on `primer_design`/`crispr_design`, `fwd_start`/`rev_end` -> target interval bounding box with notice, `product_name` -> `name_prefix`, and camelCase settings keys (`annealingTempC` -> `annealing_temp_c`). Remaining unknown keys fail loudly with valid parameter hints.
- **Small-Model Catastrophic Damage Prevention:**
  - **Construct-ID vs Record Consistency Guard:** Reject calls supplying a `construct_id` whose ID disagrees with a separately supplied `record.id` (`pKD4` vs `pBAD24`).
  - **Pre-Write Backup & Input Overwrite Shield:** Snapshot overwritten workspace files via `ChangeJournal`; refuse overwriting `.ab1`/`.scf` raw traces or repo source files; avoid self-overwriting source files in `convert` when `output_path` is omitted.
  - **`primer_design` Whole-Plasmid Guard (`whole_plasmid=False`):** Require `target_start`/`target_end` or `target_feature` on circular plasmids `> 1,200 bp` unless `whole_plasmid=True` is explicitly set (preventing accidental 6 kb bogus primers on `pair`/`overhang`).
  - **`seq_edit` Blast-Radius Guard (`allow_mass_deletion=False`):** Block accidental `> 80%` sequence erasures on constructs `>= 500 bp` unless `allow_mass_deletion=True`, and block ambiguous `revcomp(sequence=..., construct_id=...)` calls without `start`/`end`.

### `W7-A3` · Auto-Loading Construct/Vector Resolver & Session Ephemeral Fragment Store
- **Transparent Reference Resolution (`construct_resolver.py`, `ui_control/tool.py`, `primer_design/tool.py`):**
  - When `construct_id`, `record`, `record_ids`, or `background_construct_ids` names an ID or filename not yet in `open_records` (e.g. `"pUC19"`, `"pKD4.nkl"`, `"pBAD24_Hcp2_only.dna"`, `"pBAD24"`):
    1. Strip common extensions (`.nkl`, `.dna`, `.gb`, `.fasta`) when probing bundled `configs/vectors/` via deduplicated `[ws, find_repo_root(ws), find_repo_root(Path(__file__)), find_repo_root()]`.
    2. Auto-load workspace files (`list_workspace_sequence_files`) or stock vectors directly into memory without failing or requiring a separate `connectors` + `open_construct` dance.
- **Session Ephemeral Record Pool:**
  - When `digest` returns `fragments[*].record`, `pcr`/`soe_pcr` produces intermediates, or `wizard_run` returns `result.constructs`, register them in a bounded session `ephemeral_records` registry (`id`, `name`, stem) inside `FredAgent` and `daemon/server.py`.
  - `ligation`, `gibson`, `golden_gate`, `soe_pcr`, and `seq_inspect` resolve those fragment IDs (`"pUC19_frag_1"`, `"pKD4_KanR_pcr"`) seamlessly **without flooding the UI tab bar with transient intermediates**.

### `W7-A4` · Safe Live UI Sync, Optimistic Merge Protection & `seq_edit(revcomp)` Guard
- **Distinct Derived IDs for `slice` (`seq_edit/tool.py`):** Mint `f"{record.id}_slice_{inp.start}_{inp.end}"` (unless user supplies explicit `product_id`/`output_path`) so extracting a slice **never** overwrites the parent circular plasmid in `open_records` or the browser UI.
- **Foreground vs Background Sync (`daemon/server.py:_sync_tool_output_to_ui`):**
  - Broadcast `construct_updated` **without** stealing `activeConstructId` when an agent annotates/inspects a secondary background construct (`record.id != current active_construct_id`) unless the call was `ui_control(open_construct|select_construct)` or wrote an explicit `output_path` for a newly created plasmid (`ligation`, `gibson`, `golden_gate`, `soe_pcr`).
- **Stale-`head_op` Additive Merge Protection:** Track `head_op` and `primer_count`/`feature_count` on `open_records[cid]`; if two parallel `primer_design` or `seq_edit(annotate)` calls started from an older `head_op`, merge newly added `Primer` / `Feature` entries onto the latest in-memory `SequenceRecord` instead of overwriting earlier parallel additions!
- **`seq_edit(revcomp)` Safeguard:** If `operation="revcomp"` is called with a `sequence` string while also holding an injected `record` (and no `start`/`end`), reject with a clear error directing the agent to `seq_edit(sequence="...", construct_id=None)` or add a stateless helper mode, preventing accidental full-plasmid inversion.

### `W7-A5` · Recalibrated Loop, Path & Error Breakers (Zero False Positives)
- **Entropy-Aware `ReasoningLoopGuard` (`guards.py`):**
  1. Normalize text before hashing: mask POSIX/Windows paths, `sha256:...` digests, coordinate spans, and Markdown table rules (`| :--- |`) so legitimate tables or repeated temp paths never trip the guard.
  2. Raise sliding window repeat threshold to **72-char n-gram repeated `>= 5` times** within `3,000` chars **AND** require consecutive-sentence Jaccard similarity `>= 0.85` (true stuck loop) rather than structured enumeration.
  3. **Graceful Pre-Tool Recovery (`fred.py`):** If `ReasoningLoopGuard` fires inside `<think>` before any content or tool call was emitted on that step, **automatically retry that single step with `enable_thinking=False`** instead of aborting the turn!
- **Per-Step `RepeatErrorBreaker` (`fred.py` / `guards.py`):** Count repeated identical errors only across **distinct LLM steps** (or `>= 3` identical signatures), so 2 parallel sibling calls in Step 1 (`seq_inspect(pKD4)` + `seq_inspect(pUC19)`) are allowed to report feedback to the model together rather than aborting immediately.
- **Workspace Root Path Normalization (`sandbox.py` / `guards.py`):** Canonicalize absolute paths inside `workspace_root` (including `path == str(workspace_root)` -> `"."`) into relative workspace paths instead of raising `PermissionError`.

### `W7-A6` · 4-Tier Thinking Modes (`Off` | `Fast` | `Auto` | `Deep`) in `llm_profiles.toml` & External CLIs
- Extend `LLMProfile` & `[thinking_modes.{off,fast,auto,deep}]` in `configs/llm_profiles.toml` (`thinking_mode: Literal["off", "fast", "auto", "deep"] = "auto"`, `thinking_token_budget`, `reasoning_effort`):
  - **`off`:** Sends Qwen/vLLM `extra_body.chat_template_kwargs.enable_thinking = false`, `temperature = 0.2`, `top_p = 0.85` (zero `<think>` deliberation).
  - **`fast`:** Disables extended `<think>` on routine steps (or applies compact `thinking_token_budget = 512` with graceful HTTP-400 fallback), `temperature = 0.2`.
  - **`auto` (default):** Simple lookups run with `enable_thinking = false`; multi-step cloning/design prompts use `<think>` with a concise `< 180`-word directive on Step 1 only, then `enable_thinking = false` on tool-chaining Steps `2..N` & synthesis.
  - **`deep`:** Enables full `<think>` CoT across reasoning steps (`temperature = 0.6`, `top_p = 0.95`, `top_k = 20`), with `synthesis_enable_thinking = false`.
- **External CLI Propagation (`agy` & `opencode`):**
  - `nkl-agy-bwrap.sh`: `agy --effort` supports `low | medium | high | xhigh | max` (no `off` flag, so `off`/`fast` pass `--effort low` + prompt directive, `auto` passes `--effort medium`, `deep` passes `--effort high`).
  - `nkl-opencode-bwrap.sh`: injects `"chat_template_kwargs": {"enable_thinking": false}` into staged `opencode.json` local vLLM options for `off`/`fast`, and passes `--thinking` on `deep`.

### `W7-A7` · High-Leverage Tool Micro-Capabilities (`add_primer`, Multi-Term `query_features`, `2,500 bp` Window)
- **`seq_inspect` Upgrades (`packages/core/src/nuklain/tools/seq_inspect/`):**
  - Raise default `SettingsModel.max_window_bp` from **`300` -> `2,500` bp** so standard bacterial/reporter CDSs read cleanly in 1 call instead of 3–4 paginated calls.
  - Support boolean `OR` / comma / whitespace tokens in `query_features(query=...)` and automatically search `record.current.primers` alongside `record.current.features` when `feature_type` is omitted or `"primer"` / `"primer_bind"`.
- **`seq_edit` First-Class Primer Attachment (`packages/core/src/nuklain/tools/seq_edit/`):**
  - Add `operation="add_primer" | "remove_primer"` accepting `primer_sequence`, `primer_name`, `start`/`end`/`strand` (auto-matching 3' binding site + computing `tail_len` and SantaLucia `tm` when coordinates are omitted!), appending real `Primer` models to `record.current.primers`.
- **`pcr` Named-Primer Resolution & 1-Shot `primer_design(simulate_pcr=True)`:**
  - Allow `pcr` to accept attached primer names/prefixes from `record.current.primers` alongside raw oligo strings, and optionally simulate the amplicon inside `primer_design` when `simulate_pcr=True`.

### `W7-A8` · Refined `fred_system.md` & Golden Recipe Skill Playbooks
- Update `configs/prompts/fred_system.md` (staying `< 800` words) and upgrade `configs/skills/{soe_and_gibson_design,restriction_end_hacks,primer_qc_and_mutagenesis,wetlab_protocol_writer,sanger_and_nanopore_qc}/SKILL.md` with exact **Golden JSON Parameter Recipes** for:
  - Directional restriction cloning (`primer_design` -> `pcr` -> `digest` -> `ligation` -> `digest(suggest_diagnostic)` -> `convert` / `export_protocol`),
  - 2–8 fragment `soe_pcr` (using `fragments=[{construct_id, start, end, linker_id}]` directly rather than reading sequences in chunks!),
  - Direct SnapGene `.dna` export (`convert(construct_id=..., to_format="snapgene", output_path="...")`) and bench protocol export (`seq_inspect(action="export_protocol", output_path="protocols/...md")`).

### `W7-A9` · 12-Task Cross-Model Intelligence Benchmark (`scripts/bench_fred_tasks.py`, `B1`–`B12`)
- Check in `scripts/bench_fred_tasks.py` and `nkl fred bench` covering **12 tasks (`B1`–`B12`) across 5 complexity tiers** (adding Golden Gate `B9`, silent domestication SDM `B10`, Sanger `.ab1` discrepancy QC `B11`, and adversarial `BclI` Dam-methylation + frame trap `B12`), plus deterministic mocked regression tests. Compare solve rate, step count, error rate, and latency across Local `Qwen/Qwen3.6-35B-A3B-FP8` (`off`/`fast`/`auto`/`deep`), SciCORE, `agy-flash`, and `agy-pro`.

---

## 4. Track B — Workbench QoL, Restriction Enzyme UX & Annotation Inheritance (`W7-Q1` – `W7-Q5` + Bonus `W7-B1` – `W7-B5`)

### `W7-Q1` · Conflict-Free Dynamic Port Binding & Smart Workspace Instance Reuse
- **Audited Root Cause (`packages/core/src/nuklain/cli/commands_core.py:1026–1128`, `packages/desktop/scripts/build_sidecar.py:69`):**
  - `nkl daemon` and `nkl ui` call `uvicorn.run(daemon_app, host=host, port=port)` unconditionally on `port = 8765`, crashing with `OSError: [Errno 98] Address already in use` whenever another app or second NuklAIn window uses `8765`, and write `.nuklain/daemon.json` *before* socket bind succeeds (overwriting an active session's metadata on failed startup!).
- **Implementation Plan:**
  1. Add `packages/core/src/nuklain/daemon/net.py` (`probe_existing_workspace_daemon`, `bind_available_socket`):
     - Unless `--new-instance` is passed, inspect `.nuklain/daemon.json`; if `GET {url}/api/health` returns valid NuklAIn identity for that workspace, reuse the running instance (opening the browser to `url/?token=...` if `--browser`).
     - Otherwise bind an actual OS TCP listener socket before starting uvicorn: try `preferred_port` (`8765`), then scan `8766..8796`, then fall back to OS ephemeral port `0` (`strict_port` flag `--strict-port` available if exact port is mandated).
     - Pass the already-bound socket `sockets=[bound_sock]` to `uvicorn.Server(uvicorn.Config(...))` (eliminating TOCTOU races), set `daemon_app.state.daemon_url = actual_url`, write `.nuklain/daemon.json` **only after bind succeeds**, and open/print the live `http://127.0.0.1:<actual_port>/` URL!
  2. Update `packages/desktop/scripts/build_sidecar.py` and Tauri sidecar launcher so desktop sidecar passes `--port 0` / `--strict-port=false` and parses the bound URL from `stdout` / `.nuklain/daemon.json`. (Browser JS `resolveDaemonBaseUrl()` in `packages/ui/src/api/client.ts:396` already reads `window.location.origin` dynamically, so served UI automatically follows any port!)

### `W7-Q2` · Curated Default Restriction Enzyme Subset + Plain-Text User Enzyme Lists (`.txt`)
- **Audited Root Cause (`packages/ui/src/state/store.ts:732`, `packages/ui/src/viewers/sequence_editor.ts:139–159`, `packages/ui/src/components/sequence/layer_strip.ts:130–141`):**
  - `store.ts:732` defaults `enzymePreset = "common_6"`, while `main.ts:650` loads all ~600+ REBASE commercial enzymes; `getEffectiveEnzymeSpecs` then activates *every* REBASE enzyme with a 6-character recognition string (~350+ enzymes including degenerate cutters!), cluttering the circular map, linear map, and sequence track.
- **Implementation Plan:**
  1. **Curated Default Set + Built-in `.txt` Subsets (`configs/enzymes/sets/`):**
     - `standard_cloning.txt` (**47 heavily used cloning workhorses — new default preset**): `EcoRI`, `BamHI`, `HindIII`, `XhoI`, `XbaI`, `SpeI`, `PstI`, `KpnI`, `SacI`, `SalI`, `NcoI`, `NdeI`, `NheI`, `NotI`, `EcoRV`, `SmaI`, `BglII`, `AgeI`, `MluI`, `ApaI`, `ClaI`, `PacI`, `AscI`, `AvrII`, `SphI`, `SacII`, `StuI`, `ScaI`, `DraI`, `HpaI`, `PvuI`, `PvuII`, `KasI`, `NarI`, `BsiWI`, `BspEI`, `AflII`, `XmaI`, `FseI`, `SbfI`, `SwaI`, `PmeI`, `DpnI`, `BsaI`, `BsmBI`, `BbsI`, `SapI`.
     - `mcs_polylinker.txt` (24 classic MCS enzymes), `golden_gate_type_iis.txt` (12 Type IIS enzymes: `BsaI`, `BsmBI`, `Esp3I`, `BbsI`, `SapI`, `PaqCI`, `AarI`, `BtgZI`, `BfuAI`, `BspQI`, `BspMI`, `BmrI`), `blunt_cutters.txt`, `rare_8_cutters.txt`.
  2. **Plain-Text User Enzyme List Support (`.txt`):**
     - Add parser in `packages/core/src/nuklain/tools/digest/enzymes.py` accepting plain `.txt` files (1 enzyme per line, or comma/semicolon/whitespace separated, `#` comments, case-insensitive REBASE matching, returning unknown/typo warnings without crashing).
     - Discover `.txt` lists automatically in priority order: `<workspace>/enzymes.txt`, `<workspace>/.nuklain/enzyme_sets/*.txt`, `<workspace>/configs/enzymes/sets/*.txt`, and repo `configs/enzymes/sets/*.txt`.
     - Expose `GET /api/enzymes/sets` (list active built-in & user `.txt` sets with enzyme arrays + unknown warnings) and `POST /api/enzymes/sets` (save/import/update a named `.txt` list to `.nuklain/enzyme_sets/<slug>.txt`).
  3. **UI Enzyme List Switcher & Editor Modal:**
     - Default `store.ts` `enzymePreset` to `"standard_cloning"` (`"Standard Cloning (47)"`).
     - Update Layer Strip dropdown (`Standard Cloning (47)`, `Unique (Standard)`, `Unique (All Commercial)`, `MCS Polylinker`, `Golden Gate (Type IIS)`, `Blunt Cutters`, `Rare 8-Cutters`, `All Commercial`, plus all custom `.txt` sets), and add **"Lists (.txt)..."** button opening a lightweight editor/file-upload dialog to paste enzyme names or upload a `.txt` list!

### `W7-Q3` · SnapGene-Grade Enzyme Positioning & Staggered Cleavage Visualization
- **Audited Root Cause (`packages/ui/src/viewers/sequence_editor.ts:2680–3008`, `circular_map.ts`, `linear_map.ts`):**
  - Badges were placed with `left: ${(colLeft / rowLen) * 100}%` (`line 2944`), which misaligns relative to monospace `ch` base columns due to container padding/track labels!
  - Forward `+1` primers rendered *between* the enzyme lane and `5'` DNA (`2758` vs `2770`), disconnecting enzymes from their DNA sites, while `metaBar` duplicated noisy `EcoRI:124` pills.
  - `tickRow` (`2984`) drew ambiguous ASCII `▼───▲` glyphs inside single-character cells with `3'` complement hidden by default, making overhang geometry unreadable.
- **Implementation Plan:**
  1. **True `ch`-Grid Enzyme Track Directly Above `5'` DNA (`sequence_editor.ts`):**
     - Reorder row tracks cleanly: `Row Coord + Features Pills` -> `Feature Lanes` -> `+1 Primers` -> **`Enzymes` -> `5' DNA` -> `3' DNA`** -> `-1 Primers` -> `Translations`. (Remove redundant raw `EcoRI:124` cut pills from `metaBar` so labels live cleanly above their bases.)
     - Align `.nkl-seq-enz-badge` using exact monospace character coordinates: `left: calc(${c.siteColStart}ch)`, optional connector tick directly down to `[siteColStart, siteColEnd)`, and pack colliding names upward into sub-lanes without horizontally shifting a badge off its recognition motif!
  2. **Crisp Inter-Base Phosphodiester Cut Ticks & Selected-Enzyme Overhang Geometry:**
     - Render exact SVG/CSS hairline cut ticks at **inter-base boundaries** (`topCutCol` between bases on the `5'` top strand, `bottomCutCol` between bases on the `3'` bottom strand) rather than replacing characters.
     - **Selected Enzyme Highlight & Dual-Strand Cleavage Preview:** When any enzyme is clicked/selected:
       - Highlight `[site_start, site_end)` directly on the `5'` DNA bases (and downstream cleavage motif for offset Type IIS cutters like `BsaI`/`BsmBI`/`BbsI`/`SapI`!).
       - Reveal a crisp **local stepped cut diagram** right under/over the selected cut site showing the `3'` complement bases (even when global `3'` complement is off) with top/bottom cleavage arrows (`5'-G▾A A T T C-3'` / `3'-C T T A A▴G-5'`) or blunt vertical line (`5'-G A T▾A T C-3'` / `3'-C T A▴T A G-5'`) so 5' vs 3' sticky overhangs are immediately visible!
       - Display the selected enzyme's recognition sequence, cut offsets, sticky overhang (`5' AATT`), host cut count, rCutSmart %, and heat-inactivation spec in the Digest Bar.
  3. **Map & Linear Map Enzyme Anchors (`circular_map.ts`, `linear_map.ts`):**
     - Anchor radial/vertical cut stems at exact `cut_bp` around the backbone circle / linear ruler (never drifting past recognition span), highlight all cut locations + generated fragment arc spans on the ring when an enzyme is selected, and keep radial label collision resolution clean with external leader lines.

### `W7-Q4` · Standard `Click` vs `Ctrl/Cmd+Click` Multi-Enzyme Selection (`1..N`) + Fragment Saving
- **Audited Root Cause (`packages/ui/src/state/store.ts:2159–2184`, `packages/ui/src/components/sequence/digest_bar.ts:370–513`):**
  - `armDigestEnzyme` blindly appended enzymes up to a hardcoded cap of 2 (rotating `[current[1], clean]`) on *every* normal click (`line 2166`) and `setArmedDigestEnzymes` sliced `.slice(0, 2)` (`line 2179`).
  - `RestrictionDigestBar` could only open the single largest fragment (`handleOpenLargestFragment`, line `409`) and offered no per-fragment inspection or disk Save action.
- **Implementation Plan:**
  1. **Standard Multi-Select Gesture Semantics (`store.ts` -> `selectDigestEnzyme(enzyme, { additive })`):**
     - **Plain `Click` (no `Ctrl`/`Cmd`, no `Shift`):** Replaces selection with **`[enzyme]` only** (single-enzyme selection) and highlights that cut's exact `[site_start, site_end)` recognition motif. (Clicking the selected chip's `×` or background clears selection.)
     - **`Ctrl+Click` (or `Cmd+Click` on macOS):** Toggles `enzyme` into/out of `armedDigestEnzymes` with **no artificial 2-enzyme cap** (`1..N` enzymes supported for triple/quadruple digests and analytical gels across Sequence Editor, Circular Map, Linear Map, and Enzymes panel checkboxes).
  2. **Multi-Fragment Virtual Digest Inspector & Fragment Saver (`digest_bar.ts` & `gel_viewer.ts`):**
     - Compute and display all `K` ordered fragments (`#1: 4,812 bp [EcoRI (5' AATT) → BamHI (5' GATC)]`, `#2: 1,459 bp [BamHI → EcoRI]`, ...) inside an expandable fragment tray in `RestrictionDigestBar` (and synced to the Virtual Gel lane).
     - Provide 1-click actions: **`Open Selected`** (opens chosen fragment tab), **`Open All`**, and **`Save Fragment(s)...`** (save active fragment or export all fragments to workspace in `.nkl` [preserving sticky `TerminalEnd` overhangs & history DAG], SnapGene `.dna`, GenBank `.gb`, or `.fasta`, refreshing workspace files immediately with clickable path toast).

### `W7-Q5` · Complete Annotation, Clipped-Feature, Primer & Structure Inheritance
- **Audited Root Cause (`pcr/tool.py:438–488`, `seq_edit/tool.py:420–434`, `golden_gate/tool.py:1248`, `gel_viewer.ts:471–555`):**
  - `pcr`: silently drops any template feature extending even 1 bp past `[plus_start, plus_start + template_span)` (losing CDS annotations whenever researchers omit the stop codon to fuse a tag!), drops all internal `template.current.primers`, and drops `structures_3d`.
  - `seq_edit(slice)` and `golden_gate`: hardcode `primers=[]` and omit `structures_3d` (and `golden_gate` clips partial junction features less cleanly than `digest`).
  - `extractGelBandConstruct` (`gel_viewer.ts:471`): only checks the 18 hardcoded `COMMON_RESTRICTION_ENZYMES`, drops all `primers`, drops `TerminalEnd` features/overhangs, and creates empty `history=[]` / `ancestors={}`!
- **Implementation Plan:**
  1. **Unified Backend Helper (`packages/core/src/nuklain/model/inheritance.py` -> `project_interval_annotations`):**
     - Used uniformly across `pcr`, `digest`, `seq_edit(slice)`, `soe_pcr`, and `golden_gate`:
       - **Features:** Preserves fully contained AND partially overlapping features (`min_overlap_bp = 6` or `>= 10%` of feature length, configurable via `include_partial_features: bool = True`), clipped cleanly to `[0, frag_len)` with `qualifiers["partial"] = "5prime" | "3prime" | "both"` and preserved reading-frame `codon_start` phase (`((start - orig_start) % 3) + 1`) on truncated CDSs!
       - **Primers:** Remaps all `template.current.primers` whose 3'-binding region falls inside the amplified/digested/sliced/assembled interval (shifting coordinates, handling reverse-complement flips, and deduplicating against newly bound outer primers).
       - **3D Structures & Methylation:** Remaps `structures_3d` overlapping the extracted span and propagates construct methylation state.
       - **5'-Tail Site Auto-Annotation (`pcr` & `soe_pcr`):** When `fwd_enzyme` / `rev_enzyme` or known fusion linkers/tags are incorporated into primers, attach clean `primer_tail` / `misc_feature` annotations onto the amplicon termini!
  2. **True Backend Fragment Extraction in UI (`gel_viewer.ts` & `digest_bar.ts`):**
     - Wire UI fragment opening/saving and Virtual Gel band excision to invoke `POST /api/tools/digest` (falling back to the dynamic hydrated `enzymeCatalog` + primer-preserving `shiftPrimersForFragment` when offline) so excised gel bands carry exact `TerminalEnd` sticky overhangs, inherited features (including partials), inherited primers, `ancestors`, and `HistoryNode` lineage!

### Bonus High-Impact QoL Expansions (`W7-B1` – `W7-B5`, Modular Scope)
1. **`W7-B1` — Bundled `pBAD24` Family Vectors + Source-File Tab Disambiguation:** Add canonical `pBAD24`, `pBAD18`, `pBAD33`, and `pETDuet_1` to `configs/vectors/` + `vectors_index.toml`, and show clean filename/disambiguator pills (`pBAD24.nkl` vs `pBAD24_Hcp2_only.dna`) when multiple workspace files share `record.id`.
2. **`W7-B2` — Dam/Dcm/CpG Methylation-Block Indicators (`ᴹ`):** Render subtle lock badges (`Dam`/`Dcm` blocked) on enzyme sites in Sequence view, Enzymes table, and Digest Bar when host strain methylation blocks cutting (with 1-click toggle between `DH5α (dam+/dcm+)` and `JM110/dam- dcm-`).
3. **`W7-B3` — Dual `1-based / 0-based` Selection Clarity & Instant Copy Actions:** Add `Copy 5'→3'`, `Copy RevComp`, `Copy Translation`, and `+ New Primer from Selection` buttons to the Selection Mini-HUD & Context Menu, and expose both 1-based UI coordinates and 0-based coordinates in Fred's `WorkspaceContext`.
4. **`W7-B4` — Multi-Format Save / Save As Modal (`.nkl`, `.dna`, `.gb`, `.fasta`) & Dirty-Tab Indicators:** `Ctrl+S` / `Ctrl+Shift+S` dialog directly wired to `convert` + `workspace_ops` so modified fragments/constructs can be saved anywhere in the workspace, plus clickable file pills whenever Fred writes protocols or constructs.
5. **`W7-B5` — Fred Dock Reasoning Mode Pill (`⚡ Fast` | `🧠 Auto` | `🔬 Deep`) & Live Step/Elapsed Indicator:** Instant toggle in the Fred chat header so wet-lab users pick sub-10s tool execution vs deep troubleshooting per question.

---

## 5. Phased Implementation Plan & File-by-File Touch Matrix

| Phase | Workstream | Primary Files Targeted |
| :--- | :--- | :--- |
| **Phase 7.1** | **Unified Agent Schemas, Aliases, Breakers & Resolver** (`W7-A1`–`W7-A7`) | `packages/core/src/nuklain/agent/{guards.py,fred.py}`, `packages/core/src/nuklain/daemon/{server.py,construct_resolver.py}`, `packages/core/src/nuklain/tools/primer_design/{schema.py,tool.py}`, `packages/core/src/nuklain/tools/seq_inspect/{schema.py,tool.py}`, `packages/core/src/nuklain/tools/seq_edit/{schema.py,tool.py}`, `packages/core/src/nuklain/tools/ui_control/tool.py`, `packages/core/src/nuklain/sandbox.py`, `configs/llm_profiles.toml` |
| **Phase 7.2** | **Dynamic Port Binding, Enzyme `.txt` Sets & Annotation Inheritance** (`W7-Q1`, `W7-Q2`, `W7-Q5`, `W7-B1`) | `packages/core/src/nuklain/daemon/net.py` *(new)*, `packages/core/src/nuklain/cli/commands_core.py`, `packages/desktop/scripts/build_sidecar.py`, `packages/core/src/nuklain/tools/digest/{enzymes.py,tool.py}`, `packages/core/src/nuklain/model/inheritance.py` *(new)*, `packages/core/src/nuklain/tools/{pcr,soe_pcr,golden_gate}/tool.py`, `configs/enzymes/sets/*.txt` *(new)*, `configs/vectors/{pBAD24,pBAD18,pBAD33,pETDuet_1}.nkl` *(new)* |
| **Phase 7.3** | **SnapGene Enzyme UX, `Click` vs `Ctrl+Click` Multi-Digest & Fragment Saver** (`W7-Q3`, `W7-Q4`, `W7-Q5` UI, `W7-B2`–`W7-B5`) | `packages/ui/src/state/store.ts`, `packages/ui/src/viewers/{sequence_editor.ts,circular_map.ts,linear_map.ts,gel_viewer.ts}`, `packages/ui/src/components/sequence/{layer_strip.ts,digest_bar.ts,context_menu.ts,selection_hud.ts}`, `packages/ui/src/components/fred/fred_dock.ts`, `packages/ui/src/api/client.ts`, `packages/ui/src/styles/workbench.css`, `packages/ui/dist/` |
| **Phase 7.4** | **Prompt/Skills Recipes, Docs, `nkl fred bench` & Final Verification** (`W7-A8`, `W7-A9`) | `configs/prompts/fred_system.md`, `configs/skills/*/SKILL.md`, `scripts/bench_fred_tasks.py` *(new)*, `tests/unit/test_wave7_*.py` *(new)*, `packages/ui/tests/ui_wave7_*.test.ts` *(new)*, `progress.md`, `wave7_plan.{md,html}` |

---

## 6. Verification Matrix & Acceptance Gates (`Gate 7.1` – `Gate 7.8`)

| Gate | Target Verification | Passing Threshold |
| :--- | :--- | :--- |
| **`Gate 7.1`** | **Live Cross-Model Benchmark (`nkl fred bench` on `B1`–`B12`)** | **`>= 85%` (`>= 10/12`) solved** on `local_openai_compat` (`auto` thinking), with side-by-side results recorded across Qwen (`off`/`fast`/`auto`/`deep`), SciCORE (if configured), `agy-flash`, and `agy-pro`; **0** false-positive loop aborts; **0** silent parameter drops. |
| **`Gate 7.2`** | **Slim `/mcp` Schema, Strict Validation & Damage Guards** | `/mcp` `tools/list` **`< 36,000` bytes** (`construct_id` present); unknown parameters rejected & logged cleanly across all surfaces; `slice` keeps distinct ID; parallel `primer_design` merges cleanly; `revcomp`, mass-delete, and circular whole-plasmid guards verified. |
| **`Gate 7.3`** | **Port Conflict Resilience** | With dummy TCP listener bound to `127.0.0.1:8765`, `nkl daemon` / `nkl ui` automatically binds `8766` (or `8766..8796`), writes accurate URL to `.nuklain/daemon.json`, and `/api/health` returns `200 OK`; second same-workspace invocation reuses live instance cleanly. |
| **`Gate 7.4`** | **Default Subset & Custom `.txt` Enzyme Sets** | Initial `WorkbenchStore.enzymePreset` = `"standard_cloning"` (`47` enzymes); `.txt` lists with comments/commas/typos parse deterministically and persist via `/api/enzymes/sets`. |
| **`Gate 7.5`** | **`ch`-Grid Enzyme Visualization & Visual Audit (`ui_wave7_*` + `nkl ui audit`)** | Enzyme badges use exact `ch` placement immediately above `5'` DNA; selecting an enzyme renders inter-base cleavage ticks + local dual-strand stepped cut preview (`3'` complement shown locally) + highlights recognition `[site_start, site_end)` (and Type IIS cleave site); `nkl ui audit` passes (`whiteOnWhiteCount: 0`). |
| **`Gate 7.6`** | **`Click` vs `Ctrl+Click` Multi-Digest & Fragment Saving** | Plain click sets `[enz]` (length 1); `Ctrl+Click` toggles `3+` enzymes (`[EcoRI, BamHI, HindIII]`); Virtual Digest Bar lists all resulting fragments with sticky ends and saves `.nkl` / `.dna` / `.fasta` fragments to workspace. |
| **`Gate 7.7`** | **Annotation & Primer Inheritance Across Operations** | Partial/clipped CDS features keep `qualifiers["partial"]` + accurate `codon_start` phase in `pcr`, `digest`, `slice`, `soe_pcr`, `golden_gate`, and Virtual Gel band extraction; internal `Primer` objects + 5'-tail restriction tags + `structures_3d` propagate accurately. |
| **`Gate 7.8`** | **Full Repository CI, Footer Attribution & Contracts Gates** | `ruff check`, `mypy --strict`, `typecheck_offline.ts`, `node --test` UI suite, `md_to_html.py --check`, `check_attribution_and_docs.py` (footer-only attribution), `nkl agent/plugin/wizard check`, and full `pytest -q` all pass. |

---

## 7. Approved Wave 7 Decisions & Completion Summary

- **Enzymes:** Default `standard_cloning.txt` uses **47 core cloning enzymes**; full support for built-in presets (`mcs_polylinker`, `golden_gate_type_iis`, `blunt_cutters`, `rare_8_cutters`) and user `.txt` enzyme lists via `GET/POST /api/enzymes/sets`.
- **Thinking Modes (`off`, `fast`, `auto`, `deep`):** Defined in `configs/llm_profiles.toml`, exposed in UI Fred header, and wired into Qwen/vLLM (`chat_template_kwargs.enable_thinking`, `thinking_token_budget` with HTTP-400 strip fallback) plus CLI harnesses (`NUKLAIN_THINKING_MODE` -> `opencode` `chat_template_kwargs`/`--thinking`, `agy` env).
- **Validation, Logging & Small-Model Safety:** Full debug logging preserved across all surfaces (`.nuklain/execution.jsonl`); strict unknown-parameter rejection + construct/blast-radius safety guards enabled universally.
- **Bonus QoL Included:** All 5 bonus items (**`W7-B1`–`W7-B5`**) + **footer-only attribution** across `.md`, `.html`, and exported protocols.
- **Cross-Model Intelligence Benchmark (`B1`–`B12`):** Complete results recorded in [docs/waves/wave_7.html](../waves/wave_7.md) and [docs/waves/wave7_bench_results.json](../waves/wave7_bench_results.json): `local:off` **10/12 (`8.76s`)**, `local:fast` **10/12 (`8.14s`)**, `local:auto` **11/12 (`12.39s`)**, `local:deep` **11/12 (`23.60s`)**, `scicore:auto` **11/12 (`15.39s`)**, and `opencode-local:auto` **2/2 (`21.50s`)** vs `opencode-local:off` **0/2** on `B1,B3`.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
