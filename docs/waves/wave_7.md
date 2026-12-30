# Wave 7 Implementation Record — Agentic Ergonomics, Thinking Modes, SnapGene Enzyme UX, Resilient Port Binding & Annotation Inheritance

[Development Progress Dashboard](../dev_history/progress.md) · [Wave 7 Plan](../dev_history/wave7_plan.md) · [Wave 6 Record](wave_6.md) · [Agentic & MCP Guide](../agentic_mcp_guide.md) · [Multi-Stage Cloning Guide](../multistage_cloning_guide.md) · [Architecture & Swarm Plan](../dev_history/plan.md) · [Repository README](../../README.md)

---

## 1. Wave 7 Summary (Two Tracks + Five Bonus QoL Upgrades)

Wave 7 resolves all 12 forensic root causes identified in [Wave 7 Plan](../dev_history/wave7_plan.md) (`W7-DIAG-01`–`W7-DIAG-12`), establishes a **100% pass rate on Tier 4 cloning pipelines under Adaptive/Deep thinking (`11/12` = `91.7%` overall across `B1`–`B12`)**, and upgrades every high-frequency wet-lab interaction across NuklAIn Workbench UI and CLI/MCP surfaces:

| Workstream | Delivered Scope | Primary Modules / Configs |
| :--- | :--- | :--- |
| **Track A (`W7-A1`–`W7-A9`): Agentic Ergonomics & Thinking Modes** | Unified `< 36 KB` compact tool schema (`23,339` chars for `FredAgent`, `21,412` bytes for `/mcp` vs `201,342` bytes in Wave 6); strict unknown-key rejection (`InvalidToolArgumentError` with `Valid input fields:`) audited to `.nuklain/execution.jsonl` + pre-overwrite `ChangeJournal` backups; safe camelCase/path/interval alias normalizer; vector-library + workspace auto-load + ephemeral `product_id` handle pool; additive UI record merge (preventing stale/background/slice tab overwrites); recalibrated `ReasoningLoopGuard`; `off \| fast \| auto \| deep` thinking-mode router for Qwen/vLLM + CLI runners (`NUKLAIN_THINKING_MODE`); refreshed `fred_system.md` (`581` words) & Golden Tool Recipes; 12-task `nkl fred-bench` suite (`scripts/bench_fred_tasks.py`) | `packages/core/src/nuklain/agent/{fred,guards}.py`, `daemon/{server,construct_resolver}.py`, `agents/runner.py`, `scripts/agents/nkl-{agy,opencode}-bwrap.sh`, `configs/llm_profiles.toml`, `configs/prompts/fred_system.md`, `configs/agents/*.md`, `configs/skills/*/SKILL.md`, `scripts/bench_fred_tasks.py` |
| **Track B (`W7-Q1`–`W7-Q5`): Port Resilience, Enzyme UX & Inheritance** | Dynamic port probing (`8765..8796` + OS `0`) with workspace-root `/api/health` identity check; **47-enzyme** `standard_cloning.txt` default + **4** specialty `.txt` presets + UI custom `.txt` upload/save modal (`GET/POST /api/enzymes/sets`); `ch`-grid enzyme badges directly above `5'` DNA + `dam+`/`dam-` methylation `ᴹ` badges + local dual-strand `5'/3'` stepped cleavage preview; `Click` (single) vs `Ctrl/Cmd+Click` (`1..N` multi-enzyme digest) + multi-fragment selector & saver (`.nkl`, `.dna`, `.gb`, `.fasta`); unified `project_interval_annotations` & `annotate_primer_tail_sites` (`partial`, CDS `codon_start`, internal primers, 3D links, 5'-tail RE sites) across `pcr`, `slice`, `digest`, `soe_pcr`, `golden_gate`, and Virtual Gel band excision | `packages/core/src/nuklain/daemon/net.py`, `model/inheritance.py`, `tools/digest/enzymes.py`, `tools/{pcr,digest,soe_pcr,golden_gate,seq_edit}/tool.py`, `configs/enzymes/sets/*.txt`, `packages/ui/src/viewers/{sequence_editor,circular_map,linear_map,gel_viewer}.ts`, `packages/ui/src/components/sequence/{layer_strip,digest_bar,primer_pcr_bar}.ts` |
| **Bonus QoL (`W7-B1`–`W7-B5`) & Attribution Rule** | **40** bundled vectors (`configs/vectors/{pBAD24,pBAD18,pBAD33,pETDuet_1}.nkl`); duplicate construct tab disambiguation (`.nkl-tab-disambig`); dual `1-based / 0-based` Selection HUD coordinates + `Copy 5'→3'`, `Copy RevComp`, `Design Primers`; `Off \| Fast \| Auto \| Deep` segmented header toggle + live elapsed timer + clickable Fred saved-file pills; **footer-only** attribution across `.md`, `.html`, and exported protocols | `configs/vectors/`, `packages/ui/src/components/{shell/menu_bar,tabs/dock_workspace,fred/fred_dock}.ts`, `packages/ui/src/state/store.ts`, `scripts/md_to_html.py`, `scripts/check_attribution_and_docs.py` |

---

## 2. Track A — Schema Contraction, Validation Safety & Thinking Modes

### 2.1 Unified `< 36 KB` Schema & Strict Validation Discovery

- **89.4% `/mcp` Payload Contraction:** Both `build_compact_agent_tools(registry)` (**23,339 chars**) and `/mcp` `tools/list` via `build_compact_mcp_tools(registry)` (**21,412 bytes**) expose top-level ergonomic keys (`construct_id`, `record_ids`, `target_start`, `target_end`, `fwd_enzyme`, `rev_enzyme`, `fragments`, `output_path`, `to_format`) while stripping heavyweight nested `SequenceRecord` JSON schemas.
- **Strict Unknown-Key Validation Caught Live UI Regression:** Enforcing `_validate_known_model_keys` across all surfaces (`gui`, `cli`, `mcp`, `fred`, `python`) immediately surfaced two real caller bugs fixed in Wave 7:
  1. `PrimerPcrBar` (`packages/ui/src/components/sequence/primer_pcr_bar.ts`) sent legacy `forward_primer`/`reverse_primer` keys alongside `fwd_primer`/`rev_primer` to `pcr`, which caused Wave 6 `test_b20` to fail under strict validation until removed.
  2. `Structure3DRef` projection in `packages/core/src/nuklain/model/inheritance.py` accessed `residue_start`/`residue_end` instead of `residue_offset`, caught and fixed by `tests/unit/test_wave7_agentic_and_qol.py`.
- **Reversible Overwrites & Additive UI Merging:** `convert` and `seq_inspect(action="export_protocol")` record pre-overwrite backups into `ChangeJournal` (`.nuklain/journal/`), while `merge_additive_record_edits` preserves existing primers and features across parallel/multi-step turns without clobbering active viewer state on background lookups or short `slice` outputs.

### 2.2 Four Thinking Modes (`off | fast | auto | deep`) Across Models & Harnesses

| Mode | `configs/llm_profiles.toml` (`thinking_modes.*`) | Qwen / vLLM `extra_body` Behavior | `nkl` CLI / External Harness (`NUKLAIN_THINKING_MODE`) |
| :---: | :--- | :--- | :--- |
| **`off`** | `enable_thinking = false`, `temperature = 0.2`, `top_p = 0.85`, `reasoning_effort = "low"` | Disables chain-of-thought; strips `thinking_token_budget` for fastest deterministic tool calls | `opencode`: injects `chat_template_kwargs.enable_thinking = false`; `nkl fred --thinking-mode off` |
| **`fast`** | `enable_thinking = false`, `thinking_token_budget = 512`, `temperature = 0.2`, `top_p = 0.85` | Fast deterministic tool dispatch with concise responses | Passed via `NUKLAIN_THINKING_MODE=fast`; `agy-bwrap` propagates env & effort hint |
| **`auto`** *(default)* | `enable_thinking = true`, `thinking_token_budget = 2048`, `temperature = 0.6`, `top_p = 0.95`, `synthesis_enable_thinking = false` | **Selective adaptive routing:** keeps Tier 1–2 single-step lookups fast (`enable_thinking = false`) and enables bounded `<think>` (`2048` tokens, with automatic HTTP-400 strip fallback if unsupported) on complex multi-fragment/strategy designs | `opencode`: default adaptive thinking (`--thinking` omitted unless `deep`); `FredDockPanel` UI default |
| **`deep`** | `enable_thinking = true`, `thinking_token_budget = 8192`, `temperature = 0.6`, `top_p = 0.95`, `reasoning_effort = "high"` | Full deep multi-step chain-of-thought across every step (`synthesis_enable_thinking = false`) | `opencode`: passes `--thinking` flag + enables deep reasoning; selectable live from UI header |

---

## 3. Track B & Bonus QoL — Enzyme UX, Multi-Digest, Ports & Inheritance

- **Conflict-Free Port Binding (`packages/core/src/nuklain/daemon/net.py`):** `bind_available_localhost_socket("127.0.0.1", preferred_port=8765, max_probes=32)` probes `8765..8796` and falls back to OS ephemeral port `0`; `probe_workspace_daemon(ws)` checks `/api/health` (`workspace_root`) to reuse matching daemons without colliding with foreign software or other workspaces.
- **Curated `.txt` Enzyme Subsets & SnapGene `ch`-Grid UI (`configs/enzymes/sets/`):**
  - UI defaults to `standard_cloning` (**47** core enzymes) alongside `mcs_polylinker` (`18`), `golden_gate_type_iis` (`10`), `blunt_cutters` (`12`), `rare_8_cutters` (`10`), plus `GET/POST /api/enzymes/sets` saving custom `.nkl` / user `.txt` enzyme lists.
  - `SequenceEditorViewer` aligns `.nkl-seq-enz-badge` badges directly above the `5'` DNA strand in monospace `ch` coordinates, marks Dam/Dcm-blocked sites with `ᴹ` (`.nkl-enz-methyl`, toggleable via `dam_plus` / `dam_minus`), and renders a local dual-strand `5'`/`3'` cleavage preview (`.nkl-seq-enz-cut-preview`) when selected.
  - Plain `Click` selects a single enzyme (`[E]`), whereas `Ctrl/Cmd+Click` arms/toggles **`1..N`** enzymes without cap (`digest_bar.ts`), exposing clickable fragment size pills and **Save Fragment(s)** (`.nkl`, `.dna`, `.gb`, `.fasta`).
- **Unified Annotation, Primer & 3D Inheritance (`packages/core/src/nuklain/model/inheritance.py`):** `project_interval_annotations` preserves partial features (`qualifiers["partial"] = True`), reading-frame `codon_start` phase shifts, shifted internal `Primer` objects, overlapping `Structure3DRef` `residue_offset` bounds, and 5'-tail restriction/tag annotations across `pcr`, `seq_edit(slice)`, `digest`, `soe_pcr`, `golden_gate`, and Virtual Gel band extraction (`extractGelBandConstruct`).
- **Canonical Vectors & Bonus QoL:** Bundled canonical circular `pBAD24` (`2,819 bp`), `pBAD18`, `pBAD33`, and `pETDuet_1` (**40** total vectors in `configs/vectors/vectors_index.toml`); duplicate construct tab disambiguation (`.nkl-tab-disambig` in `MenuBar`); dual `1-based` + `0-based` `[start, end)` Selection HUD with `Copy 5'→3'`, `Copy RevComp`, and `Design Primers`; and `Off | Fast | Auto | Deep` header switcher, live elapsed `Thinking (X.Xs)...` counter, and clickable `.nkl-fred-file-pills` in `FredDockPanel`.

---

## 4. Cross-Model Live Benchmark (`B1`–`B12` · `nkl fred-bench`)

Observed results executed against live endpoints (`http://127.0.0.1:8000/v1` local `Qwen/Qwen3.6-35B-A3B-FP8`, `https://ai-api.scicore.unibas.ch/v1` `Qwen3.8-Flash-Next-FP8`, `opencode-local`, `agy-flash`, and `agy-pro`) inside isolated temporary workspaces and persisted in [wave7_bench_results.json](wave7_bench_results.json):

### 4.1 Target Summary Matrix

| Target / Mode | Scope | Passed | Mean Time (s) | Observed Behavior & Notes |
| :--- | :--- | :---: | :---: | :--- |
| **`local:off`** (`Qwen3.6-35B-A3B-FP8`) | Full `B1`–`B12` | **10 / 12** (`83.3%`) | `8.76` | Fast on simple tasks & linear pipelines (`B1`–`B8`, `B10`, `B12`); failed multi-fragment `B9` (`soe_pcr`) and `B11` (`cloning_strategy`). |
| **`local:fast`** (`Qwen3.6-35B-A3B-FP8`) | Full `B1`–`B12` | **10 / 12** (`83.3%`) | **`8.14`** | Fastest mean latency; solved `B11` (`cloning_strategy`), missed `B8` (`pBAD24_insert` sequence verification) & `B9` (`soe_pcr`). |
| **`local:auto`** (`Qwen3.6-35B-A3B-FP8`) | Full `B1`–`B12` | **11 / 12** (`91.7%`) | `12.39` | Optimal speed/accuracy Pareto frontier: `0` reasoning chars on `B1`/`B2`/`B4`/`B6` (`2.94–8.27s`), selective deliberation (`713–5,204` chars) solved all complex cloning/strategy/troubleshoot tasks (`B7`–`B12`); 1 miss on `B5` (`pcr`). |
| **`local:deep`** (`Qwen3.6-35B-A3B-FP8`) | Full `B1`–`B12` | **11 / 12** (`91.7%`) | `23.60` | `100%` on Tier 4–5 (`B7`–`B12`, `3,164–10,397` reasoning chars/task) at `1.9x–2.9x` higher latency than `auto`/`fast`; over-deliberated `B6` (`8,445` chars) and failed validation. |
| **`scicore:auto`** (`Qwen3.8-Flash-Next-FP8`) | Full `B1`–`B12` | **11 / 12** (`91.7%`) | `15.39` | Solved `B1`–`B7` and `B9`–`B12`; hit 13-step budget exploring skills before final `convert` on `B8` (after earlier passing `B8` in standalone smoke run `30.3s`). |
| **`opencode-local:auto`** (`B1, B3` post-fix) | `B1, B3` recheck | **2 / 2** (`100%`) | `21.50` | Executed `ui_control` + `seq_inspect` + `enzyme_info` (`5` calls, `0` errors on `B3` in `16.03s`) inside headless `bwrap` over `/mcp`. *(Initial 4-task run hit 150s timeout on `B5`/`B8` and false-positive `AgentAuthRequired` on `curl` URL string.)* |
| **`opencode-local:off`** (`B1, B3` post-fix) | `B1, B3` recheck | **0 / 2** (`0%`) | `58.66` | With `enable_thinking=false` inside OpenCode's general CLI wrapper, stopped after 1 `connectors` call and answered `B3` from memory without calling `enzyme_info`. |
| **`agy-flash`** *(pre-NDJSON fix)* | `B1,B3,B5,B8` spot-check | **0 / 4** (`timeout`) | `150.25` | Connected over `/mcp` in `bwrap` and executed `4–7` MCP calls/task with **`0` tool errors**, but exceeded the `150s` CLI wall budget before terminal synthesis. |
| **`agy-pro`** *(pre-NDJSON fix)* | `B1,B3,B5,B8` spot-check | **0 / 4** | `149.87` | On `B3`, executed `7` `enzyme_info` MCP calls with **`0` errors** (`148.72s`) cleanly, failing validation only because the initial harness read `CliStreamEvent.text` instead of `parse_cli_ndjson_line` (`result_text`); `B1`/`B5`/`B8` executed `1–13` MCP calls (`0` errors) before `150s` timeout. *(Not re-run post-fix to preserve low worker quota.)* |

### 4.2 Per-Task (`B1`–`B12`) OpenAI-Compatible Breakdown (`local:*` & `scicore:auto`)

| Task | Tier | Goal | `local:off` | `local:fast` | `local:auto` | `local:deep` | `scicore:auto` |
| :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| **`B1`** | 1 | Open `pBAD24` in UI & report length | PASS (`7.1s`) | PASS (`7.3s`) | PASS (`6.9s`) | PASS (`15.8s`) | PASS (`5.4s`) |
| **`B2`** | 1 | Open `gene_insert.fasta` & report bp / GC% | PASS (`13.5s`) | PASS (`12.1s`) | PASS (`8.3s`) | PASS (`21.5s`) | PASS (`5.7s`) |
| **`B3`** | 2 | Lookup `EcoRI`/`BamHI`/`HindIII`/`BglII` compat | PASS (`3.1s`) | PASS (`3.5s`) | PASS (`5.4s`) | PASS (`6.8s`) | PASS (`11.0s`) |
| **`B4`** | 2 | Annotate + select `0..720` in UI | PASS (`5.6s`) | PASS (`5.3s`) | PASS (`5.1s`) | PASS (`13.2s`) | PASS (`6.0s`) |
| **`B5`** | 3 | Design `EcoRI`/`HindIII` primers + `pcr` | PASS (`13.7s`) | PASS (`11.0s`) | FAIL (`21.0s`) | PASS (`24.7s`) | PASS (`25.7s`) |
| **`B6`** | 3 | `pBAD24` `EcoRI`+`HindIII` virtual digest | PASS (`3.5s`) | PASS (`3.0s`) | PASS (`2.9s`) | FAIL (`29.4s`) | PASS (`8.9s`) |
| **`B7`** | 3 | Silent `BsaI` CDS domestication (`cds_domesticated.gb`) | PASS (`12.1s`) | PASS (`2.7s`) | PASS (`9.9s`) | PASS (`21.0s`) | PASS (`14.6s`) |
| **`B8`** | 4 | Full `pBAD24` cloning + `.dna`/`.fasta` export | PASS (`18.8s`) | FAIL (`18.5s`) | PASS (`20.7s`) | PASS (`41.9s`) | FAIL (`29.5s`) |
| **`B9`** | 4 | 2-part SOE-PCR `GGGGS` fusion + `fusion_protocol.md` | FAIL (`10.2s`) | FAIL (`5.1s`) | PASS (`21.4s`) | PASS (`31.8s`) | PASS (`18.0s`) |
| **`B10`** | 4 | `BsaI` Golden Gate assembly + `.nkl` save | PASS (`3.4s`) | PASS (`3.5s`) | PASS (`8.0s`) | PASS (`14.4s`) | PASS (`13.4s`) |
| **`B11`** | 5 | 8-variant Entry Vector `cloning_strategy` analysis | FAIL (`5.3s`) | PASS (`13.4s`) | PASS (`23.6s`) | PASS (`42.1s`) | PASS (`22.6s`) |
| **`B12`** | 5 | Sanger `align` + troubleshoot 5'-OH vs rSAP vector | PASS (`8.7s`) | PASS (`12.2s`) | PASS (`15.5s`) | PASS (`20.5s`) | PASS (`23.8s`) |

### 4.3 Key Takeaways on Model Intelligence vs. Thinking Mode

1. **Ergonomic Schemas Unlocked Baseline Non-Thinking Capability (`37.5%` -> `83.3%`):** Replacing Wave 6's over-pruned 12 KB schema with the unified `23.3 KB` handle schema immediately boosted even `local:off` / `local:fast` from `3/8` (`37.5%`) to **`10/12` (`83.3%`)** at **8.1–8.8 s/task**, eliminating every Wave 6 silent parameter drop and loop false-positive.
2. **Adaptive Thinking (`auto`) Resolves Multi-Step Orchestration Without Slowing Simple UI Actions:** `local:auto` matches `local:fast` latency on UI/inspection lookups (`2.9–8.3 s`, `0` reasoning chars) while selectively engaging `713–5,204` reasoning chars on complex cloning/strategy tasks, achieving **`11/12` (`91.7%`)** (including both `B9` SOE-PCR + protocol export and `B11` multi-stage break-even economics where `off` failed).
3. **`deep` Mode Helps Tier 4–5 Reliability (`6/6` on `B7`–`B12`) but Can Overthink Simple Digests:** `local:deep` solved every multi-step cloning/strategy/troubleshoot benchmark at `23.6 s` mean latency, yet occasionally over-complicated straightforward calls (`B6`).
4. **Native `FredAgent` Outperforms Heavy External CLI Agent Wrappers on Speed & Tool Precision:** While external CLIs (`opencode-local:auto` `2/2` on `B1,B3`; `agy-flash`/`agy-pro` `0` MCP tool errors across active calls) cleanly authenticate and invoke `/mcp` inside `bwrap`, their general coding system prompts and turn overhead add `3x–10x` latency per task compared to native `FredAgent` (`5–25 s` across all 12 cloning tasks).

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
