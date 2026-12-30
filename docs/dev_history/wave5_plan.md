# NuklAIn — Wave 5 Architecture, UI Simplification, Agentic Harness & Extensible Cloning Plan

[Architecture & Swarm Plan](plan.md) · [Wave 4 UI & Wizards Plan](ui_plan.md) · [Development Progress & Wave Log](progress.md) · [Repository README](../../README.md) · [Wave 0](../waves/wave_0.md) · [Wave 1](../waves/wave_1.md) · [Wave 2](../waves/wave_2.md) · [Wave 3](../waves/wave_3.md) · [Wave 4](../waves/wave_4_ui.md) · [Wave 6 Plan](wave6_plan.md)

> [!NOTE]
> **Document Status:** Reference specification locked for **Wave 5** after empirical log auditing, live Fred testing, UI UX inspection, and brainstorming. **No Wave 5 application code is modified yet** — this blueprint guides the Wave 5 parallel coding swarm and automated verification gates.

---

## 1. Executive Summary & Wave 5 Goals

While Wave 4 delivered the foundational plain-text TOML UI config, 8 cloning wizards, atomic `ChangeJournal`, Bubblewrap (`bwrap`) runner, and initial desktop workbench shell, real-world usage exposed critical bottlenecks in **visual clarity**, **panel ergonomics**, **Fred token consumption (>100k tokens)**, **thinking-loop stalls**, **crash logging**, and **genome-scale wizard automation**.

Wave 5 addresses every failure end-to-end across six integrated pillars:

1. **Canvas-First Simplified Workbench UI & 100% TOML Visuals:** Replace 7 stacked horizontal chrome bars with a clean **36 px Top Bar** (menu bar + **Open Constructs dropdown switcher** + search + visibility toggles), a hideable **44 px Left Tool Icon Rail** with toggleable flyout drawers, a **32 px Bottom View Switcher Bar**, universal scrollability (`min-height: 0; overflow: auto`), **100% hideable panels (including Fred Copilot -> `0 px`)**, clamping drag-resizers on every boundary, auto-expiring toast notifications, default hidden complement strand (`show_complement_strand = false`), and zero hardcoded colors or dimensions in `.ts`/`.css`.
2. **Automated Settings-Cycle & Visual Visibility Harness (`nkl ui audit`):** Inspect live DOM bounding boxes, zero-clipping invariants, hit-test unobstructed clickability (`elementFromPoint`), canvas pixel shifts upon TOML palette/setting edits, and viewport responsiveness across `1024x768`, `1280x720`, and `1920x1080`.
3. **Universal DNA Clickability, 2-Click Digest & 8 Context Menus:** Make every annotation on Circular, Linear, and Sequence views clickable/hoverable (including outer restriction enzyme labels + cut ticks), add **2-Click Restriction Digest**, and implement 8 rich right-click context menus (including virtual gel band extraction & instant feature recoloring).
4. **Scalable "Pilot-1 -> Scale-All" Cloning Wizards & Modular Sequence Modifiers:** Support bacterial whole-genome or multi-locus cloning (`genome_orf_library`) where biologists preview/validate **1 representative gene first** (showing assembled map, junction translation, oligos, and warnings) and then scale identically to **all $N$ annotated genes** across 96/384-well plates — engineered with a declarative modifier pipeline (`start`/`stop` stripping, start normalization, tag fusion, future secretion-signal hooks).
5. **Comprehensive Cloning Pedigree & Provenance Visualization + On-Demand Protocol Export:** Subway-style mini-plasmid pedigree graph, **Color-by-Ancestor Provenance** ring mode highlighting seam junctions, visual node-to-node ring/sequence diff, and deterministic bench protocol / *"Materials & Methods"* export when requested.
6. **Declarative `configs/agents/*.md` Harness, Zero-Sequence Context Firewall, `agy`/`opencode` Support & Live `nkl mcp --attach-ui`:** Fix the WebSocket Stop/Reset deadlock, cut turn-0 tool schema overhead from `~42k` to `< 3.5k` tokens, prevent raw DNA dumping via handle-first `ResultCompactor` + `seq_inspect` + `NoRawDnaWriteGuard`, support env-var API keys alongside declarative `.md`-defined CLI subagents (`agy`, `opencode`, and `bwrap` wrappers), attach external MCP harnesses directly to a running UI session, and document all crashes and incidents transparently.

---

## 2. Empirical Incident & Crash Post-Mortem (`INC-001`–`INC-008`) & Documentation Audit

Inspecting source files and anonymous execution telemetry in `.nuklain/execution.jsonl*` identified the exact mechanical causes behind every observed failure:

| Incident | Observed Symptom | Verified Root Cause in Code & Logs | Wave 5 Permanent Fix & Regression Guard |
| :--- | :--- | :--- | :--- |
| **`INC-001`** | **42k tokens consumed before Turn 1 starts** | `build_openai_tools()` (`fred.py`) embeds 15 full copies of `SequenceRecord` JSON `$defs` across tool schemas (**168,262 chars / ~42,065 tokens**). | `build_compact_agent_tools()` uses compact string handles (`construct_id`, `path`, ranges) and deduplicated schemas (**target `< 3,500` tokens**). |
| **`INC-002`** | **>100k token overload, multi-MB JSONL lines & OOM risk** | `fred.py` appends full `res.model_dump(mode="json")` (including `replay_spec` and full `output.record`) into `_messages`; `.nuklain/execution.jsonl.5` logged a **29,551,140-byte** `primer_design` record and **80–131 KB** routine calls. | `ResultCompactor` strips `replay_spec` and replaces full `SequenceRecord` payloads with `< 400`-token `ConstructDigestCard` summaries; `ExecutionRecorder` stores large inputs in content-addressed `.nuklain/blobs/<sha256>.json`. |
| **`INC-003`** | **vLLM HTTP 400 / context overflow on local models** | `configs/llm_profiles.toml` sets `max_tokens = 131072` and `fred.py` forwards it verbatim without subtracting `prompt_tokens`. | Preflight token budget estimator clamps `max_tokens = max(512, min(profile.max_tokens, model_ctx_limit - est_prompt_tokens - safety_margin))`. |
| **`INC-004`** | **LLM stuck in `<think>` loop; `Stop`/`Reset` buttons unresponsive** | `/ws/fred` in `daemon/server.py` runs `await websocket.receive_json()` in the **same** coroutine that `async for` awaits `agent.stream_turn()`, so `stop`/`reset` WS frames sit unread until streaming ends; no thinking-loop guard exists. | Dual-task WS dispatcher (`reader_task` + cancellable `runner_task`) + out-of-band `POST /api/fred/stop` & `/reset` (`< 50 ms` cancellation) + `ReasoningLoopGuard`. |
| **`INC-005`** | **UI sluggishness & crashes on backticks / formatting** | `fred.py` calls bare `json.loads()` on fenced ```` ```json ```` tool arguments; `fred_dock.ts` re-parses full `currentReasoningText` Markdown on every token ($O(N^2)$); regex scanning in `markdown_render.ts` backtracks on unclosed delimiters. | Fence-tolerant JSON parser in `fred.py`, `requestAnimationFrame`-throttled append-only streaming in `fred_dock.ts`, and linear-time safe Markdown tokenizer with unit fuzzing (`100 KB` unbalanced backticks `< 15 ms`). |
| **`INC-006`** | **WebSocket frame overflow / lag when sending prompts on large constructs** | `fred_dock.ts` forwards **both** `records` AND `open_records` in every WS `prompt` payload instead of referencing already-synced daemon construct hashes. | Delta sync via `sha256` handle inventory; `prompt` frames only send `[construct_id, sha256]` + selection/UI focus metadata (`< 2 KB`). |
| **`INC-007`** | **Cramped panels, unscrollable clipped views, unclickable enzyme labels & immortal toasts** | 7 stacked chrome bars consume ~280 px vertically; inner panes lack `min-height: 0; overflow: auto`; `hitTestCircularCut` ignores text labels; toast stack in `main.ts` has no auto-dismiss timer. | 2-bar shell + bottom view tabs + collapsible left icon rail, universal flex scrolling, full label bounding-box hit-testing, and configurable `[notifications]` auto-expiry timers. |
| **`INC-008`** | **Hardcoded visual styles ignore TOML settings** | `FEATURE_COLORS`, complement strand visibility (`3'` row), stroke widths, and canvas colors are hardcoded in `circular_map.ts`, `linear_map.ts`, and `sequence_editor.ts`. | Move 100% of colors, stroke widths, fonts, visibility flags, and complement default (`false`) to `configs/ui_*.toml` + enforce via `nkl ui audit`. |

### Existing Documentation Audit & Tracking Upgrades
- **Verified Present & Synced:** [plan.md](plan.md), [ui_plan.md](ui_plan.md), [progress.md](progress.md), [README.md](../../README.md), and [wave_0.md](../waves/wave_0.md) through [wave_4_ui.md](../waves/wave_4_ui.md) (`43` `.md`/`.html` pairs synced cleanly in Wave 4).
- **Hygiene & Tracking Gaps Fixed in Wave 5 (`Phase 5.0`):**
  1. Add `Agents_Scripts/` to `.gitignore`, `scripts/md_to_html.py` (`IGNORED_DIRS`), and `scripts/check_attribution_and_docs.py` (`SKIP_DIRS`) so user reference scratch scripts do not pollute attribution checks.
  2. Create **[docs/incidents_and_fixes.md](../incidents_and_fixes.md)** (`INC-001`–`INC-008` permanent post-mortem + automatic crash writer `.nuklain/crashes.jsonl`).
  3. Create **[docs/agentic_mcp_guide.md](../agentic_mcp_guide.md)** documenting CLI/MCP parity, `configs/agents/*.md`, `bwrap` execution, and live UI attachment.
  4. Standardize forward/backward navigation headers across `docs/waves/wave_0.md`..`wave_5.md`, add `Wave 4` verified full-suite pass total (`286 passed`), and maintain live **Wave 5** progress inside [progress.md](progress.md) & [docs/waves/wave_5.md](../waves/wave_5.md).

---

## 3. Pillar 1 — Simplified Canvas-First UI Shell, Bottom Tabs & 100% TOML Visuals

<figure class="visual-diagram">
<svg viewBox="0 0 1120 660" width="1120" height="660" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="NuklAIn Wave 5 Simplified Canvas-First Workbench Architecture">
  <defs>
    <linearGradient id="w5Hdr" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0%" stop-color="#0F172A"/>
      <stop offset="100%" stop-color="#1E293B"/>
    </linearGradient>
    <marker id="w5Arrow" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1 L 8 5 L 0 9 z" fill="#0284C7"/>
    </marker>
  </defs>

  <!-- Outer Shell -->
  <rect x="8" y="8" width="1104" height="644" rx="10" fill="#F8FAFC" stroke="#94A3B8" stroke-width="2"/>

  <!-- Single 36px Top Bar -->
  <rect x="8" y="8" width="1104" height="36" rx="10" fill="url(#w5Hdr)"/>
  <rect x="8" y="28" width="1104" height="16" fill="url(#w5Hdr)"/>
  <text x="24" y="31" font-family="system-ui, sans-serif" font-size="14" font-weight="700" fill="#38BDF8">NuklAIn</text>
  <text x="98" y="30" font-family="system-ui, sans-serif" font-size="12" fill="#E2E8F0">File   Edit   View   Cloning   Wizards   Tools   Fred   Help</text>

  <!-- Open Construct Dropdown Switcher (replaces Left Open Constructs box) -->
  <rect x="468" y="13" width="238" height="25" rx="6" fill="#1E3A8A" stroke="#60A5FA"/>
  <text x="480" y="30" font-family="ui-monospace, monospace" font-size="11" font-weight="600" fill="#EFF6FF">CIRC pSynReporter (2.4 kb)  [v]  [+]</text>

  <!-- Top Right Compact Controls -->
  <rect x="718" y="14" width="132" height="24" rx="5" fill="#334155" stroke="#475569"/>
  <text x="728" y="30" font-family="ui-monospace, monospace" font-size="11" fill="#CBD5E1">Ctrl+K Palette</text>
  <rect x="858" y="14" width="66" height="24" rx="5" fill="#334155" stroke="#475569"/>
  <text x="870" y="30" font-family="system-ui, sans-serif" font-size="11" fill="#E2E8F0">Split</text>
  <rect x="932" y="14" width="76" height="24" rx="5" fill="#059669"/>
  <text x="942" y="30" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#FFFFFF">Undo (2)</text>
  <rect x="1016" y="14" width="84" height="24" rx="5" fill="#0284C7"/>
  <text x="1028" y="30" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#FFFFFF">Fred [Hide]</text>

  <!-- 44px Left Tool Icon Rail (Hideable) -->
  <rect x="8" y="44" width="44" height="548" fill="#E2E8F0" stroke="#CBD5E1"/>
  <rect x="14" y="54" width="32" height="30" rx="6" fill="#FFFFFF" stroke="#0284C7" stroke-width="1.5"/>
  <text x="30" y="73" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" font-weight="700" fill="#0284C7">Files</text>
  <rect x="14" y="92" width="32" height="30" rx="6" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="30" y="111" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" fill="#334155">Wiz</text>
  <rect x="14" y="130" width="32" height="30" rx="6" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="30" y="149" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" fill="#334155">Cut</text>
  <rect x="14" y="168" width="32" height="30" rx="6" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="30" y="187" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" fill="#334155">PCR</text>
  <rect x="14" y="206" width="32" height="30" rx="6" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="30" y="225" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" fill="#334155">Ann</text>
  <rect x="14" y="244" width="32" height="30" rx="6" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="30" y="263" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" fill="#334155">Net</text>
  <rect x="14" y="282" width="32" height="30" rx="6" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="30" y="301" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" fill="#334155">Hist</text>
  <rect x="14" y="514" width="32" height="30" rx="6" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="30" y="533" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" fill="#334155">TOML</text>
  <rect x="14" y="552" width="32" height="30" rx="6" fill="#CBD5E1" stroke="#94A3B8"/>
  <text x="30" y="571" text-anchor="middle" font-family="system-ui, sans-serif" font-size="11" font-weight="700" fill="#1E293B">&lt;&lt;</text>

  <!-- Optional Left Tool Flyout Drawer (shown for Files/Tools) -->
  <rect x="52" y="44" width="168" height="548" fill="#FFFFFF" stroke="#CBD5E1"/>
  <rect x="52" y="44" width="168" height="26" fill="#F1F5F9" stroke="#CBD5E1"/>
  <text x="62" y="61" font-family="system-ui, sans-serif" font-size="11" font-weight="700" fill="#334155">FILES &amp; TOOLS</text>
  <text x="202" y="61" font-family="system-ui, sans-serif" font-size="12" font-weight="700" fill="#64748B">x</text>
  <rect x="60" y="78" width="152" height="24" rx="4" fill="#EFF6FF" stroke="#93C5FD"/>
  <text x="72" y="94" font-family="system-ui, sans-serif" font-size="11" fill="#1D4ED8">Upload / Drag &amp; Drop</text>
  <text x="62" y="124" font-family="ui-monospace, monospace" font-size="11" font-weight="700" fill="#0F172A">Workspace Scroll Area</text>
  <text x="62" y="144" font-family="ui-monospace, monospace" font-size="10.5" fill="#334155">* pSynReporter.nkl</text>
  <text x="62" y="162" font-family="ui-monospace, monospace" font-size="10.5" fill="#475569">  ecoli_syn_chr.gb</text>
  <text x="62" y="180" font-family="ui-monospace, monospace" font-size="10.5" fill="#475569">  pET28a_entry.nkl</text>
  <rect x="60" y="200" width="152" height="56" rx="5" fill="#F8FAFC" stroke="#E2E8F0"/>
  <text x="70" y="218" font-family="system-ui, sans-serif" font-size="10.5" font-weight="600" fill="#0F172A">Quick Wizards</text>
  <text x="70" y="236" font-family="system-ui, sans-serif" font-size="10" fill="#0369A1">- Whole Genome ORFs</text>
  <text x="70" y="250" font-family="system-ui, sans-serif" font-size="10" fill="#0369A1">- 2-Click PCR / Digest</text>

  <!-- Resizer 1 -->
  <rect x="220" y="44" width="6" height="548" fill="#E2E8F0"/>
  <line x1="223" y1="295" x2="223" y2="335" stroke="#64748B" stroke-width="2" stroke-linecap="round"/>

  <!-- Main Canvas Area (No Stacked Bars!) -->
  <rect x="226" y="44" width="548" height="516" fill="#FFFFFF" stroke="#CBD5E1"/>
  <!-- Slim 26px Contextual Overlay Strip -->
  <rect x="226" y="44" width="548" height="26" fill="#F8FAFC" stroke="#E2E8F0"/>
  <text x="236" y="61" font-family="system-ui, sans-serif" font-size="10.5" font-weight="600" fill="#0F172A">Layers: [Features] [Enzymes: Unique] [Primers] [Ancestors]   |   Complement 3': OFF (ui_settings.toml)</text>

  <!-- Primary Canvas Map / Clickable Annotations -->
  <circle cx="496" cy="296" r="142" fill="none" stroke="#334155" stroke-width="3"/>
  <!-- Clickable Feature Arc -->
  <path d="M 496 154 A 142 142 0 0 1 638 296" fill="none" stroke="#2563EB" stroke-width="14"/>
  <text x="588" y="198" font-family="system-ui, sans-serif" font-size="11" font-weight="700" fill="#1E40AF">synGFP (click / r-click)</text>
  <!-- Clickable Primer Arrow -->
  <path d="M 484 134 A 162 162 0 0 1 542 141" fill="none" stroke="#0284C7" stroke-width="3.5" marker-end="url(#w5Arrow)"/>
  <text x="488" y="124" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#0369A1">synGFP_F</text>
  <!-- Clickable Outer Enzyme Label -->
  <line x1="358" y1="260" x2="322" y2="250" stroke="#DC2626" stroke-width="1.5"/>
  <rect x="252" y="238" width="70" height="20" rx="4" fill="#FEF2F2" stroke="#FCA5A5"/>
  <text x="287" y="252" text-anchor="middle" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#B91C1C">EcoRI 186</text>

  <line x1="598" y1="395" x2="624" y2="420" stroke="#DC2626" stroke-width="1.5"/>
  <rect x="618" y="418" width="78" height="20" rx="4" fill="#FEF2F2" stroke="#FCA5A5"/>
  <text x="657" y="432" text-anchor="middle" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#B91C1C">BamHI 931</text>

  <text x="496" y="290" text-anchor="middle" font-family="system-ui, sans-serif" font-size="14" font-weight="700" fill="#0F172A">pSynReporter</text>
  <text x="496" y="310" text-anchor="middle" font-family="ui-monospace, monospace" font-size="11.5" fill="#475569">2,400 bp circular</text>

  <!-- 2-Click Digest / PCR Contextual Pill -->
  <rect x="242" y="476" width="516" height="28" rx="6" fill="#EFF6FF" stroke="#60A5FA"/>
  <text x="254" y="494" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#1E3A8A">2-Click Digest Armed: EcoRI (186) + BamHI (931) -&gt; 745 bp &amp; 1,655 bp   [Simulate Digest] [Gel]</text>

  <!-- Auto-Expiring Notification Toast (Bottom-Right) -->
  <rect x="528" y="512" width="234" height="38" rx="7" fill="#0F172A" fill-opacity="0.92" stroke="#38BDF8"/>
  <text x="540" y="529" font-family="system-ui, sans-serif" font-size="10.5" font-weight="600" fill="#34D399">Saved pSynReporter.nkl</text>
  <text x="540" y="543" font-family="system-ui, sans-serif" font-size="9.5" fill="#94A3B8">Auto-dismisses in 4.0s (hover pauses)</text>
  <text x="748" y="530" font-family="system-ui, sans-serif" font-size="11" fill="#CBD5E1">x</text>

  <!-- 32px Bottom View Switcher Bar -->
  <rect x="226" y="560" width="548" height="32" fill="#E2E8F0" stroke="#CBD5E1"/>
  <rect x="234" y="564" width="52" height="24" rx="5" fill="#FFFFFF" stroke="#0284C7" stroke-width="1.5"/>
  <text x="260" y="580" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" font-weight="700" fill="#0369A1">Map</text>
  <rect x="292" y="564" width="54" height="24" rx="5" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="319" y="580" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">Linear</text>
  <rect x="352" y="564" width="66" height="24" rx="5" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="385" y="580" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">Sequence</text>
  <rect x="424" y="564" width="64" height="24" rx="5" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="456" y="580" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">Enzymes</text>
  <rect x="494" y="564" width="58" height="24" rx="5" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="523" y="580" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">Primers</text>
  <rect x="558" y="564" width="44" height="24" rx="5" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="580" y="580" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">Gel</text>
  <rect x="608" y="564" width="60" height="24" rx="5" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="638" y="580" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">Lineage</text>
  <rect x="674" y="564" width="40" height="24" rx="5" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="694" y="580" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">3D</text>
  <rect x="720" y="564" width="48" height="24" rx="5" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="744" y="580" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">Plate</text>

  <!-- Resizer 2 (Fred Panel) -->
  <rect x="774" y="44" width="6" height="548" fill="#E2E8F0"/>
  <line x1="777" y1="295" x2="777" y2="335" stroke="#64748B" stroke-width="2" stroke-linecap="round"/>

  <!-- Hideable Fred Copilot Panel (0px when closed) -->
  <rect x="780" y="44" width="332" height="548" fill="#FFFFFF" stroke="#CBD5E1"/>
  <rect x="780" y="44" width="332" height="30" fill="#EFF6FF" stroke="#CBD5E1"/>
  <text x="792" y="63" font-family="system-ui, sans-serif" font-size="12" font-weight="700" fill="#1E3A8A">Fred Copilot</text>
  <rect x="886" y="49" width="122" height="20" rx="4" fill="#FFFFFF" stroke="#93C5FD"/>
  <text x="894" y="63" font-family="ui-monospace, monospace" font-size="10" fill="#1D4ED8">agent: agy-pro [v]</text>
  <rect x="1084" y="49" width="20" height="20" rx="4" fill="#DBEAFE"/>
  <text x="1094" y="63" text-anchor="middle" font-family="system-ui, sans-serif" font-size="11" font-weight="700" fill="#1E40AF">x</text>

  <rect x="788" y="80" width="316" height="26" fill="#F8FAFC"/>
  <rect x="788" y="80" width="76" height="22" rx="4" fill="#FEE2E2" stroke="#EF4444"/>
  <text x="826" y="95" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" font-weight="700" fill="#B91C1C">Stop Now</text>
  <rect x="870" y="80" width="60" height="22" rx="4" fill="#F1F5F9" stroke="#CBD5E1"/>
  <text x="900" y="95" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">Reset</text>
  <text x="942" y="95" font-family="ui-monospace, monospace" font-size="10" fill="#059669">Budget: 3.8k / 131k</text>

  <rect x="788" y="114" width="316" height="390" rx="6" fill="#F8FAFC" stroke="#E2E8F0"/>
  <rect x="796" y="124" width="300" height="44" rx="5" fill="#ECFDF5" stroke="#6EE7B7"/>
  <text x="806" y="141" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#065F46">seq_inspect(overview)  2.1ms  190 tok</text>
  <text x="806" y="157" font-family="ui-monospace, monospace" font-size="10" fill="#047857">wizard_run(genome_orf_library)  pilot: ok</text>
  <text x="798" y="190" font-family="system-ui, sans-serif" font-size="11" fill="#0F172A">Piloted dnaA into pET28a via Gibson</text>
  <text x="798" y="206" font-family="system-ui, sans-serif" font-size="11" fill="#0F172A">(in-frame 1..1404, 0 stops). Ready to scale?</text>

  <rect x="788" y="512" width="316" height="72" rx="6" fill="#FFFFFF" stroke="#94A3B8"/>
  <text x="798" y="532" font-family="system-ui, sans-serif" font-size="10.5" fill="#64748B">Ask Fred via tools (handles only, no raw DNA)...</text>
  <rect x="1044" y="556" width="52" height="22" rx="4" fill="#0284C7"/>
  <text x="1070" y="571" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" font-weight="600" fill="#FFFFFF">Send</text>

  <!-- 26px Slim Status Footer -->
  <rect x="8" y="592" width="1104" height="60" rx="8" fill="#F1F5F9" stroke="#CBD5E1"/>
  <text x="20" y="616" font-family="ui-monospace, monospace" font-size="10.5" fill="#334155">Active: pSynReporter (2,400 bp circular) | Sel: 200..920 (721 bp) | 3D: A:42 | Layout saved to configs/ui_settings.toml</text>
  <text x="20" y="638" font-family="system-ui, sans-serif" font-size="10.5" fill="#64748B">Developed with Google Antigravity by Marek Basler -- Biozentrum, University of Basel | Daemon OK | Notifications: 0 unread</text>
</svg>
<figcaption><strong>Figure 1.</strong> Simplified Wave 5 Workbench Shell: 36 px top bar with Open Constructs dropdown switcher, hideable 44 px Left Tool Icon Rail + collapsible flyout, unobstructed scrollable main canvas, 32 px Bottom View Switcher, 100% hideable Fred Copilot (`0 px` when dismissed), auto-expiring toast stack, and live token budget readout.</figcaption>
</figure>

### 3.1 Shell Simplification & Panel Ergonomics
- **Remove Cluttered Inner Bars & Left Open-Construct List:**
  - Replace the dual top toolbars (`MenuBar` + `topBar` + `constructBar` + `statusStrip` + `layerStrip` + inner `pane-tabs` = ~280 px) with a **36 px Top Header** (`Menu Bar` + **`Open Constructs [v] [+] ` Dropdown Switcher** + `⌘K` + `Split` + `Undo` + `Fred`) and an optional **26 px Layer Strip** inside map/sequence views.
  - Move open constructs into the Top Switcher + `File -> Open Constructs...` menu (`Alt+1..9`, `Ctrl+Tab`).
  - Convert the left sidebar into a **44 px Icon Activity Rail** (`Files`, `Wizards`, `Enzymes`, `Primers`, `Annotate`, `Fetch/BLAST`, `Campaigns`, `History/Journal`, `UI Settings`) that opens a cleanly scrollable **Flyout Drawer** on demand and collapses to `0 px` via `View -> Hide Activity Rail`.
- **Bottom View Switcher (`[layout] view_tabs_position = "bottom"`):**
  - Renders clean tabs along the bottom of the workspace: `Map` · `Linear` · `Sequence` · `Enzymes` · `Primers` · `Features` · `Virtual Gel` · `Lineage` · `3D` · `Plate QC`.
  - `Click` activates in main canvas; `Shift+Click` or right-click *"Open in Split"* displays primary + secondary panes side-by-side (`split_orientation = "horizontal" | "vertical"`).
- **100% Hideable Panels & Universal Scrollbars:**
  - Every panel (`Left Icon Rail`, `Flyout Drawer`, `Layer Strip`, `Bottom View Bar`, `Secondary Split`, `Footer`, and **`Fred Copilot`**) toggles cleanly to `0 px` width/height via header `×`, `View` menu, keyboard shortcuts (`Ctrl+J` for Fred, `Ctrl+B` for Rail, `F11` Zen Mode), or Fred's `ui_control` tool.
  - Every scrollable body (`flyout`, `dock-grid` panes, `table-wrap`, `wizard` steps, `fred-timeline`) explicitly applies `min-height: 0; min-width: 0; overflow: auto` with viewport-aware resizer clamping so small laptop windows (`1024x768`) never clip or hide action buttons off-screen.

### 3.2 Auto-Expiring Notifications (`[notifications]` in `configs/ui_settings.toml`)
- Configure `info_timeout_ms = 4000`, `warning_timeout_ms = 6500`, `error_timeout_ms = 10000`, `max_visible = 3`, `pause_on_hover = true`, `position = "bottom-right"`.
- Users (and Fred) can dismiss early (`×`) or inspect the last 50 dismissed messages in the footer Notification Center bell drawer.

### 3.3 Complete Plain-Text TOML Externalization (`configs/ui_*.toml`)
Zero hardcoded colors, font sizes, spacing tokens, or default toggles remain in TypeScript or CSS:
- **`configs/ui_settings.toml` extensions:**
  - `[layout]`: `view_tabs_position = "bottom"`, `split_orientation = "vertical"`, `show_activity_rail = true`, `show_layer_strip = true`, `show_status_footer = true`, `visible_bottom_tabs = [...]`, `flyout_width_px = 260`, `rail_width_px = 44`.
  - `[sequence_view]`: **`show_complement_strand = false`** (hidden cleanly by default; 1-click toggle in Sequence toolbar / View menu / TOML), `translation_mode = "cds_only"`, `bases_per_row = 80`, `font_size_px = 13`, `row_gap_px = 6`, `show_ruler = true`.
  - `[circular_map]` & `[linear_map]`: `ring_stroke_px`, `feature_arc_width_px`, `enzyme_tick_px`, `label_font_size_px`, `max_visible_labels`, `color_mode = "feature_type" | "ancestor_origin"`, `show_direction_arrows = true`.
  - `[notifications]` & `[fred_guards]` sections driving runtime timeouts, context limits, and max inline DNA thresholds.
- **`configs/ui_palettes.toml` extensions:**
  - Unified `[light]` and `[dark]` CSS variable blocks (`bg`, `surface`, `surface_alt`, `border`, `fg`, `fg_muted`, `accent`, `ok`, `warn`, `danger`, `selection_fill`, `selection_stroke`, `canvas_bg`), `[feature_colors]`, and `[ancestor_palette]` (distinct accessible colors for `Vector Backbone`, `PCR Insert`, `Synthetic Tail/Linker`, `Genome Locus`, `CRISPR Donor`).

---

## 4. Pillar 2 — Automated Settings-Cycle & Visual Visibility Harness (`nkl ui audit`)

To allow coding agents (and humans) to verify visual fixes rapidly in automated edit-test cycles:

1. **In-App DOM & Canvas Inspector (`packages/ui/src/diagnostics/ui_inspector.ts`):**
   - Exposed under `window.__NUKLAIN_AUDIT__` and `GET /api/ui/diagnostics`, performing four machine-checkable audits:
     - **Overflow & Scroll Audit:** Walks every visible panel and asserts either `scrollHeight <= clientHeight + 2` OR `overflowY in ["auto", "scroll"]` (zero trap-clipped containers). Ensures no active button lies outside `0..window.innerWidth`.
     - **Element Visibility & Obscuration Probe (`elementFromPoint`):** Verifies that every active icon on the Left Rail, Bottom View Tabs, Open Construct Switcher, Fred `Stop`/`Reset` buttons, and rendered annotation hit targets are visible (`rect.width >= 16`, `rect.height >= 16`) and not intercepted by overlapping z-index elements.
     - **Annotation Geometry Registry:** Exposes last rendered bounding boxes for every clickable enzyme label/tick, feature arc/arrow, primer arrow, and lineage node so Playwright tests click real painted canvas labels deterministically instead of blind guesses.
     - **Tool Surface Readiness Check:** Confirms every registered ActionSpec / Wizard / Context Action maps cleanly to its UI trigger and executes without console errors.
2. **TOML Settings-Cycle Runner (`scripts/ui_visual_cycle.py` / `nkl ui audit`):**
   - Runs headless Chromium via Playwright against an isolated temporary workspace across a test matrix:
     1. Default view at `1280x720` and `1024x768`: assert `0` offscreen buttons, `0` unscrollable overflows, complement strand absent (`show_complement_strand = false`).
     2. Edit `configs/ui_settings.toml` (`show_complement_strand = true`, `view_tabs_position = "bottom"`) + `configs/ui_palettes.toml` (`feature_colors.CDS = "#e11d48"`), trigger live reload, sample the rendered `<canvas>` pixel buffer inside the `CDS` arc, and assert the pixel color actually switched to `#e11d48`!
     3. Hide every panel (`Left Rail`, `Flyout`, `Split`, `Fred Copilot -> 0px`, `Footer`), assert canvas expands cleanly, then restore and verify auto-dismissal of toast notifications after configured timeout.
     4. Emit pass/fail JSON + annotated PNG screenshots (`--out-dir`) for visual inspection.

---

## 5. Pillar 3 — Universal DNA Clickability, 2-Click Digest & 8 Context Menus

1. **Full Bounding-Box Hit-Testing on Maps & Sequences:**
   - Store `[x, y, width, height]` rectangles for every drawn enzyme callout pill/label on `CircularMapViewer` and `LinearMapViewer` alongside its backbone cut tick. Hovering displays recognition motif (`GAATTC`), strand cut offsets (`5'-G|AATTC-3'`), cut count, and methylation sensitivity (`Dam`/`Dcm`/`CpG`).
   - Clicking an **Enzyme Label** (Circular, Linear, or Sequence) selects its recognition site, highlights its row in the Enzymes table, and opens the **2-Click Restriction Digest Bar**:
     - Click 1st enzyme (`EcoRI @ 186`) -> bar displays fragment preview if linearized; click 2nd enzyme (`BamHI @ 931`) -> shows exact excised bands (`745 bp`, `1,655 bp`), sticky ends, and 1-click actions: **`Simulate Digest`**, **`Show on Gel`**, **`Extract Fragment`**, or **`Ligate/Clone into Vector...`**.
   - Single-clicking **Features, ORFs, Primers, CRISPR PAMs, `1 bp` Origin, or Ancestor Seams** selects their interval and syncs 1D `<->` 3D Mol\* codons; **Double-Click** opens an inline quick-edit/action popover (`Rename`, `Change Color`, `Translate`, `Amplify`); **`Alt+Click`** drops `@feature:<id>` or `@enzyme:<name>` straight into Fred's prompt box.
2. **Eight Rich Right-Click Context Menus (`packages/ui/src/components/sequence/context_menu.ts`):**

| Target Context | New Right-Click Actions |
| :--- | :--- |
| **1. Restriction Enzyme** | *Cut with `<Enzyme>`*, *Pair with 2nd Enzyme for Digest*, *Preview Digest on Gel*, *Silent Domesticate in CDS*, *Show Compatible Isocaudomers*, *Copy Recognition Site* |
| **2. Feature / CDS / ORF** | *Design PCR Primers for Feature*, *Clone Feature into Vector (Wizard)*, *Site-Directed Mutagenesis*, *Translate & ExPASy Protein Props*, *Color Feature -> [Swatches / Custom]*, *Edit / Delete Feature*, *Copy DNA / AA / RevComp* |
| **3. Primer** | *Select Forward/Reverse for 2-Click PCR*, *Check Hairpins / Dimers / Off-Targets*, *Add 5' Cloning / Gibson Overhang Tail...*, *Edit / Delete Primer*, *Copy 5'->3' Oligo* |
| **4. DNA Base Selection** | *Annotate Selection as Feature...*, *Design Flanking Primers*, *Find CRISPR sgRNAs in Selection*, *Set Origin (`1 bp`) Here*, *Insert / Replace / Delete / RevComp Selection*, *BLAST Selection*, *Ask Fred About `start..end`* |
| **5. Empty Map / Canvas** | *Auto-Annotate Construct (`annotate`)*, *Color Mode -> Feature Type / Ancestor Origin*, *Toggle Complement Strand / AA / Unique Cutters*, *Open All in Split View*, *Export High-Res SVG / PDF / PNG* |
| **6. Virtual Gel Band** | *Highlight Band Coordinates on Map*, *Extract Band as New Construct Tab*, *Send Band Fragment to Ligation / Gibson Wizard* |
| **7. Construct Switcher Tab** | *Duplicate Construct*, *Rename / Toggle Circular <-> Linear*, *Export Map & Sequence Bundle*, *Close / Close Others* |
| **8. History / Lineage Node** | *Checkout State (<1 ms)*, *Diff Against Active HEAD*, *Branch New Construct From Node*, *Export Step / Full Cloning Protocol* |

---

## 6. Pillar 4 — Scalable "Pilot-1 -> Scale-All" Cloning Wizards & Modular Modifiers

### 6.1 Universal 2-Stage Engine (`pilot_one` -> `batch_scale`)
Extend `WizardEngine` ([engine.py](../../packages/core/src/nuklain/wizards/engine.py)) so any large-scale wizard operates identically in UI, CLI (`nkl wizard run ... --pilot` / `--scale`), MCP, and Fred:

1. **Stage A — Pilot 1 Target (`pilot_one`):** User picks 1 representative locus/ORF (e.g., `dnaA`) from the loaded genome or gene list. Within `< 50 ms`, the wizard displays:
   - The **exact** assembled construct sequence/map, translated N- and C-terminal **junction fusion reading frame** (`vector -- overlap/site -- ORF`), exact forward/reverse oligos with `Tm`, ΔG, and internal cut alerts.
   - Tweak vector backbone, cloning method, linker, or modifiers immediately and re-pilot in 1 click.
2. **Stage B — Scale to All $N$ Targets (`batch_scale`):** Executes the verified pilot recipe deterministically across all $N$ filtered ORFs (`ProcessPoolExecutor`, sorted by index), automatically splitting oligo orders across `Plate_01..Plate_K` (`96` or `384` well), flagging per-construct failures (`internal BsaI site`, `extreme primer dimer`) with suggested fixes, writing individual `.nkl`/`.gb` files + `primers_order.tsv` + `campaign_qc.tsv`, and committing a single reversible `ChangeJournal` transaction.

### 6.2 New Flexible TOML Wizards (`configs/wizards/`, Wave 5 Total = 12 Wizards)
1. **`genome_orf_library` (Whole-Genome / Multi-ORF Entry & Expression Vector Cloning):**
   - Inputs: `source_construct` (annotated bacterial genome or multi-contig assembly, or auto-ORF discovery via `translate`), `target_filter` (all CDSs, locus/regex filter, size range, or explicit gene list), `destination_vector`, `cloning_method` (`gibson`, `golden_gate`, `restriction_ligation`, `ta_blunt`), `vector_linearization` (restriction enzymes or outward PCR site).
   - **Clean Wave 5 Default + Extensible `[cds_modifiers]` Pipeline:** Default stays dead-simple (standard in-frame ORF cloning into expression/entry vector). Declarative TOML modifier stages hook cleanly into `[cds_modifiers]` without rewriting UI or wizard code:
     - `normalize_alt_start = true` (converts bacterial `GTG`/`TTG`/`CTG` initiation codons to `ATG`),
     - `strip_start_codon = false`, `strip_stop_codon = false` (for N- or C-terminal tag fusions — extensible later for signal-peptide / transmembrane truncation presets and custom linkers/tags via `[cds_modifiers.extra_hooks]`!).
2. **`colony_pcr_diagnostic_digest` (Colony Screening & Discriminating Digest Picker):**
   - Designs vector-insert flanking colony PCR primers AND scores commercial enzymes to maximize agarose gel separation between Correct Clone, Empty Vector, and Inverted Insert.
3. **`allelic_exchange_knockout` (Bacterial Clean Deletion & Native Tagging):**
   - Pilots 1 gene, extracts configurable left/right flanking homology arms while guarding overlapping neighboring operon ORFs, designs SOE-PCR / Gibson primers for suicide vectors, designs outer chromosomal verification primers, and scales to a whole deletion panel.
4. **`codon_optimization_synthesis` (Host Codon Optimization, Domestication & Fragment Tiling):**
   - Optimizes CDS codon usage while removing internal `BsaI`/`BsmBI`/forbidden sites, homopolymers, and splicing long constructs into synthesis-ready overlapping blocks.

---

## 7. Pillar 5 — Comprehensive Cloning Lineage Visualization & Protocol Export

<figure class="visual-diagram">
<svg viewBox="0 0 1120 380" width="1120" height="380" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="NuklAIn Wave 5 Cloning Pedigree, Ancestor Chimerism Map, and Protocol Export">
  <rect x="8" y="8" width="1104" height="364" rx="10" fill="#FFFFFF" stroke="#94A3B8" stroke-width="2"/>
  <rect x="8" y="8" width="1104" height="36" rx="10" fill="#0F172A"/>
  <rect x="8" y="28" width="1104" height="16" fill="#0F172A"/>
  <text x="24" y="31" font-family="system-ui, sans-serif" font-size="13" font-weight="700" fill="#F8FAFC">Lineage &amp; Cloning Provenance View</text>
  <rect x="740" y="14" width="168" height="24" rx="5" fill="#1E40AF"/>
  <text x="824" y="30" text-anchor="middle" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#FFFFFF">Color Map by Ancestor: ON</text>
  <rect x="920" y="14" width="176" height="24" rx="5" fill="#059669"/>
  <text x="1008" y="30" text-anchor="middle" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#FFFFFF">Export Protocol / Methods...</text>

  <!-- Left: Pedigree Subway Graph with Mini Plasmid Glyphs -->
  <rect x="22" y="56" width="676" height="300" rx="8" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="36" y="78" font-family="system-ui, sans-serif" font-size="11.5" font-weight="700" fill="#334155">1. Multi-Parent Construct Pedigree Graph</text>

  <!-- Ancestor 1: Vector -->
  <circle cx="96" cy="144" r="32" fill="#EFF6FF" stroke="#2563EB" stroke-width="3"/>
  <text x="96" y="141" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" font-weight="700" fill="#1E40AF">pET28a</text>
  <text x="96" y="155" text-anchor="middle" font-family="ui-monospace, monospace" font-size="9" fill="#475569">5.3 kb</text>

  <!-- Op 1: Digest -->
  <line x1="128" y1="144" x2="188" y2="144" stroke="#64748B" stroke-width="2"/>
  <rect x="188" y="128" width="114" height="32" rx="16" fill="#FEF2F2" stroke="#EF4444"/>
  <text x="245" y="148" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" font-weight="700" fill="#B91C1C">Cut NcoI+XhoI</text>
  <!-- Discarded MCS stub -->
  <line x1="245" y1="160" x2="245" y2="188" stroke="#94A3B8" stroke-dasharray="3 3"/>
  <text x="245" y="200" text-anchor="middle" font-family="ui-monospace, monospace" font-size="9" fill="#94A3B8">42 bp discarded</text>

  <!-- Ancestor 2: Genome -->
  <rect x="44" y="246" width="104" height="44" rx="6" fill="#F0FDF4" stroke="#16A34A" stroke-width="2.5"/>
  <text x="96" y="266" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" font-weight="700" fill="#166534">Genome Ref</text>
  <text x="96" y="281" text-anchor="middle" font-family="ui-monospace, monospace" font-size="9" fill="#15803D">dnaA 1..1404</text>

  <!-- Op 2: PCR -->
  <line x1="148" y1="268" x2="188" y2="268" stroke="#64748B" stroke-width="2"/>
  <rect x="188" y="252" width="114" height="32" rx="16" fill="#EFF6FF" stroke="#0284C7"/>
  <text x="245" y="272" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" font-weight="700" fill="#0369A1">PCR (Tm 61.8C)</text>

  <!-- Merge to Gibson Assembly -->
  <path d="M 302 144 C 350 144, 340 206, 386 206" fill="none" stroke="#2563EB" stroke-width="2"/>
  <path d="M 302 268 C 350 268, 340 206, 386 206" fill="none" stroke="#16A34A" stroke-width="2"/>
  <rect x="386" y="188" width="124" height="36" rx="18" fill="#F5F3FF" stroke="#7C3AED" stroke-width="1.5"/>
  <text x="448" y="205" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" font-weight="700" fill="#5B21B6">Gibson 25 bp</text>
  <text x="448" y="218" text-anchor="middle" font-family="ui-monospace, monospace" font-size="9" fill="#6D28D9">op_0003 · in-frame</text>

  <!-- Final Product Glyph -->
  <line x1="510" y1="206" x2="554" y2="206" stroke="#475569" stroke-width="2"/>
  <circle cx="604" cy="206" r="46" fill="#FFFFFF" stroke="#2563EB" stroke-width="8"/>
  <path d="M 604 160 A 46 46 0 0 1 644 228" fill="none" stroke="#16A34A" stroke-width="8"/>
  <path d="M 600 160 L 606 160" stroke="#7C3AED" stroke-width="10"/>
  <path d="M 642 226 L 646 230" stroke="#7C3AED" stroke-width="10"/>
  <text x="604" y="203" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" font-weight="700" fill="#0F172A">pET-dnaA</text>
  <text x="604" y="217" text-anchor="middle" font-family="ui-monospace, monospace" font-size="9" fill="#475569">6.7 kb [HEAD]</text>
  <text x="604" y="272" text-anchor="middle" font-family="system-ui, sans-serif" font-size="9.5" fill="#5B21B6">Purple = Gibson seams</text>

  <!-- Right: On-Demand Protocol & Chimerism Breakdown -->
  <rect x="712" y="56" width="386" height="300" rx="8" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="726" y="78" font-family="system-ui, sans-serif" font-size="11.5" font-weight="700" fill="#334155">2. Ancestor Color Mode &amp; On-Demand Protocol</text>
  <rect x="726" y="92" width="358" height="72" rx="6" fill="#FFFFFF" stroke="#E2E8F0"/>
  <text x="738" y="110" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#1E40AF">1..5258  [Blue]  pET28a backbone (78.6%)</text>
  <text x="738" y="128" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#6D28D9">5259..5283 [Violet] 5' Gibson primer overlap (25 bp)</text>
  <text x="738" y="146" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#166534">5284..6687 [Green] Genome dnaA ORF PCR insert</text>

  <rect x="726" y="176" width="358" height="166" rx="6" fill="#FFFFFF" stroke="#E2E8F0"/>
  <text x="738" y="196" font-family="system-ui, sans-serif" font-size="10.5" font-weight="700" fill="#0F172A">Exportable Cloning Protocol (Markdown / HTML / TSV)</text>
  <text x="738" y="216" font-family="ui-monospace, monospace" font-size="9.5" fill="#334155">Step 1: Digest pET28a with NcoI-HF + XhoI (37C, 15m)</text>
  <text x="738" y="233" font-family="ui-monospace, monospace" font-size="9.5" fill="#334155">Step 2: PCR dnaA using oNKL_dnaA_F / R (Ta=61.8C, Q5)</text>
  <text x="738" y="250" font-family="ui-monospace, monospace" font-size="9.5" fill="#334155">Step 3: HiFi/Gibson Assembly (50C, 15m, 1:2 ratio)</text>
  <text x="738" y="267" font-family="ui-monospace, monospace" font-size="9.5" fill="#334155">Step 4: Colony PCR QC -&gt; expected 1,562 bp band</text>
  <text x="738" y="288" font-family="system-ui, sans-serif" font-size="9.5" fill="#475569">+ Materials &amp; Methods prose paragraph + Primer Order TSV</text>
  <rect x="738" y="302" width="110" height="26" rx="4" fill="#0284C7"/>
  <text x="793" y="319" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" font-weight="600" fill="#FFFFFF">Copy Methods</text>
  <rect x="858" y="302" width="116" height="26" rx="4" fill="#EFF6FF" stroke="#93C5FD"/>
  <text x="916" y="319" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" font-weight="600" fill="#1D4ED8">Save Protocol.md</text>
</svg>
<figcaption><strong>Figure 2.</strong> Comprehensive Cloning Lineage View: (1) Multi-parent Construct Pedigree with mini plasmid glyphs &amp; discarded stubs, (2) "Color by Ancestor Origin" ring overlay showing exact splice seams, and (3) On-demand bench protocol + Materials &amp; Methods exporter (CLI `nkl history protocol` / UI / Fred).</figcaption>
</figure>

- Implemented uniformly across UI (`history_dag.ts` + `lineage_protocol.ts`), CLI (`nkl history pedigree`, `nkl history protocol --format md|html|json`), MCP, and Fred (`seq_inspect`), ensuring every step cites exact enzymes, primer sequences, annealing temperatures, fragment sizes, and verification band predictions directly from the immutable `HistoryNode` DAG (`zero` LLM fabrication).

---

## 8. Pillar 6 — Declarative `configs/agents/*.md`, Zero-Sequence Fred Harness & Live MCP Control

<figure class="visual-diagram">
<svg viewBox="0 0 1120 400" width="1120" height="400" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="NuklAIn Wave 5 Multi-Backend Agent Architecture, Context Firewall, and Live MCP Bridge">
  <defs>
    <marker id="agArr" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1 L 8 5 L 0 9 z" fill="#0F172A"/>
    </marker>
    <marker id="agTeal" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1 L 8 5 L 0 9 z" fill="#0D9488"/>
    </marker>
  </defs>
  <rect x="8" y="8" width="1104" height="384" rx="10" fill="#F8FAFC" stroke="#94A3B8" stroke-width="2"/>

  <!-- Column 1: UI + CLI + External Harnesses -->
  <rect x="26" y="32" width="220" height="148" rx="8" fill="#EFF6FF" stroke="#2563EB" stroke-width="2"/>
  <text x="136" y="56" text-anchor="middle" font-family="system-ui, sans-serif" font-size="13" font-weight="700" fill="#1E40AF">NuklAIn Workbench UI</text>
  <text x="136" y="78" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" fill="#1E3A8A">Hideable Fred Dock + Agent Picker</text>
  <text x="136" y="96" text-anchor="middle" font-family="ui-monospace, monospace" font-size="10" fill="#334155">Dual-Task WS /ws/fred</text>
  <text x="136" y="114" text-anchor="middle" font-family="ui-monospace, monospace" font-size="10" fill="#B91C1C">Out-of-Band POST /api/fred/stop</text>
  <text x="136" y="132" text-anchor="middle" font-family="ui-monospace, monospace" font-size="10" fill="#334155">SHA-256 Handle Sync (No DNA Bloat)</text>
  <text x="136" y="162" text-anchor="middle" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#0284C7">CLI: nkl agent / nkl fred</text>

  <rect x="26" y="218" width="220" height="148" rx="8" fill="#F0FDFA" stroke="#0D9488" stroke-width="2"/>
  <text x="136" y="242" text-anchor="middle" font-family="system-ui, sans-serif" font-size="13" font-weight="700" fill="#115E59">External MCP Harnesses</text>
  <text x="136" y="264" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10.5" fill="#0F766E">agy, opencode, Claude, Cursor</text>
  <text x="136" y="286" text-anchor="middle" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#115E59">nkl mcp --attach-ui</text>
  <text x="136" y="304" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" fill="#334155">Auto-detects .nuklain/daemon.json</text>
  <text x="136" y="322" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" fill="#334155">Full read+control over live UI</text>
  <text x="136" y="348" text-anchor="middle" font-family="ui-monospace, monospace" font-size="9.5" fill="#0F766E">Resource: nuklain://ui/state</text>

  <!-- Column 2: Daemon + Context Firewall + Guards -->
  <rect x="304" y="32" width="330" height="334" rx="8" fill="#FFFFFF" stroke="#0F172A" stroke-width="2"/>
  <text x="469" y="58" text-anchor="middle" font-family="system-ui, sans-serif" font-size="13.5" font-weight="700" fill="#0F172A">nuklain-daemon &amp; Fred Context Firewall</text>
  <rect x="320" y="72" width="298" height="62" rx="6" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="332" y="92" font-family="system-ui, sans-serif" font-size="11" font-weight="700" fill="#0369A1">1. Compact Schemas &amp; Handle Registry</text>
  <text x="332" y="109" font-family="ui-monospace, monospace" font-size="9.5" fill="#334155">Tool schemas ~3k tok | ResultCompactor -&gt; no raw seq</text>
  <text x="332" y="124" font-family="ui-monospace, monospace" font-size="9.5" fill="#334155">Heavy payloads -&gt; .nuklain/blobs/&lt;sha256&gt;.json</text>

  <rect x="320" y="144" width="298" height="84" rx="6" fill="#FEF2F2" stroke="#FCA5A5"/>
  <text x="332" y="164" font-family="system-ui, sans-serif" font-size="11" font-weight="700" fill="#B91C1C">2. Deterministic Guard Layer (guards.py)</text>
  <text x="332" y="181" font-family="ui-monospace, monospace" font-size="9.5" fill="#7F1D1D">- NoRawDnaWriteGuard (block LLM seq &gt; 120 bp)</text>
  <text x="332" y="196" font-family="ui-monospace, monospace" font-size="9.5" fill="#7F1D1D">- ReasoningLoopGuard (break &lt;think&gt; loops)</text>
  <text x="332" y="211" font-family="ui-monospace, monospace" font-size="9.5" fill="#7F1D1D">- ContextWindowClamp &amp; RepeatErrorBreaker</text>

  <rect x="320" y="238" width="298" height="112" rx="6" fill="#ECFDF5" stroke="#6EE7B7"/>
  <text x="332" y="258" font-family="system-ui, sans-serif" font-size="11" font-weight="700" fill="#047857">3. In-Process Tool + Wizard Engine (&lt;1ms)</text>
  <text x="332" y="276" font-family="ui-monospace, monospace" font-size="9.5" fill="#065F46">NEW seq_inspect (overview, query_features, verify)</text>
  <text x="332" y="292" font-family="ui-monospace, monospace" font-size="9.5" fill="#065F46">ui_control (color_features, fetch_open, export)</text>
  <text x="332" y="308" font-family="ui-monospace, monospace" font-size="9.5" fill="#065F46">wizard_run (read_settings, pilot_one, batch)</text>
  <text x="332" y="324" font-family="ui-monospace, monospace" font-size="9.5" fill="#065F46">history / ChangeJournal (self-check + Undo)</text>
  <text x="332" y="340" font-family="ui-monospace, monospace" font-size="9.5" fill="#065F46">HTTP/SSE /api/mcp bridge for CLI agents</text>

  <!-- Column 3: Agent Markdown Backends -->
  <rect x="692" y="32" width="398" height="156" rx="8" fill="#FEF3C7" stroke="#D97706" stroke-width="2"/>
  <text x="891" y="56" text-anchor="middle" font-family="system-ui, sans-serif" font-size="12.5" font-weight="700" fill="#92400E">Driver A: openai_compat (configs/agents/fred-*.md)</text>
  <text x="708" y="80" font-family="system-ui, sans-serif" font-size="10.5" fill="#78350F">- Local vLLM / Ollama / LM Studio</text>
  <text x="708" y="99" font-family="system-ui, sans-serif" font-size="10.5" fill="#78350F">- Remote OpenAI / Gemini / OpenRouter via api_key_env</text>
  <text x="708" y="118" font-family="ui-monospace, monospace" font-size="10" fill="#92400E">  (OPENAI_API_KEY, GEMINI_API_KEY, etc. checked at runtime)</text>
  <text x="708" y="138" font-family="system-ui, sans-serif" font-size="10.5" fill="#78350F">- Talks directly to ToolRegistry in-process</text>
  <text x="708" y="158" font-family="ui-monospace, monospace" font-size="10" fill="#B45309">- Abort controller closes HTTP stream on Stop/Reset</text>

  <rect x="692" y="210" width="398" height="156" rx="8" fill="#F5F3FF" stroke="#7C3AED" stroke-width="2"/>
  <text x="891" y="234" text-anchor="middle" font-family="system-ui, sans-serif" font-size="12.5" font-weight="700" fill="#5B21B6">Driver B: cli_agent (configs/agents/*.md + bwrap)</text>
  <text x="708" y="256" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#4C1D95">agy-flash.md | agy-pro.md | opencode-local.md | opencode-scicore.md</text>
  <text x="708" y="276" font-family="system-ui, sans-serif" font-size="10.5" fill="#5B21B6">- Toggle sandbox: "bwrap" | "direct" in .md / UI settings</text>
  <text x="708" y="295" font-family="ui-monospace, monospace" font-size="9.5" fill="#4C1D95">- Injects live NUKLAIN_MCP_URL &amp; token into child env</text>
  <text x="708" y="314" font-family="ui-monospace, monospace" font-size="9.5" fill="#4C1D95">- Safe argv execution (zero shell injection) + cgroup caps</text>
  <text x="708" y="333" font-family="system-ui, sans-serif" font-size="10.5" fill="#5B21B6">- Extensible: drop custom *.md in .nuklain/agents/</text>

  <!-- Arrows -->
  <line x1="246" y1="106" x2="298" y2="106" stroke="#0F172A" stroke-width="2" marker-end="url(#agArr)" marker-start="url(#agArr)"/>
  <line x1="246" y1="292" x2="298" y2="292" stroke="#0D9488" stroke-width="2" marker-end="url(#agTeal)" marker-start="url(#agTeal)"/>
  <line x1="634" y1="110" x2="686" y2="110" stroke="#0F172A" stroke-width="2" marker-end="url(#agArr)" marker-start="url(#agArr)"/>
  <line x1="634" y1="288" x2="686" y2="288" stroke="#7C3AED" stroke-width="2" marker-end="url(#agArr)" marker-start="url(#agArr)"/>
</svg>
<figcaption><strong>Figure 3.</strong> Dual-Mode Agent Architecture: Built-in Fred runs in-process over a strict Zero-Sequence Context Firewall for `openai_compat` (local + `api_key_env` cloud models) OR delegates to declarative `.md`-defined CLI agents (`agy`, `opencode`) via direct CLI / `bwrap` sandboxes attached to the live UI MCP bridge.</figcaption>
</figure>

### 8.1 Declarative `configs/agents/*.md` Subagent & Provider System (`nuklain.agents`)
Drawing directly from your OpenCode / Antigravity `.md` pattern, every AI agent profile is defined in plain Markdown + YAML frontmatter under `configs/agents/`, `plugins/agents/`, or `.nuklain/agents/`:

- **Included Agent Definitions:**
  - `configs/agents/fred-local.md` & `configs/agents/fred-cloud.md`: `driver: openai_compat`, pointing to `configs/llm_profiles.toml` (`local_openai_compat`, `openai`, `gemini`, `openrouter`, custom endpoints) with any `api_key_env` variable name (e.g. `OPENAI_API_KEY`, `GEMINI_API_KEY`). UI displays a live `API Key: Ready (OPENAI_API_KEY)` / `Missing` badge without ever persisting secrets to disk.
  - `configs/agents/agy-flash.md` & `configs/agents/agy-pro.md`: `driver: cli_agent` executing either direct `agy` CLI (`sandbox = "direct"`) or NuklAIn's portable `scripts/agents/nkl-agy-bwrap` wrapper (`sandbox = "bwrap"`) with cgroup RAM/CPU caps, workspace-confined `--bind`, and ephemeral `nkl` MCP connection.
  - `configs/agents/opencode-local.md` & `configs/agents/opencode-scicore.md`: `driver: cli_agent` executing `opencode run ...` directly or via `scripts/agents/nkl-opencode-bwrap` with isolated `$HOME` tmpfs, `OPENCODE_CONFIG_CONTENT`, `api_key_env` pass-through (only for remote profiles), and automatic live UI MCP wiring.
- **Example Agent `.md` Schema:**

```yaml
---
name: opencode-scicore
title: OpenCode SciCORE (CLI / bwrap)
description: Delegates molecular cloning tasks to OpenCode CLI with live NuklAIn MCP control
driver: cli_agent
sandbox: bwrap            # "bwrap" | "direct" (toggleable in TOML / UI / CLI)
binary: opencode
bwrap_wrapper: scripts/agents/nkl-opencode-bwrap
agent_arg: opencode-scicore
api_key_env: LLM_PLATFORM_API_KEY
attach_mcp: true          # Passes ephemeral live daemon MCP URL + Bearer token
workspace_mode: subfolder # "active_workspace" | "subfolder"
timeout_s: 300
memory_max: 8G
cpu_quota: 400%
---

# Agent Instructions
Inspect constructs exclusively via NuklAIn MCP tools (`seq_inspect`, `wizard_run`, `ui_control`).
Never hand-write DNA sequences longer than linkers/primers; verify every product with `seq_inspect`.
```

- **Unified Surface Support:** Manage and invoke any `.md` agent identically from the **Fred Dock Dropdown**, **`nkl agent list|describe|check|run <name> "<prompt>"`**, **`nkl fred --agent <name>`**, and REST `/api/agents`. Note: subprocess invocation uses Python `asyncio.create_subprocess_exec` with argument lists (zero `shell=True`) and process-group `SIGKILL` on Stop/Reset.

### 8.2 Native Fred vs. External MCP Design Choice
- **Built-in `openai_compat` Fred stays in-process:** Directly querying `ToolRegistry` + daemon `open_records` eliminates JSON/HTTP round-trips on multi-megabase genomes, guarantees `< 1 ms` UI command streaming, and preserves single-object `HistoryNode` + `ChangeJournal` rollback.
- **Live MCP UI Bridge (`nkl mcp --attach-ui`) for External & CLI Harnesses:** When `nkl ui` starts, it writes `.nuklain/daemon.json` (`url`, PID, workspace root — token kept per-session/env or local-loopback auth). Running `nkl mcp --attach-ui` (or auto-attach when `--workspace` matches an active UI daemon) proxies every MCP tool call (`ui_control`, `seq_inspect`, `wizard_run`, `pcr`, `digest`, `gibson`, `annotate`, etc.) and live resources (`nuklain://ui/state`, `nuklain://ui/settings`, `nuklain://wizards*`, `nuklain://docs/*`) **directly into the active browser/desktop window**!

### 8.3 New Agentic Tools, Guards & Context Firewall (`<= 15k` Tokens Guaranteed)

1. **New 5-File Tool `seq_inspect` (`nkl seq-inspect`):**
   - `overview`: length, topology, `sha256`, GC%, feature counts by type, primer count, unique enzymes, 3D chain links (`< 250` tokens, works cleanly on 5 Mb chromosomes!).
   - `query_features`: search/filter features/ORFs by label, type, strand, min/max length, or interval with cursor pagination (`offset`, `limit=25`).
   - `inspect_window`: returns DNA + CDS translation + enzymes strictly for a bounded `<= 300 bp` slice (e.g., cloning junctions).
   - `verify_construct`: checks intact start/stop codons, frame continuity across assembly seams, unexpected stop codons, and forbidden cut sites.
   - `diff_history`: compares active construct vs any ancestor `op` or parent construct so Fred verifies its own work deterministically.
2. **Upgraded `ui_control`, `connectors`, `wizard_run` & `render_figure`:**
   - Fred can search/download from NCBI/UniProt/PDB/AlphaFold and open directly as a UI tab (`fetch_and_open`), auto-annotate constructs (`annotate`), **color features/genes on the map** (`color_features`), hide/show any UI panel (`set_panel_visibility`), **read wizard TOML schemas & run 1-gene pilots + batch campaigns** (`wizard_run`), and export vector figures (`SVG`/`PDF`/`PNG`) + cloning protocols on request.
3. **Six Built-In Harness Guards (`packages/core/src/nuklain/agent/guards.py`):**
   - `SchemaCompactor`: Replaces heavy nested `SequenceRecord` JSON schemas with handle references (`42k -> ~3k` turn-0 tokens).
   - `ResultCompactor`: Summarizes tool outputs for LLM messages (`seq` omitted, `replay_spec` stripped, tables capped at 25 rows with overflow pointer to `.nuklain/blobs/<sha256>.json`); blocks `workspace_ops.read_file` on sequence files and directs Fred to `seq_inspect`.
   - `NoRawDnaWriteGuard`: Rejects LLM-generated `sequence` arguments `> 120 bp`, requiring deterministic slice/PCR/digest/assembly tool composition so LLMs never hallucinate ORFs or plasmids base-by-base.
   - `ReasoningLoopGuard`: Tracks streamed `<think>` character budgets, stalls, and repeated 24-char n-grams (`> 4` repeats -> clean abort + synthesis recovery).
   - `RepeatErrorBreaker`: Stops infinite identical tool validation loops after 2 consecutive identical errors and injects a concrete valid parameter example from `ActionSpec`.
   - `PreemptiveCancel`: Dual-task `/ws/fred` reader + `POST /api/fred/stop` aborts `AsyncOpenAI` streaming and terminates `cli_agent` process groups in `< 50 ms`.
4. **Rich Self-Documenting Tool & Skill Contracts (`nkl plugin check --self-test`):**
   - Upgrade `configs/prompts/fred_system.md` with an explicit task-to-tool routing matrix, handle conventions, and verification workflow.
   - Require every tool & wizard `README.md` / `manifest.toml` to include concise examples and parameter ranges; add `nkl plugin check --self-test` and `nkl wizard check --self-test` so coding agents, external harnesses, and CI can test every tool independently in isolation.

---

## 9. Multi-Phase Execution Roadmap & Test Matrix (Ready for Swarm Dispatch)

| Phase | Owner Pods | Deliverables | Exit Verification Gates |
| :--- | :--- | :--- | :--- |
| **5.0** | `docs-hygiene` | Ignore `Agents_Scripts/`; create `docs/incidents_and_fixes.md`, `docs/agentic_mcp_guide.md`, `docs/waves/wave_5.md`; wire `.nuklain/crashes.jsonl` + `ExecutionRecorder` blob offloading; update cross-links across `wave_0`..`wave_4_ui` & `progress.md`. | `md_to_html.py --check`, `check_attribution_and_docs.py`, verify single `.jsonl` log line never exceeds `64 KB` even on 5 Mb construct runs. |
| **5.1** | `agent-harness` + `mcp-bridge` | Dual-task `/ws/fred` + `POST /api/fred/stop` & `/reset`; `guards.py` (compactor, `NoRawDnaWriteGuard`, `ReasoningLoopGuard`, `max_tokens` clamp, fenced JSON); `seq_inspect` 5-file tool; `nuklain.agents` `.md` loader + `nkl-*-bwrap` scripts + `nkl agent`; `nkl mcp --attach-ui`; upgraded `configs/prompts/fred_system.md`. | Unit tests proving: turn-0 tool schema `< 4,000` tokens; 5 Mb plasmid prompt stays `< 15,000` tokens; `stop` cancels simulated infinite `<think>` loop in `< 200 ms`; `100 KB` unbalanced backtick fuzz `< 15 ms`; `NoRawDnaWriteGuard` blocks >120 bp inline DNA; `nkl mcp --attach-ui` updates open UI mock state. |
| **5.2** | `wizard-scale` | Upgrade `WizardEngine` with `pilot_one` + `batch_scale` + declarative `[cds_modifiers]`; build `genome_orf_library`, `colony_pcr_diagnostic_digest`, `allelic_exchange_knockout`, `codon_optimization_synthesis`; extend `wizard_run` & `nkl wizard`. | Independent pytest per wizard + stress test cloning **1,000 synthetic bacterial ORFs** into an expression vector in **pilot-1 -> batch-scale**, verifying multi-plate partitioning, frame checks, and single-tx `ChangeJournal` revert. |
| **5.3** | `ui-shell-toml` | 36 px Top Bar + Open Construct Switcher dropdown; 44 px Left Tool Icon Rail + collapsible flyouts; 32 px Bottom View Switcher (`Shift+Click` split); 100% hideable Fred dock (`0 px`) & all panels; universal scrollbars & viewport-clamping resizers; `[notifications]` auto-expiry toasts; move 100% visuals + `show_complement_strand = false` into `configs/ui_*.toml`. | Offline TS typecheck & build + unit tests for toast auto-dismissal timers, bottom-tab/split switching, construct switcher, complement strand hidden by default, and TOML setting hot-reload. |
| **5.4** | `ui-interactive-lineage` | Full enzyme label + tick hit-testing across Circular/Linear/Sequence; 2-Click Digest bar; 8 context-sensitive right-click menus (incl. color-feature & gel-band extraction); Subway Pedigree Graph + Color-by-Ancestor ring mode + Visual Diff + On-Demand Protocol / Methods exporter (`nkl history protocol`). | TS geometry & hit-test tests for rotated outer enzyme labels; context-menu action tests across all 8 contexts; deterministic protocol text & pedigree layout checks. |
| **5.5** | `visual-qa-e2e` | `packages/ui/src/diagnostics/ui_inspector.ts`, `scripts/ui_visual_cycle.py` (`nkl ui audit`), `--self-test` tool probes, `B11`–`B15` E2E tests (genome cloning + MCP UI attach + Stop/Reset + `agy`/`opencode` mock/bwrap tests), live `Qwen3.6` + `agy`/`opencode` verification, final Wave 5 HTML docs. | `nkl ui audit` passes at `1024x768`, `1280x720`, `1920x1080` (verifying canvas pixel change on TOML palette swap & zero clipping); full `pytest -q`, `pnpm --dir packages/ui test`, `mypy --strict`, `ruff`, `nkl plugin check --self-test`, `nkl wizard check`, `nkl agent check`. |

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
