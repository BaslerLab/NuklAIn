# NuklAIn — UI Overhaul, Extensible Wizards & Autonomous Fred Implementation Plan (Wave 4)

> [!NOTE]
> **Scope & Status:** This specification defines **Wave 4** of **NuklAIn** (`nuklain` / CLI `nkl` / AI copilot **Fred**): resolving all live UI, MCP, and Fred usability failures found during empirical testing; moving **all UI and wizard settings to plain-text TOML files**; implementing **8 dedicated extensible cloning & screening wizards**; granting **Fred full UI, wizard, CLI, and `bwrap`-isolated workspace control** backed by atomic **`ChangeJournal`** time-machine rollback; and specifying complete per-feature, per-wizard, and end-to-end biologist workflow test suites.

---

## 1. Empirical Audit Summary (Live UI, MCP & `Qwen3.6` Fred Testing)

Before designing Wave 4, all three live surfaces were exercised against `main`:

1. **Live MCP Server (`nkl mcp` over `stdio`):**
   - Exposes 20 tools and 17 `nuklain://docs/*` resources with sub-10 ms execution on deterministic sequence inputs.
   - **Gap:** Zero `ui_*` inspection/navigation tools, zero `wizard_*` discovery/execution tools, zero `nuklain://wizards/*` resources, and zero plain-text UI config mutation tools.
2. **Live Chat with Fred (`local_openai_compat` -> `Qwen/Qwen3.6-35B-A3B-FP8` at `127.0.0.1:8000/v1`):**
   - `Qwen3.6` follows tool documentation rules cleanly (`read_tool_docs` -> `digest`), produces accurate fragment sizes, and emits clean Markdown tables.
   - **5 Concrete Bugs Fixed in Wave 4:**
     1. *In-Memory Construct Blindness:* Passing an open construct ID (`nkl_syn_workbench`) to `digest` or `convert` causes `FileNotFoundError` / `ValueError: Cannot infer sequence format from path extension` because tools expect disk paths or full inline `SequenceRecord` payloads.
     2. *Silent Empty Reply at Step Limit:* When `max_steps` is reached after a tool call/error, `FredAgent` exits with empty `final_text` instead of requesting one tool-free synthesis response.
     3. *Regex Guard Blocking Benign Questions:* `DESTRUCTIVE_PROMPT_RE` blocks prompts containing `"digest"` or `"cut"` before planning, rather than tracking actual mutations reversibly via `ChangeJournal`.
     4. *Reasoning & Markdown Soup:* `reasoning_content` / `<think>` tokens are concatenated straight into assistant prose; `fred_dock.ts` HTML-escapes Markdown tables instead of rendering them and groups all chat bubbles above all tool cards instead of chronological turn order.
     5. *No UI/Wizard/Workspace Control:* Fred cannot open/focus/close tabs or panes, highlight spans/primers/3D codons, modify plain-text UI settings, launch wizards, or write safely inside a sandboxed workspace.
3. **Live Browser UI (`nkl ui`):**
   - **File Opening & Sticky Save Bug:** No `<input type="file">`, no drag-and-drop, and no Accession/New Sequence dialog; `Open File` only opens a dropdown of server fixtures; `savePathInput` stays stuck on a previously loaded fixture path when switching constructs, risking accidental overwrites.
   - **Viewport Clipping & Unresizable Panes:** Hardcoded `360px` Fred dock with no drag-resizer gutter and missing `min-width: 0` flex rules cause horizontal clipping on viewports below ~1500 px.
   - **No Way to Hide 3D Viewer Directly:** `3D Structure (Mol*)` opens by default on 38% of screen width even for constructs without 3D data and lacks an `×` close button on its header/tab.
   - **Invisible/Unclickable Primers:** `circular_map.ts` hardcodes `rotationDeg = 0` when drawing primers, renders 3 px ticks without directional arrowheads or labels, and omits primer hit-testing; `sequence_editor.ts` computes `primer_spans` and never renders them; clicking primers in maps or the Primers table cannot initiate PCR.
   - **Missing Menus & Help:** No top menu bar, no `Ctrl+K` command palette, no right-click context menus, and no integrated offline documentation/tour viewer.
   - **Hardcoded Settings:** Feature/primer palettes, typography, track visibility, and pane defaults live in `.ts`/`.css` rather than plain-text TOML files.

---

## 2. Recommended Visual Architecture & Competitor UX Synthesis

Drawing directly on proven patterns from **SnapGene**, **Benchling**, **Geneious Prime**, **ApE**, and **OpenCloning**:

<figure class="visual-diagram">
<svg viewBox="0 0 1120 680" width="1120" height="680" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Recommended NuklAIn Wave 4 Workbench Layout Mockup">
  <defs>
    <linearGradient id="bgHdr" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0%" stop-color="#0F172A"/>
      <stop offset="100%" stop-color="#1E293B"/>
    </linearGradient>
    <marker id="arrowBlue" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1 L 8 5 L 0 9 z" fill="#2563EB"/>
    </marker>
    <marker id="arrowPurple" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 2 L 8 5 L 0 8 z" fill="#7C3AED"/>
    </marker>
  </defs>
  <!-- Outer App Frame -->
  <rect x="8" y="8" width="1104" height="664" rx="10" fill="#F8FAFC" stroke="#94A3B8" stroke-width="2"/>
  <!-- Top Menu Bar -->
  <rect x="8" y="8" width="1104" height="36" rx="10" fill="url(#bgHdr)"/>
  <rect x="8" y="28" width="1104" height="16" fill="url(#bgHdr)"/>
  <text x="24" y="31" font-family="system-ui, sans-serif" font-size="14" font-weight="700" fill="#38BDF8">NuklAIn</text>
  <text x="102" y="30" font-family="system-ui, sans-serif" font-size="12" fill="#E2E8F0">File   Edit   View   Enzymes   Features   Primers   Cloning   Wizards   Tools   Window   Help</text>
  <rect x="760" y="14" width="210" height="24" rx="5" fill="#334155" stroke="#475569"/>
  <text x="772" y="30" font-family="ui-monospace, monospace" font-size="11" fill="#CBD5E1">Ctrl+K Command Palette...</text>
  <rect x="984" y="14" width="116" height="24" rx="5" fill="#0284C7"/>
  <text x="996" y="30" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#FFFFFF">Journal Undo (3)</text>

  <!-- Secondary Quick Action Toolbar -->
  <rect x="8" y="44" width="1104" height="36" fill="#FFFFFF" stroke="#E2E8F0"/>
  <rect x="20" y="51" width="76" height="22" rx="4" fill="#EFF6FF" stroke="#93C5FD"/>
  <text x="32" y="66" font-family="system-ui, sans-serif" font-size="11" fill="#1D4ED8">Open / Drop</text>
  <rect x="104" y="51" width="76" height="22" rx="4" fill="#F1F5F9" stroke="#CBD5E1"/>
  <text x="115" y="66" font-family="system-ui, sans-serif" font-size="11" fill="#334155">New / Import</text>
  <rect x="188" y="51" width="68" height="22" rx="4" fill="#F1F5F9" stroke="#CBD5E1"/>
  <text x="201" y="66" font-family="system-ui, sans-serif" font-size="11" fill="#334155">Save As...</text>
  <rect x="266" y="51" width="108" height="22" rx="4" fill="#ECFDF5" stroke="#6EE7B7"/>
  <text x="277" y="66" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#047857">Preset: Map+Seq</text>
  <rect x="384" y="51" width="88" height="22" rx="4" fill="#F5F3FF" stroke="#C4B5FD"/>
  <text x="394" y="66" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#6D28D9">Wizards (8)</text>
  <rect x="482" y="51" width="86" height="22" rx="4" fill="#F1F5F9" stroke="#CBD5E1"/>
  <text x="492" y="66" font-family="system-ui, sans-serif" font-size="11" fill="#334155">3D View (Off)</text>
  <text x="610" y="66" font-family="ui-monospace, monospace" font-size="11" fill="#475569">Active: nkl_syn_workbench (5,400 bp circular) | Sel: 576..1344 | UI: ui_settings.toml</text>

  <!-- Left Explorer Sidebar -->
  <rect x="8" y="80" width="186" height="568" fill="#FFFFFF" stroke="#CBD5E1"/>
  <rect x="8" y="80" width="186" height="26" fill="#F1F5F9" stroke="#CBD5E1"/>
  <text x="18" y="97" font-family="system-ui, sans-serif" font-size="11" font-weight="700" fill="#334155">WORKSPACE &amp; TABS</text>
  <text x="176" y="97" font-family="system-ui, sans-serif" font-size="12" fill="#64748B">&lt;</text>
  <text x="18" y="124" font-family="ui-monospace, monospace" font-size="11" font-weight="700" fill="#0F172A">v Open Constructs</text>
  <rect x="16" y="132" width="170" height="22" rx="4" fill="#DBEAFE"/>
  <text x="24" y="147" font-family="ui-monospace, monospace" font-size="11" font-weight="600" fill="#1E40AF">* nkl_syn_workbench</text>
  <text x="24" y="169" font-family="ui-monospace, monospace" font-size="11" fill="#475569">  amplicon_768bp [new]</text>
  <text x="18" y="198" font-family="ui-monospace, monospace" font-size="11" font-weight="700" fill="#0F172A">v Config Files (TOML)</text>
  <text x="24" y="218" font-family="ui-monospace, monospace" font-size="11" fill="#0369A1">  ui_settings.toml</text>
  <text x="24" y="236" font-family="ui-monospace, monospace" font-size="11" fill="#0369A1">  ui_palettes.toml</text>
  <text x="24" y="254" font-family="ui-monospace, monospace" font-size="11" fill="#0369A1">  ui_keybindings.toml</text>
  <text x="18" y="284" font-family="ui-monospace, monospace" font-size="11" font-weight="700" fill="#0F172A">v Dedicated Wizards</text>
  <text x="24" y="304" font-family="system-ui, sans-serif" font-size="11" fill="#475569">  1. PCR &amp; Primers</text>
  <text x="24" y="322" font-family="system-ui, sans-serif" font-size="11" fill="#475569">  2. Digest &amp; Ligation</text>
  <text x="24" y="340" font-family="system-ui, sans-serif" font-size="11" fill="#475569">  3. Gibson / HiFi</text>
  <text x="24" y="358" font-family="system-ui, sans-serif" font-size="11" fill="#475569">  4. Golden Gate / MoClo</text>
  <text x="24" y="376" font-family="system-ui, sans-serif" font-size="11" fill="#475569">  5. Mutagenesis + 3D</text>
  <text x="24" y="394" font-family="system-ui, sans-serif" font-size="11" fill="#475569">  6. CRISPR &amp; HDR</text>
  <text x="24" y="412" font-family="system-ui, sans-serif" font-size="11" fill="#475569">  7. Seq Verification</text>
  <text x="24" y="430" font-family="system-ui, sans-serif" font-size="11" fill="#475569">  8. 96/384 Plate Campaign</text>

  <!-- Resizer Handle Left -->
  <rect x="194" y="80" width="6" height="568" fill="#E2E8F0"/>
  <line x1="197" y1="340" x2="197" y2="380" stroke="#64748B" stroke-width="2" stroke-linecap="round"/>

  <!-- SnapGene-Style Vertical Layer Strip -->
  <rect x="200" y="80" width="38" height="568" fill="#F1F5F9" stroke="#CBD5E1"/>
  <rect x="205" y="92" width="28" height="26" rx="4" fill="#DBEAFE" stroke="#3B82F6"/>
  <text x="219" y="109" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" font-weight="700" fill="#1D4ED8">Enz</text>
  <rect x="205" y="124" width="28" height="26" rx="4" fill="#DCFCE7" stroke="#16A34A"/>
  <text x="219" y="141" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" font-weight="700" fill="#15803D">Fea</text>
  <rect x="205" y="156" width="28" height="26" rx="4" fill="#F3E8FF" stroke="#9333EA"/>
  <text x="219" y="173" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" font-weight="700" fill="#7E22CE">Pri</text>
  <rect x="205" y="188" width="28" height="26" rx="4" fill="#FFFFFF" stroke="#CBD5E1"/>
  <text x="219" y="205" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" fill="#475569">ORF</text>
  <rect x="205" y="220" width="28" height="26" rx="4" fill="#FEF3C7" stroke="#D97706"/>
  <text x="219" y="237" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" font-weight="700" fill="#B45309">CDS</text>
  <rect x="205" y="252" width="28" height="26" rx="4" fill="#FFFFFF" stroke="#CBD5E1"/>
  <text x="219" y="269" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" fill="#475569">3D</text>

  <!-- Center Primary + Secondary Split Area -->
  <!-- Document Tab Bar -->
  <rect x="238" y="80" width="540" height="28" fill="#E2E8F0" stroke="#CBD5E1"/>
  <rect x="242" y="84" width="142" height="24" rx="4" fill="#FFFFFF"/>
  <text x="252" y="100" font-family="ui-monospace, monospace" font-size="11" font-weight="700" fill="#0F172A">nkl_syn_workbench x</text>
  <rect x="388" y="84" width="122" height="24" rx="4" fill="#F1F5F9"/>
  <text x="398" y="100" font-family="ui-monospace, monospace" font-size="11" fill="#475569">amplicon_768bp x</text>

  <!-- Primary Pane Header Tabs (Closable!) -->
  <rect x="238" y="108" width="540" height="28" fill="#F8FAFC" stroke="#CBD5E1"/>
  <rect x="244" y="112" width="102" height="22" rx="4" fill="#0EA5E9"/>
  <text x="254" y="127" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#FFFFFF">Circular Map x</text>
  <text x="358" y="127" font-family="system-ui, sans-serif" font-size="11" fill="#475569">Linear Map   Gel   Primers   History   [+ Pane]</text>

  <!-- Circular Map Canvas Preview -->
  <rect x="238" y="136" width="540" height="270" fill="#FFFFFF" stroke="#CBD5E1"/>
  <circle cx="485" cy="272" r="92" fill="none" stroke="#334155" stroke-width="5"/>
  <!-- Feature arc -->
  <path d="M 552 208 A 92 92 0 0 1 564 318" fill="none" stroke="#2563EB" stroke-width="11"/>
  <text x="600" y="255" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#1D4ED8">syn_orf_reporter</text>
  <!-- Promoters -->
  <path d="M 485 180 A 92 92 0 0 1 535 196" fill="none" stroke="#059669" stroke-width="10"/>
  <!-- Clickable Primer Arrows with 5' Tails -->
  <path d="M 526 178 L 548 190 L 543 175" fill="none" stroke="#7C3AED" stroke-width="3" marker-end="url(#arrowPurple)"/>
  <text x="530" y="168" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#6D28D9">syn_fwd_1 (61.4 C)</text>
  <path d="M 578 336 L 560 354" fill="none" stroke="#7C3AED" stroke-width="3" marker-end="url(#arrowPurple)"/>
  <text x="582" y="346" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#6D28D9">syn_rev_1 (62.1 C)</text>
  <!-- Amplicon Highlight + Floating 2-Click PCR Bar -->
  <path d="M 538 196 A 104 104 0 0 1 572 342" fill="none" stroke="#A855F7" stroke-width="4" stroke-dasharray="5,3"/>
  <rect x="252" y="366" width="512" height="32" rx="6" fill="#F5F3FF" stroke="#8B5CF6" stroke-width="1.5"/>
  <text x="264" y="386" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#4C1D95">PCR Ready: syn_fwd_1 + syn_rev_1 -&gt; 768 bp (Ta 62 C, Q5 25 s)</text>
  <rect x="618" y="372" width="136" height="20" rx="4" fill="#7C3AED"/>
  <text x="686" y="386" text-anchor="middle" font-family="system-ui, sans-serif" font-size="11" font-weight="700" fill="#FFFFFF">Simulate PCR -&gt; Tab</text>

  <!-- Center Split Resizer (Horizontal) -->
  <rect x="238" y="406" width="540" height="6" fill="#E2E8F0"/>
  <line x1="485" y1="409" x2="530" y2="409" stroke="#64748B" stroke-width="2" stroke-linecap="round"/>

  <!-- Secondary Split Pane (Sequence & CDS Translation + Closable Header) -->
  <rect x="238" y="412" width="540" height="28" fill="#F8FAFC" stroke="#CBD5E1"/>
  <rect x="244" y="416" width="166" height="22" rx="4" fill="#0EA5E9"/>
  <text x="254" y="431" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#FFFFFF">Sequence &amp; CDS Trans x</text>
  <text x="424" y="431" font-family="system-ui, sans-serif" font-size="11" fill="#475569">Enzymes   3D Mol* (hidden)   [Swap]  [Close x]</text>
  <rect x="238" y="440" width="540" height="208" fill="#FFFFFF" stroke="#CBD5E1"/>
  <!-- Enzyme cleavage + Primer arrow + Base-aligned DNA/CDS -->
  <text x="252" y="464" font-family="ui-monospace, monospace" font-size="11" fill="#DC2626">EcoRI (G|AATTC) @ 561</text>
  <text x="420" y="464" font-family="ui-monospace, monospace" font-size="11" font-weight="700" fill="#7C3AED">-----&gt; syn_fwd_1 (5'-ACAAATTCG...-3')</text>
  <text x="252" y="488" font-family="ui-monospace, monospace" font-size="12" fill="#0F172A">561 GAATTCGCCACCATGGCTAGCAAAGGTGAACTGTTCACTGGTGTG  605</text>
  <text x="252" y="505" font-family="ui-monospace, monospace" font-size="12" fill="#64748B">    CTTAAGCGGTGGTACCGATCGTTTCCACTTGACAAGTGACCACAC</text>
  <rect x="338" y="514" width="380" height="18" rx="3" fill="#DBEAFE"/>
  <text x="342" y="527" font-family="ui-monospace, monospace" font-size="11" font-weight="700" fill="#1E40AF">CDS: syn_orf_reporter   M  A  S  K  G  E  L  F  T  G  V</text>
  <text x="252" y="556" font-family="system-ui, sans-serif" font-size="11" fill="#475569">Right-click any base/primer/feature -&gt; PCR / SDM Mutagenesis / CRISPR / Annotate / Ask Fred</text>

  <!-- Resizable Fred Splitter -->
  <rect x="778" y="80" width="8" height="568" fill="#CBD5E1"/>
  <line x1="782" y1="335" x2="782" y2="395" stroke="#334155" stroke-width="2.5" stroke-linecap="round"/>

  <!-- Right Dock: Fred Copilot (Resizable) -->
  <rect x="786" y="80" width="326" height="568" fill="#FFFFFF" stroke="#CBD5E1"/>
  <rect x="786" y="80" width="326" height="32" fill="#F1F5F9" stroke="#CBD5E1"/>
  <text x="798" y="100" font-family="system-ui, sans-serif" font-size="12" font-weight="700" fill="#0F172A">Fred Copilot</text>
  <rect x="880" y="87" width="44" height="18" rx="9" fill="#DCFCE7"/>
  <text x="902" y="100" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" font-weight="700" fill="#15803D">open</text>
  <text x="942" y="100" font-family="system-ui, sans-serif" font-size="10" fill="#475569">[Wide] [Bottom] [x]</text>

  <!-- Autonomous Mode + Journal Strip -->
  <rect x="786" y="112" width="326" height="28" fill="#EFF6FF" stroke="#BFDBFE"/>
  <text x="796" y="130" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#1E40AF">Autonomy: Tracked (Journal)  |  [Undo Last Turn]</text>

  <!-- Chronological Chat Cards -->
  <rect x="796" y="150" width="306" height="44" rx="6" fill="#F1F5F9" stroke="#CBD5E1"/>
  <text x="804" y="167" font-family="system-ui, sans-serif" font-size="10" font-weight="700" fill="#475569">USER</text>
  <text x="804" y="183" font-family="system-ui, sans-serif" font-size="11" fill="#0F172A">Digest active construct &amp; open Golden Gate wizard</text>

  <rect x="796" y="202" width="306" height="24" rx="5" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="804" y="218" font-family="system-ui, sans-serif" font-size="10" fill="#64748B">&gt; Reasoning (Qwen3.6, 1.4s) [collapsed]</text>

  <rect x="796" y="232" width="306" height="26" rx="5" fill="#ECFDF5" stroke="#6EE7B7"/>
  <text x="804" y="249" font-family="ui-monospace, monospace" font-size="10" fill="#065F46">[OK] digest(construct="active") -&gt; 1 site (561 bp)</text>

  <rect x="796" y="264" width="306" height="26" rx="5" fill="#EFF6FF" stroke="#93C5FD"/>
  <text x="804" y="281" font-family="ui-monospace, monospace" font-size="10" fill="#1E40AF">[UI] wizard_run(golden_gate_moclo) [tx_004]</text>

  <rect x="796" y="298" width="306" height="122" rx="6" fill="#FFFFFF" stroke="#94A3B8"/>
  <text x="806" y="316" font-family="system-ui, sans-serif" font-size="10" font-weight="700" fill="#0284C7">FRED (Markdown Rendered)</text>
  <text x="806" y="335" font-family="system-ui, sans-serif" font-size="11" fill="#0F172A">EcoRI linearizes nkl_syn_workbench at bp 561</text>
  <text x="806" y="352" font-family="system-ui, sans-serif" font-size="11" fill="#0F172A">(5,400 bp single band). I pre-filled Golden Gate.</text>
  <rect x="806" y="366" width="128" height="20" rx="10" fill="#DBEAFE"/>
  <text x="870" y="380" text-anchor="middle" font-family="ui-monospace, monospace" font-size="10" font-weight="600" fill="#1E40AF">Jump: EcoRI @ 561</text>
  <text x="806" y="408" font-family="system-ui, sans-serif" font-size="10" fill="#64748B">Journal tx_004 recorded (1-click Undo ready)</text>

  <!-- Prompt Box -->
  <rect x="796" y="566" width="306" height="72" rx="6" fill="#F8FAFC" stroke="#94A3B8"/>
  <text x="806" y="586" font-family="system-ui, sans-serif" font-size="11" fill="#64748B">Ask Fred to design primers, run wizards, or edit UI...</text>
  <rect x="1038" y="610" width="56" height="22" rx="4" fill="#0284C7"/>
  <text x="1066" y="625" text-anchor="middle" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#FFFFFF">Send</text>

  <!-- Footer -->
  <rect x="8" y="648" width="1104" height="24" rx="6" fill="#F1F5F9" stroke="#CBD5E1"/>
  <text x="20" y="664" font-family="system-ui, sans-serif" font-size="10" fill="#475569">Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)</text>
  <text x="930" y="664" font-family="ui-monospace, monospace" font-size="10" fill="#059669">Daemon v0.1.0 | bwrap OK</text>
</svg>
<figcaption><strong>Figure 1.</strong> Recommended NuklAIn Wave 4 workbench layout: desktop Menu Bar + <code>Ctrl+K</code> palette, collapsible Explorer &amp; multi-construct tabs, SnapGene-style layer strip, synchronized Map + Base-Aligned CDS Sequence view (with auto-hidden/closable 3D Mol* pane), and drag-resizable Fred Copilot with collapsible reasoning and 1-click Journal Undo.</figcaption>
</figure>

---

## 3. All 10 Human Biologist Workflows (Implementation & Testing Blueprint)

| ID | Workflow Title | Human Steps in NuklAIn UI | Verification Criteria |
| :--- | :--- | :--- | :--- |
| **B1** | **Open, Import & Organize Constructs** | Drag-and-drop binary `.dna`/`.nkl.gz` or text `.gb`/`.fa`/`.embl`/`.nkl` onto window, use `File -> Open...`, paste new sequence (`File -> New Sequence...`), or `Import Accession`. | Binary base64 decode works; sticky Save path bug eliminated; each construct keeps its own path. |
| **B2** | **Plasmid Inspection & Figure Export** | Toggle `[Unique Cutters]` + `[CDS Only]` translation, rotate origin (`Set Origin`), switch light/dark theme via `ui_settings.toml`, export publication `SVG`/`PNG`/`PDF`. | Map & Sequence scroll-sync on click; figure export renders collision-free vector output matching TOML palette. |
| **B3** | **Primer Design & 2-Click PCR** | Select CDS span -> right-click `Design Primers...` -> forward `⇀` & reverse `↽` arrows appear on Map & Sequence -> click both primers -> inspect amplicon & $T_m$ -> click **`Simulate PCR -> New Tab`**. | Primer angles stay accurate across rotation; click hit-test works on all maps; PCR opens linear child construct tab. |
| **B4** | **Digest & Multi-Lane Virtual Gel** | Pick `EcoRI` + `BamHI` -> view fragments -> open **Virtual Gel** and compare 2–4 candidate constructs side-by-side; click any gel band to highlight that fragment on the map. | Helling/Southern band mobility accurate; methylation blocks flagged; band-click highlights interval `[start, end)`. |
| **B5** | **Cut-Ligation, Gibson & Golden Gate** | Launch single-construct Cloning Wizards from `Cloning` or `Wizards`; inspect sticky-end / homology / 4-bp overhang pairing & reading frame continuity -> generate circular child plasmid. | Frame-shift / internal Type IIS site warnings fire reliably; assembled child carries full ancestor DAG history. |
| **B6** | **1D <-> 3D Structure-Guided Mutagenesis** | Open structure-linked construct (3D Mol* auto-opens only when 3D coords exist) -> click residue `A:82` -> right-click `Mutate Codon (SDM)...` -> select `V82A` + silent screening cut site -> generate mutant & primers. | Clicking 3D residue highlights exact 3-bp DNA codon; mutagenic primer carries target mismatch + silent enzyme site. |
| **B7** | **CRISPR Guide & HDR Donor Design** | Select exon span -> open `CRISPR & HDR` wizard -> rank `SpCas9`/`Cas12a` guides -> emit `BbsI` cloning oligos & silent-PAM HDR ssODN template. | PAM/guide overlay renders on Sequence Editor; silent PAM mutation eliminates re-cutting while preserving AA sequence. |
| **B8** | **Large-Scale 96/384-Well Cloning Campaigns** | Open `Golden Gate Library`, `Mutagenesis Scan`, or `Plate Campaign` wizard -> load CSV/multi-FASTA -> auto-domesticate -> dry-run QC -> execute `.nklplan.toml` parallel campaign -> inspect 96/384-well heatmap & export oligo plate CSV. | 100% deterministic outputs (`seed=0`); well click loads that clone on Map; IDT/Twist oligo CSV matches 96/384 coordinates. |
| **B9** | **Verify Sequencing & History Time-Travel** | Compare clone sequencing against designed reference in `Sequence Verification` wizard; open **History DAG**, diff any two operations, and checkout an ancestor state in `< 1 ms`. | Base-level + feature-level diff table accurate; DAG checkout restores exact SHA-256 ancestor state. |
| **B10** | **Fred Autonomous UI, Wizard & Workspace Co-Pilot** | Ask Fred in UI or `nkl fred "..."` CLI to inspect/digest the active construct, restyle colors/fonts in `ui_settings.toml`, open/run a wizard, write files into a `bwrap`-isolated workspace, and undo everything via `ChangeJournal`. | Zero `FileNotFoundError` on in-memory constructs; Markdown tables + UI action pills render cleanly; 1-click Journal Undo restores pre-turn files, settings & constructs. |

---

## 4. Plain-Text Configuration Architecture (`configs/*.toml` & Hot-Reload)

<figure class="visual-diagram">
<svg viewBox="0 0 1040 340" width="1040" height="340" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Plain-Text UI and Wizard Configuration Architecture">
  <defs>
    <marker id="arr" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto">
      <path d="M 0 1 L 8 5 L 0 9 z" fill="#0284C7"/>
    </marker>
  </defs>
  <rect x="8" y="8" width="1024" height="324" rx="10" fill="#F8FAFC" stroke="#CBD5E1"/>
  <!-- Column 1: TOML Files -->
  <rect x="28" y="30" width="270" height="280" rx="8" fill="#FFFFFF" stroke="#94A3B8"/>
  <text x="44" y="54" font-family="system-ui, sans-serif" font-size="13" font-weight="700" fill="#0F172A">1. Plain-Text Config Sources</text>
  <rect x="44" y="68" width="238" height="44" rx="5" fill="#EFF6FF" stroke="#93C5FD"/>
  <text x="54" y="87" font-family="ui-monospace, monospace" font-size="11" font-weight="700" fill="#1E40AF">configs/ui_settings.toml</text>
  <text x="54" y="103" font-family="system-ui, sans-serif" font-size="10" fill="#334155">window, layout, tracks, gel, fred_ui</text>
  <rect x="44" y="120" width="238" height="44" rx="5" fill="#F5F3FF" stroke="#C4B5FD"/>
  <text x="54" y="139" font-family="ui-monospace, monospace" font-size="11" font-weight="700" fill="#6D28D9">configs/ui_palettes.toml</text>
  <text x="54" y="155" font-family="system-ui, sans-serif" font-size="10" fill="#334155">feature colors, primer styles, 3D theme</text>
  <rect x="44" y="172" width="238" height="44" rx="5" fill="#ECFDF5" stroke="#6EE7B7"/>
  <text x="54" y="191" font-family="ui-monospace, monospace" font-size="11" font-weight="700" fill="#047857">configs/ui_keybindings.toml</text>
  <text x="54" y="207" font-family="system-ui, sans-serif" font-size="10" fill="#334155">Ctrl+K, Save As, PCR, Toggle 3D</text>
  <rect x="44" y="224" width="238" height="44" rx="5" fill="#FFFBEB" stroke="#FCD34D"/>
  <text x="54" y="243" font-family="ui-monospace, monospace" font-size="11" font-weight="700" fill="#B45309">configs/wizards/&lt;id&gt;/*.toml</text>
  <text x="54" y="259" font-family="system-ui, sans-serif" font-size="10" fill="#334155">wizard.toml + settings.toml per wizard</text>
  <text x="44" y="294" font-family="ui-monospace, monospace" font-size="10" fill="#64748B">+ &lt;ws&gt;/.nuklain/ overrides (precedence)</text>

  <!-- Column 2: Pydantic Validator + ChangeJournal -->
  <line x1="298" y1="170" x2="368" y2="170" stroke="#0284C7" stroke-width="2.5" marker-end="url(#arr)"/>
  <rect x="374" y="48" width="276" height="244" rx="8" fill="#FFFFFF" stroke="#0284C7" stroke-width="2"/>
  <text x="392" y="76" font-family="system-ui, sans-serif" font-size="13" font-weight="700" fill="#0369A1">2. UIConfigManager &amp; Journal</text>
  <text x="392" y="102" font-family="ui-monospace, monospace" font-size="11" fill="#0F172A">ui_config.py (Pydantic v2)</text>
  <text x="392" y="122" font-family="system-ui, sans-serif" font-size="11" fill="#475569">- Validates every field &amp; color token</text>
  <text x="392" y="140" font-family="system-ui, sans-serif" font-size="11" fill="#475569">- Watches file mtime/SHA-256 signatures</text>
  <text x="392" y="158" font-family="system-ui, sans-serif" font-size="11" fill="#475569">- Writable by Human, Coding Agent, Fred</text>
  <rect x="392" y="180" width="240" height="92" rx="6" fill="#F0F9FF" stroke="#7DD3FC"/>
  <text x="404" y="200" font-family="ui-monospace, monospace" font-size="11" font-weight="700" fill="#0369A1">ChangeJournal (.nuklain/journal)</text>
  <text x="404" y="218" font-family="system-ui, sans-serif" font-size="10" fill="#334155">Every patch captures pre/post TOML snapshot</text>
  <text x="404" y="234" font-family="system-ui, sans-serif" font-size="10" fill="#334155">for instant 1-click Undo across UI &amp; CLI</text>
  <text x="404" y="256" font-family="ui-monospace, monospace" font-size="10" fill="#0284C7">GET / PATCH / POST reset -&gt; /api/ui/settings</text>

  <!-- Column 3: Live Reactive Frontend -->
  <line x1="650" y1="170" x2="720" y2="170" stroke="#0284C7" stroke-width="2.5" marker-end="url(#arr)"/>
  <rect x="726" y="30" width="286" height="280" rx="8" fill="#FFFFFF" stroke="#94A3B8"/>
  <text x="742" y="54" font-family="system-ui, sans-serif" font-size="13" font-weight="700" fill="#0F172A">3. Live Reactive Renderers</text>
  <text x="742" y="80" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#0369A1">WebSocket push: ui_settings_updated</text>
  <rect x="742" y="96" width="254" height="42" rx="5" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="752" y="114" font-family="system-ui, sans-serif" font-size="11" font-weight="700" fill="#0F172A">CSS Custom Properties</text>
  <text x="752" y="130" font-family="system-ui, sans-serif" font-size="10" fill="#475569">Theme, panel widths, font scale, density</text>
  <rect x="742" y="146" width="254" height="42" rx="5" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="752" y="164" font-family="system-ui, sans-serif" font-size="11" font-weight="700" fill="#0F172A">Circular / Linear / Sequence Viewers</text>
  <text x="752" y="180" font-family="system-ui, sans-serif" font-size="10" fill="#475569">Tracks, enzyme filter, primer tails, CDS AA</text>
  <rect x="742" y="196" width="254" height="42" rx="5" fill="#F8FAFC" stroke="#CBD5E1"/>
  <text x="752" y="214" font-family="system-ui, sans-serif" font-size="11" font-weight="700" fill="#0F172A">3D Mol* &amp; Virtual Gel</text>
  <text x="752" y="230" font-family="system-ui, sans-serif" font-size="10" fill="#475569">Auto-hide when empty, palette, ladder</text>
  <rect x="742" y="246" width="254" height="44" rx="5" fill="#F5F3FF" stroke="#C4B5FD"/>
  <text x="752" y="264" font-family="system-ui, sans-serif" font-size="11" font-weight="700" fill="#6D28D9">Dedicated Wizards (Settings Tab)</text>
  <text x="752" y="280" font-family="system-ui, sans-serif" font-size="10" fill="#475569">Inspect &amp; edit TOML directly in wizard UI</text>
</svg>
<figcaption><strong>Figure 2.</strong> All UI visual rules, palettes, keybindings, and wizard defaults live in plain-text TOML files validated cleanly and hot-reloaded across the browser/Tauri UI, MCP, and Fred.</figcaption>
</figure>

---

## 5. Direct Primer Manipulation & 2-Click PCR Workflow

<figure class="visual-diagram">
<svg viewBox="0 0 1040 250" width="1040" height="250" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Primer Half-Arrow Geometry and 2-Click PCR Flow">
  <defs>
    <marker id="ahF" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto">
      <path d="M 0 2 L 9 5 L 0 8 z" fill="#7C3AED"/>
    </marker>
  </defs>
  <rect x="8" y="8" width="1024" height="234" rx="10" fill="#F8FAFC" stroke="#CBD5E1"/>
  <!-- Step 1 -->
  <rect x="24" y="28" width="310" height="194" rx="8" fill="#FFFFFF" stroke="#94A3B8"/>
  <text x="40" y="52" font-family="system-ui, sans-serif" font-size="12" font-weight="700" fill="#0F172A">1. Rotation-Fixed Primer Geometry</text>
  <line x1="44" y1="128" x2="314" y2="128" stroke="#94A3B8" stroke-width="3"/>
  <!-- Forward primer with angled 5' tail -->
  <path d="M 52 92 L 74 114 L 154 114" fill="none" stroke="#7C3AED" stroke-width="3.5" marker-end="url(#ahF)"/>
  <text x="44" y="84" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#D97706">5' Tail (BsaI)</text>
  <text x="92" y="106" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#6D28D9">syn_fwd_1 (61.4 C)</text>
  <!-- Reverse primer -->
  <path d="M 306 164 L 284 142 L 204 142" fill="none" stroke="#9333EA" stroke-width="3.5" marker-end="url(#ahF)"/>
  <text x="196" y="182" font-family="ui-monospace, monospace" font-size="10" font-weight="700" fill="#6D28D9">syn_rev_1 (62.1 C)</text>
  <text x="40" y="206" font-family="system-ui, sans-serif" font-size="10" fill="#475569">Visible on Circular Map, Linear Map &amp; Seq Editor</text>

  <!-- Step 2 -->
  <rect x="364" y="28" width="310" height="194" rx="8" fill="#FFFFFF" stroke="#94A3B8"/>
  <text x="380" y="52" font-family="system-ui, sans-serif" font-size="12" font-weight="700" fill="#0F172A">2. Click Fwd + Rev -&gt; Live Preview</text>
  <rect x="384" y="88" width="270" height="44" rx="6" fill="#F5F3FF" stroke="#8B5CF6" stroke-dasharray="4,2"/>
  <text x="519" y="107" text-anchor="middle" font-family="ui-monospace, monospace" font-size="11" font-weight="700" fill="#5B21B6">Highlighted Amplicon Span [576..1344)</text>
  <text x="519" y="124" text-anchor="middle" font-family="system-ui, sans-serif" font-size="10" fill="#4C1D95">768 bp | Ta = 62 C | Ext = 25 s (Q5)</text>
  <rect x="384" y="148" width="144" height="28" rx="5" fill="#7C3AED"/>
  <text x="456" y="166" text-anchor="middle" font-family="system-ui, sans-serif" font-size="11" font-weight="700" fill="#FFFFFF">Simulate PCR -&gt; Tab</text>
  <rect x="536" y="148" width="118" height="28" rx="5" fill="#F1F5F9" stroke="#94A3B8"/>
  <text x="595" y="166" text-anchor="middle" font-family="system-ui, sans-serif" font-size="11" fill="#334155">PCR Wizard...</text>
  <text x="380" y="206" font-family="system-ui, sans-serif" font-size="10" fill="#475569">Works via Map click, Sequence click, or Primers table</text>

  <!-- Step 3 -->
  <rect x="704" y="28" width="312" height="194" rx="8" fill="#FFFFFF" stroke="#059669" stroke-width="1.5"/>
  <text x="720" y="52" font-family="system-ui, sans-serif" font-size="12" font-weight="700" fill="#047857">3. Tracked Child Construct &amp; DAG</text>
  <rect x="724" y="76" width="272" height="58" rx="6" fill="#ECFDF5" stroke="#6EE7B7"/>
  <text x="736" y="96" font-family="ui-monospace, monospace" font-size="11" font-weight="700" fill="#065F46">Tab: syn_fwd_1__syn_rev_1_amplicon</text>
  <text x="736" y="113" font-family="system-ui, sans-serif" font-size="10" fill="#047857">Linear 768 bp DNA + transferred CDS + primer tails</text>
  <text x="736" y="128" font-family="ui-monospace, monospace" font-size="10" fill="#047857">Parent lineage preserved in AncestorRef + DAG</text>
  <text x="720" y="164" font-family="system-ui, sans-serif" font-size="11" fill="#0F172A">Next step options:</text>
  <text x="720" y="182" font-family="system-ui, sans-serif" font-size="10" fill="#475569">- Send amplicon straight to Golden Gate / Gibson</text>
  <text x="720" y="198" font-family="system-ui, sans-serif" font-size="10" fill="#475569">- Inspect expected diagnostic band on Virtual Gel</text>
</svg>
<figcaption><strong>Figure 3.</strong> Directional primer half-arrows with 5' overhang flaps, click hit-testing across every map/sequence pane, and 2-click instant PCR into a DAG-tracked amplicon tab.</figcaption>
</figure>

---

## 6. Eight Dedicated Extensible Wizards (Text-Driven Discovery)

All 8 wizards live in `configs/wizards/<wizard_id>/` (with `wizard.toml`, `settings.toml`, `README.md`, `README.html`) and are uniformly runnable via UI Modal, `nkl wizard`, MCP, and Fred (`wizard_run`). Users can add a **9th+ custom wizard** solely by dropping a new `wizard.toml` + `settings.toml` + `README.md` folder under `configs/wizards/`, `plugins/wizards/`, or `<workspace>/.nuklain/wizards/`.

<figure class="visual-diagram">
<svg viewBox="0 0 1040 310" width="1040" height="310" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Extensible Text-Based Wizard Pipeline and Plate QC Explorer">
  <rect x="8" y="8" width="1024" height="294" rx="10" fill="#F8FAFC" stroke="#CBD5E1"/>
  <!-- Left: Wizard Definition -->
  <rect x="24" y="28" width="230" height="254" rx="8" fill="#FFFFFF" stroke="#94A3B8"/>
  <text x="38" y="52" font-family="system-ui, sans-serif" font-size="12" font-weight="700" fill="#6D28D9">Text-Based Wizard Folder</text>
  <text x="38" y="74" font-family="ui-monospace, monospace" font-size="10.5" fill="#0F172A">configs/wizards/&lt;id&gt;/</text>
  <text x="48" y="94" font-family="ui-monospace, monospace" font-size="10.5" fill="#1D4ED8">|- wizard.toml</text>
  <text x="48" y="112" font-family="ui-monospace, monospace" font-size="10.5" fill="#1D4ED8">|- settings.toml</text>
  <text x="48" y="130" font-family="ui-monospace, monospace" font-size="10.5" fill="#1D4ED8">|- README.md/.html</text>
  <rect x="38" y="148" width="202" height="118" rx="6" fill="#F5F3FF" stroke="#DDD6FE"/>
  <text x="48" y="168" font-family="system-ui, sans-serif" font-size="10.5" font-weight="700" fill="#5B21B6">Zero-Code Custom Wizards:</text>
  <text x="48" y="186" font-family="system-ui, sans-serif" font-size="10" fill="#334155">Drop folder into .nuklain/wizards/</text>
  <text x="48" y="202" font-family="system-ui, sans-serif" font-size="10" fill="#334155">with driver = "pipeline" +</text>
  <text x="48" y="218" font-family="system-ui, sans-serif" font-size="10" fill="#334155">steps = [tool_1, tool_2...].</text>
  <text x="48" y="236" font-family="system-ui, sans-serif" font-size="10" fill="#334155">Auto-mounted in UI, CLI,</text>
  <text x="48" y="252" font-family="system-ui, sans-serif" font-size="10" fill="#334155">MCP &amp; Fred automatically.</text>

  <!-- Middle: 4-Stage Stepper -->
  <rect x="278" y="28" width="430" height="254" rx="8" fill="#FFFFFF" stroke="#0284C7"/>
  <text x="296" y="52" font-family="system-ui, sans-serif" font-size="12" font-weight="700" fill="#0369A1">Unified 4-Step Guided Wizard UI (+ Fred Control)</text>
  <rect x="296" y="68" width="394" height="42" rx="6" fill="#EFF6FF" stroke="#BFDBFE"/>
  <text x="308" y="93" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#1E40AF">Step 1: Inputs &amp; Parts  (Constructs / CSV / FASTA / 3D Residues)</text>
  <rect x="296" y="118" width="394" height="42" rx="6" fill="#F0FDF4" stroke="#BBF7D0"/>
  <text x="308" y="143" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#166534">Step 2: Plain-Text Settings  (Edit fields OR raw settings.toml)</text>
  <rect x="296" y="168" width="394" height="42" rx="6" fill="#FFFBEB" stroke="#FDE68A"/>
  <text x="308" y="193" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#92400E">Step 3: Dry-Run Preview  (Junctions, Tm, Cut Sites, Warnings)</text>
  <rect x="296" y="218" width="394" height="48" rx="6" fill="#FAF5FF" stroke="#D8B4FE"/>
  <text x="308" y="239" font-family="system-ui, sans-serif" font-size="11" font-weight="600" fill="#6B21A8">Step 4: Run -&gt; Tabs + .nklplan.toml + Oligo Plate + Journal Tx</text>
  <text x="308" y="256" font-family="ui-monospace, monospace" font-size="10" fill="#6B21A8">Fred can call open_in_ui / preview / run on all 8+ wizards!</text>

  <!-- Right: 96/384-Well Plate Heatmap -->
  <rect x="732" y="28" width="284" height="254" rx="8" fill="#FFFFFF" stroke="#94A3B8"/>
  <text x="748" y="52" font-family="system-ui, sans-serif" font-size="12" font-weight="700" fill="#0F172A">96 / 384-Well Plate QC Heatmap</text>
  <!-- Mini 8x12 well grid representation -->
  <g transform="translate(754, 72)">
    <rect x="0" y="0" width="240" height="142" rx="6" fill="#F8FAFC" stroke="#CBD5E1"/>
    <!-- Row A -->
    <circle cx="22" cy="22" r="7" fill="#22C55E"/><circle cx="44" cy="22" r="7" fill="#22C55E"/><circle cx="66" cy="22" r="7" fill="#22C55E"/>
    <circle cx="88" cy="22" r="7" fill="#F59E0B"/><circle cx="110" cy="22" r="7" fill="#22C55E"/><circle cx="132" cy="22" r="7" fill="#22C55E"/>
    <circle cx="154" cy="22" r="7" fill="#22C55E"/><circle cx="176" cy="22" r="7" fill="#22C55E"/><circle cx="198" cy="22" r="7" fill="#22C55E"/><circle cx="220" cy="22" r="7" fill="#22C55E"/>
    <!-- Row B -->
    <circle cx="22" cy="46" r="7" fill="#22C55E"/><circle cx="44" cy="46" r="7" fill="#22C55E"/><circle cx="66" cy="46" r="7" fill="#EF4444" stroke="#7F1D1D" stroke-width="2"/>
    <circle cx="88" cy="46" r="7" fill="#22C55E"/><circle cx="110" cy="46" r="7" fill="#22C55E"/><circle cx="132" cy="46" r="7" fill="#22C55E"/>
    <circle cx="154" cy="46" r="7" fill="#F59E0B"/><circle cx="176" cy="46" r="7" fill="#22C55E"/><circle cx="198" cy="46" r="7" fill="#22C55E"/><circle cx="220" cy="46" r="7" fill="#22C55E"/>
    <!-- Row C -->
    <circle cx="22" cy="70" r="7" fill="#22C55E"/><circle cx="44" cy="70" r="7" fill="#22C55E"/><circle cx="66" cy="70" r="7" fill="#22C55E"/>
    <circle cx="88" cy="70" r="7" fill="#22C55E"/><circle cx="110" cy="70" r="7" fill="#22C55E"/><circle cx="132" cy="70" r="7" fill="#22C55E"/>
    <circle cx="154" cy="70" r="7" fill="#22C55E"/><circle cx="176" cy="70" r="7" fill="#22C55E"/><circle cx="198" cy="70" r="7" fill="#22C55E"/><circle cx="220" cy="70" r="7" fill="#22C55E"/>
    <text x="12" y="106" font-family="ui-monospace, monospace" font-size="10" fill="#166534">Green = PASS (frame + junctions OK)</text>
    <text x="12" y="121" font-family="ui-monospace, monospace" font-size="10" fill="#B45309">Amber = Warning (Tm delta &gt; 4 C)</text>
    <text x="12" y="136" font-family="ui-monospace, monospace" font-size="10" fill="#B91C1C">Red   = FAIL (click well to inspect)</text>
  </g>
  <text x="748" y="240" font-family="system-ui, sans-serif" font-size="10.5" fill="#475569">Exports: IDT/Twist Oligo CSV, .nklplan.toml,</text>
  <text x="748" y="256" font-family="system-ui, sans-serif" font-size="10.5" fill="#475569">.nkl Construct Archive, Liquid-Handler Picklist</text>
</svg>
<figcaption><strong>Figure 4.</strong> Declarative text-based wizard engine supporting all 8 built-in wizards plus zero-code custom TOML wizards, dry-run validation, and interactive 96/384-well QC exploration.</figcaption>
</figure>

---

## 7. Autonomous Fred Architecture, `ChangeJournal` Undo & `bwrap` Workspaces

<figure class="visual-diagram">
<svg viewBox="0 0 1040 280" width="1040" height="280" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Fred Autonomy, ChangeJournal Rollback and bwrap Workspace Sandbox Architecture">
  <defs>
    <marker id="ar" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto">
      <path d="M 0 1 L 8 5 L 0 9 z" fill="#0F172A"/>
    </marker>
  </defs>
  <rect x="8" y="8" width="1024" height="264" rx="10" fill="#F8FAFC" stroke="#CBD5E1"/>
  <!-- Surfaces -->
  <rect x="24" y="34" width="210" height="90" rx="8" fill="#EFF6FF" stroke="#3B82F6"/>
  <text x="40" y="58" font-family="system-ui, sans-serif" font-size="12" font-weight="700" fill="#1D4ED8">UI Fred Dock (/ws/fred)</text>
  <text x="40" y="78" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">Reads live tabs, selection &amp; 3D</text>
  <text x="40" y="96" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">Streams ui_command + markdown</text>

  <rect x="24" y="148" width="210" height="96" rx="8" fill="#ECFDF5" stroke="#10B981"/>
  <text x="40" y="172" font-family="system-ui, sans-serif" font-size="12" font-weight="700" fill="#047857">CLI: nkl fred "&lt;prompt&gt;"</text>
  <text x="40" y="192" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">Direct prompt or interactive REPL</text>
  <text x="40" y="210" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">--sandbox / --undo / --json</text>
  <text x="40" y="228" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">Can drive UI if --daemon-url set</text>

  <line x1="234" y1="80" x2="294" y2="120" stroke="#0F172A" stroke-width="2" marker-end="url(#ar)"/>
  <line x1="234" y1="196" x2="294" y2="152" stroke="#0F172A" stroke-width="2" marker-end="url(#ar)"/>

  <!-- Autonomous Fred Core -->
  <rect x="300" y="28" width="320" height="222" rx="8" fill="#FFFFFF" stroke="#0F172A" stroke-width="1.5"/>
  <text x="318" y="54" font-family="system-ui, sans-serif" font-size="13" font-weight="700" fill="#0F172A">FredAgent + ConstructResolver</text>
  <text x="318" y="78" font-family="ui-monospace, monospace" font-size="10.5" fill="#0369A1">- Resolves active/open IDs in memory</text>
  <text x="318" y="96" font-family="ui-monospace, monospace" font-size="10.5" fill="#0369A1">- All 17 bio tools + logs + read_docs</text>
  <text x="318" y="114" font-family="ui-monospace, monospace" font-size="10.5" fill="#6D28D9">- ui_control (tabs, panes, settings, 3D)</text>
  <text x="318" y="132" font-family="ui-monospace, monospace" font-size="10.5" fill="#6D28D9">- wizard_run (preview, open_in_ui, run)</text>
  <text x="318" y="150" font-family="ui-monospace, monospace" font-size="10.5" fill="#047857">- workspace_ops (r/w files + nkl CLI)</text>
  <text x="318" y="176" font-family="system-ui, sans-serif" font-size="10.5" fill="#475569">- Separates ReasoningDelta vs Content</text>
  <text x="318" y="194" font-family="system-ui, sans-serif" font-size="10.5" fill="#475569">- Final synthesis pass at max_steps</text>
  <text x="318" y="212" font-family="system-ui, sans-serif" font-size="10.5" fill="#475569">- Opens tx_* in ChangeJournal per turn</text>

  <line x1="620" y1="90" x2="684" y2="90" stroke="#0F172A" stroke-width="2" marker-end="url(#ar)"/>
  <line x1="620" y1="195" x2="684" y2="195" stroke="#0F172A" stroke-width="2" marker-end="url(#ar)"/>

  <!-- Right Top: bwrap WorkspaceSandbox -->
  <rect x="690" y="28" width="326" height="106" rx="8" fill="#FFFBEB" stroke="#D97706" stroke-width="1.5"/>
  <text x="706" y="52" font-family="system-ui, sans-serif" font-size="12" font-weight="700" fill="#B45309">WorkspaceSandbox (configs/sandbox.toml)</text>
  <text x="706" y="72" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">/usr/bin/bwrap --ro-bind / / --bind ws ws</text>
  <text x="706" y="88" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">Masks Examples/, blocks .. &amp; symlink escapes</text>
  <text x="706" y="106" font-family="system-ui, sans-serif" font-size="10.5" fill="#78350F">Automatic confined fallback inside nested bwrap</text>

  <!-- Right Bottom: ChangeJournal Time Machine -->
  <rect x="690" y="148" width="326" height="102" rx="8" fill="#FEF2F2" stroke="#DC2626" stroke-width="1.5"/>
  <text x="706" y="172" font-family="system-ui, sans-serif" font-size="12" font-weight="700" fill="#B91C1C">ChangeJournal Time-Machine (.nuklain/journal)</text>
  <text x="706" y="192" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">Tracks files + SequenceRecords + ui_*.toml</text>
  <text x="706" y="208" font-family="system-ui, sans-serif" font-size="10.5" fill="#334155">nkl journal list / diff / revert [tx_id]</text>
  <text x="706" y="226" font-family="system-ui, sans-serif" font-size="10.5" fill="#7F1D1D">1-click "Undo Last Turn" restores ALL surfaces</text>
</svg>
<figcaption><strong>Figure 5.</strong> Autonomous Fred works uniformly from UI Chat and <code>nkl fred "&lt;prompt&gt;"</code> CLI, resolves open in-memory constructs, controls UI &amp; wizards, runs inside a <code>bwrap</code> workspace sandbox, and records atomic <code>ChangeJournal</code> rollback transactions.</figcaption>
</figure>

---

## 8. Feature-by-Feature & Wizard Verification Matrix

Every UI improvement and every wizard has explicit automated tests:

1. **Per-Feature UI Tests (`packages/ui/tests/ui_features_menus_primers.test.ts` + `tests/e2e/test_biologist_workflows_b1_b10.py`):**
   - **Plain-Text Settings:** Editing `configs/ui_settings.toml` or `ui_palettes.toml` updates theme, font scale, CDS colors, and pane visibility via `PATCH /api/ui/settings` and live hot-reload.
   - **Viewport & Resizers:** Drag-resizing Fred dock width (`280..900 px`), Left Explorer width, and Primary/Secondary split ratio updates layout state cleanly without off-screen overflow.
   - **Closable & Auto-Hiding Panes:** Every tab and split header (including 3D Mol\*) has a close/hide button; opening a plasmid without 3D data hides `molstar` cleanly (`auto_hide_molstar_when_empty = true`).
   - **Local File Upload & Safe Save:** Base64 binary (`.dna`, `.nkl.gz`) and text (`.gb`, `.fa`, `.embl`, `.nkl`) upload creates independent tabs; switching tabs clears/updates target save path so fixtures cannot be silently overwritten.
   - **Menu Bar, `Ctrl+K` & Help:** Every menu item triggers its mapped action/wizard; Help viewer opens tool & wizard Markdown docs offline.
   - **Primers & 2-Click PCR:** `CircularMapViewer` rotates primers accurately with `rotationDeg`, draws directional arrows + 5' overhang flaps, passes `hitTestPrimer`, and clicking a forward+reverse pair computes exact amplicon length/$T_m$ and spawns a child PCR construct tab.
   - **Sequence Editor & Context Menus:** Renders aligned `primer_spans`, cleavage ticks, `cds_only` AA track, and right-click context actions.
2. **Per-Wizard Independent Tests (`tests/wizards/test_wizard_<id>.py` + `packages/ui/tests/ui_wizards_and_plate_qc.test.ts`):**
   - Each of the 8 wizards (`pcr_primer`, `restriction_ligation`, `gibson_hifi`, `golden_gate_moclo`, `mutagenesis_3d`, `crispr_hdr`, `sequence_verification`, `high_throughput_campaign`) has its own standalone pytest module testing `preview()`, `run()`, QC warnings, TOML settings override, and generated constructs/oligo plates.
   - `tests/wizards/test_custom_toml_wizard_extensibility.py` proves adding a brand-new wizard via text files only (`wizard.toml` + `settings.toml` + `README.md`) works end-to-end with zero code changes.
3. **Fred Autonomy, CLI, `ChangeJournal` & `bwrap` Tests (`tests/unit/test_ui_config_sandbox_journal.py`, `tests/unit/test_fred_autonomy_and_ui_tools.py`):**
   - `bwrap` command assembly, nested-namespace fallback reporting, `Examples/` masking, path traversal rejection, multi-step `ChangeJournal` revert of files + configs + constructs, CLI `nkl fred "<prompt>"` one-shot execution + `--undo`, and live `Qwen3.6` browser + CLI verification.

---

## 9. Phased Swarm / Subagent Execution Schedule

- **Phase 0:** Fixture hygiene, SVG diagram CSS in [md_to_html.py](../../scripts/md_to_html.py), author [ui_plan.md](ui_plan.md) -> `ui_plan.html`.
- **Phase 1 (3 Parallel Backend Subagents):**
  - `1A`: `configs/ui_*.toml`, `configs/sandbox.toml`, `nuklain.ui_config`, `nuklain.journal`, `nuklain.sandbox` (`bwrap`).
  - `1B`: `nuklain.wizards` engine + 8 `configs/wizards/*` packages + 9 independent wizard tests.
  - `1C`: `ui_control`, `wizard_run`, `workspace_ops` 5-file tools + `construct_resolver.py` + `FredAgent` upgrades.
- **Phase 2 (Integration Spine):** Update `daemon/server.py`, `cli/commands_core.py`, `mcp/server.py`, and regenerate `packages/ui/src/generated/schemas.ts`.
- **Phase 3 (Shared Store + 4 Parallel UI Subagents):**
  - `3.0`: Upgrade `client.ts` & `store.ts`.
  - `3A`: Menu bar, `Ctrl+K` palette, File Open/Drop/Save-As dialogs, Explorer sidebar, closable/resizable dock layout, Help modal.
  - `3B`: Layer strip, rotation-fixed primer arrows + 5' tails, hit-testing, 2-click PCR bar, CDS Sequence Editor, context menus, feature editor.
  - `3C`: Closable/styled Mol\* 3D pane, Multi-lane Virtual Gel, History DAG diff viewer, Dedicated 4-step Wizard Gallery/Host & 96/384-Well Plate QC Heatmap.
  - `3D`: Chronological Fred Dock with collapsible Reasoning, GFM Markdown tables, clickable coordinate chips, Journal Undo drawer, LLM/autonomy settings.
- **Phase 4 (2 Parallel Test Subagents + Live Verification):** Comprehensive UI + wizard + `B1`–`B10` E2E tests, plus live `Qwen3.6` CLI & Browser subagent verification.
- **Phase 5:** Author `docs/waves/wave_4_ui.md`, update `progress.md` & `README.md`, run `scripts/md_to_html.py --check`, `scripts/check_attribution_and_docs.py`, `pytest`, `pnpm test`, `ruff`, `mypy`, `nkl plugin check`, `nkl wizard check`.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
