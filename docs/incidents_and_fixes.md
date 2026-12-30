# NuklAIn — Incidents Registry, Root Causes, and Wave 5 Hardening Mechanisms

This document catalogs the eight operational incidents (`INC-001` through `INC-008`) identified during Wave 4/Wave 5 live workbench, Fred copilot, and large-construct benchmarking, together with the `.nuklain/blobs/` and `.nuklain/crashes.jsonl` persistence and diagnostics mechanisms introduced to prevent regressions.

---

## Summary Matrix

| Incident | Title | Symptom / Failure Mode | Primary Root Cause | Mitigation & Config / Code Surface |
| --- | --- | --- | --- | --- |
| **INC-001** | Turn-0 Schema Bloat | Excessive initial prompt token overhead on every new Fred conversation | `build_openai_tools()` serialized full `input_model` + `settings_model` JSON Schemas for all mounted tools upfront | Lazy `read_tool_docs`, compact tool parameter schemas, and `[fred_guards]` context bounds (`configs/ui_settings.toml`) |
| **INC-002** | 29.5 MB JSONL Dump | `.nuklain/execution.jsonl` grew to tens of MB across bacterial-genome runs | `ExecutionRecorder.run_tool()` logged full `SequenceRecord` inputs, outputs, and `replay_spec` inline | **Fixed:** `.nuklain/blobs/<sha256_hex>.json` content-addressed offload (`> 32,768` bytes) + transparent `replay()` rehydration (`recorder.py`) |
| **INC-003** | `max_tokens` Overflow | Context-window exhaustion, runaway `<think>` traces, or repetitive tool-error loops | Unbounded inline DNA sequences, unclipped reasoning text, and missing retry/n-gram circuit breakers | Externalized `[fred_guards]` (`FredGuardSettings` in `ui_config.py` & `configs/ui_settings.toml`) |
| **INC-004** | `/ws/fred` Stop/Reset Deadlock | Clicking Stop or Reset during streaming did not interrupt an active turn | `ws_fred` read the next WS frame only after `async for event in agent.stream_turn(...)` completed | Concurrent WS reader/writer task separation so `stop`/`reset` frames signal `cancel_event` immediately (`daemon/server.py`) |
| **INC-005** | Backtick / $O(N^2)$ Streaming Render | UI stutter and Markdown flicker during long streamed replies | Full Markdown re-parse and timeline DOM rebuild per token delta without fence balancing | Incremental/RAF-throttled streaming render and unclosed backtick/fence stabilization (`fred_dock.ts`, `markdown_render.ts`) |
| **INC-006** | Double WS Construct Copies | Redundant multi-MB construct JSON sent over `/ws/fred` | `sync_state` and per-`prompt` payloads (`open_records` + `context` + `records`) both serialized active constructs | Deduplicated construct synchronization keyed by digest/state hash (`main.ts`, `daemon/server.py`) |
| **INC-007** | Stacked Chrome, Unclickable Enzymes & Immortal Toasts | Cramped sequence canvas, non-interactive enzyme tags, and permanent toast clutter | Too many stacked top bars, missing enzyme click hit targets, and no toast auto-dismiss policy | Externalized layout chrome toggles (`LayoutSettings`), `max_visible_labels` (`CircularMapSettings`), and `[notifications]` (`NotificationSettings`) |
| **INC-008** | Hardcoded UI Visuals | Theme colors, font sizes, stroke widths, and complement visibility ignored TOML config | Magic constants embedded in TypeScript viewers (`circular_map.ts`, `linear_map.ts`, `sequence_editor.ts`) | Full visual/palette/keybinding externalization in `ui_config.py` and `configs/ui_*.toml` |

---

## Incident Details (`INC-001` – `INC-008`)

### INC-001 — Turn-0 Tool Schema Bloat
- **Observed Symptom:** Starting a Fred session sent full parameter and settings schemas for `20+` tools on turn 0 before any user prompt tokens were processed, inflating latency and risking context exhaustion on local OpenAI-compatible servers.
- **Root Cause:** In `packages/core/src/nuklain/agent/fred.py`, `build_openai_tools()` emitted the complete `spec.input_model.model_json_schema()` and `spec.settings_model.model_json_schema()` properties for every registered `ActionSpec` unconditionally.
- **Resolution Surface:** Keep turn-0 tool declarations compact, rely on `read_tool_docs` (`nuklain://docs/<tool_id>`) for on-demand documentation, and enforce token budgets via `[fred_guards].max_context_tokens` (`48000` default) in `configs/ui_settings.toml`.

### INC-002 — Multi-Megabyte (`29.5 MB`) `.nuklain/execution.jsonl` Dump
- **Observed Symptom:** Running `seq_edit`, `digest`, or cloning workflows on multi-megabyte constructs (such as `5 Mb` bacterial genomes) wrote multi-MB single lines into `.nuklain/execution.jsonl` (reaching `29.5 MB` in a short session), degrading `logs tail`/`query` speed and causing premature log rotation.
- **Root Cause:** `ExecutionRecorder.run_tool()` (`packages/core/src/nuklain/registry/recorder.py`) embedded complete `SequenceRecord` payloads verbatim inside `input_summary`, `output_summary`, and `replay_spec`.
- **Fix Implemented:** Added content-addressed blob offloading (`_offload_large_blobs` / `_rehydrate_blobs`) in `packages/core/src/nuklain/registry/recorder.py`. Any serialized dict, list, or string value exceeding `32,768` bytes is atomically written to `<workspace>/.nuklain/blobs/<sha256_hex>.json` and replaced in `ExecutionLogRecord` with a compact `__nkl_blob_sha256__` pointer. Payloads `<= 32,768` bytes remain inline. `ExecutionRecorder.replay()` rehydrates pointers transparently so 5 Mb genome replays remain bit-for-bit identical while `execution.jsonl` lines stay well under `16 KB`.

### INC-003 — `max_tokens` Overflow & Reasoning / Error Loops
- **Observed Symptom:** Long reasoning traces, pasted multi-kilobase DNA strings, or repeated validation/tool errors in a turn caused `max_tokens` truncation or looping tool invocations.
- **Root Cause:** Thresholds for inline DNA snippets, thinking trace truncation, context tokens, and repeated error/n-gram aborts were either unbounded or implicit.
- **Resolution Surface:** `FredGuardSettings` (`[fred_guards]` in `packages/core/src/nuklain/ui_config.py` and `configs/ui_settings.toml`) defines validated plain-text defaults:
  - `max_inline_dna_bases = 120`
  - `max_thinking_chars = 16000`
  - `max_context_tokens = 48000`
  - `max_identical_errors = 2`
  - `repeat_ngram_abort = true`

### INC-004 — `/ws/fred` Stop and Reset Deadlock
- **Observed Symptom:** Sending `{"type": "stop"}` or `{"type": "reset"}` over `/ws/fred` (or `/api/fred/ws`) while Fred was actively streaming a response had no effect until the turn finished.
- **Root Cause:** `ws_fred()` in `packages/core/src/nuklain/daemon/server.py` awaited `websocket.receive_json()` and then iterated `async for event in agent.stream_turn(...)` sequentially inside the same loop, blocking receipt of control frames (`stop`, `reset`, `ping`) while streaming.
- **Resolution Surface:** Decouple WebSocket frame ingestion from turn streaming so `stop` sets `cancel_event` immediately without waiting for `stream_turn()` completion.

### INC-005 — Backtick Flicker & $O(N^2)$ Streaming Markdown Render
- **Observed Symptom:** Long streamed assistant responses containing code fences or tables exhibited progressive UI lag ($O(N^2)$ re-parsing and full timeline DOM rebuilds per token delta) and visual flicker on unclosed backticks.
- **Root Cause:** `FredDockPanel` (`packages/ui/src/components/fred/fred_dock.ts`) and `renderFredMarkdown` (`packages/ui/src/components/fred/markdown_render.ts`) re-rendered the entire accumulated text on every `thinking_delta`.
- **Resolution Surface:** Coalesced frame-paced updates and deterministic closing of unclosed inline/fenced backticks during partial streaming.

### INC-006 — Double WebSocket Construct Copies
- **Observed Symptom:** Opening large constructs caused duplicate serialized `SequenceRecord` copies to travel over the WebSocket (`sync_state` followed by per-`prompt` `open_records` and `records`).
- **Root Cause:** `main.ts` (`syncConstructsToWs()`) sent `open_records` on `sync_state`, while `prompt` submissions could also attach `open_records` / `records`, causing redundant serialization and state churn in `ws_fred`.
- **Resolution Surface:** Sync constructs incrementally/deduplicated via `sync_state` digest tracking and avoid resending unchanged constructs per prompt.

### INC-007 — Stacked Chrome, Unclickable Enzyme Labels, and Immortal Toasts
- **Observed Symptom:**
  1. Vertical stacking of top bars (`nkl-menubar-host`, `nkl-topbar`, construct bar, status strip, layer strip, primer bar, pane headers) reduced usable map/sequence height.
  2. Enzyme labels rendered on plasmid maps lacked click selection affordances and overflow caps.
  3. Toast notifications in `main.ts` (`nkl-toast-stack`) remained permanently on screen until manually dismissed with `×`.
- **Resolution Surface:** Externalized workbench chrome controls and notification lifecycle in `configs/ui_settings.toml` (`ui_config.py`):
  - `LayoutSettings`: `view_tabs_position = "bottom"`, `split_orientation = "vertical"`, `show_activity_rail = true`, `activity_rail_width_px = 44`, `flyout_width_px = 260`, `show_layer_strip = true`, `show_status_footer = true`, `fred_dock_open = true`, `visible_bottom_tabs = ["circular", "linear", "sequence", "enzymes", "primers", "gel", "history", "molstar"]`.
  - `CircularMapSettings`: `max_visible_labels = 48` (plus tick/font sizing) to keep enzyme callouts legible and clickable.
  - `NotificationSettings` (`[notifications]`): `auto_dismiss = true`, `info_timeout_ms = 4000`, `warning_timeout_ms = 6500`, `error_timeout_ms = 10000`, `max_visible = 3`, `pause_on_hover = true`, `position = "bottom-right"`.

### INC-008 — Hardcoded UI Visuals and Shortcuts
- **Observed Symptom:** Map colors, backbone strokes, dark-mode surfaces, sequence editor font/row spacing, complement-strand visibility, and linear-map lane dimensions were hardcoded in TypeScript instead of respecting plain-text TOML configs.
- **Resolution Surface:** Expanded `packages/core/src/nuklain/ui_config.py`, `configs/ui_settings.toml`, `configs/ui_palettes.toml`, and `configs/ui_keybindings.toml`:
  - `SequenceViewSettings`: `show_complement_strand = false` (complement hidden by default; toggleable via `Alt+C`), `font_size_px = 13`, `row_gap_px = 6`.
  - `CircularMapSettings`: `ring_stroke_px = 2.5`, `feature_arc_width_px = 14.0`, `enzyme_tick_px = 8.0`, `label_font_size_px = 10.0`, `max_visible_labels = 48`, `color_mode = "feature_type"`.
  - `LinearMapSettings` (`[linear_map]`): `lane_height_px = 20`, `lane_gap_px = 6`, `ruler_y_px = 48`, `color_mode = "feature_type"`.
  - `PaletteSettings` (`configs/ui_palettes.toml`): `dark_surface_bg`, `dark_surface_panel`, `dark_text_primary`, `canvas_bg_light`, `canvas_bg_dark`, `backbone_stroke_light`, `backbone_stroke_dark`, `selection_fill_hex`, and `ancestor_palette`.
  - `KeybindingsConfig` (`configs/ui_keybindings.toml`): added `toggle_fred_dock = "Ctrl+J"`, `toggle_activity_rail = "Ctrl+B"`, and `toggle_complement_strand = "Alt+C"`.

---

## Core Persistence & Diagnostics Mechanisms

### 1. Content-Addressed Execution Blob Store (`.nuklain/blobs/`)
Implemented in `packages/core/src/nuklain/registry/recorder.py`:
- **Helpers:** `_offload_large_blobs(payload, blobs_dir, threshold_bytes=32768)` and `_rehydrate_blobs(payload, blobs_dir)`.
- **Trigger Threshold:** Any serialized `dict`, `list`, or `str` inside `input_summary`, `output_summary`, or `replay_spec` whose canonical UTF-8 JSON exceeds `32,768` bytes is offloaded. Values `<= 32,768` bytes stay inline so small tool executions incur zero extra disk files.
- **Atomic Deduplicated Write:** Canonical JSON (`canonical_json_dumps`) is hashed via SHA-256 and atomically written (`temp file + flush + os.fsync + os.replace`) to `<ws_root>/.nuklain/blobs/<sha256_hex>.json`. Identical payloads across `input_summary`, `replay_spec`, or repeated runs share the same blob file.
- **Pointer Format & Preview:** Replaced fields store:
  ```json
  {
    "__nkl_blob_sha256__": "<64-char-hex>",
    "byte_len": 5000420,
    "preview": {
      "id": "ecoli_syn",
      "name": "Synthetic Genome",
      "topology": "circular",
      "length": 5000000
    }
  }
  ```
  When the offloaded object is a `SequenceRecord` mapping, `preview` preserves `id`, `name`, `topology`, and `length` for fast inspection in `execution.jsonl` and `nkl logs`.
- **Transparent Replay:** `ExecutionRecorder.replay()` recursively rehydrates `__nkl_blob_sha256__` pointers from `<ws_root>/.nuklain/blobs/` before invoking `run_tool()`, preserving bit-for-bit deterministic replay on 5 Mb+ constructs.

### 2. Scrubbed Crash Diagnostics Ledger (`.nuklain/crashes.jsonl`)
Implemented in `packages/core/src/nuklain/diagnostics.py`:
- **Schema & API:**
  - `CrashEvent(BaseModel)` with `event_id`, `timestamp_utc`, `source`, `error_type`, `message`, `traceback_frames`, and `details`.
  - `CrashLogger(workspace_root)` with thread-safe `append()`, `record()`, `query(limit=50, source=None)` (newest-first), and `clear() -> int`.
  - Convenience helper `record_crash(workspace_root, source, error, *, details=None)`.
- **Secret & Confidentiality Scrubbing:** Every crash record passes through:
  1. `redact_secrets()` using `DEFAULT_SENSITIVE_SUBSTRINGS` merged with `configs/logging.toml` `redact_keys`.
  2. Inline regex redaction for URL credentials, `Bearer` tokens, `key=value` / `key: value` secret pairs, and common API token prefixes (`sk-...`, `ghp_...`, `AIza...`).
  3. Confidentiality scrubbing that masks `Examples/` path segments and any `Examples/` filename stems (`len >= 3`, inspected via directory listing only) as `[CONFIDENTIAL_PATH]` / `***CONFIDENTIAL***`.
- **Tool Recorder Integration:** In `ExecutionRecorder.run_tool()`, unexpected `runtime_exception` errors (not domain `ValidationError` or `BiologicalFailureError`) invoke `nuklain.diagnostics.record_crash(ws_root, "tool", exc, details={"tool_id": spec.manifest.id, "run_id": run_id})` on a best-effort `try/except` path so logging failures never mask the original exception.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
