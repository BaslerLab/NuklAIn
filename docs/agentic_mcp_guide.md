# NuklAIn Agentic & MCP Integration Guide

[Development Progress Dashboard](dev_history/progress.md) · [Wave 5 Summary](waves/wave_5.md) · [Repository README](../README.md)

---

## 1. Overview

NuklAIn exposes every deterministic molecular biology tool (`21` registered tool plugins), cloning wizard (`12` declarative workflows), structured execution journal (`ChangeJournal`), and UI workbench state through three unified agentic surfaces:

1. **Standalone Fred Copilot CLI (`nkl fred`)** — interactive REPL and `--once` execution over OpenAI-compatible inference profiles or declarative `.md` agents, with `WorkspaceSandbox`, `ChangeJournal` checkpoint/revert (`--undo` / `--undo-last`), and live UI daemon dispatch (`--daemon-url`).
2. **Declarative Markdown Agent Registry (`nkl agent` & Workbench Switcher)** — Markdown files with YAML frontmatter in `configs/agents/*.md`, `plugins/agents/*.md`, and `.nuklain/agents/*.md`, supporting both direct `openai_compat` streaming and `bwrap`-isolated CLI wrappers.
3. **MCP Server & Live UI Bridge (`nkl mcp --attach-ui`)** — `mcp 2.x` (`MCPServer` over `stdio` or `sse`) that auto-discovers a running `nkl ui` daemon via `.nuklain/daemon.json` and forwards every tool call through `/api/mcp/call` so open constructs resolve by ID, display name, or `"active"`, and mutations broadcast live into open UI viewers.

---

## 2. Standalone CLI Agent (`nkl fred` & `nkl agent`)

### 2.1 `nkl fred` Options and Flags

```bash
# Interactive Fred session bound to a workspace
nkl fred --workspace /path/to/lab_project

# One-shot deterministic task using a declarative agent or LLM profile
nkl fred --agent fred-local --workspace . --once "Digest pUC19 with EcoRI and report fragment sizes"
nkl fred --profile gemini --workspace . --once --json "Design Gibson primers for sfGFP into pET28"

# Live UI bridge from CLI Fred (forwards `ui_control` commands into open Workbench panes)
nkl fred --daemon-url http://127.0.0.1:8765 --token "$NUKLAIN_DAEMON_TOKEN" --once "Highlight CDS features in #e11d48"

# Reversible ChangeJournal checkpoints
nkl fred --undo-last --workspace .
nkl fred --undo <tx_id> --workspace .
```

| Flag | Default | Purpose |
| --- | --- | --- |
| `--profile <name>` | `local_openai_compat` | Select an inference profile from `configs/llm_profiles.toml`. |
| `--agent <name>` | `fred-local` | Select a declarative Markdown agent (`configs/agents/*.md`, `.nuklain/agents/*.md`). |
| `--workspace / -w` | `.` | Workspace root enforced by `WorkspaceSandbox` and `ChangeJournal`. |
| `--once` | `false` | Execute one turn and exit cleanly instead of entering the interactive REPL. |
| `--json` | `false` | Stream typed events (`assistant_delta`, `tool_call_started`, `tool_call_finished`, `assistant_done`) as JSON lines. |
| `--sandbox / --no-sandbox` | `--sandbox` | Confine workspace file operations inside `WorkspaceSandbox`. |
| `--daemon-url` / `--token` | `None` / `$NUKLAIN_DAEMON_TOKEN` | Connect CLI Fred to a running `nkl ui` daemon. |
| `--undo <tx_id>` / `--undo-last` | `None` | Atomically roll back a committed `ChangeJournal` transaction and exit. |

### 2.2 Managing Declarative Agents (`nkl agent`)

```bash
nkl agent list --json
nkl agent describe fred-local
nkl agent check
nkl agent run fred-local "Inspect workspace constructs" --workspace .
```

---

## 3. Declarative `.md` Agents & `bwrap` Sandboxing

Declarative agents live in `configs/agents/*.md` (repository defaults), `plugins/agents/*.md`, and workspace-local `.nuklain/agents/*.md`. Each Markdown file pairs YAML frontmatter (`AgentManifest`) with system instructions appended for the agent runtime.

### 3.1 Built-in Agent Roster

| Agent Name | Driver | Sandbox | Binary / Profile | Workspace Mode | Notes |
| --- | --- | --- | --- | --- | --- |
| `fred-local` | `openai_compat` | `direct` | `local_openai_compat` | `active_workspace` | Default workbench copilot targeting local OpenAI-compatible server. |
| `fred-cloud` | `openai_compat` | `direct` | `openai` (`OPENAI_API_KEY`) | `active_workspace` | Cloud OpenAI API profile; requires key in env or OS keyring. |
| `agy-flash` | `cli_agent` | `bwrap` | `agy` (`flash`) | `subfolder` (`.nuklain/agent_work`) | Fast Antigravity CLI inside `scripts/agents/nkl-agy-bwrap.sh`. |
| `agy-pro` | `cli_agent` | `bwrap` | `agy` (`pro`) | `subfolder` (`.nuklain/agent_work`) | Deep-reasoning Antigravity Pro CLI inside `bwrap`. |
| `opencode-local` | `cli_agent` | `bwrap` | `opencode` (`local`) | `subfolder` (`.nuklain/agent_work`) | OpenCode CLI with `OPENCODE_CONFIG_CONTENT` MCP injection. |
| `opencode-scicore` | `cli_agent` | `bwrap` | `opencode` (`scicore`) | `subfolder` (`.nuklain/agent_work`) | SciCORE cluster inference (`SCICORE_API_KEY`) inside `bwrap`. |

### 3.2 `bwrap` Subfolder Isolation & Daemon Attachment

When `driver = "cli_agent"` and `sandbox = "bwrap"`:

- **Containment (`CliAgentRunner.resolve_target_dir`)**: `workspace_mode = "subfolder"` confines the worker strictly inside `<workspace_root>/<subfolder>` (default `.nuklain/agent_work`), rejecting absolute or `..`-escaping paths and symlinks outside `workspace_root`.
- **Resource & Process Guardrails**: subprocesses spawn in their own session (`start_new_session=True`), receive sanitized `NUKLAIN_MEMORY_MAX` (default `4G`), `NUKLAIN_CPU_QUOTA` (default `400%`), `NUKLAIN_TIMEOUT_S`, and are terminated via `os.killpg(..., SIGKILL)` on cancel (`POST /api/fred/stop`) or timeout.
- **No Secret Leakage**: wrappers (`scripts/agents/nkl-agy-bwrap.sh`, `scripts/agents/nkl-opencode-bwrap.sh`) bind only the target subfolder read/write, mount runtime libraries read-only, avoid binding arbitrary host credential directories, and pass `OPENCODE_CONFIG_CONTENT` with the remote daemon MCP endpoint + bearer token when `attach_mcp = true`.

### 3.3 Custom Workspace Agent Example (`.nuklain/agents/custom-lab.md`)

```markdown
---
name: custom-lab
title: Custom Lab Assistant
description: Local lab copilot targeting the Gemini BYOK profile.
driver: openai_compat
sandbox: direct
profile: gemini
api_key_env: GEMINI_API_KEY
attach_mcp: true
workspace_mode: active_workspace
tools:
  - seq_inspect
  - digest
  - pcr
  - gibson
  - wizard_run
---

# Custom Lab Assistant

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

Always summarize constructs via `seq_inspect` handles rather than printing raw DNA strings.
```

---

## 4. MCP Server & Live UI Bridge (`nkl mcp --attach-ui`)

### 4.1 Starting `nkl mcp`

```bash
# Headless workspace MCP over stdio
nkl mcp --workspace /path/to/project

# Live bridge: attach every MCP tool call to the running `nkl ui` daemon
nkl mcp --attach-ui --workspace /path/to/project

# Explicit daemon URL + token or SSE transport
nkl mcp --attach-ui --daemon-url http://127.0.0.1:8765 --token "$NUKLAIN_DAEMON_TOKEN"
nkl mcp --transport sse --host 127.0.0.1 --port 8000 --attach-ui
```

When `--attach-ui` is active (or `--daemon-url` is passed):

1. `discover_daemon_connection(workspace_root)` checks `NUKLAIN_DAEMON_URL` / `NUKLAIN_DAEMON_TOKEN` and `.nuklain/daemon.json`, verifying `GET /api/health`.
2. Each registered MCP tool forwards requests to `POST /api/mcp/call` on the live daemon.
3. `resolve_construct_inputs` resolves `"active"`, construct IDs, or human construct display names (e.g., `"pNKL_Reporter_v1"`) directly from `api.state.open_records`, and bridges open constructs into `wizard_run` calls.
4. Any mutated or assembled construct broadcasts `construct_updated`, `ui_command` (for `ui_control` actions), and `ui_settings_updated` over `/ws/fred` so all open Canvas/SVG/Mol* workbench tabs synchronize immediately.

### 4.2 Exposed MCP Resources & Diagnostic Tools

| URI / Tool | Kind | Purpose |
| --- | --- | --- |
| `nuklain://ui/state` | Resource | Current active construct ID, open construct summaries, active agent, UI context, and settings. |
| `nuklain://ui/settings` | Resource | Current `UiConfigBundle` serialized from `ui_settings.toml`, `ui_palettes.toml`, and `ui_keybindings.toml`. |
| `nuklain://agents` | Resource | Discovered declarative `.md` agents and availability summary (`AgentStatusSummary`). |
| `nuklain://wizards` / `nuklain://wizards/{wizard_id}` | Resource | Full manifest + parameter schemas across all `12` built-in cloning & verification wizards. |
| `nuklain://docs/{tool_id}` | Resource | Tool `README.md`, manifest citations, and input/output schema hints. |
| `logs_query`, `logs_stats`, `logs_replay` | MCP Tools | Structured execution telemetry queries, latency/error aggregation, and deterministic replay. |

---

## 5. BYOK LLM Profiles (`configs/llm_profiles.toml`) & Handle-First Guards

Configured profiles in [configs/llm_profiles.toml](../configs/llm_profiles.toml):

| Profile | Base URL | Default Model | API Key Env Var |
| --- | --- | --- | --- |
| `local_openai_compat` | `http://127.0.0.1:8000/v1` | `Qwen/Qwen3.6-35B-A3B-FP8` | `NUKLAIN_API_KEY` |
| `openai` | `https://api.openai.com/v1` | `gpt-4o-mini` | `OPENAI_API_KEY` |
| `gemini` | `https://generativelanguage.googleapis.com/v1beta/openai/` | `gemini-2.5-pro` | `GEMINI_API_KEY` |
| `openrouter` | `https://openrouter.ai/api/v1` | `anthropic/claude-sonnet-4` | `OPENROUTER_API_KEY` |

- **Zero Disk Secrets**: API keys are resolved dynamically via `resolve_api_key` from environment variables or OS `keyring` (service `nuklain`), never written to disk or echoed into logs (`redact_secrets`).
- **Handle-First Context Budget & Guards (`ui_settings.toml` `[fred_guards]` & `agent/guards.py`)**:
  - `max_inline_dna_bases = 120`, `max_thinking_chars = 16000`, `max_context_tokens = 48000`, `max_identical_errors = 2`, `repeat_ngram_abort = true`.
  - Constructs are injected via compact `ConstructDigestCard` summaries and manipulated via IDs / `seq_inspect` windows (`<= 300 bp`) rather than flooding context with raw DNA sequences.
- **Out-of-Band Cancellation & Delta Construct Sync**:
  - `POST /api/fred/stop` sets `api.state.fred_cancel_event`, cancels active runner tasks immediately, and emits `stopped` + `assistant_done` (`"Cancelled."`) without waiting for WebSocket frames.
  - `POST /api/constructs/sync` and WS `sync_state` exchange `{construct_id: sha256}` maps (`construct_hashes`) and return `missing_construct_ids` so unchanged constructs skip full JSON serialization.

---

**Attribution:** Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
