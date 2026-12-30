# `workspace_ops` — Sandboxed Workspace I/O, Commands & ChangeJournal Time-Machine

## Purpose & Scope

The `workspace_ops` tool lets Fred, CLI workflows, and MCP clients inspect files, write scripts or `.nklplan.toml` manifests, execute confined `nkl`/Python commands inside `WorkspaceSandbox` (`bwrap` namespace isolation with automatic confined fallback), and audit or revert changes via `ChangeJournal`:

- `list_files`, `read_file`, `write_file`: Workspace-scoped I/O with strict rejection of parent traversals (`..`), symlink escapes, and protected targets (`Examples/`, `.git/`, `configs/llm_profiles.toml`).
- `run_command`: Non-shell `argv` execution confined inside the active workspace.
- `journal_list`, `journal_undo`: Inspect atomic `tx_*` entries and roll back files, UI configs, and constructs.

## Scientific Basis & Security Architecture

Every file mutation and command invocation records provenance alongside tool execution telemetry (`Sandve et al., 2013`), and delegates process isolation to unprivileged user-namespace sandboxing (`bwrap`) whenever the host kernel permits nested namespaces, failing closed on protected paths regardless of sandbox mode.

## Settings Reference

| Setting | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `deterministic` | `bool` | `true` | Enforce deterministic sorting of file and journal listings. |
| `seed` | `int` | `0` | Deterministic PRNG seed propagated through `BaseToolSettings`. |
| `timeout_sec` | `float` | `30.0` | Timeout in seconds for confined `run_command` invocations. |
| `max_read_bytes` | `int` | `512000` | Maximum UTF-8 byte length returned by `read_file`. |

## Runnable CLI, TOML & MCP Examples

### CLI

```bash
nkl workspace-ops --input '{"action":"list_files","limit":25}' --json
nkl workspace-ops --input '{"action":"journal_list","limit":10}' --json
```

### TOML Settings File

```toml
deterministic = true
seed = 0
timeout_sec = 30.0
max_read_bytes = 512000
```

### MCP Tools

```json
{
  "tool": "workspace_ops",
  "arguments": {
    "action": "write_file",
    "path": "notes/cloning_plan.md",
    "content": "# Cloning Notes\n",
    "summary": "Save initial Golden Gate plan notes"
  }
}
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
