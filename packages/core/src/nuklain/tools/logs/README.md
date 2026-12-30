# `logs` — Structured Execution Telemetry & Deterministic Replay

## Purpose & Scope

The `logs` tool inspects, aggregates, and deterministically replays structured `ExecutionLogRecord` entries captured by `ExecutionRecorder` across every NuklAIn access surface (`cli`, `mcp`, `gui`, `fred`, `campaign`, `python`). It supports four operations:

- `tail`: Query recent runs filtered by `tool_id`, `status`, or `--errors` (`status != "ok"`).
- `stats`: Summarize per-tool execution counts, error rates, and latency quantiles (`p50_ms`, `p95_ms`, `max_ms`).
- `show`: Inspect the full redacted record and `replay_spec` for a specific `run_id`.
- `replay`: Deterministically re-execute a previously recorded tool invocation using its archived `input` and `settings`.

## Scientific Basis & Reproducibility Model

Structured provenance logging follows the computational reproducibility principles outlined by Sandve et al. (2013): every execution captures tool version, configuration SHA-256 digest (`settings_sha256`), surface provenance, and a deterministic `replay_spec`. Latency quantiles use linear interpolation over sorted `duration_ms` samples:

$$
Q_p = x_{\lfloor k \rfloor} + (x_{\lceil k \rceil} - x_{\lfloor k \rfloor}) \cdot (k - \lfloor k \rfloor), \quad k = (n - 1)\frac{p}{100}
$$

Before persistence, `redact_secrets` recursively masks all keys containing sensitive substrings (`api_key`, `apikey`, `authorization`, `token`, `secret`, `password`) with `***REDACTED***`.

## Settings Reference

| Setting | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `deterministic` | `bool` | `true` | Enforce deterministic log evaluation and replay ordering. |
| `seed` | `int` | `0` | Deterministic PRNG seed propagated through `BaseToolSettings`. |
| `backend` | `"auto" \| "jsonl" \| "sqlite"` | `"auto"` | Log backend selector (`auto` honors `configs/logging.toml`). |
| `log_path` | `str \| null` | `null` | Optional explicit path to a `.jsonl` or `.sqlite` log file. |

## Runnable CLI, TOML & MCP Examples

### CLI

```bash
nkl logs tail --errors --limit 25 --json
nkl logs stats --by-tool --json
nkl logs show run_20261114T120000Z_deadbeef --json
nkl logs replay run_20261114T120000Z_deadbeef --json
```

### TOML Settings File

```toml
backend = "jsonl"
deterministic = true
seed = 0
```

### MCP Tools

```json
{
  "tool": "logs_query",
  "arguments": {
    "errors_only": true,
    "limit": 25
  }
}
```

```json
{
  "tool": "logs_replay",
  "arguments": {
    "run_id": "run_20261114T120000Z_deadbeef"
  }
}
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
