# `example_gc_window` — Sliding-Window GC Fraction Plugin

## Purpose & Scope

`example_gc_window` is the reference drop-in plugin demonstrating NuklAIn's unified 5-file `ActionSpec` contract (`manifest.toml`, `README.md`, `README.html`, `schema.py`, `tool.py`, `tests/`). It computes deterministic sliding-window guanine-plus-cytosine (GC) fraction profiles across linear and circular DNA/RNA sequences, supporting origin-wrapping windows `[start, end)` on circular plasmids.

## Scientific Basis & Equations

Following Chargaff's base-composition rules (1950) and sliding-window CpG/GC profiling (Gardiner-Garden & Frommer, 1987), for a window $W_i$ of width $w$ starting at 0-based position $s_i = i \cdot \Delta$:

$$
\mathrm{GC}(W_i) = \frac{\#(G \in W_i) + \#(C \in W_i)}{w}
$$

- **Linear topology:** windows are generated for $s_i \in \{0, \Delta, 2\Delta, \dots\}$ satisfying $s_i + w \le L$, with half-open endpoint $e_i = s_i + w$.
- **Circular topology:** windows are generated for $s_i \in \{0, \Delta, 2\Delta, \dots\}$ with $s_i < L$, extracting bases $(s_i + k) \bmod L$ for $k \in [0, w)$ so intervals wrap cleanly across position $0$.

## Settings Reference

| Setting | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `deterministic` | `bool` | `true` | Enforce deterministic execution and canonical outputs. |
| `seed` | `int` | `0` | Deterministic seed inherited from `BaseToolSettings`. |
| `window_size` | `int` | `20` | Sliding window width in base pairs (`>= 1`). |
| `step` | `int` | `1` | Step offset between consecutive window starts (`>= 1`). |
| `circular` | `bool` | `false` | Wrap windows across origin `0` when `topology` is omitted. |
| `precision` | `int` | `6` | Rounding precision in decimal places (`1..12`). |

## Runnable CLI, TOML & MCP Examples

### CLI

```bash
nkl plugin run example_gc_window --sequence ATGCGCGCATAT --window-size 4 --step 2 --json
nkl example-gc-window --sequence GGGGAAAACCCC --settings gc.toml --json
```

### TOML Settings File (`gc.toml`)

```toml
window_size = 4
step = 2
circular = true
precision = 6
deterministic = true
seed = 0
```

### MCP Tool

```json
{
  "tool": "example_gc_window",
  "arguments": {
    "input": {
      "sequence": "GGGGAAAACCCC",
      "topology": "circular"
    },
    "settings": {
      "window_size": 4,
      "step": 4
    }
  }
}
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
