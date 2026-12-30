# `ui_control` — Live UI Layout, Selection, Wizard & Plain-Text Settings Control

## Purpose & Scope

The `ui_control` tool lets Fred, CLI commands, and MCP clients inspect and manipulate every interactive component of the NuklAIn Workbench UI and its plain-text TOML configuration (`configs/ui_settings.toml` / workspace overrides):

- Pane management (`open_pane`, `close_pane`, `split_view`, `refresh_view`, `set_panel_visibility`, `open_bottom_tab`)
- Construct, region, digest, and primer selection (`open_construct`, `open_file`, `select_construct`, `select_region`, `select_primers`, `arm_digest`, `fetch_and_open`)
- Wizards, overlays, coloring, exports, and offline docs (`open_wizard`, `toggle_layer`, `color_features`, `export_figure`, `open_help`)
- Plain-text TOML UI configuration (`get_settings`, `update_settings`, `get_state`)

## Scientific Basis & Design Rationale

Reproducible interactive bioinformatics requires transparent state transitions and deterministic coordinate selection (`0-based half-open [start, end)` intervals). `ui_control` emits typed `ui_command` and `ui_settings` payloads rather than mutating opaque frontend-only state, aligning interactive exploration with provenance logging (`Sandve et al., 2013`) and direct-manipulation consistency (`Shneiderman, 2016`).

## Settings Reference

| Setting | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `deterministic` | `bool` | `true` | Enforce deterministic command normalization across surfaces. |
| `seed` | `int` | `0` | Deterministic PRNG seed propagated through `BaseToolSettings`. |
| `persist_settings` | `bool` | `true` | Persist `update_settings` patches to workspace UI TOML overrides when available. |

## Runnable CLI, TOML & MCP Examples

### CLI

```bash
nkl ui-control --input '{"action":"open_pane","pane":"gel"}' --json
nkl ui-control --input '{"action":"set_panel_visibility","panel":"fred_dock","visible":false}' --json
nkl ui-control --input '{"action":"color_features","feature_type":"CDS","color":"#e11d48"}' --json
nkl ui-control --input '{"action":"get_settings"}' --json
```

### TOML Settings File

```toml
deterministic = true
seed = 0
persist_settings = true
```

### MCP Tools

```json
{
  "tool": "ui_control",
  "arguments": {
    "action": "open_wizard",
    "wizard_id": "golden_gate_moclo",
    "construct_id": "active"
  }
}
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
