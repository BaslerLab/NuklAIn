# `wizard_run` — Declarative Cloning & Verification Wizard Runner

## Purpose & Scope

The `wizard_run` tool exposes NuklAIn's declarative TOML-backed wizard registry and execution engine (`WizardRegistry` and `WizardEngine`) uniformly across Fred, CLI (`nkl wizard-run`), and MCP (`wizard_run`):

- `list`: Discover all built-in and workspace-custom wizards under `configs/wizards/`, `plugins/wizards/`, and `.nuklain/wizards/`.
- `describe`: Retrieve input schemas, workflow steps, and current `settings.toml` defaults for a wizard.
- `read_settings`: Inspect a wizard's manifest, active TOML settings, and `[settings_schema]` validation rules.
- `update_settings`: Persist validated `settings.toml` overrides cleanly.
- `pilot_one`: Run a single-target dry-run pilot (`pilot_target`) returning `pilot_report` with zero disk/journal side effects.
- `run_batch`: Scale validated cloning parameters across all matched ORFs/targets (`batch_scale`) with optional plate/TSV/journal output.
- `write_campaign_plan`: Validate and write a reproducible `.nklplan.toml` file into the workspace.
- `run`: Execute a wizard deterministically (`seed`, `settings_patch`, `out_dir`) to emit constructs, QC tables, `.nklplan.toml` campaigns, and IDT/Twist oligo plates.

## Scientific Basis & Reproducibility Model

Every wizard executes an explicit multi-step bioinformatics DAG with deterministic seeding and content hashing (`Sandve et al., 2013`), supporting modular standard assembly parts such as MoClo / YTK (`Weber et al., 2011`) alongside PCR/Gibson, mutagenesis, CRISPR/HDR, sequence verification, and high-throughput plate campaigns.

## Settings Reference

| Setting | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `deterministic` | `bool` | `true` | Enforce deterministic execution and ordering across wizard steps. |
| `seed` | `int` | `0` | Deterministic PRNG seed propagated to stochastic/design sub-tools. |
| `dry_run` | `bool` | `false` | Preview and validate wizard step inputs without writing output artifacts. |

## Runnable CLI, TOML & MCP Examples

### CLI

```bash
nkl wizard-run --input '{"action":"list"}' --json
nkl wizard-run --input '{"action":"read_settings","wizard_id":"genome_orf_library"}' --json
nkl wizard-run --input '{"action":"pilot_one","wizard_id":"genome_orf_library","pilot_target":"dnaA"}' --json
```

### TOML Settings File

```toml
deterministic = true
seed = 0
dry_run = false
```

### MCP Tools

```json
{
  "tool": "wizard_run",
  "arguments": {
    "action": "run",
    "wizard_id": "pcr_primer",
    "inputs": {
      "construct_id": "active",
      "target_start": 100,
      "target_end": 750
    }
  }
}
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
