---
name: agy-pro
title: Antigravity Pro CLI
description: Deep-reasoning external Antigravity Pro CLI agent confined inside a subfolder `bwrap` sandbox with NuklAIn MCP attached.
driver: cli_agent
sandbox: bwrap
profile: null
api_key_env: null
binary: agy
bwrap_wrapper: scripts/agents/nkl-agy-bwrap.sh
agent_arg: antigravity-pro
attach_mcp: true
allow_dbus_keyring: false
workspace_mode: subfolder
subfolder: .nuklain/agent_work
timeout_s: 300.0
memory_max: 4G
cpu_quota: 400%
tools:
  - seq_inspect
  - seq_edit
  - convert
  - digest
  - enzyme_info
  - primer_design
  - pcr
  - soe_pcr
  - gibson
  - golden_gate
  - ligation
  - cloning_strategy
  - align
  - annotate
  - codon_optimize
  - connectors
  - render_figure
  - ui_control
  - wizard_run
  - campaign_run
  - workspace_ops
---

# Antigravity Pro (`agy-pro`)

External Antigravity Pro CLI worker launched inside `scripts/agents/nkl-agy-bwrap.sh` with strict subfolder workspace isolation (`.nuklain/agent_work`) and NuklAIn MCP tools attached.

## Tool Execution Rules

- Use the attached `nuklain` MCP tools directly (never shell `curl` to daemon HTTP routes).
- Open workspace files or standard plasmids into the UI in one call: `ui_control({"action": "open_construct", "path": "<filename_or_vector_id>"})`.
- Chain constructs by handle (`construct_id`/`product_id`): e.g. `primer_design` -> `pcr({"construct_id": ..., "fwd_primer": ..., "rev_primer": ..., "product_id": "amplicon"})` -> `digest({"enzymes": [...], "product_prefix": "cut"})` -> `ligation({"construct_ids": [...], "product_id": "clone"})` -> `convert({"construct_id": "clone", "output_path": "clone.dna", "to_format": "snapgene"})`.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
