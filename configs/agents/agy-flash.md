---
name: agy-flash
title: Antigravity Flash CLI
description: Fast external Antigravity CLI agent confined inside a subfolder `bwrap` sandbox with NuklAIn MCP attached.
driver: cli_agent
sandbox: bwrap
profile: null
api_key_env: null
binary: agy
bwrap_wrapper: scripts/agents/nkl-agy-bwrap.sh
agent_arg: antigravity-flash
attach_mcp: true
allow_dbus_keyring: false
workspace_mode: subfolder
subfolder: .nuklain/agent_work
timeout_s: 180.0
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
  - workspace_ops
---

# Antigravity Flash (`agy-flash`)

External Antigravity Flash CLI worker launched inside `scripts/agents/nkl-agy-bwrap.sh` with subfolder containment (`.nuklain/agent_work`), isolated `$HOME` and `/tmp`, optional `systemd-run --user` cgroup caps, and NuklAIn MCP connectivity.

## Tool Execution Rules

- Use the attached `nuklain` MCP tools directly (never shell `curl` to daemon HTTP routes).
- Open workspace files or standard plasmids into the UI in one call: `ui_control({"action": "open_construct", "path": "<filename_or_vector_id>"})`.
- Use exact schema keys (`primer_design`, `pcr` `fwd_primer`/`rev_primer`/`product_id`, `digest` `enzymes`/`product_prefix`, `ligation` `construct_ids`/`product_id`, `convert` `output_path`/`to_format`) and never inline DNA `> 120` bp.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
