---
name: opencode-scicore
title: OpenCode SciCORE CLI
description: OpenCode CLI agent targeting SciCORE cluster inference inside a subfolder `bwrap` sandbox with NuklAIn MCP attached.
driver: cli_agent
sandbox: bwrap
profile: null
api_key_env: LLM_PLATFORM_API_KEY
binary: opencode
bwrap_wrapper: scripts/agents/nkl-opencode-bwrap.sh
agent_arg: opencode-scicore
attach_mcp: true
workspace_mode: subfolder
subfolder: .nuklain/agent_work
timeout_s: 240.0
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

# OpenCode SciCORE (`opencode-scicore`)

OpenCode CLI agent targeting SciCORE cluster endpoints inside `scripts/agents/nkl-opencode-bwrap.sh`, forwarding `LLM_PLATFORM_API_KEY` and `NUKLAIN_*` into an isolated `bwrap` workspace with NuklAIn MCP injected into project `opencode.json`.

## Tool Execution Rules

- Use the attached `nuklain` MCP tools directly (never shell `curl` to daemon HTTP routes).
- Open workspace files or standard plasmids into the UI in one call: `ui_control({"action": "open_construct", "path": "<filename_or_vector_id>"})`.
- Pass exact parameter names only (`construct_id`, `fwd_primer`/`rev_primer` on `pcr`, `enzymes` on `digest`/`enzyme_info`, `operation` on `seq_edit`, `to_format` on `convert`) and chain `product_id` handles without typing raw DNA `> 120` bp.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
