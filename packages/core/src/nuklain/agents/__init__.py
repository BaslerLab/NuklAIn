"""Declarative Markdown + YAML frontmatter agent registry and bwrap CLI runner.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.agents.doctor import (
    AgentDoctorCheck,
    AgentDoctorReport,
    diagnose_agent,
    diagnose_agent_sync,
    diagnose_all_agents,
)
from nuklain.agents.registry import (
    AgentFrontmatterError,
    AgentNotFoundError,
    AgentRegistry,
    get_default_agent_registry,
    load_agent_definition,
    parse_agent_markdown,
)
from nuklain.agents.runner import (
    AgentAuthRequired,
    CliAgentRunner,
    CliRunResult,
    CliStreamEvent,
    build_opencode_config_content,
    detect_auth_prompt,
    parse_cli_ndjson_line,
    strip_ansi_and_tui,
)
from nuklain.agents.schema import (
    AgentDefinition,
    AgentManifest,
    AgentStatusSummary,
    agent_status_summary,
    has_agy_credentials,
)

__all__ = [
    "AgentAuthRequired",
    "AgentDefinition",
    "AgentDoctorCheck",
    "AgentDoctorReport",
    "AgentFrontmatterError",
    "AgentManifest",
    "AgentNotFoundError",
    "AgentRegistry",
    "AgentStatusSummary",
    "CliAgentRunner",
    "CliRunResult",
    "CliStreamEvent",
    "agent_status_summary",
    "build_opencode_config_content",
    "detect_auth_prompt",
    "diagnose_agent",
    "diagnose_agent_sync",
    "diagnose_all_agents",
    "get_default_agent_registry",
    "has_agy_credentials",
    "load_agent_definition",
    "parse_agent_markdown",
    "parse_cli_ndjson_line",
    "strip_ansi_and_tui",
]
