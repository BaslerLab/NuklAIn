"""Fred molecular biology AI copilot host (`nkl fred` & daemon WebSocket).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.agent.fred import (
    AssistantDoneEvent,
    ConstructCheckpoint,
    FredAgent,
    FredCheckpoint,
    FredEvent,
    JournalTxEvent,
    LLMProfile,
    MissingAPIKeyError,
    OpenedConstructSummary,
    ReasoningDeltaEvent,
    ThinkingDeltaEvent,
    ToolCallFinishedEvent,
    ToolCallStartedEvent,
    UICommandEvent,
    UISettingsUpdatedEvent,
    WorkspaceContext,
    build_openai_tools,
    build_system_message,
    hydrate_workspace_context,
    load_fred_system_prompt,
    load_llm_profile,
    resolve_api_key,
    revert_record,
    store_api_key_in_keyring,
)

__all__ = [
    "AssistantDoneEvent",
    "ConstructCheckpoint",
    "FredAgent",
    "FredCheckpoint",
    "FredEvent",
    "JournalTxEvent",
    "LLMProfile",
    "MissingAPIKeyError",
    "OpenedConstructSummary",
    "ReasoningDeltaEvent",
    "ThinkingDeltaEvent",
    "ToolCallFinishedEvent",
    "ToolCallStartedEvent",
    "UICommandEvent",
    "UISettingsUpdatedEvent",
    "WorkspaceContext",
    "build_openai_tools",
    "build_system_message",
    "hydrate_workspace_context",
    "load_fred_system_prompt",
    "load_llm_profile",
    "resolve_api_key",
    "revert_record",
    "store_api_key_in_keyring",
]
