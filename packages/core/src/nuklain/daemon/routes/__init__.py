"""Modular FastAPI route groups and shared state for `nuklain-daemon`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from fastapi import FastAPI

from nuklain.daemon.routes._deps import (
    DaemonState,
    _build_daemon_wizard_registry,
    _extract_bearer,
    _has_examples_segment,
    _resolve_daemon_ui_config_dir,
    _resolve_safe_workspace_path,
    get_daemon_state,
    get_ws_daemon_state,
    remove_daemon_session_file,
    require_bearer,
    require_bearer_or_query_token,
    write_daemon_session_file,
)
from nuklain.daemon.routes.agents_enzymes import (
    AgentRunRequest,
    AgentSelectRequest,
)
from nuklain.daemon.routes.agents_enzymes import (
    router as agents_enzymes_router,
)
from nuklain.daemon.routes.files_sequences import (
    ConstructSyncRequest,
    HistoryCheckoutRequest,
    HistoryPedigreeRequest,
    HistoryProtocolRequest,
    SequenceOpenRequest,
    SequenceSaveRequest,
    _build_demo_construct,
    _fallback_index_html,
    _inject_bootstrap_html,
    _open_base64_upload,
    _open_inline_sequence,
    _sniff_inline_format,
    _sniff_upload_format,
    _workspace_file_ext,
)
from nuklain.daemon.routes.files_sequences import (
    router as files_sequences_router,
)
from nuklain.daemon.routes.fred_ws import (
    FredCheckpointRequest,
    FredProfileSetRequest,
    FredRevertRequest,
    _load_all_profiles,
)
from nuklain.daemon.routes.fred_ws import (
    router as fred_ws_router,
)
from nuklain.daemon.routes.tools_mcp import (
    _CURATED_DOCS_PAGES,
    McpCallRequest,
    ToolInvokeRequest,
    _build_docs_catalog,
)
from nuklain.daemon.routes.tools_mcp import (
    router as tools_mcp_router,
)
from nuklain.daemon.routes.wizards_journal import (
    JournalRevertRequest,
    WizardInvokeRequest,
)
from nuklain.daemon.routes.wizards_journal import (
    router as wizards_journal_router,
)


def register_daemon_routes(api: FastAPI) -> None:
    """Attach all modular daemon APIRouters to a FastAPI application."""
    api.include_router(files_sequences_router)
    api.include_router(tools_mcp_router)
    api.include_router(wizards_journal_router)
    api.include_router(agents_enzymes_router)
    api.include_router(fred_ws_router)


__all__ = [
    "AgentRunRequest",
    "AgentSelectRequest",
    "ConstructSyncRequest",
    "DaemonState",
    "FredCheckpointRequest",
    "FredProfileSetRequest",
    "FredRevertRequest",
    "HistoryCheckoutRequest",
    "HistoryPedigreeRequest",
    "HistoryProtocolRequest",
    "JournalRevertRequest",
    "McpCallRequest",
    "SequenceOpenRequest",
    "SequenceSaveRequest",
    "ToolInvokeRequest",
    "WizardInvokeRequest",
    "_CURATED_DOCS_PAGES",
    "_build_daemon_wizard_registry",
    "_build_demo_construct",
    "_build_docs_catalog",
    "_extract_bearer",
    "_fallback_index_html",
    "_has_examples_segment",
    "_inject_bootstrap_html",
    "_load_all_profiles",
    "_open_base64_upload",
    "_open_inline_sequence",
    "_resolve_daemon_ui_config_dir",
    "_resolve_safe_workspace_path",
    "_sniff_inline_format",
    "_sniff_upload_format",
    "_workspace_file_ext",
    "agents_enzymes_router",
    "files_sequences_router",
    "fred_ws_router",
    "get_daemon_state",
    "get_ws_daemon_state",
    "register_daemon_routes",
    "remove_daemon_session_file",
    "require_bearer",
    "require_bearer_or_query_token",
    "tools_mcp_router",
    "wizards_journal_router",
    "write_daemon_session_file",
]
