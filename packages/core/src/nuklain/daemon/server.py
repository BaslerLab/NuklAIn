"""Persistent localhost HTTP/WebSocket daemon (`nuklain-daemon`) with bearer auth.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import os
import secrets
from collections.abc import Callable
from contextlib import suppress
from pathlib import Path

import uvicorn
from fastapi import FastAPI

from nuklain import ATTRIBUTION, __version__
from nuklain.agent.fred import FredAgent
from nuklain.agent.guards import build_compact_mcp_tools
from nuklain.daemon.net import bind_available_localhost_socket
from nuklain.daemon.routes import (
    _CURATED_DOCS_PAGES,
    AgentRunRequest,
    AgentSelectRequest,
    ConstructSyncRequest,
    DaemonState,
    FredCheckpointRequest,
    FredProfileSetRequest,
    FredRevertRequest,
    HistoryCheckoutRequest,
    HistoryPedigreeRequest,
    HistoryProtocolRequest,
    JournalRevertRequest,
    McpCallRequest,
    SequenceOpenRequest,
    SequenceSaveRequest,
    ToolInvokeRequest,
    WizardInvokeRequest,
    _build_daemon_wizard_registry,
    _build_demo_construct,
    _build_docs_catalog,
    _extract_bearer,
    _fallback_index_html,
    _has_examples_segment,
    _inject_bootstrap_html,
    _load_all_profiles,
    _open_base64_upload,
    _open_inline_sequence,
    _resolve_daemon_ui_config_dir,
    _resolve_safe_workspace_path,
    _sniff_inline_format,
    _sniff_upload_format,
    _workspace_file_ext,
    register_daemon_routes,
    remove_daemon_session_file,
    write_daemon_session_file,
)
from nuklain.registry.loader import ToolRegistry, get_default_registry
from nuklain.registry.recorder import ExecutionRecorder


def create_daemon_app(
    *,
    token: str | None = None,
    registry: ToolRegistry | None = None,
    recorder: ExecutionRecorder | None = None,
    workspace_root: Path | None = None,
    fred_agent_factory: Callable[..., FredAgent] | None = None,
    bootstrap_browser_token: bool = False,
) -> FastAPI:
    """Create the FastAPI localhost sidecar with ephemeral bearer-token protection."""
    ws = (workspace_root or Path(".")).resolve()
    active_registry = registry or get_default_registry()
    active_recorder = recorder or ExecutionRecorder(
        workspace_root=ws,
        registry=active_registry,
    )
    session_token = token or os.environ.get("NUKLAIN_DAEMON_TOKEN") or secrets.token_urlsafe(32)

    api = FastAPI(
        title="NuklAIn Sidecar Daemon",
        version=__version__,
        description=ATTRIBUTION,
    )
    DaemonState(
        api=api,
        ws=ws,
        active_registry=active_registry,
        active_recorder=active_recorder,
        session_token=session_token,
        fred_agent_factory=fred_agent_factory,
        bootstrap_browser_token=bootstrap_browser_token,
    )
    register_daemon_routes(api)
    return api


def main(
    host: str = "127.0.0.1",
    port: int = 8765,
    token: str | None = None,
) -> None:
    """Launch `nuklain-daemon` bound strictly to localhost with dynamic port fallback."""
    app = create_daemon_app(token=token)
    sock, actual_port = bind_available_localhost_socket(host, port)
    app.state.daemon_url = f"http://{host}:{actual_port}"
    try:
        config = uvicorn.Config(app, host=host, port=actual_port)
        server = uvicorn.Server(config)
        server.run(sockets=[sock])
    finally:
        with suppress(OSError):
            sock.close()


__all__ = [
    "AgentRunRequest",
    "AgentSelectRequest",
    "ConstructSyncRequest",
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
    "build_compact_mcp_tools",
    "create_daemon_app",
    "get_default_registry",
    "main",
    "remove_daemon_session_file",
    "write_daemon_session_file",
]
