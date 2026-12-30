"""FastMCP (`MCPServer`) interface exposing NuklAIn tools, docs, and logs.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.mcp.server import create_mcp_server

__all__ = ["create_mcp_server"]
