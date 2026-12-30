"""CLI entrypoint package for NuklAIn (`nkl` / `nuklain`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.cli.app import create_app, main
from nuklain.cli.auto_typer import build_tool_command, mount_tool_command

__all__ = ["build_tool_command", "create_app", "main", "mount_tool_command"]
