"""Built-in sandboxed workspace I/O and ChangeJournal operations tool (`workspace_ops`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.tools.workspace_ops.schema import (
    WorkspaceAction,
    WorkspaceOpsInput,
    WorkspaceOpsOutput,
    WorkspaceOpsSettings,
)
from nuklain.tools.workspace_ops.tool import SPEC, execute

__all__ = [
    "SPEC",
    "WorkspaceAction",
    "WorkspaceOpsInput",
    "WorkspaceOpsOutput",
    "WorkspaceOpsSettings",
    "execute",
]
