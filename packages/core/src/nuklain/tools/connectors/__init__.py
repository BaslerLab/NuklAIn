"""External biological database and BLAST connectors (`connectors` / CLI `fetch`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.tools.connectors.schema import (
    BlastHit,
    InputModel,
    OutputModel,
    SettingsModel,
)
from nuklain.tools.connectors.tool import SPEC, execute, use_http_transport

__all__ = [
    "BlastHit",
    "InputModel",
    "OutputModel",
    "SPEC",
    "SettingsModel",
    "execute",
    "use_http_transport",
]
