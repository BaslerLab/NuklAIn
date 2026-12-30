"""Multi-construct cloning campaign pipeline tool (`campaign_run`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.tools.campaign_run.schema import InputModel, OutputModel, SettingsModel
from nuklain.tools.campaign_run.tool import SPEC, execute

__all__ = [
    "SPEC",
    "InputModel",
    "OutputModel",
    "SettingsModel",
    "execute",
]
