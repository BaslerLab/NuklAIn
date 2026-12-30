"""Built-in UI layout, selection, wizard, and settings control tool (`ui_control`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.tools.ui_control.schema import (
    UIControlAction,
    UIControlInput,
    UIControlOutput,
    UIControlSettings,
)
from nuklain.tools.ui_control.tool import SPEC, execute

__all__ = [
    "SPEC",
    "UIControlAction",
    "UIControlInput",
    "UIControlOutput",
    "UIControlSettings",
    "execute",
]
