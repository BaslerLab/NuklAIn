"""Built-in `annotate` tool package for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.tools.annotate.schema import (
    AnnotationHit,
    InputModel,
    OutputModel,
    SettingsModel,
)
from nuklain.tools.annotate.tool import SPEC, execute

__all__ = [
    "AnnotationHit",
    "InputModel",
    "OutputModel",
    "SPEC",
    "SettingsModel",
    "execute",
]
