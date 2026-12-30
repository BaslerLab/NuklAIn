"""Built-in `ligation` DNA assembly tool package for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.tools.ligation.schema import (
    FragmentPlacement,
    InputModel,
    JunctionInfo,
    LigationFragmentSpec,
    OutputModel,
    SettingsModel,
)
from nuklain.tools.ligation.tool import SPEC, ends_compatible, execute

__all__ = [
    "FragmentPlacement",
    "InputModel",
    "JunctionInfo",
    "LigationFragmentSpec",
    "OutputModel",
    "SPEC",
    "SettingsModel",
    "ends_compatible",
    "execute",
]
