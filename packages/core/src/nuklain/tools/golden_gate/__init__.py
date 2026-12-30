# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Golden Gate Type IIS DNA assembly tool package for NuklAIn."""

from __future__ import annotations

from nuklain.tools.golden_gate.schema import (
    DomesticationSuggestion,
    GoldenGateFragmentPlacement,
    GoldenGateFragmentSpec,
    GoldenGateJunctionInfo,
    InputModel,
    InternalSiteInfo,
    OutputModel,
    SettingsModel,
)
from nuklain.tools.golden_gate.tool import SPEC, execute

__all__ = [
    "DomesticationSuggestion",
    "GoldenGateFragmentPlacement",
    "GoldenGateFragmentSpec",
    "GoldenGateJunctionInfo",
    "InputModel",
    "InternalSiteInfo",
    "OutputModel",
    "SPEC",
    "SettingsModel",
    "execute",
]
