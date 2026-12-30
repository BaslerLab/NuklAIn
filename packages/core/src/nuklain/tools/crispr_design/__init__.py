"""Built-in `crispr_design` tool package for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.tools.crispr_design.schema import (
    AnnealedOligoPair,
    CloningEnzyme,
    GuideCandidate,
    HdrArms,
    InputModel,
    LocalMismatchCounts,
    OutputModel,
    PamDefinition,
    PamSide,
    SettingsModel,
)
from nuklain.tools.crispr_design.tool import (
    SPEC,
    execute,
    load_pam_presets,
    resolve_pam_definition,
)

__all__ = [
    "AnnealedOligoPair",
    "CloningEnzyme",
    "GuideCandidate",
    "HdrArms",
    "InputModel",
    "LocalMismatchCounts",
    "OutputModel",
    "PamDefinition",
    "PamSide",
    "SPEC",
    "SettingsModel",
    "execute",
    "load_pam_presets",
    "resolve_pam_definition",
]
