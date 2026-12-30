"""Built-in `soe_pcr` (Splicing by Overlap Extension PCR) tool package.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.tools.soe_pcr.schema import (
    InputModel,
    OutputModel,
    SettingsModel,
    SoeFragmentSpec,
    SoeFrameCheck,
    SoeJunctionSpec,
    SoePrimerSpec,
    SoeStage1Amplicon,
)
from nuklain.tools.soe_pcr.tool import SPEC, execute

__all__ = [
    "InputModel",
    "OutputModel",
    "SPEC",
    "SettingsModel",
    "SoeFragmentSpec",
    "SoeFrameCheck",
    "SoeJunctionSpec",
    "SoePrimerSpec",
    "SoeStage1Amplicon",
    "execute",
]
