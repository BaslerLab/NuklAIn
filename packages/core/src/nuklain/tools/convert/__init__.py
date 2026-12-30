"""Built-in `convert` tool package for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.tools.convert.schema import InputModel, OutputModel, SettingsModel
from nuklain.tools.convert.tool import SPEC, execute

__all__ = ["InputModel", "OutputModel", "SPEC", "SettingsModel", "execute"]
