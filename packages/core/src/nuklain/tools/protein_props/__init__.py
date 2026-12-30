# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Polypeptide physicochemical property and protease cleavage tool."""

from __future__ import annotations

from nuklain.tools.protein_props.schema import InputModel, OutputModel, SettingsModel
from nuklain.tools.protein_props.tool import SPEC, execute

__all__ = ["SPEC", "InputModel", "OutputModel", "SettingsModel", "execute"]
