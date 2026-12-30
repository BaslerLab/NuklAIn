"""Built-in `translate` tool package for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.tools.translate.codon_tables import (
    ASSIGNED_GENETIC_CODES,
    GENETIC_CODE_TABLES,
    GeneticCodeTable,
    get_genetic_code,
    normalize_start_codons,
)
from nuklain.tools.translate.schema import (
    InputModel,
    OutputModel,
    SettingsModel,
    TranslatedEntry,
    TranslateMode,
    ValidFrame,
    resolve_frames,
)
from nuklain.tools.translate.tool import SPEC, execute

__all__ = [
    "ASSIGNED_GENETIC_CODES",
    "GENETIC_CODE_TABLES",
    "GeneticCodeTable",
    "InputModel",
    "OutputModel",
    "SPEC",
    "SettingsModel",
    "TranslateMode",
    "TranslatedEntry",
    "ValidFrame",
    "execute",
    "get_genetic_code",
    "normalize_start_codons",
    "resolve_frames",
]
