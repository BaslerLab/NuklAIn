"""Circular- and strand-aware pairwise alignment, MSA, and Sanger/Nanopore plasmid verification (`align`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.tools.align.schema import (
    AlignMode,
    CdsImpact,
    CoverageGap,
    DoublePeakAlert,
    InputModel,
    MsaSummary,
    OutputModel,
    PairwiseResult,
    ReadAlignmentSummary,
    SettingsModel,
    VariantCall,
)
from nuklain.tools.align.tool import SPEC, execute

__all__ = [
    "AlignMode",
    "CdsImpact",
    "CoverageGap",
    "DoublePeakAlert",
    "InputModel",
    "MsaSummary",
    "OutputModel",
    "PairwiseResult",
    "ReadAlignmentSummary",
    "SPEC",
    "SettingsModel",
    "VariantCall",
    "execute",
]
