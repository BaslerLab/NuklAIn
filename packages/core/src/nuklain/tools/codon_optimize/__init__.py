"""Built-in `codon_optimize` tool package for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.tools.codon_optimize.schema import (
    HOST_ALIASES,
    HostOrganism,
    InputModel,
    LiabilitySpan,
    OutputModel,
    SettingsModel,
    normalize_host_organism,
)
from nuklain.tools.codon_optimize.tool import (
    SPEC,
    HostCodonTable,
    OptimizationCoreResult,
    calc_cai,
    execute,
    load_host_codon_table,
    optimize_cds_sequence,
)

__all__ = [
    "HOST_ALIASES",
    "HostCodonTable",
    "HostOrganism",
    "InputModel",
    "LiabilitySpan",
    "OptimizationCoreResult",
    "OutputModel",
    "SPEC",
    "SettingsModel",
    "calc_cai",
    "execute",
    "load_host_codon_table",
    "normalize_host_organism",
    "optimize_cds_sequence",
]
