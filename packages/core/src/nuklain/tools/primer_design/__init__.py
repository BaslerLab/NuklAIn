"""Built-in `primer_design` tool package for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.tools.primer_design.schema import (
    DesignedPrimer,
    InputModel,
    OutputModel,
    PrimerPairCandidate,
    SettingsModel,
)
from nuklain.tools.primer_design.thermo import (
    PolymerasePreset,
    PrimerThermoProfile,
    SecondaryStructureResult,
    calc_end_stability,
    calc_gc_percent,
    calc_hairpin,
    calc_heterodimer,
    calc_homodimer,
    calc_tm,
    calc_tm_pure_nn,
    evaluate_primer_thermo,
    load_polymerase_preset,
    load_polymerase_presets,
)
from nuklain.tools.primer_design.tool import SPEC, execute

__all__ = [
    "DesignedPrimer",
    "InputModel",
    "OutputModel",
    "PolymerasePreset",
    "PrimerPairCandidate",
    "PrimerThermoProfile",
    "SPEC",
    "SecondaryStructureResult",
    "SettingsModel",
    "calc_end_stability",
    "calc_gc_percent",
    "calc_hairpin",
    "calc_heterodimer",
    "calc_homodimer",
    "calc_tm",
    "calc_tm_pure_nn",
    "evaluate_primer_thermo",
    "execute",
    "load_polymerase_preset",
    "load_polymerase_presets",
]
