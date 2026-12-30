"""Built-in declarative wizard runner tool (`wizard_run`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from nuklain.tools.wizard_run.schema import (
    WizardAction,
    WizardRunInput,
    WizardRunOutput,
    WizardRunSettings,
)
from nuklain.tools.wizard_run.tool import SPEC, execute

__all__ = [
    "SPEC",
    "WizardAction",
    "WizardRunInput",
    "WizardRunOutput",
    "WizardRunSettings",
    "execute",
]
