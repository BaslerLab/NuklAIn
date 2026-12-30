"""Example sliding-window GC fraction plugin (`example_gc_window`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from plugins.example_gc_window.schema import (
    GcWindowInput,
    GcWindowOutput,
    GcWindowPoint,
    GcWindowSettings,
)
from plugins.example_gc_window.tool import SPEC, execute

__all__ = [
    "SPEC",
    "GcWindowInput",
    "GcWindowOutput",
    "GcWindowPoint",
    "GcWindowSettings",
    "execute",
]
