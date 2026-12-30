"""Pydantic v2 input, settings, and output models for `example_gc_window`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path

from nuklain.model.intervals import Topology
from nuklain.registry.spec import BaseToolSettings
from pydantic import BaseModel, Field, model_validator


class GcWindowInput(BaseModel):
    """Input sequence or file path for sliding-window GC content computation."""

    sequence: str | None = Field(
        default=None,
        description="Raw DNA or RNA nucleotide sequence string.",
    )
    input_file: Path | None = Field(
        default=None,
        description="Optional path to a sequence file (`.nkl`, `.fa`, `.gb`, etc.).",
    )
    topology: Topology | None = Field(
        default=None,
        description="Explicit sequence topology (`linear` or `circular`).",
    )

    @model_validator(mode="after")
    def _validate_source(self) -> GcWindowInput:
        if self.sequence is None and self.input_file is None:
            raise ValueError("Provide either `sequence` or `input_file`.")
        if self.sequence is not None and not "".join(self.sequence.split()):
            raise ValueError("`sequence` must not be empty.")
        return self


class GcWindowSettings(BaseToolSettings):
    """Deterministic sliding-window parameters for GC fraction calculation."""

    window_size: int = Field(
        default=20,
        ge=1,
        description="Sliding window width in base pairs (bp).",
    )
    step: int = Field(
        default=1,
        ge=1,
        description="Step offset between consecutive window starts (bp).",
    )
    circular: bool = Field(
        default=False,
        description="Wrap windows seamlessly across position 0 when `topology` is not explicitly set.",
    )
    precision: int = Field(
        default=6,
        ge=1,
        le=12,
        description="Decimal rounding precision for GC fractions.",
    )


class GcWindowPoint(BaseModel):
    """One 0-based half-open `[start, end)` sliding-window GC measurement."""

    start: int
    end: int
    gc_fraction: float


class GcWindowOutput(BaseModel):
    """Deterministic summary and window series emitted by `example_gc_window`."""

    sequence_length: int
    topology: Topology
    overall_gc: float
    window_count: int
    min_gc: float
    max_gc: float
    windows: list[GcWindowPoint]
