# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Pydantic schemas for the ``protein_props`` tool."""

from __future__ import annotations

from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator

from nuklain.model.intervals import CircularInterval, MoleculeType, Strand, Topology
from nuklain.model.sequence import SequenceRecord
from nuklain.registry.spec import BaseToolSettings


class InputModel(BaseModel):
    """Input specification for polypeptide property and protease analysis."""

    model_config = ConfigDict(extra="forbid")

    record: SequenceRecord | None = None
    input_path: Path | None = None
    output_path: Path | None = None
    sequence: str | None = None
    topology: Topology | None = None
    molecule: MoleculeType | None = None
    interval: CircularInterval | None = None
    start: int | None = Field(default=None, ge=0)
    end: int | None = Field(default=None, ge=0)
    strand: Strand = 1
    cds_feature_id: str | None = None

    @field_validator("strand", mode="before")
    @classmethod
    def _coerce_strand(cls, value: object) -> object:
        if isinstance(value, str):
            stripped = value.strip().lstrip("+")
            if stripped in {"1", "-1"}:
                return int(stripped)
        return value


class SettingsModel(BaseToolSettings):
    """Configurable parameters for ``protein_props``."""

    ph: float = Field(default=7.0, ge=0.0, le=14.0)
    genetic_code: int = Field(default=1)
    translate_start_as_met: bool = True
    strip_terminal_stop: bool = True
    proteases: list[str] = Field(
        default_factory=lambda: ["TEV", "3C", "Thrombin", "Xa", "Trypsin"]
    )


class ProteaseSiteModel(BaseModel):
    """Predicted internal cleavage event."""

    model_config = ConfigDict(extra="forbid")

    protease: str
    cut_offset_0: int
    cut_offset_1: int
    p1_position_1: int
    recognition_start_0: int
    recognition_end_0: int
    recognition_seq: str
    p1_residue: str
    p1_prime_residue: str


class PeptideFragmentModel(BaseModel):
    """Predicted protease digestion fragment."""

    model_config = ConfigDict(extra="forbid")

    index: int
    start_0: int
    end_0: int
    start_1: int
    end_1: int
    length_aa: int
    sequence: str
    mw_avg_da: float
    mw_mono_da: float


class ProteaseDigestModel(BaseModel):
    """Single-protease digest summary."""

    model_config = ConfigDict(extra="forbid")

    protease: str
    cleavage_count: int
    cut_offsets_0: list[int]
    cut_offsets_1: list[int]
    fragments: list[PeptideFragmentModel]


class OutputModel(BaseModel):
    """Structured result emitted by ``protein_props``."""

    model_config = ConfigDict(extra="forbid")

    record_id: str
    source_molecule: MoleculeType
    translated_from_dna: bool
    cds_feature_id: str | None = None
    protein_sequence: str
    length_aa: int
    mw_avg_da: float
    mw_mono_da: float
    pi: float
    ph: float
    charge_at_ph: float
    eps_reduced: float
    eps_cystine: float
    abs_0_1_pct_reduced: float
    abs_0_1_pct_cystine: float
    gravy: float
    aromaticity: float
    aliphatic_index: float
    instability_index: float
    stability: Literal["stable", "unstable"]
    aa_counts: dict[str, int]
    aa_fractions: dict[str, float]
    cleavage_sites: list[ProteaseSiteModel]
    protease_digests: list[ProteaseDigestModel]
    combined_fragments: list[PeptideFragmentModel]
    output_path: Path | None = None
    warnings: list[str] = Field(default_factory=list)
