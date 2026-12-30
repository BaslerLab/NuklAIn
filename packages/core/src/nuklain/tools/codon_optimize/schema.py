"""Pydantic input, settings, and output schemas for the `codon_optimize` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, Field, field_validator, model_validator

from nuklain.model.sequence import SequenceRecord
from nuklain.registry.spec import BaseToolSettings
from nuklain.tools.translate.codon_tables import get_genetic_code

ActorType = Literal["user", "agent", "pipeline"]
HostOrganism = Literal["ecoli_k12", "human", "s_cerevisiae", "cho", "insect_sf9"]
HostOrganismInput = Literal["ecoli_k12", "human", "s_cerevisiae", "cho", "insect_sf9", "yeast_sc"]

HOST_ALIASES: dict[str, HostOrganism] = {
    "ecoli_k12": "ecoli_k12",
    "ecoli": "ecoli_k12",
    "e_coli": "ecoli_k12",
    "escherichia_coli": "ecoli_k12",
    "human": "human",
    "homo_sapiens": "human",
    "hsapiens": "human",
    "s_cerevisiae": "s_cerevisiae",
    "yeast_sc": "s_cerevisiae",
    "yeast": "s_cerevisiae",
    "saccharomyces_cerevisiae": "s_cerevisiae",
    "cho": "cho",
    "cricetulus_griseus": "cho",
    "hamster_cho": "cho",
    "insect_sf9": "insect_sf9",
    "sf9": "insect_sf9",
    "spodoptera_frugiperda": "insect_sf9",
    "insect": "insect_sf9",
}


def normalize_host_organism(raw: str) -> HostOrganism:
    """Resolve canonical host key or alias (e.g. `yeast_sc` -> `s_cerevisiae`)."""
    cleaned = raw.strip().lower().replace("-", "_").replace(" ", "_")
    canonical = HOST_ALIASES.get(cleaned)
    if canonical is None:
        supported = ", ".join(("ecoli_k12", "human", "s_cerevisiae", "cho", "insect_sf9"))
        raise ValueError(
            f"Unsupported host_organism `{raw}`. Supported hosts: {supported} (alias: yeast_sc)."
        )
    return canonical


def _coerce_str_list(value: Any) -> list[str]:
    if value is None or value == "":
        return []
    if isinstance(value, str):
        return [tok.strip() for tok in re.split(r"[,;\s]+", value.strip()) if tok.strip()]
    if isinstance(value, (list, tuple)):
        out: list[str] = []
        for item in value:
            text = str(item).strip()
            if text:
                for tok in re.split(r"[,;\s]+", text):
                    if tok.strip():
                        out.append(tok.strip())
        return out
    raise ValueError(f"Expected list or comma-delimited string, got {type(value).__name__}.")


class InputModel(BaseModel):
    """Inputs for multi-host CDS codon optimization and protein back-translation."""

    record: SequenceRecord | None = Field(
        default=None,
        description="In-memory DNA or protein SequenceRecord.",
    )
    input_path: Path | None = Field(
        default=None,
        description="Input sequence file (.nkl, .gb, .fasta, .faa).",
    )
    sequence: str | None = Field(
        default=None,
        description="Raw DNA CDS or protein AA string.",
    )
    protein_sequence: str | None = Field(
        default=None,
        description="Explicit amino-acid sequence for back-translation.",
    )
    cds_feature: str | None = Field(
        default=None,
        description="Optional CDS feature ID or label.",
    )
    host_organism: HostOrganismInput = Field(
        default="ecoli_k12",
        description="Target expression host (ecoli_k12, human, s_cerevisiae, cho, insect_sf9).",
    )
    genetic_code: int | None = Field(
        default=None,
        description="NCBI genetic code ID (default 11 for ecoli_k12, 1 otherwise).",
    )
    avoid_enzymes: list[str] = Field(
        default_factory=list,
        description="REBASE restriction enzyme names to eliminate.",
    )
    avoid_motifs: list[str] = Field(
        default_factory=list,
        description="Explicit IUPAC DNA motifs to avoid.",
    )
    max_homopolymer_bp: int = Field(
        default=5,
        ge=3,
        le=20,
        description="Maximum allowed identical base run length (bp).",
    )
    gc_window_bp: int = Field(
        default=30,
        ge=9,
        le=300,
        description="Sliding GC window width (bp).",
    )
    gc_min_pct: float = Field(
        default=30.0,
        ge=0.0,
        le=100.0,
        description="Minimum sliding window GC%.",
    )
    gc_max_pct: float = Field(
        default=70.0,
        ge=0.0,
        le=100.0,
        description="Maximum sliding window GC%.",
    )
    preserve_terminal_stop: bool = Field(
        default=True,
        description="Preserve terminal stop codon if present.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional output path (.nkl, .gb, .fasta).",
    )
    actor: ActorType = Field(
        default="user",
        description="Provenance actor for HistoryNode.",
    )

    @field_validator("host_organism", mode="before")
    @classmethod
    def _validate_host(cls, value: Any) -> HostOrganism:
        if not isinstance(value, str):
            raise ValueError("`host_organism` must be a string.")
        return normalize_host_organism(value)

    @field_validator("genetic_code")
    @classmethod
    def _validate_genetic_code(cls, value: int | None) -> int | None:
        if value is not None:
            get_genetic_code(value)
        return value

    @field_validator("avoid_enzymes", "avoid_motifs", mode="before")
    @classmethod
    def _validate_string_lists(cls, value: Any) -> list[str]:
        return _coerce_str_list(value)

    @model_validator(mode="after")
    def _validate_gc_bounds(self) -> InputModel:
        if self.gc_min_pct > self.gc_max_pct:
            raise ValueError(
                f"`gc_min_pct` ({self.gc_min_pct}) must be <= `gc_max_pct` ({self.gc_max_pct})."
            )
        return self


class SettingsModel(BaseToolSettings):
    """Deterministic optimization controls for `codon_optimize`."""

    max_repair_passes: int = Field(
        default=250,
        ge=10,
        le=5000,
        description="Maximum repair iterations for forbidden motifs, homopolymers, and GC windows.",
    )
    min_cai_weight: float = Field(
        default=0.01,
        ge=0.001,
        le=1.0,
        description="Minimum codon weight floor used in geometric-mean CAI calculation.",
    )
    enforce_atg_start: bool = Field(
        default=True,
        description="Standardize recognized initiation codons to canonical ATG.",
    )


class LiabilitySpan(BaseModel):
    """Unresolved sequence liability remaining after optimization."""

    kind: Literal["restriction_site", "avoid_motif", "homopolymer", "gc_window"] = Field(
        description="Liability category."
    )
    start: int = Field(description="0-based inclusive start coordinate within optimized CDS.")
    end: int = Field(description="0-based exclusive end coordinate within optimized CDS.")
    detail: str = Field(description="Human-readable motif, homopolymer, or GC window description.")


class OutputModel(BaseModel):
    """Structured codon optimization output with CAI/GC metrics and optional updated record."""

    optimized_sequence: str = Field(description="Optimized DNA coding sequence (5'->3').")
    amino_acid_sequence: str = Field(description="Preserved translated amino acid sequence.")
    host_organism: HostOrganism = Field(description="Canonical target host organism ID.")
    genetic_code: int = Field(description="Applied NCBI genetic code table ID.")
    cai_before: float | None = Field(
        default=None,
        description="Host CAI of input DNA CDS (None for protein back-translation).",
    )
    cai_after: float = Field(description="Host CAI of optimized DNA CDS.")
    gc_percent_before: float | None = Field(
        default=None,
        description="Overall GC% of input DNA CDS (None for protein back-translation).",
    )
    gc_percent_after: float = Field(description="Overall GC% of optimized DNA CDS.")
    gc_window_min_pct: float = Field(description="Minimum GC% across sliding `gc_window_bp` windows.")
    gc_window_max_pct: float = Field(description="Maximum GC% across sliding `gc_window_bp` windows.")
    synonymous_codons_changed: int = Field(
        description="Number of codons modified relative to input DNA CDS (0 for protein input)."
    )
    forbidden_sites_removed: int = Field(
        description="Number of forbidden restriction/motif/homopolymer spans eliminated."
    )
    remaining_liabilities: list[LiabilitySpan] = Field(
        default_factory=list,
        description="Remaining restriction sites, motifs, homopolymers, or out-of-range GC windows.",
    )
    output_record: SequenceRecord | None = Field(
        default=None,
        description="Updated SequenceRecord with immutable HistoryNode when DNA record/path was supplied.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Saved output file path when `output_path` was supplied.",
    )
    warnings: list[str] = Field(
        default_factory=list,
        description="Deterministic biological or constraint warnings.",
    )
