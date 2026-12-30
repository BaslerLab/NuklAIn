# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Pydantic schemas for the NuklAIn Gibson & homology assembly tool."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from nuklain.model import Feature, MoleculeType, SequenceRecord, Topology
from nuklain.registry.spec import BaseToolSettings
from nuklain.tools.primer_design.thermo import SaltCorrection, TmMethod

ActorType = Literal["user", "agent", "pipeline"]


class GibsonFragmentSpec(BaseModel):
    """Normalized specification for a single DNA fragment input to Gibson assembly."""

    model_config = ConfigDict(extra="forbid")

    id: str | None = Field(
        default=None,
        description="Optional identifier override for this fragment.",
    )
    name: str | None = Field(
        default=None,
        description="Optional human-readable fragment name.",
    )
    sequence: str | None = Field(
        default=None,
        description="Raw nucleotide sequence when not supplying a record or path.",
    )
    topology: Topology = Field(
        default="linear",
        description="Topology of raw sequence input ('linear' or 'circular').",
    )
    molecule: MoleculeType = Field(
        default="DNA",
        description="Molecule type of the input fragment.",
    )
    features: list[Feature] = Field(
        default_factory=list,
        description="Features carried on a raw fragment input.",
    )
    record: SequenceRecord | None = Field(
        default=None,
        description="Full SequenceRecord supplying sequence, features, and history DAG.",
    )
    input_path: Path | None = Field(
        default=None,
        description="Path to a sequence file (GenBank, FASTA, or .nkl).",
    )
    notes: str = Field(
        default="",
        description="Optional notes attached to the input fragment.",
    )
    part_kind: Literal["dsdna", "pcr", "gblock", "ssdna_oligo"] = Field(
        default="dsdna",
        description="Physical DNA input class (`dsdna`, `pcr`, `gblock`, or `ssdna_oligo` single-stranded bridging oligo).",
    )

    @model_validator(mode="before")
    @classmethod
    def _coerce_input(cls, data: Any) -> Any:
        if isinstance(data, SequenceRecord):
            return {
                "record": data,
                "id": data.id,
                "name": data.name,
                "topology": data.topology,
                "molecule": data.molecule,
                "sequence": data.sequence_str(),
                "features": list(data.current.features),
            }
        if isinstance(data, Path):
            return {"input_path": data}
        if isinstance(data, str):
            return {"sequence": data}
        if isinstance(data, BaseModel) and not isinstance(data, cls):
            rec = getattr(data, "record", None)
            if isinstance(rec, SequenceRecord):
                return {
                    "record": rec,
                    "id": rec.id,
                    "name": rec.name,
                    "topology": rec.topology,
                    "molecule": rec.molecule,
                    "sequence": rec.sequence_str(),
                    "features": list(rec.current.features),
                }
        return data


class InputModel(BaseModel):
    """Inputs for Gibson & terminal homology assembly."""

    model_config = ConfigDict(extra="forbid")

    fragments: list[GibsonFragmentSpec] = Field(
        default_factory=list,
        description="Ordered/unordered DNA fragment specifications (records, dicts, paths, or sequences).",
    )
    records: list[SequenceRecord] = Field(
        default_factory=list,
        description="SequenceRecord objects to assemble.",
    )
    input_paths: list[Path] = Field(
        default_factory=list,
        description="Paths to input sequence files (GenBank, FASTA, or .nkl).",
    )
    sequences: list[str] = Field(
        default_factory=list,
        description="Raw DNA fragment sequences when assembling from bare strings.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional output file path to write the assembled SequenceRecord.",
    )
    product_id: str | None = Field(
        default=None,
        description="Optional identifier for the assembled construct.",
    )
    product_name: str | None = Field(
        default=None,
        description="Optional human-readable name for the assembled construct.",
    )
    actor: ActorType = Field(
        default="user",
        description="History attribution actor ('user', 'agent', or 'pipeline').",
    )

    @field_validator("input_paths", mode="before")
    @classmethod
    def _coerce_input_paths(cls, value: Any) -> list[Path]:
        if value is None:
            return []
        if isinstance(value, str):
            parts = [part.strip() for part in value.split(",") if part.strip()]
            return [Path(part) for part in parts]
        if isinstance(value, Path):
            return [Path(part.strip()) for part in str(value).split(",") if part.strip()]
        return [Path(part.strip()) for item in value for part in str(item).split(",") if part.strip()]

    @field_validator("sequences", mode="before")
    @classmethod
    def _coerce_sequences(cls, value: Any) -> list[str]:
        if value is None:
            return []
        if isinstance(value, str):
            return [part.strip() for part in value.split(",") if part.strip()]
        return [part.strip() for item in value for part in str(item).split(",") if part.strip()]


class SettingsModel(BaseToolSettings):
    """User-configurable parameters for Gibson & homology assembly."""

    min_overlap_bp: int = Field(
        default=20,
        ge=4,
        le=1000,
        description="Minimum terminal exact homology overlap length (bp) between joined fragments.",
    )
    max_overlap_bp: int = Field(
        default=80,
        ge=4,
        le=2000,
        description="Maximum terminal exact homology overlap length (bp) considered at each junction.",
    )
    circular_output: bool = Field(
        default=True,
        description="Assemble fragments into a closed circular construct (True) or a linear molecule (False).",
    )
    allow_flip: bool = Field(
        default=True,
        description="Allow reverse-complementing fragments to achieve valid terminal overlap junctions.",
    )
    design_primers: bool = Field(
        default=False,
        description="Design PCR amplification primers with Gibson homology tails for each fragment.",
    )
    target_tm: float = Field(
        default=60.0,
        gt=0.0,
        le=100.0,
        description="Target melting temperature (°C) for the template-binding core of designed primers.",
    )
    polymerase: str = Field(
        default="Q5",
        description="Polymerase salt preset from configs/cloning_standards/polymerases.toml.",
    )
    tm_method: TmMethod = Field(
        default="santalucia1998",
        description="Nearest-neighbor thermodynamic Tm model for primer core design.",
    )
    salt_correction: SaltCorrection = Field(
        default="owczarzy2008",
        description="Monovalent/divalent salt correction model for primer Tm calculation.",
    )
    min_primer_len: int = Field(
        default=18,
        ge=10,
        le=60,
        description="Minimum template-binding primer length (nt) before homology tail addition.",
    )
    max_primer_len: int = Field(
        default=32,
        ge=10,
        le=80,
        description="Maximum template-binding primer length (nt) before homology tail addition.",
    )
    check_frame: bool = Field(
        default=False,
        description="Validate translation reading frames of all CDS features on the assembled construct.",
    )
    require_frame_ok: bool = Field(
        default=False,
        description="Raise BiologicalFailureError if check_frame detects an invalid or interrupted CDS.",
    )
    inherit_features: bool = Field(
        default=True,
        description="Remap non-terminal features from input fragments onto the assembled construct.",
    )
    genetic_code: int = Field(
        default=1,
        ge=1,
        description="NCBI translation table ID used when check_frame is enabled.",
    )
    allow_internal_stops: bool = Field(
        default=False,
        description="Treat internal stop codons inside CDS features as permissible during frame checking.",
    )

    @model_validator(mode="after")
    def _validate_bounds(self) -> SettingsModel:
        if self.min_overlap_bp > self.max_overlap_bp:
            raise ValueError(
                f"min_overlap_bp ({self.min_overlap_bp}) must be <= max_overlap_bp ({self.max_overlap_bp})."
            )
        if self.min_primer_len > self.max_primer_len:
            raise ValueError(
                f"min_primer_len ({self.min_primer_len}) must be <= max_primer_len ({self.max_primer_len})."
            )
        return self


class GibsonFragmentPlacement(BaseModel):
    """Placement coordinates of an input fragment in the assembled Gibson construct."""

    model_config = ConfigDict(extra="forbid")

    input_index: int
    fragment_id: str
    orientation: Literal[1, -1]
    input_length_bp: int
    assembled_start: int
    assembled_end: int
    trimmed_right_overlap_bp: int


class GibsonJunctionInfo(BaseModel):
    """Details of an overlap junction between two consecutive fragments."""

    model_config = ConfigDict(extra="forbid")

    left_fragment_index: int
    left_fragment_id: str
    right_fragment_index: int
    right_fragment_id: str
    overlap_seq: str
    overlap_bp: int
    assembled_start: int
    assembled_end: int
    bridged_by_primers: bool = False
    overlap_tm_c: float | None = Field(
        default=None,
        description="Predicted melting temperature (C) of this overlap junction under reaction salt.",
    )
    overlap_hairpin_tm_c: float | None = Field(
        default=None,
        description="Max predicted hairpin Tm (C) on top/bottom ssDNA overhang strands at this junction.",
    )
    overlap_hairpin_dg_kcal: float | None = Field(
        default=None,
        description="Most stable predicted ssDNA overhang hairpin delta-G at 50 C (kcal/mol).",
    )


class GibsonPrimerPair(BaseModel):
    """PCR primer pair with Gibson homology tails designed for one input fragment."""

    model_config = ConfigDict(extra="forbid")

    fragment_index: int
    fragment_id: str
    forward_name: str
    forward_seq: str
    forward_binding_seq: str
    forward_tail_seq: str
    forward_binding_tm_c: float
    forward_full_tm_c: float
    forward_gc_percent: float
    forward_hairpin_tm_c: float | None = None
    reverse_name: str
    reverse_seq: str
    reverse_binding_seq: str
    reverse_tail_seq: str
    reverse_binding_tm_c: float
    reverse_full_tm_c: float
    reverse_gc_percent: float
    reverse_hairpin_tm_c: float | None = None
    heterodimer_tm_c: float | None = None
    amplicon_length_bp: int


class GibsonFrameCheck(BaseModel):
    """Reading-frame validation summary for one CDS feature in the assembled product."""

    model_config = ConfigDict(extra="forbid")

    feature_id: str
    label: str
    start: int
    end: int
    strand: Literal[1, -1]
    length_bp: int
    multiple_of_three: bool
    has_start_codon: bool
    has_terminal_stop: bool
    internal_stop_count: int
    protein_preview: str
    ok: bool
    issues: list[str] = Field(default_factory=list)


class OutputModel(BaseModel):
    """Result payload returned by the Gibson assembly tool."""

    model_config = ConfigDict(extra="forbid")

    record: SequenceRecord
    topology: Topology
    length_bp: int
    fragment_order: list[int]
    orientations: list[Literal[1, -1]]
    placements: list[GibsonFragmentPlacement]
    junctions: list[GibsonJunctionInfo]
    overlaps_bp: list[int]
    min_junction_overlap_bp: int
    alternative_count: int
    primers: list[GibsonPrimerPair] = Field(default_factory=list)
    frame_checks: list[GibsonFrameCheck] = Field(default_factory=list)
    frame_check_passed: bool | None = None
    bridged_without_native_overlap: bool = False
    output_path: Path | None = None
    recommended_kinetics: dict[str, Any] = Field(
        default_factory=dict,
        description="NEB HiFi / Gibson reaction kinetics recommendation (overlap length, incubation min @ 50 C, vector:insert molar ratio).",
    )
    warnings: list[str] = Field(default_factory=list)
