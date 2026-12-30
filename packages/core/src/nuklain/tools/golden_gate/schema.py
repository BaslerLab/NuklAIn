# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Pydantic schemas for the NuklAIn Golden Gate Type IIS assembly tool."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from nuklain.model import Feature, MoleculeType, SequenceRecord, Topology
from nuklain.registry.spec import BaseToolSettings
from nuklain.tools.digest.schema import BlockedSite, OverhangType, TerminalEnd

ActorType = Literal["user", "agent", "pipeline"]
StandardName = Literal[
    "none",
    "moclo",
    "moclo_l0",
    "moclo_l1",
    "ytk",
    "ytk_l0",
    "ytk_l1",
]


class GoldenGateFragmentSpec(BaseModel):
    """Normalized specification for an input donor/destination construct or pre-cut part."""

    model_config = ConfigDict(extra="forbid")

    id: str | None = Field(
        default=None,
        description="Optional identifier override for this input construct.",
    )
    name: str | None = Field(
        default=None,
        description="Optional human-readable name for this input construct.",
    )
    sequence: str | None = Field(
        default=None,
        description="Raw nucleotide sequence when not supplying a record or path.",
    )
    topology: Topology = Field(
        default="circular",
        description="Topology of raw sequence input ('circular' or 'linear').",
    )
    molecule: MoleculeType = Field(
        default="DNA",
        description="Molecule type of the input construct.",
    )
    features: list[Feature] = Field(
        default_factory=list,
        description="Annotations on a raw sequence input.",
    )
    record: SequenceRecord | None = Field(
        default=None,
        description="Full SequenceRecord supplying sequence, features, methylation, and DAG.",
    )
    input_path: Path | None = Field(
        default=None,
        description="Path to an input sequence file (GenBank, FASTA, or .nkl).",
    )
    left_end: TerminalEnd | None = Field(
        default=None,
        description="Optional pre-existing left TerminalEnd when no cut sites are present.",
    )
    right_end: TerminalEnd | None = Field(
        default=None,
        description="Optional pre-existing right TerminalEnd when no cut sites are present.",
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
                    "left_end": getattr(data, "left_end", None),
                    "right_end": getattr(data, "right_end", None),
                }
        return data


class InputModel(BaseModel):
    """Inputs for Golden Gate Type IIS assembly."""

    model_config = ConfigDict(extra="forbid")

    fragments: list[GoldenGateFragmentSpec] = Field(
        default_factory=list,
        description="Input donor/destination plasmids, linear PCR parts, or pre-cut DigestFragments.",
    )
    records: list[SequenceRecord] = Field(
        default_factory=list,
        description="SequenceRecord inputs for Golden Gate cleavage and assembly.",
    )
    input_paths: list[Path] = Field(
        default_factory=list,
        description="Paths to input sequence files (GenBank, FASTA, or .nkl).",
    )
    sequences: list[str] = Field(
        default_factory=list,
        description="Raw DNA sequences representing donor or linear Golden Gate parts.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional output path to save the assembled SequenceRecord.",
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
            return [Path(part.strip()) for part in value.split(",") if part.strip()]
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
    """User-configurable parameters for Golden Gate Type IIS assembly."""

    enzyme: str = Field(
        default="BsaI",
        description="Type IIS enzyme name or recognition sequence (e.g., BsaI, BsmBI, BbsI, SapI, PaqCI).",
    )
    enzyme_catalog: str = Field(
        default="configs/enzymes/rebase_commercial.toml",
        description="Relative or workspace path to the NEB/REBASE enzyme catalog TOML.",
    )
    methylation_state: dict[str, bool] = Field(
        default_factory=lambda: {"dam": True, "dcm": True, "cpg": False},
        description="Default host DNA methylation marks (dam, dcm, cpg).",
    )
    use_record_methylation: bool = Field(
        default=True,
        description="Merge per-record methylation metadata with methylation_state.",
    )
    circular_only: bool = Field(
        default=True,
        description="Require closed circular ring assembly (True) or fall back to linear chains if open (False).",
    )
    allow_flip: bool = Field(
        default=True,
        description="Allow reverse-complementing excised parts to satisfy overhang complementarity.",
    )
    inherit_features: bool = Field(
        default=True,
        description="Remap non-terminal features from excised segments onto the assembled construct.",
    )
    fidelity_dataset: str = Field(
        default="auto",
        description="Offline Potapov/Pryor ligation fidelity dataset ID in moclo_ytk.toml ('auto' matches enzyme).",
    )
    min_fidelity: float = Field(
        default=0.85,
        ge=0.0,
        le=1.0,
        description="Minimum acceptable Potapov/Pryor one-pot assembly fidelity score; raises BiologicalFailureError below this threshold.",
    )
    suggest_domestication: bool = Field(
        default=True,
        description="Suggest synonymous silent codon mutations when internal Type IIS sites occur inside CDS features.",
    )
    require_domesticated: bool = Field(
        default=False,
        description="Raise BiologicalFailureError if the assembled construct retains any internal Type IIS recognition sites.",
    )
    genetic_code: int = Field(
        default=1,
        ge=1,
        description="NCBI genetic code ID used for synonymous domestication codon search.",
    )
    standard: StandardName = Field(
        default="none",
        description="Optional MoClo / YTK syntax grammar validation ('none', 'moclo', 'moclo_l0', 'moclo_l1', 'ytk', 'ytk_l0', 'ytk_l1').",
    )
    standards_config: str = Field(
        default="configs/cloning_standards/moclo_ytk.toml",
        description="Path to the MoClo/YTK standards and Potapov/Pryor fidelity matrix TOML.",
    )


class GoldenGateFragmentPlacement(BaseModel):
    """Placement metadata for one excised fragment in the assembled Golden Gate construct."""

    model_config = ConfigDict(extra="forbid")

    input_index: int
    construct_id: str
    orientation: Literal[1, -1]
    excised_length_bp: int
    assembled_start: int
    assembled_end: int
    left_overhang: str
    right_overhang: str
    retained_boundary_sites: int = 0


class GoldenGateJunctionInfo(BaseModel):
    """Details of one annealed sticky-end overhang junction in the Golden Gate product."""

    model_config = ConfigDict(extra="forbid")

    left_fragment_index: int
    left_construct_id: str
    right_fragment_index: int
    right_construct_id: str
    overhang_seq: str
    overhang_type: OverhangType
    junction_fidelity: float
    assembled_pos: int


class InternalSiteInfo(BaseModel):
    """Internal enzyme recognition site retained in the assembled construct."""

    model_config = ConfigDict(extra="forbid")

    enzyme: str
    strand: Literal[1, -1]
    site_start: int
    site_end: int
    site_seq: str
    in_cds: bool = False
    cds_id: str | None = None
    cds_label: str | None = None


class DomesticationSuggestion(BaseModel):
    """Proposed point mutation (synonymous silent when inside a CDS) to remove an internal site."""

    model_config = ConfigDict(extra="forbid")

    site_index: int
    enzyme: str
    strand: Literal[1, -1]
    site_start: int
    site_end: int
    site_seq: str
    in_cds: bool
    cds_id: str | None = None
    cds_label: str | None = None
    codon_index_in_cds: int | None = None
    original_codon: str | None = None
    mutated_codon: str | None = None
    amino_acid: str | None = None
    silent: bool
    genomic_position: int
    original_base: str
    mutated_base: str
    notes: str = ""


class OutputModel(BaseModel):
    """Result payload returned by the Golden Gate assembly tool."""

    model_config = ConfigDict(extra="forbid")

    record: SequenceRecord
    topology: Topology
    length_bp: int
    enzyme: str
    fragment_order: list[int]
    orientations: list[Literal[1, -1]]
    placements: list[GoldenGateFragmentPlacement]
    junctions: list[GoldenGateJunctionInfo]
    overhangs: list[str]
    fidelity_dataset: str
    fidelity_score: float
    standard: StandardName
    standard_valid: bool | None = None
    internal_sites: list[InternalSiteInfo] = Field(default_factory=list)
    domestication_suggestions: list[DomesticationSuggestion] = Field(default_factory=list)
    blocked_sites: list[BlockedSite] = Field(default_factory=list)
    alternative_count: int
    output_path: Path | None = None
    warnings: list[str] = Field(default_factory=list)
