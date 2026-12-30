"""Pydantic schemas for the NuklAIn multi-stage cloning strategy optimizer (`cloning_strategy`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from nuklain.model import SequenceRecord
from nuklain.registry.spec import BaseToolSettings

ActorType = Literal["user", "agent", "pipeline"]
CloningRouteId = Literal["direct_1stage", "entry_vector_2stage", "hierarchical_2stage"]
DirectMethod = Literal["auto", "gibson", "soe_pcr", "restriction"]
EntryEnzyme = Literal["BsaI", "SapI", "BsmBI"]
DropoutMarker = Literal["sfGFP", "lacZ"]
OligoVendor = Literal["IDT", "Eurofins", "Microsynth", "Twist"]
OligoSynthesisTier = Literal[
    "desalt_<=60nt",
    "page_61_90nt",
    "ultramer_91_200nt",
    "gene_fragment_>200bp",
]
FailureRisk = Literal["low", "medium", "high"]


class StrategyPartSpec(BaseModel):
    """Normalized specification for a vector or insert part evaluated by `cloning_strategy`."""

    model_config = ConfigDict(extra="forbid")

    id: str | None = Field(default=None, description="Optional identifier for this part.")
    name: str | None = Field(default=None, description="Optional display name for this part.")
    sequence: str | None = Field(
        default=None,
        description="Optional DNA sequence when not passing a record, path, or length_bp.",
    )
    length_bp: int | None = Field(
        default=None,
        ge=1,
        le=1_000_000,
        description="Optional part length in bp when sequence/record is omitted.",
    )
    record: SequenceRecord | None = Field(
        default=None,
        description="Optional SequenceRecord supplying sequence, features, and ID.",
    )
    input_path: Path | None = Field(
        default=None,
        description="Optional path to a sequence file (.nkl, .dna, .gb, .embl, .fa).",
    )
    linker_id: str | None = Field(
        default=None,
        description="Optional linker ID (e.g. '(GGGGS)3', 'GSG', 'TEV') fused to this part.",
    )
    tag_id: str | None = Field(
        default=None,
        description="Optional fusion tag ID (e.g. 'His6', 'Strep_II', 'sfGFP') attached to this part.",
    )
    overlap_bp: int | None = Field(
        default=None,
        ge=12,
        le=120,
        description="Optional junction overlap length override (bp) for this part.",
    )
    tail_len_nt: int | None = Field(
        default=None,
        ge=0,
        le=300,
        description="Optional explicit 5' chimeric primer tail length (nt) for this part.",
    )
    has_repeats: bool = Field(
        default=False,
        description="Flag indicating repetitive sequence >=16 bp inside this part.",
    )
    toxic_or_unstable: bool = Field(
        default=False,
        description="Flag indicating potential toxicity or instability in standard E. coli cloning.",
    )

    @model_validator(mode="before")
    @classmethod
    def _coerce_input(cls, data: Any) -> Any:
        if isinstance(data, SequenceRecord):
            return {
                "record": data,
                "id": data.id,
                "name": data.name,
                "length_bp": data.current.length,
                "sequence": data.sequence_str(),
            }
        if isinstance(data, Mapping) and "current" in data:
            rec = SequenceRecord.model_validate(data)
            return {
                "record": rec,
                "id": rec.id,
                "name": rec.name,
                "length_bp": rec.current.length,
                "sequence": rec.sequence_str(),
            }
        if isinstance(data, Path):
            return {"input_path": data}
        if isinstance(data, int) and not isinstance(data, bool):
            return {"length_bp": data}
        if isinstance(data, str):
            stripped = data.strip()
            if stripped.isdigit():
                return {"length_bp": int(stripped)}
            if any(stripped.lower().endswith(ext) for ext in (".nkl", ".gb", ".gbk", ".fa", ".fasta", ".dna")):
                return {"input_path": Path(stripped)}
            return {"sequence": stripped}
        return data


class InputModel(BaseModel):
    """Inputs accepted by `cloning_strategy` for comparing 1-stage vs 2-stage cloning routes."""

    model_config = ConfigDict(extra="forbid")

    vector: StrategyPartSpec | None = Field(
        default=None,
        description="Primary destination vector (SequenceRecord, file path, sequence, or length).",
    )
    vectors: list[StrategyPartSpec] = Field(
        default_factory=list,
        description="Optional list of destination vectors when swapping backbones across variants.",
    )
    vector_path: Path | None = Field(
        default=None,
        description="Optional path to destination vector sequence file.",
    )
    vector_sequence: str | None = Field(
        default=None,
        description="Optional raw DNA sequence for the destination vector.",
    )
    vector_length_bp: int = Field(
        default=3200,
        ge=200,
        le=500_000,
        description="Destination vector length (bp) used when no vector sequence/record is supplied.",
    )
    inserts: list[StrategyPartSpec] = Field(
        default_factory=list,
        description="Insert part specifications (1 or more parts per construct variant).",
    )
    insert_records: list[SequenceRecord] = Field(
        default_factory=list,
        description="Insert SequenceRecord objects.",
    )
    insert_sequences: list[str] = Field(
        default_factory=list,
        description="Raw DNA strings for insert parts.",
    )
    insert_paths: list[Path] = Field(
        default_factory=list,
        description="Paths to insert sequence files.",
    )
    insert_length_bp: int = Field(
        default=900,
        ge=15,
        le=200_000,
        description="Representative insert length (bp) when no explicit insert sequence/record is supplied.",
    )
    linker_ids: list[str] = Field(
        default_factory=list,
        description="Optional fusion linker/protease IDs (e.g. '(GGGGS)3', 'EAAAK2', 'TEV') shared across variants.",
    )
    tag_ids: list[str] = Field(
        default_factory=list,
        description="Optional fusion tag IDs (e.g. 'His6', 'Strep_II', 'sfGFP') shared across variants.",
    )
    n_variants: int = Field(
        default=1,
        ge=1,
        le=10_000,
        description="Number of planned construct variants using this cloning architecture.",
    )
    overlap_bp: int = Field(
        default=25,
        ge=15,
        le=80,
        description="Target homology overlap length (bp) for Gibson/SOE-PCR junctions.",
    )
    primer_core_len_nt: int = Field(
        default=20,
        ge=15,
        le=35,
        description="Template-annealing 3' core length (nt) for PCR primers.",
    )
    tail_len_nt: int | None = Field(
        default=None,
        ge=0,
        le=300,
        description="Explicit 5' chimeric primer overhang tail length (nt) for Direct 1-Stage assembly.",
    )
    direct_method: DirectMethod = Field(
        default="auto",
        description="Preferred 1-stage architecture ('auto', 'gibson', 'soe_pcr', or 'restriction').",
    )
    entry_enzyme: EntryEnzyme = Field(
        default="BsaI",
        description="Type IIS enzyme used for Stage 2 Entry Vector destination cloning ('BsaI', 'SapI', 'BsmBI').",
    )
    dropout_marker: DropoutMarker = Field(
        default="sfGFP",
        description="Visual counter-selection dropout cassette marker in the Stage 1 Entry Vector ('sfGFP' or 'lacZ').",
    )
    vendor: OligoVendor = Field(
        default="IDT",
        description="Target synthesis vendor for formatted oligo order sheet export ('IDT', 'Eurofins', 'Microsynth', 'Twist').",
    )
    has_internal_repeats: bool = Field(
        default=False,
        description="Set true when parts share >=16 bp homologous repeats that risk recombination deletion.",
    )
    toxic_or_unstable: bool = Field(
        default=False,
        description="Set true when assembled inserts may be toxic or unstable during direct multi-part cloning.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional file path (.json or .tsv/.csv) to save strategy report or oligo order sheet.",
    )
    actor: ActorType = Field(
        default="user",
        description="Actor label recorded in strategy metadata.",
    )

    @model_validator(mode="before")
    @classmethod
    def _coerce_aliases(cls, data: Any) -> Any:
        if not isinstance(data, Mapping):
            return data
        payload = dict(data)
        if "planned_variants" in payload and "n_variants" not in payload:
            payload["n_variants"] = payload.pop("planned_variants")
        if "record" in payload and "vector" not in payload:
            payload["vector"] = payload.pop("record")
        return payload

    @field_validator("insert_paths", mode="before")
    @classmethod
    def _coerce_insert_paths(cls, value: Any) -> list[Path]:
        if value is None:
            return []
        if isinstance(value, str):
            return [Path(p.strip()) for p in value.split(",") if p.strip()]
        if isinstance(value, Path):
            return [value]
        return [Path(str(item).strip()) for item in value if str(item).strip()]

    @field_validator("insert_sequences", "linker_ids", "tag_ids", mode="before")
    @classmethod
    def _coerce_str_list(cls, value: Any) -> list[str]:
        if value is None:
            return []
        if isinstance(value, str):
            return [p.strip() for p in value.split(",") if p.strip()]
        return [str(item).strip() for item in value if str(item).strip()]


class SettingsModel(BaseToolSettings):
    """Oligo synthesis tier pricing, bench overhead, and complexity thresholds for `cloning_strategy`."""

    desalt_max_nt: int = Field(
        default=60,
        ge=30,
        le=100,
        description="Maximum oligo length (nt) eligible for standard desalt pricing.",
    )
    page_max_nt: int = Field(
        default=90,
        ge=61,
        le=150,
        description="Maximum oligo length (nt) in PAGE/HPLC purified tier before Ultramer pricing.",
    )
    ultramer_max_nt: int = Field(
        default=200,
        ge=91,
        le=300,
        description="Maximum single-stranded oligo length (nt) in Ultramer tier before dsDNA gene fragment.",
    )
    desalt_cost_per_nt: float = Field(
        default=0.25,
        gt=0.0,
        description="Oligo synthesis cost (USD/nt) for standard desalt (<=60 nt).",
    )
    page_cost_per_nt: float = Field(
        default=0.75,
        gt=0.0,
        description="Oligo synthesis cost (USD/nt) for PAGE/purified oligos (61-90 nt).",
    )
    ultramer_cost_per_nt: float = Field(
        default=1.40,
        gt=0.0,
        description="Oligo synthesis cost (USD/nt) for Ultramers (91-200 nt).",
    )
    gene_fragment_cost_per_bp: float = Field(
        default=0.08,
        gt=0.0,
        description="Synthetic dsDNA gene fragment cost (USD/bp) for fragments >200 bp.",
    )
    direct_setup_reagent_usd: float = Field(
        default=18.0,
        ge=0.0,
        description="One-time backbone prep / PCR reagent cost (USD) for Direct 1-Stage assembly.",
    )
    direct_per_variant_reagent_usd: float = Field(
        default=18.0,
        ge=0.0,
        description="Per-variant PCR, assembly, transformation, and QC cost (USD) for Direct 1-Stage.",
    )
    entry_stage1_reagent_qc_usd: float = Field(
        default=325.0,
        ge=0.0,
        description="One-time Stage 1 Entry Vector cloning, miniprep, and sequencing QC overhead (USD).",
    )
    entry_per_variant_reagent_usd: float = Field(
        default=16.0,
        ge=0.0,
        description="Per-variant Stage 2 Type IIS dropout assembly and colony screening cost (USD).",
    )
    hierarchical_stage1_reagent_qc_usd: float = Field(
        default=195.0,
        ge=0.0,
        description="One-time Stage 1 sub-assembly cloning and sequence verification overhead (USD).",
    )
    hierarchical_per_variant_reagent_usd: float = Field(
        default=65.0,
        ge=0.0,
        description="Per-variant intermediate sub-assembly QC and Stage 2 final integration cost (USD).",
    )
    entry_universal_tail_nt: int = Field(
        default=15,
        ge=8,
        le=25,
        description="5' Type IIS clamp + recognition + spacer + overhang length (nt) on Stage 2 universal primers.",
    )
    repeat_check_min_bp: int = Field(
        default=16,
        ge=10,
        le=60,
        description="Minimum shared repeat length (bp) flagged as homologous deletion risk.",
    )
    max_direct_parts_before_hierarchical: int = Field(
        default=5,
        ge=3,
        le=12,
        description="Part count per construct above which 2-stage hierarchical assembly reduces risk.",
    )
    polymerase: str = Field(
        default="Q5",
        description="Default high-fidelity polymerase preset used in recommended sub-plans.",
    )

    @model_validator(mode="after")
    def _validate_tiers(self) -> SettingsModel:
        if not (self.desalt_max_nt < self.page_max_nt < self.ultramer_max_nt):
            raise ValueError("Synthesis tier thresholds must satisfy desalt_max_nt < page_max_nt < ultramer_max_nt.")
        return self


class OligoOrderEntry(BaseModel):
    """Single vendor-ready oligonucleotide or gene-fragment line item."""

    model_config = ConfigDict(extra="forbid")

    name: str
    sequence_5_to_3: str
    length_nt: int
    scale_nmol: str
    purification: str
    five_prime_mod: str = "None"
    synthesis_tier: OligoSynthesisTier
    unit_cost_usd: float
    estimated_cost_usd: float
    cost_tier_warning: str = ""
    notes: str = ""


class EntryVectorPlan(BaseModel):
    """Concrete Type IIS Entry Vector dropout cassette design for 2-stage cloning."""

    model_config = ConfigDict(extra="forbid")

    enzyme: str
    dropout_marker: str
    left_overhang: str
    right_overhang: str
    cassette_motif_5_to_3: str
    universal_fwd_tail: str
    universal_rev_tail: str
    max_insert_primer_nt: int
    shared_flanking_elements: list[str] = Field(default_factory=list)
    stage1_oligos: list[OligoOrderEntry] = Field(default_factory=list)


class StrategyRouteComparison(BaseModel):
    """Cost, oligo-tier, turnaround, and risk breakdown for one candidate cloning route."""

    model_config = ConfigDict(extra="forbid")

    route_id: CloningRouteId
    name: str
    architecture: str
    bench_steps: int
    turnaround_days: float
    total_oligo_nt: int
    fixed_oligo_nt: int
    per_variant_oligo_nt: int
    max_oligo_len_nt: int
    highest_oligo_tier: OligoSynthesisTier
    synthesis_tier_jumps: int
    fixed_cost_usd: float
    per_variant_cost_usd: float
    oligo_cost_usd: float
    reagent_qc_cost_usd: float
    total_cost_usd: float
    failure_risk: FailureRisk
    risk_factors: list[str] = Field(default_factory=list)
    sub_plans: list[str] = Field(default_factory=list)


class CostCurvePoint(BaseModel):
    """Single variant-count sample along the Direct vs Entry Vector vs Hierarchical cost curve."""

    model_config = ConfigDict(extra="forbid")

    n_variants: int
    direct_total_usd: float
    entry_vector_total_usd: float
    hierarchical_total_usd: float
    direct_oligo_nt: int
    entry_vector_oligo_nt: int
    cheapest_route: CloningRouteId


class OutputModel(BaseModel):
    """Structured strategy comparison matrix, break-even N*, Entry Vector plan, and oligo sheet."""

    model_config = ConfigDict(extra="forbid")

    recommended_route: CloningRouteId
    rationale: str
    n_variants: int
    breakeven_variants: int | None = None
    oligo_breakeven_variants: int | None = None
    direct_max_oligo_nt: int
    entry_max_oligo_nt: int
    synthesis_tier_jump_triggered: bool
    routes: list[StrategyRouteComparison]
    cost_curve: list[CostCurvePoint]
    entry_vector_design: EntryVectorPlan | None = None
    oligo_order_sheet: list[OligoOrderEntry] = Field(default_factory=list)
    oligo_order_tsv: str = ""
    warnings: list[str] = Field(default_factory=list)
    output_path: Path | None = None
