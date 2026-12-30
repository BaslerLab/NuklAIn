"""Pydantic input, settings, and output schemas for the `soe_pcr` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

from nuklain.model import SequenceRecord, Strand, Topology
from nuklain.registry.spec import BaseToolSettings
from nuklain.tools.primer_design.thermo import OligoVendor, SaltCorrection, TmMethod

ActorType = Literal["user", "agent", "pipeline"]


class SoeFragmentSpec(BaseModel):
    """Specification for one ordered DNA fragment in a 2-to-8 fragment SOE-PCR fusion."""

    model_config = ConfigDict(extra="forbid")

    id: str | None = Field(default=None, description="Optional identifier override for this fragment.")
    name: str | None = Field(default=None, description="Optional human-readable fragment name.")
    record: SequenceRecord | None = Field(default=None, description="Source SequenceRecord.")
    input_path: Path | None = Field(default=None, description="Path to source DNA file (.nkl, .gb, .fa, .dna).")
    sequence: str | None = Field(default=None, description="Raw DNA template sequence.")
    topology: Topology | None = Field(default=None, description="Optional source topology override.")
    start: int | None = Field(default=None, ge=0, description="Optional 0-based inclusive extraction start.")
    end: int | None = Field(default=None, ge=0, description="Optional 0-based exclusive extraction end.")
    strand: Strand = Field(default=1, description="Extraction orientation (+1 or -1).")
    linker_id: str | None = Field(
        default=None,
        description="Optional linker/protease/tag ID from `configs/features/linkers_tags.toml` inserted AFTER this fragment.",
    )
    spacer_seq: str = Field(
        default="",
        description="Optional raw DNA spacer inserted AFTER this fragment (following any `linker_id`).",
    )
    strip_stop_codon: bool = Field(
        default=False,
        description="Strip trailing TAA/TAG/TGA stop codon from this fragment before fusing to the next part.",
    )

    @model_validator(mode="before")
    @classmethod
    def _coerce_spec(cls, data: Any) -> Any:
        if isinstance(data, SequenceRecord):
            return {"record": data, "id": data.id, "name": data.name}
        if isinstance(data, Path):
            return {"input_path": data}
        if isinstance(data, str):
            return {"sequence": data}
        return data


class InputModel(BaseModel):
    """Inputs accepted by `soe_pcr` for 2-to-8 fragment overlap extension PCR assembly."""

    model_config = ConfigDict(extra="forbid")

    fragments: list[SoeFragmentSpec] = Field(
        description="Ordered list of 2 to 8 DNA fragment specs (`SoeFragmentSpec`, `SequenceRecord`, path, or string)."
    )
    records: list[SequenceRecord] = Field(
        default_factory=list,
        description="Alternative convenience list of SequenceRecords (used when `fragments` is omitted).",
    )
    input_paths: list[Path] = Field(
        default_factory=list,
        description="Alternative convenience list of file paths (used when `fragments` is omitted).",
    )
    sequences: list[str] = Field(
        default_factory=list,
        description="Alternative convenience list of raw DNA strings (used when `fragments` is omitted).",
    )
    outer_fwd_tail: str = Field(
        default="",
        description="Optional 5' cloning tail prepended to outer forward primer `F_1`.",
    )
    outer_rev_tail: str = Field(
        default="",
        description="Optional 5' cloning tail prepended to outer reverse primer `R_N`.",
    )
    product_id: str | None = Field(default=None, description="Optional ID for the spliced linear product.")
    product_name: str | None = Field(default=None, description="Optional display name for the spliced linear product.")
    output_path: Path | None = Field(default=None, description="Optional file path to save the spliced product.")
    order_vendor: OligoVendor = Field(
        default="IDT",
        description="Vendor format for the generated oligo order sheet ('IDT', 'Eurofins', 'Microsynth', 'Twist').",
    )
    order_sheet_path: Path | None = Field(
        default=None,
        description="Optional `.tsv` or `.csv` path to write the vendor-formatted primer order sheet.",
    )
    actor: ActorType = Field(default="user", description="Provenance DAG actor label.")

    @model_validator(mode="before")
    @classmethod
    def _promote_convenience_lists(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        copied = dict(data)
        if not copied.get("fragments"):
            promoted: list[Any] = []
            for rec in copied.get("records") or []:
                promoted.append(rec)
            for p in copied.get("input_paths") or []:
                promoted.append(p)
            for s in copied.get("sequences") or []:
                promoted.append(s)
            if promoted:
                copied["fragments"] = promoted
        return copied

    @model_validator(mode="after")
    def _validate_fragment_count(self) -> InputModel:
        if not (2 <= len(self.fragments) <= 8):
            raise ValueError(f"`soe_pcr` supports 2 to 8 fragments; got {len(self.fragments)}.")
        return self


class SettingsModel(BaseToolSettings):
    """Thermodynamic, overlap, cycling, and virtual gel settings for `soe_pcr`."""

    polymerase: str = Field(default="Q5", description="Polymerase preset from `polymerases.toml`.")
    tm_method: TmMethod = Field(default="santalucia1998", description="Nearest-neighbor Tm table.")
    salt_correction: SaltCorrection = Field(default="owczarzy2008", description="Salt/divalent correction model.")
    target_tm: float = Field(default=60.0, gt=20.0, le=90.0, description="Target template-binding Tm (C).")
    target_overlap_tm: float = Field(default=60.0, gt=30.0, le=90.0, description="Target junction overlap Tm (C).")
    overlap_tm_tolerance: float = Field(default=2.5, gt=0.0, le=20.0, description="Allowed deviation from target_overlap_tm (C).")
    min_overlap_bp: int = Field(default=18, ge=12, le=45, description="Minimum overlap duplex length (bp).")
    max_overlap_bp: int = Field(default=36, ge=15, le=60, description="Maximum overlap duplex length (bp).")
    min_primer_len: int = Field(default=18, ge=12, le=40, description="Minimum template-binding core length (nt).")
    max_primer_len: int = Field(default=30, ge=15, le=50, description="Maximum template-binding core length (nt).")
    max_hairpin_tm: float = Field(default=47.0, description="Maximum acceptable hairpin Tm (C).")
    min_dimer_dg: float = Field(default=-6.0, description="Minimum acceptable 2N cross-dimer dG at 37 C (kcal/mol).")
    gc_clamp: bool = Field(default=True, description="Prefer 3' G/C clamps on template-binding cores.")
    dmso_pct: float = Field(default=0.0, ge=0.0, le=20.0, description="Optional DMSO % (-0.6 C / % DMSO).")
    cycles_stage1: int = Field(default=30, ge=5, le=50, description="Stage 1 individual amplicon PCR cycles.")
    cycles_stage2_overlap: int = Field(default=10, ge=1, le=30, description="Stage 2 primerless overlap extension cycles.")
    cycles_stage2_amp: int = Field(default=25, ge=5, le=50, description="Stage 2 outer-primer amplification cycles.")
    phosphorylate_primers: bool = Field(default=False, description="Whether synthetic primers carry 5'-phosphate.")
    include_stage1_records: bool = Field(default=False, description="Materialize SequenceRecords on stage1_amplicons.")
    check_frame: bool = Field(default=True, description="Validate reading frame across fused CDS junctions.")
    genetic_code: int = Field(default=1, ge=1, description="NCBI genetic code ID for frame verification.")
    gel_percent: float = Field(default=1.0, ge=0.3, le=4.0, description="Agarose concentration (% w/v).")
    ladder: str = Field(default="1kb_plus", description="Virtual gel DNA ladder preset.")
    inherit_features: bool = Field(default=True, description="Remap features onto spliced construct.")
    oligo_purification_threshold_nt: int = Field(default=60, ge=20, le=200, description="Oligo length tier warning threshold.")

    @model_validator(mode="after")
    def _validate_bounds(self) -> SettingsModel:
        if self.min_overlap_bp > self.max_overlap_bp:
            raise ValueError("`min_overlap_bp` must be <= `max_overlap_bp`.")
        if self.min_primer_len > self.max_primer_len:
            raise ValueError("`min_primer_len` must be <= `max_primer_len`.")
        return self


class SoePrimerSpec(BaseModel):
    """One of the 2N SOE-PCR amplification or chimeric junction primers."""

    fragment_index: int
    fragment_id: str
    role: Literal["outer_fwd", "overlap_rev", "overlap_fwd", "outer_rev"]
    name: str
    sequence: str
    binding_sequence: str
    tail_sequence: str
    length: int
    binding_tm: float
    full_tm: float
    gc_percent: float
    gc_clamp: bool
    hairpin_tm: float
    hairpin_dg: float
    homodimer_dg: float
    end_stability_dg: float
    order_tier_warning: str | None = None


class SoeJunctionSpec(BaseModel):
    """Overlap junction QC between adjacent SOE-PCR fragments."""

    junction_index: int
    left_fragment_id: str
    right_fragment_id: str
    linker_id: str | None = None
    spacer_seq: str = ""
    inserted_dna: str = ""
    overlap_seq: str
    overlap_bp: int
    overlap_tm: float
    hairpin_tm: float
    hairpin_dg: float
    assembled_start: int
    assembled_end: int
    frame_ok: bool = True


class SoeStage1Amplicon(BaseModel):
    """In-silico Stage 1 intermediate PCR product for one fragment."""

    fragment_index: int
    fragment_id: str
    fwd_primer: str
    rev_primer: str
    length_bp: int
    sequence: str
    rf: float
    record: SequenceRecord | None = None


class SoeFrameCheck(BaseModel):
    """Reading-frame QC across CDS features on the spliced construct."""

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
    """Result payload returned by `soe_pcr`."""

    record: SequenceRecord
    length_bp: int
    fragment_count: int
    polymerase: str
    recommended_ta_stage1_c: float
    recommended_ta_stage2_c: float
    primers: list[SoePrimerSpec]
    outer_fwd_primer: SoePrimerSpec
    outer_rev_primer: SoePrimerSpec
    junctions: list[SoeJunctionSpec]
    stage1_amplicons: list[SoeStage1Amplicon]
    cross_dimer_worst_dg: float
    cross_dimer_issues: list[dict[str, Any]] = Field(default_factory=list)
    frame_checks: list[SoeFrameCheck] = Field(default_factory=list)
    frame_check_passed: bool = True
    gel_percent: float
    ladder: str
    gel_bands: list[dict[str, Any]] = Field(default_factory=list)
    gel_lanes: list[dict[str, Any]] = Field(default_factory=list)
    thermocycler_program: list[dict[str, Any]] = Field(default_factory=list)
    oligo_order_rows: list[dict[str, Any]] = Field(default_factory=list)
    oligo_order_tsv: str = ""
    order_sheet_path: Path | None = None
    output_path: Path | None = None
    warnings: list[str] = Field(default_factory=list)
