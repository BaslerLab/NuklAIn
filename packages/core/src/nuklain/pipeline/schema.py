"""Pydantic v2 specification models for `.nklplan.toml` cloning campaigns.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import tomllib
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

NKLPLAN_SCHEMA_VERSION = "nklplan/1.0"

ExportFormat = Literal["nkl", "dna", "gb", "fa", "embl", "oc.json", "nkl.gz"]


class CampaignInputs(BaseModel):
    """Input backbone and insert sequence locations for a cloning campaign."""

    model_config = ConfigDict(extra="forbid")

    backbone: str | Path = Field(description="Path to backbone sequence file (`.nkl`, `.dna`, `.gb`, `.fa`).")
    inserts: str | Path | list[str | Path] = Field(
        description="Path to multi-record insert file, directory of insert files, or explicit list of file paths."
    )
    backbone_record_index: int = Field(
        default=0,
        ge=0,
        description="Zero-based index of the backbone record when `backbone` contains multiple sequences.",
    )
    insert_ids: list[str] | None = Field(
        default=None,
        description="Optional ordered subset of insert IDs to process.",
    )


class BackbonePrepConfig(BaseModel):
    """Backbone linearization configuration supporting restriction digest, inverse PCR, or coordinates."""

    model_config = ConfigDict(extra="forbid")

    method: Literal["digest", "inverse_pcr", "cut_coords"] = "digest"

    # Digest parameters
    enzymes: list[str] = Field(default_factory=list, description="Restriction enzymes for `method='digest'`.")
    keep_fragment: Literal["largest", "smallest", "first"] | int = Field(
        default="largest",
        description="Which digested backbone fragment to retain.",
    )
    enzyme_catalog: str | None = Field(default=None, description="Optional override path for enzyme TOML catalog.")
    methylation_state: Literal["dcm_dam_plus", "dam_minus", "dcm_minus", "unmethylated"] | dict[str, bool] = (
        "dcm_dam_plus"
    )
    dephosphorylate: bool = False

    # Inverse PCR parameters
    fwd_primer: str | None = Field(default=None, description="Explicit forward primer 5'->3' for `method='inverse_pcr'`.")
    rev_primer: str | None = Field(default=None, description="Explicit reverse primer 5'->3' for `method='inverse_pcr'`.")
    target_start: int | None = Field(
        default=None,
        ge=0,
        description="Zero-based start coordinate of region to remove during `inverse_pcr` primer design.",
    )
    target_end: int | None = Field(
        default=None,
        ge=0,
        description="Zero-based end coordinate of region to remove during `inverse_pcr` primer design.",
    )
    fwd_tail: str = Field(default="", description="Optional 5' tail added to inverse PCR forward primer.")
    rev_tail: str = Field(default="", description="Optional 5' tail added to inverse PCR reverse primer.")
    min_3prime_match: int = Field(default=15, ge=8, le=40)

    # Coordinate cut parameters
    cut_start: int | None = Field(
        default=None,
        ge=0,
        description="Zero-based linearization / excision start coordinate for `method='cut_coords'`.",
    )
    cut_end: int | None = Field(
        default=None,
        ge=0,
        description="Zero-based excision end coordinate for `method='cut_coords'` (defaults to `cut_start`).",
    )
    left_overhang: str = Field(default="", description="Optional left overhang sequence for `method='cut_coords'`.")
    right_overhang: str = Field(default="", description="Optional right overhang sequence for `method='cut_coords'`.")
    left_overhang_type: Literal["5prime", "3prime", "blunt"] = "blunt"
    right_overhang_type: Literal["5prime", "3prime", "blunt"] = "blunt"

    @model_validator(mode="after")
    def _validate_method_requirements(self) -> BackbonePrepConfig:
        if self.method == "digest" and not self.enzymes:
            raise ValueError("`backbone_prep.method = 'digest'` requires non-empty `enzymes`.")
        if self.method == "inverse_pcr":
            has_primers = bool(self.fwd_primer and self.rev_primer)
            has_coords = self.target_start is not None
            if (self.fwd_primer is None) != (self.rev_primer is None):
                raise ValueError("Provide both `fwd_primer` and `rev_primer` for explicit `inverse_pcr`.")
            if not has_primers and not has_coords:
                raise ValueError(
                    "`backbone_prep.method = 'inverse_pcr'` requires (`fwd_primer`, `rev_primer`) or `target_start`."
                )
        if self.method == "cut_coords" and self.cut_start is None:
            raise ValueError("`backbone_prep.method = 'cut_coords'` requires `cut_start`.")
        if self.left_overhang and self.left_overhang_type == "blunt":
            self.left_overhang_type = "5prime"
        if self.right_overhang and self.right_overhang_type == "blunt":
            self.right_overhang_type = "5prime"
        return self


class InFrameCheckConfig(BaseModel):
    """Reading-frame and stop-codon fusion verification rule for assembled constructs."""

    model_config = ConfigDict(extra="forbid")

    feature: str | None = Field(
        default=None,
        description="Optional tag/fusion feature label/id to verify in-frame translation with the cloned insert.",
    )
    stop_codon_policy: Literal["allow_one_terminal", "allow_none", "allow_any"] = "allow_one_terminal"
    genetic_code: int = Field(default=1, ge=1, description="NCBI translation table ID.")
    require_ok: bool = Field(
        default=False,
        description="When True, mark constructs failing frame/stop checks as biological failures.",
    )


class AssemblyConfig(BaseModel):
    """DNA assembly parameters for Gibson, Golden Gate, or Restriction Ligation."""

    model_config = ConfigDict(extra="forbid")

    method: Literal["gibson", "golden_gate", "ligation"] = "gibson"

    # Gibson parameters
    overlap_bp: int = Field(default=25, ge=4, le=200, description="Target homology tail length for Gibson assembly.")
    min_overlap_bp: int | None = Field(default=None, ge=4, le=200)
    max_overlap_bp: int = Field(default=120, ge=4, le=500)
    design_primers: bool = Field(
        default=True,
        description="Design PCR primers with homology/Type IIS/restriction tails to amplify inserts.",
    )
    allow_flip: bool = False
    circular_output: bool = True

    # Golden Gate parameters
    enzyme: str = Field(default="BsaI", description="Type IIS restriction enzyme for Golden Gate.")
    enzyme_catalog: str | None = None
    min_fidelity: float = Field(default=0.85, ge=0.0, le=1.0)
    standard: Literal["none", "moclo", "moclo_l0", "moclo_l1", "ytk", "ytk_l0", "ytk_l1"] = "none"
    standards_config: str | None = None
    left_overhang: str | None = Field(
        default=None,
        description="Optional 5' left sticky overhang to encode in PCR Type IIS primer tail.",
    )
    right_overhang: str | None = Field(
        default=None,
        description="Optional 5' right sticky overhang to encode in PCR Type IIS primer tail.",
    )
    require_domesticated: bool = False
    suggest_domestication: bool = True

    # Restriction ligation parameters
    allow_blunt: bool = True
    require_5_phosphate: bool = False
    allow_nicked_ligation: bool = False
    allow_klenow_fill: bool = False
    left_enzyme: str | None = Field(
        default=None,
        description="Optional 5' restriction enzyme site added via PCR tail and digested prior to ligation.",
    )
    right_enzyme: str | None = Field(
        default=None,
        description="Optional 3' restriction enzyme site added via PCR tail and digested prior to ligation.",
    )

    # Shared QC & annotation flags
    in_frame_check: InFrameCheckConfig | None = None
    inherit_features: bool = True

    @field_validator("in_frame_check", mode="before")
    @classmethod
    def _coerce_in_frame_check(cls, value: Any) -> Any:
        if value is True:
            return InFrameCheckConfig()
        if value is False:
            return None
        return value

    @model_validator(mode="after")
    def _validate_overlap_bounds(self) -> AssemblyConfig:
        min_ov = self.min_overlap_bp if self.min_overlap_bp is not None else min(self.overlap_bp, self.max_overlap_bp)
        if min_ov > self.max_overlap_bp:
            raise ValueError("`min_overlap_bp` must be <= `max_overlap_bp`.")
        return self


class PrimerSettingsConfig(BaseModel):
    """Thermodynamic primer design and plate ordering layout parameters."""

    model_config = ConfigDict(extra="forbid")

    target_tm: float = Field(default=60.0, gt=20.0, lt=95.0)
    tm_method: Literal["santalucia1998", "breslauer1986"] = "santalucia1998"
    salt_correction: Literal["owczarzy2004", "owczarzy2008", "santalucia1998"] = "owczarzy2004"
    polymerase: str = "Q5"
    min_len: int = Field(default=18, ge=10, le=60)
    max_len: int = Field(default=32, ge=10, le=80)
    max_hairpin_tm: float = Field(default=45.0, ge=0.0, le=100.0)
    min_dimer_dg: float = Field(default=-6.0, le=0.0)
    gc_clamp: bool = True
    plate_format: Literal["96", "384"] = "384"

    @field_validator("plate_format", mode="before")
    @classmethod
    def _coerce_plate_format(cls, value: Any) -> Any:
        if isinstance(value, int):
            return str(value)
        return value

    @model_validator(mode="after")
    def _validate_lengths(self) -> PrimerSettingsConfig:
        if self.min_len > self.max_len:
            raise ValueError("`primer_settings.min_len` must be <= `primer_settings.max_len`.")
        return self


def _default_export_formats() -> list[ExportFormat]:
    return ["nkl", "dna", "gb"]


class OutputsConfig(BaseModel):
    """Output directory, sequence file formats, TSV exports, and summary reports."""

    model_config = ConfigDict(extra="forbid")

    dir: str | Path = Path("campaign_out")
    formats: list[ExportFormat] = Field(default_factory=_default_export_formats)
    export_primers_tsv: bool = True
    export_qc_tsv: bool = True
    export_summary_report: bool = True

    @field_validator("formats")
    @classmethod
    def _validate_formats(cls, value: list[ExportFormat]) -> list[ExportFormat]:
        if not value:
            raise ValueError("`outputs.formats` must contain at least one output format.")
        # Deduplicate deterministically while preserving order
        seen: list[ExportFormat] = []
        for item in value:
            if item not in seen:
                seen.append(item)
        return seen


class CampaignPlan(BaseModel):
    """Top-level validated specification of a `.nklplan.toml` multi-construct campaign."""

    model_config = ConfigDict(extra="forbid", populate_by_name=True)

    schema_version: Literal["nklplan/1.0"] = Field(default="nklplan/1.0", alias="schema")
    campaign_name: str = Field(min_length=1)
    seed: int = Field(default=0, ge=0)
    workers: int = Field(default=1, ge=1)
    inputs: CampaignInputs
    backbone_prep: BackbonePrepConfig
    assembly: AssemblyConfig = Field(default_factory=AssemblyConfig)
    primer_settings: PrimerSettingsConfig = Field(default_factory=PrimerSettingsConfig)
    outputs: OutputsConfig = Field(default_factory=OutputsConfig)


class CampaignPrimerRow(BaseModel):
    """Single deterministic row of `primers_order.tsv` with plate coordinates."""

    well: str
    oligo_name: str
    construct_id: str
    direction: Literal["forward", "reverse"]
    sequence_5_to_3: str
    length: int
    binding_tm: float
    full_tm: float
    hairpin_tm: float
    dimer_dg: float


class CampaignConstructSummary(BaseModel):
    """Deterministic per-construct summary matching `campaign_qc.tsv`."""

    input_index: int
    construct_id: str
    status: Literal["PASS", "FAIL"]
    length_bp: int
    sha256: str
    assembly_method: str
    assembly_fidelity: float | None = None
    in_frame_status: Literal["PASS", "FAIL", "SKIP"]
    primer_pair_qc: Literal["PASS", "WARN", "NA"]
    internal_site_conflicts: int = 0
    warnings: list[str] = Field(default_factory=list)
    output_files: list[str] = Field(default_factory=list)


class CampaignResult(BaseModel):
    """Structured output returned by `run_campaign` and `campaign_run`."""

    campaign_name: str
    seed: int
    workers_requested: int
    assembly_method: str
    backbone_prep_method: str
    backbone_id: str
    backbone_sha256: str
    out_dir: str
    total_constructs: int
    passed_constructs: int
    failed_constructs: int
    primer_count: int
    primers_tsv_path: str | None = None
    qc_tsv_path: str | None = None
    manifest_path: str
    report_md_path: str | None = None
    report_html_path: str | None = None
    constructs: list[CampaignConstructSummary] = Field(default_factory=list)
    primers: list[CampaignPrimerRow] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)


def loads_campaign_plan(text: str) -> CampaignPlan:
    """Parse and validate `.nklplan.toml` TOML source text."""
    raw = tomllib.loads(text)
    if not isinstance(raw, dict):
        raise ValueError("Campaign plan TOML must decode to a top-level table.")
    return CampaignPlan.model_validate(raw)


def load_campaign_plan(path: Path | str) -> CampaignPlan:
    """Load and validate a `.nklplan.toml` file from disk."""
    src = Path(path)
    return loads_campaign_plan(src.read_text(encoding="utf-8"))
