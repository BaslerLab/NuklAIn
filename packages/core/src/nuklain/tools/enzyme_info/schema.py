"""Pydantic schemas for the `enzyme_info` REBASE commercial enzyme lookup tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, Field, field_validator

from nuklain.model import SequenceRecord, Topology
from nuklain.registry.spec import BaseToolSettings

EnzymeAction = Literal[
    "lookup",
    "search_motif",
    "compatible_ends",
    "isoschizomers",
    "non_cutters",
    "unique_cutters",
    "flank_check",
]
CatalogPreset = Literal["all", "common", "unique", "six_cutters", "type_iis"]


class EnzymeCatalogEntry(BaseModel):
    """Canonical REBASE + Bio.Restriction commercial restriction enzyme metadata."""

    name: str
    site: str
    cut_top: int
    cut_bottom: int
    overhang_type: Literal["5prime", "3prime", "blunt"]
    overhang_seq: str = ""
    is_type_iis: bool = False
    is_common: bool = False
    opt_temp_c: int = 37
    heat_inactivatable: bool = False
    heat_inactivation_temp_c: int = 0
    heat_inactivation_min: int = 0
    min_5prime_flank_bp: int = 2
    recommended_clamp_seq: str = "GCG"
    rcutsmart_activity_pct: int = 100
    dam_blocked: bool = False
    dcm_blocked: bool = False
    cpg_blocked: bool = False
    methylation_required: str = ""
    compatible_cohesive_enzymes: list[str] = Field(default_factory=list)
    isoschizomers: list[str] = Field(default_factory=list)
    star_activity_notes: str = ""
    rebase_notation: str = ""
    cut_count: int | None = None
    cut_positions: list[int] = Field(default_factory=list)


class CompatibleEndMatch(BaseModel):
    """Compatible cohesive-end ligation partner and hybrid scar analysis."""

    enzyme: str
    site: str
    overhang_type: Literal["5prime", "3prime", "blunt"]
    overhang_seq: str
    is_common: bool = False
    hybrid_scar: str = ""
    destroys_query_site: bool = False
    destroys_partner_site: bool = False
    note: str = ""


class IsoschizomerEntry(BaseModel):
    """Equischizomer or neoschizomer alternative with methylation and buffer comparison."""

    name: str
    site: str
    cut_top: int
    cut_bottom: int
    relationship: Literal["equischizomer", "neoschizomer"]
    overhang_type: Literal["5prime", "3prime", "blunt"]
    opt_temp_c: int = 37
    heat_inactivatable: bool = False
    heat_inactivation_temp_c: int = 0
    dam_blocked: bool = False
    dcm_blocked: bool = False
    cpg_blocked: bool = False
    rcutsmart_activity_pct: int = 100
    is_common: bool = False


class FlankCheckResult(BaseModel):
    """Terminal 5'-flank cleavage efficiency assessment near linear DNA ends."""

    enzyme: str
    site_start: int
    site_end: int
    flank_left_bp: int
    flank_right_bp: int
    effective_flank_bp: int
    min_5prime_flank_bp: int
    passed: bool
    recommended_clamp_seq: str
    note: str


class InputModel(BaseModel):
    """Inputs accepted by `enzyme_info` across lookup, motif, compatibility, and cutter queries."""

    action: EnzymeAction = Field(
        default="lookup",
        description=(
            "Query action: 'lookup', 'search_motif', 'compatible_ends', 'isoschizomers', "
            "'non_cutters', 'unique_cutters', or 'flank_check'."
        ),
    )
    enzyme: str | None = Field(
        default=None,
        description="Single restriction enzyme name for lookup, compatible_ends, isoschizomers, or flank_check.",
    )
    enzymes: list[str] = Field(
        default_factory=list,
        description="List of enzyme names (or comma-separated string) for batch lookup or flank_check.",
    )
    motif: str | None = Field(
        default=None,
        description="Recognition subsequence, sticky overhang (`GATC`), or hybrid scar (`GGATCT`) for `search_motif`.",
    )
    overhang: str | None = Field(
        default=None,
        description="Explicit 5'->3' sticky overhang sequence (`AATT`, `GATC`) for `search_motif`.",
    )
    scar: str | None = Field(
        default=None,
        description="Target ligation hybrid scar (`GGATCT`) for `search_motif`.",
    )
    record: SequenceRecord | None = Field(
        default=None,
        description="Construct SequenceRecord for non_cutters, unique_cutters, or flank_check.",
    )
    records: list[SequenceRecord] = Field(
        default_factory=list,
        description="Multiple constructs to screen simultaneously for `non_cutters` or `unique_cutters`.",
    )
    input_path: Path | None = Field(
        default=None,
        description="Path to construct sequence file (.nkl, .gb, .fa, .dna).",
    )
    input_paths: list[Path] = Field(
        default_factory=list,
        description="Additional construct file paths to screen simultaneously.",
    )
    sequence: str | None = Field(
        default=None,
        description="Raw DNA sequence for non_cutters, unique_cutters, or flank_check.",
    )
    topology: Topology | None = Field(
        default=None,
        description="Optional topology override ('circular' or 'linear').",
    )
    flank_bp: int | None = Field(
        default=None,
        ge=0,
        description="Explicit 5' flanking base count for single-enzyme `flank_check` without a full sequence.",
    )
    outside_cds_only: bool = Field(
        default=False,
        description="For `unique_cutters`, keep only cutters falling outside annotated CDS intervals.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional `.json` output path to save structured enzyme results.",
    )

    @field_validator("enzymes", mode="before")
    @classmethod
    def _coerce_enzymes(cls, value: Any) -> list[str]:
        if value is None:
            return []
        if isinstance(value, str):
            return [p.strip() for p in value.split(",") if p.strip()]
        if isinstance(value, list):
            out: list[str] = []
            for item in value:
                for p in str(item).split(","):
                    if p.strip():
                        out.append(p.strip())
            return out
        raise ValueError("`enzymes` must be a list of enzyme names or comma-separated string.")


class SettingsModel(BaseToolSettings):
    """Catalog preset, methylation state, and screening limits for `enzyme_info`."""

    preset: CatalogPreset = Field(
        default="all",
        description="Catalog subset: 'all', 'common', 'unique', 'six_cutters', or 'type_iis'.",
    )
    common_only: bool = Field(
        default=False,
        description="Restrict search/non_cutters/unique_cutters results to curated common enzymes.",
    )
    methylation_state: dict[str, bool] = Field(
        default_factory=lambda: {"dam": True, "dcm": True, "cpg": False},
        description="Host Dam/Dcm/CpG methylation state used during non_cutters/unique_cutters screening.",
    )
    include_blunt_in_compatible: bool = Field(
        default=False,
        description="Include all blunt cutters when running `compatible_ends` on a blunt enzyme.",
    )
    max_results: int = Field(
        default=100,
        ge=1,
        le=1000,
        description="Maximum matching enzyme entries returned per query.",
    )


class OutputModel(BaseModel):
    """Structured REBASE restriction enzyme intelligence output."""

    action: EnzymeAction
    catalog_size: int
    catalog_sha256: str
    enzymes: list[EnzymeCatalogEntry] = Field(default_factory=list)
    compatible_matches: list[CompatibleEndMatch] = Field(default_factory=list)
    isoschizomers: list[IsoschizomerEntry] = Field(default_factory=list)
    flank_checks: list[FlankCheckResult] = Field(default_factory=list)
    output_path: Path | None = None
    warnings: list[str] = Field(default_factory=list)
