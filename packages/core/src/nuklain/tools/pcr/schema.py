"""Pydantic input, settings, and output schemas for the `pcr` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, Field, field_validator

from nuklain.config import canonical_json_dumps
from nuklain.model import Primer, SequenceRecord, Strand, Topology
from nuklain.registry.spec import BaseToolSettings
from nuklain.tools.primer_design.thermo import SaltCorrection, TmMethod

ActorType = Literal["user", "agent", "pipeline"]


def _coerce_primer_arg(value: Any) -> str:
    """Normalize a raw sequence string, Primer model, or Primer dict into string form."""
    if isinstance(value, str):
        return value
    if isinstance(value, Primer):
        return canonical_json_dumps(value.model_dump(mode="json"))
    if isinstance(value, Mapping):
        return canonical_json_dumps(dict(value))
    raise ValueError(f"Primer argument must be a DNA sequence string or Primer dict, got {type(value).__name__}.")


class InputModel(BaseModel):
    """Inputs accepted by `pcr` for 3'-anchored template hybridization and amplification."""

    record: SequenceRecord | None = Field(
        default=None,
        description="In-memory template SequenceRecord (optional when `input_path` or `sequence` is provided).",
    )
    input_path: Path | None = Field(
        default=None,
        description="Path to template sequence file (.nkl, .dna, .gb, .embl, .fa, .gff3, .oc.json).",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional path to save the linear PCR amplicon SequenceRecord.",
    )
    sequence: str | None = Field(
        default=None,
        description="Optional raw DNA template string when `record` and `input_path` are omitted.",
    )
    topology: Topology | None = Field(
        default=None,
        description="Optional topology override ('circular' or 'linear').",
    )
    fwd_primer: str = Field(
        description="Forward 5'->3' primer sequence string or JSON/Primer dict.",
    )
    rev_primer: str = Field(
        description="Reverse 5'->3' primer sequence string or JSON/Primer dict.",
    )
    product_id: str | None = Field(
        default=None,
        description="Optional identifier override for the generated PCR amplicon record.",
    )
    product_name: str | None = Field(
        default=None,
        description="Optional human-readable name override for the generated PCR amplicon record.",
    )
    actor: ActorType = Field(
        default="user",
        description="Actor label recorded on the appended `HistoryNode(tool='pcr', ...)`.",
    )

    @field_validator("fwd_primer", "rev_primer", mode="before")
    @classmethod
    def _normalize_primer_field(cls, value: Any) -> str:
        return _coerce_primer_arg(value)


class SettingsModel(BaseToolSettings):
    """Hybridization stringency, thermodynamic Ta/ion/DMSO controls, and polymerase preset."""

    min_3prime_match: int = Field(
        default=12,
        ge=4,
        le=40,
        description="Minimum exact 3'-terminal complementary bases required to prime extension.",
    )
    max_mismatches: int = Field(
        default=2,
        ge=0,
        le=10,
        description="Maximum internal mismatches tolerated 5' of the 3' anchor.",
    )
    max_amplicon_bp: int = Field(
        default=25000,
        ge=1,
        le=10_000_000,
        description="Maximum productive PCR product length in base pairs.",
    )
    inherit_features: bool = Field(
        default=True,
        description="Remap and inherit template features contained within the PCR amplicon.",
    )
    polymerase: str = Field(
        default="Q5",
        description="Polymerase preset name loaded from `configs/cloning_standards/polymerases.toml`.",
    )
    target_tm_c: float = Field(
        default=60.0,
        gt=0.0,
        le=100.0,
        description="Target primer binding melting temperature (C).",
    )
    annealing_temp_c: float | None = Field(
        default=None,
        ge=30.0,
        le=90.0,
        description="Optional manual annealing temperature override (C); None auto-computes polymerase Ta.",
    )
    min_binding_tm_c: float = Field(
        default=48.0,
        ge=20.0,
        le=90.0,
        description="Minimum recommended template-binding Tm (C) before emitting a low-Tm warning.",
    )
    max_tm_diff_c: float = Field(
        default=5.0,
        ge=0.0,
        le=30.0,
        description="Maximum recommended |Fwd Tm - Rev Tm| spread (C).",
    )
    tm_tolerance_c: float = Field(
        default=5.0,
        ge=0.0,
        le=30.0,
        description="Allowed deviation (C) between effective annealing temperature and primer Tm.",
    )
    tm_method: TmMethod = Field(
        default="santalucia1998",
        description="Nearest-neighbor thermodynamic Tm model ('santalucia1998' or 'breslauer1986').",
    )
    salt_correction: SaltCorrection = Field(
        default="owczarzy2008",
        description="Monovalent/divalent salt correction model ('owczarzy2008', 'owczarzy2004', 'santalucia1998').",
    )
    na_mm: float = Field(default=50.0, ge=0.0, description="Monovalent cation concentration [Na+] in mM.")
    mg_mm: float = Field(default=2.0, ge=0.0, description="Divalent magnesium concentration [Mg2+] in mM.")
    dntp_mm: float = Field(default=0.2, ge=0.0, description="Total dNTP concentration in mM.")
    primer_conc_nm: float = Field(default=500.0, gt=0.0, description="Total primer concentration in nM.")
    dmso_pct: float = Field(
        default=0.0,
        ge=0.0,
        le=20.0,
        description="DMSO co-solvent percentage (% v/v); applies -0.6 C / % DMSO annealing shift.",
    )
    cycles: int = Field(default=30, ge=1, le=60, description="Number of PCR amplification cycles.")
    phosphorylate_primers: bool = Field(
        default=False,
        description="Whether synthetic primers carry 5'-phosphate (standard unmodified primers are 5'-OH = False).",
    )


class PrimerBindingHit(BaseModel):
    """Verified 3'-anchored template hybridization hit for a primer."""

    primer_id: str = Field(description="Primer identifier.")
    primer_name: str = Field(description="Primer display name.")
    sequence: str = Field(description="Full 5'->3' primer sequence.")
    binding_sequence: str = Field(description="3' template-annealing portion of the primer.")
    tail_sequence: str = Field(default="", description="Unpaired 5' overhang tail carried into the amplicon.")
    tail_len: int = Field(default=0, description="Length of the 5' tail in nucleotides.")
    start: int = Field(description="0-based binding start coordinate on template.")
    end: int = Field(description="0-based binding end coordinate on template.")
    strand: Strand = Field(description="Bound template strand (+1 or -1).")
    match_length: int = Field(description="Length of hybridized footprint on template in bp.")
    mismatches: int = Field(description="Mismatch count inside the hybridized footprint.")
    tm: float = Field(default=0.0, description="Alias of `binding_tm` (C).")
    binding_tm: float = Field(description="Melting temperature (C) of the template-binding core.")
    full_tm: float = Field(description="Melting temperature (C) of the full primer sequence.")


class OffTargetHit(BaseModel):
    """Secondary binding locus or spurious PCR off-target amplification product."""

    kind: Literal["secondary_amplicon", "self_priming_amplicon", "mispriming_site"] = Field(
        description="Category of off-target hybridization or amplification event."
    )
    primer_role: Literal["fwd", "rev", "fwd+rev", "fwd+fwd", "rev+rev"] = Field(
        description="Primer or pair participating in the off-target event."
    )
    start: int = Field(description="0-based start coordinate on template.")
    end: int = Field(description="0-based end coordinate on template.")
    strand: Strand | None = Field(default=None, description="Template strand for single-site hits.")
    match_length: int = Field(default=0, description="Matched 3'-anchored footprint length in bp.")
    mismatches: int = Field(default=0, description="Mismatch count in the hybridized region.")
    amplicon_bp: int | None = Field(default=None, description="Off-target product length if productive pair.")
    detail: str = Field(default="", description="Human-readable diagnostic summary.")


class OutputModel(BaseModel):
    """Result payload returned by `pcr`."""

    record: SequenceRecord = Field(
        description="Linear PCR amplicon SequenceRecord with remapped features, bound primers, and provenance DAG."
    )
    amplicon_bp: int = Field(description="Length of the synthesized PCR amplicon in bp.")
    polymerase: str = Field(description="Resolved polymerase preset name.")
    adds_3prime_a: bool = Field(description="Whether the selected polymerase adds a non-templated 3' A overhang.")
    extension_time_sec: float = Field(description="Estimated polymerase extension time in seconds.")
    recommended_ta_c: float = Field(description="Polymerase-recommended annealing temperature (C).")
    effective_ta_c: float = Field(description="Effective annealing temperature used in thermocycler program (C).")
    tm_diff_c: float = Field(description="Absolute Tm difference between forward and reverse binding cores (C).")
    ta_within_tolerance: bool = Field(
        default=True,
        description="True when effective annealing temperature lies within `tm_tolerance_c`.",
    )
    dmso_pct: float = Field(default=0.0, description="Applied DMSO percentage (% v/v).")
    phosphorylated_ends: bool = Field(
        default=False,
        description="Whether amplicon termini carry 5'-phosphate (False for unmodified primers).",
    )
    thermocycler_program: list[dict[str, Any]] = Field(
        default_factory=list,
        description="Structured PCR thermocycler cycling steps (initial denat, cycles, final ext, hold).",
    )
    fwd_binding: PrimerBindingHit = Field(description="Selected forward primer binding geometry and Tm.")
    rev_binding: PrimerBindingHit = Field(description="Selected reverse primer binding geometry and Tm.")
    off_targets: list[OffTargetHit] = Field(
        default_factory=list,
        description="Secondary binding hits and non-primary off-target amplification events.",
    )
    output_path: Path | None = Field(default=None, description="Saved amplicon file path, if requested.")
    warnings: list[str] = Field(default_factory=list, description="Deterministic PCR QC warnings.")
