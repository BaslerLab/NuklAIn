"""Pydantic input, settings, and output schemas for the `primer_design` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, Field, model_validator

from nuklain.model import Primer, SequenceRecord, Strand, Topology
from nuklain.registry.spec import BaseToolSettings
from nuklain.tools.primer_design.thermo import OligoVendor

PrimerDesignMode = Literal["pair", "overhang", "sdm", "check_pool", "sequencing"]
PrimerEngine = Literal["nuklain_thal", "primer3_core"]
TmMethod = Literal["santalucia1998", "breslauer1986"]
SaltCorrection = Literal["owczarzy2004", "owczarzy2008", "santalucia1998"]
SdmMutationType = Literal["auto", "substitution", "insertion", "deletion"]
SdmStyle = Literal["overlapping", "back_to_back"]
ActorType = Literal["user", "agent", "pipeline"]


class InputModel(BaseModel):
    """Inputs accepted by `primer_design` across pair, overhang, SDM, pool, and sequencing modes."""

    action: str | None = Field(
        default=None,
        description="Optional compatibility action argument ignored by primer_design.",
    )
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
        description="Optional path to save the template SequenceRecord with designed primers attached.",
    )
    sequence: str | None = Field(
        default=None,
        description="Raw DNA template sequence string (used when `record` and `input_path` are omitted).",
    )
    topology: Topology | None = Field(
        default=None,
        description="Optional topology override ('circular' or 'linear'; defaults to record topology or 'linear').",
    )
    mode: PrimerDesignMode = Field(
        default="pair",
        description="Design mode: 'pair', 'overhang', 'sdm', 'check_pool', or 'sequencing'.",
    )
    target_start: int | None = Field(
        default=None,
        description="0-based inclusive start coordinate of the target interval `[target_start, target_end)`.",
    )
    target_end: int | None = Field(
        default=None,
        description="0-based exclusive end coordinate of the target interval `[target_start, target_end)`.",
    )
    target_feature: str | None = Field(
        default=None,
        description="Optional feature id/label/gene name used instead of `target_start`/`target_end`.",
    )
    whole_plasmid: bool = Field(
        default=False,
        description="Set True to permit designing primers across the entire circular plasmid (>1,200 bp) without target coordinates.",
    )
    simulate_pcr: bool = Field(
        default=False,
        description="When True, simulate in-silico PCR with the winning primer pair and return `amplicon_record`.",
    )
    fwd_tail: str = Field(
        default="",
        description="5' overhang extension prepended to the forward primer in 'overhang' (or 'pair') mode.",
    )
    rev_tail: str = Field(
        default="",
        description="5' overhang extension prepended to the reverse primer in 'overhang' (or 'pair') mode.",
    )
    mutation_pos: int | None = Field(
        default=None,
        description="0-based start coordinate of the SDM mutation locus on the template.",
    )
    mutation_end: int | None = Field(
        default=None,
        description="Optional 0-based exclusive end coordinate for SDM substitution or deletion.",
    )
    delete_len: int | None = Field(
        default=None,
        description="Optional number of bases to delete starting at `mutation_pos` in 'sdm' mode.",
    )
    alt_sequence: str | None = Field(
        default=None,
        description="Mutant/inserted 5'->3' DNA sequence for 'sdm' mode (empty string for deletion).",
    )
    sdm_mutation_type: SdmMutationType = Field(
        default="auto",
        description="SDM edit kind: 'auto', 'substitution', 'insertion', or 'deletion'.",
    )
    sdm_style: SdmStyle = Field(
        default="overlapping",
        description="SDM primer architecture: 'overlapping' (QuikChange-style) or 'back_to_back' (inverse PCR).",
    )
    flank_bp: int = Field(
        default=0,
        ge=0,
        le=500,
        description="Optional external flanking search window (bp) upstream of `target_start` and downstream of `target_end`.",
    )
    fwd_enzyme: str | None = Field(
        default=None,
        description="Optional restriction enzyme site (with commercial 5' clamp from REBASE) prepended to the forward primer.",
    )
    rev_enzyme: str | None = Field(
        default=None,
        description="Optional restriction enzyme site (with commercial 5' clamp from REBASE) prepended to the reverse primer.",
    )
    in_frame: bool = Field(
        default=False,
        description=(
            "Leave False by default; set True only when explicitly cloning into a specific fusion reading frame "
            "with fwd_enzyme/rev_enzyme (inserts 0-2 G padding bases to preserve frame across the restriction site)."
        ),
    )
    frame_offset: int = Field(
        default=0,
        ge=0,
        le=2,
        description="Target reading frame phase offset (0, 1, or 2 bp) when `in_frame=True`.",
    )
    background_sequences: list[str] = Field(
        default_factory=list,
        description="Optional background DNA sequences screened against 3'-anchor off-target mispriming.",
    )
    background_paths: list[Path] = Field(
        default_factory=list,
        description="Optional background sequence files screened against 3'-anchor off-target mispriming.",
    )
    background_construct_ids: list[str] = Field(
        default_factory=list,
        description="Optional built-in vector/construct IDs (e.g. `pUC19`, `pET-28a`) screened against 3'-anchor mispriming.",
    )
    pool_primers: list[str | Primer] = Field(
        default_factory=list,
        description="2-32 primer sequences or `Primer` objects inspected pairwise in `mode='check_pool'`.",
    )
    read_length_bp: int = Field(
        default=700,
        ge=200,
        le=1500,
        description="Effective Sanger read length (bp) for `mode='sequencing'`.",
    )
    walk_overlap_bp: int = Field(
        default=120,
        ge=30,
        le=500,
        description="Target overlap (bp) between consecutive reads in `mode='sequencing'`.",
    )
    bidirectional: bool = Field(
        default=True,
        description="Design both sense (+1) and antisense (-1) reads in `mode='sequencing'`.",
    )
    include_flanking_junctions: bool = Field(
        default=True,
        description="Include flanking primers 50-150 bp outside target junctions when space permits.",
    )
    order_sheet_path: Path | None = Field(
        default=None,
        description="Optional output path to write a vendor-formatted oligo synthesis order `.tsv` or `.csv` sheet.",
    )
    name_prefix: str = Field(
        default="primer",
        description="Prefix used when generating deterministic primer IDs and names.",
    )
    actor: ActorType = Field(
        default="user",
        description="Actor label recorded when updating/saving a SequenceRecord.",
    )

    @model_validator(mode="after")
    def _validate_sequencing_walk(self) -> InputModel:
        if self.walk_overlap_bp >= self.read_length_bp:
            raise ValueError(
                f"walk_overlap_bp ({self.walk_overlap_bp}) must be < read_length_bp ({self.read_length_bp})."
            )
        return self


class SettingsModel(BaseToolSettings):
    """Thermodynamic, polymerase, and structural QC settings for `primer_design`."""

    target_tm: float = Field(
        default=60.0,
        gt=0.0,
        le=100.0,
        description="Target template-binding melting temperature (degrees Celsius).",
    )
    tm_method: TmMethod = Field(
        default="santalucia1998",
        description="Nearest-neighbor thermodynamic table: 'santalucia1998' or 'breslauer1986'.",
    )
    salt_correction: SaltCorrection = Field(
        default="owczarzy2008",
        description="Salt/divalent correction model: 'owczarzy2004', 'owczarzy2008', or 'santalucia1998'.",
    )
    polymerase: str = Field(
        default="Q5",
        description="Polymerase preset name loaded from `configs/cloning_standards/polymerases.toml`.",
    )
    na_mm: float = Field(
        default=50.0,
        ge=0.0,
        description="Monovalent cation concentration ([Na+]/[K+]) in mM.",
    )
    mg_mm: float = Field(
        default=2.0,
        ge=0.0,
        description="Divalent magnesium concentration ([Mg2+]) in mM.",
    )
    dntp_mm: float = Field(
        default=0.2,
        ge=0.0,
        description="Total dNTP concentration in mM (chelates free Mg2+).",
    )
    primer_conc_nm: float = Field(
        default=500.0,
        gt=0.0,
        description="Total oligonucleotide primer concentration in nM.",
    )
    min_len: int = Field(
        default=18,
        ge=10,
        le=60,
        description="Minimum template-binding primer length in nucleotides.",
    )
    max_len: int = Field(
        default=32,
        ge=10,
        le=60,
        description="Maximum template-binding primer length in nucleotides.",
    )
    max_hairpin_tm: float = Field(
        default=47.0,
        description="Maximum acceptable intramolecular hairpin melting temperature (degrees Celsius).",
    )
    min_dimer_dg: float = Field(
        default=-6.0,
        description="Minimum acceptable homodimer/heterodimer Gibbs free energy at 37 C (kcal/mol).",
    )
    gc_clamp: bool = Field(
        default=True,
        description="Prefer primers ending in a 3' G or C clamp.",
    )
    max_candidates: int = Field(
        default=5,
        ge=1,
        le=50,
        description="Maximum number of ranked primer pairs and individual candidates returned.",
    )
    engine: PrimerEngine = Field(
        default="nuklain_thal",
        description="Thermodynamic design backend (`nuklain_thal` exhaustive search or `primer3_core`).",
    )
    min_end_stability_dg: float = Field(
        default=-9.5,
        description="Lower 3'-pentamer duplex stability bound (kcal/mol at 37 C); values below this trigger mispriming QC failure.",
    )
    max_end_stability_dg: float = Field(
        default=-5.0,
        description="Target upper 3'-pentamer duplex stability bound (kcal/mol at 37 C); weaker values receive a ranking penalty.",
    )
    enforce_end_stability_bounds: bool = Field(
        default=False,
        description="When True, mark `qc_passed=False` if `end_stability_dg > max_end_stability_dg`.",
    )
    off_target_anchor_bp: int = Field(
        default=8,
        ge=6,
        le=12,
        description="3'-anchor k-mer length scanned across template and background sequences for off-target mispriming.",
    )
    max_snapback_dg: float = Field(
        default=-5.0,
        description="Chimeric 5'-tail snapback/hairpin stability threshold (kcal/mol at 37 C).",
    )
    order_vendor: OligoVendor = Field(
        default="IDT",
        description="Vendor column format for oligo synthesis order sheet export.",
    )
    purification_threshold_nt: int = Field(
        default=60,
        ge=25,
        le=200,
        description="Oligo length threshold (nt) above which HPLC/PAGE purification is selected in order sheets.",
    )
    phosphorylate_primers: bool = Field(
        default=False,
        description="Annotate exported oligo order rows with 5'-phosphate modification.",
    )

    @model_validator(mode="after")
    def _validate_lengths_and_ions(self) -> SettingsModel:
        if self.max_len < self.min_len:
            raise ValueError(f"max_len ({self.max_len}) must be >= min_len ({self.min_len}).")
        if self.na_mm <= 0.0 and self.mg_mm <= 0.0:
            raise ValueError("At least one of `na_mm` or `mg_mm` must be > 0.")
        if self.min_end_stability_dg > self.max_end_stability_dg:
            raise ValueError("min_end_stability_dg must be <= max_end_stability_dg.")
        return self


class DesignedPrimer(BaseModel):
    """Single designed oligonucleotide primer candidate with full thermodynamic QC."""

    id: str = Field(description="Deterministic primer identifier.")
    name: str = Field(description="Human-readable primer name.")
    direction: Literal["forward", "reverse"] = Field(description="Primer strand orientation.")
    strand: Strand = Field(description="Strand (+1 forward, -1 reverse).")
    sequence: str = Field(description="Complete 5'->3' primer sequence including any 5' tail.")
    binding_sequence: str = Field(description="Template-annealing 5'->3' sequence.")
    tail_sequence: str = Field(default="", description="5' overhang extension sequence.")
    tail_len: int = Field(default=0, description="Length of 5' overhang tail in bases.")
    start: int = Field(description="0-based binding start coordinate on template.")
    end: int = Field(description="0-based binding end coordinate on template.")
    length: int = Field(description="Total primer length in nucleotides.")
    binding_length: int = Field(description="Template-binding length in nucleotides.")
    gc_percent: float = Field(description="GC percentage (0-100) of the full primer sequence.")
    gc_clamp: bool = Field(description="True if 3' terminal nucleotide is G or C.")
    tm: float = Field(description="Primary annealing Tm (equal to `binding_tm`) in degrees C.")
    binding_tm: float = Field(description="Template-binding region Tm in degrees C.")
    full_tm: float = Field(description="Full primer sequence Tm (including tail/mutation) in degrees C.")
    hairpin_tm: float = Field(description="Predicted intramolecular hairpin Tm in degrees C.")
    hairpin_dg: float = Field(description="Predicted intramolecular hairpin delta-G at 37 C (kcal/mol).")
    homodimer_tm: float = Field(description="Predicted homodimer Tm in degrees C.")
    homodimer_dg: float = Field(description="Predicted homodimer delta-G at 37 C (kcal/mol).")
    end_stability_dg: float = Field(description="3' pentamer duplex stability delta-G at 37 C (kcal/mol).")
    off_target_hits: int = Field(default=0, description="Non-intended 3'-anchor off-target hits across template and backgrounds.")
    off_target_max_dg: float | None = Field(default=None, description="Strongest off-target 3'-anchored duplex delta-G (kcal/mol).")
    snapback_hairpin_dg: float = Field(default=0.0, description="Chimeric full-oligo hairpin/snapback delta-G at 37 C (kcal/mol).")
    penalty: float = Field(description="Deterministic thermodynamic and structural QC penalty score.")
    qc_passed: bool = Field(description="True if hairpin, homodimer, GC-clamp, end-stability, and off-target checks pass.")
    warnings: list[str] = Field(default_factory=list, description="Per-primer thermodynamic warnings.")

    def to_primer_model(self) -> Primer:
        """Convert to canonical `nuklain.model.Primer` metadata."""
        return Primer(
            id=self.id,
            name=self.name,
            sequence=self.sequence,
            start=self.start,
            end=self.end,
            strand=self.strand,
            tail_len=self.tail_len,
            tm=self.binding_tm,
        )


class PrimerPairCandidate(BaseModel):
    """Ranked forward + reverse primer pair with heterodimer QC."""

    rank: int = Field(description="1-based deterministic rank.")
    forward: DesignedPrimer = Field(description="Forward primer candidate.")
    reverse: DesignedPrimer = Field(description="Reverse primer candidate.")
    amplicon_bp: int = Field(description="Expected amplicon length in base pairs (including tails/edit).")
    tm_diff: float = Field(description="Absolute difference between forward and reverse binding Tm (C).")
    recommended_anneal_tm: float = Field(description="Recommended PCR annealing temperature (C).")
    heterodimer_tm: float = Field(description="Predicted forward-reverse heterodimer Tm (C).")
    heterodimer_dg: float = Field(description="Predicted forward-reverse heterodimer delta-G at 37 C (kcal/mol).")
    penalty: float = Field(description="Combined deterministic pair penalty score.")
    qc_passed: bool = Field(description="True if both primers and heterodimer checks pass.")
    warnings: list[str] = Field(default_factory=list, description="Pairwise compatibility warnings.")


class OutputModel(BaseModel):
    """Result payload returned by `primer_design`."""

    record_id: str = Field(description="Identifier of the template construct.")
    mode: PrimerDesignMode = Field(description="Executed design mode.")
    polymerase: str = Field(description="Resolved polymerase preset name.")
    reaction_conditions: dict[str, Any] = Field(
        description="Effective buffer, primer concentration, and thermodynamic method metadata.",
    )
    pairs: list[PrimerPairCandidate] = Field(
        default_factory=list,
        description="Top-ranked compatible primer pairs.",
    )
    candidates: list[DesignedPrimer] = Field(
        default_factory=list,
        description="Top-ranked individual forward and reverse primer candidates.",
    )
    best_pair: PrimerPairCandidate | None = Field(
        default=None,
        description="Highest-ranked primer pair (`pairs[0]`).",
    )
    primers: list[Primer] = Field(
        default_factory=list,
        description="Canonical `Primer` models for the top pair.",
    )
    record: SequenceRecord | None = Field(
        default=None,
        description="Updated SequenceRecord with designed primers attached (when record/input_path supplied).",
    )
    amplicon_record: SequenceRecord | None = Field(
        default=None,
        description="Simulated linear PCR amplicon SequenceRecord when `simulate_pcr=True`.",
    )
    engine_used: str = Field(
        default="nuklain_thal",
        description="Thermodynamic design engine executed for this call.",
    )
    pool_matrix: list[dict[str, Any]] = Field(
        default_factory=list,
        description="Pairwise N x N homodimer and heterodimer matrix rows (`mode='check_pool'`).",
    )
    pool_warnings: list[str] = Field(
        default_factory=list,
        description="Dimer and Tm compatibility warnings for primer pool checks.",
    )
    oligo_order_rows: list[dict[str, Any]] = Field(
        default_factory=list,
        description="Vendor-ready oligo synthesis order rows for selected primers or pool.",
    )
    oligo_order_tsv: str = Field(
        default="",
        description="Delimited vendor-ready oligo synthesis order sheet text.",
    )
    sequencing_primers: list[DesignedPrimer] = Field(
        default_factory=list,
        description="Ordered sequencing walk and junction primers (`mode='sequencing'`).",
    )
    sequencing_coverage_pct: float = Field(
        default=0.0,
        description="Percentage of target interval covered by sequencing reads (`mode='sequencing'`).",
    )
    uncovered_intervals: list[tuple[int, int]] = Field(
        default_factory=list,
        description="Uncovered 0-based `[start, end)` target intervals (`mode='sequencing'`).",
    )
    order_sheet_path: Path | None = Field(
        default=None,
        description="Saved oligo synthesis order sheet path, if `order_sheet_path` was provided.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Saved sequence file path, if `output_path` was requested.",
    )
    warnings: list[str] = Field(
        default_factory=list,
        description="Deterministic design and QC warnings.",
    )
