"""Pydantic input, settings, and output schemas for the `crispr_design` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path
from typing import Literal

from pydantic import BaseModel, Field, field_validator, model_validator

from nuklain.model import CircularInterval, SequenceRecord, Strand, Topology
from nuklain.registry.spec import BaseToolSettings

PamSide = Literal["3prime", "5prime"]
CloningEnzyme = Literal["BbsI", "BsaI", "BsmBI", "SapI", "custom", "none"]
ActorType = Literal["user", "agent", "pipeline"]

_VALID_IUPAC_DNA = frozenset("ACGTNRYWSKMBDHV")
_CLONING_ENZYME_CANONICAL: dict[str, CloningEnzyme] = {
    "bbsi": "BbsI",
    "bsai": "BsaI",
    "bsmbi": "BsmBI",
    "sapi": "SapI",
    "custom": "custom",
    "none": "none",
}


class PamDefinition(BaseModel):
    """Resolved Cas PAM recognition motif, spacer length, and cleavage geometry."""

    id: str = Field(description="Canonical PAM preset identifier or 'custom'.")
    cas_system: str = Field(description="Cas nuclease family label.")
    pattern: str = Field(description="5'->3' IUPAC PAM motif pattern.")
    pam_side: PamSide = Field(description="PAM position relative to spacer ('3prime' or '5prime').")
    spacer_len: int = Field(ge=15, le=30, description="Guide spacer length in nucleotides.")
    cut_offset_from_pam: int = Field(
        description="Signed cleavage offset from PAM start ('3prime') or PAM end ('5prime')."
    )
    overhang_bp: int = Field(
        default=0,
        ge=0,
        le=15,
        description="Double-strand break stagger length in bp (0 for blunt Cas9, 5 for Cas12a).",
    )
    description: str = Field(default="", description="Human-readable PAM specification summary.")


class InputModel(BaseModel):
    """Inputs accepted by `crispr_design` for PAM scanning, oligo cloning, and HDR arm design."""

    record: SequenceRecord | None = Field(
        default=None,
        description="In-memory DNA or RNA SequenceRecord to scan (optional if `input_path` or `sequence` given).",
    )
    input_path: Path | None = Field(
        default=None,
        description="Path to an input sequence file (.nkl, .dna, .gb, .embl, .fa, .gff3, .oc.json).",
    )
    sequence: str | None = Field(
        default=None,
        description="Raw DNA/RNA sequence string when `record` and `input_path` are omitted.",
    )
    topology: Topology | None = Field(
        default=None,
        description="Optional topology override ('circular' or 'linear'; defaults to record topology or 'linear').",
    )
    target_start: int | None = Field(
        default=None,
        ge=0,
        description="Optional 0-based inclusive start coordinate of the target cleavage window.",
    )
    target_end: int | None = Field(
        default=None,
        ge=0,
        description="Optional 0-based exclusive end coordinate of the target window (may wrap origin if circular).",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional output path (.json, .tsv, .csv, or sequence file .nkl/.gb/.dna/.fa/.gff3/.oc.json).",
    )
    annotate_top_n: int = Field(
        default=5,
        ge=0,
        le=50,
        description="Maximum number of top-ranked gRNA spacers attached as features when building a SequenceRecord.",
    )
    actor: ActorType = Field(
        default="user",
        description="Actor label recorded on the appended `HistoryNode(tool='crispr_design')`.",
    )

    @model_validator(mode="after")
    def _validate_target_window(self) -> InputModel:
        if (self.target_start is None) != (self.target_end is None):
            raise ValueError("Provide both `target_start` and `target_end`, or omit both.")
        return self


class SettingsModel(BaseToolSettings):
    """Cas system, scoring filters, vector cloning enzyme, and HDR homology arm settings."""

    cas_system: str = Field(
        default="SpCas9_NGG",
        description=(
            "Cas PAM preset ID or system name from `configs/features/crispr_elements.toml` "
            "('SpCas9_NGG', 'SpCas9_NAG', 'SaCas9', 'Cas12a_TTTV', 'SpCas9_NG') or 'custom'."
        ),
    )
    pam_pattern: str | None = Field(
        default=None,
        description="Optional custom IUPAC PAM pattern override (required when `cas_system='custom'`).",
    )
    pam_side: PamSide | None = Field(
        default=None,
        description="Optional PAM side override relative to spacer ('3prime' or '5prime').",
    )
    spacer_len: int | None = Field(
        default=None,
        ge=15,
        le=30,
        description="Optional spacer length override in nucleotides (15-30).",
    )
    cut_offset_from_pam: int | None = Field(
        default=None,
        description="Optional signed primary cut offset relative to the spacer-PAM boundary.",
    )
    overhang_bp: int | None = Field(
        default=None,
        ge=0,
        le=15,
        description="Optional staggered cleavage overhang override in bp.",
    )
    cloning_enzyme: CloningEnzyme = Field(
        default="BbsI",
        description="Vector Type IIS cloning enzyme overhang spec ('BbsI', 'BsaI', 'BsmBI', 'SapI', 'custom', 'none').",
    )
    cloning_fwd_overhang: str | None = Field(
        default=None,
        description="Optional custom 5' overhang prepended to the forward cloning oligonucleotide.",
    )
    cloning_rev_overhang: str | None = Field(
        default=None,
        description="Optional custom 5' overhang prepended to the reverse cloning oligonucleotide.",
    )
    prepend_u6_g: bool = Field(
        default=True,
        description="Prepend 5' G (and 3' C on reverse oligo) for U6 transcription when spacer does not start with G.",
    )
    gc_min: float = Field(
        default=0.30,
        ge=0.0,
        le=1.0,
        description="Minimum preferred spacer GC fraction in [0.0, 1.0].",
    )
    gc_max: float = Field(
        default=0.80,
        ge=0.0,
        le=1.0,
        description="Maximum preferred spacer GC fraction in [0.0, 1.0].",
    )
    avoid_poly_t: bool = Field(
        default=True,
        description="Penalize spacers containing Pol III terminator poly-T tracts (TTTT).",
    )
    hdr_arm_bp: int = Field(
        default=500,
        ge=0,
        le=5000,
        description="Length in bp of left and right HDR homology arms extracted around each cut position.",
    )
    max_mismatches: int = Field(
        default=3,
        ge=0,
        le=3,
        description="Maximum Hamming mismatches (0-3) tracked in the local similarity index.",
    )
    require_qc_pass: bool = Field(
        default=False,
        description="When true, exclude candidates that fail GC, poly-T, or internal cloning site checks.",
    )
    max_candidates: int = Field(
        default=50,
        ge=1,
        le=5000,
        description="Maximum number of ranked gRNA candidates returned.",
    )

    @field_validator("cloning_enzyme", mode="before")
    @classmethod
    def _normalize_cloning_enzyme(cls, value: object) -> object:
        if isinstance(value, str):
            key = value.strip().lower()
            if key in _CLONING_ENZYME_CANONICAL:
                return _CLONING_ENZYME_CANONICAL[key]
        return value

    @field_validator("pam_pattern")
    @classmethod
    def _validate_pam_pattern(cls, value: str | None) -> str | None:
        if value is None:
            return None
        cleaned = "".join(value.split()).upper().replace("U", "T")
        if not cleaned:
            raise ValueError("`pam_pattern` must not be empty when specified.")
        invalid = sorted({ch for ch in cleaned if ch not in _VALID_IUPAC_DNA})
        if invalid:
            raise ValueError(f"`pam_pattern` contains invalid IUPAC nucleotide character(s): {invalid}.")
        return cleaned

    @field_validator("cloning_fwd_overhang", "cloning_rev_overhang")
    @classmethod
    def _validate_overhang(cls, value: str | None) -> str | None:
        if value is None:
            return None
        cleaned = "".join(value.split()).upper().replace("U", "T")
        invalid = sorted({ch for ch in cleaned if ch not in _VALID_IUPAC_DNA})
        if invalid:
            raise ValueError(f"Overhang `{cleaned}` contains invalid IUPAC nucleotide character(s): {invalid}.")
        return cleaned

    @model_validator(mode="after")
    def _validate_consistency(self) -> SettingsModel:
        if self.gc_min > self.gc_max:
            raise ValueError(f"`gc_min` ({self.gc_min}) must be <= `gc_max` ({self.gc_max}).")
        if self.cas_system.strip().lower() == "custom" and not self.pam_pattern:
            raise ValueError("`pam_pattern` is required when `cas_system` is 'custom'.")
        return self


class LocalMismatchCounts(BaseModel):
    """Exact and 1-3 bp mismatch counts across both strands of the full input sequence."""

    exact_total: int = Field(description="Total exact spacer occurrences across both strands (>= 1).")
    exact_off_targets: int = Field(description="Non-self exact occurrences elsewhere in the sequence.")
    mismatch_1: int = Field(description="Non-self occurrences across both strands with 1 mismatch.")
    mismatch_2: int = Field(description="Non-self occurrences across both strands with 2 mismatches.")
    mismatch_3: int = Field(description="Non-self occurrences across both strands with 3 mismatches.")
    total_off_targets: int = Field(
        description="Total non-self off-target sites within `max_mismatches` mismatches."
    )
    pam_flanked_off_targets: int = Field(
        description="Number of non-self off-target sites (0-max_mismatches) flanked by a matching PAM."
    )


class AnnealedOligoPair(BaseModel):
    """Paired cloning oligonucleotides with vector-compatible 5' overhangs."""

    enzyme: str = Field(description="Applied cloning enzyme overhang specification.")
    fwd_overhang: str = Field(description="5' overhang prepended to the forward/sense oligo.")
    rev_overhang: str = Field(description="5' overhang prepended to the reverse/antisense oligo.")
    u6_g_prepended: bool = Field(
        default=False,
        description="True when a 5' G (and complementary 3' C) was added for U6 Pol III initiation.",
    )
    forward_oligo: str = Field(description="Complete 5'->3' top/sense cloning oligonucleotide.")
    reverse_oligo: str = Field(description="Complete 5'->3' bottom/antisense cloning oligonucleotide.")
    annealed_duplex_bp: int = Field(description="Length in bp of the complementary double-stranded core.")
    has_internal_site: bool = Field(
        default=False,
        description="True if the cloned spacer insert contains an internal recognition site for `enzyme`.",
    )


class HdrArms(BaseModel):
    """Left and right HDR homology arm intervals and extracted sequences around the cleavage locus."""

    requested_arm_bp: int = Field(description="Configured `hdr_arm_bp` homology arm length.")
    left_interval: CircularInterval = Field(
        description="Left homology arm interval immediately upstream of `cut_position` (+1 coordinate frame)."
    )
    right_interval: CircularInterval = Field(
        description="Right homology arm interval immediately downstream of `cut_position` (+1 coordinate frame)."
    )
    left_length_bp: int = Field(description="Actual extracted left homology arm length in bp.")
    right_length_bp: int = Field(description="Actual extracted right homology arm length in bp.")
    left_sequence: str = Field(description="5'->3' DNA sequence of the left homology arm.")
    right_sequence: str = Field(description="5'->3' DNA sequence of the right homology arm.")
    wraps_origin: bool = Field(
        default=False,
        description="True when either homology arm spans coordinate 0 on a circular sequence.",
    )


class GuideCandidate(BaseModel):
    """Ranked CRISPR guide RNA candidate with scoring, mismatch QC, oligos, and HDR arms."""

    rank: int = Field(description="1-based deterministic rank ordered by `(-score, interval.start, strand, sequence)`.")
    id: str = Field(description="Deterministic candidate identifier.")
    sequence: str = Field(description="5'->3' guide spacer DNA sequence.")
    rna_sequence: str = Field(description="5'->3' guide spacer RNA sequence (T->U).")
    pam: str = Field(description="Matched 5'->3' PAM sequence on the target strand.")
    strand: Strand = Field(description="Target protospacer strand (+1 or -1).")
    interval: CircularInterval = Field(description="0-based half-open `[start, end)` spacer CircularInterval.")
    pam_interval: CircularInterval = Field(description="0-based half-open `[start, end)` PAM CircularInterval.")
    protospacer_interval: CircularInterval = Field(
        description="Combined spacer + PAM 0-based CircularInterval."
    )
    wraps_origin: bool = Field(
        default=False,
        description="True if spacer or PAM wraps across position 0 on a circular sequence.",
    )
    cut_position: int = Field(description="0-based primary double-strand break cleavage position (+1 frame).")
    cut_top: int = Field(description="0-based cleavage position on the +1 top strand.")
    cut_bottom: int = Field(description="0-based cleavage position on the -1 bottom strand.")
    overhang_bp: int = Field(description="Staggered cleavage overhang length in bp.")
    score: float = Field(description="Combined deterministic ranking score in [0.0, 1.0].")
    on_target_score: float = Field(
        description="Doench-rule position-weighted and GC-balanced on-target activity score in [0.0, 1.0]."
    )
    specificity_score: float = Field(description="Local sequence uniqueness specificity factor in (0.0, 1.0].")
    gc_fraction: float = Field(description="Spacer GC fraction in [0.0, 1.0].")
    gc_percent: float = Field(description="Spacer GC percentage in [0.0, 100.0].")
    gc_in_range: bool = Field(description="True when `gc_min <= gc_fraction <= gc_max`.")
    has_poly_t: bool = Field(description="True when spacer contains a Pol III terminator tract (TTTT).")
    has_homopolymer: bool = Field(description="True when spacer contains any 4-nt homopolymer run.")
    max_hairpin_stem_bp: int = Field(description="Longest intramolecular inverted-repeat stem inside spacer.")
    has_internal_cloning_site: bool = Field(
        description="True when cloned spacer insert contains an internal `cloning_enzyme` site."
    )
    qc_passed: bool = Field(description="True when GC, poly-T, and cloning-site checks pass.")
    qc_reasons: list[str] = Field(
        default_factory=list,
        description="Deterministic list of QC failure or warning flags.",
    )
    mismatches: LocalMismatchCounts = Field(description="Local sequence similarity mismatch counts.")
    oligos: AnnealedOligoPair = Field(description="Paired annealed cloning oligos with vector overhangs.")
    hdr_arms: HdrArms = Field(description="Left and right HDR homology arms flanking the cut position.")


class OutputModel(BaseModel):
    """Structured gRNA design table returned by `crispr_design`."""

    record_id: str = Field(description="Identifier of the scanned sequence or record.")
    topology: Topology = Field(description="Resolved construct topology ('circular' or 'linear').")
    sequence_length: int = Field(description="Input sequence length in base pairs.")
    cas_system: str = Field(description="Resolved Cas system or preset identifier.")
    pam_pattern: str = Field(description="Effective IUPAC PAM motif pattern used during scanning.")
    pam_side: PamSide = Field(description="PAM orientation relative to spacer ('3prime' or '5prime').")
    spacer_len: int = Field(description="Effective spacer length in nucleotides.")
    cloning_enzyme: str = Field(description="Applied cloning enzyme overhang specification.")
    total_candidates_found: int = Field(
        description="Total matching candidates before `max_candidates` truncation."
    )
    qc_passed_count: int = Field(
        description="Number of candidates among `candidates` that pass all QC checks."
    )
    candidates: list[GuideCandidate] = Field(
        default_factory=list,
        description="Ranked gRNA candidates sorted by `(-score, interval.start, strand, sequence)`.",
    )
    best_candidate: GuideCandidate | None = Field(
        default=None,
        description="Highest-ranked gRNA candidate (`candidates[0]`), or None if no PAM matched.",
    )
    record: SequenceRecord | None = Field(
        default=None,
        description="Updated SequenceRecord with top gRNA spacer features attached (when record/input_path/sequence save requested).",
    )
    output_path: Path | None = Field(
        default=None,
        description="Saved output file path, if `output_path` was supplied.",
    )
    warnings: list[str] = Field(default_factory=list, description="Deterministic design and QC warnings.")
