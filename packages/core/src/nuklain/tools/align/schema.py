"""Pydantic v2 input, settings, and output schemas for the `align` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

from nuklain.model import MoleculeType, SequenceRecord, Strand, Topology
from nuklain.registry.spec import BaseToolSettings

AlignMode = Literal["pairwise", "msa", "verify_plasmid"]
AlignmentStrategy = Literal["semi_global", "global", "local"]
VerifyKind = Literal["auto", "sanger", "nanopore"]
CdsImpactKind = Literal[
    "synonymous",
    "missense",
    "nonsense",
    "frameshift",
    "inframe_indel",
    "noncoding",
]
ActorType = Literal["user", "agent", "pipeline"]


class CdsImpact(BaseModel):
    """Predicted amino-acid and reading-frame consequence of a variant on an overlapping CDS."""

    feature_id: str = Field(description="CDS feature identifier.")
    feature_label: str = Field(description="CDS display label.")
    strand: Strand = Field(description="CDS coding strand (+1 or -1).")
    impact: CdsImpactKind = Field(
        description="Consequence classification ('synonymous', 'missense', 'nonsense', 'frameshift', 'inframe_indel')."
    )
    codon_index: int | None = Field(default=None, description="1-based codon index inside the CDS.")
    ref_codon: str | None = Field(default=None, description="Reference DNA codon.")
    alt_codon: str | None = Field(default=None, description="Mutant DNA codon.")
    ref_aa: str | None = Field(default=None, description="Reference amino acid.")
    alt_aa: str | None = Field(default=None, description="Mutant amino acid.")
    hgvs_p: str | None = Field(default=None, description="Compact protein notation (e.g., p.G42D, p.Q42*, p.R42fs).")


class VariantCall(BaseModel):
    """Detected SNP, insertion, or deletion relative to the reference coordinate frame."""

    read_id: str = Field(default="query", description="Originating query/read identifier.")
    kind: Literal["SNP", "INS", "DEL"] = Field(description="Variant event class.")
    ref_pos: int = Field(description="0-based start position on the reference sequence.")
    ref_end: int = Field(description="0-based exclusive end position on the reference sequence.")
    query_pos: int = Field(description="0-based start position on the oriented query sequence.")
    ref_bases: str = Field(description="Reference allele bases ('-' for pure insertions).")
    query_bases: str = Field(description="Query allele bases ('-' for pure deletions).")
    length_bp: int = Field(description="Event span length in bp/aa.")
    feature_hits: list[str] = Field(default_factory=list, description="Overlapping reference feature labels.")
    cds_impacts: list[CdsImpact] = Field(
        default_factory=list,
        description="Translated codon and reading-frame impacts on overlapping CDS features.",
    )


class DoublePeakAlert(BaseModel):
    """Heterozygous / mixed-colony ABIF secondary-peak alert surfaced during QC or alignment."""

    read_id: str = Field(description="Chromatogram read identifier.")
    read_pos: int = Field(description="0-based position in the read basecalls.")
    ref_pos: int | None = Field(default=None, description="Mapped 0-based position on reference, if aligned.")
    primary_base: str = Field(description="Dominant chromatogram channel base.")
    secondary_base: str = Field(description="Secondary chromatogram channel base.")
    iupac_call: str = Field(description="2-base IUPAC ambiguity call.")
    ratio: float = Field(description="Secondary-to-primary peak ratio (>= threshold).")
    phred: int = Field(description="Basecall Phred quality score.")


class PairwiseResult(BaseModel):
    """Detailed circular- and strand-aware pairwise alignment metrics."""

    query_id: str
    reference_id: str
    strand: Strand
    score: float
    identity_pct: float
    query_coverage_pct: float
    ref_coverage_pct: float
    aligned_columns: int
    matches: int
    mismatches: int
    gaps: int
    ref_start: int
    ref_end: int
    query_start: int
    query_end: int
    wraps_origin: bool = False
    cigar: str
    visual_alignment: str
    variants: list[VariantCall] = Field(default_factory=list)
    double_peak_alerts: list[DoublePeakAlert] = Field(default_factory=list)


class MsaSummary(BaseModel):
    """Progressive multi-sequence alignment matrix, conservation scores, and consensus."""

    sequence_ids: list[str]
    molecule: MoleculeType
    aligned_length: int
    aligned_sequences: list[str]
    gapped_consensus: str
    iupac_consensus: str
    conservation_scores: list[float]
    mean_conservation: float
    pairwise_identity_matrix: list[list[float]]
    consensus_record: SequenceRecord


class ReadAlignmentSummary(BaseModel):
    """Per-read alignment & QC summary inside `verify_plasmid`."""

    read_id: str
    source_format: str
    strand: Strand
    read_length: int
    trimmed_start: int
    trimmed_end: int
    trimmed_length: int
    ref_start: int
    ref_end: int
    wraps_origin: bool = False
    rotation_offset: int | None = None
    identity_pct: float
    coverage_pct: float
    snp_count: int
    indel_count: int
    double_peak_count: int
    status: Literal["PASS", "WARNING", "FAIL"]


class CoverageGap(BaseModel):
    """Uncovered plasmid reference interval (`coverage == 0`)."""

    start: int
    end: int
    length_bp: int
    overlapping_features: list[str] = Field(default_factory=list)


class InputModel(BaseModel):
    """Inputs accepted by `align` across `pairwise`, `msa`, and `verify_plasmid` modes."""

    model_config = ConfigDict(extra="forbid")

    mode: AlignMode = Field(
        description="Alignment mode: 'pairwise', 'msa', or 'verify_plasmid'.",
    )
    reference: SequenceRecord | None = Field(
        default=None,
        description="Reference construct SequenceRecord for `pairwise` or `verify_plasmid`.",
    )
    record: SequenceRecord | None = Field(
        default=None,
        description="Alias for `reference` (used when targeting active workbench construct).",
    )
    reference_path: Path | None = Field(
        default=None,
        description="Path to reference sequence file (.nkl, .gb, .fa, .dna, .embl).",
    )
    reference_sequence: str | None = Field(
        default=None,
        description="Raw reference sequence string when `reference` and `reference_path` are omitted.",
    )
    reference_topology: Topology | None = Field(
        default=None,
        description="Optional reference topology override ('circular' or 'linear').",
    )
    query: SequenceRecord | None = Field(
        default=None,
        description="Query SequenceRecord for `mode='pairwise'`.",
    )
    query_path: Path | None = Field(
        default=None,
        description="Path to query sequence or chromatogram file (.ab1, .abi, .scf, .fastq, .fa, .gb, .nkl).",
    )
    query_sequence: str | None = Field(
        default=None,
        description="Raw query sequence string for `mode='pairwise'`.",
    )
    sequences: list[Any] = Field(
        default_factory=list,
        description="Input sequences (2..50 SequenceRecords, paths, FASTA text, or raw strings) for `mode='msa'`.",
    )
    input_path: Path | None = Field(
        default=None,
        description="Multi-FASTA / multi-FASTQ / sequence file path for `mode='msa'` or `mode='verify_plasmid'`.",
    )
    input_paths: list[Path] = Field(
        default_factory=list,
        description="List of sequence/read file paths for `mode='msa'` or `mode='verify_plasmid'`.",
    )
    reads: list[Any] = Field(
        default_factory=list,
        description="Sanger (.ab1/.abi/.scf/.fastq/.fa) or Nanopore (.fastq/.fa) reads for `mode='verify_plasmid'`.",
    )
    verify_kind: VerifyKind = Field(
        default="auto",
        description="Verification strategy for `verify_plasmid`: 'auto', 'sanger', or 'nanopore'.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional path to save the MSA consensus `SequenceRecord` or verified record.",
    )
    actor: ActorType = Field(
        default="user",
        description="Actor label recorded when writing derived records.",
    )

    @model_validator(mode="before")
    @classmethod
    def _coerce_shortcuts(cls, data: Any) -> Any:
        if not isinstance(data, Mapping):
            return data
        copied = dict(data)
        if not copied:
            return copied

        if "mode" not in copied or copied["mode"] is None:
            if copied.get("reads"):
                copied["mode"] = "verify_plasmid"
            elif copied.get("sequences") or copied.get("input_paths"):
                copied["mode"] = "msa"
            elif any(
                copied.get(k) is not None
                for k in ("reference", "record", "reference_path", "reference_sequence", "query", "query_path", "query_sequence")
            ):
                copied["mode"] = "pairwise"

        for field_base in ("reference", "query"):
            val = copied.get(field_base)
            if isinstance(val, Path):
                copied.pop(field_base)
                copied.setdefault(f"{field_base}_path", val)
            elif isinstance(val, str):
                copied.pop(field_base)
                stripped = val.strip()
                looks_like_path = (
                    "/" in stripped
                    or "\\" in stripped
                    or stripped.lower().endswith(
                        (".nkl", ".nkl.gz", ".gb", ".gbk", ".fa", ".fasta", ".fna", ".faa", ".ab1", ".abi", ".scf", ".fastq", ".fq", ".dna", ".embl")
                    )
                )
                if looks_like_path and Path(stripped).exists():
                    copied.setdefault(f"{field_base}_path", Path(stripped))
                else:
                    copied.setdefault(f"{field_base}_sequence", stripped)
        return copied


class SettingsModel(BaseToolSettings):
    """Alignment scoring, quality trimming, ABIF peak calling, and QC thresholds."""

    alignment_mode: AlignmentStrategy = Field(
        default="semi_global",
        description="Pairwise gap boundary mode: 'semi_global', 'global', or 'local'.",
    )
    allow_reverse_complement: bool = Field(
        default=True,
        description="Evaluate both +1 and -1 query orientations on nucleic acid targets.",
    )
    circular_aware: bool = Field(
        default=True,
        description="Automatically unwrap circular references (`ref + ref`) and circularly permuted Nanopore contigs.",
    )
    trim_quality: bool = Field(
        default=True,
        description="Apply Mott Phred quality trimming bounds (`[trim_start, trim_end)`) to ABIF/SCF/FASTQ reads.",
    )
    trim_cutoff: float = Field(
        default=0.05,
        gt=0.0,
        lt=1.0,
        description="Mott quality-trim error probability cutoff (default 0.05 ~ Q13).",
    )
    secondary_peak_ratio: float = Field(
        default=0.25,
        gt=0.0,
        le=1.0,
        description="Minimum secondary/primary ABIF trace peak ratio inside trimmed bounds to call a mixed peak.",
    )
    match_score: float = Field(default=2.0, description="Nucleic acid match score.")
    mismatch_score: float = Field(default=-3.0, description="Nucleic acid mismatch penalty.")
    open_gap_score: float = Field(default=-5.0, description="Gap open penalty.")
    extend_gap_score: float = Field(default=-2.0, description="Gap extension penalty.")
    min_identity_pct: float = Field(
        default=98.0,
        ge=0.0,
        le=100.0,
        description="Minimum sequence identity (%) required for `verify_plasmid` PASS.",
    )
    min_coverage_pct: float = Field(
        default=99.0,
        ge=0.0,
        le=100.0,
        description="Minimum plasmid reference coverage (%) required for `verify_plasmid` PASS.",
    )
    genetic_code: int = Field(
        default=1,
        ge=1,
        le=33,
        description="NCBI translation table ID used for CDS codon impact analysis.",
    )
    consensus_gap_threshold: float = Field(
        default=0.5,
        ge=0.0,
        le=1.0,
        description="Minimum non-gap column occupancy fraction required to emit a consensus residue in `msa`.",
    )


class OutputModel(BaseModel):
    """Structured deterministic output returned by `align`."""

    mode: AlignMode
    pairwise: PairwiseResult | None = None
    msa: MsaSummary | None = None
    verdict: Literal["PASS", "FAIL"] | None = None
    verify_kind_used: Literal["sanger", "nanopore"] | None = None
    reference_id: str | None = None
    reference_length: int | None = None
    rotation_offset: int | None = None
    query_strand: Strand | None = None
    coverage_pct: float | None = None
    mean_depth: float | None = None
    identity_pct: float | None = None
    coverage_track: list[int] = Field(default_factory=list)
    mean_quality_track: list[float] = Field(default_factory=list)
    read_alignments: list[ReadAlignmentSummary] = Field(default_factory=list)
    variants: list[VariantCall] = Field(default_factory=list)
    double_peak_alerts: list[DoublePeakAlert] = Field(default_factory=list)
    uncovered_gaps: list[CoverageGap] = Field(default_factory=list)
    consensus_sequence: str | None = None
    record: SequenceRecord | None = None
    output_path: Path | None = None
    summary: str = ""
    warnings: list[str] = Field(default_factory=list)
