"""Pydantic v2 input, settings, and output schemas for the `annotate` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, Field, field_validator

from nuklain.model import MoleculeType, SequenceRecord, Strand, Topology
from nuklain.registry.spec import BaseToolSettings

MatchChannel = Literal["dna", "iupac", "protein", "dna+protein"]


class InputModel(BaseModel):
    """Inputs accepted by `annotate` for automated sequence feature discovery."""

    record: SequenceRecord | None = Field(
        default=None,
        description="In-memory DNA or RNA SequenceRecord to annotate.",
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
    molecule: MoleculeType | None = Field(
        default=None,
        description="Optional molecule type ('DNA' or 'RNA') when providing raw `sequence`.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional path to save the annotated SequenceRecord (.nkl, .gb, .dna, .gff3, etc.).",
    )
    custom_library_path: Path | None = Field(
        default=None,
        description="Optional path to a custom `.toml` or `.fasta`/`.faa` feature library.",
    )
    actor: Literal["user", "agent", "pipeline"] = Field(
        default="user",
        description="Actor label recorded on the appended `HistoryNode(tool='annotate')`.",
    )


class SettingsModel(BaseToolSettings):
    """Configuration settings controlling feature libraries, alignment thresholds, and overlap resolution."""

    feature_libraries: list[str] = Field(
        default_factory=lambda: ["plasmid_core"],
        description="Feature library names under `configs/features/` (or file paths) to search.",
    )
    min_identity: float = Field(
        default=0.9,
        gt=0.0,
        le=1.0,
        description="Minimum fractional sequence identity [0, 1] required for an annotation hit.",
    )
    min_coverage: float = Field(
        default=0.85,
        gt=0.0,
        le=1.0,
        description="Minimum fractional query feature coverage [0, 1] required for an annotation hit.",
    )
    resolve_overlaps: bool = Field(
        default=True,
        description="Greedily resolve overlapping hits by `(coverage * identity * length, start, id)`.",
    )
    search_protein: bool = Field(
        default=True,
        description="Also scan 6-frame translated amino acid sequences for coding parts and tags.",
    )
    kmer_size: int = Field(
        default=8,
        ge=3,
        le=31,
        description="Nucleotide k-mer seed length used for fast seed indexing.",
    )

    @field_validator("feature_libraries", mode="before")
    @classmethod
    def _coerce_feature_libraries(cls, value: Any) -> list[str]:
        if value is None:
            return ["plasmid_core"]
        if isinstance(value, str):
            return [part.strip() for part in value.split(",") if part.strip()]
        if isinstance(value, list):
            out: list[str] = []
            for item in value:
                for part in str(item).split(","):
                    stripped = part.strip()
                    if stripped:
                        out.append(stripped)
            return out
        raise ValueError("`feature_libraries` must be a list of library names or paths.")


class AnnotationHit(BaseModel):
    """Single matched biological feature interval discovered by `annotate`."""

    id: str = Field(description="Canonical feature template identifier from the library.")
    feature_id: str = Field(description="Assigned Feature.id on the resulting SequenceRecord.")
    label: str = Field(description="Human-readable feature label.")
    type: str = Field(description="INSDC / SnapGene feature type key (e.g., promoter, CDS, RBS).")
    start: int = Field(description="0-based inclusive start coordinate on the sequence.")
    end: int = Field(description="0-based exclusive end coordinate (`start > end` when origin-spanning).")
    strand: Strand = Field(description="Strand orientation (+1 forward, -1 reverse).")
    length_bp: int = Field(description="Matched span length in base pairs.")
    wraps_origin: bool = Field(
        default=False,
        description="True when the hit wraps across coordinate 0 on a circular sequence.",
    )
    identity: float = Field(description="Fractional alignment identity in [0.0, 1.0].")
    coverage: float = Field(description="Fractional library feature coverage in [0.0, 1.0].")
    score: float = Field(description="Deterministic ranking score (`coverage * identity * length_bp`).")
    mismatches: int = Field(default=0, description="Number of substitutions in alignment.")
    gaps: int = Field(default=0, description="Number of indel gap columns in alignment.")
    matched_via: MatchChannel = Field(
        description="Discovery channel: 'dna', 'iupac', 'protein', or 'dna+protein'."
    )
    color: str | None = Field(default=None, description="Optional hex color string.")
    is_coding: bool = Field(default=False, description="True for coding features or peptide motifs.")


class OutputModel(BaseModel):
    """Annotated SequenceRecord and structured discovery summary returned by `annotate`."""

    record_id: str = Field(description="Identifier of the annotated SequenceRecord.")
    topology: Topology = Field(description="Resolved construct topology ('circular' or 'linear').")
    molecule: MoleculeType = Field(description="Construct nucleic acid molecule type ('DNA' or 'RNA').")
    sequence_length_nt: int = Field(description="Input sequence length in base pairs.")
    libraries_loaded: list[str] = Field(
        default_factory=list,
        description="Ordered list of resolved library names/paths loaded for matching.",
    )
    hits_found: int = Field(description="Total annotation hits reported after optional overlap resolution.")
    features_added: int = Field(description="Count of new Feature entries appended to the record.")
    hits: list[AnnotationHit] = Field(
        default_factory=list,
        description="Deterministic coordinate-sorted list of discovered AnnotationHit objects.",
    )
    record: SequenceRecord = Field(
        description="Updated SequenceRecord containing attached Feature entries and HistoryNode(tool='annotate')."
    )
    output_path: Path | None = Field(default=None, description="Written output sequence file path, if requested.")
    warnings: list[str] = Field(default_factory=list, description="Deterministic annotation warnings.")
