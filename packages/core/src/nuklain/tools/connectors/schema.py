"""Pydantic v2 input, settings, and output schemas for the `connectors` (`fetch`) tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, Field

from nuklain.model import SequenceRecord, Structure3DRef
from nuklain.registry.spec import BaseToolSettings

ConnectorAction = Literal["fetch", "blast", "search"]
ConnectorProvider = Literal[
    "ncbi",
    "uniprot",
    "rcsb_pdb",
    "alphafold_db",
    "ncbi_blast",
    "vector_library",
    "addgene",
    "ensembl",
    "local_blast",
]
BlastProgram = Literal["blastn", "blastp", "blastx", "tblastn", "tblastx"]
EnsemblSeqType = Literal["genomic", "cdna", "cds", "protein"]


class InputModel(BaseModel):
    """Inputs accepted by `connectors` (`nkl fetch`) for database searches, fetches, and BLAST queries."""

    action: ConnectorAction = Field(
        default="fetch",
        description=(
            "Operation mode: 'fetch' a record, 'search' a repository/library "
            "('vector_library', 'ncbi', or 'ensembl'; 'addgene' supports 'fetch' by plasmid ID only, not 'search'), "
            "or run 'blast'."
        ),
    )
    provider: ConnectorProvider = Field(
        default="ncbi",
        description=(
            "Target database, bundled vector library, or BLAST search provider. "
            "Note: 'addgene' supports action='fetch' by plasmid ID only (not 'search'; use 'vector_library', 'ncbi', or 'ensembl' for 'search')."
        ),
    )
    accession: str | None = Field(
        default=None,
        description="Database accession identifier, Addgene plasmid ID, Ensembl ID/symbol, or bundled vector name.",
    )
    query: str | None = Field(
        default=None,
        description="Keyword, organism/gene symbol, or vector search query for `action='search'`.",
    )
    species: str = Field(
        default="homo_sapiens",
        description="Species/organism identifier used by `ensembl` lookups (e.g., 'homo_sapiens', 'escherichia_coli').",
    )
    seq_start: int | None = Field(
        default=None,
        ge=1,
        description="1-based start coordinate for targeted NCBI chromosomal locus `efetch` extraction.",
    )
    seq_stop: int | None = Field(
        default=None,
        ge=1,
        description="1-based stop coordinate for targeted NCBI chromosomal locus `efetch` extraction.",
    )
    flank_bp: int = Field(
        default=0,
        ge=0,
        le=100_000,
        description="Symmetric upstream/downstream flanking bp added around `[seq_start, seq_stop]`.",
    )
    strand: Literal[1, 2] | None = Field(
        default=None,
        description="Optional NCBI strand selector for locus fetch (`1` = plus, `2` = minus).",
    )
    ensembl_seq_type: EnsemblSeqType = Field(
        default="cdna",
        description="Sequence flavor fetched from Ensembl `/sequence/id`: 'genomic', 'cdna', 'cds', or 'protein'.",
    )
    resistance: str | None = Field(
        default=None,
        description="Optional antibiotic/auxotrophic marker filter for `vector_library` search.",
    )
    ori: str | None = Field(
        default=None,
        description="Optional origin of replication filter for `vector_library` search.",
    )
    promoter: str | None = Field(
        default=None,
        description="Optional promoter filter for `vector_library` search.",
    )
    host: str | None = Field(
        default=None,
        description="Optional host organism filter for `vector_library` search.",
    )
    tags: str | None = Field(
        default=None,
        description="Optional fusion/epitope/reporter tag filter for `vector_library` search.",
    )
    sequence: str | None = Field(
        default=None,
        description="Inline query sequence string for `action='blast'`.",
    )
    input_path: Path | None = Field(
        default=None,
        description="Path to query sequence file for `action='blast'` when `sequence` is omitted.",
    )
    subject_paths: list[Path] = Field(
        default_factory=list,
        description="Target FASTA/GenBank/NKL file paths for `provider='local_blast'` (scans workspace if omitted).",
    )
    subject_records: list[SequenceRecord] = Field(
        default_factory=list,
        description="Optional in-memory subject `SequenceRecord` targets for `provider='local_blast'`.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional path to save the fetched SequenceRecord (.nkl, .gb, .fasta, etc.).",
    )
    offline_fixture: Path | None = Field(
        default=None,
        description="Local FASTA, GenBank, JSON, or mmCIF fixture file for 100% offline replay.",
    )
    database: str = Field(
        default="nt",
        description="Target sequence database (e.g., 'nt'/'nuccore' or 'nr'/'protein').",
    )


class SettingsModel(BaseToolSettings):
    """Configuration settings controlling BLAST program, HTTP timeouts, and SHA-256 disk caching."""

    blast_program: BlastProgram = Field(
        default="blastn",
        description="BLAST search program ('blastn', 'blastp', 'blastx', 'tblastn', 'tblastx').",
    )
    cache_ttl_hours: float = Field(
        default=24.0,
        ge=0.0,
        description="Maximum cache entry lifetime in hours before forcing refresh.",
    )
    timeout_s: float = Field(
        default=30.0,
        gt=0.0,
        description="HTTP request timeout in seconds for remote provider endpoints.",
    )
    max_hits: int = Field(
        default=10,
        ge=1,
        le=500,
        description="Maximum number of ranked BLAST or search hits returned.",
    )
    use_cache: bool = Field(
        default=True,
        description="Read from and write to `.nuklain/cache/connectors/` SHA-256 disk cache.",
    )


class BlastHit(BaseModel):
    """Normalized alignment hit extracted from NCBI QBlast or offline `local_blast`."""

    rank: int = Field(description="1-based deterministic hit rank.")
    accession: str = Field(description="Subject sequence accession identifier.")
    title: str = Field(description="Subject description / hit definition line.")
    identity_pct: float = Field(description="Percent sequence identity across aligned columns.")
    alignment_length: int = Field(description="Aligned column count.")
    mismatches: int = Field(default=0, description="Mismatch count in top HSP.")
    gaps: int = Field(default=0, description="Gap open or gap column count in top HSP.")
    query_start: int = Field(description="1-based alignment start coordinate on query.")
    query_end: int = Field(description="1-based alignment end coordinate on query.")
    subject_start: int = Field(description="1-based alignment start coordinate on subject.")
    subject_end: int = Field(description="1-based alignment end coordinate on subject.")
    evalue: float = Field(description="Expectation value (E-value) of the HSP.")
    bit_score: float = Field(description="Normalized bit score of the HSP.")
    query_cover_pct: float | None = Field(
        default=None,
        description="Optional percentage of query sequence covered by this hit.",
    )


class SearchHit(BaseModel):
    """Normalized search result returned by `vector_library`, `ncbi`, or `ensembl` `action='search'`."""

    rank: int = Field(description="1-based deterministic search rank.")
    accession: str = Field(description="Resolved accession or vector ID.")
    title: str = Field(description="Entry title or vector description.")
    organism: str | None = Field(default=None, description="Organism or expression host.")
    length_bp: int | None = Field(default=None, description="Sequence or plasmid length in bp.")
    database: str | None = Field(default=None, description="Source database or vector category.")
    metadata: dict[str, Any] = Field(
        default_factory=dict,
        description="Provider-specific metadata (resistance, ori, promoters, tags, coordinates, etc.).",
    )


class OutputModel(BaseModel):
    """Deterministic normalized payload returned by `connectors` (`nkl fetch`)."""

    action: ConnectorAction = Field(description="Executed operation ('fetch', 'search', or 'blast').")
    provider: ConnectorProvider = Field(description="Effective provider used for the operation.")
    accession: str | None = Field(default=None, description="Resolved accession if applicable.")
    database: str = Field(description="Resolved database name used for query or fetch.")
    cache_key: str = Field(description="Deterministic SHA-256 cache identifier (`sha256:<hex>`).")
    cache_path: Path = Field(description="Workspace disk cache JSON path under `.nuklain/cache/connectors/`.")
    record: SequenceRecord | None = Field(
        default=None,
        description="Normalized SequenceRecord populated for sequence/structure fetches.",
    )
    structures_3d: list[Structure3DRef] = Field(
        default_factory=list,
        description="Normalized 3D structure chain references linked to this entry.",
    )
    hits: list[BlastHit] = Field(
        default_factory=list,
        description="Normalized BLAST hits for `action='blast'`.",
    )
    search_results: list[SearchHit] = Field(
        default_factory=list,
        description="Normalized search entries returned for `action='search'`.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Path where `record` was written when `output_path` is provided.",
    )
    metadata: dict[str, Any] = Field(
        default_factory=dict,
        description="Provider-specific structured metadata (title, organism, resolution, pLDDT, etc.).",
    )
    warnings: list[str] = Field(default_factory=list, description="Non-fatal parsing or fallback notices.")
