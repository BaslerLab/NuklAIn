"""Pydantic input, settings, and output schemas for the `convert` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path

from pydantic import BaseModel, Field

from nuklain.model import SequenceRecord
from nuklain.registry.spec import BaseToolSettings


class InputModel(BaseModel):
    """Inputs accepted by `convert` across single-file, batch, and in-memory modes."""

    input_path: Path | None = Field(default=None, description="Path to an input sequence file.")
    input_paths: list[Path] = Field(
        default_factory=list,
        description="Optional list of input sequence files for batch or multi-record export.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Target output file path, or output directory when converting batch files individually.",
    )
    from_format: str | None = Field(
        default=None,
        description="Optional explicit source format override (inferred from file extension if omitted).",
    )
    record: SequenceRecord | None = Field(
        default=None,
        description="Optional in-memory SequenceRecord to serialize instead of reading a file.",
    )
    to_format: str | None = Field(
        default=None,
        description="Target sequence format (fasta, snapgene, genbank, nkl, nkl.gz, embl, gff3, opencloning, tsv, csv).",
    )
    include_history: bool | None = Field(
        default=None,
        description="Override whether to preserve cloning history tree/notes (supported in SnapGene .dna, .nkl, GenBank, EMBL, OpenCloning).",
    )


class SettingsModel(BaseToolSettings):
    """Deterministic serialization settings for `convert`."""

    to_format: str = Field(
        default="nkl",
        description="Target sequence format (nkl, nkl.gz, snapgene, genbank, embl, fasta, gff3, opencloning, tsv, csv).",
    )
    embed_ancestors: bool = Field(
        default=True,
        description="Embed full ancestor sequences in .nkl and OpenCloning exports.",
    )
    include_history: bool = Field(
        default=True,
        description="Preserve cloning history DAG/tree or structured comment summary on export.",
    )
    line_width: int = Field(
        default=80,
        ge=0,
        description="Line wrap width in characters for FASTA/GFF3 sequence lines (0 = unwrapped).",
    )
    gzip: bool = Field(
        default=False,
        description="Gzip-compress native .nkl output (.nkl.gz).",
    )


class OutputModel(BaseModel):
    """Result payload emitted by `convert`."""

    from_format: str = Field(description="Detected or overridden source format.")
    to_format: str = Field(description="Canonical target format.")
    record_count: int = Field(description="Total number of SequenceRecord items converted.")
    output_path: Path | None = Field(default=None, description="Primary written file path, if any.")
    output_paths: list[Path] = Field(default_factory=list, description="All written file paths.")
    summary: str = Field(default="", description="Human-readable export summary and saved path.")
    records: list[SequenceRecord] = Field(
        default_factory=list,
        description="Converted SequenceRecord objects.",
    )
    content: str | None = Field(
        default=None,
        description="Serialized text payload when converting to a text format without writing to disk.",
    )
