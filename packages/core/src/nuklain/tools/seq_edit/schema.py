"""Pydantic input, settings, and output schemas for the `seq_edit` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, Field

from nuklain.model import SequenceRecord, Strand, Topology
from nuklain.registry.spec import BaseToolSettings

SeqEditOperation = Literal[
    "slice",
    "insert",
    "delete",
    "replace",
    "revcomp",
    "set_origin",
    "set_topology",
    "annotate",
    "add_primer",
    "remove_primer",
    "history_restore",
    "history_diff",
    "silent_site",
]


class InputModel(BaseModel):
    """Inputs accepted by `seq_edit` across all 10 sequence, topology, and history operations."""

    record: SequenceRecord | None = Field(
        default=None,
        description="In-memory SequenceRecord to edit (optional when `input_path` is provided).",
    )
    input_path: Path | None = Field(
        default=None,
        description="Path to an input sequence file (.nkl, .dna, .gb, .embl, .fa, .gff3, .oc.json).",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional path to save the resulting SequenceRecord.",
    )
    operation: SeqEditOperation = Field(
        description="Operation to perform: slice, insert, delete, replace, revcomp, set_origin, set_topology, annotate, history_restore, history_diff.",
    )
    start: int | None = Field(
        default=None,
        description="0-based inclusive start coordinate for slice, delete, replace, sub-interval revcomp, or annotate.",
    )
    end: int | None = Field(
        default=None,
        description="0-based exclusive end coordinate for slice, delete, replace, sub-interval revcomp, or annotate.",
    )
    position: int | None = Field(
        default=None,
        description="0-based insertion index for `insert`, or new 0-based origin offset for `set_origin`.",
    )
    sequence: str | None = Field(
        default=None,
        description="Sequence string payload for `insert` or `replace`.",
    )
    strand: Strand = Field(
        default=1,
        description="Strand orientation (+1 or -1) for `slice` or `annotate`.",
    )
    topology: Topology | None = Field(
        default=None,
        description="Target topology ('circular' or 'linear') for `set_topology`.",
    )
    result_topology: Topology | None = Field(
        default=None,
        description="Optional output topology override for `slice` (defaults to 'linear' for sub-slices) or `set_topology`.",
    )
    feature_id: str | None = Field(
        default=None,
        description="Feature identifier for `annotate` (auto-generated if omitted on add).",
    )
    feature_type: str = Field(
        default="misc_feature",
        description="Feature type key for `annotate` (e.g., CDS, promoter, primer_bind).",
    )
    feature_label: str = Field(
        default="",
        description="Human-readable label for `annotate`.",
    )
    feature_color: str | None = Field(
        default=None,
        description="Optional hex color string (e.g., '#2ecc71') for `annotate`.",
    )
    feature_qualifiers: dict[str, Any] = Field(
        default_factory=dict,
        description="Optional qualifier key-value metadata for `annotate`.",
    )
    annotate_action: Literal["add", "update", "remove"] = Field(
        default="add",
        description="Annotation sub-action when `operation='annotate'`.",
    )
    from_op_id: str | None = Field(
        default=None,
        description="Optional baseline operation ID for `history_diff`.",
    )
    target_op_id: str | None = Field(
        default=None,
        description="Target history operation ID for `history_restore` or `history_diff`.",
    )
    enzyme: str | None = Field(
        default=None,
        description="Restriction enzyme name (e.g. `BsaI`, `EcoRI`) or inline `Name:SITE` for `operation='silent_site'`.",
    )
    site_action: Literal["domesticate", "remove", "introduce", "watermark"] = Field(
        default="domesticate",
        description="Silent mutagenesis goal: eliminate (`domesticate`/`remove`) or create (`introduce`/`watermark`) sites in-frame.",
    )
    cds_feature_id: str | None = Field(
        default=None,
        description="Optional CDS feature `id` or `label` restricting `silent_site` edits.",
    )
    genetic_code: int = Field(
        default=1,
        ge=1,
        description="NCBI genetic code ID used to enforce 0-AA synonymous mutagenesis in `silent_site`.",
    )
    codon_usage_organism: str = Field(
        default="ecoli",
        description="Codon usage organism table (`ecoli` or `standard`) used to rank synonymous codons.",
    )
    target_position: int | None = Field(
        default=None,
        ge=0,
        description="Optional 0-based preferred coordinate when choosing where to place a silent watermark site.",
    )
    max_substitutions: int = Field(
        default=2,
        ge=1,
        le=4,
        description="Maximum single-base synonymous substitutions allowed per site during `silent_site`.",
    )
    actor: Literal["user", "agent", "pipeline"] = Field(
        default="user",
        description="Actor recorded on the newly appended HistoryNode.",
    )
    product_id: str | None = Field(
        default=None,
        description="Optional distinct ID for extracted `slice` or stateless `revcomp` output records.",
    )
    allow_mass_deletion: bool = Field(
        default=False,
        description="Must be True to permit deleting >80% of a >=500 bp construct in one edit.",
    )
    primer_id: str | None = Field(
        default=None,
        description="Optional primer identifier for `operation='add_primer'` or `'remove_primer'`.",
    )
    primer_name: str | None = Field(
        default=None,
        description="Human-readable primer name for `operation='add_primer'` or `'remove_primer'`.",
    )
    primer_sequence: str | None = Field(
        default=None,
        description="5'->3' DNA sequence for `operation='add_primer'` (coordinates auto-detected from 3' end if omitted).",
    )


class SettingsModel(BaseToolSettings):
    """Configuration settings controlling feature preservation and history behavior."""

    preserve_features: bool = Field(
        default=True,
        description="Preserve and coordinate-remap features and primers across edits.",
    )
    shift_reading_frames: bool = Field(
        default=True,
        description="Emit deterministic warnings when an indel inside a CDS is not a multiple of 3 bp.",
    )
    target_op_id: str | None = Field(
        default=None,
        description="Default target history operation ID used by `history_restore` or `history_diff`.",
    )
    branch_on_restore: bool = Field(
        default=True,
        description="Append a new branching HistoryNode when restoring instead of rewinding head_op.",
    )


class OutputModel(BaseModel):
    """Result returned by `seq_edit`."""

    record: SequenceRecord = Field(description="Updated (or inspected) SequenceRecord.")
    operation: str = Field(description="Executed seq_edit operation name.")
    head_op: str | None = Field(default=None, description="Resulting head_op in the provenance DAG.")
    output_path: Path | None = Field(default=None, description="Written output path, if saved.")
    warnings: list[str] = Field(default_factory=list, description="Deterministic biological/QC warnings.")
    diff: dict[str, Any] | None = Field(
        default=None,
        description="Structured StateDiff payload when `operation='history_diff'`.",
    )
    silent_edits: list[dict[str, Any]] = Field(
        default_factory=list,
        description="Synonymous codon substitutions performed by `operation='silent_site'`.",
    )
