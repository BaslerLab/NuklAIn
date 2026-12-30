"""Pydantic v2 input, settings, and output schemas for the `seq_inspect` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field

from nuklain.model import MoleculeType, SequenceRecord, Strand, Topology
from nuklain.registry.spec import BaseToolSettings

SeqInspectAction = Literal[
    "overview",
    "query_features",
    "inspect_window",
    "inspect_selection",
    "verify_construct",
    "audit_construct",
    "diff_history",
    "export_protocol",
]


class InputModel(BaseModel):
    """Inputs accepted by `seq_inspect` across all 8 read-only inspection and QC actions."""

    model_config = ConfigDict(extra="forbid")

    record: SequenceRecord | None = Field(
        default=None,
        description="In-memory SequenceRecord to inspect (optional when `input_path` or `sequence` is provided).",
    )
    input_path: Path | None = Field(
        default=None,
        description="Path to an input sequence file (.nkl, .gb, .gbk, .dna, .fa, .fasta, .embl, .gff3).",
    )
    sequence: str | None = Field(
        default=None,
        description="Optional short sequence string when `record` and `input_path` are omitted.",
    )
    topology: Topology | None = Field(
        default=None,
        description="Optional topology override ('circular' or 'linear').",
    )
    molecule: MoleculeType | None = Field(
        default=None,
        description="Optional molecule type when providing raw `sequence`.",
    )
    action: SeqInspectAction = Field(
        default="overview",
        description=(
            "Action: 'overview', 'query_features', 'inspect_window', 'inspect_selection', "
            "'verify_construct', 'audit_construct', 'diff_history', or 'export_protocol'."
        ),
    )
    query: str | None = Field(
        default=None,
        description="Case-insensitive substring filter for `query_features` (id, label, type, qualifiers).",
    )
    feature_type: str | None = Field(
        default=None,
        description="Feature type filter for `query_features` (e.g., CDS, promoter, misc_feature).",
    )
    strand: Strand | None = Field(
        default=None,
        description="Strand filter (+1 or -1) for `query_features`.",
    )
    min_len: int | None = Field(
        default=None,
        ge=0,
        description="Minimum feature length in bp for `query_features`.",
    )
    max_len: int | None = Field(
        default=None,
        ge=0,
        description="Maximum feature length in bp for `query_features`.",
    )
    region_start: int | None = Field(
        default=None,
        ge=0,
        description="0-based inclusive overlap region start for `query_features`.",
    )
    region_end: int | None = Field(
        default=None,
        ge=0,
        description="0-based exclusive overlap region end for `query_features`.",
    )
    offset: int = Field(
        default=0,
        ge=0,
        description="Pagination offset for `query_features`.",
    )
    limit: int = Field(
        default=25,
        ge=1,
        le=200,
        description="Maximum number of features returned by `query_features` (default 25).",
    )
    start: int | None = Field(
        default=None,
        ge=0,
        description="0-based inclusive slice start for `inspect_window`.",
    )
    end: int | None = Field(
        default=None,
        ge=0,
        description="0-based exclusive slice end for `inspect_window` (width <= max_window_bp, default 2,500 bp).",
    )
    target_op_id: str | None = Field(
        default=None,
        description="Target history operation ID (or '__root__') for `diff_history`.",
    )
    from_op_id: str | None = Field(
        default=None,
        description="Optional comparison head operation ID for `diff_history` (defaults to active `head_op`).",
    )
    protocol_format: Literal["markdown", "html", "json"] = Field(
        default="markdown",
        description="Output format for `export_protocol`: 'markdown', 'html', or 'json'.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional workspace file path to save the exported cloning protocol (defaults to `protocols/<id>_protocol.<ext>` on Fred/MCP/UI).",
    )
    forbidden_enzymes: list[str] = Field(
        default_factory=list,
        description="Optional list of forbidden enzyme names for `verify_construct`.",
    )
    genetic_code: int | None = Field(
        default=None,
        ge=1,
        le=33,
        description="Optional NCBI genetic code override for `audit_construct` (defaults to settings.genetic_code).",
    )
    min_repeat_bp: int = Field(
        default=18,
        ge=8,
        le=200,
        description="Minimum direct/inverted repeat length in bp for `audit_construct`.",
    )
    max_homopolymer_bp: int = Field(
        default=6,
        ge=3,
        le=50,
        description="Minimum homopolymer run length in bp flagged by `audit_construct`.",
    )
    gc_window_bp: int = Field(
        default=50,
        ge=10,
        le=500,
        description="Sliding window width in bp for extreme GC checks in `audit_construct`.",
    )
    check_type_iis: list[str] = Field(
        default_factory=lambda: ["BsaI", "BsmBI", "BbsI", "SapI"],
        description="Type IIS enzymes checked for domestication in `audit_construct`.",
    )


class SettingsModel(BaseToolSettings):
    """Configuration settings controlling window bounds, genetic code, and enzyme catalog."""

    max_window_bp: int = Field(
        default=2500,
        ge=1,
        le=50_000,
        description="Hard upper bound in bp for `inspect_window` slice width (default 2,500; max 50,000).",
    )
    genetic_code: int = Field(
        default=11,
        ge=1,
        le=33,
        description="Official NCBI genetic code table ID used for CDS translation and QC.",
    )
    enzyme_catalog: str = Field(
        default="configs/enzymes/rebase_commercial.toml",
        description="REBASE restriction enzyme catalog path or name.",
    )
    default_forbidden_enzymes: list[str] = Field(
        default_factory=lambda: ["BsaI", "BsmBI", "BbsI", "Esp3I"],
        description="Default forbidden internal restriction enzymes checked by `verify_construct`.",
    )
    max_cut_sites_overview: int = Field(
        default=25,
        ge=1,
        le=200,
        description="Maximum unique cutters summarized in `overview`.",
    )


class OutputModel(BaseModel):
    """Structured compact inspection response returned by `seq_inspect`."""

    action: SeqInspectAction
    record_id: str
    record_name: str | None = None
    molecule: MoleculeType
    topology: Topology
    length: int
    sha256: str
    head_op: str | None = None
    summary: str
    overview: dict[str, Any] | None = None
    features: list[dict[str, Any]] = Field(default_factory=list)
    total_count: int = 0
    offset: int = 0
    limit: int = 25
    truncated: bool = False
    window: dict[str, Any] | None = None
    selection: dict[str, Any] | None = None
    verification: dict[str, Any] | None = None
    qc_report: dict[str, Any] | None = None
    diff: dict[str, Any] | None = None
    protocol: str | None = None
    protocol_format: str | None = None
    output_path: Path | None = None
    warnings: list[str] = Field(default_factory=list)
