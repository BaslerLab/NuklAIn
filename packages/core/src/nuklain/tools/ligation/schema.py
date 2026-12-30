"""Pydantic input, settings, and output schemas for the `ligation` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, Field, field_validator, model_validator

from nuklain.model import Feature, SequenceRecord, Strand, Topology
from nuklain.registry.spec import BaseToolSettings
from nuklain.tools.digest.schema import OverhangType, TerminalEnd

ActorType = Literal["user", "agent", "pipeline"]


class LigationFragmentSpec(BaseModel):
    """Input DNA fragment accepted by `ligation` (SequenceRecord, file path, or raw + ends)."""

    id: str | None = Field(default=None, description="Optional fragment identifier.")
    name: str | None = Field(default=None, description="Optional fragment display name.")
    record: SequenceRecord | None = Field(
        default=None,
        description="In-memory SequenceRecord (may carry terminal overhang features).",
    )
    input_path: Path | None = Field(
        default=None,
        description="Path to an input sequence file (.nkl, .dna, .gb, .embl, .fa, .gff3, .oc.json).",
    )
    sequence: str | None = Field(
        default=None,
        description="Raw 5'->3' top-strand DNA sequence when `record` and `input_path` are omitted.",
    )
    left_end: TerminalEnd | None = Field(
        default=None,
        description="Explicit left terminal overhang specification (overrides record metadata).",
    )
    right_end: TerminalEnd | None = Field(
        default=None,
        description="Explicit right terminal overhang specification (overrides record metadata).",
    )
    features: list[Feature] = Field(
        default_factory=list,
        description="Optional features for raw `sequence` fragment inputs.",
    )
    phosphorylated: bool | None = Field(
        default=None,
        description="Optional convenience override setting `phosphorylated` on both ends if ends omit it.",
    )

    @model_validator(mode="before")
    @classmethod
    def _coerce_record_or_digest_fragment(cls, value: Any) -> Any:
        if isinstance(value, SequenceRecord):
            return {"id": value.id, "name": value.name, "record": value}
        if isinstance(value, Mapping):
            # Support passing a raw `SequenceRecord` dict directly inside `fragments`.
            if "current" in value and "id" in value and "record" not in value:
                rec = SequenceRecord.model_validate(value)
                return {"id": rec.id, "name": rec.name, "record": rec}
            # Support passing a `DigestFragment` dict or `LigationFragmentSpec(record=..., phosphorylated=...)`.
            if "record" in value and isinstance(value["record"], (SequenceRecord, Mapping)):
                copied = dict(value)
                coerced: dict[str, Any] = {
                    "id": copied.get("id"),
                    "name": copied.get("name"),
                    "record": copied["record"],
                    "left_end": copied.get("left_end"),
                    "right_end": copied.get("right_end"),
                    "phosphorylated": copied.get("phosphorylated"),
                }
                if "features" in copied:
                    coerced["features"] = copied["features"]
                return coerced
        return value


class FragmentPlacement(BaseModel):
    """Placed fragment order, orientation, and coordinate span in the ligated construct."""

    fragment_index: int = Field(description="0-based position in the assembled construct.")
    source_index: int = Field(description="0-based index of this fragment in the input list.")
    id: str = Field(description="Source fragment identifier.")
    orientation: Strand = Field(description="Assembled strand orientation (+1 forward, -1 flipped).")
    start: int = Field(description="0-based inclusive start coordinate in the ligated construct.")
    end: int = Field(description="0-based exclusive end coordinate in the ligated construct.")
    length: int = Field(description="Placed top-strand fragment length in bp.")


class JunctionInfo(BaseModel):
    """Verified phosphodiester ligation junction between two fragment termini."""

    junction_index: int = Field(description="0-based junction index in the assembled construct.")
    left_fragment_id: str = Field(description="Upstream fragment identifier.")
    left_orientation: Strand = Field(description="Upstream fragment orientation (+1 or -1).")
    right_fragment_id: str = Field(description="Downstream fragment identifier.")
    right_orientation: Strand = Field(description="Downstream fragment orientation (+1 or -1).")
    position: int = Field(description="0-based ligation junction coordinate in the assembled construct.")
    overhang_type: OverhangType = Field(description="Overhang polarity annealed at this junction.")
    overhang_seq: str = Field(default="", description="Annealed 5'->3' overhang sequence (empty if blunt).")
    nicked: bool = Field(
        default=False,
        description="True when only one of the two joined termini carried a 5'-phosphate.",
    )
    klenow_treated: bool = Field(
        default=False,
        description="True when Klenow fill-in/chew-back was applied prior to joining.",
    )


class InputModel(BaseModel):
    """Inputs accepted by `ligation` for sticky-end, blunt, or Klenow DNA assembly."""

    fragments: list[LigationFragmentSpec] = Field(
        default_factory=list,
        description="Explicit fragment specifications (or DigestFragment / SequenceRecord objects).",
    )
    records: list[SequenceRecord] = Field(
        default_factory=list,
        description="Digested or end-annotated SequenceRecord objects to ligate.",
    )
    input_paths: list[Path] = Field(
        default_factory=list,
        description="Paths to input sequence files (.nkl, .dna, .gb, .embl, .fa, .gff3, .oc.json).",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional path to save the ligated product SequenceRecord.",
    )
    product_id: str | None = Field(
        default=None,
        description="Optional identifier override for the ligated product SequenceRecord.",
    )
    product_name: str | None = Field(
        default=None,
        description="Optional human-readable name override for the ligated product.",
    )
    actor: ActorType = Field(
        default="user",
        description="Actor label recorded on the multi-parent `HistoryNode(tool='ligation', ...)`.",
    )

    @field_validator("input_paths", mode="before")
    @classmethod
    def _coerce_input_paths(cls, value: Any) -> list[Any]:
        if value is None:
            return []
        if isinstance(value, str):
            return [p.strip() for p in value.split(",") if p.strip()]
        if isinstance(value, list):
            out: list[Any] = []
            for item in value:
                if isinstance(item, str) and "," in item:
                    out.extend(p.strip() for p in item.split(",") if p.strip())
                else:
                    out.append(item)
            return out
        raise ValueError("`input_paths` must be a list of file paths or comma-separated string.")


class SettingsModel(BaseToolSettings):
    """Ligation compatibility rules, Klenow treatment, topology, and orientation settings."""

    allow_blunt: bool = Field(
        default=True,
        description="Allow blunt-end DNA ligation.",
    )
    require_5_phosphate: bool = Field(
        default=True,
        description="Require at least one 5'-phosphate across every ligated junction.",
    )
    allow_nicked_ligation: bool = Field(
        default=True,
        description="Allow junctions where one strand lacks a 5'-phosphate (producing a nick warning).",
    )
    allow_klenow_fill: bool = Field(
        default=False,
        description="Fill in 5' overhangs and chew back 3' overhangs to blunt ends prior to ligation.",
    )
    circular_only: bool = Field(
        default=False,
        description="Require closed circular ring assembly instead of falling back to linear concatenation.",
    )
    allow_flip: bool = Field(
        default=True,
        description="Consider deterministic 180-degree fragment orientation flips when matching overhangs.",
    )
    inherit_features: bool = Field(
        default=True,
        description="Preserve, coordinate-remap, and merge split features across ligated junctions.",
    )


class OutputModel(BaseModel):
    """Assembled DNA product, junction audit trail, and multi-parent DAG record."""

    record: SequenceRecord = Field(description="Ligated product SequenceRecord with multi-parent DAG.")
    topology: Topology = Field(description="Resulting construct topology ('circular' or 'linear').")
    length: int = Field(description="Total length of the ligated construct in bp.")
    fragment_count: int = Field(description="Number of ligated DNA fragments.")
    placements: list[FragmentPlacement] = Field(
        default_factory=list,
        description="Ordered placement coordinates and orientations of each source fragment.",
    )
    junctions: list[JunctionInfo] = Field(
        default_factory=list,
        description="Audited phosphodiester ligation junctions.",
    )
    left_end: TerminalEnd | None = Field(
        default=None,
        description="Exposed left terminal overhang when the ligated product is linear.",
    )
    right_end: TerminalEnd | None = Field(
        default=None,
        description="Exposed right terminal overhang when the ligated product is linear.",
    )
    assembly_count: int = Field(
        description="Number of distinct valid assembly paths/cycles found under active rules.",
    )
    output_path: Path | None = Field(default=None, description="Saved output path, if requested.")
    warnings: list[str] = Field(default_factory=list, description="Deterministic ligation QC warnings.")
