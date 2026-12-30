"""Pydantic input, settings, and output schemas for the `translate` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, Field, field_validator

from nuklain.model import MoleculeType, SequenceRecord, Strand, Topology
from nuklain.registry.spec import BaseToolSettings
from nuklain.tools.translate.codon_tables import get_genetic_code, normalize_start_codons

TranslateMode = Literal["frame", "cds", "orf"]
ValidFrame = Literal[1, 2, 3, -1, -2, -3]
_ALLOWED_FRAME_SET = frozenset({1, 2, 3, -1, -2, -3})


def resolve_frames(frames: int | list[int]) -> list[ValidFrame]:
    """Expand `frames` (`1`, `3`, `6`, or explicit frame list) into an ordered frame list."""
    if isinstance(frames, bool):
        raise ValueError("`frames` cannot be a boolean; provide 1, 3, 6, or a list of frames.")
    if isinstance(frames, int):
        if frames == 1:
            return [1]
        if frames == 3:
            return [1, 2, 3]
        if frames == 6:
            return [1, 2, 3, -1, -2, -3]
        if frames in (-1, -2, -3):
            return [frames]  # type: ignore[list-item]
        raise ValueError(
            f"Unsupported integer `frames` value: {frames}. "
            "Use 1, 3, 6, or an explicit list from [1, 2, 3, -1, -2, -3]."
        )
    if not frames:
        raise ValueError("`frames` list must not be empty.")
    resolved: list[ValidFrame] = []
    seen: set[int] = set()
    for item in frames:
        if isinstance(item, bool) or item not in _ALLOWED_FRAME_SET:
            raise ValueError(
                f"Invalid reading frame {item!r}. Expected integers in {{1, 2, 3, -1, -2, -3}}."
            )
        if item not in seen:
            seen.add(item)
            resolved.append(item)  # type: ignore[arg-type]
    return resolved


class InputModel(BaseModel):
    """Inputs accepted by `translate` across frame, CDS, and ORF modes."""

    record: SequenceRecord | None = Field(
        default=None,
        description="In-memory DNA or RNA SequenceRecord to translate.",
    )
    input_path: Path | None = Field(
        default=None,
        description="Path to an input sequence file (.nkl, .dna, .gb, .embl, .fa, .gff3, .oc.json).",
    )
    output_path: Path | None = Field(
        default=None,
        description="Optional path to save translated results (.faa, .fa, .nkl, .tsv, .csv, or .json).",
    )
    sequence: str | None = Field(
        default=None,
        description="Raw DNA/RNA nucleotide sequence string when `record` and `input_path` are omitted.",
    )
    topology: Topology | None = Field(
        default=None,
        description="Optional topology override ('circular' or 'linear'; defaults to record topology or 'linear').",
    )
    molecule: MoleculeType | None = Field(
        default=None,
        description="Optional molecule type ('DNA' or 'RNA') when supplying raw `sequence`.",
    )
    mode: TranslateMode = Field(
        default="frame",
        description="Translation mode: 'frame' (1/3/6-frame), 'cds' (annotated CDS features), or 'orf' (ORF scan).",
    )
    cds_ids: list[str] | None = Field(
        default=None,
        description="Optional list of CDS feature IDs or labels to translate when `mode='cds'`.",
    )

    @field_validator("cds_ids", mode="before")
    @classmethod
    def _coerce_cds_ids(cls, value: Any) -> Any:
        if value is None:
            return None
        if isinstance(value, str):
            parts = [p.strip() for p in value.split(",") if p.strip()]
            return parts or None
        if isinstance(value, list):
            out: list[str] = []
            for item in value:
                text = str(item)
                for part in text.split(","):
                    stripped = part.strip()
                    if stripped:
                        out.append(stripped)
            return out
        return value


class SettingsModel(BaseToolSettings):
    """Genetic code, reading frame selection, and ORF filtering settings for `translate`."""

    genetic_code: int = Field(
        default=1,
        description="Official NCBI genetic code table ID (assigned IDs in 1–33; e.g. 1=Standard, 11=Bacterial).",
    )
    frames: int | list[int] = Field(
        default=6,
        description="Reading frames to inspect: 1, 3, 6, or explicit list such as [1, 2, 3, -1, -2, -3].",
    )
    min_orf_aa: int = Field(
        default=30,
        ge=1,
        le=100_000,
        description="Minimum ORF length in translated amino acids (excluding terminal stop) for `mode='orf'`.",
    )
    start_codons: list[str] | None = Field(
        default=None,
        description="Optional explicit start codons (e.g. ['ATG', 'GTG']); defaults to the active genetic code's start codons.",
    )
    allow_partial_ends: bool = Field(
        default=False,
        description="Allow 5'- or 3'-truncated partial ORFs at sequence boundaries in `mode='orf'`.",
    )
    translate_start_as_met: bool = Field(
        default=True,
        description="Translate the initiation codon of a CDS or ORF as 'M' when it belongs to active start codons.",
    )
    strip_terminal_stop: bool = Field(
        default=True,
        description="Strip the terminal stop symbol from CDS and ORF peptide outputs while recording `stop_codon`.",
    )
    stop_symbol: str = Field(
        default="*",
        min_length=1,
        max_length=1,
        description="Single-character symbol representing stop codons in translated peptides.",
    )
    nested_orfs: bool = Field(
        default=False,
        description="Include nested internal-start ORFs sharing the same stop codon in `mode='orf'`.",
    )

    @field_validator("genetic_code")
    @classmethod
    def _validate_genetic_code(cls, value: int) -> int:
        get_genetic_code(value)
        return value

    @field_validator("frames")
    @classmethod
    def _validate_frames(cls, value: int | list[int]) -> int | list[int]:
        resolve_frames(value)
        return value

    @field_validator("start_codons", mode="before")
    @classmethod
    def _normalize_start_codons_field(cls, value: Any) -> Any:
        if value is None:
            return None
        if isinstance(value, str):
            raw_list = [p.strip() for p in value.split(",") if p.strip()]
        elif isinstance(value, list):
            raw_list = []
            for item in value:
                for p in str(item).split(","):
                    stripped = p.strip()
                    if stripped:
                        raw_list.append(stripped)
        else:
            raise ValueError("`start_codons` must be a list of 3-nt codon strings.")
        if not raw_list:
            return None
        # Validate and return sorted canonical codon strings for deterministic serialization
        norm_set = normalize_start_codons(raw_list)
        cleaned_inputs = sorted({item.strip().upper().replace("U", "T") for item in raw_list})
        _ = norm_set
        return cleaned_inputs


class TranslatedEntry(BaseModel):
    """One translated frame, annotated CDS, or discovered ORF entry."""

    id: str = Field(description="Deterministic identifier for this translation entry.")
    label: str = Field(description="Human-readable label or source feature name.")
    kind: TranslateMode = Field(description="Entry type ('frame', 'cds', or 'orf').")
    frame: ValidFrame | None = Field(
        default=None,
        description="Reading frame (+1, +2, +3, -1, -2, -3) relative to input origin.",
    )
    strand: Strand = Field(description="Strand orientation (+1 or -1).")
    start: int = Field(description="0-based inclusive start coordinate on input sequence.")
    end: int = Field(description="0-based exclusive end coordinate (`start > end` if origin-spanning).")
    wraps_origin: bool = Field(
        default=False,
        description="True when the coding span crosses position 0 on a circular sequence.",
    )
    length_nt: int = Field(description="Length of the translated nucleotide span in bp.")
    length_aa: int = Field(description="Length of `protein` in amino acid residues.")
    protein: str = Field(description="Translated single-letter amino acid sequence.")
    start_codon: str | None = Field(default=None, description="First 3-nt codon of the span, if >=3 nt.")
    stop_codon: str | None = Field(
        default=None,
        description="Terminal stop codon if the span terminates on a stop codon in the active table.",
    )
    has_valid_start: bool = Field(
        default=False,
        description="True if `start_codon` is an allowed initiation codon in the active genetic code.",
    )
    has_terminal_stop: bool = Field(
        default=False,
        description="True if the translated span terminates on a stop codon.",
    )
    internal_stops: int = Field(
        default=0,
        description="Number of stop codons inside the translated peptide sequence.",
    )
    is_5prime_partial: bool = Field(
        default=False,
        description="True when an ORF lacks an upstream start codon due to 5' truncation.",
    )
    is_3prime_partial: bool = Field(
        default=False,
        description="True when an ORF lacks a downstream stop codon due to 3' truncation.",
    )


class OutputModel(BaseModel):
    """Structured translation table returned by `translate`."""

    record_id: str = Field(description="Source sequence or record identifier.")
    topology: Topology = Field(description="Resolved sequence topology ('circular' or 'linear').")
    molecule: MoleculeType = Field(description="Resolved input nucleic acid type ('DNA' or 'RNA').")
    sequence_length_nt: int = Field(description="Input nucleotide sequence length in bp.")
    mode: TranslateMode = Field(description="Executed translation mode ('frame', 'cds', or 'orf').")
    genetic_code: int = Field(description="Applied NCBI genetic code table ID.")
    genetic_code_name: str = Field(description="Official NCBI genetic code table name.")
    count: int = Field(description="Number of translated entries in `results`.")
    results: list[TranslatedEntry] = Field(
        default_factory=list,
        description="Deterministic list of translated frame, CDS, or ORF entries.",
    )
    output_path: Path | None = Field(
        default=None,
        description="Written output file path, if `output_path` was supplied.",
    )
    warnings: list[str] = Field(
        default_factory=list,
        description="Deterministic biological or formatting warnings.",
    )
