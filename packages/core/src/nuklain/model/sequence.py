"""Canonical sequence, feature, primer, structure, and provenance DAG models (nkl/1.0).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import hashlib
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field

from nuklain.model.intervals import CircularInterval, MoleculeType, Strand, Topology


def chunk_sequence_80(seq: str) -> list[str]:
    """Split a normalized sequence into 80-character uppercase chunks."""
    clean = seq.strip().upper()
    if not clean:
        return []
    return [clean[i : i + 80] for i in range(0, len(clean), 80)]


def compute_seq_sha256(seq: str) -> str:
    """Compute canonical `sha256:<hex>` digest over an uppercase sequence string."""
    clean = seq.strip().upper().encode("ascii")
    return f"sha256:{hashlib.sha256(clean).hexdigest()}"


class Feature(BaseModel):
    """Annotated sequence region using 0-based half-open coordinates."""

    id: str
    start: int
    end: int
    strand: Strand = 1
    type: str = "misc_feature"
    label: str = ""
    color: str | None = None
    qualifiers: dict[str, Any] = Field(default_factory=dict)

    def to_interval(self) -> CircularInterval:
        """Convert this feature's coordinates to a `CircularInterval`."""
        return CircularInterval(start=self.start, end=self.end, strand=self.strand)


class Primer(BaseModel):
    """Designed or bound oligonucleotide primer metadata."""

    id: str
    name: str
    sequence: str = ""
    start: int = 0
    end: int = 0
    strand: Strand = 1
    tail_len: int = 0
    tm: float | None = None


class Structure3DRef(BaseModel):
    """Link between a DNA coding interval and a 3D macromolecular chain."""

    id: str
    source: str
    chain: str = "A"
    dna_start: int = 0
    dna_end: int = 0
    residue_offset: int = 1


class AncestorRef(BaseModel):
    """Deduplicated reference to an upstream source construct."""

    name: str
    topology: Topology
    length: int
    origin: str = ""
    seq: list[str] | None = None


class HistoryPatch(BaseModel):
    """Reversible forward/reverse edit deltas enabling <1 ms state checkout."""

    fwd: list[dict[str, Any]] = Field(default_factory=list)
    rev: list[dict[str, Any]] = Field(default_factory=list)


class HistoryNode(BaseModel):
    """Immutable provenance operation node in the cloning DAG."""

    op: str
    parents: list[str] = Field(default_factory=list)
    tool: str
    actor: Literal["user", "agent", "pipeline"] = "user"
    timestamp_utc: str | None = None
    params: dict[str, Any] = Field(default_factory=dict)
    patch: HistoryPatch = Field(default_factory=HistoryPatch)


class CurrentState(BaseModel):
    """Current materialized sequence state inside a `SequenceRecord`."""

    length: int
    sha256: str
    seq: list[str]
    features: list[Feature] = Field(default_factory=list)
    primers: list[Primer] = Field(default_factory=list)
    structures_3d: list[Structure3DRef] = Field(default_factory=list)
    methylation: dict[str, bool] = Field(default_factory=dict)
    notes: str | None = None


class SequenceRecord(BaseModel):
    """Canonical NuklAIn sequence + annotation + history record (`nkl/1.0`)."""

    model_config = ConfigDict(populate_by_name=True)

    schema_version: str = Field(default="nkl/1.0", alias="schema")
    id: str
    name: str | None = None
    molecule: MoleculeType = "DNA"
    topology: Topology = "circular"
    head_op: str | None = None
    current: CurrentState
    ancestors: dict[str, AncestorRef] = Field(default_factory=dict)
    history: list[HistoryNode] = Field(default_factory=list)

    def sequence_str(self) -> str:
        """Return the contiguous uppercase sequence string."""
        return "".join(self.current.seq)

    @classmethod
    def from_sequence(
        cls,
        seq: str,
        *,
        id: str,
        name: str | None = None,
        molecule: MoleculeType = "DNA",
        topology: Topology = "circular",
        features: list[Feature] | None = None,
        primers: list[Primer] | None = None,
        structures_3d: list[Structure3DRef] | None = None,
        notes: str | None = None,
    ) -> SequenceRecord:
        """Construct a valid `SequenceRecord` from a raw sequence string."""
        clean = "".join(seq.split()).upper()
        return cls(
            id=id,
            name=name,
            molecule=molecule,
            topology=topology,
            current=CurrentState(
                length=len(clean),
                sha256=compute_seq_sha256(clean),
                seq=chunk_sequence_80(clean),
                features=features or [],
                primers=primers or [],
                structures_3d=structures_3d or [],
                notes=notes,
            ),
        )
