"""Circular interval arithmetic and IUPAC reverse-complement helpers.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict

Strand = Literal[-1, 1]
Topology = Literal["linear", "circular"]
MoleculeType = Literal["DNA", "RNA", "PROTEIN"]

_DNA_COMPLEMENT = str.maketrans(
    "ATGCRYSWKMBDHVNatgcryswkmbdhvnUu",
    "TACGYRSWMKVHDBNtacgyrswmkvhdbnAa",
)
_RNA_COMPLEMENT = str.maketrans(
    "AUGCRYSWKMBDHVNaugcryswkmbdhvnTt",
    "UACGYRSWMKVHDBNuacgyrswmkvhdbnAa",
)


def reverse_complement(seq: str, molecule: MoleculeType = "DNA") -> str:
    """Return the reverse complement of a DNA or RNA sequence with IUPAC ambiguity bases."""
    if molecule == "PROTEIN":
        raise ValueError("Cannot reverse-complement a PROTEIN sequence.")
    table = _RNA_COMPLEMENT if molecule == "RNA" else _DNA_COMPLEMENT
    return seq.translate(table)[::-1]


class CircularInterval(BaseModel):
    """0-based half-open `[start, end)` interval supporting circular origin wrapping."""

    model_config = ConfigDict(frozen=True)

    start: int
    end: int
    strand: Strand = 1

    def spans_origin(self) -> bool:
        """Return True when `start > end` (wraps past position 0 on circular sequences)."""
        return self.start > self.end

    def _validate(self, seq_len: int, topology: Topology) -> None:
        if seq_len < 0:
            raise ValueError(f"Sequence length must be non-negative, got {seq_len}.")
        if seq_len == 0:
            if self.start == 0 and self.end == 0:
                return
            raise ValueError("Non-zero interval bounds invalid for empty sequence.")
        if self.start < 0 or self.end < 0 or self.start > seq_len or self.end > seq_len:
            raise ValueError(
                f"Interval [{self.start}, {self.end}) out of bounds for length {seq_len}."
            )
        if self.start > self.end and topology == "linear":
            raise ValueError(
                f"Origin-wrapping interval [{self.start}, {self.end}) invalid for linear topology."
            )
        if self.start == seq_len and self.end < seq_len:
            raise ValueError(f"Interval start {self.start} equals sequence length {seq_len}.")

    def length(self, seq_len: int, topology: Topology = "circular") -> int:
        """Compute covered bases `[start, end)` respecting circular wrap."""
        self._validate(seq_len, topology)
        if self.start <= self.end:
            return self.end - self.start
        return (seq_len - self.start) + self.end

    def contains(self, pos: int, seq_len: int, topology: Topology = "circular") -> bool:
        """Return True if 0-based position `pos` lies inside this interval."""
        self._validate(seq_len, topology)
        if seq_len == 0 or self.start == self.end:
            return False
        if pos < 0 or pos >= seq_len:
            if topology == "circular":
                pos = pos % seq_len
            else:
                return False
        if self.start < self.end:
            return self.start <= pos < self.end
        return pos >= self.start or pos < self.end

    def extract(
        self,
        seq: str,
        topology: Topology = "circular",
        *,
        orient_by_strand: bool = False,
        molecule: MoleculeType = "DNA",
    ) -> str:
        """Extract sequence slice for `[start, end)` (unwrapping origin if circular)."""
        seq_len = len(seq)
        self._validate(seq_len, topology)
        if self.start <= self.end:
            chunk = seq[self.start : self.end]
        else:
            chunk = seq[self.start :] + seq[: self.end]
        if orient_by_strand and self.strand == -1:
            return reverse_complement(chunk, molecule=molecule)
        return chunk

    def rotate(self, offset: int, seq_len: int) -> CircularInterval:
        """Rotate circular coordinates when the origin moves forward by `offset` bp."""
        self._validate(seq_len, "circular")
        if seq_len == 0:
            return CircularInterval(start=0, end=0, strand=self.strand)
        shift = offset % seq_len
        if shift == 0:
            return self
        if self.start == 0 and self.end == seq_len:
            return CircularInterval(start=0, end=seq_len, strand=self.strand)
        new_start = (self.start - shift) % seq_len
        if self.start == self.end:
            return CircularInterval(start=new_start, end=new_start, strand=self.strand)
        new_end = (self.end - shift) % seq_len
        if new_end == 0 and new_start > 0:
            new_end = seq_len
        return CircularInterval(start=new_start, end=new_end, strand=self.strand)

    def flip(self, seq_len: int, topology: Topology = "circular") -> CircularInterval:
        """Transform coordinates when the full parent sequence is reverse-complemented."""
        self._validate(seq_len, topology)
        new_strand: Strand = -1 if self.strand == 1 else 1
        if seq_len == 0:
            return CircularInterval(start=0, end=0, strand=new_strand)
        if self.start == 0 and self.end == seq_len:
            return CircularInterval(start=0, end=seq_len, strand=new_strand)
        if self.start == self.end:
            pos = seq_len - self.start
            return CircularInterval(start=pos, end=pos, strand=new_strand)
        new_start = (seq_len - self.end) % seq_len
        new_end = (seq_len - self.start) % seq_len
        if new_end == 0 and new_start > 0:
            new_end = seq_len
        return CircularInterval(start=new_start, end=new_end, strand=new_strand)
