"""Official NCBI Genetic Codes (1–33) and IUPAC-aware codon translation helpers.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from functools import lru_cache
from itertools import product

_BASES = ("T", "C", "A", "G")

_IUPAC_DNA_EXPAND: dict[str, tuple[str, ...]] = {
    "A": ("A",),
    "C": ("C",),
    "G": ("G",),
    "T": ("T",),
    "U": ("T",),
    "R": ("A", "G"),
    "Y": ("C", "T"),
    "S": ("G", "C"),
    "W": ("A", "T"),
    "K": ("G", "T"),
    "M": ("A", "C"),
    "B": ("C", "G", "T"),
    "D": ("A", "G", "T"),
    "H": ("A", "C", "T"),
    "V": ("A", "C", "G"),
    "N": ("A", "C", "G", "T"),
}

# Canonical NCBI Standard Genetic Code (Table 1) amino acid string ordered by T, C, A, G
# in positions 1, 2, 3 (standard NCBI Amino Acid / Base1 / Base2 / Base3 encoding).
_STANDARD_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_STANDARD_CODONS: tuple[str, ...] = tuple(
    b1 + b2 + b3 for b1, b2, b3 in product(_BASES, repeat=3)
)
_STANDARD_MAP: dict[str, str] = dict(zip(_STANDARD_CODONS, _STANDARD_AA, strict=True))

ASSIGNED_GENETIC_CODES: tuple[int, ...] = (
    1,
    2,
    3,
    4,
    5,
    6,
    9,
    10,
    11,
    12,
    13,
    14,
    15,
    16,
    21,
    22,
    23,
    24,
    25,
    26,
    27,
    28,
    29,
    30,
    31,
    32,
    33,
)

# (name, forward_overrides_vs_standard, start_codons, stop_codons)
_TABLE_SPECS: dict[
    int,
    tuple[str, dict[str, str], tuple[str, ...], tuple[str, ...]],
] = {
    1: (
        "Standard",
        {},
        ("ATG", "CTG", "TTG"),
        ("TAA", "TAG", "TGA"),
    ),
    2: (
        "Vertebrate Mitochondrial",
        {"AGA": "*", "AGG": "*", "ATA": "M", "TGA": "W"},
        ("ATT", "ATC", "ATA", "ATG", "GTG"),
        ("TAA", "TAG", "AGA", "AGG"),
    ),
    3: (
        "Yeast Mitochondrial",
        {"ATA": "M", "CTA": "T", "CTC": "T", "CTG": "T", "CTT": "T", "TGA": "W"},
        ("ATA", "ATG", "GTG"),
        ("TAA", "TAG"),
    ),
    4: (
        "Mold, Protozoan, and Coelenterate Mitochondrial and the Mycoplasma/Spiroplasma",
        {"TGA": "W"},
        ("TTA", "TTG", "CTG", "ATT", "ATC", "ATA", "ATG", "GTG"),
        ("TAA", "TAG"),
    ),
    5: (
        "Invertebrate Mitochondrial",
        {"AGA": "S", "AGG": "S", "ATA": "M", "TGA": "W"},
        ("TTG", "ATT", "ATC", "ATA", "ATG", "GTG"),
        ("TAA", "TAG"),
    ),
    6: (
        "Ciliate, Dasycladacean and Hexamita Nuclear",
        {"TAA": "Q", "TAG": "Q"},
        ("ATG",),
        ("TGA",),
    ),
    9: (
        "Echinoderm and Flatworm Mitochondrial",
        {"AAA": "N", "AGA": "S", "AGG": "S", "TGA": "W"},
        ("ATG", "GTG"),
        ("TAA", "TAG"),
    ),
    10: (
        "Euplotid Nuclear",
        {"TGA": "C"},
        ("ATG",),
        ("TAA", "TAG"),
    ),
    11: (
        "Bacterial, Archaeal and Plant Plastid",
        {},
        ("TTG", "CTG", "ATT", "ATC", "ATA", "ATG", "GTG"),
        ("TAA", "TAG", "TGA"),
    ),
    12: (
        "Alternative Yeast Nuclear",
        {"CTG": "S"},
        ("CTG", "ATG"),
        ("TAA", "TAG", "TGA"),
    ),
    13: (
        "Ascidian Mitochondrial",
        {"AGA": "G", "AGG": "G", "ATA": "M", "TGA": "W"},
        ("TTG", "ATA", "ATG", "GTG"),
        ("TAA", "TAG"),
    ),
    14: (
        "Alternative Flatworm Mitochondrial",
        {"AAA": "N", "AGA": "S", "AGG": "S", "TAA": "Y", "TGA": "W"},
        ("ATG",),
        ("TAG",),
    ),
    15: (
        "Blepharisma Macronuclear",
        {"TAG": "Q"},
        ("ATG",),
        ("TAA", "TGA"),
    ),
    16: (
        "Chlorophycean Mitochondrial",
        {"TAG": "L"},
        ("ATG",),
        ("TAA", "TGA"),
    ),
    21: (
        "Trematode Mitochondrial",
        {"AAA": "N", "AGA": "S", "AGG": "S", "ATA": "M", "TGA": "W"},
        ("ATG", "GTG"),
        ("TAA", "TAG"),
    ),
    22: (
        "Scenedesmus obliquus Mitochondrial",
        {"TAG": "L", "TCA": "*"},
        ("ATG",),
        ("TCA", "TAA", "TGA"),
    ),
    23: (
        "Thraustochytrium Mitochondrial",
        {"TTA": "*"},
        ("ATT", "ATG", "GTG"),
        ("TTA", "TAA", "TAG", "TGA"),
    ),
    24: (
        "Rhabdopleuridae Mitochondrial",
        {"AGA": "S", "AGG": "K", "TGA": "W"},
        ("TTG", "CTG", "ATG", "GTG"),
        ("TAA", "TAG"),
    ),
    25: (
        "Candidate Division SR1 and Gracilibacteria",
        {"TGA": "G"},
        ("TTG", "ATG", "GTG"),
        ("TAA", "TAG"),
    ),
    26: (
        "Pachysolen tannophilus Nuclear",
        {"CTG": "A"},
        ("CTG", "ATG"),
        ("TAA", "TAG", "TGA"),
    ),
    27: (
        "Karyorelict Nuclear",
        {"TAA": "Q", "TAG": "Q", "TGA": "W"},
        ("ATG",),
        ("TGA",),
    ),
    28: (
        "Condylostoma Nuclear",
        {"TAA": "Q", "TAG": "Q", "TGA": "W"},
        ("ATG",),
        ("TAA", "TAG", "TGA"),
    ),
    29: (
        "Mesodinium Nuclear",
        {"TAA": "Y", "TAG": "Y"},
        ("ATG",),
        ("TGA",),
    ),
    30: (
        "Peritrich Nuclear",
        {"TAA": "E", "TAG": "E"},
        ("ATG",),
        ("TGA",),
    ),
    31: (
        "Blastocrithidia Nuclear",
        {"TAA": "E", "TAG": "E", "TGA": "W"},
        ("ATG",),
        ("TAA", "TAG"),
    ),
    32: (
        "Balanophoraceae Plastid",
        {"TAG": "W"},
        ("TTG", "CTG", "ATT", "ATC", "ATA", "ATG", "GTG"),
        ("TAA", "TGA"),
    ),
    33: (
        "Cephalodiscidae Mitochondrial UAA-Tyr",
        {"AGA": "S", "AGG": "K", "TAA": "Y", "TGA": "W"},
        ("TTG", "CTG", "ATG", "GTG"),
        ("TAG",),
    ),
}


@dataclass(frozen=True)
class GeneticCodeTable:
    """Immutable specification of one official NCBI genetic code table."""

    id: int
    name: str
    forward_table: dict[str, str]
    start_codons: frozenset[str]
    stop_codons: frozenset[str]
    dual_coding_stops: frozenset[str]

    def translate_codon(self, codon: str, *, stop_symbol: str = "*") -> str:
        """Translate a 3-nt DNA/RNA codon (supporting IUPAC ambiguity codes)."""
        norm = codon.upper().replace("U", "T")
        if len(norm) != 3:
            raise ValueError(f"Expected 3-nucleotide codon, got {codon!r}.")
        direct = self.forward_table.get(norm)
        if direct is not None:
            return stop_symbol if direct == "*" else direct
        if norm in self.stop_codons:
            return stop_symbol
        return _resolve_ambiguous_codon(self.id, norm, stop_symbol=stop_symbol)

    def is_stop_codon(self, codon: str) -> bool:
        """Return True if all IUPAC expansions of `codon` are stop codons in this table."""
        norm = codon.upper().replace("U", "T")
        if norm in self.stop_codons:
            return True
        if len(norm) != 3 or any(ch not in _IUPAC_DNA_EXPAND for ch in norm):
            return False
        if all(ch in "ACGT" for ch in norm):
            return False
        expansions = product(*(_IUPAC_DNA_EXPAND[ch] for ch in norm))
        return all("".join(tri) in self.stop_codons for tri in expansions)

    def is_start_codon(self, codon: str, *, allowed_starts: frozenset[str] | None = None) -> bool:
        """Return True if `codon` (normalized DNA) matches `allowed_starts` (or table defaults)."""
        norm = codon.upper().replace("U", "T")
        starts = self.start_codons if allowed_starts is None else allowed_starts
        if norm in starts:
            return True
        if len(norm) != 3 or any(ch not in _IUPAC_DNA_EXPAND for ch in norm):
            return False
        if all(ch in "ACGT" for ch in norm):
            return False
        expansions = product(*(_IUPAC_DNA_EXPAND[ch] for ch in norm))
        return all("".join(tri) in starts for tri in expansions)


def _build_table(code_id: int) -> GeneticCodeTable:
    name, overrides, starts, stops = _TABLE_SPECS[code_id]
    codon_map = dict(_STANDARD_MAP)
    codon_map.update(overrides)
    stop_set = frozenset(stops)
    forward = {c: aa for c, aa in codon_map.items() if aa != "*"}
    dual = frozenset(c for c in stop_set if c in forward)
    return GeneticCodeTable(
        id=code_id,
        name=name,
        forward_table=forward,
        start_codons=frozenset(starts),
        stop_codons=stop_set,
        dual_coding_stops=dual,
    )


GENETIC_CODE_TABLES: dict[int, GeneticCodeTable] = {
    tid: _build_table(tid) for tid in ASSIGNED_GENETIC_CODES
}


@lru_cache(maxsize=4096)
def _resolve_ambiguous_codon(code_id: int, norm_codon: str, *, stop_symbol: str) -> str:
    table = GENETIC_CODE_TABLES[code_id]
    for ch in norm_codon:
        if ch not in _IUPAC_DNA_EXPAND:
            raise ValueError(f"Invalid nucleotide base {ch!r} in codon {norm_codon!r}.")
    choices: set[str] = set()
    for b1, b2, b3 in product(*(_IUPAC_DNA_EXPAND[ch] for ch in norm_codon)):
        tri = b1 + b2 + b3
        aa = table.forward_table.get(tri)
        if aa is None:
            choices.add(stop_symbol)
        else:
            choices.add(aa)
    if len(choices) == 1:
        return next(iter(choices))
    return "X"


def get_genetic_code(code_id: int) -> GeneticCodeTable:
    """Return the `GeneticCodeTable` for an assigned NCBI code ID (1–33), else raise ValueError."""
    table = GENETIC_CODE_TABLES.get(code_id)
    if table is None:
        raise ValueError(
            f"Unassigned or invalid NCBI genetic code ID: {code_id}. "
            f"Valid assigned NCBI codes are {ASSIGNED_GENETIC_CODES} "
            "(IDs 7, 8, 17, 18, 19, 20 and values <1 or >33 are unassigned)."
        )
    return table


def normalize_start_codons(codons: Sequence[str]) -> frozenset[str]:
    """Validate and normalize a custom list of 3-nt DNA/RNA start codons."""
    normalized: set[str] = set()
    for raw in codons:
        cleaned = raw.strip().upper().replace("U", "T")
        if not cleaned:
            continue
        if len(cleaned) != 3 or any(ch not in _IUPAC_DNA_EXPAND for ch in cleaned):
            raise ValueError(
                f"Invalid start codon {raw!r}: expected a 3-nucleotide IUPAC DNA/RNA triplet."
            )
        for b1, b2, b3 in product(*(_IUPAC_DNA_EXPAND[ch] for ch in cleaned)):
            normalized.add(b1 + b2 + b3)
    if not normalized:
        raise ValueError("Custom `start_codons` list must contain at least one valid 3-nt codon.")
    return frozenset(normalized)
