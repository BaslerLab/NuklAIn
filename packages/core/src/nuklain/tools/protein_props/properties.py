# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Deterministic physicochemical property calculations for protein sequences.

Implements ExPASy ProtParam-calibrated average and monoisotopic molecular
weights, Bjellqvist et al. (1993/1994) isoelectric point and pH-dependent
net charge, Pace et al. (1995) A280 molar extinction coefficients, Kyte &
Doolittle (1982) GRAVY hydropathy, Lobry & Gautier (1994) aromaticity, Ikai
(1980) aliphatic index, and Guruprasad et al. (1990) instability index.
"""

from __future__ import annotations

from dataclasses import dataclass

# Exact IUPAC/ExPASy ProtParam average residue masses (M_aa - M_H2O) in Da.
# Standard IUPAC 1994/2001 atomic weights matching ExPASy ProtParam to < 0.005 Da.
EXPASY_AVG_RESIDUE_MASSES: dict[str, float] = {
    "A": 71.0788,
    "R": 156.1875,
    "N": 114.1038,
    "D": 115.0886,
    "C": 103.1388,
    "E": 129.1155,
    "Q": 128.1307,
    "G": 57.0519,
    "H": 137.1411,
    "I": 113.1594,
    "L": 113.1594,
    "K": 128.1741,
    "M": 131.1926,
    "F": 147.1766,
    "P": 97.1167,
    "S": 87.0782,
    "T": 101.1051,
    "W": 186.2132,
    "Y": 163.1760,
    "V": 99.1326,
    "U": 150.0388,
    "O": 237.3018,
}
EXPASY_AVG_H2O_MASS: float = 18.01528

# Exact monoisotopic atomic masses (IUPAC / NIST): (C, H, N, O, S, Se)
_MONO_C: float = 12.0
_MONO_H: float = 1.00782503223
_MONO_N: float = 14.00307400443
_MONO_O: float = 15.99491461957
_MONO_S: float = 31.9720711744
_MONO_SE: float = 79.9165218

_RESIDUE_FORMULAS: dict[str, tuple[int, int, int, int, int, int]] = {
    "A": (3, 5, 1, 1, 0, 0),
    "R": (6, 12, 4, 1, 0, 0),
    "N": (4, 6, 2, 2, 0, 0),
    "D": (4, 5, 1, 3, 0, 0),
    "C": (3, 5, 1, 1, 1, 0),
    "E": (5, 7, 1, 3, 0, 0),
    "Q": (5, 8, 2, 2, 0, 0),
    "G": (2, 3, 1, 1, 0, 0),
    "H": (6, 7, 3, 1, 0, 0),
    "I": (6, 11, 1, 1, 0, 0),
    "L": (6, 11, 1, 1, 0, 0),
    "K": (6, 12, 2, 1, 0, 0),
    "M": (5, 9, 1, 1, 1, 0),
    "F": (9, 9, 1, 1, 0, 0),
    "P": (5, 7, 1, 1, 0, 0),
    "S": (3, 5, 1, 2, 0, 0),
    "T": (4, 7, 1, 2, 0, 0),
    "W": (11, 10, 2, 1, 0, 0),
    "Y": (9, 9, 1, 2, 0, 0),
    "V": (5, 9, 1, 1, 0, 0),
    "U": (3, 5, 1, 1, 0, 1),
    "O": (12, 19, 3, 2, 0, 0),
}


def _formula_mono_mass(formula: tuple[int, int, int, int, int, int]) -> float:
    c, h, n, o, s, se = formula
    return (
        c * _MONO_C
        + h * _MONO_H
        + n * _MONO_N
        + o * _MONO_O
        + s * _MONO_S
        + se * _MONO_SE
    )


MONO_RESIDUE_MASSES: dict[str, float] = {
    aa: _formula_mono_mass(formula) for aa, formula in _RESIDUE_FORMULAS.items()
}
MONO_H2O_MASS: float = _formula_mono_mass((0, 2, 0, 1, 0, 0))  # 18.01056468403 Da

CANONICAL_AAS: tuple[str, ...] = (
    "A",
    "C",
    "D",
    "E",
    "F",
    "G",
    "H",
    "I",
    "K",
    "L",
    "M",
    "N",
    "P",
    "Q",
    "R",
    "S",
    "T",
    "V",
    "W",
    "Y",
)
EXTENDED_VALID_AAS: frozenset[str] = frozenset(
    (*CANONICAL_AAS, "U", "O", "B", "Z", "J", "X")
)

# Ambiguous residue mass fallbacks (warnings emitted when used)
AMBIGUOUS_AVG_MASSES: dict[str, float] = {
    "J": EXPASY_AVG_RESIDUE_MASSES["I"],
    "B": (EXPASY_AVG_RESIDUE_MASSES["D"] + EXPASY_AVG_RESIDUE_MASSES["N"]) / 2.0,
    "Z": (EXPASY_AVG_RESIDUE_MASSES["E"] + EXPASY_AVG_RESIDUE_MASSES["Q"]) / 2.0,
}
AMBIGUOUS_MONO_MASSES: dict[str, float] = {
    "J": MONO_RESIDUE_MASSES["I"],
    "B": (MONO_RESIDUE_MASSES["D"] + MONO_RESIDUE_MASSES["N"]) / 2.0,
    "Z": (MONO_RESIDUE_MASSES["E"] + MONO_RESIDUE_MASSES["Q"]) / 2.0,
}

# Bjellqvist et al. (1993/1994) pKa scales used by ExPASy ProtParam
BJELLQVIST_POS_PKA: dict[str, float] = {
    "K": 10.00,
    "R": 12.00,
    "H": 5.98,
}
BJELLQVIST_NEG_PKA: dict[str, float] = {
    "D": 4.05,
    "E": 4.45,
    "C": 9.00,
    "Y": 10.00,
}
BJELLQVIST_NTERM_DEFAULT: float = 7.50
BJELLQVIST_NTERM_OVERRIDES: dict[str, float] = {
    "A": 7.59,
    "M": 7.00,
    "S": 6.93,
    "P": 8.36,
    "T": 6.82,
    "V": 7.44,
    "E": 7.70,
}
BJELLQVIST_CTERM_DEFAULT: float = 3.55
BJELLQVIST_CTERM_OVERRIDES: dict[str, float] = {
    "D": 4.55,
    "E": 4.75,
}

# Kyte & Doolittle (1982) hydropathy index
KYTE_DOOLITTLE: dict[str, float] = {
    "A": 1.8,
    "R": -4.5,
    "N": -3.5,
    "D": -3.5,
    "C": 2.5,
    "Q": -3.5,
    "E": -3.5,
    "G": -0.4,
    "H": -3.2,
    "I": 4.5,
    "L": 3.8,
    "K": -3.9,
    "M": 1.9,
    "F": 2.8,
    "P": -1.6,
    "S": -0.8,
    "T": -0.7,
    "W": -0.9,
    "Y": -1.3,
    "V": 4.2,
}

# Guruprasad et al. (1990) dipeptide instability weight values (DIWV)
DIWV: dict[str, dict[str, float]] = {
    "A": {"A": 1.0, "C": 44.94, "D": -7.49, "E": 1.0, "F": 1.0, "G": 1.0, "H": -7.49, "I": 1.0, "K": 1.0, "L": 1.0, "M": 1.0, "N": 1.0, "P": 20.26, "Q": 1.0, "R": 1.0, "S": 1.0, "T": 1.0, "V": 1.0, "W": 1.0, "Y": 1.0},
    "C": {"A": 1.0, "C": 1.0, "D": 20.26, "E": 1.0, "F": 1.0, "G": 1.0, "H": 33.6, "I": 1.0, "K": 1.0, "L": 20.26, "M": 33.6, "N": 1.0, "P": 20.26, "Q": -6.54, "R": 1.0, "S": 1.0, "T": 33.6, "V": -6.54, "W": 24.68, "Y": 1.0},
    "D": {"A": 1.0, "C": 1.0, "D": 1.0, "E": 1.0, "F": -6.54, "G": 1.0, "H": 1.0, "I": 1.0, "K": -7.49, "L": 1.0, "M": 1.0, "N": 1.0, "P": 1.0, "Q": 1.0, "R": -6.54, "S": 20.26, "T": -14.03, "V": 1.0, "W": 1.0, "Y": 1.0},
    "E": {"A": 1.0, "C": 44.94, "D": 20.26, "E": 33.6, "F": 1.0, "G": 1.0, "H": -6.54, "I": 20.26, "K": 1.0, "L": 1.0, "M": 1.0, "N": 1.0, "P": 20.26, "Q": 20.26, "R": 1.0, "S": 20.26, "T": 1.0, "V": 1.0, "W": -14.03, "Y": 1.0},
    "F": {"A": 1.0, "C": 1.0, "D": 13.34, "E": 1.0, "F": 1.0, "G": 1.0, "H": 1.0, "I": 1.0, "K": -14.03, "L": 1.0, "M": 1.0, "N": 1.0, "P": 20.26, "Q": 1.0, "R": 1.0, "S": 1.0, "T": 1.0, "V": 1.0, "W": 1.0, "Y": 33.601},
    "G": {"A": -7.49, "C": 1.0, "D": 1.0, "E": -6.54, "F": 1.0, "G": 13.34, "H": 1.0, "I": -7.49, "K": -7.49, "L": 1.0, "M": 1.0, "N": -7.49, "P": 1.0, "Q": 1.0, "R": 1.0, "S": 1.0, "T": -7.49, "V": 1.0, "W": 13.34, "Y": -7.49},
    "H": {"A": 1.0, "C": 1.0, "D": 1.0, "E": 1.0, "F": -9.37, "G": -9.37, "H": 1.0, "I": 44.94, "K": 24.68, "L": 1.0, "M": 1.0, "N": 24.68, "P": -1.88, "Q": 1.0, "R": 1.0, "S": 1.0, "T": -6.54, "V": 1.0, "W": -1.88, "Y": 44.94},
    "I": {"A": 1.0, "C": 1.0, "D": 1.0, "E": 44.94, "F": 1.0, "G": 1.0, "H": 13.34, "I": 1.0, "K": -7.49, "L": 20.26, "M": 1.0, "N": 1.0, "P": -1.88, "Q": 1.0, "R": 1.0, "S": 1.0, "T": 1.0, "V": -7.49, "W": 1.0, "Y": 1.0},
    "K": {"A": 1.0, "C": 1.0, "D": 1.0, "E": 1.0, "F": 1.0, "G": -7.49, "H": 1.0, "I": -7.49, "K": 1.0, "L": -7.49, "M": 33.6, "N": 1.0, "P": -6.54, "Q": 24.64, "R": 33.6, "S": 1.0, "T": 1.0, "V": -7.49, "W": 1.0, "Y": 1.0},
    "L": {"A": 1.0, "C": 1.0, "D": 1.0, "E": 1.0, "F": 1.0, "G": 1.0, "H": 1.0, "I": 1.0, "K": -7.49, "L": 1.0, "M": 1.0, "N": 1.0, "P": 20.26, "Q": 33.6, "R": 20.26, "S": 1.0, "T": 1.0, "V": 1.0, "W": 24.68, "Y": 1.0},
    "M": {"A": 13.34, "C": 1.0, "D": 1.0, "E": 1.0, "F": 1.0, "G": 1.0, "H": 58.28, "I": 1.0, "K": 1.0, "L": 1.0, "M": -1.88, "N": 1.0, "P": 44.94, "Q": -6.54, "R": -6.54, "S": 44.94, "T": -1.88, "V": 1.0, "W": 1.0, "Y": 24.68},
    "N": {"A": 1.0, "C": -1.88, "D": 1.0, "E": 1.0, "F": -14.03, "G": -14.03, "H": 1.0, "I": 44.94, "K": 24.68, "L": 1.0, "M": 1.0, "N": 1.0, "P": -1.88, "Q": -6.54, "R": 1.0, "S": 1.0, "T": -7.49, "V": 1.0, "W": -9.37, "Y": 1.0},
    "P": {"A": 20.26, "C": -6.54, "D": -6.54, "E": 18.38, "F": 20.26, "G": 1.0, "H": 1.0, "I": 1.0, "K": 1.0, "L": 1.0, "M": -6.54, "N": 1.0, "P": 20.26, "Q": 20.26, "R": -6.54, "S": 20.26, "T": 1.0, "V": 20.26, "W": -1.88, "Y": 1.0},
    "Q": {"A": 1.0, "C": -6.54, "D": 20.26, "E": 20.26, "F": -6.54, "G": 1.0, "H": 1.0, "I": 1.0, "K": 1.0, "L": 1.0, "M": 1.0, "N": 1.0, "P": 20.26, "Q": 20.26, "R": 1.0, "S": 44.94, "T": 1.0, "V": -6.54, "W": 1.0, "Y": -6.54},
    "R": {"A": 1.0, "C": 1.0, "D": 1.0, "E": 1.0, "F": 1.0, "G": -7.49, "H": 20.26, "I": 1.0, "K": 1.0, "L": 1.0, "M": 1.0, "N": 13.34, "P": 20.26, "Q": 20.26, "R": 58.28, "S": 44.94, "T": 1.0, "V": 1.0, "W": 58.28, "Y": -6.54},
    "S": {"A": 1.0, "C": 33.6, "D": 1.0, "E": 20.26, "F": 1.0, "G": 1.0, "H": 1.0, "I": 1.0, "K": 1.0, "L": 1.0, "M": 1.0, "N": 1.0, "P": 44.94, "Q": 20.26, "R": 20.26, "S": 20.26, "T": 1.0, "V": 1.0, "W": 1.0, "Y": 1.0},
    "T": {"A": 1.0, "C": 1.0, "D": 1.0, "E": 20.26, "F": 13.34, "G": -7.49, "H": 1.0, "I": 1.0, "K": 1.0, "L": 1.0, "M": 1.0, "N": -14.03, "P": 1.0, "Q": -6.54, "R": 1.0, "S": 1.0, "T": 1.0, "V": 1.0, "W": -14.03, "Y": 1.0},
    "V": {"A": 1.0, "C": 1.0, "D": -14.03, "E": 1.0, "F": 1.0, "G": -7.49, "H": 1.0, "I": 1.0, "K": -1.88, "L": 1.0, "M": 1.0, "N": 1.0, "P": 20.26, "Q": 1.0, "R": 1.0, "S": 1.0, "T": -7.49, "V": 1.0, "W": 1.0, "Y": -6.54},
    "W": {"A": -14.03, "C": 1.0, "D": 1.0, "E": 1.0, "F": 1.0, "G": -9.37, "H": 24.68, "I": 1.0, "K": 1.0, "L": 13.34, "M": 24.68, "N": 13.34, "P": 1.0, "Q": 1.0, "R": 1.0, "S": 1.0, "T": -14.03, "V": -7.49, "W": 1.0, "Y": 1.0},
    "Y": {"A": 24.68, "C": 1.0, "D": 24.68, "E": -6.54, "F": 1.0, "G": -7.49, "H": 13.34, "I": 1.0, "K": 1.0, "L": 1.0, "M": 44.94, "N": 1.0, "P": 13.34, "Q": 1.0, "R": -15.91, "S": 1.0, "T": -7.49, "V": 1.0, "W": -9.37, "Y": 13.34},
}


@dataclass(frozen=True, slots=True)
class ProteinMetrics:
    """Computed physicochemical metrics for a sanitized protein sequence."""

    protein_sequence: str
    length_aa: int
    mw_avg_da: float
    mw_mono_da: float
    pi: float
    charge_at_ph: float
    eps_reduced: float
    eps_cystine: float
    abs_0_1_pct_reduced: float
    abs_0_1_pct_cystine: float
    gravy: float
    aromaticity: float
    aliphatic_index: float
    instability_index: float
    is_stable: bool
    aa_counts: dict[str, int]
    aa_fractions: dict[str, float]
    warnings: list[str]


def sanitize_protein_sequence(raw: str) -> tuple[str, list[str]]:
    """Strip whitespace and a single trailing stop codon; validate amino acid letters."""
    warnings: list[str] = []
    cleaned = "".join(raw.split()).upper()
    if cleaned.endswith("*"):
        cleaned = cleaned[:-1]
        warnings.append("Stripped terminal stop symbol '*' from protein sequence.")
    if not cleaned:
        raise ValueError("Protein sequence is empty after trimming whitespace and terminal '*'.")
    if "*" in cleaned:
        raise ValueError(
            "Protein sequence contains internal stop codon '*'; cannot compute continuous polypeptide properties."
        )
    invalid = sorted({ch for ch in cleaned if ch not in EXTENDED_VALID_AAS})
    if invalid:
        raise ValueError(
            f"Invalid amino acid symbol(s) in protein sequence: {', '.join(invalid)}."
        )
    ambiguous = sorted({ch for ch in cleaned if ch in {"B", "Z", "J", "X"}})
    if ambiguous:
        warnings.append(
            f"Protein sequence contains ambiguous residue(s) ({', '.join(ambiguous)}); "
            "'X' is excluded from molecular weight and empirical indices."
        )
    return cleaned, warnings


def compute_mw_avg_and_mono(seq: str) -> tuple[float, float]:
    """Compute ExPASy average and monoisotopic molecular weight in Da."""
    if not seq:
        return 0.0, 0.0
    avg_total = EXPASY_AVG_H2O_MASS
    mono_total = MONO_H2O_MASS
    for aa in seq:
        if aa in EXPASY_AVG_RESIDUE_MASSES:
            avg_total += EXPASY_AVG_RESIDUE_MASSES[aa]
            mono_total += MONO_RESIDUE_MASSES[aa]
        elif aa in AMBIGUOUS_AVG_MASSES:
            avg_total += AMBIGUOUS_AVG_MASSES[aa]
            mono_total += AMBIGUOUS_MONO_MASSES[aa]
        # 'X' has unknown sidechain composition -> excluded (warning emitted in sanitize).
    return avg_total, mono_total


def compute_net_charge(seq: str, ph: float) -> float:
    """Compute net polypeptide charge at ``ph`` using Bjellqvist pKa values."""
    if not seq:
        return 0.0
    counts: dict[str, int] = {}
    for aa in seq:
        counts[aa] = counts.get(aa, 0) + 1

    nterm_pka = BJELLQVIST_NTERM_OVERRIDES.get(seq[0], BJELLQVIST_NTERM_DEFAULT)
    cterm_pka = BJELLQVIST_CTERM_OVERRIDES.get(seq[-1], BJELLQVIST_CTERM_DEFAULT)

    pos_charge: float = 1.0 / (1.0 + 10.0 ** (ph - nterm_pka))
    for aa, pka in BJELLQVIST_POS_PKA.items():
        n_aa = counts.get(aa, 0)
        if n_aa:
            pos_charge += float(n_aa) / (1.0 + 10.0 ** (ph - pka))

    neg_charge: float = 1.0 / (1.0 + 10.0 ** (cterm_pka - ph))
    for aa, pka in BJELLQVIST_NEG_PKA.items():
        n_aa = counts.get(aa, 0)
        if n_aa:
            neg_charge += float(n_aa) / (1.0 + 10.0 ** (pka - ph))

    return float(pos_charge - neg_charge)


def compute_isoelectric_point(seq: str) -> float:
    """Solve net_charge(seq, pH) == 0 over [0.0, 14.0] via 64-step bisection."""
    low = 0.0
    high = 14.0
    for _ in range(64):
        mid = 0.5 * (low + high)
        if compute_net_charge(seq, mid) > 0.0:
            low = mid
        else:
            high = mid
    return 0.5 * (low + high)


def compute_protein_metrics(raw_seq: str, *, ph: float = 7.0) -> ProteinMetrics:
    """Compute all deterministic physicochemical metrics for ``raw_seq``."""
    seq, warnings = sanitize_protein_sequence(raw_seq)
    length = len(seq)

    counts: dict[str, int] = {aa: 0 for aa in CANONICAL_AAS}
    for aa in seq:
        counts[aa] = counts.get(aa, 0) + 1

    fractions: dict[str, float] = {aa: counts[aa] / length for aa in sorted(counts)}

    mw_avg, mw_mono = compute_mw_avg_and_mono(seq)
    pi = compute_isoelectric_point(seq)
    charge = compute_net_charge(seq, ph)

    # Pace et al. (1995) A280 molar extinction coefficients at 280 nm
    n_trp = counts.get("W", 0)
    n_tyr = counts.get("Y", 0)
    n_cys = counts.get("C", 0)
    eps_reduced = float(n_trp * 5500 + n_tyr * 1490)
    eps_cystine = float(eps_reduced + (n_cys // 2) * 125)
    abs_reduced = eps_reduced / mw_avg if mw_avg > 0.0 else 0.0
    abs_cystine = eps_cystine / mw_avg if mw_avg > 0.0 else 0.0

    # Kyte & Doolittle GRAVY
    kd_vals = [KYTE_DOOLITTLE[aa] for aa in seq if aa in KYTE_DOOLITTLE]
    gravy = sum(kd_vals) / len(kd_vals) if kd_vals else 0.0

    # Lobry & Gautier aromaticity
    aromaticity = (counts.get("F", 0) + counts.get("W", 0) + counts.get("Y", 0)) / length

    # Ikai (1980) aliphatic index
    x_a = 100.0 * counts.get("A", 0) / length
    x_v = 100.0 * counts.get("V", 0) / length
    x_il = 100.0 * (counts.get("I", 0) + counts.get("L", 0)) / length
    aliphatic_index = x_a + 2.9 * x_v + 3.9 * x_il

    # Guruprasad et al. (1990) instability index
    if length < 2:
        instability_index = 0.0
    else:
        dipeptide_sum = 0.0
        for i in range(length - 1):
            a1, a2 = seq[i], seq[i + 1]
            row = DIWV.get(a1)
            if row is not None and a2 in row:
                dipeptide_sum += row[a2]
        instability_index = (10.0 / length) * dipeptide_sum

    return ProteinMetrics(
        protein_sequence=seq,
        length_aa=length,
        mw_avg_da=round(mw_avg, 4),
        mw_mono_da=round(mw_mono, 6),
        pi=round(pi, 4),
        charge_at_ph=round(charge, 4),
        eps_reduced=eps_reduced,
        eps_cystine=eps_cystine,
        abs_0_1_pct_reduced=round(abs_reduced, 4),
        abs_0_1_pct_cystine=round(abs_cystine, 4),
        gravy=round(gravy, 4),
        aromaticity=round(aromaticity, 4),
        aliphatic_index=round(aliphatic_index, 4),
        instability_index=round(instability_index, 4),
        is_stable=instability_index < 40.0,
        aa_counts={k: v for k, v in counts.items() if v > 0 or k in CANONICAL_AAS},
        aa_fractions={k: round(v, 6) for k, v in fractions.items()},
        warnings=warnings,
    )
