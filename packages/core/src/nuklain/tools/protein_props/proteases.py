# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Deterministic protease cleavage site scanning and fragment mass prediction."""

from __future__ import annotations

import re
from collections.abc import Sequence
from dataclasses import dataclass

from nuklain.tools.protein_props.properties import compute_mw_avg_and_mono


@dataclass(frozen=True, slots=True)
class ProteaseRule:
    """Cleavage specification for an endoprotease."""

    name: str
    pattern: re.Pattern[str]
    cut_group_offset: int
    motif_label: str


@dataclass(frozen=True, slots=True)
class CleavageSiteHit:
    """Single internal peptide bond cleavage prediction."""

    protease: str
    cut_offset_0: int
    cut_offset_1: int
    p1_position_1: int
    recognition_start_0: int
    recognition_end_0: int
    recognition_seq: str
    p1_residue: str
    p1_prime_residue: str


@dataclass(frozen=True, slots=True)
class PeptideFragment:
    """Digested peptide fragment with exact average and monoisotopic masses."""

    index: int
    start_0: int
    end_0: int
    start_1: int
    end_1: int
    length_aa: int
    sequence: str
    mw_avg_da: float
    mw_mono_da: float


PROTEASE_RULES: dict[str, ProteaseRule] = {
    "TEV": ProteaseRule(
        name="TEV",
        pattern=re.compile(r"ENLYFQ[GS]"),
        cut_group_offset=6,
        motif_label="ENLYFQ|[GS]",
    ),
    "3C": ProteaseRule(
        name="3C",
        pattern=re.compile(r"LEVLFQGP"),
        cut_group_offset=6,
        motif_label="LEVLFQ|GP",
    ),
    "Thrombin": ProteaseRule(
        name="Thrombin",
        pattern=re.compile(r"LVPRGS"),
        cut_group_offset=4,
        motif_label="LVPR|GS",
    ),
    "Xa": ProteaseRule(
        name="Xa",
        pattern=re.compile(r"I[ED]GR"),
        cut_group_offset=4,
        motif_label="I[ED]GR|",
    ),
    "Trypsin": ProteaseRule(
        name="Trypsin",
        pattern=re.compile(r"(?<=[KR])(?!P)"),
        cut_group_offset=0,
        motif_label="[KR]|[^P]",
    ),
    "AspN": ProteaseRule(
        name="AspN",
        pattern=re.compile(r"(?=D)"),
        cut_group_offset=0,
        motif_label="|D",
    ),
    "Chymotrypsin": ProteaseRule(
        name="Chymotrypsin",
        pattern=re.compile(r"(?<=[FYW])(?!P)"),
        cut_group_offset=0,
        motif_label="[FYW]|[^P]",
    ),
    "GluC": ProteaseRule(
        name="GluC",
        pattern=re.compile(r"(?<=E)(?!P)"),
        cut_group_offset=0,
        motif_label="E|[^P]",
    ),
}

_PROTEASE_ALIASES: dict[str, str] = {
    "tev": "TEV",
    "tev_protease": "TEV",
    "3c": "3C",
    "hrv3c": "3C",
    "hrv_3c": "3C",
    "prescission": "3C",
    "thrombin": "Thrombin",
    "xa": "Xa",
    "factor_xa": "Xa",
    "factorxa": "Xa",
    "factor xa": "Xa",
    "trypsin": "Trypsin",
    "aspn": "AspN",
    "asp-n": "AspN",
    "asp_n": "AspN",
    "chymotrypsin": "Chymotrypsin",
    "gluc": "GluC",
    "glu-c": "GluC",
    "glu_c": "GluC",
    "v8": "GluC",
}


def normalize_protease_list(proteases: Sequence[str]) -> list[str]:
    """Normalize protease identifiers preserving order and deduplicating."""
    out: list[str] = []
    seen: set[str] = set()
    for raw in proteases:
        key = raw.strip().lower()
        canonical = _PROTEASE_ALIASES.get(key)
        if canonical is None:
            valid = ", ".join(PROTEASE_RULES.keys())
            raise ValueError(f"Unsupported protease {raw!r}. Supported proteases: {valid}.")
        if canonical not in seen:
            seen.add(canonical)
            out.append(canonical)
    return out


def find_cleavage_sites(seq: str, protease: str) -> list[CleavageSiteHit]:
    """Find all internal cleavage sites for a single canonical protease."""
    rule = PROTEASE_RULES[protease]
    n = len(seq)
    hits: list[CleavageSiteHit] = []
    seen_cuts: set[int] = set()

    for match in rule.pattern.finditer(seq):
        cut = match.start() + rule.cut_group_offset
        if cut <= 0 or cut >= n or cut in seen_cuts:
            continue
        seen_cuts.add(cut)
        rec_start = match.start()
        rec_end = match.end()
        if rec_start == rec_end:
            # Zero-width lookaround motif (Trypsin / AspN / Chymotrypsin / GluC)
            rec_seq = f"{seq[cut - 1]}|{seq[cut]}"
            rec_start = cut - 1
            rec_end = cut + 1
        else:
            rec_seq = match.group(0)
        hits.append(
            CleavageSiteHit(
                protease=protease,
                cut_offset_0=cut,
                cut_offset_1=cut + 1,
                p1_position_1=cut,
                recognition_start_0=rec_start,
                recognition_end_0=rec_end,
                recognition_seq=rec_seq,
                p1_residue=seq[cut - 1],
                p1_prime_residue=seq[cut],
            )
        )

    hits.sort(key=lambda h: h.cut_offset_0)
    return hits


def build_fragments(seq: str, cut_offsets_0: Sequence[int]) -> list[PeptideFragment]:
    """Split ``seq`` at sorted unique internal 0-based cut offsets and compute fragment masses."""
    n = len(seq)
    boundaries = [0, *sorted({c for c in cut_offsets_0 if 0 < c < n}), n]
    fragments: list[PeptideFragment] = []
    for idx in range(len(boundaries) - 1):
        start_0 = boundaries[idx]
        end_0 = boundaries[idx + 1]
        sub = seq[start_0:end_0]
        avg_da, mono_da = compute_mw_avg_and_mono(sub)
        fragments.append(
            PeptideFragment(
                index=idx + 1,
                start_0=start_0,
                end_0=end_0,
                start_1=start_0 + 1,
                end_1=end_0,
                length_aa=len(sub),
                sequence=sub,
                mw_avg_da=round(avg_da, 4),
                mw_mono_da=round(mono_da, 6),
            )
        )
    return fragments


def analyze_proteases(
    seq: str,
    proteases: Sequence[str],
) -> tuple[
    list[CleavageSiteHit],
    dict[str, list[PeptideFragment]],
    list[PeptideFragment],
]:
    """Scan all requested proteases and build per-protease + combined digests."""
    canonical_proteases = normalize_protease_list(proteases)
    all_hits: list[CleavageSiteHit] = []
    per_protease_fragments: dict[str, list[PeptideFragment]] = {}
    combined_cuts: set[int] = set()

    for prot in canonical_proteases:
        hits = find_cleavage_sites(seq, prot)
        all_hits.extend(hits)
        cuts = [h.cut_offset_0 for h in hits]
        combined_cuts.update(cuts)
        per_protease_fragments[prot] = build_fragments(seq, cuts)

    all_hits.sort(key=lambda h: (h.cut_offset_0, h.protease))
    combined_fragments = build_fragments(seq, sorted(combined_cuts))
    return all_hits, per_protease_fragments, combined_fragments
