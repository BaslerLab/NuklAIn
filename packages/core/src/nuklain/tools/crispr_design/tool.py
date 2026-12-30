"""Pure deterministic CRISPR PAM scanner, gRNA scorer, oligo designer, and HDR arm builder.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import csv
import json
import math
import tomllib
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from nuklain.config import canonical_json_dumps
from nuklain.history.dag import record_operation
from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.model import (
    CircularInterval,
    Feature,
    SequenceRecord,
    Strand,
    Topology,
    reverse_complement,
)
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.resources import resolve_config_file
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.crispr_design.schema import (
    AnnealedOligoPair,
    GuideCandidate,
    HdrArms,
    InputModel,
    LocalMismatchCounts,
    OutputModel,
    PamDefinition,
    PamSide,
    SettingsModel,
)

_MANIFEST = load_tool_manifest(__file__)

_CRISPR_CONFIG_REL = Path("configs") / "features" / "crispr_elements.toml"
_CONCRETE_BASES = frozenset("ACGT")

_IUPAC_BASES: dict[str, frozenset[str]] = {
    "A": frozenset("A"),
    "C": frozenset("C"),
    "G": frozenset("G"),
    "T": frozenset("T"),
    "U": frozenset("T"),
    "R": frozenset("AG"),
    "Y": frozenset("CT"),
    "S": frozenset("GC"),
    "W": frozenset("AT"),
    "K": frozenset("GT"),
    "M": frozenset("AC"),
    "B": frozenset("CGT"),
    "D": frozenset("AGT"),
    "H": frozenset("ACT"),
    "V": frozenset("ACG"),
    "N": frozenset("ACGT"),
}

_IUPAC_GC_WEIGHT: dict[str, float] = {
    "A": 0.0,
    "T": 0.0,
    "W": 0.0,
    "G": 1.0,
    "C": 1.0,
    "S": 1.0,
    "R": 0.5,
    "Y": 0.5,
    "K": 0.5,
    "M": 0.5,
    "N": 0.5,
    "B": 2.0 / 3.0,
    "V": 2.0 / 3.0,
    "D": 1.0 / 3.0,
    "H": 1.0 / 3.0,
}

_COMPLEMENT_PAIR = {
    "A": "T",
    "T": "A",
    "C": "G",
    "G": "C",
}

# Standard CRISPR cloning vector overhang specs (5'->3') and enzyme recognition sites.
_CLONING_SPECS: dict[str, tuple[str, str, str | None]] = {
    "BbsI": ("CACC", "AAAC", "GAAGAC"),
    "BsaI": ("ACCG", "AAAC", "GGTCTC"),
    "BsmBI": ("CACC", "AAAC", "CGTCTC"),
    "SapI": ("ACC", "AAC", "GCTCTTC"),
    "custom": ("", "", None),
    "none": ("", "", None),
}

# Doench et al. (2014/2016) position-specific nucleotide weights indexed by
# distance from the PAM junction (`0` = immediately 5' of a 3' PAM, e.g. pos 20 in SpCas9).
_CAS9_SEED_WEIGHTS: dict[int, dict[str, float]] = {
    0: {"G": 0.55, "A": 0.10, "T": -0.25, "C": -0.60},
    1: {"A": 0.20, "G": 0.15, "C": -0.05, "T": -0.15},
    2: {"G": 0.25, "A": 0.15, "C": 0.05, "T": -0.35},
    3: {"C": 0.30, "A": 0.05, "G": -0.10, "T": -0.20},
    4: {"C": 0.35, "A": 0.05, "T": -0.10, "G": -0.25},
    5: {"G": 0.15, "C": 0.10, "T": -0.15},
    6: {"C": 0.15, "A": 0.05, "T": -0.10, "G": -0.05},
    7: {"G": 0.10, "C": 0.05, "T": -0.10},
    8: {"G": 0.10, "A": 0.05, "T": -0.05, "C": -0.05},
    9: {"C": 0.10, "T": -0.10},
}

_CAS9_DISTAL_WEIGHTS: dict[int, dict[str, float]] = {
    0: {"G": 0.15, "A": 0.05, "T": -0.10, "C": -0.05},
    2: {"G": 0.10, "C": -0.10},
    3: {"T": -0.08},
}

_CAS9_TERMINAL_DINUC_WEIGHTS: dict[str, float] = {
    "GG": 0.20,
    "AG": 0.15,
    "GA": 0.10,
    "CC": -0.25,
    "TT": -0.20,
    "TG": -0.10,
}

_CAS9_PAM_JUNCTION_DINUC_WEIGHTS: dict[str, float] = {
    "GC": 0.18,
    "AC": 0.08,
    "GT": -0.15,
    "CC": -0.18,
    "TT": -0.12,
}

# Cas12a (5' TTTV PAM) PAM-proximal 5' seed and cleavage-region weights.
_CAS12A_SEED_WEIGHTS: dict[int, dict[str, float]] = {
    0: {"G": 0.20, "C": 0.15, "A": 0.05, "T": -0.25},
    1: {"C": 0.15, "A": 0.10, "G": 0.05, "T": -0.15},
    2: {"G": 0.12, "C": 0.08, "T": -0.10},
    3: {"C": 0.10, "A": 0.05, "T": -0.10},
    4: {"G": 0.10, "C": 0.08, "T": -0.08},
    5: {"C": 0.08, "A": 0.05, "T": -0.08},
    6: {"G": 0.08, "T": -0.08},
    7: {"C": 0.08, "T": -0.08},
}


@dataclass(frozen=True)
class _RawPamHit:
    spacer_seq: str
    pam_seq: str
    flank_5p: str
    flank_3p: str
    strand: Strand
    spacer_interval: CircularInterval
    pam_interval: CircularInterval
    protospacer_interval: CircularInterval
    cut_position: int
    cut_top: int
    cut_bottom: int
    overhang_bp: int


@dataclass(frozen=True)
class _WindowEntry:
    seq: str
    fwd_start: int
    strand: Strand


def _resolve_crispr_config_path(workspace_root: Path | None) -> Path:
    """Resolve `configs/features/crispr_elements.toml` checking workspace, env, repo, and bundled `_data`."""
    resolved = resolve_config_file(_CRISPR_CONFIG_REL, workspace_root=workspace_root)
    if resolved is not None:
        return resolved
    raise FileNotFoundError(
        f"CRISPR elements configuration `{_CRISPR_CONFIG_REL}` not found in workspace or repository configs/."
    )


def load_pam_presets(*, workspace_root: Path | None = None) -> dict[str, PamDefinition]:
    """Load `[[pams]]` definitions from `configs/features/crispr_elements.toml`."""
    cfg_path = _resolve_crispr_config_path(workspace_root)
    raw = tomllib.loads(cfg_path.read_text(encoding="utf-8"))
    entries = raw.get("pams")
    if not isinstance(entries, list):
        raise ValueError(f"Expected `[[pams]]` array in `{cfg_path}`.")

    presets: dict[str, PamDefinition] = {}
    for entry in entries:
        if not isinstance(entry, dict):
            continue
        payload = dict(entry)
        if "pattern" in payload:
            payload["pattern"] = str(payload["pattern"]).strip().upper().replace("U", "T")
        pam_def = PamDefinition.model_validate(payload)
        presets[pam_def.id] = pam_def
    if not presets:
        raise ValueError(f"No valid `[[pams]]` entries found in `{cfg_path}`.")
    return presets


def resolve_pam_definition(
    settings: SettingsModel,
    *,
    workspace_root: Path | None = None,
) -> PamDefinition:
    """Resolve effective `PamDefinition` from preset or `'custom'` plus explicit setting overrides."""
    key = settings.cas_system.strip()
    if key.lower() == "custom":
        assert settings.pam_pattern is not None
        side: PamSide = settings.pam_side or "3prime"
        spacer_len = settings.spacer_len if settings.spacer_len is not None else 20
        cut_offset = (
            settings.cut_offset_from_pam
            if settings.cut_offset_from_pam is not None
            else (-3 if side == "3prime" else 18)
        )
        overhang_bp = settings.overhang_bp if settings.overhang_bp is not None else 0
        return PamDefinition(
            id="custom",
            cas_system="custom",
            pattern=settings.pam_pattern,
            pam_side=side,
            spacer_len=spacer_len,
            cut_offset_from_pam=cut_offset,
            overhang_bp=overhang_bp,
            description="Custom IUPAC PAM specification.",
        )

    presets = load_pam_presets(workspace_root=workspace_root)
    by_lookup: dict[str, PamDefinition] = {}
    for pam in presets.values():
        by_lookup[pam.id.lower()] = pam
        by_lookup.setdefault(pam.cas_system.lower(), pam)
    if "cas12a_tttv" in by_lookup and "cas12a" not in by_lookup:
        by_lookup["cas12a"] = by_lookup["cas12a_tttv"]

    base = by_lookup.get(key.lower())
    if base is None:
        available = ", ".join(sorted(presets.keys()))
        raise ValueError(
            f"Unknown `cas_system` `{settings.cas_system}`. Available presets: {available}, or 'custom'."
        )

    updates: dict[str, object] = {}
    if settings.pam_pattern is not None:
        updates["pattern"] = settings.pam_pattern
    if settings.pam_side is not None:
        updates["pam_side"] = settings.pam_side
    if settings.spacer_len is not None:
        updates["spacer_len"] = settings.spacer_len
    if settings.cut_offset_from_pam is not None:
        updates["cut_offset_from_pam"] = settings.cut_offset_from_pam
    if settings.overhang_bp is not None:
        updates["overhang_bp"] = settings.overhang_bp

    return base.model_copy(update=updates) if updates else base


def match_iupac_window(window: str, motif: str) -> bool:
    """Return True if every base in `window` is an IUPAC subset of `motif`."""
    for base, code in zip(window, motif, strict=True):
        allowed_base = _IUPAC_BASES.get(base)
        allowed_code = _IUPAC_BASES.get(code)
        if allowed_base is None or allowed_code is None or not (allowed_base <= allowed_code):
            return False
    return True


def _normalize_dna_sequence(raw: str) -> str:
    cleaned = "".join(raw.split()).upper().replace("U", "T")
    if not cleaned:
        raise ValueError("Input nucleotide sequence must not be empty.")
    invalid = sorted({ch for ch in cleaned if ch not in _IUPAC_BASES})
    if invalid:
        raise ValueError(f"Sequence contains invalid IUPAC nucleotide character(s): {invalid}.")
    return cleaned


def _interval_from_start_len(
    start: int,
    length: int,
    seq_len: int,
    topology: Topology,
    strand: Strand,
) -> CircularInterval:
    if length == 0:
        pos = start % seq_len if (topology == "circular" and seq_len > 0) else start
        return CircularInterval(start=pos, end=pos, strand=strand)
    if topology == "linear":
        return CircularInterval(start=start, end=start + length, strand=strand)
    norm_start = start % seq_len
    if length == seq_len:
        if norm_start == 0:
            return CircularInterval(start=0, end=seq_len, strand=strand)
        return CircularInterval(start=norm_start, end=norm_start, strand=strand)
    raw_end = (norm_start + length) % seq_len
    end = seq_len if (raw_end == 0 and norm_start > 0) else raw_end
    return CircularInterval(start=norm_start, end=end, strand=strand)


def _rc_span_to_interval(
    r_start: int,
    span_len: int,
    seq_len: int,
    topology: Topology,
) -> CircularInterval:
    if topology == "linear":
        return CircularInterval(
            start=seq_len - (r_start + span_len),
            end=seq_len - r_start,
            strand=-1,
        )
    rs = r_start % seq_len
    if span_len == seq_len:
        pos = (seq_len - rs) % seq_len
        return CircularInterval(start=pos, end=seq_len if pos == 0 else pos, strand=-1)
    fwd_start = (seq_len - rs - span_len) % seq_len
    raw_end = (seq_len - rs) % seq_len
    fwd_end = seq_len if (raw_end == 0 and fwd_start > 0) else raw_end
    return CircularInterval(start=fwd_start, end=fwd_end, strand=-1)


def _map_cut_coord(pos: int, seq_len: int, topology: Topology) -> int:
    if topology == "circular":
        return pos % seq_len
    return max(0, min(seq_len, pos))


def _extract_flanks(
    seq: str,
    start: int,
    span_len: int,
    topology: Topology,
) -> tuple[str, str]:
    seq_len = len(seq)
    if topology == "circular":
        f5 = "".join(seq[(start - 4 + i) % seq_len] for i in range(4))
        f3 = "".join(seq[(start + span_len + i) % seq_len] for i in range(3))
        return f5, f3
    raw_5 = seq[max(0, start - 4) : start]
    f5 = raw_5.rjust(4, "N")
    raw_3 = seq[start + span_len : min(seq_len, start + span_len + 3)]
    f3 = raw_3.ljust(3, "N")
    return f5, f3


def _scan_pam_hits(
    seq: str,
    rc_seq: str,
    topology: Topology,
    pam_def: PamDefinition,
) -> list[_RawPamHit]:
    seq_len = len(seq)
    spacer_len = pam_def.spacer_len
    pam_len = len(pam_def.pattern)
    total_len = spacer_len + pam_len
    if seq_len < total_len:
        return []

    ext_fwd = seq + seq[: total_len - 1] if topology == "circular" else seq
    ext_rc = rc_seq + rc_seq[: total_len - 1] if topology == "circular" else rc_seq
    limit = seq_len if topology == "circular" else seq_len - total_len + 1

    hits: list[_RawPamHit] = []
    # Forward (+1) strand scan
    for pos in range(limit):
        window = ext_fwd[pos : pos + total_len]
        if pam_def.pam_side == "3prime":
            spacer_seq = window[:spacer_len]
            pam_seq = window[spacer_len:]
            if not match_iupac_window(pam_seq, pam_def.pattern):
                continue
            spacer_iv = _interval_from_start_len(pos, spacer_len, seq_len, topology, 1)
            pam_start = (pos + spacer_len) % seq_len if topology == "circular" else pos + spacer_len
            pam_iv = _interval_from_start_len(pam_start, pam_len, seq_len, topology, 1)
            cut_raw = pos + spacer_len + pam_def.cut_offset_from_pam
        else:
            pam_seq = window[:pam_len]
            spacer_seq = window[pam_len:]
            if not match_iupac_window(pam_seq, pam_def.pattern):
                continue
            pam_iv = _interval_from_start_len(pos, pam_len, seq_len, topology, 1)
            sp_start = (pos + pam_len) % seq_len if topology == "circular" else pos + pam_len
            spacer_iv = _interval_from_start_len(sp_start, spacer_len, seq_len, topology, 1)
            cut_raw = pos + pam_len + pam_def.cut_offset_from_pam

        proto_iv = _interval_from_start_len(pos, total_len, seq_len, topology, 1)
        cut_top = _map_cut_coord(cut_raw, seq_len, topology)
        cut_bottom = _map_cut_coord(cut_raw + pam_def.overhang_bp, seq_len, topology)
        flank_5p, flank_3p = _extract_flanks(seq, pos, total_len, topology)
        hits.append(
            _RawPamHit(
                spacer_seq=spacer_seq,
                pam_seq=pam_seq,
                flank_5p=flank_5p,
                flank_3p=flank_3p,
                strand=1,
                spacer_interval=spacer_iv,
                pam_interval=pam_iv,
                protospacer_interval=proto_iv,
                cut_position=cut_top,
                cut_top=cut_top,
                cut_bottom=cut_bottom,
                overhang_bp=pam_def.overhang_bp,
            )
        )

    # Reverse (-1) strand scan
    for r_pos in range(limit):
        window = ext_rc[r_pos : r_pos + total_len]
        if pam_def.pam_side == "3prime":
            spacer_seq = window[:spacer_len]
            pam_seq = window[spacer_len:]
            if not match_iupac_window(pam_seq, pam_def.pattern):
                continue
            spacer_iv = _rc_span_to_interval(r_pos, spacer_len, seq_len, topology)
            pam_iv = _rc_span_to_interval(r_pos + spacer_len, pam_len, seq_len, topology)
            r_cut = r_pos + spacer_len + pam_def.cut_offset_from_pam
        else:
            pam_seq = window[:pam_len]
            spacer_seq = window[pam_len:]
            if not match_iupac_window(pam_seq, pam_def.pattern):
                continue
            pam_iv = _rc_span_to_interval(r_pos, pam_len, seq_len, topology)
            spacer_iv = _rc_span_to_interval(r_pos + pam_len, spacer_len, seq_len, topology)
            r_cut = r_pos + pam_len + pam_def.cut_offset_from_pam

        proto_iv = _rc_span_to_interval(r_pos, total_len, seq_len, topology)
        cut_bottom = _map_cut_coord(seq_len - r_cut, seq_len, topology)
        cut_top = _map_cut_coord(seq_len - (r_cut + pam_def.overhang_bp), seq_len, topology)
        flank_5p, flank_3p = _extract_flanks(rc_seq, r_pos, total_len, topology)
        hits.append(
            _RawPamHit(
                spacer_seq=spacer_seq,
                pam_seq=pam_seq,
                flank_5p=flank_5p,
                flank_3p=flank_3p,
                strand=-1,
                spacer_interval=spacer_iv,
                pam_interval=pam_iv,
                protospacer_interval=proto_iv,
                cut_position=cut_bottom,
                cut_top=cut_top,
                cut_bottom=cut_bottom,
                overhang_bp=pam_def.overhang_bp,
            )
        )

    return hits


def _partition_chunks(length: int, parts: int) -> list[tuple[int, int]]:
    base, rem = divmod(length, parts)
    spans: list[tuple[int, int]] = []
    cursor = 0
    for idx in range(parts):
        step = base + (1 if idx < rem else 0)
        spans.append((cursor, cursor + step))
        cursor += step
    return spans


def _hamming_bounded(a: str, b: str, max_mm: int) -> int:
    mm = 0
    for ca, cb in zip(a, b, strict=True):
        if ca != cb:
            mm += 1
            if mm > max_mm:
                return mm
    return mm


class _LocalMismatchIndexer:
    """Exact pigeonhole-seed 0-3 bp mismatch index over both strands of the full sequence."""

    def __init__(
        self,
        seq: str,
        rc_seq: str,
        topology: Topology,
        spacer_len: int,
        max_mismatches: int,
        pam_flanked_sites: set[tuple[int, Strand]],
    ) -> None:
        self.spacer_len = spacer_len
        self.max_mismatches = max_mismatches
        self.pam_flanked_sites = pam_flanked_sites
        self.chunks = _partition_chunks(spacer_len, max_mismatches + 1)

        seq_len = len(seq)
        n_win = seq_len if topology == "circular" else max(0, seq_len - spacer_len + 1)
        ext_fwd = seq + seq[: spacer_len - 1] if topology == "circular" else seq
        ext_rc = rc_seq + rc_seq[: spacer_len - 1] if topology == "circular" else rc_seq

        self.concrete_windows: list[_WindowEntry] = []
        self.ambiguous_windows: list[_WindowEntry] = []
        self.seed_maps: dict[tuple[int, int], dict[str, list[int]]] = {
            chunk: defaultdict(list) for chunk in self.chunks
        }

        for pos in range(n_win):
            w_fwd = ext_fwd[pos : pos + spacer_len]
            self._register_window(_WindowEntry(seq=w_fwd, fwd_start=pos, strand=1))

            w_rc = ext_rc[pos : pos + spacer_len]
            fwd_start = (
                (seq_len - pos - spacer_len) % seq_len
                if topology == "circular"
                else seq_len - (pos + spacer_len)
            )
            self._register_window(_WindowEntry(seq=w_rc, fwd_start=fwd_start, strand=-1))

        self._cache: dict[str, tuple[list[tuple[int, Strand]], int, int, int, int]] = {}

    def _register_window(self, entry: _WindowEntry) -> None:
        if all(ch in _CONCRETE_BASES for ch in entry.seq):
            win_idx = len(self.concrete_windows)
            self.concrete_windows.append(entry)
            for start, end in self.chunks:
                self.seed_maps[(start, end)][entry.seq[start:end]].append(win_idx)
        else:
            self.ambiguous_windows.append(entry)

    def _query_sequence(
        self, spacer: str
    ) -> tuple[list[tuple[int, Strand]], int, int, int, int]:
        cached = self._cache.get(spacer)
        if cached is not None:
            return cached

        exact_hits: list[tuple[int, Strand]] = []
        mm1 = 0
        mm2 = 0
        mm3 = 0
        pam_mm_ge1 = 0

        spacer_concrete = all(ch in _CONCRETE_BASES for ch in spacer)
        if spacer_concrete:
            candidate_ids: set[int] = set()
            for chunk in self.chunks:
                start, end = chunk
                candidate_ids.update(self.seed_maps[chunk].get(spacer[start:end], ()))
            entries_to_scan = [
                *(self.concrete_windows[win_idx] for win_idx in candidate_ids),
                *self.ambiguous_windows,
            ]
        else:
            entries_to_scan = [*self.concrete_windows, *self.ambiguous_windows]

        for entry in entries_to_scan:
            dist = _hamming_bounded(spacer, entry.seq, self.max_mismatches)
            if dist > self.max_mismatches:
                continue
            if dist == 0:
                exact_hits.append((entry.fwd_start, entry.strand))
                continue
            if dist == 1:
                mm1 += 1
            elif dist == 2:
                mm2 += 1
            elif dist == 3:
                mm3 += 1
            if (entry.fwd_start, entry.strand) in self.pam_flanked_sites:
                pam_mm_ge1 += 1

        res = (exact_hits, mm1, mm2, mm3, pam_mm_ge1)
        self._cache[spacer] = res
        return res

    def count_for_candidate(
        self,
        spacer: str,
        self_start: int,
        self_strand: Strand,
    ) -> LocalMismatchCounts:
        """Compute exact and 1-3 bp mismatch counts for `(spacer, self_start, self_strand)`."""
        exact_hits, mm1, mm2, mm3, pam_mm_ge1 = self._query_sequence(spacer)
        exact_total = len(exact_hits)
        exact_off_list = [h for h in exact_hits if h != (self_start, self_strand)]
        exact_off = len(exact_off_list)
        pam_exact_off = sum(1 for h in exact_off_list if h in self.pam_flanked_sites)
        total_off = exact_off + mm1 + mm2 + mm3
        return LocalMismatchCounts(
            exact_total=max(1, exact_total),
            exact_off_targets=exact_off,
            mismatch_1=mm1,
            mismatch_2=mm2,
            mismatch_3=mm3,
            total_off_targets=total_off,
            pam_flanked_off_targets=pam_exact_off + pam_mm_ge1,
        )


def _calc_gc_fraction(seq: str) -> float:
    if not seq:
        return 0.0
    total = sum(_IUPAC_GC_WEIGHT.get(ch, 0.5) for ch in seq)
    return total / len(seq)


def _max_hairpin_stem_bp(seq: str, *, min_loop: int = 3) -> int:
    """Find the longest intramolecular Watson-Crick inverted-repeat stem inside `seq`."""
    n = len(seq)
    best = 0
    for i in range(n):
        for j in range(n - 1, i + min_loop, -1):
            stem = 0
            left = i
            right = j
            while right - left > min_loop:
                if _COMPLEMENT_PAIR.get(seq[left]) != seq[right]:
                    break
                stem += 1
                left += 1
                right -= 1
            if stem > best:
                best = stem
    return best


def _score_on_target(
    hit: _RawPamHit,
    pam_def: PamDefinition,
    settings: SettingsModel,
) -> tuple[float, float, bool]:
    """Compute Doench-inspired position-weighted + GC-balanced on-target score in `[0.0, 1.0]`."""
    spacer = hit.spacer_seq
    pam = hit.pam_seq
    k = len(spacer)

    z_seq = 0.0
    if pam_def.pam_side == "3prime":
        for idx, base in enumerate(spacer):
            dist_from_pam = k - 1 - idx
            pos_weights = _CAS9_SEED_WEIGHTS.get(dist_from_pam)
            if pos_weights is not None:
                z_seq += pos_weights.get(base, 0.0)
            distal_weights = _CAS9_DISTAL_WEIGHTS.get(idx)
            if distal_weights is not None:
                z_seq += distal_weights.get(base, 0.0)

        if pam:
            z_seq += {"C": 0.20, "G": 0.05, "A": -0.05, "T": -0.25}.get(pam[0], 0.0)
        if hit.flank_3p:
            z_seq += {"G": 0.20, "C": 0.10, "A": -0.05, "T": -0.20}.get(hit.flank_3p[0], 0.0)
        if hit.flank_5p:
            z_seq += {"A": 0.05, "C": 0.05, "T": -0.05}.get(hit.flank_5p[-1], 0.0)

        if k >= 2:
            z_seq += _CAS9_TERMINAL_DINUC_WEIGHTS.get(spacer[-2:], 0.0)
        if pam:
            z_seq += _CAS9_PAM_JUNCTION_DINUC_WEIGHTS.get(spacer[-1] + pam[0], 0.0)
            if hit.flank_3p:
                z_seq += {"GG": 0.10, "GT": -0.12}.get(pam[-1] + hit.flank_3p[0], 0.0)
        seed_seq = spacer[-min(8, k) :]
    else:
        for idx, base in enumerate(spacer):
            pos_weights = _CAS12A_SEED_WEIGHTS.get(idx)
            if pos_weights is not None:
                z_seq += pos_weights.get(base, 0.0)
        for cut_idx in (17, 18, 22):
            if cut_idx < k:
                z_seq += {"G": 0.12, "C": 0.08, "T": -0.10}.get(spacer[cut_idx], 0.0)
        if pam:
            z_seq += {"C": 0.25, "A": 0.10, "G": 0.05}.get(pam[-1], 0.0)
            z_seq += {"CG": 0.15, "CC": 0.10, "TT": -0.15}.get(pam[-1] + spacer[0], 0.0)
        seed_seq = spacer[: min(8, k)]

    gc_frac = _calc_gc_fraction(spacer)
    gc_in_range = settings.gc_min <= gc_frac <= settings.gc_max
    if gc_in_range:
        z_gc = 0.20 - 1.2 * ((gc_frac - 0.50) ** 2)
    else:
        dist_out = max(settings.gc_min - gc_frac, gc_frac - settings.gc_max, 0.0)
        z_gc = -0.75 - 3.5 * dist_out

    seed_gc = _calc_gc_fraction(seed_seq)
    z_seed = 0.10 if (0.25 <= seed_gc <= 0.75) else -0.20

    z_total = 0.10 + z_seq + z_gc + z_seed
    on_target = 1.0 / (1.0 + math.exp(-max(-20.0, min(20.0, z_total))))
    return on_target, gc_frac, gc_in_range


def _build_annealed_oligos(
    spacer: str,
    pam_def: PamDefinition,
    settings: SettingsModel,
) -> AnnealedOligoPair:
    default_fwd, default_rev, enzyme_site = _CLONING_SPECS[settings.cloning_enzyme]
    fwd_ov = (
        settings.cloning_fwd_overhang
        if settings.cloning_fwd_overhang is not None
        else default_fwd
    )
    rev_ov = (
        settings.cloning_rev_overhang
        if settings.cloning_rev_overhang is not None
        else default_rev
    )

    allow_u6_g = (
        settings.cloning_enzyme != "none"
        and pam_def.pam_side == "3prime"
        and not fwd_ov.endswith("G")
    )
    u6_g_prepended = bool(allow_u6_g and settings.prepend_u6_g and not spacer.startswith("G"))

    if u6_g_prepended:
        core_fwd = f"G{spacer}"
        core_rev = f"{reverse_complement(spacer, molecule='DNA')}C"
    else:
        core_fwd = spacer
        core_rev = reverse_complement(spacer, molecule="DNA")

    has_internal_site = False
    if enzyme_site is not None:
        rc_site = reverse_complement(enzyme_site, molecule="DNA")
        junction_prefix = "G" if (fwd_ov.endswith("G") and not u6_g_prepended) else ""
        cloned_insert = f"{junction_prefix}{core_fwd}"
        has_internal_site = (enzyme_site in cloned_insert) or (rc_site in cloned_insert)

    return AnnealedOligoPair(
        enzyme=settings.cloning_enzyme,
        fwd_overhang=fwd_ov,
        rev_overhang=rev_ov,
        u6_g_prepended=u6_g_prepended,
        forward_oligo=f"{fwd_ov}{core_fwd}",
        reverse_oligo=f"{rev_ov}{core_rev}",
        annealed_duplex_bp=len(core_fwd),
        has_internal_site=has_internal_site,
    )


def _build_hdr_arms(
    seq: str,
    topology: Topology,
    cut_position: int,
    hdr_arm_bp: int,
) -> HdrArms:
    seq_len = len(seq)
    if topology == "linear":
        left_start = max(0, cut_position - hdr_arm_bp)
        left_iv = CircularInterval(start=left_start, end=cut_position, strand=1)
        right_end = min(seq_len, cut_position + hdr_arm_bp)
        right_iv = CircularInterval(start=cut_position, end=right_end, strand=1)
    else:
        eff_arm = min(hdr_arm_bp, max(0, seq_len - 1))
        if eff_arm == 0:
            left_iv = CircularInterval(start=cut_position, end=cut_position, strand=1)
        else:
            left_start = (cut_position - eff_arm) % seq_len
            left_end = seq_len if (cut_position == 0 and left_start > 0) else cut_position
            left_iv = CircularInterval(start=left_start, end=left_end, strand=1)
        right_iv = _interval_from_start_len(cut_position, eff_arm, seq_len, "circular", 1)

    left_seq = left_iv.extract(seq, topology, orient_by_strand=False)
    right_seq = right_iv.extract(seq, topology, orient_by_strand=False)
    return HdrArms(
        requested_arm_bp=hdr_arm_bp,
        left_interval=left_iv,
        right_interval=right_iv,
        left_length_bp=len(left_seq),
        right_length_bp=len(right_seq),
        left_sequence=left_seq,
        right_sequence=right_seq,
        wraps_origin=(left_iv.spans_origin() or right_iv.spans_origin()),
    )


def _load_target_sequence(
    inp: InputModel,
    ctx: ActionContext,
) -> tuple[SequenceRecord | None, str, str, Topology]:
    base_record: SequenceRecord | None = None
    if inp.record is not None:
        base_record = inp.record.model_copy(deep=True)
        if base_record.molecule == "PROTEIN":
            raise ValueError("`crispr_design` requires a DNA or RNA sequence, got PROTEIN.")
        seq = _normalize_dna_sequence(base_record.sequence_str())
        topology: Topology = inp.topology or base_record.topology
        if topology != base_record.topology:
            base_record = base_record.model_copy(update={"topology": topology})
        return base_record, base_record.id, seq, topology

    if inp.input_path is not None:
        base_record = load_sequence(resolve_tool_input_path(inp.input_path, ctx))
        if base_record.molecule == "PROTEIN":
            raise ValueError("`crispr_design` requires a DNA or RNA sequence, got PROTEIN.")
        seq = _normalize_dna_sequence(base_record.sequence_str())
        topology = inp.topology or base_record.topology
        if topology != base_record.topology:
            base_record = base_record.model_copy(update={"topology": topology})
        return base_record, base_record.id, seq, topology

    if inp.sequence is not None:
        seq = _normalize_dna_sequence(inp.sequence)
        topology = inp.topology or "linear"
        return None, "crispr_target", seq, topology

    raise ValueError("Provide `record`, `input_path`, or `sequence` to `crispr_design`.")


def _build_annotated_record(
    base_record: SequenceRecord | None,
    *,
    record_id: str,
    seq: str,
    topology: Topology,
    candidates: list[GuideCandidate],
    pam_def: PamDefinition,
    settings: SettingsModel,
    inp: InputModel,
) -> SequenceRecord:
    record = base_record or SequenceRecord.from_sequence(
        seq,
        id=record_id,
        name=record_id,
        molecule="DNA",
        topology=topology,
    )
    if inp.annotate_top_n <= 0 or not candidates:
        return record

    used_ids = {f.id for f in record.current.features}
    fwd_ops: list[dict[str, object]] = []
    idx = 1
    for cand in candidates[: inp.annotate_top_n]:
        while f"grna_{idx}" in used_ids:
            idx += 1
        fid = f"grna_{idx}"
        used_ids.add(fid)
        idx += 1
        feat = Feature(
            id=fid,
            start=cand.interval.start,
            end=cand.interval.end,
            strand=cand.strand,
            type="misc_RNA",
            label=f"gRNA_{cand.rank}_{pam_def.id}",
            color="#10B981" if cand.qc_passed else "#F59E0B",
            qualifiers={
                "rank": cand.rank,
                "spacer": cand.sequence,
                "pam": cand.pam,
                "score": cand.score,
                "cas_system": pam_def.id,
                "cut_position": cand.cut_position,
                "cloning_enzyme": settings.cloning_enzyme,
            },
        )
        fwd_ops.append({"feat_add": feat.model_dump(mode="json")})

    return record_operation(
        record,
        tool="crispr_design",
        fwd=fwd_ops,
        actor=inp.actor,
        params={
            "cas_system": pam_def.id,
            "pam_pattern": pam_def.pattern,
            "cloning_enzyme": settings.cloning_enzyme,
            "annotated_guides": len(fwd_ops),
        },
    )


def _save_output(out: OutputModel, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    suffix = path.suffix.lower()
    if suffix == ".json":
        payload = json.loads(canonical_json_dumps(out.model_dump(mode="json")))
        path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        return path
    if suffix in {".tsv", ".csv"}:
        delimiter = "\t" if suffix == ".tsv" else ","
        fieldnames = [
            "rank",
            "id",
            "start",
            "end",
            "strand",
            "sequence",
            "pam",
            "cut_position",
            "score",
            "on_target_score",
            "specificity_score",
            "gc_fraction",
            "has_poly_t",
            "has_internal_cloning_site",
            "qc_passed",
            "exact_total",
            "exact_off_targets",
            "mismatch_1",
            "mismatch_2",
            "mismatch_3",
            "forward_oligo",
            "reverse_oligo",
            "left_hdr_start",
            "left_hdr_end",
            "right_hdr_start",
            "right_hdr_end",
        ]
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter=delimiter)
            writer.writeheader()
            for cand in out.candidates:
                writer.writerow(
                    {
                        "rank": cand.rank,
                        "id": cand.id,
                        "start": cand.interval.start,
                        "end": cand.interval.end,
                        "strand": cand.strand,
                        "sequence": cand.sequence,
                        "pam": cand.pam,
                        "cut_position": cand.cut_position,
                        "score": cand.score,
                        "on_target_score": cand.on_target_score,
                        "specificity_score": cand.specificity_score,
                        "gc_fraction": cand.gc_fraction,
                        "has_poly_t": cand.has_poly_t,
                        "has_internal_cloning_site": cand.has_internal_cloning_site,
                        "qc_passed": cand.qc_passed,
                        "exact_total": cand.mismatches.exact_total,
                        "exact_off_targets": cand.mismatches.exact_off_targets,
                        "mismatch_1": cand.mismatches.mismatch_1,
                        "mismatch_2": cand.mismatches.mismatch_2,
                        "mismatch_3": cand.mismatches.mismatch_3,
                        "forward_oligo": cand.oligos.forward_oligo,
                        "reverse_oligo": cand.oligos.reverse_oligo,
                        "left_hdr_start": cand.hdr_arms.left_interval.start,
                        "left_hdr_end": cand.hdr_arms.left_interval.end,
                        "right_hdr_start": cand.hdr_arms.right_interval.start,
                        "right_hdr_end": cand.hdr_arms.right_interval.end,
                    }
                )
        return path

    if out.record is None:
        raise ValueError("Cannot save sequence file without a materialized SequenceRecord.")
    return save_sequence(out.record, path)


def execute(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> OutputModel:
    """Scan DNA for Cas PAM sites, rank spacers, check mismatches, design oligos, and extract HDR arms."""
    base_record, record_id, seq, topology = _load_target_sequence(inp, ctx)
    seq_len = len(seq)
    pam_def = resolve_pam_definition(settings, workspace_root=ctx.workspace_root)

    target_iv: CircularInterval | None = None
    if inp.target_start is not None and inp.target_end is not None:
        target_iv = CircularInterval(start=inp.target_start, end=inp.target_end, strand=1)
        # Validate target interval against sequence length and topology.
        target_iv.length(seq_len, topology)

    warnings: list[str] = []
    total_motif_len = pam_def.spacer_len + len(pam_def.pattern)
    if seq_len < total_motif_len:
        warnings.append(
            f"Sequence length ({seq_len} bp) is shorter than spacer + PAM motif ({total_motif_len} bp)."
        )

    if settings.hdr_arm_bp > 0 and (
        (topology == "circular" and settings.hdr_arm_bp >= seq_len)
        or (topology == "linear" and seq_len < 2 * settings.hdr_arm_bp)
    ):
        warnings.append(
            f"Requested `hdr_arm_bp` ({settings.hdr_arm_bp} bp) exceeds available flanking sequence "
            f"bounds on {seq_len} bp {topology} template; extracted arms are clamped deterministically."
        )

    rc_seq = reverse_complement(seq, molecule="DNA")
    all_hits = _scan_pam_hits(seq, rc_seq, topology, pam_def)
    pam_flanked_sites = {(h.spacer_interval.start, h.strand) for h in all_hits}

    if target_iv is not None:
        selected_hits = [h for h in all_hits if target_iv.contains(h.cut_position, seq_len, topology)]
    else:
        selected_hits = all_hits

    mismatch_index = _LocalMismatchIndexer(
        seq=seq,
        rc_seq=rc_seq,
        topology=topology,
        spacer_len=pam_def.spacer_len,
        max_mismatches=settings.max_mismatches,
        pam_flanked_sites=pam_flanked_sites,
    )

    scored_candidates: list[GuideCandidate] = []
    for hit in selected_hits:
        spacer = hit.spacer_seq
        on_target, gc_frac, gc_in_range = _score_on_target(hit, pam_def, settings)
        has_poly_t = "TTTT" in spacer
        has_non_t_homo = any((base * 4) in spacer for base in ("A", "C", "G"))
        has_homopolymer = has_poly_t or has_non_t_homo
        hairpin_stem = _max_hairpin_stem_bp(spacer)
        oligos = _build_annealed_oligos(spacer, pam_def, settings)
        mm_counts = mismatch_index.count_for_candidate(spacer, hit.spacer_interval.start, hit.strand)

        qc_reasons: list[str] = []
        qc_mult = 1.0
        if not gc_in_range:
            qc_reasons.append(
                f"GC fraction {gc_frac:.2f} outside [{settings.gc_min:.2f}, {settings.gc_max:.2f}]"
            )
            qc_mult *= 0.50
        if settings.avoid_poly_t and has_poly_t:
            qc_reasons.append("Contains Pol III terminator poly-T tract (TTTT)")
            qc_mult *= 0.30
        if has_non_t_homo:
            qc_mult *= 0.90
        if oligos.has_internal_site:
            qc_reasons.append(
                f"Contains internal {settings.cloning_enzyme} cloning restriction site"
            )
            qc_mult *= 0.35
        if hairpin_stem >= 5:
            qc_reasons.append(f"Intramolecular hairpin stem ({hairpin_stem} bp)")
            qc_mult *= 0.80
        if any(ch not in _CONCRETE_BASES for ch in spacer):
            qc_reasons.append("Spacer contains ambiguous IUPAC base(s)")
            qc_mult *= 0.70

        qc_passed = gc_in_range and (not (settings.avoid_poly_t and has_poly_t)) and (not oligos.has_internal_site)
        if settings.require_qc_pass and not qc_passed:
            continue

        spec_denom = (
            1.0
            + 0.80 * mm_counts.exact_off_targets
            + 0.35 * mm_counts.mismatch_1
            + 0.12 * mm_counts.mismatch_2
            + 0.03 * mm_counts.mismatch_3
        )
        specificity = 1.0 / spec_denom
        combined_score = round(min(1.0, max(0.0, on_target * qc_mult * specificity)), 6)

        hdr_arms = _build_hdr_arms(seq, topology, hit.cut_position, settings.hdr_arm_bp)

        scored_candidates.append(
            GuideCandidate(
                rank=0,
                id="",
                sequence=spacer,
                rna_sequence=spacer.replace("T", "U"),
                pam=hit.pam_seq,
                strand=hit.strand,
                interval=hit.spacer_interval,
                pam_interval=hit.pam_interval,
                protospacer_interval=hit.protospacer_interval,
                wraps_origin=(hit.spacer_interval.spans_origin() or hit.pam_interval.spans_origin()),
                cut_position=hit.cut_position,
                cut_top=hit.cut_top,
                cut_bottom=hit.cut_bottom,
                overhang_bp=hit.overhang_bp,
                score=combined_score,
                on_target_score=round(on_target, 6),
                specificity_score=round(specificity, 6),
                gc_fraction=round(gc_frac, 4),
                gc_percent=round(gc_frac * 100.0, 2),
                gc_in_range=gc_in_range,
                has_poly_t=has_poly_t,
                has_homopolymer=has_homopolymer,
                max_hairpin_stem_bp=hairpin_stem,
                has_internal_cloning_site=oligos.has_internal_site,
                qc_passed=qc_passed,
                qc_reasons=qc_reasons,
                mismatches=mm_counts,
                oligos=oligos,
                hdr_arms=hdr_arms,
            )
        )

    scored_candidates.sort(key=lambda c: (-c.score, c.interval.start, c.strand, c.sequence))
    total_found = len(scored_candidates)
    limited = scored_candidates[: settings.max_candidates]
    ranked = [
        cand.model_copy(update={"rank": idx + 1, "id": f"grna_{idx + 1}"})
        for idx, cand in enumerate(limited)
    ]

    if total_found == 0:
        warnings.append(
            f"No matching `{pam_def.id}` (`{pam_def.pattern}`) guide candidates found."
        )

    needs_seq_save = (
        inp.output_path is not None
        and inp.output_path.suffix.lower() not in {".json", ".tsv", ".csv"}
    )
    out_record: SequenceRecord | None = None
    if base_record is not None or needs_seq_save:
        out_record = _build_annotated_record(
            base_record,
            record_id=record_id,
            seq=seq,
            topology=topology,
            candidates=ranked,
            pam_def=pam_def,
            settings=settings,
            inp=inp,
        )

    out = OutputModel(
        record_id=record_id,
        topology=topology,
        sequence_length=seq_len,
        cas_system=pam_def.id,
        pam_pattern=pam_def.pattern,
        pam_side=pam_def.pam_side,
        spacer_len=pam_def.spacer_len,
        cloning_enzyme=settings.cloning_enzyme,
        total_candidates_found=total_found,
        qc_passed_count=sum(1 for c in ranked if c.qc_passed),
        candidates=ranked,
        best_candidate=ranked[0] if ranked else None,
        record=out_record,
        output_path=None,
        warnings=warnings,
    )

    if inp.output_path is not None:
        saved = _save_output(out, resolve_tool_output_path(inp.output_path, ctx))
        out = out.model_copy(update={"output_path": saved})

    return out


SPEC: ActionSpec[InputModel, SettingsModel, OutputModel] = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
