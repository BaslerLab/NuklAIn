"""K-mer seed indexing, banded alignment, IUPAC scan, and 6-frame matching for `annotate`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import math
import tomllib
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from nuklain.model import MoleculeType, Strand, Topology, reverse_complement
from nuklain.resources import resolve_config_file
from nuklain.tools.translate.codon_tables import get_genetic_code

MatchChannelLiteral = Literal["dna", "iupac", "protein", "dna+protein"]

_CONCRETE_BASES = frozenset("ACGT")
_IUPAC_BITMASK: dict[str, int] = {
    "A": 0b0001,
    "C": 0b0010,
    "G": 0b0100,
    "T": 0b1000,
    "U": 0b1000,
    "R": 0b0101,  # A or G
    "Y": 0b1010,  # C or T
    "S": 0b0110,  # G or C
    "W": 0b1001,  # A or T
    "K": 0b1100,  # G or T
    "M": 0b0011,  # A or C
    "B": 0b1110,  # C, G, T
    "D": 0b1101,  # A, G, T
    "H": 0b1011,  # A, C, T
    "V": 0b0111,  # A, C, G
    "N": 0b1111,
}
_PROTEIN_ONLY_CHARS = frozenset("EFILPQZJO*")
_CODON_DICT: dict[str, str] | None = None


def _get_codon_dict() -> dict[str, str]:
    global _CODON_DICT
    if _CODON_DICT is None:
        table = get_genetic_code(1)
        _CODON_DICT = {
            a + b + c: table.translate_codon(a + b + c)
            for a in "ACGT"
            for b in "ACGT"
            for c in "ACGT"
        }
    return _CODON_DICT


def _translate_frame_fast(dna: str, start_offset: int, length_limit: int) -> str:
    """Translate `dna[start_offset:length_limit]` in reading frame with standard genetic code."""
    codon_map = _get_codon_dict()
    table = get_genetic_code(1)
    end_limit = length_limit - ((length_limit - start_offset) % 3)
    out: list[str] = []
    for pos in range(start_offset, end_limit, 3):
        codon = dna[pos : pos + 3]
        aa = codon_map.get(codon)
        if aa is None:
            aa = table.translate_codon(codon)
        out.append(aa)
    return "".join(out)


@dataclass(frozen=True)
class LibraryPart:
    """Single canonical or custom sequence feature template loaded for annotation."""

    id: str
    label: str
    type: str
    seq: str
    protein_seq: str
    color: str | None
    is_coding: bool
    is_iupac: bool
    library: str


@dataclass(frozen=True)
class CandidateMatch:
    """Raw or merged interval match produced before `AnnotationHit` assembly."""

    part: LibraryPart
    start: int
    end: int
    strand: Strand
    length_bp: int
    wraps_origin: bool
    identity: float
    coverage: float
    score: float
    mismatches: int
    gaps: int
    matched_via: MatchChannelLiteral


def _normalize_dna_pattern(raw: str) -> str:
    return "".join(ch for ch in raw.upper().replace("U", "T") if ch.isalpha())


def _normalize_protein(raw: str) -> str:
    cleaned = "".join(ch for ch in raw.upper() if ch.isalpha() or ch == "*")
    return cleaned.rstrip("*")


def _resolve_library_file(ref: str, workspace_root: Path) -> Path:
    """Resolve library name under `configs/features/` (workspace first, repo fallback) or path."""
    candidate_path = Path(ref)
    if candidate_path.is_absolute():
        if candidate_path.is_file():
            return candidate_path
        raise FileNotFoundError(f"Feature library file not found: {candidate_path}")

    if "/" in ref or "\\" in ref or candidate_path.suffix.lower() in {
        ".toml",
        ".fa",
        ".fasta",
        ".fna",
        ".faa",
    }:
        ws_direct = workspace_root / candidate_path
        if ws_direct.is_file():
            return ws_direct
        if candidate_path.is_file():
            return candidate_path
        resolved_direct = resolve_config_file(
            candidate_path, workspace_root=workspace_root, env_var=None
        )
        if resolved_direct is not None:
            return resolved_direct
        raise FileNotFoundError(f"Feature library file not found: {ref!r}")

    stem = ref[:-5] if ref.endswith(".toml") else ref
    rel_toml = Path("configs") / "features" / f"{stem}.toml"
    resolved_toml = resolve_config_file(rel_toml, workspace_root=workspace_root)
    if resolved_toml is not None:
        return resolved_toml

    for ext in (".fasta", ".fa", ".fna", ".faa"):
        rel_fa = Path("configs") / "features" / f"{stem}{ext}"
        resolved_fa = resolve_config_file(rel_fa, workspace_root=workspace_root)
        if resolved_fa is not None:
            return resolved_fa

    raise FileNotFoundError(f"Feature library not found: {ref!r}")


def _part_from_toml_entry(entry_id: str, entry: dict[str, object], lib_name: str) -> LibraryPart | None:
    raw_seq = str(entry.get("seq") or entry.get("pattern") or "")
    nt_seq = _normalize_dna_pattern(raw_seq)
    prot_seq = _normalize_protein(str(entry.get("protein_seq") or ""))
    is_coding = bool(entry.get("is_coding", False)) or bool(prot_seq)

    if is_coding and not prot_seq and len(nt_seq) >= 9 and all(ch in _CONCRETE_BASES for ch in nt_seq):
        prot_seq = _translate_frame_fast(nt_seq, 0, len(nt_seq)).rstrip("*")

    if not nt_seq and not prot_seq:
        return None

    is_iupac = any(ch not in _CONCRETE_BASES for ch in nt_seq)
    color_val = entry.get("color")
    return LibraryPart(
        id=entry_id,
        label=str(entry.get("label") or entry_id),
        type=str(entry.get("type") or "misc_feature"),
        seq=nt_seq,
        protein_seq=prot_seq,
        color=str(color_val) if color_val is not None else None,
        is_coding=is_coding,
        is_iupac=is_iupac,
        library=lib_name,
    )


def _parse_toml_library(path: Path) -> list[LibraryPart]:
    data = tomllib.loads(path.read_text(encoding="utf-8"))
    lib_name = str(data.get("library_id") or path.stem)
    parts: list[LibraryPart] = []

    raw_features = data.get("features")
    if isinstance(raw_features, list):
        for item in raw_features:
            if not isinstance(item, dict):
                continue
            item_id = str(item.get("id") or item.get("label") or "")
            if not item_id:
                continue
            part = _part_from_toml_entry(item_id, item, lib_name)
            if part is not None:
                parts.append(part)
        return parts

    if isinstance(raw_features, dict):
        for item_id, item in raw_features.items():
            if not isinstance(item, dict):
                continue
            part = _part_from_toml_entry(str(item_id), item, lib_name)
            if part is not None:
                parts.append(part)
        return parts

    for key, val in data.items():
        if key in {"schema", "library_id", "description", "pams"}:
            continue
        if isinstance(val, dict):
            part = _part_from_toml_entry(str(val.get("id") or key), val, lib_name)
            if part is not None:
                parts.append(part)
        elif isinstance(val, list):
            for item in val:
                if isinstance(item, dict) and item.get("id"):
                    part = _part_from_toml_entry(str(item["id"]), item, lib_name)
                    if part is not None:
                        parts.append(part)
    return parts


def _parse_fasta_library(path: Path) -> list[LibraryPart]:
    """Parse FASTA nucleotide or protein motif library without rejecting IUPAC/AA letters."""
    text = path.read_text(encoding="utf-8")
    lib_name = path.stem
    is_faa = path.suffix.lower() == ".faa"
    parts: list[LibraryPart] = []
    cur_header: str | None = None
    cur_chunks: list[str] = []

    def _flush() -> None:
        if cur_header is None:
            return
        raw = "".join(cur_chunks).strip()
        if not raw:
            return
        tokens = cur_header.split(maxsplit=1)
        part_id = tokens[0]
        label = tokens[1] if len(tokens) > 1 and tokens[1].strip() else part_id
        upper_raw = "".join(ch for ch in raw.upper() if not ch.isspace())
        looks_protein = is_faa or any(ch in _PROTEIN_ONLY_CHARS for ch in upper_raw)
        if looks_protein:
            prot = _normalize_protein(upper_raw)
            if prot:
                parts.append(
                    LibraryPart(
                        id=part_id,
                        label=label,
                        type="CDS",
                        seq="",
                        protein_seq=prot,
                        color="#3B82F6",
                        is_coding=True,
                        is_iupac=False,
                        library=lib_name,
                    )
                )
        else:
            nt_seq = _normalize_dna_pattern(upper_raw)
            if nt_seq:
                is_iupac = any(ch not in _CONCRETE_BASES for ch in nt_seq)
                parts.append(
                    LibraryPart(
                        id=part_id,
                        label=label,
                        type="misc_feature",
                        seq=nt_seq,
                        protein_seq="",
                        color=None,
                        is_coding=False,
                        is_iupac=is_iupac,
                        library=lib_name,
                    )
                )

    for line in text.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith(";"):
            continue
        if stripped.startswith(">"):
            _flush()
            cur_header = stripped[1:].strip()
            cur_chunks = []
        else:
            cur_chunks.append(stripped)
    _flush()
    return parts


def load_feature_libraries(
    feature_libraries: list[str],
    workspace_root: Path,
    custom_library_path: Path | None = None,
) -> tuple[list[str], list[LibraryPart]]:
    """Load and deduplicate ordered feature libraries from configs and custom files."""
    resolved_paths: list[Path] = []
    loaded_names: list[str] = []
    seen_paths: set[Path] = set()

    for lib_ref in feature_libraries:
        path = _resolve_library_file(lib_ref, workspace_root).resolve()
        if path not in seen_paths:
            seen_paths.add(path)
            resolved_paths.append(path)
            loaded_names.append(lib_ref)

    if custom_library_path is not None:
        custom_candidate = custom_library_path
        if not custom_candidate.is_absolute() and not custom_candidate.is_file():
            custom_candidate = workspace_root / custom_candidate
        if not custom_candidate.is_file():
            raise FileNotFoundError(f"Custom feature library not found: {custom_library_path}")
        resolved_custom = custom_candidate.resolve()
        if resolved_custom not in seen_paths:
            seen_paths.add(resolved_custom)
            resolved_paths.append(resolved_custom)
            loaded_names.append(str(custom_library_path))

    parts_by_id: dict[str, LibraryPart] = {}
    for path in resolved_paths:
        if path.suffix.lower() == ".toml":
            loaded_parts = _parse_toml_library(path)
        else:
            loaded_parts = _parse_fasta_library(path)
        for part in loaded_parts:
            parts_by_id[part.id] = part

    return loaded_names, list(parts_by_id.values())


def _canonical_interval(start_mod: int, span_len: int, seq_len: int) -> tuple[int, int, bool]:
    """Convert `[start_mod, start_mod + span_len)` modulo `seq_len` into `[start, end)` bounds."""
    if span_len >= seq_len:
        return 0, seq_len, False
    start = start_mod % seq_len
    raw_end = (start + span_len) % seq_len
    end = seq_len if raw_end == 0 else raw_end
    wraps_origin = start > end
    return start, end, wraps_origin


def _forward_interval_from_rev(
    r_start_mod: int,
    span_len: int,
    seq_len: int,
) -> tuple[int, int, bool]:
    """Map reverse-complement coordinates `[r_start_mod, r_start_mod + span_len)` to forward `[start, end)`."""
    if span_len >= seq_len:
        return 0, seq_len, False
    fwd_start = (2 * seq_len - r_start_mod - span_len) % seq_len
    raw_end = (fwd_start + span_len) % seq_len
    fwd_end = seq_len if raw_end == 0 else raw_end
    wraps_origin = fwd_start > fwd_end
    return fwd_start, fwd_end, wraps_origin


def _intervals_overlap(
    a_start: int,
    a_end: int,
    b_start: int,
    b_end: int,
    seq_len: int,
) -> bool:
    """Return True if circular/linear half-open intervals `[a_start, a_end)` and `[b_start, b_end)` share >=1 nt."""
    segs_a = [(a_start, a_end)] if a_start <= a_end else [(a_start, seq_len), (0, a_end)]
    segs_b = [(b_start, b_end)] if b_start <= b_end else [(b_start, seq_len), (0, b_end)]
    for sa, ea in segs_a:
        for sb, eb in segs_b:
            if max(sa, sb) < min(ea, eb):
                return True
    return False


def _overlap_bp(
    a_start: int,
    a_end: int,
    b_start: int,
    b_end: int,
    seq_len: int,
) -> int:
    segs_a = [(a_start, a_end)] if a_start <= a_end else [(a_start, seq_len), (0, a_end)]
    segs_b = [(b_start, b_end)] if b_start <= b_end else [(b_start, seq_len), (0, b_end)]
    total = 0
    for sa, ea in segs_a:
        for sb, eb in segs_b:
            if max(sa, sb) < min(ea, eb):
                total += min(ea, eb) - max(sa, sb)
    return total


def _build_kmer_index(seq: str, k: int, max_start: int) -> dict[str, list[int]]:
    index: dict[str, list[int]] = defaultdict(list)
    for pos in range(0, max_start):
        kmer = seq[pos : pos + k]
        if len(kmer) == k:
            index[kmer].append(pos)
    return index


def _ungapped_local_segment(
    target: str,
    query: str,
    t_offset: int,
) -> tuple[int, int, int, int, int, int] | None:
    """Find highest-scoring ungapped local alignment along diagonal `t_pos - q_pos == t_offset`.

    Returns `(q_start, q_end, t_start, t_end, matches, mismatches)` or None.
    """
    m = len(query)
    n = len(target)
    q_lo = max(0, -t_offset)
    q_hi = min(m, n - t_offset)
    if q_hi <= q_lo:
        return None

    # Fast exact full-length check
    t_lo = t_offset + q_lo
    t_hi = t_offset + q_hi
    if q_hi - q_lo == m and target[t_lo:t_hi] == query:
        return 0, m, t_lo, t_hi, m, 0

    best_score = 0
    best_s = q_lo
    best_e = q_lo
    cur_score = 0
    cur_s = q_lo

    for qi in range(q_lo, q_hi):
        delta = 2 if target[t_offset + qi] == query[qi] else -3
        if cur_score + delta <= 0:
            cur_score = 0
            cur_s = qi + 1
        else:
            cur_score += delta
            if cur_score > best_score:
                best_score = cur_score
                best_s = cur_s
                best_e = qi + 1

    if best_e <= best_s:
        return None

    matches = 0
    mismatches = 0
    for qi in range(best_s, best_e):
        if target[t_offset + qi] == query[qi]:
            matches += 1
        else:
            mismatches += 1
    return best_s, best_e, t_offset + best_s, t_offset + best_e, matches, mismatches


def _banded_smith_waterman(
    target: str,
    query: str,
    d0: int,
    band: int,
) -> tuple[int, int, int, int, int, int, int] | None:
    """Local Smith-Waterman restricted to `| (t_idx - q_idx) - d0 | <= band`.

    Returns `(q_start, q_end, t_start, t_end, matches, mismatches, gaps)` or None.
    """
    m = len(query)
    n = len(target)
    match_sc = 2
    mismatch_sc = -3
    gap_sc = -4

    width = 2 * band + 1
    scores: list[list[int]] = [[0] * width for _ in range(m + 1)]
    # Trace codes: 0=stop, 1=diag, 2=up(del in target / query advance), 3=left(ins in target / target advance)
    trace: list[list[int]] = [[0] * width for _ in range(m + 1)]

    best_score = 0
    best_i = 0
    best_j = 0

    for i in range(1, m + 1):
        qi = query[i - 1]
        row_sc = scores[i]
        row_tr = trace[i]
        prev_row_sc = scores[i - 1]

        j_min = max(1, i + d0 - band)
        j_max = min(n, i + d0 + band)
        if j_min > j_max:
            continue

        for j in range(j_min, j_max + 1):
            col = j - (i + d0) + band
            # Diagonal transition: (i-1, j-1) has same offset relative to (i-1 + d0)
            sub = match_sc if target[j - 1] == qi else mismatch_sc
            diag_val = prev_row_sc[col] + sub

            # Up transition: (i-1, j) has offset col + 1 in row i-1
            up_val = (prev_row_sc[col + 1] + gap_sc) if (col + 1 < width) else 0

            # Left transition: (i, j-1) has offset col - 1 in row i
            left_val = (row_sc[col - 1] + gap_sc) if (col - 1 >= 0) else 0

            cell_score = 0
            cell_trace = 0
            if diag_val > cell_score:
                cell_score = diag_val
                cell_trace = 1
            if up_val > cell_score:
                cell_score = up_val
                cell_trace = 2
            if left_val > cell_score:
                cell_score = left_val
                cell_trace = 3

            row_sc[col] = cell_score
            row_tr[col] = cell_trace
            if cell_score > best_score:
                best_score = cell_score
                best_i = i
                best_j = j

    if best_score <= 0:
        return None

    ci, cj = best_i, best_j
    matches = 0
    mismatches = 0
    gaps = 0

    while ci > 0 and cj > 0:
        col = cj - (ci + d0) + band
        if col < 0 or col >= width:
            break
        tr = trace[ci][col]
        if tr == 0:
            break
        if tr == 1:
            if target[cj - 1] == query[ci - 1]:
                matches += 1
            else:
                mismatches += 1
            ci -= 1
            cj -= 1
        elif tr == 2:
            gaps += 1
            ci -= 1
        else:
            gaps += 1
            cj -= 1

    return ci, best_i, cj, best_j, matches, mismatches, gaps


def _search_dna_part(
    part: LibraryPart,
    target: str,
    seq_len: int,
    topology: Topology,
    strand: Strand,
    kmer_size: int,
    min_identity: float,
    min_coverage: float,
    index_cache: dict[int, dict[str, list[int]]],
) -> list[CandidateMatch]:
    """Find concrete DNA hits for a single library part on one strand."""
    query = part.seq
    m = len(query)
    if m == 0 or m > seq_len:
        # Allow partial hit when query slightly exceeds seq_len? Only up to min_coverage.
        if m == 0 or int(math.ceil(m * min_coverage)) > seq_len:
            return []

    max_edits = max(1, m - int(math.floor(m * min_coverage * min_identity)))
    seed_k = min(kmer_size, max(4, m // (max_edits + 1))) if m >= 4 else m
    if m < 4:
        return _scan_iupac_part(
            part,
            target,
            seq_len,
            topology,
            strand,
            min_identity=min_identity,
            min_coverage=min_coverage,
            channel="dna",
        )

    if seed_k not in index_cache:
        max_seed_pos = seq_len if topology == "circular" else max(0, seq_len - seed_k + 1)
        index_cache[seed_k] = _build_kmer_index(target, seed_k, max_seed_pos)
    t_index = index_cache[seed_k]

    # Collect diagonal votes: step through query seeds overlapping by at most 1 to ensure pigeonhole coverage
    step = max(1, min(seed_k, (m - seed_k) // max(1, max_edits) or 1))
    q_positions = list(range(0, m - seed_k + 1, step))
    last_q = m - seed_k
    if not q_positions or q_positions[-1] != last_q:
        q_positions.append(last_q)

    diag_hits: dict[int, int] = defaultdict(int)
    for q_pos in q_positions:
        kmer = query[q_pos : q_pos + seed_k]
        for t_pos in t_index.get(kmer, ()):
            diag = t_pos - q_pos
            if topology == "linear":
                # Keep diagonals whose aligned start overlaps [0, seq_len)
                if diag + m <= 0 or diag >= seq_len:
                    continue
            else:
                # Canonicalize circular diagonal into [0, seq_len) when aligned span starts at >= 0,
                # or fold negative diagonal into [0, seq_len) so every circular copy has one diag.
                diag = diag % seq_len
            diag_hits[diag] += 1

    if not diag_hits:
        return []

    # Cluster adjacent diagonals within band so indels form a single banded alignment task
    band = min(20, max(4, int(m * (1.0 - min_identity)) + 4))
    sorted_diags = sorted(diag_hits.items(), key=lambda item: (-item[1], item[0]))
    seen_diags: list[int] = []
    candidate_diags: list[int] = []
    for diag, _count in sorted_diags:
        if any(abs(diag - prev) <= band for prev in seen_diags):
            continue
        seen_diags.append(diag)
        candidate_diags.append(diag)

    matches_out: list[CandidateMatch] = []
    for d0 in candidate_diags:
        q_s = q_e = t_s = t_e = n_match = n_mm = n_gap = 0
        found = False

        ug = _ungapped_local_segment(target, query, d0)
        if ug is not None:
            uq_s, uq_e, ut_s, ut_e, u_match, u_mm = ug
            u_cov = (uq_e - uq_s) / m
            u_aln = u_match + u_mm
            u_id = u_match / u_aln if u_aln > 0 else 0.0
            if u_cov >= 0.999 and u_id >= 0.999:
                q_s, q_e, t_s, t_e, n_match, n_mm, n_gap = uq_s, uq_e, ut_s, ut_e, u_match, u_mm, 0
                found = True

        if not found:
            sw = _banded_smith_waterman(target, query, d0, band)
            if sw is not None:
                q_s, q_e, t_s, t_e, n_match, n_mm, n_gap = sw
                found = True
            elif ug is not None:
                q_s, q_e, t_s, t_e, n_match, n_mm = ug
                n_gap = 0
                found = True

        if not found:
            continue

        span_len = t_e - t_s
        if span_len <= 0 or span_len > seq_len:
            continue
        aln_cols = n_match + n_mm + n_gap
        if aln_cols <= 0:
            continue
        identity = n_match / aln_cols
        coverage = (q_e - q_s) / m
        if identity < min_identity or coverage < min_coverage:
            continue

        if strand == 1:
            start, end, wraps_origin = _canonical_interval(t_s, span_len, seq_len)
        else:
            start, end, wraps_origin = _forward_interval_from_rev(t_s, span_len, seq_len)
        if topology == "linear" and wraps_origin:
            continue

        score = coverage * identity * span_len
        matches_out.append(
            CandidateMatch(
                part=part,
                start=start,
                end=end,
                strand=strand,
                length_bp=span_len,
                wraps_origin=wraps_origin,
                identity=round(identity, 6),
                coverage=round(coverage, 6),
                score=score,
                mismatches=n_mm,
                gaps=n_gap,
                matched_via="dna",
            )
        )
    return matches_out


def _scan_iupac_part(
    part: LibraryPart,
    target: str,
    seq_len: int,
    topology: Topology,
    strand: Strand,
    min_identity: float,
    min_coverage: float,
    channel: MatchChannelLiteral = "iupac",
) -> list[CandidateMatch]:
    """Scan concrete target for IUPAC-degenerate (or ultra-short concrete) DNA motifs."""
    query = part.seq
    m = len(query)
    if m == 0 or m > seq_len:
        return []
    q_masks = [_IUPAC_BITMASK.get(ch, 0) for ch in query]
    t_masks = [_IUPAC_BITMASK.get(ch, 0) for ch in target]
    max_start = seq_len if topology == "circular" else (seq_len - m + 1)
    max_mm = 0 if m < 6 else int(math.floor(m * (1.0 - min_identity)))
    min_cov_len = max(1, int(math.ceil(m * min_coverage)))
    if min_cov_len < m and max_mm == 0 and m < 8:
        # Exact short motif: require full motif coverage
        max_mm = 0

    hits: list[CandidateMatch] = []
    for pos in range(0, max_start):
        if pos + m > len(t_masks):
            continue
        mm = 0
        for qi in range(m):
            if (t_masks[pos + qi] & q_masks[qi]) == 0:
                mm += 1
                if mm > max_mm:
                    break
        if mm > max_mm:
            continue
        identity = (m - mm) / m
        if identity < min_identity:
            continue
        if strand == 1:
            start, end, wraps_origin = _canonical_interval(pos, m, seq_len)
        else:
            start, end, wraps_origin = _forward_interval_from_rev(pos, m, seq_len)
        if topology == "linear" and wraps_origin:
            continue
        hits.append(
            CandidateMatch(
                part=part,
                start=start,
                end=end,
                strand=strand,
                length_bp=m,
                wraps_origin=wraps_origin,
                identity=round(identity, 6),
                coverage=1.0,
                score=float(identity * m),
                mismatches=mm,
                gaps=0,
                matched_via=channel,
            )
        )
    return hits


def _search_protein_parts(
    parts: list[LibraryPart],
    dna_target: str,
    seq_len: int,
    topology: Topology,
    strand: Strand,
    min_identity: float,
    min_coverage: float,
) -> list[CandidateMatch]:
    """Scan 3 reading frames of `dna_target` for coding parts using k-mer seeds + banded SW."""
    coding_parts = [p for p in parts if p.is_coding and len(p.protein_seq) >= 4]
    if not coding_parts or seq_len < 12:
        return []

    max_nt_len = min(len(dna_target), seq_len + max(3 * len(p.protein_seq) for p in coding_parts) + 6)
    if topology == "linear":
        max_nt_len = seq_len

    hits: list[CandidateMatch] = []
    for frame in range(3):
        if frame >= seq_len:
            continue
        aa_seq = _translate_frame_fast(dna_target, frame, max_nt_len)
        if not aa_seq:
            continue
        # Only codons whose nucleotide start < seq_len initiate new circular/linear features
        max_aa_start = ((seq_len - 1 - frame) // 3) + 1
        index_cache: dict[int, dict[str, list[int]]] = {}

        for part in coding_parts:
            query_aa = part.protein_seq
            m_aa = len(query_aa)
            if 3 * int(math.ceil(m_aa * min_coverage)) > seq_len:
                continue

            prot_k = 3 if m_aa < 16 else 4
            if prot_k > m_aa:
                continue
            if prot_k not in index_cache:
                index_cache[prot_k] = _build_kmer_index(aa_seq, prot_k, min(len(aa_seq), max_aa_start + m_aa))
            aa_index = index_cache[prot_k]

            max_edits = max(0, m_aa - int(math.floor(m_aa * min_coverage * min_identity)))
            step = max(1, min(prot_k, (m_aa - prot_k) // max(1, max_edits) or 1))
            q_positions = list(range(0, m_aa - prot_k + 1, step))
            if q_positions[-1] != m_aa - prot_k:
                q_positions.append(m_aa - prot_k)

            diag_hits: dict[int, int] = defaultdict(int)
            for q_pos in q_positions:
                kmer = query_aa[q_pos : q_pos + prot_k]
                for aa_pos in aa_index.get(kmer, ()):
                    diag = aa_pos - q_pos
                    if diag < 0 or diag >= max_aa_start:
                        # Allow truncated start at diag < 0 only on linear DNA?
                        if topology == "linear" and diag + m_aa > 0 and diag < max_aa_start:
                            diag_hits[diag] += 1
                        continue
                    diag_hits[diag] += 1

            if not diag_hits:
                continue

            band = min(10, max(2, int(m_aa * (1.0 - min_identity)) + 2)) if m_aa >= 10 else 0
            sorted_diags = sorted(diag_hits.items(), key=lambda item: (-item[1], item[0]))
            seen_diags: list[int] = []
            for d0, _cnt in sorted_diags:
                if any(abs(d0 - prev) <= band for prev in seen_diags):
                    continue
                seen_diags.append(d0)

                q_s = q_e = aa_s = aa_e = n_match = n_mm = n_gap = 0
                found = False
                ug = _ungapped_local_segment(aa_seq, query_aa, d0)
                if ug is not None:
                    uq_s, uq_e, ua_s, ua_e, u_match, u_mm = ug
                    u_cov = (uq_e - uq_s) / m_aa
                    u_id = u_match / (u_match + u_mm) if (u_match + u_mm) > 0 else 0.0
                    if u_cov >= 0.999 and u_id >= 0.999:
                        q_s, q_e, aa_s, aa_e, n_match, n_mm, n_gap = (
                            uq_s,
                            uq_e,
                            ua_s,
                            ua_e,
                            u_match,
                            u_mm,
                            0,
                        )
                        found = True

                if not found and band > 0:
                    sw = _banded_smith_waterman(aa_seq, query_aa, d0, band)
                    if sw is not None:
                        q_s, q_e, aa_s, aa_e, n_match, n_mm, n_gap = sw
                        found = True
                if not found and ug is not None:
                    q_s, q_e, aa_s, aa_e, n_match, n_mm = ug
                    n_gap = 0
                    found = True

                if not found:
                    continue

                nt_start_raw = frame + 3 * aa_s
                nt_end_raw = frame + 3 * aa_e
                nt_span = nt_end_raw - nt_start_raw
                if nt_start_raw < 0 or nt_start_raw >= seq_len or nt_span <= 0 or nt_span > seq_len:
                    continue
                if topology == "linear" and nt_end_raw > seq_len:
                    continue

                aln_cols = n_match + n_mm + n_gap
                identity = n_match / aln_cols if aln_cols > 0 else 0.0
                coverage = (q_e - q_s) / m_aa
                if identity < min_identity or coverage < min_coverage:
                    continue

                if strand == 1:
                    start, end, wraps_origin = _canonical_interval(nt_start_raw, nt_span, seq_len)
                else:
                    start, end, wraps_origin = _forward_interval_from_rev(nt_start_raw, nt_span, seq_len)
                if topology == "linear" and wraps_origin:
                    continue

                score = coverage * identity * nt_span
                hits.append(
                    CandidateMatch(
                        part=part,
                        start=start,
                        end=end,
                        strand=strand,
                        length_bp=nt_span,
                        wraps_origin=wraps_origin,
                        identity=round(identity, 6),
                        coverage=round(coverage, 6),
                        score=score,
                        mismatches=n_mm,
                        gaps=n_gap,
                        matched_via="protein",
                    )
                )
    return hits


def _is_circular_upstream(cand: CandidateMatch, other: CandidateMatch, seq_len: int) -> bool:
    """Return True if `cand` precedes `other` along the shortest circular arc in 5'->3' order."""
    if seq_len <= 0 or (cand.start == other.start and cand.end == other.end):
        return False
    if cand.strand == 1:
        d_back = (other.start - cand.start) % seq_len
        d_fwd = (cand.start - other.start) % seq_len
        return 0 < d_back < d_fwd
    cand_5p = cand.end % seq_len
    other_5p = other.end % seq_len
    d_back = (cand_5p - other_5p) % seq_len
    d_fwd = (other_5p - cand_5p) % seq_len
    return 0 < d_back < d_fwd


def _sort_circular_tandem_bucket(
    bucket: list[CandidateMatch],
    seq_len: int,
    topology: Topology,
) -> list[CandidateMatch]:
    """Sort tied candidates rotation-invariantly by ordering circular overlap components from their 5' head."""
    if topology != "circular" or len(bucket) <= 1:
        return sorted(bucket, key=lambda h: h.start)

    n = len(bucket)
    visited = [False] * n
    components: list[list[CandidateMatch]] = []
    for i in range(n):
        if visited[i]:
            continue
        visited[i] = True
        queue = [i]
        comp: list[CandidateMatch] = []
        while queue:
            cur_idx = queue.pop()
            cur = bucket[cur_idx]
            comp.append(cur)
            for j in range(n):
                if not visited[j] and _intervals_overlap(
                    cur.start, cur.end, bucket[j].start, bucket[j].end, seq_len
                ):
                    visited[j] = True
                    queue.append(j)
        components.append(comp)

    sorted_components: list[list[CandidateMatch]] = []
    for comp in components:
        if len(comp) == 1:
            sorted_components.append([comp[0]])
            continue
        heads = [
            c
            for c in comp
            if not any(
                _intervals_overlap(o.start, o.end, c.start, c.end, seq_len)
                and _is_circular_upstream(o, c, seq_len)
                for o in comp
                if o is not c
            )
        ]
        if heads:
            head = min(heads, key=lambda h: h.start)
            if head.strand == 1:
                comp_sorted = sorted(
                    comp,
                    key=lambda h: ((h.start - head.start) % seq_len, h.start),
                )
            else:
                head_5p = head.end % seq_len
                comp_sorted = sorted(
                    comp,
                    key=lambda h: ((head_5p - (h.end % seq_len)) % seq_len, h.start),
                )
        else:
            comp_sorted = sorted(comp, key=lambda h: h.start)
        sorted_components.append(comp_sorted)

    sorted_components.sort(key=lambda cs: cs[0].start)
    ordered: list[CandidateMatch] = []
    for cs in sorted_components:
        ordered.extend(cs)
    return ordered


def _merge_part_channel_hits(
    candidates: list[CandidateMatch],
    seq_len: int,
    topology: Topology = "linear",
) -> list[CandidateMatch]:
    """Deduplicate overlapping hits for the same `(part.id, strand)` and tag `dna+protein`."""
    grouped: dict[tuple[str, Strand], list[CandidateMatch]] = defaultdict(list)
    for cand in candidates:
        grouped[(cand.part.id, cand.strand)].append(cand)

    merged: list[CandidateMatch] = []
    for _key, group in grouped.items():
        sub_buckets: dict[
            tuple[int, float, float, float, int], list[CandidateMatch]
        ] = defaultdict(list)
        for cand in group:
            bkey = (
                0 if cand.matched_via in {"dna", "iupac"} else 1,
                -round(cand.score, 9),
                -round(cand.identity, 6),
                -round(cand.coverage, 6),
                -cand.length_bp,
            )
            sub_buckets[bkey].append(cand)
        group_sorted: list[CandidateMatch] = []
        for bkey in sorted(sub_buckets):
            group_sorted.extend(
                _sort_circular_tandem_bucket(sub_buckets[bkey], seq_len, topology)
            )

        kept: list[CandidateMatch] = []
        for cand in group_sorted:
            merged_into_existing = False
            for idx, existing in enumerate(kept):
                ov = _overlap_bp(existing.start, existing.end, cand.start, cand.end, seq_len)
                min_len = max(1, min(existing.length_bp, cand.length_bp))
                if ov / min_len >= 0.5:
                    channels = {existing.matched_via, cand.matched_via}
                    if ("dna" in channels or "dna+protein" in channels) and "protein" in channels:
                        # Prefer DNA bounds when DNA alignment already achieved high fidelity
                        best = (
                            existing
                            if existing.matched_via != "protein"
                            and (existing.score >= cand.score * 0.9 or existing.coverage >= cand.coverage)
                            else cand
                        )
                        kept[idx] = CandidateMatch(
                            part=best.part,
                            start=best.start,
                            end=best.end,
                            strand=best.strand,
                            length_bp=best.length_bp,
                            wraps_origin=best.wraps_origin,
                            identity=best.identity,
                            coverage=best.coverage,
                            score=best.score,
                            mismatches=best.mismatches,
                            gaps=best.gaps,
                            matched_via="dna+protein",
                        )
                    elif cand.score > existing.score or (
                        topology == "circular"
                        and round(cand.score, 9) == round(existing.score, 9)
                        and cand.matched_via == existing.matched_via
                        and _is_circular_upstream(cand, existing, seq_len)
                    ):
                        kept[idx] = cand
                    merged_into_existing = True
                    break
            if not merged_into_existing:
                kept.append(cand)
        merged.extend(kept)
    return merged


def _resolve_candidate_overlaps(
    candidates: list[CandidateMatch],
    seq_len: int,
    topology: Topology = "linear",
) -> list[CandidateMatch]:
    """Greedily pick non-overlapping hits with rotation-invariant tie-breaking."""
    sub_buckets: dict[
        tuple[float, float, float, str, int], list[CandidateMatch]
    ] = defaultdict(list)
    for cand in candidates:
        bkey = (
            -round(cand.score, 9),
            -round(cand.identity, 6),
            -round(cand.coverage, 6),
            cand.part.id,
            0 if cand.strand == 1 else 1,
        )
        sub_buckets[bkey].append(cand)

    ordered: list[CandidateMatch] = []
    for bkey in sorted(sub_buckets):
        ordered.extend(
            _sort_circular_tandem_bucket(sub_buckets[bkey], seq_len, topology)
        )

    selected: list[CandidateMatch] = []
    for cand in ordered:
        if any(
            _intervals_overlap(cand.start, cand.end, prev.start, prev.end, seq_len)
            for prev in selected
        ):
            continue
        selected.append(cand)
    return selected


def match_sequence_parts(
    seq: str,
    topology: Topology,
    molecule: MoleculeType,
    parts: list[LibraryPart],
    *,
    min_identity: float = 0.9,
    min_coverage: float = 0.85,
    resolve_overlaps: bool = True,
    search_protein: bool = True,
    kmer_size: int = 8,
) -> list[CandidateMatch]:
    """Run nucleotide, IUPAC, and optional 6-frame protein feature discovery."""
    if not seq or not parts:
        return []

    seq_norm = seq.upper().replace("U", "T")
    seq_len = len(seq_norm)
    rc_norm = reverse_complement(seq_norm, molecule="DNA")

    if topology == "circular":
        fwd_target = seq_norm + seq_norm
        rev_target = rc_norm + rc_norm
    else:
        fwd_target = seq_norm
        rev_target = rc_norm

    fwd_index_cache: dict[int, dict[str, list[int]]] = {}
    rev_index_cache: dict[int, dict[str, list[int]]] = {}

    raw_matches: list[CandidateMatch] = []
    for part in parts:
        if part.seq:
            if part.is_iupac:
                raw_matches.extend(
                    _scan_iupac_part(
                        part, fwd_target, seq_len, topology, 1, min_identity, min_coverage
                    )
                )
                raw_matches.extend(
                    _scan_iupac_part(
                        part, rev_target, seq_len, topology, -1, min_identity, min_coverage
                    )
                )
            else:
                raw_matches.extend(
                    _search_dna_part(
                        part,
                        fwd_target,
                        seq_len,
                        topology,
                        1,
                        kmer_size,
                        min_identity,
                        min_coverage,
                        fwd_index_cache,
                    )
                )
                raw_matches.extend(
                    _search_dna_part(
                        part,
                        rev_target,
                        seq_len,
                        topology,
                        -1,
                        kmer_size,
                        min_identity,
                        min_coverage,
                        rev_index_cache,
                    )
                )

    if search_protein:
        raw_matches.extend(
            _search_protein_parts(
                parts, fwd_target, seq_len, topology, 1, min_identity, min_coverage
            )
        )
        raw_matches.extend(
            _search_protein_parts(
                parts, rev_target, seq_len, topology, -1, min_identity, min_coverage
            )
        )

    merged = _merge_part_channel_hits(raw_matches, seq_len, topology=topology)
    if resolve_overlaps:
        final = _resolve_candidate_overlaps(merged, seq_len, topology=topology)
    else:
        final = merged

    return sorted(final, key=lambda h: (h.start, h.end, 0 if h.strand == 1 else 1, h.part.id))
