"""Deterministic multi-host codon optimizer, back-translator, and ActionSpec export.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import math
import tomllib
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from itertools import combinations, product
from pathlib import Path

from Bio.Data import CodonTable

from nuklain.history.dag import diff_states, record_operation
from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.model import (
    CircularInterval,
    CurrentState,
    Feature,
    SequenceRecord,
    chunk_sequence_80,
    compute_seq_sha256,
    reverse_complement,
)
from nuklain.registry.recorder import BiologicalFailureError
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.resources import resolve_config_file
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.codon_optimize.schema import (
    HostOrganism,
    InputModel,
    LiabilitySpan,
    OutputModel,
    SettingsModel,
    normalize_host_organism,
)
from nuklain.tools.digest.enzymes import match_iupac_window, resolve_enzymes
from nuklain.tools.primer_design.thermo import calc_gc_percent
from nuklain.tools.translate.codon_tables import get_genetic_code

_MANIFEST = load_tool_manifest(__file__)

_CODON_TABLES_REL = Path("configs") / "cloning_standards" / "codon_tables.toml"
_STRICT_DNA_CHARS = frozenset("ACGT")
_IUPAC_DNA_CHARS = frozenset("ACGTRYSWKMBDHVNU")
_PROTEIN_ONLY_CHARS = frozenset("EFILOPQJ*")
_STANDARD_PROTEIN_AAS = frozenset("ACDEFGHIKLMNPQRSTVWY*")


@dataclass(frozen=True)
class HostCodonTable:
    """Loaded host codon usage weights and default genetic code."""

    host_id: HostOrganism
    display_name: str
    default_genetic_code: int
    weights: dict[str, float]


@dataclass(frozen=True)
class OptimizationCoreResult:
    """Core deterministic optimization metrics returned to both tool and wizard."""

    optimized_dna: str
    amino_acid_sequence: str
    host_organism: HostOrganism
    genetic_code: int
    cai_before: float | None
    cai_after: float
    gc_percent_before: float | None
    gc_percent_after: float
    gc_window_min_pct: float
    gc_window_max_pct: float
    synonymous_codons_changed: int
    forbidden_sites_removed: int
    remaining_liabilities: list[LiabilitySpan]
    warnings: list[str]


def load_host_codon_table(
    host_organism: str,
    *,
    workspace_root: Path | None = None,
) -> HostCodonTable:
    """Load host codon usage weights from `configs/cloning_standards/codon_tables.toml`."""
    canonical = normalize_host_organism(host_organism)
    path = resolve_config_file(_CODON_TABLES_REL, workspace_root=workspace_root)
    if path is None:
        raise FileNotFoundError(
            f"Could not locate `{_CODON_TABLES_REL}` in workspace, repository, or bundled `_data`."
        )
    raw = tomllib.loads(path.read_text(encoding="utf-8"))
    hosts = raw.get("hosts")
    if not isinstance(hosts, Mapping) or canonical not in hosts:
        raise KeyError(f"Host `{canonical}` missing from `{path}`.")
    entry = hosts[canonical]
    if not isinstance(entry, Mapping):
        raise ValueError(f"Invalid `[hosts.{canonical}]` table in `{path}`.")
    raw_weights = entry.get("weights")
    if not isinstance(raw_weights, Mapping) or not raw_weights:
        raise ValueError(f"Missing `[hosts.{canonical}.weights]` table in `{path}`.")
    weights = {str(k).upper(): float(v) for k, v in raw_weights.items()}
    return HostCodonTable(
        host_id=canonical,
        display_name=str(entry.get("display_name") or canonical),
        default_genetic_code=int(entry.get("default_genetic_code") or (11 if canonical == "ecoli_k12" else 1)),
        weights=weights,
    )


def calc_cai(dna: str, weights: Mapping[str, float], *, min_weight: float = 0.01) -> float:
    """Compute geometric-mean Codon Adaptation Index (CAI), excluding Met, Trp, and stop codons."""
    n_codons = len(dna) // 3
    if n_codons == 0:
        return 0.0
    log_sum = 0.0
    counted = 0
    for idx in range(n_codons):
        codon = dna[idx * 3 : idx * 3 + 3]
        if codon in {"ATG", "TGG", "TAA", "TAG", "TGA"}:
            continue
        w = max(min_weight, float(weights.get(codon, min_weight)))
        log_sum += math.log(w)
        counted += 1
    if counted == 0:
        return 1.0
    return round(math.exp(log_sum / counted), 4)


def _find_motif_and_homopolymer_spans(
    dna: str,
    re_motifs: Sequence[str],
    explicit_motifs: Sequence[str],
    max_homopolymer_bp: int,
) -> list[LiabilitySpan]:
    """Scan `dna` for forbidden REBASE sites, explicit motifs, and homopolymers > `max_homopolymer_bp`."""
    spans: list[LiabilitySpan] = []
    n = len(dna)

    for motif in re_motifs:
        m = len(motif)
        if m == 0 or n < m:
            continue
        for pos in range(n - m + 1):
            if match_iupac_window(dna[pos : pos + m], motif):
                spans.append(
                    LiabilitySpan(
                        kind="restriction_site",
                        start=pos,
                        end=pos + m,
                        detail=f"restriction_site:{motif}",
                    )
                )

    for motif in explicit_motifs:
        m = len(motif)
        if m == 0 or n < m:
            continue
        for pos in range(n - m + 1):
            if match_iupac_window(dna[pos : pos + m], motif):
                spans.append(
                    LiabilitySpan(
                        kind="avoid_motif",
                        start=pos,
                        end=pos + m,
                        detail=f"avoid_motif:{motif}",
                    )
                )

    hp_min = max_homopolymer_bp + 1
    if n >= hp_min:
        run_start = 0
        for i in range(1, n + 1):
            if i == n or dna[i] != dna[run_start]:
                if i - run_start >= hp_min:
                    spans.append(
                        LiabilitySpan(
                            kind="homopolymer",
                            start=run_start,
                            end=i,
                            detail=f"homopolymer:{dna[run_start]}x{i - run_start}",
                        )
                    )
                run_start = i

    spans.sort(key=lambda sp: (sp.start, sp.end, sp.kind, sp.detail))
    return spans


def _compute_gc_window_stats(
    dna: str,
    gc_window_bp: int,
    gc_min_pct: float,
    gc_max_pct: float,
) -> tuple[float, float, list[float], int, list[LiabilitySpan]]:
    """Compute sliding GC% min/max and merged out-of-range `gc_window` liabilities."""
    n = len(dna)
    if n == 0:
        return 0.0, 0.0, [], 0, []
    eff_win = min(gc_window_bp, n)
    prefix = [0] * (n + 1)
    for i, ch in enumerate(dna):
        prefix[i + 1] = prefix[i] + (1 if ch in ("G", "C") else 0)

    win_gcs: list[float] = []
    bad_low: list[tuple[int, int, float]] = []
    bad_high: list[tuple[int, int, float]] = []
    for s in range(n - eff_win + 1):
        pct = 100.0 * (prefix[s + eff_win] - prefix[s]) / eff_win
        win_gcs.append(pct)
        if pct < gc_min_pct - 1e-9:
            bad_low.append((s, s + eff_win, pct))
        elif pct > gc_max_pct + 1e-9:
            bad_high.append((s, s + eff_win, pct))

    def _merge_bad(items: list[tuple[int, int, float]], tag: str) -> list[LiabilitySpan]:
        if not items:
            return []
        merged: list[LiabilitySpan] = []
        cur_s, cur_e, extreme_pct = items[0]
        for s, e, pct in items[1:]:
            if s <= cur_e:
                cur_e = max(cur_e, e)
                extreme_pct = min(extreme_pct, pct) if tag == "low" else max(extreme_pct, pct)
            else:
                merged.append(
                    LiabilitySpan(
                        kind="gc_window",
                        start=cur_s,
                        end=cur_e,
                        detail=f"gc_{tag}:{extreme_pct:.1f}%",
                    )
                )
                cur_s, cur_e, extreme_pct = s, e, pct
        merged.append(
            LiabilitySpan(
                kind="gc_window",
                start=cur_s,
                end=cur_e,
                detail=f"gc_{tag}:{extreme_pct:.1f}%",
            )
        )
        return merged

    liabilities = _merge_bad(bad_low, "low") + _merge_bad(bad_high, "high")
    liabilities.sort(key=lambda sp: (sp.start, sp.end))
    return round(min(win_gcs), 2), round(max(win_gcs), 2), win_gcs, eff_win, liabilities


def _build_synonymous_codon_tables(
    genetic_code: int,
    weights: Mapping[str, float],
) -> tuple[CodonTable.CodonTable, dict[str, list[str]], list[str], frozenset[str]]:
    """Build synonymous codon lists ranked by descending CAI weight using `Bio.Data.CodonTable`."""
    get_genetic_code(genetic_code)  # Validate assigned NCBI code ID (1–33)
    bio_tbl = CodonTable.unambiguous_dna_by_id[genetic_code]

    aa_to_codons: dict[str, list[str]] = {}
    for codon, aa in bio_tbl.forward_table.items():
        aa_to_codons.setdefault(aa, []).append(codon)
    for aa in aa_to_codons:
        aa_to_codons[aa].sort(key=lambda c: (-weights.get(c, 0.0), c))

    stop_codons_ranked = sorted(bio_tbl.stop_codons, key=lambda c: (-weights.get(c, 0.0), c))
    return bio_tbl, aa_to_codons, stop_codons_ranked, frozenset(bio_tbl.start_codons)


def _translate_dna_strict(dna: str, bio_tbl: CodonTable.CodonTable, *, start_as_met: bool) -> str:
    """Translate clean multiple-of-3 DNA sequence strictly via `Bio.Data.CodonTable`."""
    n_codons = len(dna) // 3
    aas: list[str] = []
    for i in range(n_codons):
        codon = dna[i * 3 : (i + 1) * 3]
        if i == 0 and start_as_met and codon in bio_tbl.start_codons:
            aas.append("M")
        elif codon in bio_tbl.stop_codons:
            aas.append("*")
        else:
            aas.append(bio_tbl.forward_table[codon])
    return "".join(aas)


def _resolve_avoid_motifs(
    avoid_enzymes: Sequence[str],
    avoid_motifs: Sequence[str],
    *,
    workspace_root: Path | None,
) -> tuple[list[str], list[str]]:
    """Return `(rebase_site_patterns_fwd_and_rc, normalized_explicit_motifs)`."""
    re_motifs: list[str] = []
    if avoid_enzymes:
        enz_defs = resolve_enzymes(list(avoid_enzymes), workspace_root=workspace_root)
        seen_re: set[str] = set()
        for enz in enz_defs:
            for cand in (enz.site, reverse_complement(enz.site, "DNA")):
                if cand not in seen_re:
                    seen_re.add(cand)
                    re_motifs.append(cand)

    explicit_motifs: list[str] = []
    seen_ex: set[str] = set()
    for raw in avoid_motifs:
        cleaned = "".join(raw.split()).upper().replace("U", "T")
        if not cleaned:
            continue
        bad = sorted({ch for ch in cleaned if ch not in _IUPAC_DNA_CHARS})
        if bad:
            raise ValueError(f"Invalid IUPAC DNA characters in `avoid_motifs` `{raw}`: {bad}.")
        if cleaned not in seen_ex:
            seen_ex.add(cleaned)
            explicit_motifs.append(cleaned)

    return re_motifs, explicit_motifs


def optimize_cds_sequence(
    *,
    dna_cds: str | None = None,
    protein_seq: str | None = None,
    host_organism: str = "ecoli_k12",
    genetic_code: int | None = None,
    avoid_enzymes: Sequence[str] = (),
    avoid_motifs: Sequence[str] = (),
    max_homopolymer_bp: int = 5,
    gc_window_bp: int = 30,
    gc_min_pct: float = 30.0,
    gc_max_pct: float = 70.0,
    preserve_terminal_stop: bool = True,
    max_repair_passes: int = 250,
    min_cai_weight: float = 0.01,
    enforce_atg_start: bool = True,
    workspace_root: Path | None = None,
) -> OptimizationCoreResult:
    """Run deterministic multi-pass codon optimization on DNA CDS or protein sequence."""
    if (dna_cds is None) == (protein_seq is None):
        raise ValueError("Provide exactly one of `dna_cds` or `protein_seq` to optimizer.")

    host_table = load_host_codon_table(host_organism, workspace_root=workspace_root)
    resolved_code = genetic_code if genetic_code is not None else host_table.default_genetic_code
    bio_tbl, aa_to_codons, stop_codons_ranked, start_codons = _build_synonymous_codon_tables(
        resolved_code, host_table.weights
    )
    re_motifs, explicit_motifs = _resolve_avoid_motifs(
        avoid_enzymes, avoid_motifs, workspace_root=workspace_root
    )
    weights = host_table.weights
    warnings: list[str] = []

    orig_codons: list[str] = []
    orig_dna_for_metrics: str | None = None
    target_aas: list[str] = []
    codon_choices: list[list[str]] = []
    opt_codons: list[str] = []
    has_start_met = False

    if dna_cds is not None:
        clean_dna = "".join(dna_cds.split()).upper().replace("U", "T")
        if len(clean_dna) < 3 or len(clean_dna) % 3 != 0:
            raise ValueError(
                f"Target CDS length ({len(clean_dna)} bp) must be a non-zero multiple of 3."
            )
        if not (set(clean_dna) <= _STRICT_DNA_CHARS):
            raise ValueError(
                "Target CDS contains ambiguous/non-ACGT nucleotides unsupported in codon optimization."
            )

        raw_codons = [clean_dna[i * 3 : (i + 1) * 3] for i in range(len(clean_dna) // 3)]
        if not preserve_terminal_stop and raw_codons and raw_codons[-1] in bio_tbl.stop_codons:
            raw_codons = raw_codons[:-1]
            if not raw_codons:
                raise ValueError("CDS contains only a stop codon and becomes empty when terminal stop is stripped.")

        orig_codons = raw_codons
        orig_dna_for_metrics = "".join(orig_codons)
        has_start_met = orig_codons[0] in start_codons

        for i, wt_c in enumerate(orig_codons):
            if i == 0 and wt_c in start_codons:
                target_aas.append("M")
                if enforce_atg_start:
                    codon_choices.append(["ATG"])
                    opt_codons.append("ATG")
                else:
                    m_choices = aa_to_codons.get("M") or [wt_c]
                    codon_choices.append(m_choices)
                    opt_codons.append(m_choices[0])
            elif wt_c in bio_tbl.stop_codons:
                target_aas.append("*")
                codon_choices.append(stop_codons_ranked)
                opt_codons.append(stop_codons_ranked[0])
            else:
                aa = bio_tbl.forward_table[wt_c]
                target_aas.append(aa)
                choices = aa_to_codons.get(aa, [wt_c])
                codon_choices.append(choices)
                opt_codons.append(choices[0])
    else:
        assert protein_seq is not None
        clean_aa = "".join(protein_seq.split()).upper()
        if not clean_aa:
            raise ValueError("Input protein sequence must be non-empty.")
        bad_aas = sorted({ch for ch in clean_aa if ch not in _STANDARD_PROTEIN_AAS})
        if bad_aas:
            raise ValueError(
                f"Protein sequence contains unsupported amino acid symbol(s): {bad_aas}."
            )
        if not preserve_terminal_stop and clean_aa.endswith("*"):
            clean_aa = clean_aa[:-1]
            if not clean_aa:
                raise ValueError("Protein sequence becomes empty after stripping terminal '*'.")
        internal_stars = clean_aa[:-1].count("*") if clean_aa.endswith("*") else clean_aa.count("*")
        if internal_stars > 0:
            raise ValueError("Protein sequence contains internal stop codon '*'.")

        has_start_met = clean_aa[0] == "M"
        for i, aa in enumerate(clean_aa):
            if aa == "*":
                target_aas.append("*")
                codon_choices.append(stop_codons_ranked)
                opt_codons.append(stop_codons_ranked[0])
            elif i == 0 and aa == "M" and enforce_atg_start:
                target_aas.append("M")
                codon_choices.append(["ATG"])
                opt_codons.append("ATG")
            else:
                prot_choices = aa_to_codons.get(aa)
                if not prot_choices:
                    raise ValueError(f"No codon available for amino acid `{aa}` in genetic code {resolved_code}.")
                target_aas.append(aa)
                codon_choices.append(prot_choices)
                opt_codons.append(prot_choices[0])

    n_codons = len(opt_codons)
    initial_pass_dna = "".join(opt_codons)
    initial_motif_liabilities = _find_motif_and_homopolymer_spans(
        initial_pass_dna, re_motifs, explicit_motifs, max_homopolymer_bp
    )
    max_motif_len = max(
        [len(m) for m in re_motifs] + [len(m) for m in explicit_motifs] + [max_homopolymer_bp + 1]
    )
    margin_codons = max(4, (max_motif_len // 3) + 3)

    # Pass 2: Deterministic iterative repair of restriction sites, explicit motifs, and homopolymers
    repair_limit = max(max_repair_passes, n_codons * 4)
    for _ in range(repair_limit):
        cur_dna = "".join(opt_codons)
        violations = _find_motif_and_homopolymer_spans(
            cur_dna, re_motifs, explicit_motifs, max_homopolymer_bp
        )
        if not violations:
            break

        target_v = violations[0]
        c_lo = max(0, (target_v.start // 3) - 1)
        c_hi = min(n_codons - 1, ((target_v.end - 1) // 3) + 1)

        best_single: tuple[int, float, int, str] | None = None
        for ci in range(c_lo, c_hi + 1):
            cur_c = opt_codons[ci]
            if len(codon_choices[ci]) <= 1:
                continue
            win_lo_c = max(0, ci - margin_codons)
            win_hi_c = min(n_codons, ci + margin_codons + 1)
            win_lo = win_lo_c * 3
            orig_local = _find_motif_and_homopolymer_spans(
                "".join(opt_codons[win_lo_c:win_hi_c]),
                re_motifs,
                explicit_motifs,
                max_homopolymer_bp,
            )
            loc_vs = target_v.start - win_lo
            loc_ve = target_v.end - win_lo

            for alt_c in codon_choices[ci]:
                if alt_c == cur_c:
                    continue
                opt_codons[ci] = alt_c
                local_v = _find_motif_and_homopolymer_spans(
                    "".join(opt_codons[win_lo_c:win_hi_c]),
                    re_motifs,
                    explicit_motifs,
                    max_homopolymer_bp,
                )
                target_fixed = not any(sp.start < loc_ve and loc_vs < sp.end for sp in local_v)
                if target_fixed and len(local_v) < len(orig_local):
                    cand_key = (-len(local_v), weights.get(alt_c, min_cai_weight))
                    if best_single is None or cand_key > (best_single[0], best_single[1]):
                        best_single = (cand_key[0], cand_key[1], ci, alt_c)
            opt_codons[ci] = cur_c

        if best_single is not None:
            _, _, win_ci, win_c = best_single
            opt_codons[win_ci] = win_c
            continue

        # Fallback: 2-codon joint synonymous swap across codons spanning the violation
        span_indices = [ci for ci in range(c_lo, c_hi + 1) if len(codon_choices[ci]) > 1]
        best_pair: tuple[int, float, int, str, int, str] | None = None
        if len(span_indices) >= 2:
            win_lo_c = max(0, span_indices[0] - margin_codons)
            win_hi_c = min(n_codons, span_indices[-1] + margin_codons + 1)
            win_lo = win_lo_c * 3
            orig_local = _find_motif_and_homopolymer_spans(
                "".join(opt_codons[win_lo_c:win_hi_c]),
                re_motifs,
                explicit_motifs,
                max_homopolymer_bp,
            )
            loc_vs = target_v.start - win_lo
            loc_ve = target_v.end - win_lo
            for a_idx, b_idx in combinations(span_indices, 2):
                orig_a, orig_b = opt_codons[a_idx], opt_codons[b_idx]
                for ca, cb in product(codon_choices[a_idx], codon_choices[b_idx]):
                    opt_codons[a_idx] = ca
                    opt_codons[b_idx] = cb
                    local_v = _find_motif_and_homopolymer_spans(
                        "".join(opt_codons[win_lo_c:win_hi_c]),
                        re_motifs,
                        explicit_motifs,
                        max_homopolymer_bp,
                    )
                    target_fixed = not any(sp.start < loc_ve and loc_vs < sp.end for sp in local_v)
                    if target_fixed and len(local_v) < len(orig_local):
                        cand_key = (
                            -len(local_v),
                            weights.get(ca, min_cai_weight) + weights.get(cb, min_cai_weight),
                        )
                        if best_pair is None or cand_key > (best_pair[0], best_pair[1]):
                            best_pair = (cand_key[0], cand_key[1], a_idx, ca, b_idx, cb)
                opt_codons[a_idx], opt_codons[b_idx] = orig_a, orig_b

        if best_pair is not None:
            _, _, i1, c1, i2, c2 = best_pair
            opt_codons[i1] = c1
            opt_codons[i2] = c2
        else:
            break

    # Pass 3: Sliding GC-window smoothing without introducing forbidden sites or homopolymers
    if gc_min_pct > 0.0 or gc_max_pct < 100.0:
        stuck_windows: set[int] = set()
        for _ in range(repair_limit):
            cur_dna = "".join(opt_codons)
            _, _, win_gcs, eff_win, _ = _compute_gc_window_stats(
                cur_dna, gc_window_bp, gc_min_pct, gc_max_pct
            )
            worst_win: tuple[float, int, bool] | None = None
            for w_idx, pct in enumerate(win_gcs):
                if w_idx in stuck_windows:
                    continue
                if pct < gc_min_pct - 1e-9:
                    dev = gc_min_pct - pct
                    if worst_win is None or dev > worst_win[0]:
                        worst_win = (dev, w_idx, True)
                elif pct > gc_max_pct + 1e-9:
                    dev = pct - gc_max_pct
                    if worst_win is None or dev > worst_win[0]:
                        worst_win = (dev, w_idx, False)

            if worst_win is None:
                break

            _, w_idx, need_higher = worst_win
            c_lo = w_idx // 3
            c_hi = min(n_codons - 1, (w_idx + eff_win - 1) // 3)
            dna_len = len(cur_dna)

            best_gc_swap: tuple[float, float, int, str] | None = None
            for ci in range(c_lo, c_hi + 1):
                cur_c = opt_codons[ci]
                if len(codon_choices[ci]) <= 1:
                    continue
                cur_gc_cnt = cur_c.count("G") + cur_c.count("C")

                # Local motif/homopolymer safety slice
                m_lo_c = max(0, ci - margin_codons)
                m_hi_c = min(n_codons, ci + margin_codons + 1)
                base_local_motifs = len(
                    _find_motif_and_homopolymer_spans(
                        "".join(opt_codons[m_lo_c:m_hi_c]),
                        re_motifs,
                        explicit_motifs,
                        max_homopolymer_bp,
                    )
                )

                # Local GC windows touching codon ci
                w_lo = max(0, ci * 3 - eff_win + 1)
                w_hi = min(dna_len - eff_win, ci * 3 + 2)
                base_penalty = sum(
                    max(0.0, gc_min_pct - win_gcs[s], win_gcs[s] - gc_max_pct)
                    for s in range(w_lo, w_hi + 1)
                )

                for alt_c in codon_choices[ci]:
                    if alt_c == cur_c:
                        continue
                    alt_gc_cnt = alt_c.count("G") + alt_c.count("C")
                    if need_higher and alt_gc_cnt <= cur_gc_cnt:
                        continue
                    if not need_higher and alt_gc_cnt >= cur_gc_cnt:
                        continue

                    opt_codons[ci] = alt_c
                    new_local_motifs = len(
                        _find_motif_and_homopolymer_spans(
                            "".join(opt_codons[m_lo_c:m_hi_c]),
                            re_motifs,
                            explicit_motifs,
                            max_homopolymer_bp,
                        )
                    )
                    if new_local_motifs > base_local_motifs:
                        continue

                    # Compute updated local window GCs in O(eff_win)
                    cand_dna = "".join(opt_codons)
                    new_penalty = 0.0
                    for s in range(w_lo, w_hi + 1):
                        sub = cand_dna[s : s + eff_win]
                        sub_pct = 100.0 * (sub.count("G") + sub.count("C")) / eff_win
                        new_penalty += max(0.0, gc_min_pct - sub_pct, sub_pct - gc_max_pct)

                    improvement = base_penalty - new_penalty
                    if improvement > 1e-6:
                        cand_rank = (round(improvement, 6), weights.get(alt_c, min_cai_weight))
                        if best_gc_swap is None or cand_rank > (best_gc_swap[0], best_gc_swap[1]):
                            best_gc_swap = (cand_rank[0], cand_rank[1], ci, alt_c)
                opt_codons[ci] = cur_c

            if best_gc_swap is not None:
                _, _, win_ci, win_c = best_gc_swap
                opt_codons[win_ci] = win_c
            else:
                stuck_windows.add(w_idx)

    opt_dna = "".join(opt_codons)
    expected_aa = "".join(target_aas)
    translated_aa = _translate_dna_strict(opt_dna, bio_tbl, start_as_met=has_start_met)
    if translated_aa != expected_aa:
        raise BiologicalFailureError(
            "Post-optimization translation verification failed: amino-acid identity was not preserved 100%.",
            code="AA_INVARIANT_FAILED",
        )

    cai_before = calc_cai(orig_dna_for_metrics, weights, min_weight=min_cai_weight) if orig_dna_for_metrics else None
    cai_after = calc_cai(opt_dna, weights, min_weight=min_cai_weight)
    gc_before = round(calc_gc_percent(orig_dna_for_metrics), 2) if orig_dna_for_metrics else None
    gc_after = round(calc_gc_percent(opt_dna), 2)
    gc_win_min, gc_win_max, _, _, gc_liabilities = _compute_gc_window_stats(
        opt_dna, gc_window_bp, gc_min_pct, gc_max_pct
    )

    rem_motif_liabilities = _find_motif_and_homopolymer_spans(
        opt_dna, re_motifs, explicit_motifs, max_homopolymer_bp
    )
    remaining_liabilities = sorted(
        [*rem_motif_liabilities, *gc_liabilities],
        key=lambda sp: (sp.start, sp.end, sp.kind),
    )

    if orig_dna_for_metrics is not None:
        orig_motif_liabilities = _find_motif_and_homopolymer_spans(
            orig_dna_for_metrics, re_motifs, explicit_motifs, max_homopolymer_bp
        )
        baseline_forbidden_count = len(orig_motif_liabilities)
        codons_changed = sum(1 for a, b in zip(orig_codons, opt_codons, strict=True) if a != b)
    else:
        baseline_forbidden_count = len(initial_motif_liabilities)
        codons_changed = 0

    forbidden_sites_removed = max(0, baseline_forbidden_count - len(rem_motif_liabilities))

    n_rem_sites = sum(
        1 for sp in rem_motif_liabilities if sp.kind in {"restriction_site", "avoid_motif"}
    )
    n_rem_hps = sum(1 for sp in rem_motif_liabilities if sp.kind == "homopolymer")
    if n_rem_sites > 0:
        warnings.append(
            f"{n_rem_sites} unavoidable restriction/motif site(s) remain due to amino-acid constraints."
        )
    if n_rem_hps > 0:
        warnings.append(
            f"{n_rem_hps} homopolymer run(s) > {max_homopolymer_bp} bp remain due to amino-acid constraints."
        )
    if gc_liabilities:
        warnings.append(
            f"{len(gc_liabilities)} sliding {gc_window_bp}-bp window(s) remain outside [{gc_min_pct}%, {gc_max_pct}%]."
        )
    internal_stops = expected_aa[:-1].count("*") if expected_aa.endswith("*") else expected_aa.count("*")
    if internal_stops > 0:
        warnings.append(f"Target CDS contains {internal_stops} internal stop codon(s).")

    return OptimizationCoreResult(
        optimized_dna=opt_dna,
        amino_acid_sequence=expected_aa,
        host_organism=host_table.host_id,
        genetic_code=resolved_code,
        cai_before=cai_before,
        cai_after=cai_after,
        gc_percent_before=gc_before,
        gc_percent_after=gc_after,
        gc_window_min_pct=gc_win_min,
        gc_window_max_pct=gc_win_max,
        synonymous_codons_changed=codons_changed,
        forbidden_sites_removed=forbidden_sites_removed,
        remaining_liabilities=remaining_liabilities,
        warnings=warnings,
    )


def _select_cds_feature(record: SequenceRecord, cds_feature: str | None) -> Feature | None:
    if cds_feature is not None and cds_feature.strip():
        target = cds_feature.strip()
        for feat in record.current.features:
            if feat.id == target or feat.label == target:
                return feat
        raise ValueError(f"CDS feature `{target}` not found in record `{record.id}`.")
    cds_list = [f for f in record.current.features if f.type.upper() == "CDS"]
    return cds_list[0] if cds_list else None


def _apply_optimized_cds_to_record(
    record: SequenceRecord,
    *,
    cds_feat: Feature | None,
    opt_dna: str,
    host_organism: HostOrganism,
    genetic_code: int,
    actor: str,
) -> SequenceRecord:
    """Replace the target CDS (or entire sequence) and record an immutable `HistoryNode`."""
    full_seq = record.sequence_str().upper().replace("U", "T")
    seq_len = len(full_seq)

    if cds_feat is None:
        new_seq = opt_dna
        new_features: list[Feature] = []
        for feat in record.current.features:
            if feat.end <= len(new_seq) and feat.start < len(new_seq):
                new_features.append(feat.model_copy(deep=True))
        new_primers = [
            p.model_copy(deep=True)
            for p in record.current.primers
            if p.end <= len(new_seq) and p.start <= len(new_seq)
        ]
        candidate = record.model_copy(
            update={
                "current": CurrentState(
                    length=len(new_seq),
                    sha256=compute_seq_sha256(new_seq),
                    seq=chunk_sequence_80(new_seq),
                    features=new_features,
                    primers=new_primers,
                    structures_3d=list(record.current.structures_3d),
                    methylation=dict(record.current.methylation),
                    notes=record.current.notes,
                )
            }
        )
        diff = diff_states(record, candidate)
        return record_operation(
            record,
            tool="codon_optimize",
            patch=diff.patch,
            actor=actor,  # type: ignore[arg-type]
            params={
                "host_organism": host_organism,
                "genetic_code": genetic_code,
                "cds_feature": None,
            },
        )

    replacement_dna = opt_dna if cds_feat.strand == 1 else reverse_complement(opt_dna, "DNA")
    orig_span_len = CircularInterval(
        start=cds_feat.start, end=cds_feat.end, strand=cds_feat.strand
    ).length(seq_len, record.topology)
    delta = len(replacement_dna) - orig_span_len

    if cds_feat.start <= cds_feat.end:
        new_seq = full_seq[: cds_feat.start] + replacement_dna + full_seq[cds_feat.end :]
        new_features = []
        for feat in record.current.features:
            if feat.id == cds_feat.id:
                new_features.append(
                    feat.model_copy(update={"end": cds_feat.start + len(replacement_dna)})
                )
            elif delta == 0:
                new_features.append(feat.model_copy(deep=True))
            elif feat.start >= cds_feat.end:
                new_features.append(
                    feat.model_copy(update={"start": feat.start + delta, "end": feat.end + delta})
                )
            elif feat.start <= cds_feat.start and feat.end >= cds_feat.end:
                new_features.append(feat.model_copy(update={"end": feat.end + delta}))
            else:
                new_features.append(feat.model_copy(deep=True))
    else:
        # Origin-wrapping circular CDS
        if delta != 0:
            raise ValueError(
                "Changing length of an origin-wrapping circular CDS (`preserve_terminal_stop=False`) is unsupported; rotate origin first."
            )
        tail_len = seq_len - cds_feat.start
        new_seq = (
            replacement_dna[tail_len:]
            + full_seq[cds_feat.end : cds_feat.start]
            + replacement_dna[:tail_len]
        )
        new_features = [f.model_copy(deep=True) for f in record.current.features]

    new_primers = [p.model_copy(deep=True) for p in record.current.primers] if delta == 0 else []
    candidate = record.model_copy(
        update={
            "current": CurrentState(
                length=len(new_seq),
                sha256=compute_seq_sha256(new_seq),
                seq=chunk_sequence_80(new_seq),
                features=new_features,
                primers=new_primers,
                structures_3d=list(record.current.structures_3d),
                methylation=dict(record.current.methylation),
                notes=record.current.notes,
            )
        }
    )
    diff = diff_states(record, candidate)
    updated = record_operation(
        record,
        tool="codon_optimize",
        patch=diff.patch,
        actor=actor,  # type: ignore[arg-type]
        params={
            "host_organism": host_organism,
            "genetic_code": genetic_code,
            "cds_feature": cds_feat.id,
        },
    )
    return updated


def execute(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> OutputModel:
    """Execute deterministic codon optimization or protein back-translation."""
    source_record: SequenceRecord | None = None
    dna_cds: str | None = None
    protein_seq: str | None = None
    cds_feat: Feature | None = None

    if inp.protein_sequence is not None and inp.protein_sequence.strip():
        if inp.record is not None or inp.input_path is not None:
            raise ValueError(
                "Provide either `protein_sequence` or `record`/`input_path`, not both."
            )
        protein_seq = inp.protein_sequence.strip()
    elif inp.record is not None:
        source_record = inp.record
    elif inp.input_path is not None:
        source_record = load_sequence(resolve_tool_input_path(inp.input_path, ctx))
    elif inp.sequence is not None and inp.sequence.strip():
        cleaned = "".join(inp.sequence.split()).upper()
        if any(ch in _PROTEIN_ONLY_CHARS for ch in cleaned) or not (set(cleaned) <= _IUPAC_DNA_CHARS):
            protein_seq = cleaned
        else:
            dna_cds = cleaned
    else:
        raise ValueError(
            "Provide `record`, `input_path`, `sequence`, or `protein_sequence` to `codon_optimize`."
        )

    if source_record is not None:
        if source_record.molecule == "PROTEIN":
            protein_seq = source_record.sequence_str()
            source_record = None
        else:
            cds_feat = _select_cds_feature(source_record, inp.cds_feature)
            full_seq = source_record.sequence_str().upper().replace("U", "T")
            if cds_feat is not None:
                dna_cds = CircularInterval(
                    start=cds_feat.start,
                    end=cds_feat.end,
                    strand=cds_feat.strand,
                ).extract(full_seq, source_record.topology, orient_by_strand=True, molecule="DNA")
            else:
                dna_cds = full_seq

    core = optimize_cds_sequence(
        dna_cds=dna_cds,
        protein_seq=protein_seq,
        host_organism=inp.host_organism,
        genetic_code=inp.genetic_code,
        avoid_enzymes=inp.avoid_enzymes,
        avoid_motifs=inp.avoid_motifs,
        max_homopolymer_bp=inp.max_homopolymer_bp,
        gc_window_bp=inp.gc_window_bp,
        gc_min_pct=inp.gc_min_pct,
        gc_max_pct=inp.gc_max_pct,
        preserve_terminal_stop=inp.preserve_terminal_stop,
        max_repair_passes=settings.max_repair_passes,
        min_cai_weight=settings.min_cai_weight,
        enforce_atg_start=settings.enforce_atg_start,
        workspace_root=ctx.workspace_root,
    )

    output_record: SequenceRecord | None = None
    if source_record is not None:
        output_record = _apply_optimized_cds_to_record(
            source_record,
            cds_feat=cds_feat,
            opt_dna=core.optimized_dna,
            host_organism=core.host_organism,
            genetic_code=core.genetic_code,
            actor=inp.actor,
        )
    elif inp.output_path is not None:
        base_id = inp.output_path.stem or f"codon_opt_{core.host_organism}"
        output_record = SequenceRecord.from_sequence(
            core.optimized_dna,
            id=base_id,
            name=base_id,
            molecule="DNA",
            topology="linear",
            features=[
                Feature(
                    id="cds_optimized",
                    label="cds_optimized",
                    type="CDS",
                    start=0,
                    end=len(core.optimized_dna),
                    strand=1,
                )
            ],
        )

    saved_path: Path | None = None
    if inp.output_path is not None:
        if output_record is None:
            output_record = SequenceRecord.from_sequence(
                core.optimized_dna,
                id=inp.output_path.stem or f"codon_opt_{core.host_organism}",
                molecule="DNA",
                topology="linear",
            )
        saved_path = save_sequence(output_record, resolve_tool_output_path(inp.output_path, ctx))

    return OutputModel(
        optimized_sequence=core.optimized_dna,
        amino_acid_sequence=core.amino_acid_sequence,
        host_organism=core.host_organism,
        genetic_code=core.genetic_code,
        cai_before=core.cai_before,
        cai_after=core.cai_after,
        gc_percent_before=core.gc_percent_before,
        gc_percent_after=core.gc_percent_after,
        gc_window_min_pct=core.gc_window_min_pct,
        gc_window_max_pct=core.gc_window_max_pct,
        synonymous_codons_changed=core.synonymous_codons_changed,
        forbidden_sites_removed=core.forbidden_sites_removed,
        remaining_liabilities=core.remaining_liabilities,
        output_record=output_record,
        output_path=saved_path,
        warnings=core.warnings,
    )


SPEC = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
