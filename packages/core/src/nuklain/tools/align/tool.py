"""Circular- and strand-aware sequence alignment, progressive MSA, and Sanger/Nanopore plasmid QC (`align`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import bisect
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

from Bio.Align import PairwiseAligner, substitution_matrices

from nuklain.io.abif import extract_abif_trace, mott_quality_trim
from nuklain.io.dispatch import load_sequence, load_sequences, save_sequence
from nuklain.io.fasta import loads_fasta
from nuklain.model import (
    Feature,
    MoleculeType,
    SequenceRecord,
    Strand,
    Topology,
    reverse_complement,
)
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.align.schema import (
    AlignMode,
    CdsImpact,
    CdsImpactKind,
    CoverageGap,
    DoublePeakAlert,
    InputModel,
    MsaSummary,
    OutputModel,
    PairwiseResult,
    ReadAlignmentSummary,
    SettingsModel,
    VariantCall,
)
from nuklain.tools.translate.codon_tables import GeneticCodeTable, get_genetic_code

_MANIFEST = load_tool_manifest(__file__)

_NUCLEIC_CHARS = frozenset("ACGTUNRYWSKMBDHV")
_PROTEIN_ONLY_CHARS = frozenset("EFILPQZJO*")
_BLOSUM62_ALPHABET = frozenset("ARNDCQEGHILKMFPSTWYVBZX*")

_IUPAC_SET_TO_BASE: dict[frozenset[str], str] = {
    frozenset({"A"}): "A",
    frozenset({"C"}): "C",
    frozenset({"G"}): "G",
    frozenset({"T"}): "T",
    frozenset({"A", "G"}): "R",
    frozenset({"C", "T"}): "Y",
    frozenset({"G", "C"}): "S",
    frozenset({"A", "T"}): "W",
    frozenset({"G", "T"}): "K",
    frozenset({"A", "C"}): "M",
    frozenset({"C", "G", "T"}): "B",
    frozenset({"A", "G", "T"}): "D",
    frozenset({"A", "C", "T"}): "H",
    frozenset({"A", "C", "G"}): "V",
    frozenset({"A", "C", "G", "T"}): "N",
}


@dataclass(frozen=True)
class _LoadedRead:
    read_id: str
    source_format: str
    raw_seq: str
    aligned_seq: str
    phred: list[int]
    trim_start: int
    trim_end: int
    double_peaks: list[dict[str, Any]]
    record: SequenceRecord


@dataclass(frozen=True)
class _ComputedAlignment:
    t_blocks: list[tuple[int, int]]
    q_blocks: list[tuple[int, int]]
    score: float


def _infer_molecule(seq: str, hint: MoleculeType | None = None) -> MoleculeType:
    if hint is not None:
        return hint
    upper = seq.upper()
    if any(ch in _PROTEIN_ONLY_CHARS for ch in upper) or any(ch not in _NUCLEIC_CHARS for ch in upper):
        return "PROTEIN"
    if "U" in upper and "T" not in upper:
        return "RNA"
    return "DNA"


def _sanitize_for_aligner(seq: str, molecule: MoleculeType) -> str:
    upper = seq.upper()
    if molecule == "PROTEIN":
        return "".join(ch if ch in _BLOSUM62_ALPHABET else "X" for ch in upper)
    return upper.replace("U", "T")


def _make_aligner(
    *,
    molecule: MoleculeType,
    settings: SettingsModel,
    strategy: str | None = None,
) -> PairwiseAligner:
    mode_eff = strategy or settings.alignment_mode
    if molecule == "PROTEIN":
        mat = substitution_matrices.load("BLOSUM62")  # type: ignore[no-untyped-call]
        aligner = PairwiseAligner(  # type: ignore[no-untyped-call]
            mode="local" if mode_eff == "local" else "global",
            substitution_matrix=mat,
            open_gap_score=-10.0,
            extend_gap_score=-1.0,
        )
    else:
        aligner = PairwiseAligner(  # type: ignore[no-untyped-call]
            mode="local" if mode_eff == "local" else "global",
            match_score=settings.match_score,
            mismatch_score=settings.mismatch_score,
            open_gap_score=settings.open_gap_score,
            extend_gap_score=settings.extend_gap_score,
        )
    if mode_eff == "semi_global":
        aligner.end_deletion_score = 0.0
        aligner.end_insertion_score = 0.0
    elif mode_eff == "global":
        ext = -1.0 if molecule == "PROTEIN" else settings.extend_gap_score
        aligner.end_deletion_score = ext
        aligner.end_insertion_score = ext
    return aligner


def _merge_blocks(
    blocks: Sequence[tuple[tuple[int, int], tuple[int, int]]],
) -> tuple[list[tuple[int, int]], list[tuple[int, int]]]:
    t_out: list[tuple[int, int]] = []
    q_out: list[tuple[int, int]] = []
    for (ts, te), (qs, qe) in blocks:
        if te <= ts or qe <= qs:
            continue
        if t_out and t_out[-1][1] == ts and q_out[-1][1] == qs:
            t_out[-1] = (t_out[-1][0], te)
            q_out[-1] = (q_out[-1][0], qe)
        else:
            t_out.append((ts, te))
            q_out.append((qs, qe))
    return t_out, q_out


def _anchor_runs(
    target_seq: str,
    query_seq: str,
    *,
    k: int = 24,
) -> list[tuple[int, int, int]]:
    """Find monotonic unique exact anchor runs `(t_start, q_start, length)` between two long sequences."""
    t_len = len(target_seq)
    q_len = len(query_seq)
    if t_len < k or q_len < k:
        return []

    q_index: dict[str, int] = {}
    dup: set[str] = set()
    for qi in range(0, q_len - k + 1, 8):
        kmer = query_seq[qi : qi + k]
        if kmer in dup:
            continue
        if kmer in q_index:
            dup.add(kmer)
            q_index.pop(kmer, None)
        else:
            q_index[kmer] = qi

    raw_hits: list[tuple[int, int]] = []
    t_dup: set[str] = set()
    seen_t: dict[str, int] = {}
    for ti in range(t_len - k + 1):
        kmer = target_seq[ti : ti + k]
        if kmer in q_index:
            if kmer in t_dup:
                continue
            if kmer in seen_t:
                t_dup.add(kmer)
            else:
                seen_t[kmer] = ti
                raw_hits.append((ti, q_index[kmer]))

    filtered = [(ti, qi) for ti, qi in raw_hits if target_seq[ti : ti + k] not in t_dup]
    if not filtered:
        return []

    # Longest strictly increasing subsequence in q_pos ordered by t_pos (O(M log M) patience sort).
    filtered.sort(key=lambda pair: (pair[0], pair[1]))
    tails_q: list[int] = []
    tails_idx: list[int] = []
    prev_idx = [-1] * len(filtered)

    for i, (_ti, qi) in enumerate(filtered):
        pos = bisect.bisect_left(tails_q, qi)
        if pos == len(tails_q):
            tails_q.append(qi)
            tails_idx.append(i)
        else:
            tails_q[pos] = qi
            tails_idx[pos] = i
        if pos > 0:
            prev_idx[i] = tails_idx[pos - 1]

    chain: list[tuple[int, int]] = []
    cur = tails_idx[-1]
    while cur != -1:
        chain.append(filtered[cur])
        cur = prev_idx[cur]
    chain.reverse()

    # Extend each anchor left/right greedily and merge overlapping runs without crossing boundaries.
    runs: list[tuple[int, int, int]] = []
    min_t = 0
    min_q = 0
    for ti, qi in chain:
        if ti < min_t or qi < min_q:
            continue
        ts = ti
        qs = qi
        while ts > min_t and qs > min_q and target_seq[ts - 1] == query_seq[qs - 1]:
            ts -= 1
            qs -= 1
        te = ti + k
        qe = qi + k
        while te < t_len and qe < q_len and target_seq[te] == query_seq[qe]:
            te += 1
            qe += 1
        if runs and ts <= runs[-1][0] + runs[-1][2] and qs <= runs[-1][1] + runs[-1][2] and (te - ts) == (qe - qs) and (ts - qs) == (runs[-1][0] - runs[-1][1]):
            prev_ts, prev_qs, prev_len = runs[-1]
            new_end_t = max(prev_ts + prev_len, te)
            runs[-1] = (prev_ts, prev_qs, new_end_t - prev_ts)
            min_t = new_end_t
            min_q = prev_qs + (new_end_t - prev_ts)
        else:
            runs.append((ts, qs, te - ts))
            min_t = te
            min_q = qe
    return runs


def _run_pair_aligner(
    aligner: PairwiseAligner,
    target_seq: str,
    query_seq: str,
    *,
    molecule: MoleculeType,
    settings: SettingsModel,
    strategy: str | None = None,
) -> _ComputedAlignment:
    t_len = len(target_seq)
    q_len = len(query_seq)
    if t_len == 0 or q_len == 0:
        return _ComputedAlignment([], [], 0.0)

    t_safe = _sanitize_for_aligner(target_seq, molecule)
    q_safe = _sanitize_for_aligner(query_seq, molecule)

    # Fast exact path for small DP matrices
    if t_len * q_len <= 1_500_000:
        aln = next(iter(aligner.align(t_safe, q_safe)))  # type: ignore[no-untyped-call]
        t_raw, q_raw = aln.aligned
        t_blocks = [(int(s), int(e)) for s, e in t_raw]
        q_blocks = [(int(s), int(e)) for s, e in q_raw]
        return _ComputedAlignment(t_blocks, q_blocks, float(aln.score))

    # Sub-window seeding for short query vs very large target (e.g. Sanger read vs chromosome)
    if t_len > 2 * q_len and q_len <= 2500:
        k = min(11, max(6, q_len // 4))
        q_kmers: dict[str, list[int]] = {}
        for qi in range(0, q_len - k + 1):
            q_kmers.setdefault(q_safe[qi : qi + k], []).append(qi)
        diag_counts: Counter[int] = Counter()
        diag_bounds: dict[int, list[int]] = {}
        for ti in range(0, t_len - k + 1):
            hits = q_kmers.get(t_safe[ti : ti + k])
            if hits:
                for qi in hits:
                    bin_d = (ti - qi) // 32
                    diag_counts[bin_d] += 1
                    b = diag_bounds.setdefault(bin_d, [ti, ti + k])
                    if ti < b[0]:
                        b[0] = ti
                    if ti + k > b[1]:
                        b[1] = ti + k
        if diag_counts:
            best_bin, _ = diag_counts.most_common(1)[0]
            pad = max(60, q_len // 2)
            win_s = max(0, diag_bounds[best_bin][0] - pad)
            win_e = min(t_len, diag_bounds[best_bin][1] + pad)
            if (win_e - win_s) * q_len <= 2_500_000:
                sub_aln = next(iter(aligner.align(t_safe[win_s:win_e], q_safe)))  # type: ignore[no-untyped-call]
                t_raw, q_raw = sub_aln.aligned
                return _ComputedAlignment(
                    [(int(s) + win_s, int(e) + win_s) for s, e in t_raw],
                    [(int(s), int(e)) for s, e in q_raw],
                    float(sub_aln.score),
                )

    # Anchor-guided exact gap-window alignment for two long sequences (e.g. 6kb+ plasmids)
    runs = _anchor_runs(t_safe, q_safe, k=24)
    if len(runs) >= 2:
        pieces: list[tuple[tuple[int, int], tuple[int, int]]] = []
        total_score = 0.0
        cur_t = 0
        cur_q = 0
        match_sc = settings.match_score if molecule != "PROTEIN" else 4.0
        global_aligner = _make_aligner(molecule=molecule, settings=settings, strategy="global")
        mode_eff = strategy or settings.alignment_mode

        for idx, (ts, qs, rlen) in enumerate(runs):
            if ts > cur_t and qs > cur_q:
                if idx == 0 and mode_eff != "global":
                    sub = next(iter(aligner.align(t_safe[cur_t:ts], q_safe[cur_q:qs])))  # type: ignore[no-untyped-call]
                else:
                    sub = next(iter(global_aligner.align(t_safe[cur_t:ts], q_safe[cur_q:qs])))  # type: ignore[no-untyped-call]
                total_score += float(sub.score)
                for (st, et), (sq, eq) in zip(sub.aligned[0], sub.aligned[1], strict=True):
                    pieces.append(((cur_t + int(st), cur_t + int(et)), (cur_q + int(sq), cur_q + int(eq))))
            elif ts > cur_t or qs > cur_q:
                gap_len = max(ts - cur_t, qs - cur_q)
                open_sc = -10.0 if molecule == "PROTEIN" else settings.open_gap_score
                ext_sc = -1.0 if molecule == "PROTEIN" else settings.extend_gap_score
                if idx > 0 or mode_eff == "global":
                    total_score += open_sc + max(0, gap_len - 1) * ext_sc
            pieces.append(((ts, ts + rlen), (qs, qs + rlen)))
            total_score += rlen * match_sc
            cur_t = ts + rlen
            cur_q = qs + rlen

        if cur_t < t_len and cur_q < q_len:
            tail_aln = aligner if mode_eff != "global" else global_aligner
            sub = next(iter(tail_aln.align(t_safe[cur_t:t_len], q_safe[cur_q:q_len])))  # type: ignore[no-untyped-call]
            total_score += float(sub.score)
            for (st, et), (sq, eq) in zip(sub.aligned[0], sub.aligned[1], strict=True):
                pieces.append(((cur_t + int(st), cur_t + int(et)), (cur_q + int(sq), cur_q + int(eq))))
        elif (cur_t < t_len or cur_q < q_len) and mode_eff == "global":
            gap_len = max(t_len - cur_t, q_len - cur_q)
            open_sc = -10.0 if molecule == "PROTEIN" else settings.open_gap_score
            ext_sc = -1.0 if molecule == "PROTEIN" else settings.extend_gap_score
            total_score += open_sc + max(0, gap_len - 1) * ext_sc

        t_merged, q_merged = _merge_blocks(pieces)
        return _ComputedAlignment(t_merged, q_merged, total_score)

    aln = next(iter(aligner.align(t_safe, q_safe)))  # type: ignore[no-untyped-call]
    t_raw, q_raw = aln.aligned
    return _ComputedAlignment(
        [(int(s), int(e)) for s, e in t_raw],
        [(int(s), int(e)) for s, e in q_raw],
        float(aln.score),
    )


def _resolve_reference(inp: InputModel, ctx: ActionContext) -> SequenceRecord:
    rec: SequenceRecord | None = inp.reference or inp.record
    if rec is not None:
        rec = rec.model_copy(deep=True)
    elif inp.reference_path is not None:
        rec = load_sequence(resolve_tool_input_path(inp.reference_path, ctx))
    elif inp.reference_sequence is not None:
        clean = "".join(inp.reference_sequence.split()).upper()
        if not clean:
            raise ValueError("`reference_sequence` must not be empty.")
        mol = _infer_molecule(clean)
        topo: Topology = inp.reference_topology or ("linear" if mol == "PROTEIN" else "circular")
        rec = SequenceRecord.from_sequence(clean, id="reference", name="reference", molecule=mol, topology=topo)
    else:
        raise ValueError("Reference sequence is required (`reference`, `record`, `reference_path`, or `reference_sequence`).")

    if inp.reference_topology is not None and inp.reference_topology != rec.topology:
        if rec.molecule == "PROTEIN" and inp.reference_topology == "circular":
            raise ValueError("PROTEIN reference cannot have circular topology.")
        rec = rec.model_copy(update={"topology": inp.reference_topology})
    return rec


def _record_to_loaded_read(
    rec: SequenceRecord,
    *,
    source_format: str,
    settings: SettingsModel,
) -> _LoadedRead:
    raw_seq = rec.sequence_str()
    trace = extract_abif_trace(rec)
    if trace:
        phred = [int(q) for q in trace.get("phred", [])]
        if len(phred) != len(raw_seq):
            phred = [30] * len(raw_seq)
        trim_s = int(trace.get("trim_start", 0))
        trim_e = int(trace.get("trim_end", len(raw_seq)))
        if settings.trim_quality and trim_e <= trim_s and len(raw_seq) > 0:
            trim_s, trim_e = mott_quality_trim(phred, cutoff=settings.trim_cutoff)
        aligned_seq = (
            raw_seq[trim_s:trim_e]
            if (settings.trim_quality and 0 <= trim_s < trim_e <= len(raw_seq))
            else raw_seq
        )
        if not aligned_seq:
            aligned_seq = raw_seq
            trim_s, trim_e = 0, len(raw_seq)
        raw_dps = trace.get("double_peaks", [])
        dps = [
            dp
            for dp in raw_dps
            if isinstance(dp, dict) and float(dp.get("ratio", 0.0)) >= settings.secondary_peak_ratio
        ]
        return _LoadedRead(
            read_id=rec.id,
            source_format=str(trace.get("format", source_format)),
            raw_seq=raw_seq,
            aligned_seq=aligned_seq,
            phred=phred,
            trim_start=trim_s,
            trim_end=trim_e,
            double_peaks=dps,
            record=rec,
        )
    return _LoadedRead(
        read_id=rec.id,
        source_format=source_format,
        raw_seq=raw_seq,
        aligned_seq=raw_seq,
        phred=[40] * len(raw_seq),
        trim_start=0,
        trim_end=len(raw_seq),
        double_peaks=[],
        record=rec,
    )


def _load_single_query(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> _LoadedRead:
    if inp.query is not None:
        return _record_to_loaded_read(inp.query, source_format="record", settings=settings)
    if inp.query_path is not None:
        resolved = resolve_tool_input_path(inp.query_path, ctx)
        rec = load_sequence(resolved)
        return _record_to_loaded_read(rec, source_format=resolved.suffix.lstrip(".") or "file", settings=settings)
    if inp.query_sequence is not None:
        clean = "".join(inp.query_sequence.split()).upper()
        if not clean:
            raise ValueError("`query_sequence` must not be empty.")
        mol = _infer_molecule(clean)
        rec = SequenceRecord.from_sequence(clean, id="query", molecule=mol, topology="linear")
        return _record_to_loaded_read(rec, source_format="inline", settings=settings)
    raise ValueError("Query sequence is required (`query`, `query_path`, or `query_sequence`).")


def _load_reads_list(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> list[_LoadedRead]:
    items: list[Any] = list(inp.reads)
    if inp.input_path is not None:
        items.append(inp.input_path)
    if inp.input_paths:
        items.extend(inp.input_paths)
    if not items:
        raise ValueError("Provide `reads`, `input_path`, or `input_paths` for `verify_plasmid`.")

    loaded: list[_LoadedRead] = []
    for idx, item in enumerate(items, start=1):
        if isinstance(item, SequenceRecord):
            loaded.append(_record_to_loaded_read(item, source_format="record", settings=settings))
        elif isinstance(item, dict):
            if "current" in item and "id" in item:
                rec = SequenceRecord.model_validate(item)
                loaded.append(_record_to_loaded_read(rec, source_format="record", settings=settings))
            else:
                rid = str(item.get("id") or item.get("name") or f"read_{idx}")
                seq_raw = str(item.get("sequence") or item.get("seq") or "").strip()
                if not seq_raw and "path" in item:
                    resolved = resolve_tool_input_path(Path(str(item["path"])), ctx)
                    for rec in load_sequences(resolved):
                        loaded.append(
                            _record_to_loaded_read(rec, source_format=resolved.suffix.lstrip(".") or "file", settings=settings)
                        )
                    continue
                if not seq_raw:
                    raise ValueError(f"Read entry at index {idx - 1} is missing `sequence` or `path`.")
                rec = SequenceRecord.from_sequence(seq_raw, id=rid, molecule="DNA", topology="linear")
                loaded.append(_record_to_loaded_read(rec, source_format="dict", settings=settings))
        elif isinstance(item, Path) or (isinstance(item, str) and not item.lstrip().startswith(">") and (
            "/" in item or "\\" in item or item.strip().lower().endswith(
                (".ab1", ".abi", ".scf", ".fastq", ".fq", ".fa", ".fasta", ".fna", ".gb", ".gbk", ".nkl", ".nkl.gz", ".dna", ".embl")
            )
        )):
            resolved = resolve_tool_input_path(Path(str(item)), ctx)
            fmt = resolved.suffix.lstrip(".").lower() or "file"
            for rec in load_sequences(resolved):
                loaded.append(_record_to_loaded_read(rec, source_format=fmt, settings=settings))
        elif isinstance(item, str):
            stripped = item.strip()
            if stripped.startswith(">"):
                for rec in loads_fasta(stripped):
                    loaded.append(_record_to_loaded_read(rec, source_format="fasta", settings=settings))
            else:
                clean = "".join(stripped.split()).upper()
                if not clean:
                    raise ValueError(f"Empty read sequence at index {idx - 1}.")
                rec = SequenceRecord.from_sequence(clean, id=f"read_{idx}", molecule="DNA", topology="linear")
                loaded.append(_record_to_loaded_read(rec, source_format="inline", settings=settings))
        else:
            raise ValueError(f"Unsupported read item at index {idx - 1}: {type(item).__name__}")

    if not loaded:
        raise ValueError("No valid reads were loaded for `verify_plasmid`.")
    return loaded


def _compute_cds_impacts(
    *,
    kind: str,
    ref_pos: int,
    ref_end: int,
    query_bases: str,
    length_bp: int,
    ref_seq: str,
    ref_len: int,
    ref_topology: Topology,
    features: Sequence[Feature],
    table: GeneticCodeTable,
) -> list[CdsImpact]:
    impacts: list[CdsImpact] = []
    for feat in features:
        if feat.type.upper() != "CDS":
            continue
        iv = feat.to_interval()
        cds_raw = iv.extract(ref_seq, topology=ref_topology, orient_by_strand=True, molecule="DNA")
        cds_raw_len = len(cds_raw)
        if cds_raw_len < 3:
            continue

        raw_cs = feat.qualifiers.get("codon_start", 1)
        try:
            codon_start = int(raw_cs[0] if isinstance(raw_cs, list) else raw_cs)
        except (TypeError, ValueError, IndexError):
            codon_start = 1
        if codon_start not in (1, 2, 3):
            codon_start = 1

        if kind == "INS":
            if not iv.contains(ref_pos, ref_len, ref_topology):
                continue
            dist_from_start = (
                (ref_pos - feat.start) % ref_len if ref_topology == "circular" else (ref_pos - feat.start)
            )
            if feat.strand == 1 and dist_from_start == 0:
                continue
            if feat.strand == -1 and dist_from_start == 0:
                continue
        else:
            # SNP or DEL: check overlap with CDS interval
            hit_any = False
            for check_pos in range(ref_pos, ref_pos + max(1, length_bp)):
                pos_mod = check_pos % ref_len if ref_topology == "circular" else check_pos
                if iv.contains(pos_mod, ref_len, ref_topology):
                    hit_any = True
                    break
            if not hit_any:
                continue

        dist_from_start = (
            (ref_pos - feat.start) % ref_len if ref_topology == "circular" else (ref_pos - feat.start)
        )
        raw_off = dist_from_start if feat.strand == 1 else (cds_raw_len - 1 - dist_from_start)
        cds_off = raw_off - (codon_start - 1)
        cds_dna = cds_raw[codon_start - 1 :]

        if kind in {"INS", "DEL"}:
            aa_pos = max(1, (cds_off // 3) + 1)
            if length_bp % 3 != 0:
                impacts.append(
                    CdsImpact(
                        feature_id=feat.id,
                        feature_label=feat.label or feat.id,
                        strand=feat.strand,
                        impact="frameshift",
                        codon_index=aa_pos,
                        hgvs_p=f"p.pos{aa_pos}fs",
                    )
                )
            else:
                impact_kind: CdsImpactKind = "inframe_indel"
                if kind == "INS":
                    ins_oriented = (
                        query_bases if feat.strand == 1 else reverse_complement(query_bases, "DNA")
                    )
                    for k in range(0, len(ins_oriented) - 2, 3):
                        if table.is_stop_codon(ins_oriented[k : k + 3]):
                            impact_kind = "nonsense"
                            break
                impacts.append(
                    CdsImpact(
                        feature_id=feat.id,
                        feature_label=feat.label or feat.id,
                        strand=feat.strand,
                        impact=impact_kind,
                        codon_index=aa_pos,
                        hgvs_p=f"p.pos{aa_pos}{'ins' if kind == 'INS' else 'del'}",
                    )
                )
            continue

        # SNP
        if cds_off < 0 or cds_off >= len(cds_dna):
            continue
        codon_idx = cds_off // 3
        in_codon = cds_off % 3
        c_start = codon_idx * 3
        if c_start + 3 > len(cds_dna):
            continue
        ref_codon = cds_dna[c_start : c_start + 3]
        alt_base = (
            query_bases[0] if feat.strand == 1 else reverse_complement(query_bases[0], "DNA")
        )
        alt_chars = list(ref_codon)
        alt_chars[in_codon] = alt_base
        alt_codon = "".join(alt_chars)
        ref_aa = table.translate_codon(ref_codon)
        alt_aa = table.translate_codon(alt_codon)
        if ref_aa == alt_aa:
            snp_impact: CdsImpactKind = "synonymous"
        elif alt_aa == "*" and ref_aa != "*":
            snp_impact = "nonsense"
        else:
            snp_impact = "missense"

        aa_num = codon_idx + 1
        hgvs = f"p.{ref_aa}{aa_num}{alt_aa if snp_impact != 'synonymous' else '='}"
        impacts.append(
            CdsImpact(
                feature_id=feat.id,
                feature_label=feat.label or feat.id,
                strand=feat.strand,
                impact=snp_impact,
                codon_index=aa_num,
                ref_codon=ref_codon,
                alt_codon=alt_codon,
                ref_aa=ref_aa,
                alt_aa=alt_aa,
                hgvs_p=hgvs,
            )
        )
    return impacts


def _extract_cigar_visual_and_variants(
    *,
    computed: _ComputedAlignment,
    target_seq: str,
    query_seq: str,
    ref_len: int,
    ref_topology: Topology,
    ref_molecule: MoleculeType,
    features: Sequence[Feature],
    read_id: str,
    table: GeneticCodeTable,
) -> tuple[
    int,
    int,
    int,
    int,
    int,
    int,
    int,
    int,
    bool,
    str,
    str,
    list[VariantCall],
    dict[int, int],
    set[int],
]:
    t_blocks = computed.t_blocks
    q_blocks = computed.q_blocks
    if not t_blocks or not q_blocks:
        return 0, 0, 0, 0, 0, 0, 0, 0, False, "", "", [], {}, set()

    raw_t_start = t_blocks[0][0]
    raw_t_end = t_blocks[-1][1]
    q_start = q_blocks[0][0]
    q_end = q_blocks[-1][1]
    wraps_origin = ref_topology == "circular" and raw_t_start < ref_len < raw_t_end

    def _feat_hits(pos_mod: int, span: int = 1) -> list[str]:
        hits: list[str] = []
        for f in features:
            iv = f.to_interval()
            if any(iv.contains((pos_mod + off) % ref_len if ref_topology == "circular" else (pos_mod + off), ref_len, ref_topology) for off in range(max(1, span))):
                hits.append(f.label or f.id)
        return hits

    matches = 0
    mismatches = 0
    gaps = 0
    aligned_cols = 0
    variants: list[VariantCall] = []
    q_to_ref: dict[int, int] = {}
    covered_ref_positions: set[int] = set()

    cigar_ops: list[tuple[str, int]] = []
    ref_vis: list[str] = []
    mid_vis: list[str] = []
    qry_vis: list[str] = []

    def _push_cigar(op: str, count: int) -> None:
        if count <= 0:
            return
        if cigar_ops and cigar_ops[-1][0] == op:
            cigar_ops[-1] = (op, cigar_ops[-1][1] + count)
        else:
            cigar_ops.append((op, count))

    if q_start > 0:
        _push_cigar("S", q_start)

    for b_idx, ((ts, te), (qs, qe)) in enumerate(zip(t_blocks, q_blocks, strict=True)):
        for off in range(te - ts):
            t_pos = ts + off
            q_pos = qs + off
            pos_mod = t_pos % ref_len if ref_topology == "circular" else t_pos
            covered_ref_positions.add(pos_mod)
            q_to_ref[q_pos] = pos_mod
            aligned_cols += 1
            rb = target_seq[t_pos]
            qb = query_seq[q_pos]
            ref_vis.append(rb)
            qry_vis.append(qb)
            if rb == qb:
                matches += 1
                mid_vis.append("|")
                _push_cigar("=", 1)
            else:
                mismatches += 1
                mid_vis.append(".")
                _push_cigar("X", 1)
                r_end_mod = (pos_mod + 1) % ref_len if ref_topology == "circular" else (pos_mod + 1)
                if r_end_mod == 0 and ref_len > 0:
                    r_end_mod = ref_len
                impacts = (
                    _compute_cds_impacts(
                        kind="SNP",
                        ref_pos=pos_mod,
                        ref_end=r_end_mod,
                        query_bases=qb,
                        length_bp=1,
                        ref_seq=target_seq[:ref_len],
                        ref_len=ref_len,
                        ref_topology=ref_topology,
                        features=features,
                        table=table,
                    )
                    if ref_molecule in {"DNA", "RNA"}
                    else []
                )
                variants.append(
                    VariantCall(
                        read_id=read_id,
                        kind="SNP",
                        ref_pos=pos_mod,
                        ref_end=r_end_mod,
                        query_pos=q_pos,
                        ref_bases=rb,
                        query_bases=qb,
                        length_bp=1,
                        feature_hits=_feat_hits(pos_mod),
                        cds_impacts=impacts,
                    )
                )

        if b_idx + 1 < len(t_blocks):
            next_ts = t_blocks[b_idx + 1][0]
            next_qs = q_blocks[b_idx + 1][0]
            del_len = next_ts - te
            ins_len = next_qs - qe
            if del_len > 0:
                gaps += del_len
                aligned_cols += del_len
                _push_cigar("D", del_len)
                del_seq = target_seq[te:next_ts]
                ref_vis.append(del_seq)
                mid_vis.append(" " * del_len)
                qry_vis.append("-" * del_len)
                pos_mod = te % ref_len if ref_topology == "circular" else te
                for d_off in range(del_len):
                    covered_ref_positions.add((te + d_off) % ref_len if ref_topology == "circular" else (te + d_off))
                r_end_mod = (next_ts % ref_len) if ref_topology == "circular" else next_ts
                if r_end_mod == 0 and ref_len > 0:
                    r_end_mod = ref_len
                impacts = (
                    _compute_cds_impacts(
                        kind="DEL",
                        ref_pos=pos_mod,
                        ref_end=r_end_mod,
                        query_bases="-",
                        length_bp=del_len,
                        ref_seq=target_seq[:ref_len],
                        ref_len=ref_len,
                        ref_topology=ref_topology,
                        features=features,
                        table=table,
                    )
                    if ref_molecule in {"DNA", "RNA"}
                    else []
                )
                variants.append(
                    VariantCall(
                        read_id=read_id,
                        kind="DEL",
                        ref_pos=pos_mod,
                        ref_end=r_end_mod,
                        query_pos=qe,
                        ref_bases=del_seq,
                        query_bases="-",
                        length_bp=del_len,
                        feature_hits=_feat_hits(pos_mod, del_len),
                        cds_impacts=impacts,
                    )
                )
            if ins_len > 0:
                gaps += ins_len
                aligned_cols += ins_len
                _push_cigar("I", ins_len)
                ins_seq = query_seq[qe:next_qs]
                ref_vis.append("-" * ins_len)
                mid_vis.append(" " * ins_len)
                qry_vis.append(ins_seq)
                pos_mod = te % ref_len if ref_topology == "circular" else te
                impacts = (
                    _compute_cds_impacts(
                        kind="INS",
                        ref_pos=pos_mod,
                        ref_end=pos_mod,
                        query_bases=ins_seq,
                        length_bp=ins_len,
                        ref_seq=target_seq[:ref_len],
                        ref_len=ref_len,
                        ref_topology=ref_topology,
                        features=features,
                        table=table,
                    )
                    if ref_molecule in {"DNA", "RNA"}
                    else []
                )
                variants.append(
                    VariantCall(
                        read_id=read_id,
                        kind="INS",
                        ref_pos=pos_mod,
                        ref_end=pos_mod,
                        query_pos=qe,
                        ref_bases="-",
                        query_bases=ins_seq,
                        length_bp=ins_len,
                        feature_hits=_feat_hits(pos_mod),
                        cds_impacts=impacts,
                    )
                )

    if len(query_seq) - q_end > 0:
        _push_cigar("S", len(query_seq) - q_end)

    cigar = "".join(f"{cnt}{op}" for op, cnt in cigar_ops)

    ref_line = "".join(ref_vis)
    mid_line = "".join(mid_vis)
    qry_line = "".join(qry_vis)
    vis_chunks: list[str] = []
    for chunk_off in range(0, min(len(ref_line), 2400), 80):
        vis_chunks.append(
            f"Ref {chunk_off + 1:>5}: {ref_line[chunk_off : chunk_off + 80]}\n"
            f"         : {mid_line[chunk_off : chunk_off + 80]}\n"
            f"Qry {chunk_off + 1:>5}: {qry_line[chunk_off : chunk_off + 80]}"
        )
    if len(ref_line) > 2400:
        vis_chunks.append(f"... ({len(ref_line) - 2400} additional aligned columns omitted) ...")
    visual = "\n\n".join(vis_chunks)

    ref_start = raw_t_start % ref_len if ref_topology == "circular" else raw_t_start
    ref_end = raw_t_end % ref_len if ref_topology == "circular" else raw_t_end
    if ref_end == 0 and aligned_cols > 0 and ref_len > 0:
        ref_end = ref_len

    return (
        matches,
        mismatches,
        gaps,
        aligned_cols,
        ref_start,
        ref_end,
        q_start,
        q_end,
        wraps_origin,
        cigar,
        visual,
        variants,
        q_to_ref,
        covered_ref_positions,
    )


def _map_double_peaks(
    read: _LoadedRead,
    *,
    strand: Strand,
    q_to_ref: Mapping[int, int],
) -> list[DoublePeakAlert]:
    alerts: list[DoublePeakAlert] = []
    aligned_len = len(read.aligned_seq)
    for dp in read.double_peaks:
        raw_pos = int(dp["pos"])
        if raw_pos < read.trim_start or raw_pos >= read.trim_end:
            continue
        trimmed_pos = raw_pos - read.trim_start
        oriented_pos = trimmed_pos if strand == 1 else (aligned_len - 1 - trimmed_pos)
        alerts.append(
            DoublePeakAlert(
                read_id=read.read_id,
                read_pos=raw_pos,
                ref_pos=q_to_ref.get(oriented_pos),
                primary_base=str(dp["primary_base"]),
                secondary_base=str(dp["secondary_base"]),
                iupac_call=str(dp["iupac_call"]),
                ratio=float(dp["ratio"]),
                phred=int(dp.get("phred", 0)),
            )
        )
    return alerts


def _align_pairwise_single(
    *,
    ref_rec: SequenceRecord,
    read: _LoadedRead,
    settings: SettingsModel,
    table: GeneticCodeTable,
) -> tuple[PairwiseResult, set[int], dict[int, int]]:
    ref_seq = ref_rec.sequence_str()
    ref_len = len(ref_seq)
    is_circular = settings.circular_aware and ref_rec.topology == "circular" and ref_rec.molecule != "PROTEIN"
    target_seq = ref_seq + ref_seq if is_circular else ref_seq

    aligner = _make_aligner(molecule=ref_rec.molecule, settings=settings)

    fwd_q = read.aligned_seq
    best_strand: Strand = 1
    best_q = fwd_q
    best_comp = _run_pair_aligner(
        aligner,
        target_seq,
        fwd_q,
        molecule=ref_rec.molecule,
        settings=settings,
    )

    if settings.allow_reverse_complement and ref_rec.molecule != "PROTEIN":
        rc_q = reverse_complement(fwd_q, ref_rec.molecule)
        rc_comp = _run_pair_aligner(
            aligner,
            target_seq,
            rc_q,
            molecule=ref_rec.molecule,
            settings=settings,
        )
        if rc_comp.score > best_comp.score:
            best_strand = -1
            best_q = rc_q
            best_comp = rc_comp

    (
        matches,
        mismatches,
        gaps,
        aligned_cols,
        ref_start,
        ref_end,
        q_start,
        q_end,
        wraps_origin,
        cigar,
        visual,
        variants,
        q_to_ref,
        covered_ref,
    ) = _extract_cigar_visual_and_variants(
        computed=best_comp,
        target_seq=target_seq,
        query_seq=best_q,
        ref_len=ref_len,
        ref_topology=ref_rec.topology,
        ref_molecule=ref_rec.molecule,
        features=ref_rec.current.features,
        read_id=read.read_id,
        table=table,
    )

    identity_pct = round(100.0 * matches / aligned_cols, 3) if aligned_cols > 0 else 0.0
    q_cov = round(100.0 * (q_end - q_start) / max(1, len(best_q)), 2) if aligned_cols > 0 else 0.0
    r_cov = round(min(100.0, 100.0 * len(covered_ref) / max(1, ref_len)), 2)
    dp_alerts = _map_double_peaks(read, strand=best_strand, q_to_ref=q_to_ref)

    return (
        PairwiseResult(
            query_id=read.read_id,
            reference_id=ref_rec.id,
            strand=best_strand,
            score=round(best_comp.score, 3),
            identity_pct=identity_pct,
            query_coverage_pct=q_cov,
            ref_coverage_pct=r_cov,
            aligned_columns=aligned_cols,
            matches=matches,
            mismatches=mismatches,
            gaps=gaps,
            ref_start=ref_start,
            ref_end=ref_end,
            query_start=q_start,
            query_end=q_end,
            wraps_origin=wraps_origin,
            cigar=cigar,
            visual_alignment=visual,
            variants=variants,
            double_peak_alerts=dp_alerts,
        ),
        covered_ref,
        q_to_ref,
    )


def _find_nanopore_origin_and_strand(
    ref_seq: str,
    query_seq: str,
    *,
    allow_rc: bool,
) -> tuple[Strand, str, int]:
    """Detect best strand and index `q_origin_idx` in oriented query aligning to `ref[0]`."""
    ref_len = len(ref_seq)
    k = min(15, max(8, ref_len // 100))

    # Index k-mers near ref[0] (first 600 bp and last 400 bp)
    ref_anchor_kmers: dict[str, list[int]] = {}
    anchor_hi = min(ref_len, 600)
    for rpos in range(0, max(0, anchor_hi - k + 1)):
        ref_anchor_kmers.setdefault(ref_seq[rpos : rpos + k], []).append(rpos)

    tail_lo = max(0, ref_len - 400)
    tail_kmers: dict[str, list[int]] = {}
    for rpos in range(tail_lo, max(0, ref_len - k + 1)):
        tail_kmers.setdefault(ref_seq[rpos : rpos + k], []).append(rpos)

    # Full ref index for strand voting
    ref_all_kmers: dict[str, list[int]] = {}
    step = max(1, ref_len // 800)
    for rpos in range(0, max(0, ref_len - k + 1), step):
        ref_all_kmers.setdefault(ref_seq[rpos : rpos + k], []).append(rpos)

    candidates: list[tuple[Strand, str]] = [(1, query_seq)]
    if allow_rc:
        candidates.append((-1, reverse_complement(query_seq, "DNA")))

    best_strand: Strand = 1
    best_q = query_seq
    best_votes = -1
    best_origin_idx = 0

    for strand, q_cand in candidates:
        q_len = len(q_cand)
        q_doubled = q_cand + q_cand
        strand_votes = 0
        for qpos in range(0, max(0, q_len - k + 1)):
            if q_cand[qpos : qpos + k] in ref_all_kmers:
                strand_votes += 1

        origin_votes: Counter[int] = Counter()
        for qpos in range(0, q_len):
            kmer = q_doubled[qpos : qpos + k]
            if len(kmer) < k:
                continue
            for rpos in ref_anchor_kmers.get(kmer, ()):
                origin_votes[(qpos - rpos) % q_len] += 1
            for rpos in tail_kmers.get(kmer, ()):
                origin_votes[(qpos + (ref_len - rpos)) % q_len] += 1

        top_origin = origin_votes.most_common(1)[0][0] if origin_votes else 0
        if strand_votes > best_votes:
            best_votes = strand_votes
            best_strand = strand
            best_q = q_cand
            best_origin_idx = top_origin

    return best_strand, best_q, best_origin_idx


def _recover_rotation_offset(
    *,
    computed: _ComputedAlignment,
    q_origin_idx: int,
    q_len: int,
    ref_len: int,
    q_oriented: str,
    ref_seq: str,
) -> int:
    """Recover exact 0-based reference position where `q_oriented[0]` starts."""
    if q_origin_idx == 0:
        return 0
    q_rot_idx = (q_len - q_origin_idx) % q_len
    for (ts, _te), (qs, qe) in zip(computed.t_blocks, computed.q_blocks, strict=True):
        if qs <= q_rot_idx < qe:
            return (ts + (q_rot_idx - qs)) % ref_len

    # Fallback if q_oriented[0] sits right inside an indel at the start: seed q_oriented[0..400]
    k = min(15, max(8, ref_len // 100))
    ref_doubled = ref_seq + ref_seq
    q_head = q_oriented[: min(q_len, 400)]
    q_head_kmers: dict[str, list[int]] = {}
    for qp in range(0, max(0, len(q_head) - k + 1)):
        q_head_kmers.setdefault(q_head[qp : qp + k], []).append(qp)
    rot_votes: Counter[int] = Counter()
    for rp in range(0, ref_len):
        kmer = ref_doubled[rp : rp + k]
        for qp in q_head_kmers.get(kmer, ()):
            rot_votes[(rp - qp) % ref_len] += 1
    if rot_votes:
        return rot_votes.most_common(1)[0][0]
    return (q_len - q_origin_idx) % ref_len


def _run_verify_plasmid(
    *,
    ref_rec: SequenceRecord,
    reads: list[_LoadedRead],
    inp: InputModel,
    settings: SettingsModel,
    table: GeneticCodeTable,
) -> OutputModel:
    if ref_rec.molecule == "PROTEIN":
        raise ValueError("`verify_plasmid` requires a DNA or RNA reference construct.")
    ref_seq = ref_rec.sequence_str()
    ref_len = len(ref_seq)
    if ref_len == 0:
        raise ValueError("Reference construct must be non-empty.")

    use_nanopore = inp.verify_kind == "nanopore" or (
        inp.verify_kind == "auto"
        and ref_rec.topology == "circular"
        and settings.circular_aware
        and len(reads) == 1
        and len(reads[0].aligned_seq) >= int(0.75 * ref_len)
    )

    warnings: list[str] = []

    if use_nanopore:
        np_read = max(reads, key=lambda r: len(r.aligned_seq))
        if len(reads) > 1:
            warnings.append(
                f"Multiple inputs provided in `nanopore` mode; verifying longest assembly `{np_read.read_id}` ({len(np_read.aligned_seq)} bp)."
            )
        strand, q_oriented, q_origin_idx = _find_nanopore_origin_and_strand(
            ref_seq,
            np_read.aligned_seq,
            allow_rc=settings.allow_reverse_complement,
        )
        q_len = len(q_oriented)
        q_rotated = q_oriented[q_origin_idx:] + q_oriented[:q_origin_idx]

        global_aligner = _make_aligner(molecule=ref_rec.molecule, settings=settings, strategy="global")
        computed = _run_pair_aligner(
            global_aligner,
            ref_seq,
            q_rotated,
            molecule=ref_rec.molecule,
            settings=settings,
            strategy="global",
        )
        rotation_offset = _recover_rotation_offset(
            computed=computed,
            q_origin_idx=q_origin_idx,
            q_len=q_len,
            ref_len=ref_len,
            q_oriented=q_oriented,
            ref_seq=ref_seq,
        )

        (
            matches,
            _mismatches,
            _gaps,
            aligned_cols,
            ref_start,
            ref_end,
            _q_start,
            _q_end,
            _wraps,
            _cigar,
            _visual,
            variants,
            _q_to_ref,
            covered_ref,
        ) = _extract_cigar_visual_and_variants(
            computed=computed,
            target_seq=ref_seq,
            query_seq=q_rotated,
            ref_len=ref_len,
            ref_topology=ref_rec.topology,
            ref_molecule=ref_rec.molecule,
            features=ref_rec.current.features,
            read_id=np_read.read_id,
            table=table,
        )

        coverage_pct = round(100.0 * len(covered_ref) / ref_len, 2)
        identity_pct = round(100.0 * matches / max(1, aligned_cols), 3)
        snps = sum(1 for v in variants if v.kind == "SNP")
        indels = len(variants) - snps
        passed = (
            len(variants) == 0
            and identity_pct >= settings.min_identity_pct
            and coverage_pct >= settings.min_coverage_pct
        )
        verdict_np: Literal["PASS", "FAIL"] = "PASS" if passed else "FAIL"
        gaps_list = _compute_coverage_gaps(covered_ref, ref_len, ref_rec.current.features)
        cov_track = [1 if pos in covered_ref else 0 for pos in range(ref_len)]

        if variants:
            warnings.append(f"Detected {len(variants)} mutation(s) ({snps} SNP, {indels} indel) vs reference.")
        if gaps_list:
            warnings.append(f"Detected {len(gaps_list)} uncovered region(s).")

        read_summary = ReadAlignmentSummary(
            read_id=np_read.read_id,
            source_format=np_read.source_format,
            strand=strand,
            read_length=len(np_read.raw_seq),
            trimmed_start=np_read.trim_start,
            trimmed_end=np_read.trim_end,
            trimmed_length=len(np_read.aligned_seq),
            ref_start=ref_start,
            ref_end=ref_end,
            wraps_origin=False,
            rotation_offset=rotation_offset,
            identity_pct=identity_pct,
            coverage_pct=coverage_pct,
            snp_count=snps,
            indel_count=indels,
            double_peak_count=0,
            status=verdict_np,
        )
        rotated_rec = SequenceRecord.from_sequence(
            q_rotated,
            id=f"{np_read.read_id}_rotated",
            name=f"{np_read.read_id} (rotated to {ref_rec.id} origin)",
            molecule=ref_rec.molecule,
            topology=ref_rec.topology,
            features=list(ref_rec.current.features),
            notes=f"Aligned to {ref_rec.id}: strand={strand:+d}, rotation_offset={rotation_offset}, verdict={verdict_np}",
        )
        return OutputModel(
            mode="verify_plasmid",
            verdict=verdict_np,
            verify_kind_used="nanopore",
            reference_id=ref_rec.id,
            reference_length=ref_len,
            rotation_offset=rotation_offset,
            query_strand=strand,
            coverage_pct=coverage_pct,
            mean_depth=round(len(covered_ref) / ref_len, 3),
            identity_pct=identity_pct,
            coverage_track=cov_track,
            read_alignments=[read_summary],
            variants=variants,
            uncovered_gaps=gaps_list,
            consensus_sequence=q_rotated,
            record=rotated_rec,
            summary=(
                f"Nanopore plasmid verification [{verdict_np}]: {np_read.read_id} aligned on {strand:+d} strand "
                f"(rotation_offset={rotation_offset} bp), {identity_pct:.2f}% identity, {coverage_pct:.1f}% coverage, "
                f"{len(variants)} variant(s)."
            ),
            warnings=warnings,
        )

    # Multi-read Sanger verification mode
    coverage_track = [0] * ref_len
    qual_sums = [0.0] * ref_len
    base_votes: list[Counter[str]] = [Counter() for _ in range(ref_len)]
    read_summaries: list[ReadAlignmentSummary] = []
    all_variants: list[VariantCall] = []
    all_dp_alerts: list[DoublePeakAlert] = []
    total_matches = 0
    total_cols = 0

    for read in reads:
        pw, covered_pos, q_to_ref = _align_pairwise_single(
            ref_rec=ref_rec,
            read=read,
            settings=settings,
            table=table,
        )
        total_matches += pw.matches
        total_cols += pw.aligned_columns
        for pos in covered_pos:
            coverage_track[pos] += 1
        aligned_len = len(read.aligned_seq)
        for q_pos, r_pos in q_to_ref.items():
            raw_idx = (read.trim_start + q_pos) if pw.strand == 1 else (read.trim_start + aligned_len - 1 - q_pos)
            q_val = read.phred[raw_idx] if 0 <= raw_idx < len(read.phred) else 30
            qual_sums[r_pos] += float(q_val)
            base_char = (
                read.aligned_seq[q_pos]
                if pw.strand == 1
                else reverse_complement(read.aligned_seq[aligned_len - 1 - q_pos], ref_rec.molecule)
            )
            base_votes[r_pos][base_char] += max(1, q_val)

        snps = sum(1 for v in pw.variants if v.kind == "SNP")
        indels = len(pw.variants) - snps
        if pw.aligned_columns == 0 or pw.identity_pct < settings.min_identity_pct:
            r_status: Literal["PASS", "WARNING", "FAIL"] = "FAIL"
        elif pw.variants or pw.double_peak_alerts:
            r_status = "WARNING"
        else:
            r_status = "PASS"

        read_summaries.append(
            ReadAlignmentSummary(
                read_id=read.read_id,
                source_format=read.source_format,
                strand=pw.strand,
                read_length=len(read.raw_seq),
                trimmed_start=read.trim_start,
                trimmed_end=read.trim_end,
                trimmed_length=len(read.aligned_seq),
                ref_start=pw.ref_start,
                ref_end=pw.ref_end,
                wraps_origin=pw.wraps_origin,
                identity_pct=pw.identity_pct,
                coverage_pct=pw.ref_coverage_pct,
                snp_count=snps,
                indel_count=indels,
                double_peak_count=len(pw.double_peak_alerts),
                status=r_status,
            )
        )
        all_variants.extend(pw.variants)
        all_dp_alerts.extend(pw.double_peak_alerts)

    covered_set = {pos for pos, d in enumerate(coverage_track) if d > 0}
    coverage_pct = round(100.0 * len(covered_set) / ref_len, 2)
    mean_depth = round(sum(coverage_track) / ref_len, 3)
    mean_qual = [
        round(qual_sums[pos] / coverage_track[pos], 2) if coverage_track[pos] > 0 else 0.0
        for pos in range(ref_len)
    ]
    consensus_chars = [
        base_votes[pos].most_common(1)[0][0] if base_votes[pos] else "N"
        for pos in range(ref_len)
    ]
    consensus_seq = "".join(consensus_chars)
    gaps_list = _compute_coverage_gaps(covered_set, ref_len, ref_rec.current.features)
    overall_id = round(100.0 * total_matches / max(1, total_cols), 3)

    if all_dp_alerts:
        warnings.append(
            f"Detected {len(all_dp_alerts)} heterozygous/mixed-colony secondary peak(s) in ABIF chromatogram(s)."
        )
    if all_variants:
        warnings.append(f"Detected {len(all_variants)} consensus variant(s) relative to `{ref_rec.id}`.")
    if gaps_list:
        warnings.append(f"{len(gaps_list)} uncovered region(s) remain ({coverage_pct:.1f}% covered).")

    fail_reads = sum(1 for r in read_summaries if r.status == "FAIL")
    passed = (
        fail_reads == 0
        and len(all_variants) == 0
        and len(all_dp_alerts) == 0
        and coverage_pct >= settings.min_coverage_pct
    )
    verdict_sanger: Literal["PASS", "FAIL"] = "PASS" if passed else "FAIL"

    return OutputModel(
        mode="verify_plasmid",
        verdict=verdict_sanger,
        verify_kind_used="sanger",
        reference_id=ref_rec.id,
        reference_length=ref_len,
        coverage_pct=coverage_pct,
        mean_depth=mean_depth,
        identity_pct=overall_id,
        coverage_track=coverage_track,
        mean_quality_track=mean_qual,
        read_alignments=read_summaries,
        variants=all_variants,
        double_peak_alerts=all_dp_alerts,
        uncovered_gaps=gaps_list,
        consensus_sequence=consensus_seq,
        record=ref_rec,
        summary=(
            f"Sanger contig verification [{verdict_sanger}]: {len(reads)} read(s) against `{ref_rec.id}` "
            f"({coverage_pct:.1f}% coverage, mean depth {mean_depth:.1f}x, {len(all_variants)} variant(s), "
            f"{len(all_dp_alerts)} double-peak alert(s))."
        ),
        warnings=warnings,
    )


def _compute_coverage_gaps(
    covered: set[int],
    ref_len: int,
    features: Sequence[Feature],
) -> list[CoverageGap]:
    gaps: list[CoverageGap] = []
    gap_start: int | None = None
    for pos in range(ref_len):
        if pos not in covered:
            if gap_start is None:
                gap_start = pos
        elif gap_start is not None:
            gaps.append(
                CoverageGap(
                    start=gap_start,
                    end=pos,
                    length_bp=pos - gap_start,
                    overlapping_features=[
                        f.label or f.id for f in features if f.start < pos and f.end > gap_start
                    ],
                )
            )
            gap_start = None
    if gap_start is not None:
        gaps.append(
            CoverageGap(
                start=gap_start,
                end=ref_len,
                length_bp=ref_len - gap_start,
                overlapping_features=[
                    f.label or f.id for f in features if f.start < ref_len and f.end > gap_start
                ],
            )
        )
    return gaps


def _load_msa_records(inp: InputModel, ctx: ActionContext) -> list[SequenceRecord]:
    raw_items: list[Any] = list(inp.sequences)
    if inp.input_path is not None:
        raw_items.append(inp.input_path)
    if inp.input_paths:
        raw_items.extend(inp.input_paths)

    records: list[SequenceRecord] = []
    for idx, item in enumerate(raw_items, start=1):
        if isinstance(item, SequenceRecord):
            records.append(item)
        elif isinstance(item, dict):
            if "current" in item and "id" in item:
                records.append(SequenceRecord.model_validate(item))
            else:
                seq = str(item.get("sequence") or item.get("seq") or "").strip().upper()
                if not seq:
                    raise ValueError(f"MSA entry {idx} missing sequence.")
                rid = str(item.get("id") or item.get("name") or f"seq_{idx}")
                records.append(
                    SequenceRecord.from_sequence(
                        seq,
                        id=rid,
                        molecule=_infer_molecule(seq),
                        topology="linear",
                    )
                )
        elif isinstance(item, Path) or (isinstance(item, str) and not item.lstrip().startswith(">") and (
            "/" in item or "\\" in item or item.strip().lower().endswith(
                (".fa", ".fasta", ".fna", ".faa", ".gb", ".gbk", ".nkl", ".nkl.gz", ".fastq", ".fq", ".embl")
            )
        )):
            resolved = resolve_tool_input_path(Path(str(item)), ctx)
            records.extend(load_sequences(resolved))
        elif isinstance(item, str):
            stripped = item.strip()
            if stripped.startswith(">"):
                records.extend(loads_fasta(stripped))
            else:
                clean = "".join(stripped.split()).upper()
                if not clean:
                    raise ValueError(f"Empty sequence string at index {idx - 1}.")
                records.append(
                    SequenceRecord.from_sequence(
                        clean,
                        id=f"seq_{idx}",
                        molecule=_infer_molecule(clean),
                        topology="linear",
                    )
                )
        else:
            raise ValueError(f"Unsupported MSA input at index {idx - 1}: {type(item).__name__}")

    if len(records) < 2 or len(records) > 50:
        raise ValueError(f"`msa` mode requires between 2 and 50 sequences; got {len(records)}.")
    return records


def _run_msa(
    records: list[SequenceRecord],
    settings: SettingsModel,
) -> OutputModel:
    n = len(records)
    seqs = [r.sequence_str() for r in records]
    ids = [r.id for r in records]

    # Determine unified molecule type
    has_prot = any(r.molecule == "PROTEIN" or _infer_molecule(s) == "PROTEIN" for r, s in zip(records, seqs, strict=True))
    mol: MoleculeType = "PROTEIN" if has_prot else ("RNA" if all(r.molecule == "RNA" for r in records) else "DNA")

    aligner = _make_aligner(molecule=mol, settings=settings, strategy="global")
    id_matrix: list[list[float]] = [[100.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    pair_totals = [0.0] * n
    cached_pairs: dict[tuple[int, int], _ComputedAlignment] = {}

    for i in range(n):
        for j in range(i + 1, n):
            comp = _run_pair_aligner(aligner, seqs[i], seqs[j], molecule=mol, settings=settings, strategy="global")
            cached_pairs[(i, j)] = comp
            matches = 0
            cols = 0
            for b_idx, ((ts, te), (qs, qe)) in enumerate(zip(comp.t_blocks, comp.q_blocks, strict=True)):
                for off in range(te - ts):
                    cols += 1
                    if seqs[i][ts + off] == seqs[j][qs + off]:
                        matches += 1
                if b_idx + 1 < len(comp.t_blocks):
                    cols += max(comp.t_blocks[b_idx + 1][0] - te, comp.q_blocks[b_idx + 1][0] - qe)
            if comp.t_blocks:
                cols += max(comp.t_blocks[0][0], comp.q_blocks[0][0])
                cols += max(len(seqs[i]) - comp.t_blocks[-1][1], len(seqs[j]) - comp.q_blocks[-1][1])
            pct = round(100.0 * matches / max(1, cols), 2)
            id_matrix[i][j] = pct
            id_matrix[j][i] = pct
            pair_totals[i] += pct
            pair_totals[j] += pct

    # Center-star progressive merge anchored on highest total identity sequence
    center_idx = max(range(n), key=lambda idx: (pair_totals[idx], -idx))
    c_seq = seqs[center_idx]
    c_len = len(c_seq)

    # Map every other sequence onto center coordinates:
    # center_map[row][c_pos] = residue or '-' ; ins_slots[row][slot] = inserted string at gap slot 0..c_len
    center_map: list[list[str]] = [["-"] * c_len for _ in range(n)]
    ins_slots: list[list[str]] = [[""] * (c_len + 1) for _ in range(n)]
    center_map[center_idx] = list(c_seq)

    for row_idx in range(n):
        if row_idx == center_idx:
            continue
        if row_idx > center_idx:
            comp = cached_pairs[(center_idx, row_idx)]
            t_blocks, q_blocks = comp.t_blocks, comp.q_blocks
        else:
            comp_rev = cached_pairs[(row_idx, center_idx)]
            t_blocks, q_blocks = comp_rev.q_blocks, comp_rev.t_blocks

        q_str = seqs[row_idx]
        if not t_blocks:
            ins_slots[row_idx][0] = q_str
            continue

        cur_c = 0
        cur_q = 0
        for (ts, te), (qs, qe) in zip(t_blocks, q_blocks, strict=True):
            if qs > cur_q:
                ins_slots[row_idx][cur_c] += q_str[cur_q:qs]
            for off in range(te - ts):
                center_map[row_idx][ts + off] = q_str[qs + off]
            cur_c = te
            cur_q = qe
        if cur_q < len(q_str):
            ins_slots[row_idx][c_len] += q_str[cur_q:]

    # Build final columns, aligning shared insertions within each gap slot
    cols_rows: list[list[str]] = [[] for _ in range(n)]
    for slot in range(c_len + 1):
        slot_strs = [ins_slots[r][slot] for r in range(n)]
        max_ins = max(len(s) for s in slot_strs)
        if max_ins > 0:
            non_empty_rows = [r for r, s in enumerate(slot_strs) if s]
            if len(non_empty_rows) >= 2:
                longest_r = max(non_empty_rows, key=lambda r: (len(slot_strs[r]), -r))
                anchor_ins = slot_strs[longest_r]
                ins_len = len(anchor_ins)
                slot_cols: dict[int, list[str]] = {longest_r: list(anchor_ins)}
                for r in non_empty_rows:
                    if r == longest_r:
                        continue
                    sub_comp = _run_pair_aligner(
                        aligner, anchor_ins, slot_strs[r], molecule=mol, settings=settings, strategy="global"
                    )
                    mapped = ["-"] * ins_len
                    for (ats, ate), (aqs, _aqe) in zip(sub_comp.t_blocks, sub_comp.q_blocks, strict=True):
                        for off in range(ate - ats):
                            mapped[ats + off] = slot_strs[r][aqs + off]
                    if not sub_comp.t_blocks:
                        for idx_c in range(min(ins_len, len(slot_strs[r]))):
                            mapped[idx_c] = slot_strs[r][idx_c]
                    slot_cols[r] = mapped
                for c_idx in range(ins_len):
                    for r in range(n):
                        cols_rows[r].append(slot_cols[r][c_idx] if r in slot_cols else "-")
            else:
                for c_idx in range(max_ins):
                    for r in range(n):
                        s = slot_strs[r]
                        cols_rows[r].append(s[c_idx] if c_idx < len(s) else "-")
        if slot < c_len:
            for r in range(n):
                cols_rows[r].append(center_map[r][slot])

    aligned_seqs = ["".join(row) for row in cols_rows]
    aln_len = len(aligned_seqs[0]) if aligned_seqs else 0

    conservation: list[float] = []
    gapped_cons: list[str] = []
    iupac_cons: list[str] = []
    ungapped_cons: list[str] = []

    for col_idx in range(aln_len):
        col = [aligned_seqs[r][col_idx] for r in range(n)]
        non_gap = [ch for ch in col if ch != "-"]
        if not non_gap:
            conservation.append(0.0)
            gapped_cons.append("-")
            iupac_cons.append("-")
            continue
        counts = Counter(non_gap)
        top_res, top_cnt = counts.most_common(1)[0]
        conservation.append(round(top_cnt / float(n), 4))
        occupancy = len(non_gap) / float(n)
        if occupancy < settings.consensus_gap_threshold:
            gapped_cons.append("-")
            iupac_cons.append("-")
            continue

        gapped_cons.append(top_res)
        if mol == "PROTEIN":
            tied = [res for res, cnt in counts.items() if cnt == top_cnt]
            cons_res = top_res if len(tied) == 1 else "X"
            iupac_cons.append(cons_res)
            ungapped_cons.append(cons_res)
        else:
            canon_set: set[str] = set()
            for ch in non_gap:
                b = "T" if ch == "U" else ch
                if b in {"A", "C", "G", "T"}:
                    canon_set.add(b)
            iupac_ch = _IUPAC_SET_TO_BASE.get(frozenset(canon_set), "N") if canon_set else "N"
            if mol == "RNA" and iupac_ch == "T":
                iupac_ch = "U"
            iupac_cons.append(iupac_ch)
            ungapped_cons.append(iupac_ch)

    ungapped_seq = "".join(ungapped_cons)
    cons_rec = SequenceRecord.from_sequence(
        ungapped_seq or "N",
        id="msa_consensus",
        name="MSA IUPAC Consensus",
        molecule=mol,
        topology="linear",
        notes=f"Progressive MSA consensus across {n} sequences (aligned_length={aln_len}).",
    )
    mean_cons = round(sum(conservation) / max(1, len(conservation)), 4)

    summary_obj = MsaSummary(
        sequence_ids=ids,
        molecule=mol,
        aligned_length=aln_len,
        aligned_sequences=aligned_seqs,
        gapped_consensus="".join(gapped_cons),
        iupac_consensus="".join(iupac_cons),
        conservation_scores=conservation,
        mean_conservation=mean_cons,
        pairwise_identity_matrix=id_matrix,
        consensus_record=cons_rec,
    )
    return OutputModel(
        mode="msa",
        msa=summary_obj,
        consensus_sequence=ungapped_seq,
        record=cons_rec,
        summary=(
            f"Aligned {n} {mol} sequences across {aln_len} columns "
            f"(mean conservation={mean_cons:.3f}, consensus_len={len(ungapped_seq)})."
        ),
    )


def execute(
    inp: InputModel,
    settings: SettingsModel,
    ctx: ActionContext,
) -> OutputModel:
    """Execute circular-aware pairwise alignment, progressive MSA, or Sanger/Nanopore plasmid QC."""
    table = get_genetic_code(settings.genetic_code)
    mode: AlignMode = inp.mode

    if mode == "pairwise":
        ref_rec = _resolve_reference(inp, ctx)
        q_read = _load_single_query(inp, settings, ctx)
        pw_res, _cov, _q2r = _align_pairwise_single(
            ref_rec=ref_rec,
            read=q_read,
            settings=settings,
            table=table,
        )
        warnings: list[str] = []
        if pw_res.double_peak_alerts:
            warnings.append(
                f"Detected {len(pw_res.double_peak_alerts)} secondary ABIF peak(s) >= {settings.secondary_peak_ratio:.0%}."
            )
        if pw_res.variants:
            warnings.append(f"Detected {len(pw_res.variants)} variant(s) relative to `{ref_rec.id}`.")
        out = OutputModel(
            mode="pairwise",
            pairwise=pw_res,
            reference_id=ref_rec.id,
            reference_length=ref_rec.current.length,
            query_strand=pw_res.strand,
            identity_pct=pw_res.identity_pct,
            coverage_pct=pw_res.query_coverage_pct,
            variants=pw_res.variants,
            double_peak_alerts=pw_res.double_peak_alerts,
            record=ref_rec,
            summary=(
                f"Aligned `{pw_res.query_id}` to `{ref_rec.id}` ({pw_res.strand:+d} strand, "
                f"[{pw_res.ref_start}, {pw_res.ref_end})): {pw_res.identity_pct:.2f}% identity, "
                f"{pw_res.query_coverage_pct:.1f}% query cover, {len(pw_res.variants)} variant(s)."
            ),
            warnings=warnings,
        )
    elif mode == "msa":
        msa_recs = _load_msa_records(inp, ctx)
        out = _run_msa(msa_recs, settings)
    elif mode == "verify_plasmid":
        ref_rec = _resolve_reference(inp, ctx)
        reads = _load_reads_list(inp, settings, ctx)
        out = _run_verify_plasmid(
            ref_rec=ref_rec,
            reads=reads,
            inp=inp,
            settings=settings,
            table=table,
        )
    else:  # pragma: no cover - guarded by Literal
        raise ValueError(f"Unsupported alignment mode: {mode!r}")

    if inp.output_path is not None and out.record is not None:
        written = save_sequence(out.record, resolve_tool_output_path(inp.output_path, ctx))
        out = out.model_copy(update={"output_path": written})
    return out


SPEC = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
