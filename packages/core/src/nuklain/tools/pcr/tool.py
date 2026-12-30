"""Deterministic 3'-anchored in-silico PCR simulator and ActionSpec export for `pcr`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

from nuklain.history.dag import _compute_minimal_sequence_ops
from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.model import (
    AncestorRef,
    CircularInterval,
    CurrentState,
    Feature,
    HistoryNode,
    HistoryPatch,
    Primer,
    SequenceRecord,
    Strand,
    Topology,
    annotate_primer_tail_sites,
    chunk_sequence_80,
    compute_seq_sha256,
    project_interval_annotations,
    reverse_complement,
)
from nuklain.registry.recorder import BiologicalFailureError
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.digest.schema import TerminalEnd
from nuklain.tools.pcr.schema import (
    InputModel,
    OffTargetHit,
    OutputModel,
    PrimerBindingHit,
    SettingsModel,
)
from nuklain.tools.primer_design.thermo import (
    PolymerasePreset,
    SaltCorrection,
    TmMethod,
    calc_tm,
    compute_recommended_ta,
    load_polymerase_preset,
)

_SETTINGS_SCHEMA_DEFAULTS: dict[str, float] = {
    "target_tm_c": 60.0,
    "na_mm": 50.0,
    "mg_mm": 2.0,
    "dntp_mm": 0.2,
    "primer_conc_nm": 500.0,
    "dmso_pct": 0.0,
}

_MANIFEST = load_tool_manifest(__file__)

_IUPAC_SETS: dict[str, frozenset[str]] = {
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
_COMPLEMENT_MAP = str.maketrans(
    "ACGTRYSWKMBDHVN",
    "TGCAYRSWMKVHDBN",
)


@dataclass(frozen=True)
class _ParsedPrimer:
    id: str
    name: str
    sequence: str


@dataclass(frozen=True)
class _BindingMatch:
    role: Literal["fwd", "rev"]
    primer: _ParsedPrimer
    start: int
    end: int
    strand: Strand
    match_length: int
    mismatches: int
    binding_sequence: str
    tail_sequence: str
    tail_len: int
    binding_tm: float
    full_tm: float


@dataclass(frozen=True)
class _ProductCandidate:
    orientation_rank: int  # 0 = fwd(+1) + rev(-1), 1 = fwd(-1) + rev(+1)
    flipped_template: bool
    fwd_hit: _BindingMatch
    rev_hit: _BindingMatch
    template_span: int
    amplicon_seq: str
    amplicon_bp: int
    total_mismatches: int


def _clean_dna(raw: str) -> str:
    return "".join(raw.split()).upper().replace("U", "T")


def _parse_primer_spec(
    raw: str,
    default_id: str,
    default_name: str,
    template_primers: list[Primer] | None = None,
) -> _ParsedPrimer:
    stripped = raw.strip()
    if stripped.startswith("{"):
        parsed = json.loads(stripped)
        if not isinstance(parsed, dict) or "sequence" not in parsed:
            raise ValueError(f"Primer JSON object for `{default_id}` must include a `sequence` key.")
        seq = _clean_dna(str(parsed["sequence"]))
        pid = str(parsed.get("id") or default_id)
        pname = str(parsed.get("name") or pid or default_name)
    else:
        if template_primers:
            s_low = stripped.lower()
            matched_pr = next(
                (p for p in template_primers if p.id.lower() == s_low or p.name.lower() == s_low),
                None,
            )
            if matched_pr is not None:
                seq = _clean_dna(matched_pr.sequence)
                pid = matched_pr.id or default_id
                pname = matched_pr.name or default_name
            else:
                seq = _clean_dna(stripped)
                pid = default_id
                pname = default_name
        else:
            seq = _clean_dna(stripped)
            pid = default_id
            pname = default_name

    if not seq:
        raise ValueError(f"Primer sequence for `{default_id}` must be non-empty.")
    invalid = sorted({ch for ch in seq if ch not in _IUPAC_SETS})
    if invalid:
        raise ValueError(f"Primer `{pname}` contains invalid nucleotide character(s): {invalid}.")
    return _ParsedPrimer(id=pid, name=pname, sequence=seq)


def _bases_match(primer_base: str, template_base: str) -> bool:
    p_set = _IUPAC_SETS.get(primer_base)
    t_set = _IUPAC_SETS.get(template_base)
    if p_set is None or t_set is None:
        return primer_base == template_base
    return bool(p_set & t_set)


def _interval_from_start_len(start: int, length: int, seq_len: int) -> tuple[int, int]:
    norm_start = start % seq_len
    end = (norm_start + length) % seq_len
    if end == 0 and (norm_start > 0 or length == seq_len):
        end = seq_len
    return norm_start, end


def _best_k_alignment(
    primer_seq: str,
    template_window_3p_to_5p: list[str],
    min_3p: int,
    max_mm: int,
) -> tuple[int, int] | None:
    """Evaluate 3'-anchored complementarity along `template_window_3p_to_5p` (index 0 = 3' end).

    Returns `(match_len, mismatch_count)` or `None` if the 3' anchor fails.
    """
    m = len(primer_seq)
    max_k = len(template_window_3p_to_5p)
    if max_k < min_3p:
        return None

    for j in range(min_3p):
        if not _bases_match(primer_seq[m - 1 - j], template_window_3p_to_5p[j]):
            return None

    matches = min_3p
    mismatches = 0
    best_k = min_3p
    best_mm = 0
    best_score = float(min_3p)

    full_mm: int | None = None
    for j in range(min_3p, max_k):
        if _bases_match(primer_seq[m - 1 - j], template_window_3p_to_5p[j]):
            matches += 1
        else:
            mismatches += 1
        if mismatches > max_mm:
            break
        k = j + 1
        if k == m:
            full_mm = mismatches
        score = float(matches) - 2.0 * float(mismatches)
        if score > best_score or (score == best_score and k > best_k):
            best_score = score
            best_k = k
            best_mm = mismatches

    if full_mm is not None and full_mm <= max_mm:
        return m, full_mm
    return best_k, best_mm


def _resolve_effective_ions(
    settings: SettingsModel,
    preset: PolymerasePreset,
) -> tuple[float, float, float, float, float]:
    all_fields_from_resolver = set(SettingsModel.model_fields.keys()) <= settings.model_fields_set

    def _pick(field_name: str, preset_val: float) -> float:
        raw_val = float(getattr(settings, field_name))
        if not all_fields_from_resolver:
            return raw_val if field_name in settings.model_fields_set else preset_val
        if raw_val != _SETTINGS_SCHEMA_DEFAULTS[field_name]:
            return raw_val
        return preset_val

    na_mm = _pick("na_mm", preset.na_mm)
    mg_mm = _pick("mg_mm", preset.mg_mm)
    dntp_mm = _pick("dntp_mm", preset.dntp_mm)
    primer_conc_nm = _pick("primer_conc_nm", preset.primer_conc_nm)
    dmso_pct = _pick("dmso_pct", preset.default_dmso_pct)
    if na_mm <= 0.0 and mg_mm <= 0.0:
        raise ValueError("Effective ion concentrations require at least one of `na_mm` or `mg_mm` > 0.")
    return na_mm, mg_mm, dntp_mm, primer_conc_nm, dmso_pct


def _scan_primer_hits(
    primer: _ParsedPrimer,
    *,
    role: Literal["fwd", "rev"],
    seq: str,
    topology: Topology,
    min_3prime_match: int,
    max_mismatches: int,
    na_mm: float,
    mg_mm: float,
    dntp_mm: float,
    primer_conc_nm: float,
    tm_method: TmMethod = "santalucia1998",
    salt_correction: SaltCorrection = "owczarzy2008",
) -> list[_BindingMatch]:
    """Scan both strands of linear or circular DNA once per 3' coordinate (zero wrap duplicates)."""
    seq_len = len(seq)
    m = len(primer.sequence)
    if m < min_3prime_match or seq_len < min_3prime_match:
        return []

    comp_primer = primer.sequence.translate(_COMPLEMENT_MAP)
    full_tm = calc_tm(
        primer.sequence,
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        tm_method=tm_method,
        salt_correction=salt_correction,
    )
    hits: list[_BindingMatch] = []

    # Top strand (+1): 3' base sits at `pos_3p`, primer extends 5'->3' leftward from `pos_3p`.
    top_positions = range(min_3prime_match - 1, seq_len) if topology == "linear" else range(seq_len)
    for pos_3p in top_positions:
        max_k = min(m, pos_3p + 1) if topology == "linear" else min(m, seq_len)
        window = [seq[(pos_3p - j) % seq_len] for j in range(max_k)]
        aligned = _best_k_alignment(primer.sequence, window, min_3prime_match, max_mismatches)
        if aligned is None:
            continue
        match_len, mm = aligned
        start_raw = pos_3p - match_len + 1
        start, end = (
            (start_raw, pos_3p + 1)
            if topology == "linear"
            else _interval_from_start_len(start_raw, match_len, seq_len)
        )
        tail_len = m - match_len
        bind_seq = primer.sequence[tail_len:]
        tail_seq = primer.sequence[:tail_len]
        bind_tm = (
            full_tm
            if tail_len == 0
            else calc_tm(
                bind_seq,
                na_mm=na_mm,
                mg_mm=mg_mm,
                dntp_mm=dntp_mm,
                primer_conc_nm=primer_conc_nm,
                tm_method=tm_method,
                salt_correction=salt_correction,
            )
        )
        hits.append(
            _BindingMatch(
                role=role,
                primer=primer,
                start=start,
                end=end,
                strand=1,
                match_length=match_len,
                mismatches=mm,
                binding_sequence=bind_seq,
                tail_sequence=tail_seq,
                tail_len=tail_len,
                binding_tm=bind_tm,
                full_tm=full_tm,
            )
        )

    # Bottom strand (-1): 3' base sits opposite `pos_3p`, primer 3'->5' walks rightward on template.
    bot_positions = range(0, seq_len - min_3prime_match + 1) if topology == "linear" else range(seq_len)
    for pos_3p in bot_positions:
        max_k = min(m, seq_len - pos_3p) if topology == "linear" else min(m, seq_len)
        window = [seq[(pos_3p + j) % seq_len] for j in range(max_k)]
        aligned = _best_k_alignment(comp_primer, window, min_3prime_match, max_mismatches)
        if aligned is None:
            continue
        match_len, mm = aligned
        start, end = (
            (pos_3p, pos_3p + match_len)
            if topology == "linear"
            else _interval_from_start_len(pos_3p, match_len, seq_len)
        )
        tail_len = m - match_len
        bind_seq = primer.sequence[tail_len:]
        tail_seq = primer.sequence[:tail_len]
        bind_tm = (
            full_tm
            if tail_len == 0
            else calc_tm(
                bind_seq,
                na_mm=na_mm,
                mg_mm=mg_mm,
                dntp_mm=dntp_mm,
                primer_conc_nm=primer_conc_nm,
                tm_method=tm_method,
                salt_correction=salt_correction,
            )
        )
        hits.append(
            _BindingMatch(
                role=role,
                primer=primer,
                start=start,
                end=end,
                strand=-1,
                match_length=match_len,
                mismatches=mm,
                binding_sequence=bind_seq,
                tail_sequence=tail_seq,
                tail_len=tail_len,
                binding_tm=bind_tm,
                full_tm=full_tm,
            )
        )

    return hits


def _extract_circular_span(seq: str, start: int, length: int) -> str:
    if length == 0:
        return ""
    seq_len = len(seq)
    s = start % seq_len
    if s + length <= seq_len:
        return seq[s : s + length]
    first = seq_len - s
    return seq[s:] + seq[: length - first]


def _assemble_pair_sequence(
    *,
    seq: str,
    topology: Topology,
    plus_hit: _BindingMatch,
    minus_hit: _BindingMatch,
    flip_orientation: bool,
) -> tuple[str, int] | None:
    """Assemble amplicon sequence between a `+1` hit and a `-1` hit if geometrically valid."""
    seq_len = len(seq)
    f_len = plus_hit.match_length
    r_len = minus_hit.match_length

    if topology == "linear":
        if plus_hit.start >= minus_hit.end or plus_hit.end > minus_hit.end or plus_hit.start > minus_hit.start:
            return None
        template_span = minus_hit.end - plus_hit.start
        if plus_hit.end <= minus_hit.start:
            internal = seq[plus_hit.end : minus_hit.start]
            raw_amp = f"{plus_hit.primer.sequence}{internal}{reverse_complement(minus_hit.primer.sequence)}"
        else:
            overlap = plus_hit.end - minus_hit.start
            rc_rev = reverse_complement(minus_hit.primer.sequence)
            raw_amp = f"{plus_hit.primer.sequence}{rc_rev[overlap:]}"
    else:
        cw_span = (minus_hit.end - plus_hit.start) % seq_len
        if cw_span == 0:
            # Back-to-back whole-plasmid inverse PCR (forward start meets reverse end flush)
            cw_span = seq_len
        internal_dist = cw_span - f_len - r_len
        template_span = cw_span
        if internal_dist >= 0:
            internal = _extract_circular_span(seq, plus_hit.end % seq_len, internal_dist)
            raw_amp = f"{plus_hit.primer.sequence}{internal}{reverse_complement(minus_hit.primer.sequence)}"
        else:
            # Short overlapping amplicon strictly shorter than combined primer binding footprints
            if cw_span < max(f_len, r_len) or plus_hit.start == minus_hit.start:
                return None
            overlap = -internal_dist
            rc_rev = reverse_complement(minus_hit.primer.sequence)
            raw_amp = f"{plus_hit.primer.sequence}{rc_rev[overlap:]}"

    final_seq = reverse_complement(raw_amp) if flip_orientation else raw_amp
    return final_seq, template_span


def _remap_features_to_amplicon(
    features: list[Feature],
    *,
    plus_start: int,
    template_span: int,
    seq_len: int,
    topology: Topology,
    lead_tail_len: int,
    amp_len: int,
    flipped: bool,
) -> list[Feature]:
    """Remap completely contained template features onto linear PCR amplicon coordinates."""
    if not features or template_span <= 0:
        return []
    kept: list[Feature] = []
    for feat in features:
        iv = feat.to_interval()
        if topology == "circular" and seq_len > 0:
            if iv.start == 0 and iv.end == seq_len:
                if template_span < seq_len:
                    continue
                ns, ne = 0, seq_len
            else:
                rot = iv.rotate(plus_start, seq_len)
                if rot.spans_origin():
                    continue
                ns, ne = rot.start, rot.end
                if ne > template_span:
                    continue
        else:
            if iv.start < plus_start or iv.end > plus_start + template_span:
                continue
            ns = iv.start - plus_start
            ne = iv.end - plus_start

        amp_start = lead_tail_len + ns
        amp_end = lead_tail_len + ne
        if amp_start < 0 or amp_end > amp_len:
            continue

        new_strand: Strand = feat.strand
        if flipped:
            fl = CircularInterval(start=amp_start, end=amp_end, strand=feat.strand).flip(
                amp_len, "linear"
            )
            amp_start, amp_end, new_strand = fl.start, fl.end, fl.strand

        kept.append(
            feat.model_copy(update={"start": amp_start, "end": amp_end, "strand": new_strand})
        )
    return sorted(kept, key=lambda f: (f.start, f.end, f.type, f.id))


def _hit_to_schema(hit: _BindingMatch) -> PrimerBindingHit:
    return PrimerBindingHit(
        primer_id=hit.primer.id,
        primer_name=hit.primer.name,
        sequence=hit.primer.sequence,
        binding_sequence=hit.binding_sequence,
        tail_sequence=hit.tail_sequence,
        tail_len=hit.tail_len,
        start=hit.start,
        end=hit.end,
        strand=hit.strand,
        match_length=hit.match_length,
        mismatches=hit.mismatches,
        tm=hit.binding_tm,
        binding_tm=hit.binding_tm,
        full_tm=hit.full_tm,
    )


def execute(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> OutputModel:
    """Simulate 3'-anchored PCR amplification with feature inheritance and DAG provenance."""
    origin_label = ""
    if inp.record is not None:
        template = inp.record
        if inp.topology is not None and inp.topology != template.topology:
            template = template.model_copy(update={"topology": inp.topology})
        origin_label = template.head_op or "in_memory"
    elif inp.input_path is not None:
        resolved_in = resolve_tool_input_path(inp.input_path, ctx)
        template = load_sequence(resolved_in)
        if inp.topology is not None and inp.topology != template.topology:
            template = template.model_copy(update={"topology": inp.topology})
        origin_label = str(resolved_in.name)
    elif inp.sequence is not None:
        clean_tmpl = _clean_dna(inp.sequence)
        if not clean_tmpl:
            raise ValueError("Template `sequence` must be non-empty.")
        template = SequenceRecord.from_sequence(
            clean_tmpl,
            id="pcr_template",
            topology=inp.topology or "linear",
        )
        origin_label = "raw_sequence"
    else:
        raise ValueError("Provide `record`, `input_path`, or `sequence` to `pcr`.")

    seq = template.sequence_str().upper().replace("U", "T")
    if not seq:
        raise ValueError("Template sequence must be non-empty.")

    preset = load_polymerase_preset(settings.polymerase, workspace_root=ctx.workspace_root)
    na_mm, mg_mm, dntp_mm, primer_conc_nm, dmso_pct = _resolve_effective_ions(settings, preset)
    fwd_spec = _parse_primer_spec(
        inp.fwd_primer,
        "fwd_primer",
        "fwd_primer",
        template_primers=template.current.primers,
    )
    rev_spec = _parse_primer_spec(
        inp.rev_primer,
        "rev_primer",
        "rev_primer",
        template_primers=template.current.primers,
    )

    fwd_hits = _scan_primer_hits(
        fwd_spec,
        role="fwd",
        seq=seq,
        topology=template.topology,
        min_3prime_match=settings.min_3prime_match,
        max_mismatches=settings.max_mismatches,
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        tm_method=settings.tm_method,
        salt_correction=settings.salt_correction,
    )
    rev_hits = _scan_primer_hits(
        rev_spec,
        role="rev",
        seq=seq,
        topology=template.topology,
        min_3prime_match=settings.min_3prime_match,
        max_mismatches=settings.max_mismatches,
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        tm_method=settings.tm_method,
        salt_correction=settings.salt_correction,
    )

    fwd_plus = [h for h in fwd_hits if h.strand == 1]
    fwd_minus = [h for h in fwd_hits if h.strand == -1]
    rev_plus = [h for h in rev_hits if h.strand == 1]
    rev_minus = [h for h in rev_hits if h.strand == -1]

    all_heteropairs: list[_ProductCandidate] = []
    oversized_bp: list[int] = []

    for fh in fwd_plus:
        for rh in rev_minus:
            assembled = _assemble_pair_sequence(
                seq=seq,
                topology=template.topology,
                plus_hit=fh,
                minus_hit=rh,
                flip_orientation=False,
            )
            if assembled is None:
                continue
            amp_seq, tmpl_span = assembled
            amp_bp = len(amp_seq)
            if amp_bp > settings.max_amplicon_bp:
                oversized_bp.append(amp_bp)
                continue
            all_heteropairs.append(
                _ProductCandidate(
                    orientation_rank=0,
                    flipped_template=False,
                    fwd_hit=fh,
                    rev_hit=rh,
                    template_span=tmpl_span,
                    amplicon_seq=amp_seq,
                    amplicon_bp=amp_bp,
                    total_mismatches=fh.mismatches + rh.mismatches,
                )
            )

    for rh in rev_plus:
        for fh in fwd_minus:
            assembled = _assemble_pair_sequence(
                seq=seq,
                topology=template.topology,
                plus_hit=rh,
                minus_hit=fh,
                flip_orientation=True,
            )
            if assembled is None:
                continue
            amp_seq, tmpl_span = assembled
            amp_bp = len(amp_seq)
            if amp_bp > settings.max_amplicon_bp:
                oversized_bp.append(amp_bp)
                continue
            all_heteropairs.append(
                _ProductCandidate(
                    orientation_rank=1,
                    flipped_template=True,
                    fwd_hit=fh,
                    rev_hit=rh,
                    template_span=tmpl_span,
                    amplicon_seq=amp_seq,
                    amplicon_bp=amp_bp,
                    total_mismatches=fh.mismatches + rh.mismatches,
                )
            )

    if not all_heteropairs:
        if oversized_bp:
            raise BiologicalFailureError(
                f"Shortest candidate PCR amplicon ({min(oversized_bp)} bp) exceeds `max_amplicon_bp` ({settings.max_amplicon_bp} bp)."
            )
        raise BiologicalFailureError(
            f"No productive PCR amplicon found on template `{template.id}` "
            f"(fwd_hits={len(fwd_hits)}, rev_hits={len(rev_hits)}, min_3prime_match={settings.min_3prime_match}, max_mismatches={settings.max_mismatches})."
        )

    all_heteropairs.sort(
        key=lambda c: (
            c.orientation_rank,
            c.total_mismatches,
            -(c.fwd_hit.match_length + c.rev_hit.match_length),
            c.amplicon_bp,
            c.fwd_hit.start,
            c.rev_hit.start,
            c.fwd_hit.end,
            c.rev_hit.end,
        )
    )
    winner = all_heteropairs[0]

    off_targets: list[OffTargetHit] = []
    for sec in all_heteropairs[1:]:
        off_targets.append(
            OffTargetHit(
                kind="secondary_amplicon",
                primer_role="fwd+rev",
                start=sec.fwd_hit.start,
                end=sec.rev_hit.end,
                strand=None,
                match_length=sec.fwd_hit.match_length + sec.rev_hit.match_length,
                mismatches=sec.total_mismatches,
                amplicon_bp=sec.amplicon_bp,
                detail=f"Secondary fwd+rev amplicon ({sec.amplicon_bp} bp, {sec.total_mismatches} mismatches).",
            )
        )

    for role_label, plus_list, minus_list in (
        ("fwd+fwd", fwd_plus, fwd_minus),
        ("rev+rev", rev_plus, rev_minus),
    ):
        role_typed: Literal["fwd+fwd", "rev+rev"] = role_label  # type: ignore[assignment]
        for ph in plus_list:
            for mh in minus_list:
                assembled = _assemble_pair_sequence(
                    seq=seq,
                    topology=template.topology,
                    plus_hit=ph,
                    minus_hit=mh,
                    flip_orientation=False,
                )
                if assembled is None:
                    continue
                _, _span = assembled
                amp_bp = len(assembled[0])
                if amp_bp <= settings.max_amplicon_bp:
                    off_targets.append(
                        OffTargetHit(
                            kind="self_priming_amplicon",
                            primer_role=role_typed,
                            start=ph.start,
                            end=mh.end,
                            strand=None,
                            match_length=ph.match_length + mh.match_length,
                            mismatches=ph.mismatches + mh.mismatches,
                            amplicon_bp=amp_bp,
                            detail=f"Single-primer {role_label} amplification product ({amp_bp} bp).",
                        )
                    )

    used_fwd_key = (winner.fwd_hit.start, winner.fwd_hit.end, winner.fwd_hit.strand)
    used_rev_key = (winner.rev_hit.start, winner.rev_hit.end, winner.rev_hit.strand)
    for hit in [*fwd_hits, *rev_hits]:
        key = (hit.start, hit.end, hit.strand)
        if hit.role == "fwd" and key == used_fwd_key:
            continue
        if hit.role == "rev" and key == used_rev_key:
            continue
        off_targets.append(
            OffTargetHit(
                kind="mispriming_site",
                primer_role=hit.role,
                start=hit.start,
                end=hit.end,
                strand=hit.strand,
                match_length=hit.match_length,
                mismatches=hit.mismatches,
                amplicon_bp=None,
                detail=f"Secondary {hit.role} binding site ({hit.match_length} bp, {hit.mismatches} mismatches).",
            )
        )

    off_targets.sort(
        key=lambda ot: (
            ot.kind,
            ot.primer_role,
            ot.start,
            ot.end,
            ot.strand or 0,
            ot.amplicon_bp or 0,
        )
    )

    warnings: list[str] = []
    if winner.total_mismatches > 0:
        warnings.append(
            f"Primary PCR product incorporates {winner.total_mismatches} primer-template mismatch(es)."
        )
    if off_targets:
        warnings.append(f"Detected {len(off_targets)} off-target binding/amplification event(s).")

    plus_hit = winner.rev_hit if winner.flipped_template else winner.fwd_hit
    lead_tail_len = winner.rev_hit.tail_len if winner.flipped_template else winner.fwd_hit.tail_len
    trail_tail_len = winner.fwd_hit.tail_len if winner.flipped_template else winner.rev_hit.tail_len
    amp_len = winner.amplicon_bp
    if settings.inherit_features:
        remapped_features, projected_primers, projected_structs = project_interval_annotations(
            template,
            extract_start=plus_hit.start,
            extract_len=winner.template_span,
            reverse_complemented=winner.flipped_template,
            lead_offset=lead_tail_len,
            total_out_len=amp_len,
            out_topology="linear",
            include_partial=True,
        )
        tail_features = annotate_primer_tail_sites(
            winner.amplicon_seq,
            lead_tail_len=lead_tail_len,
            trail_tail_len=trail_tail_len,
            workspace_root=ctx.workspace_root,
        )
        if tail_features:
            seen_fids = {f.id for f in remapped_features}
            for tf in tail_features:
                if tf.id not in seen_fids:
                    remapped_features.append(tf)
                    seen_fids.add(tf.id)
            remapped_features.sort(key=lambda f: (f.start, f.end, f.type, f.id))
    else:
        remapped_features, projected_primers, projected_structs = [], [], []

    fwd_bound = Primer(
        id=winner.fwd_hit.primer.id,
        name=winner.fwd_hit.primer.name,
        sequence=winner.fwd_hit.primer.sequence,
        start=0,
        end=len(winner.fwd_hit.primer.sequence),
        strand=1,
        tail_len=winner.fwd_hit.tail_len,
        tm=winner.fwd_hit.binding_tm,
    )
    rev_bound = Primer(
        id=winner.rev_hit.primer.id,
        name=winner.rev_hit.primer.name,
        sequence=winner.rev_hit.primer.sequence,
        start=amp_len - len(winner.rev_hit.primer.sequence),
        end=amp_len,
        strand=-1,
        tail_len=winner.rev_hit.tail_len,
        tm=winner.rev_hit.binding_tm,
    )
    seen_p_sigs = {
        (fwd_bound.sequence, fwd_bound.start, fwd_bound.end, fwd_bound.strand),
        (rev_bound.sequence, rev_bound.start, rev_bound.end, rev_bound.strand),
    }
    combined_primers = [fwd_bound, rev_bound]
    seen_p_ids = {fwd_bound.id, rev_bound.id}
    for pp in projected_primers:
        sig = (pp.sequence, pp.start, pp.end, pp.strand)
        if sig in seen_p_sigs:
            continue
        seen_p_sigs.add(sig)
        pid = pp.id
        if pid in seen_p_ids:
            pid = f"{pid}_internal"
        seen_p_ids.add(pid)
        combined_primers.append(pp.model_copy(update={"id": pid}) if pid != pp.id else pp)
    bound_primers = sorted(
        combined_primers,
        key=lambda p: (p.start, p.end, p.strand, p.name, p.id),
    )

    tmpl_sha = template.current.sha256
    ancestors: dict[str, AncestorRef] = {
        k: v.model_copy(deep=True) for k, v in template.ancestors.items()
    }
    ancestors[tmpl_sha] = AncestorRef(
        name=template.name or template.id,
        topology=template.topology,
        length=template.current.length,
        origin=origin_label,
        seq=list(template.current.seq),
    )

    seq_fwd, seq_rev = _compute_minimal_sequence_ops(seq, winner.amplicon_seq)
    feat_adds: list[dict[str, Any]] = [
        {"feat_add": feat.model_dump(mode="json", exclude_defaults=True, exclude_none=True)}
        for feat in remapped_features
    ]
    feat_dels: list[dict[str, Any]] = [{"feat_del": feat.id} for feat in reversed(remapped_features)]
    ext_sec = round(amp_len / 1000.0 * preset.extension_sec_per_kb, 2)
    cycle_ext_sec = max(10, math.ceil(amp_len / 1000.0 * preset.extension_sec_per_kb))
    fwd_tm = winner.fwd_hit.binding_tm
    rev_tm = winner.rev_hit.binding_tm
    low_tm = min(fwd_tm, rev_tm)
    tm_diff_c = round(abs(fwd_tm - rev_tm), 2)
    recommended_ta_c = compute_recommended_ta(fwd_tm, rev_tm, preset, dmso_pct=dmso_pct)
    effective_ta_c = (
        round(float(settings.annealing_temp_c), 2)
        if settings.annealing_temp_c is not None
        else recommended_ta_c
    )
    ta_within_tolerance = True
    if abs(effective_ta_c - low_tm) > settings.tm_tolerance_c:
        ta_within_tolerance = False
        warnings.append(
            f"Effective Ta ({effective_ta_c:.1f} C) differs from lower primer binding Tm ({low_tm:.1f} C) "
            f"by > tm_tolerance_c ({settings.tm_tolerance_c:.1f} C)."
        )
    if settings.annealing_temp_c is not None and abs(effective_ta_c - recommended_ta_c) > settings.tm_tolerance_c:
        ta_within_tolerance = False
        warnings.append(
            f"Manual annealing_temp_c ({effective_ta_c:.1f} C) deviates from {preset.name} recommended Ta ({recommended_ta_c:.1f} C)."
        )
    if low_tm < settings.min_binding_tm_c:
        warnings.append(
            f"Minimum primer binding Tm ({low_tm:.1f} C) is below min_binding_tm_c ({settings.min_binding_tm_c:.1f} C)."
        )
    if tm_diff_c > settings.max_tm_diff_c:
        warnings.append(
            f"Primer binding Tm spread ({tm_diff_c:.1f} C) exceeds max_tm_diff_c ({settings.max_tm_diff_c:.1f} C)."
        )

    end_type: Literal["3prime", "blunt"] = "3prime" if preset.adds_3prime_a else "blunt"
    end_seq = "A" if preset.adds_3prime_a else ""
    left_end = TerminalEnd(
        overhang_type=end_type,
        overhang_seq=end_seq,
        phosphorylated=settings.phosphorylate_primers,
        enzyme=None,
    )
    right_end = TerminalEnd(
        overhang_type=end_type,
        overhang_seq=end_seq,
        phosphorylated=settings.phosphorylate_primers,
        enzyme=None,
    )

    thermocycler_program: list[dict[str, Any]] = [
        {
            "step": "Initial Denaturation",
            "temp_c": preset.denat_temp_c,
            "duration_sec": preset.initial_denat_sec,
            "cycles": 1,
            "notes": f"{preset.name} polymerase activation",
        },
        {
            "step": "Denaturation",
            "temp_c": preset.denat_temp_c,
            "duration_sec": preset.cycle_denat_sec,
            "cycles": settings.cycles,
            "notes": "",
        },
        {
            "step": "Annealing",
            "temp_c": effective_ta_c,
            "duration_sec": 20,
            "cycles": settings.cycles,
            "notes": f"Recommended Ta={recommended_ta_c:.1f} C (DMSO={dmso_pct:.1f}%)",
        },
        {
            "step": "Extension",
            "temp_c": preset.extension_temp_c,
            "duration_sec": cycle_ext_sec,
            "cycles": settings.cycles,
            "notes": f"{preset.extension_sec_per_kb:.0f} s/kb for {amp_len} bp",
        },
        {
            "step": "Final Extension",
            "temp_c": preset.extension_temp_c,
            "duration_sec": int(round(preset.final_extension_min * 60)),
            "cycles": 1,
            "notes": "",
        },
        {
            "step": "Hold",
            "temp_c": 4.0,
            "duration_sec": 0,
            "cycles": 1,
            "notes": "Infinite hold",
        },
    ]

    pcr_node = HistoryNode(
        op="op_0001",
        parents=[tmpl_sha],
        tool="pcr",
        actor=inp.actor,
        params={
            "template_id": template.id,
            "template_sha256": tmpl_sha,
            "template_topology": template.topology,
            "polymerase": preset.name,
            "fwd_primer": fwd_spec.sequence,
            "rev_primer": rev_spec.sequence,
            "fwd_start": winner.fwd_hit.start,
            "fwd_end": winner.fwd_hit.end,
            "rev_start": winner.rev_hit.start,
            "rev_end": winner.rev_hit.end,
            "amplicon_bp": amp_len,
            "extension_sec": ext_sec,
            "extension_time_sec": ext_sec,
            "recommended_ta_c": recommended_ta_c,
            "effective_ta_c": effective_ta_c,
            "dmso_pct": dmso_pct,
            "cycles": settings.cycles,
            "phosphorylate_primers": settings.phosphorylate_primers,
            "left_end": left_end.model_dump(mode="json"),
            "right_end": right_end.model_dump(mode="json"),
        },
        patch=HistoryPatch(fwd=[*seq_fwd, *feat_adds], rev=[*feat_dels, *seq_rev]),
    )

    product_id = inp.product_id or f"{template.id}_pcr"
    product_name = inp.product_name or f"{template.name or template.id} PCR product"
    amplicon_record = SequenceRecord(
        id=product_id,
        name=product_name,
        molecule="DNA",
        topology="linear",
        head_op=pcr_node.op,
        current=CurrentState(
            length=amp_len,
            sha256=compute_seq_sha256(winner.amplicon_seq),
            seq=chunk_sequence_80(winner.amplicon_seq),
            features=remapped_features,
            primers=bound_primers,
            structures_3d=projected_structs,
        ),
        ancestors=ancestors,
        history=[pcr_node],
    )

    saved_path: Path | None = None
    if inp.output_path is not None:
        saved_path = save_sequence(amplicon_record, resolve_tool_output_path(inp.output_path, ctx))

    return OutputModel(
        record=amplicon_record,
        amplicon_bp=amp_len,
        polymerase=preset.name,
        adds_3prime_a=preset.adds_3prime_a,
        extension_time_sec=ext_sec,
        recommended_ta_c=recommended_ta_c,
        effective_ta_c=effective_ta_c,
        tm_diff_c=tm_diff_c,
        ta_within_tolerance=ta_within_tolerance,
        dmso_pct=dmso_pct,
        phosphorylated_ends=settings.phosphorylate_primers,
        thermocycler_program=thermocycler_program,
        fwd_binding=_hit_to_schema(winner.fwd_hit),
        rev_binding=_hit_to_schema(winner.rev_hit),
        off_targets=off_targets,
        output_path=saved_path,
        warnings=list(dict.fromkeys(warnings)),
    )


SPEC: ActionSpec[InputModel, SettingsModel, OutputModel] = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
