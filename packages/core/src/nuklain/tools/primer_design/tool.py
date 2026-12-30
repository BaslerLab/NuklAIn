"""Deterministic primer design engine and ActionSpec export for `primer_design`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

import primer3

from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.model import (
    CircularInterval,
    Primer,
    SequenceRecord,
    Strand,
    Topology,
    reverse_complement,
)
from nuklain.registry.recorder import InvalidToolArgumentError
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.resources import resolve_config_dir
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.digest.enzymes import get_merged_rebase_entry
from nuklain.tools.primer_design.schema import (
    DesignedPrimer,
    InputModel,
    OutputModel,
    PrimerPairCandidate,
    SaltCorrection,
    SettingsModel,
    TmMethod,
)
from nuklain.tools.primer_design.thermo import (
    PolymerasePreset,
    build_oligo_order_sheet,
    calc_end_stability,
    calc_hairpin,
    calc_heterodimer,
    calc_homodimer,
    calc_tm,
    compute_recommended_ta,
    evaluate_primer_thermo,
    load_polymerase_preset,
)

_MANIFEST = load_tool_manifest(__file__)

_SETTINGS_SCHEMA_DEFAULTS: dict[str, float] = {
    "target_tm": 60.0,
    "na_mm": 50.0,
    "mg_mm": 2.0,
    "dntp_mm": 0.2,
    "primer_conc_nm": 500.0,
}


@dataclass(frozen=True)
class _EffectiveConditions:
    polymerase: str
    preset: PolymerasePreset
    target_tm: float
    tm_method: TmMethod
    salt_correction: SaltCorrection
    na_mm: float
    mg_mm: float
    dntp_mm: float
    primer_conc_nm: float


@dataclass(frozen=True)
class _ScoredCandidate:
    primer: DesignedPrimer
    flank_offset: int


def _normalize_dna(raw: str | None) -> str:
    if not raw:
        return ""
    return "".join(raw.split()).upper().replace("U", "T")


def _resolve_effective_conditions(
    settings: SettingsModel, workspace_root: Path
) -> _EffectiveConditions:
    """Merge `polymerases.toml` preset values with explicit user overrides."""
    preset = load_polymerase_preset(settings.polymerase, workspace_root=workspace_root)
    all_fields_from_resolver = set(SettingsModel.model_fields.keys()) <= settings.model_fields_set

    def _pick(field_name: str, preset_value: float) -> float:
        raw_val = float(getattr(settings, field_name))
        if not all_fields_from_resolver:
            return raw_val if field_name in settings.model_fields_set else preset_value
        if raw_val != _SETTINGS_SCHEMA_DEFAULTS[field_name]:
            return raw_val
        return preset_value

    na_mm = _pick("na_mm", preset.na_mm)
    mg_mm = _pick("mg_mm", preset.mg_mm)
    dntp_mm = _pick("dntp_mm", preset.dntp_mm)
    primer_conc_nm = _pick("primer_conc_nm", preset.primer_conc_nm)
    target_tm = _pick("target_tm", preset.default_target_tm)

    if na_mm <= 0.0 and mg_mm <= 0.0:
        raise ValueError("Effective ion concentrations require at least one of `na_mm` or `mg_mm` > 0.")

    return _EffectiveConditions(
        polymerase=preset.name,
        preset=preset,
        target_tm=target_tm,
        tm_method=settings.tm_method,
        salt_correction=settings.salt_correction,
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
    )


def _interval_from_start_len(start: int, length: int, seq_len: int) -> tuple[int, int]:
    """Compute canonical `[start, end)` half-open interval bounds for a circular or linear slice."""
    norm_start = start % seq_len
    end = (norm_start + length) % seq_len
    if end == 0 and (norm_start > 0 or length == seq_len):
        end = seq_len
    return norm_start, end


_IUPAC_CONCRETE_BASE: dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "A",
    "Y": "C",
    "S": "G",
    "W": "A",
    "K": "G",
    "M": "A",
    "B": "C",
    "D": "A",
    "H": "A",
    "V": "A",
    "N": "A",
}

_SALT_CORRECTION_PRIMER3_CODE: dict[str, int] = {
    "santalucia1998": 1,
    "owczarzy2004": 2,
    "owczarzy2008": 2,
}


@dataclass(frozen=True)
class _AnchorHit:
    source_idx: int
    source_label: str
    strand: Strand
    three_prime_pos: int
    context_16: str


@dataclass(frozen=True)
class _AnchorIndex:
    anchor_bp: int
    primary_len: int
    primary_topology: Topology
    by_anchor: dict[str, tuple[_AnchorHit, ...]]


def _concrete_site(site: str) -> str:
    return "".join(_IUPAC_CONCRETE_BASE.get(ch, "A") for ch in site.upper())


def _resolve_enzyme_tail(
    enzyme_name: str,
    *,
    in_frame: bool,
    frame_offset: int,
    base_tail: str,
    reverse: bool,
) -> tuple[str, list[str]]:
    """Build 5'-clamped restriction enzyme overhang using REBASE `min_5prime_flank_bp`."""
    entry = get_merged_rebase_entry(enzyme_name.strip())
    if entry is None:
        raise ValueError(f"Unknown restriction enzyme `{enzyme_name}` in REBASE commercial catalog.")
    clamp = str(entry.get("recommended_clamp_seq") or "").upper()
    min_flank = max(1, int(entry.get("min_5prime_flank_bp", 2)))
    if len(clamp) < min_flank:
        pad_seed = ("GCGATCGC" * ((min_flank // 8) + 1))
        clamp = (clamp + pad_seed)[:min_flank]
    site = _concrete_site(str(entry["site"]))
    notes: list[str] = []
    pad = ""
    if in_frame:
        cut_top = int(entry.get("cut_top", 0))
        rem = max(0, len(site) - cut_top) if not reverse else max(0, cut_top)
        needed = (frame_offset - ((rem + len(base_tail)) % 3)) % 3
        pad = "G" * needed
        if pad:
            notes.append(
                f"Added {needed}-bp G frame-preserving spacer after {entry['name']} site (`{site}`)."
            )
    return f"{clamp}{site}{pad}{base_tail}", notes


def _strip_construct_ext(token: str) -> str:
    stem = token.strip()
    for ext in (".nkl.gz", ".oc.json", ".nkl", ".dna", ".gbk", ".gb", ".genbank", ".embl", ".fasta", ".fa", ".fna"):
        if stem.lower().endswith(ext):
            return stem[: len(stem) - len(ext)]
    return stem


def _resolve_background_sequences(
    inp: InputModel,
    ctx: ActionContext,
    *,
    base_record: SequenceRecord | None = None,
    notes: list[str] | None = None,
) -> list[tuple[str, str, Topology]]:
    """Load optional background constructs, files, and raw sequences for off-target screening."""
    backgrounds: list[tuple[str, str, Topology]] = []
    for idx, raw_seq in enumerate(inp.background_sequences):
        cleaned = _normalize_dna(raw_seq)
        if cleaned:
            backgrounds.append((f"bg_seq_{idx + 1}", cleaned, "linear"))
    for path in inp.background_paths:
        rec = load_sequence(resolve_tool_input_path(path, ctx))
        cleaned = rec.sequence_str().upper().replace("U", "T")
        if cleaned:
            backgrounds.append((rec.id, cleaned, rec.topology))
    vector_dirs: list[Path] = []
    ws_vectors = (ctx.workspace_root / "configs" / "vectors").resolve()
    if ws_vectors.is_dir():
        vector_dirs.append(ws_vectors)
    resolved_vectors = resolve_config_dir("configs/vectors", workspace_root=ctx.workspace_root)
    if resolved_vectors is not None and resolved_vectors.resolve() not in vector_dirs:
        vector_dirs.append(resolved_vectors.resolve())
    default_vectors = resolve_config_dir("configs/vectors", env_var=None)
    if default_vectors is not None and default_vectors.resolve() not in vector_dirs:
        vector_dirs.append(default_vectors.resolve())

    vec_by_lower: dict[str, Path] = {}
    for vectors_dir in vector_dirs:
        if vectors_dir.is_dir():
            for p in sorted(vectors_dir.iterdir()):
                if p.is_file() and p.suffix.lower() in {".nkl", ".dna", ".gb", ".gbk", ".fasta", ".fa"}:
                    vec_by_lower.setdefault(p.stem.lower(), p)

    target_keys: set[str] = set()
    if base_record is not None:
        for raw_val in (base_record.id, base_record.name):
            if raw_val and raw_val.strip():
                v_low = raw_val.strip().lower()
                target_keys.add(v_low)
                target_keys.add(_strip_construct_ext(v_low))

    for cid in inp.background_construct_ids:
        key = cid.strip()
        if not key:
            continue
        stem_key = _strip_construct_ext(key)
        key_low = key.lower()
        stem_low = stem_key.lower()
        if key_low in {"active", "current"} or stem_low in target_keys or key_low in target_keys:
            if notes is not None:
                notes.append(
                    f"Skipped `background_construct_ids` entry `{cid}` (refers to the active/target template itself, "
                    "which is already screened for off-target binding)."
                )
            continue
        target_path = vec_by_lower.get(key_low) or vec_by_lower.get(stem_low)
        if target_path is None:
            direct_cand = resolve_tool_input_path(Path(key), ctx)
            if direct_cand.is_file():
                target_path = direct_cand
        if target_path is None:
            for ext in ("", ".nkl", ".nkl.gz", ".dna", ".gb", ".gbk", ".fasta", ".fa", ".embl"):
                cand = ctx.workspace_root / f"{stem_key}{ext}"
                if cand.is_file():
                    target_path = cand
                    break
        if target_path is None:
            raise ValueError(f"Background construct `{cid}` not found in `configs/vectors/` or workspace.")
        rec = load_sequence(target_path)
        cleaned = rec.sequence_str().upper().replace("U", "T")
        if cleaned:
            backgrounds.append((rec.id, cleaned, rec.topology))
    return backgrounds


def _index_sequence_anchors(
    by_anchor: dict[str, list[_AnchorHit]],
    *,
    source_idx: int,
    source_label: str,
    seq: str,
    topology: Topology,
    anchor_bp: int,
) -> None:
    seq_len = len(seq)
    if seq_len < anchor_bp:
        return
    ctx_bp = 16
    ext = seq + seq[: max(anchor_bp, ctx_bp)] if topology == "circular" else seq
    limit = seq_len if topology == "circular" else (seq_len - anchor_bp + 1)

    for pos in range(limit):
        fwd_anchor = ext[pos : pos + anchor_bp]
        three_p_fwd = (pos + anchor_bp) % seq_len if topology == "circular" else (pos + anchor_bp)
        if topology == "circular":
            start_16 = (pos + anchor_bp - ctx_bp) % seq_len
            ctx_fwd = "".join(seq[(start_16 + k) % seq_len] for k in range(ctx_bp))
        else:
            ctx_fwd = seq[max(0, pos + anchor_bp - ctx_bp) : pos + anchor_bp]
        by_anchor[fwd_anchor].append(
            _AnchorHit(
                source_idx=source_idx,
                source_label=source_label,
                strand=1,
                three_prime_pos=three_p_fwd,
                context_16=ctx_fwd,
            )
        )

        rev_anchor = reverse_complement(fwd_anchor, "DNA")
        three_p_rev = pos % seq_len if topology == "circular" else pos
        if topology == "circular":
            ctx_raw = "".join(seq[(pos + k) % seq_len] for k in range(ctx_bp))
        else:
            ctx_raw = seq[pos : min(seq_len, pos + ctx_bp)]
        ctx_rev = reverse_complement(ctx_raw, "DNA")
        by_anchor[rev_anchor].append(
            _AnchorHit(
                source_idx=source_idx,
                source_label=source_label,
                strand=-1,
                three_prime_pos=three_p_rev,
                context_16=ctx_rev,
            )
        )


def _build_anchor_index(
    *,
    seq: str,
    topology: Topology,
    inp: InputModel,
    anchor_bp: int,
    ctx: ActionContext,
    base_record: SequenceRecord | None = None,
    notes: list[str] | None = None,
) -> _AnchorIndex:
    raw_map: dict[str, list[_AnchorHit]] = defaultdict(list)
    _index_sequence_anchors(
        raw_map,
        source_idx=0,
        source_label="template",
        seq=seq,
        topology=topology,
        anchor_bp=anchor_bp,
    )
    for idx, (label, bseq, btopo) in enumerate(
        _resolve_background_sequences(inp, ctx, base_record=base_record, notes=notes),
        start=1,
    ):
        _index_sequence_anchors(
            raw_map,
            source_idx=idx,
            source_label=label,
            seq=bseq,
            topology=btopo,
            anchor_bp=anchor_bp,
        )
    frozen = {k: tuple(v) for k, v in raw_map.items()}
    return _AnchorIndex(
        anchor_bp=anchor_bp,
        primary_len=len(seq),
        primary_topology=topology,
        by_anchor=frozen,
    )


def _evaluate_off_targets(
    *,
    binding_seq: str,
    strand: Strand,
    start: int,
    end: int,
    anchor_index: _AnchorIndex | None,
    eff: _EffectiveConditions,
) -> tuple[int, float | None, int]:
    """Return `(total_off_target_hits, min_off_target_dg, background_hit_count)`."""
    if anchor_index is None or len(binding_seq) < anchor_index.anchor_bp:
        return 0, None, 0
    anchor = binding_seq[-anchor_index.anchor_bp :]
    hits = anchor_index.by_anchor.get(anchor, ())
    if not hits:
        return 0, None, 0

    if strand == 1:
        expected_3p = end % anchor_index.primary_len if anchor_index.primary_topology == "circular" else end
    else:
        expected_3p = start % anchor_index.primary_len if anchor_index.primary_topology == "circular" else start

    off_hits: list[_AnchorHit] = []
    bg_hits = 0
    for hit in hits:
        if hit.source_idx == 0 and hit.strand == strand and hit.three_prime_pos == expected_3p:
            continue
        off_hits.append(hit)
        if hit.source_idx > 0:
            bg_hits += 1

    if not off_hits:
        return 0, None, 0

    tail_probe = binding_seq[-min(16, len(binding_seq)) :]
    min_dg: float | None = None
    for hit in off_hits[:8]:
        st = calc_end_stability(
            tail_probe,
            reverse_complement(hit.context_16, "DNA"),
            na_mm=eff.na_mm,
            mg_mm=eff.mg_mm,
            dntp_mm=eff.dntp_mm,
            primer_conc_nm=eff.primer_conc_nm,
        )
        if min_dg is None or st.dg_kcal < min_dg:
            min_dg = st.dg_kcal
    return len(off_hits), min_dg, bg_hits


def _has_palindromic_re_site(tail_seq: str) -> bool:
    """Return True if `tail_seq` contains a >=6-bp palindromic restriction-like motif."""
    clean = _normalize_dna(tail_seq)
    for k in (8, 6):
        if len(clean) < k:
            continue
        for i in range(len(clean) - k + 1):
            sub = clean[i : i + k]
            if sub == reverse_complement(sub, "DNA"):
                return True
    return False


def _score_candidate(
    *,
    primer_id: str,
    name: str,
    direction: Literal["forward", "reverse"],
    strand: Strand,
    tail_seq: str,
    binding_seq: str,
    start: int,
    end: int,
    flank_offset: int,
    eff: _EffectiveConditions,
    settings: SettingsModel,
    anchor_index: _AnchorIndex | None = None,
    re_enzyme: str | None = None,
) -> _ScoredCandidate:
    full_seq = f"{tail_seq}{binding_seq}"
    profile = evaluate_primer_thermo(
        full_seq,
        binding_seq,
        na_mm=eff.na_mm,
        mg_mm=eff.mg_mm,
        dntp_mm=eff.dntp_mm,
        primer_conc_nm=eff.primer_conc_nm,
        tm_method=eff.tm_method,
        salt_correction=eff.salt_correction,
    )

    warnings: list[str] = []
    tm_diff = abs(profile.binding_tm - eff.target_tm)
    penalty = tm_diff
    qc_passed = True

    if profile.hairpin_tm > settings.max_hairpin_tm:
        qc_passed = False
        penalty += 10.0 + 2.0 * (profile.hairpin_tm - settings.max_hairpin_tm)
        warnings.append(
            f"{name}: hairpin Tm {profile.hairpin_tm:.2f} C exceeds max_hairpin_tm ({settings.max_hairpin_tm:.2f} C)."
        )

    if profile.homodimer_dg < settings.min_dimer_dg:
        is_re_tail = bool(tail_seq) and (re_enzyme is not None or _has_palindromic_re_site(tail_seq))
        if is_re_tail:
            bind_homo = calc_homodimer(
                binding_seq,
                na_mm=eff.na_mm,
                mg_mm=eff.mg_mm,
                dntp_mm=eff.dntp_mm,
                primer_conc_nm=eff.primer_conc_nm,
            )
            three_p_homo = calc_end_stability(
                full_seq,
                full_seq,
                na_mm=eff.na_mm,
                mg_mm=eff.mg_mm,
                dntp_mm=eff.dntp_mm,
                primer_conc_nm=eff.primer_conc_nm,
            )
            if bind_homo.dg_kcal < settings.min_dimer_dg or three_p_homo.dg_kcal < settings.min_dimer_dg:
                eff_dg = min(bind_homo.dg_kcal, three_p_homo.dg_kcal)
                qc_passed = False
                penalty += 10.0 + 2.0 * (settings.min_dimer_dg - eff_dg)
                warnings.append(
                    f"{name}: binding/3'-end homodimer dG {eff_dg:.2f} kcal/mol is below min_dimer_dg ({settings.min_dimer_dg:.2f} kcal/mol)."
                )
        else:
            qc_passed = False
            penalty += 10.0 + 2.0 * (settings.min_dimer_dg - profile.homodimer_dg)
            warnings.append(
                f"{name}: homodimer dG {profile.homodimer_dg:.2f} kcal/mol is below min_dimer_dg ({settings.min_dimer_dg:.2f} kcal/mol)."
            )

    if settings.gc_clamp and not profile.gc_clamp:
        qc_passed = False
        penalty += 2.5
        warnings.append(f"{name}: lacks a 3' G/C clamp.")

    if profile.end_stability_dg < settings.min_end_stability_dg:
        qc_passed = False
        penalty += 6.0 + 2.0 * (settings.min_end_stability_dg - profile.end_stability_dg)
        warnings.append(
            f"{name}: 3'-end pentamer stability {profile.end_stability_dg:.2f} kcal/mol is overly stable "
            f"(< {settings.min_end_stability_dg:.2f} kcal/mol; non-specific 3' mispriming risk)."
        )
    elif profile.end_stability_dg > settings.max_end_stability_dg:
        penalty += 1.5 * (profile.end_stability_dg - settings.max_end_stability_dg)
        if settings.enforce_end_stability_bounds:
            qc_passed = False
            warnings.append(
                f"{name}: 3'-end pentamer stability {profile.end_stability_dg:.2f} kcal/mol exceeds "
                f"max_end_stability_dg ({settings.max_end_stability_dg:.2f} kcal/mol; weak 3' anchor)."
            )

    snapback_dg = profile.hairpin_dg
    if len(tail_seq) >= 3:
        bind_hp = calc_hairpin(
            binding_seq,
            na_mm=eff.na_mm,
            mg_mm=eff.mg_mm,
            dntp_mm=eff.dntp_mm,
            primer_conc_nm=eff.primer_conc_nm,
        )
        tail_vs_3p = calc_heterodimer(
            tail_seq,
            binding_seq[-min(14, len(binding_seq)) :],
            na_mm=eff.na_mm,
            mg_mm=eff.mg_mm,
            dntp_mm=eff.dntp_mm,
            primer_conc_nm=eff.primer_conc_nm,
        )
        snapback_dg = round(min(profile.hairpin_dg, tail_vs_3p.dg_kcal), 2)
        if snapback_dg < settings.max_snapback_dg and (
            profile.hairpin_dg < bind_hp.dg_kcal - 1.5 or tail_vs_3p.dg_kcal < settings.max_snapback_dg
        ):
            qc_passed = False
            penalty += 8.0 + 2.0 * (settings.max_snapback_dg - snapback_dg)
            warnings.append(
                f"{name}: chimeric 5'-tail snapback onto 3' binding end (dG={snapback_dg:.2f} kcal/mol < {settings.max_snapback_dg:.2f} kcal/mol)."
            )

    off_hits, off_dg, bg_hits = _evaluate_off_targets(
        binding_seq=binding_seq,
        strand=strand,
        start=start,
        end=end,
        anchor_index=anchor_index,
        eff=eff,
    )
    if off_hits > 0:
        anchor_str = binding_seq[-anchor_index.anchor_bp :] if anchor_index else binding_seq[-8:]
        dg_pen = max(0.0, -(off_dg or 0.0))
        penalty += 25.0 + 5.0 * off_hits + 0.5 * dg_pen
        if bg_hits > 0 or (off_dg is not None and off_dg <= -6.5):
            qc_passed = False
        warnings.append(
            f"{name}: {off_hits} off-target {len(anchor_str)}-bp 3'-anchor (`{anchor_str}`) match(es)"
            + (f" (min dG={off_dg:.2f} kcal/mol)." if off_dg is not None else ".")
        )

    # Deterministic tie-breaker prioritizing minimal flanking shift and compact binding length.
    penalty += 1e-4 * flank_offset + 1e-6 * len(binding_seq)

    designed = DesignedPrimer(
        id=primer_id,
        name=name,
        direction=direction,
        strand=strand,
        sequence=full_seq,
        binding_sequence=binding_seq,
        tail_sequence=tail_seq,
        tail_len=len(tail_seq),
        start=start,
        end=end,
        length=len(full_seq),
        binding_length=len(binding_seq),
        gc_percent=profile.gc_percent,
        gc_clamp=profile.gc_clamp,
        tm=profile.binding_tm,
        binding_tm=profile.binding_tm,
        full_tm=profile.full_tm,
        hairpin_tm=profile.hairpin_tm,
        hairpin_dg=profile.hairpin_dg,
        homodimer_tm=profile.homodimer_tm,
        homodimer_dg=profile.homodimer_dg,
        end_stability_dg=profile.end_stability_dg,
        off_target_hits=off_hits,
        off_target_max_dg=off_dg,
        snapback_hairpin_dg=snapback_dg,
        penalty=round(penalty, 6),
        qc_passed=qc_passed,
        warnings=warnings,
    )
    return _ScoredCandidate(primer=designed, flank_offset=flank_offset)


def _recommended_anneal_tm(fwd_tm: float, rev_tm: float, preset: PolymerasePreset) -> float:
    return compute_recommended_ta(fwd_tm, rev_tm, preset)


def _build_pair_candidate(
    *,
    rank: int,
    fwd: DesignedPrimer,
    rev: DesignedPrimer,
    amplicon_bp: int,
    eff: _EffectiveConditions,
    settings: SettingsModel,
    allow_overlap_heterodimer: bool = False,
) -> PrimerPairCandidate:
    het = calc_heterodimer(
        fwd.sequence,
        rev.sequence,
        na_mm=eff.na_mm,
        mg_mm=eff.mg_mm,
        dntp_mm=eff.dntp_mm,
        primer_conc_nm=eff.primer_conc_nm,
    )
    tm_diff = round(abs(fwd.binding_tm - rev.binding_tm), 2)
    pair_warnings = [*fwd.warnings, *rev.warnings]
    qc_passed = fwd.qc_passed and rev.qc_passed
    het_pen = 0.0

    if het.dg_kcal < settings.min_dimer_dg:
        if allow_overlap_heterodimer:
            pair_warnings.append(
                f"Overlapping SDM pair complementary duplex dG={het.dg_kcal:.2f} kcal/mol (expected for QuikChange-style primers)."
            )
        else:
            qc_passed = False
            het_pen = 10.0 + 2.0 * (settings.min_dimer_dg - het.dg_kcal)
            pair_warnings.append(
                f"Heterodimer dG {het.dg_kcal:.2f} kcal/mol is below min_dimer_dg ({settings.min_dimer_dg:.2f} kcal/mol)."
            )

    pair_penalty = round(fwd.penalty + rev.penalty + 1.5 * tm_diff + het_pen, 6)
    return PrimerPairCandidate(
        rank=rank,
        forward=fwd,
        reverse=rev,
        amplicon_bp=amplicon_bp,
        tm_diff=tm_diff,
        recommended_anneal_tm=_recommended_anneal_tm(fwd.binding_tm, rev.binding_tm, eff.preset),
        heterodimer_tm=het.tm,
        heterodimer_dg=het.dg_kcal,
        penalty=pair_penalty,
        qc_passed=qc_passed,
        warnings=pair_warnings,
    )


def _design_pair_with_primer3(
    *,
    seq: str,
    topology: Topology,
    t_start: int,
    t_end: int,
    target_len: int,
    max_flank_f: int,
    max_flank_r: int,
    fwd_tail: str,
    rev_tail: str,
    inp: InputModel,
    settings: SettingsModel,
    eff: _EffectiveConditions,
    anchor_index: _AnchorIndex,
) -> tuple[list[_ScoredCandidate], list[_ScoredCandidate], list[PrimerPairCandidate], list[str]] | None:
    """Design candidate primer pairs via `primer3.bindings.design_primers` when requested."""
    seq_len = len(seq)
    search_start = (t_start - max_flank_f) % seq_len if topology == "circular" else max(0, t_start - max_flank_f)
    span_len = min(seq_len, max_flank_f + target_len + max_flank_r) if topology == "circular" else min(
        seq_len - search_start, max_flank_f + target_len + max_flank_r
    )
    lin_seq = "".join(seq[(search_start + k) % seq_len] for k in range(span_len)) if topology == "circular" else seq[
        search_start : search_start + span_len
    ]
    if len(lin_seq) < settings.min_len * 2:
        return None

    min_prod = max(settings.min_len * 2, min(target_len, len(lin_seq) // 2))
    seq_args: dict[str, Any] = {
        "SEQUENCE_ID": inp.name_prefix,
        "SEQUENCE_TEMPLATE": lin_seq,
    }
    if max_flank_f > 0 or max_flank_r > 0:
        seq_args["SEQUENCE_TARGET"] = [max_flank_f, min(target_len, len(lin_seq) - max_flank_f)]
    else:
        seq_args["SEQUENCE_INCLUDED_REGION"] = [0, len(lin_seq)]

    opt_len = max(settings.min_len, min(settings.max_len, (settings.min_len + settings.max_len) // 2))
    global_args: dict[str, Any] = {
        "PRIMER_OPT_SIZE": opt_len,
        "PRIMER_MIN_SIZE": settings.min_len,
        "PRIMER_MAX_SIZE": settings.max_len,
        "PRIMER_OPT_TM": eff.target_tm,
        "PRIMER_MIN_TM": max(35.0, eff.target_tm - 10.0),
        "PRIMER_MAX_TM": min(85.0, eff.target_tm + 10.0),
        "PRIMER_TM_FORMULA": 1 if eff.tm_method == "santalucia1998" else 0,
        "PRIMER_SALT_CORRECTIONS": _SALT_CORRECTION_PRIMER3_CODE.get(eff.salt_correction, 2),
        "PRIMER_SALT_MONOVALENT": eff.na_mm,
        "PRIMER_SALT_DIVALENT": eff.mg_mm,
        "PRIMER_DNTP_CONC": eff.dntp_mm,
        "PRIMER_DNA_CONC": eff.primer_conc_nm,
        "PRIMER_GC_CLAMP": 1 if settings.gc_clamp else 0,
        "PRIMER_PRODUCT_SIZE_RANGE": [[min_prod, len(lin_seq)]],
        "PRIMER_NUM_RETURN": max(5, settings.max_candidates * 2),
    }

    res = primer3.bindings.design_primers(seq_args, global_args)
    n_ret = int(res.get("PRIMER_PAIR_NUM_RETURNED", 0))
    if n_ret <= 0 and "SEQUENCE_TARGET" in seq_args:
        # Relax to SEQUENCE_INCLUDED_REGION across full window before falling back.
        seq_args.pop("SEQUENCE_TARGET", None)
        seq_args["SEQUENCE_INCLUDED_REGION"] = [0, len(lin_seq)]
        res = primer3.bindings.design_primers(seq_args, global_args)
        n_ret = int(res.get("PRIMER_PAIR_NUM_RETURNED", 0))
    if n_ret <= 0:
        return None

    fwd_cands: list[_ScoredCandidate] = []
    rev_cands: list[_ScoredCandidate] = []
    pairs: list[PrimerPairCandidate] = []
    seen_f: set[tuple[int, int, str]] = set()
    seen_r: set[tuple[int, int, str]] = set()

    for idx in range(n_ret):
        l_coord = res.get(f"PRIMER_LEFT_{idx}")
        r_coord = res.get(f"PRIMER_RIGHT_{idx}")
        if not l_coord or not r_coord:
            continue
        l_rel, l_len = int(l_coord[0]), int(l_coord[1])
        r_rel_3p, r_len = int(r_coord[0]), int(r_coord[1])
        f_start = (search_start + l_rel) % seq_len if topology == "circular" else (search_start + l_rel)
        f_s, f_e = _interval_from_start_len(f_start, l_len, seq_len)
        f_bind = CircularInterval(start=f_s, end=f_e, strand=1).extract(seq, topology)

        r_rel_start = r_rel_3p - r_len + 1
        r_start = (search_start + r_rel_start) % seq_len if topology == "circular" else (search_start + r_rel_start)
        r_s, r_e = _interval_from_start_len(r_start, r_len, seq_len)
        r_bind = CircularInterval(start=r_s, end=r_e, strand=-1).extract(
            seq, topology, orient_by_strand=True
        )

        f_scored = _score_candidate(
            primer_id=f"{inp.name_prefix}_F_p3_{idx}",
            name=f"{inp.name_prefix}_F",
            direction="forward",
            strand=1,
            tail_seq=fwd_tail,
            binding_seq=f_bind,
            start=f_s,
            end=f_e,
            flank_offset=abs(l_rel - max_flank_f),
            eff=eff,
            settings=settings,
            anchor_index=anchor_index,
            re_enzyme=inp.fwd_enzyme,
        )
        r_scored = _score_candidate(
            primer_id=f"{inp.name_prefix}_R_p3_{idx}",
            name=f"{inp.name_prefix}_R",
            direction="reverse",
            strand=-1,
            tail_seq=rev_tail,
            binding_seq=r_bind,
            start=r_s,
            end=r_e,
            flank_offset=abs((max_flank_f + target_len - 1) - r_rel_3p),
            eff=eff,
            settings=settings,
            anchor_index=anchor_index,
            re_enzyme=inp.rev_enzyme,
        )
        if (f_s, f_e, f_bind) not in seen_f:
            seen_f.add((f_s, f_e, f_bind))
            fwd_cands.append(f_scored)
        if (r_s, r_e, r_bind) not in seen_r:
            seen_r.add((r_s, r_e, r_bind))
            rev_cands.append(r_scored)

        prod_len = int(res.get(f"PRIMER_PAIR_{idx}_PRODUCT_SIZE", max(l_len, r_rel_3p - l_rel + 1)))
        pairs.append(
            _build_pair_candidate(
                rank=0,
                fwd=f_scored.primer,
                rev=r_scored.primer,
                amplicon_bp=prod_len + len(fwd_tail) + len(rev_tail),
                eff=eff,
                settings=settings,
            )
        )

    if not pairs:
        return None
    fwd_cands.sort(key=lambda c: (c.primer.penalty, c.primer.start, c.primer.length, c.primer.sequence))
    rev_cands.sort(key=lambda c: (c.primer.penalty, c.primer.start, c.primer.length, c.primer.sequence))
    pairs.sort(
        key=lambda p: (
            p.penalty,
            p.forward.start,
            p.reverse.start,
            p.forward.length,
            p.reverse.length,
            p.forward.sequence,
            p.reverse.sequence,
        )
    )
    ranked_pairs = [p.model_copy(update={"rank": i + 1}) for i, p in enumerate(pairs[: settings.max_candidates])]
    return fwd_cands, rev_cands, ranked_pairs, []


def _design_pair_or_overhang(
    *,
    seq: str,
    topology: Topology,
    inp: InputModel,
    settings: SettingsModel,
    eff: _EffectiveConditions,
    ctx: ActionContext,
    base_record: SequenceRecord | None = None,
) -> tuple[list[_ScoredCandidate], list[_ScoredCandidate], list[PrimerPairCandidate], list[str], str]:
    seq_len = len(seq)
    if (inp.target_start is None) != (inp.target_end is None):
        raise ValueError("Provide both `target_start` and `target_end`, or omit both to amplify the whole sequence.")

    t_start = 0 if inp.target_start is None else inp.target_start
    t_end = seq_len if inp.target_end is None else inp.target_end
    target_iv = CircularInterval(start=t_start, end=t_end, strand=1)
    target_len = target_iv.length(seq_len, topology)
    if target_len <= 0:
        raise ValueError("Target interval `[target_start, target_end)` must be non-empty.")

    fwd_tail = _normalize_dna(inp.fwd_tail)
    rev_tail = _normalize_dna(inp.rev_tail)
    warnings: list[str] = []

    if inp.fwd_enzyme:
        fwd_tail, f_notes = _resolve_enzyme_tail(
            inp.fwd_enzyme,
            in_frame=inp.in_frame,
            frame_offset=inp.frame_offset,
            base_tail=fwd_tail,
            reverse=False,
        )
        warnings.extend(f_notes)
    if inp.rev_enzyme:
        rev_tail, r_notes = _resolve_enzyme_tail(
            inp.rev_enzyme,
            in_frame=inp.in_frame,
            frame_offset=inp.frame_offset,
            base_tail=rev_tail,
            reverse=True,
        )
        warnings.extend(r_notes)

    if inp.mode == "overhang" and not fwd_tail and not rev_tail:
        warnings.append(
            "`overhang` mode invoked without `fwd_tail`, `rev_tail`, `fwd_enzyme`, or `rev_enzyme`; designing flush primers."
        )

    max_flank_f = (
        min(inp.flank_bp, t_start)
        if topology == "linear"
        else min(inp.flank_bp, max(0, seq_len - target_len))
    )
    max_flank_r = (
        min(inp.flank_bp, seq_len - t_end)
        if topology == "linear"
        else min(inp.flank_bp, max(0, seq_len - target_len))
    )

    if target_len + max_flank_f < settings.min_len or target_len + max_flank_r < settings.min_len:
        raise ValueError(
            f"Target span ({target_len} bp) plus flanking ({inp.flank_bp} bp) is shorter than `min_len` ({settings.min_len} bp)."
        )

    anchor_index = _build_anchor_index(
        seq=seq,
        topology=topology,
        inp=inp,
        anchor_bp=settings.off_target_anchor_bp,
        ctx=ctx,
        base_record=base_record,
        notes=warnings,
    )

    if settings.engine == "primer3_core":
        p3_res = _design_pair_with_primer3(
            seq=seq,
            topology=topology,
            t_start=t_start,
            t_end=t_end,
            target_len=target_len,
            max_flank_f=max_flank_f,
            max_flank_r=max_flank_r,
            fwd_tail=fwd_tail,
            rev_tail=rev_tail,
            inp=inp,
            settings=settings,
            eff=eff,
            anchor_index=anchor_index,
        )
        if p3_res is not None:
            p3_f, p3_r, p3_pairs, p3_w = p3_res
            return p3_f, p3_r, p3_pairs, [*warnings, *p3_w], "primer3_core"
        warnings.append(
            "primer3_core returned 0 candidate pairs within strict bounds; fell back to nuklain_thal exhaustive scan."
        )

    fwd_candidates: list[_ScoredCandidate] = []
    for delta_f in range(max_flank_f + 1):
        f_start = (t_start - delta_f) % seq_len if topology == "circular" else (t_start - delta_f)
        max_bind = min(settings.max_len, target_len + delta_f)
        for length in range(settings.min_len, max_bind + 1):
            start_pos, end_pos = _interval_from_start_len(f_start, length, seq_len)
            bind_seq = CircularInterval(start=start_pos, end=end_pos, strand=1).extract(
                seq, topology
            )
            scored = _score_candidate(
                primer_id=f"{inp.name_prefix}_F_{delta_f}_{length}",
                name=f"{inp.name_prefix}_F",
                direction="forward",
                strand=1,
                tail_seq=fwd_tail,
                binding_seq=bind_seq,
                start=start_pos,
                end=end_pos,
                flank_offset=delta_f,
                eff=eff,
                settings=settings,
                anchor_index=anchor_index,
                re_enzyme=inp.fwd_enzyme,
            )
            fwd_candidates.append(scored)

    rev_candidates: list[_ScoredCandidate] = []
    for delta_r in range(max_flank_r + 1):
        max_bind = min(settings.max_len, target_len + delta_r)
        for length in range(settings.min_len, max_bind + 1):
            if topology == "linear":
                r_start = (t_end + delta_r) - length
                r_end = t_end + delta_r
            else:
                r_start = (t_end + delta_r - length) % seq_len
                r_start, r_end = _interval_from_start_len(r_start, length, seq_len)
            bind_seq = CircularInterval(start=r_start, end=r_end, strand=-1).extract(
                seq, topology, orient_by_strand=True
            )
            scored = _score_candidate(
                primer_id=f"{inp.name_prefix}_R_{delta_r}_{length}",
                name=f"{inp.name_prefix}_R",
                direction="reverse",
                strand=-1,
                tail_seq=rev_tail,
                binding_seq=bind_seq,
                start=r_start,
                end=r_end,
                flank_offset=delta_r,
                eff=eff,
                settings=settings,
                anchor_index=anchor_index,
                re_enzyme=inp.rev_enzyme,
            )
            rev_candidates.append(scored)

    fwd_candidates.sort(
        key=lambda c: (c.primer.penalty, c.primer.start, c.primer.length, c.primer.sequence)
    )
    rev_candidates.sort(
        key=lambda c: (c.primer.penalty, c.primer.start, c.primer.length, c.primer.sequence)
    )

    pool_k = max(16, settings.max_candidates * 4)
    top_fwd = fwd_candidates[:pool_k]
    top_rev = rev_candidates[:pool_k]

    raw_pairs: list[PrimerPairCandidate] = []
    for fc in top_fwd:
        for rc in top_rev:
            template_span = target_len + fc.flank_offset + rc.flank_offset
            if template_span > seq_len:
                continue
            if template_span < max(fc.primer.binding_length, rc.primer.binding_length):
                continue
            amp_bp = template_span + len(fwd_tail) + len(rev_tail)
            pair = _build_pair_candidate(
                rank=0,
                fwd=fc.primer,
                rev=rc.primer,
                amplicon_bp=amp_bp,
                eff=eff,
                settings=settings,
            )
            raw_pairs.append(pair)

    if not raw_pairs:
        raise ValueError("No valid non-overlapping primer pairs fit inside the target interval.")

    raw_pairs.sort(
        key=lambda p: (
            p.penalty,
            p.forward.start,
            p.reverse.start,
            p.forward.length,
            p.reverse.length,
            p.forward.sequence,
            p.reverse.sequence,
        )
    )
    ranked_pairs = [
        pair.model_copy(update={"rank": idx + 1})
        for idx, pair in enumerate(raw_pairs[: settings.max_candidates])
    ]
    return fwd_candidates, rev_candidates, ranked_pairs, warnings, "nuklain_thal"


def _resolve_sdm_locus(
    seq_len: int,
    topology: Topology,
    inp: InputModel,
) -> tuple[int, int, int, str, str]:
    """Resolve `(edit_start, edit_end, old_len, alt_seq, mut_kind)` for SDM."""
    if inp.mutation_pos is None:
        raise ValueError("`mutation_pos` is required when `mode='sdm'`.")
    pos = inp.mutation_pos
    if pos < 0 or pos > seq_len or (pos == seq_len and topology == "circular"):
        raise ValueError(f"`mutation_pos` ({pos}) out of bounds for sequence length {seq_len}.")

    alt = _normalize_dna(inp.alt_sequence)
    mut_kind = inp.sdm_mutation_type

    if mut_kind == "auto":
        if alt and inp.mutation_end is None and (inp.delete_len is None or inp.delete_len == 0):
            mut_kind = "insertion"
        elif not alt and (inp.mutation_end is not None or (inp.delete_len is not None and inp.delete_len > 0)):
            mut_kind = "deletion"
        elif alt or inp.mutation_end is not None or (inp.delete_len is not None and inp.delete_len > 0):
            mut_kind = "substitution"
        else:
            raise ValueError(
                "In `sdm` mode, supply `alt_sequence` (substitution/insertion) and/or `mutation_end`/`delete_len` (deletion)."
            )

    if mut_kind == "insertion":
        if not alt:
            raise ValueError("`alt_sequence` must be non-empty for SDM insertion.")
        return pos, pos, 0, alt, "insertion"

    if inp.mutation_end is not None:
        iv = CircularInterval(start=pos, end=inp.mutation_end, strand=1)
        old_len = iv.length(seq_len, topology)
        end = inp.mutation_end
    elif inp.delete_len is not None and inp.delete_len > 0:
        old_len = inp.delete_len
        if topology == "linear" and pos + old_len > seq_len:
            raise ValueError(f"Deletion of {old_len} bp at {pos} exceeds linear sequence length {seq_len}.")
        _, end = _interval_from_start_len(pos, old_len, seq_len)
    elif mut_kind == "substitution" and alt:
        old_len = len(alt)
        if topology == "linear" and pos + old_len > seq_len:
            raise ValueError(f"Substitution of {old_len} bp at {pos} exceeds linear sequence length {seq_len}.")
        _, end = _interval_from_start_len(pos, old_len, seq_len)
    else:
        raise ValueError("Provide `mutation_end` or positive `delete_len` for SDM deletion.")

    if old_len <= 0:
        raise ValueError("SDM deletion/substitution span must cover at least 1 bp.")
    if mut_kind == "deletion":
        alt = ""
    return pos, end, old_len, alt, mut_kind


def _extract_circular_or_linear(seq: str, topology: Topology, start: int, length: int) -> tuple[str, int, int]:
    seq_len = len(seq)
    if length == 0:
        norm = start % seq_len if topology == "circular" else start
        return "", norm, norm
    if topology == "linear":
        if start < 0 or start + length > seq_len:
            raise ValueError(f"Linear slice [{start}, {start + length}) out of bounds for length {seq_len}.")
        return seq[start : start + length], start, start + length
    s, e = _interval_from_start_len(start, length, seq_len)
    chunk = CircularInterval(start=s, end=e, strand=1).extract(seq, "circular")
    return chunk, s, e


def _design_sdm(
    *,
    seq: str,
    topology: Topology,
    inp: InputModel,
    settings: SettingsModel,
    eff: _EffectiveConditions,
) -> tuple[list[_ScoredCandidate], list[_ScoredCandidate], list[PrimerPairCandidate], list[str]]:
    seq_len = len(seq)
    edit_start, edit_end, old_len, alt, _mut_kind = _resolve_sdm_locus(seq_len, topology, inp)
    remaining_bp = seq_len - old_len
    amplicon_bp = remaining_bp + len(alt)
    warnings: list[str] = []

    if inp.sdm_style == "back_to_back":
        if topology != "circular":
            raise ValueError("`sdm_style='back_to_back'` requires a circular template.")
        if remaining_bp < settings.min_len:
            raise ValueError(
                f"Remaining template length ({remaining_bp} bp) is shorter than `min_len` ({settings.min_len} bp)."
            )

        max_bind = min(settings.max_len, remaining_bp)
        fwd_candidates: list[_ScoredCandidate] = []
        for length in range(settings.min_len, max_bind + 1):
            bind_seq, f_s, f_e = _extract_circular_or_linear(seq, "circular", edit_end % seq_len, length)
            fwd_candidates.append(
                _score_candidate(
                    primer_id=f"{inp.name_prefix}_sdmF_{length}",
                    name=f"{inp.name_prefix}_sdmF",
                    direction="forward",
                    strand=1,
                    tail_seq=alt,
                    binding_seq=bind_seq,
                    start=f_s,
                    end=f_e,
                    flank_offset=0,
                    eff=eff,
                    settings=settings,
                )
            )

        rev_candidates: list[_ScoredCandidate] = []
        for length in range(settings.min_len, max_bind + 1):
            r_start_raw = (edit_start - length) % seq_len
            r_s, r_e = _interval_from_start_len(r_start_raw, length, seq_len)
            bind_seq = CircularInterval(start=r_s, end=r_e, strand=-1).extract(
                seq, "circular", orient_by_strand=True
            )
            rev_candidates.append(
                _score_candidate(
                    primer_id=f"{inp.name_prefix}_sdmR_{length}",
                    name=f"{inp.name_prefix}_sdmR",
                    direction="reverse",
                    strand=-1,
                    tail_seq="",
                    binding_seq=bind_seq,
                    start=r_s,
                    end=r_e,
                    flank_offset=0,
                    eff=eff,
                    settings=settings,
                )
            )

        fwd_candidates.sort(key=lambda c: (c.primer.penalty, c.primer.start, c.primer.length, c.primer.sequence))
        rev_candidates.sort(key=lambda c: (c.primer.penalty, c.primer.start, c.primer.length, c.primer.sequence))

        pool_k = max(16, settings.max_candidates * 4)
        raw_pairs = [
            _build_pair_candidate(
                rank=0,
                fwd=fc.primer,
                rev=rc.primer,
                amplicon_bp=amplicon_bp,
                eff=eff,
                settings=settings,
            )
            for fc in fwd_candidates[:pool_k]
            for rc in rev_candidates[:pool_k]
        ]
        raw_pairs.sort(
            key=lambda p: (
                p.penalty,
                p.forward.start,
                p.reverse.start,
                p.forward.length,
                p.reverse.length,
                p.forward.sequence,
                p.reverse.sequence,
            )
        )
        ranked = [p.model_copy(update={"rank": i + 1}) for i, p in enumerate(raw_pairs[: settings.max_candidates])]
        return fwd_candidates, rev_candidates, ranked, warnings

    # `overlapping` (QuikChange-style) mutagenesis primers spanning [left_arm + alt + right_arm]
    arm_min = max(8, settings.min_len // 2)
    arm_max = max(arm_min, settings.max_len)
    if topology == "linear":
        max_left = min(arm_max, edit_start)
        max_right = min(arm_max, seq_len - edit_end)
    else:
        max_left = min(arm_max, remaining_bp // 2 + remaining_bp % 2)
        max_right = min(arm_max, remaining_bp)

    if max_left + max_right < settings.min_len:
        raise ValueError("Insufficient flanking sequence around SDM locus to satisfy `min_len`.")

    min_left = min(arm_min, max_left)
    min_right = min(arm_min, max_right)
    max_total_arms = max(settings.max_len + 8, settings.min_len + 10)

    fwd_candidates = []
    rev_candidates = []

    for left_len in range(min_left, max_left + 1):
        for right_len in range(min_right, max_right + 1):
            if left_len + right_len < settings.min_len or left_len + right_len > max_total_arms:
                continue
            if topology == "circular" and left_len + right_len > remaining_bp:
                continue

            left_start = (edit_start - left_len) % seq_len if topology == "circular" else edit_start - left_len
            left_seq, f_start, _ = _extract_circular_or_linear(seq, topology, left_start, left_len)
            right_start = edit_end % seq_len if topology == "circular" else edit_end
            right_seq, _, f_end = _extract_circular_or_linear(seq, topology, right_start, right_len)
            if left_len == 0:
                f_start = right_start
            if right_len == 0:
                f_end = edit_start

            bind_arms = f"{left_seq}{right_seq}"
            full_fwd = f"{left_seq}{alt}{right_seq}"
            # Evaluate Thermo on full mutant oligo while anchoring binding_tm to annealed flank arms.
            scored_f = _score_candidate(
                primer_id=f"{inp.name_prefix}_sdmF_{left_len}_{right_len}",
                name=f"{inp.name_prefix}_sdmF",
                direction="forward",
                strand=1,
                tail_seq="",
                binding_seq=bind_arms,
                start=f_start,
                end=f_end,
                flank_offset=abs(left_len - right_len),
                eff=eff,
                settings=settings,
            )
            # Recompute full_tm/QC/hairpin on actual mutant oligo sequence (`left + alt + right`)
            mut_prof_f = evaluate_primer_thermo(
                full_fwd,
                bind_arms,
                na_mm=eff.na_mm,
                mg_mm=eff.mg_mm,
                dntp_mm=eff.dntp_mm,
                primer_conc_nm=eff.primer_conc_nm,
                tm_method=eff.tm_method,
                salt_correction=eff.salt_correction,
            )
            f_warns = list(scored_f.primer.warnings)
            f_qc = True
            f_pen = abs(mut_prof_f.binding_tm - eff.target_tm)
            if mut_prof_f.hairpin_tm > settings.max_hairpin_tm:
                f_qc = False
                f_pen += 10.0 + 2.0 * (mut_prof_f.hairpin_tm - settings.max_hairpin_tm)
                f_warns = [w for w in f_warns if "hairpin" not in w] + [
                    f"{scored_f.primer.name}: hairpin Tm {mut_prof_f.hairpin_tm:.2f} C exceeds max_hairpin_tm ({settings.max_hairpin_tm:.2f} C)."
                ]
            if mut_prof_f.homodimer_dg < settings.min_dimer_dg:
                f_qc = False
                f_pen += 10.0 + 2.0 * (settings.min_dimer_dg - mut_prof_f.homodimer_dg)
            if settings.gc_clamp and not mut_prof_f.gc_clamp:
                f_qc = False
                f_pen += 2.5
            f_pen += 1e-4 * abs(left_len - right_len) + 1e-6 * len(full_fwd)

            fwd_designed = scored_f.primer.model_copy(
                update={
                    "sequence": full_fwd,
                    "tail_sequence": alt,
                    "tail_len": len(alt),
                    "length": len(full_fwd),
                    "gc_percent": mut_prof_f.gc_percent,
                    "gc_clamp": mut_prof_f.gc_clamp,
                    "full_tm": mut_prof_f.full_tm,
                    "hairpin_tm": mut_prof_f.hairpin_tm,
                    "hairpin_dg": mut_prof_f.hairpin_dg,
                    "homodimer_tm": mut_prof_f.homodimer_tm,
                    "homodimer_dg": mut_prof_f.homodimer_dg,
                    "end_stability_dg": mut_prof_f.end_stability_dg,
                    "penalty": round(f_pen, 6),
                    "qc_passed": f_qc,
                    "warnings": list(dict.fromkeys(f_warns)),
                }
            )
            fwd_candidates.append(_ScoredCandidate(primer=fwd_designed, flank_offset=abs(left_len - right_len)))

            full_rev = reverse_complement(full_fwd)
            bind_arms_rev = reverse_complement(bind_arms)
            mut_prof_r = evaluate_primer_thermo(
                full_rev,
                bind_arms_rev,
                na_mm=eff.na_mm,
                mg_mm=eff.mg_mm,
                dntp_mm=eff.dntp_mm,
                primer_conc_nm=eff.primer_conc_nm,
                tm_method=eff.tm_method,
                salt_correction=eff.salt_correction,
            )
            r_warns: list[str] = []
            r_qc = True
            r_pen = abs(mut_prof_r.binding_tm - eff.target_tm)
            if mut_prof_r.hairpin_tm > settings.max_hairpin_tm:
                r_qc = False
                r_pen += 10.0 + 2.0 * (mut_prof_r.hairpin_tm - settings.max_hairpin_tm)
                r_warns.append(
                    f"{inp.name_prefix}_sdmR: hairpin Tm {mut_prof_r.hairpin_tm:.2f} C exceeds max_hairpin_tm ({settings.max_hairpin_tm:.2f} C)."
                )
            if mut_prof_r.homodimer_dg < settings.min_dimer_dg:
                r_qc = False
                r_pen += 10.0 + 2.0 * (settings.min_dimer_dg - mut_prof_r.homodimer_dg)
                r_warns.append(
                    f"{inp.name_prefix}_sdmR: homodimer dG {mut_prof_r.homodimer_dg:.2f} kcal/mol is below min_dimer_dg ({settings.min_dimer_dg:.2f} kcal/mol)."
                )
            if settings.gc_clamp and not mut_prof_r.gc_clamp:
                r_qc = False
                r_pen += 2.5
                r_warns.append(f"{inp.name_prefix}_sdmR: lacks a 3' G/C clamp.")
            r_pen += 1e-4 * abs(left_len - right_len) + 1e-6 * len(full_rev)

            rev_designed = DesignedPrimer(
                id=f"{inp.name_prefix}_sdmR_{left_len}_{right_len}",
                name=f"{inp.name_prefix}_sdmR",
                direction="reverse",
                strand=-1,
                sequence=full_rev,
                binding_sequence=bind_arms_rev,
                tail_sequence=reverse_complement(alt) if alt else "",
                tail_len=len(alt),
                start=f_start,
                end=f_end,
                length=len(full_rev),
                binding_length=len(bind_arms_rev),
                gc_percent=mut_prof_r.gc_percent,
                gc_clamp=mut_prof_r.gc_clamp,
                tm=mut_prof_r.binding_tm,
                binding_tm=mut_prof_r.binding_tm,
                full_tm=mut_prof_r.full_tm,
                hairpin_tm=mut_prof_r.hairpin_tm,
                hairpin_dg=mut_prof_r.hairpin_dg,
                homodimer_tm=mut_prof_r.homodimer_tm,
                homodimer_dg=mut_prof_r.homodimer_dg,
                end_stability_dg=mut_prof_r.end_stability_dg,
                penalty=round(r_pen, 6),
                qc_passed=r_qc,
                warnings=r_warns,
            )
            rev_candidates.append(_ScoredCandidate(primer=rev_designed, flank_offset=abs(left_len - right_len)))

    if not fwd_candidates or not rev_candidates:
        raise ValueError("Unable to construct overlapping SDM primer arms within configured lengths.")

    fwd_candidates.sort(key=lambda c: (c.primer.penalty, c.primer.start, c.primer.length, c.primer.sequence))
    rev_candidates.sort(key=lambda c: (c.primer.penalty, c.primer.start, c.primer.length, c.primer.sequence))

    # Pair matching or independently optimal overlapping arms around the locus
    pool_k = max(12, settings.max_candidates * 3)
    raw_pairs = [
        _build_pair_candidate(
            rank=0,
            fwd=fc.primer,
            rev=rc.primer,
            amplicon_bp=amplicon_bp,
            eff=eff,
            settings=settings,
            allow_overlap_heterodimer=True,
        )
        for fc in fwd_candidates[:pool_k]
        for rc in rev_candidates[:pool_k]
    ]
    raw_pairs.sort(
        key=lambda p: (
            p.penalty,
            p.forward.start,
            p.reverse.start,
            p.forward.length,
            p.reverse.length,
            p.forward.sequence,
            p.reverse.sequence,
        )
    )
    ranked = [p.model_copy(update={"rank": i + 1}) for i, p in enumerate(raw_pairs[: settings.max_candidates])]
    return fwd_candidates, rev_candidates, ranked, warnings


def _check_primer_pool(
    inp: InputModel,
    settings: SettingsModel,
    eff: _EffectiveConditions,
    ctx: ActionContext,
) -> OutputModel:
    """Evaluate N x N pairwise heterodimers/homodimers across 2-32 multiplexed primers."""
    if not (2 <= len(inp.pool_primers) <= 32):
        raise ValueError("`pool_primers` must contain between 2 and 32 primers for `mode='check_pool'`.")

    pool_candidates: list[DesignedPrimer] = []
    for idx, item in enumerate(inp.pool_primers):
        if isinstance(item, Primer):
            pid = item.id
            pname = item.name
            seq_str = _normalize_dna(item.sequence)
            tail_len = min(len(seq_str), max(0, int(item.tail_len)))
            tail_seq = seq_str[:tail_len]
            bind_seq = seq_str[tail_len:] if tail_len < len(seq_str) else seq_str
            strand: Strand = item.strand
            p_start = item.start
            p_end = item.end
        else:
            pid = f"{inp.name_prefix}_{idx + 1}"
            pname = pid
            seq_str = _normalize_dna(item)
            tail_seq = ""
            bind_seq = seq_str
            strand = 1
            p_start = 0
            p_end = len(seq_str)

        if len(bind_seq) < 2:
            raise ValueError(f"Pool primer `{pname}` sequence must be at least 2 nt.")
        scored = _score_candidate(
            primer_id=pid,
            name=pname,
            direction="forward" if strand == 1 else "reverse",
            strand=strand,
            tail_seq=tail_seq,
            binding_seq=bind_seq,
            start=p_start,
            end=p_end,
            flank_offset=0,
            eff=eff,
            settings=settings,
        )
        pool_candidates.append(scored.primer)

    n = len(pool_candidates)
    pair_cache: dict[tuple[int, int], tuple[float, float]] = {}
    pool_warnings: list[str] = []

    for i in range(n):
        pi = pool_candidates[i]
        pool_warnings.extend(pi.warnings)
        for j in range(i, n):
            pj = pool_candidates[j]
            if i == j:
                res_tm, res_dg = pi.homodimer_tm, pi.homodimer_dg
            else:
                het = calc_heterodimer(
                    pi.sequence,
                    pj.sequence,
                    na_mm=eff.na_mm,
                    mg_mm=eff.mg_mm,
                    dntp_mm=eff.dntp_mm,
                    primer_conc_nm=eff.primer_conc_nm,
                )
                res_tm, res_dg = het.tm, het.dg_kcal
            pair_cache[(i, j)] = (res_tm, res_dg)
            pair_cache[(j, i)] = (res_tm, res_dg)
            if res_dg < settings.min_dimer_dg:
                kind = "homodimer" if i == j else "heterodimer"
                pool_warnings.append(
                    f"Pool {kind} risk `{pi.name}` x `{pj.name}`: dG={res_dg:.2f} kcal/mol < {settings.min_dimer_dg:.2f} kcal/mol."
                )

    tms = [p.binding_tm for p in pool_candidates]
    if tms and (max(tms) - min(tms)) > 5.0:
        pool_warnings.append(
            f"Pool binding Tm spread is {max(tms) - min(tms):.2f} C ({min(tms):.1f}-{max(tms):.1f} C > 5.0 C)."
        )

    pool_matrix: list[dict[str, Any]] = []
    for i in range(n):
        pi = pool_candidates[i]
        for j in range(n):
            pj = pool_candidates[j]
            tm_val, dg_val = pair_cache[(i, j)]
            ok = dg_val >= settings.min_dimer_dg
            pool_matrix.append(
                {
                    "primer_a": pi.name,
                    "primer_b": pj.name,
                    "kind": "homodimer" if i == j else "heterodimer",
                    "tm": round(tm_val, 2),
                    "dg_kcal": round(dg_val, 2),
                    "compatible": ok,
                }
            )

    order_delim = "," if inp.order_sheet_path and inp.order_sheet_path.suffix.lower() == ".csv" else "\t"
    order_rows, order_tsv = build_oligo_order_sheet(
        [{"name": p.name, "sequence": p.sequence, "notes": "multiplex_pool"} for p in pool_candidates],
        vendor=settings.order_vendor,
        purification_threshold_nt=settings.purification_threshold_nt,
        phosphorylated=settings.phosphorylate_primers,
        delimiter=order_delim,
    )
    saved_order: Path | None = None
    if inp.order_sheet_path is not None:
        out_p = resolve_tool_output_path(inp.order_sheet_path, ctx)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(order_tsv, encoding="utf-8")
        saved_order = out_p
    elif inp.output_path is not None and inp.output_path.suffix.lower() in (".tsv", ".csv", ".txt"):
        out_p = resolve_tool_output_path(inp.output_path, ctx)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(order_tsv, encoding="utf-8")
        saved_order = out_p

    dedup_warnings = list(dict.fromkeys(pool_warnings))
    return OutputModel(
        record_id=f"{inp.name_prefix}_pool",
        mode="check_pool",
        polymerase=eff.polymerase,
        engine_used=settings.engine,
        reaction_conditions={
            "polymerase": eff.polymerase,
            "target_tm": eff.target_tm,
            "tm_method": eff.tm_method,
            "salt_correction": eff.salt_correction,
            "na_mm": eff.na_mm,
            "mg_mm": eff.mg_mm,
            "dntp_mm": eff.dntp_mm,
            "primer_conc_nm": eff.primer_conc_nm,
            "pool_size": n,
        },
        candidates=pool_candidates,
        pool_matrix=pool_matrix,
        pool_warnings=dedup_warnings,
        oligo_order_rows=order_rows,
        oligo_order_tsv=order_tsv,
        order_sheet_path=saved_order,
        warnings=dedup_warnings,
    )


@dataclass(frozen=True)
class _SequencingPick:
    primer: DesignedPrimer
    three_p_u: int


def _apply_sequencing_qc(
    primer: DesignedPrimer,
    *,
    eff: _EffectiveConditions,
) -> DesignedPrimer:
    """Enforce sequencing Tm (55-65 C) and GC% preferences on a scored candidate."""
    tm_low = 55.0 if 55.0 <= eff.target_tm <= 65.0 else eff.target_tm - 5.0
    tm_high = 65.0 if 55.0 <= eff.target_tm <= 65.0 else eff.target_tm + 5.0

    extra_pen = 0.0
    qc_passed = primer.qc_passed
    warnings = list(primer.warnings)

    if primer.binding_tm < tm_low:
        qc_passed = False
        extra_pen += 15.0 + 2.0 * (tm_low - primer.binding_tm)
        warnings.append(
            f"{primer.name}: Tm {primer.binding_tm:.2f} C is below sequencing window ({tm_low:.1f}-{tm_high:.1f} C)."
        )
    elif primer.binding_tm > tm_high:
        qc_passed = False
        extra_pen += 15.0 + 2.0 * (primer.binding_tm - tm_high)
        warnings.append(
            f"{primer.name}: Tm {primer.binding_tm:.2f} C exceeds sequencing window ({tm_low:.1f}-{tm_high:.1f} C)."
        )

    if primer.gc_percent < 35.0:
        extra_pen += 0.5 * (35.0 - primer.gc_percent)
    elif primer.gc_percent > 65.0:
        extra_pen += 0.5 * (primer.gc_percent - 65.0)
    if primer.gc_percent < 30.0 or primer.gc_percent > 70.0:
        warnings.append(
            f"{primer.name}: GC content {primer.gc_percent:.1f}% is outside recommended 30-70% sequencing range."
        )

    return primer.model_copy(
        update={
            "penalty": round(primer.penalty + extra_pen, 6),
            "qc_passed": qc_passed,
            "warnings": list(dict.fromkeys(warnings)),
        }
    )


def _pick_sequencing_primer(
    *,
    seq: str,
    topology: Topology,
    t_start: int,
    strand: Strand,
    three_p_min: int,
    three_p_max: int,
    ideal_three_p: int,
    u_bound_min: int | None,
    u_bound_max: int | None,
    primer_id: str,
    name: str,
    eff: _EffectiveConditions,
    settings: SettingsModel,
    anchor_index: _AnchorIndex,
) -> _SequencingPick | None:
    """Select the highest-QC sequencing primer within an unwrapped `[three_p_min, three_p_max]` window."""
    seq_len = len(seq)
    min_len = settings.min_len
    max_len = min(settings.max_len, seq_len)
    if max_len < min_len or three_p_max < three_p_min:
        return None

    direction: Literal["forward", "reverse"] = "forward" if strand == 1 else "reverse"
    raw_slots: list[tuple[float, int, int, int, int, str]] = []

    for three_p in range(three_p_min, three_p_max + 1):
        for length in range(min_len, max_len + 1):
            if strand == 1:
                u_start = three_p - length
                u_end = three_p
            else:
                u_start = three_p
                u_end = three_p + length

            if u_bound_min is not None and u_start < u_bound_min:
                continue
            if u_bound_max is not None and u_end > u_bound_max:
                continue

            if topology == "linear":
                abs_start = t_start + u_start
                abs_end = t_start + u_end
                if abs_start < 0 or abs_end > seq_len:
                    continue
                p_start, p_end = abs_start, abs_end
            else:
                p_start, p_end = _interval_from_start_len((t_start + u_start) % seq_len, length, seq_len)

            bind_seq = CircularInterval(start=p_start, end=p_end, strand=strand).extract(
                seq, topology, orient_by_strand=True
            )
            approx_tm = calc_tm(
                bind_seq,
                na_mm=eff.na_mm,
                mg_mm=eff.mg_mm,
                dntp_mm=eff.dntp_mm,
                primer_conc_nm=eff.primer_conc_nm,
                tm_method=eff.tm_method,
                salt_correction=eff.salt_correction,
            )
            clamp_pen = 0.0 if (not settings.gc_clamp or bind_seq[-1] in ("G", "C")) else 2.5
            rough_pen = abs(approx_tm - eff.target_tm) + clamp_pen + 1e-4 * abs(three_p - ideal_three_p)
            raw_slots.append((rough_pen, three_p, p_start, p_end, length, bind_seq))

    if not raw_slots:
        return None

    if len(raw_slots) > 400:
        raw_slots.sort(key=lambda item: (item[0], item[2], item[4], item[5]))
        eval_slots = raw_slots[:120]
    else:
        eval_slots = raw_slots

    best_pick: _SequencingPick | None = None
    best_key: tuple[int, float, int, int, int, str] | None = None

    for _, three_p, p_start, p_end, _, bind_seq in eval_slots:
        scored = _score_candidate(
            primer_id=primer_id,
            name=name,
            direction=direction,
            strand=strand,
            tail_seq="",
            binding_seq=bind_seq,
            start=p_start,
            end=p_end,
            flank_offset=abs(three_p - ideal_three_p),
            eff=eff,
            settings=settings,
            anchor_index=anchor_index,
        )
        seq_primer = _apply_sequencing_qc(scored.primer, eff=eff)
        rank_key = (
            0 if seq_primer.qc_passed else 1,
            seq_primer.penalty,
            abs(three_p - ideal_three_p),
            seq_primer.start,
            seq_primer.length,
            seq_primer.sequence,
        )
        if best_key is None or rank_key < best_key:
            best_key = rank_key
            best_pick = _SequencingPick(primer=seq_primer, three_p_u=three_p)

    return best_pick


def _compute_sequencing_coverage(
    *,
    read_intervals_u: list[tuple[int, int]],
    t_start: int,
    target_len: int,
    seq_len: int,
    topology: Topology,
) -> tuple[float, list[tuple[int, int]]]:
    """Compute target coverage percentage and 0-based `[start, end)` uncovered intervals."""
    clipped: list[tuple[int, int]] = []
    for a, b in read_intervals_u:
        if b <= a:
            continue
        if topology == "linear":
            cs = max(0, a)
            ce = min(target_len, b)
            if cs < ce:
                clipped.append((cs, ce))
        else:
            span = b - a
            if span >= seq_len:
                clipped.append((0, target_len))
                continue
            s_mod = a % seq_len
            e_mod = s_mod + span
            pieces = [(s_mod, e_mod)] if e_mod <= seq_len else [(s_mod, seq_len), (0, e_mod - seq_len)]
            for ps, pe in pieces:
                cs = max(0, ps)
                ce = min(target_len, pe)
                if cs < ce:
                    clipped.append((cs, ce))

    if not clipped:
        full_iv = (t_start, (t_start + target_len) % seq_len) if topology == "circular" else (t_start, t_start + target_len)
        if topology == "circular" and full_iv[1] == 0 and (full_iv[0] > 0 or target_len == seq_len):
            full_iv = (full_iv[0], seq_len)
        return 0.0, [full_iv]

    clipped.sort()
    merged: list[tuple[int, int]] = [clipped[0]]
    for cs, ce in clipped[1:]:
        ls, le = merged[-1]
        if cs <= le:
            merged[-1] = (ls, max(le, ce))
        else:
            merged.append((cs, ce))

    covered_bp = sum(e - s for s, e in merged)
    coverage_pct = round(100.0 * covered_bp / float(target_len), 2)

    gaps_u: list[tuple[int, int]] = []
    cursor = 0
    for ms, me in merged:
        if ms > cursor:
            gaps_u.append((cursor, ms))
        cursor = max(cursor, me)
    if cursor < target_len:
        gaps_u.append((cursor, target_len))

    uncovered: list[tuple[int, int]] = []
    for gs, ge in gaps_u:
        if topology == "linear":
            uncovered.append((t_start + gs, t_start + ge))
        else:
            u_s, u_e = _interval_from_start_len((t_start + gs) % seq_len, ge - gs, seq_len)
            uncovered.append((u_s, u_e))

    return coverage_pct, uncovered


def _design_sequencing_walk(
    *,
    seq: str,
    topology: Topology,
    inp: InputModel,
    settings: SettingsModel,
    eff: _EffectiveConditions,
    ctx: ActionContext,
    base_record: SequenceRecord | None = None,
) -> tuple[list[DesignedPrimer], float, list[tuple[int, int]], list[str]]:
    """Design tiled Sanger sequencing walk and flanking junction primers."""
    seq_len = len(seq)
    if (inp.target_start is None) != (inp.target_end is None):
        raise ValueError("Provide both `target_start` and `target_end`, or omit both to sequence the whole construct.")

    t_start = 0 if inp.target_start is None else inp.target_start
    t_end = seq_len if inp.target_end is None else inp.target_end
    target_iv = CircularInterval(start=t_start, end=t_end, strand=1)
    target_len = target_iv.length(seq_len, topology)
    if target_len <= 0:
        raise ValueError("Target interval `[target_start, target_end)` must be non-empty.")
    if seq_len < settings.min_len:
        raise ValueError(f"Template length ({seq_len} bp) is shorter than `min_len` ({settings.min_len} bp).")

    read_len = inp.read_length_bp
    overlap = inp.walk_overlap_bp
    if overlap >= read_len:
        raise ValueError(f"walk_overlap_bp ({overlap}) must be < read_length_bp ({read_len}).")
    step = read_len - overlap
    margin = min(100, max(20, step // 4))

    full_construct = target_len == seq_len
    avail_up = t_start if topology == "linear" else (seq_len if full_construct else seq_len - target_len)
    avail_down = (seq_len - t_end) if topology == "linear" else (seq_len if full_construct else seq_len - target_len)

    warnings: list[str] = []
    anchor_index = _build_anchor_index(
        seq=seq,
        topology=topology,
        inp=inp,
        anchor_bp=settings.off_target_anchor_bp,
        ctx=ctx,
        base_record=base_record,
        notes=warnings,
    )

    fwd_picks: list[_SequencingPick] = []
    rev_picks: list[_SequencingPick] = []

    # 1. Forward (+1) walk
    if full_construct and topology == "circular":
        f0_min = -min(50, seq_len // 4)
        f0_max = min(30, seq_len // 4)
        f0_ideal = 0
        f_bmin: int | None = None
        f_bmax: int | None = None
    elif inp.include_flanking_junctions and avail_up >= 50 + settings.min_len:
        f0_min = max(-150, -avail_up + settings.min_len)
        f0_max = -50
        f0_ideal = max(f0_min, min(f0_max, -100))
        f_bmin = -avail_up
        f_bmax = -50
    elif inp.include_flanking_junctions and avail_up > 0:
        f0_min = max(-avail_up + settings.min_len, -50)
        f0_max = min(target_len, settings.max_len + 30)
        f0_ideal = 0 if avail_up >= settings.min_len else max(f0_min, settings.min_len - avail_up)
        f_bmin = -avail_up
        f_bmax = target_len
        if avail_up < 50 + settings.min_len:
            warnings.append(
                f"Upstream flank ({avail_up} bp) is shorter than 50+min_len bp; placed initial forward primer near junction."
            )
    else:
        f0_min = settings.min_len
        f0_max = min(target_len, settings.max_len + 60)
        f0_ideal = min(f0_max, settings.min_len + 4)
        f_bmin = 0
        f_bmax = target_len

    f0 = _pick_sequencing_primer(
        seq=seq,
        topology=topology,
        t_start=t_start,
        strand=1,
        three_p_min=f0_min,
        three_p_max=f0_max,
        ideal_three_p=f0_ideal,
        u_bound_min=f_bmin,
        u_bound_max=f_bmax,
        primer_id=f"{inp.name_prefix}_seqF1",
        name=f"{inp.name_prefix}_seqF1",
        eff=eff,
        settings=settings,
        anchor_index=anchor_index,
    )
    if f0 is not None:
        fwd_picks.append(f0)
        cov_end = f0.three_p_u + read_len
        fwd_goal = (seq_len + f0.three_p_u) if (full_construct and topology == "circular") else target_len
        max_steps = (target_len // max(1, step)) + 8

        while cov_end < fwd_goal and len(fwd_picks) < max_steps:
            prev_3p = fwd_picks[-1].three_p_u
            ideal_3p = cov_end - overlap
            win_low = max(prev_3p + 1, ideal_3p - margin)
            win_high = min(cov_end - overlap, fwd_goal - 1)
            if topology == "linear":
                win_low = max(win_low, settings.min_len - t_start)
                win_high = min(win_high, seq_len - t_start)
            if win_high < win_low:
                break
            idx = len(fwd_picks) + 1
            next_f = _pick_sequencing_primer(
                seq=seq,
                topology=topology,
                t_start=t_start,
                strand=1,
                three_p_min=win_low,
                three_p_max=win_high,
                ideal_three_p=min(win_high, max(win_low, ideal_3p)),
                u_bound_min=-avail_up if topology == "linear" else None,
                u_bound_max=(target_len + avail_down) if topology == "linear" else None,
                primer_id=f"{inp.name_prefix}_seqF{idx}",
                name=f"{inp.name_prefix}_seqF{idx}",
                eff=eff,
                settings=settings,
                anchor_index=anchor_index,
            )
            if next_f is None or next_f.three_p_u <= prev_3p:
                break
            fwd_picks.append(next_f)
            cov_end = next_f.three_p_u + read_len

    # 2. Reverse (-1) walk when bidirectional=True
    if inp.bidirectional:
        if full_construct and topology == "circular":
            r0_min = max(target_len - 30, 0)
            r0_max = target_len + min(50, seq_len // 4)
            r0_ideal = target_len
            r_bmin: int | None = None
            r_bmax: int | None = None
        elif inp.include_flanking_junctions and avail_down >= 50 + settings.min_len:
            r0_min = target_len + 50
            r0_max = min(target_len + 150, target_len + avail_down - settings.min_len)
            r0_ideal = max(r0_min, min(r0_max, target_len + 100))
            r_bmin = target_len + 50
            r_bmax = target_len + avail_down
        elif inp.include_flanking_junctions and avail_down > 0:
            r0_min = max(0, target_len - settings.max_len - 30)
            r0_max = min(target_len + avail_down - settings.min_len, target_len + 50)
            r0_ideal = target_len if avail_down >= settings.min_len else min(r0_max, target_len + avail_down - settings.min_len)
            r_bmin = 0
            r_bmax = target_len + avail_down
            if avail_down < 50 + settings.min_len:
                warnings.append(
                    f"Downstream flank ({avail_down} bp) is shorter than 50+min_len bp; placed initial reverse primer near junction."
                )
        else:
            r0_min = max(0, target_len - settings.max_len - 60)
            r0_max = target_len - settings.min_len
            r0_ideal = max(r0_min, target_len - settings.min_len - 4)
            r_bmin = 0
            r_bmax = target_len

        r0 = _pick_sequencing_primer(
            seq=seq,
            topology=topology,
            t_start=t_start,
            strand=-1,
            three_p_min=r0_min,
            three_p_max=r0_max,
            ideal_three_p=r0_ideal,
            u_bound_min=r_bmin,
            u_bound_max=r_bmax,
            primer_id=f"{inp.name_prefix}_seqR1",
            name=f"{inp.name_prefix}_seqR1",
            eff=eff,
            settings=settings,
            anchor_index=anchor_index,
        )
        if r0 is not None:
            rev_picks.append(r0)
            cov_start = r0.three_p_u - read_len
            rev_goal = (r0.three_p_u - seq_len) if (full_construct and topology == "circular") else 0
            max_steps = (target_len // max(1, step)) + 8

            while cov_start > rev_goal and len(rev_picks) < max_steps:
                prev_3p = rev_picks[-1].three_p_u
                ideal_3p = cov_start + overlap
                win_low = max(rev_goal + 1, cov_start + overlap)
                win_high = min(prev_3p - 1, ideal_3p + margin)
                if topology == "linear":
                    win_low = max(win_low, -t_start)
                    win_high = min(win_high, seq_len - t_start - settings.min_len)
                if win_high < win_low:
                    break
                idx = len(rev_picks) + 1
                next_r = _pick_sequencing_primer(
                    seq=seq,
                    topology=topology,
                    t_start=t_start,
                    strand=-1,
                    three_p_min=win_low,
                    three_p_max=win_high,
                    ideal_three_p=min(win_high, max(win_low, ideal_3p)),
                    u_bound_min=-avail_up if topology == "linear" else None,
                    u_bound_max=(target_len + avail_down) if topology == "linear" else None,
                    primer_id=f"{inp.name_prefix}_seqR{idx}",
                    name=f"{inp.name_prefix}_seqR{idx}",
                    eff=eff,
                    settings=settings,
                    anchor_index=anchor_index,
                )
                if next_r is None or next_r.three_p_u >= prev_3p:
                    break
                rev_picks.append(next_r)
                cov_start = next_r.three_p_u - read_len

    all_picks = [*fwd_picks, *rev_picks]
    if not all_picks:
        raise ValueError("Unable to place any valid sequencing primers across the target interval.")

    read_intervals_u = [
        *((p.three_p_u, p.three_p_u + read_len) for p in fwd_picks),
        *((p.three_p_u - read_len, p.three_p_u) for p in rev_picks),
    ]
    coverage_pct, uncovered = _compute_sequencing_coverage(
        read_intervals_u=read_intervals_u,
        t_start=t_start,
        target_len=target_len,
        seq_len=seq_len,
        topology=topology,
    )
    if uncovered:
        warnings.append(
            f"Sequencing coverage is {coverage_pct:.2f}% with {len(uncovered)} uncovered interval(s)."
        )

    sequencing_primers = [p.primer for p in all_picks]
    for p in sequencing_primers:
        warnings.extend(p.warnings)

    return sequencing_primers, coverage_pct, uncovered, list(dict.fromkeys(warnings))


def execute(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> OutputModel:
    """Design deterministic primer pairs, overhang primers, SDM primers, or check primer pools."""
    eff = _resolve_effective_conditions(settings, ctx.workspace_root)
    if inp.mode == "check_pool":
        return _check_primer_pool(inp, settings, eff, ctx)

    base_record: SequenceRecord | None = None
    if inp.record is not None:
        base_record = inp.record
        seq = base_record.sequence_str().upper().replace("U", "T")
        topology: Topology = inp.topology or base_record.topology
    elif inp.input_path is not None:
        base_record = load_sequence(resolve_tool_input_path(inp.input_path, ctx))
        seq = base_record.sequence_str().upper().replace("U", "T")
        topology = inp.topology or base_record.topology
    elif inp.sequence is not None:
        seq = _normalize_dna(inp.sequence)
        topology = inp.topology or "linear"
    else:
        raise ValueError("Provide `record`, `input_path`, or `sequence` to `primer_design`.")

    if not seq:
        raise ValueError("Template sequence must be non-empty.")

    eff_inp = inp
    if inp.mode in ("pair", "overhang", "sequencing"):
        if inp.target_feature and inp.target_start is None and inp.target_end is None:
            if base_record is None:
                raise InvalidToolArgumentError(
                    "`target_feature` requires an annotated construct `record` or `input_path`."
                )
            q_low = inp.target_feature.strip().lower()
            matched_feat = None
            for feat in base_record.current.features:
                cand_names = [
                    feat.id,
                    feat.label,
                    str(feat.qualifiers.get("gene") or ""),
                    str(feat.qualifiers.get("product") or ""),
                ]
                if any(cn.strip().lower() == q_low for cn in cand_names if cn):
                    matched_feat = feat
                    break
            if matched_feat is None:
                for feat in base_record.current.features:
                    hay = f"{feat.id} {feat.label} {feat.qualifiers.get('gene', '')}".lower()
                    if q_low in hay:
                        matched_feat = feat
                        break
            if matched_feat is None:
                raise InvalidToolArgumentError(
                    f"Unknown `target_feature='{inp.target_feature}'` on construct `{base_record.id}`."
                )
            eff_inp = inp.model_copy(update={"target_start": matched_feat.start, "target_end": matched_feat.end})

        if (
            inp.mode in ("pair", "overhang")
            and topology == "circular"
            and len(seq) > 1200
            and eff_inp.target_start is None
            and eff_inp.target_end is None
            and not eff_inp.whole_plasmid
        ):
            rec_label = base_record.id if base_record is not None else "template"
            raise InvalidToolArgumentError(
                f"Circular construct `{rec_label}` is {len(seq)} bp (>1,200 bp). "
                "Specify `target_start` & `target_end` or `target_feature` for PCR amplicon bounds, "
                "or pass `whole_plasmid=True` to explicitly amplify the entire plasmid backbone."
            )

    engine_used = "nuklain_thal"
    sequencing_primers: list[DesignedPrimer] = []
    sequencing_coverage_pct = 0.0
    uncovered_intervals: list[tuple[int, int]] = []
    pairs: list[PrimerPairCandidate] = []

    if eff_inp.mode == "sequencing":
        sequencing_primers, sequencing_coverage_pct, uncovered_intervals, warnings = _design_sequencing_walk(
            seq=seq,
            topology=topology,
            inp=eff_inp,
            settings=settings,
            eff=eff,
            ctx=ctx,
            base_record=base_record,
        )
        combined_candidates = list(sequencing_primers)
        best_pair = None
        attached_primers = [p.to_primer_model() for p in sequencing_primers]
        all_warnings = list(warnings)
        order_source_primers = sequencing_primers
    else:
        if eff_inp.mode in ("pair", "overhang"):
            fwd_all, rev_all, pairs, warnings, engine_used = _design_pair_or_overhang(
                seq=seq,
                topology=topology,
                inp=eff_inp,
                settings=settings,
                eff=eff,
                ctx=ctx,
                base_record=base_record,
            )
        else:
            fwd_all, rev_all, pairs, warnings = _design_sdm(
                seq=seq,
                topology=topology,
                inp=eff_inp,
                settings=settings,
                eff=eff,
            )

        top_fwd = [c.primer for c in fwd_all[: settings.max_candidates]]
        top_rev = [c.primer for c in rev_all[: settings.max_candidates]]
        combined_candidates = sorted(
            [*top_fwd, *top_rev],
            key=lambda c: (c.penalty, c.start, c.length, c.sequence),
        )

        best_pair = pairs[0] if pairs else None
        attached_primers = (
            [best_pair.forward.to_primer_model(), best_pair.reverse.to_primer_model()]
            if best_pair is not None
            else []
        )
        all_warnings = list(warnings)
        if best_pair is not None:
            all_warnings.extend(best_pair.warnings)
        order_source_primers = [best_pair.forward, best_pair.reverse] if best_pair is not None else []

    order_items = [
        {
            "name": p.name,
            "sequence": p.sequence,
            "notes": f"{inp.mode} bind={p.binding_length}nt tail={p.tail_len}nt Tm={p.binding_tm:.1f}C",
        }
        for p in order_source_primers
    ]
    order_delim = "," if inp.order_sheet_path and inp.order_sheet_path.suffix.lower() == ".csv" else "\t"
    order_rows, order_tsv = (
        build_oligo_order_sheet(
            order_items,
            vendor=settings.order_vendor,
            purification_threshold_nt=settings.purification_threshold_nt,
            phosphorylated=settings.phosphorylate_primers,
            delimiter=order_delim,
        )
        if order_items
        else ([], "")
    )
    saved_order: Path | None = None
    if inp.order_sheet_path is not None and order_tsv:
        out_p = resolve_tool_output_path(inp.order_sheet_path, ctx)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(order_tsv, encoding="utf-8")
        saved_order = out_p

    updated_record: SequenceRecord | None = None
    if base_record is not None:
        existing = [
            p
            for p in base_record.current.primers
            if p.id not in {ap.id for ap in attached_primers}
        ]
        merged_primers = sorted(
            [*existing, *attached_primers],
            key=lambda p: (p.start, p.end, p.strand, p.name, p.id),
        )
        updated_record = base_record.model_copy(
            update={
                "current": base_record.current.model_copy(update={"primers": merged_primers}),
            }
        )
    elif inp.output_path is not None:
        updated_record = SequenceRecord.from_sequence(
            seq,
            id=f"{inp.name_prefix}_template",
            topology=topology,
            primers=attached_primers,
        )

    saved_path: Path | None = None
    if inp.output_path is not None:
        resolved_out = resolve_tool_output_path(inp.output_path, ctx)
        if resolved_out.suffix.lower() in (".tsv", ".csv", ".txt"):
            resolved_out.parent.mkdir(parents=True, exist_ok=True)
            resolved_out.write_text(order_tsv, encoding="utf-8")
            saved_order = saved_order or resolved_out
            saved_path = resolved_out
        elif updated_record is not None:
            saved_path = save_sequence(updated_record, resolved_out)

    amplicon_record: SequenceRecord | None = None
    if inp.simulate_pcr and best_pair is not None and inp.mode in ("pair", "overhang"):
        from nuklain.tools.pcr.schema import InputModel as PcrInputModel
        from nuklain.tools.pcr.schema import SettingsModel as PcrSettingsModel
        from nuklain.tools.pcr.tool import execute as execute_pcr

        pcr_tmpl = (
            updated_record
            or base_record
            or SequenceRecord.from_sequence(seq, id=f"{inp.name_prefix}_template", topology=topology)
        )
        pcr_out = execute_pcr(
            PcrInputModel(
                record=pcr_tmpl,
                fwd_primer=best_pair.forward.sequence,
                rev_primer=best_pair.reverse.sequence,
                product_id=f"{inp.name_prefix}_amplicon",
                product_name=f"{inp.name_prefix} amplicon",
                actor=inp.actor,
            ),
            PcrSettingsModel(polymerase=eff.polymerase),
            ctx,
        )
        amplicon_record = pcr_out.record
        all_warnings.extend(pcr_out.warnings)

    record_id = base_record.id if base_record is not None else f"{inp.name_prefix}_template"
    reaction_conditions = {
        "polymerase": eff.polymerase,
        "target_tm": eff.target_tm,
        "tm_method": eff.tm_method,
        "salt_correction": eff.salt_correction,
        "na_mm": eff.na_mm,
        "mg_mm": eff.mg_mm,
        "dntp_mm": eff.dntp_mm,
        "primer_conc_nm": eff.primer_conc_nm,
        "extension_sec_per_kb": eff.preset.extension_sec_per_kb,
        "adds_3prime_a": eff.preset.adds_3prime_a,
    }

    return OutputModel(
        record_id=record_id,
        mode=inp.mode,
        polymerase=eff.polymerase,
        engine_used=engine_used,
        reaction_conditions=reaction_conditions,
        pairs=pairs,
        candidates=combined_candidates,
        best_pair=best_pair,
        primers=attached_primers,
        oligo_order_rows=order_rows,
        oligo_order_tsv=order_tsv,
        sequencing_primers=sequencing_primers,
        sequencing_coverage_pct=sequencing_coverage_pct,
        uncovered_intervals=uncovered_intervals,
        order_sheet_path=saved_order,
        record=updated_record,
        amplicon_record=amplicon_record,
        output_path=saved_path,
        warnings=list(dict.fromkeys(all_warnings)),
    )


SPEC: ActionSpec[InputModel, SettingsModel, OutputModel] = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
