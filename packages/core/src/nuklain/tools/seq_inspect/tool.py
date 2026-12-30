"""Pure deterministic bounded sequence inspector and ActionSpec export for `seq_inspect`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import re
from collections import Counter
from pathlib import Path
from typing import Any

from nuklain.history.dag import checkout_state, diff_states
from nuklain.history.protocol import export_cloning_protocol
from nuklain.io.dispatch import load_sequence
from nuklain.model import (
    CircularInterval,
    Feature,
    SequenceRecord,
    Strand,
    Topology,
    reverse_complement,
)
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.tools._common import load_tool_manifest, resolve_tool_input_path
from nuklain.tools.digest.enzymes import (
    load_enzyme_catalog,
    resolve_enzymes,
    scan_methylation_positions,
    scan_restriction_cuts,
)
from nuklain.tools.digest.schema import EnzymeDefinition
from nuklain.tools.seq_inspect.schema import InputModel, OutputModel, SettingsModel
from nuklain.tools.translate.codon_tables import GeneticCodeTable, get_genetic_code

_MANIFEST = load_tool_manifest(__file__)


def _load_target_record(inp: InputModel, ctx: ActionContext) -> SequenceRecord:
    if inp.record is not None:
        rec = inp.record
    elif inp.input_path is not None:
        rec = load_sequence(resolve_tool_input_path(inp.input_path, ctx))
    elif inp.sequence is not None:
        cleaned = "".join(inp.sequence.split()).upper()
        if not cleaned:
            raise ValueError("Input `sequence` for `seq_inspect` must be non-empty.")
        rec = SequenceRecord.from_sequence(
            cleaned,
            id="inspected_sequence",
            molecule=inp.molecule or "DNA",
            topology=inp.topology or "linear",
        )
    else:
        raise ValueError("Provide `record`, `input_path`, or `sequence` to `seq_inspect`.")

    if inp.topology is not None and inp.topology != rec.topology:
        rec = rec.model_copy(update={"topology": inp.topology})
    return rec


def _split_linear_segments(start: int, end: int, seq_len: int) -> list[tuple[int, int]]:
    if seq_len == 0:
        return []
    if start == end:
        return [(start, start)]
    if start < end:
        return [(start, end)]
    return [(start, seq_len), (0, end)]


def _intervals_overlap(
    a_start: int,
    a_end: int,
    b_start: int,
    b_end: int,
    seq_len: int,
    topology: Topology,
) -> bool:
    if seq_len == 0:
        return False
    segs_a = _split_linear_segments(a_start, a_end, seq_len) if topology == "circular" else [(a_start, a_end)]
    segs_b = _split_linear_segments(b_start, b_end, seq_len) if topology == "circular" else [(b_start, b_end)]
    for s1, e1 in segs_a:
        for s2, e2 in segs_b:
            if s1 == e1 and s2 == e2:
                if s1 == s2:
                    return True
            elif s1 == e1:
                if s2 <= s1 < e2:
                    return True
            elif s2 == e2:
                if s1 <= s2 < e1:
                    return True
            elif s1 < e2 and s2 < e1:
                return True
    return False


def _feature_length(feat: Feature, seq_len: int, topology: Topology) -> int:
    try:
        return CircularInterval(start=feat.start, end=feat.end, strand=feat.strand).length(
            seq_len, topology
        )
    except ValueError:
        return max(0, feat.end - feat.start) if feat.end >= feat.start else 0


def _serialize_feature(feat: Feature, seq_len: int, topology: Topology) -> dict[str, Any]:
    return {
        "id": feat.id,
        "type": feat.type,
        "label": feat.label,
        "start": feat.start,
        "end": feat.end,
        "strand": feat.strand,
        "length": _feature_length(feat, seq_len, topology),
        "color": feat.color,
        "qualifiers": dict(feat.qualifiers),
    }


def _gc_percent(seq: str) -> float:
    if not seq:
        return 0.0
    gc = sum(1 for ch in seq if ch in {"G", "C", "S"})
    return round((gc / len(seq)) * 100.0, 2)


def _scan_unique_cutters(
    record: SequenceRecord,
    settings: SettingsModel,
    ctx: ActionContext,
) -> tuple[list[dict[str, Any]], int]:
    if record.molecule != "DNA" or record.current.length == 0:
        return [], 0
    try:
        catalog = load_enzyme_catalog(settings.enzyme_catalog, workspace_root=ctx.workspace_root)
    except Exception:
        return [], 0

    enzymes = [catalog[k] for k in sorted(catalog)]
    cuts, _ = scan_restriction_cuts(
        record.sequence_str(),
        record.topology,
        enzymes,
        record.current.methylation,
    )
    by_enzyme: dict[str, list[Any]] = {}
    for cut in cuts:
        by_enzyme.setdefault(cut.enzyme, []).append(cut)

    uniques = [
        {
            "enzyme": enz_name,
            "site_start": enz_cuts[0].site_start,
            "site_end": enz_cuts[0].site_end,
            "top_cut": enz_cuts[0].top_cut,
            "overhang_type": enz_cuts[0].overhang_type,
        }
        for enz_name, enz_cuts in sorted(by_enzyme.items())
        if len(enz_cuts) == 1
    ]
    uniques.sort(key=lambda item: (int(item["site_start"]), str(item["enzyme"])))
    total_unique = len(uniques)
    return uniques[: settings.max_cut_sites_overview], total_unique


def _run_overview(
    record: SequenceRecord,
    settings: SettingsModel,
    ctx: ActionContext,
) -> tuple[dict[str, Any], str]:
    seq = record.sequence_str()
    type_counts = dict(sorted(Counter(f.type for f in record.current.features).items()))
    unique_cutters, total_unique = _scan_unique_cutters(record, settings, ctx)
    structures_3d = [s.model_dump(mode="json") for s in record.current.structures_3d]
    gc_pct = _gc_percent(seq) if record.molecule in {"DNA", "RNA"} else 0.0

    overview: dict[str, Any] = {
        "id": record.id,
        "name": record.name,
        "molecule": record.molecule,
        "topology": record.topology,
        "length": record.current.length,
        "sha256": record.current.sha256,
        "head_op": record.head_op,
        "gc_pct": gc_pct,
        "feature_count": len(record.current.features),
        "feature_type_counts": type_counts,
        "primer_count": len(record.current.primers),
        "unique_cutter_count": total_unique,
        "unique_cutters": unique_cutters,
        "structures_3d": structures_3d,
        "history_ops": len(record.history),
        "ancestor_count": len(record.ancestors),
        "methylation": dict(record.current.methylation),
    }
    summary = (
        f"Overview `{record.name or record.id}` ({record.topology} {record.molecule}, "
        f"{record.current.length} bp, GC={gc_pct:.1f}%, {len(record.current.features)} features, "
        f"{len(record.current.primers)} primers, {total_unique} unique cutters)."
    )
    return overview, summary


def _run_query_features(record: SequenceRecord, inp: InputModel) -> tuple[list[dict[str, Any]], int, bool, str]:
    seq_len = record.current.length
    raw_q = inp.query.strip() if inp.query and inp.query.strip() else None
    terms: list[str] = []
    if raw_q is not None:
        terms = [
            t.strip().lower()
            for t in re.split(r"\s+\bOR\b\s+|[,|]+", raw_q, flags=re.IGNORECASE)
            if t.strip()
        ]
    ftype_low = inp.feature_type.strip().lower() if inp.feature_type and inp.feature_type.strip() else None

    use_region = inp.region_start is not None or inp.region_end is not None
    reg_s = inp.region_start if inp.region_start is not None else 0
    reg_e = inp.region_end if inp.region_end is not None else seq_len
    if use_region:
        CircularInterval(start=reg_s, end=reg_e, strand=1)._validate(seq_len, record.topology)

    candidates: list[dict[str, Any]] = []
    for feat in record.current.features:
        if ftype_low is not None and feat.type.lower() != ftype_low:
            continue
        if inp.strand is not None and feat.strand != inp.strand:
            continue
        flen = _feature_length(feat, seq_len, record.topology)
        if inp.min_len is not None and flen < inp.min_len:
            continue
        if inp.max_len is not None and flen > inp.max_len:
            continue
        if use_region and not _intervals_overlap(
            feat.start, feat.end, reg_s, reg_e, seq_len, record.topology
        ):
            continue
        if terms:
            haystack = " ".join(
                [
                    feat.id,
                    feat.label,
                    feat.type,
                    *(f"{k}={v}" for k, v in feat.qualifiers.items()),
                ]
            ).lower()
            if not any(term in haystack for term in terms):
                continue
        candidates.append(_serialize_feature(feat, seq_len, record.topology))

    if ftype_low in {None, "primer", "primer_bind"}:
        for pr in record.current.primers:
            if inp.strand is not None and pr.strand != inp.strand:
                continue
            plen = len(pr.sequence)
            if inp.min_len is not None and plen < inp.min_len:
                continue
            if inp.max_len is not None and plen > inp.max_len:
                continue
            has_coords = not (pr.start == 0 and pr.end == 0)
            if use_region and (
                not has_coords
                or not _intervals_overlap(pr.start, pr.end, reg_s, reg_e, seq_len, record.topology)
            ):
                continue
            if terms:
                haystack = f"{pr.id} {pr.name} primer primer_bind {pr.sequence}".lower()
                if not any(term in haystack for term in terms):
                    continue
            candidates.append(
                {
                    "id": pr.id,
                    "label": pr.name,
                    "type": "primer_bind",
                    "start": pr.start,
                    "end": pr.end,
                    "strand": pr.strand,
                    "length_bp": plen,
                    "wraps_origin": has_coords and pr.start > pr.end and record.topology == "circular",
                    "qualifiers": {
                        "tm": pr.tm,
                        "tail_len": pr.tail_len,
                        "sequence": pr.sequence,
                    },
                }
            )

    candidates.sort(key=lambda item: (int(item["start"]), int(item["end"]), str(item["type"]), str(item["id"])))
    total = len(candidates)
    page = candidates[inp.offset : inp.offset + inp.limit]
    truncated = (inp.offset + len(page)) < total
    summary = (
        f"Matched {total} feature(s)/primer(s) in `{record.id}`; returning {len(page)} "
        f"(offset={inp.offset}, limit={inp.limit}, truncated={truncated})."
    )
    return page, total, truncated, summary


def _translate_span_or_cds(
    dna: str,
    table: GeneticCodeTable,
) -> tuple[str, int]:
    n_codons = len(dna) // 3
    if n_codons <= 0:
        return "", 0
    aas = [table.translate_codon(dna[i * 3 : (i + 1) * 3]) for i in range(n_codons)]
    prot = "".join(aas)
    internal_stops = prot[:-1].count("*") if prot.endswith("*") else prot.count("*")
    return prot, internal_stops


def _run_inspect_window(
    record: SequenceRecord,
    inp: InputModel,
    settings: SettingsModel,
    ctx: ActionContext,
) -> tuple[dict[str, Any], str]:
    if inp.start is None or inp.end is None:
        raise ValueError("Both `start` and `end` are required for `inspect_window`.")

    seq = record.sequence_str()
    seq_len = len(seq)
    iv = CircularInterval(start=inp.start, end=inp.end, strand=1)
    win_len = iv.length(seq_len, record.topology)
    if win_len > settings.max_window_bp:
        raise ValueError(
            f"Requested window length ({win_len} bp) exceeds max_window_bp ({settings.max_window_bp} bp)."
        )

    bases = iv.extract(seq, record.topology)
    table = get_genetic_code(settings.genetic_code)
    frame_plus1_aa = ""
    if record.molecule in {"DNA", "RNA"} and len(bases) >= 3:
        frame_plus1_aa, _ = _translate_span_or_cds(bases, table)

    overlapping_features = [
        _serialize_feature(f, seq_len, record.topology)
        for f in record.current.features
        if _intervals_overlap(f.start, f.end, inp.start, inp.end, seq_len, record.topology)
    ]
    overlapping_primers = [
        p.model_dump(mode="json")
        for p in record.current.primers
        if _intervals_overlap(p.start, p.end, inp.start, inp.end, seq_len, record.topology)
    ]

    cds_translations: list[dict[str, Any]] = []
    if record.molecule in {"DNA", "RNA"}:
        for feat in record.current.features:
            if feat.type.upper() != "CDS":
                continue
            if not _intervals_overlap(
                feat.start, feat.end, inp.start, inp.end, seq_len, record.topology
            ):
                continue
            try:
                cds_dna = feat.to_interval().extract(
                    seq, record.topology, orient_by_strand=True, molecule=record.molecule
                )
            except ValueError:
                continue
            prot, internal_stops = _translate_span_or_cds(cds_dna, table)
            cds_translations.append(
                {
                    "feature_id": feat.id,
                    "label": feat.label or feat.id,
                    "strand": feat.strand,
                    "length_nt": len(cds_dna),
                    "protein": prot,
                    "internal_stops": internal_stops,
                }
            )

    cut_sites: list[dict[str, Any]] = []
    if record.molecule == "DNA" and seq_len > 0:
        try:
            catalog = load_enzyme_catalog(settings.enzyme_catalog, workspace_root=ctx.workspace_root)
            cuts, _ = scan_restriction_cuts(
                seq,
                record.topology,
                [catalog[k] for k in sorted(catalog)],
                record.current.methylation,
            )
            for cut in cuts:
                if iv.contains(cut.top_cut, seq_len, record.topology) or _intervals_overlap(
                    cut.site_start, cut.site_end, inp.start, inp.end, seq_len, record.topology
                ):
                    cut_sites.append(cut.model_dump(mode="json"))
        except Exception:
            cut_sites = []

    window_payload: dict[str, Any] = {
        "start": inp.start,
        "end": inp.end,
        "wraps_origin": iv.spans_origin(),
        "length_bp": win_len,
        "sequence": bases,
        "frame_plus1_aa": frame_plus1_aa,
        "cds_translations": cds_translations,
        "overlapping_features": overlapping_features,
        "overlapping_primers": overlapping_primers,
        "cut_sites": cut_sites[:50],
        "cut_sites_total": len(cut_sites),
    }
    summary = (
        f"Window [{inp.start}, {inp.end}) of `{record.id}` ({win_len} bp): "
        f"{len(overlapping_features)} overlapping feature(s), {len(overlapping_primers)} primer(s), "
        f"{len(cut_sites)} restriction cut(s)."
    )
    return window_payload, summary


def _estimate_selection_tm(seq: str) -> float | None:
    if not (12 <= len(seq) <= 60):
        return None
    try:
        from nuklain.tools.primer_design.thermo import calc_tm

        return round(float(calc_tm(seq)), 2)
    except Exception:
        at = sum(1 for ch in seq if ch in {"A", "T", "W"})
        gc = sum(1 for ch in seq if ch in {"G", "C", "S"})
        return round(float(64.9 + 41.0 * (gc - 16.4) / max(1, at + gc)), 2)


def compute_selection_summary(
    record: SequenceRecord,
    start: int,
    end: int,
    *,
    strand: Strand = 1,
    workspace_root: Path | None = None,
    enzyme_catalog: str | None = None,
    include_cut_sites: bool = True,
) -> dict[str, Any]:
    """Compute bounded structured metrics for a selected region `[start, end)` on `record`."""
    seq = record.sequence_str()
    seq_len = len(seq)
    iv = CircularInterval(start=start, end=end, strand=strand)
    sel_len = iv.length(seq_len, record.topology)
    raw_slice = iv.extract(
        seq,
        record.topology,
        orient_by_strand=(strand == -1),
        molecule=record.molecule,
    )
    gc_pct = _gc_percent(raw_slice) if record.molecule in {"DNA", "RNA"} else 0.0
    aa_count = (
        sel_len // 3
        if record.molecule in {"DNA", "RNA"} and sel_len >= 3 and sel_len % 3 == 0
        else None
    )
    tm_c = _estimate_selection_tm(raw_slice) if record.molecule == "DNA" else None
    dna_preview = raw_slice[:250]

    overlapping_features = [
        _serialize_feature(f, seq_len, record.topology)
        for f in record.current.features
        if not f.id.startswith("__nkl_")
        and _intervals_overlap(f.start, f.end, start, end, seq_len, record.topology)
    ]
    overlapping_primers = [
        p.model_dump(mode="json")
        for p in record.current.primers
        if _intervals_overlap(p.start, p.end, start, end, seq_len, record.topology)
    ]

    cut_sites: list[dict[str, Any]] = []
    if include_cut_sites and record.molecule == "DNA" and seq_len > 0:
        try:
            catalog = load_enzyme_catalog(
                enzyme_catalog or "configs/enzymes/rebase_commercial.toml",
                workspace_root=workspace_root,
            )
            cuts, _ = scan_restriction_cuts(
                seq,
                record.topology,
                [catalog[k] for k in sorted(catalog)],
                record.current.methylation,
            )
            for cut in cuts:
                if iv.contains(cut.top_cut, seq_len, record.topology) or _intervals_overlap(
                    cut.site_start, cut.site_end, start, end, seq_len, record.topology
                ):
                    cut_sites.append(cut.model_dump(mode="json"))
        except Exception:
            cut_sites = []

    return {
        "start_0based": start,
        "end_0based": end,
        "start_1based": start + 1,
        "end_1based": end,
        "strand": strand,
        "wraps_origin": iv.spans_origin(),
        "length_bp": sel_len,
        "aa_count": aa_count,
        "gc_pct": gc_pct,
        "tm_c": tm_c,
        "dna_preview": dna_preview,
        "dna_preview_truncated": len(raw_slice) > len(dna_preview),
        "overlapping_features": overlapping_features[:25],
        "overlapping_primers": overlapping_primers[:25],
        "cut_sites": cut_sites[:50],
        "cut_sites_total": len(cut_sites),
    }


def _run_inspect_selection(
    record: SequenceRecord,
    inp: InputModel,
    settings: SettingsModel,
    ctx: ActionContext,
) -> tuple[dict[str, Any], str]:
    if inp.start is None or inp.end is None:
        raise ValueError("Both `start` and `end` are required for `inspect_selection`.")

    strand: Strand = inp.strand or 1
    selection_payload = compute_selection_summary(
        record,
        inp.start,
        inp.end,
        strand=strand,
        workspace_root=ctx.workspace_root,
        enzyme_catalog=settings.enzyme_catalog,
        include_cut_sites=True,
    )
    summary = (
        f"Selection [{inp.start}, {inp.end}) ({inp.start + 1}..{inp.end} 1-based, strand={strand:+d}) "
        f"on `{record.id}`: {selection_payload['length_bp']} bp, GC={selection_payload['gc_pct']:.1f}%, "
        f"{len(selection_payload['overlapping_features'])} feature(s), "
        f"{selection_payload['cut_sites_total']} restriction cut(s)."
    )
    return selection_payload, summary


def _check_record_integrity(record: SequenceRecord, seq: str) -> list[str]:
    seq_len = len(seq)
    integrity_issues: list[str] = []
    if seq_len != record.current.length:
        integrity_issues.append(
            f"Length mismatch: current.length={record.current.length} vs sequence={seq_len}."
        )
    for feat in record.current.features:
        try:
            feat.to_interval()._validate(seq_len, record.topology)
        except ValueError as exc:
            integrity_issues.append(f"Feature `{feat.id}` invalid coordinates: {exc}")
    return integrity_issues


def _evaluate_cds_features(
    record: SequenceRecord,
    seq: str,
    table: GeneticCodeTable,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[str]]:
    """Validate every annotated CDS (both strands and circular origin-wrapping)."""
    cds_checks: list[dict[str, Any]] = []
    cds_issue_items: list[dict[str, Any]] = []
    warnings: list[str] = []

    if record.molecule not in {"DNA", "RNA"}:
        return cds_checks, cds_issue_items, warnings

    for feat in record.current.features:
        if feat.type.upper() != "CDS":
            continue
        label = feat.label or feat.id
        try:
            cds_dna = feat.to_interval().extract(
                seq, record.topology, orient_by_strand=True, molecule=record.molecule
            )
        except ValueError as exc:
            msg = f"CDS `{label}` coordinate error: {exc}"
            cds_checks.append(
                {"feature_id": feat.id, "label": label, "ok": False, "issue": str(exc)}
            )
            cds_issue_items.append(
                {
                    "severity": "error",
                    "category": "cds_frame",
                    "start": feat.start,
                    "end": feat.end,
                    "feature_id": feat.id,
                    "message": msg,
                }
            )
            warnings.append(msg)
            continue

        rem = len(cds_dna) % 3
        has_start = len(cds_dna) >= 3 and table.is_start_codon(cds_dna[:3])
        has_stop = len(cds_dna) >= 3 and table.is_stop_codon(cds_dna[-3:])
        prot, internal_stops = _translate_span_or_cds(cds_dna, table)
        issues: list[str] = []
        if rem != 0:
            issues.append(f"length ({len(cds_dna)} bp) is not a multiple of 3")
        if not has_start:
            issues.append(f"missing start codon (got {cds_dna[:3]!r})")
        if not has_stop:
            issues.append(f"missing terminal stop codon (got {cds_dna[-3:]!r})")
        if internal_stops > 0:
            issues.append(f"{internal_stops} internal premature stop codon(s)")
        ok = len(issues) == 0
        if issues:
            msg = f"CDS `{label}` QC: {'; '.join(issues)}."
            warnings.append(msg)
            cds_issue_items.append(
                {
                    "severity": "error",
                    "category": "cds_frame",
                    "start": feat.start,
                    "end": feat.end,
                    "feature_id": feat.id,
                    "message": msg,
                }
            )
        cds_checks.append(
            {
                "feature_id": feat.id,
                "label": label,
                "length_nt": len(cds_dna),
                "length_aa": len(prot),
                "has_valid_start": has_start,
                "has_terminal_stop": has_stop,
                "internal_stops": internal_stops,
                "ok": ok,
                "issues": issues,
            }
        )
    return cds_checks, cds_issue_items, warnings


def _resolve_enzyme_definitions(
    enzyme_names: list[str],
    settings: SettingsModel,
    ctx: ActionContext,
) -> list[EnzymeDefinition]:
    if not enzyme_names:
        return []
    try:
        catalog = load_enzyme_catalog(settings.enzyme_catalog, workspace_root=ctx.workspace_root)
        by_low = {k.lower(): v for k, v in catalog.items()}
        known = [name for name in enzyme_names if name.strip().lower() in by_low]
        if known:
            return resolve_enzymes(
                known, catalog=settings.enzyme_catalog, workspace_root=ctx.workspace_root
            )
    except Exception:
        pass
    try:
        return resolve_enzymes(enzyme_names, workspace_root=ctx.workspace_root)
    except Exception:
        return []


def _run_verify_construct(
    record: SequenceRecord,
    inp: InputModel,
    settings: SettingsModel,
    ctx: ActionContext,
) -> tuple[dict[str, Any], list[str], str]:
    seq = record.sequence_str()
    seq_len = len(seq)
    integrity_issues = _check_record_integrity(record, seq)

    table = get_genetic_code(inp.genetic_code or settings.genetic_code)
    cds_checks, _cds_issue_items, warnings = _evaluate_cds_features(record, seq, table)

    junction_checks: list[dict[str, Any]] = []
    for node in record.history:
        if node.tool in {"gibson", "golden_gate", "ligation"}:
            junction_checks.append(
                {
                    "op": node.op,
                    "tool": node.tool,
                    "continuous": seq_len > 0,
                    "details": {
                        k: v
                        for k, v in node.params.items()
                        if k in {"overlaps_bp", "overhangs", "fidelity_score", "topology"}
                    },
                }
            )

    forbidden_names = inp.forbidden_enzymes or settings.default_forbidden_enzymes
    forbidden_cuts: list[dict[str, Any]] = []
    if record.molecule == "DNA" and seq_len > 0 and forbidden_names:
        resolved_forbidden = _resolve_enzyme_definitions(forbidden_names, settings, ctx)
        if resolved_forbidden:
            f_cuts, _ = scan_restriction_cuts(
                seq, record.topology, resolved_forbidden, record.current.methylation
            )
            forbidden_cuts = [c.model_dump(mode="json") for c in f_cuts]
            if forbidden_cuts:
                enz_found = sorted({c["enzyme"] for c in forbidden_cuts})
                warnings.append(
                    f"Construct contains {len(forbidden_cuts)} forbidden internal restriction site(s): {', '.join(enz_found)}."
                )

    passed = (
        not integrity_issues
        and all(bool(c["ok"]) for c in cds_checks)
        and len(forbidden_cuts) == 0
    )
    verification: dict[str, Any] = {
        "passed": passed,
        "integrity_issues": integrity_issues,
        "cds_checks": cds_checks,
        "junction_checks": junction_checks,
        "forbidden_cuts": forbidden_cuts,
    }
    summary = (
        f"Verification for `{record.id}`: passed={passed} "
        f"(CDS checked={len(cds_checks)}, forbidden_cuts={len(forbidden_cuts)}, issues={len(integrity_issues)})."
    )
    return verification, warnings, summary


def _find_overlapping_feature_id(
    record: SequenceRecord,
    start: int,
    end: int,
    *,
    prefer_cds: bool = False,
) -> tuple[str | None, str | None]:
    seq_len = record.current.length
    matched: list[Feature] = []
    for feat in record.current.features:
        if feat.id.startswith("__nkl_"):
            continue
        if _intervals_overlap(feat.start, feat.end, start, end, seq_len, record.topology):
            matched.append(feat)
    if not matched:
        return None, None
    if prefer_cds:
        for feat in matched:
            if feat.type.upper() == "CDS":
                return feat.id, feat.label or feat.id
    first = matched[0]
    return first.id, first.label or first.id


def _scan_homopolymer_runs(
    record: SequenceRecord,
    seq: str,
    min_run_bp: int,
) -> list[dict[str, Any]]:
    seq_len = len(seq)
    if seq_len < min_run_bp or record.molecule not in {"DNA", "RNA"}:
        return []
    valid_bases = {"A", "C", "G", "T", "U"}
    runs: list[tuple[int, int, str, int]] = []
    i = 0
    while i < seq_len:
        base = seq[i]
        j = i + 1
        while j < seq_len and seq[j] == base:
            j += 1
        if base in valid_bases:
            runs.append((i, j, base, j - i))
        i = j

    if (
        record.topology == "circular"
        and len(runs) >= 2
        and runs[0][0] == 0
        and runs[-1][1] == seq_len
        and runs[0][2] == runs[-1][2]
    ):
        first = runs.pop(0)
        last = runs.pop()
        merged_len = last[3] + first[3]
        runs.append((last[0], first[1], first[2], merged_len))

    issues: list[dict[str, Any]] = []
    for r_start, r_end, base, r_len in runs:
        if r_len < min_run_bp:
            continue
        fid, _ = _find_overlapping_feature_id(record, r_start, r_end)
        issues.append(
            {
                "severity": "warn",
                "category": "homopolymer",
                "start": r_start,
                "end": r_end,
                "feature_id": fid,
                "message": f"Homopolymer run of {r_len}x '{base}' at [{r_start}, {r_end}).",
            }
        )
    return issues


def _scan_extreme_gc_windows(
    record: SequenceRecord,
    seq: str,
    window_bp: int,
) -> list[dict[str, Any]]:
    seq_len = len(seq)
    if seq_len < window_bp or record.molecule not in {"DNA", "RNA"}:
        return []

    is_circ = record.topology == "circular"
    scan_seq = seq + seq[: window_bp - 1] if is_circ else seq
    limit = seq_len if is_circ else (seq_len - window_bp + 1)
    gc_chars = {"G", "C", "S"}

    gc_count = sum(1 for ch in scan_seq[:window_bp] if ch in gc_chars)
    flagged: list[tuple[int, int, str, float]] = []
    for pos in range(limit):
        if pos > 0:
            if scan_seq[pos - 1] in gc_chars:
                gc_count -= 1
            if scan_seq[pos + window_bp - 1] in gc_chars:
                gc_count += 1
        gc_pct = (gc_count / window_bp) * 100.0
        if gc_pct < 25.0:
            flagged.append((pos, pos + window_bp, "low", gc_pct))
        elif gc_pct > 75.0:
            flagged.append((pos, pos + window_bp, "high", gc_pct))

    if not flagged:
        return []

    merged: list[tuple[int, int, str, float]] = []
    cur_s, cur_e, cur_kind, cur_extreme = flagged[0]
    for w_s, w_e, kind, pct in flagged[1:]:
        if kind == cur_kind and w_s <= cur_e:
            cur_e = w_e
            cur_extreme = min(cur_extreme, pct) if kind == "low" else max(cur_extreme, pct)
        else:
            merged.append((cur_s, cur_e, cur_kind, cur_extreme))
            cur_s, cur_e, cur_kind, cur_extreme = w_s, w_e, kind, pct
    merged.append((cur_s, cur_e, cur_kind, cur_extreme))

    issues: list[dict[str, Any]] = []
    for span_s, span_e_raw, kind, extreme_pct in merged:
        if span_e_raw - span_s >= seq_len:
            norm_s, norm_e = 0, seq_len
            span_len = seq_len
        else:
            norm_s = span_s % seq_len
            norm_e = span_e_raw % seq_len if (is_circ and span_e_raw > seq_len) else min(seq_len, span_e_raw)
            if norm_e == 0 and span_e_raw > 0:
                norm_e = seq_len
            span_len = span_e_raw - span_s
        fid, _ = _find_overlapping_feature_id(record, norm_s, norm_e)
        thresh_label = "<25%" if kind == "low" else ">75%"
        issues.append(
            {
                "severity": "warn",
                "category": "gc_window",
                "start": norm_s,
                "end": norm_e,
                "feature_id": fid,
                "message": (
                    f"Extreme {kind} GC window ({extreme_pct:.1f}% GC across {span_len} bp span "
                    f"[{norm_s}, {norm_e}), threshold {thresh_label})."
                ),
            }
        )
    return issues


def _scan_exact_repeats(
    record: SequenceRecord,
    seq: str,
    min_repeat_bp: int,
) -> list[dict[str, Any]]:
    seq_len = len(seq)
    k = min_repeat_bp
    if seq_len < k or record.molecule not in {"DNA", "RNA"}:
        return []

    is_circ = record.topology == "circular"
    scan_seq = seq + seq[: k - 1] if is_circ else seq
    limit = seq_len if is_circ else (seq_len - k + 1)
    valid_acgt = frozenset("ACGTU")

    kmer_index: dict[str, list[int]] = {}
    for pos in range(limit):
        kmer = scan_seq[pos : pos + k]
        if len(set(kmer)) <= 1 or not (set(kmer) <= valid_acgt):
            continue
        kmer_index.setdefault(kmer, []).append(pos)

    issues: list[dict[str, Any]] = []
    seen_spans: set[tuple[str, int, int, int, int]] = set()

    def _norm_end(start_pos: int, length: int) -> int:
        raw_end = start_pos + length
        if is_circ and raw_end > seq_len:
            rem = raw_end % seq_len
            return seq_len if rem == 0 else rem
        return min(seq_len, raw_end)

    # 1. Direct exact repeats via O(N) k-mer index
    for _kmer, positions in kmer_index.items():
        if len(positions) < 2:
            continue
        for idx, p1 in enumerate(positions[:-1]):
            for p2 in positions[idx + 1 : idx + 8]:
                if p2 - p1 < k:
                    continue
                if is_circ and (seq_len - p2 + p1) < k:
                    continue
                # Left-maximality guard so each maximal repeat is extended once
                if p1 > 0 and p2 > 0 and seq[p1 - 1] == seq[p2 - 1]:
                    continue
                if is_circ and p1 == 0 and seq[seq_len - 1] == seq[p2 - 1]:
                    continue
                max_ext = min(p2 - p1, seq_len - p2 if not is_circ else seq_len // 2)
                ext = k
                while ext < max_ext:
                    c1 = seq[(p1 + ext) % seq_len] if is_circ else seq[p1 + ext]
                    c2 = seq[(p2 + ext) % seq_len] if is_circ else seq[p2 + ext]
                    if c1 != c2:
                        break
                    ext += 1
                e1 = _norm_end(p1, ext)
                e2 = _norm_end(p2, ext)
                key = ("direct", p1, e1, p2, e2)
                if key in seen_spans:
                    continue
                seen_spans.add(key)
                fid, _ = _find_overlapping_feature_id(record, p1, e1)
                issues.append(
                    {
                        "severity": "warn",
                        "category": "repeat",
                        "start": p1,
                        "end": e1,
                        "feature_id": fid,
                        "message": f"Direct exact repeat ({ext} bp) at [{p1}, {e1}) and [{p2}, {e2}).",
                    }
                )
                if len(issues) >= 100:
                    return issues

    # 2. Inverted exact repeats (reverse-complement k-mer lookup)
    rc_cache: dict[str, str] = {}
    for pos in range(limit):
        kmer = scan_seq[pos : pos + k]
        if kmer not in kmer_index:
            continue
        rc = rc_cache.get(kmer)
        if rc is None:
            rc = reverse_complement(kmer, record.molecule)
            rc_cache[kmer] = rc
        partners = kmer_index.get(rc)
        if not partners:
            continue
        for p2 in partners:
            if p2 < pos:
                continue
            if p2 != pos and (p2 - pos) < k:
                continue
            if is_circ and p2 != pos and (seq_len - p2 + pos) < k:
                continue
            if p2 == pos and kmer != rc:
                continue
            # Left-maximality guard on forward arm (`pos - 1` vs `p2 + k`)
            if pos > 0 and (p2 + k) < seq_len:
                prev_fwd = seq[pos - 1]
                next_rev_rc = reverse_complement(seq[p2 + k], record.molecule)
                if prev_fwd == next_rev_rc:
                    continue
            ext = k
            max_ext = (seq_len // 2) if is_circ else min(seq_len - pos, p2 + k)
            while ext < max_ext:
                if not is_circ and (pos + ext >= p2):
                    break
                if is_circ and ext >= (p2 - pos if p2 > pos else seq_len // 2):
                    break
                f_idx = (pos + ext) % seq_len if is_circ else (pos + ext)
                r_idx = (p2 + k - 1 - ext) % seq_len if is_circ else (p2 + k - 1 - ext)
                if r_idx < 0:
                    break
                if seq[f_idx] != reverse_complement(seq[r_idx], record.molecule):
                    break
                ext += 1
            e1 = _norm_end(pos, ext)
            p2_start = (p2 + k - ext) % seq_len if is_circ else max(0, p2 + k - ext)
            p2_end = _norm_end(p2, k)
            key = ("inverted", pos, e1, p2_start, p2_end)
            if key in seen_spans:
                continue
            seen_spans.add(key)
            fid, _ = _find_overlapping_feature_id(record, pos, e1)
            issues.append(
                {
                    "severity": "warn",
                    "category": "repeat",
                    "start": pos,
                    "end": e1,
                    "feature_id": fid,
                    "message": (
                        f"Inverted exact repeat ({ext} bp) at [{pos}, {e1}) "
                        f"with reverse-complement at [{p2_start}, {p2_end})."
                    ),
                }
            )
            if len(issues) >= 100:
                return issues

    return issues


def _run_audit_construct(
    record: SequenceRecord,
    inp: InputModel,
    settings: SettingsModel,
    ctx: ActionContext,
) -> tuple[dict[str, Any], list[str], str]:
    seq = record.sequence_str()
    seq_len = len(seq)
    issues: list[dict[str, Any]] = []
    warnings: list[str] = []

    # 1. Record & feature coordinate integrity
    for msg in _check_record_integrity(record, seq):
        issues.append(
            {
                "severity": "error",
                "category": "integrity",
                "start": 0,
                "end": seq_len,
                "feature_id": None,
                "message": msg,
            }
        )
        warnings.append(msg)

    # 2. CDS frame, start/stop, and premature stop validation (shared helper)
    table = get_genetic_code(inp.genetic_code or settings.genetic_code)
    cds_checks, cds_issue_items, cds_warnings = _evaluate_cds_features(record, seq, table)
    issues.extend(cds_issue_items)
    warnings.extend(cds_warnings)

    # 3. Homopolymer runs, extreme GC windows, and exact repeats
    issues.extend(_scan_homopolymer_runs(record, seq, inp.max_homopolymer_bp))
    issues.extend(_scan_extreme_gc_windows(record, seq, inp.gc_window_bp))
    issues.extend(_scan_exact_repeats(record, seq, inp.min_repeat_bp))

    # 4. Type IIS domestication check
    if record.molecule == "DNA" and seq_len > 0 and inp.check_type_iis:
        type_iis_defs = _resolve_enzyme_definitions(inp.check_type_iis, settings, ctx)
        if type_iis_defs:
            iis_cuts, _ = scan_restriction_cuts(seq, record.topology, type_iis_defs, {})
            seen_iis: set[tuple[str, int, int]] = set()
            for cut in iis_cuts:
                s_key = (cut.enzyme, cut.site_start, cut.site_end)
                if s_key in seen_iis:
                    continue
                seen_iis.add(s_key)
                fid, flabel = _find_overlapping_feature_id(
                    record, cut.site_start, cut.site_end, prefer_cds=True
                )
                cds_note = f" inside feature `{flabel}`" if flabel else ""
                msg = (
                    f"Internal Type IIS {cut.enzyme} site at [{cut.site_start}, {cut.site_end})"
                    f"{cds_note} requires domestication before Golden Gate assembly."
                )
                issues.append(
                    {
                        "severity": "warn",
                        "category": "type_iis_site",
                        "start": cut.site_start,
                        "end": cut.site_end,
                        "feature_id": fid,
                        "message": msg,
                    }
                )
                warnings.append(msg)

    # 5. Dam / Dcm methylation advisory overlapping common cloning sites
    if record.molecule == "DNA" and seq_len > 0:
        try:
            catalog = load_enzyme_catalog(settings.enzyme_catalog, workspace_root=ctx.workspace_root)
            meth_enzymes = [
                catalog[k]
                for k in sorted(catalog)
                if catalog[k].dam_blocked or catalog[k].dcm_blocked
            ]
            if meth_enzymes:
                meth_map = scan_methylation_positions(
                    seq, record.topology, {"dam": True, "dcm": True, "cpg": False}
                )
                unblocked_cuts, _ = scan_restriction_cuts(seq, record.topology, meth_enzymes, {})
                seen_meth: set[tuple[str, int]] = set()
                for cut in unblocked_cuts:
                    enz = catalog.get(cut.enzyme)
                    if enz is None:
                        continue
                    site_len = len(enz.site)
                    site_indices = frozenset((cut.site_start + off) % seq_len for off in range(site_len))
                    dam_hit = enz.dam_blocked and bool(site_indices & meth_map.dam)
                    dcm_hit = enz.dcm_blocked and bool(site_indices & meth_map.dcm)
                    if not (dam_hit or dcm_hit):
                        continue
                    m_key = (cut.enzyme, cut.site_start)
                    if m_key in seen_meth:
                        continue
                    seen_meth.add(m_key)
                    kinds: list[str] = []
                    if dam_hit:
                        kinds.append("Dam (GATC)")
                    if dcm_hit:
                        kinds.append("Dcm (CCWGG)")
                    active_block = (dam_hit and bool(record.current.methylation.get("dam"))) or (
                        dcm_hit and bool(record.current.methylation.get("dcm"))
                    )
                    fid, _ = _find_overlapping_feature_id(record, cut.site_start, cut.site_end)
                    issues.append(
                        {
                            "severity": "warn" if active_block else "info",
                            "category": "methylation",
                            "start": cut.site_start,
                            "end": cut.site_end,
                            "feature_id": fid,
                            "message": (
                                f"{cut.enzyme} site at [{cut.site_start}, {cut.site_end}) overlaps "
                                f"{' & '.join(kinds)} methylation motif; use dam-/dcm- strain if digesting."
                            ),
                        }
                    )
        except Exception:
            pass

    sev_rank = {"error": 0, "warn": 1, "info": 2}
    issues.sort(
        key=lambda item: (
            sev_rank.get(str(item["severity"]), 3),
            int(item["start"]),
            int(item["end"]),
            str(item["category"]),
            str(item["message"]),
        )
    )

    error_count = sum(1 for item in issues if item["severity"] == "error")
    warn_count = sum(1 for item in issues if item["severity"] == "warn")
    info_count = sum(1 for item in issues if item["severity"] == "info")
    by_category = dict(sorted(Counter(str(item["category"]) for item in issues).items()))

    score = max(0, min(100, 100 - (25 * error_count) - (7 * warn_count) - (2 * info_count)))
    status = "fail" if error_count > 0 else ("warn" if warn_count > 0 else "pass")

    qc_report: dict[str, Any] = {
        "status": status,
        "score": score,
        "summary_counts": {
            "error": error_count,
            "warn": warn_count,
            "info": info_count,
            "total": len(issues),
            "cds_checked": len(cds_checks),
            "by_category": by_category,
        },
        "cds_checks": cds_checks,
        "issues": issues,
    }
    summary = (
        f"Construct QC Audit for `{record.name or record.id}`: status={status.upper()}, "
        f"score={score}/100 (errors={error_count}, warnings={warn_count}, info={info_count}, "
        f"CDS checked={len(cds_checks)})."
    )
    return qc_report, warnings, summary


def _normalize_target_op(raw_op: str | None, record: SequenceRecord) -> str | None:
    if raw_op is None or raw_op in {"", "__root__", "root"}:
        if raw_op is not None and raw_op in record.ancestors:
            return raw_op
        return None
    return raw_op


def _run_diff_history(record: SequenceRecord, inp: InputModel) -> tuple[dict[str, Any], str]:
    target_op = _normalize_target_op(inp.target_op_id, record)
    before_rec = checkout_state(record, target_op)
    after_op = (
        _normalize_target_op(inp.from_op_id, record)
        if inp.from_op_id is not None
        else record.head_op
    )
    after_rec = record if after_op == record.head_op else checkout_state(record, after_op)
    diff = diff_states(before_rec, after_rec)
    diff_dict = diff.model_dump(mode="json")
    summary = (
        f"History diff `{target_op or '__root__'}` -> `{after_op or '__root__'}` on `{record.id}`: "
        f"length_delta={diff.length_delta:+d} bp, "
        f"+{len(diff.features_added)}/-{len(diff.features_removed)} features."
    )
    return diff_dict, summary


def execute(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> OutputModel:
    """Execute bounded construct inspection, verification, history diff, or protocol export."""
    record = _load_target_record(inp, ctx)
    warnings: list[str] = []

    if inp.action == "overview":
        overview, summary = _run_overview(record, settings, ctx)
        return OutputModel(
            action="overview",
            record_id=record.id,
            record_name=record.name,
            molecule=record.molecule,
            topology=record.topology,
            length=record.current.length,
            sha256=record.current.sha256,
            head_op=record.head_op,
            summary=summary,
            overview=overview,
            warnings=warnings,
        )

    if inp.action == "query_features":
        features, total, truncated, summary = _run_query_features(record, inp)
        return OutputModel(
            action="query_features",
            record_id=record.id,
            record_name=record.name,
            molecule=record.molecule,
            topology=record.topology,
            length=record.current.length,
            sha256=record.current.sha256,
            head_op=record.head_op,
            summary=summary,
            features=features,
            total_count=total,
            offset=inp.offset,
            limit=inp.limit,
            truncated=truncated,
            warnings=warnings,
        )

    if inp.action == "inspect_window":
        window_payload, summary = _run_inspect_window(record, inp, settings, ctx)
        return OutputModel(
            action="inspect_window",
            record_id=record.id,
            record_name=record.name,
            molecule=record.molecule,
            topology=record.topology,
            length=record.current.length,
            sha256=record.current.sha256,
            head_op=record.head_op,
            summary=summary,
            window=window_payload,
            warnings=warnings,
        )

    if inp.action == "inspect_selection":
        sel_payload, summary = _run_inspect_selection(record, inp, settings, ctx)
        return OutputModel(
            action="inspect_selection",
            record_id=record.id,
            record_name=record.name,
            molecule=record.molecule,
            topology=record.topology,
            length=record.current.length,
            sha256=record.current.sha256,
            head_op=record.head_op,
            summary=summary,
            selection=sel_payload,
            warnings=warnings,
        )

    if inp.action == "verify_construct":
        verification, verify_warnings, summary = _run_verify_construct(record, inp, settings, ctx)
        warnings.extend(verify_warnings)
        return OutputModel(
            action="verify_construct",
            record_id=record.id,
            record_name=record.name,
            molecule=record.molecule,
            topology=record.topology,
            length=record.current.length,
            sha256=record.current.sha256,
            head_op=record.head_op,
            summary=summary,
            verification=verification,
            warnings=warnings,
        )

    if inp.action == "audit_construct":
        qc_report, audit_warnings, summary = _run_audit_construct(record, inp, settings, ctx)
        warnings.extend(audit_warnings)
        return OutputModel(
            action="audit_construct",
            record_id=record.id,
            record_name=record.name,
            molecule=record.molecule,
            topology=record.topology,
            length=record.current.length,
            sha256=record.current.sha256,
            head_op=record.head_op,
            summary=summary,
            qc_report=qc_report,
            warnings=warnings,
        )

    if inp.action == "diff_history":
        diff_dict, summary = _run_diff_history(record, inp)
        return OutputModel(
            action="diff_history",
            record_id=record.id,
            record_name=record.name,
            molecule=record.molecule,
            topology=record.topology,
            length=record.current.length,
            sha256=record.current.sha256,
            head_op=record.head_op,
            summary=summary,
            diff=diff_dict,
            warnings=warnings,
        )

    # action == "export_protocol"
    protocol_text = export_cloning_protocol(record, format=inp.protocol_format)
    ext = {"markdown": "md", "html": "html", "json": "json"}[inp.protocol_format]
    saved_path: Path | None = None
    rel_display: str | None = None

    if inp.output_path is not None or ctx.surface in {"fred", "mcp", "ui"}:
        if inp.output_path is not None:
            raw_out = inp.output_path
            dst = raw_out if raw_out.is_absolute() else (ctx.workspace_root / raw_out)
        else:
            raw_stem = (record.name or record.id or "construct").strip()
            safe_stem = re.sub(r"[^A-Za-z0-9_.-]+", "_", raw_stem).strip("._-") or "construct"
            if safe_stem.lower() == "examples":
                safe_stem = "construct"
            dst = ctx.workspace_root / "protocols" / f"{safe_stem}_protocol.{ext}"
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_text(protocol_text, encoding="utf-8", newline="\n")
        saved_path = dst
        try:
            rel_display = dst.resolve().relative_to(ctx.workspace_root.resolve()).as_posix()
        except ValueError:
            rel_display = str(dst)

    summary_msg = (
        f"Saved {inp.protocol_format} cloning protocol for `{record.name or record.id}` "
        f"to `{rel_display}` ({len(protocol_text)} chars)."
        if rel_display is not None
        else f"Exported {inp.protocol_format} cloning protocol for `{record.id}` ({len(protocol_text)} chars)."
    )
    return OutputModel(
        action="export_protocol",
        record_id=record.id,
        record_name=record.name,
        molecule=record.molecule,
        topology=record.topology,
        length=record.current.length,
        sha256=record.current.sha256,
        head_op=record.head_op,
        summary=summary_msg,
        protocol=protocol_text,
        protocol_format=inp.protocol_format,
        output_path=saved_path,
        warnings=warnings,
    )


SPEC: ActionSpec[InputModel, SettingsModel, OutputModel] = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
