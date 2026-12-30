"""Authoritative REBASE + Bio.Restriction commercial enzyme lookup engine (`enzyme_info`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from nuklain.io.dispatch import load_sequence
from nuklain.model import CircularInterval, SequenceRecord, Topology, reverse_complement
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.digest.enzymes import (
    get_merged_rebase_catalog,
    get_rebase_catalog_sha256,
    match_iupac_window,
    scan_restriction_cuts,
)
from nuklain.tools.digest.schema import EnzymeDefinition
from nuklain.tools.enzyme_info.schema import (
    CompatibleEndMatch,
    EnzymeCatalogEntry,
    FlankCheckResult,
    InputModel,
    IsoschizomerEntry,
    OutputModel,
    SettingsModel,
)

_MANIFEST = load_tool_manifest(__file__)


def _to_entry(raw: dict[str, Any], *, cut_positions: list[int] | None = None) -> EnzymeCatalogEntry:
    return EnzymeCatalogEntry(
        name=str(raw["name"]),
        site=str(raw["site"]),
        cut_top=int(raw["cut_top"]),
        cut_bottom=int(raw["cut_bottom"]),
        overhang_type=raw["overhang_type"],
        overhang_seq=str(raw.get("overhang_seq", "")),
        is_type_iis=bool(raw.get("is_type_iis", False)),
        is_common=bool(raw.get("is_common", False)),
        opt_temp_c=int(raw.get("opt_temp_c", 37)),
        heat_inactivatable=bool(raw.get("heat_inactivatable", False)),
        heat_inactivation_temp_c=int(raw.get("heat_inactivation_temp_c", 0)),
        heat_inactivation_min=int(raw.get("heat_inactivation_min", 0)),
        min_5prime_flank_bp=int(raw.get("min_5prime_flank_bp", 2)),
        recommended_clamp_seq=str(raw.get("recommended_clamp_seq", "GCG")),
        rcutsmart_activity_pct=int(raw.get("rcutsmart_activity_pct", 100)),
        dam_blocked=bool(raw.get("dam_blocked", False)),
        dcm_blocked=bool(raw.get("dcm_blocked", False)),
        cpg_blocked=bool(raw.get("cpg_blocked", False)),
        methylation_required=str(raw.get("methylation_required", "")),
        compatible_cohesive_enzymes=list(raw.get("compatible_cohesive_enzymes", [])),
        isoschizomers=list(raw.get("isoschizomers", [])),
        star_activity_notes=str(raw.get("star_activity_notes", "")),
        rebase_notation=str(raw.get("rebase_notation", "")),
        cut_count=len(cut_positions) if cut_positions is not None else None,
        cut_positions=cut_positions if cut_positions is not None else [],
    )


def _site_matches_sequence(seq: str, motif: str) -> bool:
    clean_seq = seq.strip().upper()
    clean_motif = motif.strip().upper()
    if len(clean_seq) != len(clean_motif) or not clean_motif:
        return False
    return match_iupac_window(clean_seq, clean_motif)


def _hybrid_ligation_scar(left_raw: dict[str, Any], right_raw: dict[str, Any]) -> str:
    """Construct the double-stranded ligation junction motif formed by `left_raw` + `right_raw`."""
    l_site = str(left_raw["site"])
    r_site = str(right_raw["site"])
    l_top = int(left_raw["cut_top"])
    l_bot = int(left_raw["cut_bottom"])
    r_top = int(right_raw["cut_top"])
    r_bot = int(right_raw["cut_bottom"])
    if l_top <= 0 and l_bot <= 0:
        left_prefix = ""
    else:
        left_prefix = l_site[: max(0, min(l_top, l_bot))]
    ov = str(left_raw.get("overhang_seq", ""))
    right_suffix = r_site[max(0, max(r_top, r_bot)) :]
    return f"{left_prefix}{ov}{right_suffix}"


_DNA_MOTIF_CHARS = frozenset("ATGCRYSWKMBDHVN")


def _collect_constructs(inp: InputModel, ctx: ActionContext) -> list[SequenceRecord]:
    out: list[SequenceRecord] = []
    if inp.record is not None:
        rec = inp.record
        if inp.topology is not None and inp.topology != rec.topology:
            rec = rec.model_copy(update={"topology": inp.topology})
        out.append(rec)
    for rec in inp.records:
        if inp.topology is not None and inp.topology != rec.topology:
            rec = rec.model_copy(update={"topology": inp.topology})
        out.append(rec)
    if inp.input_path is not None:
        rec = load_sequence(resolve_tool_input_path(inp.input_path, ctx))
        if inp.topology is not None and inp.topology != rec.topology:
            rec = rec.model_copy(update={"topology": inp.topology})
        out.append(rec)
    for path in inp.input_paths:
        rec = load_sequence(resolve_tool_input_path(path, ctx))
        if inp.topology is not None and inp.topology != rec.topology:
            rec = rec.model_copy(update={"topology": inp.topology})
        out.append(rec)
    if inp.sequence is not None:
        cleaned = "".join(inp.sequence.split()).upper()
        if not cleaned:
            raise ValueError("Input `sequence` must be non-empty.")
        out.append(
            SequenceRecord.from_sequence(
                cleaned,
                id="enzyme_info_seq",
                topology=inp.topology or "linear",
            )
        )
    elif not out and inp.action in {"non_cutters", "unique_cutters"} and inp.motif is not None:
        cleaned_motif = "".join(inp.motif.split()).upper().replace("U", "T")
        if cleaned_motif and set(cleaned_motif) <= _DNA_MOTIF_CHARS:
            out.append(
                SequenceRecord.from_sequence(
                    cleaned_motif,
                    id="enzyme_info_seq",
                    topology=inp.topology or "linear",
                )
            )
    return out


def _resolve_query_enzymes(inp: InputModel, by_lower: dict[str, dict[str, Any]]) -> list[dict[str, Any]]:
    names: list[str] = []
    if inp.enzyme:
        names.append(inp.enzyme.strip())
    names.extend(e.strip() for e in inp.enzymes if e.strip())
    if not names:
        raise ValueError(f"Action `{inp.action}` requires `enzyme` or `enzymes`.")
    resolved: list[dict[str, Any]] = []
    seen: set[str] = set()
    for raw_name in names:
        entry = by_lower.get(raw_name.lower())
        if entry is None:
            raise KeyError(f"Unknown restriction enzyme `{raw_name}` in commercial REBASE catalog.")
        canon = str(entry["name"])
        if canon not in seen:
            seen.add(canon)
            resolved.append(entry)
    return resolved


def _cds_intervals(rec: SequenceRecord) -> list[CircularInterval]:
    return [f.to_interval() for f in rec.current.features if f.type.upper() == "CDS"]


def _cut_inside_cds(pos: int, cds_ivs: Sequence[CircularInterval], seq_len: int, topology: Topology) -> bool:
    return any(iv.contains(pos, seq_len, topology) for iv in cds_ivs)


def execute(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> OutputModel:
    """Query the merged Bio.Restriction + REBASE commercial enzyme catalog."""
    full_catalog = get_merged_rebase_catalog(preset="all", workspace_root=ctx.workspace_root)
    preset_catalog = get_merged_rebase_catalog(preset=settings.preset, workspace_root=ctx.workspace_root)
    if settings.common_only:
        preset_catalog = [item for item in preset_catalog if bool(item.get("is_common"))]

    sha = get_rebase_catalog_sha256(workspace_root=ctx.workspace_root)
    by_lower = {str(item["name"]).lower(): item for item in full_catalog}
    warnings: list[str] = []

    enzymes_out: list[EnzymeCatalogEntry] = []
    compat_out: list[CompatibleEndMatch] = []
    iso_out: list[IsoschizomerEntry] = []
    flank_out: list[FlankCheckResult] = []

    if inp.action == "lookup":
        if inp.enzyme or inp.enzymes:
            selected = _resolve_query_enzymes(inp, by_lower)
            enzymes_out = [_to_entry(item) for item in selected[: settings.max_results]]
        else:
            ordered = sorted(preset_catalog, key=lambda item: (not bool(item.get("is_common")), str(item["name"])))
            enzymes_out = [_to_entry(item) for item in ordered[: settings.max_results]]

    elif inp.action == "search_motif":
        overhang_q = (inp.overhang or "").strip().upper().replace("U", "T")
        scar_q = (inp.scar or "").strip().upper().replace("U", "T")
        motif_q = (inp.motif or "").strip().upper().replace("U", "T")
        if not overhang_q and not scar_q and not motif_q:
            raise ValueError("`search_motif` requires `overhang`, `scar`, or `motif`.")

        pool = preset_catalog
        if overhang_q:
            ov_rc = reverse_complement(overhang_q)
            hits = [
                item
                for item in pool
                if str(item.get("overhang_seq", "")).upper() in {overhang_q, ov_rc}
                and item.get("overhang_type") != "blunt"
            ]
            hits.sort(key=lambda item: (not bool(item.get("is_common")), str(item["name"])))
            enzymes_out = [_to_entry(item) for item in hits[: settings.max_results]]
        elif scar_q:
            direct_hits = [
                item
                for item in pool
                if _site_matches_sequence(scar_q, str(item["site"]))
                or scar_q in str(item["site"])
                or str(item["site"]) in scar_q
            ]
            direct_hits.sort(key=lambda item: (not bool(item.get("is_common")), str(item["name"])))
            enzymes_out = [_to_entry(item) for item in direct_hits[: settings.max_results]]

            # Also check common enzyme pairs whose cross-ligation creates `scar_q`
            common_sticky = [
                item
                for item in full_catalog
                if bool(item.get("is_common")) and item.get("overhang_type") != "blunt" and set(str(item.get("overhang_seq", ""))) <= {"A", "C", "G", "T"}
            ]
            seen_pairs: set[tuple[str, str]] = set()
            for left in common_sticky:
                for right in common_sticky:
                    if left["overhang_type"] != right["overhang_type"]:
                        continue
                    l_ov = str(left.get("overhang_seq", ""))
                    r_ov = str(right.get("overhang_seq", ""))
                    if not l_ov or l_ov != reverse_complement(r_ov):
                        continue
                    scar = _hybrid_ligation_scar(left, right)
                    if scar == scar_q or reverse_complement(scar) == scar_q:
                        l_name = str(left["name"])
                        r_name = str(right["name"])
                        pair_key = (l_name, r_name) if l_name <= r_name else (r_name, l_name)
                        if pair_key not in seen_pairs:
                            seen_pairs.add(pair_key)
                            l_site = str(left["site"])
                            r_site = str(right["site"])
                            compat_out.append(
                                CompatibleEndMatch(
                                    enzyme=f"{left['name']} + {right['name']}",
                                    site=f"{l_site} / {r_site}",
                                    overhang_type=left["overhang_type"],
                                    overhang_seq=l_ov,
                                    is_common=True,
                                    hybrid_scar=scar,
                                    destroys_query_site=(l_site not in scar),
                                    destroys_partner_site=(r_site not in scar),
                                    note=f"Cross-ligation of {left['name']} + {right['name']} yields scar {scar}.",
                                )
                            )
        else:
            hits = [
                item
                for item in pool
                if motif_q in str(item["site"])
                or reverse_complement(motif_q) in str(item["site"])
                or motif_q in str(item.get("overhang_seq", ""))
            ]
            hits.sort(key=lambda item: (not bool(item.get("is_common")), str(item["name"])))
            enzymes_out = [_to_entry(item) for item in hits[: settings.max_results]]

    elif inp.action == "compatible_ends":
        query_list = _resolve_query_enzymes(inp, by_lower)
        q_raw = query_list[0]
        enzymes_out = [_to_entry(q_raw)]
        q_name = str(q_raw["name"])
        q_site = str(q_raw["site"])
        q_type = q_raw["overhang_type"]
        q_ov = str(q_raw.get("overhang_seq", ""))

        if q_type == "blunt":
            if not settings.include_blunt_in_compatible:
                warnings.append(
                    f"{q_name} produces blunt ends; all blunt-end enzymes are ligation-compatible (set `include_blunt_in_compatible=true` to list them)."
                )
            else:
                matches = [
                    item for item in preset_catalog if item["overhang_type"] == "blunt" and str(item["name"]) != q_name
                ]
                matches.sort(key=lambda item: (not bool(item.get("is_common")), str(item["name"])))
                for item in matches[: settings.max_results]:
                    compat_out.append(
                        CompatibleEndMatch(
                            enzyme=str(item["name"]),
                            site=str(item["site"]),
                            overhang_type="blunt",
                            overhang_seq="",
                            is_common=bool(item.get("is_common")),
                            hybrid_scar=f"{q_site[: int(q_raw['cut_top'])]}{str(item['site'])[int(item['cut_top']) :]}",
                            destroys_query_site=(str(item["name"]) != q_name),
                            destroys_partner_site=(str(item["name"]) != q_name),
                            note="Blunt-end compatible.",
                        )
                    )
        else:
            q_ov_rc = reverse_complement(q_ov) if set(q_ov) <= {"A", "C", "G", "T"} else ""
            matches = []
            for item in preset_catalog:
                p_name = str(item["name"])
                if p_name == q_name or item["overhang_type"] != q_type:
                    continue
                p_ov = str(item.get("overhang_seq", ""))
                if not p_ov:
                    continue
                if set(q_ov) <= {"A", "C", "G", "T"} and set(p_ov) <= {"A", "C", "G", "T"}:
                    if p_ov in {q_ov, q_ov_rc}:
                        matches.append(item)
                elif p_name in set(q_raw.get("compatible_cohesive_enzymes", [])):
                    matches.append(item)
            matches.sort(key=lambda item: (not bool(item.get("is_common")), str(item["name"])))
            for item in matches[: settings.max_results]:
                p_name = str(item["name"])
                p_site = str(item["site"])
                scar = _hybrid_ligation_scar(q_raw, item) if set(q_ov) <= {"A", "C", "G", "T"} else ""
                destroys_q = bool(scar and not _site_matches_sequence_sub(scar, q_site))
                destroys_p = bool(scar and not _site_matches_sequence_sub(scar, p_site))
                compat_out.append(
                    CompatibleEndMatch(
                        enzyme=p_name,
                        site=p_site,
                        overhang_type=item["overhang_type"],
                        overhang_seq=str(item.get("overhang_seq", "")),
                        is_common=bool(item.get("is_common")),
                        hybrid_scar=scar,
                        destroys_query_site=destroys_q,
                        destroys_partner_site=destroys_p,
                        note=(
                            f"Cross-ligation scar `{scar}` destroys both {q_name} and {p_name} sites."
                            if destroys_q and destroys_p
                            else (
                                f"Cross-ligation scar `{scar}` destroys {q_name} site."
                                if destroys_q
                                else f"Overhang `{q_ov}` compatible."
                            )
                        ),
                    )
                )

    elif inp.action == "isoschizomers":
        query_list = _resolve_query_enzymes(inp, by_lower)
        q_raw = query_list[0]
        enzymes_out = [_to_entry(q_raw)]
        q_name = str(q_raw["name"])
        q_site = str(q_raw["site"])
        q_rc = reverse_complement(q_site)
        q_cut = (int(q_raw["cut_top"]), int(q_raw["cut_bottom"]))

        cand_names = set(q_raw.get("isoschizomers", []))
        for item in full_catalog:
            iname = str(item["name"])
            if iname == q_name:
                continue
            isite = str(item["site"])
            if isite == q_site or isite == q_rc or iname in cand_names:
                rel: str = "equischizomer" if (isite == q_site and (int(item["cut_top"]), int(item["cut_bottom"])) == q_cut) else "neoschizomer"
                iso_out.append(
                    IsoschizomerEntry(
                        name=iname,
                        site=isite,
                        cut_top=int(item["cut_top"]),
                        cut_bottom=int(item["cut_bottom"]),
                        relationship=rel,  # type: ignore[arg-type]
                        overhang_type=item["overhang_type"],
                        opt_temp_c=int(item.get("opt_temp_c", 37)),
                        heat_inactivatable=bool(item.get("heat_inactivatable", False)),
                        heat_inactivation_temp_c=int(item.get("heat_inactivation_temp_c", 0)),
                        dam_blocked=bool(item.get("dam_blocked", False)),
                        dcm_blocked=bool(item.get("dcm_blocked", False)),
                        cpg_blocked=bool(item.get("cpg_blocked", False)),
                        rcutsmart_activity_pct=int(item.get("rcutsmart_activity_pct", 100)),
                        is_common=bool(item.get("is_common", False)),
                    )
                )
        iso_out.sort(key=lambda item: (item.relationship != "equischizomer", not item.is_common, item.name))
        iso_out = iso_out[: settings.max_results]

    elif inp.action in {"non_cutters", "unique_cutters"}:
        constructs = _collect_constructs(inp, ctx)
        if not constructs:
            raise ValueError(f"`{inp.action}` requires at least one construct via `record`, `records`, `input_path`, or `sequence`.")
        enz_defs = [EnzymeDefinition.model_validate(item) for item in preset_catalog]
        raw_by_name = {str(item["name"]): item for item in preset_catalog}

        # Precompute cuts per construct once across catalog
        counts_per_construct: list[dict[str, list[int]]] = []
        cds_per_construct: list[list[CircularInterval]] = []
        for rec in constructs:
            seq = "".join(rec.sequence_str().split()).upper()
            eff_meth = dict(settings.methylation_state)
            if rec.current.methylation:
                for k, v in rec.current.methylation.items():
                    eff_meth[k.lower()] = bool(v)
            cuts, _ = scan_restriction_cuts(seq, rec.topology, enz_defs, eff_meth)
            pos_map: dict[str, list[int]] = {}
            for c in cuts:
                pos_map.setdefault(c.enzyme, []).append(c.top_cut)
            counts_per_construct.append(pos_map)
            cds_per_construct.append(_cds_intervals(rec))

        matched_entries: list[EnzymeCatalogEntry] = []
        for item in preset_catalog:
            ename = str(item["name"])
            all_pos = [cmap.get(ename, []) for cmap in counts_per_construct]
            if inp.action == "non_cutters":
                if all(len(p) == 0 for p in all_pos):
                    matched_entries.append(_to_entry(raw_by_name[ename], cut_positions=[]))
            else:
                if all(len(p) == 1 for p in all_pos):
                    if inp.outside_cds_only:
                        inside_any = any(
                            _cut_inside_cds(p[0], cds_list, rec.current.length, rec.topology)
                            for p, cds_list, rec in zip(all_pos, cds_per_construct, constructs, strict=True)
                        )
                        if inside_any:
                            continue
                    matched_entries.append(_to_entry(raw_by_name[ename], cut_positions=all_pos[0]))

        matched_entries.sort(key=lambda e: (not e.is_common, e.name))
        enzymes_out = matched_entries[: settings.max_results]

    elif inp.action == "flank_check":
        constructs = _collect_constructs(inp, ctx)
        if not constructs:
            selected = _resolve_query_enzymes(inp, by_lower)
            enzymes_out = [_to_entry(item) for item in selected]
            flank_val = inp.flank_bp if inp.flank_bp is not None else 0
            for item in selected:
                req = int(item.get("min_5prime_flank_bp", 2))
                passed = flank_val >= req
                clamp = str(item.get("recommended_clamp_seq", "GCG"))
                flank_out.append(
                    FlankCheckResult(
                        enzyme=str(item["name"]),
                        site_start=flank_val,
                        site_end=flank_val + len(str(item["site"])),
                        flank_left_bp=flank_val,
                        flank_right_bp=flank_val,
                        effective_flank_bp=flank_val,
                        min_5prime_flank_bp=req,
                        passed=passed,
                        recommended_clamp_seq=clamp,
                        note=(
                            f"OK ({flank_val} bp >= {req} bp required)."
                            if passed
                            else f"Too close to DNA end ({flank_val} bp < {req} bp required); prepend 5' clamp `{clamp}`."
                        ),
                    )
                )
        else:
            rec = constructs[0]
            seq = "".join(rec.sequence_str().split()).upper()
            seq_len = len(seq)
            if inp.enzyme or inp.enzymes:
                selected = _resolve_query_enzymes(inp, by_lower)
            else:
                selected = [item for item in preset_catalog if bool(item.get("is_common"))]
            enzymes_out = [_to_entry(item) for item in selected[: settings.max_results]]
            enz_defs = [EnzymeDefinition.model_validate(item) for item in selected]
            raw_map = {str(item["name"]): item for item in selected}
            cuts, _ = scan_restriction_cuts(seq, rec.topology, enz_defs, settings.methylation_state)
            for c in cuts:
                raw_e = raw_map[c.enzyme]
                req = int(raw_e.get("min_5prime_flank_bp", 2))
                clamp = str(raw_e.get("recommended_clamp_seq", "GCG"))
                if rec.topology == "circular":
                    flank_l = seq_len
                    flank_r = seq_len
                    eff_flank = seq_len
                    passed = True
                    note = "Circular construct has no free termini."
                else:
                    flank_l = c.site_start
                    flank_r = max(0, seq_len - c.site_end)
                    eff_flank = min(flank_l, flank_r)
                    passed = eff_flank >= req
                    note = (
                        f"OK ({eff_flank} bp >= {req} bp required)."
                        if passed
                        else f"Low cleavage efficiency ({eff_flank} bp < {req} bp required); add 5' clamp `{clamp}`."
                    )
                flank_out.append(
                    FlankCheckResult(
                        enzyme=c.enzyme,
                        site_start=c.site_start,
                        site_end=c.site_end,
                        flank_left_bp=flank_l,
                        flank_right_bp=flank_r,
                        effective_flank_bp=eff_flank,
                        min_5prime_flank_bp=req,
                        passed=passed,
                        recommended_clamp_seq=clamp,
                        note=note,
                    )
                )

    out = OutputModel(
        action=inp.action,
        catalog_size=len(full_catalog),
        catalog_sha256=sha,
        enzymes=enzymes_out,
        compatible_matches=compat_out,
        isoschizomers=iso_out,
        flank_checks=flank_out,
        warnings=warnings,
    )
    if inp.output_path is not None:
        dst = resolve_tool_output_path(inp.output_path, ctx)
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_text(
            json.dumps(out.model_dump(mode="json"), indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
            newline="\n",
        )
        out = out.model_copy(update={"output_path": dst})
    return out


def _site_matches_sequence_sub(haystack: str, motif: str) -> bool:
    if len(haystack) < len(motif) or not motif:
        return False
    m = len(motif)
    rc_m = reverse_complement(motif)
    for i in range(len(haystack) - m + 1):
        win = haystack[i : i + m]
        if match_iupac_window(win, motif) or match_iupac_window(win, rc_m):
            return True
    return False


SPEC: ActionSpec[InputModel, SettingsModel, OutputModel] = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
