"""Built-in whole-genome / multi-ORF library cloning wizard handler.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Any

import tomli_w

from nuklain.history.dag import record_operation
from nuklain.identity import ATTRIBUTION
from nuklain.model.intervals import CircularInterval, reverse_complement
from nuklain.model.sequence import AncestorRef, Feature, SequenceRecord
from nuklain.pipeline.schema import NKLPLAN_SCHEMA_VERSION, loads_campaign_plan
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.spec import ActionContext
from nuklain.tools.digest.enzymes import (
    resolve_enzymes,
    scan_restriction_cuts,
)
from nuklain.tools.digest.schema import EnzymeDefinition
from nuklain.tools.digest.schema import InputModel as DigestInput
from nuklain.tools.digest.schema import SettingsModel as DigestSettings
from nuklain.tools.digest.tool import execute as digest_execute
from nuklain.tools.gibson.schema import GibsonFragmentSpec
from nuklain.tools.gibson.schema import InputModel as GibsonInput
from nuklain.tools.gibson.schema import SettingsModel as GibsonSettings
from nuklain.tools.gibson.tool import execute as gibson_execute
from nuklain.tools.golden_gate.schema import GoldenGateFragmentSpec
from nuklain.tools.golden_gate.schema import InputModel as GoldenGateInput
from nuklain.tools.golden_gate.schema import SettingsModel as GoldenGateSettings
from nuklain.tools.golden_gate.tool import execute as golden_gate_execute
from nuklain.tools.ligation.schema import InputModel as LigationInput
from nuklain.tools.ligation.schema import LigationFragmentSpec
from nuklain.tools.ligation.schema import SettingsModel as LigationSettings
from nuklain.tools.ligation.tool import execute as ligation_execute
from nuklain.tools.primer_design.thermo import (
    calc_gc_percent,
    load_polymerase_preset,
)
from nuklain.tools.translate.codon_tables import get_genetic_code
from nuklain.wizards.impl._shared import (
    _call_tool,
    _design_anchored_pair,
    _feature_names,
    _linearize_destination_vector,
    _make_table,
    _make_tsv_artifact,
    _match_target_filter,
    _normalize_actor,
    _normalize_tm_settings,
    _plate_geometry,
    _plate_well_coords,
    _resolve_construct,
    _resolve_enzyme_list,
    _translate_dna_codons,
    _unwrap_linear_slice,
    _write_optional_artifact,
)
from nuklain.wizards.modifiers import CdsModifierConfig, apply_cds_modifiers
from nuklain.wizards.schema import (
    WizardDefinition,
    WizardRunRequest,
    WizardRunResult,
    WizardValidationError,
)


def _run_genome_orf_library(
    defn: WizardDefinition,
    request: WizardRunRequest,
    inputs: dict[str, Any],
    settings: dict[str, Any],
    tool_registry: ToolRegistry,
    repo_root: Path,
    preview: bool,
) -> WizardRunResult:
    step_logs: list[dict[str, Any]] = []
    warnings: list[str] = []
    actor = _normalize_actor(request.actor)

    source_rec = _resolve_construct(
        inputs.get("source_construct"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="source_construct",
        fallback_id="source_genome",
    )
    dest_vec = _resolve_construct(
        inputs.get("destination_vector"),
        open_records=request.open_records,
        active_construct_id=request.active_construct_id,
        field_label="destination_vector",
        fallback_id="destination_vector",
    )

    cloning_method = str(inputs.get("cloning_method") or settings.get("cloning_method", "gibson"))
    target_filter = str(inputs.get("target_filter") or "*")
    min_orf_bp = int(inputs.get("min_orf_bp") or 90)
    max_orf_bp = int(inputs.get("max_orf_bp") or 15000)
    if min_orf_bp > max_orf_bp:
        raise WizardValidationError(f"min_orf_bp ({min_orf_bp}) cannot exceed max_orf_bp ({max_orf_bp}).")

    plate_fmt = 384 if str(inputs.get("plate_format") or settings.get("plate_format", "96")) == "384" else 96
    genetic_code = int(settings.get("genetic_code", 11))
    min_overlap_bp = int(settings.get("min_overlap_bp", 20))
    gg_enzyme = str(settings.get("golden_gate_enzyme", "BsaI"))
    max_constructs = int(settings.get("max_constructs", 1000))
    max_tm_delta = float(settings.get("max_tm_delta", 5.0))

    polymerase, tm_method, salt_corr, target_tm, min_len, max_len, max_hp_tm, min_dimer_dg = (
        _normalize_tm_settings(settings)
    )
    preset = load_polymerase_preset(polymerase, workspace_root=repo_root)

    mod_cfg = CdsModifierConfig(
        keep_native=bool(settings.get("keep_native", True)),
        normalize_alt_start_to_atg=bool(inputs.get("normalize_alt_start_to_atg", False)),
        strip_start_codon=bool(inputs.get("strip_start_codon", False)),
        strip_stop_codon=bool(inputs.get("strip_stop_codon", False)),
        n_terminal_trim_codons=int(settings.get("n_terminal_trim_codons", 0)),
        five_prime_adapter=str(inputs.get("n_terminal_adapter") or ""),
        three_prime_adapter=str(settings.get("three_prime_adapter") or ""),
        extra_hooks=list(settings.get("extra_hooks") or []),
    )

    src_seq = source_rec.sequence_str().upper().replace("U", "T")
    src_len = len(src_seq)

    cds_features = [f for f in source_rec.current.features if f.type.upper() == "CDS"]
    if not cds_features:
        tr_out = _call_tool(
            "translate",
            {"record": source_rec, "mode": "orf"},
            settings_overrides={"genetic_code": genetic_code, "min_orf_aa": max(10, min_orf_bp // 3)},
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id="discover_orfs",
        ).output
        cds_features = [
            Feature(
                id=entry.id,
                label=entry.label,
                type="CDS",
                start=entry.start,
                end=entry.end,
                strand=entry.strand,
            )
            for entry in tr_out.results
        ]
        if cds_features:
            warnings.append(
                f"No annotated CDS features on '{source_rec.id}'; auto-discovered {len(cds_features)} ORF(s) via translate."
            )

    filtered_cds: list[Feature] = []
    for feat in cds_features:
        feat_len = CircularInterval(start=feat.start, end=feat.end, strand=feat.strand).length(
            src_len, source_rec.topology
        )
        if min_orf_bp <= feat_len <= max_orf_bp and _match_target_filter(feat, target_filter):
            filtered_cds.append(feat)

    if not filtered_cds:
        raise WizardValidationError(
            f"No CDS/ORFs matched filter '{target_filter}' within length [{min_orf_bp}, {max_orf_bp}] bp."
        )

    pilot_target = (request.pilot_target or str(inputs.get("pilot_target") or "")).strip() or None
    is_pilot = preview or request.mode in {"pilot_one", "preview"}

    if pilot_target is not None:
        pilot_feat = next(
            (
                f
                for f in filtered_cds
                if any(n.lower() == pilot_target.lower() for n in _feature_names(f))
            ),
            None,
        )
        if pilot_feat is None:
            pilot_feat = next(
                (
                    f
                    for f in cds_features
                    if any(n.lower() == pilot_target.lower() for n in _feature_names(f))
                ),
                None,
            )
            if pilot_feat is None:
                raise WizardValidationError(
                    f"pilot_target '{pilot_target}' not found among CDS features of '{source_rec.id}'."
                )
            warnings.append(
                f"pilot_target '{pilot_target}' lies outside active target_filter/size bounds; piloting explicitly."
            )
    else:
        pilot_feat = filtered_cds[0]

    if not is_pilot and len(filtered_cds) > max_constructs:
        warnings.append(
            f"Matched {len(filtered_cds)} ORFs; capped execution at max_constructs={max_constructs}."
        )
        selected_orfs = filtered_cds[:max_constructs]
    elif is_pilot:
        selected_orfs = [pilot_feat]
    else:
        selected_orfs = filtered_cds

    lin_vec, vec_left_end, vec_right_end, vec_enz_defs, vec_warns = _linearize_destination_vector(
        dest_vec,
        cloning_method=cloning_method,
        vec_enzymes_raw=inputs.get("vector_enzymes"),
        gg_enzyme=gg_enzyme,
        tool_registry=tool_registry,
        repo_root=repo_root,
        step_logs=step_logs,
        actor=actor,
    )
    warnings.extend(vec_warns)
    lin_vec_seq = lin_vec.sequence_str().upper()

    if cloning_method == "gibson" and len(lin_vec_seq) < min_overlap_bp:
        raise WizardValidationError(
            f"Linearized vector '{lin_vec.id}' ({len(lin_vec_seq)} bp) is shorter than min_overlap_bp={min_overlap_bp}."
        )

    # Precompute vector overhangs for Golden Gate / Restriction Ligation
    gg_enz_def: EnzymeDefinition | None = None
    gg_left_oh = ""
    gg_right_oh = ""
    gg_fwd_tail_prefix = ""
    gg_rev_tail_prefix = ""
    lig_enz_l: EnzymeDefinition | None = None
    lig_enz_r: EnzymeDefinition | None = None
    lig_enz_names: list[str] = []

    if cloning_method == "golden_gate":
        gg_enz_def = vec_enz_defs[0]
        if vec_left_end is None or vec_right_end is None:
            raise WizardValidationError("Golden Gate vector digest failed to expose sticky ends.")
        gg_left_oh = reverse_complement(vec_right_end.overhang_seq)
        gg_right_oh = vec_left_end.overhang_seq
        spacer_len = max(1, gg_enz_def.cut_top - len(gg_enz_def.site))
        spacer = "A" * spacer_len
        gg_fwd_tail_prefix = f"GACT{gg_enz_def.site}{spacer}{gg_left_oh}"
        gg_rev_tail_prefix = f"GACT{gg_enz_def.site}{spacer}{reverse_complement(gg_right_oh)}"
    elif cloning_method == "restriction_ligation":
        if vec_left_end is None or vec_right_end is None:
            raise WizardValidationError("Restriction digest failed to expose vector terminal ends.")
        enz_l_name = vec_right_end.enzyme or vec_enz_defs[0].name
        enz_r_name = vec_left_end.enzyme or vec_enz_defs[-1].name
        resolved_pair = resolve_enzymes([enz_l_name, enz_r_name], workspace_root=repo_root)
        lig_enz_l, lig_enz_r = resolved_pair[0], resolved_pair[1]
        lig_enz_names = list(dict.fromkeys([lig_enz_l.name, lig_enz_r.name]))

    # Common enzymes to flag as internal cut alerts if Gibson is used or active enzymes if GG/RL
    if cloning_method == "golden_gate" and gg_enz_def is not None:
        alert_enzymes = [gg_enz_def]
    elif cloning_method == "restriction_ligation" and lig_enz_l and lig_enz_r:
        alert_enzymes = [lig_enz_l, lig_enz_r] if lig_enz_l.name != lig_enz_r.name else [lig_enz_l]
    else:
        alert_enzymes = vec_enz_defs

    out_dir_val = request.out_dir or (str(inputs.get("out_dir") or "").strip() or None)
    ctx = ActionContext(workspace_root=repo_root, surface="python")
    n_terminal_trim = int(settings.get("n_terminal_trim_codons", 0))
    check_table = get_genetic_code(genetic_code)
    _ = check_table

    # Detect optional upstream N-terminal vector fusion tag near 3' end of linearized vector
    upstream_tag_feat: Feature | None = None
    for vf in lin_vec.current.features:
        if vf.type.upper() == "CDS" and vf.strand == 1 and (len(lin_vec_seq) - vf.end) <= 60:
            upstream_tag_feat = vf
            break

    built_constructs: list[dict[str, Any]] = []
    construct_qc_rows: list[dict[str, Any]] = []
    primer_order_rows: list[dict[str, Any]] = []
    wells: list[dict[str, Any]] = []
    pass_count = 0
    warn_count = 0
    fail_count = 0
    in_frame_count = 0
    oligo_idx = 0
    pilot_report_payload: dict[str, Any] | None = None

    for idx, cds in enumerate(selected_orfs):
        orf_label = cds.label or str(cds.qualifiers.get("gene") or cds.id) or f"orf_{idx + 1}"
        safe_orf = re.sub(r"[^A-Za-z0-9_.-]+", "_", orf_label)
        cname = f"{dest_vec.id}_{safe_orf}"

        raw_cds = CircularInterval(start=cds.start, end=cds.end, strand=cds.strand).extract(
            src_seq, source_rec.topology, orient_by_strand=True
        )
        mod_dna, mod_notes = apply_cds_modifiers(raw_cds, cds, mod_cfg)

        # Determine exact template binding anchor offsets on `raw_cds`
        f_offset = 0
        f_prefix_mod = mod_cfg.five_prime_adapter
        if mod_cfg.strip_start_codon and len(raw_cds) >= 6 and len(raw_cds) % 3 == 0 and raw_cds[:3] in {"ATG", "GTG", "TTG", "CTG"}:
            f_offset += 3
        elif (
            mod_cfg.normalize_alt_start_to_atg
            and not mod_cfg.strip_start_codon
            and len(raw_cds) >= 6
            and len(raw_cds) % 3 == 0
            and raw_cds[:3] in {"GTG", "TTG", "CTG"}
        ):
            f_offset += 3
            f_prefix_mod = f"{f_prefix_mod}ATG"
        f_offset += 3 * n_terminal_trim
        if f_offset >= len(raw_cds) - 12:
            f_offset = 0

        r_end = len(raw_cds)
        if mod_cfg.strip_stop_codon and len(raw_cds) >= 6 and len(raw_cds) % 3 == 0 and raw_cds[-3:] in {"TAA", "TAG", "TGA"}:
            r_end -= 3
        if r_end - f_offset < 12:
            r_end = len(raw_cds)

        f_window = raw_cds[f_offset : min(r_end, f_offset + max_len + 6)]
        r_window = raw_cds[max(f_offset, r_end - max_len - 6) : r_end]

        if cloning_method == "gibson":
            fwd_tail = f"{lin_vec_seq[-min_overlap_bp:]}{f_prefix_mod}"
            rev_tail = reverse_complement(f"{mod_cfg.three_prime_adapter}{lin_vec_seq[:min_overlap_bp]}")
        elif cloning_method == "golden_gate":
            fwd_tail = f"{gg_fwd_tail_prefix}{f_prefix_mod}"
            rev_tail = f"{gg_rev_tail_prefix}{reverse_complement(mod_cfg.three_prime_adapter)}"
        else:
            assert lig_enz_l is not None and lig_enz_r is not None
            fwd_tail = f"GACT{lig_enz_l.site}{f_prefix_mod}"
            rev_tail = f"GACT{reverse_complement(lig_enz_r.site)}{reverse_complement(mod_cfg.three_prime_adapter)}"

        fwd_p, rev_p, tm_delta, het_dg = _design_anchored_pair(
            f_window,
            r_window,
            fwd_tail=fwd_tail,
            rev_tail=rev_tail,
            target_tm=target_tm,
            preset=preset,
            tm_method=tm_method,
            salt_correction=salt_corr,
            min_len=min_len,
            max_len=max_len,
            max_hairpin_tm=max_hp_tm,
            min_dimer_dg=min_dimer_dg,
        )

        internal_cut_notes: list[str] = []
        if alert_enzymes:
            int_cuts, _ = scan_restriction_cuts(mod_dna, "linear", alert_enzymes, {})
            for ic in int_cuts:
                internal_cut_notes.append(
                    f"Internal {ic.enzyme} site inside '{orf_label}' at +{ic.site_start} bp"
                )

        # Assemble construct deterministically
        assembled_rec: SequenceRecord | None = None
        assembly_error: str | None = None
        core_ins_start = len(lin_vec_seq)
        core_ins_end = len(lin_vec_seq) + len(mod_dna)

        try:
            if cloning_method == "gibson":
                amp_seq = f"{lin_vec_seq[-min_overlap_bp:]}{mod_dna}{lin_vec_seq[:min_overlap_bp]}"
                amp_rec = SequenceRecord.from_sequence(
                    amp_seq,
                    id=f"{safe_orf}_amp",
                    name=f"{orf_label} PCR amplicon",
                    topology="linear",
                    features=[
                        Feature(
                            id=safe_orf,
                            label=orf_label,
                            type="CDS",
                            start=min_overlap_bp,
                            end=min_overlap_bp + len(mod_dna),
                            strand=1,
                            qualifiers=dict(cds.qualifiers),
                        )
                    ],
                )
                if is_pilot:
                    # Verify real PCR step on synthetic template carrying modified ORF in pilot mode
                    pcr_res = _call_tool(
                        "pcr",
                        {
                            "record": SequenceRecord.from_sequence(raw_cds, id=f"{safe_orf}_tpl", topology="linear"),
                            "fwd_primer": fwd_p["sequence"],
                            "rev_primer": rev_p["sequence"],
                            "product_id": f"{safe_orf}_pcr",
                            "actor": actor,
                        },
                        settings_overrides={"polymerase": polymerase, "min_3prime_match": min(12, min_len)},
                        tool_registry=tool_registry,
                        repo_root=repo_root,
                        step_logs=step_logs,
                        step_id="pilot_pcr_amplify",
                    ).output
                    if pcr_res.record is not None:
                        amp_rec = SequenceRecord.from_sequence(
                            pcr_res.record.sequence_str(),
                            id=f"{safe_orf}_amp",
                            name=f"{orf_label} PCR amplicon",
                            topology="linear",
                            features=amp_rec.current.features,
                        )
                if not is_pilot and len(selected_orfs) > 32:
                    vec_feats = [
                        f.model_copy(deep=True)
                        for f in lin_vec.current.features
                        if f.start <= f.end
                    ]
                    ins_feat = Feature(
                        id=safe_orf,
                        label=orf_label,
                        type="CDS",
                        start=len(lin_vec_seq),
                        end=len(lin_vec_seq) + len(mod_dna),
                        strand=1,
                        qualifiers=dict(cds.qualifiers),
                    )
                    base_asm = SequenceRecord.from_sequence(
                        lin_vec_seq + mod_dna,
                        id=cname,
                        name=cname,
                        topology="circular",
                        features=[*vec_feats, ins_feat],
                    )
                    assembled_rec = record_operation(
                        base_asm,
                        tool="gibson",
                        actor=actor,
                        params={
                            "method": "gibson",
                            "overlap_bp": min_overlap_bp,
                            "vector_id": lin_vec.id,
                            "insert_id": amp_rec.id,
                        },
                        parents=[lin_vec.id, amp_rec.id],
                        ancestors={
                            lin_vec.id: AncestorRef(
                                name=lin_vec.name or lin_vec.id,
                                topology=lin_vec.topology,
                                length=len(lin_vec_seq),
                                origin=f"vector:{lin_vec.id}",
                            ),
                            amp_rec.id: AncestorRef(
                                name=amp_rec.name or amp_rec.id,
                                topology=amp_rec.topology,
                                length=len(amp_seq),
                                origin=f"amplicon:{safe_orf}",
                            ),
                        },
                    )
                    core_ins_start = len(lin_vec_seq)
                    core_ins_end = len(lin_vec_seq) + len(mod_dna)
                else:
                    g_out = gibson_execute(
                        GibsonInput(
                            fragments=[GibsonFragmentSpec(record=lin_vec), GibsonFragmentSpec(record=amp_rec)],
                            product_id=cname,
                            product_name=cname,
                            actor=actor,
                        ),
                        GibsonSettings(
                            min_overlap_bp=min_overlap_bp,
                            max_overlap_bp=max(min_overlap_bp, 80),
                            circular_output=True,
                            allow_flip=False,
                            design_primers=False,
                            inherit_features=True,
                        ),
                        ctx,
                    )
                    assembled_rec = g_out.record
                    gib_pl = next((p for p in g_out.placements if p.input_index == 1), g_out.placements[-1])
                    core_ins_start = (gib_pl.assembled_start + min_overlap_bp) % g_out.length_bp
                    core_ins_end = (core_ins_start + len(mod_dna)) % g_out.length_bp or g_out.length_bp
            elif cloning_method == "golden_gate":
                assert gg_enz_def is not None
                amp_seq = f"{gg_fwd_tail_prefix}{mod_dna}{reverse_complement(gg_rev_tail_prefix)}"
                amp_rec = SequenceRecord.from_sequence(
                    amp_seq,
                    id=f"{safe_orf}_gg",
                    topology="linear",
                    features=[
                        Feature(
                            id=safe_orf,
                            label=orf_label,
                            type="CDS",
                            start=len(gg_fwd_tail_prefix),
                            end=len(gg_fwd_tail_prefix) + len(mod_dna),
                            strand=1,
                            qualifiers=dict(cds.qualifiers),
                        )
                    ],
                )
                gg_out = golden_gate_execute(
                    GoldenGateInput(
                        fragments=[
                            GoldenGateFragmentSpec(
                                record=lin_vec,
                                left_end=vec_left_end,
                                right_end=vec_right_end,
                            ),
                            GoldenGateFragmentSpec(record=amp_rec),
                        ],
                        product_id=cname,
                        product_name=cname,
                        actor=actor,
                    ),
                    GoldenGateSettings(
                        enzyme=gg_enz_def.name,
                        circular_only=True,
                        allow_flip=False,
                        min_fidelity=0.0,
                        suggest_domestication=True,
                        require_domesticated=False,
                        genetic_code=genetic_code,
                    ),
                    ctx,
                )
                assembled_rec = gg_out.record
                gg_pl = next((p for p in gg_out.placements if p.input_index == 1), gg_out.placements[-1])
                core_ins_start = (gg_pl.assembled_start + len(gg_left_oh)) % gg_out.length_bp
                core_ins_end = (core_ins_start + len(mod_dna)) % gg_out.length_bp or gg_out.length_bp
            else:
                assert lig_enz_l is not None and lig_enz_r is not None
                amp_seq = f"GACT{lig_enz_l.site}{mod_dna}{lig_enz_r.site}AGTC"
                amp_rec = SequenceRecord.from_sequence(
                    amp_seq,
                    id=f"{safe_orf}_rl",
                    topology="linear",
                    features=[
                        Feature(
                            id=safe_orf,
                            label=orf_label,
                            type="CDS",
                            start=4 + len(lig_enz_l.site),
                            end=4 + len(lig_enz_l.site) + len(mod_dna),
                            strand=1,
                            qualifiers=dict(cds.qualifiers),
                        )
                    ],
                )
                ins_dig = digest_execute(
                    DigestInput(record=amp_rec, enzymes=lig_enz_names, actor=actor),
                    DigestSettings(sort_by="size", inherit_features=True),
                    ctx,
                )
                ifrag = ins_dig.fragments[0]
                lig_out = ligation_execute(
                    LigationInput(
                        fragments=[
                            LigationFragmentSpec(
                                record=lin_vec,
                                left_end=vec_left_end,
                                right_end=vec_right_end,
                            ),
                            LigationFragmentSpec(
                                record=ifrag.record,
                                left_end=ifrag.left_end,
                                right_end=ifrag.right_end,
                            ),
                        ],
                        product_id=cname,
                        product_name=cname,
                        actor=actor,
                    ),
                    LigationSettings(circular_only=True, allow_flip=False, inherit_features=True),
                    ctx,
                )
                assembled_rec = lig_out.record
                lig_pl = next((p for p in lig_out.placements if p.source_index == 1), lig_out.placements[-1])
                ov_l = len(ifrag.left_end.overhang_seq) if ifrag.left_end.overhang_type != "blunt" else 0
                core_ins_start = (lig_pl.start + ov_l) % lig_out.length
                core_ins_end = (core_ins_start + len(mod_dna)) % lig_out.length or lig_out.length
        except Exception as exc:
            assembly_error = str(exc)
            assembled_rec = SequenceRecord.from_sequence(
                lin_vec_seq + mod_dna,
                id=cname,
                name=cname,
                topology="circular",
            )

        assert assembled_rec is not None
        asm_seq = assembled_rec.sequence_str()
        asm_len = len(asm_seq)

        # Compute 5' & 3' fusion junction DNA + AA translations and reading-frame QC
        up_dna = _unwrap_linear_slice(asm_seq, assembled_rec.topology, core_ins_start - 15, core_ins_start)
        ins_5p_dna = mod_dna[:15]
        ins_3p_dna = mod_dna[-15:]
        dn_dna = _unwrap_linear_slice(asm_seq, assembled_rec.topology, core_ins_end, core_ins_end + 15)

        orf_aa, internal_stops = _translate_dna_codons(mod_dna, genetic_code)
        five_p_junc_dna = f"{up_dna}|{ins_5p_dna}"
        three_p_junc_dna = f"{ins_3p_dna}|{dn_dna}"

        # Frame-aligned fusion junction translation (aligning upstream vector bases in codon multiples)
        up_aligned_len = (len(up_dna) // 3) * 3
        up_aa, _ = _translate_dna_codons(up_dna[-up_aligned_len:], genetic_code)
        ins_5p_aa, _ = _translate_dna_codons(mod_dna[: (min(len(mod_dna), 18) // 3) * 3], genetic_code)
        five_p_junc_aa = f"{up_aa}|{ins_5p_aa}"

        dn_aligned_len = (len(dn_dna) // 3) * 3
        ins_3p_codon_len = (min(len(mod_dna), 15) // 3) * 3
        ins_3p_aa, _ = _translate_dna_codons(mod_dna[-ins_3p_codon_len:] if ins_3p_codon_len else "", genetic_code)
        dn_aa, _ = _translate_dna_codons(dn_dna[:dn_aligned_len], genetic_code)
        three_p_junc_aa = f"{ins_3p_aa}|{dn_aa}"

        tag_frame_ok = True
        if upstream_tag_feat is not None:
            asm_tag = next(
                (
                    vf
                    for vf in assembled_rec.current.features
                    if vf.id == upstream_tag_feat.id
                    or (vf.label == upstream_tag_feat.label and vf.type.upper() == "CDS")
                ),
                None,
            )
            if asm_tag is not None:
                tag_offset = (core_ins_start - asm_tag.start) % max(1, asm_len)
            else:
                tag_offset = len(lin_vec_seq) - upstream_tag_feat.start
            tag_frame_ok = (tag_offset % 3) == 0

        codon_aligned = (len(mod_dna) % 3) == 0
        in_frame_ok = assembly_error is None and codon_aligned and internal_stops == 0 and tag_frame_ok
        if in_frame_ok:
            in_frame_count += 1

        orf_warnings: list[str] = list(internal_cut_notes)
        if assembly_error:
            orf_warnings.append(f"Assembly failed: {assembly_error}")
        if not codon_aligned:
            orf_warnings.append(f"Modified ORF length ({len(mod_dna)} bp) is not a multiple of 3.")
        if internal_stops > 0:
            orf_warnings.append(f"Detected {internal_stops} internal stop codon(s) in '{orf_label}'.")
        if not tag_frame_ok:
            orf_warnings.append(f"Fusion frame mismatch relative to upstream vector tag '{upstream_tag_feat.label}'.")  # type: ignore[union-attr]
        if tm_delta > max_tm_delta:
            orf_warnings.append(f"Primer Tm delta {tm_delta:.2f} C > {max_tm_delta:.1f} C")
        max_tail = max(len(fwd_tail), len(rev_tail))
        eff_min_het = min_dimer_dg - (max(4.5, 0.38 * max_tail) if max_tail else 0.0)
        if not fwd_p["qc_ok"] or not rev_p["qc_ok"] or het_dg < eff_min_het:
            orf_warnings.append("Primer hairpin/dimer QC threshold warning.")

        if assembly_error is not None or not codon_aligned:
            well_status = "fail"
            score = 25.0
            fail_count += 1
        elif orf_warnings:
            well_status = "warning"
            score = max(55.0, 95.0 - 10.0 * len(orf_warnings))
            warn_count += 1
        else:
            well_status = "pass"
            score = 100.0
            pass_count += 1

        if is_pilot or len(built_constructs) < max_constructs:
            built_constructs.append(assembled_rec.model_dump(mode="json"))

        c_plate_num, c_plate_name, c_well_id, c_row, c_col = _plate_well_coords(idx, plate_fmt)
        wells.append(
            {
                "plate": c_plate_num,
                "plate_name": c_plate_name,
                "well": c_well_id,
                "row": c_row,
                "col": c_col,
                "construct_name": cname,
                "orf_id": orf_label,
                "length_bp": asm_len,
                "gc_pct": round(calc_gc_percent(asm_seq), 2),
                "in_frame_ok": in_frame_ok,
                "internal_cuts": len(internal_cut_notes),
                "score": round(score, 2),
                "status": well_status,
                "modifications": "; ".join(mod_notes),
            }
        )
        construct_qc_rows.append(
            {
                "Plate": c_plate_name,
                "Well": c_well_id,
                "Construct_ID": cname,
                "ORF_ID": orf_label,
                "Status": well_status.upper(),
                "Length_bp": asm_len,
                "Modified_ORF_bp": len(mod_dna),
                "In_Frame_OK": in_frame_ok,
                "Internal_Cuts": len(internal_cut_notes),
                "Primer_Tm_Delta": tm_delta,
                "Modifications": "; ".join(mod_notes),
                "Warnings": "; ".join(orf_warnings),
            }
        )

        for dir_label, p_info in (("forward", fwd_p), ("reverse", rev_p)):
            _, o_plate_name, o_well_id, _, _ = _plate_well_coords(oligo_idx, plate_fmt)
            oligo_idx += 1
            suffix = "F" if dir_label == "forward" else "R"
            primer_order_rows.append(
                {
                    "Plate": o_plate_name,
                    "Well": o_well_id,
                    "Oligo_Name": f"{safe_orf}_{suffix}",
                    "Construct_ID": cname,
                    "Direction": dir_label,
                    "Sequence_5_to_3": p_info["sequence"],
                    "Length": p_info["length_bp"],
                    "Binding_Tm": p_info["binding_tm_c"],
                    "Full_Tm": p_info["full_tm_c"],
                    "Hairpin_Tm": p_info["hairpin_tm_c"],
                    "Dimer_dG": min(p_info["homodimer_dg"], het_dg),
                    "QC_Status": "PASS" if p_info["qc_ok"] else "WARN",
                }
            )

        if is_pilot:
            if orf_warnings:
                warnings.extend(orf_warnings)
            pilot_report_payload = {
                "pilot_target": orf_label,
                "source_locus": {
                    "start": cds.start,
                    "end": cds.end,
                    "strand": cds.strand,
                    "raw_length_bp": len(raw_cds),
                    "modified_length_bp": len(mod_dna),
                },
                "cloning_method": cloning_method,
                "modifications": mod_notes,
                "assembled_construct_id": cname,
                "assembled_length_bp": asm_len,
                "five_prime_junction_dna": five_p_junc_dna,
                "five_prime_junction_aa": five_p_junc_aa,
                "three_prime_junction_dna": three_p_junc_dna,
                "three_prime_junction_aa": three_p_junc_aa,
                "orf_aa_length": len(orf_aa),
                "orf_aa_preview": orf_aa[:30],
                "in_frame_ok": in_frame_ok,
                "internal_stops": internal_stops,
                "primers": {
                    "forward": fwd_p,
                    "reverse": rev_p,
                    "tm_delta_c": tm_delta,
                    "heterodimer_dg": het_dg,
                },
                "internal_cut_warnings": internal_cut_notes,
                "total_matched_orfs": len(filtered_cds),
            }

    if not is_pilot and (warn_count > 0 or fail_count > 0):
        warnings.append(
            f"Library QC summary across {len(selected_orfs)} ORF(s): {pass_count} pass, {warn_count} warning, {fail_count} fail."
        )

    step_logs.append(
        {
            "step_id": "pilot_clone_orf" if is_pilot else "batch_clone_orfs",
            "tool": cloning_method,
            "status": "warning" if warnings else "ok",
            "processed_orfs": len(selected_orfs),
        }
    )

    if is_pilot:
        assert pilot_report_payload is not None
        p_fwd = pilot_report_payload["primers"]["forward"]
        p_rev = pilot_report_payload["primers"]["reverse"]
        pilot_primer_rows = [
            {"role": "Forward", **p_fwd},
            {"role": "Reverse", **p_rev},
        ]
        junction_rows = [
            {
                "orf_id": pilot_report_payload["pilot_target"],
                "five_prime_dna": pilot_report_payload["five_prime_junction_dna"],
                "five_prime_aa": pilot_report_payload["five_prime_junction_aa"],
                "three_prime_dna": pilot_report_payload["three_prime_junction_dna"],
                "three_prime_aa": pilot_report_payload["three_prime_junction_aa"],
                "in_frame_ok": pilot_report_payload["in_frame_ok"],
                "internal_stops": pilot_report_payload["internal_stops"],
                "modifications": "; ".join(pilot_report_payload["modifications"]),
            }
        ]
        return WizardRunResult(
            wizard_id=defn.manifest.wizard_id,
            status="warning" if warnings else "ok",
            summary=(
                f"Piloted '{pilot_report_payload['pilot_target']}' into '{dest_vec.id}' via "
                f"{cloning_method} ({pilot_report_payload['assembled_length_bp']} bp, "
                f"in_frame={pilot_report_payload['in_frame_ok']}); {len(filtered_cds)} total ORF(s) ready to scale."
            ),
            inputs=dict(inputs),
            settings_used=dict(settings),
            constructs=built_constructs,
            tables=[
                _make_table("pilot_primers", "Pilot Cloning Primers", list(pilot_primer_rows[0].keys()), pilot_primer_rows),
                _make_table("pilot_junctions", "5'/3' Fusion Junction Translation", list(junction_rows[0].keys()), junction_rows),
            ],
            pilot_report=pilot_report_payload,
            metrics={
                "mode": request.mode,
                "preview": preview,
                "total_matched_orfs": len(filtered_cds),
                "processed_orfs": 1,
                "in_frame_ok": pilot_report_payload["in_frame_ok"],
                "tm_delta_c": pilot_report_payload["primers"]["tm_delta_c"],
                "warnings": warnings,
            },
            step_logs=step_logs,
        )

    # Batch / run mode outputs
    rows_letters, cols_nums = _plate_geometry(plate_fmt)
    construct_plate_count = math.ceil(len(wells) / plate_fmt) if wells else 0
    oligo_plate_count = math.ceil(len(primer_order_rows) / plate_fmt) if primer_order_rows else 0
    plate_heatmap = {
        "plate_format": plate_fmt,
        "plate_count": construct_plate_count,
        "rows": rows_letters,
        "cols": cols_nums,
        "wells": wells,
    }

    batch_summary = {
        "total_matched_orfs": len(filtered_cds),
        "processed_orfs": len(selected_orfs),
        "total_constructs": len(construct_qc_rows),
        "passed_count": pass_count,
        "warning_count": warn_count,
        "failed_count": fail_count,
        "in_frame_count": in_frame_count,
        "cloning_method": cloning_method,
        "plate_format": plate_fmt,
        "construct_plates": construct_plate_count,
        "construct_plate_names": [f"Plate_{p:02d}" for p in range(1, construct_plate_count + 1)],
        "oligo_count": len(primer_order_rows),
        "oligo_plates": oligo_plate_count,
        "oligo_plate_names": [f"Plate_{p:02d}" for p in range(1, oligo_plate_count + 1)],
        "modifiers": mod_cfg.model_dump(mode="json"),
    }

    artifacts: list[dict[str, Any]] = []
    if out_dir_val:
        primer_cols = list(primer_order_rows[0].keys()) if primer_order_rows else []
        qc_cols = list(construct_qc_rows[0].keys()) if construct_qc_rows else []
        artifacts.append(
            _make_tsv_artifact(
                "primers_order_tsv",
                "Plate-Partitioned Oligo Order Sheet (primers_order.tsv)",
                "primers_order.tsv",
                primer_cols,
                primer_order_rows,
                out_dir=out_dir_val,
                preview=preview,
            )
        )
        artifacts.append(
            _make_tsv_artifact(
                "constructs_qc_tsv",
                "ORF Library Construct QC Table (constructs_qc.tsv)",
                "constructs_qc.tsv",
                qc_cols,
                construct_qc_rows,
                out_dir=out_dir_val,
                preview=preview,
            )
        )
        safe_src = re.sub(r"[^A-Za-z0-9_.-]+", "_", source_rec.id)
        plan_method = "ligation" if cloning_method == "restriction_ligation" else cloning_method
        vec_enz_list = _resolve_enzyme_list(inputs.get("vector_enzymes"), "vector_enzymes") if inputs.get("vector_enzymes") else []
        backbone_prep_dict: dict[str, Any] = (
            {"method": "digest", "enzymes": vec_enz_list}
            if vec_enz_list
            else {"method": "cut_coords", "cut_start": 0}
        )
        assembly_dict: dict[str, Any] = {
            "method": plan_method,
            "overlap_bp": min_overlap_bp,
            "enzyme": gg_enzyme,
            "design_primers": True,
            "circular_output": True,
        }
        if plan_method == "ligation" and lig_enz_l is not None and lig_enz_r is not None:
            assembly_dict["left_enzyme"] = lig_enz_l.name
            assembly_dict["right_enzyme"] = lig_enz_r.name
        plan_payload: dict[str, Any] = {
            "schema": NKLPLAN_SCHEMA_VERSION,
            "campaign_name": f"{safe_src}_orf_library",
            "seed": 0,
            "workers": 1,
            "inputs": {
                "backbone": f"{dest_vec.id}.nkl",
                "inserts": f"{safe_src}_orfs.fa",
                "insert_ids": [r["ORF_ID"] for r in construct_qc_rows],
            },
            "backbone_prep": backbone_prep_dict,
            "assembly": assembly_dict,
            "primer_settings": {
                "polymerase": polymerase,
                "target_tm": target_tm,
                "tm_method": tm_method,
                "salt_correction": salt_corr if salt_corr in {"owczarzy2004", "owczarzy2008", "santalucia1998"} else "owczarzy2008",
                "min_len": min_len,
                "max_len": max_len,
                "max_hairpin_tm": max_hp_tm,
                "min_dimer_dg": min_dimer_dg,
                "plate_format": str(plate_fmt),
            },
            "outputs": {
                "dir": "campaign_out",
                "formats": ["nkl", "dna", "gb"],
                "export_primers_tsv": True,
                "export_qc_tsv": True,
                "export_summary_report": True,
            },
        }
        plan_toml = f"# NuklAIn Campaign Plan generated by genome_orf_library\n# {ATTRIBUTION}\n\n" + tomli_w.dumps(plan_payload)
        loads_campaign_plan(plan_toml)
        artifacts.append(
            _write_optional_artifact(
                "campaign_plan_toml",
                "Validated Campaign Plan (.nklplan.toml)",
                "report",
                f"{safe_src}_library.nklplan.toml",
                plan_toml,
                out_dir=out_dir_val,
                preview=preview,
            )
        )

    return WizardRunResult(
        wizard_id=defn.manifest.wizard_id,
        status="warning" if warnings else "ok",
        summary=(
            f"Cloned {len(selected_orfs)} ORF(s) from '{source_rec.id}' into '{dest_vec.id}' via "
            f"{cloning_method} ({pass_count} pass, {warn_count} warn, {fail_count} fail across "
            f"{oligo_plate_count} x {plate_fmt}-well oligo plate(s))."
        ),
        inputs=dict(inputs),
        settings_used=dict(settings),
        constructs=built_constructs,
        tables=[
            _make_table(
                "constructs_qc",
                "ORF Library Construct QC",
                list(construct_qc_rows[0].keys()) if construct_qc_rows else [],
                construct_qc_rows[:200],
            ),
            _make_table(
                "primers_order",
                "Plate-Partitioned Primer Order",
                list(primer_order_rows[0].keys()) if primer_order_rows else [],
                primer_order_rows[:200],
            ),
        ],
        plate_heatmap=plate_heatmap,
        artifacts=artifacts,
        pilot_report=pilot_report_payload,
        batch_summary=batch_summary,
        metrics={
            "mode": request.mode,
            "preview": preview,
            "total_orfs": len(filtered_cds),
            "processed_orfs": len(selected_orfs),
            "pass_count": pass_count,
            "warn_count": warn_count,
            "fail_count": fail_count,
            "oligo_plates": oligo_plate_count,
            "construct_plates": construct_plate_count,
            "warnings": warnings,
        },
        step_logs=step_logs,
    )

