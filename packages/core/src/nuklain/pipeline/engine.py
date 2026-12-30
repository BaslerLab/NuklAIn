"""Deterministic parallel multi-construct cloning campaign engine (`nklplan/1.0`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import copy
import csv
import hashlib
import html
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

from nuklain.config import canonical_json_dumps
from nuklain.history.dag import _compute_minimal_sequence_ops
from nuklain.identity import ATTRIBUTION, find_repo_root
from nuklain.io.dispatch import default_extension, load_sequences, save_sequence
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
    Structure3DRef,
    Topology,
    chunk_sequence_80,
    compute_seq_sha256,
    reverse_complement,
)
from nuklain.pipeline.schema import (
    NKLPLAN_SCHEMA_VERSION,
    AssemblyConfig,
    BackbonePrepConfig,
    CampaignConstructSummary,
    CampaignPlan,
    CampaignPrimerRow,
    CampaignResult,
    ExportFormat,
    InFrameCheckConfig,
    PrimerSettingsConfig,
)
from nuklain.registry.recorder import BiologicalFailureError
from nuklain.registry.spec import ActionContext
from nuklain.resources import get_bundled_data_root
from nuklain.tools.digest.enzymes import resolve_enzymes, scan_restriction_cuts
from nuklain.tools.digest.schema import InputModel as DigestInput
from nuklain.tools.digest.schema import SettingsModel as DigestSettings
from nuklain.tools.digest.schema import TerminalEnd
from nuklain.tools.digest.tool import build_terminal_end_features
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
from nuklain.tools.pcr.schema import InputModel as PcrInput
from nuklain.tools.pcr.schema import SettingsModel as PcrSettings
from nuklain.tools.pcr.tool import execute as pcr_execute
from nuklain.tools.primer_design.schema import DesignedPrimer
from nuklain.tools.primer_design.schema import InputModel as PrimerDesignInput
from nuklain.tools.primer_design.schema import SettingsModel as PrimerDesignSettings
from nuklain.tools.primer_design.tool import execute as primer_design_execute
from nuklain.tools.translate.codon_tables import get_genetic_code

_PRIMER_TSV_COLUMNS: tuple[str, ...] = (
    "Well",
    "Oligo_Name",
    "Construct_ID",
    "Direction",
    "Sequence_5_to_3",
    "Length",
    "Binding_Tm",
    "Full_Tm",
    "Hairpin_Tm",
    "Dimer_dG",
)

_QC_TSV_COLUMNS: tuple[str, ...] = (
    "Construct_ID",
    "Status",
    "Length_bp",
    "Assembly_Method",
    "Assembly_Fidelity",
    "In_Frame_Status",
    "Primer_Pair_QC",
    "Internal_Site_Conflicts",
    "Warnings",
    "Output_Files",
)

_DNA_5PRIME_CAP = "GACT"
_SEQUENCE_FILE_EXTS: frozenset[str] = frozenset(
    {".nkl", ".dna", ".gb", ".gbk", ".genbank", ".fa", ".fasta", ".fna", ".embl", ".gff3", ".json", ".tsv", ".csv"}
)


@dataclass(frozen=True)
class _PreparedBackbone:
    """Serialized prepared backbone and optional sticky ends safe for multiprocessing."""

    record_json: str
    left_end_json: str | None
    right_end_json: str | None
    warnings: tuple[str, ...]


@dataclass(frozen=True)
class _PrimerArtifact:
    """Designed primer metadata extracted inside worker processes."""

    oligo_name: str
    direction: Literal["forward", "reverse"]
    sequence: str
    length: int
    binding_tm: float
    full_tm: float
    hairpin_tm: float
    dimer_dg: float
    qc_passed: bool


@dataclass(frozen=True)
class _InsertTask:
    """Picklable per-construct task payload passed to `ProcessPoolExecutor`."""

    input_index: int
    insert_json: str
    backbone: _PreparedBackbone
    plan_json: str
    workspace_root: str
    fail_fast: bool


@dataclass(frozen=True)
class _InsertResult:
    """Picklable per-construct result returned strictly keyed by `input_index`."""

    input_index: int
    construct_id: str
    status: Literal["PASS", "FAIL"]
    record_json: str | None
    length_bp: int
    sha256: str
    assembly_method: str
    assembly_fidelity: float | None
    in_frame_status: Literal["PASS", "FAIL", "SKIP"]
    primer_pair_qc: Literal["PASS", "WARN", "NA"]
    internal_site_conflicts: int
    primers: tuple[_PrimerArtifact, ...]
    warnings: tuple[str, ...]


def _resolve_path(
    raw: str | Path,
    *,
    workspace_root: Path,
    plan_dir: Path | None = None,
) -> Path:
    """Resolve a path checking workspace first, then plan directory, then repository root."""
    cand = Path(raw)
    if cand.is_absolute():
        return cand

    ws_cand = workspace_root.resolve() / cand
    if ws_cand.exists():
        return ws_cand

    if plan_dir is not None:
        plan_cand = plan_dir.resolve() / cand
        if plan_cand.exists():
            return plan_cand

    repo_root = find_repo_root(workspace_root) or find_repo_root()
    if repo_root is not None:
        repo_cand = repo_root.resolve() / cand
        if repo_cand.exists():
            return repo_cand

    data_root = get_bundled_data_root()
    if data_root is not None:
        bundled_cand = data_root.resolve() / cand
        if bundled_cand.exists():
            return bundled_cand

    return ws_cand


def _resolve_output_dir(
    raw: str | Path,
    *,
    workspace_root: Path,
) -> Path:
    """Resolve an output directory cleanly against `workspace_root` when relative."""
    cand = Path(raw)
    if cand.is_absolute():
        return cand
    return (workspace_root.resolve() / cand).resolve()


def _load_backbone_record(
    plan: CampaignPlan,
    *,
    workspace_root: Path,
    plan_dir: Path | None,
) -> SequenceRecord:
    """Load the target backbone `SequenceRecord` from disk."""
    path = _resolve_path(plan.inputs.backbone, workspace_root=workspace_root, plan_dir=plan_dir)
    if not path.exists():
        raise FileNotFoundError(f"Campaign backbone file not found: `{path}`.")
    records = load_sequences(path)
    idx = plan.inputs.backbone_record_index
    if idx >= len(records):
        raise ValueError(
            f"Backbone file `{path}` contains {len(records)} record(s), "
            f"cannot select index {idx}."
        )
    rec = records[idx]
    if rec.molecule != "DNA":
        raise BiologicalFailureError(
            f"Campaign backbone `{rec.id}` must be DNA, got `{rec.molecule}`.",
            code="INVALID_MOLECULE",
        )
    return rec


def _load_insert_records(
    plan: CampaignPlan,
    *,
    workspace_root: Path,
    plan_dir: Path | None,
) -> list[SequenceRecord]:
    """Load and deterministically order campaign insert records."""
    raw_inserts = plan.inputs.inserts
    loaded: list[SequenceRecord] = []

    sources = list(raw_inserts) if isinstance(raw_inserts, list) else [raw_inserts]
    for src_item in sources:
        resolved = _resolve_path(src_item, workspace_root=workspace_root, plan_dir=plan_dir)
        if not resolved.exists():
            raise FileNotFoundError(f"Campaign inserts source not found: `{resolved}`.")
        if resolved.is_dir():
            files = sorted(
                p
                for p in resolved.iterdir()
                if p.is_file()
                and (p.suffix.lower() in _SEQUENCE_FILE_EXTS or p.name.lower().endswith((".nkl.gz", ".oc.json")))
            )
            if not files:
                raise ValueError(f"Insert directory `{resolved}` contains no recognized sequence files.")
            for fpath in files:
                loaded.extend(load_sequences(fpath))
        else:
            loaded.extend(load_sequences(resolved))

    if plan.inputs.insert_ids is not None:
        by_id: dict[str, SequenceRecord] = {rec.id: rec for rec in loaded}
        selected: list[SequenceRecord] = []
        for req_id in plan.inputs.insert_ids:
            rec = by_id.get(req_id)
            if rec is None:
                raise KeyError(f"Requested insert ID `{req_id}` was not found in campaign inputs.")
            selected.append(rec)
        loaded = selected

    if not loaded:
        raise ValueError("Campaign yielded zero insert sequences.")

    seen_ids: set[str] = set()
    for rec in loaded:
        if rec.molecule != "DNA":
            raise BiologicalFailureError(
                f"Campaign insert `{rec.id}` must be DNA, got `{rec.molecule}`.",
                code="INVALID_MOLECULE",
            )
        if rec.id in seen_ids:
            raise ValueError(f"Duplicate insert ID `{rec.id}` detected in campaign inputs.")
        seen_ids.add(rec.id)

    return loaded


def _allocate_next_op(existing_ops: set[str]) -> str:
    idx = 1
    while f"op_{idx:04d}" in existing_ops:
        idx += 1
    op_id = f"op_{idx:04d}"
    existing_ops.add(op_id)
    return op_id


def _chain_upstream_history(
    upstream: SequenceRecord,
    step_record: SequenceRecord,
) -> SequenceRecord:
    """Preserve `upstream.history` ahead of newly emitted `step_record.history` nodes."""
    if not upstream.history:
        cleaned_history = [
            node.model_copy(update={"timestamp_utc": None}, deep=True)
            for node in step_record.history
        ]
        return step_record.model_copy(update={"history": cleaned_history}, deep=True)

    merged_ancestors: dict[str, AncestorRef] = {
        k: v.model_copy(deep=True) for k, v in upstream.ancestors.items()
    }
    for k, v in step_record.ancestors.items():
        merged_ancestors.setdefault(k, v.model_copy(deep=True))

    seen_ops: set[str] = set()
    chained_nodes: list[HistoryNode] = []
    for node in upstream.history:
        seen_ops.add(node.op)
        chained_nodes.append(node.model_copy(update={"timestamp_utc": None}, deep=True))

    upstream_sha = upstream.current.sha256
    upstream_head = upstream.head_op
    id_map: dict[str, str] = {}

    for node in step_record.history:
        new_op = node.op
        if new_op in seen_ops:
            new_op = _allocate_next_op(seen_ops)
        else:
            seen_ops.add(new_op)
        id_map[node.op] = new_op

    for node in step_record.history:
        mapped_op = id_map[node.op]
        mapped_parents: list[str] = []
        for parent_ref in node.parents:
            if parent_ref == upstream_sha and upstream_head is not None:
                mapped_parents.append(upstream_head)
            else:
                mapped_parents.append(id_map.get(parent_ref, parent_ref))
        chained_nodes.append(
            node.model_copy(
                update={
                    "op": mapped_op,
                    "parents": mapped_parents,
                    "timestamp_utc": None,
                },
                deep=True,
            )
        )

    new_head = id_map.get(step_record.head_op or "", chained_nodes[-1].op)
    return step_record.model_copy(
        update={
            "ancestors": merged_ancestors,
            "history": chained_nodes,
            "head_op": new_head,
        },
        deep=True,
    )


def _attach_primer_design_before_pcr(
    insert_orig: SequenceRecord,
    pcr_amplicon: SequenceRecord,
    *,
    fwd_primer: DesignedPrimer,
    rev_primer: DesignedPrimer,
    tail_reason: str,
) -> SequenceRecord:
    """Insert an explicit `primer_design` HistoryNode ahead of the `pcr` HistoryNode."""
    upstream_sha = insert_orig.current.sha256
    existing_ops = {node.op for node in insert_orig.history}
    base_history = [node.model_copy(update={"timestamp_utc": None}, deep=True) for node in insert_orig.history]
    design_op = _allocate_next_op(existing_ops)
    design_parents = [insert_orig.head_op] if insert_orig.head_op is not None else [upstream_sha]

    design_node = HistoryNode(
        op=design_op,
        parents=design_parents,
        tool="primer_design",
        actor="pipeline",
        timestamp_utc=None,
        params={
            "mode": tail_reason,
            "fwd_primer_id": fwd_primer.id,
            "fwd_sequence": fwd_primer.sequence,
            "rev_primer_id": rev_primer.id,
            "rev_sequence": rev_primer.sequence,
        },
        patch=HistoryPatch(fwd=[], rev=[]),
    )

    merged_ancestors: dict[str, AncestorRef] = {
        k: v.model_copy(deep=True) for k, v in insert_orig.ancestors.items()
    }
    for k, v in pcr_amplicon.ancestors.items():
        merged_ancestors.setdefault(k, v.model_copy(deep=True))

    pcr_nodes = [n.model_copy(update={"timestamp_utc": None}, deep=True) for n in pcr_amplicon.history]
    if not pcr_nodes:
        combined = [*base_history, design_node]
        return pcr_amplicon.model_copy(
            update={"ancestors": merged_ancestors, "history": combined, "head_op": design_op},
            deep=True,
        )

    pcr_op = _allocate_next_op(existing_ops)
    updated_pcr = pcr_nodes[-1].model_copy(
        update={
            "op": pcr_op,
            "parents": [design_op],
            "timestamp_utc": None,
        },
        deep=True,
    )
    combined = [*base_history, design_node, updated_pcr]
    return pcr_amplicon.model_copy(
        update={
            "ancestors": merged_ancestors,
            "history": combined,
            "head_op": pcr_op,
        },
        deep=True,
    )


def _select_digest_fragment_index(
    lengths: Sequence[int],
    keep: Literal["largest", "smallest", "first"] | int,
) -> int:
    if not lengths:
        raise BiologicalFailureError("Restriction digest yielded zero fragments.", code="EMPTY_DIGEST")
    if isinstance(keep, int):
        if keep < 0 or keep >= len(lengths):
            raise ValueError(f"Requested digest fragment index {keep} out of range (0..{len(lengths) - 1}).")
        return keep
    if keep == "first":
        return 0
    if keep == "largest":
        return max(range(len(lengths)), key=lambda i: (lengths[i], -i))
    return min(range(len(lengths)), key=lambda i: (lengths[i], i))


def _remap_features_circular_cut(
    features: Sequence[Feature],
    primers: Sequence[Primer],
    structs: Sequence[Structure3DRef],
    *,
    keep_start: int,
    kept_len: int,
    parent_len: int,
    parent_topology: Topology,
) -> tuple[list[Feature], list[Primer], list[Structure3DRef]]:
    """Remap parent annotations onto `[keep_start, keep_start + kept_len)` of the parent."""
    kept_features: list[Feature] = []
    for feat in features:
        f_len = feat.end - feat.start if feat.end >= feat.start else (parent_len - feat.start + feat.end)
        if f_len <= 0:
            continue
        if parent_topology == "circular":
            rel_start = (feat.start - keep_start) % parent_len
            rel_end = rel_start + f_len
            if rel_end <= kept_len:
                kept_features.append(
                    feat.model_copy(update={"start": rel_start, "end": rel_end}, deep=True)
                )
        else:
            keep_end = keep_start + kept_len
            if feat.start >= keep_start and feat.end <= keep_end:
                kept_features.append(
                    feat.model_copy(
                        update={"start": feat.start - keep_start, "end": feat.end - keep_start},
                        deep=True,
                    )
                )

    kept_primers: list[Primer] = []
    for pr in primers:
        p_len = pr.end - pr.start if pr.end >= pr.start else (parent_len - pr.start + pr.end)
        if p_len <= 0:
            continue
        if parent_topology == "circular":
            rel_start = (pr.start - keep_start) % parent_len
            rel_end = rel_start + p_len
            if rel_end <= kept_len:
                kept_primers.append(pr.model_copy(update={"start": rel_start, "end": rel_end}, deep=True))
        else:
            keep_end = keep_start + kept_len
            if pr.start >= keep_start and pr.end <= keep_end:
                kept_primers.append(
                    pr.model_copy(update={"start": pr.start - keep_start, "end": pr.end - keep_start}, deep=True)
                )

    kept_structs: list[Structure3DRef] = []
    for st in structs:
        s_len = st.dna_end - st.dna_start
        if s_len <= 0:
            continue
        if parent_topology == "circular":
            rel_start = (st.dna_start - keep_start) % parent_len
            rel_end = rel_start + s_len
            if rel_end <= kept_len:
                kept_structs.append(
                    st.model_copy(update={"dna_start": rel_start, "dna_end": rel_end}, deep=True)
                )
        else:
            keep_end = keep_start + kept_len
            if st.dna_start >= keep_start and st.dna_end <= keep_end:
                kept_structs.append(
                    st.model_copy(
                        update={"dna_start": st.dna_start - keep_start, "dna_end": st.dna_end - keep_start},
                        deep=True,
                    )
                )

    return kept_features, kept_primers, kept_structs


_METHYLATION_PRESETS: dict[str, dict[str, bool]] = {
    "dcm_dam_plus": {"dam": True, "dcm": True, "cpg": False},
    "dam_minus": {"dam": False, "dcm": True, "cpg": False},
    "dcm_minus": {"dam": True, "dcm": False, "cpg": False},
    "unmethylated": {"dam": False, "dcm": False, "cpg": False},
}


def _resolve_methylation_dict(
    state: Literal["dcm_dam_plus", "dam_minus", "dcm_minus", "unmethylated"] | dict[str, bool],
) -> dict[str, bool]:
    if isinstance(state, dict):
        return dict(state)
    return dict(_METHYLATION_PRESETS[state])


def _prepare_backbone(
    backbone_orig: SequenceRecord,
    prep: BackbonePrepConfig,
    primer_settings: PrimerSettingsConfig,
    ctx: ActionContext,
) -> _PreparedBackbone:
    """Linearize `backbone_orig` once using `digest`, `inverse_pcr`, or `cut_coords`."""
    if prep.method == "digest":
        sort_by: Literal["size", "position"] = "position" if prep.keep_fragment == "first" else "size"
        d_inp = DigestInput(record=backbone_orig, enzymes=list(prep.enzymes), actor="pipeline")
        d_settings = DigestSettings(
            enzyme_catalog=prep.enzyme_catalog or "configs/enzymes/rebase_commercial.toml",
            sort_by=sort_by,
            methylation_state=_resolve_methylation_dict(prep.methylation_state),
            dephosphorylate=prep.dephosphorylate,
            inherit_features=True,
        )
        d_out = digest_execute(d_inp, d_settings, ctx)
        idx = _select_digest_fragment_index([f.length for f in d_out.fragments], prep.keep_fragment)
        chosen = d_out.fragments[idx]
        rec = _chain_upstream_history(backbone_orig, chosen.record)
        return _PreparedBackbone(
            record_json=rec.model_dump_json(),
            left_end_json=chosen.left_end.model_dump_json(),
            right_end_json=chosen.right_end.model_dump_json(),
            warnings=tuple(d_out.warnings),
        )

    if prep.method == "inverse_pcr":
        warnings: list[str] = []
        if prep.fwd_primer and prep.rev_primer:
            fwd_seq = f"{prep.fwd_tail}{prep.fwd_primer}".upper().replace("U", "T")
            rev_seq = f"{prep.rev_tail}{prep.rev_primer}".upper().replace("U", "T")
            p_out = pcr_execute(
                PcrInput(
                    record=backbone_orig,
                    fwd_primer=fwd_seq,
                    rev_primer=rev_seq,
                    product_id=f"{backbone_orig.id}_invpcr",
                    product_name=f"{backbone_orig.name or backbone_orig.id} inverse PCR",
                    actor="pipeline",
                ),
                PcrSettings(
                    polymerase=primer_settings.polymerase,
                    inherit_features=True,
                    min_3prime_match=prep.min_3prime_match,
                ),
                ctx,
            )
            rec = _chain_upstream_history(backbone_orig, p_out.record)
            warnings.extend(p_out.warnings)
        else:
            if backbone_orig.topology != "circular":
                raise BiologicalFailureError(
                    "Automatic `inverse_pcr` primer design requires a circular backbone template.",
                    code="INVERSE_PCR_REQUIRES_CIRCULAR",
                )
            seq_len = backbone_orig.current.length
            assert prep.target_start is not None
            edit_start = prep.target_start % seq_len
            edit_end = prep.target_end % seq_len if prep.target_end is not None else edit_start
            delete_len = (edit_end - edit_start) % seq_len

            pd_out = primer_design_execute(
                PrimerDesignInput(
                    record=backbone_orig,
                    topology="circular",
                    mode="sdm",
                    sdm_style="back_to_back",
                    mutation_pos=edit_start,
                    delete_len=delete_len,
                    alt_sequence=prep.fwd_tail,
                    name_prefix=f"{backbone_orig.id}_inv",
                    actor="pipeline",
                ),
                _build_primer_design_settings(primer_settings, max_candidates=1),
                ctx,
            )
            if pd_out.best_pair is None:
                raise BiologicalFailureError(
                    "Unable to design back-to-back inverse PCR primers for backbone.",
                    code="NO_INVERSE_PCR_PRIMERS",
                )
            fwd_d = pd_out.best_pair.forward
            rev_d = pd_out.best_pair.reverse
            rev_full = f"{prep.rev_tail}{rev_d.sequence}".upper().replace("U", "T")
            if prep.rev_tail:
                rev_d = rev_d.model_copy(update={"sequence": rev_full, "length": len(rev_full)})

            p_out = pcr_execute(
                PcrInput(
                    record=backbone_orig,
                    fwd_primer=fwd_d.sequence,
                    rev_primer=rev_d.sequence,
                    product_id=f"{backbone_orig.id}_invpcr",
                    product_name=f"{backbone_orig.name or backbone_orig.id} inverse PCR",
                    actor="pipeline",
                ),
                PcrSettings(
                    polymerase=primer_settings.polymerase,
                    inherit_features=True,
                    min_3prime_match=prep.min_3prime_match,
                ),
                ctx,
            )
            rec = _attach_primer_design_before_pcr(
                backbone_orig,
                p_out.record,
                fwd_primer=fwd_d,
                rev_primer=rev_d,
                tail_reason="inverse_pcr",
            )
            warnings.extend(pd_out.warnings)
            warnings.extend(p_out.warnings)

        blunt = TerminalEnd(overhang_type="blunt", overhang_seq="", phosphorylated=False, enzyme="PCR")
        return _PreparedBackbone(
            record_json=rec.model_dump_json(),
            left_end_json=blunt.model_dump_json(),
            right_end_json=blunt.model_dump_json(),
            warnings=tuple(warnings),
        )

    # `method == "cut_coords"`
    orig_seq = backbone_orig.sequence_str().upper().replace("U", "T")
    orig_len = len(orig_seq)
    assert prep.cut_start is not None
    if backbone_orig.topology == "circular":
        c_start = prep.cut_start % orig_len
        c_end = prep.cut_end % orig_len if prep.cut_end is not None else c_start
        if c_start == c_end:
            keep_start = c_start
            kept_len = orig_len
            cut_seq = orig_seq[c_start:] + orig_seq[:c_start]
        elif c_start < c_end:
            keep_start = c_end
            kept_len = orig_len - (c_end - c_start)
            cut_seq = orig_seq[c_end:] + orig_seq[:c_start]
        else:
            keep_start = c_end
            kept_len = c_start - c_end
            cut_seq = orig_seq[c_end:c_start]
    else:
        c_start = prep.cut_start
        c_end = prep.cut_end if prep.cut_end is not None else c_start
        if c_start >= orig_len or c_end > orig_len or c_end < c_start:
            raise ValueError(
                f"Invalid linear `cut_coords` [{c_start}, {c_end}) for backbone length {orig_len} bp."
            )
        # Keep the non-excised interval (if cutting at one position, retain larger flanking arm;
        # typically circular plasmids are linearized at cut_coords).
        if c_start == 0:
            keep_start = c_end
            kept_len = orig_len - c_end
            cut_seq = orig_seq[c_end:]
        elif c_end == orig_len:
            keep_start = 0
            kept_len = c_start
            cut_seq = orig_seq[:c_start]
        else:
            raise BiologicalFailureError(
                "Internal `cut_coords` excision on linear DNA yields two fragments; "
                "use a circular backbone or terminal trim.",
                code="AMBIGUOUS_LINEAR_CUT",
            )

    left_end = TerminalEnd(
        overhang_type=prep.left_overhang_type,
        overhang_seq=prep.left_overhang.upper().replace("U", "T"),
        phosphorylated=not prep.dephosphorylate,
        enzyme="cut_coords",
    )
    right_end = TerminalEnd(
        overhang_type=prep.right_overhang_type,
        overhang_seq=prep.right_overhang.upper().replace("U", "T"),
        phosphorylated=not prep.dephosphorylate,
        enzyme="cut_coords",
    )
    feats, primers, structs = _remap_features_circular_cut(
        backbone_orig.current.features,
        backbone_orig.current.primers,
        backbone_orig.current.structures_3d,
        keep_start=keep_start,
        kept_len=kept_len,
        parent_len=orig_len,
        parent_topology=backbone_orig.topology,
    )
    if left_end.overhang_type != "blunt" or right_end.overhang_type != "blunt":
        feats = [*feats, *build_terminal_end_features(left_end, right_end, len(cut_seq))]
    feats.sort(key=lambda f: (f.start, f.end, f.type, f.id))

    parent_sha = backbone_orig.current.sha256
    ancestors = {k: v.model_copy(deep=True) for k, v in backbone_orig.ancestors.items()}
    ancestors[parent_sha] = AncestorRef(
        name=backbone_orig.name or backbone_orig.id,
        topology=backbone_orig.topology,
        length=backbone_orig.current.length,
        origin=f"memory:{backbone_orig.id}",
        seq=list(backbone_orig.current.seq),
    )
    seq_fwd, seq_rev = _compute_minimal_sequence_ops(orig_seq, cut_seq)
    existing_ops = {n.op for n in backbone_orig.history}
    op_id = _allocate_next_op(existing_ops)
    parents = [backbone_orig.head_op] if backbone_orig.head_op is not None else [parent_sha]
    hist_node = HistoryNode(
        op=op_id,
        parents=parents,
        tool="seq_edit",
        actor="pipeline",
        timestamp_utc=None,
        params={
            "method": "cut_coords",
            "cut_start": c_start,
            "cut_end": c_end,
            "keep_start": keep_start,
            "kept_len": kept_len,
        },
        patch=HistoryPatch(fwd=seq_fwd, rev=seq_rev),
    )
    new_history = [n.model_copy(update={"timestamp_utc": None}, deep=True) for n in backbone_orig.history]
    new_history.append(hist_node)
    cut_rec = SequenceRecord(
        id=f"{backbone_orig.id}_cut",
        name=f"{backbone_orig.name or backbone_orig.id} linearized",
        molecule="DNA",
        topology="linear",
        head_op=op_id,
        current=CurrentState(
            length=len(cut_seq),
            sha256=compute_seq_sha256(cut_seq),
            seq=chunk_sequence_80(cut_seq),
            features=feats,
            primers=primers,
            structures_3d=structs,
            methylation=dict(backbone_orig.current.methylation),
        ),
        ancestors=ancestors,
        history=new_history,
    )
    return _PreparedBackbone(
        record_json=cut_rec.model_dump_json(),
        left_end_json=left_end.model_dump_json(),
        right_end_json=right_end.model_dump_json(),
        warnings=(),
    )


def _build_primer_design_settings(
    ps: PrimerSettingsConfig,
    *,
    max_candidates: int = 1,
) -> PrimerDesignSettings:
    return PrimerDesignSettings(
        target_tm=ps.target_tm,
        tm_method=ps.tm_method,
        salt_correction=ps.salt_correction,
        polymerase=ps.polymerase,
        min_len=ps.min_len,
        max_len=ps.max_len,
        max_hairpin_tm=ps.max_hairpin_tm,
        min_dimer_dg=ps.min_dimer_dg,
        gc_clamp=ps.gc_clamp,
        max_candidates=max_candidates,
    )


def _primer_to_artifact(
    primer: DesignedPrimer,
    *,
    oligo_name: str,
    heterodimer_dg: float,
) -> _PrimerArtifact:
    return _PrimerArtifact(
        oligo_name=oligo_name,
        direction=primer.direction,
        sequence=primer.sequence,
        length=primer.length,
        binding_tm=round(primer.binding_tm, 2),
        full_tm=round(primer.full_tm, 2),
        hairpin_tm=round(primer.hairpin_tm, 2),
        dimer_dg=round(min(primer.homodimer_dg, heterodimer_dg), 2),
        qc_passed=primer.qc_passed,
    )


def _design_and_pcr_insert(
    insert_orig: SequenceRecord,
    *,
    fwd_tail: str,
    rev_tail: str,
    tail_reason: str,
    primer_settings: PrimerSettingsConfig,
    ctx: ActionContext,
) -> tuple[SequenceRecord, tuple[_PrimerArtifact, ...], list[str]]:
    """Design tailed primers spanning `[0, len(insert))` and run PCR amplification."""
    insert_seq = insert_orig.sequence_str().upper().replace("U", "T")
    pd_settings = _build_primer_design_settings(primer_settings, max_candidates=1)
    if len(insert_seq) < pd_settings.min_len:
        raise BiologicalFailureError(
            f"Insert `{insert_orig.id}` ({len(insert_seq)} bp) is shorter than primer_settings.min_len ({pd_settings.min_len} bp).",
            code="INSERT_TOO_SHORT",
        )

    pd_out = primer_design_execute(
        PrimerDesignInput(
            record=insert_orig,
            topology=insert_orig.topology,
            mode="overhang",
            target_start=0,
            target_end=len(insert_seq),
            fwd_tail=fwd_tail,
            rev_tail=rev_tail,
            name_prefix=insert_orig.id,
            actor="pipeline",
        ),
        pd_settings,
        ctx,
    )
    if pd_out.best_pair is None:
        raise BiologicalFailureError(
            f"Failed to design PCR primers for insert `{insert_orig.id}`.",
            code="PRIMER_DESIGN_FAILED",
        )

    best_pair = pd_out.best_pair
    fwd_d = best_pair.forward
    rev_d = best_pair.reverse
    pcr_out = pcr_execute(
        PcrInput(
            record=insert_orig,
            fwd_primer=fwd_d.sequence,
            rev_primer=rev_d.sequence,
            product_id=f"{insert_orig.id}_pcr",
            product_name=f"{insert_orig.name or insert_orig.id} amplicon",
            actor="pipeline",
        ),
        PcrSettings(
            polymerase=primer_settings.polymerase,
            inherit_features=True,
            min_3prime_match=min(15, pd_settings.min_len),
        ),
        ctx,
    )
    amplicon = _attach_primer_design_before_pcr(
        insert_orig,
        pcr_out.record,
        fwd_primer=fwd_d,
        rev_primer=rev_d,
        tail_reason=tail_reason,
    )
    artifacts = (
        _primer_to_artifact(
            fwd_d,
            oligo_name=f"{insert_orig.id}_F",
            heterodimer_dg=best_pair.heterodimer_dg,
        ),
        _primer_to_artifact(
            rev_d,
            oligo_name=f"{insert_orig.id}_R",
            heterodimer_dg=best_pair.heterodimer_dg,
        ),
    )
    warnings = [*pd_out.warnings, *pcr_out.warnings]
    return amplicon, artifacts, warnings


def _assemble_gibson(
    backbone_rec: SequenceRecord,
    insert_orig: SequenceRecord,
    assembly: AssemblyConfig,
    ps: PrimerSettingsConfig,
    ctx: ActionContext,
) -> tuple[SequenceRecord, tuple[_PrimerArtifact, ...], int, int, Strand, float | None, int, list[str]]:
    """Execute primer design + PCR + Gibson assembly for one insert."""
    warnings: list[str] = []
    backbone_seq = backbone_rec.sequence_str().upper().replace("U", "T")
    ov = assembly.overlap_bp

    if assembly.design_primers:
        if len(backbone_seq) < ov:
            raise BiologicalFailureError(
                f"Prepared backbone `{backbone_rec.id}` ({len(backbone_seq)} bp) is shorter than `overlap_bp` ({ov} bp).",
                code="BACKBONE_TOO_SHORT_FOR_OVERLAP",
            )
        fwd_tail = backbone_seq[-ov:]
        rev_tail = reverse_complement(backbone_seq[:ov], "DNA")
        insert_part, primers, p_warns = _design_and_pcr_insert(
            insert_orig,
            fwd_tail=fwd_tail,
            rev_tail=rev_tail,
            tail_reason="gibson_overhang",
            primer_settings=ps,
            ctx=ctx,
        )
        warnings.extend(p_warns)
        min_ov = assembly.min_overlap_bp if assembly.min_overlap_bp is not None else min(ov, assembly.max_overlap_bp)
        g_design_primers = False
    else:
        insert_part = insert_orig
        primers = ()
        min_ov = assembly.min_overlap_bp if assembly.min_overlap_bp is not None else ov
        g_design_primers = False

    g_out = gibson_execute(
        GibsonInput(
            fragments=[
                GibsonFragmentSpec(record=backbone_rec),
                GibsonFragmentSpec(record=insert_part),
            ],
            product_id=insert_orig.id,
            product_name=f"{backbone_rec.id}::{insert_orig.id}",
            actor="pipeline",
        ),
        GibsonSettings(
            min_overlap_bp=min_ov,
            max_overlap_bp=max(min_ov, assembly.max_overlap_bp),
            circular_output=assembly.circular_output,
            allow_flip=assembly.allow_flip,
            design_primers=g_design_primers,
            check_frame=False,
            inherit_features=assembly.inherit_features,
            target_tm=ps.target_tm,
            polymerase=ps.polymerase,
            tm_method=ps.tm_method,
            salt_correction=ps.salt_correction,
            min_primer_len=ps.min_len,
            max_primer_len=ps.max_len,
        ),
        ctx,
    )
    warnings.extend(g_out.warnings)

    insert_pl = next((p for p in g_out.placements if p.input_index == 1), g_out.placements[-1])
    left_flank_bp = ov if assembly.design_primers else 0
    core_start, core_end = _core_insert_bounds(
        g_out.record.current.length,
        g_out.record.topology,
        insert_pl.assembled_start,
        insert_pl.assembled_end,
        left_flank_bp,
        insert_orig.current.length,
    )
    return (
        g_out.record,
        primers,
        core_start,
        core_end,
        insert_pl.orientation,
        None,
        0,
        warnings,
    )


def _core_insert_bounds(
    assembled_len: int,
    topology: Topology,
    raw_start: int,
    raw_end: int,
    left_flank_bp: int,
    insert_orig_len: int,
) -> tuple[int, int]:
    """Return `[core_start, core_end)` excluding PCR vector-homology/overhang tails."""
    if left_flank_bp <= 0 or assembled_len <= 0:
        return raw_start, raw_end
    if topology == "circular":
        core_start = (raw_start + left_flank_bp) % assembled_len
        core_end = (core_start + insert_orig_len) % assembled_len
        return core_start, core_end
    core_start = raw_start + left_flank_bp
    core_end = core_start + insert_orig_len
    return core_start, core_end


def _assemble_golden_gate(
    backbone_rec: SequenceRecord,
    backbone_left: TerminalEnd | None,
    backbone_right: TerminalEnd | None,
    insert_orig: SequenceRecord,
    assembly: AssemblyConfig,
    ps: PrimerSettingsConfig,
    ctx: ActionContext,
) -> tuple[SequenceRecord, tuple[_PrimerArtifact, ...], int, int, Strand, float | None, int, list[str]]:
    """Execute optional Type IIS overhang PCR + Golden Gate assembly for one insert."""
    warnings: list[str] = []
    enz_catalog = assembly.enzyme_catalog or "configs/enzymes/rebase_commercial.toml"
    enz_def = resolve_enzymes([assembly.enzyme], catalog=enz_catalog, workspace_root=ctx.workspace_root)[0]
    if enz_def.cut_top == enz_def.cut_bottom:
        raise BiologicalFailureError(
            f"Golden Gate enzyme `{enz_def.name}` produces blunt cuts and lacks directional sticky overhangs.",
            code="BLUNT_GOLDEN_GATE_ENZYME",
        )

    bb_seq = backbone_rec.sequence_str().upper().replace("U", "T")
    bb_cuts, _ = scan_restriction_cuts(bb_seq, backbone_rec.topology, [enz_def], {})
    ins_seq = insert_orig.sequence_str().upper().replace("U", "T")
    ins_cuts, _ = scan_restriction_cuts(ins_seq, insert_orig.topology, [enz_def], {})

    explicit_oh = assembly.left_overhang is not None and assembly.right_overhang is not None
    need_pcr = assembly.design_primers and (explicit_oh or len(ins_cuts) < 2)
    left_flank_bp = 0

    if need_pcr:
        if assembly.left_overhang is not None and assembly.right_overhang is not None:
            left_top_oh = assembly.left_overhang.upper().replace("U", "T")
            right_top_oh = assembly.right_overhang.upper().replace("U", "T")
        elif backbone_left is not None and backbone_right is not None and (
            backbone_left.overhang_type != "blunt" and backbone_right.overhang_type != "blunt"
        ):
            left_top_oh = reverse_complement(backbone_right.overhang_seq, "DNA")
            right_top_oh = backbone_left.overhang_seq
        else:
            raise BiologicalFailureError(
                "Golden Gate PCR overhang addition requires pre-cut sticky backbone overhangs "
                "or explicit `assembly.left_overhang` and `assembly.right_overhang`.",
                code="MISSING_GOLDEN_GATE_OVERHANGS",
            )

        left_flank_bp = len(left_top_oh)
        spacer_len = max(1, enz_def.cut_top - len(enz_def.site))
        spacer = "A" * spacer_len
        fwd_tail = f"{_DNA_5PRIME_CAP}{enz_def.site}{spacer}{left_top_oh}"
        rev_tail = f"{_DNA_5PRIME_CAP}{enz_def.site}{spacer}{reverse_complement(right_top_oh, 'DNA')}"
        insert_part, primers, p_warns = _design_and_pcr_insert(
            insert_orig,
            fwd_tail=fwd_tail,
            rev_tail=rev_tail,
            tail_reason="golden_gate_type_iis",
            primer_settings=ps,
            ctx=ctx,
        )
        warnings.extend(p_warns)
    else:
        insert_part = insert_orig
        primers = ()

    bb_spec = GoldenGateFragmentSpec(
        record=backbone_rec,
        left_end=backbone_left if not bb_cuts else None,
        right_end=backbone_right if not bb_cuts else None,
    )
    ins_spec = GoldenGateFragmentSpec(record=insert_part)

    gg_out = golden_gate_execute(
        GoldenGateInput(
            fragments=[bb_spec, ins_spec],
            product_id=insert_orig.id,
            product_name=f"{backbone_rec.id}::{insert_orig.id}",
            actor="pipeline",
        ),
        GoldenGateSettings(
            enzyme=assembly.enzyme,
            enzyme_catalog=assembly.enzyme_catalog or "configs/enzymes/rebase_commercial.toml",
            min_fidelity=assembly.min_fidelity,
            standard=assembly.standard,
            standards_config=assembly.standards_config or "configs/cloning_standards/moclo_ytk.toml",
            allow_flip=assembly.allow_flip,
            suggest_domestication=assembly.suggest_domestication,
            require_domesticated=assembly.require_domesticated,
            inherit_features=assembly.inherit_features,
        ),
        ctx,
    )
    warnings.extend(gg_out.warnings)
    insert_pl = next((p for p in gg_out.placements if p.input_index == 1), gg_out.placements[-1])
    core_start, core_end = _core_insert_bounds(
        gg_out.record.current.length,
        gg_out.record.topology,
        insert_pl.assembled_start,
        insert_pl.assembled_end,
        left_flank_bp,
        insert_orig.current.length,
    )
    return (
        gg_out.record,
        primers,
        core_start,
        core_end,
        insert_pl.orientation,
        gg_out.fidelity_score,
        len(gg_out.internal_sites),
        warnings,
    )


def _assemble_ligation(
    backbone_rec: SequenceRecord,
    backbone_left: TerminalEnd | None,
    backbone_right: TerminalEnd | None,
    insert_orig: SequenceRecord,
    assembly: AssemblyConfig,
    ps: PrimerSettingsConfig,
    ctx: ActionContext,
) -> tuple[SequenceRecord, tuple[_PrimerArtifact, ...], int, int, Strand, float | None, int, list[str]]:
    """Execute optional restriction-tail PCR + insert digest + sticky/blunt ligation."""
    warnings: list[str] = []
    primers: tuple[_PrimerArtifact, ...] = ()
    insert_left: TerminalEnd | None = None
    insert_right: TerminalEnd | None = None
    internal_conflicts = 0

    if assembly.left_enzyme or assembly.right_enzyme:
        enz_l_name = assembly.left_enzyme or assembly.right_enzyme
        enz_r_name = assembly.right_enzyme or assembly.left_enzyme
        assert enz_l_name is not None and enz_r_name is not None
        enz_defs = resolve_enzymes([enz_l_name, enz_r_name], workspace_root=ctx.workspace_root)
        enz_l, enz_r = enz_defs[0], enz_defs[1]

        fwd_tail = f"{_DNA_5PRIME_CAP}{enz_l.site}"
        rev_tail = f"{_DNA_5PRIME_CAP}{reverse_complement(enz_r.site, 'DNA')}"
        amplicon, primers, p_warns = _design_and_pcr_insert(
            insert_orig,
            fwd_tail=fwd_tail,
            rev_tail=rev_tail,
            tail_reason="ligation_restriction_site",
            primer_settings=ps,
            ctx=ctx,
        )
        warnings.extend(p_warns)

        # Count unwanted internal sites inside the unmodified insert body.
        orig_seq = insert_orig.sequence_str().upper().replace("U", "T")
        orig_cuts, _ = scan_restriction_cuts(orig_seq, "linear", [enz_l, enz_r], {})
        internal_conflicts = len(orig_cuts)

        d_out = digest_execute(
            DigestInput(record=amplicon, enzymes=list(dict.fromkeys([enz_l_name, enz_r_name])), actor="pipeline"),
            DigestSettings(sort_by="size", inherit_features=assembly.inherit_features),
            ctx,
        )
        chosen = d_out.fragments[0]
        insert_part = _chain_upstream_history(amplicon, chosen.record)
        insert_left = chosen.left_end
        insert_right = chosen.right_end
        warnings.extend(d_out.warnings)
    else:
        insert_part = insert_orig

    lig_out = ligation_execute(
        LigationInput(
            fragments=[
                LigationFragmentSpec(
                    record=backbone_rec,
                    left_end=backbone_left,
                    right_end=backbone_right,
                ),
                LigationFragmentSpec(
                    record=insert_part,
                    left_end=insert_left,
                    right_end=insert_right,
                ),
            ],
            product_id=insert_orig.id,
            product_name=f"{backbone_rec.id}::{insert_orig.id}",
            actor="pipeline",
        ),
        LigationSettings(
            circular_only=assembly.circular_output,
            allow_blunt=assembly.allow_blunt,
            require_5_phosphate=assembly.require_5_phosphate,
            allow_nicked_ligation=assembly.allow_nicked_ligation,
            allow_klenow_fill=assembly.allow_klenow_fill,
            allow_flip=assembly.allow_flip,
            inherit_features=assembly.inherit_features,
        ),
        ctx,
    )
    warnings.extend(lig_out.warnings)
    insert_pl = next((p for p in lig_out.placements if p.source_index == 1), lig_out.placements[-1])
    left_flank_bp = (
        len(insert_left.overhang_seq)
        if (assembly.left_enzyme or assembly.right_enzyme)
        and insert_left is not None
        and insert_left.overhang_type != "blunt"
        else 0
    )
    core_start, core_end = _core_insert_bounds(
        lig_out.record.current.length,
        lig_out.record.topology,
        insert_pl.start,
        insert_pl.end,
        left_flank_bp,
        insert_orig.current.length,
    )
    return (
        lig_out.record,
        primers,
        core_start,
        core_end,
        insert_pl.orientation,
        None,
        internal_conflicts,
        warnings,
    )


def _extract_circular_slice(seq: str, topology: Topology, start: int, end: int) -> str:
    n = len(seq)
    if n == 0:
        return ""
    if topology == "circular":
        s = start % n
        e = end % n
        if s < e:
            return seq[s:e]
        if s == e:
            return seq[s:] + seq[:s]
        return seq[s:] + seq[:e]
    return seq[start:end]


def _translate_coding_span(
    coding_seq: str,
    *,
    genetic_code: int,
    stop_codon_policy: Literal["allow_one_terminal", "allow_none", "allow_any"],
    context_label: str,
) -> tuple[bool, list[str]]:
    """Verify length%3 == 0 and stop-codon policy across a coding nucleotide string."""
    reasons: list[str] = []
    if len(coding_seq) < 3 or len(coding_seq) % 3 != 0:
        reasons.append(
            f"In-frame check ({context_label}): length {len(coding_seq)} bp is not a non-zero multiple of 3."
        )
        return False, reasons

    table = get_genetic_code(genetic_code)
    n_codons = len(coding_seq) // 3
    internal_stops: list[int] = []
    terminal_stop = False
    for idx in range(n_codons):
        codon = coding_seq[idx * 3 : idx * 3 + 3]
        if table.is_stop_codon(codon):
            if idx == n_codons - 1:
                terminal_stop = True
            else:
                internal_stops.append(idx + 1)

    if stop_codon_policy == "allow_none":
        if internal_stops or terminal_stop:
            reasons.append(
                f"In-frame check ({context_label}): stop codon(s) detected under policy 'allow_none'."
            )
            return False, reasons
    elif stop_codon_policy == "allow_one_terminal":
        if internal_stops:
            reasons.append(
                f"In-frame check ({context_label}): {len(internal_stops)} internal premature stop codon(s) at codon(s) {internal_stops}."
            )
            return False, reasons

    return True, reasons


def _find_feature_by_name(features: Sequence[Feature], query: str) -> Feature | None:
    for feat in features:
        if feat.label == query or feat.id == query or feat.qualifiers.get("gene") == query:
            return feat
    low = query.lower()
    for feat in features:
        if (feat.label or "").lower() == low or feat.id.lower() == low:
            return feat
    return None


def _evaluate_in_frame_check(
    assembled: SequenceRecord,
    *,
    insert_start: int,
    insert_end: int,
    insert_orientation: Strand,
    cfg: InFrameCheckConfig | None,
) -> tuple[Literal["PASS", "FAIL", "SKIP"], list[str]]:
    """Verify tag fusion reading frame and CDS stop-codon policy on `assembled`."""
    if cfg is None:
        return "SKIP", []

    seq = assembled.sequence_str().upper().replace("U", "T")
    n = len(seq)
    if cfg.feature is not None:
        tag_feat = _find_feature_by_name(assembled.current.features, cfg.feature)
        if tag_feat is None:
            return "FAIL", [f"In-frame check: target feature `{cfg.feature}` not found in assembled construct."]

        # Measure coding span between the vector fusion tag and core insert span.
        if assembled.topology == "circular":
            dist_tag_before_ins = (insert_start - tag_feat.end) % n
            dist_ins_before_tag = (tag_feat.start - insert_end) % n
            if dist_tag_before_ins <= dist_ins_before_tag:
                # N-terminal tag -> insert
                span_seq = _extract_circular_slice(seq, "circular", tag_feat.start, insert_end)
                offset = (insert_start - tag_feat.start) % n
            else:
                # Insert -> C-terminal tag
                span_seq = _extract_circular_slice(seq, "circular", insert_start, tag_feat.end)
                offset = (tag_feat.start - insert_start) % n
            if tag_feat.strand == -1:
                span_seq = reverse_complement(span_seq, "DNA")
        else:
            if tag_feat.start <= insert_start:
                span_seq = seq[tag_feat.start : insert_end]
                offset = insert_start - tag_feat.start
            else:
                span_seq = seq[insert_start : tag_feat.end]
                offset = tag_feat.start - insert_start
            if tag_feat.strand == -1:
                span_seq = reverse_complement(span_seq, "DNA")

        if offset % 3 != 0:
            return "FAIL", [
                f"In-frame check ({cfg.feature}): junction offset {offset} bp is not a multiple of 3 (frameshift by {offset % 3} nt)."
            ]
        ok, reasons = _translate_coding_span(
            span_seq,
            genetic_code=cfg.genetic_code,
            stop_codon_policy=cfg.stop_codon_policy,
            context_label=cfg.feature,
        )
        return ("PASS" if ok else "FAIL"), reasons

    # Without explicit `feature`, check inherited CDS features or raw insert coding frame.
    cds_feats = [f for f in assembled.current.features if f.type.upper() == "CDS"]
    if cds_feats:
        all_reasons: list[str] = []
        passed = True
        for feat in cds_feats:
            sub = CircularInterval(start=feat.start, end=feat.end, strand=feat.strand).extract(
                seq, assembled.topology, orient_by_strand=True, molecule="DNA"
            )
            ok, reasons = _translate_coding_span(
                sub,
                genetic_code=cfg.genetic_code,
                stop_codon_policy=cfg.stop_codon_policy,
                context_label=feat.label or feat.id,
            )
            if not ok:
                passed = False
                all_reasons.extend(reasons)
        return ("PASS" if passed else "FAIL"), all_reasons

    ins_seq = _extract_circular_slice(seq, assembled.topology, insert_start, insert_end)
    if insert_orientation == -1:
        ins_seq = reverse_complement(ins_seq, "DNA")
    ok, reasons = _translate_coding_span(
        ins_seq,
        genetic_code=cfg.genetic_code,
        stop_codon_policy=cfg.stop_codon_policy,
        context_label=assembled.id,
    )
    return ("PASS" if ok else "FAIL"), reasons


def _process_single_insert(task: _InsertTask) -> _InsertResult:
    """Top-level picklable worker executing primer design -> PCR -> assembly -> QC."""
    plan = CampaignPlan.model_validate_json(task.plan_json)
    insert_orig = SequenceRecord.model_validate_json(task.insert_json)
    backbone_rec = SequenceRecord.model_validate_json(task.backbone.record_json)
    backbone_left = (
        TerminalEnd.model_validate_json(task.backbone.left_end_json)
        if task.backbone.left_end_json is not None
        else None
    )
    backbone_right = (
        TerminalEnd.model_validate_json(task.backbone.right_end_json)
        if task.backbone.right_end_json is not None
        else None
    )
    ctx = ActionContext(workspace_root=Path(task.workspace_root), surface="campaign")
    assembly = plan.assembly
    ps = plan.primer_settings

    try:
        if assembly.method == "gibson":
            assembled, primers, ins_start, ins_end, ins_ori, fid, conflicts, warnings = _assemble_gibson(
                backbone_rec, insert_orig, assembly, ps, ctx
            )
        elif assembly.method == "golden_gate":
            assembled, primers, ins_start, ins_end, ins_ori, fid, conflicts, warnings = _assemble_golden_gate(
                backbone_rec, backbone_left, backbone_right, insert_orig, assembly, ps, ctx
            )
        else:
            assembled, primers, ins_start, ins_end, ins_ori, fid, conflicts, warnings = _assemble_ligation(
                backbone_rec, backbone_left, backbone_right, insert_orig, assembly, ps, ctx
            )

        # Ensure all history nodes carry timestamp_utc = None for strict determinism.
        clean_hist = [
            node.model_copy(update={"timestamp_utc": None}, deep=True)
            for node in assembled.history
        ]
        assembled = assembled.model_copy(update={"history": clean_hist}, deep=True)

        frame_status, frame_msgs = _evaluate_in_frame_check(
            assembled,
            insert_start=ins_start,
            insert_end=ins_end,
            insert_orientation=ins_ori,
            cfg=assembly.in_frame_check,
        )
        warnings.extend(frame_msgs)

        if frame_status == "FAIL" and assembly.in_frame_check is not None and assembly.in_frame_check.require_ok:
            raise BiologicalFailureError("; ".join(frame_msgs) or "In-frame check failed.", code="FRAME_CHECK_FAILED")

        if not primers:
            primer_qc: Literal["PASS", "WARN", "NA"] = "NA"
        elif all(p.qc_passed for p in primers):
            primer_qc = "PASS"
        else:
            primer_qc = "WARN"

        return _InsertResult(
            input_index=task.input_index,
            construct_id=insert_orig.id,
            status="PASS",
            record_json=assembled.model_dump_json(),
            length_bp=assembled.current.length,
            sha256=assembled.current.sha256,
            assembly_method=assembly.method,
            assembly_fidelity=fid,
            in_frame_status=frame_status,
            primer_pair_qc=primer_qc,
            internal_site_conflicts=conflicts,
            primers=primers,
            warnings=tuple(dict.fromkeys(warnings)),
        )
    except Exception as exc:
        if task.fail_fast:
            raise
        return _InsertResult(
            input_index=task.input_index,
            construct_id=insert_orig.id,
            status="FAIL",
            record_json=None,
            length_bp=0,
            sha256="",
            assembly_method=assembly.method,
            assembly_fidelity=None,
            in_frame_status="FAIL" if assembly.in_frame_check is not None else "SKIP",
            primer_pair_qc="NA",
            internal_site_conflicts=0,
            primers=(),
            warnings=(f"{type(exc).__name__}: {exc}",),
        )


def _assign_plate_well(oligo_index: int, plate_format: Literal["96", "384"]) -> str:
    """Assign deterministic row-major plate well coordinates (`A01`..`H12` or `A01`..`P24`)."""
    if plate_format == "96":
        n_rows, n_cols = 8, 12
    else:
        n_rows, n_cols = 16, 24
    per_plate = n_rows * n_cols
    plate_num = oligo_index // per_plate + 1
    within = oligo_index % per_plate
    row_letter = chr(ord("A") + (within // n_cols))
    col_num = (within % n_cols) + 1
    base = f"{row_letter}{col_num:02d}"
    return base if plate_num == 1 else f"P{plate_num}-{base}"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(65536):
            h.update(chunk)
    return h.hexdigest()


def _write_tsv_file(path: Path, columns: Sequence[str], rows: Sequence[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(columns), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _render_report_markdown(
    plan: CampaignPlan,
    backbone_rec: SequenceRecord,
    summaries: Sequence[CampaignConstructSummary],
    primer_rows: Sequence[CampaignPrimerRow],
) -> str:
    passed = sum(1 for s in summaries if s.status == "PASS")
    failed = len(summaries) - passed
    lines: list[str] = [
        f"# Cloning Campaign Report: {plan.campaign_name}",
        "",
        ATTRIBUTION,
        "",
        "## Overview",
        "",
        f"- **Schema**: `{NKLPLAN_SCHEMA_VERSION}`",
        f"- **Seed**: `{plan.seed}`",
        f"- **Backbone**: `{backbone_rec.id}` (`{backbone_rec.current.length} bp`, sha256 `{backbone_rec.current.sha256}`)",
        f"- **Backbone Prep Method**: `{plan.backbone_prep.method}`",
        f"- **Assembly Method**: `{plan.assembly.method}`",
        f"- **Plate Format**: `{plan.primer_settings.plate_format}-well`",
        f"- **Constructs**: `{passed}/{len(summaries)} PASS`, `{failed} FAIL`",
        f"- **Primers Designed**: `{len(primer_rows)}`",
        "",
        "## Construct QC Summary",
        "",
        "| Construct_ID | Status | Length_bp | In_Frame_Status | Primer_Pair_QC | Internal_Site_Conflicts | SHA256 (12) |",
        "| --- | --- | ---: | --- | --- | ---: | --- |",
    ]
    for s in summaries:
        short_sha = s.sha256[:12] if s.sha256 else "-"
        lines.append(
            f"| {s.construct_id} | {s.status} | {s.length_bp} | {s.in_frame_status} | "
            f"{s.primer_pair_qc} | {s.internal_site_conflicts} | `{short_sha}` |"
        )
    lines.append("")
    return "\n".join(lines)


def _render_report_html(
    plan: CampaignPlan,
    backbone_rec: SequenceRecord,
    summaries: Sequence[CampaignConstructSummary],
    primer_rows: Sequence[CampaignPrimerRow],
) -> str:
    passed = sum(1 for s in summaries if s.status == "PASS")
    failed = len(summaries) - passed
    esc = html.escape
    row_html: list[str] = []
    for s in summaries:
        short_sha = esc(s.sha256[:12] if s.sha256 else "-")
        badge_cls = "pass" if s.status == "PASS" else "fail"
        row_html.append(
            "<tr>"
            f"<td>{esc(s.construct_id)}</td>"
            f"<td><span class='badge {badge_cls}'>{esc(s.status)}</span></td>"
            f"<td>{s.length_bp}</td>"
            f"<td>{esc(s.in_frame_status)}</td>"
            f"<td>{esc(s.primer_pair_qc)}</td>"
            f"<td>{s.internal_site_conflicts}</td>"
            f"<td><code>{short_sha}</code></td>"
            "</tr>"
        )
    table_body = "\n".join(row_html)
    return (
        "<!DOCTYPE html>\n"
        "<html lang=\"en\">\n"
        "<head>\n"
        "  <meta charset=\"utf-8\" />\n"
        f"  <title>NuklAIn Campaign Report — {esc(plan.campaign_name)}</title>\n"
        "  <style>\n"
        "    body { font-family: system-ui, -apple-system, sans-serif; margin: 2rem; color: #16202a; background: #f8fafc; }\n"
        "    h1 { margin-bottom: 0.25rem; }\n"
        "    .meta { display: flex; flex-wrap: wrap; gap: 1rem; margin: 1rem 0 1.5rem; }\n"
        "    .card { background: #fff; border: 1px solid #cbd5e1; border-radius: 8px; padding: 0.75rem 1rem; }\n"
        "    table { width: 100%; border-collapse: collapse; background: #fff; border: 1px solid #cbd5e1; }\n"
        "    th, td { text-align: left; padding: 0.5rem 0.75rem; border-bottom: 1px solid #e2e8f0; font-size: 0.9rem; }\n"
        "    th { background: #f1f5f9; }\n"
        "    .badge.pass { color: #166534; font-weight: 600; }\n"
        "    .badge.fail { color: #991b1b; font-weight: 600; }\n"
        "    footer { margin-top: 2rem; font-size: 0.85rem; color: #475569; }\n"
        "  </style>\n"
        "</head>\n"
        "<body>\n"
        f"  <h1>Cloning Campaign Report: {esc(plan.campaign_name)}</h1>\n"
        "  <div class=\"meta\">\n"
        f"    <div class=\"card\"><strong>Backbone:</strong> {esc(backbone_rec.id)} ({backbone_rec.current.length} bp)</div>\n"
        f"    <div class=\"card\"><strong>Prep / Assembly:</strong> {esc(plan.backbone_prep.method)} / {esc(plan.assembly.method)}</div>\n"
        f"    <div class=\"card\"><strong>Plate:</strong> {esc(plan.primer_settings.plate_format)}-well</div>\n"
        f"    <div class=\"card\"><strong>Constructs:</strong> {passed}/{len(summaries)} PASS ({failed} FAIL)</div>\n"
        f"    <div class=\"card\"><strong>Primers:</strong> {len(primer_rows)}</div>\n"
        "  </div>\n"
        "  <table>\n"
        "    <thead><tr><th>Construct</th><th>Status</th><th>Length (bp)</th><th>Frame QC</th><th>Primer QC</th><th>Internal Sites</th><th>SHA256 (12)</th></tr></thead>\n"
        f"    <tbody>\n{table_body}\n    </tbody>\n"
        "  </table>\n"
        f"  <footer>{esc(ATTRIBUTION)}</footer>\n"
        "</body>\n"
        "</html>\n"
    )


def run_campaign(
    plan: CampaignPlan,
    *,
    workspace_root: Path | None = None,
    plan_dir: Path | None = None,
    out_dir_override: str | Path | None = None,
    workers_override: int | None = None,
    plate_format_override: Literal["96", "384"] | None = None,
    export_formats_override: Sequence[ExportFormat] | None = None,
    fail_fast: bool = False,
) -> CampaignResult:
    """Execute a full `.nklplan.toml` cloning campaign with deterministic parallel outputs."""
    ws = (workspace_root or Path.cwd()).resolve()

    effective_primer_settings = plan.primer_settings
    if plate_format_override is not None:
        effective_primer_settings = effective_primer_settings.model_copy(
            update={"plate_format": plate_format_override}
        )
    effective_outputs = plan.outputs
    if export_formats_override is not None:
        effective_outputs = effective_outputs.model_copy(
            update={"formats": list(export_formats_override)}
        )

    effective_workers = workers_override if workers_override is not None else plan.workers
    effective_plan = plan.model_copy(
        update={
            "primer_settings": effective_primer_settings,
            "outputs": effective_outputs,
        }
    )

    out_dir = _resolve_output_dir(
        out_dir_override if out_dir_override is not None else effective_plan.outputs.dir,
        workspace_root=ws,
    )
    out_dir.mkdir(parents=True, exist_ok=True)
    constructs_dir = out_dir / "constructs"
    constructs_dir.mkdir(parents=True, exist_ok=True)

    backbone_orig = _load_backbone_record(effective_plan, workspace_root=ws, plan_dir=plan_dir)
    inserts = _load_insert_records(effective_plan, workspace_root=ws, plan_dir=plan_dir)

    ctx = ActionContext(workspace_root=ws, surface="campaign")
    prepared_backbone = _prepare_backbone(
        backbone_orig,
        effective_plan.backbone_prep,
        effective_plan.primer_settings,
        ctx,
    )

    plan_json = effective_plan.model_dump_json()
    ws_str = str(ws)
    tasks = [
        _InsertTask(
            input_index=idx,
            insert_json=ins.model_dump_json(),
            backbone=prepared_backbone,
            plan_json=plan_json,
            workspace_root=ws_str,
            fail_fast=fail_fast,
        )
        for idx, ins in enumerate(inserts)
    ]

    if effective_workers <= 1 or len(tasks) <= 1:
        raw_results = [_process_single_insert(task) for task in tasks]
    else:
        max_pool_workers = min(effective_workers, len(tasks))
        with ProcessPoolExecutor(max_workers=max_pool_workers) as pool:
            raw_results = list(pool.map(_process_single_insert, tasks))

    ordered_results = sorted(raw_results, key=lambda r: r.input_index)

    summaries: list[CampaignConstructSummary] = []
    primer_rows: list[CampaignPrimerRow] = []
    oligo_idx = 0
    formats = list(effective_plan.outputs.formats)

    for res in ordered_results:
        rel_files: list[str] = []
        if res.status == "PASS" and res.record_json is not None:
            assembled_rec = SequenceRecord.model_validate_json(res.record_json)
            for fmt in formats:
                ext = default_extension(fmt, molecule="DNA")
                dst = constructs_dir / f"{res.construct_id}{ext}"
                save_sequence(assembled_rec, dst, format=fmt)
                rel_files.append(f"constructs/{dst.name}")

        for pr in res.primers:
            well = _assign_plate_well(oligo_idx, effective_plan.primer_settings.plate_format)
            oligo_idx += 1
            primer_rows.append(
                CampaignPrimerRow(
                    well=well,
                    oligo_name=pr.oligo_name,
                    construct_id=res.construct_id,
                    direction=pr.direction,
                    sequence_5_to_3=pr.sequence,
                    length=pr.length,
                    binding_tm=pr.binding_tm,
                    full_tm=pr.full_tm,
                    hairpin_tm=pr.hairpin_tm,
                    dimer_dg=pr.dimer_dg,
                )
            )

        summaries.append(
            CampaignConstructSummary(
                input_index=res.input_index,
                construct_id=res.construct_id,
                status=res.status,
                length_bp=res.length_bp,
                sha256=res.sha256,
                assembly_method=res.assembly_method,
                assembly_fidelity=res.assembly_fidelity,
                in_frame_status=res.in_frame_status,
                primer_pair_qc=res.primer_pair_qc,
                internal_site_conflicts=res.internal_site_conflicts,
                warnings=list(res.warnings),
                output_files=rel_files,
            )
        )

    primers_tsv_path: Path | None = None
    if effective_plan.outputs.export_primers_tsv:
        primers_tsv_path = out_dir / "primers_order.tsv"
        _write_tsv_file(
            primers_tsv_path,
            _PRIMER_TSV_COLUMNS,
            [
                {
                    "Well": r.well,
                    "Oligo_Name": r.oligo_name,
                    "Construct_ID": r.construct_id,
                    "Direction": r.direction,
                    "Sequence_5_to_3": r.sequence_5_to_3,
                    "Length": r.length,
                    "Binding_Tm": r.binding_tm,
                    "Full_Tm": r.full_tm,
                    "Hairpin_Tm": r.hairpin_tm,
                    "Dimer_dG": r.dimer_dg,
                }
                for r in primer_rows
            ],
        )

    qc_tsv_path: Path | None = None
    if effective_plan.outputs.export_qc_tsv:
        qc_tsv_path = out_dir / "campaign_qc.tsv"
        _write_tsv_file(
            qc_tsv_path,
            _QC_TSV_COLUMNS,
            [
                {
                    "Construct_ID": s.construct_id,
                    "Status": s.status,
                    "Length_bp": s.length_bp,
                    "Assembly_Method": s.assembly_method,
                    "Assembly_Fidelity": "" if s.assembly_fidelity is None else f"{s.assembly_fidelity:.4f}",
                    "In_Frame_Status": s.in_frame_status,
                    "Primer_Pair_QC": s.primer_pair_qc,
                    "Internal_Site_Conflicts": s.internal_site_conflicts,
                    "Warnings": "; ".join(s.warnings),
                    "Output_Files": ",".join(s.output_files),
                }
                for s in summaries
            ],
        )

    report_md_path: Path | None = None
    report_html_path: Path | None = None
    if effective_plan.outputs.export_summary_report:
        report_md_path = out_dir / "campaign_report.md"
        report_md_path.write_text(
            _render_report_markdown(effective_plan, backbone_orig, summaries, primer_rows),
            encoding="utf-8",
            newline="\n",
        )
        report_html_path = out_dir / "campaign_report.html"
        report_html_path.write_text(
            _render_report_html(effective_plan, backbone_orig, summaries, primer_rows),
            encoding="utf-8",
            newline="\n",
        )

    # Record deterministic SHA-256 digests of all emitted artifacts using relative paths only
    # (omits runtime worker count and local filesystem paths so workers=1 vs workers=N match bit-for-bit).
    artifact_digests: dict[str, dict[str, Any]] = {}
    for s in summaries:
        for rel in s.output_files:
            fpath = out_dir / rel
            artifact_digests[rel] = {
                "path": rel,
                "bytes": fpath.stat().st_size,
                "sha256": _sha256_file(fpath),
            }
    for rel_extra in ("primers_order.tsv", "campaign_qc.tsv", "campaign_report.md", "campaign_report.html"):
        fpath = out_dir / rel_extra
        if fpath.is_file():
            artifact_digests[rel_extra] = {
                "path": rel_extra,
                "bytes": fpath.stat().st_size,
                "sha256": _sha256_file(fpath),
            }

    passed_count = sum(1 for s in summaries if s.status == "PASS")
    failed_count = len(summaries) - passed_count
    manifest_payload: dict[str, Any] = {
        "schema": NKLPLAN_SCHEMA_VERSION,
        "attribution": ATTRIBUTION,
        "campaign_name": effective_plan.campaign_name,
        "seed": effective_plan.seed,
        "backbone_id": backbone_orig.id,
        "backbone_sha256": backbone_orig.current.sha256,
        "backbone_prep_method": effective_plan.backbone_prep.method,
        "assembly_method": effective_plan.assembly.method,
        "plate_format": effective_plan.primer_settings.plate_format,
        "formats": formats,
        "total_constructs": len(summaries),
        "passed_constructs": passed_count,
        "failed_constructs": failed_count,
        "primer_count": len(primer_rows),
        "constructs": [copy.deepcopy(s.model_dump(mode="json")) for s in summaries],
        "artifacts": artifact_digests,
    }
    manifest_path = out_dir / "campaign_manifest.json"
    manifest_path.write_text(canonical_json_dumps(manifest_payload) + "\n", encoding="utf-8", newline="\n")

    return CampaignResult(
        campaign_name=effective_plan.campaign_name,
        seed=effective_plan.seed,
        workers_requested=effective_workers,
        assembly_method=effective_plan.assembly.method,
        backbone_prep_method=effective_plan.backbone_prep.method,
        backbone_id=backbone_orig.id,
        backbone_sha256=backbone_orig.current.sha256,
        out_dir=str(out_dir),
        total_constructs=len(summaries),
        passed_constructs=passed_count,
        failed_constructs=failed_count,
        primer_count=len(primer_rows),
        primers_tsv_path=str(primers_tsv_path) if primers_tsv_path is not None else None,
        qc_tsv_path=str(qc_tsv_path) if qc_tsv_path is not None else None,
        manifest_path=str(manifest_path),
        report_md_path=str(report_md_path) if report_md_path is not None else None,
        report_html_path=str(report_html_path) if report_html_path is not None else None,
        constructs=summaries,
        primers=primer_rows,
        warnings=list(prepared_backbone.warnings),
    )
