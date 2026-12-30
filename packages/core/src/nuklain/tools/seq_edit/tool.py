"""Pure deterministic circular/linear sequence editor and ActionSpec export for `seq_edit`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import itertools
from pathlib import Path
from typing import Any

from nuklain.history.dag import checkout_state, diff_ops, diff_states, record_operation
from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.model import (
    CircularInterval,
    CurrentState,
    Feature,
    Primer,
    SequenceRecord,
    Structure3DRef,
    Topology,
    chunk_sequence_80,
    compute_seq_sha256,
    project_interval_annotations,
    reverse_complement,
)
from nuklain.registry.recorder import BiologicalFailureError, InvalidToolArgumentError
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.digest.enzymes import match_iupac_window, resolve_enzymes
from nuklain.tools.primer_design.thermo import calc_tm
from nuklain.tools.seq_edit.schema import InputModel, OutputModel, SettingsModel
from nuklain.tools.soe_pcr.linkers import load_codon_usage_table
from nuklain.tools.translate.codon_tables import GeneticCodeTable, get_genetic_code

_MANIFEST = load_tool_manifest(__file__)


def _normalize_seq(raw: str | None) -> str:
    if raw is None:
        return ""
    return "".join(raw.split()).upper()


def _next_feature_id(features: list[Feature]) -> str:
    existing = {f.id for f in features}
    idx = len(features) + 1
    while f"f{idx}" in existing:
        idx += 1
    return f"f{idx}"


def _remap_span_insert(
    start: int,
    end: int,
    pos: int,
    ins_len: int,
    seq_len: int,
) -> tuple[int, int]:
    if ins_len == 0:
        return start, end
    if start == 0 and end == seq_len and seq_len > 0:
        return (0, seq_len + ins_len) if pos > 0 else (ins_len, seq_len + ins_len)
    if start <= end:
        if end <= pos:
            return start, end
        if start >= pos:
            return start + ins_len, end + ins_len
        return start, end + ins_len
    if pos <= end:
        if pos < end:
            return start + ins_len, end + ins_len
        return start + ins_len, end
    if pos >= start:
        if pos == start:
            return start + ins_len, end
        return start, end
    return start + ins_len, end


def _remap_linear_delete(
    start: int,
    end: int,
    del_start: int,
    del_end: int,
) -> tuple[int, int] | None:
    del_len = del_end - del_start
    if del_len == 0:
        return start, end
    if start == end:
        if del_start <= start < del_end:
            return None
        shift = del_len if start >= del_end else 0
        return start - shift, end - shift
    if start >= del_start and end <= del_end:
        return None

    def _shift_pt(x: int) -> int:
        if x <= del_start:
            return x
        if x >= del_end:
            return x - del_len
        return del_start

    ns, ne = _shift_pt(start), _shift_pt(end)
    if ns >= ne:
        return None
    return ns, ne


def _remap_span_delete_once(
    start: int,
    end: int,
    del_start: int,
    del_end: int,
    seq_len: int,
) -> tuple[int, int] | None:
    if start <= end:
        return _remap_linear_delete(start, end, del_start, del_end)
    seg1 = _remap_linear_delete(start, seq_len, del_start, del_end)
    seg2 = _remap_linear_delete(0, end, del_start, del_end)
    if seg1 is not None and seg2 is not None:
        if seg1[0] == seg2[1]:
            return 0, seq_len - (del_end - del_start)
        return seg1[0], seg2[1]
    return seg1 if seg1 is not None else seg2


def _remap_span_delete(
    start: int,
    end: int,
    del_start: int,
    del_end: int,
    seq_len: int,
) -> tuple[int, int] | None:
    if del_start <= del_end:
        return _remap_span_delete_once(start, end, del_start, del_end, seq_len)
    first = _remap_span_delete_once(start, end, del_start, seq_len, seq_len)
    if first is None:
        return None
    return _remap_span_delete_once(first[0], first[1], 0, del_end, del_start)


def _remap_linear_replace(
    start: int,
    end: int,
    rep_start: int,
    rep_end: int,
    rep_len: int,
) -> tuple[int, int] | None:
    if start == end:
        if rep_start <= start < rep_end:
            return None
        delta = rep_len - (rep_end - rep_start)
        pt = start + delta if start >= rep_end else start
        return pt, pt
    if start >= rep_start and end <= rep_end:
        return None
    delta = rep_len - (rep_end - rep_start)
    if start <= rep_start:
        ns = start
    elif start >= rep_end:
        ns = start + delta
    else:
        ns = rep_start + rep_len

    if end <= rep_start:
        ne = end
    elif end >= rep_end:
        ne = end + delta
    else:
        ne = rep_start

    if ns >= ne:
        return None
    return ns, ne


def _remap_span_replace_linear_op(
    start: int,
    end: int,
    rep_start: int,
    rep_end: int,
    rep_len: int,
    seq_len: int,
) -> tuple[int, int] | None:
    if start <= end:
        return _remap_linear_replace(start, end, rep_start, rep_end, rep_len)
    seg1 = _remap_linear_replace(start, seq_len, rep_start, rep_end, rep_len)
    seg2 = _remap_linear_replace(0, end, rep_start, rep_end, rep_len)
    delta = rep_len - (rep_end - rep_start)
    if seg1 is not None and seg2 is not None:
        if seg1[0] == seg2[1]:
            return 0, seq_len + delta
        return seg1[0], seg2[1]
    return seg1 if seg1 is not None else seg2


def _remap_span_replace(
    start: int,
    end: int,
    rep_start: int,
    rep_end: int,
    rep_len: int,
    seq_len: int,
) -> tuple[int, int] | None:
    if rep_start <= rep_end:
        return _remap_span_replace_linear_op(start, end, rep_start, rep_end, rep_len, seq_len)
    tail_len = seq_len - rep_start
    if rep_len == tail_len + rep_end:
        # In-place equal-length replacement across the circular origin keeps coordinates intact.
        return start, end
    step1 = _remap_span_replace_linear_op(start, end, 0, rep_end, rep_len, seq_len)
    if step1 is None:
        return None
    delta = rep_len - rep_end
    new_len = seq_len + delta
    return _remap_span_delete_once(step1[0], step1[1], rep_start + delta, new_len, new_len)


def _check_frameshift_warnings(
    features: list[Feature],
    *,
    seq_len: int,
    topology: Topology,
    edit_start: int,
    edit_end: int,
    delta: int,
    shift_reading_frames: bool,
) -> list[str]:
    if not shift_reading_frames or delta % 3 == 0:
        return []
    warnings: list[str] = []
    for feat in features:
        if feat.type.upper() != "CDS":
            continue
        iv = feat.to_interval()
        if edit_start == edit_end:
            touches = iv.contains(edit_start, seq_len, topology) and edit_start != feat.start
        else:
            touches = (
                iv.contains(edit_start, seq_len, topology)
                or iv.contains(max(0, edit_end - 1), seq_len, topology)
            )
        if touches:
            sign = "+" if delta > 0 else ""
            label = feat.label or feat.id
            warnings.append(
                f"Frameshift warning: edit altered CDS '{label}' ({feat.id}) by {sign}{delta} bp (not a multiple of 3)."
            )
    return warnings


def _build_candidate_state(
    template: SequenceRecord,
    new_seq: str,
    new_features: list[Feature],
    new_primers: list[Primer],
    new_structures_3d: list[Structure3DRef] | None = None,
) -> SequenceRecord:
    return template.model_copy(
        update={
            "current": CurrentState(
                length=len(new_seq),
                sha256=compute_seq_sha256(new_seq),
                seq=chunk_sequence_80(new_seq),
                features=new_features,
                primers=new_primers,
                structures_3d=(
                    list(new_structures_3d)
                    if new_structures_3d is not None
                    else list(template.current.structures_3d)
                ),
                methylation=dict(template.current.methylation),
                notes=template.current.notes,
            )
        }
    )


def _apply_structural_edit(
    record: SequenceRecord,
    *,
    new_seq: str,
    new_features: list[Feature],
    new_primers: list[Primer],
    params: dict[str, Any],
    actor: str,
    result_topology: Topology | None = None,
    new_structures_3d: list[Structure3DRef] | None = None,
) -> SequenceRecord:
    candidate = _build_candidate_state(
        record,
        new_seq,
        new_features,
        new_primers,
        new_structures_3d=new_structures_3d,
    )
    diff = diff_states(record, candidate)
    updated = record_operation(
        record,
        tool="seq_edit",
        patch=diff.patch,
        actor=actor,  # type: ignore[arg-type]
        params=params,
    )
    current_update: dict[str, Any] = {"primers": new_primers}
    if new_structures_3d is not None:
        current_update["structures_3d"] = list(new_structures_3d)
    rec_update: dict[str, Any] = {"current": updated.current.model_copy(update=current_update)}
    if result_topology is not None and result_topology != updated.topology:
        rec_update["topology"] = result_topology
    return updated.model_copy(update=rec_update)


def _remap_primers_insert(
    primers: list[Primer], pos: int, ins_len: int, seq_len: int
) -> list[Primer]:
    out: list[Primer] = []
    for p in primers:
        if p.start == 0 and p.end == 0:
            out.append(p.model_copy())
        else:
            ns, ne = _remap_span_insert(p.start, p.end, pos, ins_len, seq_len)
            out.append(p.model_copy(update={"start": ns, "end": ne}))
    return out


def _remap_primers_delete(
    primers: list[Primer], del_start: int, del_end: int, seq_len: int
) -> list[Primer]:
    out: list[Primer] = []
    for p in primers:
        if p.start == 0 and p.end == 0:
            out.append(p.model_copy())
        else:
            mapped = _remap_span_delete(p.start, p.end, del_start, del_end, seq_len)
            if mapped is not None:
                out.append(p.model_copy(update={"start": mapped[0], "end": mapped[1]}))
    return out


def _remap_primers_replace(
    primers: list[Primer], rep_start: int, rep_end: int, rep_len: int, seq_len: int
) -> list[Primer]:
    out: list[Primer] = []
    for p in primers:
        if p.start == 0 and p.end == 0:
            out.append(p.model_copy())
        else:
            mapped = _remap_span_replace(p.start, p.end, rep_start, rep_end, rep_len, seq_len)
            if mapped is not None:
                out.append(p.model_copy(update={"start": mapped[0], "end": mapped[1]}))
    return out


def _remap_features_for_slice(
    features: list[Feature],
    slice_start: int,
    sub_len: int,
    seq_len: int,
    topology: Topology,
    strand: int,
) -> list[Feature]:
    if sub_len == 0:
        return []
    kept: list[Feature] = []
    for feat in features:
        iv = feat.to_interval()
        if topology == "circular" and seq_len > 0:
            rot = iv.rotate(slice_start, seq_len)
            if rot.spans_origin():
                continue
            ns, ne = rot.start, rot.end
        else:
            if iv.start < slice_start or iv.end > slice_start + sub_len:
                continue
            ns = iv.start - slice_start
            ne = iv.end - slice_start
        if ns < 0 or ne > sub_len:
            continue
        new_strand = feat.strand
        if strand == -1:
            flipped = CircularInterval(start=ns, end=ne, strand=feat.strand).flip(sub_len, "linear")
            ns, ne, new_strand = flipped.start, flipped.end, flipped.strand
        kept.append(feat.model_copy(update={"start": ns, "end": ne, "strand": new_strand}))
    return kept


def _execute_slice(record: SequenceRecord, inp: InputModel, settings: SettingsModel) -> SequenceRecord:
    if inp.start is None or inp.end is None:
        raise ValueError("`start` and `end` are required for `slice`.")
    seq = record.sequence_str()
    seq_len = len(seq)
    iv = CircularInterval(start=inp.start, end=inp.end, strand=inp.strand)
    new_seq = iv.extract(
        seq,
        record.topology,
        orient_by_strand=(inp.strand == -1),
        molecule=record.molecule,
    )
    sub_len = len(new_seq)
    out_topo: Topology = inp.result_topology or (
        record.topology if (inp.start == 0 and inp.end == seq_len) else "linear"
    )
    if record.molecule == "PROTEIN":
        out_topo = "linear"

    if settings.preserve_features:
        new_features, new_primers, new_structs = project_interval_annotations(
            record,
            extract_start=inp.start,
            extract_len=sub_len,
            reverse_complemented=(inp.strand == -1),
            lead_offset=0,
            total_out_len=sub_len,
            out_topology=out_topo,
            include_partial=True,
        )
    else:
        new_features, new_primers, new_structs = [], [], []
    updated_sliced = _apply_structural_edit(
        record,
        new_seq=new_seq,
        new_features=new_features,
        new_primers=new_primers,
        params={
            "operation": "slice",
            "start": inp.start,
            "end": inp.end,
            "strand": inp.strand,
            "result_topology": out_topo,
        },
        actor=inp.actor,
        result_topology=out_topo,
        new_structures_3d=new_structs,
    )
    derived_id = (
        inp.product_id
        or (inp.output_path.stem if inp.output_path is not None else f"{record.id}_slice_{inp.start}_{inp.end}")
    )
    return updated_sliced.model_copy(update={"id": derived_id})


def _execute_insert(
    record: SequenceRecord, inp: InputModel, settings: SettingsModel
) -> tuple[SequenceRecord, list[str]]:
    if inp.position is None:
        raise ValueError("`position` is required for `insert`.")
    ins_seq = _normalize_seq(inp.sequence)
    if not ins_seq:
        raise ValueError("Non-empty `sequence` is required for `insert`.")

    seq = record.sequence_str()
    seq_len = len(seq)
    pos = inp.position
    if record.topology == "circular" and seq_len > 0:
        if pos < 0 or pos > seq_len:
            raise ValueError(f"Insert position {pos} out of bounds for length {seq_len}.")
    elif pos < 0 or pos > seq_len:
        raise ValueError(f"Insert position {pos} out of bounds for length {seq_len}.")

    warnings = _check_frameshift_warnings(
        record.current.features,
        seq_len=seq_len,
        topology=record.topology,
        edit_start=pos,
        edit_end=pos,
        delta=len(ins_seq),
        shift_reading_frames=settings.shift_reading_frames,
    )

    new_seq = seq[:pos] + ins_seq + seq[pos:]
    if settings.preserve_features:
        new_features = [
            f.model_copy(
                update={
                    "start": ns,
                    "end": ne,
                }
            )
            for f in record.current.features
            for ns, ne in (_remap_span_insert(f.start, f.end, pos, len(ins_seq), seq_len),)
        ]
        new_primers = _remap_primers_insert(record.current.primers, pos, len(ins_seq), seq_len)
    else:
        new_features = []
        new_primers = []

    updated = _apply_structural_edit(
        record,
        new_seq=new_seq,
        new_features=new_features,
        new_primers=new_primers,
        params={"operation": "insert", "position": pos, "length": len(ins_seq)},
        actor=inp.actor,
    )
    return updated, warnings


def _execute_delete(
    record: SequenceRecord, inp: InputModel, settings: SettingsModel
) -> tuple[SequenceRecord, list[str]]:
    if inp.start is None or inp.end is None:
        raise ValueError("`start` and `end` are required for `delete`.")
    seq = record.sequence_str()
    seq_len = len(seq)
    iv = CircularInterval(start=inp.start, end=inp.end, strand=1)
    del_len = iv.length(seq_len, record.topology)
    if seq_len >= 500 and del_len > 0.8 * seq_len and not inp.allow_mass_deletion:
        raise BiologicalFailureError(
            f"Refused mass deletion: deleting {del_len} bp of {seq_len} bp (>80%). "
            "Pass `allow_mass_deletion=True` to confirm, or use `operation='slice'` to extract a region.",
            code="MASS_DELETION_BLOCKED",
        )

    warnings = _check_frameshift_warnings(
        record.current.features,
        seq_len=seq_len,
        topology=record.topology,
        edit_start=inp.start,
        edit_end=inp.end,
        delta=-del_len,
        shift_reading_frames=settings.shift_reading_frames,
    )

    if inp.start <= inp.end:
        new_seq = seq[: inp.start] + seq[inp.end :]
    else:
        new_seq = seq[inp.end : inp.start]

    if settings.preserve_features:
        new_features: list[Feature] = []
        for feat in record.current.features:
            mapped = _remap_span_delete(feat.start, feat.end, inp.start, inp.end, seq_len)
            if mapped is not None:
                new_features.append(feat.model_copy(update={"start": mapped[0], "end": mapped[1]}))
        new_primers = _remap_primers_delete(record.current.primers, inp.start, inp.end, seq_len)
    else:
        new_features = []
        new_primers = []

    updated = _apply_structural_edit(
        record,
        new_seq=new_seq,
        new_features=new_features,
        new_primers=new_primers,
        params={"operation": "delete", "start": inp.start, "end": inp.end},
        actor=inp.actor,
    )
    return updated, warnings


def _execute_replace(
    record: SequenceRecord, inp: InputModel, settings: SettingsModel
) -> tuple[SequenceRecord, list[str]]:
    if inp.start is None or inp.end is None:
        raise ValueError("`start` and `end` are required for `replace`.")
    rep_seq = _normalize_seq(inp.sequence)
    seq = record.sequence_str()
    seq_len = len(seq)
    iv = CircularInterval(start=inp.start, end=inp.end, strand=1)
    old_len = iv.length(seq_len, record.topology)
    net_del = old_len - len(rep_seq)
    if seq_len >= 500 and net_del > 0.8 * seq_len and not inp.allow_mass_deletion:
        raise BiologicalFailureError(
            f"Refused mass-deletion replace: net loss of {net_del} bp on {seq_len} bp construct (>80%). "
            "Pass `allow_mass_deletion=True` to confirm, or use `operation='slice'`.",
            code="MASS_DELETION_BLOCKED",
        )
    delta = len(rep_seq) - old_len

    warnings = _check_frameshift_warnings(
        record.current.features,
        seq_len=seq_len,
        topology=record.topology,
        edit_start=inp.start,
        edit_end=inp.end,
        delta=delta,
        shift_reading_frames=settings.shift_reading_frames,
    )

    if inp.start <= inp.end:
        new_seq = seq[: inp.start] + rep_seq + seq[inp.end :]
    else:
        tail_len = seq_len - inp.start
        remaining = seq[inp.end : inp.start]
        if len(rep_seq) == tail_len + inp.end:
            new_seq = rep_seq[tail_len:] + remaining + rep_seq[:tail_len]
        else:
            new_seq = rep_seq + remaining

    if settings.preserve_features:
        new_features: list[Feature] = []
        for feat in record.current.features:
            mapped = _remap_span_replace(
                feat.start, feat.end, inp.start, inp.end, len(rep_seq), seq_len
            )
            if mapped is not None:
                new_features.append(feat.model_copy(update={"start": mapped[0], "end": mapped[1]}))
        new_primers = _remap_primers_replace(
            record.current.primers, inp.start, inp.end, len(rep_seq), seq_len
        )
    else:
        new_features = []
        new_primers = []

    updated = _apply_structural_edit(
        record,
        new_seq=new_seq,
        new_features=new_features,
        new_primers=new_primers,
        params={
            "operation": "replace",
            "start": inp.start,
            "end": inp.end,
            "length": len(rep_seq),
        },
        actor=inp.actor,
    )
    return updated, warnings


def _execute_revcomp(
    record: SequenceRecord, inp: InputModel, settings: SettingsModel
) -> SequenceRecord:
    seq = record.sequence_str()
    seq_len = len(seq)

    if inp.start is None and inp.end is None:
        new_seq = reverse_complement(seq, record.molecule)
        if settings.preserve_features:
            new_features = [
                f.model_copy(update={"start": fl.start, "end": fl.end, "strand": fl.strand})
                for f in record.current.features
                for fl in (f.to_interval().flip(seq_len, record.topology),)
            ]
            new_primers: list[Primer] = []
            for p in record.current.primers:
                if p.start == 0 and p.end == 0:
                    new_primers.append(p.model_copy())
                else:
                    fl_p = CircularInterval(start=p.start, end=p.end, strand=p.strand).flip(
                        seq_len, record.topology
                    )
                    new_primers.append(
                        p.model_copy(update={"start": fl_p.start, "end": fl_p.end, "strand": fl_p.strand})
                    )
        else:
            new_features = []
            new_primers = []

        return _apply_structural_edit(
            record,
            new_seq=new_seq,
            new_features=new_features,
            new_primers=new_primers,
            params={"operation": "revcomp", "full_sequence": True},
            actor=inp.actor,
        )

    if inp.start is None or inp.end is None:
        raise ValueError("Provide both `start` and `end`, or neither, for `revcomp`.")

    iv = CircularInterval(start=inp.start, end=inp.end, strand=1)
    sub = iv.extract(seq, record.topology, molecule=record.molecule)
    rc_sub = reverse_complement(sub, record.molecule)
    sub_len = len(sub)

    if inp.start <= inp.end:
        new_seq = seq[: inp.start] + rc_sub + seq[inp.end :]
    else:
        tail_len = seq_len - inp.start
        new_seq = rc_sub[tail_len:] + seq[inp.end : inp.start] + rc_sub[:tail_len]

    if settings.preserve_features:
        new_features = []
        for feat in record.current.features:
            if inp.start <= inp.end and inp.start <= feat.start <= feat.end <= inp.end:
                rel = CircularInterval(
                    start=feat.start - inp.start,
                    end=feat.end - inp.start,
                    strand=feat.strand,
                ).flip(sub_len, "linear")
                new_features.append(
                    feat.model_copy(
                        update={
                            "start": inp.start + rel.start,
                            "end": inp.start + rel.end,
                            "strand": rel.strand,
                        }
                    )
                )
            else:
                new_features.append(feat.model_copy())
        new_primers = [p.model_copy() for p in record.current.primers]
    else:
        new_features = []
        new_primers = []

    return _apply_structural_edit(
        record,
        new_seq=new_seq,
        new_features=new_features,
        new_primers=new_primers,
        params={"operation": "revcomp", "start": inp.start, "end": inp.end},
        actor=inp.actor,
    )


def _execute_set_origin(
    record: SequenceRecord, inp: InputModel, settings: SettingsModel
) -> SequenceRecord:
    if record.topology != "circular":
        raise ValueError("`set_origin` requires a circular sequence.")
    if inp.position is None:
        raise ValueError("`position` is required for `set_origin`.")
    seq_len = record.current.length
    offset = inp.position % seq_len if seq_len > 0 else 0

    base = record
    if not settings.preserve_features and (record.current.features or record.current.primers):
        base = record.model_copy(
            update={
                "current": record.current.model_copy(update={"features": [], "primers": []}),
            }
        )

    return record_operation(
        base,
        tool="seq_edit",
        fwd=[{"rot": offset}],
        actor=inp.actor,
        params={"operation": "set_origin", "position": offset},
    )


def _execute_annotate(record: SequenceRecord, inp: InputModel) -> SequenceRecord:
    seq_len = record.current.length
    action = inp.annotate_action

    if action == "remove":
        if not inp.feature_id:
            raise ValueError("`feature_id` is required when `annotate_action='remove'`.")
        return record_operation(
            record,
            tool="seq_edit",
            fwd=[{"feat_del": inp.feature_id}],
            actor=inp.actor,
            params={"operation": "annotate", "action": "remove", "feature_id": inp.feature_id},
        )

    if action == "update":
        if not inp.feature_id:
            raise ValueError("`feature_id` is required when `annotate_action='update'`.")
        existing = next((f for f in record.current.features if f.id == inp.feature_id), None)
        if existing is None:
            raise ValueError(f"Unknown feature_id {inp.feature_id!r} for `annotate` update.")
        new_start = inp.start if inp.start is not None else existing.start
        new_end = inp.end if inp.end is not None else existing.end
        CircularInterval(start=new_start, end=new_end, strand=inp.strand)._validate(
            seq_len, record.topology
        )
        updated_feat = Feature(
            id=existing.id,
            start=new_start,
            end=new_end,
            strand=inp.strand,
            type=inp.feature_type or existing.type,
            label=inp.feature_label or existing.label,
            color=inp.feature_color if inp.feature_color is not None else existing.color,
            qualifiers=(
                dict(inp.feature_qualifiers)
                if inp.feature_qualifiers
                else dict(existing.qualifiers)
            ),
        )
        dumped = updated_feat.model_dump(mode="json", exclude_defaults=True, exclude_none=True)
        return record_operation(
            record,
            tool="seq_edit",
            fwd=[{"feat_del": existing.id}, {"feat_add": dumped}],
            actor=inp.actor,
            params={"operation": "annotate", "action": "update", "feature_id": existing.id},
        )

    # action == "add"
    if inp.start is None or inp.end is None:
        raise ValueError("`start` and `end` are required when `annotate_action='add'`.")
    CircularInterval(start=inp.start, end=inp.end, strand=inp.strand)._validate(
        seq_len, record.topology
    )
    fid = inp.feature_id or _next_feature_id(record.current.features)
    new_feat = Feature(
        id=fid,
        start=inp.start,
        end=inp.end,
        strand=inp.strand,
        type=inp.feature_type,
        label=inp.feature_label,
        color=inp.feature_color,
        qualifiers=dict(inp.feature_qualifiers),
    )
    dumped = new_feat.model_dump(mode="json", exclude_defaults=True, exclude_none=True)
    return record_operation(
        record,
        tool="seq_edit",
        fwd=[{"feat_add": dumped}],
        actor=inp.actor,
        params={"operation": "annotate", "action": "add", "feature_id": fid},
    )


def _execute_set_topology(
    record: SequenceRecord, inp: InputModel
) -> tuple[SequenceRecord, list[str]]:
    target_topo: Topology | None = inp.topology or inp.result_topology
    if target_topo not in {"circular", "linear"}:
        raise ValueError("`topology` (or `result_topology`) must be 'circular' or 'linear' for `set_topology`.")

    seq_len = record.current.length
    fwd: list[dict[str, Any]] = []
    warnings: list[str] = []
    if target_topo == "linear" and record.topology == "circular":
        for feat in record.current.features:
            if feat.start > feat.end:
                clamped = feat.model_copy(update={"end": seq_len})
                dumped = clamped.model_dump(mode="json", exclude_defaults=True, exclude_none=True)
                fwd.append({"feat_del": feat.id})
                fwd.append({"feat_add": dumped})
                warnings.append(
                    f"Clamped origin-spanning feature `{feat.label or feat.id}` ({feat.start}..{feat.end}) to [{feat.start}, {seq_len}) for linear topology."
                )

    updated = record_operation(
        record,
        tool="seq_edit",
        fwd=fwd,
        actor=inp.actor,
        params={
            "operation": "set_topology",
            "from_topology": record.topology,
            "topology": target_topo,
        },
    )
    return updated.model_copy(update={"topology": target_topo}), warnings


def _normalize_target_op(raw_op: str | None) -> str | None:
    if raw_op in {"", "__root__", "root"}:
        return None
    return raw_op


def _execute_history_restore(
    record: SequenceRecord, inp: InputModel, settings: SettingsModel
) -> SequenceRecord:
    raw_target = inp.target_op_id if inp.target_op_id is not None else settings.target_op_id
    if raw_target is None:
        raise ValueError("`target_op_id` is required for `history_restore`.")
    target_op = _normalize_target_op(raw_target)
    restored = checkout_state(record, target_op)

    if not settings.branch_on_restore:
        return restored

    diff = diff_states(record, restored)
    parents: list[str] = []
    if record.head_op is not None:
        parents.append(record.head_op)
    if target_op is not None and target_op not in parents:
        parents.append(target_op)

    branched = record_operation(
        record,
        tool="seq_edit",
        patch=diff.patch,
        parents=parents,
        actor=inp.actor,
        params={"operation": "history_restore", "target_op_id": raw_target},
    )
    return branched.model_copy(
        update={
            "current": branched.current.model_copy(
                update={
                    "primers": [p.model_copy(deep=True) for p in restored.current.primers],
                    "structures_3d": [
                        s.model_copy(deep=True) for s in restored.current.structures_3d
                    ],
                }
            )
        }
    )


def _execute_history_diff(
    record: SequenceRecord, inp: InputModel, settings: SettingsModel
) -> dict[str, Any]:
    raw_target = inp.target_op_id if inp.target_op_id is not None else settings.target_op_id
    if raw_target is None and inp.from_op_id is None:
        raise ValueError("Provide `target_op_id` (and optionally `from_op_id`) for `history_diff`.")

    if inp.from_op_id is not None:
        from_op = _normalize_target_op(inp.from_op_id)
        to_op = _normalize_target_op(raw_target) if raw_target is not None else record.head_op
        state_diff = diff_ops(record, from_op, to_op)
    else:
        target_op = _normalize_target_op(raw_target)
        baseline = checkout_state(record, target_op)
        state_diff = diff_states(baseline, record)
    return state_diff.model_dump(mode="json")


_DNA_COMP: dict[str, str] = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _find_motif_sites(seq: str, topology: Topology, site: str) -> list[tuple[int, int]]:
    """Return sorted unique `(start, strand)` motif coordinates on `+1` and `-1` strands."""
    seq_len = len(seq)
    m = len(site)
    if m == 0 or seq_len < m:
        return []
    rc_site = reverse_complement(site, "DNA")
    ext = seq + seq[: m - 1] if topology == "circular" else seq
    limit = seq_len if topology == "circular" else (seq_len - m + 1)
    hits: list[tuple[int, int]] = []
    patterns: list[tuple[int, str]] = [(1, site)]
    if rc_site != site:
        patterns.append((-1, rc_site))
    for strand, pat in patterns:
        for pos in range(limit):
            if match_iupac_window(ext[pos : pos + m], pat):
                hits.append((pos, strand))
    hits.sort(key=lambda item: (item[0], -item[1]))
    return hits


def _cds_genomic_map(feat: Feature, seq_len: int, topology: Topology) -> list[tuple[int, int]]:
    """Return ordered `(genomic_idx, strand)` coordinates for each coding nucleotide of a CDS."""
    iv = CircularInterval(start=feat.start, end=feat.end, strand=feat.strand)
    span_len = iv.length(seq_len, topology)
    if topology == "linear":
        indices = list(range(feat.start, feat.end))
    elif feat.start < feat.end:
        indices = list(range(feat.start, feat.end))
    elif feat.start > feat.end:
        indices = list(range(feat.start, seq_len)) + list(range(0, feat.end))
    else:
        indices = list(range(seq_len)) if span_len == seq_len else []

    raw_phase = str(feat.qualifiers.get("codon_start", "1")).strip()
    phase = max(0, min(2, int(raw_phase) - 1)) if raw_phase.isdigit() else 0
    if feat.strand == -1:
        ordered = [(idx, -1) for idx in reversed(indices)]
    else:
        ordered = [(idx, 1) for idx in indices]
    return ordered[phase:]


def _translate_cds_seq(seq: str, topology: Topology, feat: Feature, gc: GeneticCodeTable) -> str:
    cmap = _cds_genomic_map(feat, len(seq), topology)
    usable = (len(cmap) // 3) * 3
    codons: list[str] = []
    for i in range(0, usable, 3):
        c_chars = []
        for g_idx, strand in cmap[i : i + 3]:
            b = seq[g_idx]
            c_chars.append(_DNA_COMP.get(b, b) if strand == -1 else b)
        codons.append(gc.translate_codon("".join(c_chars)))
    return "".join(codons)


def _synonymous_table(
    gc: GeneticCodeTable, codon_weights: dict[str, float]
) -> dict[str, list[tuple[float, str]]]:
    groups: dict[str, list[tuple[float, str]]] = {}
    for codon, aa in gc.forward_table.items():
        if len(codon) == 3 and set(codon) <= {"A", "C", "G", "T"}:
            groups.setdefault(aa, []).append((codon_weights.get(codon, 0.25), codon))
    for codon in gc.stop_codons:
        if len(codon) == 3 and set(codon) <= {"A", "C", "G", "T"}:
            groups.setdefault("*", []).append((codon_weights.get(codon, 0.25), codon))
    for aa in groups:
        groups[aa].sort(key=lambda item: (-item[0], item[1]))
    return groups


def _site_footprint(start: int, site_len: int, seq_len: int, topology: Topology) -> list[int]:
    if topology == "circular":
        return [(start + k) % seq_len for k in range(site_len)]
    return [start + k for k in range(site_len)]


def _execute_silent_site(
    record: SequenceRecord,
    inp: InputModel,
    settings: SettingsModel,
    ctx: ActionContext,
) -> tuple[SequenceRecord, list[str], list[dict[str, Any]]]:
    """Silently remove (`domesticate`) or introduce (`watermark`) a restriction site inside CDS."""
    if not inp.enzyme or not inp.enzyme.strip():
        raise ValueError("`enzyme` is required for `operation='silent_site'`.")

    enzymes = resolve_enzymes([inp.enzyme.strip()], workspace_root=ctx.workspace_root)
    enz = enzymes[0]
    site = enz.site
    rc_site = reverse_complement(site, "DNA")
    site_len = len(site)

    seq = record.sequence_str().upper().replace("U", "T")
    seq_len = len(seq)
    topology = record.topology
    gc = get_genetic_code(inp.genetic_code)
    codon_weights = load_codon_usage_table(inp.codon_usage_organism, workspace_root=ctx.workspace_root)
    syn_by_aa = _synonymous_table(gc, codon_weights)

    all_cds = [f for f in record.current.features if f.type.upper() == "CDS"]
    if not all_cds:
        raise ValueError("No CDS feature found on record for synonymous codon mutagenesis (`silent_site`).")

    if inp.cds_feature_id is not None:
        target_cds = [
            f
            for f in all_cds
            if f.id == inp.cds_feature_id or (f.label is not None and f.label == inp.cds_feature_id)
        ]
        if not target_cds:
            raise ValueError(f"CDS feature `{inp.cds_feature_id}` not found on record.")
    else:
        target_cds = all_cds

    orig_translations = {f.id: _translate_cds_seq(seq, topology, f, gc) for f in all_cds}

    cds_codons_by_id: dict[str, list[tuple[tuple[int, int], tuple[int, int], tuple[int, int]]]] = {}
    pos_to_codons: dict[int, list[tuple[str, int]]] = {}
    for feat in target_cds:
        cmap = _cds_genomic_map(feat, seq_len, topology)
        usable = (len(cmap) // 3) * 3
        codon_coords: list[tuple[tuple[int, int], tuple[int, int], tuple[int, int]]] = []
        for c_idx in range(usable // 3):
            triple = (cmap[3 * c_idx], cmap[3 * c_idx + 1], cmap[3 * c_idx + 2])
            codon_coords.append(triple)
            for g_idx, _strand in triple:
                pos_to_codons.setdefault(g_idx, []).append((feat.id, c_idx))
        cds_codons_by_id[feat.id] = codon_coords

    def _apply_codon_subs(
        cur_seq: list[str],
        edits: list[tuple[str, int, str]],
    ) -> list[str] | None:
        nxt = list(cur_seq)
        for fid, c_idx, new_codon in edits:
            triple = cds_codons_by_id[fid][c_idx]
            for base, (g_idx, strand) in zip(new_codon, triple, strict=True):
                nxt[g_idx] = _DNA_COMP.get(base, base) if strand == -1 else base
        nxt_str = "".join(nxt)
        for f in all_cds:
            if _translate_cds_seq(nxt_str, topology, f, gc) != orig_translations[f.id]:
                return None
        return nxt

    warnings: list[str] = []
    silent_edits: list[dict[str, Any]] = []
    cur_chars = list(seq)

    if inp.site_action in ("domesticate", "remove"):
        # Iteratively resolve coding-region restriction sites until none remain inside target CDS.
        max_iters = 128
        for _ in range(max_iters):
            cur_seq_str = "".join(cur_chars)
            sites_now = _find_motif_sites(cur_seq_str, topology, site)
            coding_sites: list[tuple[int, int, list[int]]] = []
            for s_pos, s_strand in sites_now:
                fp = _site_footprint(s_pos, site_len, seq_len, topology)
                if any(g in pos_to_codons for g in fp):
                    coding_sites.append((s_pos, s_strand, fp))
            if not coding_sites:
                break

            target_pos_0, target_strand, fp = coding_sites[0]
            touched_codons: list[tuple[str, int]] = []
            for g_idx in fp:
                for item in pos_to_codons.get(g_idx, ()):
                    if item not in touched_codons:
                        touched_codons.append(item)

            base_site_count = len(sites_now)
            best_choice: tuple[tuple[int, int, int, float], list[tuple[str, int, str]], list[str]] | None = None

            # Search 1-codon edits first, then 2-codon edits if needed.
            for k_codons in range(1, min(inp.max_substitutions, len(touched_codons)) + 1):
                for codon_combo in itertools.combinations(touched_codons, k_codons):
                    alt_lists: list[list[tuple[float, str]]] = []
                    valid_combo = True
                    orig_codons: list[str] = []
                    for fid, c_idx in codon_combo:
                        triple = cds_codons_by_id[fid][c_idx]
                        old_c = "".join(
                            _DNA_COMP.get(cur_chars[g], cur_chars[g]) if st == -1 else cur_chars[g]
                            for g, st in triple
                        )
                        orig_codons.append(old_c)
                        aa = gc.translate_codon(old_c)
                        alts = [item for item in syn_by_aa.get(aa, []) if item[1] != old_c]
                        if not alts:
                            valid_combo = False
                            break
                        alt_lists.append(alts)
                    if not valid_combo:
                        continue

                    for picked in itertools.product(*alt_lists):
                        edits = [
                            (fid, c_idx, cand_codon)
                            for (fid, c_idx), (_, cand_codon) in zip(codon_combo, picked, strict=True)
                        ]
                        candidate_chars = _apply_codon_subs(cur_chars, edits)
                        if candidate_chars is None:
                            continue
                        new_sites = _find_motif_sites("".join(candidate_chars), topology, site)
                        fp_set = set(fp)
                        still_present = any(
                            set(_site_footprint(p, site_len, seq_len, topology)) == fp_set
                            for p, _ in new_sites
                        )
                        if still_present or len(new_sites) >= base_site_count:
                            continue
                        base_subs = sum(
                            sum(1 for a, b in zip(old_c, cand_c, strict=True) if a != b)
                            for old_c, (_, cand_c) in zip(orig_codons, picked, strict=True)
                        )
                        if k_codons > 1 and base_subs > inp.max_substitutions:
                            continue
                        freq_sum = sum(freq for freq, _ in picked)
                        rank = (k_codons, len(new_sites) - base_site_count, base_subs, -freq_sum)
                        if best_choice is None or rank < best_choice[0]:
                            best_choice = (rank, edits, candidate_chars)
                if best_choice is not None:
                    break

            if best_choice is None:
                raise BiologicalFailureError(
                    f"Cannot silently domesticate {enz.name} site at {target_pos_0} (`{site}`) "
                    "without altering amino-acid sequence across annotated CDS features.",
                    code="SILENT_SITE_IMPOSSIBLE",
                )

            _, chosen_edits, next_chars = best_choice
            old_slice = "".join(cur_chars[g] for g in fp)
            new_slice = "".join(next_chars[g] for g in fp)
            cur_chars = next_chars
            silent_edits.append(
                {
                    "action": inp.site_action,
                    "enzyme": enz.name,
                    "site": site,
                    "site_start": target_pos_0,
                    "strand": target_strand,
                    "old_dna": old_slice,
                    "new_dna": new_slice,
                    "codon_edits": [
                        {"cds_id": fid, "codon_index": c_idx, "new_codon": nc}
                        for fid, c_idx, nc in chosen_edits
                    ],
                }
            )

        remaining_noncoding = _find_motif_sites("".join(cur_chars), topology, site)
        if remaining_noncoding:
            coords = ", ".join(str(pos) for pos, _ in remaining_noncoding)
            warnings.append(
                f"{len(remaining_noncoding)} non-coding {enz.name} (`{site}`) site(s) outside annotated CDS "
                f"(pos {coords}) remain unaltered."
            )

    else:
        # `introduce` or `watermark`: silently engineer 1 new recognition site inside a target CDS.
        chosen_cds = target_cds
        if inp.cds_feature_id is None and inp.target_position is not None:
            covering = [
                f
                for f in target_cds
                if CircularInterval(start=f.start, end=f.end, strand=f.strand).contains(
                    inp.target_position, seq_len, topology
                )
            ]
            if covering:
                chosen_cds = covering

        best_intro: tuple[
            tuple[int, int, float, str, int],
            list[tuple[str, int, str]],
            list[str],
            dict[str, Any],
        ] | None = None

        orig_sites_set = {(p, st) for p, st in _find_motif_sites(seq, topology, site)}

        for feat in chosen_cds:
            cmap = _cds_genomic_map(feat, seq_len, topology)
            codon_coords = cds_codons_by_id[feat.id]
            usable_len = len(codon_coords) * 3
            if usable_len < site_len:
                continue

            cds_strand_bases = [
                (_DNA_COMP.get(cur_chars[g], cur_chars[g]) if st == -1 else cur_chars[g])
                for g, st in cmap[:usable_len]
            ]
            # Check coding positions that could become `site` or `rc_site` in coding strand coordinates.
            target_pats = [site] if rc_site == site else [site, rc_site]

            for nt_off in range(0, usable_len - site_len + 1):
                c_start = nt_off // 3
                c_end = (nt_off + site_len - 1) // 3
                span_codons = list(range(c_start, c_end + 1))
                existing_window = "".join(cds_strand_bases[nt_off : nt_off + site_len])
                if any(match_iupac_window(existing_window, tp) for tp in target_pats):
                    continue

                # Prune impossibly distant windows cleanly: count bases where IUPAC pat could match with <= max_substitutions
                min_diffs = min(
                    sum(0 if match_iupac_window(existing_window[k], tp[k]) else 1 for k in range(site_len))
                    for tp in target_pats
                )
                if min_diffs > inp.max_substitutions:
                    continue

                alt_lists_intro: list[list[tuple[float, str]]] = []
                orig_codons_intro: list[str] = []
                for c_idx in span_codons:
                    old_c = "".join(cds_strand_bases[3 * c_idx : 3 * c_idx + 3])
                    orig_codons_intro.append(old_c)
                    aa = gc.translate_codon(old_c)
                    alts = syn_by_aa.get(aa, [(0.25, old_c)])
                    alt_lists_intro.append(alts)

                anchor_g = cmap[nt_off][0]
                dist = abs(anchor_g - inp.target_position) if inp.target_position is not None else 0

                for picked in itertools.product(*alt_lists_intro):
                    joined = "".join(cand_c for _, cand_c in picked)
                    sub_start = nt_off - 3 * c_start
                    win_cand = joined[sub_start : sub_start + site_len]
                    if not any(match_iupac_window(win_cand, tp) for tp in target_pats):
                        continue
                    base_subs = sum(
                        sum(1 for a, b in zip(old_c, cand_c, strict=True) if a != b)
                        for old_c, (_, cand_c) in zip(orig_codons_intro, picked, strict=True)
                    )
                    if base_subs == 0 or base_subs > inp.max_substitutions:
                        continue
                    edits = [
                        (feat.id, c_idx, cand_c)
                        for c_idx, (_, cand_c) in zip(span_codons, picked, strict=True)
                    ]
                    candidate_chars = _apply_codon_subs(cur_chars, edits)
                    if candidate_chars is None:
                        continue
                    new_sites = _find_motif_sites("".join(candidate_chars), topology, site)
                    added = [item for item in new_sites if item not in orig_sites_set]
                    if not added:
                        continue
                    freq_sum = sum(freq for freq, _ in picked)
                    rank_key = (dist, base_subs, -freq_sum, feat.id, nt_off)
                    if best_intro is None or rank_key < best_intro[0]:
                        meta = {
                            "action": inp.site_action,
                            "enzyme": enz.name,
                            "site": site,
                            "cds_id": feat.id,
                            "genomic_start": added[0][0],
                            "strand": added[0][1],
                            "old_dna": existing_window,
                            "new_dna": win_cand,
                            "base_substitutions": base_subs,
                            "codon_edits": [
                                {"cds_id": fid, "codon_index": c_idx, "new_codon": nc}
                                for fid, c_idx, nc in edits
                            ],
                        }
                        best_intro = (rank_key, edits, candidate_chars, meta)

        if best_intro is None:
            raise BiologicalFailureError(
                f"No silent {enz.name} (`{site}`) insertion found within {inp.max_substitutions} substitution(s) "
                "across target CDS without changing amino-acid sequence.",
                code="SILENT_SITE_IMPOSSIBLE",
            )
        cur_chars = best_intro[2]
        silent_edits.append(best_intro[3])

    new_seq = "".join(cur_chars)
    # Final defense-in-depth invariant: 0 amino acid changes across EVERY CDS feature.
    for feat in all_cds:
        if _translate_cds_seq(new_seq, topology, feat, gc) != orig_translations[feat.id]:
            raise RuntimeError(f"Silent site edit unexpectedly altered translation of CDS `{feat.id}`.")

    if new_seq == seq:
        warnings.append(
            f"No coding-region {enz.name} (`{site}`) sites required modification; sequence unchanged."
        )
        return record, warnings, silent_edits

    updated = _apply_structural_edit(
        record,
        new_seq=new_seq,
        new_features=[f.model_copy(deep=True) for f in record.current.features],
        new_primers=[p.model_copy(deep=True) for p in record.current.primers],
        params={
            "operation": "silent_site",
            "site_action": inp.site_action,
            "enzyme": enz.name,
            "site": site,
            "silent_edits": silent_edits,
        },
        actor=inp.actor,
    )
    return updated, warnings, silent_edits


_DNA_IUPAC = frozenset("ACGTRYSWKMBDHVN")


def _find_primer_binding_match(
    primer_seq: str,
    template_seq: str,
    topology: Topology,
    preferred_strand: int | None = None,
) -> tuple[int, int, int, int, str]:
    """Find best 3'-anchored exact match (`>= 12 nt`) on template, returning `(start, end, strand, tail_len, bind_seq)`."""
    n = len(template_seq)
    m = len(primer_seq)
    if n < 12 or m < 12:
        raise ValueError("Both template and primer must be >= 12 nt to auto-locate primer coordinates.")

    best: tuple[int, int, int, int, int, str] | None = None  # (match_len, pref_bonus, start, end, strand, bind_seq)
    for k in range(m, 11, -1):
        sub = primer_seq[-k:]
        # +1 strand scan
        hay_plus = (template_seq + template_seq[: k - 1]) if (topology == "circular" and n >= k) else template_seq
        idx = hay_plus.find(sub)
        if idx != -1 and (topology == "circular" or idx + k <= n):
            s = idx % n if topology == "circular" else idx
            e = (s + k) % n if topology == "circular" else (s + k)
            if e == 0 and k > 0:
                e = n
            pref = 1 if preferred_strand in (None, 1) else 0
            cand = (k, pref, s, e, 1, sub)
            if best is None or (cand[0], cand[1]) > (best[0], best[1]):
                best = cand
        # -1 strand scan (3' binding segment matches reverse complement of template slice)
        rc_sub = reverse_complement(sub, "DNA")
        idx_r = hay_plus.find(rc_sub)
        if idx_r != -1 and (topology == "circular" or idx_r + k <= n):
            s = idx_r % n if topology == "circular" else idx_r
            e = (s + k) % n if topology == "circular" else (s + k)
            if e == 0 and k > 0:
                e = n
            pref = 1 if preferred_strand == -1 else 0
            cand = (k, pref, s, e, -1, sub)
            if best is None or (cand[0], cand[1]) > (best[0], best[1]):
                best = cand
        if best is not None and best[0] == m:
            break

    if best is None:
        raise ValueError(
            f"Primer 3' anchor (last 12 nt `{primer_seq[-12:]}`) does not match template `{template_seq[:24]}...`. "
            "Supply explicit `start` and `end` coordinates if binding with mismatches."
        )
    match_len, _, s, e, strand, bind_seq = best
    return s, e, strand, m - match_len, bind_seq


def _execute_add_primer(record: SequenceRecord, inp: InputModel) -> SequenceRecord:
    raw_seq = _normalize_seq(inp.primer_sequence or inp.sequence).replace("U", "T")
    if not raw_seq:
        raise ValueError("`primer_sequence` is required for `operation='add_primer'`.")
    invalid = sorted({ch for ch in raw_seq if ch not in _DNA_IUPAC})
    if invalid:
        raise ValueError(f"`primer_sequence` contains invalid DNA characters: {invalid}.")

    template_seq = record.sequence_str().upper().replace("U", "T")
    seq_len = len(template_seq)
    if inp.start is not None and inp.end is not None:
        iv = CircularInterval(start=inp.start, end=inp.end, strand=inp.strand)
        iv._validate(seq_len, record.topology)
        bind_len = min(len(raw_seq), iv.length(seq_len, record.topology))
        tail_len = max(0, len(raw_seq) - bind_len)
        bind_seq = raw_seq[-bind_len:] if bind_len >= 1 else raw_seq
        s, e, strand = inp.start, inp.end, inp.strand
    else:
        s, e, raw_strand, tail_len, bind_seq = _find_primer_binding_match(
            raw_seq,
            template_seq,
            record.topology,
            preferred_strand=inp.strand if "strand" in inp.model_fields_set else None,
        )
        strand = -1 if raw_strand < 0 else 1

    tm_val = round(float(calc_tm(bind_seq if len(bind_seq) >= 2 else raw_seq)), 2)
    pname = (inp.primer_name or inp.feature_label or inp.primer_id or f"primer_{len(record.current.primers) + 1}").strip()
    existing_ids = {p.id for p in record.current.primers}
    pid = (inp.primer_id or pname).strip() or f"pr_{len(record.current.primers) + 1}"
    while pid in existing_ids and inp.primer_id is None:
        pid = f"{pid}_{len(existing_ids) + 1}"

    new_primer = Primer(
        id=pid,
        name=pname,
        sequence=raw_seq,
        start=s,
        end=e,
        strand=1 if strand == 1 else -1,
        tail_len=tail_len,
        tm=tm_val,
    )
    filtered = [p for p in record.current.primers if p.id != pid]
    new_primers = sorted(
        [*filtered, new_primer],
        key=lambda p: (p.start, p.end, p.strand, p.name, p.id),
    )
    updated = record_operation(
        record,
        tool="seq_edit",
        fwd=[],
        actor=inp.actor,
        params={
            "operation": "add_primer",
            "primer_id": new_primer.id,
            "primer_name": new_primer.name,
            "start": s,
            "end": e,
            "strand": strand,
        },
    )
    return updated.model_copy(
        update={"current": updated.current.model_copy(update={"primers": new_primers})}
    )


def _execute_remove_primer(record: SequenceRecord, inp: InputModel) -> SequenceRecord:
    target = (inp.primer_id or inp.primer_name or "").strip()
    if not target:
        raise ValueError("`primer_id` or `primer_name` is required for `operation='remove_primer'`.")
    t_low = target.lower()
    remaining = [
        p
        for p in record.current.primers
        if p.id.lower() != t_low and p.name.lower() != t_low
    ]
    if len(remaining) == len(record.current.primers):
        raise ValueError(f"Primer `{target}` not found on construct `{record.id}`.")
    updated = record_operation(
        record,
        tool="seq_edit",
        fwd=[],
        actor=inp.actor,
        params={"operation": "remove_primer", "target": target},
    )
    return updated.model_copy(
        update={"current": updated.current.model_copy(update={"primers": remaining})}
    )


def execute(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> OutputModel:
    """Execute circular- and linear-aware sequence editing with immutable history DAG nodes."""
    if inp.operation == "revcomp":
        if inp.record is not None and inp.sequence is not None and inp.start is None and inp.end is None:
            raise InvalidToolArgumentError(
                "Refusing ambiguous `seq_edit(operation='revcomp')`: both `record`/`construct_id` and raw `sequence` "
                "were provided without `start`/`end`, which would reverse-complement the entire construct! "
                "Omit `construct_id`/`record` to reverse-complement an oligo string, or omit `sequence` to flip the construct."
            )
        if inp.record is None and inp.input_path is None and inp.sequence is not None:
            oligo = _normalize_seq(inp.sequence).replace("U", "T")
            if not oligo:
                raise ValueError("Provide a non-empty `sequence` for stateless `revcomp`.")
            rc = reverse_complement(oligo, "DNA")
            rc_rec = SequenceRecord.from_sequence(
                rc,
                id=inp.product_id or "revcomp_oligo",
                name=inp.product_id or "revcomp_oligo",
                topology="linear",
            )
            saved_rc_path: Path | None = None
            if inp.output_path is not None:
                saved_rc_path = save_sequence(rc_rec, resolve_tool_output_path(inp.output_path, ctx))
            return OutputModel(
                record=rc_rec,
                operation="revcomp",
                head_op=rc_rec.head_op,
                output_path=saved_rc_path,
                warnings=[],
            )

    if inp.record is not None:
        record = inp.record
    elif inp.input_path is not None:
        record = load_sequence(resolve_tool_input_path(inp.input_path, ctx))
    else:
        raise ValueError("Provide either `record` or `input_path` to `seq_edit`.")

    warnings: list[str] = []
    diff_payload: dict[str, Any] | None = None
    silent_edits: list[dict[str, Any]] = []

    if inp.operation == "slice":
        updated = _execute_slice(record, inp, settings)
    elif inp.operation == "insert":
        updated, warnings = _execute_insert(record, inp, settings)
    elif inp.operation == "delete":
        updated, warnings = _execute_delete(record, inp, settings)
    elif inp.operation == "replace":
        updated, warnings = _execute_replace(record, inp, settings)
    elif inp.operation == "revcomp":
        updated = _execute_revcomp(record, inp, settings)
    elif inp.operation == "set_origin":
        updated = _execute_set_origin(record, inp, settings)
    elif inp.operation == "set_topology":
        updated, topo_warnings = _execute_set_topology(record, inp)
        warnings.extend(topo_warnings)
    elif inp.operation == "annotate":
        updated = _execute_annotate(record, inp)
    elif inp.operation == "add_primer":
        updated = _execute_add_primer(record, inp)
    elif inp.operation == "remove_primer":
        updated = _execute_remove_primer(record, inp)
    elif inp.operation == "history_restore":
        updated = _execute_history_restore(record, inp, settings)
    elif inp.operation == "history_diff":
        updated = record
        diff_payload = _execute_history_diff(record, inp, settings)
    elif inp.operation == "silent_site":
        updated, warnings, silent_edits = _execute_silent_site(record, inp, settings, ctx)
    else:  # pragma: no cover - guarded by Literal
        raise ValueError(f"Unsupported seq_edit operation: {inp.operation!r}")

    saved_path: Path | None = None
    if inp.output_path is not None and inp.operation != "history_diff":
        saved_path = save_sequence(updated, resolve_tool_output_path(inp.output_path, ctx))

    return OutputModel(
        record=updated,
        operation=inp.operation,
        head_op=updated.head_op,
        output_path=saved_path,
        warnings=warnings,
        diff=diff_payload,
        silent_edits=silent_edits,
    )


SPEC = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
