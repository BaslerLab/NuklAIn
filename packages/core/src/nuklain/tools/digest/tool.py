"""Deterministic restriction digest engine, virtual gel predictor, and ActionSpec for `digest`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import csv
import itertools
import json
import math
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

from nuklain.history.dag import _compute_minimal_sequence_ops, record_operation
from nuklain.io.dispatch import load_sequence, normalize_format, save_sequence, save_sequences
from nuklain.model import (
    AncestorRef,
    CircularInterval,
    CurrentState,
    Feature,
    HistoryNode,
    HistoryPatch,
    Primer,
    SequenceRecord,
    Structure3DRef,
    Topology,
    chunk_sequence_80,
    compute_seq_sha256,
    project_interval_annotations,
)
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.digest.enzymes import (
    VALID_DNA_CHARS,
    cut_terminal_ends,
    load_enzyme_catalog,
    load_enzyme_set_names,
    resolve_enzymes,
    scan_restriction_cuts,
)
from nuklain.tools.digest.schema import (
    DiagnosticDigestOption,
    DigestFragment,
    EnzymeDefinition,
    GelBandPrediction,
    InputModel,
    OutputModel,
    OverhangType,
    RestrictionCut,
    SettingsModel,
    TerminalEnd,
)

_MANIFEST = load_tool_manifest(__file__)

TERMINAL_LEFT_FEATURE_ID = "__nkl_left_end"
TERMINAL_RIGHT_FEATURE_ID = "__nkl_right_end"

STANDARD_LADDERS: dict[str, tuple[int, ...]] = {
    "1kb_plus": (10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 750, 500, 250),
    "1kb": (10000, 8000, 6000, 5000, 4000, 3000, 2500, 2000, 1500, 1000, 750, 500, 250),
    "100bp": (1500, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100),
    "lambda_hindiii": (23130, 9416, 6557, 4361, 2322, 2027, 564, 125),
}


def _parse_bool_qual(value: Any, default: bool = True) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        low = value.strip().lower()
        if low in {"true", "1", "yes"}:
            return True
        if low in {"false", "0", "no"}:
            return False
    return default


def is_terminal_end_feature(feat: Feature) -> bool:
    """Return True when `feat` is a synthetic terminal-overhang metadata marker."""
    side = str(feat.qualifiers.get("nkl_terminal_end", "")).strip().lower()
    return feat.id in {TERMINAL_LEFT_FEATURE_ID, TERMINAL_RIGHT_FEATURE_ID} or side in {
        "left",
        "right",
    }


def extract_terminal_ends_from_record(record: SequenceRecord) -> tuple[TerminalEnd, TerminalEnd]:
    """Read `left_end` and `right_end` overhang metadata from `SequenceRecord` features/history."""
    left: TerminalEnd | None = None
    right: TerminalEnd | None = None

    for feat in record.current.features:
        side = str(feat.qualifiers.get("nkl_terminal_end", "")).strip().lower()
        if not side:
            if feat.id == TERMINAL_LEFT_FEATURE_ID:
                side = "left"
            elif feat.id == TERMINAL_RIGHT_FEATURE_ID:
                side = "right"
        if side not in {"left", "right"}:
            continue
        raw_type = str(feat.qualifiers.get("overhang_type", "blunt")).strip().lower()
        ovhg_type: OverhangType = (
            raw_type if raw_type in {"5prime", "3prime", "blunt"} else "blunt"  # type: ignore[assignment]
        )
        ovhg_seq = str(feat.qualifiers.get("overhang_seq", "") or "").strip().upper()
        if ovhg_type == "blunt":
            ovhg_seq = ""
        phosph = _parse_bool_qual(feat.qualifiers.get("phosphorylated"), default=True)
        enz = str(feat.qualifiers.get("enzyme", "") or "").strip() or None
        parsed = TerminalEnd(
            overhang_type=ovhg_type,
            overhang_seq=ovhg_seq,
            phosphorylated=phosph,
            enzyme=enz,
        )
        if side == "left":
            left = parsed
        else:
            right = parsed

    if (left is None or right is None) and record.history:
        for node in reversed(record.history):
            params = node.params
            if left is None and isinstance(params.get("left_end"), dict):
                left = TerminalEnd.model_validate(params["left_end"])
            if right is None and isinstance(params.get("right_end"), dict):
                right = TerminalEnd.model_validate(params["right_end"])
            if left is not None and right is not None:
                break
            # Stop scanning past structural assembly/cutting ops that replace ends without storing them
            if node.tool in {"ligation", "gibson", "golden_gate"}:
                break
            if node.tool == "digest" and int(params.get("cut_count", 1) or 0) > 0:
                break
            if node.tool == "seq_edit" and str(params.get("operation", "")) != "annotate":
                break

    return (
        left or TerminalEnd(overhang_type="blunt", overhang_seq="", phosphorylated=True),
        right or TerminalEnd(overhang_type="blunt", overhang_seq="", phosphorylated=True),
    )


def build_terminal_end_features(
    left_end: TerminalEnd,
    right_end: TerminalEnd,
    seq_len: int,
) -> list[Feature]:
    """Build deterministic terminal metadata features encoding `left_end` and `right_end`."""
    l_len = min(len(left_end.overhang_seq), seq_len) if left_end.overhang_type != "blunt" else 0
    r_len = min(len(right_end.overhang_seq), seq_len) if right_end.overhang_type != "blunt" else 0
    left_feat = Feature(
        id=TERMINAL_LEFT_FEATURE_ID,
        start=0,
        end=l_len,
        strand=1,
        type="misc_feature",
        label=f"left_end:{left_end.enzyme or left_end.overhang_type}",
        qualifiers={
            "nkl_terminal_end": "left",
            "overhang_type": left_end.overhang_type,
            "overhang_seq": left_end.overhang_seq,
            "phosphorylated": left_end.phosphorylated,
            "enzyme": left_end.enzyme or "",
        },
    )
    right_feat = Feature(
        id=TERMINAL_RIGHT_FEATURE_ID,
        start=max(0, seq_len - r_len),
        end=seq_len,
        strand=1,
        type="misc_feature",
        label=f"right_end:{right_end.enzyme or right_end.overhang_type}",
        qualifiers={
            "nkl_terminal_end": "right",
            "overhang_type": right_end.overhang_type,
            "overhang_seq": right_end.overhang_seq,
            "phosphorylated": right_end.phosphorylated,
            "enzyme": right_end.enzyme or "",
        },
    )
    return [left_feat, right_feat]


def resolve_ladder_sizes(ladder: str) -> tuple[str, tuple[int, ...]]:
    """Resolve a named DNA ladder preset or comma-separated bp list."""
    cleaned = ladder.strip()
    low = cleaned.lower()
    if low in STANDARD_LADDERS:
        return low, STANDARD_LADDERS[low]
    parts = [p.strip() for p in cleaned.split(",") if p.strip()]
    if parts and all(p.isdigit() and int(p) > 0 for p in parts):
        sizes = tuple(sorted({int(p) for p in parts}, reverse=True))
        return "custom", sizes
    raise ValueError(
        f"Unknown DNA ladder `{ladder}`. Use one of {sorted(STANDARD_LADDERS)} or comma-separated bp integers."
    )


def helling_southern_rf(
    size_bp: int,
    *,
    gel_percent: float = 1.0,
    min_bp: int = 100,
    max_bp: int = 15000,
) -> float:
    """Compute Helling/Southern log-molecular-weight relative electrophoretic mobility in `[0.04, 0.96]`."""
    lo = max(10, min_bp)
    hi = max(lo + 10, max_bp)
    clamped = min(max(float(size_bp), float(lo)), float(hi))
    denom = math.log10(hi) - math.log10(lo)
    u = (math.log10(hi) - math.log10(clamped)) / denom if denom > 0.0 else 0.5
    exponent = max(0.55, 1.0 + 0.18 * (gel_percent - 1.0))
    shaped: float = max(0.0, min(1.0, u)) ** exponent
    return float(round(0.04 + 0.92 * shaped, 5))


def _ladder_bracket_label(size_bp: int, ladder_sizes: Sequence[int]) -> str:
    sorted_desc = sorted(set(ladder_sizes), reverse=True)
    if not sorted_desc:
        return "uncalibrated"
    if size_bp >= sorted_desc[0]:
        return f">= {sorted_desc[0]} bp"
    if size_bp <= sorted_desc[-1]:
        return f"<= {sorted_desc[-1]} bp"
    for hi, lo in zip(sorted_desc, sorted_desc[1:], strict=False):
        if lo <= size_bp <= hi:
            return f"{lo}-{hi} bp"
    return "uncalibrated"


def _effective_methylation(
    record: SequenceRecord,
    settings: SettingsModel,
) -> dict[str, bool]:
    base = {"dam": True, "dcm": True, "cpg": False}
    for k, v in settings.methylation_state.items():
        base[k.strip().lower()] = bool(v)
    if settings.use_record_methylation and record.current.methylation:
        for k, v in record.current.methylation.items():
            base[k.strip().lower()] = bool(v)
    return {"dam": base.get("dam", False), "dcm": base.get("dcm", False), "cpg": base.get("cpg", False)}


def _remap_features_to_fragment(
    features: Sequence[Feature],
    *,
    frag_start: int,
    frag_len: int,
    parent_len: int,
    parent_topology: Topology,
) -> list[Feature]:
    """Remap parent features overlapping `[frag_start, frag_start + frag_len)` onto `[0, frag_len)`."""
    remapped: list[Feature] = []
    seen_ids: set[str] = set()

    def _unique_id(base_id: str) -> str:
        cand = base_id
        idx = 2
        while cand in seen_ids:
            cand = f"{base_id}_{idx}"
            idx += 1
        seen_ids.add(cand)
        return cand

    for feat in features:
        if is_terminal_end_feature(feat):
            continue
        iv = feat.to_interval()
        if parent_topology == "circular":
            rot = iv.rotate(frag_start, parent_len)
            if rot.start == 0 and rot.end == parent_len and frag_len == parent_len:
                remapped.append(feat.model_copy(deep=True, update={"id": _unique_id(feat.id), "start": 0, "end": frag_len}))
                continue

            pieces: list[tuple[int, int, str | None]]
            if rot.start <= rot.end:
                pieces = [(rot.start, rot.end, None)]
            else:
                # Feature wrapped origin 0 in rotated coordinates -> split across cut boundary
                pieces = [(rot.start, parent_len, "left"), (0, rot.end, "right")]

            for piece_s, piece_e, split_hint in pieces:
                ov_s = max(0, piece_s)
                ov_e = min(frag_len, piece_e)
                if ov_e <= ov_s and not (piece_s == piece_e and 0 <= piece_s <= frag_len):
                    continue
                is_partial = (ov_s > piece_s) or (ov_e < piece_e) or (split_hint is not None)
                quals = dict(feat.qualifiers)
                new_id = feat.id
                if is_partial:
                    quals["nkl_split_parent_id"] = feat.id
                    quals["nkl_split_orig_len"] = iv.length(parent_len, parent_topology)
                    if split_hint == "left" or (ov_e == frag_len and ov_e < piece_e):
                        quals["nkl_split_side"] = "left"
                    elif split_hint == "right" or (ov_s == 0 and ov_s > piece_s):
                        quals["nkl_split_side"] = "right"
                    new_id = f"{feat.id}_part"
                remapped.append(
                    feat.model_copy(
                        deep=True,
                        update={
                            "id": _unique_id(new_id),
                            "start": ov_s,
                            "end": ov_e,
                            "qualifiers": quals,
                        },
                    )
                )
        else:
            frag_end = frag_start + frag_len
            if feat.start == feat.end:
                if frag_start <= feat.start <= frag_end:
                    pos = feat.start - frag_start
                    remapped.append(
                        feat.model_copy(
                            deep=True,
                            update={"id": _unique_id(feat.id), "start": pos, "end": pos},
                        )
                    )
                continue
            ov_s = max(frag_start, feat.start)
            ov_e = min(frag_end, feat.end)
            if ov_e <= ov_s:
                continue
            is_partial = (ov_s > feat.start) or (ov_e < feat.end)
            quals = dict(feat.qualifiers)
            new_id = feat.id
            if is_partial:
                quals["nkl_split_parent_id"] = feat.id
                quals["nkl_split_orig_len"] = feat.end - feat.start
                new_id = f"{feat.id}_part"
            remapped.append(
                feat.model_copy(
                    deep=True,
                    update={
                        "id": _unique_id(new_id),
                        "start": ov_s - frag_start,
                        "end": ov_e - frag_start,
                        "qualifiers": quals,
                    },
                )
            )
    return remapped


def _remap_primers_and_structures(
    primers: Sequence[Primer],
    structures: Sequence[Structure3DRef],
    *,
    frag_start: int,
    frag_len: int,
    parent_len: int,
    parent_topology: Topology,
) -> tuple[list[Primer], list[Structure3DRef]]:
    out_primers: list[Primer] = []
    for p in primers:
        if parent_topology == "circular":
            rot = CircularInterval(start=p.start, end=p.end, strand=p.strand).rotate(frag_start, parent_len)
            if rot.start <= rot.end <= frag_len:
                out_primers.append(p.model_copy(deep=True, update={"start": rot.start, "end": rot.end}))
        else:
            if frag_start <= p.start and p.end <= frag_start + frag_len:
                out_primers.append(
                    p.model_copy(
                        deep=True,
                        update={"start": p.start - frag_start, "end": p.end - frag_start},
                    )
                )

    out_structs: list[Structure3DRef] = []
    for s in structures:
        if parent_topology == "circular":
            rot_s = CircularInterval(start=s.dna_start, end=s.dna_end, strand=1).rotate(frag_start, parent_len)
            if rot_s.start <= rot_s.end <= frag_len:
                out_structs.append(
                    s.model_copy(deep=True, update={"dna_start": rot_s.start, "dna_end": rot_s.end})
                )
        else:
            if frag_start <= s.dna_start and s.dna_end <= frag_start + frag_len:
                out_structs.append(
                    s.model_copy(
                        deep=True,
                        update={
                            "dna_start": s.dna_start - frag_start,
                            "dna_end": s.dna_end - frag_start,
                        },
                    )
                )
    return out_primers, out_structs


def _build_fragment_record(
    *,
    parent: SequenceRecord,
    parent_seq: str,
    frag_id: str,
    frag_name: str,
    frag_seq: str,
    frag_start: int,
    frag_end: int,
    wraps_origin: bool,
    frag_topology: Topology,
    left_end: TerminalEnd,
    right_end: TerminalEnd,
    enzymes_used: list[str],
    settings: SettingsModel,
    inp: InputModel,
    origin_label: str,
) -> SequenceRecord:
    frag_len = len(frag_seq)
    if settings.inherit_features:
        features, primers, structs = project_interval_annotations(
            parent,
            extract_start=frag_start,
            extract_len=frag_len,
            reverse_complemented=False,
            lead_offset=0,
            total_out_len=frag_len,
            out_topology=frag_topology,
            include_partial=True,
        )
    else:
        features, primers, structs = [], [], []

    if frag_topology == "linear":
        features = [*features, *build_terminal_end_features(left_end, right_end, frag_len)]

    features.sort(key=lambda f: (f.start, f.end, f.type, f.id))
    primers.sort(key=lambda p: (p.start, p.end, p.strand, p.name, p.id))
    structs.sort(key=lambda s: (s.dna_start, s.dna_end, s.source, s.chain, s.id))

    parent_sha = parent.current.sha256
    ancestors: dict[str, AncestorRef] = {
        k: v.model_copy(deep=True) for k, v in parent.ancestors.items()
    }
    ancestors[parent_sha] = AncestorRef(
        name=parent.name or parent.id,
        topology=parent.topology,
        length=parent.current.length,
        origin=origin_label,
        seq=list(parent.current.seq),
    )

    seq_fwd, seq_rev = _compute_minimal_sequence_ops(parent_seq, frag_seq)
    feat_adds: list[dict[str, Any]] = [
        {"feat_add": feat.model_dump(mode="json", exclude_defaults=True, exclude_none=True)}
        for feat in features
    ]
    feat_dels: list[dict[str, Any]] = [{"feat_del": feat.id} for feat in reversed(features)]

    digest_node = HistoryNode(
        op="op_0001",
        parents=[parent_sha],
        tool="digest",
        actor=inp.actor,
        params={
            "parent_id": parent.id,
            "parent_sha256": parent_sha,
            "enzymes": enzymes_used,
            "frag_start": frag_start,
            "frag_end": frag_end,
            "wraps_origin": wraps_origin,
            "left_end": left_end.model_dump(mode="json"),
            "right_end": right_end.model_dump(mode="json"),
        },
        patch=HistoryPatch(fwd=[*seq_fwd, *feat_adds], rev=[*feat_dels, *seq_rev]),
    )

    return SequenceRecord(
        id=frag_id,
        name=frag_name,
        molecule="DNA",
        topology=frag_topology,
        head_op=digest_node.op,
        current=CurrentState(
            length=frag_len,
            sha256=compute_seq_sha256(frag_seq),
            seq=chunk_sequence_80(frag_seq),
            features=features,
            primers=primers,
            structures_3d=structs,
            methylation=dict(parent.current.methylation),
        ),
        ancestors=ancestors,
        history=[digest_node],
    )


def _save_outputs(out: OutputModel, inp: InputModel, ctx: ActionContext) -> tuple[list[Path], Path | None]:
    written_dir_paths: list[Path] = []
    if inp.output_dir is not None:
        out_dir = resolve_tool_output_path(inp.output_dir, ctx)
        out_dir.mkdir(parents=True, exist_ok=True)
        for frag in out.fragments:
            dst = out_dir / f"{frag.id}.nkl"
            written_dir_paths.append(save_sequence(frag.record, dst))

    written_path: Path | None = None
    if inp.output_path is not None:
        dst = resolve_tool_output_path(inp.output_path, ctx)
        dst.parent.mkdir(parents=True, exist_ok=True)
        suffix = dst.suffix.lower()
        if suffix == ".json":
            dst.write_text(
                json.dumps(out.model_dump(mode="json"), indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
                newline="\n",
            )
            written_path = dst
        elif suffix in {".tsv", ".csv"}:
            delim = "\t" if suffix == ".tsv" else ","
            fields = [
                "fragment_index",
                "id",
                "length",
                "start",
                "end",
                "wraps_origin",
                "left_enzyme",
                "left_overhang_type",
                "left_overhang_seq",
                "right_enzyme",
                "right_overhang_type",
                "right_overhang_seq",
                "rf",
                "sequence",
            ]
            with dst.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=fields, delimiter=delim, lineterminator="\n")
                writer.writeheader()
                for frag in out.fragments:
                    writer.writerow(
                        {
                            "fragment_index": frag.fragment_index,
                            "id": frag.id,
                            "length": frag.length,
                            "start": frag.start,
                            "end": frag.end,
                            "wraps_origin": frag.wraps_origin,
                            "left_enzyme": frag.left_enzyme or "",
                            "left_overhang_type": frag.left_end.overhang_type,
                            "left_overhang_seq": frag.left_end.overhang_seq,
                            "right_enzyme": frag.right_enzyme or "",
                            "right_overhang_type": frag.right_end.overhang_type,
                            "right_overhang_seq": frag.right_end.overhang_seq,
                            "rf": frag.rf,
                            "sequence": frag.sequence,
                        }
                    )
            written_path = dst
        else:
            fmt = normalize_format(dst.suffix if not dst.name.lower().endswith(".nkl.gz") else ".nkl.gz")
            records = [frag.record for frag in out.fragments]
            if fmt in {"nkl", "nkl.gz", "snapgene", "opencloning"}:
                written_path = save_sequence(records[0], dst)
            else:
                written_path = save_sequences(records, dst)

    return written_dir_paths, written_path


def _simulate_cut_sizes(
    seq: str,
    topology: Topology,
    enzymes: Sequence[EnzymeDefinition],
    meth: Mapping[str, bool] | dict[str, bool],
) -> tuple[list[int], int]:
    """Return `(sorted_desc_fragment_lengths, productive_cut_count)` for one construct."""
    seq_len = len(seq)
    raw_cuts, _ = scan_restriction_cuts(seq, topology, enzymes, meth)
    cuts: list[RestrictionCut] = []
    seen_top: set[int] = set()
    for c in raw_cuts:
        if c.top_cut not in seen_top:
            seen_top.add(c.top_cut)
            cuts.append(c)
    if not cuts:
        return [seq_len], 0
    if topology == "circular":
        if len(cuts) == 1:
            return [seq_len], 1
        lengths: list[int] = []
        for idx, lc in enumerate(cuts):
            rc = cuts[(idx + 1) % len(cuts)]
            span = (rc.top_cut - lc.top_cut) if lc.top_cut < rc.top_cut else (seq_len - lc.top_cut + rc.top_cut)
            lengths.append(span)
        lengths.sort(reverse=True)
        return lengths, len(cuts)

    lengths = [cuts[0].top_cut]
    for idx in range(len(cuts) - 1):
        lengths.append(cuts[idx + 1].top_cut - cuts[idx].top_cut)
    lengths.append(seq_len - cuts[-1].top_cut)
    lengths = [ln for ln in lengths if ln > 0]
    lengths.sort(reverse=True)
    return lengths or [seq_len], len(cuts)


def _min_separation_ratio(bands_desc: Sequence[int]) -> float:
    if len(bands_desc) < 2:
        return 99.0
    ratios: list[float] = []
    for hi, lo in zip(bands_desc, bands_desc[1:], strict=False):
        if lo <= 0:
            ratios.append(1.0)
        else:
            ratios.append(hi / float(lo))
    return round(min(ratios), 3) if ratios else 99.0


def _band_pattern_delta(
    pos_bands: Sequence[int],
    ctrl_bands: Sequence[int],
    pos_cuts: int,
    ctrl_cuts: int,
) -> int:
    if pos_cuts == 0:
        return 0
    if ctrl_cuts == 0:
        # Uncut circular vs digested: at least 2 cuts linearize & separate bands clearly
        if len(pos_bands) >= 2:
            return int(max(150, min(pos_bands)))
        return 120
    if len(pos_bands) == len(ctrl_bands):
        return max((abs(a - b) for a, b in zip(pos_bands, ctrl_bands, strict=True)), default=0)

    # Different band counts: match closest bands within 25 bp, measure distinctive extra/missing bands
    rem_ctrl = list(ctrl_bands)
    unmatched_pos: list[int] = []
    for pb in pos_bands:
        best_idx: int | None = None
        best_diff = 26
        for idx, cb in enumerate(rem_ctrl):
            d = abs(pb - cb)
            if d < best_diff:
                best_diff = d
                best_idx = idx
        if best_idx is not None:
            rem_ctrl.pop(best_idx)
        else:
            unmatched_pos.append(pb)
    diffs = unmatched_pos + rem_ctrl
    if diffs:
        return int(max(diffs))
    return abs(len(pos_bands) - len(ctrl_bands)) * 100


def _execute_suggest_diagnostic(
    record: SequenceRecord,
    dna_seq: str,
    inp: InputModel,
    settings: SettingsModel,
    ctx: ActionContext,
) -> OutputModel:
    eff_meth = _effective_methylation(record, settings)
    ladder_name, ladder_sizes = resolve_ladder_sizes(settings.ladder)
    min_bp = min(100, min(ladder_sizes))
    max_bp = max(15000, max(ladder_sizes))

    controls: list[tuple[str, SequenceRecord, str, dict[str, bool]]] = []
    for idx, p_rec in enumerate(inp.parental_records):
        controls.append((f"Parental ({p_rec.name or p_rec.id or idx + 1}) (-)", p_rec, p_rec.sequence_str().upper(), _effective_methylation(p_rec, settings)))
    for p_path in inp.parental_paths:
        p_rec = load_sequence(resolve_tool_input_path(p_path, ctx))
        controls.append((f"Parental ({p_rec.name or p_rec.id}) (-)", p_rec, p_rec.sequence_str().upper(), _effective_methylation(p_rec, settings)))
    if inp.wrong_orientation_record is not None:
        w_rec = inp.wrong_orientation_record
        controls.append((f"Wrong-Orientation ({w_rec.name or w_rec.id}) (-)", w_rec, w_rec.sequence_str().upper(), _effective_methylation(w_rec, settings)))

    if inp.enzymes:
        pool = resolve_enzymes(inp.enzymes, catalog=settings.enzyme_catalog, workspace_root=ctx.workspace_root)
    else:
        cat = load_enzyme_catalog(settings.enzyme_catalog, workspace_root=ctx.workspace_root)
        # Keep common non-DpnI cutters with 1..6 sites on positive construct (cap at 30 for fast O(N^2) ranking)
        informative: list[tuple[int, int, EnzymeDefinition]] = []
        for enz in cat.values():
            if enz.methylation_required == "dam":
                continue
            cuts_pos, _ = scan_restriction_cuts(dna_seq, record.topology, [enz], eff_meth)
            if 1 <= len(cuts_pos) <= 6:
                informative.append((0 if enz.rcutsmart_activity_pct >= 50 else 1, len(cuts_pos), enz))
        informative.sort(key=lambda item: (item[0], item[1], item[2].name))
        pool = [item[2] for item in informative[:30]]
        if not pool:
            pool = list(cat.values())[:20]

    candidates: list[DiagnosticDigestOption] = []
    max_k = min(inp.max_enzymes_per_combo, len(pool))
    for k in range(1, max_k + 1):
        for combo in itertools.combinations(pool, k):
            pos_bands, pos_cuts = _simulate_cut_sizes(dna_seq, record.topology, combo, eff_meth)
            if pos_cuts == 0:
                continue
            all_bands = list(pos_bands)
            ctrl_map: dict[str, list[int]] = {}
            deltas: list[int] = []
            ratios: list[float] = [_min_separation_ratio(pos_bands)]

            if inp.include_uncut:
                ctrl_map["uncut"] = [len(dna_seq)]
                deltas.append(_band_pattern_delta(pos_bands, [len(dna_seq)], pos_cuts, 0))

            ctrl_lane_data: list[tuple[str, list[int]]] = []
            for label, c_rec, c_seq, c_meth in controls:
                c_bands, c_cuts = _simulate_cut_sizes(c_seq, c_rec.topology, combo, c_meth)
                ctrl_map[label] = c_bands
                ctrl_lane_data.append((label, c_bands))
                all_bands.extend(c_bands)
                deltas.append(_band_pattern_delta(pos_bands, c_bands, pos_cuts, c_cuts))
                ratios.append(_min_separation_ratio(c_bands))

            min_band = min(all_bands) if all_bands else 0
            min_sep = min(ratios) if ratios else 1.0
            min_delta = min(deltas) if deltas else min(pos_bands)

            temps = sorted({e.opt_temp_c for e in combo})
            temp_ok = (max(temps) - min(temps)) <= 5
            buf_ok = all(e.rcutsmart_activity_pct >= 50 for e in combo) and temp_ok
            rec_temp = 37 if 37 in temps else temps[0]

            score = 100.0
            if min_band < inp.min_band_bp:
                score -= 45.0 + 0.1 * (inp.min_band_bp - min_band)
            if min_sep < inp.min_separation_ratio:
                score -= 30.0 + 25.0 * (inp.min_separation_ratio - min_sep)
            if controls and min_delta < 100:
                score -= 50.0 + 0.3 * (100 - min_delta)
            elif min_delta >= 100:
                score += min(30.0, min_delta / 40.0)
            if not buf_ok:
                score -= 25.0
            if len(combo) == 1:
                score += 6.0  # Slight parsimony bonus for single-enzyme digest
            if 2 <= len(pos_bands) <= 6:
                score += 4.0

            def _lane_bands(sizes: Sequence[int], is_uncut: bool = False) -> list[dict[str, Any]]:
                mx = max(sizes, default=1)
                return [
                    {
                        "size_bp": b,
                        "relative_mobility": helling_southern_rf(b, gel_percent=settings.gel_percent, min_bp=min_bp, max_bp=max_bp),
                        "intensity": round(max(0.15, min(1.0, b / max(1, mx))), 4),
                        "label": f"{b} bp (uncut)" if is_uncut else f"{b} bp",
                    }
                    for b in sizes
                ]

            lanes: list[dict[str, Any]] = [
                {
                    "name": f"Ladder ({ladder_name})",
                    "is_ladder": True,
                    "bands": [
                        {
                            "size_bp": bp,
                            "relative_mobility": helling_southern_rf(bp, gel_percent=settings.gel_percent, min_bp=min_bp, max_bp=max_bp),
                            "intensity": round(max(0.25, min(1.0, bp / max(ladder_sizes, default=1))), 4),
                            "label": f"{bp} bp",
                        }
                        for bp in sorted(ladder_sizes, reverse=True)
                    ],
                }
            ]
            if inp.include_uncut:
                lanes.append({"name": "Uncut", "is_ladder": False, "bands": _lane_bands([len(dna_seq)], is_uncut=True)})
            for clabel, cbands in ctrl_lane_data:
                lanes.append({"name": clabel, "is_ladder": False, "bands": _lane_bands(cbands)})
            lanes.append(
                {
                    "name": f"Positive Clone ({record.name or record.id}) (+)",
                    "is_ladder": False,
                    "bands": _lane_bands(pos_bands),
                }
            )

            enz_names = [e.name for e in combo]
            rationale = (
                f"{'+'.join(enz_names)} at {rec_temp} C: positive bands={pos_bands} bp, "
                f"min_band={min_band} bp, min_sep={min_sep:.2f}x, min_delta_vs_controls={min_delta} bp"
                + ("" if buf_ok else " [buffer/temp mismatch]")
            )
            candidates.append(
                DiagnosticDigestOption(
                    rank=0,
                    enzymes=enz_names,
                    score=round(score, 3),
                    min_band_bp=min_band,
                    min_separation_ratio=min_sep,
                    min_delta_vs_controls_bp=min_delta,
                    buffer_compatible=buf_ok,
                    opt_temps_c=[e.opt_temp_c for e in combo],
                    recommended_temp_c=rec_temp,
                    expected_bands_positive=pos_bands,
                    control_bands=ctrl_map,
                    gel_lanes=lanes,
                    rationale=rationale,
                )
            )

    candidates.sort(
        key=lambda item: (
            -item.score,
            -item.min_delta_vs_controls_bp,
            -item.min_band_bp,
            len(item.enzymes),
            item.enzymes,
        )
    )
    ranked = [
        item.model_copy(update={"rank": idx + 1}) for idx, item in enumerate(candidates[: inp.top_n])
    ]
    top_lanes = ranked[0].gel_lanes if ranked else []
    ladder_bands = [
        GelBandPrediction(
            fragment_id=f"ladder_{bp}bp",
            size_bp=bp,
            rf=helling_southern_rf(bp, gel_percent=settings.gel_percent, min_bp=min_bp, max_bp=max_bp),
            relative_mobility=helling_southern_rf(bp, gel_percent=settings.gel_percent, min_bp=min_bp, max_bp=max_bp),
            log10_bp=round(math.log10(bp), 5),
            intensity=round(max(0.25, min(1.0, bp / max(ladder_sizes, default=1))), 4),
            ladder_bracket=f"{bp} bp",
        )
        for bp in sorted(ladder_sizes, reverse=True)
    ]
    warnings: list[str] = []
    if not ranked:
        warnings.append("No informative diagnostic restriction digest found among candidate enzymes.")
    elif controls and ranked[0].min_delta_vs_controls_bp < 100:
        warnings.append(
            f"Best diagnostic digest ({'+'.join(ranked[0].enzymes)}) has control delta {ranked[0].min_delta_vs_controls_bp} bp (< 100 bp)."
        )

    out = OutputModel(
        record_id=record.id,
        topology=record.topology,
        sequence_length=len(dna_seq),
        enzymes_used=ranked[0].enzymes if ranked else [],
        effective_methylation=eff_meth,
        cut_count=len(ranked[0].expected_bands_positive) if ranked else 0,
        gel_percent=settings.gel_percent,
        ladder=ladder_name,
        ladder_bands=ladder_bands,
        gel_lanes=top_lanes,
        diagnostic_suggestions=ranked,
        warnings=warnings,
    )
    _, out_path = _save_outputs(out, inp, ctx)
    if out_path is not None:
        out = out.model_copy(update={"output_path": out_path})
    return out


def execute(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> OutputModel:
    """Perform deterministic restriction enzyme digestion and agarose virtual gel prediction."""
    origin_label = ""
    if inp.record is not None:
        record = inp.record
        if inp.topology is not None and inp.topology != record.topology:
            record = record.model_copy(update={"topology": inp.topology})
        origin_label = f"memory:{record.id}"
    elif inp.input_path is not None:
        resolved_in = resolve_tool_input_path(inp.input_path, ctx)
        record = load_sequence(resolved_in)
        if inp.topology is not None and inp.topology != record.topology:
            record = record.model_copy(update={"topology": inp.topology})
        origin_label = str(resolved_in)
    elif inp.sequence is not None:
        cleaned = "".join(inp.sequence.split()).upper()
        if not cleaned:
            raise ValueError("Input `sequence` for `digest` must be non-empty.")
        record = SequenceRecord.from_sequence(
            cleaned,
            id=inp.product_prefix or inp.product_id or "digest_input",
            molecule="DNA",
            topology=inp.topology or "circular",
        )
        origin_label = "inline:sequence"
    else:
        raise ValueError("Provide `record`, `input_path`, or `sequence` to `digest`.")

    if record.molecule != "DNA":
        raise ValueError(f"`digest` requires a DNA construct, got molecule={record.molecule!r}.")

    dna_seq = "".join(record.sequence_str().split()).upper()
    if not dna_seq:
        raise ValueError("Input DNA sequence for `digest` must be non-empty.")

    invalid = sorted({ch for ch in dna_seq if ch not in VALID_DNA_CHARS})
    if invalid:
        raise ValueError(f"Sequence contains invalid IUPAC DNA base(s): {invalid}.")

    if inp.action == "suggest_diagnostic":
        return _execute_suggest_diagnostic(record, dna_seq, inp, settings, ctx)

    eff_enzyme_specs: list[str] = list(inp.enzymes)
    if inp.enzyme_set:
        eff_enzyme_specs.extend(
            load_enzyme_set_names(inp.enzyme_set, workspace_root=ctx.workspace_root)
        )
    if inp.enzyme_list_path is not None:
        list_path = resolve_tool_input_path(inp.enzyme_list_path, ctx)
        eff_enzyme_specs.extend(
            load_enzyme_set_names(list_path, workspace_root=ctx.workspace_root)
        )

    enzymes_resolved = resolve_enzymes(
        eff_enzyme_specs,
        catalog=settings.enzyme_catalog,
        workspace_root=ctx.workspace_root,
    )
    enz_by_name = {e.name: e for e in enzymes_resolved}
    enzymes_used = [e.name for e in enzymes_resolved]
    eff_meth = _effective_methylation(record, settings)
    raw_cuts, blocked_sites = scan_restriction_cuts(dna_seq, record.topology, enzymes_resolved, eff_meth)

    warnings: list[str] = []
    # Guard against distinct cuts sharing identical `top_cut` (cannot form dsDNA fragment).
    cuts: list[RestrictionCut] = []
    seen_top: dict[int, RestrictionCut] = {}
    for c in raw_cuts:
        if c.top_cut in seen_top:
            prev = seen_top[c.top_cut]
            warnings.append(
                f"Skipped overlapping cut by {c.enzyme} at top_cut={c.top_cut} "
                f"(already cut by {prev.enzyme})."
            )
            continue
        seen_top[c.top_cut] = c
        cuts.append(c)

    # Warn if cutting linear DNA too close (< min_5prime_flank_bp) to either DNA terminus.
    seq_len = len(dna_seq)
    if record.topology == "linear":
        for c in cuts:
            edef = enz_by_name.get(c.enzyme)
            if edef is None:
                continue
            flank_left = c.site_start
            flank_right = seq_len - c.site_end
            min_flank = min(flank_left, flank_right)
            if min_flank < edef.min_5prime_flank_bp:
                warnings.append(
                    f"Low cleavage efficiency warning for {edef.name} near linear terminus "
                    f"(flank={min_flank} bp < min_5prime_flank_bp={edef.min_5prime_flank_bp} bp); "
                    f"prepend 5' clamp such as '{edef.recommended_clamp_seq}'."
                )

    # Warn if adjacent staggered cuts cross on the bottom strand.
    if len(cuts) >= 2:
        for i in range(len(cuts)):
            nxt = cuts[(i + 1) % len(cuts)]
            cur = cuts[i]
            if i < len(cuts) - 1 and cur.bot_cut > nxt.bot_cut:
                warnings.append(
                    f"Overlapping staggered cuts between {cur.enzyme} (top={cur.top_cut}, bot={cur.bot_cut}) "
                    f"and {nxt.enzyme} (top={nxt.top_cut}, bot={nxt.bot_cut})."
                )

    ladder_name, ladder_sizes = resolve_ladder_sizes(settings.ladder)
    min_bp = min(100, min(ladder_sizes))
    max_bp = max(15000, max(ladder_sizes))

    phosphorylated = not settings.dephosphorylate
    prefix = inp.product_prefix or inp.product_id or record.id

    raw_pieces: list[
        tuple[str, int, int, bool, Topology, str | None, str | None, TerminalEnd, TerminalEnd]
    ] = []

    if not cuts:
        warnings.append(
            f"No productive cleavage sites found for {enzymes_used}; returning uncut {record.topology} construct."
        )
        if record.topology == "linear":
            in_left, in_right = extract_terminal_ends_from_record(record)
            if settings.dephosphorylate:
                in_left = in_left.model_copy(update={"phosphorylated": False})
                in_right = in_right.model_copy(update={"phosphorylated": False})
        else:
            in_left = TerminalEnd(overhang_type="blunt", overhang_seq="", phosphorylated=phosphorylated)
            in_right = TerminalEnd(overhang_type="blunt", overhang_seq="", phosphorylated=phosphorylated)
        raw_pieces.append(
            (dna_seq, 0, seq_len, False, record.topology, None, None, in_left, in_right)
        )
    elif record.topology == "circular":
        if len(cuts) == 1:
            c0 = cuts[0]
            frag_seq = dna_seq[c0.top_cut :] + dna_seq[: c0.top_cut]
            left_frag_right, right_frag_left = cut_terminal_ends(c0, phosphorylated=phosphorylated)
            raw_pieces.append(
                (
                    frag_seq,
                    c0.top_cut,
                    c0.top_cut,
                    True,
                    "linear",
                    c0.enzyme,
                    c0.enzyme,
                    right_frag_left,
                    left_frag_right,
                )
            )
        else:
            for idx, left_cut in enumerate(cuts):
                right_cut = cuts[(idx + 1) % len(cuts)]
                if left_cut.top_cut < right_cut.top_cut:
                    frag_seq = dna_seq[left_cut.top_cut : right_cut.top_cut]
                    wraps = False
                else:
                    frag_seq = dna_seq[left_cut.top_cut :] + dna_seq[: right_cut.top_cut]
                    wraps = True
                _, frag_left_end = cut_terminal_ends(left_cut, phosphorylated=phosphorylated)
                frag_right_end, _ = cut_terminal_ends(right_cut, phosphorylated=phosphorylated)
                raw_pieces.append(
                    (
                        frag_seq,
                        left_cut.top_cut,
                        right_cut.top_cut,
                        wraps,
                        "linear",
                        left_cut.enzyme,
                        right_cut.enzyme,
                        frag_left_end,
                        frag_right_end,
                    )
                )
    else:
        in_left, in_right = extract_terminal_ends_from_record(record)
        if settings.dephosphorylate:
            in_left = in_left.model_copy(update={"phosphorylated": False})
            in_right = in_right.model_copy(update={"phosphorylated": False})

        cut_ends = [cut_terminal_ends(c, phosphorylated=phosphorylated) for c in cuts]
        # Piece 0: [0, cuts[0].top_cut)
        raw_pieces.append(
            (
                dna_seq[: cuts[0].top_cut],
                0,
                cuts[0].top_cut,
                False,
                "linear",
                in_left.enzyme,
                cuts[0].enzyme,
                in_left,
                cut_ends[0][0],
            )
        )
        # Internal pieces
        for idx in range(len(cuts) - 1):
            lc = cuts[idx]
            rc = cuts[idx + 1]
            raw_pieces.append(
                (
                    dna_seq[lc.top_cut : rc.top_cut],
                    lc.top_cut,
                    rc.top_cut,
                    False,
                    "linear",
                    lc.enzyme,
                    rc.enzyme,
                    cut_ends[idx][1],
                    cut_ends[idx + 1][0],
                )
            )
        # Final piece: [cuts[-1].top_cut, seq_len)
        raw_pieces.append(
            (
                dna_seq[cuts[-1].top_cut :],
                cuts[-1].top_cut,
                seq_len,
                False,
                "linear",
                cuts[-1].enzyme,
                in_right.enzyme,
                cut_ends[-1][1],
                in_right,
            )
        )

    if settings.sort_by == "size":
        raw_pieces.sort(
            key=lambda p: (-len(p[0]), p[0], p[7].overhang_seq, p[8].overhang_seq, p[1])
        )

    fragments: list[DigestFragment] = []
    for idx, piece in enumerate(raw_pieces):
        frag_seq, s_pos, e_pos, wraps, frag_topo, l_enz, r_enz, l_end, r_end = piece
        frag_len = len(frag_seq)
        frag_id = f"{prefix}_frag_{idx + 1}"
        frag_name = f"{record.name or record.id} fragment {idx + 1} ({frag_len} bp)"
        rf_val = helling_southern_rf(
            frag_len, gel_percent=settings.gel_percent, min_bp=min_bp, max_bp=max_bp
        )

        if not cuts:
            uncut_fwd: list[dict[str, Any]] = []
            if frag_topo == "linear" and settings.dephosphorylate:
                for feat in record.current.features:
                    if is_terminal_end_feature(feat):
                        uncut_fwd.append({"feat_del": feat.id})
                for feat in build_terminal_end_features(l_end, r_end, frag_len):
                    uncut_fwd.append(
                        {"feat_add": feat.model_dump(mode="json", exclude_defaults=True, exclude_none=True)}
                    )
            frag_record = record_operation(
                record,
                tool="digest",
                fwd=uncut_fwd,
                actor=inp.actor,
                params={
                    "enzymes": enzymes_used,
                    "cut_count": 0,
                    "methylation": eff_meth,
                    "dephosphorylated": settings.dephosphorylate,
                    **(
                        {
                            "left_end": l_end.model_dump(mode="json"),
                            "right_end": r_end.model_dump(mode="json"),
                        }
                        if frag_topo == "linear"
                        else {}
                    ),
                },
            )
        else:
            frag_record = _build_fragment_record(
                parent=record,
                parent_seq=dna_seq,
                frag_id=frag_id,
                frag_name=frag_name,
                frag_seq=frag_seq,
                frag_start=s_pos,
                frag_end=e_pos,
                wraps_origin=wraps,
                frag_topology=frag_topo,
                left_end=l_end,
                right_end=r_end,
                enzymes_used=enzymes_used,
                settings=settings,
                inp=inp,
                origin_label=origin_label,
            )

        fragments.append(
            DigestFragment(
                fragment_index=idx,
                id=frag_id,
                name=frag_name,
                length=frag_len,
                sequence=frag_seq,
                start=s_pos,
                end=e_pos,
                wraps_origin=wraps,
                left_enzyme=l_enz,
                right_enzyme=r_enz,
                left_end=l_end,
                right_end=r_end,
                rf=rf_val,
                record=frag_record,
            )
        )

    if blocked_sites:
        warnings.append(f"{len(blocked_sites)} recognition site(s) blocked from cleavage.")

    max_frag_bp = max((f.length for f in fragments), default=1)
    max_lad_bp = max(ladder_sizes, default=1)

    ladder_bands = [
        GelBandPrediction(
            fragment_id=f"ladder_{bp}bp",
            size_bp=bp,
            rf=helling_southern_rf(bp, gel_percent=settings.gel_percent, min_bp=min_bp, max_bp=max_bp),
            relative_mobility=helling_southern_rf(
                bp, gel_percent=settings.gel_percent, min_bp=min_bp, max_bp=max_bp
            ),
            log10_bp=round(math.log10(bp), 5),
            intensity=round(max(0.25, min(1.0, bp / max_lad_bp)), 4),
            ladder_bracket=f"{bp} bp",
        )
        for bp in sorted(ladder_sizes, reverse=True)
    ]

    gel_bands = [
        GelBandPrediction(
            fragment_id=frag.id,
            size_bp=frag.length,
            rf=frag.rf,
            relative_mobility=frag.rf,
            log10_bp=round(math.log10(max(1, frag.length)), 5),
            intensity=round(max(0.15, min(1.0, frag.length / max(1, max_frag_bp))), 4),
            ladder_bracket=_ladder_bracket_label(frag.length, ladder_sizes),
        )
        for frag in sorted(fragments, key=lambda f: (-f.length, f.fragment_index))
    ]

    gel_lanes: list[dict[str, Any]] = [
        {
            "name": f"Ladder ({ladder_name})",
            "is_ladder": True,
            "bands": [
                {
                    "size_bp": b.size_bp,
                    "relative_mobility": b.rf,
                    "intensity": b.intensity,
                    "label": f"{b.size_bp} bp",
                }
                for b in ladder_bands
            ],
        },
        {
            "name": f"{record.name or record.id} ({'+'.join(enzymes_used)})",
            "is_ladder": False,
            "bands": [
                {
                    "size_bp": b.size_bp,
                    "relative_mobility": b.rf,
                    "intensity": b.intensity,
                    "label": f"{b.size_bp} bp",
                }
                for b in gel_bands
            ],
        },
    ]

    out = OutputModel(
        record_id=record.id,
        topology=record.topology,
        sequence_length=seq_len,
        enzymes_used=enzymes_used,
        effective_methylation=eff_meth,
        cut_count=len(cuts),
        cuts=cuts,
        blocked_sites=blocked_sites,
        fragments=fragments,
        gel_percent=settings.gel_percent,
        ladder=ladder_name,
        ladder_bands=ladder_bands,
        gel_bands=gel_bands,
        gel_lanes=gel_lanes,
        warnings=warnings,
    )

    dir_paths, out_path = _save_outputs(out, inp, ctx)
    if dir_paths or out_path is not None:
        out = out.model_copy(update={"output_paths": dir_paths, "output_path": out_path})
    return out


SPEC: ActionSpec[InputModel, SettingsModel, OutputModel] = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
