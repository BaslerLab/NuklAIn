"""Automated sequence feature annotation tool (`annotate`) and ActionSpec export.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from nuklain.history.dag import record_operation
from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.model import Feature, SequenceRecord
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.annotate.matcher import load_feature_libraries, match_sequence_parts
from nuklain.tools.annotate.schema import AnnotationHit, InputModel, OutputModel, SettingsModel

_MANIFEST = load_tool_manifest(__file__)


def _load_target_record(inp: InputModel, ctx: ActionContext) -> SequenceRecord:
    if inp.record is not None:
        record = inp.record.model_copy(deep=True)
    elif inp.input_path is not None:
        resolved = resolve_tool_input_path(inp.input_path, ctx)
        record = load_sequence(resolved)
    elif inp.sequence is not None:
        seq_clean = "".join(inp.sequence.split()).upper()
        if not seq_clean:
            raise ValueError("Provided `sequence` must not be empty.")
        molecule = inp.molecule or ("RNA" if "U" in seq_clean and "T" not in seq_clean else "DNA")
        topology = inp.topology or "linear"
        record = SequenceRecord.from_sequence(
            seq_clean,
            id="annotated_seq",
            name="annotated_seq",
            molecule=molecule,
            topology=topology,
        )
    else:
        raise ValueError("One of `record`, `input_path`, or `sequence` must be provided to `annotate`.")

    if record.molecule == "PROTEIN":
        raise ValueError("`annotate` requires a DNA or RNA sequence record, got PROTEIN.")

    if inp.topology is not None and inp.topology != record.topology:
        record = record.model_copy(update={"topology": inp.topology})
    return record


def _find_existing_feature_id(
    existing_features: list[Feature],
    *,
    start: int,
    end: int,
    strand: int,
    template_id: str,
    label: str,
) -> str | None:
    target_label = label.strip().lower()
    for feat in existing_features:
        if feat.start == start and feat.end == end and feat.strand == strand:
            if feat.qualifiers.get("template_id") == template_id:
                return feat.id
            if feat.label.strip().lower() == target_label or feat.label.strip() == template_id:
                return feat.id
    return None


def _allocate_feature_id(used_ids: set[str], counter: int) -> tuple[str, int]:
    idx = counter
    while f"f{idx}" in used_ids:
        idx += 1
    fid = f"f{idx}"
    used_ids.add(fid)
    return fid, idx + 1


def execute(
    inp: InputModel,
    settings: SettingsModel,
    ctx: ActionContext,
) -> OutputModel:
    """Discover and attach sequence features on linear or circular DNA/RNA constructs."""
    record = _load_target_record(inp, ctx)
    seq = record.sequence_str()
    topology = record.topology
    molecule = record.molecule
    warnings: list[str] = []

    if inp.custom_library_path is not None and not inp.custom_library_path.is_absolute():
        custom_lib: Path | None = resolve_tool_input_path(inp.custom_library_path, ctx)
    else:
        custom_lib = inp.custom_library_path

    libraries_loaded, parts = load_feature_libraries(
        settings.feature_libraries,
        workspace_root=ctx.workspace_root,
        custom_library_path=custom_lib,
    )
    if not parts:
        warnings.append("No sequence feature templates were loaded from configured libraries.")

    matches = match_sequence_parts(
        seq,
        topology=topology,
        molecule=molecule,
        parts=parts,
        min_identity=settings.min_identity,
        min_coverage=settings.min_coverage,
        resolve_overlaps=settings.resolve_overlaps,
        search_protein=settings.search_protein,
        kmer_size=settings.kmer_size,
    )

    used_ids = {f.id for f in record.current.features}
    next_idx = len(record.current.features) + 1
    fwd_ops: list[dict[str, Any]] = []
    hits: list[AnnotationHit] = []
    features_added = 0

    for match in matches:
        existing_id = _find_existing_feature_id(
            record.current.features,
            start=match.start,
            end=match.end,
            strand=match.strand,
            template_id=match.part.id,
            label=match.part.label,
        )
        if existing_id is not None:
            feat_id = existing_id
        else:
            feat_id, next_idx = _allocate_feature_id(used_ids, next_idx)
            new_feat = Feature(
                id=feat_id,
                start=match.start,
                end=match.end,
                strand=match.strand,
                type=match.part.type,
                label=match.part.label,
                color=match.part.color,
                qualifiers={
                    "template_id": match.part.id,
                    "library": match.part.library,
                    "identity": match.identity,
                    "coverage": match.coverage,
                    "matched_via": match.matched_via,
                },
            )
            fwd_ops.append({"feat_add": new_feat.model_dump(mode="json")})
            features_added += 1

        hits.append(
            AnnotationHit(
                id=match.part.id,
                feature_id=feat_id,
                label=match.part.label,
                type=match.part.type,
                start=match.start,
                end=match.end,
                strand=match.strand,
                length_bp=match.length_bp,
                wraps_origin=match.wraps_origin,
                identity=match.identity,
                coverage=match.coverage,
                score=round(match.score, 6),
                mismatches=match.mismatches,
                gaps=match.gaps,
                matched_via=match.matched_via,
                color=match.part.color,
                is_coding=match.part.is_coding,
            )
        )

    updated_record = record_operation(
        record,
        tool="annotate",
        fwd=fwd_ops,
        actor=inp.actor,
        params={
            "libraries": libraries_loaded,
            "min_identity": settings.min_identity,
            "min_coverage": settings.min_coverage,
            "resolve_overlaps": settings.resolve_overlaps,
            "search_protein": settings.search_protein,
            "kmer_size": settings.kmer_size,
            "hits_found": len(hits),
            "features_added": features_added,
        },
    )

    written_path: Path | None = None
    if inp.output_path is not None:
        target_out = resolve_tool_output_path(inp.output_path, ctx)
        written_path = save_sequence(updated_record, target_out)

    return OutputModel(
        record_id=updated_record.id,
        topology=topology,
        molecule=molecule,
        sequence_length_nt=len(seq),
        libraries_loaded=libraries_loaded,
        hits_found=len(hits),
        features_added=features_added,
        hits=hits,
        record=updated_record,
        output_path=written_path,
        warnings=warnings,
    )


SPEC = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
