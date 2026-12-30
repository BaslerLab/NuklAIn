"""Pure deterministic execution handler and ActionSpec export for `render_figure`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import base64
import hashlib
import json
from pathlib import Path
from typing import Any

from nuklain.io.dispatch import load_sequence
from nuklain.model import SequenceRecord
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.render.exporter import MIME_TYPES, render_figure
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.render_figure.schema import InputModel, OutputModel, SettingsModel

_MANIFEST = load_tool_manifest(__file__)


def _load_json_input(
    path: Path,
) -> tuple[SequenceRecord | None, list[dict[str, Any]] | None, list[int] | None]:
    raw = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(raw, list):
        return None, [item for item in raw if isinstance(item, dict)], None
    if isinstance(raw, dict):
        if raw.get("schema") == "nkl/1.0":
            return SequenceRecord.model_validate(raw), None, None
        raw_output = raw.get("output")
        payload: dict[str, Any] = raw_output if isinstance(raw_output, dict) else raw
        if "sequences" in payload:
            return load_sequence(path), None, None
        lanes = payload.get("gel_lanes") or payload.get("lanes")
        if isinstance(lanes, list):
            return None, [item for item in lanes if isinstance(item, dict)], None
        frags = payload.get("fragment_sizes") or payload.get("fragments")
        if isinstance(frags, list):
            if all(isinstance(x, (int, float)) for x in frags):
                return None, None, [int(x) for x in frags]
            if all(isinstance(x, dict) for x in frags):
                sizes = [int(x.get("size_bp") or x.get("length") or 0) for x in frags]
                return None, None, [sz for sz in sizes if sz > 0]
    raise ValueError(f"JSON input file `{path}` is neither a SequenceRecord nor gel lane data.")


def execute(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> OutputModel:
    """Render a deterministic collision-free figure in `svg`, `png`, `jpg`, or `pdf`."""
    record = inp.record
    gel_lanes = inp.gel_lanes
    fragment_sizes = inp.fragment_sizes
    warnings: list[str] = []

    if record is None and inp.input_path is not None:
        src_path = resolve_tool_input_path(inp.input_path, ctx)
        if src_path.suffix.lower() == ".json" and not src_path.name.lower().endswith(".oc.json"):
            j_rec, j_lanes, j_frags = _load_json_input(src_path)
            record = j_rec
            if gel_lanes is None:
                gel_lanes = j_lanes
            if fragment_sizes is None:
                fragment_sizes = j_frags
        else:
            record = load_sequence(src_path)

    if settings.view_mode != "gel" and record is None:
        raise ValueError(
            f"Provide `record` or `input_path` when rendering `view_mode='{settings.view_mode}'`."
        )
    if (
        settings.view_mode == "gel"
        and record is None
        and not gel_lanes
        and fragment_sizes is None
    ):
        raise ValueError(
            "Provide `gel_lanes`, `fragment_sizes`, `record`, or `input_path` for `view_mode='gel'`."
        )

    scene, payload = render_figure(
        record=record,
        view_mode=settings.view_mode,
        preset=settings.preset,
        fmt=settings.format,
        dpi=settings.dpi,
        width_px=settings.width_px,
        height_px=settings.height_px,
        title=inp.title,
        subtitle=inp.subtitle,
        enzymes=inp.enzymes,
        gel_lanes=gel_lanes,
        fragment_sizes=fragment_sizes,
        gel_percent=settings.gel_percent,
        ladder_name=settings.ladder_name,
        show_features=settings.show_features,
        show_enzymes=settings.show_enzymes,
        show_primers=settings.show_primers,
        show_ticks=settings.show_ticks,
        show_labels=settings.show_labels,
        unique_cutters_only=settings.unique_cutters_only,
        max_enzymes=settings.max_enzymes,
        seq_start=inp.seq_start,
        seq_end=inp.seq_end,
        workspace_root=ctx.workspace_root,
    )

    written_path: Path | None = None
    if inp.output_path is not None:
        dst = resolve_tool_output_path(inp.output_path, ctx)
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_bytes(payload)
        written_path = dst

    payload_sha = f"sha256:{hashlib.sha256(payload).hexdigest()}"
    svg_text = payload.decode("utf-8") if settings.format == "svg" else None
    include_b64 = settings.include_base64 or (settings.format != "svg" and written_path is None)
    b64_text = base64.b64encode(payload).decode("ascii") if include_b64 else None

    return OutputModel(
        view_mode=scene.view_mode,
        preset=scene.preset,
        format=settings.format,
        mime_type=MIME_TYPES[settings.format],
        width=scene.width,
        height=scene.height,
        output_path=written_path,
        output_sha256=payload_sha,
        byte_length=len(payload),
        svg_content=svg_text,
        content_base64=b64_text,
        scene_graph=scene,
        layout_diagnostics=scene.layout_diagnostics,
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
