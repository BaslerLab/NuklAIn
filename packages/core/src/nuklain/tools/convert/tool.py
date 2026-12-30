"""Pure deterministic execution handler and ActionSpec export for `convert`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import re
from pathlib import Path

from nuklain.io.dispatch import (
    default_extension,
    detect_format,
    dumps_sequences,
    load_sequences,
    normalize_format,
    save_sequences,
)
from nuklain.model import SequenceRecord
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.convert.schema import InputModel, OutputModel, SettingsModel

_MANIFEST = load_tool_manifest(__file__)
_MULTI_RECORD_FORMATS = frozenset({"fasta", "genbank", "embl", "gff3", "tsv", "csv"})


def _non_clobbering_default_out(stem: str, ext: str, ctx: ActionContext) -> Path:
    """Return a default auto-export filename that never clobbers an existing file on disk."""
    cand = Path(f"{stem}{ext}")
    dst = resolve_tool_output_path(cand, ctx)
    if not dst.exists():
        return cand
    conv = Path(f"{stem}_converted{ext}")
    if not resolve_tool_output_path(conv, ctx).exists():
        return conv
    for idx in range(2, 100):
        numbered = Path(f"{stem}_converted_{idx}{ext}")
        if not resolve_tool_output_path(numbered, ctx).exists():
            return numbered
    return conv


def _safe_export_stem(raw: str | None) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "_", (raw or "construct").strip()).strip("._-")
    if not cleaned or cleaned.lower() == "examples":
        return "construct"
    return cleaned


def _resolve_target_format(inp: InputModel, settings: SettingsModel) -> str:
    if inp.to_format and inp.to_format.strip():
        target_fmt = normalize_format(inp.to_format)
    elif inp.output_path is not None and inp.output_path.suffix and settings.to_format == "nkl":
        target_fmt = detect_format(inp.output_path)
    else:
        target_fmt = normalize_format(settings.to_format)
    if target_fmt == "nkl" and settings.gzip:
        target_fmt = "nkl.gz"
    return target_fmt


def _display_workspace_path(written: Path, ctx: ActionContext) -> str:
    try:
        return written.resolve().relative_to(ctx.workspace_root.resolve()).as_posix()
    except ValueError:
        return str(written)


def execute(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> OutputModel:
    """Convert sequences between biological file formats deterministically."""
    target_fmt = _resolve_target_format(inp, settings)
    inc_history = (
        inp.include_history if inp.include_history is not None else settings.include_history
    )

    if inp.record is not None:
        source_fmt = normalize_format(inp.from_format) if inp.from_format else "nkl"
        records = [inp.record]
        effective_out = inp.output_path
        if effective_out is None and ctx.surface in {"fred", "mcp"}:
            ext = default_extension(
                target_fmt,
                molecule=records[0].molecule,
                gzip=settings.gzip or target_fmt == "nkl.gz",
            )
            effective_out = _non_clobbering_default_out(
                _safe_export_stem(records[0].name or records[0].id),
                ext,
                ctx,
            )

        if effective_out is not None:
            dst = resolve_tool_output_path(effective_out, ctx)
            written = save_sequences(
                records,
                dst,
                format=target_fmt,
                embed_ancestors=settings.embed_ancestors,
                include_history=inc_history,
                line_width=settings.line_width,
                gzip=settings.gzip or target_fmt == "nkl.gz",
            )
            rel = _display_workspace_path(written, ctx)
            return OutputModel(
                from_format=source_fmt,
                to_format=target_fmt,
                record_count=len(records),
                output_path=written,
                output_paths=[written],
                summary=f"Exported `{records[0].id}` as {target_fmt} to `{rel}`.",
                records=records,
            )
        serialized = dumps_sequences(
            records,
            target_fmt,
            embed_ancestors=settings.embed_ancestors,
            include_history=inc_history,
            line_width=settings.line_width,
        )
        return OutputModel(
            from_format=source_fmt,
            to_format=target_fmt,
            record_count=len(records),
            summary=f"Serialized `{records[0].id}` to {target_fmt} ({len(records)} record).",
            records=records,
            content=serialized if isinstance(serialized, str) else None,
        )

    raw_inputs: list[Path] = []
    if inp.input_path is not None:
        raw_inputs.append(inp.input_path)
    raw_inputs.extend(inp.input_paths)
    if not raw_inputs:
        raise ValueError("Provide `input_path`, `input_paths`, or `record` to convert.")

    resolved_inputs = [resolve_tool_input_path(p, ctx) for p in raw_inputs]
    source_formats = [
        normalize_format(inp.from_format) if inp.from_format else detect_format(p)
        for p in resolved_inputs
    ]
    primary_source_fmt = source_formats[0]

    loaded_per_file: list[list[SequenceRecord]] = [
        load_sequences(p, format=fmt) for p, fmt in zip(resolved_inputs, source_formats, strict=True)
    ]
    all_records = [rec for group in loaded_per_file for rec in group]

    effective_out = inp.output_path
    if effective_out is None and ctx.surface in {"fred", "mcp"} and all_records:
        ext = default_extension(
            target_fmt,
            molecule=all_records[0].molecule,
            gzip=settings.gzip or target_fmt == "nkl.gz",
        )
        effective_out = _non_clobbering_default_out(
            _safe_export_stem(all_records[0].name or all_records[0].id),
            ext,
            ctx,
        )

    if effective_out is None:
        serialized = dumps_sequences(
            all_records,
            target_fmt,
            embed_ancestors=settings.embed_ancestors,
            include_history=inc_history,
            line_width=settings.line_width,
        )
        return OutputModel(
            from_format=primary_source_fmt,
            to_format=target_fmt,
            record_count=len(all_records),
            summary=f"Serialized {len(all_records)} record(s) from {primary_source_fmt} to {target_fmt}.",
            records=all_records,
            content=serialized if isinstance(serialized, str) else None,
        )

    dst = resolve_tool_output_path(effective_out, ctx)
    is_dir_target = (
        len(resolved_inputs) > 1
        and (dst.is_dir() or (not dst.suffix and target_fmt not in _MULTI_RECORD_FORMATS))
    )
    if is_dir_target:
        dst.mkdir(parents=True, exist_ok=True)
        written_paths: list[Path] = []
        for src_path, group in zip(resolved_inputs, loaded_per_file, strict=True):
            ext = default_extension(
                target_fmt,
                molecule=group[0].molecule,
                gzip=settings.gzip or target_fmt == "nkl.gz",
            )
            stem = src_path.name
            for known_ext in (".nkl.gz", ".oc.json"):
                if stem.lower().endswith(known_ext):
                    stem = stem[: -len(known_ext)]
                    break
            else:
                stem = src_path.stem
            out_file = dst / f"{stem}{ext}"
            written_paths.append(
                save_sequences(
                    group,
                    out_file,
                    format=target_fmt,
                    embed_ancestors=settings.embed_ancestors,
                    include_history=inc_history,
                    line_width=settings.line_width,
                    gzip=settings.gzip or target_fmt == "nkl.gz",
                )
            )
        rel_dir = _display_workspace_path(dst, ctx)
        return OutputModel(
            from_format=primary_source_fmt,
            to_format=target_fmt,
            record_count=len(all_records),
            output_path=written_paths[0],
            output_paths=written_paths,
            summary=f"Exported {len(written_paths)} {target_fmt} file(s) to `{rel_dir}`.",
            records=all_records,
        )

    written = save_sequences(
        all_records,
        dst,
        format=target_fmt,
        embed_ancestors=settings.embed_ancestors,
        include_history=inc_history,
        line_width=settings.line_width,
        gzip=settings.gzip or target_fmt == "nkl.gz",
    )
    rel = _display_workspace_path(written, ctx)
    return OutputModel(
        from_format=primary_source_fmt,
        to_format=target_fmt,
        record_count=len(all_records),
        output_path=written,
        output_paths=[written],
        summary=f"Exported {len(all_records)} record(s) as {target_fmt} to `{rel}`.",
        records=all_records,
    )


SPEC = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
