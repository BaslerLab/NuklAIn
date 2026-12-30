"""Dynamic Typer command builder turning any `ActionSpec` into CLI flags with 4-layer config.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import inspect
import json
import types
from collections.abc import Callable
from pathlib import Path
from typing import Any, Literal, Union, get_args, get_origin

import typer
from pydantic import BaseModel

from nuklain.config import canonical_json_dumps
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import ExecutionRecorder
from nuklain.registry.spec import ActionContext, ActionSpec


def _unwrap_optional(annotation: Any) -> Any:
    """Extract the core type from `T | None` / `Optional[T]`."""
    origin = get_origin(annotation)
    if origin in (Union, types.UnionType):
        non_none = [arg for arg in get_args(annotation) if arg is not type(None)]
        if len(non_none) == 1:
            return non_none[0]
    return annotation


def _typer_param_spec(annotation: Any) -> tuple[Any, bool]:
    """Map a Pydantic field annotation to `(typer_optional_annotation, needs_json_decode)`.

    All generated CLI flags default to `None` so omitted flags never override `--settings`
    or workspace `configs/*.toml` defaults.
    """
    core = _unwrap_optional(annotation)
    origin = get_origin(core)

    if core is bool:
        return (bool | None), False
    if core is int:
        return (int | None), False
    if core is float:
        return (float | None), False
    if core is str:
        return (str | None), False
    if core is Path:
        return (Path | None), False
    if origin is Literal:
        return (str | None), False
    if origin is list:
        elem_args = get_args(core)
        elem = _unwrap_optional(elem_args[0]) if elem_args else str
        if elem in (str, int, float, Path):
            return (list[elem] | None), False  # type: ignore[valid-type]
        return (str | None), True

    return (str | None), True


def _kebab(name: str) -> str:
    return name.replace("_", "-")


def _make_option_default(
    field_name: str,
    annotation: Any,
    description: str | None,
    *,
    flag_prefix: str = "",
) -> Any:
    flag = f"--{flag_prefix}{_kebab(field_name)}"
    core = _unwrap_optional(annotation)
    help_text = description or f"Set `{field_name}`."
    if core is bool:
        neg_flag = f"--no-{flag_prefix}{_kebab(field_name)}"
        return typer.Option(None, f"{flag}/{neg_flag}", help=help_text)
    return typer.Option(None, flag, help=help_text)


def _decode_value(raw: Any, needs_json: bool) -> Any:
    if raw is None or not needs_json:
        return raw
    if isinstance(raw, str):
        return json.loads(raw)
    return raw


def build_tool_command(
    spec: ActionSpec[Any, Any, Any],
    *,
    registry: ToolRegistry,
) -> Callable[..., None]:
    """Generate a Typer-compatible command function for `spec` enforcing 4-layer config."""
    params: list[inspect.Parameter] = []
    input_fields: list[tuple[str, str, bool]] = []
    setting_fields: list[tuple[str, str, bool]] = []
    used_flags: set[str] = {"settings", "input_json", "json", "workspace"}

    for fname, finfo in spec.input_model.model_fields.items():
        typer_ann, needs_json = _typer_param_spec(finfo.annotation)
        param_name = f"in_{fname}" if fname in used_flags else fname
        prefix = "in-" if fname in used_flags else ""
        used_flags.add(f"{prefix}{fname}")
        params.append(
            inspect.Parameter(
                param_name,
                inspect.Parameter.KEYWORD_ONLY,
                default=_make_option_default(
                    fname,
                    finfo.annotation,
                    finfo.description,
                    flag_prefix=prefix,
                ),
                annotation=typer_ann,
            )
        )
        input_fields.append((param_name, fname, needs_json))

    for fname, finfo in spec.settings_model.model_fields.items():
        typer_ann, needs_json = _typer_param_spec(finfo.annotation)
        is_conflict = fname in used_flags
        param_name = f"setting_{fname}" if is_conflict else fname
        prefix = "setting-" if is_conflict else ""
        used_flags.add(f"{prefix}{fname}")
        params.append(
            inspect.Parameter(
                param_name,
                inspect.Parameter.KEYWORD_ONLY,
                default=_make_option_default(
                    fname,
                    finfo.annotation,
                    finfo.description,
                    flag_prefix=prefix,
                ),
                annotation=typer_ann,
            )
        )
        setting_fields.append((param_name, fname, needs_json))

    params.extend(
        [
            inspect.Parameter(
                "__nkl_settings",
                inspect.Parameter.KEYWORD_ONLY,
                default=typer.Option(
                    None,
                    "--settings",
                    help="Explicit `.toml` or `.json` settings override file.",
                ),
                annotation=Path | None,
            ),
            inspect.Parameter(
                "__nkl_input_json",
                inspect.Parameter.KEYWORD_ONLY,
                default=typer.Option(
                    None,
                    "--input-json",
                    help="JSON object string or `@path.json` supplying structured tool input.",
                ),
                annotation=str | None,
            ),
            inspect.Parameter(
                "__nkl_json",
                inspect.Parameter.KEYWORD_ONLY,
                default=typer.Option(
                    False,
                    "--json",
                    help="Emit canonical machine-readable JSON output.",
                ),
                annotation=bool,
            ),
            inspect.Parameter(
                "__nkl_workspace",
                inspect.Parameter.KEYWORD_ONLY,
                default=typer.Option(
                    None,
                    "--workspace",
                    help="Workspace root directory (defaults to current working directory).",
                ),
                annotation=Path | None,
            ),
        ]
    )

    def _command(**kwargs: Any) -> None:
        settings_file: Path | None = kwargs.pop("__nkl_settings", None)
        input_json_arg: str | None = kwargs.pop("__nkl_input_json", None)
        json_out: bool = bool(kwargs.pop("__nkl_json", False))
        workspace_arg: Path | None = kwargs.pop("__nkl_workspace", None)

        ws = (workspace_arg or Path(".")).resolve()
        inp_payload: dict[str, Any] = {}
        if input_json_arg is not None:
            raw_json_str = (
                Path(input_json_arg[1:]).read_text(encoding="utf-8")
                if input_json_arg.startswith("@")
                else input_json_arg
            )
            loaded = json.loads(raw_json_str)
            if not isinstance(loaded, dict):
                typer.echo("`--input-json` must decode to a JSON object.", err=True)
                raise typer.Exit(code=1)
            inp_payload.update(loaded)

        for param_name, field_name, needs_json in input_fields:
            val = kwargs.get(param_name)
            if val is not None:
                inp_payload[field_name] = _decode_value(val, needs_json)

        settings_overrides: dict[str, Any] = {}
        for param_name, field_name, needs_json in setting_fields:
            val = kwargs.get(param_name)
            if val is not None:
                settings_overrides[field_name] = _decode_value(val, needs_json)

        recorder = ExecutionRecorder(workspace_root=ws, registry=registry)
        ctx = ActionContext(workspace_root=ws, surface="cli")

        try:
            result = recorder.run_tool(
                spec.manifest.id,
                inp_payload,
                settings_overrides=settings_overrides or None,
                settings_file=settings_file,
                ctx=ctx,
                registry=registry,
            )
        except Exception as exc:
            if json_out:
                typer.echo(
                    canonical_json_dumps(
                        {
                            "tool_id": spec.manifest.id,
                            "status": "error",
                            "error_type": type(exc).__name__,
                            "error": str(exc),
                        }
                    ),
                    err=True,
                )
            else:
                typer.echo(f"Error [{type(exc).__name__}]: {exc}", err=True)
            raise typer.Exit(code=1) from exc

        if json_out:
            typer.echo(canonical_json_dumps(result.model_dump(mode="json")))
        else:
            typer.echo(
                f"[{result.tool_id}] status={result.status} settings_sha256={result.settings_sha256}"
            )
            out_data = (
                result.output.model_dump(mode="json")
                if isinstance(result.output, BaseModel)
                else result.output
            )
            typer.echo(json.dumps(out_data, indent=2, sort_keys=True, default=str))

    _command.__name__ = spec.manifest.id
    _command.__doc__ = spec.manifest.summary
    _command.__signature__ = inspect.Signature(params, return_annotation=None)  # type: ignore[attr-defined]
    return _command


def mount_tool_command(
    app: typer.Typer,
    spec: ActionSpec[Any, Any, Any],
    *,
    registry: ToolRegistry,
    name: str | None = None,
    hidden: bool = False,
) -> None:
    """Mount an `ActionSpec` onto a `Typer` application as a subcommand."""
    cmd_fn = build_tool_command(spec, registry=registry)
    app.command(name or spec.manifest.cli_name, help=spec.manifest.summary, hidden=hidden)(cmd_fn)
