"""Shared manifest loading and workspace-safe path helpers for NuklAIn tools.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import tomllib
from pathlib import Path

from nuklain.registry.spec import ActionContext, ToolManifest

__all__ = [
    "load_tool_manifest",
    "resolve_tool_input_path",
    "resolve_tool_output_path",
]


def _check_no_null_bytes(path: Path | str) -> Path:
    raw = str(path)
    if "\x00" in raw:
        raise ValueError("Path contains invalid null byte.")
    return Path(path)


def load_tool_manifest(tool_file: str | Path) -> ToolManifest:
    """Load and validate `manifest.toml` given a tool module path, directory, or manifest path."""
    target = Path(tool_file)
    if target.is_dir():
        manifest_path = target / "manifest.toml"
    elif target.name == "manifest.toml":
        manifest_path = target
    else:
        manifest_path = target.with_name("manifest.toml")
    raw = tomllib.loads(manifest_path.read_text(encoding="utf-8"))
    return ToolManifest.model_validate(raw)


def resolve_tool_input_path(path: Path | str, ctx: ActionContext | Path) -> Path:
    """Resolve a tool input path workspace-first, falling back to CWD only when workspace lacks it."""
    p = _check_no_null_bytes(path)
    if p.is_absolute():
        return p
    ws = ctx if isinstance(ctx, Path) else ctx.workspace_root
    cand = ws / p
    if cand.exists():
        return cand
    if p.exists():
        return p
    return cand


def resolve_tool_output_path(path: Path | str, ctx: ActionContext | Path) -> Path:
    """Resolve a tool output path, anchoring relative paths to `ctx.workspace_root`."""
    p = _check_no_null_bytes(path)
    if p.is_absolute():
        return p
    ws = ctx if isinstance(ctx, Path) else ctx.workspace_root
    return ws / p
