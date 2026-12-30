"""Centralized resource, config, UI-dist, plugin, and docs resolution for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import importlib.resources
import os
from pathlib import Path

import nuklain.identity as _identity

__all__ = [
    "get_bundled_data_root",
    "resolve_bundled_plugins_dir",
    "resolve_bundled_ui_dist",
    "resolve_config_dir",
    "resolve_config_file",
    "resolve_docs_path",
]


def _validate_rel_path(rel_path: str | Path) -> Path:
    raw = str(rel_path)
    if "\x00" in raw:
        raise ValueError("Resource path contains invalid null byte.")
    return Path(rel_path)


def get_bundled_data_root() -> Path | None:
    """Return the bundled package `_data` root directory when present, else `None`."""
    local_data = Path(__file__).resolve().parent / "_data"
    if local_data.is_dir():
        return local_data
    try:
        traversable = importlib.resources.files("nuklain") / "_data"
        candidate = Path(str(traversable))
        if candidate.is_dir():
            return candidate
    except Exception:
        pass
    return None


def _env_override_candidates(rel: Path, *, env_var: str | None) -> list[Path]:
    if not env_var:
        return []
    raw = os.environ.get(env_var, "").strip()
    if not raw:
        return []

    raw_entries = (
        [part for part in raw.split(os.pathsep) if part.strip()]
        if env_var == "NUKLAIN_WIZARDS_DIR"
        else [raw]
    )
    candidates: list[Path] = []
    for entry in raw_entries:
        env_base = Path(entry).expanduser().resolve()
        if env_var == "NUKLAIN_CONFIG_DIR":
            if rel == Path("configs") or rel == Path("."):
                candidates.append(env_base)
            elif rel.parts and rel.parts[0] == "configs":
                sub = Path(*rel.parts[1:])
                candidates.append(env_base / sub)
                candidates.append(env_base / rel)
            else:
                candidates.append(env_base / rel)
        elif env_var == "NUKLAIN_WIZARDS_DIR":
            if rel == Path("configs/wizards") or rel == Path("wizards"):
                candidates.append(env_base)
            else:
                candidates.append(env_base / rel)
        else:
            candidates.append(env_base / rel)
    return candidates


def _iter_repo_roots(workspace_root: Path | None) -> list[Path]:
    roots: list[Path] = []
    for candidate in (
        _identity.find_repo_root(workspace_root) if workspace_root is not None else None,
        _identity.find_repo_root(),
    ):
        if candidate is not None:
            resolved = candidate.resolve()
            if resolved not in roots:
                roots.append(resolved)
    return roots


def resolve_config_file(
    rel_path: str | Path,
    *,
    workspace_root: Path | None = None,
    env_var: str | None = "NUKLAIN_CONFIG_DIR",
) -> Path | None:
    """Resolve a configuration file with strict precedence: workspace > env > repo > bundled `_data`."""
    rel = _validate_rel_path(rel_path)
    if rel.is_absolute():
        return rel.resolve() if rel.is_file() else None

    if workspace_root is not None:
        ws_cand = (workspace_root.resolve() / rel).resolve()
        if ws_cand.is_file():
            return ws_cand

    for env_cand in _env_override_candidates(rel, env_var=env_var):
        resolved_env = env_cand.resolve()
        if resolved_env.is_file():
            return resolved_env

    for repo_root in _iter_repo_roots(workspace_root):
        repo_cand = (repo_root / rel).resolve()
        if repo_cand.is_file():
            return repo_cand

    data_root = get_bundled_data_root()
    if data_root is not None:
        bundled_cand = (data_root / rel).resolve()
        if bundled_cand.is_file():
            return bundled_cand

    return None


def resolve_config_dir(
    rel_path: str | Path = "configs",
    *,
    workspace_root: Path | None = None,
    env_var: str | None = "NUKLAIN_CONFIG_DIR",
) -> Path | None:
    """Resolve a configuration directory with strict precedence: workspace > env > repo > bundled `_data`."""
    rel = _validate_rel_path(rel_path)
    if rel.is_absolute():
        return rel.resolve() if rel.is_dir() else None

    if workspace_root is not None:
        ws_cand = (workspace_root.resolve() / rel).resolve()
        if ws_cand.is_dir():
            return ws_cand

    for env_cand in _env_override_candidates(rel, env_var=env_var):
        resolved_env = env_cand.resolve()
        if resolved_env.is_dir():
            return resolved_env

    for repo_root in _iter_repo_roots(workspace_root):
        repo_cand = (repo_root / rel).resolve()
        if repo_cand.is_dir():
            return repo_cand

    data_root = get_bundled_data_root()
    if data_root is not None:
        bundled_cand = (data_root / rel).resolve()
        if bundled_cand.is_dir():
            return bundled_cand

    return None


def resolve_bundled_ui_dist() -> Path | None:
    """Resolve UI static distribution directory from `NUKLAIN_UI_DIST`, repo checkout, or `_data/ui_dist`."""
    override = os.environ.get("NUKLAIN_UI_DIST", "").strip()
    if override:
        cand = Path(override).expanduser().resolve()
        if cand.is_dir():
            return cand

    repo_root = _identity.find_repo_root()
    if repo_root is not None:
        repo_dist = (repo_root / "packages" / "ui" / "dist").resolve()
        if repo_dist.is_dir():
            return repo_dist

    data_root = get_bundled_data_root()
    if data_root is not None:
        bundled_dist = (data_root / "ui_dist").resolve()
        if bundled_dist.is_dir():
            return bundled_dist

    return None


def resolve_bundled_plugins_dir() -> Path | None:
    """Resolve the plugins directory from repo checkout or bundled `_data/plugins`."""
    repo_root = _identity.find_repo_root()
    if repo_root is not None:
        repo_plugins = (repo_root / "plugins").resolve()
        if repo_plugins.is_dir():
            return repo_plugins

    data_root = get_bundled_data_root()
    if data_root is not None:
        bundled_plugins = (data_root / "plugins").resolve()
        if bundled_plugins.is_dir():
            return bundled_plugins

    return None


def resolve_docs_path(rel_path: str | Path) -> Path | None:
    """Resolve a documentation file or directory from repo checkout or bundled `_data`."""
    rel = _validate_rel_path(rel_path)
    if rel.is_absolute():
        return rel.resolve() if rel.exists() else None

    repo_root = _identity.find_repo_root()
    if repo_root is not None:
        repo_cand = (repo_root / rel).resolve()
        if repo_cand.exists():
            return repo_cand

    data_root = get_bundled_data_root()
    if data_root is not None:
        bundled_cand = (data_root / rel).resolve()
        if bundled_cand.exists():
            return bundled_cand

    return None
