"""UI static bundle resolution and on-demand Node TypeScript dist builder.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import nuklain.identity as _identity
from nuklain.resources import resolve_bundled_ui_dist


def _resolve_node_binary(repo_root: Path | None = None) -> str | None:
    which_node = shutil.which("node")
    if which_node:
        return which_node
    candidates: list[Path] = [Path(sys.executable).resolve().parent / "node"]
    if repo_root is not None:
        candidates.insert(0, repo_root / ".pixi" / "envs" / "default" / "bin" / "node")
    detected_root = _identity.find_repo_root()
    if detected_root is not None:
        candidates.append(detected_root / ".pixi" / "envs" / "default" / "bin" / "node")
    for cand in candidates:
        if cand.is_file():
            return str(cand)
    return None


def resolve_ui_dist_dir(repo_root: Path | None = None) -> Path:
    """Resolve UI dist directory from `NUKLAIN_UI_DIST`, `<repo_root>/packages/ui/dist`, or bundled `_data`."""
    override = os.environ.get("NUKLAIN_UI_DIST", "").strip()
    if override:
        return Path(override).expanduser().resolve()
    if repo_root is not None:
        return repo_root.resolve() / "packages" / "ui" / "dist"
    detected_root = _identity.find_repo_root()
    if detected_root is not None:
        return detected_root.resolve() / "packages" / "ui" / "dist"
    bundled = resolve_bundled_ui_dist()
    if bundled is not None:
        return bundled
    return Path(".").resolve() / "packages" / "ui" / "dist"


def _latest_src_mtime(src_dir: Path) -> float | None:
    if not src_dir.is_dir():
        return None
    latest: float | None = None
    for path in src_dir.rglob("*"):
        if path.is_file():
            mtime = path.stat().st_mtime
            if latest is None or mtime > latest:
                latest = mtime
    return latest


def ensure_ui_dist(repo_root: Path | None = None) -> Path | None:
    """Ensure `dist/index.html` is built and fresh when `packages/ui/scripts/build_dist.ts` exists."""
    root = repo_root.resolve() if repo_root is not None else _identity.find_repo_root()
    dist_dir = resolve_ui_dist_dir(repo_root=repo_root)
    index_html = dist_dir / "index.html"
    if root is None:
        if index_html.is_file():
            return dist_dir
        bundled = resolve_bundled_ui_dist()
        if bundled is not None and (bundled / "index.html").is_file():
            return bundled
        return None
    build_script = root / "packages" / "ui" / "scripts" / "build_dist.ts"

    if not build_script.is_file():
        if index_html.is_file():
            return dist_dir
        if repo_root is None:
            bundled = resolve_bundled_ui_dist()
            if bundled is not None and (bundled / "index.html").is_file():
                return bundled
        return None

    needs_build = not index_html.is_file()
    if not needs_build:
        dist_mtime = index_html.stat().st_mtime
        latest_src = _latest_src_mtime(root / "packages" / "ui" / "src")
        if latest_src is not None and dist_mtime < latest_src:
            needs_build = True

    if not needs_build:
        return dist_dir

    node_bin = _resolve_node_binary(root)
    if node_bin is None:
        return dist_dir if index_html.is_file() else None

    env = os.environ.copy()
    env.setdefault("NUKLAIN_UI_DIST", str(dist_dir))
    proc = subprocess.run(
        [node_bin, "--no-warnings", "--experimental-strip-types", str(build_script)],
        cwd=str(root),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        detail = (proc.stderr or proc.stdout or "").strip()
        raise RuntimeError(f"Failed to build UI dist via `{build_script}`: {detail}")

    return dist_dir
