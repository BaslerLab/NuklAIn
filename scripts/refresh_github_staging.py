#!/usr/bin/env python3
"""Deterministic local GitHub staging refresh script for NuklAIn (`github_repo_staging/`).

Syncs the source repository into `github_repo_staging/` while preserving `.git`,
enforcing strict exclusions (private data, caches, build artifacts, `.github/workflows/ci.yml`,
and `.github/workflows/docs.yml`), scrubbing `~` paths, regenerating `.html` docs
inside the staging tree, and optionally creating a local git commit (NEVER pushing or tagging).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import argparse
import fnmatch
import json
import os
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

ATTRIBUTION = (
    "Developed with Google Antigravity by Marek Basler — "
    "Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"
)

EXCLUDED_DIRS: frozenset[str] = frozenset(
    {
        ".git",
        ".pixi",
        ".nuklain",
        ".workspace",
        ".venv",
        "venv",
        ".pytest_cache",
        ".mypy_cache",
        ".ruff_cache",
        ".hypothesis",
        ".tox",
        "Examples",
        "Agents_Scripts",
        "node_modules",
        "dist",
        "build",
        "target",
        "__pycache__",
        "github_repo_staging",
        "orders",
        "primers",
        "protocols",
        "pET15b_Hcp2_build",
    }
)

EXCLUDED_EXACT_RELPATHS: frozenset[str] = frozenset(
    {
        ".github/workflows/ci.yml",
        ".github/workflows/docs.yml",
    }
)

EXCLUDED_ROOT_GLOBS: tuple[str, ...] = (
    "*.nkl",
    "*.dna",
    "*.fasta",
    "*.png",
    "*.tsv",
    "primers_*.json",
)

EXCLUDED_ANY_DIR_SUFFIXES: tuple[str, ...] = (".egg-info",)

SCRUB_SUFFIXES: frozenset[str] = frozenset(
    {
        ".md",
        ".py",
        ".ts",
        ".tsx",
        ".toml",
        ".yml",
        ".yaml",
        ".json",
        ".sh",
        ".ps1",
        ".txt",
        ".cff",
    }
)

_PRIVATE_HOME_PREFIX = "/home/" + "marek"
_PRIVATE_REPO_PREFIX = _PRIVATE_HOME_PREFIX + "/Antigravity/VibeClone"
_PRIVATE_HOME_RE = re.compile(rf"{re.escape(_PRIVATE_HOME_PREFIX)}\b")


@dataclass(frozen=True)
class StagingReport:
    """Summary report returned by `refresh_staging`."""

    source_root: str
    staging_root: str
    copied_files: int
    removed_files: int
    scrubbed_files: int
    html_regenerated: bool
    home_marek_matches: int
    workflows_clean: bool
    committed: bool
    commit_sha: str | None


def find_repo_root(start: Path | None = None) -> Path:
    """Locate the NuklAIn repository root containing `identity.toml`."""
    cursor = (start or Path(__file__).resolve()).resolve()
    if cursor.is_file():
        cursor = cursor.parent
    for candidate in (cursor, *cursor.parents):
        if (candidate / "identity.toml").is_file():
            return candidate
    return Path(__file__).resolve().parents[1]


def is_excluded_relpath(rel_posix: str) -> bool:
    """Return True if a repository-relative POSIX path must be excluded from staging."""
    norm = rel_posix.strip("/")
    if not norm:
        return False
    if norm in EXCLUDED_EXACT_RELPATHS:
        return True
    parts = norm.split("/")
    for part in parts:
        if part in EXCLUDED_DIRS:
            return True
        if any(part.endswith(suffix) for suffix in EXCLUDED_ANY_DIR_SUFFIXES):
            return True
    if len(parts) == 1:
        filename = parts[0]
        if any(fnmatch.fnmatch(filename, pat) for pat in EXCLUDED_ROOT_GLOBS):
            return True
    return False


def scrub_private_paths(text: str) -> str:
    """Rewrite workstation-specific home-directory references to repo-relative paths."""
    updated = text
    updated = updated.replace(f"file://{_PRIVATE_REPO_PREFIX}/", "")
    updated = updated.replace(f"file://{_PRIVATE_REPO_PREFIX}", ".")
    updated = updated.replace(f"{_PRIVATE_REPO_PREFIX}/.pixi/envs/default/bin/", "")
    updated = updated.replace(f"{_PRIVATE_REPO_PREFIX}/", "")
    updated = updated.replace(_PRIVATE_REPO_PREFIX, ".")
    updated = _PRIVATE_HOME_RE.sub("~", updated)
    return updated


def iter_sync_files(source_root: Path) -> list[Path]:
    """Enumerate all non-excluded files under `source_root` sorted deterministically."""
    collected: list[Path] = []
    for dirpath, dirnames, filenames in os.walk(source_root):
        rel_dir = Path(dirpath).relative_to(source_root)
        rel_dir_posix = "" if rel_dir == Path(".") else rel_dir.as_posix()
        kept_dirs: list[str] = []
        for d in sorted(dirnames):
            cand_rel = f"{rel_dir_posix}/{d}" if rel_dir_posix else d
            if not is_excluded_relpath(cand_rel):
                kept_dirs.append(d)
        dirnames[:] = kept_dirs

        for name in sorted(filenames):
            cand_rel = f"{rel_dir_posix}/{name}" if rel_dir_posix else name
            if not is_excluded_relpath(cand_rel):
                collected.append(Path(cand_rel))
    return collected


def find_private_path_matches(root: Path) -> list[str]:
    """Scan non-git, non-pycache files under `root` for `~` strings."""
    matches: list[str] = []
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in {".git", "__pycache__"})
        base = Path(dirpath)
        for name in sorted(filenames):
            file_path = base / name
            try:
                raw = file_path.read_bytes()
            except OSError:
                continue
            if b"\x00" in raw:
                continue
            text = raw.decode("utf-8", errors="replace")
            if _PRIVATE_HOME_PREFIX in text:
                matches.append(file_path.relative_to(root).as_posix())
    return matches


def _remove_stale_staging_entries(staging_root: Path, expected_relpaths: set[str]) -> int:
    removed = 0
    for dirpath, dirnames, filenames in os.walk(staging_root, topdown=False):
        rel_dir = Path(dirpath).relative_to(staging_root)
        if ".git" in rel_dir.parts:
            continue
        base = Path(dirpath)
        for name in filenames:
            rel_file = (rel_dir / name).as_posix() if rel_dir != Path(".") else name
            if rel_file not in expected_relpaths:
                (base / name).unlink()
                removed += 1
        for d in dirnames:
            if d == ".git":
                continue
            subdir = base / d
            if subdir.is_dir():
                try:
                    subdir.rmdir()
                except OSError:
                    pass
    return removed


def refresh_staging(
    source_root: Path,
    staging_root: Path,
    *,
    dry_run: bool = False,
    commit: bool = False,
    commit_message: str = "Release v0.2.0",
    regenerate_html: bool = True,
) -> StagingReport:
    """Sync `source_root` into `staging_root`, scrub private paths, regenerate HTML, and verify."""
    source_root = source_root.resolve()
    staging_root = staging_root.resolve()
    rel_files = iter_sync_files(source_root)
    expected_relpaths = {p.as_posix() for p in rel_files}

    if dry_run:
        return StagingReport(
            source_root=str(source_root),
            staging_root=str(staging_root),
            copied_files=len(rel_files),
            removed_files=0,
            scrubbed_files=0,
            html_regenerated=False,
            home_marek_matches=0,
            workflows_clean=True,
            committed=False,
            commit_sha=None,
        )

    staging_root.mkdir(parents=True, exist_ok=True)
    removed_count = _remove_stale_staging_entries(staging_root, expected_relpaths)

    copied_count = 0
    scrubbed_count = 0
    for rel in rel_files:
        src = source_root / rel
        dst = staging_root / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        copied_count += 1
        if dst.suffix.lower() in SCRUB_SUFFIXES:
            original = dst.read_text(encoding="utf-8")
            scrubbed = scrub_private_paths(original)
            if scrubbed != original:
                dst.write_text(scrubbed, encoding="utf-8")
                scrubbed_count += 1

    for forbidden_rel in EXCLUDED_EXACT_RELPATHS:
        forbidden_path = staging_root / forbidden_rel
        if forbidden_path.exists():
            forbidden_path.unlink()

    html_regenerated = False
    if regenerate_html:
        md_script = staging_root / "scripts" / "md_to_html.py"
        if md_script.is_file():
            proc = subprocess.run(
                [sys.executable, "-B", str(md_script)],
                cwd=str(staging_root),
                capture_output=True,
                text=True,
                check=False,
            )
            if proc.returncode != 0:
                raise RuntimeError(
                    f"md_to_html.py failed inside staging `{staging_root}`:\n{proc.stdout}\n{proc.stderr}"
                )
            check_proc = subprocess.run(
                [sys.executable, "-B", str(md_script), "--check"],
                cwd=str(staging_root),
                capture_output=True,
                text=True,
                check=False,
            )
            if check_proc.returncode != 0:
                raise RuntimeError(
                    f"md_to_html.py --check failed inside staging `{staging_root}`:\n"
                    f"{check_proc.stdout}\n{check_proc.stderr}"
                )
            html_regenerated = True

    matches = find_private_path_matches(staging_root)
    if matches:
        raise RuntimeError(
            f"Private `{_PRIVATE_HOME_PREFIX}` path leak detected in staging files: {matches}"
        )

    workflows_clean = not any(
        (staging_root / rel).exists() for rel in EXCLUDED_EXACT_RELPATHS
    )
    if not workflows_clean:
        raise RuntimeError("Excluded workflow files (`ci.yml` / `docs.yml`) exist in staging!")

    committed = False
    commit_sha: str | None = None
    if commit:
        git_dir = staging_root / ".git"
        if not git_dir.exists():
            raise RuntimeError(f"`--commit` requested but `{git_dir}` does not exist.")
        subprocess.run(
            ["git", "-C", str(staging_root), "add", "-A"],
            check=True,
            capture_output=True,
            text=True,
        )
        diff_proc = subprocess.run(
            ["git", "-C", str(staging_root), "diff", "--cached", "--quiet"],
            check=False,
        )
        if diff_proc.returncode != 0:
            subprocess.run(
                ["git", "-C", str(staging_root), "commit", "-m", commit_message],
                check=True,
                capture_output=True,
                text=True,
            )
            committed = True
        head_proc = subprocess.run(
            ["git", "-C", str(staging_root), "rev-parse", "--short", "HEAD"],
            check=True,
            capture_output=True,
            text=True,
        )
        commit_sha = head_proc.stdout.strip() or None

    return StagingReport(
        source_root=str(source_root),
        staging_root=str(staging_root),
        copied_files=copied_count,
        removed_files=removed_count,
        scrubbed_files=scrubbed_count,
        html_regenerated=html_regenerated,
        home_marek_matches=len(matches),
        workflows_clean=workflows_clean,
        committed=committed,
        commit_sha=commit_sha,
    )


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint for refreshing `github_repo_staging/`."""
    parser = argparse.ArgumentParser(
        description="Sync NuklAIn source tree into github_repo_staging/ cleanly without pushing."
    )
    parser.add_argument(
        "--source",
        type=Path,
        default=None,
        help="Source repository root (default: auto-detected root).",
    )
    parser.add_argument(
        "--target",
        type=Path,
        default=None,
        help="Target staging directory (default: <source>/github_repo_staging).",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Inspect file counts without modifying staging.",
    )
    parser.add_argument(
        "--commit",
        action="store_true",
        help="Create a local git commit inside staging if changes exist (never pushes or tags).",
    )
    parser.add_argument(
        "--message",
        default="Release v0.2.0",
        help="Commit message when --commit is passed (default: 'Release v0.2.0').",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Emit machine-readable JSON summary.",
    )
    args = parser.parse_args(argv)

    source_root = (args.source or find_repo_root()).resolve()
    staging_root = (args.target or (source_root / "github_repo_staging")).resolve()
    report = refresh_staging(
        source_root,
        staging_root,
        dry_run=bool(args.dry_run),
        commit=bool(args.commit),
        commit_message=str(args.message),
    )

    if args.json:
        print(json.dumps(report.__dict__, indent=2))
    else:
        print(
            f"OK: Staged {report.copied_files} files into `{report.staging_root}` "
            f"(removed={report.removed_files}, scrubbed={report.scrubbed_files}, "
            f"html_regenerated={report.html_regenerated}, home_marek_matches={report.home_marek_matches}, "
            f"committed={report.committed}, commit_sha={report.commit_sha})."
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
