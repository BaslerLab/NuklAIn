#!/usr/bin/env python3
"""Verify attribution, 5-file tool/plugin contracts, and Examples/ confidentiality.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import os
import re
import sys
import tomllib
from pathlib import Path

ATTRIBUTION = (
    "Developed with Google Antigravity by Marek Basler — "
    "Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"
)

SKIP_DIRS = frozenset(
    {
        ".git",
        ".pixi",
        ".nuklain",
        ".workspace",
        ".venv",
        "venv",
        "Examples",
        "Agents_Scripts",
        "node_modules",
        "target",
        "dist",
        "build",
        "__pycache__",
        ".pytest_cache",
        ".mypy_cache",
        ".ruff_cache",
        ".hypothesis",
    }
)

ATTRIBUTION_SUFFIXES = frozenset({".py", ".sh", ".ps1", ".ts", ".tsx", ".md", ".html"})
TEXT_SCAN_SUFFIXES = frozenset(
    {".py", ".sh", ".ps1", ".ts", ".tsx", ".md", ".html", ".toml", ".json", ".yml", ".yaml", ".cff", ".txt"}
)

REQUIRED_README_HEADINGS = (
    re.compile(r"^#{1,6}\s+.*(purpose|scope|overview)", re.IGNORECASE | re.MULTILINE),
    re.compile(r"^#{1,6}\s+.*scientific", re.IGNORECASE | re.MULTILINE),
    re.compile(r"^#{1,6}\s+.*settings", re.IGNORECASE | re.MULTILINE),
    re.compile(r"^#{1,6}\s+.*example", re.IGNORECASE | re.MULTILINE),
)


def _iter_repo_files(repo_root: Path) -> list[Path]:
    """Walk non-ignored repository files deterministically."""
    files: list[Path] = []
    for dirpath, dirnames, filenames in os.walk(repo_root):
        dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIRS)
        base = Path(dirpath)
        for name in sorted(filenames):
            files.append(base / name)
    return files


_HTML_TAG_RE = re.compile(r"<[^>]+>")
_SPACE_RE = re.compile(r"\s+")


def _check_attributions(files: list[Path], repo_root: Path) -> list[str]:
    errors: list[str] = []
    for path in files:
        suffix = path.suffix.lower()
        if suffix not in ATTRIBUTION_SUFFIXES:
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        if suffix == ".html":
            plain = _SPACE_RE.sub(" ", _HTML_TAG_RE.sub("", text)).replace("( ", "(").replace(" )", ")")
            has_attr = ATTRIBUTION in text or ATTRIBUTION in plain
        else:
            has_attr = ATTRIBUTION in text
        if not has_attr:
            errors.append(f"Missing attribution: {path.relative_to(repo_root).as_posix()}")
    return errors


def _check_tool_contracts(repo_root: Path) -> list[str]:
    errors: list[str] = []
    roots = [
        repo_root / "packages" / "core" / "src" / "nuklain" / "tools",
        repo_root / "plugins",
    ]
    for parent in roots:
        if not parent.is_dir():
            continue
        for item in sorted(parent.iterdir()):
            if not item.is_dir() or item.name.startswith((".", "_")):
                continue
            rel = item.relative_to(repo_root).as_posix()
            for required in ("manifest.toml", "README.md", "README.html", "schema.py", "tool.py", "tests"):
                if not (item / required).exists():
                    errors.append(f"Tool/plugin contract missing `{required}` in {rel}")
            manifest_path = item / "manifest.toml"
            if manifest_path.is_file():
                try:
                    data = tomllib.loads(manifest_path.read_text(encoding="utf-8"))
                    sources = data.get("scientific_sources", [])
                    if not isinstance(sources, list) or len(sources) == 0:
                        errors.append(f"Manifest missing non-empty `scientific_sources` in {rel}/manifest.toml")
                except Exception as exc:
                    errors.append(f"Invalid TOML in {rel}/manifest.toml: {exc}")
            readme_path = item / "README.md"
            if readme_path.is_file():
                readme_text = readme_path.read_text(encoding="utf-8")
                for pattern in REQUIRED_README_HEADINGS:
                    if not pattern.search(readme_text):
                        errors.append(
                            f"Tool README missing required section matching /{pattern.pattern}/ in {rel}/README.md"
                        )
    return errors


def _check_examples_confidentiality(files: list[Path], repo_root: Path) -> list[str]:
    examples_dir = repo_root / "Examples"
    if not examples_dir.is_dir():
        return []
    secret_tokens: list[str] = []
    for raw_name in os.listdir(examples_dir):
        secret_tokens.append(raw_name.lower())
        stem = Path(raw_name).stem.lower()
        if len(stem) >= 3:
            secret_tokens.append(stem)
    if not secret_tokens:
        return []

    errors: list[str] = []
    for path in files:
        if path.suffix.lower() not in TEXT_SCAN_SUFFIXES and path.name not in {".gitignore", "LICENSE"}:
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        for lineno, line in enumerate(text.splitlines(), 1):
            low = line.lower()
            if any(tok in low for tok in secret_tokens):
                # Do NOT print or reveal the matched token or line contents.
                errors.append(
                    f"Confidentiality violation (`Examples/` identifier detected): "
                    f"{path.relative_to(repo_root).as_posix()}:{lineno}"
                )
    return errors


def main() -> int:
    """Run attribution, tool contract, and Examples/ confidentiality gates."""
    repo_root = Path(__file__).resolve().parent.parent
    files = _iter_repo_files(repo_root)
    errors: list[str] = []
    errors.extend(_check_attributions(files, repo_root))
    errors.extend(_check_tool_contracts(repo_root))
    errors.extend(_check_examples_confidentiality(files, repo_root))

    if errors:
        for err in errors:
            print(f"ERROR: {err}", file=sys.stderr)
        return 1

    print(f"OK: Checked {len(files)} repository file(s); attribution, contracts, and confidentiality gates passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
