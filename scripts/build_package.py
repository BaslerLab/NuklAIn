#!/usr/bin/env python3
"""Build self-contained NuklAIn PEP 427 wheel (`.whl`) and sdist (`.tar.gz`) using Python stdlib.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import argparse
import base64
import csv
import hashlib
import importlib.util
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import tomllib
import zipfile
from pathlib import Path
from typing import Any

ATTRIBUTION = (
    "Developed with Google Antigravity by Marek Basler — "
    "Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"
)

_FIXED_ZIP_DT = (2026, 1, 1, 0, 0, 0)
_FIXED_TAR_MTIME = 1767225600
_IGNORE_PATTERNS = shutil.ignore_patterns("__pycache__", "*.pyc", "*.pyo", ".DS_Store", ".pytest_cache")


def find_repo_root(start: Path | None = None) -> Path:
    """Locate the NuklAIn repository root containing `identity.toml`."""
    cursor = (start or Path(__file__).resolve()).resolve()
    if cursor.is_file():
        cursor = cursor.parent
    for candidate in (cursor, *cursor.parents):
        if (candidate / "identity.toml").is_file():
            return candidate
    return Path(__file__).resolve().parents[1]


def _resolve_node_binary() -> str | None:
    which_node = shutil.which("node")
    if which_node:
        return which_node
    exe_name = "node.exe" if os.name == "nt" else "node"
    sibling = Path(sys.executable).resolve().parent / exe_name
    if sibling.is_file():
        return str(sibling)
    return None


def _latest_mtime(directory: Path) -> float | None:
    if not directory.is_dir():
        return None
    latest: float | None = None
    for item in directory.rglob("*"):
        if item.is_file():
            mt = item.stat().st_mtime
            if latest is None or mt > latest:
                latest = mt
    return latest


def ensure_fresh_ui_dist(repo_root: Path, *, skip_build: bool = False) -> Path:
    """Ensure `packages/ui/dist/index.html` exists and rebuild via Node when stale."""
    ui_root = repo_root / "packages" / "ui"
    dist_dir = ui_root / "dist"
    index_html = dist_dir / "index.html"
    build_script = ui_root / "scripts" / "build_dist.ts"

    if skip_build:
        if not index_html.is_file():
            raise FileNotFoundError(
                f"UI bundle missing at `{index_html}` and `--skip-ui-build` was specified."
            )
        return dist_dir

    needs_build = not index_html.is_file()
    if not needs_build:
        latest_src = _latest_mtime(ui_root / "src")
        if latest_src is not None and index_html.stat().st_mtime < latest_src:
            needs_build = True

    if not needs_build:
        return dist_dir

    if build_script.is_file():
        node_bin = _resolve_node_binary()
        if node_bin is not None:
            env = os.environ.copy()
            env["NUKLAIN_UI_DIST"] = str(dist_dir)
            proc = subprocess.run(
                [node_bin, "--no-warnings", "--experimental-strip-types", str(build_script)],
                cwd=str(repo_root),
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            if proc.returncode != 0:
                detail = (proc.stderr or proc.stdout or "").strip()
                raise RuntimeError(f"Failed building UI dist via `{build_script}`: {detail}")

    if not index_html.is_file():
        raise FileNotFoundError(
            f"UI bundle missing at `{index_html}` and Node build could not be executed."
        )
    return dist_dir


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(65536):
            h.update(chunk)
    return h.hexdigest()


def _wheel_record_hash(data: bytes) -> str:
    digest = hashlib.sha256(data).digest()
    encoded = base64.urlsafe_b64encode(digest).rstrip(b"=").decode("ascii")
    return f"sha256={encoded}"


def _sync_staged_init_version(staged_pkg_dir: Path, version: str) -> None:
    init_py = staged_pkg_dir / "__init__.py"
    if not init_py.is_file():
        return
    text = init_py.read_text(encoding="utf-8")
    updated = re.sub(
        r'^(__version__(?:\s*:\s*[^=]+)?\s*=\s*["\'])([^"\']+)(["\'])',
        rf"\g<1>{version}\g<3>",
        text,
        count=1,
        flags=re.MULTILINE,
    )
    if updated != text:
        init_py.write_text(updated, encoding="utf-8")


def _stage_package_tree(repo_root: Path, stage_root: Path, version: str, ui_dist_dir: Path) -> Path:
    """Stage `nuklain/` and `nuklain/_data/` in `stage_root` without mutating the source tree."""
    core_src = repo_root / "packages" / "core" / "src" / "nuklain"
    if not core_src.is_dir():
        raise FileNotFoundError(f"Core package source directory missing: `{core_src}`")

    staged_pkg = stage_root / "nuklain"
    shutil.copytree(
        core_src,
        staged_pkg,
        ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "*.pyo", ".DS_Store", "_data"),
    )
    _sync_staged_init_version(staged_pkg, version)

    # Verify all built-in tools keep their 5-file contracts inside the staged package
    tools_dir = staged_pkg / "tools"
    if tools_dir.is_dir():
        for tool_dir in sorted(tools_dir.iterdir()):
            if not tool_dir.is_dir() or tool_dir.name.startswith((".", "_")):
                continue
            for req in ("manifest.toml", "README.md", "README.html", "schema.py", "tool.py", "tests"):
                if not (tool_dir / req).exists():
                    raise RuntimeError(
                        f"Staged tool `{tool_dir.name}` is missing `{req}` required by `nkl plugin check`."
                    )

    data_root = staged_pkg / "_data"
    data_root.mkdir(parents=True, exist_ok=True)

    configs_src = repo_root / "configs"
    if not configs_src.is_dir():
        raise FileNotFoundError(f"Missing configs directory: `{configs_src}`")
    shutil.copytree(configs_src, data_root / "configs", ignore=_IGNORE_PATTERNS)

    shutil.copytree(ui_dist_dir, data_root / "ui_dist", ignore=_IGNORE_PATTERNS)

    example_plugin = repo_root / "plugins" / "example_gc_window"
    if not example_plugin.is_dir():
        raise FileNotFoundError(f"Missing bundled example plugin: `{example_plugin}`")
    shutil.copytree(
        example_plugin,
        data_root / "plugins" / "example_gc_window",
        ignore=_IGNORE_PATTERNS,
    )

    docs_src = repo_root / "docs"
    if docs_src.is_dir():
        shutil.copytree(docs_src, data_root / "docs", ignore=_IGNORE_PATTERNS)

    readme_src = repo_root / "README.md"
    if readme_src.is_file():
        shutil.copy2(readme_src, data_root / "README.md")

    identity_src = repo_root / "identity.toml"
    if not identity_src.is_file():
        raise FileNotFoundError(f"Missing identity.toml: `{identity_src}`")
    shutil.copy2(identity_src, data_root / "identity.toml")

    return staged_pkg


def _build_metadata_text(pyproject_data: dict[str, Any], readme_text: str) -> str:
    project = pyproject_data["project"]
    name = str(project["name"])
    version = str(project["version"])
    summary = str(project.get("description", "")).strip()
    requires_python = str(project.get("requires-python", ">=3.12")).strip()

    license_field = project.get("license", {})
    license_str = (
        str(license_field.get("text", "MIT"))
        if isinstance(license_field, dict)
        else str(license_field)
    )

    authors = project.get("authors", [])
    author_names = [
        str(item["name"])
        for item in authors
        if isinstance(item, dict) and item.get("name")
    ]

    lines: list[str] = [
        "Metadata-Version: 2.1",
        f"Name: {name}",
        f"Version: {version}",
    ]
    if summary:
        lines.append(f"Summary: {summary}")
    if author_names:
        lines.append(f"Author: {', '.join(author_names)}")
    if license_str:
        lines.append(f"License: {license_str}")
    lines.append(f"Requires-Python: {requires_python}")

    urls = project.get("urls", {})
    if isinstance(urls, dict):
        for label, url in urls.items():
            lines.append(f"Project-URL: {label}, {url}")

    lines.append("Description-Content-Type: text/markdown")

    for dep in project.get("dependencies", []):
        lines.append(f"Requires-Dist: {dep}")

    lines.append("")
    lines.append(readme_text.rstrip() + "\n")
    return "\n".join(lines)


def _build_entry_points_text(pyproject_data: dict[str, Any]) -> str:
    scripts = pyproject_data.get("project", {}).get("scripts", {})
    lines = ["[console_scripts]"]
    if isinstance(scripts, dict):
        for cmd_name in sorted(scripts):
            lines.append(f"{cmd_name} = {scripts[cmd_name]}")
    return "\n".join(lines) + "\n"


def _write_zip_bytes(zf: zipfile.ZipFile, arcname: str, data: bytes, *, mode: int = 0o644) -> None:
    info = zipfile.ZipInfo(arcname, date_time=_FIXED_ZIP_DT)
    info.compress_type = zipfile.ZIP_DEFLATED
    info.external_attr = (mode & 0xFFFF) << 16
    zf.writestr(info, data)


def _build_wheel_stdlib(
    *,
    repo_root: Path,
    staged_pkg: Path,
    pyproject_data: dict[str, Any],
    output_dir: Path,
) -> Path:
    project = pyproject_data["project"]
    dist_name = str(project["name"]).replace("-", "_")
    version = str(project["version"])
    wheel_filename = f"{dist_name}-{version}-py3-none-any.whl"
    wheel_path = output_dir / wheel_filename
    dist_info_dir = f"{dist_name}-{version}.dist-info"

    core_readme = repo_root / "packages" / "core" / "README.md"
    readme_text = (
        core_readme.read_text(encoding="utf-8")
        if core_readme.is_file()
        else (repo_root / "README.md").read_text(encoding="utf-8")
    )

    metadata_bytes = _build_metadata_text(pyproject_data, readme_text).encode("utf-8")
    wheel_meta_bytes = (
        b"Wheel-Version: 1.0\n"
        b"Generator: nuklain-build_package (stdlib)\n"
        b"Root-Is-Purelib: true\n"
        b"Tag: py3-none-any\n"
    )
    entry_points_bytes = _build_entry_points_text(pyproject_data).encode("utf-8")

    records: list[tuple[str, str, str]] = []

    with zipfile.ZipFile(wheel_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        pkg_files = sorted(
            (p for p in staged_pkg.rglob("*") if p.is_file()),
            key=lambda p: p.relative_to(staged_pkg.parent).as_posix(),
        )
        for file_path in pkg_files:
            arcname = file_path.relative_to(staged_pkg.parent).as_posix()
            raw = file_path.read_bytes()
            is_exec = os.access(file_path, os.X_OK) and file_path.suffix == ".sh"
            _write_zip_bytes(zf, arcname, raw, mode=0o755 if is_exec else 0o644)
            records.append((arcname, _wheel_record_hash(raw), str(len(raw))))

        dist_entries: list[tuple[str, bytes]] = [
            (f"{dist_info_dir}/METADATA", metadata_bytes),
            (f"{dist_info_dir}/WHEEL", wheel_meta_bytes),
            (f"{dist_info_dir}/entry_points.txt", entry_points_bytes),
        ]
        license_path = repo_root / "LICENSE"
        if license_path.is_file():
            dist_entries.append((f"{dist_info_dir}/licenses/LICENSE", license_path.read_bytes()))

        for arcname, raw in sorted(dist_entries, key=lambda item: item[0]):
            _write_zip_bytes(zf, arcname, raw)
            records.append((arcname, _wheel_record_hash(raw), str(len(raw))))

        record_arcname = f"{dist_info_dir}/RECORD"
        records.append((record_arcname, "", ""))
        buf = io.StringIO()
        writer = csv.writer(buf, lineterminator="\n")
        writer.writerows(records)
        _write_zip_bytes(zf, record_arcname, buf.getvalue().encode("utf-8"))

    return wheel_path


def _add_tar_bytes(tar: tarfile.TarFile, arcname: str, data: bytes, *, mode: int = 0o644) -> None:
    info = tarfile.TarInfo(name=arcname)
    info.size = len(data)
    info.mtime = _FIXED_TAR_MTIME
    info.mode = mode
    tar.addfile(info, io.BytesIO(data))


def _build_sdist_stdlib(
    *,
    repo_root: Path,
    staged_pkg: Path,
    pyproject_data: dict[str, Any],
    output_dir: Path,
) -> Path:
    project = pyproject_data["project"]
    dist_name = str(project["name"]).replace("-", "_")
    version = str(project["version"])
    prefix = f"{dist_name}-{version}"
    sdist_path = output_dir / f"{prefix}.tar.gz"

    core_dir = repo_root / "packages" / "core"
    pyproject_bytes = (core_dir / "pyproject.toml").read_bytes()
    core_readme = core_dir / "README.md"
    readme_text = (
        core_readme.read_text(encoding="utf-8")
        if core_readme.is_file()
        else (repo_root / "README.md").read_text(encoding="utf-8")
    )
    readme_bytes = readme_text.encode("utf-8")
    pkg_info_bytes = _build_metadata_text(pyproject_data, readme_text).encode("utf-8")

    with tarfile.open(sdist_path, "w:gz") as tar:
        _add_tar_bytes(tar, f"{prefix}/pyproject.toml", pyproject_bytes)
        _add_tar_bytes(tar, f"{prefix}/README.md", readme_bytes)
        _add_tar_bytes(tar, f"{prefix}/PKG-INFO", pkg_info_bytes)

        license_path = repo_root / "LICENSE"
        if license_path.is_file():
            _add_tar_bytes(tar, f"{prefix}/LICENSE", license_path.read_bytes())

        pkg_files = sorted(
            (p for p in staged_pkg.rglob("*") if p.is_file()),
            key=lambda p: p.relative_to(staged_pkg.parent).as_posix(),
        )
        for file_path in pkg_files:
            rel = file_path.relative_to(staged_pkg.parent).as_posix()
            is_exec = os.access(file_path, os.X_OK) and file_path.suffix == ".sh"
            _add_tar_bytes(
                tar,
                f"{prefix}/src/{rel}",
                file_path.read_bytes(),
                mode=0o755 if is_exec else 0o644,
            )

    return sdist_path


def _write_sha256_manifest(output_dir: Path, artifacts: list[Path]) -> Path:
    manifest_path = output_dir / "SHA256SUMS-python.txt"
    lines = [f"{_sha256_file(path)}  {path.name}" for path in artifacts if path.is_file()]
    manifest_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return manifest_path


def build_packages(
    repo_root: Path,
    *,
    output_dir: Path | None = None,
    pep517: bool = False,
    skip_ui_build: bool = False,
) -> dict[str, Any]:
    """Build NuklAIn `.whl` and `.tar.gz` artifacts into `output_dir`."""
    resolved_root = repo_root.resolve()
    core_dir = resolved_root / "packages" / "core"
    pyproject_path = core_dir / "pyproject.toml"
    if not pyproject_path.is_file():
        raise FileNotFoundError(f"Missing core manifest: `{pyproject_path}`")

    pyproject_data = tomllib.loads(pyproject_path.read_text(encoding="utf-8"))
    version = str(pyproject_data["project"]["version"])
    out_dir = (output_dir or (resolved_root / "dist" / "python")).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    ui_dist_dir = ensure_fresh_ui_dist(resolved_root, skip_build=skip_ui_build)

    if pep517:
        has_build = importlib.util.find_spec("build") is not None
        has_hatch = importlib.util.find_spec("hatchling") is not None
        if not (has_build and has_hatch):
            raise RuntimeError(
                "`--pep517` requires both `build` and `hatchling` installed in the active Python."
            )
        proc = subprocess.run(
            [sys.executable, "-m", "build", "--no-isolation", "--outdir", str(out_dir), str(core_dir)],
            cwd=str(resolved_root),
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            detail = (proc.stderr or proc.stdout or "").strip()
            raise RuntimeError(f"PEP 517 build failed: {detail}")
        wheel_path = out_dir / f"nuklain-{version}-py3-none-any.whl"
        sdist_path = out_dir / f"nuklain-{version}.tar.gz"
        backend = "pep517"
    else:
        with tempfile.TemporaryDirectory(prefix="nuklain_pkg_stage_") as tmp_str:
            stage_root = Path(tmp_str)
            staged_pkg = _stage_package_tree(resolved_root, stage_root, version, ui_dist_dir)
            wheel_path = _build_wheel_stdlib(
                repo_root=resolved_root,
                staged_pkg=staged_pkg,
                pyproject_data=pyproject_data,
                output_dir=out_dir,
            )
            sdist_path = _build_sdist_stdlib(
                repo_root=resolved_root,
                staged_pkg=staged_pkg,
                pyproject_data=pyproject_data,
                output_dir=out_dir,
            )
        backend = "stdlib"

    checksums_path = _write_sha256_manifest(out_dir, [wheel_path, sdist_path])
    return {
        "status": "ok",
        "backend": backend,
        "version": version,
        "output_dir": str(out_dir),
        "wheel": str(wheel_path),
        "sdist": str(sdist_path),
        "checksums": str(checksums_path),
        "wheel_sha256": _sha256_file(wheel_path),
        "sdist_sha256": _sha256_file(sdist_path),
        "attribution": ATTRIBUTION,
    }


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint for `build_package.py`."""
    parser = argparse.ArgumentParser(
        description="Build NuklAIn wheel and source distribution packages.",
        epilog=ATTRIBUTION,
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Destination directory for `.whl` and `.tar.gz` (default: `dist/python`).",
    )
    parser.add_argument(
        "--pep517",
        action="store_true",
        help="Delegate to `python -m build --no-isolation` using Hatchling when installed.",
    )
    parser.add_argument(
        "--skip-ui-build",
        action="store_true",
        help="Reuse existing `packages/ui/dist/index.html` without invoking Node.",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Emit JSON build report.",
    )
    args = parser.parse_args(argv)

    repo_root = find_repo_root()
    report = build_packages(
        repo_root,
        output_dir=args.output_dir,
        pep517=args.pep517,
        skip_ui_build=args.skip_ui_build,
    )
    if args.json:
        print(json.dumps(report, indent=2, sort_keys=True))
    else:
        print(
            f"Built NuklAIn {report['version']} ({report['backend']}):\n"
            f"  wheel: {report['wheel']}\n"
            f"  sdist: {report['sdist']}\n"
            f"  sums:  {report['checksums']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
