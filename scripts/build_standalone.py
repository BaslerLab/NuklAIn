#!/usr/bin/env python3
"""Build a relocatable standalone NuklAIn bundle (`dir`, `.tar.gz`, optional `.zip` / `.pyz`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import platform
import shutil
import stat
import subprocess
import tarfile
import tempfile
import tomllib
import zipapp
import zipfile
from pathlib import Path
from typing import Any

ATTRIBUTION = (
    "Developed with Google Antigravity by Marek Basler — "
    "Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"
)


def find_repo_root(start: Path | None = None) -> Path:
    """Locate the NuklAIn repository root containing `identity.toml`."""
    cursor = (start or Path(__file__).resolve()).resolve()
    if cursor.is_file():
        cursor = cursor.parent
    for candidate in (cursor, *cursor.parents):
        if (candidate / "identity.toml").is_file():
            return candidate
    return Path(__file__).resolve().parents[1]


def _load_script_module(script_path: Path, module_name: str) -> Any:
    spec = importlib.util.spec_from_file_location(module_name, script_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to load `{script_path}`")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _load_install_helpers(repo_root: Path) -> tuple[Any, Any]:
    scripts_dir = repo_root / "scripts"
    build_package = _load_script_module(scripts_dir / "build_package.py", "nkl_build_package")
    install_nuklain = _load_script_module(scripts_dir / "install_nuklain.py", "nkl_install_nuklain")
    return build_package, install_nuklain


def default_platform_tag() -> str:
    """Return canonical `<os>-<arch>` platform slug for standalone artifacts."""
    sys_name = platform.system().lower() or "unknown"
    machine = platform.machine().lower() or "unknown"
    arch_aliases = {"amd64": "x86_64", "arm64": "aarch64"}
    return f"{sys_name}-{arch_aliases.get(machine, machine)}"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(65536):
            h.update(chunk)
    return h.hexdigest()


def _query_base_prefix(python_exe: Path) -> Path:
    proc = subprocess.run(
        [str(python_exe), "-c", "import sys; print(sys.base_prefix)"],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0 or not proc.stdout.strip():
        raise RuntimeError(
            f"Unable to query `sys.base_prefix` from `{python_exe}`: {(proc.stderr or proc.stdout).strip()}"
        )
    return Path(proc.stdout.strip()).resolve()


def resolve_python_runtime_root(
    explicit_runtime: Path | None,
    install_mod: Any,
) -> Path:
    """Resolve a relocatable Python 3.12 runtime directory dynamically."""
    if explicit_runtime is not None:
        cand = explicit_runtime.expanduser().resolve()
        if cand.is_dir():
            return cand
        if cand.is_file():
            return _query_base_prefix(cand)
        raise FileNotFoundError(f"Explicit Python runtime path not found: `{cand}`")

    uv_bin = install_mod.find_uv_binary()
    py312 = install_mod.find_python_312(None, uv_bin)
    return _query_base_prefix(py312)


def _find_bundled_python_exe(runtime_dir: Path) -> Path:
    candidates = (
        [runtime_dir / "python.exe", runtime_dir / "Scripts" / "python.exe"]
        if os.name == "nt"
        else [
            runtime_dir / "bin" / "python3.12",
            runtime_dir / "bin" / "python3",
            runtime_dir / "bin" / "python",
        ]
    )
    for cand in candidates:
        if cand.exists():
            return cand
    raise FileNotFoundError(f"No Python executable found inside bundled runtime `{runtime_dir}`.")


def _copy_python_runtime(src_runtime: Path, dst_runtime: Path) -> Path:
    """Copy CPython runtime into `dst_runtime` preserving internal symlinks and skipping test/cache bloat."""
    if dst_runtime.exists():
        shutil.rmtree(dst_runtime)

    def _ignore(directory: str, entries: list[str]) -> set[str]:
        dir_path = Path(directory)
        ignored: set[str] = set()
        for name in entries:
            if name in {"__pycache__", ".DS_Store"} or name.endswith((".pyc", ".pyo")):
                ignored.add(name)
            elif name in {"site-packages", "dist-packages"} and dir_path.name.startswith("python3"):
                ignored.add(name)
            elif name in {"test", "tests", "idlelib", "turtledemo"} and dir_path.name.startswith("python3"):
                ignored.add(name)
        return ignored

    shutil.copytree(src_runtime, dst_runtime, symlinks=True, ignore=_ignore)
    return _find_bundled_python_exe(dst_runtime)


def _query_runtime_site_packages(runtime_py: Path, runtime_dir: Path) -> Path:
    env = os.environ.copy()
    env["PYTHONHOME"] = str(runtime_dir)
    env["PYTHONNOUSERSITE"] = "1"
    env.pop("PYTHONPATH", None)
    if os.name != "nt":
        lib_dir = runtime_dir / "lib"
        if lib_dir.is_dir():
            env["LD_LIBRARY_PATH"] = f"{lib_dir}:{env['LD_LIBRARY_PATH']}" if env.get("LD_LIBRARY_PATH") else str(lib_dir)

    proc = subprocess.run(
        [str(runtime_py), "-c", "import sysconfig; print(sysconfig.get_path('purelib'))"],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0 or not proc.stdout.strip():
        raise RuntimeError(
            f"Failed resolving site-packages in bundled runtime `{runtime_py}`: "
            f"{(proc.stderr or proc.stdout).strip()}"
        )
    return Path(proc.stdout.strip()).resolve()


def _write_standalone_launchers(bundle_dir: Path, runtime_py: Path) -> list[Path]:
    bin_dir = bundle_dir / "bin"
    bin_dir.mkdir(parents=True, exist_ok=True)
    rel_py_posix = runtime_py.relative_to(bundle_dir).as_posix()

    commands: dict[str, tuple[str, str]] = {
        "nkl": ("nuklain.cli.app", "main"),
        "nuklain": ("nuklain.cli.app", "main"),
        "nuklain-daemon": ("nuklain.daemon.server", "main"),
    }
    created: list[Path] = []

    for name, (mod, fn) in commands.items():
        sh_path = bin_dir / name
        sh_path.write_text(
            "#!/usr/bin/env sh\n"
            f"# {ATTRIBUTION}\n"
            "set -eu\n"
            'SCRIPT_DIR="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"\n'
            'BUNDLE_DIR="$(dirname -- "$SCRIPT_DIR")"\n'
            f'RUNTIME_PY="$BUNDLE_DIR/{rel_py_posix}"\n'
            'export PYTHONHOME="$BUNDLE_DIR/runtime"\n'
            "export PYTHONNOUSERSITE=1\n"
            "unset PYTHONPATH || true\n"
            'if [ -d "$BUNDLE_DIR/runtime/lib" ]; then\n'
            '  export LD_LIBRARY_PATH="$BUNDLE_DIR/runtime/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"\n'
            "fi\n"
            f'exec "$RUNTIME_PY" -c "import sys; sys.argv[0] = sys.argv[1]; del sys.argv[1]; from {mod} import {fn}; raise SystemExit({fn}())" "$0" "$@"\n',
            encoding="utf-8",
        )
        sh_path.chmod(0o755)
        created.append(sh_path)

        cmd_path = bin_dir / f"{name}.cmd"
        rel_py_win = rel_py_posix.replace("/", "\\")
        cmd_path.write_text(
            "@echo off\r\n"
            f"rem {ATTRIBUTION}\r\n"
            "setlocal\r\n"
            'set "SCRIPT_DIR=%~dp0"\r\n'
            'for %%I in ("%SCRIPT_DIR%..") do set "BUNDLE_DIR=%%~fI"\r\n'
            'set "PYTHONHOME=%BUNDLE_DIR%\\runtime"\r\n'
            'set "PYTHONNOUSERSITE=1"\r\n'
            'set "PYTHONPATH="\r\n'
            f'"%BUNDLE_DIR%\\{rel_py_win}" -c "import sys; sys.argv[0] = r\'\'%~f0\'\'; from {mod} import {fn}; raise SystemExit({fn}())" %*\r\n',
            encoding="utf-8",
        )
        created.append(cmd_path)

    top_nkl = bundle_dir / "nkl"
    top_nkl.write_text(
        "#!/usr/bin/env sh\n"
        f"# {ATTRIBUTION}\n"
        "set -eu\n"
        'BUNDLE_DIR="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"\n'
        'exec "$BUNDLE_DIR/bin/nkl" "$@"\n',
        encoding="utf-8",
    )
    top_nkl.chmod(0o755)
    created.append(top_nkl)

    top_nkl_cmd = bundle_dir / "nkl.cmd"
    top_nkl_cmd.write_text(
        "@echo off\r\n"
        f"rem {ATTRIBUTION}\r\n"
        'call "%~dp0bin\\nkl.cmd" %*\r\n',
        encoding="utf-8",
    )
    created.append(top_nkl_cmd)
    return created


def _write_tar_gz(bundle_dir: Path, archive_path: Path) -> Path:
    with tarfile.open(archive_path, "w:gz") as tar:
        tar.add(bundle_dir, arcname=bundle_dir.name)
    return archive_path


def _write_zip_archive(bundle_dir: Path, archive_path: Path) -> Path:
    with zipfile.ZipFile(archive_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for path in sorted(bundle_dir.rglob("*"), key=lambda p: p.relative_to(bundle_dir.parent).as_posix()):
            arcname = path.relative_to(bundle_dir.parent).as_posix()
            if path.is_symlink():
                info = zipfile.ZipInfo(arcname)
                info.create_system = 3
                info.external_attr = (stat.S_IFLNK | 0o777) << 16
                zf.writestr(info, os.readlink(path))
            elif path.is_file():
                st = path.stat()
                info = zipfile.ZipInfo.from_file(path, arcname)
                info.compress_type = zipfile.ZIP_DEFLATED
                info.external_attr = (stat.S_IFREG | stat.S_IMODE(st.st_mode)) << 16
                zf.writestr(info, path.read_bytes())
    return archive_path


def _build_zipapp(wheel_path: Path, output_dir: Path, version: str) -> Path:
    pyz_path = output_dir / f"nuklain-{version}.pyz"
    with tempfile.TemporaryDirectory(prefix="nuklain_zipapp_") as tmp_str:
        app_src = Path(tmp_str) / "app"
        app_src.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(wheel_path, "r") as zf:
            for member in zf.infolist():
                if member.is_dir() or member.filename.startswith(f"nuklain-{version}.dist-info/"):
                    continue
                target = app_src / member.filename
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(zf.read(member))
        zipapp.create_archive(
            app_src,
            target=pyz_path,
            interpreter="/usr/bin/env python3",
            main="nuklain.cli.app:main",
            compressed=True,
        )
    return pyz_path


def build_standalone_bundle(
    repo_root: Path,
    *,
    output_dir: Path | None = None,
    platform_tag: str | None = None,
    python_runtime: Path | None = None,
    wheel_path: Path | None = None,
    wheelhouse: Path | None = None,
    offline_env: Path | None = None,
    create_zip: bool = False,
    create_zipapp: bool = False,
    skip_ui_build: bool = False,
) -> dict[str, Any]:
    """Assemble a relocatable standalone NuklAIn distribution directory and archive(s)."""
    resolved_root = repo_root.resolve()
    build_pkg, install_mod = _load_install_helpers(resolved_root)

    pyproject_data = tomllib.loads((resolved_root / "packages" / "core" / "pyproject.toml").read_text(encoding="utf-8"))
    version = str(pyproject_data["project"]["version"])
    plat = platform_tag or default_platform_tag()

    out_dir = (output_dir or (resolved_root / "dist" / "standalone")).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    bundle_name = f"nuklain-{version}-{plat}"
    bundle_dir = out_dir / bundle_name
    if bundle_dir.exists():
        shutil.rmtree(bundle_dir)
    bundle_dir.mkdir(parents=True, exist_ok=True)

    src_runtime = resolve_python_runtime_root(python_runtime, install_mod)
    dst_runtime = bundle_dir / "runtime"
    runtime_py = _copy_python_runtime(src_runtime, dst_runtime)
    bundle_site = _query_runtime_site_packages(runtime_py, dst_runtime)
    bundle_site.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="nuklain_standalone_pkg_") as tmp_str:
        tmp_dir = Path(tmp_str)
        if wheel_path is not None:
            resolved_wheel = wheel_path.expanduser().resolve()
            if not resolved_wheel.is_file():
                raise FileNotFoundError(f"Wheel file not found: `{resolved_wheel}`")
        else:
            pkg_report = build_pkg.build_packages(
                resolved_root,
                output_dir=tmp_dir,
                pep517=False,
                skip_ui_build=skip_ui_build,
            )
            resolved_wheel = Path(str(pkg_report["wheel"])).resolve()

        if wheelhouse is not None:
            wh_dir = wheelhouse.expanduser().resolve()
            if not wh_dir.is_dir():
                raise FileNotFoundError(f"Wheelhouse directory not found: `{wh_dir}`")
            for whl in sorted(wh_dir.glob("*.whl")):
                if not whl.name.lower().startswith("nuklain-"):
                    install_mod.install_wheel_stdlib(whl, bundle_site, bundle_dir / "bin", runtime_py)
        else:
            if offline_env is not None:
                src_site = offline_env.expanduser().resolve()
                if not src_site.is_dir():
                    raise FileNotFoundError(f"`--offline-env` site-packages not found: `{src_site}`")
                src_dirs = [src_site]
            else:
                src_dirs = install_mod.discover_invoking_site_packages()

            if not src_dirs:
                raise RuntimeError(
                    "Standalone build requires third-party runtime dependencies via `--wheelhouse`, "
                    "`--offline-env`, or invoking Python site-packages."
                )
            install_mod.copy_offline_site_packages(
                src_dirs,
                bundle_site,
                resolved_root,
                skip_dev_only=True,
            )

        install_mod.install_wheel_stdlib(resolved_wheel, bundle_site, bundle_dir / "bin", runtime_py)
        zipapp_path = _build_zipapp(resolved_wheel, out_dir, version) if create_zipapp else None

    launchers = _write_standalone_launchers(bundle_dir, runtime_py)
    (bundle_dir / "VERSION").write_text(f"{version}\n", encoding="utf-8")
    (bundle_dir / "ATTRIBUTION.txt").write_text(f"{ATTRIBUTION}\n", encoding="utf-8")

    tar_path = _write_tar_gz(bundle_dir, out_dir / f"{bundle_name}.tar.gz")
    zip_path = _write_zip_archive(bundle_dir, out_dir / f"{bundle_name}.zip") if create_zip else None

    checksum_targets = [tar_path]
    if zip_path is not None:
        checksum_targets.append(zip_path)
    if zipapp_path is not None:
        checksum_targets.append(zipapp_path)

    sums_path = out_dir / "SHA256SUMS-standalone.txt"
    sums_lines = [f"{_sha256_file(p)}  {p.name}" for p in checksum_targets]
    sums_path.write_text("\n".join(sums_lines) + "\n", encoding="utf-8")

    return {
        "status": "ok",
        "version": version,
        "platform": plat,
        "bundle_dir": str(bundle_dir),
        "runtime_source": str(src_runtime),
        "archive_tar_gz": str(tar_path),
        "archive_zip": str(zip_path) if zip_path else None,
        "zipapp": str(zipapp_path) if zipapp_path else None,
        "checksums": str(sums_path),
        "launchers": [str(p) for p in launchers],
        "attribution": ATTRIBUTION,
    }


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint for `build_standalone.py`."""
    parser = argparse.ArgumentParser(
        description="Build a relocatable standalone NuklAIn runtime bundle.",
        epilog=ATTRIBUTION,
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Destination directory (default: `dist/standalone`).",
    )
    parser.add_argument(
        "--platform",
        default=None,
        help="Override platform tag (default: `<os>-<arch>`).",
    )
    parser.add_argument(
        "--python-runtime",
        type=Path,
        default=None,
        help="Explicit Python 3.12 runtime root directory or executable.",
    )
    parser.add_argument(
        "--wheel",
        type=Path,
        default=None,
        help="Optional prebuilt `nuklain-*.whl` path.",
    )
    parser.add_argument(
        "--wheelhouse",
        type=Path,
        default=None,
        help="Offline wheel directory containing NuklAIn dependency wheels.",
    )
    parser.add_argument(
        "--offline-env",
        type=Path,
        default=None,
        help="Optional `site-packages` directory for runtime dependencies.",
    )
    parser.add_argument(
        "--zip",
        action="store_true",
        help="Also generate a `.zip` archive of the standalone bundle.",
    )
    parser.add_argument(
        "--zipapp",
        action="store_true",
        help="Also generate a pure-Python `.pyz` zipapp archive.",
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
    report = build_standalone_bundle(
        repo_root,
        output_dir=args.output_dir,
        platform_tag=args.platform,
        python_runtime=args.python_runtime,
        wheel_path=args.wheel,
        wheelhouse=args.wheelhouse,
        offline_env=args.offline_env,
        create_zip=args.zip,
        create_zipapp=args.zipapp,
        skip_ui_build=args.skip_ui_build,
    )
    if args.json:
        print(json.dumps(report, indent=2, sort_keys=True))
    else:
        print(
            f"Built standalone NuklAIn {report['version']} ({report['platform']}):\n"
            f"  dir:     {report['bundle_dir']}\n"
            f"  tar.gz:  {report['archive_tar_gz']}\n"
            f"  sums:    {report['checksums']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
