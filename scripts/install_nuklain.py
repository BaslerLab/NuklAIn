#!/usr/bin/env python3
"""Isolated-folder installer for NuklAIn (`uv`, `venv`, and offline wheelhouse/site-packages modes).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import argparse
import configparser
import importlib.util
import json
import os
import shutil
import stat
import subprocess
import sys
import sysconfig
import tempfile
import zipfile
from pathlib import Path
from typing import Any, Literal

ATTRIBUTION = (
    "Developed with Google Antigravity by Marek Basler — "
    "Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"
)

InstallMode = Literal["auto", "uv", "venv", "offline"]

_DEV_ONLY_PREFIXES = (
    "mypy",
    "mypyc",
    "ruff",
    "pytest",
    "_pytest",
    "hypothesis",
    "pluggy",
    "iniconfig",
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


def default_install_prefix() -> Path:
    """Resolve the default isolated installation directory."""
    env_override = os.environ.get("NUKLAIN_INSTALL_DIR", "").strip()
    if env_override:
        return Path(env_override).expanduser().resolve()
    if os.name == "nt":
        local_app_data = os.environ.get("LOCALAPPDATA", "").strip()
        base = Path(local_app_data) if local_app_data else (Path.home() / "AppData" / "Local")
        return (base / "NuklAIn").resolve()
    return (Path.home() / ".local" / "share" / "nuklain").resolve()


def find_uv_binary() -> str | None:
    """Locate the `uv` executable dynamically from `PATH` or user local bin."""
    which_uv = shutil.which("uv")
    if which_uv:
        return which_uv
    exe_name = "uv.exe" if os.name == "nt" else "uv"
    for cand in (
        Path.home() / ".local" / "bin" / exe_name,
        Path.home() / ".cargo" / "bin" / exe_name,
    ):
        if cand.is_file():
            return str(cand)
    return None


def _python_version_tuple(python_exe: Path) -> tuple[int, int] | None:
    try:
        proc = subprocess.run(
            [str(python_exe), "-c", "import sys; print(f'{sys.version_info[0]}.{sys.version_info[1]}')"],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            return None
        major_s, minor_s = proc.stdout.strip().split(".", 1)
        return (int(major_s), int(minor_s))
    except Exception:
        return None


def find_python_312(explicit_python: Path | None = None, uv_bin: str | None = None) -> Path:
    """Dynamically locate a Python >= 3.12 interpreter (preferring CPython 3.12)."""
    if explicit_python is not None:
        resolved = explicit_python.expanduser().resolve()
        if not resolved.is_file():
            raise FileNotFoundError(f"Explicit Python interpreter not found: `{resolved}`")
        ver = _python_version_tuple(resolved)
        if ver is None or ver < (3, 12):
            raise RuntimeError(f"Python >= 3.12 required, found {ver} at `{resolved}`")
        return resolved

    if uv_bin:
        proc = subprocess.run(
            [uv_bin, "python", "find", "3.12"],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode == 0:
            cand = Path(proc.stdout.strip()).expanduser()
            if cand.is_file():
                ver = _python_version_tuple(cand)
                if ver is not None and ver >= (3, 12):
                    return cand

    candidates: list[Path] = [Path(sys.executable)]
    for name in ("python3.12", "python3", "python"):
        found = shutil.which(name)
        if found:
            candidates.append(Path(found))

    seen: set[Path] = set()
    for cand in candidates:
        resolved_cand = cand.resolve()
        if resolved_cand in seen or not cand.exists():
            continue
        seen.add(resolved_cand)
        ver = _python_version_tuple(cand)
        if ver is not None and ver >= (3, 12):
            return cand

    raise RuntimeError("Could not locate Python >= 3.12. Pass `--python <path>` or install Python 3.12.")


def discover_invoking_site_packages() -> list[Path]:
    """Return existing `purelib`/`platlib` site-packages paths from the invoking Python."""
    dirs: list[Path] = []
    for key in ("purelib", "platlib"):
        raw = sysconfig.get_path(key)
        if raw:
            p = Path(raw).resolve()
            if p.is_dir() and p not in dirs:
                dirs.append(p)
    return dirs


def _is_repo_pointing_path(raw_line: str, repo_root: Path) -> bool:
    stripped = raw_line.strip()
    if not stripped or stripped.startswith("#") or stripped.startswith("import "):
        return False
    cand = Path(stripped).expanduser()
    if not cand.is_absolute():
        return False
    resolved_cand = cand.resolve()
    resolved_root = repo_root.resolve()
    if resolved_cand == resolved_root or resolved_root in resolved_cand.parents:
        return True
    if (resolved_cand / "nuklain" / "__init__.py").is_file():
        return True
    return False


def _should_skip_site_entry(entry: Path, repo_root: Path, *, skip_dev_only: bool = False) -> bool:
    name = entry.name
    low = name.lower()
    if name in {"__pycache__", ".DS_Store"} or low.endswith((".pyc", ".pyo")):
        return True
    if low == "nuklain" or low.startswith("nuklain-") or low.startswith("nuklain_"):
        return True
    if low.startswith("_editable_impl_") and "nuklain" in low:
        return True
    if skip_dev_only and (
        any(low == p or low.startswith((f"{p}-", f"{p}_", f"{p}.")) for p in _DEV_ONLY_PREFIXES)
        or "__mypyc" in low
    ):
        return True
    if entry.suffix == ".egg-link":
        content = entry.read_text(encoding="utf-8", errors="replace")
        if any(_is_repo_pointing_path(line, repo_root) for line in content.splitlines()):
            return True
    if entry.suffix == ".pth":
        if "nuklain" in low:
            return True
        content = entry.read_text(encoding="utf-8", errors="replace")
        if any(_is_repo_pointing_path(line, repo_root) for line in content.splitlines()):
            return True
    return False


def copy_offline_site_packages(
    source_dirs: list[Path],
    dst_site_packages: Path,
    repo_root: Path,
    *,
    skip_dev_only: bool = False,
) -> int:
    """Copy third-party packages into `dst_site_packages`, excluding editable/repo `.pth` links."""
    dst_site_packages.mkdir(parents=True, exist_ok=True)
    copied = 0
    ignore_fn = shutil.ignore_patterns("__pycache__", "*.pyc", "*.pyo", ".DS_Store")

    for src_dir in source_dirs:
        if not src_dir.is_dir():
            continue
        for item in sorted(src_dir.iterdir()):
            if _should_skip_site_entry(item, repo_root, skip_dev_only=skip_dev_only):
                continue
            target = dst_site_packages / item.name
            if item.is_dir():
                shutil.copytree(item, target, dirs_exist_ok=True, ignore=ignore_fn)
                copied += 1
            elif item.is_file():
                if item.suffix == ".pth":
                    lines = item.read_text(encoding="utf-8", errors="replace").splitlines()
                    kept = [ln for ln in lines if not _is_repo_pointing_path(ln, repo_root)]
                    if not kept:
                        continue
                    target.write_text("\n".join(kept) + "\n", encoding="utf-8")
                else:
                    shutil.copy2(item, target)
                copied += 1
    return copied


def install_wheel_stdlib(
    wheel_path: Path,
    site_packages: Path,
    bin_dir: Path,
    python_exe: Path,
) -> list[str]:
    """Install a PEP 427 `.whl` into `site_packages` using pure Python stdlib."""
    site_packages.mkdir(parents=True, exist_ok=True)
    bin_dir.mkdir(parents=True, exist_ok=True)

    entry_points_text: str | None = None
    dist_info_dir_name: str | None = None

    with zipfile.ZipFile(wheel_path, "r") as zf:
        for member in zf.infolist():
            if member.is_dir():
                continue
            arcname = member.filename
            parts = Path(arcname).parts
            if not parts:
                continue

            if parts[0].endswith(".dist-info") and dist_info_dir_name is None:
                dist_info_dir_name = parts[0]

            if parts[0].endswith(".data") and len(parts) >= 3:
                data_sub = parts[1]
                rel_data = Path(*parts[2:])
                if data_sub in {"purelib", "platlib"}:
                    dest = site_packages / rel_data
                elif data_sub == "scripts":
                    dest = bin_dir / rel_data
                else:
                    dest = site_packages / arcname
            else:
                dest = site_packages / arcname

            dest.parent.mkdir(parents=True, exist_ok=True)
            data = zf.read(member)
            dest.write_bytes(data)

            unix_mode = (member.external_attr >> 16) & 0o777
            if unix_mode & 0o111 or (parts[0].endswith(".data") and len(parts) >= 2 and parts[1] == "scripts"):
                dest.chmod(dest.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

            if arcname.endswith(".dist-info/entry_points.txt"):
                entry_points_text = data.decode("utf-8")

    if dist_info_dir_name is not None:
        installer_file = site_packages / dist_info_dir_name / "INSTALLER"
        installer_file.write_text("nuklain-installer\n", encoding="utf-8")

    created_scripts: list[str] = []
    if entry_points_text:
        parser = configparser.ConfigParser()
        parser.read_string(entry_points_text)
        if parser.has_section("console_scripts"):
            for script_name, target in parser.items("console_scripts"):
                module_name, func_name = target.split(":", 1)
                module_name = module_name.strip()
                func_name = func_name.strip()
                if os.name == "nt":
                    py_script = bin_dir / f"{script_name}-script.py"
                    py_script.write_text(
                        f"#!{python_exe}\n"
                        f"import sys\n"
                        f"from {module_name} import {func_name}\n"
                        f"if __name__ == '__main__':\n"
                        f"    raise SystemExit({func_name}())\n",
                        encoding="utf-8",
                    )
                    cmd_script = bin_dir / f"{script_name}.cmd"
                    cmd_script.write_text(
                        f'@echo off\r\n"{python_exe}" "{py_script}" %*\r\n',
                        encoding="utf-8",
                    )
                    created_scripts.append(cmd_script.name)
                else:
                    sh_script = bin_dir / script_name
                    sh_script.write_text(
                        f"#!{python_exe}\n"
                        f"# -*- coding: utf-8 -*-\n"
                        f"import sys\n"
                        f"from {module_name} import {func_name}\n"
                        f"if __name__ == '__main__':\n"
                        f"    raise SystemExit({func_name}())\n",
                        encoding="utf-8",
                    )
                    sh_script.chmod(0o755)
                    created_scripts.append(script_name)

    return created_scripts


def _venv_paths(venv_dir: Path) -> tuple[Path, Path]:
    if os.name == "nt":
        return venv_dir / "Scripts" / "python.exe", venv_dir / "Scripts"
    return venv_dir / "bin" / "python", venv_dir / "bin"


def _query_venv_site_packages(venv_python: Path) -> Path:
    proc = subprocess.run(
        [str(venv_python), "-c", "import sysconfig; print(sysconfig.get_path('purelib'))"],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0 or not proc.stdout.strip():
        raise RuntimeError(
            f"Failed resolving site-packages for `{venv_python}`: {(proc.stderr or proc.stdout).strip()}"
        )
    return Path(proc.stdout.strip()).resolve()


def _create_isolated_venv(
    venv_dir: Path,
    py312: Path,
    *,
    uv_bin: str | None,
    prefer_uv: bool,
    offline: bool,
    force: bool,
) -> str:
    if force and venv_dir.exists():
        shutil.rmtree(venv_dir)

    if prefer_uv and uv_bin:
        cmd = [uv_bin, "venv"]
        if offline:
            cmd.append("--offline")
        if venv_dir.exists():
            cmd.append("--clear")
        cmd.extend(["--python", str(py312), str(venv_dir)])
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode == 0:
            return "uv"

    venv_cmd = [str(py312), "-m", "venv"]
    if venv_dir.exists():
        venv_cmd.append("--clear")
    venv_cmd.append(str(venv_dir))
    proc = subprocess.run(venv_cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        detail = (proc.stderr or proc.stdout or "").strip()
        raise RuntimeError(f"Failed creating venv at `{venv_dir}`: {detail}")
    return "venv"


def _write_wrappers(prefix: Path, *, link_dir: Path | None) -> tuple[list[Path], Path]:
    bin_dir = prefix / "bin"
    bin_dir.mkdir(parents=True, exist_ok=True)
    commands: dict[str, tuple[str, str]] = {
        "nkl": ("nuklain.cli.app", "main"),
        "nuklain": ("nuklain.cli.app", "main"),
        "nuklain-daemon": ("nuklain.daemon.server", "main"),
    }

    written: list[Path] = []
    if os.name == "nt":
        for name, (mod, fn) in commands.items():
            cmd_path = bin_dir / f"{name}.cmd"
            cmd_path.write_text(
                "@echo off\r\n"
                f"rem {ATTRIBUTION}\r\n"
                "setlocal\r\n"
                'set "SCRIPT_DIR=%~dp0"\r\n'
                'for %%I in ("%SCRIPT_DIR%..") do set "PREFIX_DIR=%%~fI"\r\n'
                'set "PYTHONNOUSERSITE=1"\r\n'
                f'"%PREFIX_DIR%\\venv\\Scripts\\python.exe" -c "import sys; sys.argv[0] = r\'\'%~f0\'\'; from {mod} import {fn}; raise SystemExit({fn}())" %*\r\n',
                encoding="utf-8",
            )
            ps1_path = bin_dir / f"{name}.ps1"
            ps1_path.write_text(
                f"# {ATTRIBUTION}\n"
                '$ErrorActionPreference = "Stop"\n'
                "$PrefixDir = Split-Path -Parent $PSScriptRoot\n"
                '$env:PYTHONNOUSERSITE = "1"\n'
                f'& (Join-Path $PrefixDir "venv\\Scripts\\python.exe") -c "import sys; sys.argv[0] = r\'\'$PSCommandPath\'\'; from {mod} import {fn}; raise SystemExit({fn}())" @args\n'
                "exit $LASTEXITCODE\n",
                encoding="utf-8",
            )
            written.append(cmd_path)
            written.append(ps1_path)

        uninstall_path = prefix / "uninstall.ps1"
        uninstall_path.write_text(
            f"# {ATTRIBUTION}\n"
            '$PrefixDir = $PSScriptRoot\n'
            'Remove-Item -Recurse -Force -Path $PrefixDir\n'
            'Write-Output "Removed NuklAIn from $PrefixDir"\n',
            encoding="utf-8",
        )
    else:
        for name, (mod, fn) in commands.items():
            sh_path = bin_dir / name
            sh_path.write_text(
                "#!/usr/bin/env sh\n"
                f"# {ATTRIBUTION}\n"
                "set -eu\n"
                'SCRIPT_DIR="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"\n'
                'PREFIX_DIR="$(dirname -- "$SCRIPT_DIR")"\n'
                'VENV_PY="$PREFIX_DIR/venv/bin/python"\n'
                'export PYTHONNOUSERSITE=1\n'
                f'exec "$VENV_PY" -c "import sys; sys.argv[0] = sys.argv[1]; del sys.argv[1]; from {mod} import {fn}; raise SystemExit({fn}())" "$0" "$@"\n',
                encoding="utf-8",
            )
            sh_path.chmod(0o755)
            written.append(sh_path)

        uninstall_path = prefix / "uninstall.sh"
        link_cleanup = ""
        if link_dir is not None:
            resolved_link = link_dir.expanduser().resolve()
            link_cleanup = (
                f'LINK_DIR="{resolved_link}"\n'
                'for cmd in nkl nuklain nuklain-daemon; do\n'
                '  if [ -L "$LINK_DIR/$cmd" ]; then\n'
                '    rm -f "$LINK_DIR/$cmd"\n'
                "  fi\n"
                "done\n"
            )
        uninstall_path.write_text(
            "#!/usr/bin/env sh\n"
            f"# {ATTRIBUTION}\n"
            "set -eu\n"
            'PREFIX_DIR="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"\n'
            f"{link_cleanup}"
            'rm -rf "$PREFIX_DIR"\n'
            'echo "Uninstalled NuklAIn from $PREFIX_DIR"\n',
            encoding="utf-8",
        )
        uninstall_path.chmod(0o755)

    if link_dir is not None:
        resolved_link = link_dir.expanduser().resolve()
        resolved_link.mkdir(parents=True, exist_ok=True)
        for name in commands:
            if os.name == "nt":
                shutil.copy2(bin_dir / f"{name}.cmd", resolved_link / f"{name}.cmd")
            else:
                target = bin_dir / name
                link_path = resolved_link / name
                if link_path.exists() or link_path.is_symlink():
                    link_path.unlink()
                link_path.symlink_to(target)

    return written, uninstall_path


def _load_build_package_module(repo_root: Path) -> Any:
    script_path = repo_root / "scripts" / "build_package.py"
    spec = importlib.util.spec_from_file_location("nkl_build_package", script_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to load `{script_path}`")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _ensure_wheel(repo_root: Path, explicit_wheel: Path | None, tmp_dir: Path) -> Path:
    if explicit_wheel is not None:
        resolved = explicit_wheel.expanduser().resolve()
        if not resolved.is_file():
            raise FileNotFoundError(f"Wheel file not found: `{resolved}`")
        return resolved

    build_package = _load_build_package_module(repo_root)
    report: dict[str, Any] = build_package.build_packages(repo_root, output_dir=tmp_dir, pep517=False)
    return Path(str(report["wheel"])).resolve()


def _verify_installed_cli(prefix: Path) -> str:
    nkl_bin = prefix / "bin" / ("nkl.cmd" if os.name == "nt" else "nkl")
    clean_env = {
        k: v
        for k, v in os.environ.items()
        if k not in {"PYTHONPATH", "PYTHONHOME", "NUKLAIN_CONFIG_DIR", "NUKLAIN_UI_DIST"}
    }
    proc = subprocess.run(
        [str(nkl_bin), "--version"],
        cwd=str(prefix),
        env=clean_env,
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        detail = (proc.stderr or proc.stdout or "").strip()
        raise RuntimeError(f"Post-install smoke check `{nkl_bin} --version` failed: {detail}")
    return proc.stdout.strip()


def install_nuklain(
    *,
    repo_root: Path,
    prefix: Path | None = None,
    mode: InstallMode = "auto",
    wheel_path: Path | None = None,
    wheelhouse: Path | None = None,
    offline_env: Path | None = None,
    link_dir: Path | None = None,
    python_path: Path | None = None,
    force: bool = False,
) -> dict[str, Any]:
    """Install NuklAIn into an isolated directory separate from OS Python and Pixi."""
    resolved_root = repo_root.resolve()
    resolved_prefix = (prefix or default_install_prefix()).expanduser().resolve()
    resolved_prefix.mkdir(parents=True, exist_ok=True)

    uv_bin = find_uv_binary()
    py312 = find_python_312(python_path, uv_bin)
    venv_dir = resolved_prefix / "venv"

    effective_offline = mode == "offline" or wheelhouse is not None or offline_env is not None
    prefer_uv = mode in {"auto", "uv", "offline"} and uv_bin is not None
    venv_backend = _create_isolated_venv(
        venv_dir,
        py312,
        uv_bin=uv_bin,
        prefer_uv=prefer_uv,
        offline=effective_offline,
        force=force,
    )
    venv_python, venv_bin_dir = _venv_paths(venv_dir)
    venv_site = _query_venv_site_packages(venv_python)

    with tempfile.TemporaryDirectory(prefix="nuklain_install_") as tmp_str:
        tmp_dir = Path(tmp_str)
        built_wheel = _ensure_wheel(resolved_root, wheel_path, tmp_dir)

        provision_method = ""
        copied_entries = 0

        if not effective_offline and mode in {"auto", "uv"} and uv_bin:
            proc = subprocess.run(
                [uv_bin, "pip", "install", "--python", str(venv_python), "--reinstall", str(built_wheel)],
                capture_output=True,
                text=True,
                check=False,
            )
            if proc.returncode == 0:
                provision_method = "uv-online"
            elif mode == "uv":
                detail = (proc.stderr or proc.stdout or "").strip()
                raise RuntimeError(f"`uv pip install` failed: {detail}")

        if not provision_method and not effective_offline and mode in {"auto", "venv"}:
            pip_check = subprocess.run(
                [str(venv_python), "-m", "pip", "--version"],
                capture_output=True,
                text=True,
                check=False,
            )
            if pip_check.returncode == 0:
                proc = subprocess.run(
                    [str(venv_python), "-m", "pip", "install", "--upgrade", "--force-reinstall", str(built_wheel)],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                if proc.returncode == 0:
                    provision_method = "pip-online"
                elif mode == "venv":
                    detail = (proc.stderr or proc.stdout or "").strip()
                    raise RuntimeError(f"`pip install` failed: {detail}")
            elif mode == "venv":
                raise RuntimeError("`pip` is not available inside the created venv and online install failed.")

        if not provision_method:
            if wheelhouse is not None:
                wh_dir = wheelhouse.expanduser().resolve()
                if not wh_dir.is_dir():
                    raise FileNotFoundError(f"Wheelhouse directory not found: `{wh_dir}`")
                installed_via_tool = False
                if uv_bin:
                    proc = subprocess.run(
                        [
                            uv_bin,
                            "pip",
                            "install",
                            "--python",
                            str(venv_python),
                            "--offline",
                            "--no-index",
                            "--find-links",
                            str(wh_dir),
                            str(built_wheel),
                        ],
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    installed_via_tool = proc.returncode == 0
                    if installed_via_tool:
                        provision_method = "uv-wheelhouse"
                if not installed_via_tool:
                    pip_proc = subprocess.run(
                        [
                            str(venv_python),
                            "-m",
                            "pip",
                            "install",
                            "--no-index",
                            "--find-links",
                            str(wh_dir),
                            str(built_wheel),
                        ],
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    if pip_proc.returncode == 0:
                        installed_via_tool = True
                        provision_method = "pip-wheelhouse"
                if not installed_via_tool:
                    for whl in sorted(wh_dir.glob("*.whl")):
                        if not whl.name.lower().startswith("nuklain-"):
                            install_wheel_stdlib(whl, venv_site, venv_bin_dir, venv_python)
                            copied_entries += 1
                    install_wheel_stdlib(built_wheel, venv_site, venv_bin_dir, venv_python)
                    provision_method = "stdlib-wheelhouse"
            else:
                if offline_env is not None:
                    src_site = offline_env.expanduser().resolve()
                    if not src_site.is_dir():
                        raise FileNotFoundError(f"`--offline-env` site-packages not found: `{src_site}`")
                    src_dirs = [src_site]
                else:
                    src_dirs = discover_invoking_site_packages()

                if not src_dirs:
                    raise RuntimeError(
                        "Offline provisioning failed: no `--wheelhouse`, `--offline-env`, or invoking site-packages found."
                    )
                copied_entries = copy_offline_site_packages(
                    src_dirs,
                    venv_site,
                    resolved_root,
                    skip_dev_only=False,
                )
                install_wheel_stdlib(built_wheel, venv_site, venv_bin_dir, venv_python)
                provision_method = "offline-site-packages"

    wrappers, uninstall_script = _write_wrappers(resolved_prefix, link_dir=link_dir)
    version_output = _verify_installed_cli(resolved_prefix)

    return {
        "status": "ok",
        "prefix": str(resolved_prefix),
        "venv": str(venv_dir),
        "venv_backend": venv_backend,
        "python": str(py312),
        "provision_method": provision_method,
        "copied_entries": copied_entries,
        "wrappers": [str(p) for p in wrappers],
        "uninstall_script": str(uninstall_script),
        "version_output": version_output,
        "attribution": ATTRIBUTION,
    }


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint for `install_nuklain.py`."""
    parser = argparse.ArgumentParser(
        description="Install NuklAIn into an isolated directory separate from OS Python and Pixi.",
        epilog=ATTRIBUTION,
    )
    parser.add_argument(
        "--prefix",
        type=Path,
        default=None,
        help="Target isolated directory (default: `~/.local/share/nuklain` or `$NUKLAIN_INSTALL_DIR`).",
    )
    parser.add_argument(
        "--mode",
        choices=("auto", "uv", "venv", "offline"),
        default="auto",
        help="Installation mode (default: auto).",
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
        help="Optional `site-packages` directory for offline dependency provisioning.",
    )
    parser.add_argument(
        "--link-dir",
        type=Path,
        default=None,
        help="Optional bin directory (e.g. `~/.local/bin`) to symlink `nkl`, `nuklain`, `nuklain-daemon`.",
    )
    parser.add_argument(
        "--python",
        type=Path,
        default=None,
        help="Explicit Python >= 3.12 executable path.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Recreate `<prefix>/venv` cleanly if it already exists.",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Emit JSON installation summary.",
    )
    args = parser.parse_args(argv)

    repo_root = find_repo_root()
    report = install_nuklain(
        repo_root=repo_root,
        prefix=args.prefix,
        mode=args.mode,
        wheel_path=args.wheel,
        wheelhouse=args.wheelhouse,
        offline_env=args.offline_env,
        link_dir=args.link_dir,
        python_path=args.python,
        force=args.force,
    )
    if args.json:
        print(json.dumps(report, indent=2, sort_keys=True))
    else:
        print(
            f"Installed NuklAIn into `{report['prefix']}` ({report['provision_method']}):\n"
            f"  CLI:       {Path(report['prefix']) / 'bin' / 'nkl'}\n"
            f"  Uninstall: {report['uninstall_script']}\n"
            f"  Check:     {report['version_output']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
