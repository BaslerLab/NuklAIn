#!/usr/bin/env python3
"""Sidecar target resolver, readiness inspector, and bundler for `nuklain-daemon`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
import platform
import shutil
import stat
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Literal

ATTRIBUTION = (
    "Developed with Google Antigravity by Marek Basler — "
    "Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"
)

SidecarMode = Literal["auto", "pyinstaller", "wrapper"]

_FALLBACK_TRIPLES: dict[tuple[str, str], str] = {
    ("linux", "x86_64"): "x86_64-unknown-linux-gnu",
    ("linux", "amd64"): "x86_64-unknown-linux-gnu",
    ("linux", "aarch64"): "aarch64-unknown-linux-gnu",
    ("linux", "arm64"): "aarch64-unknown-linux-gnu",
    ("windows", "amd64"): "x86_64-pc-windows-msvc",
    ("windows", "x86_64"): "x86_64-pc-windows-msvc",
    ("windows", "arm64"): "aarch64-pc-windows-msvc",
    ("windows", "aarch64"): "aarch64-pc-windows-msvc",
    ("darwin", "arm64"): "aarch64-apple-darwin",
    ("darwin", "aarch64"): "aarch64-apple-darwin",
    ("darwin", "x86_64"): "x86_64-apple-darwin",
    ("darwin", "amd64"): "x86_64-apple-darwin",
}

_PYINSTALLER_ENTRYPOINT = '''"""PyInstaller entrypoint for nuklain-daemon sidecar.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import argparse
import os
import sys
from contextlib import suppress
from pathlib import Path

import uvicorn
from nuklain.daemon.net import bind_available_localhost_socket
from nuklain.daemon.server import (
    create_daemon_app,
    remove_daemon_session_file,
    write_daemon_session_file,
)


def main() -> None:
    if getattr(sys, "frozen", False) and hasattr(sys, "_MEIPASS"):
        meipass = Path(str(sys._MEIPASS))
        bundled_ui = meipass / "packages" / "ui" / "dist"
        if bundled_ui.is_dir():
            os.environ.setdefault("NUKLAIN_UI_DIST", str(bundled_ui))

    parser = argparse.ArgumentParser(prog="nuklain-daemon")
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--token", default=None)
    parser.add_argument("--workspace", type=Path, default=None)
    args = parser.parse_args()

    ws = (args.workspace or Path(".")).resolve()
    app = create_daemon_app(token=args.token, workspace_root=args.workspace)
    sock, actual_port = bind_available_localhost_socket(args.host, args.port)
    base_url = f"http://{args.host}:{actual_port}"
    app.state.daemon_url = base_url
    write_daemon_session_file(ws, url=base_url, token=str(app.state.session_token))
    try:
        config = uvicorn.Config(app, host=args.host, port=actual_port)
        uvicorn.Server(config).run(sockets=[sock])
    finally:
        with suppress(OSError):
            sock.close()
        remove_daemon_session_file(ws)


if __name__ == "__main__":
    main()
'''


def find_repo_root(start: Path | None = None) -> Path:
    """Locate the NuklAIn repository root containing `identity.toml`."""
    cursor = (start or Path(__file__).resolve()).resolve()
    if cursor.is_file():
        cursor = cursor.parent
    for candidate in (cursor, *cursor.parents):
        if (candidate / "identity.toml").is_file():
            return candidate
    return Path(__file__).resolve().parents[3]


def _ensure_core_on_sys_path(repo_root: Path) -> None:
    core_src = repo_root / "packages" / "core" / "src"
    if core_src.is_dir() and str(core_src) not in sys.path:
        sys.path.insert(0, str(core_src))


def resolve_target_triple(explicit_target: str | None = None) -> str:
    """Resolve the Rust/Tauri target triple using explicit override, `rustc -vV`, or host OS/arch."""
    if explicit_target is not None and explicit_target.strip():
        return explicit_target.strip()

    rustc = shutil.which("rustc")
    if rustc:
        proc = subprocess.run(
            [rustc, "-vV"],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode == 0:
            for line in proc.stdout.splitlines():
                if line.startswith("host:"):
                    triple = line.split(":", 1)[1].strip()
                    if triple:
                        return triple

    sys_name = platform.system().lower()
    machine = platform.machine().lower()
    if (sys_name, machine) in _FALLBACK_TRIPLES:
        return _FALLBACK_TRIPLES[(sys_name, machine)]
    return f"{machine or 'unknown'}-unknown-{sys_name or 'unknown'}"


def is_windows_target(target_triple: str) -> bool:
    """Return True when the target triple corresponds to Windows."""
    return "windows" in target_triple.lower()


def is_host_matching_target(target_triple: str) -> bool:
    """Return True when `target_triple` matches the current host platform."""
    return target_triple.lower() == resolve_target_triple(None).lower()


def sidecar_filename(target_triple: str) -> str:
    """Return Tauri v2 externalBin filename for `nuklain-daemon` on `target_triple`."""
    suffix = ".exe" if is_windows_target(target_triple) else ""
    return f"nuklain-daemon-{target_triple}{suffix}"


def default_binaries_dir(repo_root: Path) -> Path:
    """Return the default `packages/desktop/src-tauri/binaries` staging directory."""
    return repo_root / "packages" / "desktop" / "src-tauri" / "binaries"


def detect_pyinstaller() -> bool:
    """Return True if PyInstaller is importable or available on `PATH`."""
    return (
        importlib.util.find_spec("PyInstaller") is not None
        or shutil.which("pyinstaller") is not None
    )


def check_sidecar_readiness(
    repo_root: Path,
    *,
    target_triple: str | None = None,
    out_dir: Path | None = None,
) -> dict[str, Any]:
    """Inspect sidecar runtime/bundler readiness without modifying disk."""
    _ensure_core_on_sys_path(repo_root)
    triple = resolve_target_triple(target_triple)
    target_dir = (out_dir or default_binaries_dir(repo_root)).resolve()
    bin_path = target_dir / sidecar_filename(triple)

    daemon_importable = importlib.util.find_spec("nuklain.daemon.server") is not None
    uvicorn_importable = importlib.util.find_spec("uvicorn") is not None
    pyinstaller_avail = detect_pyinstaller()
    rustc_present = shutil.which("rustc") is not None

    errors: list[str] = []
    if not daemon_importable:
        errors.append("Module `nuklain.daemon.server` is not importable in the active Python environment.")
    if not uvicorn_importable:
        errors.append("Module `uvicorn` is not importable in the active Python environment.")

    return {
        "status": "ok" if not errors else "error",
        "mode": "check",
        "target_triple": triple,
        "output_path": str(bin_path),
        "staged": bin_path.is_file(),
        "daemon_importable": daemon_importable,
        "uvicorn_importable": uvicorn_importable,
        "pyinstaller_available": pyinstaller_avail,
        "rustc_present": rustc_present,
        "recommended_bundler": (
            "pyinstaller"
            if (pyinstaller_avail and is_host_matching_target(triple))
            else "wrapper"
        ),
        "errors": errors,
        "attribution": ATTRIBUTION,
    }


def _render_posix_wrapper(repo_root: Path, python_exe: Path) -> str:
    pixi_nkl = repo_root / ".pixi" / "envs" / "default" / "bin" / "nkl"
    return (
        "#!/bin/sh\n"
        f"# {ATTRIBUTION}\n"
        "set -eu\n"
        f'REPO_PIXI_NKL="{pixi_nkl}"\n'
        f'BUILD_PYTHON="{python_exe}"\n'
        'if [ -x "$REPO_PIXI_NKL" ]; then\n'
        '  exec "$REPO_PIXI_NKL" daemon "$@"\n'
        "elif command -v nkl >/dev/null 2>&1; then\n"
        '  exec nkl daemon "$@"\n'
        'elif [ -x "$BUILD_PYTHON" ]; then\n'
        '  exec "$BUILD_PYTHON" -c "import sys; from nuklain.cli.app import create_app; create_app()([\'daemon\', *sys.argv[1:]])" "$@"\n'
        "else\n"
        '  exec python3 -c "import sys; from nuklain.cli.app import create_app; create_app()([\'daemon\', *sys.argv[1:]])" "$@"\n'
        "fi\n"
    )


def _render_windows_wrapper(repo_root: Path, python_exe: Path) -> str:
    pixi_nkl = repo_root / ".pixi" / "envs" / "default" / "Scripts" / "nkl.exe"
    return (
        "@echo off\r\n"
        f"rem {ATTRIBUTION}\r\n"
        "rem NOTE: Install PyInstaller (`python -m pip install pyinstaller`) to compile a native PE `.exe` sidecar.\r\n"
        f'if exist "{pixi_nkl}" (\r\n'
        f'  "{pixi_nkl}" daemon %*\r\n'
        "  exit /b %ERRORLEVEL%\r\n"
        ")\r\n"
        f'if exist "{python_exe}" (\r\n'
        f'  "{python_exe}" -c "import sys; from nuklain.cli.app import create_app; create_app()([\'daemon\', *sys.argv[1:]])" %*\r\n'
        "  exit /b %ERRORLEVEL%\r\n"
        ")\r\n"
        "nkl daemon %*\r\n"
    )


def _build_with_pyinstaller(
    repo_root: Path,
    *,
    out_dir: Path,
    target_triple: str,
) -> Path:
    stem = f"nuklain-daemon-{target_triple}"
    expected_path = out_dir / sidecar_filename(target_triple)
    sep = ";" if os.name == "nt" else ":"

    with tempfile.TemporaryDirectory(prefix="nkl_sidecar_") as tmp_str:
        tmp_dir = Path(tmp_str)
        entry_py = tmp_dir / "nuklain_daemon_entry.py"
        entry_py.write_text(_PYINSTALLER_ENTRYPOINT, encoding="utf-8")

        cmd = [
            sys.executable,
            "-m",
            "PyInstaller",
            "--onefile",
            "--noconfirm",
            "--clean",
            "--name",
            stem,
            "--distpath",
            str(out_dir),
            "--workpath",
            str(tmp_dir / "work"),
            "--specpath",
            str(tmp_dir / "spec"),
            "--collect-submodules",
            "nuklain",
            "--collect-data",
            "nuklain",
        ]

        data_mappings = [
            (repo_root / "configs", "configs"),
            (repo_root / "packages" / "core" / "src" / "nuklain" / "tools", "nuklain/tools"),
            (repo_root / "plugins", "plugins"),
            (repo_root / "packages" / "ui" / "dist", "packages/ui/dist"),
        ]
        for src_path, dest_rel in data_mappings:
            if src_path.is_dir():
                cmd.extend(["--add-data", f"{src_path}{sep}{dest_rel}"])

        identity_toml = repo_root / "identity.toml"
        if identity_toml.is_file():
            cmd.extend(["--add-data", f"{identity_toml}{sep}."])

        cmd.append(str(entry_py))
        proc = subprocess.run(cmd, cwd=str(repo_root), capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            detail = (proc.stderr or proc.stdout or "").strip()
            raise RuntimeError(f"PyInstaller sidecar build failed (exit {proc.returncode}): {detail}")

    if not expected_path.is_file():
        raise FileNotFoundError(f"Expected PyInstaller binary was not produced at `{expected_path}`.")
    return expected_path


def stage_sidecar(
    repo_root: Path,
    *,
    target_triple: str | None = None,
    out_dir: Path | None = None,
    mode: SidecarMode = "auto",
    dry_run: bool = False,
) -> dict[str, Any]:
    """Build or stage `nuklain-daemon-<triple>[.exe]` using PyInstaller or wrapper fallback."""
    _ensure_core_on_sys_path(repo_root)
    triple = resolve_target_triple(target_triple)
    target_dir = (out_dir or default_binaries_dir(repo_root)).resolve()
    out_path = target_dir / sidecar_filename(triple)

    pyinstaller_avail = detect_pyinstaller()
    host_match = is_host_matching_target(triple)

    if mode == "pyinstaller":
        if not pyinstaller_avail:
            return {
                "status": "error",
                "mode": "pyinstaller",
                "target_triple": triple,
                "output_path": str(out_path),
                "errors": [
                    "PyInstaller is not installed in the active Python environment (`python -m pip install pyinstaller`)."
                ],
                "attribution": ATTRIBUTION,
            }
        chosen_bundler = "pyinstaller"
    elif mode == "wrapper":
        chosen_bundler = "wrapper"
    else:
        chosen_bundler = "pyinstaller" if (pyinstaller_avail and host_match) else "wrapper"

    if dry_run:
        return {
            "status": "ok",
            "mode": "dry-run",
            "bundler": chosen_bundler,
            "target_triple": triple,
            "output_path": str(out_path),
            "staged": False,
            "pyinstaller_available": pyinstaller_avail,
            "attribution": ATTRIBUTION,
        }

    target_dir.mkdir(parents=True, exist_ok=True)
    if chosen_bundler == "pyinstaller":
        produced = _build_with_pyinstaller(repo_root, out_dir=target_dir, target_triple=triple)
        wrapper_kind = "pyinstaller-onefile"
    else:
        python_exe = Path(sys.executable).resolve()
        if is_windows_target(triple):
            content = _render_windows_wrapper(repo_root, python_exe)
            out_path.write_text(content, encoding="utf-8", newline="\r\n")
            wrapper_kind = "windows-wrapper-stub"
        else:
            content = _render_posix_wrapper(repo_root, python_exe)
            out_path.write_text(content, encoding="utf-8", newline="\n")
            current_mode = out_path.stat().st_mode
            out_path.chmod(current_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
            wrapper_kind = "posix-shell-wrapper"
        produced = out_path

    return {
        "status": "ok",
        "mode": "stage",
        "bundler": chosen_bundler,
        "wrapper_kind": wrapper_kind,
        "target_triple": triple,
        "output_path": str(produced),
        "staged": produced.is_file(),
        "size_bytes": produced.stat().st_size,
        "pyinstaller_available": pyinstaller_avail,
        "attribution": ATTRIBUTION,
    }


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint for `build_sidecar.py`."""
    parser = argparse.ArgumentParser(
        description="Build or stage the `nuklain-daemon` Tauri v2 sidecar binary.",
        epilog=ATTRIBUTION,
    )
    parser.add_argument(
        "--target",
        default=None,
        help="Explicit Rust target triple override (e.g. x86_64-unknown-linux-gnu, x86_64-pc-windows-msvc).",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Staging directory override (defaults to `packages/desktop/src-tauri/binaries`).",
    )
    parser.add_argument(
        "--mode",
        choices=("auto", "pyinstaller", "wrapper"),
        default="auto",
        help="Sidecar packaging strategy (default: auto).",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Report sidecar readiness JSON without writing artifacts.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Report planned sidecar staging JSON without writing artifacts.",
    )
    args = parser.parse_args(argv)
    repo_root = find_repo_root()

    if args.check:
        report = check_sidecar_readiness(
            repo_root,
            target_triple=args.target,
            out_dir=args.out_dir,
        )
    else:
        try:
            report = stage_sidecar(
                repo_root,
                target_triple=args.target,
                out_dir=args.out_dir,
                mode=args.mode,
                dry_run=args.dry_run,
            )
        except Exception as exc:
            report = {
                "status": "error",
                "mode": "stage",
                "errors": [f"{type(exc).__name__}: {exc}"],
                "attribution": ATTRIBUTION,
            }

    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if report.get("status") == "ok" else 1


if __name__ == "__main__":
    raise SystemExit(main())
