#!/usr/bin/env python3
"""Tauri v2 desktop bundle validator and orchestrator for NuklAIn.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import tomllib
from pathlib import Path
from typing import Any

ATTRIBUTION = (
    "Developed with Google Antigravity by Marek Basler — "
    "Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"
)

EXPECTED_PRODUCT_NAME = "NuklAIn"
EXPECTED_IDENTIFIER = "ch.unibas.biozentrum.basler.nuklain"
REQUIRED_BUNDLE_TARGETS = ("msi", "nsis", "appimage", "deb")
PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"
ICO_SIGNATURE = b"\x00\x00\x01\x00"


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


def _validate_icon_file(path: Path) -> str | None:
    if not path.is_file():
        return f"Missing icon file: `{path}`"
    data = path.read_bytes()
    suffix = path.suffix.lower()
    if suffix == ".png":
        if len(data) < 24 or not data.startswith(PNG_SIGNATURE):
            return f"Invalid PNG signature in icon `{path}`"
    elif suffix == ".ico":
        if len(data) < 6 or not data.startswith(ICO_SIGNATURE):
            return f"Invalid ICO header in icon `{path}`"
    elif not data:
        return f"Empty icon file: `{path}`"
    return None


def _check_tauri_cli(cargo_present: bool) -> bool:
    if not cargo_present:
        return False
    proc = subprocess.run(
        ["cargo", "tauri", "--version"],
        capture_output=True,
        text=True,
        check=False,
    )
    return proc.returncode == 0


def _run_sidecar_script(
    repo_root: Path,
    *,
    check_only: bool,
    target: str | None,
) -> dict[str, Any]:
    script = repo_root / "packages" / "desktop" / "scripts" / "build_sidecar.py"
    cmd = [sys.executable, "-B", str(script)]
    if check_only:
        cmd.append("--check")
    if target:
        cmd.extend(["--target", target])

    proc = subprocess.run(cmd, cwd=str(repo_root), capture_output=True, text=True, check=False)
    try:
        parsed = json.loads(proc.stdout)
        if isinstance(parsed, dict):
            return parsed
    except json.JSONDecodeError:
        pass
    return {
        "status": "error",
        "errors": [
            f"build_sidecar.py returned non-JSON output (exit {proc.returncode}): "
            f"{(proc.stderr or proc.stdout).strip()}"
        ],
    }


def validate_desktop_config(
    repo_root: Path,
    *,
    skip_ui_build: bool = False,
    dry_run: bool = False,
    target: str | None = None,
) -> dict[str, Any]:
    """Validate Tauri v2 manifests, icons, capabilities, Rust sources, UI dist, and sidecar."""
    _ensure_core_on_sys_path(repo_root)
    src_tauri = repo_root / "packages" / "desktop" / "src-tauri"
    errors: list[str] = []

    conf_path = src_tauri / "tauri.conf.json"
    product_name = ""
    identifier = ""
    bundle_targets: list[str] = []
    icons_checked: list[str] = []
    icons_ok = False

    if not conf_path.is_file():
        errors.append(f"Missing `tauri.conf.json`: `{conf_path}`")
    else:
        try:
            conf = json.loads(conf_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            errors.append(f"Invalid JSON in `tauri.conf.json`: {exc}")
            conf = {}

        if not isinstance(conf, dict):
            errors.append("`tauri.conf.json` root must be a JSON object.")
        else:
            product_name = str(conf.get("productName", ""))
            identifier = str(conf.get("identifier", ""))
            if product_name != EXPECTED_PRODUCT_NAME:
                errors.append(
                    f"`tauri.conf.json` productName must be `{EXPECTED_PRODUCT_NAME}`, got `{product_name}`"
                )
            if identifier != EXPECTED_IDENTIFIER:
                errors.append(
                    f"`tauri.conf.json` identifier must be `{EXPECTED_IDENTIFIER}`, got `{identifier}`"
                )

            build_cfg = conf.get("build", {})
            if not isinstance(build_cfg, dict) or not str(build_cfg.get("frontendDist", "")).strip():
                errors.append("`tauri.conf.json` missing `build.frontendDist`.")

            app_cfg = conf.get("app", {})
            windows = app_cfg.get("windows", []) if isinstance(app_cfg, dict) else []
            if not isinstance(windows, list) or not windows:
                errors.append("`tauri.conf.json` missing non-empty `app.windows`.")

            bundle_cfg = conf.get("bundle", {})
            if not isinstance(bundle_cfg, dict) or bundle_cfg.get("active") is not True:
                errors.append("`tauri.conf.json` must enable `bundle.active = true`.")
            else:
                raw_targets = bundle_cfg.get("targets", [])
                bundle_targets = [str(t) for t in raw_targets] if isinstance(raw_targets, list) else []
                missing_targets = [t for t in REQUIRED_BUNDLE_TARGETS if t not in bundle_targets]
                if missing_targets:
                    errors.append(f"`tauri.conf.json` missing bundle targets: {missing_targets}")

                ext_bin = bundle_cfg.get("externalBin", [])
                if not isinstance(ext_bin, list) or "binaries/nuklain-daemon" not in ext_bin:
                    errors.append(
                        "`tauri.conf.json` `bundle.externalBin` must include `binaries/nuklain-daemon`."
                    )

                raw_icons = bundle_cfg.get("icon", [])
                if not isinstance(raw_icons, list) or not raw_icons:
                    errors.append("`tauri.conf.json` missing `bundle.icon` entries.")
                else:
                    icon_errors: list[str] = []
                    for rel_icon in raw_icons:
                        rel_str = str(rel_icon)
                        icons_checked.append(rel_str)
                        icon_err = _validate_icon_file(src_tauri / rel_str)
                        if icon_err:
                            icon_errors.append(icon_err)
                    icons_ok = len(icon_errors) == 0
                    errors.extend(icon_errors)

    cargo_toml_path = src_tauri / "Cargo.toml"
    if not cargo_toml_path.is_file():
        errors.append(f"Missing `Cargo.toml`: `{cargo_toml_path}`")
    else:
        try:
            cargo_data = tomllib.loads(cargo_toml_path.read_text(encoding="utf-8"))
            if "tauri" not in cargo_data.get("dependencies", {}):
                errors.append("`Cargo.toml` `[dependencies]` must declare `tauri`.")
        except tomllib.TOMLDecodeError as exc:
            errors.append(f"Invalid TOML in `Cargo.toml`: {exc}")

    build_rs_path = src_tauri / "build.rs"
    if not build_rs_path.is_file() or "tauri_build::build()" not in build_rs_path.read_text(
        encoding="utf-8"
    ):
        errors.append("`build.rs` missing or does not invoke `tauri_build::build()`.")

    cap_path = src_tauri / "capabilities" / "default.json"
    if not cap_path.is_file():
        errors.append(f"Missing capability file: `{cap_path}`")
    else:
        try:
            cap_data = json.loads(cap_path.read_text(encoding="utf-8"))
            if not isinstance(cap_data, dict) or not cap_data.get("permissions"):
                errors.append("`capabilities/default.json` must declare non-empty `permissions`.")
        except json.JSONDecodeError as exc:
            errors.append(f"Invalid JSON in `capabilities/default.json`: {exc}")

    for rust_rel in ("src/lib.rs", "src/main.rs"):
        rust_file = src_tauri / rust_rel
        if not rust_file.is_file() or not rust_file.read_text(encoding="utf-8").strip():
            errors.append(f"Missing or empty Rust source `{rust_rel}`.")

    ui_dist_checked = False
    ui_dist_present: bool | None = None
    if not skip_ui_build:
        ui_dist_checked = True
        if dry_run:
            from nuklain.daemon.ui_assets import resolve_ui_dist_dir

            ui_dist_present = (resolve_ui_dist_dir(repo_root) / "index.html").is_file()
        else:
            from nuklain.daemon.ui_assets import ensure_ui_dist

            try:
                dist_dir = ensure_ui_dist(repo_root=repo_root)
                ui_dist_present = dist_dir is not None and (dist_dir / "index.html").is_file()
            except Exception as exc:
                ui_dist_present = False
                errors.append(f"UI dist build failed: {exc}")

    sidecar_info = _run_sidecar_script(repo_root, check_only=True, target=target)
    if sidecar_info.get("status") != "ok":
        errors.extend(str(e) for e in sidecar_info.get("errors", []))

    cargo_present = shutil.which("cargo") is not None
    tauri_cli_present = _check_tauri_cli(cargo_present)

    return {
        "status": "ok" if not errors else "error",
        "mode": "dry-run" if dry_run else "check",
        "product_name": product_name,
        "identifier": identifier,
        "bundle_targets": bundle_targets,
        "icons_ok": icons_ok,
        "icons_checked": icons_checked,
        "cargo_present": cargo_present,
        "tauri_cli_present": tauri_cli_present,
        "pyinstaller_present": bool(sidecar_info.get("pyinstaller_available", False)),
        "target_triple": str(sidecar_info.get("target_triple", "")),
        "sidecar_ready": sidecar_info.get("status") == "ok",
        "sidecar_staged": bool(sidecar_info.get("staged", False)),
        "ui_dist_checked": ui_dist_checked,
        "ui_dist_present": ui_dist_present,
        "errors": errors,
        "attribution": ATTRIBUTION,
    }


def run_bundle(
    repo_root: Path,
    *,
    build: bool = False,
    dry_run: bool = False,
    skip_ui_build: bool = False,
    target: str | None = None,
) -> tuple[dict[str, Any], int]:
    """Execute `--check`, `--dry-run`, or `--build` desktop bundle orchestration."""
    report = validate_desktop_config(
        repo_root,
        skip_ui_build=skip_ui_build,
        dry_run=dry_run,
        target=target,
    )

    if dry_run:
        report["mode"] = "dry-run"
        report["planned_steps"] = [
            "validate tauri.conf.json, Cargo.toml, capabilities/default.json, Rust sources, and icons",
            "ensure packages/ui/dist/index.html" if not skip_ui_build else "skip UI build (--skip-ui-build)",
            f"stage sidecar binaries/nuklain-daemon-{report['target_triple']}",
            "invoke `cargo tauri build` in packages/desktop/src-tauri",
        ]
        return report, 0 if report["status"] == "ok" else 1

    if not build:
        report["mode"] = "check"
        return report, 0 if report["status"] == "ok" else 1

    report["mode"] = "build"
    if report["status"] != "ok":
        return report, 1

    if not report["cargo_present"] or not report["tauri_cli_present"]:
        report["status"] = "error"
        report["errors"].append(
            "Cannot run `--build`: `cargo` and/or `cargo tauri` CLI not found on PATH. "
            "Install Rust (`rustup`) and Tauri CLI (`cargo install tauri-cli --version ^2`), "
            "or run `--check` for validation without native compilation."
        )
        return report, 1

    if not skip_ui_build and not report["ui_dist_present"]:
        report["status"] = "error"
        report["errors"].append(
            "UI bundle `packages/ui/dist/index.html` is missing; run `pixi run build-ui` first."
        )
        return report, 1

    sidecar_stage = _run_sidecar_script(repo_root, check_only=False, target=target)
    if sidecar_stage.get("status") != "ok":
        report["status"] = "error"
        report["errors"].extend(str(e) for e in sidecar_stage.get("errors", []))
        return report, 1
    report["sidecar_staged"] = bool(sidecar_stage.get("staged", False))

    src_tauri = repo_root / "packages" / "desktop" / "src-tauri"
    cmd = ["cargo", "tauri", "build"]
    if target:
        cmd.extend(["--target", target])

    proc = subprocess.run(cmd, cwd=str(src_tauri), capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        report["status"] = "error"
        detail = (proc.stderr or proc.stdout or "").strip()
        report["errors"].append(f"`cargo tauri build` failed (exit {proc.returncode}): {detail}")
        return report, 1

    report["status"] = "ok"
    return report, 0


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint for `bundle_desktop.py`."""
    parser = argparse.ArgumentParser(
        description="Validate and orchestrate NuklAIn Tauri v2 desktop bundle builds.",
        epilog=ATTRIBUTION,
    )
    mode_group = parser.add_mutually_exclusive_group()
    mode_group.add_argument(
        "--check",
        action="store_true",
        help="Validate configuration, icons, Rust sources, UI dist, and sidecar readiness (default).",
    )
    mode_group.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate configuration and print planned build steps without compiling.",
    )
    mode_group.add_argument(
        "--build",
        action="store_true",
        help="Stage sidecar and invoke `cargo tauri build` (requires Rust + `cargo-tauri`).",
    )
    parser.add_argument(
        "--skip-ui-build",
        action="store_true",
        help="Skip invoking `ensure_ui_dist()` during validation.",
    )
    parser.add_argument(
        "--target",
        default=None,
        help="Explicit Rust target triple passed to sidecar and `cargo tauri build`.",
    )
    args = parser.parse_args(argv)

    repo_root = find_repo_root()
    report, code = run_bundle(
        repo_root,
        build=args.build,
        dry_run=args.dry_run,
        skip_ui_build=args.skip_ui_build,
        target=args.target,
    )
    print(json.dumps(report, indent=2, sort_keys=True))
    return code


if __name__ == "__main__":
    raise SystemExit(main())
