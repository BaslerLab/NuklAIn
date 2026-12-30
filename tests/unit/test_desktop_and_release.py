"""Unit tests for Wave 3 Tauri v2 desktop wrapper, sidecar scripts, workflows, and release config.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import stat
import subprocess
import sys
import tomllib
from pathlib import Path
from typing import Any

import pytest
from PIL import Image

ATTRIBUTION = (
    "Developed with Google Antigravity by Marek Basler — "
    "Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"
)
REPO_ROOT = Path(__file__).resolve().parents[2]


def _load_script_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _validate_yaml_structure(text: str, path: Path) -> None:
    """Validate YAML syntax/structure using PyYAML when present plus strict structural checks."""
    if "\t" in text:
        raise AssertionError(f"YAML file contains tab characters: {path}")

    if importlib.util.find_spec("yaml") is not None:
        import yaml  # type: ignore[import-untyped]

        parsed = yaml.safe_load(text)
        assert isinstance(parsed, dict), f"Expected YAML mapping at root of {path}"
        return

    # Pure-stdlib YAML structural sanity check for block scalars, mappings, and sequences.
    in_block_scalar = False
    block_indent = 0
    for lineno, raw in enumerate(text.splitlines(), 1):
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        indent = len(raw) - len(raw.lstrip(" "))
        if in_block_scalar:
            if indent > block_indent:
                continue
            in_block_scalar = False

        stripped = raw.strip()
        if stripped.endswith(("|", "|-", ">", ">-")):
            in_block_scalar = True
            block_indent = indent
            continue
        if stripped.startswith("- "):
            continue
        if ":" not in stripped:
            raise AssertionError(f"Invalid YAML mapping line in {path}:{lineno}: {raw!r}")


def test_tauri_config_icons_capabilities_and_rust_sources() -> None:
    """Validate `tauri.conf.json`, RGBA PNG/ICO icons, `Cargo.toml`, capabilities, and Rust sources."""
    src_tauri = REPO_ROOT / "packages" / "desktop" / "src-tauri"
    conf_path = src_tauri / "tauri.conf.json"
    assert conf_path.is_file()
    conf = json.loads(conf_path.read_text(encoding="utf-8"))

    assert conf["productName"] == "NuklAIn"
    assert conf["identifier"] == "ch.unibas.biozentrum.basler.nuklain"
    assert conf["build"]["frontendDist"] == "../../ui/dist"

    win0 = conf["app"]["windows"][0]
    assert win0["title"] == "NuklAIn — Sequence & Fred AI Workbench"
    assert win0["width"] == 1400
    assert win0["height"] == 900

    bundle = conf["bundle"]
    assert bundle["active"] is True
    assert bundle["targets"] == ["msi", "nsis", "appimage", "deb"]
    assert bundle["externalBin"] == ["binaries/nuklain-daemon"]
    assert bundle["icon"] == [
        "icons/32x32.png",
        "icons/128x128.png",
        "icons/128x128@2x.png",
        "icons/icon.ico",
    ]

    expected_png_sizes = {
        "icons/32x32.png": (32, 32),
        "icons/128x128.png": (128, 128),
        "icons/128x128@2x.png": (256, 256),
    }
    for rel_icon, dims in expected_png_sizes.items():
        icon_file = src_tauri / rel_icon
        assert icon_file.is_file()
        assert icon_file.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
        with Image.open(icon_file) as im:
            assert im.mode == "RGBA"
            assert im.size == dims

    ico_file = src_tauri / "icons" / "icon.ico"
    assert ico_file.is_file()
    assert ico_file.read_bytes().startswith(b"\x00\x00\x01\x00")
    with Image.open(ico_file) as ico_im:
        assert ico_im.format == "ICO"

    cargo_toml = tomllib.loads((src_tauri / "Cargo.toml").read_text(encoding="utf-8"))
    assert cargo_toml["package"]["name"] == "nuklain-desktop"
    assert "tauri" in cargo_toml["dependencies"]
    assert "tauri-plugin-shell" in cargo_toml["dependencies"]
    assert "serde" in cargo_toml["dependencies"]
    assert "serde_json" in cargo_toml["dependencies"]
    assert "tauri-build" in cargo_toml["build-dependencies"]

    build_rs = (src_tauri / "build.rs").read_text(encoding="utf-8")
    assert "tauri_build::build()" in build_rs

    caps = json.loads((src_tauri / "capabilities" / "default.json").read_text(encoding="utf-8"))
    assert caps["identifier"] == "default"
    assert "main" in caps["windows"]
    assert "core:default" in caps["permissions"]

    lib_rs = (src_tauri / "src" / "lib.rs").read_text(encoding="utf-8")
    main_rs = (src_tauri / "src" / "main.rs").read_text(encoding="utf-8")
    for symbol in (
        "bind_free_loopback_port",
        "generate_bearer_token",
        "wait_for_health",
        "shutdown_sidecar",
        "127.0.0.1",
        "/api/health",
        "--host",
        "--port",
        "--token",
        "window.navigate",
        "pub fn run()",
    ):
        assert symbol in lib_rs
    assert "nuklain_desktop_lib::run()" in main_rs


def test_build_sidecar_check_dry_run_and_staging(tmp_path: Path) -> None:
    """`build_sidecar.py` resolves targets, passes `--check`/`--dry-run`, and stages into `tmp_path`."""
    script = REPO_ROOT / "packages" / "desktop" / "scripts" / "build_sidecar.py"

    check_proc = subprocess.run(
        [sys.executable, "-B", str(script), "--check", "--target", "x86_64-unknown-linux-gnu"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert check_proc.returncode == 0, check_proc.stderr
    check_json = json.loads(check_proc.stdout)
    assert check_json["status"] == "ok"
    assert check_json["target_triple"] == "x86_64-unknown-linux-gnu"
    assert check_json["daemon_importable"] is True
    assert check_json["uvicorn_importable"] is True
    assert check_json["output_path"].endswith("nuklain-daemon-x86_64-unknown-linux-gnu")

    dry_dir = tmp_path / "dry"
    dry_proc = subprocess.run(
        [
            sys.executable,
            "-B",
            str(script),
            "--dry-run",
            "--target",
            "x86_64-pc-windows-msvc",
            "--out-dir",
            str(dry_dir),
        ],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert dry_proc.returncode == 0
    dry_json = json.loads(dry_proc.stdout)
    assert dry_json["mode"] == "dry-run"
    assert dry_json["output_path"].endswith("nuklain-daemon-x86_64-pc-windows-msvc.exe")
    assert not dry_dir.exists()

    stage_dir = tmp_path / "staged"
    linux_stage = subprocess.run(
        [
            sys.executable,
            "-B",
            str(script),
            "--mode",
            "wrapper",
            "--target",
            "x86_64-unknown-linux-gnu",
            "--out-dir",
            str(stage_dir),
        ],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert linux_stage.returncode == 0, linux_stage.stderr
    linux_bin = stage_dir / "nuklain-daemon-x86_64-unknown-linux-gnu"
    assert linux_bin.is_file()
    if os.name != "nt":
        assert linux_bin.stat().st_mode & stat.S_IXUSR
        help_proc = subprocess.run(
            [str(linux_bin), "--help"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        assert help_proc.returncode == 0, help_proc.stderr
        assert "--host" in help_proc.stdout
        assert "--port" in help_proc.stdout
        assert "--token" in help_proc.stdout

    win_stage = subprocess.run(
        [
            sys.executable,
            "-B",
            str(script),
            "--mode",
            "wrapper",
            "--target",
            "x86_64-pc-windows-msvc",
            "--out-dir",
            str(stage_dir),
        ],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert win_stage.returncode == 0, win_stage.stderr
    win_bin = stage_dir / "nuklain-daemon-x86_64-pc-windows-msvc.exe"
    assert win_bin.is_file()
    assert ATTRIBUTION in win_bin.read_text(encoding="utf-8")


def test_bundle_desktop_check_and_missing_cargo_behavior(monkeypatch: pytest.MonkeyPatch) -> None:
    """`bundle_desktop.py --check --skip-ui-build` exits 0 with canonical JSON; `--build` fails clearly without cargo."""
    script = REPO_ROOT / "packages" / "desktop" / "scripts" / "bundle_desktop.py"
    proc = subprocess.run(
        [sys.executable, "-B", str(script), "--check", "--skip-ui-build"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    report = json.loads(proc.stdout)
    assert report["status"] == "ok"
    assert report["identifier"] == "ch.unibas.biozentrum.basler.nuklain"
    assert report["icons_ok"] is True
    assert isinstance(report["cargo_present"], bool)
    assert report["sidecar_ready"] is True

    mod = _load_script_module("bundle_desktop", script)
    monkeypatch.setattr(shutil, "which", lambda _name: None)
    build_report, exit_code = mod.run_bundle(REPO_ROOT, build=True, skip_ui_build=True)
    assert exit_code == 1
    assert build_report["status"] == "error"
    assert build_report["cargo_present"] is False
    assert any("cargo" in err.lower() for err in build_report["errors"])


def test_workflows_templates_citation_pixi_and_docs_sync() -> None:
    """Validate `.github/workflows/release.yml`, `.github/ISSUE_TEMPLATE/*`, `CITATION.cff`, `pixi.toml`, and HTML sync."""
    yaml_paths = [
        REPO_ROOT / ".github" / "workflows" / "release.yml",
        REPO_ROOT / ".github" / "ISSUE_TEMPLATE" / "bug_report.yml",
        REPO_ROOT / ".github" / "ISSUE_TEMPLATE" / "feature_request.yml",
        REPO_ROOT / "CITATION.cff",
    ]
    for path in yaml_paths:
        assert path.is_file(), f"Missing YAML/CFF file: {path}"
        _validate_yaml_structure(path.read_text(encoding="utf-8"), path)

    release_text = (REPO_ROOT / ".github" / "workflows" / "release.yml").read_text(encoding="utf-8")
    for token in (
        "v*.*.*",
        "ubuntu-latest",
        "windows-latest",
        "softprops/action-gh-release@v2",
        "SHA256SUMS",
        "build_sidecar.py",
        "bundle_desktop.py --build",
    ):
        assert token in release_text

    citation_text = (REPO_ROOT / "CITATION.cff").read_text(encoding="utf-8")
    assert 'repository-code: "https://github.com/' in citation_text
    assert 'cff-version: 1.2.0' in citation_text
    assert 'family-names: "Basler"' in citation_text
    assert 'license: "MIT"' in citation_text

    pixi_data = tomllib.loads((REPO_ROOT / "pixi.toml").read_text(encoding="utf-8"))
    tasks = pixi_data["tasks"]
    assert "plugins" in tasks["check"]
    assert "mypy --strict packages/core/src/nuklain plugins" in tasks["check"]
    assert tasks["build-ui"] == "node --no-warnings --experimental-strip-types packages/ui/scripts/build_dist.ts"
    assert tasks["build-desktop"] == "python -B packages/desktop/scripts/bundle_desktop.py --check"

    md_targets = [
        REPO_ROOT / "packages" / "desktop" / "README.md",
        REPO_ROOT / "CONTRIBUTING.md",
    ]
    assert ATTRIBUTION in (REPO_ROOT / ".github" / "PULL_REQUEST_TEMPLATE.md").read_text(encoding="utf-8")
    for md_path in md_targets:
        assert ATTRIBUTION in md_path.read_text(encoding="utf-8")
        assert md_path.with_suffix(".html").is_file()

    md_check = subprocess.run(
        [
            sys.executable,
            "-B",
            str(REPO_ROOT / "scripts" / "md_to_html.py"),
            "--check",
            *(str(p) for p in md_targets),
        ],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert md_check.returncode == 0, md_check.stderr
