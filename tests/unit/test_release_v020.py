"""Release v0.2.0 consistency and GitHub staging unit tests.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import importlib.util
import json
import re
import subprocess
import sys
import tomllib
from pathlib import Path
from typing import Any

from nuklain import __version__
from nuklain.identity import IdentityTokens, load_identity

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPECTED_VERSION = "0.2.0"
EXPECTED_REPO_URL = "https://github.com/BaslerLab/NuklAIn"


def _load_staging_module() -> Any:
    script_path = REPO_ROOT / "scripts" / "refresh_github_staging.py"
    spec = importlib.util.spec_from_file_location("refresh_github_staging", script_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["refresh_github_staging"] = mod
    spec.loader.exec_module(mod)
    return mod


def test_v020_version_and_repo_url_consistency() -> None:
    """All core, packaging, desktop, docs, and identity metadata agree on v0.2.0 and BaslerLab/NuklAIn."""
    assert __version__ == EXPECTED_VERSION

    core_pyproject = tomllib.loads(
        (REPO_ROOT / "packages" / "core" / "pyproject.toml").read_text(encoding="utf-8")
    )
    assert core_pyproject["project"]["version"] == EXPECTED_VERSION
    assert core_pyproject["project"]["urls"]["Repository"] == EXPECTED_REPO_URL

    pixi_data = tomllib.loads((REPO_ROOT / "pixi.toml").read_text(encoding="utf-8"))
    assert pixi_data["workspace"]["version"] == EXPECTED_VERSION

    citation_text = (REPO_ROOT / "CITATION.cff").read_text(encoding="utf-8")
    assert f'version: "{EXPECTED_VERSION}"' in citation_text
    assert f'repository-code: "{EXPECTED_REPO_URL}"' in citation_text

    ui_pkg = json.loads((REPO_ROOT / "packages" / "ui" / "package.json").read_text(encoding="utf-8"))
    assert ui_pkg["version"] == EXPECTED_VERSION

    tauri_conf = json.loads(
        (REPO_ROOT / "packages" / "desktop" / "src-tauri" / "tauri.conf.json").read_text(
            encoding="utf-8"
        )
    )
    assert tauri_conf["version"] == EXPECTED_VERSION

    cargo_toml = tomllib.loads(
        (REPO_ROOT / "packages" / "desktop" / "src-tauri" / "Cargo.toml").read_text(encoding="utf-8")
    )
    assert cargo_toml["package"]["version"] == EXPECTED_VERSION

    md_to_html_text = (REPO_ROOT / "scripts" / "md_to_html.py").read_text(encoding="utf-8")
    assert re.search(rf'^VERSION\s*=\s*"{re.escape(EXPECTED_VERSION)}"', md_to_html_text, re.MULTILINE)

    endpoints_data = tomllib.loads(
        (REPO_ROOT / "configs" / "connectors" / "endpoints.toml").read_text(encoding="utf-8")
    )
    for provider_name, cfg in endpoints_data["providers"].items():
        if "user_agent" in cfg:
            assert f"NuklAIn/{EXPECTED_VERSION}" in cfg["user_agent"], provider_name

    changelog_text = (REPO_ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    assert f"## [{EXPECTED_VERSION}]" in changelog_text
    assert (REPO_ROOT / "CHANGELOG.html").is_file()

    identity_data = tomllib.loads((REPO_ROOT / "identity.toml").read_text(encoding="utf-8"))
    assert identity_data["REPO_URL"] == EXPECTED_REPO_URL
    assert IdentityTokens().REPO_URL == EXPECTED_REPO_URL
    assert load_identity(REPO_ROOT).REPO_URL == EXPECTED_REPO_URL


def test_refresh_github_staging_exclusions_scrubbing_and_local_commit(tmp_path: Path) -> None:
    """`refresh_github_staging.py` excludes private/build artifacts, scrubs private home paths, and commits locally."""
    mod = _load_staging_module()
    private_home = "/home/" + "marek"
    private_repo = private_home + "/Antigravity/VibeClone"

    # Unit checks for exclusion & scrubbing helpers
    for excluded in (
        ".git/config",
        ".github/workflows/ci.yml",
        ".github/workflows/docs.yml",
        "Examples/secret.dna",
        "Agents_Scripts/local.py",
        ".nuklain/blobs/x",
        ".pixi/env",
        ".pytest_cache/x",
        ".mypy_cache/x",
        ".ruff_cache/x",
        ".hypothesis/x",
        "node_modules/pkg/index.js",
        "dist/app.whl",
        "build/out",
        "target/debug/bin",
        "packages/core/src/nuklain/__pycache__/x.pyc",
        "github_repo_staging/README.md",
        "orders/o1.tsv",
        "primers/p1.tsv",
        "protocols/p1.md",
        "pET15b_Hcp2_build/run.log",
        "temp_plasmid.nkl",
        "temp_plasmid.dna",
        "temp_plasmid.fasta",
        "map.png",
        "oligos.tsv",
        "primers_A.json",
    ):
        assert mod.is_excluded_relpath(excluded), f"Expected excluded: {excluded}"

    for included in (
        "README.md",
        ".github/workflows/release.yml",
        "packages/core/src/nuklain/__init__.py",
        "docs/waves/wave_6.md",
        "scripts/refresh_github_staging.py",
    ):
        assert not mod.is_excluded_relpath(included), f"Expected included: {included}"

    sample_md = (
        f"See [engine.py](file://{private_repo}/packages/core/src/nuklain/wizards/engine.py)\n"
        f"Run `{private_repo}/.pixi/envs/default/bin/pytest`\n"
        f"Path `{private_repo}/configs/prompts/fred_system.md`\n"
        f"Extra `{private_home}/tools/helper`\n"
    )
    scrubbed = mod.scrub_private_paths(sample_md)
    assert private_home not in scrubbed
    assert "(packages/core/src/nuklain/wizards/engine.py)" in scrubbed
    assert "`pytest`" in scrubbed
    assert "`configs/prompts/fred_system.md`" in scrubbed

    # Synthetic source -> staging integration test in tmp_path
    src_root = tmp_path / "src_repo"
    stg_root = tmp_path / "staging_repo"
    (src_root / ".github" / "workflows").mkdir(parents=True)
    (src_root / "Examples").mkdir(parents=True)
    (src_root / "docs").mkdir(parents=True)
    (src_root / "scripts").mkdir(parents=True)
    (src_root / "dist").mkdir(parents=True)

    (src_root / "identity.toml").write_text('REPO_URL = "https://github.com/BaslerLab/NuklAIn"\n', encoding="utf-8")
    (src_root / "README.md").write_text("# NuklAIn\n\n*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*\n", encoding="utf-8")
    (src_root / "docs" / "note.md").write_text(
        f"# Note\n\nFrom `{private_repo}/README.md`\n",
        encoding="utf-8",
    )
    (src_root / ".github" / "workflows" / "release.yml").write_text("name: Release\n", encoding="utf-8")
    (src_root / ".github" / "workflows" / "ci.yml").write_text("name: CI\n", encoding="utf-8")
    (src_root / ".github" / "workflows" / "docs.yml").write_text("name: Docs\n", encoding="utf-8")
    (src_root / "Examples" / "private_seq.dna").write_text("secret", encoding="utf-8")
    (src_root / "dist" / "ignored.whl").write_text("wheel", encoding="utf-8")
    (src_root / "scratch.nkl").write_text("{}", encoding="utf-8")
    (src_root / "primers_A.json").write_text("{}", encoding="utf-8")

    # Initialize staging git repo with stale excluded file to ensure cleanup
    stg_root.mkdir(parents=True)
    subprocess.run(["git", "init", str(stg_root)], check=True, capture_output=True)
    subprocess.run(["git", "-C", str(stg_root), "config", "user.name", "Test"], check=True, capture_output=True)
    subprocess.run(["git", "-C", str(stg_root), "config", "user.email", "test@example.com"], check=True, capture_output=True)
    (stg_root / "stale_old.txt").write_text("stale", encoding="utf-8")

    report = mod.refresh_staging(
        src_root,
        stg_root,
        commit=True,
        commit_message="Release v0.2.0",
        regenerate_html=False,
    )
    assert report.home_marek_matches == 0
    assert report.workflows_clean is True
    assert report.committed is True
    assert report.commit_sha is not None
    assert (stg_root / ".github" / "workflows" / "release.yml").is_file()
    assert not (stg_root / ".github" / "workflows" / "ci.yml").exists()
    assert not (stg_root / ".github" / "workflows" / "docs.yml").exists()
    assert not (stg_root / "Examples").exists()
    assert not (stg_root / "dist").exists()
    assert not (stg_root / "scratch.nkl").exists()
    assert not (stg_root / "primers_A.json").exists()
    assert not (stg_root / "stale_old.txt").exists()
    assert private_home not in (stg_root / "docs" / "note.md").read_text(encoding="utf-8")
