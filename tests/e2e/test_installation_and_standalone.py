"""E2E verification for M3 packaging, isolated folder installation, and standalone bundles.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import tarfile
import zipfile
from pathlib import Path
from typing import Any

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]


def _clean_isolated_env(home_dir: Path) -> dict[str, str]:
    """Return a clean environment free of repo/Pixi/PYTHONPATH variables."""
    return {
        "PATH": os.defpath or "/usr/bin:/bin",
        "HOME": str(home_dir),
        "LANG": "C.UTF-8",
        "LC_ALL": "C.UTF-8",
    }


def _pseudo_dna(seed: str, length: int) -> str:
    """Generate a deterministic non-repetitive DNA sequence of `length` bp."""
    bases = "ACGT"
    chars: list[str] = []
    counter = 0
    while len(chars) < length:
        digest = hashlib.sha256(f"{seed}:{counter}".encode("ascii")).digest()
        for byte in digest:
            chars.append(bases[byte & 3])
            chars.append(bases[(byte >> 2) & 3])
            chars.append(bases[(byte >> 4) & 3])
            chars.append(bases[(byte >> 6) & 3])
        counter += 1
    return "".join(chars[:length])


def _make_sample_nkl(target_path: Path) -> Path:
    """Create a synthetic `.nkl` plasmid construct with an intact CDS."""
    from nuklain.io.nkl_json import save_nkl
    from nuklain.model.sequence import Feature, SequenceRecord

    # 90 bp ORF (ATG + 29 codons + TAA) flanked by non-repetitive plasmid sequence
    cds_seq = "ATG" + ("GCTAAACCGTTCATGGAACGTCAGCTG" * 3) + "GGCTAA"
    assert len(cds_seq) == 90
    assert len(cds_seq) % 3 == 0
    flank_l = _pseudo_dna("left_flank", 250)
    flank_r = _pseudo_dna("right_flank", 320)
    full_seq = flank_l + cds_seq + flank_r
    cds_start = len(flank_l)
    cds_end = cds_start + len(cds_seq)

    rec = SequenceRecord.from_sequence(
        full_seq,
        id="pM3TestPlasmid",
        name="pM3TestPlasmid",
        topology="circular",
        features=[
            Feature(
                id="cds_test",
                type="CDS",
                label="test_orf",
                start=cds_start,
                end=cds_end,
                strand=1,
            )
        ],
    )
    return save_nkl(rec, target_path)


def _run_cli(cmd: list[str], *, cwd: Path, env: dict[str, str]) -> subprocess.CompletedProcess[str]:
    proc = subprocess.run(
        cmd,
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, (
        f"Command failed ({proc.returncode}): {' '.join(cmd)}\n"
        f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    )
    return proc


def test_build_package_wheel_and_sdist(tmp_path: Path) -> None:
    """`scripts/build_package.py` emits valid PEP 427 wheel, sdist, and SHA256SUMS into `tmp_path`."""
    out_dir = tmp_path / "pkg_dist"
    proc = _run_cli(
        [
            sys.executable,
            str(REPO_ROOT / "scripts" / "build_package.py"),
            "--output-dir",
            str(out_dir),
            "--json",
        ],
        cwd=tmp_path,
        env=os.environ.copy(),
    )
    report: dict[str, Any] = json.loads(proc.stdout)
    assert report["status"] == "ok"
    assert report["version"] == "0.2.0"

    wheel_path = Path(report["wheel"])
    sdist_path = Path(report["sdist"])
    sums_path = Path(report["checksums"])
    assert wheel_path.is_file()
    assert sdist_path.is_file()
    assert sums_path.is_file()
    assert wheel_path.name == "nuklain-0.2.0-py3-none-any.whl"
    assert sdist_path.name == "nuklain-0.2.0.tar.gz"

    sums_text = sums_path.read_text(encoding="utf-8")
    wheel_sha = hashlib.sha256(wheel_path.read_bytes()).hexdigest()
    sdist_sha = hashlib.sha256(sdist_path.read_bytes()).hexdigest()
    assert f"{wheel_sha}  {wheel_path.name}" in sums_text
    assert f"{sdist_sha}  {sdist_path.name}" in sums_text

    with zipfile.ZipFile(wheel_path, "r") as zf:
        names = set(zf.namelist())
        assert "nuklain-0.2.0.dist-info/METADATA" in names
        assert "nuklain-0.2.0.dist-info/WHEEL" in names
        assert "nuklain-0.2.0.dist-info/entry_points.txt" in names
        assert "nuklain-0.2.0.dist-info/RECORD" in names
        assert "nuklain/tools/digest/manifest.toml" in names
        assert "nuklain/tools/digest/README.md" in names
        assert "nuklain/tools/digest/README.html" in names
        assert "nuklain/tools/digest/tests/test_digest.py" in names
        assert "nuklain/tools/codon_optimize/manifest.toml" in names
        assert "nuklain/_data/identity.toml" in names
        assert "nuklain/_data/README.md" in names
        assert "nuklain/_data/ui_dist/index.html" in names
        assert "nuklain/_data/plugins/example_gc_window/manifest.toml" in names
        assert "nuklain/_data/configs/cloning_standards/codon_tables.toml" in names
        assert not any("__pycache__" in n or n.endswith(".pyc") for n in names)

        ep_text = zf.read("nuklain-0.2.0.dist-info/entry_points.txt").decode("utf-8")
        assert "nkl = nuklain.cli.app:main" in ep_text
        assert "nuklain = nuklain.cli.app:main" in ep_text
        assert "nuklain-daemon = nuklain.daemon.server:main" in ep_text

    with tarfile.open(sdist_path, "r:gz") as tf:
        tar_names = set(tf.getnames())
        assert "nuklain-0.2.0/pyproject.toml" in tar_names
        assert "nuklain-0.2.0/PKG-INFO" in tar_names
        assert "nuklain-0.2.0/src/nuklain/_data/identity.toml" in tar_names


def test_isolated_folder_installer_and_cli_smoke(tmp_path: Path) -> None:
    """Option A (`install_nuklain.py` + `install.sh`) installs cleanly and passes offline CLI smoke tests."""
    pkg_dir = tmp_path / "pkg"
    pkg_proc = _run_cli(
        [
            sys.executable,
            str(REPO_ROOT / "scripts" / "build_package.py"),
            "--output-dir",
            str(pkg_dir),
            "--json",
        ],
        cwd=tmp_path,
        env=os.environ.copy(),
    )
    wheel_path = Path(json.loads(pkg_proc.stdout)["wheel"])

    prefix = tmp_path / "isolated_app"
    link_dir = tmp_path / "link_bin"
    inst_proc = _run_cli(
        [
            sys.executable,
            str(REPO_ROOT / "scripts" / "install_nuklain.py"),
            "--mode",
            "offline",
            "--prefix",
            str(prefix),
            "--wheel",
            str(wheel_path),
            "--link-dir",
            str(link_dir),
            "--json",
        ],
        cwd=tmp_path,
        env=os.environ.copy(),
    )
    inst_report: dict[str, Any] = json.loads(inst_proc.stdout)
    assert inst_report["status"] == "ok"
    assert "0.2.0" in inst_report["version_output"]
    assert (link_dir / "nkl").is_symlink()
    assert (prefix / "uninstall.sh").is_file()

    # Verify zero `.pth` files point back to the git checkout
    for pth in (prefix / "venv").rglob("*.pth"):
        content = pth.read_text(encoding="utf-8", errors="replace")
        assert str(REPO_ROOT) not in content, f"Editable repo link leaked into {pth}"

    user_ws = tmp_path / "user_ws"
    user_ws.mkdir()
    sample_nkl = _make_sample_nkl(user_ws / "sample.nkl")
    clean_home = tmp_path / "clean_home"
    clean_home.mkdir()
    clean_env = _clean_isolated_env(clean_home)

    nkl_bin = str(prefix / "bin" / "nkl")

    ver_res = _run_cli([nkl_bin, "--version"], cwd=user_ws, env=clean_env)
    assert "0.2.0" in ver_res.stdout

    about_res = _run_cli([nkl_bin, "about"], cwd=user_ws, env=clean_env)
    assert "Biozentrum" in about_res.stdout

    inspect_res = _run_cli([nkl_bin, "inspect", str(sample_nkl), "--json"], cwd=user_ws, env=clean_env)
    inspect_json = json.loads(inspect_res.stdout)
    assert inspect_json["id"] == "pM3TestPlasmid"
    assert inspect_json["length"] > 500

    cds_seq = "ATG" + ("GCTAAACCG" * 5) + "TAA"
    assert len(cds_seq) % 3 == 0
    opt_res = _run_cli(
        [
            nkl_bin,
            "codon-optimize",
            "--sequence",
            cds_seq,
            "--host-organism",
            "ecoli_k12",
            "--workspace",
            str(user_ws),
            "--json",
        ],
        cwd=user_ws,
        env=clean_env,
    )
    opt_json = json.loads(opt_res.stdout)
    assert opt_json["status"] == "ok"
    assert len(opt_json["output"]["optimized_sequence"]) == len(cds_seq)

    primers_res = _run_cli(
        [
            nkl_bin,
            "primers",
            "--input-path",
            str(sample_nkl),
            "--mode",
            "sequencing",
            "--target-start",
            "100",
            "--target-end",
            "450",
            "--workspace",
            str(user_ws),
            "--json",
        ],
        cwd=user_ws,
        env=clean_env,
    )
    primers_json = json.loads(primers_res.stdout)
    assert primers_json["status"] == "ok"
    assert len(primers_json["output"]["sequencing_primers"]) >= 1

    audit_res = _run_cli(
        [
            nkl_bin,
            "seq-inspect",
            "--input-path",
            str(sample_nkl),
            "--action",
            "audit_construct",
            "--workspace",
            str(user_ws),
            "--json",
        ],
        cwd=user_ws,
        env=clean_env,
    )
    audit_json = json.loads(audit_res.stdout)
    assert audit_json["status"] == "ok"
    assert "qc_report" in audit_json["output"]

    ui_res = _run_cli(
        [nkl_bin, "ui", "--no-server", "--workspace", str(user_ws)],
        cwd=user_ws,
        env=clean_env,
    )
    assert "NuklAIn UI sidecar target" in ui_res.stdout

    docs_res = _run_cli([nkl_bin, "docs", "translate", "--json"], cwd=user_ws, env=clean_env)
    docs_json = json.loads(docs_res.stdout)
    assert docs_json["tool_id"] == "translate"

    plugin_res = _run_cli([nkl_bin, "plugin", "check", "--json"], cwd=user_ws, env=clean_env)
    plugin_json = json.loads(plugin_res.stdout)
    assert plugin_json["ok"] is True
    assert "example_gc_window" in plugin_json["checked"]

    # Also verify `install.sh` wrapper works cleanly
    sh_prefix = tmp_path / "sh_isolated_app"
    sh_env = os.environ.copy()
    sh_env["PATH"] = f"{Path(sys.executable).resolve().parent}:{sh_env.get('PATH', '')}"
    sh_proc = _run_cli(
        [
            "bash",
            str(REPO_ROOT / "install.sh"),
            "--prefix",
            str(sh_prefix),
            "--mode",
            "offline",
            "--wheel",
            str(wheel_path),
            "--json",
        ],
        cwd=tmp_path,
        env=sh_env,
    )
    sh_report = json.loads(sh_proc.stdout)
    assert sh_report["status"] == "ok"
    assert "0.2.0" in _run_cli([str(sh_prefix / "bin" / "nkl"), "--version"], cwd=user_ws, env=clean_env).stdout

    # Verify uninstall removes isolated prefix and symlinks cleanly
    _run_cli(["sh", str(prefix / "uninstall.sh")], cwd=tmp_path, env=clean_env)
    assert not prefix.exists()
    assert not (link_dir / "nkl").exists()


@pytest.mark.skipif(os.name == "nt", reason="POSIX env -i standalone extraction test")
def test_standalone_relocatable_bundle_env_i(tmp_path: Path) -> None:
    """Option B (`build_standalone.py`) works after extraction & original deletion under `env -i`."""
    standalone_out = tmp_path / "standalone_out"
    build_proc = _run_cli(
        [
            sys.executable,
            str(REPO_ROOT / "scripts" / "build_standalone.py"),
            "--output-dir",
            str(standalone_out),
            "--json",
        ],
        cwd=tmp_path,
        env=os.environ.copy(),
    )
    report: dict[str, Any] = json.loads(build_proc.stdout)
    assert report["status"] == "ok"
    assert report["version"] == "0.2.0"

    archive_path = Path(report["archive_tar_gz"])
    assert archive_path.is_file()
    sums_path = Path(report["checksums"])
    assert sums_path.is_file()

    # Copy archive out, then delete the entire build directory to verify true relocatability
    moved_archive = tmp_path / archive_path.name
    shutil.copy2(archive_path, moved_archive)
    shutil.rmtree(standalone_out)

    extract_root = tmp_path / "extracted"
    extract_root.mkdir()
    with tarfile.open(moved_archive, "r:gz") as tf:
        tf.extractall(extract_root, filter="tar")

    bundle_dirs = [p for p in extract_root.iterdir() if p.is_dir()]
    assert len(bundle_dirs) == 1
    bundle = bundle_dirs[0]
    top_nkl = str(bundle / "nkl")

    ws = tmp_path / "standalone_ws"
    ws.mkdir()
    sample_nkl = _make_sample_nkl(ws / "construct.nkl")
    clean_home = tmp_path / "standalone_home"
    clean_home.mkdir()

    env_i_prefix = ["env", "-i", "PATH=/usr/bin:/bin", f"HOME={clean_home}"]
    minimal_env = {"PATH": "/usr/bin:/bin", "HOME": str(clean_home)}

    ver_res = _run_cli([*env_i_prefix, top_nkl, "--version"], cwd=ws, env=minimal_env)
    assert "0.2.0" in ver_res.stdout

    ui_res = _run_cli(
        [*env_i_prefix, top_nkl, "ui", "--no-server", "--workspace", str(ws)],
        cwd=ws,
        env=minimal_env,
    )
    assert "NuklAIn UI sidecar target" in ui_res.stdout

    opt_res = _run_cli(
        [
            *env_i_prefix,
            top_nkl,
            "codon-optimize",
            "--sequence",
            "ATGAAAGCAATTTTTGTACTGAAATAA",
            "--host-organism",
            "human",
            "--workspace",
            str(ws),
            "--json",
        ],
        cwd=ws,
        env=minimal_env,
    )
    assert json.loads(opt_res.stdout)["status"] == "ok"

    audit_res = _run_cli(
        [
            *env_i_prefix,
            top_nkl,
            "seq-inspect",
            "--input-path",
            str(sample_nkl),
            "--action",
            "audit_construct",
            "--workspace",
            str(ws),
            "--json",
        ],
        cwd=ws,
        env=minimal_env,
    )
    audit_json = json.loads(audit_res.stdout)
    assert audit_json["status"] == "ok"
    assert "qc_report" in audit_json["output"]

    plugin_res = _run_cli(
        [*env_i_prefix, top_nkl, "plugin", "check", "--json"],
        cwd=ws,
        env=minimal_env,
    )
    plugin_json = json.loads(plugin_res.stdout)
    assert plugin_json["ok"] is True
    assert "example_gc_window" in plugin_json["checked"]
