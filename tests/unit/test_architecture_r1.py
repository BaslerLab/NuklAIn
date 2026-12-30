"""Architecture R1.1 tests: centralized `nuklain.resources`, `tools._common`, and repo-less execution.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path
from typing import Any

import nuklain.identity as _identity
import nuklain.resources as _resources
import pytest
from fastapi.testclient import TestClient
from nuklain import __version__
from nuklain.agent.fred import load_fred_system_prompt, load_llm_profile
from nuklain.agent.skills import SkillRegistry
from nuklain.agents.registry import AgentRegistry
from nuklain.cli.app import create_app
from nuklain.daemon.server import create_daemon_app
from nuklain.daemon.ui_assets import ensure_ui_dist, resolve_ui_dist_dir
from nuklain.identity import find_repo_root, load_identity
from nuklain.mcp.server import create_mcp_server
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.spec import ActionContext
from nuklain.render.scene_graph import resolve_figure_preset_path
from nuklain.resources import (
    resolve_bundled_plugins_dir,
    resolve_bundled_ui_dist,
    resolve_config_dir,
    resolve_config_file,
    resolve_docs_path,
)
from nuklain.sandbox.bwrap import load_sandbox_policy
from nuklain.storage.factory import load_logging_config, load_storage_config
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.primer_design.thermo import load_polymerase_presets
from nuklain.tools.soe_pcr.linkers import load_linkers_tags_catalog
from nuklain.ui_config import load_ui_config
from nuklain.wizards.registry import WizardRegistry
from typer.testing import CliRunner


def _populate_bundled_data(bundle_root: Path, repo_root: Path) -> Path:
    """Create a realistic `_data/` bundle mirroring what wheel packaging ships."""
    bundle_root.mkdir(parents=True, exist_ok=True)
    shutil.copy2(repo_root / "identity.toml", bundle_root / "identity.toml")
    shutil.copy2(repo_root / "README.md", bundle_root / "README.md")

    # Copy configs/
    shutil.copytree(repo_root / "configs", bundle_root / "configs", dirs_exist_ok=True)

    # Copy docs/waves/
    waves_dst = bundle_root / "docs" / "waves"
    waves_dst.mkdir(parents=True, exist_ok=True)
    for md in (repo_root / "docs" / "waves").glob("*.md"):
        shutil.copy2(md, waves_dst / md.name)

    # Copy example plugin
    shutil.copytree(
        repo_root / "plugins" / "example_gc_window",
        bundle_root / "plugins" / "example_gc_window",
        dirs_exist_ok=True,
    )

    # Minimal UI dist
    ui_dist = bundle_root / "ui_dist"
    (ui_dist / "assets").mkdir(parents=True, exist_ok=True)
    (ui_dist / "index.html").write_text(
        "<!doctype html><html><body>NuklAIn Bundled UI</body></html>",
        encoding="utf-8",
    )
    (ui_dist / "assets" / "app.js").write_text("console.log('nuklain');", encoding="utf-8")
    return bundle_root


def test_resources_precedence_workspace_env_repo_and_bundled(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """`resolve_config_file` / `resolve_config_dir` enforce workspace > env > repo > bundled `_data`."""
    real_repo = find_repo_root()
    assert real_repo is not None

    bundled = tmp_path / "bundled_data"
    (bundled / "configs").mkdir(parents=True)
    bundled_cfg = bundled / "configs" / "sandbox.toml"
    bundled_cfg.write_text("# bundled\n", encoding="utf-8")

    ws = tmp_path / "workspace"
    ws.mkdir()
    env_cfg_dir = tmp_path / "env_configs"
    env_cfg_dir.mkdir()

    monkeypatch.delenv("NUKLAIN_CONFIG_DIR", raising=False)
    monkeypatch.delenv("NUKLAIN_UI_DIST", raising=False)
    monkeypatch.setattr("nuklain.resources.get_bundled_data_root", lambda: bundled)

    # 3. Repo checkout wins over bundled `_data` when workspace and env have no override
    repo_resolved = resolve_config_file("configs/sandbox.toml", workspace_root=ws)
    assert repo_resolved == (real_repo / "configs" / "sandbox.toml").resolve()

    # 2. Env override (`NUKLAIN_CONFIG_DIR`) wins over repo checkout and bundled `_data`
    env_cfg = env_cfg_dir / "sandbox.toml"
    env_cfg.write_text("# env\n", encoding="utf-8")
    monkeypatch.setenv("NUKLAIN_CONFIG_DIR", str(env_cfg_dir))
    assert resolve_config_file("configs/sandbox.toml", workspace_root=ws) == env_cfg.resolve()
    assert resolve_config_dir("configs", workspace_root=ws) == env_cfg_dir.resolve()

    # 1. Workspace wins over env override, repo checkout, and bundled `_data`
    (ws / "configs").mkdir(parents=True)
    ws_cfg = ws / "configs" / "sandbox.toml"
    ws_cfg.write_text("# workspace\n", encoding="utf-8")
    assert resolve_config_file("configs/sandbox.toml", workspace_root=ws) == ws_cfg.resolve()
    assert resolve_config_dir("configs", workspace_root=ws) == (ws / "configs").resolve()

    # 4. Bundled `_data` wins when repo checkout is absent (`find_repo_root` -> None)
    monkeypatch.delenv("NUKLAIN_CONFIG_DIR")
    monkeypatch.setattr("nuklain.identity.find_repo_root", lambda *a, **kw: None)
    ws2 = tmp_path / "empty_ws"
    ws2.mkdir()
    assert resolve_config_file("configs/sandbox.toml", workspace_root=ws2) == bundled_cfg.resolve()
    assert resolve_config_dir("configs", workspace_root=ws2) == (bundled / "configs").resolve()

    # Bundled UI dist + NUKLAIN_UI_DIST precedence
    (bundled / "ui_dist").mkdir(parents=True)
    assert resolve_bundled_ui_dist() == (bundled / "ui_dist").resolve()
    custom_dist = tmp_path / "custom_ui_dist"
    custom_dist.mkdir()
    monkeypatch.setenv("NUKLAIN_UI_DIST", str(custom_dist))
    assert resolve_bundled_ui_dist() == custom_dist.resolve()

    # Null byte rejection
    with pytest.raises(ValueError, match="null byte"):
        resolve_config_file("configs/bad\x00.toml")
    with pytest.raises(ValueError, match="null byte"):
        resolve_docs_path("docs/\x00readme.md")


def test_tools_common_manifest_and_path_safety(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """`tools._common` loads manifests and enforces workspace-first + null-byte path safety."""
    real_repo = find_repo_root()
    assert real_repo is not None
    digest_tool = real_repo / "packages" / "core" / "src" / "nuklain" / "tools" / "digest" / "tool.py"
    manifest = load_tool_manifest(digest_tool)
    assert manifest.id == "digest"
    assert load_tool_manifest(digest_tool.parent).id == "digest"
    assert load_tool_manifest(digest_tool.parent / "manifest.toml").id == "digest"

    ws = tmp_path / "ws"
    ws.mkdir()
    cwd_dir = tmp_path / "cwd"
    cwd_dir.mkdir()
    monkeypatch.chdir(cwd_dir)

    ctx = ActionContext(workspace_root=ws, surface="python")

    # CWD fallback when workspace lacks file
    cwd_only = cwd_dir / "only_cwd.fa"
    cwd_only.write_text(">cwd\nATGC\n", encoding="utf-8")
    assert resolve_tool_input_path(Path("only_cwd.fa"), ctx) == Path("only_cwd.fa")

    # Workspace-first shadows CWD when both exist
    shared_cwd = cwd_dir / "shared.fa"
    shared_cwd.write_text(">cwd\nAAAA\n", encoding="utf-8")
    shared_ws = ws / "shared.fa"
    shared_ws.write_text(">ws\nTTTT\n", encoding="utf-8")
    assert resolve_tool_input_path(Path("shared.fa"), ctx) == shared_ws

    # Missing relative path resolves under workspace_root
    assert resolve_tool_input_path(Path("missing.fa"), ctx) == ws / "missing.fa"

    # Output path anchors relative paths to workspace_root
    assert resolve_tool_output_path(Path("out/result.nkl"), ctx) == ws / "out/result.nkl"
    abs_out = (tmp_path / "abs.nkl").resolve()
    assert resolve_tool_output_path(abs_out, ctx) == abs_out

    # Null bytes rejected for both input and output
    with pytest.raises(ValueError, match="null byte"):
        resolve_tool_input_path(Path("bad\x00.fa"), ctx)
    with pytest.raises(ValueError, match="null byte"):
        resolve_tool_output_path(Path("bad\x00.nkl"), ctx)


@pytest.mark.asyncio
async def test_installed_package_simulation_without_repo_checkout(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Core subsystems, CLI (`docs`, `wizard`, `ui`), MCP, and Daemon work when `find_repo_root` is `None`."""
    real_repo = find_repo_root()
    assert real_repo is not None

    bundle = _populate_bundled_data(tmp_path / "_data", real_repo)
    empty_ws = tmp_path / "user_workspace"
    empty_ws.mkdir()

    monkeypatch.delenv("NUKLAIN_CONFIG_DIR", raising=False)
    monkeypatch.delenv("NUKLAIN_UI_DIST", raising=False)
    monkeypatch.delenv("NUKLAIN_WIZARDS_DIR", raising=False)
    monkeypatch.setattr("nuklain.identity.find_repo_root", lambda *a, **kw: None)
    monkeypatch.setattr("nuklain.resources.get_bundled_data_root", lambda: bundle)
    monkeypatch.chdir(empty_ws)

    # 1. Core resource & config loaders resolve from bundled `_data`
    assert _identity.find_repo_root(empty_ws) is None
    assert _resources.get_bundled_data_root() == bundle
    assert resolve_bundled_ui_dist() == (bundle / "ui_dist").resolve()
    assert resolve_bundled_plugins_dir() == (bundle / "plugins").resolve()
    assert resolve_docs_path("README.md") == (bundle / "README.md").resolve()

    ident = load_identity(empty_ws)
    assert ident.CLI_BIN == "nkl"
    assert load_ui_config().sequence_view.translation_mode == "cds_only"
    assert load_llm_profile().name
    assert "Fred" in load_fred_system_prompt()
    assert load_sandbox_policy().allow_repo_reads is True
    assert load_storage_config().backend
    assert load_logging_config().backend
    assert "q5" in {k.lower() for k in load_polymerase_presets()}
    assert len(load_linkers_tags_catalog()) >= 1
    assert resolve_figure_preset_path("publication_light").is_file()

    treg = ToolRegistry.discover()
    assert treg.has("digest")
    assert treg.has("example_gc_window")

    wreg = WizardRegistry.discover()
    assert any(w.manifest.wizard_id == "pcr_primer" for w in wreg.list_wizards())
    assert len(AgentRegistry.discover().list_agents()) >= 1
    assert len(SkillRegistry.discover().list_skills()) >= 1

    # 2. UI assets resolution without repo checkout
    assert resolve_ui_dist_dir() == (bundle / "ui_dist").resolve()
    assert ensure_ui_dist() == (bundle / "ui_dist").resolve()

    # 3. CLI (`nkl docs`, `nkl wizard list`, `nkl ui --no-server`, `nkl ui audit`)
    runner = CliRunner(env={"COLUMNS": "200"})
    cli_app = create_app(registry=treg)

    docs_res = runner.invoke(cli_app, ["docs", "digest", "--html", "--json"])
    assert docs_res.exit_code == 0, docs_res.output
    docs_json = json.loads(docs_res.output)
    assert docs_json["tool_id"] == "digest"
    assert docs_json["html_path"] and Path(docs_json["html_path"]).is_file()

    wiz_res = runner.invoke(
        cli_app,
        ["wizard", "list", "--workspace", str(empty_ws), "--json"],
    )
    assert wiz_res.exit_code == 0, wiz_res.output
    wiz_ids = {w["wizard_id"] for w in json.loads(wiz_res.output)["wizards"]}
    assert "pcr_primer" in wiz_ids

    ui_res = runner.invoke(
        cli_app,
        ["ui", "--workspace", str(empty_ws), "--no-server"],
    )
    assert ui_res.exit_code == 0, ui_res.output
    assert "NuklAIn UI sidecar target" in ui_res.output

    audit_res = runner.invoke(
        cli_app,
        ["ui", "audit", "--workspace", str(empty_ws), "--json"],
    )
    assert audit_res.exit_code == 1
    audit_payload: dict[str, Any] = json.loads(audit_res.output)
    assert audit_payload["ok"] is False
    assert "source checkout" in audit_payload["error"]

    # 4. MCP resources without repo checkout
    mcp = create_mcp_server(treg, workspace_root=empty_ws)
    ui_cfg_txt = str(list(await mcp.read_resource("nuklain://ui/settings"))[0].content)
    assert json.loads(ui_cfg_txt)["sequence_view"]["translation_mode"] == "cds_only"
    wiz_txt = str(list(await mcp.read_resource("nuklain://wizards"))[0].content)
    assert any(w["wizard_id"] == "pcr_primer" for w in json.loads(wiz_txt)["wizards"])

    # 5. Daemon REST UI & docs endpoints without repo checkout
    daemon_app = create_daemon_app(registry=treg, workspace_root=empty_ws)
    auth = {"Authorization": f"Bearer {daemon_app.state.session_token}"}
    client = TestClient(daemon_app)

    idx_html = client.get("/")
    assert idx_html.status_code == 200
    assert "NuklAIn Bundled UI" in idx_html.text

    asset_js = client.get("/assets/app.js")
    assert asset_js.status_code == 200
    assert "nuklain" in asset_js.text

    docs_idx = client.get("/api/docs/index", headers=auth)
    assert docs_idx.status_code == 200
    doc_ids = {item["id"] for item in docs_idx.json()["items"]}
    assert "wizard:pcr_primer" in doc_ids
    assert any(d.startswith("wave:") for d in doc_ids)
    assert __version__ == "0.2.0"
