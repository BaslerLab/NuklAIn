"""Five-path determinism parity and 4-layer config override tests on `example_gc_window`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
from pathlib import Path

from fastapi.testclient import TestClient
from nuklain.cli.app import create_app
from nuklain.config import canonical_json_dumps
from nuklain.daemon.server import create_daemon_app
from nuklain.mcp.server import create_mcp_server
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import run_tool
from nuklain.registry.spec import ActionContext
from typer.testing import CliRunner


async def test_five_path_determinism_parity_example_gc_window(tmp_path: Path) -> None:
    """Verify byte-identical canonical JSON across CLI flags, `--settings`, MCP, Python, and Daemon."""
    seq = "GGGGAAAACCCCATATGCGC"  # 20 bp
    settings_toml = tmp_path / "gc_settings.toml"
    settings_toml.write_text(
        "window_size = 5\nstep = 3\ncircular = true\nprecision = 5\ndeterministic = true\nseed = 0\n",
        encoding="utf-8",
    )

    registry = ToolRegistry.discover()
    app = create_app(registry=registry)
    runner = CliRunner()

    # Path 1: Direct CLI flags (`nkl example-gc-window`)
    ws_cli_flags = tmp_path / "ws_cli_flags"
    ws_cli_flags.mkdir()
    res_cli_flags = runner.invoke(
        app,
        [
            "example-gc-window",
            "--sequence",
            seq,
            "--window-size",
            "5",
            "--step",
            "3",
            "--circular",
            "--precision",
            "5",
            "--workspace",
            str(ws_cli_flags),
            "--json",
        ],
    )
    assert res_cli_flags.exit_code == 0, res_cli_flags.output
    canon_cli_flags = canonical_json_dumps(json.loads(res_cli_flags.output))

    # Path 2: CLI `--settings file.toml` (`nkl example-gc-window --settings gc_settings.toml`)
    ws_cli_toml = tmp_path / "ws_cli_toml"
    ws_cli_toml.mkdir()
    res_cli_toml = runner.invoke(
        app,
        [
            "example-gc-window",
            "--sequence",
            seq,
            "--settings",
            str(settings_toml),
            "--workspace",
            str(ws_cli_toml),
            "--json",
        ],
    )
    assert res_cli_toml.exit_code == 0, res_cli_toml.output
    canon_cli_toml = canonical_json_dumps(json.loads(res_cli_toml.output))

    # Path 3: `nkl plugin run example_gc_window` with `--settings`
    ws_plugin_cli = tmp_path / "ws_plugin_cli"
    ws_plugin_cli.mkdir()
    res_plugin_cli = runner.invoke(
        app,
        [
            "plugin",
            "run",
            "example_gc_window",
            "--sequence",
            seq,
            "--settings",
            str(settings_toml),
            "--workspace",
            str(ws_plugin_cli),
            "--json",
        ],
    )
    assert res_plugin_cli.exit_code == 0, res_plugin_cli.output
    canon_plugin_cli = canonical_json_dumps(json.loads(res_plugin_cli.output))

    # Path 4: Live MCP `call_tool`
    ws_mcp = tmp_path / "ws_mcp"
    ws_mcp.mkdir()
    mcp_server = create_mcp_server(registry=registry, workspace_root=ws_mcp)
    mcp_call = await mcp_server.call_tool(
        "example_gc_window",
        {
            "input": {"sequence": seq},
            "settings": {
                "window_size": 5,
                "step": 3,
                "circular": True,
                "precision": 5,
            },
        },
    )
    canon_mcp = canonical_json_dumps(json.loads(mcp_call.content[0].text))  # type: ignore[union-attr]

    # Path 5: Direct Python API (`run_tool`) + HTTP Daemon (`POST /api/tools/example_gc_window`)
    ws_py = tmp_path / "ws_py"
    ws_py.mkdir()
    py_res = run_tool(
        "example_gc_window",
        {"sequence": seq},
        settings_file=settings_toml,
        ctx=ActionContext(workspace_root=ws_py, surface="python"),
        registry=registry,
    )
    canon_py = canonical_json_dumps(py_res.model_dump(mode="json"))

    ws_daemon = tmp_path / "ws_daemon"
    ws_daemon.mkdir()
    daemon_app = create_daemon_app(registry=registry, workspace_root=ws_daemon)
    client = TestClient(daemon_app)
    daemon_resp = client.post(
        "/api/tools/example_gc_window",
        headers={"Authorization": f"Bearer {daemon_app.state.session_token}"},
        json={
            "input": {"sequence": seq},
            "settings": {
                "window_size": 5,
                "step": 3,
                "circular": True,
                "precision": 5,
            },
        },
    )
    assert daemon_resp.status_code == 200
    canon_daemon = canonical_json_dumps(daemon_resp.json())

    assert canon_cli_flags == canon_cli_toml
    assert canon_cli_flags == canon_plugin_cli
    assert canon_cli_flags == canon_mcp
    assert canon_cli_flags == canon_py
    assert canon_cli_flags == canon_daemon


def test_four_layer_cli_override_precedence(tmp_path: Path) -> None:
    """Verify Defaults < Workspace TOML < `--settings` File < Direct CLI Flag Overrides."""
    ws = tmp_path / "ws"
    (ws / "configs").mkdir(parents=True)
    # Layer 2 (Workspace): sets window_size=8, step=3, precision=4
    (ws / "configs" / "example_gc_window.toml").write_text(
        "window_size = 8\nstep = 3\nprecision = 4\n",
        encoding="utf-8",
    )

    # Layer 3 (Settings file): overrides window_size=6, step=2 (keeps workspace precision=4)
    settings_file = tmp_path / "explicit.toml"
    settings_file.write_text("window_size = 6\nstep = 2\n", encoding="utf-8")

    app = create_app()
    runner = CliRunner()
    seq = "GGGGAAAACCCCGGGG"  # 16 bp

    # Layer 4 (CLI override): `--window-size 4 --circular` overrides window_size & circular,
    # while keeping step=2 from `--settings`, precision=4 from workspace, seed=0 from schema!
    res = runner.invoke(
        app,
        [
            "example-gc-window",
            "--sequence",
            seq,
            "--settings",
            str(settings_file),
            "--window-size",
            "4",
            "--circular",
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert res.exit_code == 0, res.output
    payload = json.loads(res.output)
    assert payload["effective_settings"] == {
        "circular": True,
        "deterministic": True,
        "precision": 4,
        "seed": 0,
        "step": 2,
        "window_size": 4,
    }
    assert payload["output"]["topology"] == "circular"
    assert payload["output"]["window_count"] == 8  # 16 bp / step 2

    # Compare against Python `run_tool` with the exact same 4 layers
    py_res = run_tool(
        "example_gc_window",
        {"sequence": seq},
        settings_file=settings_file,
        settings_overrides={"window_size": 4, "circular": True},
        ctx=ActionContext(workspace_root=ws, surface="python"),
    )
    assert canonical_json_dumps(payload) == canonical_json_dumps(py_res.model_dump(mode="json"))
