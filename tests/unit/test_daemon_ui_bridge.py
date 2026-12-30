"""Comprehensive unit tests for Wave 3 daemon-bridge, schema codegen, UI assets, and CLI.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import os
import subprocess
import time
from pathlib import Path
from typing import Any

import httpx2
import openai
import pytest
from fastapi.testclient import TestClient
from nuklain import ATTRIBUTION, __version__
from nuklain.agent.fred import FredAgent, load_llm_profile
from nuklain.cli.app import create_app
from nuklain.daemon.server import create_daemon_app
from nuklain.daemon.ui_assets import ensure_ui_dist, resolve_ui_dist_dir
from nuklain.history.dag import checkout_state, record_operation
from nuklain.io.nkl_json import load_nkl, save_nkl
from nuklain.model.sequence import SequenceRecord
from typer.testing import CliRunner


def _sse_bytes(*payloads: dict[str, Any]) -> bytes:
    lines = [f"data: {json.dumps(p)}\n\n" for p in payloads]
    lines.append("data: [DONE]\n\n")
    return "".join(lines).encode("utf-8")


def _make_mock_openai_client(captured: list[dict[str, Any]]) -> Any:
    def handler(request: httpx2.Request) -> httpx2.Response:
        body = json.loads(request.content.decode("utf-8"))
        captured.append(body)
        payload = _sse_bytes(
            {
                "id": "chatcmpl-bridge-1",
                "object": "chat.completion.chunk",
                "created": 1,
                "model": "gpt-4o-mini",
                "choices": [
                    {
                        "index": 0,
                        "delta": {"content": "Checkpoint verified."},
                        "finish_reason": "stop",
                    }
                ],
            }
        )
        return httpx2.Response(
            200,
            content=payload,
            headers={"content-type": "text/event-stream"},
        )

    return openai.DefaultAsyncHttpxClient(transport=httpx2.MockTransport(handler))


def test_generate_ts_schemas_emits_required_exports_and_interfaces(tmp_path: Path) -> None:
    """`generate_schemas` emits all JSON schema constants and 14+ TypeScript interfaces."""
    from scripts.generate_ts_schemas import generate_schemas

    out_path = generate_schemas(tmp_path)
    assert out_path == tmp_path / "packages" / "ui" / "src" / "generated" / "schemas.ts"
    ts_text = out_path.read_text(encoding="utf-8")

    assert ATTRIBUTION in ts_text
    for schema_const in (
        "export const ATTRIBUTION =",
        "export const SEQUENCE_RECORD_SCHEMA =",
        "export const EXECUTION_LOG_RECORD_SCHEMA =",
        "export const WORKSPACE_CONTEXT_SCHEMA =",
        "export const FIGURE_SCENE_GRAPH_SCHEMA =",
        "export const LLM_PROFILE_SCHEMA =",
    ):
        assert schema_const in ts_text

    for ts_type in (
        "export interface FeatureTS",
        "export interface PrimerTS",
        "export interface Structure3DRefTS",
        "export interface HistoryPatchTS",
        "export interface HistoryNodeTS",
        "export interface AncestorRefTS",
        "export interface CurrentStateTS",
        "export interface SequenceRecordTS",
        "export interface OpenedConstructSummaryTS",
        "export interface WorkspaceContextTS",
        "export interface ToolManifestSummaryTS",
        "export interface LLMProfileSummaryTS",
        "export type FredStreamEventTS =",
        "export interface FigureSceneGraphTS",
    ):
        assert ts_type in ts_text

    # Deterministic re-generation produces byte-identical output
    first_bytes = out_path.read_bytes()
    generate_schemas(tmp_path)
    assert out_path.read_bytes() == first_bytes


def test_ui_assets_resolve_and_build_dist_when_stale(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """`resolve_ui_dist_dir` honors `NUKLAIN_UI_DIST` and `ensure_ui_dist` builds stale bundles."""
    monkeypatch.delenv("NUKLAIN_UI_DIST", raising=False)
    assert resolve_ui_dist_dir(tmp_path) == tmp_path.resolve() / "packages" / "ui" / "dist"

    # Without build_dist.ts or dist/index.html -> returns None
    assert ensure_ui_dist(tmp_path) is None

    # Create packages/ui/src/main.ts and packages/ui/scripts/build_dist.ts
    src_dir = tmp_path / "packages" / "ui" / "src"
    src_dir.mkdir(parents=True)
    src_file = src_dir / "main.ts"
    src_file.write_text("export const ready: boolean = true;\n", encoding="utf-8")

    scripts_dir = tmp_path / "packages" / "ui" / "scripts"
    scripts_dir.mkdir(parents=True)
    build_script = scripts_dir / "build_dist.ts"
    build_script.write_text(
        'import { mkdirSync, writeFileSync } from "node:fs";\n'
        'import { join } from "node:path";\n'
        'const distDir = process.env.NUKLAIN_UI_DIST || join(process.cwd(), "packages", "ui", "dist");\n'
        "mkdirSync(join(distDir, 'assets'), { recursive: true });\n"
        "writeFileSync(join(distDir, 'index.html'), '<html><head></head><body>OK</body></html>');\n",
        encoding="utf-8",
    )

    built_dir = ensure_ui_dist(tmp_path)
    assert built_dir == tmp_path.resolve() / "packages" / "ui" / "dist"
    index_html = built_dir / "index.html"
    assert index_html.is_file()

    # Subsequent fresh call does NOT spawn node again
    called = False
    orig_run = subprocess.run

    def _spy_run(*args: Any, **kwargs: Any) -> subprocess.CompletedProcess[str]:
        nonlocal called
        called = True
        return orig_run(*args, **kwargs)

    monkeypatch.setattr("nuklain.daemon.ui_assets.subprocess.run", _spy_run)
    assert ensure_ui_dist(tmp_path) == built_dir
    assert called is False

    # Make index.html older than src_file -> triggers rebuild
    old_time = src_file.stat().st_mtime - 60.0
    os.utime(index_html, (old_time, old_time))
    assert ensure_ui_dist(tmp_path) == built_dir
    assert called is True

    # Custom NUKLAIN_UI_DIST env override
    custom_dist = tmp_path / "custom_ui_dist"
    custom_dist.mkdir()
    (custom_dist / "index.html").write_text("<html><head></head><body>Custom</body></html>", encoding="utf-8")
    monkeypatch.setenv("NUKLAIN_UI_DIST", str(custom_dist))
    assert resolve_ui_dist_dir(tmp_path) == custom_dist.resolve()
    assert ensure_ui_dist(tmp_path) == custom_dist.resolve()


def test_workspace_listing_and_open_save_reject_examples_and_traversal(tmp_path: Path) -> None:
    """Workspace listing skips `Examples/` and open/save reject `Examples/` and `..` traversal with 403."""
    rec = SequenceRecord.from_sequence("ATGCGCTAGCTA" * 5, id="nkl_syn_alpha", topology="circular")
    save_nkl(rec, tmp_path / "constructs" / "nkl_syn_alpha.nkl")
    (tmp_path / "fasta" / "nested").mkdir(parents=True)
    (tmp_path / "fasta" / "nested" / "nkl_syn_probe.fa").write_text(">p1\nATGCATGC\n", encoding="utf-8")
    # Deeper than depth 3 should be omitted
    deep = tmp_path / "d1" / "d2" / "d3" / "d4"
    deep.mkdir(parents=True)
    save_nkl(rec, deep / "too_deep.nkl")
    # Skipped directories including `Examples/` and `.nuklain/`
    save_nkl(rec, tmp_path / "Examples" / "nkl_syn_hidden.nkl")
    save_nkl(rec, tmp_path / "sub" / "examples" / "nkl_syn_hidden2.nkl")
    save_nkl(rec, tmp_path / ".nuklain" / "internal.nkl")
    save_nkl(rec, tmp_path / "dist" / "ignored.nkl")

    app = create_daemon_app(workspace_root=tmp_path)
    auth = {"Authorization": f"Bearer {app.state.session_token}"}
    client = TestClient(app)

    # Unauthenticated rejected
    assert client.get("/api/workspace/files").status_code == 401

    list_resp = client.get("/api/workspace/files", headers=auth)
    assert list_resp.status_code == 200
    paths = [item["path"] for item in list_resp.json()["files"]]
    assert paths == [
        "constructs/nkl_syn_alpha.nkl",
        "fasta/nested/nkl_syn_probe.fa",
    ]

    # Open valid workspace file
    open_ok = client.post(
        "/api/sequences/open",
        headers=auth,
        json={"path": "constructs/nkl_syn_alpha.nkl"},
    )
    assert open_ok.status_code == 200
    assert open_ok.json()["path"] == "constructs/nkl_syn_alpha.nkl"
    assert open_ok.json()["record"]["id"] == "nkl_syn_alpha"
    assert "nkl_syn_alpha" in app.state.open_records
    assert "nkl_syn_alpha" in app.state.record_paths

    # Open inline FASTA
    open_inline = client.post(
        "/api/sequences/open",
        headers=auth,
        json={"content": ">nkl_syn_inline\nGGGGAAAATTTTCCCC\n", "format": "fasta"},
    )
    assert open_inline.status_code == 200
    assert open_inline.json()["path"] is None
    assert open_inline.json()["record"]["id"] == "nkl_syn_inline"

    # Reject Examples/ and traversal on open and save with 403
    for bad_path in (
        "Examples/nkl_syn_hidden.nkl",
        "sub/examples/nkl_syn_hidden2.nkl",
        "../outside.nkl",
        "/etc/passwd",
    ):
        r_open = client.post("/api/sequences/open", headers=auth, json={"path": bad_path})
        assert r_open.status_code == 403, f"open should reject {bad_path}"
        r_save = client.post(
            "/api/sequences/save",
            headers=auth,
            json={"record": open_ok.json()["record"], "path": bad_path},
        )
        assert r_save.status_code == 403, f"save should reject {bad_path}"

    # Save valid file inside workspace
    save_ok = client.post(
        "/api/sequences/save",
        headers=auth,
        json={"record": open_ok.json()["record"], "path": "saved/nkl_syn_saved.nkl"},
    )
    assert save_ok.status_code == 200
    assert save_ok.json()["path"] == "saved/nkl_syn_saved.nkl"
    assert (tmp_path / "saved" / "nkl_syn_saved.nkl").is_file()


def test_demo_sequence_and_fast_history_checkout(tmp_path: Path) -> None:
    """`/api/sequences/demo` returns 5,400 bp construct + 240 3D residues + 2 HistoryNodes; checkout < 5 ms."""
    app = create_daemon_app(workspace_root=tmp_path)
    auth = {"Authorization": f"Bearer {app.state.session_token}"}
    client = TestClient(app)

    demo_resp = client.post("/api/sequences/demo", headers=auth)
    assert demo_resp.status_code == 200
    payload = demo_resp.json()
    rec_json = payload["record"]
    residues_3d = payload["residues_3d"]

    rec = SequenceRecord.model_validate(rec_json)
    assert rec.id == "nkl_syn_workbench"
    assert rec.name == "nkl_syn_workbench"
    assert rec.topology == "circular"
    assert rec.current.length == 5400

    feat_by_id = {f.id: f for f in rec.current.features}
    assert {
        "syn_promoter_1",
        "syn_rbs_1",
        "syn_tag_n",
        "syn_orf_reporter",
        "syn_reg_origin",
        "syn_term_1",
        "syn_ori_col",
    } <= set(feat_by_id)
    assert feat_by_id["syn_orf_reporter"].start == 600
    assert feat_by_id["syn_orf_reporter"].end == 1320
    assert feat_by_id["syn_reg_origin"].start == 5150
    assert feat_by_id["syn_reg_origin"].end == 180

    primer_ids = {p.id for p in rec.current.primers}
    assert {"syn_fwd_1", "syn_rev_1"} <= primer_ids

    assert len(rec.current.structures_3d) == 1
    sref = rec.current.structures_3d[0]
    assert sref.id == "struct_syn_1"
    assert sref.source == "synthetic_ca"
    assert sref.chain == "A"
    assert sref.dna_start == 600
    assert sref.dna_end == 1320
    assert sref.residue_offset == 1

    assert len(residues_3d) == 240
    assert residues_3d[0]["resSeq"] == 1
    assert residues_3d[0]["resName"] == "MET"
    assert residues_3d[0]["chain"] == "A"
    assert all({"x", "y", "z", "resSeq", "resName", "chain"} <= set(r) for r in residues_3d)

    assert len(rec.history) == 2
    assert rec.head_op == "op_0002"

    # Measure direct checkout latency (< 5 ms) and HTTP checkout response
    t0 = time.perf_counter()
    direct_op1 = checkout_state(rec, "op_0001")
    direct_ms = (time.perf_counter() - t0) * 1000.0
    assert direct_ms < 5.0
    assert direct_op1.head_op == "op_0001"
    assert "syn_tag_n" not in {f.id for f in direct_op1.current.features}

    t1 = time.perf_counter()
    co_resp = client.post(
        "/api/history/checkout",
        headers=auth,
        json={"record": rec_json, "target_op_id": "op_0001"},
    )
    http_ms = (time.perf_counter() - t1) * 1000.0
    assert co_resp.status_code == 200
    assert http_ms < 50.0
    checked_rec = SequenceRecord.model_validate(co_resp.json()["record"])
    assert checked_rec.head_op == "op_0001"
    assert "syn_tag_n" not in {f.id for f in checked_rec.current.features}

    # Checkout to root (None) also works cleanly
    co_root = client.post(
        "/api/history/checkout",
        headers=auth,
        json={"record": co_resp.json()["record"], "target_op_id": None},
    )
    assert co_root.status_code == 200
    root_rec = SequenceRecord.model_validate(co_root.json()["record"])
    assert root_rec.head_op is None
    assert root_rec.current.sha256 != rec.current.sha256


def test_fred_profiles_and_ws_auto_checkpoint_http_revert(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """`/api/fred/profiles` hides secrets; WS prompt auto-checkpoints and `/api/fred/revert` restores `.nkl`."""
    secret_sentinel = "sk-super-secret-do-not-leak-12345"
    monkeypatch.setenv("OPENAI_API_KEY", secret_sentinel)
    monkeypatch.delenv("NUKLAIN_API_KEY", raising=False)

    captured: list[dict[str, Any]] = []

    def _factory(**kwargs: Any) -> FredAgent:
        return FredAgent(
            profile=load_llm_profile("openai"),
            http_client=_make_mock_openai_client(captured),
            api_key=secret_sentinel,
            **kwargs,
        )

    construct = SequenceRecord.from_sequence("GGGGCCCCAAAA", id="nkl_syn_cp", topology="circular")
    nkl_path = save_nkl(construct, tmp_path / "nkl_syn_cp.nkl")

    app = create_daemon_app(workspace_root=tmp_path, fred_agent_factory=_factory)
    token = app.state.session_token
    auth = {"Authorization": f"Bearer {token}"}
    client = TestClient(app)

    # Profiles endpoint exposes metadata + has_api_key without any secret string
    prof_resp = client.get("/api/fred/profiles", headers=auth)
    assert prof_resp.status_code == 200
    assert secret_sentinel not in prof_resp.text
    prof_data = prof_resp.json()
    assert prof_data["active_profile"] == "openai"
    profiles_by_name = {p["name"]: p for p in prof_data["profiles"]}
    assert profiles_by_name["openai"]["has_api_key"] is True
    assert set(profiles_by_name["openai"]) == {
        "name",
        "base_url",
        "model",
        "temperature",
        "max_tokens",
        "max_steps",
        "has_api_key",
    }

    # Switch profile via HTTP and back via WS
    sw_resp = client.post("/api/fred/profile", headers=auth, json={"profile": "local_openai_compat"})
    assert sw_resp.status_code == 200
    assert sw_resp.json()["active_profile"] == "local_openai_compat"

    # Open the .nkl file via HTTP so daemon tracks it in open_records + record_paths
    open_resp = client.post("/api/sequences/open", headers=auth, json={"path": "nkl_syn_cp.nkl"})
    assert open_resp.status_code == 200

    # WS set_profile back to openai and prompt with auto_checkpoint
    ws_events: list[dict[str, Any]] = []
    with client.websocket_connect(f"/ws/fred?token={token}") as ws:
        ws.send_json({"type": "set_profile", "profile": "openai"})
        prof_msg = ws.receive_json()
        assert prof_msg["type"] == "profile_set"
        assert prof_msg["profile"] == "openai"

        ws.send_json({"type": "prompt", "prompt": "Inspect nkl_syn_cp"})
        while True:
            msg = ws.receive_json()
            ws_events.append(msg)
            if msg["type"] in {"assistant_done", "error"}:
                break

    done_msg = ws_events[-1]
    assert done_msg["type"] == "assistant_done"
    cp_id = done_msg["checkpoint_id"]
    assert isinstance(cp_id, str) and cp_id.startswith("cp_")

    # Mutate the .nkl file on disk via real History DAG op
    mutated = record_operation(
        construct,
        tool="seq_edit",
        actor="agent",
        fwd=[{"ins": [0, "TTTT"]}],
    )
    save_nkl(mutated, nkl_path)
    assert load_nkl(nkl_path).sequence_str() == "TTTTGGGGCCCCAAAA"

    # Revert via HTTP /api/fred/revert restores both disk .nkl and in-memory open_records
    rev_resp = client.post("/api/fred/revert", headers=auth, json={"checkpoint_id": cp_id})
    assert rev_resp.status_code == 200
    restored = rev_resp.json()["restored"]
    assert len(restored) == 1
    assert restored[0]["id"] == "nkl_syn_cp"
    assert load_nkl(nkl_path).sequence_str() == "GGGGCCCCAAAA"
    assert app.state.open_records["nkl_syn_cp"].sequence_str() == "GGGGCCCCAAAA"

    # Manual HTTP checkpoint + WS revert also interoperate
    cp2_resp = client.post("/api/fred/checkpoint", headers=auth, json={})
    assert cp2_resp.status_code == 200
    cp2_id = cp2_resp.json()["checkpoint_id"]
    save_nkl(mutated, nkl_path)
    with client.websocket_connect(f"/ws/fred?token={token}") as ws:
        ws.send_json({"type": "revert", "checkpoint_id": cp2_id})
        rev_ws = ws.receive_json()
        assert rev_ws["type"] == "reverted"
        assert len(rev_ws["restored"]) == 1
    assert load_nkl(nkl_path).sequence_str() == "GGGGCCCCAAAA"


def test_static_ui_bootstrap_token_and_asset_safety(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """`GET /` injects bootstrap token only when allowed, sets `Cache-Control: no-store`, and serves safe assets."""
    dist_dir = tmp_path / "ui_dist"
    (dist_dir / "assets").mkdir(parents=True)
    (dist_dir / "index.html").write_text(
        "<!doctype html><html><head><title>Test UI</title></head><body>App</body></html>",
        encoding="utf-8",
    )
    (dist_dir / "assets" / "app.js").write_text("console.log('ok');", encoding="utf-8")
    (dist_dir / "assets" / "style.css").write_text("body { margin: 0; }", encoding="utf-8")
    (dist_dir / "assets" / "logo.svg").write_text("<svg xmlns='http://www.w3.org/2000/svg'></svg>", encoding="utf-8")
    monkeypatch.setenv("NUKLAIN_UI_DIST", str(dist_dir))

    # 1. Default bootstrap_browser_token=False does NOT leak token without ?token=
    app_no_boot = create_daemon_app(workspace_root=tmp_path, bootstrap_browser_token=False)
    token1 = app_no_boot.state.session_token
    client1 = TestClient(app_no_boot)

    idx_plain = client1.get("/")
    assert idx_plain.status_code == 200
    assert "__NUKLAIN_BOOTSTRAP__" not in idx_plain.text
    assert token1 not in idx_plain.text

    # Invalid ?token= also does NOT leak token
    idx_bad = client1.get("/?token=wrong-token")
    assert idx_bad.status_code == 200
    assert "__NUKLAIN_BOOTSTRAP__" not in idx_bad.text
    assert token1 not in idx_bad.text

    # Valid ?token= injects bootstrap payload with no-store
    idx_tok = client1.get(f"/?token={token1}")
    assert idx_tok.status_code == 200
    assert idx_tok.headers.get("cache-control") == "no-store"
    assert "__NUKLAIN_BOOTSTRAP__" in idx_tok.text
    assert token1 in idx_tok.text
    assert __version__ in idx_tok.text

    # 2. bootstrap_browser_token=True injects bootstrap payload + Cache-Control: no-store
    app_boot = create_daemon_app(workspace_root=tmp_path, bootstrap_browser_token=True)
    token2 = app_boot.state.session_token
    client2 = TestClient(app_boot)

    idx_boot = client2.get("/")
    assert idx_boot.status_code == 200
    assert idx_boot.headers.get("cache-control") == "no-store"
    assert "__NUKLAIN_BOOTSTRAP__" in idx_boot.text
    assert token2 in idx_boot.text

    # Assets served with proper media types and traversal blocked
    js_res = client2.get("/assets/app.js")
    assert js_res.status_code == 200
    assert js_res.headers["content-type"].startswith("application/javascript")

    css_res = client2.get("/assets/style.css")
    assert css_res.status_code == 200
    assert css_res.headers["content-type"].startswith("text/css")

    svg_res = client2.get("/assets/logo.svg")
    assert svg_res.status_code == 200
    assert svg_res.headers["content-type"].startswith("image/svg+xml")

    assert client2.get("/assets/%2e%2e/index.html").status_code in {403, 404}
    assert client2.get("/assets/missing.js").status_code == 404

    # 3. Fallback HTML when dist/index.html is absent includes ATTRIBUTION
    monkeypatch.setenv("NUKLAIN_UI_DIST", str(tmp_path / "missing_dist"))
    fallback_res = client2.get("/")
    assert fallback_res.status_code == 200
    assert ATTRIBUTION in fallback_res.text
    assert "__NUKLAIN_BOOTSTRAP__" in fallback_res.text
    assert fallback_res.headers.get("cache-control") == "no-store"


def test_cli_ui_no_server_output(tmp_path: Path) -> None:
    """`nkl ui --no-server` echoes expected UI and health URLs."""
    runner = CliRunner()
    app = create_app()
    res = runner.invoke(
        app,
        ["ui", "--no-server", "--host", "127.0.0.1", "--port", "9876", "--workspace", str(tmp_path)],
    )
    assert res.exit_code == 0, res.output
    expected = (
        f"NuklAIn UI sidecar target: http://127.0.0.1:9876/ "
        f"(health: http://127.0.0.1:9876/api/health, workspace={tmp_path.resolve()})"
    )
    assert expected in res.output
