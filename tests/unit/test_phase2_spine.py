"""Comprehensive Wave 4 Phase 2 tests for Daemon API v4, CLI, MCP, Fred streaming, and TS schemas.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import base64
import gzip
import json
import time
from pathlib import Path
from typing import Any

import httpx2
import openai
import pytest
from fastapi.testclient import TestClient
from mcp.server.mcpserver.exceptions import ResourceError
from nuklain import ATTRIBUTION
from nuklain.agent.fred import (
    AssistantDoneEvent,
    FredAgent,
    JournalTxEvent,
    ReasoningDeltaEvent,
    UICommandEvent,
    UISettingsUpdatedEvent,
    load_llm_profile,
)
from nuklain.cli.app import create_app
from nuklain.daemon.server import create_daemon_app
from nuklain.identity import find_repo_root
from nuklain.io.dispatch import dumps_nkl
from nuklain.journal import ChangeJournal
from nuklain.mcp.server import create_mcp_server
from nuklain.model.sequence import SequenceRecord
from nuklain.registry.loader import ToolRegistry
from typer.testing import CliRunner

from scripts.generate_ts_schemas import generate_schemas


def _sse_bytes(*payloads: dict[str, Any]) -> bytes:
    lines = [f"data: {json.dumps(p)}\n\n" for p in payloads]
    lines.append("data: [DONE]\n\n")
    return "".join(lines).encode("utf-8")


def _synthetic_plasmid(seq_id: str = "nkl_syn_vec_01") -> SequenceRecord:
    base = (
        "TTGACAATTAATCATCGGCTCGTATAATGTGTGGAATTGTGAGCGGATAACAATTTCACACAGGAAACAGCT"
        "ATGGCGAGCAAAGGTGAACTGTTCACTGGTGTGGTTCCGATTCTGGTGGAACTGGATGGCGATGTGAACGGT"
        "CACAAATTCAGCGTGCGTGGCGAAGGTGAAGGCGATGCGACCAACGGCAAACTGACCCTGAAATTCATCTGC"
        "ACCACCGGCAAACTGCCGGTGCCGTGGCCGACCCTGGTGACCACCCTGACCTACGGCGTGCAGTGCTTTAGC"
        "CGTTACCCGGATCATATGAAACGCCATGACTTCTTCAAAAGCGCCATGCCGGAAGGTTACGTGCAGGAACGT"
        "ACCATCAGCTTCAAGGATGATGGCACCTACAAGACCCGTGCTGAAGTTAAGTTTGAAGGCGATACCCTGGTT"
        "AACCGCATCGAACTGAAAGGCATTGATTTCAAAGAAGATGGCAACATTCTGGGCCACAAGCTCGAGTACAAC"
        "TTCAACAGCCATAACGTTTATATTACCGCAGATAAGCAGAAAAATGGCATCAAAGCCAACTTCAAGATCCGT"
        "CATAACGTGGAGGATGGCAGCGTGCAGTTAGCCGACCATTATCAGCAGAACACCCCGATTGGCGATGGTCCG"
        "GTGCTGCTGCCGGATAACCATTACCTGAGCACCCAGAGCGTTCTGAGCAAAGATCCGAACGAAAAGCGTGAT"
        "CACATGGTGCTGCTGGAGTTTGTGACCGCTGCTGGTATTACCCACGGTATGGATGAACTGTACAAATAATGA"
    )
    return SequenceRecord.from_sequence(base, id=seq_id, name="Synthetic_Reporter", topology="circular")


def test_daemon_base64_uploads_and_import_isolation(tmp_path: Path) -> None:
    """`/api/sequences/open` and `/api/constructs/import` decode FASTA and binary `.nkl.gz` cleanly."""
    app = create_daemon_app(workspace_root=tmp_path)
    auth = {"Authorization": f"Bearer {app.state.session_token}"}
    client = TestClient(app)

    fasta_b64 = base64.b64encode(b">nkl_syn_b64\nATGGCTAGCAAAGGTGAA\n").decode("ascii")
    res_fa = client.post(
        "/api/sequences/open",
        headers=auth,
        json={"content_base64": fasta_b64, "filename": "nkl_syn_b64.fa"},
    )
    assert res_fa.status_code == 200, res_fa.text
    assert res_fa.json()["path"] is None
    assert res_fa.json()["record"]["id"] == "nkl_syn_b64"
    assert "nkl_syn_b64" in app.state.open_records

    rec = _synthetic_plasmid("nkl_syn_gz_01")
    gz_bytes = gzip.compress(dumps_nkl(rec).encode("utf-8"))
    gz_b64 = base64.b64encode(gz_bytes).decode("ascii")
    res_gz = client.post(
        "/api/constructs/import",
        headers=auth,
        json={"content_base64": gz_b64, "filename": "nkl_syn_gz_01.nkl.gz"},
    )
    assert res_gz.status_code == 200, res_gz.text
    assert res_gz.json()["record"]["id"] == "nkl_syn_gz_01"
    assert res_gz.json()["record"]["current"]["length"] == len(rec.sequence_str())

    # Examples/ filenames must be rejected with 403
    bad_res = client.post(
        "/api/constructs/import",
        headers=auth,
        json={"content_base64": fasta_b64, "filename": "Examples/forbidden.fa"},
    )
    assert bad_res.status_code == 403


def test_daemon_ui_settings_commands_docs_wizards_and_journal_revert(tmp_path: Path) -> None:
    """Wave 4 REST routes control workspace-isolated TOML UI settings, wizards, docs, and Journal Undo."""
    repo_root = find_repo_root()
    assert repo_root is not None
    repo_settings_before = (repo_root / "configs" / "ui_settings.toml").read_text(encoding="utf-8")

    app = create_daemon_app(workspace_root=tmp_path)
    auth = {"Authorization": f"Bearer {app.state.session_token}"}
    client = TestClient(app)

    # 1. UI Settings GET / PATCH / Validation / Reset (must NOT touch repo configs/)
    get_cfg = client.get("/api/ui/settings", headers=auth)
    assert get_cfg.status_code == 200
    assert get_cfg.json()["settings"]["sequence_view"]["translation_mode"] == "cds_only"

    patch_cfg = client.patch(
        "/api/ui/settings",
        headers=auth,
        json={"layout": {"fred_dock_width_px": 510}, "sequence_view": {"bases_per_row": 80}},
    )
    assert patch_cfg.status_code == 200, patch_cfg.text
    assert patch_cfg.json()["settings"]["layout"]["fred_dock_width_px"] == 510
    assert patch_cfg.json()["settings"]["sequence_view"]["bases_per_row"] == 80
    assert (tmp_path / "configs" / "ui_settings.toml").is_file()
    assert (repo_root / "configs" / "ui_settings.toml").read_text(encoding="utf-8") == repo_settings_before

    bad_cfg = client.patch(
        "/api/ui/settings",
        headers=auth,
        json={"sequence_view": {"bases_per_row": True}},
    )
    assert bad_cfg.status_code == 422

    # Revert via ChangeJournal REST endpoint restores original workspace ui_settings.toml
    journal_list = client.get("/api/journal", headers=auth)
    assert journal_list.status_code == 200
    entries = journal_list.json()["entries"]
    assert entries
    tx_settings = entries[0]["tx_id"]

    rev_resp = client.post(f"/api/journal/{tx_settings}/revert", headers=auth)
    assert rev_resp.status_code == 200, rev_resp.text
    assert rev_resp.json()["entry"]["status"] == "reverted"
    assert rev_resp.json()["ui_settings"]["layout"]["fred_dock_width_px"] != 510

    reset_cfg = client.post("/api/ui/settings/reset", headers=auth)
    assert reset_cfg.status_code == 200
    assert reset_cfg.json()["settings"]["sequence_view"]["translation_mode"] == "cds_only"

    # 2. `/api/ui/command` dispatches ui_control cleanly
    cmd_res = client.post(
        "/api/ui/command",
        headers=auth,
        json={"action": "open_wizard", "wizard_id": "pcr_primer"},
    )
    assert cmd_res.status_code == 200, cmd_res.text
    assert cmd_res.json()["output"]["ui_command"]["action"] == "open_wizard"
    assert cmd_res.json()["output"]["ui_command"]["wizard_id"] == "pcr_primer"

    # 3. Wizards discovery, settings patch, preview & run resolving in-memory construct
    rec = _synthetic_plasmid("nkl_syn_wiz_mem")
    app.state.open_records[rec.id] = rec
    app.state.active_construct_id = rec.id

    wiz_list = client.get("/api/wizards", headers=auth)
    assert wiz_list.status_code == 200
    wiz_ids = {w["wizard_id"] for w in wiz_list.json()["wizards"]}
    assert {
        "pcr_primer",
        "restriction_ligation",
        "gibson_hifi",
        "golden_gate_moclo",
        "mutagenesis_3d",
        "crispr_hdr",
        "sequence_verification",
        "high_throughput_campaign",
    } <= wiz_ids

    wiz_detail = client.get("/api/wizards/pcr_primer", headers=auth)
    assert wiz_detail.status_code == 200
    assert "PCR" in wiz_detail.json()["manifest"]["title"]
    assert "readme_markdown" in wiz_detail.json()

    wiz_patch = client.patch(
        "/api/wizards/pcr_primer/settings",
        headers=auth,
        json={"target_tm": 63.0},
    )
    assert wiz_patch.status_code == 200, wiz_patch.text
    assert wiz_patch.json()["settings"]["target_tm"] == 63.0
    assert (tmp_path / "configs" / "wizards" / "pcr_primer" / "settings.toml").is_file()

    wiz_prev = client.post(
        "/api/wizards/pcr_primer/preview",
        headers=auth,
        json={"inputs": {"construct_id": "nkl_syn_wiz_mem", "target_start": 60, "target_end": 420}},
    )
    assert wiz_prev.status_code == 200, wiz_prev.text
    assert wiz_prev.json()["status"] in {"ok", "warning"}

    wiz_run = client.post(
        "/api/wizards/pcr_primer/run",
        headers=auth,
        json={"inputs": {"construct_id": "nkl_syn_wiz_mem", "target_start": 60, "target_end": 420}},
    )
    assert wiz_run.status_code == 200, wiz_run.text
    run_payload = wiz_run.json()
    assert run_payload["status"] in {"ok", "warning"}
    assert len(run_payload["constructs"]) >= 1
    assert run_payload["tx_id"]

    # Revert wizard tx clears persisted wizard output & settings if targeted
    assert client.post(f"/api/journal/{wiz_patch.json()['tx_id']}/revert", headers=auth).status_code == 200

    # 4. Docs index & page
    docs_idx = client.get("/api/docs/index", headers=auth)
    assert docs_idx.status_code == 200
    doc_ids = {item["id"] for item in docs_idx.json()["items"]}
    assert {"guide:quickstart", "wizard:pcr_primer", "tool:logs"} <= doc_ids

    doc_page = client.get("/api/docs/page", headers=auth, params={"id": "wizard:pcr_primer"})
    assert doc_page.status_code == 200
    assert len(doc_page.json()["markdown"]) > 20
    assert client.get("/api/docs/page", headers=auth, params={"id": "missing:page"}).status_code == 404


def test_ws_fred_sync_state_live_config_watch_and_events(tmp_path: Path) -> None:
    """`/api/fred/ws` & `/ws/fred` handle `sync_state`, stream rich Fred events, and hot-reload TOML edits."""
    (tmp_path / "configs").mkdir(parents=True)
    settings_path = tmp_path / "configs" / "ui_settings.toml"
    settings_path.write_text(
        '[layout]\nfred_dock_width_px = 380\n',
        encoding="utf-8",
    )

    class _FakeStreamingFred:
        profile = load_llm_profile("local_openai_compat")

        def reset(self) -> None:
            return None

        def checkpoint(self, targets: Any = None) -> str:
            return "cp_fake"

        def revert(self, cp_id: str | None = None, current_records: Any = None) -> list[SequenceRecord]:
            return []

        async def stream_turn(self, prompt: str, **kwargs: Any) -> Any:
            yield ReasoningDeltaEvent(text="Inspecting active plasmid...", step=1)
            yield UICommandEvent(command={"action": "open_pane", "pane": "gel"}, step=1)
            yield UISettingsUpdatedEvent(settings={"layout": {"fred_dock_width_px": 410}}, step=1)
            yield JournalTxEvent(tx_id="tx_ws_01", summary="Applied pane command", actor="fred")
            yield AssistantDoneEvent(
                content="Opened gel pane cleanly.",
                steps=1,
                tool_calls_count=1,
                tx_id="tx_ws_01",
            )

    app = create_daemon_app(
        workspace_root=tmp_path,
        fred_agent_factory=lambda **kw: _FakeStreamingFred(),  # type: ignore[arg-type,return-value]
    )
    client = TestClient(app)
    token = app.state.session_token
    rec = _synthetic_plasmid("nkl_syn_ws_01")

    with client.websocket_connect(f"/api/fred/ws?token={token}") as ws:
        ws.send_json(
            {
                "type": "sync_state",
                "replace": True,
                "active_construct_id": rec.id,
                "open_records": [rec.model_dump(mode="json", by_alias=True)],
                "context": {"active_construct_id": rec.id, "selection": [10, 50]},
            }
        )
        ack = ws.receive_json()
        assert ack == {"type": "sync_ack", "open_construct_ids": ["nkl_syn_ws_01"]}
        assert app.state.active_construct_id == "nkl_syn_ws_01"

        # Stream prompt events
        ws.send_json({"type": "prompt", "prompt": "Open gel"})
        ev_types: list[str] = []
        while True:
            ev = ws.receive_json()
            ev_types.append(ev["type"])
            if ev["type"] == "assistant_done":
                break
        assert ev_types == [
            "reasoning_delta",
            "ui_command",
            "ui_settings_updated",
            "journal_tx",
            "assistant_done",
        ]

        # Modify ui_settings.toml directly on disk and assert live watcher pushes `ui_settings_updated`
        settings_path.write_text(
            '[layout]\nfred_dock_width_px = 465\n',
            encoding="utf-8",
        )
        deadline = time.monotonic() + 3.0
        pushed: dict[str, Any] | None = None
        while time.monotonic() < deadline:
            msg = ws.receive_json()
            if msg.get("type") == "ui_settings_updated":
                pushed = msg
                break
        assert pushed is not None
        assert pushed["settings"]["layout"]["fred_dock_width_px"] == 465


def test_cli_wizard_journal_fred_undo_and_mcp_resources(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """`nkl wizard`, `nkl journal`, `nkl fred --undo-last`, and MCP `nuklain://wizards/*` + `ui/settings` work end-to-end."""
    runner = CliRunner(env={"COLUMNS": "200"})
    app = create_app()

    # 1. `nkl wizard check` and `list` and `describe` and `run`
    wcheck = runner.invoke(app, ["wizard", "check", "--json"])
    assert wcheck.exit_code == 0, wcheck.output
    check_payload = json.loads(wcheck.output)
    assert check_payload["ok"] is True
    assert check_payload["wizard_count"] >= 8

    wlist = runner.invoke(app, ["wizard", "list", "--json"])
    assert wlist.exit_code == 0
    assert len(json.loads(wlist.output)["wizards"]) >= 8

    wdesc = runner.invoke(app, ["wizard", "describe", "pcr_primer", "--json"])
    assert wdesc.exit_code == 0
    assert json.loads(wdesc.output)["manifest"]["wizard_id"] == "pcr_primer"

    rec = _synthetic_plasmid("nkl_syn_cli_01")
    inputs_json = json.dumps({"template": rec.model_dump(mode="json", by_alias=True), "target_start": 60, "target_end": 420})
    wrun = runner.invoke(
        app,
        ["wizard", "run", "pcr_primer", "--inputs", inputs_json, "--workspace", str(tmp_path), "--json"],
    )
    assert wrun.exit_code == 0, wrun.output
    wrun_data = json.loads(wrun.output)
    assert wrun_data["wizard_id"] == "pcr_primer"
    assert wrun_data["tx_id"]

    # 2. `nkl journal list` & `nkl journal undo`
    jlist = runner.invoke(app, ["journal", "list", "--workspace", str(tmp_path), "--json"])
    assert jlist.exit_code == 0
    assert jlist.json if hasattr(jlist, "json") else json.loads(jlist.output)["count"] >= 1

    # 3. `nkl fred "<prompt>"` creating file via workspace_ops + `nkl fred --undo-last`
    call_idx = {"n": 0}

    def handler(_request: httpx2.Request) -> httpx2.Response:
        call_idx["n"] += 1
        if call_idx["n"] == 1:
            args = json.dumps(
                {
                    "input": {
                        "action": "write_file",
                        "path": "notes/cli_fred_note.md",
                        "content": "# CLI Fred\nVerified!\n",
                        "summary": "Write CLI Fred note",
                    }
                }
            )
            payload = _sse_bytes(
                {
                    "id": "cmp1",
                    "object": "chat.completion.chunk",
                    "created": 1,
                    "model": "qwen-test",
                    "choices": [
                        {
                            "index": 0,
                            "delta": {
                                "reasoning_content": "Writing workspace file...",
                                "tool_calls": [
                                    {
                                        "index": 0,
                                        "id": "tc_1",
                                        "type": "function",
                                        "function": {"name": "workspace_ops", "arguments": args},
                                    }
                                ],
                            },
                            "finish_reason": "tool_calls",
                        }
                    ],
                }
            )
        else:
            payload = _sse_bytes(
                {
                    "id": "cmp2",
                    "object": "chat.completion.chunk",
                    "created": 2,
                    "model": "qwen-test",
                    "choices": [
                        {
                            "index": 0,
                            "delta": {"content": "Wrote `notes/cli_fred_note.md`."},
                            "finish_reason": "stop",
                        }
                    ],
                }
            )
        return httpx2.Response(200, content=payload, headers={"content-type": "text/event-stream"})

    orig_fred_init = FredAgent.__init__

    def _patched_init(self: FredAgent, *args: Any, **kwargs: Any) -> None:
        kwargs["http_client"] = openai.DefaultAsyncHttpxClient(transport=httpx2.MockTransport(handler))
        kwargs["api_key"] = "sk-cli-mock"
        orig_fred_init(self, *args, **kwargs)

    monkeypatch.setattr(FredAgent, "__init__", _patched_init)

    fred_run = runner.invoke(
        app,
        ["fred", "Write CLI note", "--workspace", str(tmp_path), "--once"],
    )
    assert fred_run.exit_code == 0, fred_run.output
    assert "[thinking]" in fred_run.output
    assert "Wrote `notes/cli_fred_note.md`." in fred_run.output
    assert "[journal tx=" in fred_run.output
    assert (tmp_path / "notes" / "cli_fred_note.md").is_file()

    undo_res = runner.invoke(
        app,
        ["fred", "--undo-last", "--workspace", str(tmp_path), "--json"],
    )
    assert undo_res.exit_code == 0, undo_res.output
    assert json.loads(undo_res.output)["entry"]["status"] == "reverted"
    assert not (tmp_path / "notes" / "cli_fred_note.md").exists()

    # Also test `nkl journal undo` directly after writing another journaled file
    journal = ChangeJournal(tmp_path)
    tx2 = journal.begin_transaction(actor="cli", summary="Temp note")
    note2 = tmp_path / "temp2.txt"
    note2.write_text("temp2\n", encoding="utf-8")
    journal.record_file_change(tx2, note2, None, b"temp2\n", kind="file_write")
    journal.commit(tx2)
    jundo = runner.invoke(app, ["journal", "undo", tx2, "--workspace", str(tmp_path), "--json"])
    assert jundo.exit_code == 0, jundo.output
    assert not note2.exists()


@pytest.mark.asyncio
async def test_mcp_wizard_and_ui_settings_resources(tmp_path: Path) -> None:
    """MCP server exposes `nuklain://ui/settings`, `nuklain://wizards`, and `nuklain://wizards/{id}`."""
    server = create_mcp_server(ToolRegistry.discover(), workspace_root=tmp_path)
    resources = await server.list_resources()
    uris = {str(r.uri) for r in resources}
    assert {"nuklain://ui/settings", "nuklain://wizards"} <= uris

    ui_cfg = json.loads(str(list(await server.read_resource("nuklain://ui/settings"))[0].content))
    assert ui_cfg["sequence_view"]["translation_mode"] == "cds_only"

    wiz_list = json.loads(str(list(await server.read_resource("nuklain://wizards"))[0].content))
    assert any(w["wizard_id"] == "pcr_primer" for w in wiz_list["wizards"])

    pcr_def = json.loads(str(list(await server.read_resource("nuklain://wizards/pcr_primer"))[0].content))
    assert pcr_def["manifest"]["wizard_id"] == "pcr_primer"
    assert "readme_markdown" in pcr_def

    with pytest.raises(ResourceError):
        await server.read_resource("nuklain://wizards/no_such_wizard")


def test_ts_schema_codegen_includes_wave4_interfaces(tmp_path: Path) -> None:
    """`generate_schemas` exports Wave 4 UI config, wizard, journal, and Fred event TS contracts."""
    out_path = generate_schemas(tmp_path)
    ts_text = out_path.read_text(encoding="utf-8")
    assert ATTRIBUTION in ts_text
    for expected in (
        "export interface UiConfigBundleTS",
        "export interface WizardManifestTS",
        "export interface WizardDefinitionTS",
        "export interface WizardRunResultTS",
        "export interface JournalEntryTS",
        "export interface ReasoningDeltaEventTS",
        "export interface UICommandEventTS",
        "export interface UISettingsUpdatedEventTS",
        "export interface JournalTxEventTS",
        "export const UI_CONFIG_BUNDLE_SCHEMA =",
        "export const WIZARD_MANIFEST_SCHEMA =",
        "export const WIZARD_RUN_RESULT_SCHEMA =",
        "export const JOURNAL_ENTRY_SCHEMA =",
    ):
        assert expected in ts_text
