"""Wave 5 End-to-End Biologist & Agentic Workbench Tests (`B11`–`B15`).

Offline deterministic E2E test suite verifying:
  - B11: Whole-genome / multi-ORF library pilot -> batch scale -> plate QC -> ChangeJournal revert
  - B12: Live MCP `--attach-ui` bridge, name/active construct resolution, and `ui_control` WS sync
  - B13: Declarative `.md` agent registry, `/api/agents/select` switcher, `openai_compat`, `direct` CLI, & `bwrap` argv
  - B14: Out-of-band `POST /api/fred/stop` turn cancellation & delta `construct_hashes` sync (`HTTP` + `WS`)
  - B15: Multi-parent Gibson pedigree DAG, wet-lab protocol export (Markdown + HTML), and `run_visual_audit_cycle`

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import asyncio
import contextlib
import json
import random
import socket
import sys
import threading
import time
from collections.abc import AsyncIterator
from pathlib import Path
from typing import Any

import httpx
import uvicorn
from fastapi.testclient import TestClient

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from nuklain import ATTRIBUTION  # noqa: E402
from nuklain.agent.fred import FredAgent, LLMProfile  # noqa: E402
from nuklain.agents import AgentRegistry, CliAgentRunner  # noqa: E402
from nuklain.daemon.server import create_daemon_app  # noqa: E402
from nuklain.journal.ledger import ChangeJournal  # noqa: E402
from nuklain.mcp.server import create_mcp_server, discover_daemon_connection  # noqa: E402
from nuklain.model import Feature, Primer, SequenceRecord  # noqa: E402
from nuklain.registry.loader import get_default_registry  # noqa: E402
from nuklain.registry.recorder import ExecutionRecorder  # noqa: E402
from nuklain.registry.spec import ActionContext  # noqa: E402

from scripts.ui_visual_cycle import run_visual_audit_cycle  # noqa: E402


def _make_clean_dna(length: int, seed: int) -> str:
    """Generate deterministic DNA free of EcoRI/BsaI/BsmBI/BbsI sites."""
    rng = random.Random(seed)
    bases = ("A", "C", "G", "T")
    forbidden = ("GAATTC", "GGTCTC", "GAGACC", "CGTCTC", "GAGACG", "GAAGAC", "GTCTTC")
    seq_chars = [rng.choice(bases) for _ in range(length)]
    seq = "".join(seq_chars)
    for motif in forbidden:
        while motif in seq:
            idx = seq.index(motif)
            mutated = list(seq)
            mutated[idx + 2] = "A" if mutated[idx + 2] != "A" else "C"
            seq = "".join(mutated)
    return seq


def _build_multi_orf_genome_and_vector() -> tuple[SequenceRecord, SequenceRecord]:
    """Create a synthetic multi-CDS genome (28 ORFs) and circular EcoRI destination vector."""
    chunks: list[str] = []
    features: list[Feature] = []
    cursor = 0

    spacer0 = _make_clean_dna(90, seed=100)
    chunks.append(spacer0)
    cursor += len(spacer0)

    for idx in range(1, 29):
        # 240 bp non-repeating ORF: ATG + 78 internal sense codons + TAA
        core = _make_clean_dna(234, seed=1000 + idx)
        # Ensure zero internal in-frame stop codons inside core.
        codon_fixed: list[str] = []
        for pos in range(0, len(core), 3):
            codon = core[pos : pos + 3]
            if codon in {"TAA", "TAG", "TGA"}:
                codon = "GCT"
            codon_fixed.append(codon)
        orf_seq = "ATG" + "".join(codon_fixed) + "TAA"
        assert len(orf_seq) == 240
        start = cursor
        end = cursor + len(orf_seq)
        features.append(
            Feature(
                id=f"orf_{idx:03d}",
                type="CDS",
                start=start,
                end=end,
                strand=1,
                label=f"orf_{idx:03d}",
                qualifiers={"locus_tag": f"SYN_{idx:04d}", "gene": f"orf_{idx:03d}"},
            )
        )
        chunks.append(orf_seq)
        cursor = end

        spacer = _make_clean_dna(60, seed=2000 + idx)
        chunks.append(spacer)
        cursor += len(spacer)

    genome_seq = "".join(chunks)
    genome = SequenceRecord.from_sequence(
        genome_seq,
        id="syn_genome_28",
        name="SynGenome28",
        molecule="DNA",
        topology="linear",
        features=features,
    )

    left_arm = _make_clean_dna(700, seed=501)
    right_arm = _make_clean_dna(900, seed=502)
    vec_seq = left_arm + "GAATTC" + right_arm
    vec_features = [
        Feature(
            id="vec_ori",
            type="rep_origin",
            start=80,
            end=550,
            strand=1,
            label="p15A_ori",
        ),
        Feature(
            id="vec_marker",
            type="CDS",
            start=900,
            end=1500,
            strand=1,
            label="KanR",
        ),
    ]
    dest_vector = SequenceRecord.from_sequence(
        vec_seq,
        id="pDest_Entry_B11",
        name="pDest_Entry_B11",
        molecule="DNA",
        topology="circular",
        features=vec_features,
    )
    return genome, dest_vector


def _make_sse_chunk_bytes(content: str, *, finish: bool = False) -> bytes:
    chunk = {
        "id": "chatcmpl-wave5",
        "object": "chat.completion.chunk",
        "created": 1730000000,
        "model": "mock-wave5-model",
        "choices": [
            {
                "index": 0,
                "delta": {"role": "assistant", "content": content} if content else {},
                "finish_reason": "stop" if finish else None,
            }
        ],
    }
    out = f"data: {json.dumps(chunk)}\n\n"
    if finish:
        out += "data: [DONE]\n\n"
    return out.encode("utf-8")


class _ImmediateSseStream(httpx.AsyncByteStream):
    def __init__(self, text: str) -> None:
        self._text = text

    async def __aiter__(self) -> AsyncIterator[bytes]:
        yield _make_sse_chunk_bytes(self._text, finish=False)
        yield _make_sse_chunk_bytes("", finish=True)


class _SlowInfiniteSseStream(httpx.AsyncByteStream):
    """Streaming SSE byte stream that emits an initial token and stalls until cancelled."""

    def __init__(self, started_event: threading.Event) -> None:
        self._started_event = started_event

    async def __aiter__(self) -> AsyncIterator[bytes]:
        yield _make_sse_chunk_bytes("Working...", finish=False)
        self._started_event.set()
        for _ in range(400):
            await asyncio.sleep(0.05)
            yield b": keepalive\n\n"
        yield _make_sse_chunk_bytes("", finish=True)


def _free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.bind(("127.0.0.1", 0))
        return int(sock.getsockname()[1])


@contextlib.contextmanager
def _live_daemon_server(workspace_root: Path, token: str):
    app = create_daemon_app(
        token=token,
        workspace_root=workspace_root,
        bootstrap_browser_token=True,
    )
    port = _free_port()
    config = uvicorn.Config(app, host="127.0.0.1", port=port, log_level="error")
    server = uvicorn.Server(config)
    server.install_signal_handlers = lambda: None  # type: ignore[method-assign]
    thread = threading.Thread(target=server.run, name="nkl-b12-daemon", daemon=True)
    thread.start()
    base_url = f"http://127.0.0.1:{port}"
    deadline = time.monotonic() + 10.0
    while time.monotonic() < deadline:
        try:
            resp = httpx.get(f"{base_url}/api/health", timeout=1.0)
            if resp.status_code == 200:
                break
        except Exception:
            time.sleep(0.05)
    else:
        server.should_exit = True
        thread.join(timeout=3.0)
        raise RuntimeError("Ephemeral B12 daemon failed to start.")
    try:
        yield base_url, app
    finally:
        server.should_exit = True
        thread.join(timeout=5.0)


def test_b11_genome_orf_library_pilot_to_scale_e2e(tmp_path: Path) -> None:
    """B11: Run Stage A `pilot_one` QC then Stage B `batch_scale` (>=25 ORFs) + ChangeJournal revert."""
    genome, dest_vector = _build_multi_orf_genome_and_vector()
    out_dir = tmp_path / "orf_library_artifacts"
    token = "b11-token"
    headers = {"Authorization": f"Bearer {token}"}
    app = create_daemon_app(token=token, workspace_root=tmp_path)
    client = TestClient(app)

    base_inputs = {
        "source_construct": genome.model_dump(mode="json", by_alias=True),
        "destination_vector": dest_vector.model_dump(mode="json", by_alias=True),
        "cloning_method": "gibson",
        "vector_enzymes": "EcoRI",
        "target_filter": "*",
        "min_orf_bp": 150,
        "max_orf_bp": 5000,
        "pilot_target": "orf_001",
        "plate_format": "96",
        "out_dir": str(out_dir),
    }

    # Stage A: pilot_one on a single representative ORF
    pilot_resp = client.post(
        "/api/wizards/genome_orf_library/run",
        headers=headers,
        json={
            "inputs": base_inputs,
            "mode": "pilot_one",
            "pilot_target": "orf_001",
            "out_dir": str(out_dir / "pilot"),
        },
    )
    assert pilot_resp.status_code == 200, pilot_resp.text
    pilot_data = pilot_resp.json()
    assert pilot_data["status"] in {"ok", "warning"}
    assert len(pilot_data["constructs"]) == 1
    pilot_report = pilot_data.get("pilot_report") or {}
    assert pilot_report.get("pilot_target") == "orf_001"
    assert pilot_report.get("in_frame_ok") is True
    assert pilot_report.get("internal_stops") == 0
    assert int(pilot_report.get("total_matched_orfs", 0)) == 28
    primers_info = pilot_report.get("primers") or {}
    assert "forward" in primers_info and "reverse" in primers_info
    assert int(pilot_report.get("assembled_length_bp", 0)) > dest_vector.current.length

    # Stage B: batch_scale across >= 25 CDSs with plate heatmap + pedigree + ChangeJournal commit
    batch_resp = client.post(
        "/api/wizards/genome_orf_library/run",
        headers=headers,
        json={
            "inputs": base_inputs,
            "mode": "batch_scale",
            "out_dir": str(out_dir / "batch"),
        },
    )
    assert batch_resp.status_code == 200, batch_resp.text
    batch_data = batch_resp.json()
    assert batch_data["status"] in {"ok", "warning"}
    assert isinstance(batch_data.get("batch_summary"), dict)
    constructs = batch_data["constructs"]
    assert len(constructs) >= 25

    heatmap = batch_data.get("plate_heatmap") or {}
    assert int(heatmap.get("plate_format", 0)) == 96
    assert len(heatmap.get("wells") or []) >= 25
    assert all(w.get("status") in {"ok", "warning"} for w in heatmap["wells"])
    assert int(batch_data["batch_summary"].get("in_frame_count", 0)) >= 25

    for rec in constructs[:5]:
        assert len(rec.get("ancestors") or {}) >= 2
        assert len(rec.get("history") or []) >= 1

    # Verify the wizard's ChangeJournal transaction exists on disk and cleanly reverts batch artifacts.
    journal = ChangeJournal(tmp_path)
    tx_id = batch_data.get("tx_id")
    assert isinstance(tx_id, str) and tx_id.startswith("tx_")
    batch_files_before = [p for p in (out_dir / "batch").rglob("*") if p.is_file()]
    assert len(batch_files_before) >= 1
    assert any(entry.tx_id == tx_id for entry in journal.list_entries())

    reverted_entry = journal.revert(tx_id)
    assert reverted_entry.tx_id == tx_id
    assert reverted_entry.reverted_at is not None
    assert not any(p.exists() for p in batch_files_before)


def test_b12_live_mcp_attach_ui_bridge_e2e(tmp_path: Path) -> None:
    """B12: Seed construct, resolve by name on `/api/mcp/call`, broadcast `ui_control`, and proxy via `--attach-ui`."""
    reporter_seq = _make_clean_dna(400, seed=77) + "GAATTC" + _make_clean_dna(500, seed=88)
    reporter_rec = SequenceRecord.from_sequence(
        reporter_seq,
        id="rec_b12_reporter",
        name="pNKL_Reporter_v1",
        molecule="DNA",
        topology="circular",
        features=[
            Feature(
                id="cds_rep",
                type="CDS",
                start=60,
                end=360,
                strand=1,
                label="mNeonGreen",
                color="#2563eb",
            )
        ],
    )

    token = "b12-token"
    headers = {"Authorization": f"Bearer {token}"}
    app = create_daemon_app(token=token, workspace_root=tmp_path)
    client = TestClient(app)

    # Seed via /api/constructs/sync and check /api/ui/state
    sync_resp = client.post(
        "/api/constructs/sync",
        headers=headers,
        json={
            "open_records": [reporter_rec.model_dump(mode="json", by_alias=True)],
            "active_construct_id": reporter_rec.id,
        },
    )
    assert sync_resp.status_code == 200
    ui_state = client.get("/api/ui/state", headers=headers).json()
    assert ui_state["active_construct_id"] == "rec_b12_reporter"
    assert any(c["name"] == "pNKL_Reporter_v1" for c in ui_state["open_constructs"])

    # Open WS listener to verify `construct_updated` + `ui_command` live broadcasts.
    with client.websocket_connect("/ws/fred", headers=headers) as ws:
        # Call DNA tool (`digest`) by construct NAME instead of ID
        digest_res = client.post(
            "/api/mcp/call",
            headers=headers,
            json={
                "tool_id": "digest",
                "input": {"record": "pNKL_Reporter_v1", "enzymes": ["EcoRI"]},
            },
        )
        assert digest_res.status_code == 200, digest_res.text
        digest_json = digest_res.json()
        assert digest_json["status"] == "ok"
        assert len(digest_json["output"]["fragments"]) == 1

        # Call ui_control color_features
        color_res = client.post(
            "/api/mcp/call",
            headers=headers,
            json={
                "tool_id": "ui_control",
                "input": {
                    "action": "color_features",
                    "construct_id": "active",
                    "feature_type": "CDS",
                    "color": "#e11d48",
                },
            },
        )
        assert color_res.status_code == 200, color_res.text
        color_json = color_res.json()
        assert color_json["status"] == "ok"
        assert color_json["output"]["ui_command"]["action"] == "color_features"

        ev1 = ws.receive_json()
        ev2 = ws.receive_json()
        events_by_type = {ev1["type"]: ev1, ev2["type"]: ev2}
        assert "construct_updated" in events_by_type
        assert "ui_command" in events_by_type
        updated_feats = events_by_type["construct_updated"]["record"]["current"]["features"]
        assert updated_feats[0]["color"] == "#e11d48"
        assert events_by_type["ui_command"]["command"]["color"] == "#e11d48"

    # Now verify live `--attach-ui` proxy discovery & tool forwarding against ephemeral uvicorn daemon.
    attach_ws = tmp_path / "attach_ui_ws"
    attach_ws.mkdir()
    with _live_daemon_server(attach_ws, token) as (base_url, live_app):
        daemon_json = attach_ws / ".nuklain" / "daemon.json"
        daemon_json.parent.mkdir(parents=True, exist_ok=True)
        daemon_json.write_text(json.dumps({"url": base_url, "token": token}), encoding="utf-8")

        # Seed construct into the live uvicorn daemon
        seed_resp = httpx.post(
            f"{base_url}/api/constructs/sync",
            headers=headers,
            json={
                "open_records": [reporter_rec.model_dump(mode="json", by_alias=True)],
                "active_construct_id": reporter_rec.id,
            },
            timeout=5.0,
        )
        assert seed_resp.status_code == 200

        discovered = discover_daemon_connection(attach_ws)
        assert discovered == (base_url, token)

        mcp = create_mcp_server(workspace_root=attach_ws, attach_ui=True)
        call_res = asyncio.run(
            mcp.call_tool(
                "ui_control",
                {
                    "input": {
                        "action": "color_features",
                        "construct_id": "active",
                        "feature_type": "CDS",
                        "color": "#10b981",
                    }
                },
            )
        )
        assert not getattr(call_res, "isError", False)
        mutated_rec = live_app.state.open_records[reporter_rec.id]
        assert mutated_rec.current.features[0].color == "#10b981"


def test_b13_declarative_agent_registry_and_switcher_e2e(tmp_path: Path) -> None:
    """B13: Verify `/api/agents`, `/api/agents/select`, mocked `openai_compat`, `direct` CLI, & `bwrap` argv."""
    # Write a safe deterministic Python CLI echo script and declarative `.md` agent in `tmp_path/.nuklain/agents/`
    wrapper_py = tmp_path / "echo_agent.py"
    wrapper_py.write_text(
        (
            "import os, sys\n"
            "print(f'ECHO_PROMPT={sys.argv[-1]}')\n"
            "print(f'AGENT_NAME={os.environ.get(\"NUKLAIN_AGENT_NAME\", \"\")}')\n"
        ),
        encoding="utf-8",
    )
    custom_agent_dir = tmp_path / ".nuklain" / "agents"
    custom_agent_dir.mkdir(parents=True, exist_ok=True)
    (custom_agent_dir / "echo-cli.md").write_text(
        (
            "---\n"
            "name: echo-cli\n"
            "title: Echo CLI Agent\n"
            "description: Deterministic test echo CLI agent.\n"
            "driver: cli_agent\n"
            "sandbox: direct\n"
            f"binary: {sys.executable}\n"
            f"agent_arg: {wrapper_py}\n"
            "workspace_mode: subfolder\n"
            "subfolder: .nuklain/agent_work\n"
            "attach_mcp: true\n"
            "---\n\n"
            "# Echo CLI Agent\n\n"
            "Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel "
            "(https://www.biozentrum.unibas.ch/basler)\n"
        ),
        encoding="utf-8",
    )

    def _mock_handler(_request: httpx.Request) -> httpx.Response:
        return httpx.Response(
            200,
            headers={"content-type": "text/event-stream"},
            stream=_ImmediateSseStream("Mock openai_compat response ok."),
        )

    def _factory(*, workspace_root: Path, registry: Any, recorder: Any) -> FredAgent:
        return FredAgent(
            workspace_root=workspace_root,
            registry=registry,
            recorder=recorder,
            profile=LLMProfile(
                name="local_openai_compat",
                base_url="http://127.0.0.1:9999/v1",
                model="mock-model",
                api_key_env="NUKLAIN_TEST_KEY",
            ),
            api_key="sk-test",
            http_client=httpx.AsyncClient(transport=httpx.MockTransport(_mock_handler)),
        )

    token = "b13-token"
    headers = {"Authorization": f"Bearer {token}"}
    app = create_daemon_app(
        token=token,
        workspace_root=tmp_path,
        fred_agent_factory=_factory,
    )
    client = TestClient(app)

    agents_resp = client.get("/api/agents", headers=headers)
    assert agents_resp.status_code == 200
    agents_json = agents_resp.json()
    assert agents_json["active_agent"] == "fred-local"
    names = {a["name"] for a in agents_json["agents"]}
    assert {"fred-local", "fred-cloud", "agy-flash", "agy-pro", "opencode-local", "opencode-scicore", "echo-cli"} <= names

    # Select switcher test over REST + WS broadcast
    with client.websocket_connect("/ws/fred", headers=headers) as ws:
        sel_resp = client.post("/api/agents/select", headers=headers, json={"agent": "fred-cloud"})
        assert sel_resp.status_code == 200
        sel_data = sel_resp.json()
        assert sel_data == {"type": "agent_set", "active_agent": "fred-cloud", "driver": "openai_compat"}
        ws_ev = ws.receive_json()
        assert ws_ev == sel_data

    # Run openai_compat agent cleanly against mock SSE transport
    run_local = client.post(
        "/api/agents/fred-local/run",
        headers=headers,
        json={"prompt": "Summarize workspace"},
    )
    assert run_local.status_code == 200, run_local.text
    local_json = run_local.json()
    assert local_json["agent"] == "fred-local"
    assert "Mock openai_compat response ok." in local_json["done"]["content"]

    # Run temporary safe direct CLI agent cleanly
    run_cli = client.post(
        "/api/agents/echo-cli/run",
        headers=headers,
        json={"prompt": "b13-echo-payload", "sandbox": "direct"},
    )
    assert run_cli.status_code == 200, run_cli.text
    cli_json = run_cli.json()
    assert cli_json["agent"] == "echo-cli"
    assert "ECHO_PROMPT=b13-echo-payload" in cli_json["done"]["content"]
    assert "AGENT_NAME=echo-cli" in cli_json["done"]["content"]

    # Verify bwrap argv construction cleanly without executing nested user namespaces
    reg = AgentRegistry.discover(workspace_root=REPO_ROOT)
    agy_defn = reg.get("agy-flash")
    runner = CliAgentRunner()
    target_dir = runner.resolve_target_dir(agy_defn, tmp_path)
    cmd = runner.build_command(
        agy_defn,
        "inspect plasmid",
        workspace_root=tmp_path,
        target_dir=target_dir,
    )
    assert Path(cmd[0]).name == "nkl-agy-bwrap.sh"
    assert Path(cmd[1]) == target_dir.resolve()
    assert cmd[2] == "inspect plasmid"


def test_b14_out_of_band_stop_and_delta_construct_sync_e2e(tmp_path: Path) -> None:
    """B14: Out-of-band `POST /api/fred/stop` cancels active WS turn & delta `construct_hashes` skips unchanged records."""
    stream_started = threading.Event()

    def _slow_handler(_request: httpx.Request) -> httpx.Response:
        return httpx.Response(
            200,
            headers={"content-type": "text/event-stream"},
            stream=_SlowInfiniteSseStream(stream_started),
        )

    def _factory(*, workspace_root: Path, registry: Any, recorder: Any) -> FredAgent:
        return FredAgent(
            workspace_root=workspace_root,
            registry=registry,
            recorder=recorder,
            profile=LLMProfile(
                name="local_openai_compat",
                base_url="http://127.0.0.1:9999/v1",
                model="mock-model",
                api_key_env="NUKLAIN_TEST_KEY",
            ),
            api_key="sk-test",
            http_client=httpx.AsyncClient(transport=httpx.MockTransport(_slow_handler)),
        )

    rec_a = SequenceRecord.from_sequence(
        _make_clean_dna(180, seed=401),
        id="rec_sync_a",
        name="pSyncA",
        molecule="DNA",
        topology="circular",
    )
    rec_b = SequenceRecord.from_sequence(
        _make_clean_dna(210, seed=402),
        id="rec_sync_b",
        name="pSyncB",
        molecule="DNA",
        topology="circular",
    )

    token = "b14-token"
    headers = {"Authorization": f"Bearer {token}"}
    app = create_daemon_app(
        token=token,
        workspace_root=tmp_path,
        fred_agent_factory=_factory,
    )
    client = TestClient(app)

    # HTTP delta construct sync: push rec_a, then check matching hash vs unknown ID
    resp_init = client.post(
        "/api/constructs/sync",
        headers=headers,
        json={
            "open_records": [rec_a.model_dump(mode="json", by_alias=True)],
            "construct_hashes": {rec_a.id: rec_a.current.sha256},
            "active_construct_id": rec_a.id,
        },
    )
    assert resp_init.status_code == 200
    assert resp_init.json()["missing_construct_ids"] == []

    resp_delta = client.post(
        "/api/constructs/sync",
        headers=headers,
        json={
            "construct_hashes": {
                rec_a.id: rec_a.current.sha256,
                rec_b.id: rec_b.current.sha256,
            }
        },
    )
    assert resp_delta.status_code == 200
    assert resp_delta.json()["missing_construct_ids"] == [rec_b.id]

    with client.websocket_connect("/ws/fred", headers=headers) as ws:
        # WS `sync_state` delta check: stale hash for rec_a triggers missing, unchanged skips
        ws.send_json(
            {
                "type": "sync_state",
                "construct_hashes": {
                    rec_a.id: "stale_sha256",
                    rec_b.id: rec_b.current.sha256,
                },
            }
        )
        ack1 = ws.receive_json()
        assert ack1["type"] == "sync_ack"
        assert set(ack1["missing_construct_ids"]) == {rec_a.id, rec_b.id}

        # Upload missing rec_b and send matching hashes -> missing_construct_ids becomes []
        ws.send_json(
            {
                "type": "sync_state",
                "open_records": {rec_b.id: rec_b.model_dump(mode="json", by_alias=True)},
                "construct_hashes": {
                    rec_a.id: rec_a.current.sha256,
                    rec_b.id: rec_b.current.sha256,
                },
            }
        )
        ack2 = ws.receive_json()
        assert ack2["type"] == "sync_ack"
        assert ack2["missing_construct_ids"] == []
        assert set(ack2["open_construct_ids"]) == {rec_a.id, rec_b.id}

        # Launch slow streaming prompt, wait until first token arrives, then out-of-band POST /api/fred/stop
        ws.send_json({"type": "prompt", "prompt": "Run long stream"})
        seen_delta = False
        for _ in range(15):
            ev = ws.receive_json()
            if ev.get("type") in {"thinking_delta", "assistant_delta", "reasoning_delta"}:
                seen_delta = True
                break
        assert seen_delta
        assert stream_started.wait(timeout=2.0)

        stop_resp = client.post("/api/fred/stop", headers=headers)
        assert stop_resp.status_code == 200
        assert stop_resp.json() == {"stopped": True}

        terminal_events: list[dict[str, Any]] = []
        seen_types: set[str] = set()
        for _ in range(25):
            ev = ws.receive_json()
            terminal_events.append(ev)
            ev_t = str(ev.get("type") or "")
            seen_types.add(ev_t)
            if {"stopped", "assistant_done"} <= seen_types:
                break
        assert "stopped" in seen_types
        assert "assistant_done" in seen_types
        done_ev = next(e for e in terminal_events if e.get("type") == "assistant_done")
        assert done_ev["content"] == "Cancelled."


def test_b15_pedigree_protocol_export_and_visual_audit_e2e(tmp_path: Path) -> None:
    """B15: Multi-parent Gibson assembly -> Pedigree DAG + wet-lab protocol export + `run_visual_audit_cycle`."""
    reg = get_default_registry()
    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=reg)
    ctx = ActionContext(workspace_root=tmp_path, surface="cli")

    # Build two parent records with 30 bp overlapping Gibson junctions at both ends
    ov_left = "ATGCGTAACCGGTTAGCTAGCTAAGCATCG"
    ov_right = "GCTAGCTAGGATCCATGGATCCAAGCTTGC"
    body1 = _make_clean_dna(300, seed=911)
    body2 = _make_clean_dna(240, seed=912)

    parent_vec = SequenceRecord.from_sequence(
        ov_right + body1 + ov_left,
        id="pBackbone_B15",
        name="pBackbone_B15",
        molecule="DNA",
        topology="linear",
        features=[Feature(id="ori_1", type="rep_origin", start=60, end=220, strand=1, label="ColE1")],
    )
    parent_ins = SequenceRecord.from_sequence(
        ov_left + body2 + ov_right,
        id="pInsert_B15",
        name="pInsert_B15",
        molecule="DNA",
        topology="linear",
        features=[Feature(id="cds_ins", type="CDS", start=len(ov_left), end=len(ov_left) + len(body2), strand=1, label="sfGFP")],
        primers=[
            Primer(id="pF1", name="sfGFP_gib_F", seq=ov_left[:22], start=0, end=22, strand=1, tm=60.5),
            Primer(id="pR1", name="sfGFP_gib_R", seq=ov_right[-22:], start=len(ov_left) + len(body2) + 8, end=len(ov_left) + len(body2) + 30, strand=-1, tm=61.0),
        ],
    )

    gibson_res = recorder.run_tool(
        "gibson",
        {
            "fragments": [
                {"record": parent_vec.model_dump(mode="json", by_alias=True)},
                {"record": parent_ins.model_dump(mode="json", by_alias=True)},
            ],
            "product_id": "pB15_DualAssembly",
            "product_name": "pB15_DualAssembly",
        },
        ctx=ctx,
    )
    assert gibson_res.status == "ok"
    child_rec = gibson_res.output.record.model_dump(mode="json", by_alias=True)
    assert len(child_rec["ancestors"]) >= 2
    assert len(child_rec["history"]) >= 1

    token = "b15-token"
    headers = {"Authorization": f"Bearer {token}"}
    app = create_daemon_app(token=token, workspace_root=tmp_path)
    client = TestClient(app)

    ped_resp = client.post("/api/history/pedigree", headers=headers, json={"record": child_rec})
    assert ped_resp.status_code == 200, ped_resp.text
    ped_data = ped_resp.json()
    pedigree = ped_data["pedigree"]
    assert len(pedigree["nodes"]) >= 3
    assert len(pedigree["edges"]) >= 2
    assert len(ped_data["provenance_spans"]) >= 2

    proto_resp = client.post("/api/history/protocol", headers=headers, json={"record": child_rec})
    assert proto_resp.status_code == 200, proto_resp.text
    proto_data = proto_resp.json()
    protocol = proto_data["protocol"]
    assert len(protocol["steps"]) >= 1
    assert any(step["reaction_mix"] for step in protocol["steps"])
    assert len(protocol["colony_pcr_checks"]) >= 1
    assert ATTRIBUTION in proto_data["markdown"]
    assert "Materials & Methods" in proto_data["markdown"]
    assert "Marek Basler" in proto_data["html"]
    assert "<html" in proto_data["html"]

    # Execute the automated Wave 5 Visual/Settings/Toast Audit Cycle
    audit_out = tmp_path / "b15_audit_out"
    audit_result = run_visual_audit_cycle(
        workspace_root=REPO_ROOT,
        out_dir=audit_out,
        headless=True,
    )
    assert audit_result["ok"] is True, audit_result.get("errors")
    assert audit_result["toml_color_verified"] is True
    assert audit_result["toast_auto_dismiss_verified"] is True
    assert audit_result["diagnostics_stored"] is True
    assert len(audit_result["viewports"]) == 3
    for vp in audit_result["viewports"]:
        assert vp["clippedControls"] == 0
        assert vp["offscreenControls"] == 0
        assert vp["overlappingInteractivePairs"] == 0
        assert vp["zeroSizedVisiblePanes"] == 0
    assert (audit_out / "audit_report.json").is_file()
