"""Wave 2 integration, Hypothesis invariance, and Gate 3 parity tests for `annotate` and `connectors`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import asyncio
import json
import tomllib
from pathlib import Path
from typing import Any

import httpx
from hypothesis import given, settings
from hypothesis import strategies as st
from nuklain.cli.app import create_app
from nuklain.mcp.server import create_mcp_server
from nuklain.model import CircularInterval, reverse_complement
from nuklain.registry import ActionContext, ExecutionRecorder
from nuklain.tools.annotate import InputModel as AnnotateInput
from nuklain.tools.annotate import OutputModel as AnnotateOutput
from nuklain.tools.annotate import SettingsModel as AnnotateSettings
from nuklain.tools.annotate import execute as annotate_execute
from nuklain.tools.connectors import InputModel as ConnectorsInput
from nuklain.tools.connectors import OutputModel as ConnectorsOutput
from nuklain.tools.connectors import SettingsModel as ConnectorsSettings
from nuklain.tools.connectors import use_http_transport
from typer.testing import CliRunner

_RUNNER = CliRunner()
_APP = create_app()


def _plasmid_part_seq(part_id: str) -> str:
    data = tomllib.loads(Path("configs/features/plasmid_core.toml").read_text(encoding="utf-8"))
    for entry in data["features"]:
        if entry["id"] == part_id:
            return str(entry["seq"])
    raise KeyError(part_id)


def _extract_mcp_payload(raw_result: Any) -> dict[str, Any]:
    """Extract JSON payload dictionary from FastMCP `call_tool` return value."""
    structured = getattr(raw_result, "structured_content", None)
    if isinstance(structured, dict):
        return dict(structured)
    content = getattr(raw_result, "content", None)
    items = content if content is not None else (raw_result[0] if isinstance(raw_result, tuple) else raw_result)
    for item in items:
        text = getattr(item, "text", None)
        if isinstance(text, str):
            return dict(json.loads(text))
    if isinstance(raw_result, dict):
        return dict(raw_result)
    raise AssertionError(f"Could not extract JSON payload from MCP response: {raw_result!r}")


def _canonical_rot_end(raw_end: int, span_len: int, seq_len: int) -> int:
    if span_len >= seq_len:
        return seq_len
    return seq_len if raw_end == 0 else raw_end


def _project_rotated_signature(
    hits: list[Any],
    delta: int,
    seq_len: int,
) -> list[tuple[Any, ...]]:
    projected: list[tuple[Any, ...]] = []
    for h in hits:
        if h.length_bp >= seq_len:
            new_start = 0
            new_end = seq_len
            new_wraps = False
        else:
            new_start = (h.start - delta) % seq_len
            new_end = _canonical_rot_end((h.end - delta) % seq_len, h.length_bp, seq_len)
            new_wraps = new_start > new_end
        projected.append(
            (
                h.id,
                new_start,
                new_end,
                h.strand,
                h.length_bp,
                new_wraps,
                h.identity,
                h.coverage,
                h.matched_via,
            )
        )
    return sorted(projected)


@given(
    pad_a=st.integers(min_value=17, max_value=41),
    pad_b=st.integers(min_value=19, max_value=43),
    rot_frac=st.floats(min_value=0.0, max_value=1.0, allow_nan=False, allow_infinity=False),
)
@settings(max_examples=20, deadline=None)
def test_gate1_hypothesis_annotate_circular_rotation_invariance(
    pad_a: int,
    pad_b: int,
    rot_frac: float,
) -> None:
    """Any circular rotation of a plasmid produces identical shifted coordinates & extracted DNA."""
    t7_prom = _plasmid_part_seq("T7_promoter")
    t7_term = _plasmid_part_seq("T7_terminator")
    # Synonymous His6 coding motif (low DNA identity with canonical CACCACCACCACCACCAC -> pure protein hit)
    syn_his6 = "CATCACCATCATCACCAT"
    spacer_pattern = "ATCGATGCTAGCATCGATCGATCG" * 5
    spacer_a = spacer_pattern[:pad_a]
    spacer_b = spacer_pattern[10 : 10 + pad_b]
    spacer_c = spacer_pattern[20 : 20 + pad_a + 1]

    seq = t7_prom + spacer_a + reverse_complement(t7_term) + spacer_b + syn_his6 + spacer_c
    seq_len = len(seq)
    delta = int(rot_frac * (seq_len - 1)) % seq_len
    rotated = seq[delta:] + seq[:delta]

    ctx = ActionContext(workspace_root=Path("."))
    cfg = AnnotateSettings(
        feature_libraries=["plasmid_core"],
        min_identity=0.95,
        min_coverage=0.95,
        resolve_overlaps=True,
        search_protein=True,
        kmer_size=8,
    )

    out_orig = annotate_execute(AnnotateInput(sequence=seq, topology="circular"), cfg, ctx)
    out_rot = annotate_execute(AnnotateInput(sequence=rotated, topology="circular"), cfg, ctx)

    assert out_orig.hits_found >= 3
    sig_expected = _project_rotated_signature(out_orig.hits, delta, seq_len)
    sig_actual = _project_rotated_signature(out_rot.hits, 0, seq_len)
    assert sig_actual == sig_expected

    # Verify extracted strand-oriented sequence matches identically across circular rotations
    orig_by_id = {(h.id, h.strand): h for h in out_orig.hits}
    rot_by_id = {(h.id, h.strand): h for h in out_rot.hits}
    for key, h_orig in orig_by_id.items():
        h_rot = rot_by_id[key]
        ext_orig = CircularInterval(start=h_orig.start, end=h_orig.end, strand=h_orig.strand).extract(
            seq, topology="circular", orient_by_strand=True
        )
        ext_rot = CircularInterval(start=h_rot.start, end=h_rot.end, strand=h_rot.strand).extract(
            rotated, topology="circular", orient_by_strand=True
        )
        assert ext_rot == ext_orig


def _normalize_output_for_parity(payload: dict[str, Any]) -> dict[str, Any]:
    """Strip workspace-specific filesystem paths when comparing cross-workspace outputs."""
    copied = json.loads(json.dumps(payload))
    copied.pop("cache_path", None)
    copied.pop("output_path", None)
    return dict(copied)


def test_gate3_four_path_parity_and_replay_for_annotate(tmp_path: Path) -> None:
    """Verify CLI, workspace TOML, Python Override, MCP, and ExecutionRecorder replay parity for `annotate`."""
    t7 = _plasmid_part_seq("T7_promoter")
    tev = _plasmid_part_seq("TEV_site")
    seq = t7[10:] + "ACACACACACACACACACAC" + reverse_complement(tev) + "TGTGTGTGTGTG" + t7[:10]

    shared_settings = {
        "feature_libraries": ["plasmid_core"],
        "min_identity": 0.92,
        "min_coverage": 0.9,
        "resolve_overlaps": True,
        "search_protein": True,
        "kmer_size": 7,
    }
    inp_payload = {
        "sequence": seq,
        "topology": "circular",
        "actor": "pipeline",
    }

    # Path 1: CLI
    ws_cli = tmp_path / "ws_cli"
    ws_cli.mkdir()
    cli_res = _RUNNER.invoke(
        _APP,
        [
            "annotate",
            "--sequence",
            seq,
            "--topology",
            "circular",
            "--actor",
            "pipeline",
            "--feature-libraries",
            "plasmid_core",
            "--min-identity",
            "0.92",
            "--min-coverage",
            "0.9",
            "--resolve-overlaps",
            "--search-protein",
            "--kmer-size",
            "7",
            "--workspace",
            str(ws_cli),
            "--json",
        ],
    )
    assert cli_res.exit_code == 0, cli_res.output
    cli_env = json.loads(cli_res.stdout)

    # Path 2: Workspace TOML config (`configs/annotate.toml`)
    ws_toml = tmp_path / "ws_toml"
    (ws_toml / "configs").mkdir(parents=True)
    (ws_toml / "configs" / "annotate.toml").write_text(
        """
feature_libraries = ["plasmid_core"]
min_identity = 0.92
min_coverage = 0.9
resolve_overlaps = true
search_protein = true
kmer_size = 7
""",
        encoding="utf-8",
    )
    rec_toml = ExecutionRecorder(workspace_root=ws_toml)
    toml_res = rec_toml.run_tool("annotate", inp_payload)

    # Path 3: Python explicit settings overrides + ExecutionRecorder replay
    ws_ovr = tmp_path / "ws_ovr"
    ws_ovr.mkdir()
    rec_ovr = ExecutionRecorder(workspace_root=ws_ovr)
    ovr_res = rec_ovr.run_tool(
        "annotate",
        inp_payload,
        settings_overrides=shared_settings,
    )
    assert rec_ovr.last_run_id is not None
    replay_res = rec_ovr.replay(rec_ovr.last_run_id)

    # Path 4: MCP server tool invocation
    ws_mcp = tmp_path / "ws_mcp"
    ws_mcp.mkdir()
    mcp_server = create_mcp_server(workspace_root=ws_mcp)
    mcp_raw = asyncio.run(
        mcp_server.call_tool(
            "annotate",
            {
                "input": inp_payload,
                "settings": shared_settings,
            },
        )
    )
    mcp_env = _extract_mcp_payload(mcp_raw)

    cli_out = AnnotateOutput.model_validate(cli_env["output"]).model_dump(mode="json")
    toml_out = toml_res.output.model_dump(mode="json")
    ovr_out = ovr_res.output.model_dump(mode="json")
    replay_out = replay_res.output.model_dump(mode="json")
    mcp_out = AnnotateOutput.model_validate(mcp_env["output"]).model_dump(mode="json")

    assert cli_env["settings_sha256"] == toml_res.settings_sha256 == ovr_res.settings_sha256 == mcp_env["settings_sha256"]
    assert cli_out == toml_out == ovr_out == replay_out == mcp_out
    assert cli_out["hits_found"] >= 2
    assert any(h["id"] == "T7_promoter" and h["wraps_origin"] is True for h in cli_out["hits"])


def test_gate3_four_path_parity_and_replay_for_connectors(tmp_path: Path) -> None:
    """Verify CLI, TOML, Override, MCP, MockTransport, and ExecutionRecorder replay parity for `connectors`."""
    fixture = tmp_path / "shared_pdb.cif"
    fixture.write_text(
        """data_9PAR
_entry.id 9PAR
_struct.title 'Parity Verification Structure'
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_seq_one_letter_code_can 'MSKGEELFTGVVPILVELDGDVNG'
_entity_poly.pdbx_strand_id A
""",
        encoding="utf-8",
    )
    inp_payload = {
        "action": "fetch",
        "provider": "rcsb_pdb",
        "accession": "9PAR",
        "offline_fixture": str(fixture),
        "database": "nt",
    }
    shared_settings = {
        "blast_program": "blastn",
        "cache_ttl_hours": 12.0,
        "timeout_s": 15.0,
        "max_hits": 5,
        "use_cache": True,
    }

    # Path 1: CLI (`nkl fetch`)
    ws_cli = tmp_path / "ws_conn_cli"
    ws_cli.mkdir()
    cli_res = _RUNNER.invoke(
        _APP,
        [
            "fetch",
            "--action",
            "fetch",
            "--provider",
            "rcsb_pdb",
            "--accession",
            "9PAR",
            "--offline-fixture",
            str(fixture),
            "--database",
            "nt",
            "--blast-program",
            "blastn",
            "--cache-ttl-hours",
            "12.0",
            "--timeout-s",
            "15.0",
            "--max-hits",
            "5",
            "--use-cache",
            "--workspace",
            str(ws_cli),
            "--json",
        ],
    )
    assert cli_res.exit_code == 0, cli_res.output
    cli_env = json.loads(cli_res.stdout)

    # Path 2: Workspace TOML config (`configs/connectors.toml`)
    ws_toml = tmp_path / "ws_conn_toml"
    (ws_toml / "configs").mkdir(parents=True)
    (ws_toml / "configs" / "connectors.toml").write_text(
        """
blast_program = "blastn"
cache_ttl_hours = 12.0
timeout_s = 15.0
max_hits = 5
use_cache = true
""",
        encoding="utf-8",
    )
    rec_toml = ExecutionRecorder(workspace_root=ws_toml)
    toml_res = rec_toml.run_tool("connectors", inp_payload)

    # Path 3: Python Override + ExecutionRecorder replay (exercises cache hit parity on replay!)
    ws_ovr = tmp_path / "ws_conn_ovr"
    ws_ovr.mkdir()
    rec_ovr = ExecutionRecorder(workspace_root=ws_ovr)
    ovr_res = rec_ovr.run_tool(
        "connectors",
        inp_payload,
        settings_overrides=shared_settings,
    )
    assert rec_ovr.last_run_id is not None
    replay_res = rec_ovr.replay(rec_ovr.last_run_id)

    # Path 4: MCP
    ws_mcp = tmp_path / "ws_conn_mcp"
    ws_mcp.mkdir()
    mcp_server = create_mcp_server(workspace_root=ws_mcp)
    mcp_raw = asyncio.run(
        mcp_server.call_tool(
            "connectors",
            {
                "input": inp_payload,
                "settings": shared_settings,
            },
        )
    )
    mcp_env = _extract_mcp_payload(mcp_raw)

    assert (
        cli_env["settings_sha256"]
        == toml_res.settings_sha256
        == ovr_res.settings_sha256
        == mcp_env["settings_sha256"]
    )
    # Same-workspace replay produces exact byte-for-byte identical output (miss vs cache hit)
    assert ovr_res.output.model_dump(mode="json") == replay_res.output.model_dump(mode="json")

    norm_cli = _normalize_output_for_parity(
        ConnectorsOutput.model_validate(cli_env["output"]).model_dump(mode="json")
    )
    norm_toml = _normalize_output_for_parity(toml_res.output.model_dump(mode="json"))
    norm_ovr = _normalize_output_for_parity(ovr_res.output.model_dump(mode="json"))
    norm_mcp = _normalize_output_for_parity(
        ConnectorsOutput.model_validate(mcp_env["output"]).model_dump(mode="json")
    )
    assert norm_cli == norm_toml == norm_ovr == norm_mcp
    assert norm_cli["structures_3d"][0]["source"] == "pdb:9PAR"

    # Also confirm MockTransport works identically through ExecutionRecorder + replay
    ws_http = tmp_path / "ws_http"
    ws_http.mkdir()
    http_calls = 0

    def _mock_handler(request: httpx.Request) -> httpx.Response:
        nonlocal http_calls
        http_calls += 1
        return httpx.Response(
            200,
            json=[
                {
                    "entryId": "AF-Q9PAR01-F1",
                    "uniprotAccession": "Q9PAR01",
                    "uniprotSequence": "MSKGEELFTGVVPIL",
                    "globalMetricValue": 91.5,
                }
            ],
        )

    transport = httpx.MockTransport(_mock_handler)
    rec_http = ExecutionRecorder(workspace_root=ws_http)
    with use_http_transport(transport):
        http_inp = ConnectorsInput(action="fetch", provider="alphafold_db", accession="Q9PAR01")
        http_set = ConnectorsSettings(use_cache=True, cache_ttl_hours=24.0)
        res_http = rec_http.run_tool(
            "connectors",
            http_inp.model_dump(mode="json"),
            settings_overrides=http_set.model_dump(mode="json"),
        )
        assert http_calls == 1
        assert rec_http.last_run_id is not None
        replayed_http = rec_http.replay(rec_http.last_run_id)
        assert http_calls == 1  # Disk cache hit on replay; no extra HTTP call
        assert res_http.output.model_dump(mode="json") == replayed_http.output.model_dump(mode="json")
