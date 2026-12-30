"""Wave 7 end-to-end verification tests: agent ergonomics, thinking modes, dynamic ports, enzyme sets, vectors, and inheritance.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import asyncio
import json
import random
import socket
import types
from pathlib import Path
from typing import Any

import pytest
from fastapi.testclient import TestClient
from nuklain.agent.fred import (
    AssistantDoneEvent,
    FredAgent,
    _build_completion_kwargs,
    _record_fred_turn,
    hydrate_workspace_context,
    load_llm_profile,
)
from nuklain.agent.guards import (
    build_compact_agent_tools,
    clamp_completion_max_tokens,
    compact_conversation_history,
)
from nuklain.agents import AgentRegistry, CliAgentRunner
from nuklain.daemon.construct_resolver import (
    extract_ephemeral_records_from_output,
    merge_additive_record_edits,
    normalize_agent_tool_args,
    resolve_construct_inputs,
)
from nuklain.daemon.net import bind_available_localhost_socket, probe_workspace_daemon
from nuklain.daemon.server import build_compact_mcp_tools, create_daemon_app, get_default_registry
from nuklain.identity import ATTRIBUTION, find_repo_root
from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.journal import ChangeJournal
from nuklain.model import (
    CurrentState,
    Feature,
    Primer,
    SequenceRecord,
    Structure3DRef,
    annotate_primer_tail_sites,
    chunk_sequence_80,
    compute_seq_sha256,
    project_interval_annotations,
)
from nuklain.registry.recorder import ExecutionRecorder, InvalidToolArgumentError
from nuklain.tools.digest.enzymes import (
    discover_enzyme_sets,
    get_merged_rebase_catalog,
    load_enzyme_set_names,
)


def _make_auth_headers(token: str = "wave7-test-token") -> dict[str, str]:
    return {"Authorization": f"Bearer {token}"}


def _seeded_dna(length: int, seed: int = 7) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _make_record(
    construct_id: str,
    seq: str,
    *,
    topology: str = "circular",
    features: list[Feature] | None = None,
    primers: list[Primer] | None = None,
    structures_3d: list[Structure3DRef] | None = None,
) -> SequenceRecord:
    return SequenceRecord(
        id=construct_id,
        name=construct_id,
        molecule="DNA",
        topology=topology,  # type: ignore[arg-type]
        current=CurrentState(
            length=len(seq),
            sha256=compute_seq_sha256(seq),
            seq=chunk_sequence_80(seq),
            features=features or [],
            primers=primers or [],
            structures_3d=structures_3d or [],
        ),
    )


def test_wave7_strict_validation_audit_log_and_journal_backup(tmp_path: Path) -> None:
    """Unknown keys are rejected with Valid input fields hint, audited to execution.jsonl, and overwrites journal-backed."""
    app = create_daemon_app(workspace_root=tmp_path, token="wave7-tok")
    client = TestClient(app)
    headers = _make_auth_headers("wave7-tok")

    # 1. Unknown key rejected on /mcp with clear Valid input fields message and JSONL record.
    mcp_resp = client.post(
        "/mcp",
        headers=headers,
        json={
            "jsonrpc": "2.0",
            "id": 10,
            "method": "tools/call",
            "params": {"name": "digest", "arguments": {"invented_param": "EcoRI"}},
        },
    )
    assert mcp_resp.status_code == 200
    payload = mcp_resp.json()
    assert payload["result"]["isError"] is True
    err_obj = json.loads(payload["result"]["content"][0]["text"])
    assert err_obj["status"] == "validation_error"
    assert "Unknown input key(s)" in err_obj["error"]
    assert "Valid input fields" in err_obj["error"]

    exec_log = tmp_path / ".nuklain" / "execution.jsonl"
    assert exec_log.exists()
    entries = [json.loads(line) for line in exec_log.read_text(encoding="utf-8").splitlines() if line.strip()]
    assert any(e.get("error_code") == "InvalidToolArgumentError" and e.get("surface") == "mcp" for e in entries)

    # 2. Direct recorder execution also raises InvalidToolArgumentError on bogus keys.
    reg = get_default_registry()
    rec = _make_record("tiny_rec", "GAATTC" + "ATGCGT" * 20)
    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=reg)
    with pytest.raises(InvalidToolArgumentError, match="Valid input fields"):
        recorder.run_tool("digest", {"record": rec, "bogus_flag": True})

    # 3. Overwriting an existing workspace file via `convert` creates a reversible ChangeJournal backup.
    existing = tmp_path / "exported.fasta"
    existing.write_text(">old_entry\nATGCATGCATGC\n", encoding="utf-8")
    journal = ChangeJournal(tmp_path)
    tx_before = len(journal.list_entries(limit=50))
    conv_resp = client.post(
        "/mcp",
        headers=headers,
        json={
            "jsonrpc": "2.0",
            "id": 11,
            "method": "tools/call",
            "params": {
                "name": "convert",
                "arguments": {
                    "record": rec.model_dump(mode="json"),
                    "output_path": "exported.fasta",
                    "to_format": "fasta",
                },
            },
        },
    )
    assert conv_resp.status_code == 200
    assert conv_resp.json()["result"]["isError"] is False
    assert "tiny_rec" in existing.read_text(encoding="utf-8")
    tx_after = journal.list_entries(limit=50)
    assert len(tx_after) > tx_before
    # Reverting latest journal tx restores original content.
    journal.revert(tx_after[0].tx_id)
    assert ">old_entry" in existing.read_text(encoding="utf-8")


def test_wave7_aliases_ephemeral_chaining_autoload_and_additive_merge(tmp_path: Path) -> None:
    """Safe camelCase/path/interval aliases, vector/workspace auto-load, ephemeral chaining, and additive merges work."""
    reg = get_default_registry()

    # CamelCase and safe parameter aliases
    norm_primer, norm_set, notes = normalize_agent_tool_args(
        "primer_design",
        {"targetStart": 50, "end": 450, "product_name": "ampA", "targetTm": 62.0},
        spec=reg.get("primer_design"),
    )
    assert norm_primer["target_start"] == 50
    assert norm_primer["target_end"] == 450
    assert norm_primer["name_prefix"] == "ampA"
    assert norm_set == {"target_tm": 62.0}
    assert any("Normalized" in n or "Mapped" in n for n in notes)

    norm_conv, _, _ = normalize_agent_tool_args(
        "convert",
        {"file_path": "clone.dna", "format": "snapgene"},
        spec=reg.get("convert"),
    )
    assert norm_conv["output_path"] == "clone.dna"
    assert norm_conv["to_format"] == "snapgene"

    norm_insp, _, _ = normalize_agent_tool_args(
        "seq_inspect",
        {"action": "export_protocol", "format": "markdown"},
        spec=reg.get("seq_inspect"),
    )
    assert norm_insp["protocol_format"] == "markdown"

    # Truly unknown key is preserved untouched so strict Pydantic validation rejects it cleanly
    norm_bad, _, _ = normalize_agent_tool_args("digest", {"invented_field": 1}, spec=reg.get("digest"))
    assert "invented_field" in norm_bad

    # Auto-load pBAD24 from vector library + workspace file by stem + ephemeral chaining
    insert_core = "ATG" + _seeded_dna(261, seed=19) + "TAA"
    (tmp_path / "gene_insert.fasta").write_text(f">gene_insert\n{insert_core}\n", encoding="utf-8")
    resolved_vec, vec_notes = resolve_construct_inputs(
        "digest",
        {"construct_id": "pBAD24", "enzymes": ["EcoRI", "HindIII"]},
        open_records={},
        active_construct_id=None,
        workspace_root=tmp_path,
    )
    assert isinstance(resolved_vec.get("record"), dict)
    assert resolved_vec["record"]["id"] == "pBAD24"
    assert any("pBAD24" in n for n in vec_notes)

    resolved_ws, _ = resolve_construct_inputs(
        "seq_inspect",
        {"construct_id": "gene_insert", "action": "overview"},
        open_records={},
        active_construct_id=None,
        workspace_root=tmp_path,
    )
    assert isinstance(resolved_ws.get("record"), dict)
    assert resolved_ws["record"]["current"]["length"] > 200

    # Ephemeral chaining from `pcr` output directly into `digest` without writing to disk
    tr = str.maketrans("ACGTacgt", "TGCAtgca")
    rev_anneal = insert_core[-20:].translate(tr)[::-1]
    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=reg)
    pcr_res = recorder.run_tool(
        "pcr",
        {
            "record": resolved_ws["record"],
            "fwd_primer": "GCGAATTC" + insert_core[:20],
            "rev_primer": "GCAAGCTT" + rev_anneal,
            "product_id": "ephem_amp",
        },
    )
    pcr_out_dict = pcr_res.output.model_dump(mode="json")
    ephem_recs = extract_ephemeral_records_from_output(pcr_out_dict)
    assert ephem_recs and ephem_recs[0]["id"] == "ephem_amp"
    ephem_pool = {r["id"]: r for r in ephem_recs}
    chained_args, _ = resolve_construct_inputs(
        "digest",
        {"construct_id": "ephem_amp", "enzymes": ["EcoRI", "HindIII"]},
        open_records={},
        active_construct_id=None,
        workspace_root=tmp_path,
        ephemeral_records=ephem_pool,
    )
    assert chained_args["record"]["id"] == "ephem_amp"

    # Additive merge preserves earlier primers/features across turns
    existing_raw = _make_record(
        "vec_live",
        "ATGC" * 60,
        features=[Feature(id="f1", type="promoter", label="pBAD", start=0, end=40, strand=1)],
        primers=[Primer(id="p1", name="P1", start=0, end=20, strand=1, sequence="ATGC" * 5)],
    ).model_dump(mode="json")
    incoming_raw = _make_record(
        "vec_live",
        "ATGC" * 60,
        features=[Feature(id="f2", type="CDS", label="orf", start=60, end=180, strand=1)],
        primers=[Primer(id="p2", name="P2", start=80, end=100, strand=-1, sequence="GCAT" * 5)],
    ).model_dump(mode="json")
    merged = merge_additive_record_edits(existing_raw, incoming_raw, tool_name="primer_design")
    merged_feat_ids = {f["id"] for f in merged["current"]["features"]}
    merged_primer_ids = {p["id"] for p in merged["current"]["primers"]}
    assert {"f1", "f2"} <= merged_feat_ids
    assert {"p1", "p2"} <= merged_primer_ids


def test_wave7_thinking_modes_http400_fallback_and_compact_schemas(tmp_path: Path) -> None:
    """Thinking modes (off/fast/auto/deep), HTTP 400 fallback, CLI bwrap propagation, and <36 KB schemas hold."""
    reg = get_default_registry()
    fred_tools = build_compact_agent_tools(reg)
    mcp_tools = build_compact_mcp_tools(reg)
    assert len(json.dumps(fred_tools)) < 36_000
    assert len(json.dumps(mcp_tools)) < 36_000

    msgs = [{"role": "user", "content": "Design multi-fragment SOE-PCR cloning into pBAD24"}]
    for mode, want_think in [("off", False), ("fast", False), ("auto", True), ("deep", True)]:
        prof = load_llm_profile("local_openai_compat", thinking_mode=mode)  # type: ignore[arg-type]
        assert prof.thinking_mode == mode
        kwargs = _build_completion_kwargs(
            prof,
            messages=msgs,
            max_tokens=1024,
            user_prompt="Design multi-fragment SOE-PCR cloning into pBAD24",
            thinking_mode=mode,  # type: ignore[arg-type]
        )
        ctk = kwargs["extra_body"]["chat_template_kwargs"]
        assert ctk["enable_thinking"] is want_think
        if want_think:
            assert kwargs["extra_body"]["thinking_token_budget"] > 0
        else:
            assert "thinking_token_budget" not in kwargs["extra_body"]

    # Simple non-complex prompt under `auto` deliberately stays fast without burning thinking budget
    prof_auto = load_llm_profile("local_openai_compat", thinking_mode="auto")
    simple_kwargs = _build_completion_kwargs(
        prof_auto,
        messages=[{"role": "user", "content": "Inspect plasmid"}],
        max_tokens=1024,
        user_prompt="Inspect plasmid",
        thinking_mode="auto",
    )
    assert simple_kwargs["extra_body"]["chat_template_kwargs"]["enable_thinking"] is False

    prof_deep = load_llm_profile("local_openai_compat", thinking_mode="deep")
    stripped = _build_completion_kwargs(
        prof_deep,
        messages=msgs,
        max_tokens=1024,
        user_prompt="Design multi-fragment SOE-PCR cloning into pBAD24",
        thinking_mode="deep",
        strip_thinking_budget=True,
    )
    assert "thinking_token_budget" not in stripped["extra_body"]

    # Mock AsyncOpenAI client raising HTTP 400 on `thinking_token_budget`, then succeeding after strip
    seen_budgets: list[bool] = []

    class _MockStream:
        def __init__(self, text: str) -> None:
            self._chunks = [
                types.SimpleNamespace(
                    choices=[
                        types.SimpleNamespace(
                            delta=types.SimpleNamespace(reasoning_content=None, content=text, tool_calls=None),
                            message=None,
                        )
                    ]
                )
            ]

        def __aiter__(self) -> _MockStream:
            self._idx = 0
            return self

        async def __anext__(self) -> Any:
            if self._idx >= len(self._chunks):
                raise StopAsyncIteration
            ch = self._chunks[self._idx]
            self._idx += 1
            return ch

    class _MockCompletions:
        async def create(self, **kw: Any) -> Any:
            has_budget = "thinking_token_budget" in (kw.get("extra_body") or {})
            seen_budgets.append(has_budget)
            if has_budget:
                raise RuntimeError("Error code: 400 - Extra inputs are not permitted: thinking_token_budget")
            return _MockStream("Verified fallback completion.")

    mock_client = types.SimpleNamespace(chat=types.SimpleNamespace(completions=_MockCompletions()))
    agent = FredAgent(
        registry=reg,
        profile=prof_deep,
        workspace_root=tmp_path,
        client=mock_client,
    )

    async def _run_turn() -> tuple[list[Any], bool]:
        evs: list[Any] = []
        ws_ctx = hydrate_workspace_context(workspace_root=tmp_path)
        async for ev in agent.stream_turn("Inspect active workspace", context=ws_ctx, thinking_mode="deep"):
            evs.append(ev)
        return evs, agent._strip_thinking_budget

    events, stripped_flag = asyncio.run(_run_turn())
    assert seen_budgets == [True, False]
    assert stripped_flag is True
    assert any(isinstance(e, AssistantDoneEvent) and "fallback completion" in e.content for e in events)

    # CLI Runner env propagation + bwrap script inspection
    runner = CliAgentRunner()
    defn = AgentRegistry.discover().get("opencode-local")
    assert defn is not None
    env = runner.build_env(
        defn,
        workspace_root=tmp_path,
        target_dir=tmp_path,
        env_overrides={"NUKLAIN_THINKING_MODE": "deep"},
    )
    assert env["NUKLAIN_THINKING_MODE"] == "deep"

    root = find_repo_root()
    oc_sh = (root / "scripts" / "agents" / "nkl-opencode-bwrap.sh").read_text(encoding="utf-8")
    agy_sh = (root / "scripts" / "agents" / "nkl-agy-bwrap.sh").read_text(encoding="utf-8")
    assert "NUKLAIN_THINKING_MODE" in oc_sh
    assert "enable_thinking" in oc_sh
    assert "--thinking" in oc_sh
    assert "NUKLAIN_THINKING_MODE" in agy_sh


def test_wave7_dynamic_port_fallback_and_workspace_probe(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Dynamic socket binding skips occupied ports cleanly, and probe_workspace_daemon distinguishes workspaces."""
    blocker = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    blocker.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
    try:
        blocker.bind(("127.0.0.1", 0))
        blocker.listen(1)
        busy_port = int(blocker.getsockname()[1])

        bound_sock, chosen_port = bind_available_localhost_socket("127.0.0.1", preferred_port=busy_port, max_probes=8)
        try:
            assert chosen_port > busy_port
            assert chosen_port <= busy_port + 8
        finally:
            bound_sock.close()
    finally:
        blocker.close()

    # probe_workspace_daemon distinguishes matching vs foreign workspace_root
    ws_target = (tmp_path / "ws_a").resolve()
    ws_foreign = (tmp_path / "ws_b").resolve()
    ws_target.mkdir()
    ws_foreign.mkdir()
    (ws_target / ".nuklain").mkdir()
    (ws_target / ".nuklain" / "daemon.json").write_text(
        json.dumps({"port": 8766, "url": "http://127.0.0.1:8766", "workspace_root": str(ws_target)}),
        encoding="utf-8",
    )
    (ws_foreign / ".nuklain").mkdir()
    (ws_foreign / ".nuklain" / "daemon.json").write_text(
        json.dumps({"port": 8765, "url": "http://127.0.0.1:8765", "workspace_root": str(ws_target)}),
        encoding="utf-8",
    )

    class _FakeResp:
        status = 200

        def __init__(self, body: dict[str, Any]) -> None:
            self._data = json.dumps(body).encode("utf-8")

        def read(self) -> bytes:
            return self._data

        def __enter__(self) -> _FakeResp:
            return self

        def __exit__(self, *args: object) -> None:
            return None

    class _FakeOpener:
        def open(self, req: Any, timeout: float = 0.5) -> _FakeResp:  # noqa: ARG002
            url = str(getattr(req, "full_url", req))
            if ":8765/" in url:
                return _FakeResp({"status": "ok", "workspace_root": str(ws_foreign)})
            if ":8766/" in url:
                return _FakeResp({"status": "ok", "workspace_root": str(ws_target)})
            raise OSError("connection refused")

    monkeypatch.setattr("nuklain.daemon.net.urllib.request.build_opener", lambda *_args: _FakeOpener())
    found = probe_workspace_daemon(ws_target)
    assert found is not None
    assert found["port"] == 8766
    assert Path(found["workspace_root"]).resolve() == ws_target
    assert probe_workspace_daemon(ws_foreign) is None


def test_wave7_enzyme_sets_api_and_canonical_pbad_vectors(tmp_path: Path) -> None:
    """Curated 47-enzyme standard_cloning set, 5 .txt presets, /api/enzymes/sets, and canonical pBAD/pETDuet vectors work."""
    std_names = load_enzyme_set_names("standard_cloning")
    assert len(std_names) == 47
    assert {"EcoRI", "BamHI", "HindIII", "BsaI", "DpnI"} <= set(std_names)

    sets = discover_enzyme_sets()
    set_ids = {s["id"] for s in sets}
    assert {"standard_cloning", "mcs_polylinker", "golden_gate_type_iis", "blunt_cutters", "rare_8_cutters"} <= set_ids
    assert len(get_merged_rebase_catalog(preset="standard_cloning")) == 47

    app = create_daemon_app(workspace_root=tmp_path, token="wave7-tok")
    client = TestClient(app)
    headers = _make_auth_headers("wave7-tok")

    get_resp = client.get("/api/enzymes/sets", headers=headers)
    assert get_resp.status_code == 200
    assert any(s["id"] == "standard_cloning" and s["count"] == 47 for s in get_resp.json()["sets"])

    post_resp = client.post(
        "/api/enzymes/sets",
        headers=headers,
        json={"name": "lab_favorites", "text": "# My lab picks\nEcoRI\nBamHI\nNotI\nHindIII\n"},
    )
    assert post_resp.status_code == 200
    assert post_resp.json()["set"]["count"] == 4
    assert (tmp_path / ".nuklain" / "enzyme_sets" / "lab_favorites.txt").exists()

    # Load all 4 canonical Expression/T7 vectors and verify unique 1x MCS cuts
    reg = get_default_registry()
    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=reg)
    expected_mcs = {
        "pBAD24": ("EcoRI", "HindIII"),
        "pBAD18": ("EcoRI", "HindIII"),
        "pBAD33": ("SacI", "HindIII"),
        "pETDuet_1": ("NcoI", "HindIII"),
    }
    fetched_rec_dict: dict[str, Any] = {}
    for vec_name, mcs_enzymes in expected_mcs.items():
        fetched = recorder.run_tool(
            "connectors",
            {"provider": "vector_library", "action": "fetch", "accession": vec_name},
        )
        fetched_out = fetched.output.model_dump(mode="json")
        rec_dict = fetched_out["record"]
        fetched_rec_dict = rec_dict
        assert rec_dict["topology"] == "circular"
        dig = recorder.run_tool(
            "digest",
            {"record": rec_dict, "enzymes": list(mcs_enzymes)},
        )
        dig_out = dig.output.model_dump(mode="json")
        assert len(dig_out["fragments"]) == 2
        for enz_name in mcs_enzymes:
            assert sum(1 for s in dig_out["cuts"] if s["enzyme"] == enz_name) == 1

    # Also save and reload via snapgene/.dna or .nkl to confirm attribution-safe roundtrip
    pbad_out = tmp_path / "pBAD24_copy.dna"
    save_sequence(SequenceRecord.model_validate(fetched_rec_dict), pbad_out)
    reloaded = load_sequence(pbad_out)
    assert reloaded.topology == "circular"
    assert ATTRIBUTION.startswith("Developed with Google Antigravity")


def test_wave7_full_annotation_primer_3d_and_tail_inheritance(tmp_path: Path) -> None:
    """Partial features, CDS codon_start phase, internal primers, 3D refs, and 5' tail sites inherit across cloning ops."""
    # Construct with non-repetitive ORF/CDS (100..406), internal primer (130..152), 3D ref (120..300), EcoRI/HindIII sites
    body = "ATG" + _seeded_dna(300, seed=31) + "TAA"  # 306 bp CDS
    parent_seq = ("A" * 50) + "GAATTC" + ("C" * 44) + body + ("G" * 50) + "AAGCTT" + ("T" * 100)
    cds_start = 100
    cds_end = cds_start + len(body)
    parent = _make_record(
        "parent_tpl",
        parent_seq,
        topology="circular",
        features=[
            Feature(id="cds_gfp", type="CDS", label="sfGFP", start=cds_start, end=cds_end, strand=1, qualifiers={"codon_start": ["1"]}),
            Feature(id="prom_t7", type="promoter", label="T7", start=10, end=45, strand=1),
        ],
        primers=[
            Primer(id="seq_p1", name="SeqP1", start=cds_start + 30, end=cds_start + 52, strand=1, sequence=parent_seq[cds_start + 30 : cds_start + 52]),
        ],
        structures_3d=[
            Structure3DRef(id="pdb_1gfl", source="rcsb", accession="1GFL", chain="A", dna_start=cds_start + 20, dna_end=cds_start + 200),
        ],
    )
    parent_dict = parent.model_dump(mode="json")

    # 1. Core projection helper preserves partial=True + shifted codon_start + primer + 3D overlap
    proj_feats, proj_primers, proj_3d = project_interval_annotations(
        parent,
        extract_start=cds_start + 5,
        extract_len=180,
        lead_offset=10,
        total_out_len=200,
        out_topology="linear",
        include_partial=True,
    )
    assert len(proj_feats) == 1
    assert proj_feats[0].id.endswith("_part")
    assert proj_feats[0].qualifiers.get("partial") is True
    assert proj_feats[0].qualifiers.get("codon_start") == 2  # shifted by (5 % 3) = 2 -> phase 2!
    assert len(proj_primers) == 1
    assert proj_primers[0].start == 10 + 25
    assert len(proj_3d) == 1

    # 2. 5'-tail restriction annotation
    tail_feats = annotate_primer_tail_sites(
        "GCGAATTC" + body + "AAGCTTCG",
        lead_tail_len=8,
        trail_tail_len=8,
    )
    assert any("EcoRI" in f.label for f in tail_feats)
    assert any("HindIII" in f.label for f in tail_feats)

    reg = get_default_registry()
    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=reg)

    # 3. `pcr` with EcoRI/HindIII tails inherits full CDS + primer + 3D + tail site features
    fwd_tail = "GCGAATTC" + parent_seq[cds_start : cds_start + 22]
    rev_core = parent_seq[cds_end - 22 : cds_end]
    tr = str.maketrans("ACGTacgt", "TGCAtgca")
    rev_tail = "GCAAGCTT" + rev_core.translate(tr)[::-1]
    pcr_out = recorder.run_tool(
        "pcr",
        {"record": parent_dict, "fwd_primer": fwd_tail, "rev_primer": rev_tail, "product_id": "pcr_inherited"},
    )
    pcr_rec = SequenceRecord.model_validate(pcr_out.output.model_dump(mode="json")["record"])
    assert any(f.type == "CDS" and f.label == "sfGFP" for f in pcr_rec.current.features)
    assert any("EcoRI" in f.label for f in pcr_rec.current.features)
    assert len(pcr_rec.current.primers) >= 1
    assert len(pcr_rec.current.structures_3d) == 1

    # 4. `seq_edit(operation="slice")` and `digest` preserve partial features + internal primers + 3D refs
    slice_out = recorder.run_tool(
        "seq_edit",
        {"record": parent_dict, "operation": "slice", "start": cds_start + 6, "end": cds_end},
    )
    slice_rec = SequenceRecord.model_validate(slice_out.output.model_dump(mode="json")["record"])
    assert any(f.qualifiers.get("partial") is True and f.type == "CDS" for f in slice_rec.current.features)
    assert len(slice_rec.current.primers) == 1
    assert len(slice_rec.current.structures_3d) == 1

    dig_out = recorder.run_tool(
        "digest",
        {"record": parent_dict, "enzymes": ["EcoRI", "HindIII"]},
    )
    dig_frags = [SequenceRecord.model_validate(f["record"]) for f in dig_out.output.model_dump(mode="json")["fragments"]]
    cds_frag = next(r for r in dig_frags if any(feat.type == "CDS" for feat in r.current.features))
    assert len(cds_frag.current.primers) == 1
    assert len(cds_frag.current.structures_3d) == 1

    # 5. `soe_pcr` preserves features, internal primers, and 3D refs into fused construct
    part_a_dict = _make_record(
        "part_a",
        body,
        topology="linear",
        features=[Feature(id="cds_a", type="CDS", label="sfGFP", start=0, end=len(body), strand=1)],
        primers=parent.current.primers,
        structures_3d=parent.current.structures_3d,
    ).model_dump(mode="json")
    part_b_seq = _seeded_dna(240, seed=41) + "TAA"
    part_b_dict = _make_record(
        "part_b",
        part_b_seq,
        topology="linear",
        features=[Feature(id="cds_b", type="CDS", label="mCherry", start=0, end=len(part_b_seq), strand=1)],
    ).model_dump(mode="json")
    soe_out = recorder.run_tool(
        "soe_pcr",
        {
            "fragments": [
                {"record": part_a_dict, "linker_id": "GGGGS", "strip_stop_codon": True},
                {"record": part_b_dict},
            ],
            "product_id": "soe_fused",
        },
    )
    soe_rec = SequenceRecord.model_validate(soe_out.output.model_dump(mode="json")["record"])
    soe_labels = {f.label for f in soe_rec.current.features}
    assert any("sfGFP" in lbl for lbl in soe_labels)
    assert any("mCherry" in lbl for lbl in soe_labels)

    # 6. `golden_gate` preserves features across assembled circular plasmid
    gg_part1 = "GCGGTCTCA" + "AATG" + _seeded_dna(120, seed=51) + "GCTT" + "TGAGACCGC"
    gg_part2 = "GCGGTCTCA" + "GCTT" + _seeded_dna(120, seed=52) + "AATG" + "TGAGACCGC"
    gg1_dict = _make_record("gg1", gg_part1, topology="linear", features=[Feature(id="ggf1", type="CDS", label="Part1", start=13, end=13 + 120, strand=1)]).model_dump(mode="json")
    gg2_dict = _make_record("gg2", gg_part2, topology="linear", features=[Feature(id="ggf2", type="terminator", label="Part2Term", start=13, end=13 + 120, strand=1)]).model_dump(mode="json")
    gg_out = recorder.run_tool(
        "golden_gate",
        {"records": [gg1_dict, gg2_dict], "product_id": "gg_assembled"},
    )
    gg_rec = SequenceRecord.model_validate(gg_out.output.model_dump(mode="json")["record"])
    assert gg_rec.topology == "circular"
    gg_labels = {f.label for f in gg_rec.current.features}
    assert "Part1" in gg_labels and "Part2Term" in gg_labels


def test_pcr_cloning_wizard_and_fred_tool_resilience(tmp_path: Path) -> None:
    """Verify tool resilience fixes (primer_design action & TSV redirection, workspace_ops limit ceiling) and pcr_cloning wizard."""
    reg = get_default_registry()
    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=reg)

    # 1. primer_design accepts 'action' and redirects '.tsv' output_path without crashing
    template_seq = "ATGCGTACCATGGCGATCGATCGATCGATCGATCGAACGTGATAGCTAGCTAGCTAGCTAATAA"
    tsv_out = tmp_path / "test_primers.tsv"
    res = recorder.run_tool(
        "primer_design",
        {
            "action": "unused_action",
            "sequence": template_seq,
            "target_start": 0,
            "target_end": len(template_seq),
            "output_path": str(tsv_out),
        },
    )
    assert res.output.best_pair is not None
    assert tsv_out.exists()
    assert "primer_F" in tsv_out.read_text(encoding="utf-8")

    # 2. workspace_ops accepts limit > 500 without validation error
    ops_res = recorder.run_tool(
        "workspace_ops",
        {
            "action": "list_files",
            "path": ".",
            "limit": 4096,
        },
    )
    assert ops_res.output.action == "list_files"

    # 3. pcr_cloning wizard is registered and runnable via wizard_run tool
    insert_file = tmp_path / "insert_source.nkl"
    save_sequence(SequenceRecord.from_sequence("ATGCCCTTTGGGCCCTTTGGGCCCTTTTAA", id="insert_gene"), insert_file)
    vector_file = tmp_path / "pET15b.nkl"
    save_sequence(SequenceRecord.from_sequence("CCATGG" + ("A" * 500) + "CTCGAG" + ("G" * 500), id="pET15b", topology="circular"), vector_file)

    wiz_res = recorder.run_tool(
        "wizard_run",
        {
            "wizard_id": "pcr_cloning",
            "inputs": {
                "insert_template": str(insert_file),
                "vector": str(vector_file),
                "fwd_enzyme": "NcoI",
                "rev_enzyme": "XhoI",
                "product_name": "pET15b_TestGene",
            },
        },
    )
    assert wiz_res.output.status in ("completed", "warning")
    assert (tmp_path / "pET15b_TestGene.nkl").exists()


def test_fred_history_compaction_and_turn_logging(tmp_path: Path) -> None:
    """Verify oversized multi-turn Fred histories compact cleanly and turn diagnostics are logged."""
    huge_tool_json = json.dumps(
        {
            "status": "ok",
            "summary": "Cloned pET15b_Hcp2",
            "product_id": "pET15b_Hcp2",
            "wizard_id": "pcr_cloning",
            "payload": "X" * 30_000,
        }
    )
    messages: list[dict[str, Any]] = [
        {"role": "system", "content": "System instructions"},
        {"role": "user", "content": "Clone Hcp2 into pET15b"},
        {
            "role": "assistant",
            "content": None,
            "tool_calls": [
                {
                    "id": f"call_{i}",
                    "type": "function",
                    "function": {"name": "wizard_run", "arguments": "{}"},
                }
                for i in range(5)
            ],
        },
        *[
            {"role": "tool", "tool_call_id": f"call_{i}", "content": huge_tool_json}
            for i in range(5)
        ],
        {"role": "assistant", "content": "Cloned pET15b_Hcp2 successfully."},
        {"role": "user", "content": "Now design sequencing primers for the insert junction."},
    ]

    # Before compaction, 150k+ chars (> 50k est tokens) starves output budget down to 1 token.
    assert clamp_completion_max_tokens(131072, messages, None, model_ctx_limit=48_000) == 1

    compacted, did_compact = compact_conversation_history(
        messages,
        tools=None,
        model_ctx_limit=48_000,
        min_output_tokens=4096,
    )
    assert did_compact is True
    assert compacted[0]["role"] == "system"
    assert compacted[0]["content"] == "System instructions"
    assert compacted[-1] == {
        "role": "user",
        "content": "Now design sequencing primers for the insert junction.",
    }
    assert clamp_completion_max_tokens(131072, compacted, None, model_ctx_limit=48_000) >= 4096

    # Verify turn diagnostic log appends valid JSONL entries.
    _record_fred_turn(
        tmp_path,
        {
            "timestamp_utc": "2026-11-23T00:00:00Z",
            "turn_id": "fred_test123",
            "profile": "scicore_openai_compat",
            "model": "Qwen3.8-Flash-Next-FP8",
            "agent_name": "fred-local",
            "user_prompt_preview": "Now design sequencing primers",
            "messages_count": len(compacted),
            "history_compacted": did_compact,
            "clamped_max_tokens": clamp_completion_max_tokens(131072, compacted, None, model_ctx_limit=48_000),
            "steps_taken": 1,
            "tool_calls_count": 0,
            "stop_reason": "ok",
            "final_text_preview": "Done.",
        },
    )
    turns_file = tmp_path / ".nuklain" / "fred_turns.jsonl"
    assert turns_file.is_file()
    lines = [line for line in turns_file.read_text(encoding="utf-8").splitlines() if line.strip()]
    assert len(lines) == 1
    parsed = json.loads(lines[0])
    assert parsed["turn_id"] == "fred_test123"
    assert parsed["history_compacted"] is True
    assert parsed["clamped_max_tokens"] >= 4096


