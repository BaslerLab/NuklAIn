"""Unit tests for history DAG, compact `.nkl` serializer, and pluggable storage backends.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import time
from datetime import UTC, datetime, timedelta
from pathlib import Path

import pytest
from nuklain.history import (
    apply_patch_fwd,
    apply_patch_rev,
    checkout_state,
    diff_ops,
    diff_states,
    record_operation,
)
from nuklain.io.nkl_json import dumps_nkl, load_nkl, loads_nkl, save_nkl
from nuklain.model import (
    AncestorRef,
    Feature,
    HistoryNode,
    HistoryPatch,
    Primer,
    SequenceRecord,
    Structure3DRef,
    chunk_sequence_80,
    compute_seq_sha256,
)
from nuklain.storage import (
    ExecutionLogRecord,
    HistoryStore,
    HybridHistoryStore,
    InlineHistoryStore,
    JsonlLogStore,
    LogStore,
    RecordNotFoundError,
    SQLiteHistoryStore,
    SQLiteLogStore,
    create_history_store,
    create_log_store,
    load_logging_config,
    load_storage_config,
)


def _make_sample_record(seq_len: int = 200) -> SequenceRecord:
    base_unit = "ATGGCTAGCGATCGATCGAT"
    seq = (base_unit * ((seq_len // len(base_unit)) + 1))[:seq_len]
    return SequenceRecord.from_sequence(
        seq,
        id="pTestVec",
        name="pTest Vector",
        topology="circular",
        features=[
            Feature(id="f1", start=10, end=70, strand=1, type="CDS", label="GeneA", color="#2ecc71"),
            Feature(id="f2", start=120, end=170, strand=-1, type="promoter", label="P_lac"),
        ],
        primers=[
            Primer(id="p1", name="Fwd_1", sequence="ATGGCTAG", start=10, end=18, strand=1, tm=60.5),
        ],
        structures_3d=[
            Structure3DRef(id="s1", source="pdb:2B3P", chain="A", dna_start=10, dna_end=70),
        ],
    )


def _make_log_record(
    run_id: str,
    *,
    tool_id: str = "digest",
    status: str = "ok",
    duration_ms: float = 12.5,
    ts: datetime | None = None,
    secret_payload: str | None = None,
) -> ExecutionLogRecord:
    timestamp = (ts or datetime.now(UTC)).isoformat()
    settings: dict[str, object] = {"enzyme": "EcoRI"}
    if secret_payload is not None:
        settings["api_key"] = secret_payload
        settings["nested"] = {"authorization": f"Bearer {secret_payload}"}
    return ExecutionLogRecord(
        run_id=run_id,
        timestamp_utc=timestamp,
        surface="cli",
        tool_id=tool_id,
        tool_version="0.1.0",
        status=status,  # type: ignore[arg-type]
        duration_ms=duration_ms,
        input_summary={"record_id": "pTestVec", "token": secret_payload or "none"},
        effective_settings=settings,
        settings_sha256="sha256:0000",
        output_summary={"fragments": 2},
        replay_spec={"tool_id": tool_id, "args": ["--enzyme", "EcoRI"]},
    )


def test_history_patch_operations_and_immutability() -> None:
    """Forward and reverse patches update length, sha256, 80-col seq, and features immutably."""
    rec = _make_sample_record(180)
    orig_dump = dumps_nkl(rec)

    # 1. Insert, replace, delete, rotate, feat_add, feat_del via record_operation
    rec1 = record_operation(rec, tool="seq_edit", fwd=[{"ins": [20, "ggggtttt"]}], params={"op": "ins"})
    assert rec1.head_op == "op_0001"
    assert rec1.current.length == 188
    assert rec1.sequence_str()[20:28] == "GGGGTTTT"
    assert rec1.current.sha256 == compute_seq_sha256(rec1.sequence_str())
    assert all(len(c) <= 80 for c in rec1.current.seq)
    assert dumps_nkl(rec) == orig_dump

    rec2 = record_operation(rec1, tool="seq_edit", fwd=[{"rep": [0, 4, "CCCC"]}])
    assert rec2.sequence_str()[:4] == "CCCC"

    rec3 = record_operation(
        rec2,
        tool="seq_edit",
        fwd=[
            {"rot": 25},
            {"feat_del": "f2"},
            {"feat_add": {"id": "f3", "start": 5, "end": 30, "type": "CDS", "label": "Tag"}},
        ],
    )
    assert len(rec3.history) == 3
    assert {f.id for f in rec3.current.features} == {"f1", "f3"}

    # Check out op_0001 and create a branch op_0004
    checked_1 = checkout_state(rec3, "op_0001")
    assert checked_1.head_op == "op_0001"
    assert checked_1.current == rec1.current
    assert len(checked_1.history) == 3  # non-destructive

    rec4 = record_operation(checked_1, tool="seq_edit", fwd=[{"del": [160, 10]}])  # circular wrap del
    assert rec4.head_op == "op_0004"
    assert rec4.current.length == 188 - (188 - 160 + 10)

    # Cross-branch checkout back to op_0003 and root (None)
    back_to_3 = checkout_state(rec4, "op_0003")
    assert back_to_3.current == rec3.current
    back_to_root = checkout_state(rec4, None)
    assert back_to_root.head_op is None
    assert back_to_root.current == rec.current

    # Diff between branch endpoints
    d = diff_ops(rec4, "op_0003", "op_0004")
    assert d.sequence_changed is True
    assert apply_patch_fwd(back_to_3, d.patch).current.seq == rec4.current.seq
    assert apply_patch_rev(rec4, d.patch).current.seq == back_to_3.current.seq
    direct_diff = diff_states(back_to_3, rec4)
    assert direct_diff.patch == d.patch


def test_history_error_conditions_and_merge_checkout() -> None:
    """Invalid spans/linear rotations raise ValueError; merge ancestor checkout works."""
    linear = SequenceRecord.from_sequence("ACGTACGTACGT", id="lin1", topology="linear")
    with pytest.raises(ValueError, match="linear"):
        apply_patch_fwd(linear, [{"rot": 3}])
    with pytest.raises(ValueError, match="linear"):
        apply_patch_fwd(linear, [{"del": [8, 2]}])
    with pytest.raises(ValueError, match="duplicate"):
        apply_patch_fwd(
            linear,
            [{"feat_add": {"id": "f1", "start": 0, "end": 4}}, {"feat_add": {"id": "f1", "start": 4, "end": 8}}],
        )
    with pytest.raises(ValueError, match="unknown feature"):
        apply_patch_fwd(linear, [{"feat_del": "missing"}])
    with pytest.raises(KeyError):
        checkout_state(linear, "op_9999")

    # Multi-parent Gibson-like DAG with embedded secondary ancestor
    backbone_seq = "AAAAATTTTTCCCCCGGGGG"
    insert_seq = "ATATATATAT"
    bb_sha = compute_seq_sha256(backbone_seq)
    ins_sha = compute_seq_sha256(insert_seq)

    merged = SequenceRecord(
        id="pMerged",
        topology="circular",
        head_op="op_0003",
        current=SequenceRecord.from_sequence(
            "AAAAATTTTTATATATATATGGGG", id="tmp"
        ).current,
        ancestors={
            bb_sha: AncestorRef(name="BB", topology="circular", length=len(backbone_seq), seq=chunk_sequence_80(backbone_seq)),
            ins_sha: AncestorRef(name="INS", topology="linear", length=len(insert_seq), seq=chunk_sequence_80(insert_seq)),
        },
        history=[
            HistoryNode(
                op="op_0001",
                parents=[bb_sha],
                tool="digest",
                patch=HistoryPatch(fwd=[{"del": [10, 15]}], rev=[{"ins": [10, "CCCCC"]}]),
            ),
            HistoryNode(
                op="op_0002",
                parents=[ins_sha],
                tool="pcr",
                patch=HistoryPatch(fwd=[{"ins": [0, "GG"]}], rev=[{"del": [0, 2]}]),
            ),
            HistoryNode(
                op="op_0003",
                parents=["op_0001", "op_0002"],
                tool="gibson",
                patch=HistoryPatch(
                    fwd=[{"ins": [10, "ATATATATAT"]}, {"del": [24, 25]}],
                    rev=[{"ins": [24, "G"]}, {"del": [10, 20]}],
                ),
            ),
        ],
    )
    # Primary parent op_0001 restores via reverse patch
    s1 = checkout_state(merged, "op_0001")
    assert s1.sequence_str() == "AAAAATTTTTGGGGG"
    # Secondary branch op_0002 reconstructs via embedded ancestor
    s2 = checkout_state(merged, "op_0002")
    assert s2.sequence_str() == "GGATATATATAT"


def test_checkout_latency_under_one_millisecond() -> None:
    """Checking out historical states across a 50-op 10 kb plasmid runs in <1 ms."""
    rec = _make_sample_record(10_000)
    for i in range(50):
        pos = (i * 137) % rec.current.length
        rec = record_operation(rec, tool="seq_edit", fwd=[{"ins": [pos, "ACGT"]}])

    # Warm-up call
    _ = checkout_state(rec, "op_0010")

    iterations = 20
    t0 = time.perf_counter()
    for idx in range(iterations):
        target = f"op_{(idx % 50) + 1:04d}"
        restored = checkout_state(rec, target)
        assert restored.head_op == target
    elapsed_ms_per_checkout = ((time.perf_counter() - t0) * 1000.0) / iterations
    assert elapsed_ms_per_checkout < 1.0, f"checkout took {elapsed_ms_per_checkout:.3f} ms"


def test_nkl_json_compact_format_sorting_and_gzip_roundtrip(tmp_path: Path) -> None:
    """`.nkl` omits defaults/None, chunks 80 cols, formats compact single lines, and handles .nkl.gz."""
    seq = "atgc" * 45  # 180 bp
    rec = SequenceRecord(
        id="pCompact",
        topology="circular",
        molecule="DNA",
        head_op="op_0002",
        current=SequenceRecord.from_sequence(
            seq,
            id="pCompact",
            features=[
                Feature(id="f_b", start=100, end=140, strand=1, type="CDS", label="Beta"),
                Feature(id="f_a", start=10, end=50, strand=-1, type="misc_feature", label=""),
            ],
            primers=[
                Primer(id="p_b", name="B", start=90, end=110),
                Primer(id="p_a", name="A", start=5, end=25),
            ],
            structures_3d=[
                Structure3DRef(id="s_b", source="pdb:9XYZ", dna_start=100, dna_end=140),
                Structure3DRef(id="s_a", source="pdb:1ABC", dna_start=10, dna_end=50),
            ],
        ).current,
        ancestors={
            "sha256:bbbb": AncestorRef(name="AncB", topology="linear", length=50),
            "sha256:aaaa": AncestorRef(name="AncA", topology="circular", length=100, seq=chunk_sequence_80("A" * 100)),
        },
        # Intentionally pass history out of topological order to test deterministic DAG sort.
        history=[
            HistoryNode(op="op_0002", parents=["op_0001"], tool="pcr", patch=HistoryPatch(fwd=[{"ins": [0, "AA"]}])),
            HistoryNode(op="op_0001", parents=["sha256:aaaa"], tool="digest", patch=HistoryPatch(fwd=[{"del": [0, 2]}])),
        ],
    )

    text = dumps_nkl(rec)
    parsed = json.loads(text)
    assert parsed["schema"] == "nkl/1.0"
    # Defaults & None omitted
    assert "molecule" not in parsed
    assert "topology" not in parsed
    assert "methylation" not in parsed["current"]
    assert "notes" not in parsed["current"]

    # Deterministic sorting + 1 compact line per feature/primer/structure/history entry
    lines = text.splitlines()
    feat_lines = [ln for ln in lines if '"id":"f_' in ln]
    assert len(feat_lines) == 2
    assert '"id":"f_a"' in feat_lines[0] and '"id":"f_b"' in feat_lines[1]
    # Defaults inside Feature (`strand: 1`, `type: "misc_feature"`, `label: ""`) omitted
    assert '"strand"' not in feat_lines[1]
    assert '"type"' not in feat_lines[0]
    assert '"label"' not in feat_lines[0]
    assert '"strand":-1' in feat_lines[0]

    # 80-col chunking in seq
    assert [len(chunk) for chunk in parsed["current"]["seq"]] == [80, 80, 20]

    # History sorted topologically (op_0001 before op_0002) on single lines
    hist_lines = [ln for ln in lines if '"op":"op_' in ln]
    assert len(hist_lines) == 2
    assert '"op":"op_0001"' in hist_lines[0]
    assert '"op":"op_0002"' in hist_lines[1]

    # Byte-identical round-trip for .nkl and .nkl.gz
    nkl_path = save_nkl(rec, tmp_path / "construct.nkl")
    gz_path = save_nkl(rec, tmp_path / "construct.nkl.gz")
    gz_path_2 = save_nkl(rec, tmp_path / "construct_2.nkl.gz")
    assert gz_path.read_bytes() == gz_path_2.read_bytes()

    loaded_nkl = load_nkl(nkl_path)
    loaded_gz = load_nkl(gz_path)
    assert dumps_nkl(loaded_nkl) == text
    assert dumps_nkl(loaded_gz) == text
    reloaded = loads_nkl(gz_path.read_bytes())
    assert reloaded.current.seq == rec.current.seq
    assert [f.id for f in reloaded.current.features] == ["f_a", "f_b"]
    assert [p.id for p in reloaded.current.primers] == ["p_a", "p_b"]
    assert [s.id for s in reloaded.current.structures_3d] == ["s_a", "s_b"]

    # Offloaded flags omit history / ancestor seqs cleanly
    compact_no_hist = loads_nkl(dumps_nkl(rec, include_history=False, embed_ancestors=False))
    assert compact_no_hist.history == []
    assert compact_no_hist.ancestors["sha256:aaaa"].seq is None


def test_history_stores_parity_dedup_and_hybrid_rehydration(tmp_path: Path) -> None:
    """Inline, SQLite WAL, and Hybrid stores yield bit-identical records and deduplicate ancestors."""
    base = _make_sample_record(240)
    shared_sha = compute_seq_sha256("ACGT" * 20)
    shared_anc = AncestorRef(
        name="pBackbone",
        topology="circular",
        length=80,
        origin="snapgene:bb.dna",
        seq=chunk_sequence_80("ACGT" * 20),
    )

    rec = base.model_copy(update={"ancestors": {shared_sha: shared_anc}})
    for i in range(15):
        rec = record_operation(rec, tool="seq_edit", fwd=[{"ins": [i * 2, "TT"]}])

    sibling = _make_sample_record(120).model_copy(
        update={"id": "pSibling", "ancestors": {shared_sha: shared_anc}}
    )
    sibling = record_operation(sibling, tool="seq_edit", fwd=[{"ins": [0, "GG"]}])

    inline_store = InlineHistoryStore(tmp_path / "inline")
    sqlite_store = SQLiteHistoryStore(tmp_path / "history.sqlite")
    hybrid_store = HybridHistoryStore(
        inline_dir=tmp_path / "hybrid_inline",
        sqlite_path=tmp_path / "hybrid_history.sqlite",
        inline_ops=4,
    )

    assert isinstance(inline_store, HistoryStore)
    assert isinstance(sqlite_store, HistoryStore)
    assert isinstance(hybrid_store, HistoryStore)
    assert sqlite_store.journal_mode() == "wal"

    for store in (inline_store, sqlite_store, hybrid_store):
        store.save_record(rec)
        store.save_record(sibling)

    # Ancestor SHA-256 deduplication check across two constructs
    assert sqlite_store.count_ancestors() == 1
    assert sqlite_store.get_ancestor(shared_sha) == shared_anc

    # Bit-identical parity across all three backends
    expected_nkl = dumps_nkl(rec)
    loaded_inline = inline_store.load_record(rec.id)
    loaded_sqlite = sqlite_store.load_record(rec.id)
    loaded_hybrid = hybrid_store.load_record(rec.id)
    assert dumps_nkl(loaded_inline) == expected_nkl
    assert dumps_nkl(loaded_sqlite) == expected_nkl
    assert dumps_nkl(loaded_hybrid) == expected_nkl

    # Checkout parity at historical op_0003 across all three backends
    assert dumps_nkl(checkout_state(loaded_inline, "op_0003")) == dumps_nkl(
        checkout_state(loaded_sqlite, "op_0003")
    )
    assert dumps_nkl(checkout_state(loaded_sqlite, "op_0003")) == dumps_nkl(
        checkout_state(loaded_hybrid, "op_0003")
    )

    # Hybrid offloads older ops & ancestors in inline .nkl, then re-hydrates via embed_full_history
    hybrid_compact = hybrid_store.load_record(rec.id, embed_history=False)
    assert len(hybrid_compact.history) == 4
    assert [n.op for n in hybrid_compact.history] == ["op_0012", "op_0013", "op_0014", "op_0015"]
    assert hybrid_compact.ancestors == {}

    rehydrated = hybrid_store.embed_full_history(hybrid_compact)
    assert dumps_nkl(rehydrated) == expected_nkl

    with pytest.raises(RecordNotFoundError):
        sqlite_store.load_record("does_not_exist")


def test_log_stores_redaction_rotation_stats_and_pruning(tmp_path: Path) -> None:
    """JsonlLogStore and SQLiteLogStore redact secrets, rotate/prune, and compute identical stats."""
    jsonl_path = tmp_path / "logs" / "execution.jsonl"
    sqlite_path = tmp_path / "logs" / "logs.sqlite"

    jsonl_store = JsonlLogStore(jsonl_path, max_bytes=450, backup_count=6)
    sqlite_store = SQLiteLogStore(sqlite_path, vacuum_on_prune=True)

    assert isinstance(jsonl_store, LogStore)
    assert isinstance(sqlite_store, LogStore)
    assert sqlite_store.journal_mode() == "wal"

    now = datetime.now(UTC)
    sample_runs = [
        _make_log_record("run_01", tool_id="digest", status="ok", duration_ms=10.0, ts=now - timedelta(days=40), secret_payload="super-secret-1"),
        _make_log_record("run_02", tool_id="digest", status="ok", duration_ms=20.0, ts=now - timedelta(days=5)),
        _make_log_record("run_03", tool_id="digest", status="biological_failure", duration_ms=30.0, ts=now - timedelta(days=2)),
        _make_log_record("run_04", tool_id="digest", status="ok", duration_ms=40.0, ts=now - timedelta(hours=3)),
        _make_log_record("run_05", tool_id="pcr", status="validation_error", duration_ms=5.0, ts=now - timedelta(hours=1)),
        _make_log_record("run_06", tool_id="pcr", status="ok", duration_ms=15.0, ts=now),
    ]

    for entry in sample_runs:
        jsonl_store.append(entry)
        sqlite_store.append(entry)

    # Confirm secret redaction on disk and on readback
    assert "super-secret-1" not in jsonl_path.read_text(encoding="utf-8")
    for store in (jsonl_store, sqlite_store):
        r1 = store.get_run("run_01")
        assert r1 is not None
        assert r1.effective_settings["api_key"] == "***REDACTED***"
        assert r1.effective_settings["nested"]["authorization"] == "***REDACTED***"
        assert r1.input_summary["token"] == "***REDACTED***"

    # Confirm JSONL rotation created backup files within backup_count, and verify backup cap
    assert Path(f"{jsonl_path}.1").is_file()
    assert not Path(f"{jsonl_path}.7").exists()

    capped_store = JsonlLogStore(tmp_path / "logs" / "capped.jsonl", max_bytes=450, backup_count=2)
    for entry in sample_runs:
        capped_store.append(entry)
    assert Path(f"{capped_store.path}.1").is_file()
    assert Path(f"{capped_store.path}.2").is_file()
    assert not Path(f"{capped_store.path}.3").exists()

    # Parity on stats_by_tool (p50/p95, counts, error_rate)
    j_stats = jsonl_store.stats_by_tool()
    s_stats = sqlite_store.stats_by_tool()
    assert j_stats == s_stats
    assert j_stats["digest"]["count"] == 4
    assert j_stats["digest"]["ok_count"] == 3
    assert j_stats["digest"]["error_count"] == 1
    assert j_stats["digest"]["p50_ms"] == pytest.approx(25.0)
    assert j_stats["digest"]["p95_ms"] == pytest.approx(38.5)

    # Query filtering
    assert [r.run_id for r in sqlite_store.query(tool_id="pcr", status="ok", limit=10)] == ["run_06"]
    assert [r.run_id for r in jsonl_store.query(tool_id="pcr", status="ok", limit=10)] == ["run_06"]

    # Prune by age (removes run_01 older than 30 days)
    assert jsonl_store.prune(max_age_days=30) == 1
    assert sqlite_store.prune(max_age_days=30) == 1
    assert jsonl_store.get_run("run_01") is None
    assert sqlite_store.get_run("run_01") is None

    # Prune by max_rows=3 keeps the 3 newest runs
    assert jsonl_store.prune(max_rows=3) == 2
    assert sqlite_store.prune(max_rows=3) == 2
    assert [r.run_id for r in jsonl_store.query(limit=10)] == ["run_06", "run_05", "run_04"]
    assert [r.run_id for r in sqlite_store.query(limit=10)] == ["run_06", "run_05", "run_04"]


def test_storage_and_logging_factories(tmp_path: Path) -> None:
    """Factory helpers load TOML configs and instantiate matching backends."""
    cfg_dir = tmp_path / "configs"
    cfg_dir.mkdir()
    (cfg_dir / "storage.toml").write_text(
        'backend = "hybrid"\nworkspace_dir = ".nuklain"\nsqlite_filename = "history.sqlite"\nhybrid_inline_ops = 3\n',
        encoding="utf-8",
    )
    (cfg_dir / "logging.toml").write_text(
        'backend = "sqlite"\nworkspace_dir = ".nuklain"\nsqlite_filename = "logs.sqlite"\nvacuum_on_prune = true\n',
        encoding="utf-8",
    )

    st_cfg = load_storage_config(workspace_root=tmp_path)
    lg_cfg = load_logging_config(workspace_root=tmp_path)
    assert st_cfg.backend == "hybrid"
    assert st_cfg.hybrid_inline_ops == 3
    assert lg_cfg.backend == "sqlite"

    h_store = create_history_store(workspace_root=tmp_path)
    l_store = create_log_store(workspace_root=tmp_path)
    assert isinstance(h_store, HybridHistoryStore)
    assert isinstance(l_store, SQLiteLogStore)

    # Also verify repo-level configs/storage.toml and configs/logging.toml parse cleanly
    repo_root = Path(__file__).resolve().parents[2]
    repo_st = load_storage_config(workspace_root=repo_root)
    repo_lg = load_logging_config(workspace_root=repo_root)
    assert repo_st.backend == "inline"
    assert repo_lg.backend == "jsonl"
    assert isinstance(create_history_store(workspace_root=tmp_path, backend="inline", config=repo_st), InlineHistoryStore)
    assert isinstance(create_log_store(workspace_root=tmp_path, backend="jsonl", config=repo_lg), JsonlLogStore)
