"""Gate 3 five-path determinism parity tests for Wave 2 tools, `campaign_run`, and `nkl blast`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from nuklain.cli.app import create_app
from nuklain.config import canonical_json_dumps
from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.mcp.server import create_mcp_server
from nuklain.model import Feature, SequenceRecord, reverse_complement
from nuklain.pipeline import load_campaign_plan, run_campaign
from nuklain.registry.loader import ToolRegistry
from typer.testing import CliRunner


def _synthetic_dna(length: int, seed: int) -> str:
    """Generate deterministic balanced DNA avoiding common restriction sites and stops."""
    codons = (
        "GCT", "GCC", "GTG", "GTC", "CTG", "CTC", "ATC", "AAG",
        "AAA", "CAG", "CAA", "GAC", "GAT", "TTC", "TTT", "TAC",
        "AAC", "AAT", "GGT", "GGC", "CCG", "CCC", "ACT", "ACC",
    )
    chunks: list[str] = []
    state = (seed * 2654435761 + 29) & 0xFFFFFFFF
    while sum(len(c) for c in chunks) < length + 6:
        state = (1664525 * state + 1013904223) & 0xFFFFFFFF
        cand = codons[state % len(codons)]
        tail = "".join(chunks[-2:]) + cand
        if any(s in tail for s in ("GAATTC", "GGATCC", "GGTCTC", "GAGACC", "TAA", "TAG", "TGA")):
            cand = "GCT" if (state & 1) == 0 else "ACC"
        chunks.append(cand)
    return "".join(chunks)[:length]


def _make_parity_vector() -> SequenceRecord:
    left = _synthetic_dna(180, seed=31)
    his6 = "CATCACCATCACCATCAC"
    stuffer = "GAATTC" + _synthetic_dna(84, seed=37) + "GGATCC"
    right = _synthetic_dna(180, seed=43)
    seq = left + his6 + "GG" + stuffer + "C" + right
    return SequenceRecord.from_sequence(
        seq,
        id="nkl_syn_vec_01",
        name="nkl_syn_vec_01",
        topology="circular",
        features=[
            Feature(
                id="his6_tag",
                type="CDS",
                label="His6_Nterm",
                start=len(left),
                end=len(left) + len(his6),
                strand=1,
            )
        ],
    )


def _make_parity_insert(insert_id: str = "nkl_syn_ins_001") -> SequenceRecord:
    seq = "ATG" + _synthetic_dna(114, seed=53) + "TAA"
    return SequenceRecord.from_sequence(
        seq,
        id=insert_id,
        name=insert_id,
        topology="linear",
        features=[
            Feature(
                id=f"cds_{insert_id}",
                type="CDS",
                label=insert_id,
                start=0,
                end=len(seq),
                strand=1,
            )
        ],
    )


def _sha256_bytes(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _parse_mcp_payload(call_result: Any) -> dict[str, Any]:
    if getattr(call_result, "structured_content", None):
        return dict(call_result.structured_content)
    text = call_result.content[0].text
    parsed = json.loads(text)
    assert isinstance(parsed, dict)
    return parsed


def _write_parity_plan(ws: Path) -> Path:
    save_sequence(_make_parity_vector(), ws / "nkl_syn_vec_01.nkl")
    ins = _make_parity_insert("nkl_syn_ins_001")
    (ws / "nkl_syn_ins.fa").write_text(f">{ins.id}\n{ins.sequence_str()}\n", encoding="utf-8")
    plan_path = ws / "parity.nklplan.toml"
    plan_path.write_text(
        "\n".join(
            [
                'schema = "nklplan/1.0"',
                'campaign_name = "syn_parity_gate3"',
                "seed = 0",
                "workers = 1",
                "",
                "[inputs]",
                'backbone = "nkl_syn_vec_01.nkl"',
                'inserts = "nkl_syn_ins.fa"',
                "",
                "[backbone_prep]",
                'method = "digest"',
                'enzymes = ["EcoRI", "BamHI"]',
                'keep_fragment = "largest"',
                "",
                "[assembly]",
                'method = "gibson"',
                "overlap_bp = 24",
                'in_frame_check = { feature = "His6_Nterm", stop_codon_policy = "allow_one_terminal" }',
                "",
                "[primer_settings]",
                'plate_format = "384"',
                "",
                "[outputs]",
                'dir = "out_campaign"',
                'formats = ["nkl", "dna", "gb"]',
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    return plan_path


async def test_wave2_campaign_run_five_path_parity(tmp_path: Path) -> None:
    """Prove byte-identical outputs across (a) CLI flags, (b) --settings TOML, (c) CLI override, (d) MCPServer, (e) .nklplan.toml."""
    runner = CliRunner()
    app = create_app()

    # Path (a): CLI flags only
    ws_a = tmp_path / "path_a"
    ws_a.mkdir()
    plan_a = _write_parity_plan(ws_a)
    res_a = runner.invoke(
        app,
        [
            "campaign",
            "run",
            str(plan_a),
            "--workers",
            "2",
            "--plate-format",
            "96",
            "--out-dir",
            str(ws_a / "out"),
            "--workspace",
            str(ws_a),
            "--json",
        ],
    )
    assert res_a.exit_code == 0, res_a.output
    json_a = json.loads(res_a.stdout)

    # Path (b): --settings TOML only (no CLI flag overrides)
    ws_b = tmp_path / "path_b"
    ws_b.mkdir()
    plan_b = _write_parity_plan(ws_b)
    settings_b = ws_b / "campaign.settings.toml"
    settings_b.write_text('workers_override = 2\nplate_format_override = "96"\n', encoding="utf-8")
    res_b = runner.invoke(
        app,
        [
            "campaign",
            "run",
            str(plan_b),
            "--settings",
            str(settings_b),
            "--out-dir",
            str(ws_b / "out"),
            "--workspace",
            str(ws_b),
            "--json",
        ],
    )
    assert res_b.exit_code == 0, res_b.output
    json_b = json.loads(res_b.stdout)

    # Path (c): CLI flags overriding conflicting --settings TOML
    ws_c = tmp_path / "path_c"
    ws_c.mkdir()
    plan_c = _write_parity_plan(ws_c)
    settings_c = ws_c / "campaign_conflict.settings.toml"
    settings_c.write_text('workers_override = 1\nplate_format_override = "384"\n', encoding="utf-8")
    res_c = runner.invoke(
        app,
        [
            "campaign",
            "run",
            str(plan_c),
            "--settings",
            str(settings_c),
            "--workers",
            "2",
            "--plate-format",
            "96",
            "--out-dir",
            str(ws_c / "out"),
            "--workspace",
            str(ws_c),
            "--json",
        ],
    )
    assert res_c.exit_code == 0, res_c.output
    json_c = json.loads(res_c.stdout)

    # Path (d): Live MCPServer call
    ws_d = tmp_path / "path_d"
    ws_d.mkdir()
    plan_d = _write_parity_plan(ws_d)
    server = create_mcp_server(registry=ToolRegistry.discover(), workspace_root=ws_d)
    mcp_res = await server.call_tool(
        "campaign_run",
        {
            "input": {"plan_path": str(plan_d), "out_dir": str(ws_d / "out")},
            "settings": {"workers_override": 2, "plate_format_override": "96"},
            "workspace_root": str(ws_d),
        },
    )
    json_d = _parse_mcp_payload(mcp_res)

    # Path (e): Direct `.nklplan.toml` Campaign execution
    ws_e = tmp_path / "path_e"
    ws_e.mkdir()
    plan_e = _write_parity_plan(ws_e)
    res_e = run_campaign(
        load_campaign_plan(plan_e),
        workspace_root=ws_e,
        plan_dir=ws_e,
        out_dir_override=ws_e / "out",
        workers_override=2,
        plate_format_override="96",
    )

    # Canonical settings & settings SHA-256 identical across (a)-(d)
    assert json_a["settings_sha256"] == json_b["settings_sha256"] == json_c["settings_sha256"] == json_d["settings_sha256"]
    assert canonical_json_dumps(json_a["effective_settings"]) == canonical_json_dumps(json_d["effective_settings"])

    # Canonical construct & primer outputs identical across (a)-(e)
    outputs_by_path = [
        json_a["output"],
        json_b["output"],
        json_c["output"],
        json_d["output"],
        res_e.model_dump(mode="json"),
    ]
    ref_constructs = canonical_json_dumps(outputs_by_path[0]["constructs"])
    ref_primers = canonical_json_dumps(outputs_by_path[0]["primers"])
    for idx, out in enumerate(outputs_by_path[1:], start=1):
        assert canonical_json_dumps(out["constructs"]) == ref_constructs, f"Constructs mismatch at path index {idx}"
        assert canonical_json_dumps(out["primers"]) == ref_primers, f"Primers mismatch at path index {idx}"

    # Bit-for-bit identical artifact hashes across ALL 5 paths (a)-(e)
    rel_artifacts = (
        "constructs/nkl_syn_ins_001.nkl",
        "constructs/nkl_syn_ins_001.dna",
        "constructs/nkl_syn_ins_001.gb",
        "primers_order.tsv",
        "campaign_qc.tsv",
        "campaign_manifest.json",
        "campaign_report.md",
        "campaign_report.html",
    )
    out_dirs = [ws / "out" for ws in (ws_a, ws_b, ws_c, ws_d, ws_e)]
    for rel in rel_artifacts:
        hashes = [_sha256_bytes(d / rel) for d in out_dirs]
        assert len(set(hashes)) == 1, f"Non-identical SHA-256 for `{rel}` across 5 paths: {hashes}"


async def test_wave2_cloning_tools_and_blast_five_path_parity(tmp_path: Path) -> None:
    """Verify byte-identical canonical cloning products across standalone tool paths (a)-(d) and Campaign (e)."""
    vec = _make_parity_vector()
    vec_seq = vec.sequence_str()
    # Prepare pre-digested backbone once so Gibson input fragments are identical across standalone tool & campaign.
    ins_core = _make_parity_insert("nkl_syn_ins_001")
    runner = CliRunner()
    app = create_app()

    # Run digest once to materialize pre-overlapped insert amplicon matching EcoRI/BamHI linearized backbone
    prep_dir = tmp_path / "shared_inputs"
    prep_dir.mkdir()
    vec_file = prep_dir / "nkl_syn_vec_01.nkl"
    save_sequence(vec, vec_file)

    digest_cli = runner.invoke(
        app,
        [
            "digest",
            "--input-path",
            str(vec_file),
            "--enzymes",
            "EcoRI",
            "--enzymes",
            "BamHI",
            "--output-dir",
            str(prep_dir / "digested"),
            "--workspace",
            str(prep_dir),
            "--json",
        ],
    )
    assert digest_cli.exit_code == 0, digest_cli.output
    bb_frag_id = json.loads(digest_cli.stdout)["output"]["fragments"][0]["id"]
    bb_frag_rec = load_sequence(prep_dir / "digested" / f"{bb_frag_id}.nkl")
    bb_frag_seq = bb_frag_rec.sequence_str()
    bb_frag_file = prep_dir / "backbone_frag.nkl"
    save_sequence(bb_frag_rec, bb_frag_file)

    # Create direct-overlap insert (`design_primers = false` path compares pure Gibson tool == Campaign step)
    ov = 24
    ins_ov_seq = bb_frag_seq[-ov:] + ins_core.sequence_str() + bb_frag_seq[:ov]
    ins_ov_rec = SequenceRecord.from_sequence(
        ins_ov_seq,
        id="nkl_syn_ins_001",
        name="nkl_syn_ins_001",
        topology="linear",
        features=[Feature(id="cds_ins", type="CDS", label="nkl_syn_ins_001", start=ov, end=ov + len(ins_core.sequence_str()), strand=1)],
    )
    ins_ov_file = prep_dir / "nkl_syn_ins_ov.nkl"
    save_sequence(ins_ov_rec, ins_ov_file)

    gibson_input_json = json.dumps(
        {
            "input_paths": [str(bb_frag_file), str(ins_ov_file)],
            "product_id": "nkl_syn_ins_001",
            "product_name": f"{bb_frag_rec.id}::nkl_syn_ins_001",
        }
    )

    # (a) nkl gibson CLI flags
    ws_a = tmp_path / "tool_a"
    ws_a.mkdir()
    cli_a = runner.invoke(
        app,
        [
            "gibson",
            "--input-json",
            gibson_input_json,
            "--min-overlap-bp",
            str(ov),
            "--max-overlap-bp",
            "60",
            "--circular-output",
            "--no-allow-flip",
            "--no-design-primers",
            "--no-check-frame",
            "--workspace",
            str(ws_a),
            "--json",
        ],
    )
    assert cli_a.exit_code == 0, cli_a.output
    out_a = json.loads(cli_a.stdout)

    # (b) nkl gibson --settings TOML
    ws_b = tmp_path / "tool_b"
    ws_b.mkdir()
    g_toml = ws_b / "gibson.toml"
    g_toml.write_text(
        f"min_overlap_bp = {ov}\nmax_overlap_bp = 60\ncircular_output = true\nallow_flip = false\ndesign_primers = false\ncheck_frame = false\n",
        encoding="utf-8",
    )
    cli_b = runner.invoke(
        app,
        [
            "gibson",
            "--input-json",
            gibson_input_json,
            "--settings",
            str(g_toml),
            "--workspace",
            str(ws_b),
            "--json",
        ],
    )
    assert cli_b.exit_code == 0, cli_b.output
    out_b = json.loads(cli_b.stdout)

    # (c) CLI flag overriding conflicting --settings TOML
    ws_c = tmp_path / "tool_c"
    ws_c.mkdir()
    g_conflict = ws_c / "gibson_conflict.toml"
    g_conflict.write_text(
        "min_overlap_bp = 45\nmax_overlap_bp = 60\ncircular_output = false\nallow_flip = true\ndesign_primers = false\ncheck_frame = false\n",
        encoding="utf-8",
    )
    cli_c = runner.invoke(
        app,
        [
            "gibson",
            "--input-json",
            gibson_input_json,
            "--settings",
            str(g_conflict),
            "--min-overlap-bp",
            str(ov),
            "--circular-output",
            "--no-allow-flip",
            "--workspace",
            str(ws_c),
            "--json",
        ],
    )
    assert cli_c.exit_code == 0, cli_c.output
    out_c = json.loads(cli_c.stdout)

    # (d) Live MCPServer `gibson` call
    ws_d = tmp_path / "tool_d"
    ws_d.mkdir()
    server = create_mcp_server(registry=ToolRegistry.discover(), workspace_root=ws_d)
    mcp_gib = await server.call_tool(
        "gibson",
        {
            "input": json.loads(gibson_input_json),
            "settings": {
                "min_overlap_bp": ov,
                "max_overlap_bp": 60,
                "circular_output": True,
                "allow_flip": False,
                "design_primers": False,
                "check_frame": False,
            },
            "workspace_root": str(ws_d),
        },
    )
    out_d = _parse_mcp_payload(mcp_gib)

    # (e) `.nklplan.toml` Campaign step with design_primers=false
    ws_e = tmp_path / "tool_e"
    ws_e.mkdir()
    save_sequence(vec, ws_e / "nkl_syn_vec_01.nkl")
    save_sequence(ins_ov_rec, ws_e / "nkl_syn_ins_ov.nkl")
    plan_e = ws_e / "step.nklplan.toml"
    plan_e.write_text(
        "\n".join(
            [
                'schema = "nklplan/1.0"',
                'campaign_name = "syn_step_e"',
                "[inputs]",
                'backbone = "nkl_syn_vec_01.nkl"',
                'inserts = "nkl_syn_ins_ov.nkl"',
                "[backbone_prep]",
                'method = "digest"',
                'enzymes = ["EcoRI", "BamHI"]',
                "[assembly]",
                'method = "gibson"',
                f"overlap_bp = {ov}",
                "max_overlap_bp = 60",
                "design_primers = false",
                "circular_output = true",
                "allow_flip = false",
                "[outputs]",
                'dir = "out_e"',
                'formats = ["nkl"]',
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    camp_cli = runner.invoke(
        app,
        ["campaign", "run", str(plan_e), "--workspace", str(ws_e), "--json"],
    )
    assert camp_cli.exit_code == 0, camp_cli.output

    # Canonical output JSON and final assembled product SHA-256 identical across (a)-(d) and (e)
    assert out_a["settings_sha256"] == out_b["settings_sha256"] == out_c["settings_sha256"] == out_d["settings_sha256"]
    ref_record_json = canonical_json_dumps(out_a["output"]["record"]["current"])
    assert canonical_json_dumps(out_b["output"]["record"]["current"]) == ref_record_json
    assert canonical_json_dumps(out_c["output"]["record"]["current"]) == ref_record_json
    assert canonical_json_dumps(out_d["output"]["record"]["current"]) == ref_record_json

    campaign_rec = load_sequence(ws_e / "out_e" / "constructs" / "nkl_syn_ins_001.nkl")
    assert campaign_rec.current.sha256 == out_a["output"]["record"]["current"]["sha256"]
    assert campaign_rec.sequence_str() == "".join(out_a["output"]["record"]["current"]["seq"])
    assert len(vec_seq) > 0

    # Also verify `nkl blast` parity across (a) CLI flags, (b) --settings TOML, (c) CLI override, (d) MCPServer
    fixture = prep_dir / "blast_parity.json"
    fixture.write_text(
        json.dumps(
            {
                "database": "nt",
                "program": "blastn",
                "hits": [
                    {
                        "accession": "SYN_PAR_01",
                        "description": "Synthetic parity hit",
                        "score": 180.0,
                        "bits": 170.0,
                        "evalue": 1e-35,
                        "identity_pct": 100.0,
                        "align_len": 120,
                        "query_start": 1,
                        "query_end": 120,
                        "hit_start": 1,
                        "hit_end": 120,
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    blast_toml = ws_b / "blast.toml"
    blast_toml.write_text('blast_program = "blastn"\nmax_hits = 1\nuse_cache = false\n', encoding="utf-8")
    blast_conflict = ws_c / "blast_conflict.toml"
    blast_conflict.write_text('blast_program = "blastp"\nmax_hits = 5\nuse_cache = true\n', encoding="utf-8")

    b_a = json.loads(
        runner.invoke(
            app,
            [
                "blast",
                "--sequence",
                ins_core.sequence_str(),
                "--offline-fixture",
                str(fixture),
                "--program",
                "blastn",
                "--max-hits",
                "1",
                "--no-use-cache",
                "--workspace",
                str(ws_a),
                "--json",
            ],
        ).stdout
    )
    b_b = json.loads(
        runner.invoke(
            app,
            [
                "blast",
                "--sequence",
                ins_core.sequence_str(),
                "--offline-fixture",
                str(fixture),
                "--settings",
                str(blast_toml),
                "--workspace",
                str(ws_b),
                "--json",
            ],
        ).stdout
    )
    b_c = json.loads(
        runner.invoke(
            app,
            [
                "blast",
                "--sequence",
                ins_core.sequence_str(),
                "--offline-fixture",
                str(fixture),
                "--settings",
                str(blast_conflict),
                "--program",
                "blastn",
                "--max-hits",
                "1",
                "--no-use-cache",
                "--workspace",
                str(ws_c),
                "--json",
            ],
        ).stdout
    )
    b_d = _parse_mcp_payload(
        await server.call_tool(
            "connectors",
            {
                "input": {
                    "action": "blast",
                    "provider": "ncbi_blast",
                    "sequence": ins_core.sequence_str(),
                    "offline_fixture": str(fixture),
                },
                "settings": {"blast_program": "blastn", "max_hits": 1, "use_cache": False},
                "workspace_root": str(ws_d),
            },
        )
    )
    assert b_a["settings_sha256"] == b_b["settings_sha256"] == b_c["settings_sha256"] == b_d["settings_sha256"]
    blast_norm = [
        {k: v for k, v in payload["output"].items() if k not in {"cache_dir", "cache_path"}}
        for payload in (b_a, b_b, b_c, b_d)
    ]
    assert (
        canonical_json_dumps(blast_norm[0])
        == canonical_json_dumps(blast_norm[1])
        == canonical_json_dumps(blast_norm[2])
        == canonical_json_dumps(blast_norm[3])
    )
    assert reverse_complement("ATGC", "DNA") == "GCAT"
