"""Unit, integration, CLI, and recorder replay tests for `campaign_run` and `nkl blast`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

from typer.testing import CliRunner

from nuklain import ATTRIBUTION
from nuklain.cli.app import create_app
from nuklain.config import canonical_json_dumps
from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.model import Feature, SequenceRecord, reverse_complement
from nuklain.pipeline import load_campaign_plan, run_campaign
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import ExecutionRecorder, resolve_log_store
from nuklain.tools.campaign_run.schema import InputModel, OutputModel, SettingsModel


def _deterministic_dna(length: int, seed: int) -> str:
    """Generate deterministic balanced DNA avoiding EcoRI/BamHI/BsaI/BsmBI/EcoRV and stop codons."""
    # Codon pool: 16 non-stop codons free of palindrome/Type IIS hexamer boundaries across 3-mer joins.
    safe_codons = (
        "GCT", "GCC", "GTG", "GTC", "CTG", "CTC", "ATC", "AAG",
        "AAA", "CAG", "CAA", "GAC", "GAT", "TTC", "TTT", "TAC",
        "AAC", "AAT", "GGT", "GGC", "CCG", "CCC", "ACT", "ACC",
    )
    chunks: list[str] = []
    state = (seed * 2654435761 + 17) & 0xFFFFFFFF
    while sum(len(c) for c in chunks) < length + 6:
        state = (1664525 * state + 1013904223) & 0xFFFFFFFF
        cand = safe_codons[state % len(safe_codons)]
        tail = "".join(chunks[-2:]) + cand
        forbidden = ("GAATTC", "GGATCC", "GGTCTC", "GAGACC", "GATATC", "CGTCTC", "GAGACG", "TAA", "TAG", "TGA")
        if any(site in tail for site in forbidden):
            cand = "GCT" if (state & 1) == 0 else "ACC"
        chunks.append(cand)
    return "".join(chunks)[:length]


def _make_gibson_vector(vec_id: str = "nkl_syn_vec_01") -> SequenceRecord:
    """Synthetic circular vector with N-terminal His6 tag immediately upstream of EcoRI..BamHI cassette."""
    body_left = _deterministic_dna(180, seed=11)
    # Place 6xHis coding sequence (18 bp, multiple of 3) ending cleanly right before EcoRI cut!
    # EcoRI G|AATTC cuts after G, BamHI G|GATCC: keep cassette clean `[His6_Nterm] + [EcoRI..stuffer..BamHI]`
    his6_seq = "CATCACCATCACCATCAC"  # 18 bp in frame; EcoRI 'G' + 'GATCC' won't sit inside Gibson overlap tail
    # digest(EcoRI, BamHI) cuts EcoRI at G|AATTC (top_cut = pos+1) and BamHI at G|GATCC (top_cut = pos+1).
    # Largest circular fragment starts at BamHI top_cut ('GATCC...') and ends at EcoRI top_cut ('...G').
    # Make linker_2bp = 'GG' so `his6_seq(18) + 'GG' + 'G'(EcoRI)` = 21 bp (divisible by 3).
    linker_2bp = "GG"
    stuffer = "GAATTC" + _deterministic_dna(90, seed=19) + "GGATCC"
    # BamHI digest top_cut starts at 'GATCC', so put 1 'C' filler after 'GATCC' -> 'GATCC' + 'C' = 6 bp (divisible by 3) at fragment start!
    body_right = _deterministic_dna(180, seed=23)
    full_seq = body_left + his6_seq + linker_2bp + stuffer + "C" + body_right
    his_start = len(body_left)
    his_end = his_start + len(his6_seq)
    return SequenceRecord.from_sequence(
        full_seq,
        id=vec_id,
        name=vec_id,
        topology="circular",
        features=[
            Feature(
                id="feat_his6",
                type="CDS",
                label="His6_Nterm",
                start=his_start,
                end=his_end,
                strand=1,
            )
        ],
    )


def _make_cds_insert(insert_id: str, seed: int, *, length_bp: int = 120, frameshift: bool = False) -> SequenceRecord:
    """Create a synthetic in-frame ORF insert (multiple of 3 ending with TAA)."""
    core_len = length_bp - 6 + (1 if frameshift else 0)
    seq = "ATG" + _deterministic_dna(core_len, seed=seed) + "TAA"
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


def test_schema_contract_no_pitfalls() -> None:
    """Verify Pitfall A (disjoint fields) and Pitfall B (runtime model rebuild) for `campaign_run`."""
    assert set(InputModel.model_fields).isdisjoint(SettingsModel.model_fields)
    InputModel.model_rebuild(force=True)
    SettingsModel.model_rebuild(force=True)
    OutputModel.model_rebuild(force=True)


def test_gibson_digest_campaign_in_frame_and_dna_history(tmp_path: Path) -> None:
    """Run digest -> primer_design -> pcr -> gibson campaign verifying frame QC, outputs, and .dna history."""
    vec_path = tmp_path / "nkl_syn_vec_01.nkl"
    ins_path = tmp_path / "nkl_syn_inserts.fa"
    save_sequence(_make_gibson_vector("nkl_syn_vec_01"), vec_path)

    ins_good_1 = _make_cds_insert("nkl_syn_ins_001", seed=101, length_bp=120, frameshift=False)
    ins_good_2 = _make_cds_insert("nkl_syn_ins_002", seed=102, length_bp=126, frameshift=False)
    ins_bad_fs = _make_cds_insert("nkl_syn_ins_003", seed=103, length_bp=120, frameshift=True)
    ins_path.write_text(
        "".join(
            f">{rec.id}\n{rec.sequence_str()}\n"
            for rec in (ins_good_1, ins_good_2, ins_bad_fs)
        ),
        encoding="utf-8",
        newline="\n",
    )

    plan_path = tmp_path / "gibson_batch.nklplan.toml"
    plan_path.write_text(
        "\n".join(
            [
                'schema = "nklplan/1.0"',
                'campaign_name = "syn_gibson_digest"',
                "seed = 0",
                "workers = 1",
                "",
                "[inputs]",
                'backbone = "nkl_syn_vec_01.nkl"',
                'inserts = "nkl_syn_inserts.fa"',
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
                "target_tm = 60.0",
                'polymerase = "Q5"',
                'plate_format = "384"',
                "",
                "[outputs]",
                'dir = "out_gibson"',
                'formats = ["nkl", "dna", "gb"]',
            ]
        )
        + "\n",
        encoding="utf-8",
        newline="\n",
    )

    plan = load_campaign_plan(plan_path)
    result = run_campaign(plan, workspace_root=tmp_path, plan_dir=tmp_path)

    assert result.total_constructs == 3
    assert result.passed_constructs == 3
    assert result.primer_count == 6
    assert [c.construct_id for c in result.constructs] == [
        "nkl_syn_ins_001",
        "nkl_syn_ins_002",
        "nkl_syn_ins_003",
    ]
    assert result.constructs[0].in_frame_status == "PASS"
    assert result.constructs[1].in_frame_status == "PASS"
    assert result.constructs[2].in_frame_status == "FAIL"

    # Verify plate coordinates (384-well) and TSV headers
    primers_tsv = Path(result.primers_tsv_path or "")
    assert primers_tsv.is_file()
    with primers_tsv.open("r", encoding="utf-8") as fh:
        p_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert [r["Well"] for r in p_rows] == ["A01", "A02", "A03", "A04", "A05", "A06"]
    assert p_rows[0]["Oligo_Name"] == "nkl_syn_ins_001_F"

    qc_tsv = Path(result.qc_tsv_path or "")
    assert qc_tsv.is_file()
    with qc_tsv.open("r", encoding="utf-8") as fh:
        qc_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert [r["In_Frame_Status"] for r in qc_rows] == ["PASS", "PASS", "FAIL"]

    # Verify .nkl, .dna, .gb outputs, SnapGene History DAG round-trip, and zero wall-clock timestamps
    out_dir = Path(result.out_dir)
    for cid in ("nkl_syn_ins_001", "nkl_syn_ins_002", "nkl_syn_ins_003"):
        nkl_rec = load_sequence(out_dir / "constructs" / f"{cid}.nkl")
        dna_rec = load_sequence(out_dir / "constructs" / f"{cid}.dna")
        gb_rec = load_sequence(out_dir / "constructs" / f"{cid}.gb")
        assert nkl_rec.current.sha256 == dna_rec.current.sha256 == gb_rec.current.sha256
        assert nkl_rec.topology == "circular"
        assert all(node.timestamp_utc is None for node in nkl_rec.history)
        tools_in_dag = {node.tool for node in dna_rec.history}
        assert {"digest", "pcr", "gibson"}.issubset(tools_in_dag)

    # Verify HTML and MD reports contain mandatory ATTRIBUTION string
    md_text = Path(result.report_md_path or "").read_text(encoding="utf-8")
    html_text = Path(result.report_html_path or "").read_text(encoding="utf-8")
    assert ATTRIBUTION in md_text
    assert ATTRIBUTION in html_text
    manifest_data = json.loads(Path(result.manifest_path).read_text(encoding="utf-8"))
    assert manifest_data["attribution"] == ATTRIBUTION
    assert "workers" not in manifest_data


def test_golden_gate_and_cut_coords_ligation_workflows(tmp_path: Path) -> None:
    """Verify Golden Gate BsaI workflow and coordinate cut + restriction ligation workflow."""
    # 1. Golden Gate with flanking BsaI sites in circular backbone
    bb_body = _deterministic_dna(280, seed=41)
    # Build circular vector: `GCTT` + bb_body + `AATG` + `T` + `GAGACC` + stuffer + `GGTCTC` + `A`
    stuffer = _deterministic_dna(60, seed=42)
    gg_vec_seq = "GCTT" + bb_body + "AATG" + "T" + "GAGACC" + stuffer + "GGTCTC" + "A"
    gg_vec = SequenceRecord.from_sequence(gg_vec_seq, id="nkl_syn_gg_vec", topology="circular")
    gg_vec_path = tmp_path / "nkl_syn_gg_vec.nkl"
    save_sequence(gg_vec, gg_vec_path)

    ins1 = _make_cds_insert("nkl_syn_gg_001", seed=51, length_bp=120)
    ins2 = _make_cds_insert("nkl_syn_gg_002", seed=52, length_bp=120)
    gg_ins_path = tmp_path / "nkl_syn_gg_ins.fa"
    gg_ins_path.write_text(
        f">{ins1.id}\n{ins1.sequence_str()}\n>{ins2.id}\n{ins2.sequence_str()}\n",
        encoding="utf-8",
    )

    gg_plan_file = tmp_path / "gg.nklplan.toml"
    gg_plan_file.write_text(
        "\n".join(
            [
                'schema = "nklplan/1.0"',
                'campaign_name = "syn_gg_batch"',
                "workers = 1",
                "[inputs]",
                'backbone = "nkl_syn_gg_vec.nkl"',
                'inserts = "nkl_syn_gg_ins.fa"',
                "[backbone_prep]",
                'method = "digest"',
                'enzymes = ["BsaI"]',
                'keep_fragment = "largest"',
                "[assembly]",
                'method = "golden_gate"',
                'enzyme = "BsaI"',
                "min_fidelity = 0.80",
                "[primer_settings]",
                'plate_format = "96"',
                "[outputs]",
                'dir = "out_gg"',
                'formats = ["nkl"]',
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    gg_res = run_campaign(load_campaign_plan(gg_plan_file), workspace_root=tmp_path, plan_dir=tmp_path)
    assert gg_res.passed_constructs == 2
    assert gg_res.constructs[0].assembly_fidelity is not None
    assert gg_res.constructs[0].assembly_fidelity >= 0.80
    assembled_gg = load_sequence(Path(gg_res.out_dir) / "constructs" / "nkl_syn_gg_001.nkl")
    assert assembled_gg.sequence_str() == "GCTT" + bb_body + "AATG" + ins1.sequence_str()

    # 2. Inverse PCR backbone prep + Blunt Ligation (cut_coords also covered below)
    inv_vec = SequenceRecord.from_sequence(_deterministic_dna(300, seed=71), id="nkl_syn_inv_vec", topology="circular")
    inv_vec_path = tmp_path / "nkl_syn_inv_vec.nkl"
    save_sequence(inv_vec, inv_vec_path)
    lig_ins_path = tmp_path / "nkl_syn_lig_ins.fa"
    lig_ins_path.write_text(f">{ins1.id}\n{ins1.sequence_str()}\n", encoding="utf-8")

    inv_plan_file = tmp_path / "inv_lig.nklplan.toml"
    inv_plan_file.write_text(
        "\n".join(
            [
                'schema = "nklplan/1.0"',
                'campaign_name = "syn_inv_lig"',
                "[inputs]",
                'backbone = "nkl_syn_inv_vec.nkl"',
                'inserts = "nkl_syn_lig_ins.fa"',
                "[backbone_prep]",
                'method = "inverse_pcr"',
                "target_start = 150",
                "target_end = 170",
                "[assembly]",
                'method = "ligation"',
                "allow_blunt = true",
                "circular_output = true",
                "[primer_settings]",
                "min_len = 18",
                "max_len = 28",
                'plate_format = "96"',
                "[outputs]",
                'dir = "out_inv_lig"',
                'formats = ["nkl"]',
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    inv_res = run_campaign(load_campaign_plan(inv_plan_file), workspace_root=tmp_path, plan_dir=tmp_path)
    assert inv_res.passed_constructs == 1
    assert inv_res.constructs[0].length_bp == (300 - 20) + len(ins1.sequence_str())

    # 3. Cut-coords backbone prep + EcoRI/BamHI sticky ligation via PCR restriction tails
    cut_vec_seq = "GATCC" + _deterministic_dna(260, seed=81) + "G"
    cut_vec = SequenceRecord.from_sequence(cut_vec_seq, id="nkl_syn_cut_vec", topology="circular")
    cut_vec_path = tmp_path / "nkl_syn_cut_vec.nkl"
    save_sequence(cut_vec, cut_vec_path)
    cut_plan_file = tmp_path / "cut_lig.nklplan.toml"
    cut_plan_file.write_text(
        "\n".join(
            [
                'schema = "nklplan/1.0"',
                'campaign_name = "syn_cut_lig"',
                "[inputs]",
                'backbone = "nkl_syn_cut_vec.nkl"',
                'inserts = "nkl_syn_lig_ins.fa"',
                "[backbone_prep]",
                'method = "cut_coords"',
                "cut_start = 0",
                "cut_end = 0",
                'left_overhang = "GATC"',
                f'right_overhang = "{reverse_complement("AATT", "DNA")}"',
                'left_overhang_type = "5prime"',
                'right_overhang_type = "5prime"',
                "[assembly]",
                'method = "ligation"',
                'left_enzyme = "EcoRI"',
                'right_enzyme = "BamHI"',
                "[outputs]",
                'dir = "out_cut_lig"',
                'formats = ["nkl"]',
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    cut_res = run_campaign(load_campaign_plan(cut_plan_file), workspace_root=tmp_path, plan_dir=tmp_path)
    assert cut_res.passed_constructs == 1


def test_cli_campaign_and_blast_and_recorder_replay(tmp_path: Path) -> None:
    """Verify `nkl campaign run`, `nkl blast --offline-fixture`, settings precedence, and ExecutionRecorder replay."""
    vec_path = tmp_path / "nkl_syn_vec_01.nkl"
    ins_path = tmp_path / "nkl_syn_inserts.fa"
    save_sequence(_make_gibson_vector("nkl_syn_vec_01"), vec_path)
    ins = _make_cds_insert("nkl_syn_ins_001", seed=91, length_bp=120)
    ins_path.write_text(f">{ins.id}\n{ins.sequence_str()}\n", encoding="utf-8")

    plan_path = tmp_path / "cli.nklplan.toml"
    plan_path.write_text(
        "\n".join(
            [
                'schema = "nklplan/1.0"',
                'campaign_name = "syn_cli"',
                "workers = 1",
                "[inputs]",
                'backbone = "nkl_syn_vec_01.nkl"',
                'inserts = "nkl_syn_inserts.fa"',
                "[backbone_prep]",
                'method = "digest"',
                'enzymes = ["EcoRI", "BamHI"]',
                "[assembly]",
                'method = "gibson"',
                "overlap_bp = 24",
                "[outputs]",
                'dir = "cli_out_default"',
                'formats = ["nkl"]',
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    settings_path = tmp_path / "campaign_settings.toml"
    settings_path.write_text('workers_override = 2\nplate_format_override = "96"\n', encoding="utf-8")

    runner = CliRunner()
    app = create_app()

    # Omit --workers and --plate-format so TOML settings apply cleanly
    res = runner.invoke(
        app,
        [
            "campaign",
            "run",
            str(plan_path),
            "--settings",
            str(settings_path),
            "--out-dir",
            str(tmp_path / "cli_out_1"),
            "--workspace",
            str(tmp_path),
            "--json",
        ],
    )
    assert res.exit_code == 0, res.output
    payload = json.loads(res.stdout)
    assert payload["tool_id"] == "campaign_run"
    assert payload["effective_settings"]["workers_override"] == 2
    assert payload["effective_settings"]["plate_format_override"] == "96"
    assert payload["output"]["passed_constructs"] == 1

    # ExecutionRecorder replay must match canonical output
    recorder = ExecutionRecorder(workspace_root=tmp_path, registry=ToolRegistry.discover())
    log_entries = resolve_log_store(tmp_path).query(tool_id="campaign_run")
    assert len(log_entries) >= 1
    run_id = log_entries[-1].run_id
    replayed = recorder.replay(run_id)
    assert canonical_json_dumps(replayed.output.model_dump(mode="json")) == canonical_json_dumps(payload["output"])

    # Dedicated `nkl blast` with --offline-fixture and settings file (non-None CLI flags only override TOML)
    fixture_path = tmp_path / "blast_fixture.json"
    fixture_path.write_text(
        json.dumps(
            {
                "database": "nt",
                "program": "blastn",
                "hits": [
                    {
                        "accession": "SYN_ACC_01",
                        "description": "Synthetic homology hit 1",
                        "score": 210.0,
                        "bits": 195.0,
                        "evalue": 1e-45,
                        "identity_pct": 99.2,
                        "align_len": 120,
                        "query_start": 1,
                        "query_end": 120,
                        "hit_start": 1,
                        "hit_end": 120,
                    },
                    {
                        "accession": "SYN_ACC_02",
                        "description": "Synthetic homology hit 2",
                        "score": 150.0,
                        "bits": 140.0,
                        "evalue": 1e-25,
                        "identity_pct": 91.0,
                        "align_len": 115,
                        "query_start": 1,
                        "query_end": 115,
                        "hit_start": 1,
                        "hit_end": 115,
                    },
                ],
            }
        ),
        encoding="utf-8",
    )
    blast_settings = tmp_path / "blast_settings.toml"
    blast_settings.write_text('blast_program = "blastn"\nmax_hits = 1\n', encoding="utf-8")

    b_res = runner.invoke(
        app,
        [
            "blast",
            "--sequence",
            ins.sequence_str(),
            "--offline-fixture",
            str(fixture_path),
            "--settings",
            str(blast_settings),
            "--workspace",
            str(tmp_path),
            "--json",
        ],
    )
    assert b_res.exit_code == 0, b_res.output
    b_payload = json.loads(b_res.stdout)
    assert b_payload["tool_id"] == "connectors"
    assert b_payload["effective_settings"]["max_hits"] == 1
    assert len(b_payload["output"]["hits"]) == 1

    # Explicit --max-hits CLI flag overrides TOML settings cleanly
    b_res_override = runner.invoke(
        app,
        [
            "blast",
            "--sequence",
            ins.sequence_str(),
            "--offline-fixture",
            str(fixture_path),
            "--settings",
            str(blast_settings),
            "--max-hits",
            "2",
            "--workspace",
            str(tmp_path),
            "--json",
        ],
    )
    assert b_res_override.exit_code == 0, b_res_override.output
    b_payload_2 = json.loads(b_res_override.stdout)
    assert b_payload_2["effective_settings"]["max_hits"] == 2
    assert len(b_payload_2["output"]["hits"]) == 2
