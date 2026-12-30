# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Wave 2 Gate 1, Gate 2, and Gate 3 verification tests for ``translate`` and ``protein_props``."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest
from hypothesis import given
from hypothesis import settings as hyp_settings
from hypothesis import strategies as st
from nuklain.cli.app import create_app
from nuklain.config import canonical_json_dumps
from nuklain.io.dispatch import save_sequence
from nuklain.mcp.server import create_mcp_server
from nuklain.model.intervals import CircularInterval, reverse_complement
from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.registry.recorder import ExecutionRecorder
from nuklain.registry.spec import ActionContext
from nuklain.tools.protein_props.schema import (
    InputModel as ProtInputModel,
)
from nuklain.tools.protein_props.schema import (
    SettingsModel as ProtSettingsModel,
)
from nuklain.tools.protein_props.tool import execute as execute_protein_props
from nuklain.tools.translate.schema import (
    InputModel as TranslateInputModel,
)
from nuklain.tools.translate.schema import (
    SettingsModel as TranslateSettingsModel,
)
from nuklain.tools.translate.tool import execute as execute_translate
from typer.testing import CliRunner

UBIQUITIN_SEQ = (
    "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"
)
LYSOZYME_MATURE = (
    "KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLC"
    "NIPCSALLSSDITASVNCAKKIVSDGNGMNAWVAWRNRCKGTDVQAWIRGCRL"
)

_SENSE_CODONS = [
    "GCT",
    "GCC",
    "TTT",
    "GGC",
    "CAT",
    "ATT",
    "AAA",
    "CTG",
    "AAT",
    "CCG",
    "CAG",
    "CGT",
    "TCT",
    "ACC",
    "GTT",
    "TGG",
    "TAC",
]


def _rotate_seq(seq: str, delta: int) -> str:
    if not seq:
        return seq
    shift = delta % len(seq)
    return seq[shift:] + seq[:shift]


def _rotate_interval_coords(
    start: int,
    end: int,
    delta: int,
    seq_len: int,
) -> tuple[int, int]:
    new_start = (start - delta) % seq_len
    raw_end = (end - delta) % seq_len
    new_end = seq_len if (raw_end == 0 and new_start != 0) else raw_end
    return new_start, new_end


def _extract_mcp_payload(call_result: Any) -> dict[str, Any]:
    if getattr(call_result, "structured_content", None) is not None:
        return dict(call_result.structured_content)
    return dict(json.loads(call_result.content[0].text))


# ---------------------------------------------------------------------------
# Gate 1: Hypothesis Circular-Origin Rotation Invariance for ``translate``
# ---------------------------------------------------------------------------


@hyp_settings(max_examples=30, deadline=None)
@given(
    prefix_codons=st.lists(st.sampled_from(_SENSE_CODONS), min_size=4, max_size=10),
    suffix_codons=st.lists(st.sampled_from(_SENSE_CODONS), min_size=4, max_size=10),
    extra_pad=st.sampled_from(["", "A", "GC"]),
    delta=st.integers(min_value=0, max_value=400),
    code_id=st.sampled_from([1, 4, 11]),
    use_reverse=st.booleans(),
)
def test_gate1_hypothesis_circular_orf_rotation_invariance(
    prefix_codons: list[str],
    suffix_codons: list[str],
    extra_pad: str,
    delta: int,
    code_id: int,
    use_reverse: bool,
) -> None:
    """Rotating a circular plasmid leaves discovered ORFs, coordinates, and proteins invariant."""
    # Place stop codons cleanly before ATG and after the ORF so length >= 10 codons is isolated,
    # spanning index 0 between suffix_codons (before origin) and prefix_codons (after origin).
    after_origin = "".join(prefix_codons) + "TAA" + "TAATAATAA" + extra_pad
    before_origin = "TAATAA" + "ATG" + "".join(suffix_codons)
    fwd_seq = after_origin + before_origin
    circle = reverse_complement(fwd_seq) if use_reverse else fwd_seq
    seq_len = len(circle)
    shifted = _rotate_seq(circle, delta)

    ctx = ActionContext(workspace_root=Path.cwd(), surface="python")
    t_settings = TranslateSettingsModel(
        genetic_code=code_id,
        frames=6,
        min_orf_aa=8,
    )

    out_orig = execute_translate(
        TranslateInputModel(sequence=circle, topology="circular", mode="orf"),
        t_settings,
        ctx,
    )
    out_rot = execute_translate(
        TranslateInputModel(sequence=shifted, topology="circular", mode="orf"),
        t_settings,
        ctx,
    )

    assert out_orig.count >= 1
    assert out_orig.count == out_rot.count

    def _canonical_signature(res_list: list[Any], ref_seq: str, shift_amt: int) -> list[tuple[Any, ...]]:
        sigs: list[tuple[Any, ...]] = []
        for item in res_list:
            iv = CircularInterval(start=item.start, end=item.end, strand=item.strand)
            if item.length_nt == seq_len and item.start == item.end:
                wrapped = ref_seq[item.start :] + ref_seq[: item.start]
                extracted = reverse_complement(wrapped) if item.strand == -1 else wrapped
            else:
                extracted = iv.extract(ref_seq, topology="circular", orient_by_strand=True)
            norm_start, norm_end = _rotate_interval_coords(
                item.start, item.end, shift_amt, seq_len
            )
            sigs.append(
                (
                    item.protein,
                    item.start_codon,
                    item.stop_codon,
                    item.strand,
                    item.length_nt,
                    extracted,
                    norm_start,
                    norm_end,
                )
            )
        return sorted(sigs)

    # Comparing original shifted by -delta (no shift=delta on orig, shift=0 on rot -> compare in rotated frame)
    sig_orig_mapped = _canonical_signature(out_orig.results, circle, delta)
    sig_rot_actual = _canonical_signature(out_rot.results, shifted, 0)
    assert sig_orig_mapped == sig_rot_actual


@hyp_settings(max_examples=25, deadline=None)
@given(
    left_codons=st.lists(st.sampled_from(_SENSE_CODONS), min_size=3, max_size=8),
    right_codons=st.lists(st.sampled_from(_SENSE_CODONS), min_size=3, max_size=8),
    delta=st.integers(min_value=0, max_value=400),
    strand=st.sampled_from([1, -1]),
)
def test_gate1_hypothesis_circular_cds_rotation_invariance(
    left_codons: list[str],
    right_codons: list[str],
    delta: int,
    strand: int,
) -> None:
    """Rotating an annotated origin-spanning CDS (+1 or -1) yields identical translation."""
    # Construct ORF coding nucleotides and orient onto forward circle according to strand
    coding_nt = "ATG" + "".join(left_codons) + "".join(right_codons) + "TGA"
    split_pos = 3 * len(left_codons) + 3
    if strand == 1:
        after_origin = coding_nt[split_pos:]
        middle_pad = "CCCCCCCCCCCC"
        before_origin = coding_nt[:split_pos]
        seq = after_origin + middle_pad + before_origin
        cds_start = len(after_origin) + len(middle_pad)
        cds_end = len(after_origin)
    else:
        # On reverse strand, reverse_complement(coding_nt) lies along [cds_start, cds_end) wrapping origin
        rc_coding = reverse_complement(coding_nt)
        after_origin = rc_coding[split_pos:]
        middle_pad = "GGGGGGGGGGGG"
        before_origin = rc_coding[:split_pos]
        seq = after_origin + middle_pad + before_origin
        cds_start = len(after_origin) + len(middle_pad)
        cds_end = len(after_origin)

    seq_len = len(seq)
    shift = delta % seq_len
    shifted = _rotate_seq(seq, shift)
    rot_start, rot_end = _rotate_interval_coords(cds_start, cds_end, shift, seq_len)

    rec_orig = SequenceRecord.from_sequence(
        seq,
        id="nkl_syn_hyp_cds_orig",
        topology="circular",
        features=[
            Feature(
                id="cds_syn",
                type="CDS",
                label="syn_cds",
                start=cds_start,
                end=cds_end,
                strand=-1 if strand == -1 else 1,
            )
        ],
    )
    rec_rot = SequenceRecord.from_sequence(
        shifted,
        id="nkl_syn_hyp_cds_rot",
        topology="circular",
        features=[
            Feature(
                id="cds_syn",
                type="CDS",
                label="syn_cds",
                start=rot_start,
                end=rot_end,
                strand=-1 if strand == -1 else 1,
            )
        ],
    )

    ctx = ActionContext(workspace_root=Path.cwd(), surface="python")
    t_settings = TranslateSettingsModel(genetic_code=11)
    out_orig = execute_translate(
        TranslateInputModel(record=rec_orig, mode="cds"),
        t_settings,
        ctx,
    )
    out_rot = execute_translate(
        TranslateInputModel(record=rec_rot, mode="cds"),
        t_settings,
        ctx,
    )

    assert out_orig.count == 1
    assert out_rot.count == 1
    r0, r1 = out_orig.results[0], out_rot.results[0]
    assert r0.protein == r1.protein
    assert r0.length_nt == len(coding_nt)
    assert r1.length_nt == len(coding_nt)
    assert r0.start_codon == "ATG"
    assert r1.start_codon == "ATG"
    assert r0.stop_codon == "TGA"
    assert r1.stop_codon == "TGA"


# ---------------------------------------------------------------------------
# Gate 2: ExPASy ProtParam & Protease Gold Checks
# ---------------------------------------------------------------------------


def test_gate2_expasy_protparam_and_protease_gold_checks(tmp_path: Path) -> None:
    """Validate ExPASy ProtParam accuracy (MW <= 0.01 Da, pI <= 0.02, Pace A280, cuts)."""
    ctx = ActionContext(workspace_root=tmp_path, surface="python")

    # 1. Human/Bovine Ubiquitin (76 aa)
    ubq = execute_protein_props(
        ProtInputModel(sequence=UBIQUITIN_SEQ),
        ProtSettingsModel(ph=7.0, proteases=["Trypsin"]),
        ctx,
    )
    assert ubq.length_aa == 76
    assert abs(ubq.mw_avg_da - 8564.84) <= 0.01
    assert abs(ubq.mw_mono_da - 8559.6167) <= 0.01
    assert abs(ubq.pi - 6.56) <= 0.02
    assert ubq.eps_reduced == 1490.0
    assert ubq.eps_cystine == 1490.0
    assert abs(ubq.abs_0_1_pct_reduced - 0.174) <= 0.001
    assert abs(ubq.gravy - (-0.4895)) <= 0.001
    assert abs(ubq.aromaticity - 0.0395) <= 0.001
    assert abs(ubq.instability_index - 36.0553) <= 0.01
    assert ubq.stability == "stable"
    # Verify exact tryptic cuts of Ubiquitin: K6, K11, K27, K29, K33, R42, K48, R54, K63, R72, R74
    trypsin_cuts = [s.cut_offset_0 for s in ubq.cleavage_sites]
    assert trypsin_cuts == [6, 11, 27, 29, 33, 42, 48, 54, 63, 72, 74]
    assert [s.cut_offset_1 for s in ubq.cleavage_sites] == [7, 12, 28, 30, 34, 43, 49, 55, 64, 73, 75]

    # 2. Mature Hen Egg White Lysozyme (129 aa)
    lys = execute_protein_props(
        ProtInputModel(sequence=LYSOZYME_MATURE),
        ProtSettingsModel(ph=7.0, proteases=[]),
        ctx,
    )
    assert lys.length_aa == 129
    assert abs(lys.mw_avg_da - 14313.14) <= 0.01
    assert abs(lys.mw_mono_da - 14303.8774) <= 0.01
    assert abs(lys.pi - 9.32) <= 0.02
    assert lys.eps_reduced == 37470.0
    assert lys.eps_cystine == 37970.0
    assert abs(lys.abs_0_1_pct_reduced - 2.618) <= 0.002
    assert abs(lys.abs_0_1_pct_cystine - 2.653) <= 0.002
    assert abs(lys.gravy - (-0.4721)) <= 0.001
    assert abs(lys.aromaticity - 0.093) <= 0.001
    assert abs(lys.instability_index - 16.0915) <= 0.01
    assert lys.stability == "stable"

    # 3. Cloning endoproteases exact cut offsets & fragment masses
    fusion = "MAENLYFQGSLEVLFQGPAAALVPRGSTTTIEGRKK"
    dig = execute_protein_props(
        ProtInputModel(sequence=fusion),
        ProtSettingsModel(proteases=["TEV", "3C", "Thrombin", "Xa", "Trypsin"]),
        ctx,
    )
    by_prot = {d.protease: d for d in dig.protease_digests}
    assert by_prot["TEV"].cut_offsets_0 == [8]  # MAENLYFQ|GS...
    assert by_prot["3C"].cut_offsets_0 == [16]  # ...LEVLFQ|GP...
    assert by_prot["Thrombin"].cut_offsets_0 == [25]  # ...LVPR|GS...
    assert by_prot["Xa"].cut_offsets_0 == [34]  # ...IEGR|KK
    # Verify exact fragment sequences in combined digest
    assert [f.sequence for f in dig.combined_fragments] == [
        "MAENLYFQ",
        "GSLEVLFQ",
        "GPAAALVPR",
        "GSTTTIEGR",
        "K",
        "K",
    ]


# ---------------------------------------------------------------------------
# Gate 3: 4-Path CLI / TOML / Override / MCP Parity + ExecutionRecorder Replay
# ---------------------------------------------------------------------------


@pytest.mark.asyncio
async def test_gate3_4path_parity_and_replay_translate(tmp_path: Path) -> None:
    """4-path CLI/TOML/Override/MCP parity + ExecutionRecorder replay for ``translate``."""
    ws = tmp_path / "ws_translate"
    ws.mkdir()
    dna_path = ws / "nkl_syn_plasmid.nkl"
    dna_seq = "GTGGCAGCTTGA" + "TTACTCGAGCCC"
    rec = SequenceRecord.from_sequence(
        dna_seq,
        id="nkl_syn_gate3_t",
        topology="circular",
    )
    save_sequence(rec, dna_path)

    app = create_app()
    runner = CliRunner()

    # Path 1: Pure CLI flags
    r_cli = runner.invoke(
        app,
        [
            "translate",
            "--workspace",
            str(ws),
            "--input-path",
            str(dna_path),
            "--mode",
            "orf",
            "--genetic-code",
            "11",
            "--frames",
            "[1]",
            "--min-orf-aa",
            "3",
            "--json",
        ],
    )
    assert r_cli.exit_code == 0, r_cli.stdout
    d_cli = json.loads(r_cli.stdout)

    # Path 2: TOML settings file
    toml_all = ws / "settings_exact.toml"
    toml_all.write_text(
        "genetic_code = 11\nframes = [1]\nmin_orf_aa = 3\n",
        encoding="utf-8",
    )
    r_toml = runner.invoke(
        app,
        [
            "translate",
            "--workspace",
            str(ws),
            "--input-path",
            str(dna_path),
            "--mode",
            "orf",
            "--settings",
            str(toml_all),
            "--json",
        ],
    )
    assert r_toml.exit_code == 0, r_toml.stdout
    d_toml = json.loads(r_toml.stdout)

    # Path 3: TOML + CLI override
    toml_base = ws / "settings_base.toml"
    toml_base.write_text(
        "genetic_code = 1\nframes = [1, 2]\nmin_orf_aa = 30\n",
        encoding="utf-8",
    )
    r_ovr = runner.invoke(
        app,
        [
            "translate",
            "--workspace",
            str(ws),
            "--input-path",
            str(dna_path),
            "--mode",
            "orf",
            "--settings",
            str(toml_base),
            "--genetic-code",
            "11",
            "--frames",
            "[1]",
            "--min-orf-aa",
            "3",
            "--json",
        ],
    )
    assert r_ovr.exit_code == 0, r_ovr.stdout
    d_ovr = json.loads(r_ovr.stdout)

    # Path 4: MCP Server
    srv = create_mcp_server(workspace_root=ws)
    mcp_res = await srv.call_tool(
        "translate",
        {
            "input": {"input_path": str(dna_path), "mode": "orf"},
            "settings": {"genetic_code": 11, "frames": [1], "min_orf_aa": 3},
            "workspace_root": str(ws),
        },
    )
    d_mcp = _extract_mcp_payload(mcp_res)

    for other in (d_toml, d_ovr, d_mcp):
        assert canonical_json_dumps(other["output"]) == canonical_json_dumps(d_cli["output"])
        assert canonical_json_dumps(other["effective_settings"]) == canonical_json_dumps(
            d_cli["effective_settings"]
        )
        assert other["settings_sha256"] == d_cli["settings_sha256"]

    # ExecutionRecorder run + deterministic replay
    recorder = ExecutionRecorder(workspace_root=ws)
    recorded = recorder.run_tool(
        "translate",
        {"input_path": dna_path, "mode": "orf"},
        settings_overrides={"genetic_code": 11, "frames": [1], "min_orf_aa": 3},
    )
    runs = recorder.log_store.query(tool_id="translate", limit=1)
    assert len(runs) == 1
    replayed = recorder.replay(runs[0].run_id)
    assert canonical_json_dumps(replayed.model_dump(mode="json")) == canonical_json_dumps(
        recorded.model_dump(mode="json")
    )
    assert canonical_json_dumps(replayed.output.model_dump(mode="json")) == canonical_json_dumps(
        d_cli["output"]
    )


@pytest.mark.asyncio
async def test_gate3_4path_parity_and_replay_protein_props(tmp_path: Path) -> None:
    """4-path CLI/TOML/Override/MCP parity + ExecutionRecorder replay for ``protein_props``."""
    ws = tmp_path / "ws_protein"
    ws.mkdir()
    dna_path = ws / "nkl_syn_cds_record.nkl"
    # Circular -1 strand origin-spanning CDS: forward circle [10, 6) = ATG GCT AAA TGA -> MAK
    fwd_circle = "AAATGACCCGATGGCT"
    rev_circle = reverse_complement(fwd_circle)
    rec = SequenceRecord.from_sequence(
        rev_circle,
        id="nkl_syn_gate3_p",
        topology="circular",
        features=[
            Feature(
                id="cds_synA",
                type="CDS",
                label="synA",
                start=10,
                end=6,
                strand=-1,
            )
        ],
    )
    save_sequence(rec, dna_path)

    app = create_app()
    runner = CliRunner()

    # Path 1: Pure CLI flags
    r_cli = runner.invoke(
        app,
        [
            "protein",
            "--workspace",
            str(ws),
            "--input-path",
            str(dna_path),
            "--cds-feature-id",
            "cds_synA",
            "--genetic-code",
            "11",
            "--ph",
            "7.4",
            "--proteases",
            "TEV",
            "--proteases",
            "Trypsin",
            "--json",
        ],
    )
    assert r_cli.exit_code == 0, r_cli.stdout
    d_cli = json.loads(r_cli.stdout)

    # Path 2: TOML settings file
    toml_all = ws / "protein_exact.toml"
    toml_all.write_text(
        'genetic_code = 11\nph = 7.4\nproteases = ["TEV", "Trypsin"]\n',
        encoding="utf-8",
    )
    r_toml = runner.invoke(
        app,
        [
            "protein",
            "--workspace",
            str(ws),
            "--input-path",
            str(dna_path),
            "--cds-feature-id",
            "cds_synA",
            "--settings",
            str(toml_all),
            "--json",
        ],
    )
    assert r_toml.exit_code == 0, r_toml.stdout
    d_toml = json.loads(r_toml.stdout)

    # Path 3: TOML + CLI override
    toml_base = ws / "protein_base.toml"
    toml_base.write_text(
        'genetic_code = 1\nph = 5.0\nproteases = ["3C"]\n',
        encoding="utf-8",
    )
    r_ovr = runner.invoke(
        app,
        [
            "protein",
            "--workspace",
            str(ws),
            "--input-path",
            str(dna_path),
            "--cds-feature-id",
            "cds_synA",
            "--settings",
            str(toml_base),
            "--genetic-code",
            "11",
            "--ph",
            "7.4",
            "--proteases",
            "TEV",
            "--proteases",
            "Trypsin",
            "--json",
        ],
    )
    assert r_ovr.exit_code == 0, r_ovr.stdout
    d_ovr = json.loads(r_ovr.stdout)

    # Path 4: MCP Server
    srv = create_mcp_server(workspace_root=ws)
    mcp_res = await srv.call_tool(
        "protein_props",
        {
            "input": {"input_path": str(dna_path), "cds_feature_id": "cds_synA"},
            "settings": {"genetic_code": 11, "ph": 7.4, "proteases": ["TEV", "Trypsin"]},
            "workspace_root": str(ws),
        },
    )
    d_mcp = _extract_mcp_payload(mcp_res)

    for other in (d_toml, d_ovr, d_mcp):
        assert canonical_json_dumps(other["output"]) == canonical_json_dumps(d_cli["output"])
        assert canonical_json_dumps(other["effective_settings"]) == canonical_json_dumps(
            d_cli["effective_settings"]
        )
        assert other["settings_sha256"] == d_cli["settings_sha256"]

    # ExecutionRecorder run + deterministic replay
    recorder = ExecutionRecorder(workspace_root=ws)
    recorded = recorder.run_tool(
        "protein_props",
        {"input_path": dna_path, "cds_feature_id": "cds_synA"},
        settings_overrides={"genetic_code": 11, "ph": 7.4, "proteases": ["TEV", "Trypsin"]},
    )
    runs = recorder.log_store.query(tool_id="protein_props", limit=1)
    assert len(runs) == 1
    replayed = recorder.replay(runs[0].run_id)
    assert canonical_json_dumps(replayed.model_dump(mode="json")) == canonical_json_dumps(
        recorded.model_dump(mode="json")
    )
    assert canonical_json_dumps(replayed.output.model_dump(mode="json")) == canonical_json_dumps(
        d_cli["output"]
    )
