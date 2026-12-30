"""Wave 2 Gate 1 and Gate 3 tests for `crispr_design`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import random
from pathlib import Path
from typing import Any, Literal

from hypothesis import given
from hypothesis import settings as hyp_settings
from hypothesis import strategies as st
from nuklain.cli.app import create_app
from nuklain.config import canonical_json_dumps
from nuklain.io import save_sequence
from nuklain.mcp.server import create_mcp_server
from nuklain.model import SequenceRecord, reverse_complement
from nuklain.registry.recorder import ExecutionRecorder
from nuklain.registry.spec import ActionContext
from nuklain.tools.crispr_design import InputModel as CrisprInput
from nuklain.tools.crispr_design import OutputModel as CrisprOutput
from nuklain.tools.crispr_design import SettingsModel as CrisprSettings
from nuklain.tools.crispr_design import execute as run_crispr
from typer.testing import CliRunner


def _balanced_dna(seed: int, length: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _extract_mcp_payload(res: Any) -> dict[str, Any]:
    if getattr(res, "structured_content", None):
        return dict(res.structured_content)
    return dict(json.loads(res.content[0].text))


def _rotated_candidate_signatures(
    out: CrisprOutput,
    seq_len: int,
    shift: int,
) -> list[tuple[Any, ...]]:
    """Build position-normalized candidate signatures invariant under circular shifts."""
    sigs: list[tuple[Any, ...]] = []
    for c in out.candidates:
        sigs.append(
            (
                (c.interval.start + shift) % seq_len,
                (c.interval.end + shift) % seq_len,
                (c.pam_interval.start + shift) % seq_len,
                (c.pam_interval.end + shift) % seq_len,
                (c.protospacer_interval.start + shift) % seq_len,
                (c.protospacer_interval.end + shift) % seq_len,
                (c.cut_position + shift) % seq_len,
                (c.cut_top + shift) % seq_len,
                (c.cut_bottom + shift) % seq_len,
                c.overhang_bp,
                c.strand,
                c.sequence,
                c.rna_sequence,
                c.pam,
                c.score,
                c.on_target_score,
                c.specificity_score,
                c.gc_fraction,
                c.gc_in_range,
                c.has_poly_t,
                c.has_internal_cloning_site,
                c.qc_passed,
                c.oligos.enzyme,
                c.oligos.fwd_overhang,
                c.oligos.rev_overhang,
                c.oligos.u6_g_prepended,
                c.oligos.forward_oligo,
                c.oligos.reverse_oligo,
                c.oligos.has_internal_site,
                (c.hdr_arms.left_interval.start + shift) % seq_len,
                (c.hdr_arms.left_interval.end + shift) % seq_len,
                (c.hdr_arms.right_interval.start + shift) % seq_len,
                (c.hdr_arms.right_interval.end + shift) % seq_len,
                c.hdr_arms.left_length_bp,
                c.hdr_arms.right_length_bp,
                c.hdr_arms.left_sequence,
                c.hdr_arms.right_sequence,
                tuple(sorted(c.mismatches.model_dump().items())),
            )
        )
    return sorted(sigs)


# ---------------------------------------------------------------------------
# Gate 1: Hypothesis Circular-Origin Rotation Invariance
# ---------------------------------------------------------------------------


@given(
    seed=st.integers(min_value=1, max_value=10_000),
    shift=st.integers(min_value=0, max_value=400),
    cas_system=st.sampled_from(["SpCas9_NGG", "SpCas9_NAG", "SaCas9", "Cas12a_TTTV", "SpCas9_NG"]),
    cloning_enzyme=st.sampled_from(["BbsI", "BsaI", "BsmBI", "SapI", "none"]),
    hdr_arm_bp=st.sampled_from([15, 30]),
)
@hyp_settings(max_examples=25, deadline=None)
def test_gate1_circular_origin_rotation_invariance(
    tmp_path_factory: Any,
    seed: int,
    shift: int,
    cas_system: str,
    cloning_enzyme: Literal["BbsI", "BsaI", "BsmBI", "SapI", "none"],
    hdr_arm_bp: int,
) -> None:
    ws = tmp_path_factory.mktemp("gate1_crispr")
    ctx = ActionContext(workspace_root=ws)

    rng = random.Random(seed)
    # Include canonical +1/-1 motifs for SpCas9_NGG, SpCas9_NAG, SaCas9, Cas12a_TTTV, and SpCas9_NG
    motifs = [
        "GACTGACTAGCTAGCTAGCAAGG",                                  # SpCas9 NGG (+1)
        reverse_complement("TCAGTCAGCTAGCTAGCATGTGG"),              # SpCas9 NGG (-1)
        "ATGCTAGCATCGATCGATCAAAG",                                  # SpCas9 NAG (+1)
        "GCATCGATGCTAGCTAGCATCAGGGT",                               # SaCas9 NNGRRT (+1)
        reverse_complement("CGATCGATCGATCGATAGCTAGGAGT"),           # SaCas9 NNGRRT (-1)
        "TTTAAGCTAGCTGATCGATCGATCGAT",                              # Cas12a TTTV (+1)
        reverse_complement("TTTCAGTCGATCGTAGCTAGCTAGCTA"),          # Cas12a TTTV (-1)
    ]
    chunks: list[str] = []
    for motif in motifs:
        chunks.append(_balanced_dna(rng.randint(1, 99999), rng.randint(10, 22)))
        chunks.append(motif)
    base_seq = "".join(chunks)
    n = len(base_seq)
    k = shift % n
    rot_seq = base_seq[k:] + base_seq[:k]

    rec0 = SequenceRecord.from_sequence(base_seq, id="nkl_syn_crispr_orig", topology="circular")
    rec1 = SequenceRecord.from_sequence(rot_seq, id="nkl_syn_crispr_rot", topology="circular")

    settings = CrisprSettings(
        cas_system=cas_system,
        cloning_enzyme=cloning_enzyme,
        hdr_arm_bp=hdr_arm_bp,
        max_candidates=500,
    )
    out0 = run_crispr(CrisprInput(record=rec0), settings, ctx)
    out1 = run_crispr(CrisprInput(record=rec1), settings, ctx)

    assert out0.total_candidates_found == out1.total_candidates_found
    assert out0.total_candidates_found >= 1
    assert out0.qc_passed_count == out1.qc_passed_count
    assert out0.pam_pattern == out1.pam_pattern
    assert out0.pam_side == out1.pam_side
    assert out0.spacer_len == out1.spacer_len
    assert _rotated_candidate_signatures(out0, n, 0) == _rotated_candidate_signatures(out1, n, k)


def test_gate1_explicit_origin_spanning_pam_spacer_and_hdr_invariance(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path)
    # Place SpCas9 protospacer+PAM and Cas12a PAM+spacer right across coordinate 0
    pad = "ATATATATATATATATATATATATATATATATATATATAT"
    base_seq = (
        "CTAGCTAGCAAGG"                         # tail of +1 SpCas9 spacer + AGG PAM
        + pad
        + reverse_complement("TTTCAGTCGATCGTAGCTAGCTAGCTA")
        + pad
        + "GACTGACTAG"                          # head of +1 SpCas9 spacer wrapping across 0
    )
    n = len(base_seq)
    ref = run_crispr(
        CrisprInput(sequence=base_seq, topology="circular"),
        CrisprSettings(cas_system="SpCas9_NGG", cloning_enzyme="BbsI", hdr_arm_bp=25, max_candidates=200),
        ctx,
    )
    assert any(c.wraps_origin for c in ref.candidates)
    assert any(c.hdr_arms.wraps_origin for c in ref.candidates)

    for k in (1, 5, 11, n - 3):
        shifted = base_seq[k:] + base_seq[:k]
        cur = run_crispr(
            CrisprInput(sequence=shifted, topology="circular"),
            CrisprSettings(cas_system="SpCas9_NGG", cloning_enzyme="BbsI", hdr_arm_bp=25, max_candidates=200),
            ctx,
        )
        assert cur.total_candidates_found == ref.total_candidates_found
        assert _rotated_candidate_signatures(ref, n, 0) == _rotated_candidate_signatures(cur, n, k)


# ---------------------------------------------------------------------------
# Gate 3: 4-Path Determinism Parity & ExecutionRecorder Replay
# ---------------------------------------------------------------------------


async def test_gate3_crispr_four_path_determinism_and_replay(tmp_path: Path) -> None:
    ws = tmp_path / "ws_crispr"
    ws.mkdir()
    seq = (
        "ATATATATATATATATATAT"
        + "GACTGACTAGCTAGCTAGCAAGG"
        + _balanced_dna(811, 55)
        + reverse_complement("TCAGTCAGCTAGCTAGCATGTGG")
        + _balanced_dna(812, 60)
        + "TTTAAGCTAGCTGATCGATCGATCGAT"
        + "ATATATATATATATATATAT"
    )
    rec = SequenceRecord.from_sequence(seq, id="nkl_syn_crispr_gate3", topology="circular")
    in_path = save_sequence(rec, ws / "nkl_syn_crispr_gate3.nkl")

    runner = CliRunner()
    app = create_app()

    # Path 1: Direct CLI flags
    r1 = runner.invoke(
        app,
        [
            "crispr",
            "--input-path",
            str(in_path),
            "--cas-system",
            "SpCas9_NGG",
            "--cloning-enzyme",
            "BbsI",
            "--gc-min",
            "0.35",
            "--gc-max",
            "0.75",
            "--hdr-arm-bp",
            "30",
            "--max-mismatches",
            "3",
            "--max-candidates",
            "25",
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r1.exit_code == 0, r1.output

    # Path 2: CLI --settings TOML
    s_toml = ws / "crispr_settings.toml"
    s_toml.write_text(
        'cas_system = "SpCas9_NGG"\n'
        'cloning_enzyme = "BbsI"\n'
        "gc_min = 0.35\n"
        "gc_max = 0.75\n"
        "hdr_arm_bp = 30\n"
        "max_mismatches = 3\n"
        "max_candidates = 25\n",
        encoding="utf-8",
    )
    r2 = runner.invoke(
        app,
        [
            "crispr",
            "--input-path",
            str(in_path),
            "--settings",
            str(s_toml),
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r2.exit_code == 0, r2.output

    # Path 3: --settings TOML overridden by explicit CLI flags
    base_toml = ws / "crispr_base.toml"
    base_toml.write_text(
        'cas_system = "SpCas9_NAG"\n'
        'cloning_enzyme = "SapI"\n'
        "gc_min = 0.10\n"
        "gc_max = 0.90\n"
        "hdr_arm_bp = 100\n"
        "max_mismatches = 0\n"
        "max_candidates = 5\n",
        encoding="utf-8",
    )
    r3 = runner.invoke(
        app,
        [
            "crispr",
            "--input-path",
            str(in_path),
            "--settings",
            str(base_toml),
            "--cas-system",
            "SpCas9_NGG",
            "--cloning-enzyme",
            "BbsI",
            "--gc-min",
            "0.35",
            "--gc-max",
            "0.75",
            "--hdr-arm-bp",
            "30",
            "--max-mismatches",
            "3",
            "--max-candidates",
            "25",
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r3.exit_code == 0, r3.output

    # Path 4: Live MCPServer invocation
    mcp = create_mcp_server()
    r4 = await mcp.call_tool(
        "crispr_design",
        {
            "input": {"input_path": str(in_path)},
            "settings": {
                "cas_system": "SpCas9_NGG",
                "cloning_enzyme": "BbsI",
                "gc_min": 0.35,
                "gc_max": 0.75,
                "hdr_arm_bp": 30,
                "max_mismatches": 3,
                "max_candidates": 25,
            },
            "workspace_root": str(ws),
        },
    )

    d1 = json.loads(r1.stdout)
    d2 = json.loads(r2.stdout)
    d3 = json.loads(r3.stdout)
    d4 = _extract_mcp_payload(r4)

    canon_out_1 = canonical_json_dumps(
        CrisprOutput.model_validate(d1["output"]).model_dump(mode="json", by_alias=True)
    )
    for label, d in [("settings", d2), ("override", d3), ("mcp", d4)]:
        assert canonical_json_dumps(d["effective_settings"]) == canonical_json_dumps(d1["effective_settings"]), (
            f"Effective settings mismatch in {label}"
        )
        canon_out_d = canonical_json_dumps(
            CrisprOutput.model_validate(d["output"]).model_dump(mode="json", by_alias=True)
        )
        assert canon_out_d == canon_out_1, f"Output mismatch in {label}"

    # ExecutionRecorder replay parity
    recorder = ExecutionRecorder(workspace_root=ws)
    rec_res = recorder.run_tool(
        "crispr_design",
        {"input_path": str(in_path)},
        settings_overrides={
            "cas_system": "SpCas9_NGG",
            "cloning_enzyme": "BbsI",
            "gc_min": 0.35,
            "gc_max": 0.75,
            "hdr_arm_bp": 30,
            "max_mismatches": 3,
            "max_candidates": 25,
        },
        ctx=ActionContext(workspace_root=ws),
    )
    assert recorder.last_run_id is not None
    replayed = recorder.replay(recorder.last_run_id, workspace_root=ws)
    assert replayed.settings_sha256 == rec_res.settings_sha256
    assert canonical_json_dumps(rec_res.output.model_dump(mode="json", by_alias=True)) == canon_out_1
    assert canonical_json_dumps(replayed.output.model_dump(mode="json", by_alias=True)) == canon_out_1


async def test_gate3_crispr_cas12a_flags_four_path_and_replay(tmp_path: Path) -> None:
    ws = tmp_path / "ws_crispr_cas12a"
    ws.mkdir()
    seq = (
        "ATATATATATATATATATAT"
        + "TTTAAGCTAGCTGATCGATCGATCGAT"
        + _balanced_dna(901, 40)
        + "TTTCTTTTATTTTATTTTATTTTATTT"  # poly-T spacer failing QC
        + _balanced_dna(902, 40)
        + reverse_complement("TTTCAGTCGATCGTAGCTAGCTAGCTA")
        + "ATATATATATATATATATAT"
    )
    rec = SequenceRecord.from_sequence(seq, id="nkl_syn_cas12a_gate3", topology="circular")
    in_path = save_sequence(rec, ws / "nkl_syn_cas12a_gate3.nkl")

    runner = CliRunner()
    app = create_app()

    # Path 1: Direct CLI flags including boolean negation and QC filtering
    r1 = runner.invoke(
        app,
        [
            "crispr",
            "--input-path",
            str(in_path),
            "--cas-system",
            "Cas12a_TTTV",
            "--cloning-enzyme",
            "BsaI",
            "--no-prepend-u6-g",
            "--require-qc-pass",
            "--hdr-arm-bp",
            "25",
            "--max-candidates",
            "10",
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r1.exit_code == 0, r1.output

    # Path 2: CLI --settings TOML
    s_toml = ws / "cas12a_settings.toml"
    s_toml.write_text(
        'cas_system = "Cas12a_TTTV"\n'
        'cloning_enzyme = "BsaI"\n'
        "prepend_u6_g = false\n"
        "require_qc_pass = true\n"
        "hdr_arm_bp = 25\n"
        "max_candidates = 10\n",
        encoding="utf-8",
    )
    r2 = runner.invoke(
        app,
        [
            "crispr",
            "--input-path",
            str(in_path),
            "--settings",
            str(s_toml),
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r2.exit_code == 0, r2.output

    # Path 3: --settings TOML overridden by CLI flags
    base_toml = ws / "cas12a_base.toml"
    base_toml.write_text(
        'cas_system = "SpCas9_NGG"\n'
        'cloning_enzyme = "BbsI"\n'
        "prepend_u6_g = true\n"
        "require_qc_pass = false\n"
        "hdr_arm_bp = 50\n"
        "max_candidates = 3\n",
        encoding="utf-8",
    )
    r3 = runner.invoke(
        app,
        [
            "crispr",
            "--input-path",
            str(in_path),
            "--settings",
            str(base_toml),
            "--cas-system",
            "Cas12a_TTTV",
            "--cloning-enzyme",
            "BsaI",
            "--no-prepend-u6-g",
            "--require-qc-pass",
            "--hdr-arm-bp",
            "25",
            "--max-candidates",
            "10",
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r3.exit_code == 0, r3.output

    # Path 4: Live MCPServer invocation
    mcp = create_mcp_server()
    r4 = await mcp.call_tool(
        "crispr_design",
        {
            "input": {"input_path": str(in_path)},
            "settings": {
                "cas_system": "Cas12a_TTTV",
                "cloning_enzyme": "BsaI",
                "prepend_u6_g": False,
                "require_qc_pass": True,
                "hdr_arm_bp": 25,
                "max_candidates": 10,
            },
            "workspace_root": str(ws),
        },
    )

    d1 = json.loads(r1.stdout)
    d2 = json.loads(r2.stdout)
    d3 = json.loads(r3.stdout)
    d4 = _extract_mcp_payload(r4)

    canon_out_1 = canonical_json_dumps(
        CrisprOutput.model_validate(d1["output"]).model_dump(mode="json", by_alias=True)
    )
    for label, d in [("settings", d2), ("override", d3), ("mcp", d4)]:
        assert canonical_json_dumps(d["effective_settings"]) == canonical_json_dumps(d1["effective_settings"]), (
            f"Effective settings mismatch in {label}"
        )
        canon_out_d = canonical_json_dumps(
            CrisprOutput.model_validate(d["output"]).model_dump(mode="json", by_alias=True)
        )
        assert canon_out_d == canon_out_1, f"Output mismatch in {label}"

    recorder = ExecutionRecorder(workspace_root=ws)
    rec_res = recorder.run_tool(
        "crispr_design",
        {"input_path": str(in_path)},
        settings_overrides={
            "cas_system": "Cas12a_TTTV",
            "cloning_enzyme": "BsaI",
            "prepend_u6_g": False,
            "require_qc_pass": True,
            "hdr_arm_bp": 25,
            "max_candidates": 10,
        },
        ctx=ActionContext(workspace_root=ws),
    )
    assert recorder.last_run_id is not None
    replayed = recorder.replay(recorder.last_run_id, workspace_root=ws)
    assert replayed.settings_sha256 == rec_res.settings_sha256
    assert canonical_json_dumps(rec_res.output.model_dump(mode="json", by_alias=True)) == canon_out_1
    assert canonical_json_dumps(replayed.output.model_dump(mode="json", by_alias=True)) == canon_out_1
