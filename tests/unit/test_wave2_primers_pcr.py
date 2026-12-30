"""Wave 2 verification gates for `primer_design` and `pcr`:
1. Hypothesis circular-origin rotation invariance
2. Gold thermodynamic parity vs Primer3 & BioPython SantaLucia-Owczarzy
3. 4-path determinism parity (CLI flags, --settings, flag override, MCPServer) + ExecutionRecorder replay

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import random
import tempfile
from pathlib import Path
from typing import Any

import primer3
import pytest
from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt
from hypothesis import given, settings
from hypothesis import strategies as st
from nuklain.cli.app import create_app
from nuklain.config import canonical_json_dumps
from nuklain.io.dispatch import save_sequence
from nuklain.mcp.server import create_mcp_server
from nuklain.model import CircularInterval, Feature, SequenceRecord, reverse_complement
from nuklain.registry.recorder import ExecutionRecorder
from nuklain.registry.spec import ActionContext
from nuklain.tools.pcr.schema import InputModel as PcrInputModel
from nuklain.tools.pcr.schema import OutputModel as PcrOutputModel
from nuklain.tools.pcr.schema import SettingsModel as PcrSettingsModel
from nuklain.tools.pcr.tool import execute as execute_pcr
from nuklain.tools.primer_design import (
    InputModel as PrimerInputModel,
)
from nuklain.tools.primer_design import (
    OutputModel as PrimerOutputModel,
)
from nuklain.tools.primer_design import (
    SettingsModel as PrimerSettingsModel,
)
from nuklain.tools.primer_design import (
    calc_hairpin,
    calc_heterodimer,
    calc_homodimer,
    calc_tm,
    calc_tm_pure_nn,
)
from nuklain.tools.primer_design.tool import execute as execute_primer_design
from typer.testing import CliRunner


def _balanced_plasmid(seed: int, length: int) -> str:
    """Create a deterministic balanced synthetic circular DNA sequence without repeat traps."""
    rng = random.Random(seed)
    alphabet = ("A", "T", "C", "G")
    out: list[str] = []
    for i in range(length):
        if len(out) >= 3 and out[-1] == out[-2] == out[-3]:
            pool = [b for b in alphabet if b != out[-1]]
        else:
            pool = list(alphabet)
        if i % 4 == 0:
            gc = [b for b in pool if b in ("G", "C")]
            if gc:
                pool = gc
        out.append(rng.choice(pool))
    return "".join(out)


def _rotate_dna(seq: str, shift: int) -> str:
    """Rotate circular DNA so old coordinate `shift` becomes index `0`."""
    n = len(seq)
    s = shift % n
    return seq[s:] + seq[:s]


# ---------------------------------------------------------------------------
# Gate 1: Hypothesis Circular-Origin Rotation Invariance
# ---------------------------------------------------------------------------


@settings(max_examples=25, deadline=None)
@given(
    seed=st.integers(min_value=1, max_value=100_000),
    seq_len=st.integers(min_value=240, max_value=420),
    target_start=st.integers(min_value=20, max_value=110),
    target_len=st.integers(min_value=80, max_value=120),
    rot_frac=st.floats(min_value=0.0, max_value=0.9999),
)
def test_gate1_hypothesis_primer_design_circular_rotation_invariance(
    seed: int,
    seq_len: int,
    target_start: int,
    target_len: int,
    rot_frac: float,
) -> None:
    seq = _balanced_plasmid(seed=seed, length=seq_len)
    target_end = (target_start + target_len) % seq_len
    delta = int(rot_frac * seq_len) % seq_len

    rot_seq = _rotate_dna(seq, delta)
    rot_start = (target_start - delta) % seq_len
    rot_end = (target_end - delta) % seq_len

    with tempfile.TemporaryDirectory() as tmp:
        ctx = ActionContext(workspace_root=Path(tmp))
        design_settings = PrimerSettingsModel(polymerase="Q5", gc_clamp=False, max_candidates=5)

        out_orig = execute_primer_design(
            PrimerInputModel(
                sequence=seq,
                topology="circular",
                mode="pair",
                target_start=target_start,
                target_end=target_end,
                flank_bp=0,
                name_prefix="nkl_syn_rot",
            ),
            design_settings,
            ctx,
        )
        out_rot = execute_primer_design(
            PrimerInputModel(
                sequence=rot_seq,
                topology="circular",
                mode="pair",
                target_start=rot_start,
                target_end=rot_end,
                flank_bp=0,
                name_prefix="nkl_syn_rot",
            ),
            design_settings,
            ctx,
        )

    assert out_orig.best_pair is not None
    assert out_rot.best_pair is not None
    p0 = out_orig.best_pair
    p1 = out_rot.best_pair

    assert p0.amplicon_bp == p1.amplicon_bp == target_len
    assert p0.forward.sequence == p1.forward.sequence
    assert p0.reverse.sequence == p1.reverse.sequence
    assert p0.forward.binding_tm == p1.forward.binding_tm
    assert p0.reverse.binding_tm == p1.reverse.binding_tm
    assert p0.penalty == p1.penalty
    assert p0.recommended_anneal_tm == p1.recommended_anneal_tm
    assert p0.heterodimer_dg == p1.heterodimer_dg
    rot_fwd = CircularInterval(start=p0.forward.start, end=p0.forward.end, strand=1).rotate(
        delta, seq_len
    )
    rot_rev = CircularInterval(start=p0.reverse.start, end=p0.reverse.end, strand=-1).rotate(
        delta, seq_len
    )
    assert (rot_fwd.start, rot_fwd.end) == (p1.forward.start, p1.forward.end)
    assert (rot_rev.start, rot_rev.end) == (p1.reverse.start, p1.reverse.end)


@settings(max_examples=25, deadline=None)
@given(
    seed=st.integers(min_value=1, max_value=100_000),
    seq_len=st.integers(min_value=260, max_value=440),
    target_start=st.integers(min_value=10, max_value=100),
    target_len=st.integers(min_value=110, max_value=140),
    rot_frac=st.floats(min_value=0.0, max_value=0.9999),
)
def test_gate1_hypothesis_pcr_circular_rotation_invariance(
    seed: int,
    seq_len: int,
    target_start: int,
    target_len: int,
    rot_frac: float,
) -> None:
    seq = _balanced_plasmid(seed=seed, length=seq_len)
    target_end = (target_start + target_len) % seq_len
    # Ensure amplicon interior is unique on circular plasmid by extracting 22-mers cleanly
    fwd_iv = CircularInterval(start=target_start, end=(target_start + 22) % seq_len, strand=1)
    rev_start = (target_end - 22) % seq_len
    rev_iv = CircularInterval(start=rev_start, end=target_end, strand=-1)
    fwd_seq = fwd_iv.extract(seq, "circular")
    rev_seq = rev_iv.extract(seq, "circular", orient_by_strand=True)

    feat_start = (target_start + 30) % seq_len
    feat_end = (target_start + target_len - 30) % seq_len
    feat_iv = CircularInterval(start=feat_start, end=feat_end, strand=1)
    feat = Feature(
        id="f_rot",
        type="CDS",
        label="nkl_syn_rot_feat",
        start=feat_iv.start,
        end=feat_iv.end,
        strand=1,
    )

    rec_orig = SequenceRecord.from_sequence(
        seq,
        id="nkl_syn_circ_orig",
        topology="circular",
        features=[feat],
    )

    delta = int(rot_frac * seq_len) % seq_len
    rot_seq = _rotate_dna(seq, delta)
    rot_iv = feat_iv.rotate(delta, seq_len)
    rot_feat = feat.model_copy(update={"start": rot_iv.start, "end": rot_iv.end})
    rec_rot = SequenceRecord.from_sequence(
        rot_seq,
        id="nkl_syn_circ_orig",
        topology="circular",
        features=[rot_feat],
    )

    with tempfile.TemporaryDirectory() as tmp:
        ctx = ActionContext(workspace_root=Path(tmp))
        pcr_settings = PcrSettingsModel(polymerase="Q5", min_3prime_match=12, max_mismatches=1)

        out_orig = execute_pcr(
            PcrInputModel(record=rec_orig, fwd_primer=fwd_seq, rev_primer=rev_seq),
            pcr_settings,
            ctx,
        )
        out_rot = execute_pcr(
            PcrInputModel(record=rec_rot, fwd_primer=fwd_seq, rev_primer=rev_seq),
            pcr_settings,
            ctx,
        )

    assert out_orig.amplicon_bp == out_rot.amplicon_bp == target_len
    assert out_orig.record.sequence_str() == out_rot.record.sequence_str()
    assert out_orig.fwd_binding.binding_tm == out_rot.fwd_binding.binding_tm
    assert out_orig.rev_binding.binding_tm == out_rot.rev_binding.binding_tm
    assert len(out_orig.off_targets) == len(out_rot.off_targets)
    assert len(out_orig.record.current.features) == len(out_rot.record.current.features) == 1
    f0 = out_orig.record.current.features[0]
    f1 = out_rot.record.current.features[0]
    assert (f0.start, f0.end, f0.strand, f0.label) == (f1.start, f1.end, f1.strand, f1.label)


# ---------------------------------------------------------------------------
# Gate 2: Gold Thermodynamic Accuracy (within +/- 0.2 C and +/- 0.2 kcal/mol)
# ---------------------------------------------------------------------------

_GOLD_OLIGOS = [
    # Balanced 20-mer
    "ATGCTAGCTAGCATGCATCG",
    # AT-rich 24-mer
    "AATTATATAGCGATATTAATCGAT",
    # GC-rich 18-mer
    "GCGCGTACGGCGATCCGC",
    # Long 26-mer
    "CGTACGTAGCTGACTGATCGATGCTA",
    # Self-complementary palindromic 18-mer
    "ATCGGCGATCGATCGATT",
    # Strong hairpin stem-loop oligo
    "GGGGAAAACCCCAAAATTTTGGGGCCCC",
]


@pytest.mark.parametrize("oligo", _GOLD_OLIGOS)
def test_gate2_gold_tm_accuracy_vs_primer3_and_biopython(oligo: str) -> None:
    na_mm = 50.0
    mg_mm = 2.0
    dntp_mm = 0.2
    primer_conc_nm = 500.0

    # 1. SantaLucia 1998 + Owczarzy 2008
    tm_ow08 = calc_tm(
        oligo,
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        tm_method="santalucia1998",
        salt_correction="owczarzy2008",
    )
    tm_pure_ow08 = calc_tm_pure_nn(
        oligo,
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        salt_correction="owczarzy2008",
    )
    p3_ow08 = primer3.calc_tm(
        oligo,
        mv_conc=na_mm,
        dv_conc=mg_mm,
        dntp_conc=dntp_mm,
        dna_conc=primer_conc_nm,
        tm_method="santalucia",
        salt_corrections_method="owczarzy",
    )
    bp_ow08 = mt.Tm_NN(
        Seq(oligo),
        nn_table=mt.DNA_NN3,
        Na=na_mm,
        Mg=mg_mm,
        dNTPs=dntp_mm,
        dnac1=primer_conc_nm / 2.0,
        dnac2=primer_conc_nm / 2.0,
        saltcorr=7,
    )
    assert abs(tm_ow08 - p3_ow08) <= 0.2
    assert abs(tm_ow08 - bp_ow08) <= 0.2
    assert abs(tm_pure_ow08 - p3_ow08) <= 0.2

    # 2. SantaLucia 1998 salt correction
    tm_sl98 = calc_tm(
        oligo,
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        tm_method="santalucia1998",
        salt_correction="santalucia1998",
    )
    tm_pure_sl98 = calc_tm_pure_nn(
        oligo,
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        salt_correction="santalucia1998",
    )
    p3_sl98 = primer3.calc_tm(
        oligo,
        mv_conc=na_mm,
        dv_conc=mg_mm,
        dntp_conc=dntp_mm,
        dna_conc=primer_conc_nm,
        tm_method="santalucia",
        salt_corrections_method="santalucia",
    )
    assert abs(tm_sl98 - p3_sl98) <= 0.2
    assert abs(tm_pure_sl98 - p3_sl98) <= 0.2

    # 3. Owczarzy 2004 monovalent-equivalent salt correction vs BioPython saltcorr=6
    tm_ow04 = calc_tm(
        oligo,
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        tm_method="santalucia1998",
        salt_correction="owczarzy2004",
    )
    tm_pure_ow04 = calc_tm_pure_nn(
        oligo,
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        salt_correction="owczarzy2004",
    )
    bp_ow04 = mt.Tm_NN(
        Seq(oligo),
        nn_table=mt.DNA_NN3,
        Na=na_mm,
        Mg=mg_mm,
        dNTPs=dntp_mm,
        dnac1=primer_conc_nm / 2.0,
        dnac2=primer_conc_nm / 2.0,
        saltcorr=6,
    )
    assert abs(tm_ow04 - bp_ow04) <= 0.2
    assert abs(tm_pure_ow04 - bp_ow04) <= 0.2

    # 4. Breslauer 1986 vs Primer3 Breslauer
    tm_br = calc_tm(
        oligo,
        na_mm=na_mm,
        mg_mm=mg_mm,
        dntp_mm=dntp_mm,
        primer_conc_nm=primer_conc_nm,
        tm_method="breslauer1986",
        salt_correction="santalucia1998",
    )
    p3_br = primer3.calc_tm(
        oligo,
        mv_conc=na_mm,
        dv_conc=mg_mm,
        dntp_conc=dntp_mm,
        dna_conc=primer_conc_nm,
        tm_method="breslauer",
        salt_corrections_method="santalucia",
    )
    assert abs(tm_br - p3_br) <= 0.2


def test_gate2_gold_hairpin_and_dimer_accuracy_vs_primer3() -> None:
    na_mm = 50.0
    mg_mm = 2.0
    dntp_mm = 0.2
    primer_conc_nm = 500.0
    hp_seq = "GGGGAAAACCCCAAAATTTTGGGGCCCC"
    dimer_a = "GCATGCATGCTAGCTAGCATGC"
    dimer_b = "GCATGCTAGCTAGCATGCATGC"

    hp = calc_hairpin(hp_seq, na_mm=na_mm, mg_mm=mg_mm, dntp_mm=dntp_mm, primer_conc_nm=primer_conc_nm)
    p3_hp = primer3.calc_hairpin(hp_seq, mv_conc=na_mm, dv_conc=mg_mm, dntp_conc=dntp_mm, dna_conc=primer_conc_nm)
    assert abs(hp.dg_kcal - p3_hp.dg / 1000.0) <= 0.2
    assert abs(hp.tm - p3_hp.tm) <= 0.2

    homo = calc_homodimer(dimer_a, na_mm=na_mm, mg_mm=mg_mm, dntp_mm=dntp_mm, primer_conc_nm=primer_conc_nm)
    p3_homo = primer3.calc_homodimer(dimer_a, mv_conc=na_mm, dv_conc=mg_mm, dntp_conc=dntp_mm, dna_conc=primer_conc_nm)
    assert abs(homo.dg_kcal - p3_homo.dg / 1000.0) <= 0.2
    assert abs(homo.tm - p3_homo.tm) <= 0.2

    het = calc_heterodimer(dimer_a, dimer_b, na_mm=na_mm, mg_mm=mg_mm, dntp_mm=dntp_mm, primer_conc_nm=primer_conc_nm)
    p3_het = primer3.calc_heterodimer(
        dimer_a, dimer_b, mv_conc=na_mm, dv_conc=mg_mm, dntp_conc=dntp_mm, dna_conc=primer_conc_nm
    )
    assert abs(het.dg_kcal - p3_het.dg / 1000.0) <= 0.2
    assert abs(het.tm - p3_het.tm) <= 0.2


# ---------------------------------------------------------------------------
# Gate 3: 4-Path Determinism Parity & ExecutionRecorder Replay
# ---------------------------------------------------------------------------


def _extract_mcp_payload(res: Any) -> dict[str, Any]:
    if getattr(res, "structured_content", None):
        return dict(res.structured_content)
    return dict(json.loads(res.content[0].text))


async def test_gate3_primer_design_four_path_determinism_and_replay(tmp_path: Path) -> None:
    ws = tmp_path / "ws_primers"
    ws.mkdir()
    tmpl_seq = _balanced_plasmid(seed=777, length=380)
    tmpl = SequenceRecord.from_sequence(tmpl_seq, id="nkl_syn_gate3", topology="circular")
    tmpl_path = save_sequence(tmpl, ws / "nkl_syn_gate3.nkl")

    runner = CliRunner()
    app = create_app()

    # Path 1: Direct CLI flags
    r1 = runner.invoke(
        app,
        [
            "primers",
            "--input-path",
            str(tmpl_path),
            "--mode",
            "pair",
            "--target-start",
            "40",
            "--target-end",
            "260",
            "--polymerase",
            "Phusion",
            "--target-tm",
            "61.0",
            "--max-candidates",
            "3",
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r1.exit_code == 0, r1.output

    # Path 2: CLI --settings file.toml
    settings_toml = ws / "primer_settings.toml"
    settings_toml.write_text(
        'polymerase = "Phusion"\ntarget_tm = 61.0\nmax_candidates = 3\n',
        encoding="utf-8",
    )
    r2 = runner.invoke(
        app,
        [
            "primers",
            "--input-path",
            str(tmpl_path),
            "--mode",
            "pair",
            "--target-start",
            "40",
            "--target-end",
            "260",
            "--settings",
            str(settings_toml),
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r2.exit_code == 0, r2.output

    # Path 3: --settings base overridden by explicit CLI flags
    base_toml = ws / "primer_base.toml"
    base_toml.write_text(
        'polymerase = "Taq"\ntarget_tm = 54.0\nmax_candidates = 8\n',
        encoding="utf-8",
    )
    r3 = runner.invoke(
        app,
        [
            "primers",
            "--input-path",
            str(tmpl_path),
            "--mode",
            "pair",
            "--target-start",
            "40",
            "--target-end",
            "260",
            "--settings",
            str(base_toml),
            "--polymerase",
            "Phusion",
            "--target-tm",
            "61.0",
            "--max-candidates",
            "3",
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r3.exit_code == 0, r3.output

    # Path 4: MCPServer
    mcp = create_mcp_server()
    r4 = await mcp.call_tool(
        "primer_design",
        {
            "input": {
                "input_path": str(tmpl_path),
                "mode": "pair",
                "target_start": 40,
                "target_end": 260,
            },
            "settings": {
                "polymerase": "Phusion",
                "target_tm": 61.0,
                "max_candidates": 3,
            },
            "workspace_root": str(ws),
        },
    )

    d1 = json.loads(r1.stdout)
    d2 = json.loads(r2.stdout)
    d3 = json.loads(r3.stdout)
    d4 = _extract_mcp_payload(r4)

    canon_out_1 = canonical_json_dumps(
        PrimerOutputModel.model_validate(d1["output"]).model_dump(mode="json", by_alias=True)
    )
    for label, d in [("settings", d2), ("override", d3), ("mcp", d4)]:
        assert canonical_json_dumps(d["effective_settings"]) == canonical_json_dumps(d1["effective_settings"]), (
            f"Effective settings mismatch in {label}"
        )
        canon_out_d = canonical_json_dumps(
            PrimerOutputModel.model_validate(d["output"]).model_dump(mode="json", by_alias=True)
        )
        assert canon_out_d == canon_out_1, f"Output mismatch in {label}"

    # ExecutionRecorder replay parity
    recorder = ExecutionRecorder(workspace_root=ws)
    rec_res = recorder.run_tool(
        "primer_design",
        {"input_path": str(tmpl_path), "mode": "pair", "target_start": 40, "target_end": 260},
        settings_overrides={"polymerase": "Phusion", "target_tm": 61.0, "max_candidates": 3},
        ctx=ActionContext(workspace_root=ws),
    )
    assert recorder.last_run_id is not None
    replayed = recorder.replay(recorder.last_run_id, workspace_root=ws)
    assert replayed.settings_sha256 == rec_res.settings_sha256
    assert canonical_json_dumps(rec_res.output.model_dump(mode="json", by_alias=True)) == canon_out_1
    assert canonical_json_dumps(replayed.output.model_dump(mode="json", by_alias=True)) == canon_out_1


async def test_gate3_pcr_four_path_determinism_and_replay(tmp_path: Path) -> None:
    ws = tmp_path / "ws_pcr"
    ws.mkdir()
    tmpl_seq = _balanced_plasmid(seed=888, length=420)
    fwd = tmpl_seq[50:72]
    rev = reverse_complement(tmpl_seq[280:302])
    tmpl = SequenceRecord.from_sequence(
        tmpl_seq,
        id="nkl_syn_pcr_g3",
        topology="circular",
        features=[Feature(id="f_g3", type="CDS", label="nkl_syn_orf", start=90, end=250, strand=1)],
    )
    tmpl_path = save_sequence(tmpl, ws / "nkl_syn_pcr_g3.nkl")

    runner = CliRunner()
    app = create_app()

    # Path 1: Direct CLI flags
    r1 = runner.invoke(
        app,
        [
            "pcr",
            "--input-path",
            str(tmpl_path),
            "--fwd-primer",
            fwd,
            "--rev-primer",
            rev,
            "--polymerase",
            "Taq",
            "--max-mismatches",
            "1",
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r1.exit_code == 0, r1.output

    # Path 2: CLI --settings file.toml
    settings_toml = ws / "pcr_settings.toml"
    settings_toml.write_text('polymerase = "Taq"\nmax_mismatches = 1\n', encoding="utf-8")
    r2 = runner.invoke(
        app,
        [
            "pcr",
            "--input-path",
            str(tmpl_path),
            "--fwd-primer",
            fwd,
            "--rev-primer",
            rev,
            "--settings",
            str(settings_toml),
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r2.exit_code == 0, r2.output

    # Path 3: --settings base overridden by explicit CLI flags
    base_toml = ws / "pcr_base.toml"
    base_toml.write_text('polymerase = "Q5"\nmax_mismatches = 2\n', encoding="utf-8")
    r3 = runner.invoke(
        app,
        [
            "pcr",
            "--input-path",
            str(tmpl_path),
            "--fwd-primer",
            fwd,
            "--rev-primer",
            rev,
            "--settings",
            str(base_toml),
            "--polymerase",
            "Taq",
            "--max-mismatches",
            "1",
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r3.exit_code == 0, r3.output

    # Path 4: MCPServer
    mcp = create_mcp_server()
    r4 = await mcp.call_tool(
        "pcr",
        {
            "input": {
                "input_path": str(tmpl_path),
                "fwd_primer": fwd,
                "rev_primer": rev,
            },
            "settings": {
                "polymerase": "Taq",
                "max_mismatches": 1,
            },
            "workspace_root": str(ws),
        },
    )

    d1 = json.loads(r1.stdout)
    d2 = json.loads(r2.stdout)
    d3 = json.loads(r3.stdout)
    d4 = _extract_mcp_payload(r4)

    canon_out_1 = canonical_json_dumps(
        PcrOutputModel.model_validate(d1["output"]).model_dump(mode="json", by_alias=True)
    )
    for label, d in [("settings", d2), ("override", d3), ("mcp", d4)]:
        assert canonical_json_dumps(d["effective_settings"]) == canonical_json_dumps(d1["effective_settings"]), (
            f"Effective settings mismatch in {label}"
        )
        canon_out_d = canonical_json_dumps(
            PcrOutputModel.model_validate(d["output"]).model_dump(mode="json", by_alias=True)
        )
        assert canon_out_d == canon_out_1, f"Output mismatch in {label}"

    # ExecutionRecorder replay parity
    recorder = ExecutionRecorder(workspace_root=ws)
    rec_res = recorder.run_tool(
        "pcr",
        {"input_path": str(tmpl_path), "fwd_primer": fwd, "rev_primer": rev},
        settings_overrides={"polymerase": "Taq", "max_mismatches": 1},
        ctx=ActionContext(workspace_root=ws),
    )
    assert recorder.last_run_id is not None
    replayed = recorder.replay(recorder.last_run_id, workspace_root=ws)
    assert replayed.settings_sha256 == rec_res.settings_sha256
    assert canonical_json_dumps(rec_res.output.model_dump(mode="json", by_alias=True)) == canon_out_1
    assert canonical_json_dumps(replayed.output.model_dump(mode="json", by_alias=True)) == canon_out_1
