"""Wave 2 Gate 1–3 tests for `digest` and `ligation` tools and REBASE enzyme catalogs.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import random
from pathlib import Path
from typing import Any

from Bio import Restriction
from Bio.Seq import Seq
from hypothesis import given
from hypothesis import settings as hyp_settings
from hypothesis import strategies as st
from nuklain.cli.app import create_app
from nuklain.config import canonical_json_dumps
from nuklain.history.dag import checkout_state
from nuklain.io import save_sequence
from nuklain.mcp.server import create_mcp_server
from nuklain.model import Feature, SequenceRecord, reverse_complement
from nuklain.registry.recorder import ExecutionRecorder
from nuklain.registry.spec import ActionContext
from nuklain.tools.digest import (
    InputModel as DigestInput,
)
from nuklain.tools.digest import (
    OutputModel as DigestOutput,
)
from nuklain.tools.digest import (
    SettingsModel as DigestSettings,
)
from nuklain.tools.digest import (
    execute as run_digest,
)
from nuklain.tools.digest import (
    load_enzyme_catalog,
)
from nuklain.tools.ligation import (
    OutputModel as LigationOutput,
)
from nuklain.tools.ligation import (
    SettingsModel as LigationSettings,
)
from nuklain.tools.ligation import (
    execute as run_ligation,
)
from nuklain.tools.ligation.schema import InputModel as LigationInput
from typer.testing import CliRunner


def _balanced_dna(seed: int, length: int) -> str:
    rng = random.Random(seed)
    bases = "ACGT"
    return "".join(rng.choice(bases) for _ in range(length))


def _canonical_circle(seq: str) -> str:
    if not seq:
        return ""
    n = len(seq)
    doubled = seq + seq
    return min(doubled[i : i + n] for i in range(n))


def _same_circular(a: str, b: str) -> bool:
    return len(a) == len(b) and b in (a + a)


def _extract_mcp_payload(res: Any) -> dict[str, Any]:
    if getattr(res, "structured_content", None):
        return dict(res.structured_content)
    return dict(json.loads(res.content[0].text))


def _bio_restriction_top_strand_pieces(seq: str, enzyme_name: str, linear: bool) -> list[str]:
    enz = getattr(Restriction, enzyme_name)
    raw = [str(frag) for frag in enz.catalyse(Seq(seq), linear=linear)]
    return raw


# ---------------------------------------------------------------------------
# Gate 1: Hypothesis Circular-Origin Rotation Invariance for `digest`
# ---------------------------------------------------------------------------


@given(
    seed=st.integers(min_value=1, max_value=10_000),
    shift=st.integers(min_value=0, max_value=300),
    dam=st.booleans(),
    dcm=st.booleans(),
    cpg=st.booleans(),
    enz_combo=st.sampled_from(
        [
            ["EcoRI", "BamHI"],
            ["BsaI", "SapI"],
            ["PstI", "KpnI", "SmaI"],
            ["ClaI", "DpnI", "SacII"],
        ]
    ),
)
@hyp_settings(max_examples=30, deadline=None)
def test_gate1_circular_origin_rotation_invariance(
    tmp_path_factory: Any,
    seed: int,
    shift: int,
    dam: bool,
    dcm: bool,
    cpg: bool,
    enz_combo: list[str],
) -> None:
    ws = tmp_path_factory.mktemp("gate1_digest")
    ctx = ActionContext(workspace_root=ws)

    # Include palindromic Type II, asymmetric Type IIS (+1/-1), and Dam/Dcm/CpG motifs
    motifs = [
        "GAATTC",       # EcoRI
        "GGATCC",       # BamHI + Dam GATC
        "CTGCAG",       # PstI
        "GGTACC",       # KpnI
        "CCCGGG",       # SmaI + CpG
        "GGTCTCAATGC",  # BsaI +1
        "GCATTGAGACC",  # BsaI -1
        "GCTCTTCAAAT",  # SapI +1
        "AATTTGAAGAGC", # SapI -1
        "GATCGAT",      # ClaI + Dam GATC + DpnI
        "CCWGG".replace("W", "A"),  # Dcm
        "CCGCGG",       # SacII + CpG
    ]
    rng = random.Random(seed)
    chunks: list[str] = []
    for motif in motifs:
        chunks.append(_balanced_dna(rng.randint(1, 99999), rng.randint(12, 24)))
        chunks.append(motif)
    base_seq = "".join(chunks)
    n = len(base_seq)
    k = shift % n
    rot_seq = base_seq[k:] + base_seq[:k]

    rec0 = SequenceRecord.from_sequence(base_seq, id="nkl_syn_orig", topology="circular")
    rec1 = SequenceRecord.from_sequence(rot_seq, id="nkl_syn_rot", topology="circular")

    settings = DigestSettings(
        methylation_state={"dam": dam, "dcm": dcm, "cpg": cpg},
        sort_by="size",
        gel_percent=1.0,
    )
    out0 = run_digest(DigestInput(record=rec0, enzymes=enz_combo), settings, ctx)
    out1 = run_digest(DigestInput(record=rec1, enzymes=enz_combo), settings, ctx)

    assert out0.cut_count == out1.cut_count
    assert len(out0.blocked_sites) == len(out1.blocked_sites)
    assert sum(f.length for f in out0.fragments) == n
    assert sum(f.length for f in out1.fragments) == n

    if out0.cut_count == 0:
        assert len(out0.fragments) == 1 and len(out1.fragments) == 1
        assert _same_circular(out0.fragments[0].sequence, out1.fragments[0].sequence)
    else:
        sig0 = sorted(
            (
                f.length,
                f.sequence,
                f.left_end.overhang_type,
                f.left_end.overhang_seq,
                f.right_end.overhang_type,
                f.right_end.overhang_seq,
                f.rf,
            )
            for f in out0.fragments
        )
        sig1 = sorted(
            (
                f.length,
                f.sequence,
                f.left_end.overhang_type,
                f.left_end.overhang_seq,
                f.right_end.overhang_type,
                f.right_end.overhang_seq,
                f.rf,
            )
            for f in out1.fragments
        )
        assert sig0 == sig1


def test_gate1_explicit_origin_spanning_cleavage_invariance(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path)
    # Place EcoRI GAATTC across pos 0 (TTC at start, GAA at end) and BsaI GGTCTC across pos 0
    for core, enz in [
        ("TTC" + _balanced_dna(101, 40) + "GGATCC" + _balanced_dna(202, 40) + "GAA", ["EcoRI", "BamHI"]),
        ("TCTCAATGC" + _balanced_dna(303, 45) + "GCTCTTCGGAT" + _balanced_dna(404, 45) + "GG", ["BsaI", "SapI"]),
    ]:
        n = len(core)
        ref = run_digest(
            DigestInput(sequence=core, topology="circular", enzymes=enz),
            DigestSettings(sort_by="size"),
            ctx,
        )
        assert ref.cut_count == 2
        for rot in (1, 3, 7, 19, n - 2):
            shifted = core[rot:] + core[:rot]
            cur = run_digest(
                DigestInput(sequence=shifted, topology="circular", enzymes=enz),
                DigestSettings(sort_by="size"),
                ctx,
            )
            assert [(f.length, f.sequence, f.left_end.overhang_seq, f.right_end.overhang_seq) for f in cur.fragments] == [
                (f.length, f.sequence, f.left_end.overhang_seq, f.right_end.overhang_seq) for f in ref.fragments
            ]


# ---------------------------------------------------------------------------
# Gate 2: REBASE / Bio.Restriction Gold Parity & digest -> ligation Round-Trip
# ---------------------------------------------------------------------------


def test_gate2_rebase_gold_parity_over_45_enzymes(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path)
    catalog = load_enzyme_catalog("configs/enzymes/rebase_commercial.toml", workspace_root=tmp_path)
    assert len(catalog) >= 45

    # Exclude DpnI from generic unmethylated Bio.Restriction single-site check (tested explicitly below with Dam)
    # Also note Bio.Restriction models linear vs circular identically for cut offsets; test 48+ commercial enzymes!
    # Map any site using N or W/R/Y/S/K/M with concrete example match on both +1 and -1 orientations.
    concrete_map = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "A", "Y": "C", "W": "A", "S": "G", "M": "A", "K": "G", "B": "C", "D": "A", "H": "A", "V": "A", "N": "A"}

    checked = 0
    for name, edef in sorted(catalog.items()):
        if name == "DpnI":
            continue
        concrete_site = "".join(concrete_map[ch] for ch in edef.site)
        pad_left = "TTTTTCCCCC"
        pad_mid = "AAAAATTTTT"
        pad_right = "GGGGGCCCCC"
        # Include both +1 orientation and -1 orientation (reverse complement of concrete_site)
        test_seq = pad_left + concrete_site + "ATGCA" + pad_mid + "TGCTA" + reverse_complement(concrete_site) + pad_right

        bio_enz = getattr(Restriction, name)
        expected_ovhg = bio_enz.overhang()
        expected_type = "5prime" if expected_ovhg.startswith("5'") else ("3prime" if expected_ovhg.startswith("3'") else "blunt")
        assert edef.overhang_type == expected_type, f"{name}: expected {expected_type}, got {edef.overhang_type}"

        out = run_digest(
            DigestInput(sequence=test_seq, topology="linear", enzymes=[name]),
            DigestSettings(
                methylation_state={"dam": False, "dcm": False, "cpg": False},
                sort_by="position",
            ),
            ctx,
        )
        bio_frags = _bio_restriction_top_strand_pieces(test_seq, name, linear=True)
        our_frags = [f.sequence for f in out.fragments]
        assert our_frags == bio_frags, f"{name} fragment mismatch vs Bio.Restriction"
        checked += 1

    assert checked >= 45

    # Explicit Dam / Dcm / CpG / DpnI gold checks
    dam_seq = "AAAAGATCGGATCGATTTTT"  # contains GATC and overlapping ClaI (GATCGAT)
    dpni_on = run_digest(
        DigestInput(sequence=dam_seq, topology="circular", enzymes=["DpnI", "ClaI"]),
        DigestSettings(methylation_state={"dam": True, "dcm": False, "cpg": False}),
        ctx,
    )
    assert all(c.enzyme == "DpnI" for c in dpni_on.cuts) and dpni_on.cut_count == 2
    assert any(b.enzyme == "ClaI" and "dam" in b.reason.lower() for b in dpni_on.blocked_sites)

    dpni_off = run_digest(
        DigestInput(sequence=dam_seq, topology="circular", enzymes=["DpnI", "ClaI"]),
        DigestSettings(methylation_state={"dam": False, "dcm": False, "cpg": False}),
        ctx,
    )
    assert all(c.enzyme == "ClaI" for c in dpni_off.cuts) and dpni_off.cut_count == 1
    assert any(b.enzyme == "DpnI" and "requires dam" in b.reason.lower() for b in dpni_off.blocked_sites)


def test_gate2_multi_enzyme_digest_ligation_round_trip(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path)
    # Construct containing EcoRI (5' AATT), BamHI (5' GATC), PstI (3' TGCA), and HindIII (5' AGCT)
    seq = (
        "ATGCTAGC"
        + "GAATTC" + _balanced_dna(11, 60)
        + "GGATCC" + _balanced_dna(22, 55)
        + "CTGCAG" + _balanced_dna(33, 65)
        + "AAGCTT" + _balanced_dna(44, 50)
    )
    parent = SequenceRecord.from_sequence(
        seq,
        id="nkl_syn_quad",
        topology="circular",
        features=[
            Feature(id="f_orf", start=4, end=len(seq) - 20, strand=1, type="CDS", label="syn_orf"),
            Feature(id="f_ori", start=len(seq) - 10, end=12, strand=1, type="rep_origin", label="syn_ori"),
        ],
    )
    dig = run_digest(
        DigestInput(record=parent, enzymes=["EcoRI", "BamHI", "PstI", "HindIII"]),
        DigestSettings(sort_by="size"),
        ctx,
    )
    assert dig.cut_count == 4
    assert len(dig.fragments) == 4

    # Pass all 4 digested records (sorted by size, i.e. scrambled vs original genomic order) to ligation
    lig = run_ligation(
        LigationInput(records=[f.record for f in dig.fragments], product_id="nkl_syn_quad_rebuilt"),
        LigationSettings(circular_only=True, allow_blunt=False, allow_flip=True, inherit_features=True),
        ctx,
    )
    assert lig.topology == "circular"
    assert lig.length == len(seq)
    assert _canonical_circle(lig.record.sequence_str()) == _canonical_circle(seq)
    assert len(lig.junctions) == 4
    # Every parental fragment should be recoverable from multi-parent DAG ancestors
    assert len(lig.record.history[-1].parents) == 4
    for p_id in lig.record.history[-1].parents:
        recovered = checkout_state(lig.record, p_id)
        assert recovered.current.length in {f.length for f in dig.fragments}


# ---------------------------------------------------------------------------
# Gate 3: 4-Path Determinism Parity & ExecutionRecorder Replay
# ---------------------------------------------------------------------------


async def test_gate3_digest_four_path_determinism_and_replay(tmp_path: Path) -> None:
    ws = tmp_path / "ws_digest"
    ws.mkdir()
    seq = "AAAA" + "GAATTC" + _balanced_dna(505, 180) + "GGATCC" + _balanced_dna(606, 220)
    rec = SequenceRecord.from_sequence(seq, id="nkl_syn_dig_gate3", topology="circular")
    in_path = save_sequence(rec, ws / "nkl_syn_dig_gate3.nkl")

    runner = CliRunner()
    app = create_app()

    # Path 1: Direct CLI flags
    r1 = runner.invoke(
        app,
        [
            "digest",
            "--input-path",
            str(in_path),
            "--enzymes",
            "EcoRI",
            "--enzymes",
            "BamHI",
            "--gel-percent",
            "1.2",
            "--ladder",
            "1kb_plus",
            "--sort-by",
            "position",
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r1.exit_code == 0, r1.output

    # Path 2: CLI --settings TOML
    s_toml = ws / "digest_settings.toml"
    s_toml.write_text('gel_percent = 1.2\nladder = "1kb_plus"\nsort_by = "position"\n', encoding="utf-8")
    r2 = runner.invoke(
        app,
        [
            "digest",
            "--input-path",
            str(in_path),
            "--enzymes",
            "EcoRI,BamHI",
            "--settings",
            str(s_toml),
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r2.exit_code == 0, r2.output

    # Path 3: --settings overridden by explicit flags
    base_toml = ws / "digest_base.toml"
    base_toml.write_text('gel_percent = 0.8\nladder = "100bp"\nsort_by = "size"\n', encoding="utf-8")
    r3 = runner.invoke(
        app,
        [
            "digest",
            "--input-path",
            str(in_path),
            "--enzymes",
            "EcoRI,BamHI",
            "--settings",
            str(base_toml),
            "--gel-percent",
            "1.2",
            "--ladder",
            "1kb_plus",
            "--sort-by",
            "position",
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r3.exit_code == 0, r3.output

    # Path 4: MCP server
    mcp = create_mcp_server()
    r4 = await mcp.call_tool(
        "digest",
        {
            "input": {"input_path": str(in_path), "enzymes": ["EcoRI", "BamHI"]},
            "settings": {"gel_percent": 1.2, "ladder": "1kb_plus", "sort_by": "position"},
            "workspace_root": str(ws),
        },
    )

    d1 = json.loads(r1.stdout)
    d2 = json.loads(r2.stdout)
    d3 = json.loads(r3.stdout)
    d4 = _extract_mcp_payload(r4)

    canon_out_1 = canonical_json_dumps(
        DigestOutput.model_validate(d1["output"]).model_dump(mode="json", by_alias=True)
    )
    for label, d in [("settings", d2), ("override", d3), ("mcp", d4)]:
        assert canonical_json_dumps(d["effective_settings"]) == canonical_json_dumps(d1["effective_settings"]), (
            f"Effective settings mismatch in {label}"
        )
        canon_out_d = canonical_json_dumps(
            DigestOutput.model_validate(d["output"]).model_dump(mode="json", by_alias=True)
        )
        assert canon_out_d == canon_out_1, f"Output mismatch in {label}"

    # ExecutionRecorder replay parity
    recorder = ExecutionRecorder(workspace_root=ws)
    rec_res = recorder.run_tool(
        "digest",
        {"input_path": str(in_path), "enzymes": ["EcoRI", "BamHI"]},
        settings_overrides={"gel_percent": 1.2, "ladder": "1kb_plus", "sort_by": "position"},
        ctx=ActionContext(workspace_root=ws),
    )
    assert recorder.last_run_id is not None
    replayed = recorder.replay(recorder.last_run_id, workspace_root=ws)
    assert replayed.settings_sha256 == rec_res.settings_sha256
    assert canonical_json_dumps(rec_res.output.model_dump(mode="json", by_alias=True)) == canon_out_1
    assert canonical_json_dumps(replayed.output.model_dump(mode="json", by_alias=True)) == canon_out_1


async def test_gate3_ligation_four_path_determinism_and_replay(tmp_path: Path) -> None:
    ws = tmp_path / "ws_ligate"
    ws.mkdir()
    seq = "TTTT" + "GAATTC" + _balanced_dna(707, 140) + "CTGCAG" + _balanced_dna(808, 160)
    plasmid = SequenceRecord.from_sequence(seq, id="nkl_syn_lig_gate3", topology="circular")
    frag_dir = ws / "digested"
    dig = run_digest(
        DigestInput(record=plasmid, enzymes=["EcoRI", "PstI"], output_dir=frag_dir),
        DigestSettings(sort_by="position"),
        ActionContext(workspace_root=ws),
    )
    assert len(dig.output_paths) == 2
    p0, p1 = dig.output_paths

    runner = CliRunner()
    app = create_app()

    # Path 1: Direct CLI flags
    r1 = runner.invoke(
        app,
        [
            "ligate",
            "--input-paths",
            str(p0),
            "--input-paths",
            str(p1),
            "--product-id",
            "nkl_syn_lig_out",
            "--circular-only",
            "--no-allow-blunt",
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r1.exit_code == 0, r1.output

    # Path 2: CLI --settings TOML
    s_toml = ws / "lig_settings.toml"
    s_toml.write_text("circular_only = true\nallow_blunt = false\n", encoding="utf-8")
    r2 = runner.invoke(
        app,
        [
            "ligate",
            "--input-paths",
            f"{p0},{p1}",
            "--product-id",
            "nkl_syn_lig_out",
            "--settings",
            str(s_toml),
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r2.exit_code == 0, r2.output

    # Path 3: --settings overridden by explicit CLI flags
    base_toml = ws / "lig_base.toml"
    base_toml.write_text("circular_only = false\nallow_blunt = true\n", encoding="utf-8")
    r3 = runner.invoke(
        app,
        [
            "ligate",
            "--input-paths",
            str(p0),
            "--input-paths",
            str(p1),
            "--product-id",
            "nkl_syn_lig_out",
            "--settings",
            str(base_toml),
            "--circular-only",
            "--no-allow-blunt",
            "--workspace",
            str(ws),
            "--json",
        ],
    )
    assert r3.exit_code == 0, r3.output

    # Path 4: MCP server
    mcp = create_mcp_server()
    r4 = await mcp.call_tool(
        "ligation",
        {
            "input": {"input_paths": [str(p0), str(p1)], "product_id": "nkl_syn_lig_out"},
            "settings": {"circular_only": True, "allow_blunt": False},
            "workspace_root": str(ws),
        },
    )

    d1 = json.loads(r1.stdout)
    d2 = json.loads(r2.stdout)
    d3 = json.loads(r3.stdout)
    d4 = _extract_mcp_payload(r4)

    canon_out_1 = canonical_json_dumps(
        LigationOutput.model_validate(d1["output"]).model_dump(mode="json", by_alias=True)
    )
    for label, d in [("settings", d2), ("override", d3), ("mcp", d4)]:
        assert canonical_json_dumps(d["effective_settings"]) == canonical_json_dumps(d1["effective_settings"]), (
            f"Effective settings mismatch in {label}"
        )
        canon_out_d = canonical_json_dumps(
            LigationOutput.model_validate(d["output"]).model_dump(mode="json", by_alias=True)
        )
        assert canon_out_d == canon_out_1, f"Output mismatch in {label}"

    # ExecutionRecorder replay parity
    recorder = ExecutionRecorder(workspace_root=ws)
    rec_res = recorder.run_tool(
        "ligation",
        {"input_paths": [str(p0), str(p1)], "product_id": "nkl_syn_lig_out"},
        settings_overrides={"circular_only": True, "allow_blunt": False},
        ctx=ActionContext(workspace_root=ws),
    )
    assert recorder.last_run_id is not None
    replayed = recorder.replay(recorder.last_run_id, workspace_root=ws)
    assert replayed.settings_sha256 == rec_res.settings_sha256
    assert canonical_json_dumps(rec_res.output.model_dump(mode="json", by_alias=True)) == canon_out_1
    assert canonical_json_dumps(replayed.output.model_dump(mode="json", by_alias=True)) == canon_out_1
