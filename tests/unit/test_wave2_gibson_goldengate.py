# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Wave 2 Gate 1, Gate 2, and Gate 3 verification tests for gibson and golden_gate."""

from __future__ import annotations

import ast
import asyncio
import json
import re
from pathlib import Path
from typing import Any

import pytest
from hypothesis import given
from hypothesis import settings as hyp_settings
from hypothesis import strategies as st
from mcp.types import CallToolResult, TextContent
from nuklain.cli.app import create_app
from nuklain.identity import ATTRIBUTION
from nuklain.io.dispatch import save_sequence
from nuklain.mcp.server import create_mcp_server
from nuklain.model import Feature, SequenceRecord
from nuklain.model.intervals import CircularInterval, reverse_complement
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import BiologicalFailureError, ExecutionRecorder
from nuklain.registry.spec import ActionContext
from nuklain.tools.gibson import InputModel as GibsonIn
from nuklain.tools.gibson import SettingsModel as GibsonSet
from nuklain.tools.gibson import execute as gibson_exec
from nuklain.tools.golden_gate import InputModel as GGIn
from nuklain.tools.golden_gate import SettingsModel as GGSet
from nuklain.tools.golden_gate import execute as gg_exec
from nuklain.tools.translate.codon_tables import get_genetic_code
from typer.testing import CliRunner

_REPO_ROOT = Path(__file__).resolve().parents[2]
_RUNNER = CliRunner()


def _syn_dna(seed: int, length: int) -> str:
    """Deterministic ATGC filler avoiding accidental Type IIS motifs."""
    triplets = ("ATG", "CGA", "TTC", "GCA", "TAC", "GTA", "CTA", "AGC")
    out: list[str] = []
    state = (seed * 2654435761 + 17) & 0xFFFFFFFF
    while sum(len(x) for x in out) < length:
        state = (state * 1664525 + 1013904223) & 0xFFFFFFFF
        out.append(triplets[(state >> 16) % len(triplets)])
    return "".join(out)[:length]


def _rotate_circular_record(rec: SequenceRecord, offset: int) -> SequenceRecord:
    """Rotate a circular SequenceRecord's origin cleanly for Hypothesis invariance testing."""
    seq = rec.sequence_str()
    n = len(seq)
    rot = offset % n
    if rot == 0:
        return rec.model_copy(deep=True)
    rotated_seq = seq[rot:] + seq[:rot]
    rotated_feats: list[Feature] = []
    for feat in rec.current.features:
        iv = CircularInterval(start=feat.start, end=feat.end, strand=feat.strand).rotate(rot, n)
        rotated_feats.append(feat.model_copy(update={"start": iv.start, "end": iv.end, "strand": iv.strand}))
    return SequenceRecord.from_sequence(
        rotated_seq,
        id=rec.id,
        name=rec.name,
        molecule=rec.molecule,
        topology="circular",
        features=rotated_feats,
    )


def _flip_linear_record(rec: SequenceRecord) -> SequenceRecord:
    """Reverse-complement a linear SequenceRecord and flip its feature intervals."""
    seq = rec.sequence_str()
    n = len(seq)
    flipped_feats: list[Feature] = []
    for feat in rec.current.features:
        iv = CircularInterval(start=feat.start, end=feat.end, strand=feat.strand).flip(n, "linear")
        flipped_feats.append(feat.model_copy(update={"start": iv.start, "end": iv.end, "strand": iv.strand}))
    return SequenceRecord.from_sequence(
        reverse_complement(seq),
        id=rec.id,
        name=rec.name,
        molecule=rec.molecule,
        topology="linear",
        features=flipped_feats,
    )


def _canon_circular_variants(seq: str) -> str:
    """Doubled sequence covering all circular origin rotations on the forward strand."""
    return seq * 2


def _extract_mcp_json(res: Any) -> dict[str, Any]:
    """Decode JSON payload from an MCP CallToolResult cleanly."""
    assert isinstance(res, CallToolResult)
    block = res.content[0]
    assert isinstance(block, TextContent)
    data = json.loads(block.text)
    assert isinstance(data, dict)
    return data


def test_wave2_contracts_attribution_and_offline_isolation() -> None:
    # Pitfall A & B contract verification.
    assert set(GibsonIn.model_fields).isdisjoint(set(GibsonSet.model_fields))
    assert set(GGIn.model_fields).isdisjoint(set(GGSet.model_fields))
    GibsonIn.model_rebuild(force=True)
    GibsonSet.model_rebuild(force=True)
    GGIn.model_rebuild(force=True)
    GGSet.model_rebuild(force=True)

    # ToolRegistry discovery contract.
    reg = ToolRegistry.discover()
    assert reg.get("gibson").manifest.cli_name == "gibson"
    assert reg.get("golden_gate").manifest.cli_name == "golden-gate"

    # Zero runtime tatapov or pandas imports in golden_gate / gibson.
    for tool_dir in (
        _REPO_ROOT / "packages/core/src/nuklain/tools/gibson",
        _REPO_ROOT / "packages/core/src/nuklain/tools/golden_gate",
    ):
        for py_path in tool_dir.rglob("*.py"):
            content = py_path.read_text(encoding="utf-8")
            assert ATTRIBUTION in content, f"Missing ATTRIBUTION in {py_path}"
            tree = ast.parse(content, filename=str(py_path))
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    for alias in node.names:
                        assert alias.name.split(".")[0] not in {"tatapov", "pandas"}
                elif isinstance(node, ast.ImportFrom) and node.module:
                    assert node.module.split(".")[0] not in {"tatapov", "pandas"}

    for doc_path in (
        _REPO_ROOT / "configs/cloning_standards/moclo_ytk.toml",
        _REPO_ROOT / "packages/core/src/nuklain/tools/gibson/README.md",
        _REPO_ROOT / "packages/core/src/nuklain/tools/gibson/README.html",
        _REPO_ROOT / "packages/core/src/nuklain/tools/golden_gate/README.md",
        _REPO_ROOT / "packages/core/src/nuklain/tools/golden_gate/README.html",
    ):
        raw_text = doc_path.read_text(encoding="utf-8")
        plain = re.sub(r"<[^>]+>", "", raw_text) if doc_path.suffix == ".html" else raw_text
        assert ATTRIBUTION in plain, f"Missing ATTRIBUTION in {doc_path}"


def test_workspace_moclo_ytk_config_overrides_repo_fallback(tmp_path: Path) -> None:
    custom_dir = tmp_path / "configs" / "cloning_standards"
    custom_dir.mkdir(parents=True)
    repo_toml = (_REPO_ROOT / "configs" / "cloning_standards" / "moclo_ytk.toml").read_text(encoding="utf-8")
    patched = repo_toml.replace(
        "[fidelity_datasets.pryor_2020_bsai.pair_overrides]\n",
        '[fidelity_datasets.pryor_2020_bsai.pair_overrides]\n"GGAG:AATG" = 5000.0\n',
    )
    (custom_dir / "moclo_ytk.toml").write_text(patched, encoding="utf-8")

    donor = SequenceRecord.from_sequence(
        "AAAAAGGTCTCAGGAG" + _syn_dna(5, 24) + "AATGAGAGACCCCTTTT",
        id="nkl_syn_ws_donor",
        topology="circular",
    )
    dest = SequenceRecord.from_sequence(
        _syn_dna(6, 36) + "GGAGTGAGACCTGGGGGTCTCAAATG",
        id="nkl_syn_ws_dest",
        topology="circular",
    )
    repo_res = gg_exec(GGIn(records=[donor, dest]), GGSet(enzyme="BsaI", min_fidelity=0.85), ActionContext())
    assert repo_res.fidelity_score >= 0.85

    with pytest.raises(BiologicalFailureError, match="below min_fidelity"):
        gg_exec(GGIn(records=[donor, dest]), GGSet(enzyme="BsaI", min_fidelity=0.85), ActionContext(workspace_root=tmp_path))


@hyp_settings(max_examples=20, deadline=None)
@given(
    rot_start=st.integers(min_value=0, max_value=2),
    flip_frag1=st.booleans(),
    flip_frag2=st.booleans(),
)
def test_gate1_gibson_hypothesis_circular_rotation_invariance(
    rot_start: int,
    flip_frag1: bool,
    flip_frag2: bool,
) -> None:
    """Gate 1: Gibson circular assembly is invariant modulo circular rotation across rotated fragment order and strand flips."""
    ov01 = "ACGTCTGAACCGGTTAGGCTAACG"
    ov12 = "TGCATGCAATCCGGAACCTTGGAA"
    ov20 = "GGCCAATTACGTACGTTTAAACCC"
    cds_seq = "ATG" + "GCTGAACAG" * 4 + "TAA"

    f0 = SequenceRecord.from_sequence(ov20 + _syn_dna(101, 45) + ov01, id="nkl_syn_g0", topology="linear")
    f1 = SequenceRecord.from_sequence(
        ov01 + cds_seq + ov12,
        id="nkl_syn_g1",
        topology="linear",
        features=[
            Feature(id="nkl_syn_g1_cds", start=len(ov01), end=len(ov01) + len(cds_seq), strand=1, type="CDS", label="syn_g1_cds")
        ],
    )
    f2 = SequenceRecord.from_sequence(ov12 + _syn_dna(103, 40) + ov20, id="nkl_syn_g2", topology="linear")

    ref_out = gibson_exec(
        GibsonIn(records=[f0, f1, f2]),
        GibsonSet(min_overlap_bp=20, circular_output=True, check_frame=True, require_frame_ok=True),
        ActionContext(),
    )
    ref_seq = ref_out.record.sequence_str()

    # Rotate circular input order and optionally invert fragment 1/2 orientations (keep fragment at slot 0 forward or check strand).
    mod_frags = [
        f0,
        _flip_linear_record(f1) if flip_frag1 else f1,
        _flip_linear_record(f2) if flip_frag2 else f2,
    ]
    rotated_list = mod_frags[rot_start:] + mod_frags[:rot_start]

    rot_out = gibson_exec(
        GibsonIn(records=rotated_list),
        GibsonSet(min_overlap_bp=20, circular_output=True, allow_flip=True, check_frame=True, require_frame_ok=True),
        ActionContext(),
    )
    rot_seq = rot_out.record.sequence_str()
    assert rot_out.length_bp == ref_out.length_bp
    assert rot_out.frame_check_passed is True
    assert (rot_seq in _canon_circular_variants(ref_seq)) or (reverse_complement(rot_seq) in _canon_circular_variants(ref_seq))
    assert rot_out.frame_checks[0].protein_preview == ref_out.frame_checks[0].protein_preview


@hyp_settings(max_examples=20, deadline=None)
@given(
    rot_donor=st.integers(min_value=0, max_value=140),
    rot_dest=st.integers(min_value=0, max_value=140),
)
def test_gate1_golden_gate_hypothesis_circular_rotation_invariance(
    rot_donor: int,
    rot_dest: int,
) -> None:
    """Gate 1: Golden Gate circular assembly is invariant across arbitrary plasmid origin rotations (including site/overhang bisections)."""
    cds_seq = "ATG" + "GCTTTCGAACAG" * 3 + "TAA"
    donor_core = "GGAG" + cds_seq + "AATG"
    donor_full = "AAAAGGTCTCA" + donor_core + "TGAGACCCCCC"
    donor = SequenceRecord.from_sequence(
        donor_full,
        id="nkl_syn_gg_donor",
        topology="circular",
        features=[
            Feature(id="nkl_syn_gg_cds", start=11 + 4, end=11 + 4 + len(cds_seq), strand=1, type="CDS", label="gg_cds"),
        ],
    )
    dest_full = _syn_dna(201, 52) + "GGAGTGAGACCGGTTCCGGTCTCAAATG"
    dest = SequenceRecord.from_sequence(dest_full, id="nkl_syn_gg_dest", topology="circular")

    ref_out = gg_exec(GGIn(records=[donor, dest]), GGSet(enzyme="BsaI", min_fidelity=0.85), ActionContext())
    rot_out = gg_exec(
        GGIn(records=[_rotate_circular_record(donor, rot_donor), _rotate_circular_record(dest, rot_dest)]),
        GGSet(enzyme="BsaI", min_fidelity=0.85),
        ActionContext(),
    )

    assert rot_out.length_bp == ref_out.length_bp
    assert rot_out.fidelity_score == pytest.approx(ref_out.fidelity_score)
    assert rot_out.record.sequence_str() in _canon_circular_variants(ref_out.record.sequence_str())

    table = get_genetic_code(1)
    ref_cds_feat = [f for f in ref_out.record.current.features if f.type == "CDS"][0]
    rot_cds_feat = [f for f in rot_out.record.current.features if f.type == "CDS"][0]
    ref_dna = CircularInterval(start=ref_cds_feat.start, end=ref_cds_feat.end, strand=ref_cds_feat.strand).extract(
        ref_out.record.sequence_str(), "circular", orient_by_strand=True
    )
    rot_dna = CircularInterval(start=rot_cds_feat.start, end=rot_cds_feat.end, strand=rot_cds_feat.strand).extract(
        rot_out.record.sequence_str(), "circular", orient_by_strand=True
    )
    ref_prot = "".join(table.translate_codon(ref_dna[i : i + 3]) for i in range(0, len(ref_dna) - 2, 3))
    rot_prot = "".join(table.translate_codon(rot_dna[i : i + 3]) for i in range(0, len(rot_dna) - 2, 3))
    assert rot_prot == ref_prot


@pytest.mark.parametrize(
    ("enzyme_name", "site", "spacer", "internal_codon_site"),
    [
        ("BsaI", "GGTCTC", 1, "ATGGGTCTCGCTTAA"),
        ("BsmBI", "CGTCTC", 1, "ATGCGTCTCGCTTAA"),
        ("BbsI", "GAAGAC", 2, "ATGGAAGACGCTTAA"),
    ],
)
def test_gate2_fidelity_and_synonymous_domestication_roundtrip(
    enzyme_name: str,
    site: str,
    spacer: int,
    internal_codon_site: str,
) -> None:
    """Gate 2: Potapov/Pryor fidelity rejection & synonymous domestication restores assembly with identical translation."""
    # High-fidelity MoClo L0 overhangs pass cleanly.
    donor_seq = "TTTT" + site + ("A" * spacer) + "GGAG" + internal_codon_site + "AATG" + ("T" * spacer) + reverse_complement(site) + "CCCC"
    cds_start = 4 + len(site) + spacer + 4
    donor = SequenceRecord.from_sequence(
        donor_seq,
        id=f"nkl_syn_dom_{enzyme_name}",
        topology="circular",
        features=[Feature(id="nkl_syn_dom_cds", start=cds_start, end=cds_start + len(internal_codon_site), strand=1, type="CDS", label="dom_cds")],
    )
    dest = SequenceRecord.from_sequence(
        _syn_dna(301, 40) + "GGAG" + ("T" * spacer) + reverse_complement(site) + "AATTCCGG" + site + ("A" * spacer) + "AATG",
        id=f"nkl_syn_dest_{enzyme_name}",
        topology="circular",
    )

    out = gg_exec(
        GGIn(records=[donor, dest]),
        GGSet(enzyme=enzyme_name, suggest_domestication=True, require_domesticated=False, min_fidelity=0.85),
        ActionContext(),
    )
    assert out.fidelity_score >= 0.85
    assert len(out.internal_sites) == 1
    assert len(out.domestication_suggestions) == 1
    sug = out.domestication_suggestions[0]
    assert sug.in_cds and sug.silent

    # Apply the single silent mutation onto the donor CDS and re-run with require_domesticated=True.
    # Map suggestion genomic position inside donor_seq around the excised insert.
    mutated_assembled = list(out.record.sequence_str())
    mutated_assembled[sug.genomic_position] = sug.mutated_base
    mutated_str = "".join(mutated_assembled)

    table = get_genetic_code(1)
    orig_prot = "".join(table.translate_codon(internal_codon_site[i : i + 3]) for i in range(0, len(internal_codon_site) - 2, 3))

    cds_feat = [f for f in out.record.current.features if f.type == "CDS"][0]
    dom_cds_dna = CircularInterval(start=cds_feat.start, end=cds_feat.end, strand=cds_feat.strand).extract(
        mutated_str, "circular", orient_by_strand=True
    )
    dom_prot = "".join(table.translate_codon(dom_cds_dna[i : i + 3]) for i in range(0, len(dom_cds_dna) - 2, 3))
    assert dom_prot == orig_prot

    dom_donor_seq = "TTTT" + site + ("A" * spacer) + "GGAG" + dom_cds_dna + "AATG" + ("T" * spacer) + reverse_complement(site) + "CCCC"
    dom_donor = SequenceRecord.from_sequence(
        dom_donor_seq,
        id=f"nkl_syn_dom_fixed_{enzyme_name}",
        topology="circular",
        features=[Feature(id="nkl_syn_dom_cds", start=cds_start, end=cds_start + len(dom_cds_dna), strand=1, type="CDS", label="dom_cds")],
    )
    clean_out = gg_exec(
        GGIn(records=[dom_donor, dest]),
        GGSet(enzyme=enzyme_name, require_domesticated=True, min_fidelity=0.85),
        ActionContext(),
    )
    assert clean_out.internal_sites == []


def test_gate3_gibson_four_path_parity_and_replay(tmp_path: Path) -> None:
    """Gate 3: 4-path determinism parity (CLI, --settings TOML, TOML+override, MCP) and ExecutionRecorder replay for gibson."""
    ov1 = _syn_chunk(401, 22)
    ov2 = _syn_chunk(402, 22)
    f1 = SequenceRecord.from_sequence(ov2 + _syn_dna(403, 50) + ov1, id="nkl_syn_g3_v", topology="linear")
    f2 = SequenceRecord.from_sequence(ov1 + _syn_dna(404, 42) + ov2, id="nkl_syn_g3_i", topology="linear")
    p1 = save_sequence(f1, tmp_path / "g1.nkl")
    p2 = save_sequence(f2, tmp_path / "g2.nkl")

    app = create_app()

    # Path 1: pure CLI flags
    r1 = _RUNNER.invoke(
        app,
        [
            "gibson",
            "--input-paths",
            str(p1),
            "--input-paths",
            str(p2),
            "--min-overlap-bp",
            "20",
            "--max-overlap-bp",
            "60",
            "--circular-output",
            "--product-id",
            "nkl_syn_g3_prod",
            "--workspace",
            str(tmp_path),
            "--json",
        ],
    )
    assert r1.exit_code == 0, r1.stdout
    j1: dict[str, Any] = json.loads(r1.stdout)

    # Path 2: --settings TOML
    toml_exact = tmp_path / "gibson_exact.toml"
    toml_exact.write_text("min_overlap_bp = 20\nmax_overlap_bp = 60\ncircular_output = true\n", encoding="utf-8")
    r2 = _RUNNER.invoke(
        app,
        [
            "gibson",
            "--input-paths",
            f"{p1},{p2}",
            "--product-id",
            "nkl_syn_g3_prod",
            "--settings",
            str(toml_exact),
            "--workspace",
            str(tmp_path),
            "--json",
        ],
    )
    assert r2.exit_code == 0, r2.stdout
    j2: dict[str, Any] = json.loads(r2.stdout)

    # Path 3: --settings TOML + CLI override
    toml_diff = tmp_path / "gibson_diff.toml"
    toml_diff.write_text("min_overlap_bp = 40\nmax_overlap_bp = 60\ncircular_output = false\n", encoding="utf-8")
    r3 = _RUNNER.invoke(
        app,
        [
            "gibson",
            "--input-paths",
            str(p1),
            "--input-paths",
            str(p2),
            "--settings",
            str(toml_diff),
            "--min-overlap-bp",
            "20",
            "--circular-output",
            "--product-id",
            "nkl_syn_g3_prod",
            "--workspace",
            str(tmp_path),
            "--json",
        ],
    )
    assert r3.exit_code == 0, r3.stdout
    j3: dict[str, Any] = json.loads(r3.stdout)

    # Path 4: live MCPServer
    srv = create_mcp_server()
    mcp_res = asyncio.run(
        srv.call_tool(
            "gibson",
            {
                "input": {"input_paths": [str(p1), str(p2)], "product_id": "nkl_syn_g3_prod"},
                "settings": {"min_overlap_bp": 20, "max_overlap_bp": 60, "circular_output": True},
            },
        )
    )
    j4 = _extract_mcp_json(mcp_res)

    recs_g = [SequenceRecord.model_validate(item["output"]["record"]) for item in (j1, j2, j3, j4)]
    assert recs_g[0] == recs_g[1] == recs_g[2] == recs_g[3]
    assert j1["settings_sha256"] == j2["settings_sha256"] == j3["settings_sha256"] == j4["settings_sha256"]
    assert recs_g[0].history[-1].timestamp_utc is None

    # ExecutionRecorder replay verification.
    recorder = ExecutionRecorder(workspace_root=tmp_path)
    rec_res = recorder.run_tool(
        "gibson",
        GibsonIn(input_paths=[p1, p2], product_id="nkl_syn_g3_prod"),
        settings_overrides={"min_overlap_bp": 20, "max_overlap_bp": 60, "circular_output": True},
        ctx=ActionContext(workspace_root=tmp_path),
    )
    log_entry = json.loads((tmp_path / ".nuklain" / "execution.jsonl").read_text(encoding="utf-8").splitlines()[-1])
    replay_res = recorder.replay(log_entry["run_id"], workspace_root=tmp_path)
    assert rec_res.settings_sha256 == replay_res.settings_sha256 == j1["settings_sha256"]
    assert rec_res.output is not None and replay_res.output is not None
    assert rec_res.output.record == replay_res.output.record == recs_g[0]


def _syn_chunk(seed: int, length: int) -> str:
    """Helper producing distinct 22-bp overlap chunks."""
    return _syn_dna(seed, length)


def test_gate3_golden_gate_four_path_parity_and_replay(tmp_path: Path) -> None:
    """Gate 3: 4-path determinism parity (CLI, --settings TOML, TOML+override, MCP) and ExecutionRecorder replay for golden_gate."""
    donor = SequenceRecord.from_sequence(
        "AAAAAGGTCTCAGGAG" + _syn_dna(501, 24) + "AATGAGAGACCCCTTTT",
        id="nkl_syn_gg3_donor",
        topology="circular",
    )
    dest = SequenceRecord.from_sequence(
        _syn_dna(502, 36) + "GGAGTGAGACCGGTTCCGGTCTCAAATG",
        id="nkl_syn_gg3_dest",
        topology="circular",
    )
    p1 = save_sequence(donor, tmp_path / "gg1.nkl")
    p2 = save_sequence(dest, tmp_path / "gg2.nkl")

    app = create_app()

    # Path 1: CLI flags
    r1 = _RUNNER.invoke(
        app,
        [
            "golden-gate",
            "--input-paths",
            str(p1),
            "--input-paths",
            str(p2),
            "--enzyme",
            "BsaI",
            "--min-fidelity",
            "0.85",
            "--standard",
            "moclo_l0",
            "--product-id",
            "nkl_syn_gg3_prod",
            "--workspace",
            str(tmp_path),
            "--json",
        ],
    )
    assert r1.exit_code == 0, r1.stdout
    j1: dict[str, Any] = json.loads(r1.stdout)

    # Path 2: --settings TOML
    toml_exact = tmp_path / "gg_exact.toml"
    toml_exact.write_text('enzyme = "BsaI"\nmin_fidelity = 0.85\nstandard = "moclo_l0"\n', encoding="utf-8")
    r2 = _RUNNER.invoke(
        app,
        [
            "golden-gate",
            "--input-paths",
            f"{p1},{p2}",
            "--settings",
            str(toml_exact),
            "--product-id",
            "nkl_syn_gg3_prod",
            "--workspace",
            str(tmp_path),
            "--json",
        ],
    )
    assert r2.exit_code == 0, r2.stdout
    j2: dict[str, Any] = json.loads(r2.stdout)

    # Path 3: --settings TOML + CLI override
    toml_diff = tmp_path / "gg_diff.toml"
    toml_diff.write_text('enzyme = "BsmBI"\nmin_fidelity = 0.99\nstandard = "ytk_l1"\n', encoding="utf-8")
    r3 = _RUNNER.invoke(
        app,
        [
            "golden-gate",
            "--input-paths",
            str(p1),
            "--input-paths",
            str(p2),
            "--settings",
            str(toml_diff),
            "--enzyme",
            "BsaI",
            "--min-fidelity",
            "0.85",
            "--standard",
            "moclo_l0",
            "--product-id",
            "nkl_syn_gg3_prod",
            "--workspace",
            str(tmp_path),
            "--json",
        ],
    )
    assert r3.exit_code == 0, r3.stdout
    j3: dict[str, Any] = json.loads(r3.stdout)

    # Path 4: live MCPServer
    srv = create_mcp_server()
    mcp_res = asyncio.run(
        srv.call_tool(
            "golden_gate",
            {
                "input": {"input_paths": [str(p1), str(p2)], "product_id": "nkl_syn_gg3_prod"},
                "settings": {"enzyme": "BsaI", "min_fidelity": 0.85, "standard": "moclo_l0"},
            },
        )
    )
    j4 = _extract_mcp_json(mcp_res)

    recs_gg = [SequenceRecord.model_validate(item["output"]["record"]) for item in (j1, j2, j3, j4)]
    assert recs_gg[0] == recs_gg[1] == recs_gg[2] == recs_gg[3]
    assert j1["settings_sha256"] == j2["settings_sha256"] == j3["settings_sha256"] == j4["settings_sha256"]
    assert j1["output"]["fidelity_score"] == j4["output"]["fidelity_score"]
    assert recs_gg[0].history[-1].timestamp_utc is None

    # ExecutionRecorder replay verification.
    recorder = ExecutionRecorder(workspace_root=tmp_path)
    rec_res = recorder.run_tool(
        "golden_gate",
        GGIn(input_paths=[p1, p2], product_id="nkl_syn_gg3_prod"),
        settings_overrides={"enzyme": "BsaI", "min_fidelity": 0.85, "standard": "moclo_l0"},
        ctx=ActionContext(workspace_root=tmp_path),
    )
    log_entry = json.loads((tmp_path / ".nuklain" / "execution.jsonl").read_text(encoding="utf-8").splitlines()[-1])
    replay_res = recorder.replay(log_entry["run_id"], workspace_root=tmp_path)
    assert rec_res.settings_sha256 == replay_res.settings_sha256 == j1["settings_sha256"]
    assert rec_res.output is not None and replay_res.output is not None
    assert rec_res.output.record == replay_res.output.record == recs_gg[0]
