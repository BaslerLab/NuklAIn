"""Unit, CLI, and MCP parity tests for the ``codon_optimize`` tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest
from Bio.Data import CodonTable
from typer.testing import CliRunner

from nuklain.cli.app import create_app
from nuklain.daemon.construct_resolver import resolve_construct_inputs
from nuklain.history.dag import checkout_state
from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.mcp.server import create_mcp_server
from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.registry.loader import ToolRegistry, validate_tool_dir
from nuklain.registry.spec import ActionContext
from nuklain.tools.codon_optimize.schema import InputModel, SettingsModel
from nuklain.tools.codon_optimize.tool import SPEC, execute, load_host_codon_table


def _ctx(tmp_path: Path) -> ActionContext:
    return ActionContext(workspace_root=tmp_path, surface="python")


def _strict_translate(dna: str, code: int = 11) -> str:
    tbl = CodonTable.unambiguous_dna_by_id[code]
    out: list[str] = []
    for i in range(0, len(dna), 3):
        codon = dna[i : i + 3]
        if i == 0 and codon in tbl.start_codons:
            out.append("M")
        elif codon in tbl.stop_codons:
            out.append("*")
        else:
            out.append(tbl.forward_table[codon])
    return "".join(out)


def test_registry_discovers_codon_optimize_and_contract_valid() -> None:
    reg = ToolRegistry.discover(strict=True)
    spec = reg.get("codon_optimize")
    assert spec.manifest.id == "codon_optimize"
    assert spec.manifest.cli_name == "codon-optimize"
    assert spec.manifest.ui_view == "sequence_edit"
    assert SPEC.manifest.id == "codon_optimize"
    tool_dir = reg.tool_dir("codon_optimize")
    assert tool_dir is not None
    assert validate_tool_dir(tool_dir) == []


@pytest.mark.parametrize(
    ("host_key", "expected_id", "expected_code"),
    [
        ("ecoli_k12", "ecoli_k12", 11),
        ("human", "human", 1),
        ("s_cerevisiae", "s_cerevisiae", 1),
        ("yeast_sc", "s_cerevisiae", 1),
        ("cho", "cho", 1),
        ("insect_sf9", "insect_sf9", 1),
    ],
)
def test_load_all_five_host_tables_and_yeast_alias(
    host_key: str,
    expected_id: str,
    expected_code: int,
) -> None:
    tbl = load_host_codon_table(host_key)
    assert tbl.host_id == expected_id
    assert tbl.default_genetic_code == expected_code
    assert len(tbl.weights) == 64
    assert all(0.0 < w <= 1.0 for w in tbl.weights.values())


def test_dna_optimization_removes_sites_motifs_homopolymers_and_records_history(
    tmp_path: Path,
) -> None:
    bad_cds = (
        "ATG"
        + "ATAGGAAGGCTA" * 6
        + "GGTCTC"   # BsaI
        + "CGTCTC"   # BsmBI
        + "GAATTC"   # EcoRI
        + "GGATCC"   # BamHI
        + "ACGTAC"   # explicit avoid_motif
        + "AAAAAA"   # poly-A
        + "TTTTTT"   # poly-T
        + "GGGGGG"   # poly-G
        + "CCCCCC"   # poly-C
        + "ATAGGAAGGCTA" * 8
        + "TAA"
    )
    orig_aa = _strict_translate(bad_cds, code=11)
    rec = SequenceRecord.from_sequence(
        bad_cds,
        id="bad_gene",
        name="bad_gene",
        topology="linear",
        features=[
            Feature(
                id="cds_bad",
                label="bad_gene_cds",
                type="CDS",
                start=0,
                end=len(bad_cds),
                strand=1,
            )
        ],
    )

    out = execute(
        InputModel(
            record=rec,
            host_organism="ecoli_k12",
            avoid_enzymes=["BsaI", "BsmBI", "EcoRI", "BamHI"],
            avoid_motifs=["ACGTAC"],
            max_homopolymer_bp=5,
            gc_window_bp=30,
            gc_min_pct=25.0,
            gc_max_pct=75.0,
            actor="agent",
        ),
        SettingsModel(),
        _ctx(tmp_path),
    )

    assert out.host_organism == "ecoli_k12"
    assert out.genetic_code == 11
    assert out.cai_before is not None
    assert out.cai_after > out.cai_before
    assert out.gc_percent_before is not None
    assert out.amino_acid_sequence == orig_aa
    assert _strict_translate(out.optimized_sequence, code=11) == orig_aa
    assert out.synonymous_codons_changed > 0
    assert out.forbidden_sites_removed >= 8
    assert not any(
        sp.kind in {"restriction_site", "avoid_motif", "homopolymer"}
        for sp in out.remaining_liabilities
    )
    for forbidden in (
        "GGTCTC",
        "GAGACC",
        "CGTCTC",
        "GAGACG",
        "GAATTC",
        "GGATCC",
        "ACGTAC",
        "AAAAAA",
        "TTTTTT",
        "GGGGGG",
        "CCCCCC",
    ):
        assert forbidden not in out.optimized_sequence

    # Immutable HistoryNode provenance & reversibility check
    assert out.output_record is not None
    assert len(out.output_record.history) == 1
    assert out.output_record.history[0].tool == "codon_optimize"
    assert out.output_record.history[0].actor == "agent"
    assert out.output_record.sequence_str() == out.optimized_sequence
    restored = checkout_state(out.output_record, None)
    assert restored.sequence_str() == bad_cds


def test_protein_back_translation_and_yeast_alias(tmp_path: Path) -> None:
    protein = "MKVLPAGDTYFQWRHCSNGGGGGGKKKKKK*"
    out = execute(
        InputModel(
            protein_sequence=protein,
            host_organism="yeast_sc",
            avoid_enzymes=["BsaI", "EcoRI"],
            max_homopolymer_bp=5,
            gc_window_bp=30,
            gc_min_pct=20.0,
            gc_max_pct=80.0,
            preserve_terminal_stop=True,
        ),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert out.host_organism == "s_cerevisiae"
    assert out.genetic_code == 1
    assert out.cai_before is None
    assert out.gc_percent_before is None
    assert out.cai_after > 0.7
    assert out.amino_acid_sequence == protein
    assert _strict_translate(out.optimized_sequence, code=1) == protein
    assert "AAAAAA" not in out.optimized_sequence
    assert "GGGGGG" not in out.optimized_sequence
    assert "GGTCTC" not in out.optimized_sequence
    assert "GAATTC" not in out.optimized_sequence

    # Without terminal stop (for C-terminal fusion cloning)
    out_nostop = execute(
        InputModel(
            sequence="MKVLPAGDTYFQWRHCSN*",
            host_organism="cho",
            preserve_terminal_stop=False,
        ),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert out_nostop.host_organism == "cho"
    assert out_nostop.amino_acid_sequence == "MKVLPAGDTYFQWRHCSN"
    assert _strict_translate(out_nostop.optimized_sequence, code=1) == "MKVLPAGDTYFQWRHCSN"


def test_gc_window_smoothing_balances_extreme_gc_regions(tmp_path: Path) -> None:
    # Construct protein rich in amino acids with both GC-rich and AT-rich codons (Leu, Val, Ser, Ala, Thr, Arg)
    protein = "M" + ("LVSATR" * 15) + "*"
    # First get unconstrained highest-CAI human DNA (CTG/GTG/AGC/GCC/ACC/CGC -> very high GC > 70%)
    unconstrained = execute(
        InputModel(
            protein_sequence=protein,
            host_organism="human",
            gc_min_pct=0.0,
            gc_max_pct=100.0,
        ),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert unconstrained.gc_window_max_pct > 65.0

    # Now enforce sliding 30-bp GC window within [35%, 65%]
    smoothed = execute(
        InputModel(
            sequence=unconstrained.optimized_sequence,
            host_organism="human",
            gc_window_bp=30,
            gc_min_pct=35.0,
            gc_max_pct=65.0,
        ),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert _strict_translate(smoothed.optimized_sequence, code=1) == protein
    assert smoothed.gc_window_min_pct >= 35.0
    assert smoothed.gc_window_max_pct <= 65.0
    assert not any(sp.kind == "gc_window" for sp in smoothed.remaining_liabilities)


def test_cds_feature_extraction_reverse_strand_and_circular_wrapping(tmp_path: Path) -> None:
    # Circular plasmid with reverse-strand CDS inside [10, 46)
    flank_left = "CCCCCCCCCC"
    cds_sense = "ATGGCTACCAAAGGTCTGGAACTGTTCACTGGTTAA"  # 36 bp (11 aa + *)
    flank_right = "TTTTTTTTTT"
    from nuklain.model.intervals import reverse_complement

    plasmid_seq = flank_left + reverse_complement(cds_sense) + flank_right
    rec = SequenceRecord.from_sequence(
        plasmid_seq,
        id="pRevCds",
        topology="circular",
        features=[
            Feature(
                id="cds_rev",
                label="target_rev",
                type="CDS",
                start=10,
                end=10 + len(cds_sense),
                strand=-1,
            )
        ],
    )
    out = execute(
        InputModel(
            record=rec,
            cds_feature="target_rev",
            host_organism="insect_sf9",
            avoid_enzymes=["BsaI"],
        ),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert out.host_organism == "insect_sf9"
    assert _strict_translate(out.optimized_sequence, code=1) == _strict_translate(cds_sense, code=1)
    assert out.output_record is not None
    assert len(out.output_record.history) == 1
    assert out.output_record.sequence_str()[:10] == flank_left
    assert out.output_record.sequence_str()[-10:] == flank_right
    extracted_rev = out.output_record.current.features[0].to_interval().extract(
        out.output_record.sequence_str(),
        topology="circular",
        orient_by_strand=True,
    )
    assert extracted_rev == out.optimized_sequence


def test_determinism_cli_and_mcp_parity(tmp_path: Path) -> None:
    cds_seq = "ATGATAGGAAGGCTAGGTCTCGAATTCAAAAAATTTTAA"
    in_nkl = tmp_path / "gene_in.nkl"
    out_nkl = tmp_path / "gene_opt.nkl"
    rec = SequenceRecord.from_sequence(
        cds_seq,
        id="gene_in",
        topology="linear",
        features=[Feature(id="cds_1", type="CDS", start=0, end=len(cds_seq), strand=1)],
    )
    save_sequence(rec, in_nkl)

    # Python direct runs (determinism)
    res1 = execute(
        InputModel(input_path=in_nkl, host_organism="ecoli_k12", avoid_enzymes=["BsaI", "EcoRI"]),
        SettingsModel(),
        _ctx(tmp_path),
    )
    res2 = execute(
        InputModel(input_path=in_nkl, host_organism="ecoli_k12", avoid_enzymes=["BsaI", "EcoRI"]),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert res1.optimized_sequence == res2.optimized_sequence
    assert res1.cai_after == res2.cai_after

    # CLI parity via Typer CliRunner
    app = create_app()
    runner = CliRunner()
    cli_res = runner.invoke(
        app,
        [
            "codon-optimize",
            "--input-path",
            str(in_nkl),
            "--output-path",
            str(out_nkl),
            "--host-organism",
            "ecoli_k12",
            "--avoid-enzymes",
            "BsaI",
            "--avoid-enzymes",
            "EcoRI",
            "--workspace",
            str(tmp_path),
            "--json",
        ],
    )
    assert cli_res.exit_code == 0, cli_res.output
    cli_payload = json.loads(cli_res.stdout)
    assert cli_payload["status"] == "ok"
    assert cli_payload["output"]["optimized_sequence"] == res1.optimized_sequence
    assert out_nkl.is_file()
    reloaded = load_sequence(out_nkl)
    assert reloaded.sequence_str() == res1.optimized_sequence
    assert len(reloaded.history) == 1

    # MCP parity
    import asyncio

    server = create_mcp_server(workspace_root=tmp_path)

    async def _call_mcp() -> dict[str, Any]:
        call_res = await server.call_tool(
            "codon_optimize",
            {
                "input": {
                    "input_path": str(in_nkl),
                    "host_organism": "ecoli_k12",
                    "avoid_enzymes": ["BsaI", "EcoRI"],
                }
            },
        )
        return dict(json.loads(call_res.content[0].text))  # type: ignore[union-attr]

    mcp_payload = asyncio.run(_call_mcp())
    assert mcp_payload["status"] == "ok"
    assert mcp_payload["output"]["optimized_sequence"] == res1.optimized_sequence


def test_construct_resolver_handles_codon_optimize() -> None:
    rec = SequenceRecord.from_sequence("ATGGCTAAATAA", id="pTest", topology="linear")
    open_records = {"pTest": rec.model_dump(mode="json", by_alias=True)}

    # Auto-inject active construct when omitted
    resolved_active, _ = resolve_construct_inputs(
        "codon_optimize",
        {"host_organism": "ecoli_k12"},
        open_records,
        "pTest",
    )
    assert isinstance(resolved_active.get("record"), dict)
    assert resolved_active["record"]["id"] == "pTest"

    # Do NOT inject active construct when `protein_sequence` is supplied
    resolved_prot, _ = resolve_construct_inputs(
        "codon_optimize",
        {"protein_sequence": "MKVL*", "host_organism": "human"},
        open_records,
        "pTest",
    )
    assert "record" not in resolved_prot
