"""Unit and integration tests for multi-format sequence conversion (`convert` tool).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from nuklain.config import ConfigResolver, compute_settings_sha256
from nuklain.io import load_sequence, load_sequences, save_sequence
from nuklain.model import Feature, Primer, SequenceRecord
from nuklain.registry.spec import ActionContext
from nuklain.tools.convert.schema import InputModel, SettingsModel
from nuklain.tools.convert.tool import SPEC, execute

_REPO_ROOT = Path(__file__).resolve().parents[7]
_FIXTURES = _REPO_ROOT / "tests" / "fixtures"
_ATTRIBUTION = (
    "Developed with Google Antigravity by Marek Basler — "
    "Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"
)
_HTML_TAG_RE = re.compile(r"<[^>]+>")
_SPACE_RE = re.compile(r"\s+")


def _ctx(workspace: Path) -> ActionContext:
    return ActionContext(workspace_root=workspace, surface="cli")


def test_convert_manifest_and_docs_contract() -> None:
    """Verify ActionSpec, manifest, 4-section README, HTML counterpart, and attribution."""
    assert SPEC.manifest.id == "convert"
    assert SPEC.manifest.cli_name == "convert"
    assert SPEC.manifest.deterministic is True
    assert len(SPEC.manifest.scientific_sources) >= 1

    readme = SPEC.readme_path
    assert readme is not None
    assert readme.exists()
    html = readme.with_suffix(".html")
    assert html.exists()

    text = readme.read_text(encoding="utf-8")
    assert _ATTRIBUTION in text
    raw_html = html.read_text(encoding="utf-8")
    plain_html = _SPACE_RE.sub(" ", _HTML_TAG_RE.sub("", raw_html)).replace("( ", "(").replace(" )", ")")
    assert _ATTRIBUTION in raw_html or _ATTRIBUTION in plain_html
    headings = [line.strip().lower() for line in text.splitlines() if line.startswith("#")]
    assert any(re.search(r"overview|purpose|scope", h) for h in headings)
    assert any("scientific" in h for h in headings)
    assert any("settings" in h for h in headings)
    assert any("example" in h for h in headings)


def test_convert_settings_precedence_and_hash(tmp_path: Path) -> None:
    """Ensure 4-layer ConfigResolver precedence works cleanly for convert SettingsModel."""
    ws_cfg = {"to_format": "fasta", "line_width": 60}
    sf = tmp_path / "convert_settings.json"
    sf.write_text(json.dumps({"to_format": "genbank", "include_history": False}), encoding="utf-8")

    s_default, _, _ = ConfigResolver.resolve(SettingsModel)
    assert s_default.to_format == "nkl"

    s_file, _, sha_file = ConfigResolver.resolve(
        SettingsModel, workspace_config=ws_cfg, settings_file=sf
    )
    assert s_file.to_format == "genbank"
    assert s_file.line_width == 60
    assert s_file.include_history is False

    s_cli, eff_cli, sha_cli = ConfigResolver.resolve(
        SettingsModel,
        workspace_config=ws_cfg,
        settings_file=sf,
        overrides={"to_format": "embl", "gzip": False},
    )
    assert s_cli.to_format == "embl"
    assert sha_file != sha_cli
    assert compute_settings_sha256(eff_cli) == sha_cli


def test_convert_genbank_origin_spanning_round_trip(tmp_path: Path) -> None:
    """Round-trip origin-spanning join(complement(...)) GenBank -> NKL/NKL.GZ/EMBL/GFF3/GB."""
    gb_path = _FIXTURES / "origin_spanning.gb"
    nkl_path = tmp_path / "plasmid.nkl"
    nkl_gz_path = tmp_path / "plasmid.nkl.gz"
    embl_path = tmp_path / "plasmid.embl"
    gff3_path = tmp_path / "plasmid.gff3"
    gb_rt_path = tmp_path / "plasmid_rt.gb"

    res_nkl = execute(
        InputModel(input_path=gb_path, output_path=nkl_path),
        SettingsModel(to_format="nkl"),
        _ctx(tmp_path),
    )
    assert res_nkl.from_format == "genbank"
    assert res_nkl.to_format == "nkl"
    assert res_nkl.record_count == 1
    assert nkl_path.exists()

    reloaded = load_sequence(nkl_path)
    assert reloaded.topology == "circular"
    assert reloaded.current.length == 120
    by_label = {f.label: f for f in reloaded.current.features}
    assert (by_label["synORF"].start, by_label["synORF"].end, by_label["synORF"].strand) == (99, 24, 1)
    assert (
        by_label["Tsyn_join_comp"].start,
        by_label["Tsyn_join_comp"].end,
        by_label["Tsyn_join_comp"].strand,
    ) == (108, 12, -1)
    assert (
        by_label["AntisenseSpan"].start,
        by_label["AntisenseSpan"].end,
        by_label["AntisenseSpan"].strand,
    ) == (95, 6, -1)

    # NKL.GZ via gzip setting
    res_gz = execute(
        InputModel(input_path=nkl_path, output_path=nkl_gz_path),
        SettingsModel(to_format="nkl", gzip=True),
        _ctx(tmp_path),
    )
    assert res_gz.to_format == "nkl.gz"
    assert load_sequence(nkl_gz_path).sequence_str() == reloaded.sequence_str()

    # Round-trip back to GenBank & EMBL & GFF3
    execute(
        InputModel(input_path=nkl_path, output_path=gb_rt_path),
        SettingsModel(to_format="genbank"),
        _ctx(tmp_path),
    )
    gb_rt = load_sequence(gb_rt_path)
    assert gb_rt.sequence_str() == reloaded.sequence_str()
    assert gb_rt.topology == "circular"
    rt_labels = {f.label: f for f in gb_rt.current.features}
    assert rt_labels["synORF"].start == 99 and rt_labels["synORF"].end == 24
    assert rt_labels["Tsyn_join_comp"].start == 108 and rt_labels["Tsyn_join_comp"].end == 12

    execute(
        InputModel(input_path=nkl_path, output_path=embl_path),
        SettingsModel(to_format="embl"),
        _ctx(tmp_path),
    )
    embl_rt = load_sequence(embl_path)
    assert embl_rt.sequence_str() == reloaded.sequence_str()
    assert embl_rt.topology == "circular"

    execute(
        InputModel(input_path=nkl_path, output_path=gff3_path),
        SettingsModel(to_format="gff3"),
        _ctx(tmp_path),
    )
    gff_rt = load_sequence(gff3_path)
    assert gff_rt.sequence_str() == reloaded.sequence_str()
    assert gff_rt.topology == "circular"


def test_convert_snapgene_dna_rna_prot_round_trip(tmp_path: Path) -> None:
    """Round-trip synthetic SnapGene .dna (features/primers/notes/methylation/history), .rna, and .prot."""
    dna_path = _FIXTURES / "synthetic_construct.dna"
    nkl_path = tmp_path / "syn.nkl"
    dna_rt = tmp_path / "syn_rt.dna"

    res = execute(
        InputModel(input_path=dna_path, output_path=nkl_path),
        SettingsModel(to_format="nkl"),
        _ctx(tmp_path),
    )
    assert res.from_format == "snapgene"
    loaded = load_sequence(nkl_path)
    assert loaded.topology == "circular"
    assert loaded.current.methylation.get("dam") is True
    assert loaded.current.methylation.get("dcm") is True
    assert len(loaded.current.features) == 3
    assert len(loaded.current.primers) >= 1
    assert loaded.current.notes and "Synthetic circular plasmid" in loaded.current.notes
    assert len(loaded.history) >= 1

    execute(
        InputModel(input_path=nkl_path, output_path=dna_rt),
        SettingsModel(to_format="snapgene"),
        _ctx(tmp_path),
    )
    reloaded_dna = load_sequence(dna_rt)
    assert reloaded_dna.sequence_str() == loaded.sequence_str()
    assert reloaded_dna.topology == "circular"
    assert len(reloaded_dna.current.features) == 3
    assert reloaded_dna.current.methylation.get("dam") is True

    # .rna and .prot SnapGene serialization
    rna_rec = SequenceRecord.from_sequence(
        "AUGCGUAAGCUUGACGUCAAUGCCGGAUCC",
        id="syn_rna",
        molecule="RNA",
        topology="linear",
        features=[Feature(id="r1", start=0, end=15, strand=1, type="misc_feature", label="cap_region")],
    )
    rna_path = tmp_path / "syn.rna"
    save_sequence(rna_rec, rna_path, format="snapgene")
    rna_back = load_sequence(rna_path)
    assert rna_back.molecule == "RNA"
    assert rna_back.sequence_str() == rna_rec.sequence_str()
    assert rna_back.topology == "linear"

    prot_rec = SequenceRecord.from_sequence(
        "MRKLTVNAGSQRVWH",
        id="syn_prot",
        molecule="PROTEIN",
        topology="linear",
        features=[Feature(id="p1", start=0, end=6, strand=1, type="domain", label="N_motif")],
    )
    prot_path = tmp_path / "syn.prot"
    save_sequence(prot_rec, prot_path, format="snapgene")
    prot_back = load_sequence(prot_path)
    assert prot_back.molecule == "PROTEIN"
    assert prot_back.sequence_str() == prot_rec.sequence_str()


def test_convert_embl_gff3_opencloning_multifasta_and_tables(tmp_path: Path) -> None:
    """Verify EMBL, GFF3, OpenCloning .oc.json, multi-FASTA, TSV, and CSV conversions."""
    # EMBL -> NKL
    embl_rec = load_sequence(_FIXTURES / "origin_spanning.embl")
    assert embl_rec.topology == "circular"
    assert len(embl_rec.current.features) == 3

    # GFF3 -> NKL
    gff_rec = load_sequence(_FIXTURES / "synthetic_plasmid.gff3")
    assert gff_rec.topology == "circular"
    gff_labels = {f.label: f for f in gff_rec.current.features}
    assert (gff_labels["synORF"].start, gff_labels["synORF"].end) == (99, 24)
    assert (gff_labels["Tsyn"].start, gff_labels["Tsyn"].end, gff_labels["Tsyn"].strand) == (108, 12, -1)

    # OpenCloning -> NKL -> OpenCloning
    oc_path = _FIXTURES / "synthetic_cloning.oc.json"
    oc_nkl = tmp_path / "oc.nkl"
    oc_rt = tmp_path / "oc_rt.oc.json"
    execute(InputModel(input_path=oc_path, output_path=oc_nkl), SettingsModel(to_format="nkl"), _ctx(tmp_path))
    oc_rec = load_sequence(oc_nkl)
    assert oc_rec.current.length == 50
    assert len(oc_rec.ancestors) >= 1
    assert len(oc_rec.history) >= 1
    assert len(oc_rec.current.primers) == 2

    execute(
        InputModel(input_path=oc_nkl, output_path=oc_rt),
        SettingsModel(to_format="opencloning"),
        _ctx(tmp_path),
    )
    oc_rt_rec = load_sequence(oc_rt)
    assert oc_rt_rec.sequence_str() == oc_rec.sequence_str()

    # Multi-FASTA -> GenBank -> TSV / CSV -> reload
    fa_path = _FIXTURES / "synthetic_multi.fa"
    fa_recs = load_sequences(fa_path)
    assert len(fa_recs) == 2

    tsv_out = tmp_path / "multi.tsv"
    csv_out = tmp_path / "multi.csv"
    execute(InputModel(input_path=fa_path, output_path=tsv_out), SettingsModel(to_format="tsv"), _ctx(tmp_path))
    execute(InputModel(input_path=fa_path, output_path=csv_out), SettingsModel(to_format="csv"), _ctx(tmp_path))

    tsv_recs = load_sequences(tsv_out)
    csv_recs = load_sequences(csv_out)
    assert [r.sequence_str() for r in tsv_recs] == [r.sequence_str() for r in fa_recs]
    assert [r.sequence_str() for r in csv_recs] == [r.sequence_str() for r in fa_recs]


def test_convert_batch_directory_and_stripping_options(tmp_path: Path) -> None:
    """Verify batch directory conversion, in-memory serialized output, and history/ancestor stripping."""
    out_dir = tmp_path / "converted_batch"
    res = execute(
        InputModel(
            input_paths=[_FIXTURES / "origin_spanning.gb", _FIXTURES / "synthetic_construct.dna"],
            output_path=out_dir,
        ),
        SettingsModel(to_format="nkl", include_history=False, embed_ancestors=False),
        _ctx(tmp_path),
    )
    assert res.record_count == 2
    assert len(res.output_paths) == 2
    for written in res.output_paths:
        assert written.exists()
        rec = load_sequence(written)
        assert rec.history == []
        assert all(anc.seq is None for anc in rec.ancestors.values())

    # In-memory serialization without output_path
    rec = SequenceRecord.from_sequence(
        "ATGCGTAAGCTT",
        id="inline_test",
        topology="linear",
        primers=[Primer(id="p1", name="f", sequence="ATGCGT", start=0, end=6, strand=1)],
    )
    inline_fa = execute(
        InputModel(record=rec),
        SettingsModel(to_format="fasta", line_width=6),
        _ctx(tmp_path),
    )
    assert inline_fa.content is not None
    assert ">inline_test" in inline_fa.content
    assert "ATGCGT\nAAGCTT" in inline_fa.content

    with pytest.raises(ValueError, match="Provide"):
        execute(InputModel(), SettingsModel(), _ctx(tmp_path))
