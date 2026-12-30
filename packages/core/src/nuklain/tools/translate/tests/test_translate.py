# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Unit tests for the ``translate`` tool."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from Bio.Data import CodonTable

from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.model.intervals import reverse_complement
from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.registry.loader import get_default_registry
from nuklain.registry.spec import ActionContext
from nuklain.tools.translate.codon_tables import (
    ASSIGNED_GENETIC_CODES,
    get_genetic_code,
)
from nuklain.tools.translate.schema import InputModel, SettingsModel
from nuklain.tools.translate.tool import SPEC, execute


def _ctx(tmp_path: Path) -> ActionContext:
    return ActionContext(workspace_root=tmp_path, surface="python")


def test_registry_discovers_translate_spec() -> None:
    reg = get_default_registry()
    spec = reg.get("translate")
    assert spec.manifest.id == "translate"
    assert spec.manifest.cli_name == "translate"
    assert spec.manifest.ui_view == "table"
    assert SPEC.manifest.id == "translate"


def test_all_27_ncbi_genetic_codes_match_biopython() -> None:
    assert len(ASSIGNED_GENETIC_CODES) == 27
    for code_id in ASSIGNED_GENETIC_CODES:
        nkl_table = get_genetic_code(code_id)
        bio_table = CodonTable.unambiguous_dna_by_id[code_id]
        assert nkl_table.id == code_id
        for codon, aa in bio_table.forward_table.items():
            assert nkl_table.forward_table[codon] == aa
            assert nkl_table.translate_codon(codon) == aa
        for stop in bio_table.stop_codons:
            assert stop in nkl_table.stop_codons
            assert nkl_table.is_stop_codon(stop)
        assert set(nkl_table.start_codons) == set(bio_table.start_codons)


@pytest.mark.parametrize("bad_id", [0, -1, 7, 8, 17, 18, 19, 20, 34, 99])
def test_unassigned_genetic_code_raises(bad_id: int) -> None:
    with pytest.raises(ValueError, match="genetic code"):
        get_genetic_code(bad_id)

    with pytest.raises(ValueError, match="genetic code"):
        SettingsModel(genetic_code=bad_id)


def test_iupac_degenerate_codons_and_rna_u_normalization(tmp_path: Path) -> None:
    # AUG GCU GCN AAY MGR UGY -> M A A N R C
    rna_seq = "AUGGCUGCNAAYMGRUGY"
    out = execute(
        InputModel(sequence=rna_seq, topology="linear", molecule="RNA", mode="frame"),
        SettingsModel(frames=1, genetic_code=1),
        _ctx(tmp_path),
    )
    assert out.count == 1
    assert out.results[0].protein == "MAANRC"


def test_frame_mode_1_3_6_and_custom_list(tmp_path: Path) -> None:
    seq = "ATGGCTAAATGA"  # frame +1 = MAK* -> MAK with strip_terminal_stop=True
    out1 = execute(
        InputModel(sequence=seq, topology="linear", mode="frame"),
        SettingsModel(frames=1, strip_terminal_stop=False),
        _ctx(tmp_path),
    )
    assert [r.frame for r in out1.results] == [1]
    assert out1.results[0].protein == "MAK*"

    out3 = execute(
        InputModel(sequence=seq, topology="linear", mode="frame"),
        SettingsModel(frames=3),
        _ctx(tmp_path),
    )
    assert [r.frame for r in out3.results] == [1, 2, 3]

    out6 = execute(
        InputModel(sequence=seq, topology="linear", mode="frame"),
        SettingsModel(frames=6),
        _ctx(tmp_path),
    )
    assert [r.frame for r in out6.results] == [1, 2, 3, -1, -2, -3]

    out_custom = execute(
        InputModel(sequence=seq, topology="linear", mode="frame"),
        SettingsModel(frames=[-2, 2]),
        _ctx(tmp_path),
    )
    assert [r.frame for r in out_custom.results] == [-2, 2]


def test_circular_frame_wrapping_and_cds_translation(tmp_path: Path) -> None:
    # Origin-spanning CDS on forward strand:
    # Let total length = 16, CDS = [10, 6) = nt[10:16] + nt[0:6] = ATGGCTAAATGA -> MAK
    # nt[0:6]  = AAATGA
    # nt[6:10] = CCCG
    # nt[10:16] = ATGGCT
    seq_fwd = "AAATGACCCGATGGCT"
    rec = SequenceRecord.from_sequence(
        seq_fwd,
        id="nkl_syn_circ_cds",
        topology="circular",
        features=[
            Feature(
                id="cds_origin_fwd",
                type="CDS",
                label="origin_fwd",
                start=10,
                end=6,
                strand=1,
                qualifiers={"gene": "synA"},
            )
        ],
    )
    out = execute(
        InputModel(record=rec, mode="cds"),
        SettingsModel(genetic_code=11),
        _ctx(tmp_path),
    )
    assert out.count == 1
    entry = out.results[0]
    assert entry.id == "cds_origin_fwd"
    assert entry.wraps_origin is True
    assert entry.length_nt == 12
    assert entry.protein == "MAK"
    assert entry.has_valid_start is True
    assert entry.has_terminal_stop is True
    assert entry.stop_codon == "TGA"

    # Origin-spanning reverse strand CDS: reverse-complement sequence at same interval [10, 6)
    rc_full = reverse_complement(seq_fwd)
    # Wait: reverse_complement of circular seq puts interval [10, 6) at [L-6, L-10) = [10, 6)!
    #Wait: let's verify: len(seq_fwd)=16. In seq_fwd, [10,6) is nt[10:16]+nt[0:6].
    # On reverse_complement(seq_fwd), indices reverse: i -> 16 - 1 - i.
    # So original [10, 16) maps to [0, 6), and original [0, 6) maps to [10, 16).
    # Thus interval(start=10, end=6, strand=-1) on rc_full extracts revcomp(rc_full[10:16]+rc_full[0:6])
    # Wait: rc_full[10:16] = revcomp(seq_fwd[0:6]), rc_full[0:6] = revcomp(seq_fwd[10:16]).
    # Concatenated: rc_full[10:16] + rc_full[0:6] = revcomp(seq_fwd[0:6]) + revcomp(seq_fwd[10:16]) = revcomp(seq_fwd[10:16] + seq_fwd[0:6])!
    # So extracting [10, 6) with strand=-1 gives seq_fwd[10:16] + seq_fwd[0:6] = ATGGCTAAATGA!
    rec_rev = SequenceRecord.from_sequence(
        rc_full,
        id="nkl_syn_circ_cds_rev",
        topology="circular",
        features=[
            Feature(
                id="cds_origin_rev",
                type="CDS",
                label="origin_rev",
                start=10,
                end=6,
                strand=-1,
                qualifiers={"codon_start": "1"},
            )
        ],
    )
    out_rev = execute(
        InputModel(record=rec_rev, mode="cds"),
        SettingsModel(genetic_code=11),
        _ctx(tmp_path),
    )
    assert out_rev.count == 1
    assert out_rev.results[0].strand == -1
    assert out_rev.results[0].wraps_origin is True
    assert out_rev.results[0].protein == "MAK"


def test_cds_alternative_start_codon_and_codon_start_offset(tmp_path: Path) -> None:
    # Full bacterial GTG start codon in code 11 -> M at pos 0 when translate_start_as_met=True
    cds_seq = "GTGGCAAAATGA"  # GTG GCA AAA TGA -> M/V A K *
    rec_full = SequenceRecord.from_sequence(
        cds_seq,
        id="nkl_syn_alt_start",
        topology="linear",
        features=[
            Feature(
                id="cds_gtg",
                type="CDS",
                label="gtg_cds",
                start=0,
                end=len(cds_seq),
                strand=1,
            )
        ],
    )
    out_met = execute(
        InputModel(record=rec_full, mode="cds"),
        SettingsModel(genetic_code=11, translate_start_as_met=True),
        _ctx(tmp_path),
    )
    assert out_met.results[0].start_codon == "GTG"
    assert out_met.results[0].protein == "MAK"
    assert out_met.results[0].has_valid_start is True

    out_raw = execute(
        InputModel(record=rec_full, mode="cds"),
        SettingsModel(genetic_code=11, translate_start_as_met=False),
        _ctx(tmp_path),
    )
    assert out_raw.results[0].protein == "VAK"

    # 5'-partial CDS with codon_start=3: offset 2 bases, do NOT override first codon to M
    partial_seq = "TT" + cds_seq
    rec_partial = SequenceRecord.from_sequence(
        partial_seq,
        id="nkl_syn_partial_cds",
        topology="linear",
        features=[
            Feature(
                id="cds_partial",
                type="CDS",
                label="partial_cds",
                start=0,
                end=len(partial_seq),
                strand=1,
                qualifiers={"codon_start": "3"},
            )
        ],
    )
    out_partial = execute(
        InputModel(record=rec_partial, mode="cds"),
        SettingsModel(genetic_code=11, translate_start_as_met=True),
        _ctx(tmp_path),
    )
    assert out_partial.results[0].is_5prime_partial is True
    assert out_partial.results[0].protein == "VAK"


def test_orf_mode_linear_circular_partial_and_start_codons(tmp_path: Path) -> None:
    # Circular ORF wrapping origin without any internal stops matching start GTG
    # Length 99: place TTA (stop in frame) right before GTG, rest codons, end with TAA before wrap
    # Simpler: build 60 nt sequence: TAA + ATG + (9 x GCT) + TAA + (rest GCT... but wait: need stops in other frames or test min_orf_aa)
    # 63 nt circular:
    # [0:12] = AAAAAAAAAATAA (Wait: at index 0..9 we put end of ORF, then stop TAA at [9:12])
    # Let's construct: stop TAA at [9:12], padding CCCCCC at [12:18], start ATG at [18:21], 34 x GCT?
    # Keep min_orf_aa=5!
    # seq len = 45 (divisible by 3):
    # nt[0:12] = GCTGCTGCTTAA (4 codons: AAA? no, A A A *) -> part of origin-spanning ORF!
    # nt[12:30] = TTTTTTTTTTTTTTTTTT (6x TTT stop-free wait let's put TAA TAA TAA at 12..21)
    # Wait: TAA at 12..15 stops frame 0.
    # Let nt[21:45] = GATGCTGCTGCTGCTGCTGCTGCT? Wait: ATG at [21:24], then 7 x GCT [24:45], then wraps to nt[0:12] GCTGCTGCTTAA -> total 11 aa (M + 10 A) + *!
    seq = (
        "GCTGCTGCTTAA"  # 0..12
        + "TAATAATAA"   # 12..21
        + "ATGGCTGCT"   # 21..30 (M A A)
        + "GCTGCTGCTGCTGCT"  # 30..45 (5 x A)
    )
    assert len(seq) == 45
    out_circ = execute(
        InputModel(sequence=seq, topology="circular", mode="orf"),
        SettingsModel(genetic_code=1, frames=[1], min_orf_aa=5),
        _ctx(tmp_path),
    )
    assert out_circ.count == 1
    orf = out_circ.results[0]
    assert orf.wraps_origin is True
    assert orf.start == 21
    assert orf.end == 12
    assert orf.protein == "M" + "A" * 10
    assert orf.has_terminal_stop is True

    # Linear partial ORF test on linear sub-sequence without start or stop
    linear_seq = "GCTGCTGCTGCTGCTGCT"  # 18 nt = 6 x A, no start, no stop
    out_no_partial = execute(
        InputModel(sequence=linear_seq, topology="linear", mode="orf"),
        SettingsModel(frames=[1], min_orf_aa=5, allow_partial_ends=False),
        _ctx(tmp_path),
    )
    assert out_no_partial.count == 0

    out_partial = execute(
        InputModel(sequence=linear_seq, topology="linear", mode="orf"),
        SettingsModel(frames=[1], min_orf_aa=5, allow_partial_ends=True),
        _ctx(tmp_path),
    )
    assert out_partial.count == 1
    assert out_partial.results[0].protein == "AAAAAA"
    assert out_partial.results[0].is_5prime_partial is True
    assert out_partial.results[0].is_3prime_partial is True


def test_file_io_input_and_outputs(tmp_path: Path) -> None:
    rec = SequenceRecord.from_sequence(
        "ATGGCTAAATGA",
        id="nkl_syn_io_seq",
        topology="linear",
    )
    in_nkl = tmp_path / "input.nkl"
    save_sequence(rec, in_nkl)

    out_faa = tmp_path / "out.faa"
    out_res = execute(
        InputModel(input_path=in_nkl, output_path=out_faa, mode="orf"),
        SettingsModel(frames=[1], min_orf_aa=3),
        _ctx(tmp_path),
    )
    assert out_res.output_path == out_faa
    assert out_faa.exists()
    loaded = load_sequence(out_faa)
    assert loaded.sequence_str() == "MAK"

    out_tsv = tmp_path / "out.tsv"
    execute(
        InputModel(input_path=in_nkl, output_path=out_tsv, mode="frame"),
        SettingsModel(frames=1),
        _ctx(tmp_path),
    )
    tsv_lines = out_tsv.read_text(encoding="utf-8").splitlines()
    assert len(tsv_lines) == 2
    assert "protein" in tsv_lines[0]
    assert "MAK" in tsv_lines[1]

    out_json = tmp_path / "out.json"
    execute(
        InputModel(input_path=in_nkl, output_path=out_json, mode="frame"),
        SettingsModel(frames=1),
        _ctx(tmp_path),
    )
    payload = json.loads(out_json.read_text(encoding="utf-8"))
    assert payload["count"] == 1
    assert payload["results"][0]["protein"] == "MAK*"
