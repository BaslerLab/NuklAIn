"""Wave 6 unit tests for ABIF/SCF/FASTQ I/O, circular/strand-aware alignment, Sanger QC, and Nanopore verification.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import random
import struct
from pathlib import Path

from nuklain.cli.app import create_app
from nuklain.io import (
    SUPPORTED_FORMATS,
    build_synthetic_abif_bytes,
    detect_format,
    dumps_nkl,
    extract_abif_trace,
    load_sequence,
    loads_abif,
    loads_nkl,
    loads_sequence,
    mott_quality_trim,
    normalize_format,
)
from nuklain.model import Feature, SequenceRecord, reverse_complement
from nuklain.registry import ActionContext
from nuklain.tools.align import InputModel, SettingsModel, execute
from nuklain.tools.align.tool import SPEC as ALIGN_SPEC
from typer.testing import CliRunner


def _make_scf_v3_bytes(seq: str, phred: list[int], *, samples_per_base: int = 8) -> bytes:
    """Build a valid Staden SCF v3 binary file for offline SCF parser verification."""
    n = len(seq)
    samples_n = n * samples_per_base
    peaks = [i * samples_per_base + samples_per_base // 2 for i in range(n)]
    channels: dict[str, list[int]] = {b: [10] * samples_n for b in ("A", "C", "G", "T")}
    for i, ch in enumerate(seq):
        if ch in channels:
            channels[ch][peaks[i]] = 400
            if peaks[i] > 0:
                channels[ch][peaks[i] - 1] = 220
            if peaks[i] + 1 < samples_n:
                channels[ch][peaks[i] + 1] = 220

    def _delta2(arr: list[int]) -> bytes:
        d1 = [arr[0]] + [(arr[i] - arr[i - 1]) & 0xFFFF for i in range(1, len(arr))]
        d2 = [d1[0]] + [(d1[i] - d1[i - 1]) & 0xFFFF for i in range(1, len(d1))]
        return struct.pack(f">{len(d2)}H", *d2)

    samples_blob = b"".join(_delta2(channels[b]) for b in ("A", "C", "G", "T"))
    samples_off = 128
    bases_off = samples_off + len(samples_blob)

    peaks_blob = struct.pack(f">{n}I", *peaks)
    probs = {b: bytearray(n) for b in ("A", "C", "G", "T")}
    for i, ch in enumerate(seq):
        if ch in probs:
            probs[ch][i] = max(0, min(99, phred[i]))
    bases_blob = (
        peaks_blob
        + bytes(probs["A"])
        + bytes(probs["C"])
        + bytes(probs["G"])
        + bytes(probs["T"])
        + seq.encode("ascii")
        + bytes(3 * n)
    )
    header = struct.pack(
        ">4sIIIIIIII4sIIII",
        b".scf",
        samples_n,
        samples_off,
        n,
        0,
        0,
        bases_off,
        0,
        bases_off + len(bases_blob),
        b"3.00",
        2,
        0,
        0,
        0,
    ).ljust(128, b"\x00")
    return header + samples_blob + bases_blob


def test_io_dispatch_registers_abif_scf_fastq_and_fwo_trace_mapping(tmp_path: Path) -> None:
    """Register ab1/abi/scf/fastq and decode FWO_1-mapped DATA9..12 traces, Mott trim, and double peaks."""
    for fmt in ("ab1", "abi", "scf", "fastq"):
        assert fmt in SUPPORTED_FORMATS
        assert normalize_format(fmt.upper()) == fmt
    assert normalize_format(".fq") == "fastq"
    assert detect_format("trace.ab1") == "ab1"
    assert detect_format("trace.abi") == "abi"
    assert detect_format("trace.scf") == "scf"
    assert detect_format("reads.fastq") == "fastq"

    core_seq = "ATGCGTACGTAGCTAGCTAGCATGCGTACGTAGCTAGCTAG"
    quals = [4] * 6 + [42] * (len(core_seq) - 12) + [5] * 6

    # Compare GATC vs permuted CGAT dye wheel order
    # core_seq[15] == 'G', core_seq[22] == 'G', core_seq[2] == 'G'
    ab1_gatc = build_synthetic_abif_bytes(
        core_seq,
        phred=quals,
        fwo_order="GATC",
        sample_id="read_gatc",
        secondary_peaks={
            15: ("A", 0.30),  # inside trimmed region, >= 0.25 -> flagged!
            22: ("T", 0.15),  # inside trimmed region, < 0.25 -> ignored noise
            2: ("C", 0.45),   # outside trimmed region -> ignored
        },
    )
    ab1_cgat = build_synthetic_abif_bytes(
        core_seq,
        phred=quals,
        fwo_order="CGAT",
        sample_id="read_cgat",
        secondary_peaks={
            15: ("A", 0.30),
            22: ("T", 0.15),
            2: ("C", 0.45),
        },
    )

    ab1_path = tmp_path / "sample_cgat.ab1"
    ab1_path.write_bytes(ab1_cgat)
    rec_cgat = load_sequence(ab1_path)
    rec_gatc = loads_abif(ab1_gatc, record_id="read_gatc")

    tr_cgat = extract_abif_trace(rec_cgat)
    tr_gatc = extract_abif_trace(rec_gatc)
    assert tr_cgat is not None and tr_gatc is not None
    assert tr_cgat["dye_order"] == "CGAT"
    assert tr_gatc["dye_order"] == "GATC"
    assert tr_cgat["trim_start"] == 6 and tr_cgat["trim_end"] == len(core_seq) - 6
    # Channel amplitudes must match accurately regardless of FWO_1 wheel permutation!
    assert tr_cgat["trace_a"] == tr_gatc["trace_a"]
    assert tr_cgat["trace_c"] == tr_gatc["trace_c"]
    assert tr_cgat["trace_g"] == tr_gatc["trace_g"]
    assert tr_cgat["trace_t"] == tr_gatc["trace_t"]

    # Double peak at pos 15 (G + 30% A -> R), noise at pos 22 ignored, out-of-trim pos 2 ignored
    assert len(tr_cgat["double_peaks"]) == 1
    dp = tr_cgat["double_peaks"][0]
    assert dp["pos"] == 15
    assert dp["primary_base"] == core_seq[15]
    assert dp["secondary_base"] == "A"
    assert dp["iupac_call"] == "R"
    assert dp["ratio"] >= 0.25
    assert tr_cgat["iupac_sequence"][15] == "R"
    assert rec_cgat.sequence_str() == core_seq  # current.seq stays intact, un-inflated

    # SequenceRecord JSON & .nkl round-trip preserves abif_trace cleanly
    reloaded = loads_nkl(dumps_nkl(rec_cgat))
    assert reloaded.sequence_str() == core_seq
    assert extract_abif_trace(reloaded) == tr_cgat

    # v1 PBAS1/PCON1/PLOC1 fallback
    ab1_v1 = build_synthetic_abif_bytes(core_seq, phred=quals, use_v1_tags=True, sample_id="read_v1")
    rec_v1 = loads_sequence(ab1_v1, "abi", record_id="read_v1")
    assert rec_v1.sequence_str() == core_seq
    assert mott_quality_trim(quals) == (6, len(core_seq) - 6)

    # SCF v3 parsing
    scf_path = tmp_path / "trace_v3.scf"
    scf_path.write_bytes(_make_scf_v3_bytes(core_seq, quals))
    rec_scf = load_sequence(scf_path)
    tr_scf = extract_abif_trace(rec_scf)
    assert tr_scf is not None
    assert tr_scf["format"] == "scf"
    assert rec_scf.sequence_str() == core_seq


def test_align_pairwise_circular_origin_and_all_cds_impacts() -> None:
    """Pairwise alignment unwraps circular origin, checks +/- strands, and classifies CDS impacts."""
    # Circular plasmid with +1 CDS spanning [100..130) and -1 CDS spanning [20..50)
    rng = random.Random(7)
    seq_list = [rng.choice("ACGT") for _ in range(160)]
    plus_cds = "ATGGCTGCTAAATTTTAA"  # 18 bp: M A A K F *
    minus_cds = reverse_complement("ATGGGTCTGTTCTGGTAA")  # 18 bp on -1: M G L F W *
    seq_list[100:118] = list(plus_cds)
    seq_list[20:38] = list(minus_cds)
    ref_seq = "".join(seq_list)

    ref = SequenceRecord.from_sequence(
        ref_seq,
        id="pSynImpact",
        topology="circular",
        features=[
            Feature(id="cds_plus", label="cds_plus", type="CDS", start=100, end=118, strand=1),
            Feature(id="cds_minus", label="cds_minus", type="CDS", start=20, end=38, strand=-1),
        ],
    )

    # 1. Origin-spanning +1 read carrying synonymous (GCT->GCC at codon 2), missense (AAA->CAA at codon 4), nonsense (TTT->TAA? no, AAA->TAA at codon 4)
    # Test synonymous + missense on cds_plus across origin
    mut_list = list(ref_seq)
    mut_list[105] = "C"  # GCT -> GCC (A2A synonymous)
    mut_list[109] = "C"  # AAA -> CAA (K4Q missense)
    q_origin = "".join(mut_list[95:]) + "".join(mut_list[:25])

    out1 = execute(
        InputModel(mode="pairwise", reference=ref, query_sequence=q_origin),
        SettingsModel(),
        ActionContext(workspace_root=Path(".")),
    )
    assert out1.pairwise is not None
    assert out1.pairwise.wraps_origin is True
    assert out1.pairwise.strand == 1
    assert out1.pairwise.cigar != ""
    assert "Ref" in out1.pairwise.visual_alignment
    impacts1 = {imp.impact for v in out1.variants for imp in v.cds_impacts}
    assert {"synonymous", "missense"} <= impacts1

    # 2. Nonsense + frameshift on -1 strand CDS
    mut2 = list(ref_seq)
    # In minus_cds [20..38), TGG (W, codon 5) is at coding offset 12..15 -> forward index 23..26 -> TGG rc=CCA -> mutating G->A (CCA->CTA -> TAG stop!)
    # Check exact forward base for coding offset 13 (middle of TGG): rc index 13 -> fwd index 38 - 1 - 13 = 24
    # Complement of G is C at fwd 24; mutating fwd 24 C->T gives A at coding offset 13 -> TAG nonsense!
    mut2[24] = "T"
    q_rc = reverse_complement("".join(mut2[10:45]))
    out2 = execute(
        InputModel(mode="pairwise", reference=ref, query_sequence=q_rc),
        SettingsModel(),
        ActionContext(workspace_root=Path(".")),
    )
    assert out2.pairwise is not None
    assert out2.pairwise.strand == -1
    assert any(imp.impact == "nonsense" and imp.feature_id == "cds_minus" for v in out2.variants for imp in v.cds_impacts)

    # 3. 1-bp deletion frameshift
    q_fs = ref_seq[95:108] + ref_seq[109:130]
    out3 = execute(
        InputModel(mode="pairwise", reference=ref, query_sequence=q_fs),
        SettingsModel(),
        ActionContext(workspace_root=Path(".")),
    )
    assert any(imp.impact == "frameshift" and imp.feature_id == "cds_plus" for v in out3.variants for imp in v.cds_impacts)


def test_align_verify_plasmid_sanger_ab1_and_nanopore_rotation(tmp_path: Path) -> None:
    """Verify multi-read .ab1 Sanger QC (double peak + gap) AND rotated -1 Nanopore 6kb plasmid."""
    rng = random.Random(2026)
    plasmid_6kb = "".join(rng.choice("ACGT") for _ in range(6000))
    ref = SequenceRecord.from_sequence(
        plasmid_6kb,
        id="pSyn6kb",
        topology="circular",
        features=[Feature(id="gene_x", label="gene_x", type="CDS", start=1500, end=2400, strand=1)],
    )

    # Part A: Whole-plasmid Nanopore circular permutation (+1847 bp, -1 strand, 1 SNP + 12bp insertion)
    perm = list(plasmid_6kb[1847:] + plasmid_6kb[:1847])
    # Inject 1 SNP at ref_pos 2500 -> in perm that's index (2500 - 1847) = 653
    perm[653] = "A" if perm[653] != "A" else "G"
    # Inject 12-bp transposon-like insertion at ref_pos 4200 -> in perm that's index (4200 - 1847) = 2353
    ins_seq = "TTAACCTAGGAA"
    perm_str = "".join(perm[:2353]) + ins_seq + "".join(perm[2353:])
    nanopore_rc = reverse_complement(perm_str)

    fq_path = tmp_path / "plasmidsaurus_nanopore.fastq"
    fq_path.write_text(
        f"@nanopore_contig_1\n{nanopore_rc}\n+\n{'I' * len(nanopore_rc)}\n",
        encoding="utf-8",
    )

    np_out = execute(
        InputModel(mode="verify_plasmid", reference=ref, reads=[fq_path]),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
    )
    assert np_out.verify_kind_used == "nanopore"
    assert np_out.verdict == "FAIL"
    assert np_out.rotation_offset == 1847
    assert np_out.query_strand == -1
    assert any(v.kind == "SNP" and v.ref_pos == 2500 for v in np_out.variants)
    assert any(v.kind == "INS" and v.query_bases == ins_seq and abs(v.ref_pos - 4200) <= 2 for v in np_out.variants)

    # Clean rotated + reverse-complemented Nanopore assembly -> PASS
    clean_rc = reverse_complement(plasmid_6kb[1847:] + plasmid_6kb[:1847])
    clean_fq = tmp_path / "plasmidsaurus_clean.fastq"
    clean_fq.write_text(f"@clean_np\n{clean_rc}\n+\n{'I' * len(clean_rc)}\n", encoding="utf-8")
    np_pass = execute(
        InputModel(mode="verify_plasmid", reference=ref, reads=[clean_fq]),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
    )
    assert np_pass.verdict == "PASS"
    assert np_pass.rotation_offset == 1847
    assert np_pass.query_strand == -1
    assert np_pass.identity_pct == 100.0
    assert np_pass.coverage_pct == 100.0

    # Part B: Multi-read Sanger .ab1 verification (1 read with 30% mixed peak, 1 rev read, intentional gap)
    small_ref = SequenceRecord.from_sequence(plasmid_6kb[:700], id="pSyn700", topology="circular")
    r1_seq = "TTTTTT" + plasmid_6kb[20:320] + "AAAAAA"
    r1_quals = [5] * 6 + [45] * 300 + [5] * 6
    ab1_1 = tmp_path / "read_fwd.ab1"
    ab1_1.write_bytes(
        build_synthetic_abif_bytes(
            r1_seq,
            phred=r1_quals,
            fwo_order="CGAT",
            sample_id="read_fwd",
            secondary_peaks={56: ("C" if r1_seq[56] != "C" else "G", 0.32)},
        )
    )
    r2_seq = reverse_complement(plasmid_6kb[280:520])
    ab1_2 = tmp_path / "read_rev.ab1"
    ab1_2.write_bytes(
        build_synthetic_abif_bytes(r2_seq, phred=[42] * len(r2_seq), fwo_order="GATC", sample_id="read_rev")
    )

    sanger_out = execute(
        InputModel(mode="verify_plasmid", reference=small_ref, reads=[ab1_1, ab1_2]),
        SettingsModel(secondary_peak_ratio=0.25),
        ActionContext(workspace_root=tmp_path),
    )
    assert sanger_out.verify_kind_used == "sanger"
    assert sanger_out.verdict == "FAIL"
    assert len(sanger_out.double_peak_alerts) == 1
    assert sanger_out.double_peak_alerts[0].ref_pos == 20 + (56 - 6)
    assert len(sanger_out.uncovered_gaps) >= 1
    assert len(sanger_out.coverage_track) == 700


def test_align_msa_orthologs_and_cli_parity(tmp_path: Path) -> None:
    """Align 5 orthologous variants with shared insertions and run via CLI `nkl align`."""
    seqs = [
        {"id": "orth1", "sequence": "ATGAAAGCTGGTTTCGCTACCTAA"},
        {"id": "orth2", "sequence": "ATGAAAGCTGGTCCGTTTCGCTACCTAA"},  # +CCG shared insertion
        {"id": "orth3", "sequence": "ATGAAGGCTGGTCCGTTTCGCTACCTAA"},  # +CCG + SNP
        {"id": "orth4", "sequence": "ATGAAAGCTGGTTTCGCCACCTAA"},      # SNP
        {"id": "orth5", "sequence": "ATGAAAGCCGGTTTCGCTACCTAA"},      # SNP
    ]
    out_nkl = tmp_path / "msa_cons.nkl"
    res = execute(
        InputModel(mode="msa", sequences=seqs, output_path=out_nkl),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
    )
    assert res.msa is not None
    assert len(res.msa.aligned_sequences) == 5
    assert len({len(s) for s in res.msa.aligned_sequences}) == 1
    assert len(res.msa.conservation_scores) == res.msa.aligned_length
    assert len(res.msa.pairwise_identity_matrix) == 5
    assert out_nkl.is_file()

    # CLI check
    fa_in = tmp_path / "orths.fa"
    fa_in.write_text("".join(f">{item['id']}\n{item['sequence']}\n" for item in seqs), encoding="utf-8")
    runner = CliRunner()
    cli_res = runner.invoke(
        create_app(),
        ["align", "--mode", "msa", "--input-path", str(fa_in), "--workspace", str(tmp_path), "--json"],
    )
    assert cli_res.exit_code == 0, cli_res.output
    payload = json.loads(cli_res.stdout)
    assert payload["tool_id"] == ALIGN_SPEC.manifest.id
    assert payload["output"]["msa"]["aligned_length"] == res.msa.aligned_length
