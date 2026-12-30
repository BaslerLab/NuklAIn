"""Comprehensive tests for `seq_inspect` bounded inspection, verification, diffing, and protocol export.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from nuklain.history.dag import record_operation
from nuklain.io.nkl_json import save_nkl
from nuklain.model.sequence import Feature, Primer, SequenceRecord, Structure3DRef
from nuklain.registry.loader import ToolRegistry, validate_tool_dir
from nuklain.registry.spec import ActionContext
from nuklain.tools.seq_inspect import InputModel, SettingsModel, execute


def _make_sample_record() -> SequenceRecord:
    # Construct: EcoRI site (GAATTC), CDS [20, 44) (24 bp, ATG...TAA), BsaI site (GGTCTC) at [60, 66)
    seq = (
        "AAACCCGAATTCGGGTTTTT"  # 0..20
        "ATGGCTAGCAAAGGTGAACTATAA"  # 20..44 (8 codons: M A S K G E L *)
        "CCCCCCCCCCCCCCCC"  # 44..60
        "GGTCTCTTTTTTTTTTTTTT"  # 60..80 (BsaI site at 60..66)
        "ATATATATATATATATATAT"  # 80..100
    )
    features = [
        Feature(id="prom1", start=0, end=15, strand=1, type="promoter", label="J23100"),
        Feature(id="cds1", start=20, end=44, strand=1, type="CDS", label="gfp_mini"),
        Feature(id="term1", start=70, end=90, strand=1, type="terminator", label="T1"),
        Feature(
            id="wrap1",
            start=90,
            end=10,
            strand=1,
            type="misc_feature",
            label="origin_spanner",
        ),
    ]
    primers = [
        Primer(
            id="p_fwd",
            name="gfp_F",
            sequence="ATGGCTAGCAAAGGTG",
            start=20,
            end=36,
            strand=1,
            tm=58.2,
        ),
        Primer(
            id="p_rev",
            name="gfp_R",
            sequence="TTATAGTTCACCTTTG",
            start=28,
            end=44,
            strand=-1,
            tm=57.4,
        ),
    ]
    structs = [
        Structure3DRef(id="s1", source="pdb:1EMA", chain="A", dna_start=20, dna_end=44)
    ]
    return SequenceRecord.from_sequence(
        seq,
        id="pInspect",
        name="pInspect_test",
        topology="circular",
        features=features,
        primers=primers,
        structures_3d=structs,
    )


def test_seq_inspect_contract_and_discovery() -> None:
    """`seq_inspect` passes ToolRegistry discovery and full 5-file contract check."""
    registry = ToolRegistry.discover()
    assert registry.has("seq_inspect")
    spec = registry.get("seq_inspect")
    assert spec.manifest.cli_name == "seq-inspect"
    tool_dir = registry.tool_dir("seq_inspect")
    assert tool_dir is not None
    assert validate_tool_dir(tool_dir) == []


def test_seq_inspect_overview_and_query_features(tmp_path: Path) -> None:
    """`overview` and `query_features` summarize, filter, and paginate accurately."""
    rec = _make_sample_record()
    nkl_path = save_nkl(rec, tmp_path / "pInspect.nkl")
    ctx = ActionContext(workspace_root=tmp_path)

    ov = execute(InputModel(input_path=nkl_path, action="overview"), SettingsModel(), ctx)
    assert ov.overview is not None
    assert ov.length == 100
    assert ov.overview["primer_count"] == 2
    assert ov.overview["feature_count"] == 4
    assert ov.overview["feature_type_counts"]["CDS"] == 1
    assert any(c["enzyme"] == "EcoRI" for c in ov.overview["unique_cutters"])
    assert len(ov.overview["structures_3d"]) == 1

    # Add 30 features to test default limit=25 pagination
    many_feats = [
        Feature(id=f"mf_{i:02d}", start=i * 2, end=i * 2 + 2, strand=1, type="misc_feature", label=f"tag_{i:02d}")
        for i in range(30)
    ]
    big_rec = SequenceRecord.from_sequence("ATGC" * 30, id="pPaged", topology="circular", features=many_feats)
    page1 = execute(
        InputModel(record=big_rec, action="query_features", feature_type="misc_feature", offset=0, limit=25),
        SettingsModel(),
        ctx,
    )
    assert page1.total_count == 30
    assert len(page1.features) == 25
    assert page1.truncated is True

    page2 = execute(
        InputModel(record=big_rec, action="query_features", feature_type="misc_feature", offset=25, limit=25),
        SettingsModel(),
        ctx,
    )
    assert len(page2.features) == 5
    assert page2.truncated is False

    # Filter by query, strand, length, and circular wrapping region
    filtered = execute(
        InputModel(
            record=rec,
            action="query_features",
            query="gfp",
            feature_type="CDS",
            strand=1,
            min_len=20,
            max_len=30,
            region_start=15,
            region_end=35,
        ),
        SettingsModel(),
        ctx,
    )
    assert filtered.total_count == 1
    assert filtered.features[0]["id"] == "cds1"


def test_seq_inspect_window_bounds_and_wrapping() -> None:
    """`inspect_window` returns bounded slices + translations and rejects >300 bp windows."""
    rec = _make_sample_record()
    ctx = ActionContext()

    win = execute(
        InputModel(record=rec, action="inspect_window", start=20, end=44),
        SettingsModel(),
        ctx,
    )
    assert win.window is not None
    assert win.window["length_bp"] == 24
    assert win.window["frame_plus1_aa"] == "MASKGEL*"
    assert len(win.window["cds_translations"]) == 1
    assert win.window["cds_translations"][0]["protein"] == "MASKGEL*"
    assert len(win.window["overlapping_primers"]) == 2

    # Origin-wrapping window on circular plasmid
    wrap_win = execute(
        InputModel(record=rec, action="inspect_window", start=90, end=10),
        SettingsModel(),
        ctx,
    )
    assert wrap_win.window is not None
    assert wrap_win.window["wraps_origin"] is True
    assert wrap_win.window["length_bp"] == 20

    # Reject >300 bp window cleanly
    long_rec = SequenceRecord.from_sequence("ATGC" * 200, id="pBig", topology="circular")
    with pytest.raises(ValueError, match="max_window_bp"):
        execute(
            InputModel(record=long_rec, action="inspect_window", start=0, end=350),
            SettingsModel(max_window_bp=300),
            ctx,
        )


def test_seq_inspect_verify_diff_and_protocol() -> None:
    """`verify_construct`, `diff_history`, and `export_protocol` detect QC issues and export protocols."""
    rec = _make_sample_record()
    ctx = ActionContext()

    # BsaI site is present -> verify_construct catches forbidden internal site
    ver = execute(
        InputModel(record=rec, action="verify_construct", forbidden_enzymes=["BsaI"]),
        SettingsModel(),
        ctx,
    )
    assert ver.verification is not None
    assert ver.verification["passed"] is False
    assert len(ver.verification["forbidden_cuts"]) == 1
    assert ver.verification["cds_checks"][0]["ok"] is True

    # Introduce premature internal stop inside CDS -> verify_construct flags it
    broken_seq = rec.sequence_str()[:26] + "TAA" + rec.sequence_str()[29:]
    broken_rec = SequenceRecord.from_sequence(
        broken_seq,
        id="pBroken",
        topology="circular",
        features=[Feature(id="cds1", start=20, end=44, strand=1, type="CDS", label="broken_cds")],
    )
    ver_broken = execute(
        InputModel(record=broken_rec, action="verify_construct"),
        SettingsModel(),
        ctx,
    )
    assert ver_broken.verification is not None
    assert ver_broken.verification["passed"] is False
    assert ver_broken.verification["cds_checks"][0]["internal_stops"] == 1

    # History diff and protocol export
    edited = record_operation(
        rec,
        tool="seq_edit",
        actor="agent",
        fwd=[{"ins": [0, "AAAAAA"]}],
        params={"operation": "insert"},
    )
    diff_out = execute(
        InputModel(record=edited, action="diff_history", target_op_id="__root__"),
        SettingsModel(),
        ctx,
    )
    assert diff_out.diff is not None
    assert diff_out.diff["length_delta"] == 6

    proto_md = execute(
        InputModel(record=edited, action="export_protocol", protocol_format="markdown"),
        SettingsModel(),
        ctx,
    )
    assert proto_md.protocol is not None
    assert "Materials & Methods" in proto_md.protocol
    assert "gfp_F" in proto_md.protocol

    proto_json = execute(
        InputModel(record=edited, action="export_protocol", protocol_format="json"),
        SettingsModel(),
        ctx,
    )
    assert proto_json.protocol is not None
    parsed = json.loads(proto_json.protocol)
    assert parsed["record_id"] == "pInspect"


def test_seq_inspect_audit_construct_clean_and_reverse_origin_cds() -> None:
    """`audit_construct` passes clean constructs with `+1`, `-1`, and origin-wrapping CDS."""
    from nuklain.model import reverse_complement

    # 120 bp balanced sequence (~50% GC, no homopolymers >= 6, no Type IIS, no Dam/Dcm overlap)
    # CDS1 (+1): [12, 36) = ATGGCTAGCAAAGGTGAACTATAA (24 bp)
    # CDS2 (-1): [48, 72) = revcomp(ATGGCTAAAGGTGAACTGGTATAA)
    # CDS3 (origin-wrapping +1): [108, 12) = ATGGCTAGC... (12+12=24 bp)
    cds1 = "ATGGCTAGCAAAGGTGAACTATAA"  # 24 bp
    cds2_fwd = "ATGGCTAAAGGTGAACTGGTATAA"  # 24 bp
    cds2_rev = reverse_complement(cds2_fwd, "DNA")  # 24 bp
    cds3_tail = "ATGCAACGTTGG"  # 12 bp at [108, 120)
    cds3_head = "ACTGAGTTCTAA"  # 12 bp at [0, 12) -> ATGCAACGTTGGACTGAGTTCTAA (M Q R W T E F *)
    filler_a = "ACGTTGCATGCA"  # 12 bp [36, 48)
    filler_b = "CGTACTGGTCAGAGTCCTAGCGTAATGACTGACCTG"  # 36 bp [72, 108), unique non-repetitive
    seq = cds3_head + cds1 + filler_a + cds2_rev + filler_b + cds3_tail
    assert len(seq) == 120

    clean_rec = SequenceRecord.from_sequence(
        seq,
        id="pCleanAudit",
        topology="circular",
        features=[
            Feature(id="cds_fwd", start=12, end=36, strand=1, type="CDS", label="gfp_fwd"),
            Feature(id="cds_rev", start=48, end=72, strand=-1, type="CDS", label="lac_rev"),
            Feature(id="cds_wrap", start=108, end=12, strand=1, type="CDS", label="ori_wrap"),
        ],
    )
    res = execute(
        InputModel(record=clean_rec, action="audit_construct"),
        SettingsModel(),
        ActionContext(),
    )
    assert res.qc_report is not None
    assert res.qc_report["status"] == "pass"
    assert res.qc_report["score"] == 100
    assert res.qc_report["issues"] == []
    assert res.qc_report["summary_counts"]["cds_checked"] == 3
    assert all(c["ok"] for c in res.qc_report["cds_checks"])


def test_seq_inspect_audit_construct_detects_all_liabilities() -> None:
    """`audit_construct` detects CDS errors, homopolymers, GC extremes, repeats, Type IIS, and Dam/Dcm."""
    # Construct segments (all balanced except explicit liability zones):
    # [0, 23): CDS with frameshift (23 bp % 3 != 0) & internal BsaI (GGTCTC)
    cds_frameshift = "ATGGCTGGTCTCAAAGGTGAACT"  # 23 bp, contains GGTCTC (BsaI)
    # [23, 47): CDS with premature internal stop TAA
    cds_premature = "ATGGCTTAAGGTGAACTGGTATAA"  # 24 bp, premature TAA at codon 3
    # [47, 55): homopolymer AAAAAAAA (8 bp >= 6)
    homopolymer = "AAAAAAAA"
    # [55, 115): 60 bp low-GC (<25%) AT-rich tract (mixed to avoid >=6 homopolymers)
    low_gc = ("ATATACATAT" * 6)[:60]
    # [115, 175): 60 bp high-GC (>75%) GC-rich tract
    high_gc = ("GCGCGTGCGC" * 6)[:60]
    # [175, 195) & [205, 225): 20 bp direct exact repeat (>= 18 bp)
    rep_direct = "ACGTTGCATGCCATGACTAG"  # 20 bp
    # [235, 255) & [265, 285): 20 bp inverted exact repeat
    rep_inv_arm = "TGCAACTGGTCAGATGCATC"  # 20 bp
    rep_inv_rc = "GATGCATCTGACCAGTTGCA"  # revcomp of rep_inv_arm
    # [285, 293): XbaI overlapping Dam GATC (TCTAGATC)
    dam_xba = "TCTAGATC"
    # [293, 303): padding
    pad = "ACGTACGTAC"

    seq = (
        cds_frameshift
        + cds_premature
        + homopolymer
        + low_gc
        + high_gc
        + rep_direct
        + "ACGTACGTAC"
        + rep_direct
        + "ACGTACGTAC"
        + rep_inv_arm
        + "ACGTACGTAC"
        + rep_inv_rc
        + dam_xba
        + pad
    )
    rec = SequenceRecord.from_sequence(
        seq,
        id="pLiabilities",
        topology="circular",
        features=[
            Feature(id="cds_fs", start=0, end=23, strand=1, type="CDS", label="fs_cds"),
            Feature(id="cds_stop", start=23, end=47, strand=1, type="CDS", label="stop_cds"),
        ],
    )
    rec = rec.model_copy(
        update={
            "current": rec.current.model_copy(
                update={"methylation": {"dam": True, "dcm": False, "cpg": False}}
            )
        }
    )
    res = execute(
        InputModel(record=rec, action="audit_construct"),
        SettingsModel(),
        ActionContext(),
    )
    report = res.qc_report
    assert report is not None
    assert report["status"] == "fail"
    assert 0 <= report["score"] < 100
    assert report["summary_counts"]["error"] >= 2

    issues = report["issues"]
    categories = {i["category"] for i in issues}
    assert "cds_frame" in categories
    assert "homopolymer" in categories
    assert "gc_window" in categories
    assert "repeat" in categories
    assert "type_iis_site" in categories
    assert "methylation" in categories

    bsai_issues = [i for i in issues if i["category"] == "type_iis_site"]
    assert any("BsaI" in i["message"] and i["feature_id"] == "cds_fs" for i in bsai_issues)
    gc_msgs = [i["message"] for i in issues if i["category"] == "gc_window"]
    assert any("low" in m for m in gc_msgs)
    assert any("high" in m for m in gc_msgs)
    rep_msgs = [i["message"] for i in issues if i["category"] == "repeat"]
    assert any("Direct" in m for m in rep_msgs)
    assert any("Inverted" in m for m in rep_msgs)
    meth_issues = [i for i in issues if i["category"] == "methylation"]
    assert any("XbaI" in i["message"] and i["severity"] == "warn" for i in meth_issues)
