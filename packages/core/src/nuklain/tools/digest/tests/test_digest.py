"""Unit tests for the `digest` restriction digestion and virtual gel simulation tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from nuklain.io import load_sequence, save_sequence
from nuklain.model import Feature, SequenceRecord
from nuklain.registry.recorder import BiologicalFailureError
from nuklain.registry.spec import ActionContext
from nuklain.tools.digest import (
    SPEC,
    InputModel,
    SettingsModel,
    execute,
    extract_terminal_ends_from_record,
    helling_southern_rf,
    load_enzyme_catalog,
)


def _ctx(ws: Path) -> ActionContext:
    return ActionContext(workspace_root=ws)


def test_digest_spec_and_catalog_completeness(tmp_path: Path) -> None:
    assert SPEC.manifest.id == "digest"
    assert SPEC.manifest.cli_name == "digest"
    assert SPEC.manifest.ui_view == "gel"

    rebase = load_enzyme_catalog("configs/enzymes/rebase_commercial.toml", workspace_root=tmp_path)
    assert len(rebase) >= 45
    required_51 = {
        "EcoRI", "BamHI", "HindIII", "NdeI", "XhoI", "NcoI", "NotI", "SalI", "SpeI",
        "XbaI", "PstI", "KpnI", "SacI", "SmaI", "EcoRV", "PvuII", "DpnI", "BglII",
        "AgeI", "NheI", "MluI", "ApaI", "PacI", "AscI", "SbfI", "AvrII", "ClaI",
        "ScaI", "BsaI", "BbsI", "BsmBI", "Esp3I", "SapI", "PaqCI", "SphI", "XmaI",
        "MfeI", "AflII", "PmeI", "SwaI", "FseI", "DraI", "StuI", "HpaI", "NruI",
        "SacII", "EagI", "BclI", "NsiI", "BsiWI", "BstBI",
    }
    missing = required_51 - set(rebase.keys())
    assert not missing, f"Missing required enzymes: {sorted(missing)}"
    assert rebase["BsaI"].site == "GGTCTC"
    assert (rebase["BsaI"].cut_top, rebase["BsaI"].cut_bottom) == (7, 11)
    assert rebase["BsaI"].is_type_iis is True
    assert rebase["DpnI"].methylation_required == "dam"

    freezer = load_enzyme_catalog("configs/enzymes/lab_freezer_sample.toml", workspace_root=tmp_path)
    assert len(freezer) >= 12
    assert "EcoRI" in freezer
    assert "BsaI" in freezer


def test_workspace_enzyme_catalog_overrides_repo(tmp_path: Path) -> None:
    ws_cfg = tmp_path / "configs" / "enzymes"
    ws_cfg.mkdir(parents=True)
    custom_toml = ws_cfg / "lab_freezer_sample.toml"
    custom_toml.write_text(
        '[enzymes.SynCustom]\nsite = "GCGC"\ncut_top = 1\ncut_bottom = 3\n'
        'overhang_type = "5prime"\ndam_blocked = false\ndcm_blocked = false\n'
        'cpg_blocked = false\nmethylation_required = ""\n',
        encoding="utf-8",
    )
    out = execute(
        InputModel(sequence="AAAAGCGCTTTT", topology="linear", enzymes=["SynCustom"]),
        SettingsModel(enzyme_catalog="configs/enzymes/lab_freezer_sample.toml"),
        _ctx(tmp_path),
    )
    assert out.cut_count == 1
    assert [f.length for f in out.fragments] == [7, 5]


def test_linear_5p_3p_blunt_and_dephosphorylate(tmp_path: Path) -> None:
    # EcoRI (5' AATT), PstI (3' TGCA), SmaI (blunt)
    seq = "AAAA" + "GAATTC" + "CCCCCC" + "CTGCAG" + "GGGGGG" + "CCCGGG" + "TTTT"
    rec = SequenceRecord.from_sequence(seq, id="nkl_syn_mcs", topology="linear")

    out = execute(
        InputModel(record=rec, enzymes=["EcoRI", "PstI", "SmaI"]),
        SettingsModel(sort_by="position", dephosphorylate=True),
        _ctx(tmp_path),
    )
    assert out.cut_count == 3
    assert [f.length for f in out.fragments] == [5, 16, 10, 7]
    assert sum(f.length for f in out.fragments) == len(seq)

    # Fragment 0 right end is EcoRI (5' AATT), phosphorylated=False
    assert out.fragments[0].right_end.overhang_type == "5prime"
    assert out.fragments[0].right_end.overhang_seq == "AATT"
    assert out.fragments[0].right_end.phosphorylated is False
    # Fragment 1 right end is PstI (3' TGCA) -> left_frag.right_end is TGCA, right_frag.left_end is rc(TGCA)=TGCA
    assert out.fragments[1].left_end.overhang_type == "5prime"
    assert out.fragments[1].left_end.overhang_seq == "AATT"
    assert out.fragments[1].right_end.overhang_type == "3prime"
    assert out.fragments[1].right_end.overhang_seq == "TGCA"
    assert out.fragments[2].left_end.overhang_type == "3prime"
    assert out.fragments[2].left_end.overhang_seq == "TGCA"
    assert out.fragments[2].right_end.overhang_type == "blunt"
    assert out.fragments[2].right_end.overhang_seq == ""

    # Verify terminal metadata round-trips from materialized SequenceRecord
    l_rec, r_rec = extract_terminal_ends_from_record(out.fragments[1].record)
    assert (l_rec.overhang_type, l_rec.overhang_seq, l_rec.phosphorylated) == ("5prime", "AATT", False)
    assert (r_rec.overhang_type, r_rec.overhang_seq, r_rec.phosphorylated) == ("3prime", "TGCA", False)
    assert out.fragments[1].record.history[-1].tool == "digest"
    assert rec.current.sha256 in out.fragments[1].record.ancestors


def test_uncut_linear_dephosphorylate_updates_terminal_features(tmp_path: Path) -> None:
    rec = SequenceRecord.from_sequence("AAAACCCCGGGGTTTT", id="nkl_syn_uncut", topology="linear")
    out = execute(
        InputModel(record=rec, enzymes=["EcoRI"]),
        SettingsModel(dephosphorylate=True),
        _ctx(tmp_path),
    )
    assert out.cut_count == 0
    assert len(out.fragments) == 1
    l_end, r_end = extract_terminal_ends_from_record(out.fragments[0].record)
    assert l_end.phosphorylated is False
    assert r_end.phosphorylated is False


def test_type_iis_both_strands_and_no_palindromic_duplication(tmp_path: Path) -> None:
    # BsaI forward: GGTCTC (7, 11) + spacer; reverse: GAGACC (-1 strand)
    fwd_site = "GGTCTCAATGC"  # 6 + 1 + 4 = 11 bases, top cut at 7, bot cut at 11 -> AATG overhang
    rev_site = "GCATTGAGACC"  # GAGACC on + strand = -1 BsaI, cuts 1..5 bases left of GAGACC
    seq = "TTTT" + fwd_site + "CCCCCC" + rev_site + "AAAA"
    out = execute(
        InputModel(sequence=seq, topology="circular", enzymes=["BsaI", "EcoRI"]),
        SettingsModel(sort_by="position"),
        _ctx(tmp_path),
    )
    assert out.cut_count == 2
    assert {c.strand for c in out.cuts} == {1, -1}
    assert sum(f.length for f in out.fragments) == len(seq)

    # Palindromic EcoRI appears once (not duplicated across +1/-1)
    pal = execute(
        InputModel(sequence="AAAAGAATTCTTTT", topology="linear", enzymes=["EcoRI"]),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert pal.cut_count == 1
    assert pal.cuts[0].strand == 1


def test_iupac_sites_and_dam_dcm_cpg_dpni_methylation_rules(tmp_path: Path) -> None:
    # ClaI (ATCGAT) blocked when overlapping Dam GATC -> GATCGAT
    # EcoRII (CCWGG) blocked by Dcm when dcm=True
    # SacII (CCGCGG) blocked by CpG when cpg=True
    # DpnI (GATC) requires Dam methylation -> cuts when dam=True, blocked when dam=False
    seq = "AAAA" + "GATCGAT" + "TTTT" + "CCAGG" + "GGGG" + "CCGCGG" + "CCCC"

    out_dam_on = execute(
        InputModel(sequence=seq, topology="circular", enzymes=["ClaI", "DpnI", "EcoRII", "SacII"]),
        SettingsModel(methylation_state={"dam": True, "dcm": True, "cpg": True}),
        _ctx(tmp_path),
    )
    assert out_dam_on.cut_count == 1
    assert out_dam_on.cuts[0].enzyme == "DpnI"
    blocked_enzymes = {b.enzyme for b in out_dam_on.blocked_sites}
    assert {"ClaI", "EcoRII", "SacII"}.issubset(blocked_enzymes)

    # Now switch host to dam-/dcm-/cpg- (also test record methylation overlay)
    rec = SequenceRecord.from_sequence(
        seq,
        id="nkl_syn_unmeth",
        topology="circular",
    )
    rec.current.methylation = {"dam": False, "dcm": False, "cpg": False}
    out_unmeth = execute(
        InputModel(record=rec, enzymes=["ClaI", "DpnI", "EcoRII", "SacII"]),
        SettingsModel(
            methylation_state={"dam": True, "dcm": True, "cpg": True},
            use_record_methylation=True,
        ),
        _ctx(tmp_path),
    )
    assert out_unmeth.effective_methylation == {"dam": False, "dcm": False, "cpg": False}
    cut_enzymes = {c.enzyme for c in out_unmeth.cuts}
    assert cut_enzymes == {"ClaI", "EcoRII", "SacII"}
    assert [b.enzyme for b in out_unmeth.blocked_sites] == ["DpnI"]


def test_circular_origin_spanning_cut_and_feature_remapping(tmp_path: Path) -> None:
    # EcoRI GAATTC split across origin: ends with GAA, starts with TTC
    # BamHI GGATCC internally at index 10..16
    seq = "TTC" + "AAAAAAA" + "GGATCC" + "BBBBBBBB".replace("B", "C") + "GAA"
    rec = SequenceRecord.from_sequence(
        seq,
        id="nkl_syn_origin",
        topology="circular",
        features=[
            Feature(id="f_marker", start=8, end=20, strand=1, type="misc_feature", label="marker"),
            Feature(id="f_origin", start=22, end=5, strand=1, type="promoter", label="ori_prom"),
        ],
    )
    out = execute(
        InputModel(record=rec, enzymes=["EcoRI", "BamHI"]),
        SettingsModel(sort_by="position", inherit_features=True),
        _ctx(tmp_path),
    )
    assert out.cut_count == 2
    assert sum(f.length for f in out.fragments) == len(seq)
    # Wrapping fragment spans from BamHI cut to EcoRI cut across position 0
    wrap_frags = [f for f in out.fragments if f.wraps_origin]
    assert len(wrap_frags) == 1
    assert any(feat.label == "ori_prom" for feat in wrap_frags[0].record.current.features)


def test_helling_southern_gel_rf_ladder_and_file_exports(tmp_path: Path) -> None:
    rf_small = helling_southern_rf(400, gel_percent=1.0)
    rf_large = helling_southern_rf(4000, gel_percent=1.0)
    assert 0.04 <= rf_large < rf_small <= 0.96

    # Higher agarose concentration retards larger DNA more noticeably
    assert helling_southern_rf(3000, gel_percent=2.0) < helling_southern_rf(3000, gel_percent=0.7)

    seq = "AAAA" + "GAATTC" + ("C" * 500) + "GGATCC" + ("T" * 1200) + "GAATTC" + "GGGG"
    out_dir = tmp_path / "frags"
    summary_json = tmp_path / "gel.json"
    out = execute(
        InputModel(
            sequence=seq,
            topology="circular",
            enzymes=["EcoRI", "BamHI"],
            output_dir=out_dir,
            output_path=summary_json,
        ),
        SettingsModel(gel_percent=1.2, ladder="1kb_plus", sort_by="size"),
        _ctx(tmp_path),
    )
    assert out.cut_count == 3
    assert len(out.gel_bands) == 3
    # Larger fragments have strictly lower Rf (migrate slower)
    rfs = [b.rf for b in out.gel_bands]
    assert rfs == sorted(rfs)
    assert len(out.gel_lanes) == 2
    assert len(out.output_paths) == 3
    loaded_frag = load_sequence(out.output_paths[0])
    assert loaded_frag.current.length == out.fragments[0].length
    saved_json = json.loads(summary_json.read_text(encoding="utf-8"))
    assert len(saved_json["gel_lanes"]) == 2


def test_digest_error_conditions(tmp_path: Path) -> None:
    with pytest.raises((BiologicalFailureError, ValueError, KeyError)):
        execute(
            InputModel(sequence="AAAAGAATTCTTTT", topology="linear", enzymes=["NoSuchEnzyme999"]),
            SettingsModel(),
            _ctx(tmp_path),
        )

    # Save invalid topology / missing record
    with pytest.raises((BiologicalFailureError, ValueError)):
        execute(
            InputModel(enzymes=["EcoRI"]),
            SettingsModel(),
            _ctx(tmp_path),
        )

    # Save sequence via .nkl input_path works cleanly too
    rec_path = save_sequence(
        SequenceRecord.from_sequence("AAAAGAATTCTTTT", id="nkl_syn_file", topology="linear"),
        tmp_path / "in.nkl",
    )
    ok = execute(
        InputModel(input_path=rec_path, enzymes=["EcoRI"]),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert ok.cut_count == 1


def test_digest_suggest_diagnostic_and_linear_flank_warning(tmp_path: Path) -> None:
    """Verify Wave 6 linear min_5prime_flank_bp warning and diagnostic digest planner."""
    lin = SequenceRecord.from_sequence("ATCATATGGGGCCCGAATTCGGGG", id="syn_amp", topology="linear")
    warn_out = execute(InputModel(record=lin, enzymes=["NdeI"]), SettingsModel(), _ctx(tmp_path))
    assert any("min_5prime_flank_bp=7" in w for w in warn_out.warnings)

    parent = SequenceRecord.from_sequence("A" * 300 + "GAATTC" + "C" * 300 + "GGATCC" + "G" * 300, id="par", topology="circular")
    clone = SequenceRecord.from_sequence("A" * 300 + "GAATTC" + "T" * 200 + "CTCGAG" + "T" * 200 + "C" * 300 + "GGATCC" + "G" * 300, id="pos", topology="circular")
    diag = execute(
        InputModel(
            record=clone,
            action="suggest_diagnostic",
            parental_records=[parent],
            enzymes=["EcoRI", "BamHI", "XhoI"],
            min_band_bp=150,
            top_n=3,
        ),
        SettingsModel(),
        _ctx(tmp_path),
    )
    assert diag.diagnostic_suggestions
    assert diag.diagnostic_suggestions[0].min_delta_vs_controls_bp > 0
