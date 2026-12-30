# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Unit tests for the ``protein_props`` tool."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from nuklain.io.dispatch import save_sequence
from nuklain.model.intervals import reverse_complement
from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.registry.loader import get_default_registry
from nuklain.registry.spec import ActionContext
from nuklain.tools.protein_props.properties import compute_net_charge
from nuklain.tools.protein_props.schema import InputModel, SettingsModel
from nuklain.tools.protein_props.tool import SPEC, execute


def _ctx(tmp_path: Path) -> ActionContext:
    return ActionContext(workspace_root=tmp_path, surface="python")


# Bovine/Human mature Ubiquitin (76 aa, P0CG47 1..76)
UBIQUITIN_SEQ = (
    "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"
)

# Mature Hen Egg White Lysozyme (129 aa, P00698 19..147)
LYSOZYME_MATURE = (
    "KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLC"
    "NIPCSALLSSDITASVNCAKKIVSDGNGMNAWVAWRNRCKGTDVQAWIRGCRL"
)
LYSOZYME_PRECURSOR = "MRSLLILVLCFLPLAALG" + LYSOZYME_MATURE


def test_registry_discovers_protein_props_spec() -> None:
    reg = get_default_registry()
    spec = reg.get("protein_props")
    assert spec.manifest.id == "protein_props"
    assert spec.manifest.cli_name == "protein"
    assert spec.manifest.ui_view == "table"
    assert SPEC.manifest.id == "protein_props"


def test_expasy_protparam_ubiquitin_and_lysozyme_reference(tmp_path: Path) -> None:
    ubq = execute(
        InputModel(sequence=UBIQUITIN_SEQ),
        SettingsModel(ph=7.0, proteases=["Trypsin"]),
        _ctx(tmp_path),
    )
    assert ubq.length_aa == 76
    assert abs(ubq.mw_avg_da - 8564.84) <= 0.01
    assert abs(ubq.mw_mono_da - 8559.6167) <= 0.01
    assert abs(ubq.pi - 6.56) <= 0.02
    assert ubq.eps_reduced == 1490.0
    assert ubq.eps_cystine == 1490.0
    assert abs(ubq.abs_0_1_pct_reduced - 0.174) <= 0.002

    lys = execute(
        InputModel(sequence=LYSOZYME_MATURE),
        SettingsModel(ph=7.0, proteases=["Trypsin"]),
        _ctx(tmp_path),
    )
    assert lys.length_aa == 129
    assert abs(lys.mw_avg_da - 14313.14) <= 0.01
    assert abs(lys.mw_mono_da - 14303.8774) <= 0.01
    assert abs(lys.pi - 9.32) <= 0.02
    assert lys.eps_reduced == 37470.0
    assert lys.eps_cystine == 37970.0
    assert abs(lys.abs_0_1_pct_cystine - 2.653) <= 0.002
    assert abs(lys.abs_0_1_pct_reduced - 2.618) <= 0.002


def test_extreme_pi_no_biopython_clamping(tmp_path: Path) -> None:
    acidic = execute(
        InputModel(sequence="DDDDD"),
        SettingsModel(proteases=[]),
        _ctx(tmp_path),
    )
    assert acidic.pi < 3.6
    assert abs(compute_net_charge("DDDDD", acidic.pi)) < 1e-4

    basic = execute(
        InputModel(sequence="RRRRR"),
        SettingsModel(proteases=[]),
        _ctx(tmp_path),
    )
    assert basic.pi > 12.2
    assert abs(compute_net_charge("RRRRR", basic.pi)) < 1e-4


def test_protease_cleavage_sites_and_fragment_masses(tmp_path: Path) -> None:
    # Construct multi-tag synthetic fusion peptide:
    # MAAA + ENLYFQ|G + SSS + LEVLFQ|GP + TTT + LVPR|GS + VVV + IEGR|WWW
    # Lengths: 4 + 7(cut@6) + 3 + 8(cut@6) + 3 + 6(cut@4) + 3 + 4(cut@4) + 3
    seq = "MAAA" + "ENLYFQG" + "SSS" + "LEVLFQGP" + "TTT" + "LVPRGS" + "VVV" + "IEGR" + "WWW"
    out = execute(
        InputModel(sequence=seq),
        SettingsModel(proteases=["TEV", "3C", "Thrombin", "Xa", "AspN", "Chymotrypsin", "GluC"]),
        _ctx(tmp_path),
    )
    by_prot = {d.protease: d for d in out.protease_digests}
    assert by_prot["TEV"].cut_offsets_0 == [10]
    assert by_prot["TEV"].cut_offsets_1 == [11]
    assert [f.sequence for f in by_prot["TEV"].fragments] == [
        "MAAAENLYFQ",
        seq[10:],
    ]

    assert by_prot["3C"].cut_offsets_0 == [20]
    assert by_prot["Thrombin"].cut_offsets_0 == [29]
    assert by_prot["Xa"].cut_offsets_0 == [38]

    # Single hydrolysis adds one H2O per new bond break:
    h2o_avg = 18.01528
    h2o_mono = 18.01056468403
    frags = out.combined_fragments
    sum_avg = sum(f.mw_avg_da for f in frags)
    sum_mono = sum(f.mw_mono_da for f in frags)
    assert abs((sum_avg - (len(frags) - 1) * h2o_avg) - out.mw_avg_da) < 0.01
    assert abs((sum_mono - (len(frags) - 1) * h2o_mono) - out.mw_mono_da) < 0.001


def test_dna_cds_and_protein_interval_extraction(tmp_path: Path) -> None:
    # Extract mature Lysozyme from precursor via interval start=18, end=147
    mature_from_interval = execute(
        InputModel(sequence=LYSOZYME_PRECURSOR, molecule="PROTEIN", start=18, end=147),
        SettingsModel(proteases=[]),
        _ctx(tmp_path),
    )
    assert mature_from_interval.protein_sequence == LYSOZYME_MATURE
    assert mature_from_interval.translated_from_dna is False

    # Circular DNA record with -1 strand origin-spanning CDS translating to MAK
    fwd_circle = "AAATGACCCGATGGCT"  # [10, 6) = ATGGCTAAATGA
    rev_circle = reverse_complement(fwd_circle)
    rec = SequenceRecord.from_sequence(
        rev_circle,
        id="nkl_syn_cds_prot",
        topology="circular",
        features=[
            Feature(
                id="cds_rev",
                type="CDS",
                label="rev_cds",
                start=10,
                end=6,
                strand=-1,
            )
        ],
    )
    from_cds = execute(
        InputModel(record=rec, cds_feature_id="cds_rev"),
        SettingsModel(genetic_code=11, proteases=["Trypsin"]),
        _ctx(tmp_path),
    )
    assert from_cds.translated_from_dna is True
    assert from_cds.protein_sequence == "MAK"
    assert from_cds.cleavage_sites == []  # K is C-terminal, no internal bond after K

    # Invalid protease or strand=-1 on protein raises cleanly
    with pytest.raises(ValueError, match="Unsupported protease"):
        execute(
            InputModel(sequence="MAK"),
            SettingsModel(proteases=["UnknownProtease"]),
            _ctx(tmp_path),
        )
    with pytest.raises(ValueError, match="strand=-1"):
        execute(
            InputModel(sequence="MAK", molecule="PROTEIN", strand=-1),
            SettingsModel(),
            _ctx(tmp_path),
        )


def test_file_io_and_json_tsv_export(tmp_path: Path) -> None:
    rec = SequenceRecord.from_sequence(
        UBIQUITIN_SEQ,
        id="nkl_syn_ubq",
        molecule="PROTEIN",
        topology="linear",
    )
    in_nkl = tmp_path / "ubq.nkl"
    save_sequence(rec, in_nkl)

    out_json = tmp_path / "ubq_props.json"
    out = execute(
        InputModel(input_path=in_nkl, output_path=out_json),
        SettingsModel(ph=7.4),
        _ctx(tmp_path),
    )
    assert out.output_path == out_json
    loaded_json = json.loads(out_json.read_text(encoding="utf-8"))
    assert loaded_json["length_aa"] == 76
    assert abs(loaded_json["mw_avg_da"] - 8564.84) <= 0.01

    out_tsv = tmp_path / "ubq_props.tsv"
    execute(
        InputModel(input_path=in_nkl, output_path=out_tsv),
        SettingsModel(ph=7.4),
        _ctx(tmp_path),
    )
    tsv_text = out_tsv.read_text(encoding="utf-8")
    assert "mw_avg_da\t" in tsv_text
    assert "stability\tstable" in tsv_text
