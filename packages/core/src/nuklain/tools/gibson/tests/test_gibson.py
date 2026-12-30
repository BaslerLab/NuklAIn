# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Unit tests for the NuklAIn gibson homology assembly tool."""

from __future__ import annotations

from pathlib import Path

import pytest

from nuklain.history.dag import checkout_state
from nuklain.io.dispatch import load_sequence, save_sequence
from nuklain.model import Feature, SequenceRecord
from nuklain.model.intervals import reverse_complement
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import BiologicalFailureError
from nuklain.registry.spec import ActionContext
from nuklain.tools.gibson import (
    SPEC,
    GibsonFragmentSpec,
    InputModel,
    OutputModel,
    SettingsModel,
    execute,
)


def _syn_chunk(seed: int, length: int) -> str:
    """Deterministic pseudorandom ACGT stretch avoiding unintended repeats."""
    bases = "ACGT"
    out: list[str] = []
    state = (seed * 1103515245 + 12345) & 0xFFFFFFFF
    for _ in range(length):
        state = (state * 1664525 + 1013904223) & 0xFFFFFFFF
        out.append(bases[(state >> 16) & 3])
    return "".join(out)


def test_gibson_two_fragment_circular_seamless_no_duplication() -> None:
    ov_a = _syn_chunk(101, 25)
    ov_b = _syn_chunk(202, 24)
    core_1 = _syn_chunk(303, 70)
    core_2 = _syn_chunk(404, 65)

    frag_vec = SequenceRecord.from_sequence(
        ov_b + core_1 + ov_a,
        id="nkl_syn_vec",
        topology="linear",
        features=[
            Feature(id="nkl_syn_ori", start=24, end=60, strand=1, type="rep_origin", label="syn_ori"),
            Feature(id="nkl_syn_junc_f", start=0, end=24, strand=1, type="misc_feature", label="shared_junc"),
        ],
    )
    frag_ins = SequenceRecord.from_sequence(
        ov_a + core_2 + ov_b,
        id="nkl_syn_ins",
        topology="linear",
        features=[
            Feature(id="nkl_syn_cds", start=25, end=70, strand=1, type="CDS", label="syn_gene"),
            Feature(id="nkl_syn_junc_dup", start=len(ov_a + core_2), end=len(ov_a + core_2 + ov_b), strand=1, type="misc_feature", label="shared_junc"),
        ],
    )

    out = execute(
        InputModel(records=[frag_vec, frag_ins]),
        SettingsModel(min_overlap_bp=20, max_overlap_bp=80, circular_output=True),
        ActionContext(),
    )
    assert isinstance(out, OutputModel)
    expected_seq = ov_b + core_1 + ov_a + core_2
    assert out.topology == "circular"
    assert out.length_bp == len(expected_seq)
    assert out.record.sequence_str() == expected_seq
    assert out.overlaps_bp == [25, 24]
    assert out.min_junction_overlap_bp == 24
    assert out.fragment_order == [0, 1]
    assert out.orientations == [1, 1]
    # Shared junction annotation is deduplicated rather than emitted twice.
    shared_feats = [f for f in out.record.current.features if f.label == "shared_junc"]
    assert len(shared_feats) == 1
    assert shared_feats[0].start == 0
    assert shared_feats[0].end == 24
    # Multi-parent history DAG recorded with timestamp_utc=None.
    node = out.record.history[-1]
    assert node.tool == "gibson"
    assert node.timestamp_utc is None
    assert len(node.parents) == 2
    assert set(out.record.ancestors.keys()) == set(node.parents)
    restored = checkout_state(out.record, node.parents[0])
    assert restored.sequence_str() == frag_vec.sequence_str()


def test_gibson_linear_assembly_and_flipped_fragment() -> None:
    ov_12 = _syn_chunk(11, 22)
    ov_23 = _syn_chunk(22, 26)
    c1 = _syn_chunk(33, 45)
    c2 = _syn_chunk(44, 50)
    c3 = _syn_chunk(55, 40)

    f1 = SequenceRecord.from_sequence(c1 + ov_12, id="nkl_syn_lin1", topology="linear")
    f2_fwd = ov_12 + c2 + ov_23
    f2_rc = SequenceRecord.from_sequence(
        reverse_complement(f2_fwd),
        id="nkl_syn_lin2_rc",
        topology="linear",
        features=[Feature(id="nkl_syn_part2", start=26, end=76, strand=-1, type="misc_feature", label="mid_part")],
    )
    f3 = SequenceRecord.from_sequence(ov_23 + c3, id="nkl_syn_lin3", topology="linear")

    out = execute(
        InputModel(records=[f1, f3, f2_rc]),
        SettingsModel(circular_output=False, allow_flip=True, min_overlap_bp=20),
        ActionContext(),
    )
    assert out.topology == "linear"
    assert out.record.sequence_str() == c1 + ov_12 + c2 + ov_23 + c3
    assert out.fragment_order == [0, 2, 1]
    assert out.orientations == [1, -1, 1]
    assert out.overlaps_bp == [22, 26]
    mapped = [f for f in out.record.current.features if f.label == "mid_part"][0]
    assert mapped.strand == 1
    assert out.record.sequence_str()[mapped.start : mapped.end] == c2

    with pytest.raises(BiologicalFailureError, match="NO_GIBSON_ASSEMBLY|" if False else "No valid linear Gibson"):
        execute(
            InputModel(records=[f1, f2_rc, f3]),
            SettingsModel(circular_output=False, allow_flip=False, min_overlap_bp=20),
            ActionContext(),
        )


def test_gibson_design_primers_bridging_and_reamplification() -> None:
    # Two fragments sharing zero native overlap: bridge via Gibson primer homology tails.
    vec_seq = _syn_chunk(701, 120)
    ins_seq = "ATG" + "GCT" * 24 + "TAA"

    vec = SequenceRecord.from_sequence(vec_seq, id="nkl_syn_bridge_vec", topology="circular")
    ins = SequenceRecord.from_sequence(
        ins_seq,
        id="nkl_syn_bridge_ins",
        topology="linear",
        features=[Feature(id="nkl_syn_cds_br", start=0, end=len(ins_seq), strand=1, type="CDS", label="bridge_cds")],
    )

    out = execute(
        InputModel(records=[vec, ins]),
        SettingsModel(
            design_primers=True,
            target_tm=60.0,
            polymerase="Q5",
            min_overlap_bp=20,
            circular_output=True,
            check_frame=True,
            require_frame_ok=True,
        ),
        ActionContext(),
    )
    assert out.bridged_without_native_overlap is True
    assert out.record.sequence_str() == vec_seq + ins_seq
    assert len(out.primers) == 2
    assert len(out.record.current.primers) == 4
    assert out.frame_check_passed is True
    assert len(out.frame_checks) == 1 and out.frame_checks[0].ok is True

    # Verify synthesized PCR amplicons carry exact 20 bp native overlaps and reassemble identically.
    amp_0 = out.primers[0].forward_tail_seq + vec_seq + reverse_complement(out.primers[0].reverse_tail_seq)
    amp_1 = out.primers[1].forward_tail_seq + ins_seq + reverse_complement(out.primers[1].reverse_tail_seq)
    re_out = execute(
        InputModel(records=[SequenceRecord.from_sequence(amp_0, id="amp0", topology="linear"), SequenceRecord.from_sequence(amp_1, id="amp1", topology="linear")]),
        SettingsModel(min_overlap_bp=20, max_overlap_bp=80, circular_output=True),
        ActionContext(),
    )
    doubled = out.record.sequence_str() * 2
    assert re_out.length_bp == out.length_bp
    assert re_out.record.sequence_str() in doubled


def test_gibson_frame_check_detects_broken_cds() -> None:
    ov1 = _syn_chunk(801, 22)
    ov2 = _syn_chunk(802, 22)
    broken_cds = "ATG" + "GCT" * 5 + "TAA" + "GCT" * 5 + "TAA"
    vec = SequenceRecord.from_sequence(ov2 + _syn_chunk(803, 50) + ov1, id="nkl_syn_fv", topology="linear")
    ins = SequenceRecord.from_sequence(
        ov1 + broken_cds + ov2,
        id="nkl_syn_fi",
        topology="linear",
        features=[Feature(id="nkl_syn_badcds", start=22, end=22 + len(broken_cds), strand=1, type="CDS", label="bad_cds")],
    )

    warn_out = execute(
        InputModel(records=[vec, ins]),
        SettingsModel(check_frame=True, require_frame_ok=False, min_overlap_bp=20),
        ActionContext(),
    )
    assert warn_out.frame_check_passed is False
    assert warn_out.frame_checks[0].internal_stop_count == 1
    assert any("Reading-frame validation failed" in w for w in warn_out.warnings)

    with pytest.raises(BiologicalFailureError, match="internal stop codon"):
        execute(
            InputModel(records=[vec, ins]),
            SettingsModel(check_frame=True, require_frame_ok=True, min_overlap_bp=20),
            ActionContext(),
        )


def test_gibson_io_paths_and_contract(tmp_path: Path) -> None:
    ov1 = _syn_chunk(901, 24)
    ov2 = _syn_chunk(902, 24)
    p1 = save_sequence(SequenceRecord.from_sequence(ov2 + _syn_chunk(903, 55) + ov1, id="nkl_syn_p1", topology="linear"), tmp_path / "p1.nkl")
    p2 = save_sequence(SequenceRecord.from_sequence(ov1 + _syn_chunk(904, 45) + ov2, id="nkl_syn_p2", topology="linear"), tmp_path / "p2.nkl")
    out_file = tmp_path / "assembled.nkl"

    out = execute(
        InputModel(input_paths=[p1, p2], output_path=out_file),
        SettingsModel(min_overlap_bp=20),
        ActionContext(workspace_root=tmp_path),
    )
    assert out.output_path == out_file and out_file.exists()
    reloaded = load_sequence(out_file)
    assert reloaded.sequence_str() == out.record.sequence_str()

    assert set(InputModel.model_fields).isdisjoint(set(SettingsModel.model_fields))
    reg = ToolRegistry.discover()
    assert reg.get("gibson").manifest.cli_name == SPEC.manifest.cli_name


def test_gibson_wave6_hairpin_repeats_and_kinetics(tmp_path: Path) -> None:
    """Verify Wave 6 50 C junction hairpin warning, internal repeat detection, and kinetics metadata."""
    hp_ov = "GGGCGCGCCCGGGCGCGCCC"
    rep = "CTGACCGTACGATCGTAG"
    end_ov = "ACGATCGATAGCTAGCATCG"
    f1 = f"{end_ov}AAAACCCCGGGG{rep}TTTT{hp_ov}"
    f2 = f"{hp_ov}CCCCAAAA{rep}GGGG{end_ov}"
    out = execute(
        InputModel(
            fragments=[
                GibsonFragmentSpec(id="p1", sequence=f1, part_kind="gblock"),
                GibsonFragmentSpec(id="p2", sequence=f2, part_kind="ssdna_oligo"),
            ]
        ),
        SettingsModel(min_overlap_bp=20, max_overlap_bp=25),
        ActionContext(workspace_root=tmp_path),
    )
    assert any("hairpin" in w.lower() for w in out.warnings)
    assert any("Homologous repeat collision" in w for w in out.warnings)
    assert out.recommended_kinetics["incubation_min"] == 60
    assert out.recommended_kinetics["ssdna_oligo_bridging"] is True
