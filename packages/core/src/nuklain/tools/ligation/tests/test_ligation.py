"""Unit tests for the `ligation` sticky-end, blunt, and Klenow DNA assembly tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path

import pytest

from nuklain.history.dag import checkout_state
from nuklain.io import load_sequence, save_sequence
from nuklain.model import Feature, SequenceRecord, reverse_complement
from nuklain.registry.recorder import BiologicalFailureError
from nuklain.registry.spec import ActionContext
from nuklain.tools.digest import (
    InputModel as DigestInput,
)
from nuklain.tools.digest import (
    SettingsModel as DigestSettings,
)
from nuklain.tools.digest import (
    TerminalEnd,
)
from nuklain.tools.digest import (
    execute as run_digest,
)
from nuklain.tools.ligation import (
    SPEC,
    InputModel,
    LigationFragmentSpec,
    SettingsModel,
    ends_compatible,
    execute,
)


def _ctx(ws: Path) -> ActionContext:
    return ActionContext(workspace_root=ws)


def _same_circular_seq(a: str, b: str) -> bool:
    if len(a) != len(b):
        return False
    return b in (a + a)


def test_ligation_spec_and_ends_compatible_helper() -> None:
    assert SPEC.manifest.id == "ligation"
    assert SPEC.manifest.cli_name == "ligate"
    assert SPEC.manifest.ui_view == "sequence_edit"

    s = SettingsModel(allow_blunt=True)
    assert ends_compatible(
        TerminalEnd(overhang_type="5prime", overhang_seq="AATT"),
        TerminalEnd(overhang_type="5prime", overhang_seq="AATT"),
        s,
    )[0] is True
    assert ends_compatible(
        TerminalEnd(overhang_type="5prime", overhang_seq="AATG"),
        TerminalEnd(overhang_type="5prime", overhang_seq="CATT"),
        s,
    )[0] is True
    assert ends_compatible(
        TerminalEnd(overhang_type="5prime", overhang_seq="AATT"),
        TerminalEnd(overhang_type="3prime", overhang_seq="AATT"),
        s,
    )[0] is False


def test_digest_to_ligation_circular_5p_and_3p_round_trip(tmp_path: Path) -> None:
    # Plasmid cut by EcoRI (5' AATT) and PstI (3' TGCA)
    seq = "AAAA" + "GAATTC" + "CCCCCCCCCC" + "CTGCAG" + "TTTTTTTTTT" + "GGGG"
    rec = SequenceRecord.from_sequence(
        seq,
        id="nkl_syn_vector",
        topology="circular",
        features=[
            Feature(id="f_amp", start=2, end=30, strand=1, type="CDS", label="marker_split"),
        ],
    )
    dig = run_digest(
        DigestInput(record=rec, enzymes=["EcoRI", "PstI"]),
        DigestSettings(sort_by="position"),
        _ctx(tmp_path),
    )
    assert dig.cut_count == 2
    assert len(dig.fragments) == 2

    lig = execute(
        InputModel(
            records=[frag.record for frag in dig.fragments],
            product_id="nkl_syn_rejoined",
        ),
        SettingsModel(circular_only=True, allow_blunt=False),
        _ctx(tmp_path),
    )
    assert lig.topology == "circular"
    assert lig.length == len(seq)
    assert _same_circular_seq(lig.record.sequence_str(), seq)
    assert len(lig.junctions) == 2
    assert {j.overhang_type for j in lig.junctions} == {"5prime", "3prime"}

    # Split feature across EcoRI/PstI junctions merges cleanly when intact in circular construct
    merged = [f for f in lig.record.current.features if f.label == "marker_split"]
    assert merged
    # Verify multi-parent DAG & secondary ancestor recovery via checkout_state
    node = lig.record.history[-1]
    assert node.tool == "ligation"
    assert len(node.parents) == 2
    for p_id in node.parents:
        checked = checkout_state(lig.record, p_id)
        assert checked.sequence_str() in {f.sequence for f in dig.fragments} or checked.sequence_str() in {
            reverse_complement(f.sequence) for f in dig.fragments
        }


def test_polarity_mismatch_rejected(tmp_path: Path) -> None:
    f1 = LigationFragmentSpec(
        id="f1",
        sequence="AAAA" + "CCCCCCCC",
        left_end=TerminalEnd(overhang_type="5prime", overhang_seq="AATT"),
        right_end=TerminalEnd(overhang_type="3prime", overhang_seq="AATT"),
    )
    f2 = LigationFragmentSpec(
        id="f2",
        sequence="TTTT" + "GGGGGGGG",
        left_end=TerminalEnd(overhang_type="5prime", overhang_seq="AATT"),
        right_end=TerminalEnd(overhang_type="5prime", overhang_seq="AATT"),
    )
    with pytest.raises(BiologicalFailureError):
        execute(
            InputModel(fragments=[f1, f2]),
            SettingsModel(circular_only=True, allow_blunt=False),
            _ctx(tmp_path),
        )


def test_golden_gate_shuffled_and_inverted_assembly_with_flip(tmp_path: Path) -> None:
    # Assemble 3 non-palindromic BsaI fragments into a designed plasmid
    # Construct: [AATG + "CCCCCCCCCC" + GCTT] + [GCTT + "TTTTTTTTTT" + CCAG] + [CCAG + "GGGGGGGGGG" + AATG]
    part_a = "GGTCTCA" + "AATG" + "CCCCCCCCCC" + "GCTT" + "TGAGACC"
    part_b = "GGTCTCA" + "GCTT" + "TTTTTTTTTT" + "CCAG" + "TGAGACC"
    part_c = "GGTCTCA" + "CCAG" + "GGGGGGGGGG" + "AATG" + "TGAGACC"

    dig_a = run_digest(DigestInput(sequence=part_a, topology="linear", enzymes=["BsaI"]), DigestSettings(), _ctx(tmp_path))
    dig_b = run_digest(DigestInput(sequence=part_b, topology="linear", enzymes=["BsaI"]), DigestSettings(), _ctx(tmp_path))
    dig_c = run_digest(DigestInput(sequence=part_c, topology="linear", enzymes=["BsaI"]), DigestSettings(), _ctx(tmp_path))

    # Extract core insert fragment (has BsaI on both ends)
    frag_a = next(f for f in dig_a.fragments if f.left_enzyme == "BsaI" and f.right_enzyme == "BsaI")
    frag_b = next(f for f in dig_b.fragments if f.left_enzyme == "BsaI" and f.right_enzyme == "BsaI")
    frag_c = next(f for f in dig_c.fragments if f.left_enzyme == "BsaI" and f.right_enzyme == "BsaI")

    # Shuffle order [A, C_inverted, B] using the physical 180-degree inverted duplex of part_c
    dig_c_inv = run_digest(
        DigestInput(sequence=reverse_complement(part_c), topology="linear", enzymes=["BsaI"]),
        DigestSettings(),
        _ctx(tmp_path),
    )
    frag_c_inv = next(f for f in dig_c_inv.fragments if f.left_enzyme == "BsaI" and f.right_enzyme == "BsaI")
    c_inv_spec = LigationFragmentSpec(id="frag_c_inv", record=frag_c_inv.record)
    lig = execute(
        InputModel(
            fragments=[
                LigationFragmentSpec(id="frag_a", record=frag_a.record),
                c_inv_spec,
                LigationFragmentSpec(id="frag_b", record=frag_b.record),
            ]
        ),
        SettingsModel(circular_only=True, allow_blunt=False, allow_flip=True),
        _ctx(tmp_path),
    )
    assert lig.topology == "circular"
    assert lig.fragment_count == 3
    assert any(p.id == "frag_c_inv" and p.orientation == -1 for p in lig.placements)
    expected_ring = frag_a.sequence + frag_b.sequence + frag_c.sequence
    assert _same_circular_seq(lig.record.sequence_str(), expected_ring)

    # Disabling flip fails when inverted fragment cannot close forward
    with pytest.raises(BiologicalFailureError):
        execute(
            InputModel(
                fragments=[
                    LigationFragmentSpec(id="frag_a", record=frag_a.record),
                    c_inv_spec,
                    LigationFragmentSpec(id="frag_b", record=frag_b.record),
                ]
            ),
            SettingsModel(circular_only=True, allow_blunt=False, allow_flip=False),
            _ctx(tmp_path),
        )


def test_phosphate_cip_nicked_and_blunt_rules(tmp_path: Path) -> None:
    # CIP-dephosphorylated vector (5' EcoRI ends, phosphorylated=False) + phosphorylated EcoRI insert
    vec = LigationFragmentSpec(
        id="vec_cip",
        sequence="AATTCCCCCCCCCCCC",
        left_end=TerminalEnd(overhang_type="5prime", overhang_seq="AATT", phosphorylated=False),
        right_end=TerminalEnd(overhang_type="5prime", overhang_seq="AATT", phosphorylated=False),
    )
    ins = LigationFragmentSpec(
        id="ins_phos",
        sequence="AATTGGGGGGGGGG",
        left_end=TerminalEnd(overhang_type="5prime", overhang_seq="AATT", phosphorylated=True),
        right_end=TerminalEnd(overhang_type="5prime", overhang_seq="AATT", phosphorylated=True),
    )
    ok_nick = execute(
        InputModel(fragments=[vec, ins]),
        SettingsModel(circular_only=True, allow_nicked_ligation=True),
        _ctx(tmp_path),
    )
    assert all(j.nicked for j in ok_nick.junctions)
    assert any("nick" in w.lower() for w in ok_nick.warnings)

    with pytest.raises(BiologicalFailureError):
        execute(
            InputModel(fragments=[vec, ins]),
            SettingsModel(circular_only=True, allow_nicked_ligation=False),
            _ctx(tmp_path),
        )

    # Both fragments unphosphorylated fails under require_5_phosphate=True
    ins_unphos = LigationFragmentSpec(
        id="ins_unphos",
        sequence="AATTGGGGGGGGGG",
        left_end=TerminalEnd(overhang_type="5prime", overhang_seq="AATT", phosphorylated=False),
        right_end=TerminalEnd(overhang_type="5prime", overhang_seq="AATT", phosphorylated=False),
    )
    with pytest.raises(BiologicalFailureError):
        execute(
            InputModel(fragments=[vec, ins_unphos]),
            SettingsModel(circular_only=True, require_5_phosphate=True),
            _ctx(tmp_path),
        )

    # Blunt ligation toggles cleanly via allow_blunt
    b1 = LigationFragmentSpec(
        id="b1",
        sequence="AAAACCCC",
        left_end=TerminalEnd(overhang_type="blunt"),
        right_end=TerminalEnd(overhang_type="blunt"),
    )
    b2 = LigationFragmentSpec(
        id="b2",
        sequence="GGGGTTTT",
        left_end=TerminalEnd(overhang_type="blunt"),
        right_end=TerminalEnd(overhang_type="blunt"),
    )
    ok_blunt = execute(InputModel(fragments=[b1, b2]), SettingsModel(allow_blunt=True), _ctx(tmp_path))
    assert ok_blunt.topology == "circular"
    assert ok_blunt.length == 16
    with pytest.raises(BiologicalFailureError):
        execute(InputModel(fragments=[b1, b2]), SettingsModel(allow_blunt=False), _ctx(tmp_path))


def test_klenow_fill_in_and_3_prime_chewback_and_linear_output(tmp_path: Path) -> None:
    # Frag A: left blunt, right EcoRI 5' AATT overhang -> Klenow fills +4 nt (AATT -> right end gains AATT?
    # Wait: top strand ends right before EcoRI AATT? In digested EcoRI fragment, 5' AATT on right_end has top strand shorter by 4,
    # so Klenow extends top strand by rc(AATT)=AATT (+4 bp)!
    # Frag B: left PstI 3' TGCA overhang, right blunt -> Klenow chews back 3' bottom strand on left end (no change to top strand),
    # and if PstI 3' TGCA is on right_end, chews back 4 nt from top strand!
    frag_a = LigationFragmentSpec(
        id="klenow_5p",
        sequence="CCCCCCCCCC",  # 10 bp
        left_end=TerminalEnd(overhang_type="blunt", phosphorylated=True),
        right_end=TerminalEnd(overhang_type="5prime", overhang_seq="AATT", phosphorylated=True),
    )
    frag_b = LigationFragmentSpec(
        id="klenow_3p",
        sequence="TGCATTTTTT",  # 10 bp with 3' overhang on right or left
        left_end=TerminalEnd(overhang_type="3prime", overhang_seq="TGCA", phosphorylated=True),
        right_end=TerminalEnd(overhang_type="3prime", overhang_seq="GGCC", phosphorylated=True),
    )
    lig_lin = execute(
        InputModel(fragments=[frag_a, frag_b], output_path=tmp_path / "klenow.nkl"),
        SettingsModel(allow_klenow_fill=True, circular_only=False, allow_blunt=True),
        _ctx(tmp_path),
    )
    # circular closure also works once Klenow blunts both ends! Wait: both ends become blunt,
    # so with allow_blunt=True, natural ring closure forms a 20 bp circular plasmid unless circular_only vs linear ends differ.
    # Test explicit circular=False non-blunt linear assembly separately too:
    assert lig_lin.junctions[0].klenow_treated is True
    assert lig_lin.junctions[0].overhang_type == "blunt"
    # Frag A gained +4 bp (AATT), Frag B lost -4 bp (right 3' chewback GGCC) -> 14 + 6 = 20 bp
    assert lig_lin.length == 20
    loaded = load_sequence(tmp_path / "klenow.nkl")
    assert loaded.current.length == 20

    # Linear concatenation when outer termini are incompatible and circular_only=False
    lin1 = LigationFragmentSpec(
        id="lin1",
        sequence="AAAACCCC",
        left_end=TerminalEnd(overhang_type="5prime", overhang_seq="GGGG"),
        right_end=TerminalEnd(overhang_type="5prime", overhang_seq="AATT"),
    )
    lin2_nc = LigationFragmentSpec(
        id="lin2_nc",
        sequence="AATTGGGG",
        left_end=TerminalEnd(overhang_type="5prime", overhang_seq="AATT"),
        right_end=TerminalEnd(overhang_type="5prime", overhang_seq="TTTT"),
    )
    lin_out = execute(
        InputModel(fragments=[lin1, lin2_nc]),
        SettingsModel(circular_only=False, allow_blunt=False),
        _ctx(tmp_path),
    )
    assert lin_out.topology == "linear"
    assert lin_out.left_end is not None and lin_out.left_end.overhang_seq == "GGGG"
    assert lin_out.right_end is not None and lin_out.right_end.overhang_seq == "TTTT"

    # Loading fragments from saved .nkl files via input_paths works seamlessly
    p1 = save_sequence(SequenceRecord.from_sequence("AAAACCCC", id="file_a", topology="linear"), tmp_path / "a.nkl")
    p2 = save_sequence(SequenceRecord.from_sequence("GGGGTTTT", id="file_b", topology="linear"), tmp_path / "b.nkl")
    from_files = execute(
        InputModel(input_paths=[p1, p2]),
        SettingsModel(allow_blunt=True),
        _ctx(tmp_path),
    )
    assert from_files.length == 16


def test_ligation_wave6_hybrid_scar_and_unphos_diagnostic(tmp_path: Path) -> None:
    """Verify Wave 6 hybrid scar warning (BamHI + BglII) and 5'-OH PNK/rSAP remediation message."""
    vec = SequenceRecord.from_sequence("AAAAGAATTCCCCCCCCGGATCCAATTTT" + "T" * 40, id="v", topology="circular")
    ins = SequenceRecord.from_sequence("TTTTGAATTCTTTTTAGATCTGCGCGCGC" + "A" * 40, id="i", topology="circular")
    vd = run_digest(DigestInput(record=vec, enzymes=["EcoRI", "BamHI"]), DigestSettings(), _ctx(tmp_path))
    idg = run_digest(DigestInput(record=ins, enzymes=["EcoRI", "BglII"]), DigestSettings(), _ctx(tmp_path))
    vp = next(f.record for f in vd.fragments if {f.left_end.enzyme, f.right_end.enzyme} == {"EcoRI", "BamHI"})
    ip = next(f.record for f in idg.fragments if {f.left_end.enzyme, f.right_end.enzyme} == {"EcoRI", "BglII"})
    lig = execute(
        InputModel(records=[vp, ip]),
        SettingsModel(circular_only=True, allow_blunt=False),
        _ctx(tmp_path),
    )
    assert any("Hybrid compatible-end scar" in w for w in lig.warnings)

    unphos_end = TerminalEnd(overhang_type="blunt", overhang_seq="", phosphorylated=False)
    blunt_a = SequenceRecord.from_sequence("AAAAATTTT", id="a", topology="linear")
    blunt_b = SequenceRecord.from_sequence("CCCCGGGGG", id="b", topology="linear")
    with pytest.raises(BiologicalFailureError, match="T4 PNK"):
        execute(
            InputModel(
                fragments=[
                    LigationFragmentSpec(record=blunt_a, left_end=unphos_end, right_end=unphos_end),
                    LigationFragmentSpec(record=blunt_b, left_end=unphos_end, right_end=unphos_end),
                ]
            ),
            SettingsModel(allow_blunt=True),
            _ctx(tmp_path),
        )

    # Convenience `phosphorylated=False|True` on `LigationFragmentSpec(record=...)` must be preserved
    spec_unphos = LigationFragmentSpec(record=blunt_a, phosphorylated=False)
    assert spec_unphos.phosphorylated is False
    with pytest.raises(BiologicalFailureError, match="5'-OH"):
        execute(
            InputModel(
                fragments=[
                    spec_unphos,
                    LigationFragmentSpec(record=blunt_b, phosphorylated=False),
                ]
            ),
            SettingsModel(allow_blunt=True),
            _ctx(tmp_path),
        )
    phos_ok = execute(
        InputModel(
            fragments=[
                spec_unphos,
                LigationFragmentSpec(record=blunt_b, phosphorylated=True),
            ]
        ),
        SettingsModel(allow_blunt=True),
        _ctx(tmp_path),
    )
    assert any(j.nicked for j in phos_ok.junctions)
