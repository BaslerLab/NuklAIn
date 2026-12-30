"""Unit tests for 2, 4, and 8 fragment `soe_pcr` assembly, linkers, frame checks, and gel prediction.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path

from nuklain.history.dag import checkout_state
from nuklain.model import Feature, SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.spec import ActionContext
from nuklain.tools.digest import extract_terminal_ends_from_record
from nuklain.tools.soe_pcr import SPEC, InputModel, SettingsModel, SoeFragmentSpec, execute


def _syn_orf_chunk(seed: int, n_codons: int) -> str:
    codons = ("GCT", "GAA", "CAG", "GTC", "ACC", "CTG", "TTC", "ATC", "GGT", "AAG")
    return "".join(codons[(seed + i) % len(codons)] for i in range(n_codons))


def test_soe_pcr_registry_and_2_4_8_fragment_assemblies(tmp_path: Path) -> None:
    reg = ToolRegistry.discover()
    spec = reg.get("soe_pcr")
    assert spec.manifest.cli_name == "soe-pcr"
    assert spec.manifest.id == SPEC.manifest.id
    assert set(InputModel.model_fields).isdisjoint(set(SettingsModel.model_fields))

    ctx = ActionContext(workspace_root=tmp_path)

    # 2-fragment scarless fusion with (GGGGS)3 linker
    p1 = SequenceRecord.from_sequence(
        "ATG" + _syn_orf_chunk(1, 22),
        id="sfGFP_N",
        topology="linear",
        features=[Feature(id="f1", start=0, end=69, strand=1, type="CDS", label="sfGFP_N")],
    )
    p2 = SequenceRecord.from_sequence(
        _syn_orf_chunk(3, 22) + "TAA",
        id="KanR_C",
        topology="linear",
        features=[Feature(id="f2", start=0, end=69, strand=1, type="CDS", label="KanR_C")],
    )
    out2 = execute(
        InputModel(
            fragments=[
                SoeFragmentSpec(record=p1, linker_id="(GGGGS)3"),
                SoeFragmentSpec(record=p2),
            ],
            order_vendor="Microsynth",
            order_sheet_path=Path("soe_oligos.tsv"),
        ),
        SettingsModel(polymerase="Q5", include_stage1_records=True),
        ctx,
    )
    assert out2.fragment_count == 2
    assert len(out2.primers) == 4
    assert len(out2.stage1_amplicons) == 2
    assert out2.length_bp == 69 + 45 + 69
    assert out2.frame_check_passed is True
    assert len(out2.gel_lanes) == 4  # Ladder + 2 Stage1 + Stage2
    assert out2.order_sheet_path is not None and out2.order_sheet_path.exists()
    assert len(out2.record.history[-1].parents) == 2
    l_end, r_end = extract_terminal_ends_from_record(out2.record)
    assert l_end.phosphorylated is False
    assert r_end.overhang_type == "blunt"
    assert checkout_state(out2.record, out2.record.head_op).sequence_str() == out2.record.sequence_str()

    # 4-fragment assembly
    frags4 = [
        SoeFragmentSpec(sequence=_syn_orf_chunk(k, 25), id=f"frag4_{k}")
        for k in range(4)
    ]
    out4 = execute(InputModel(fragments=frags4), SettingsModel(), ctx)
    assert out4.fragment_count == 4
    assert len(out4.primers) == 8
    assert len(out4.junctions) == 3
    assert len(out4.gel_lanes) == 6

    # 8-fragment assembly
    frags8 = [
        SoeFragmentSpec(sequence=_syn_orf_chunk(k * 2, 20), id=f"frag8_{k}")
        for k in range(8)
    ]
    out8 = execute(InputModel(fragments=frags8), SettingsModel(polymerase="Taq"), ctx)
    assert out8.fragment_count == 8
    assert len(out8.primers) == 16
    assert len(out8.junctions) == 7
    assert len(out8.gel_lanes) == 10
    l8, _ = extract_terminal_ends_from_record(out8.record)
    assert (l8.overhang_type, l8.overhang_seq, l8.phosphorylated) == ("3prime", "A", False)
