"""Unit tests for the `enzyme_info` REBASE commercial enzyme tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

from pathlib import Path

import pytest

from nuklain.model import Feature, SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.spec import ActionContext
from nuklain.tools.enzyme_info import SPEC, InputModel, SettingsModel, execute


def test_enzyme_info_registry_and_lookup(tmp_path: Path) -> None:
    reg = ToolRegistry.discover()
    spec = reg.get("enzyme_info")
    assert spec.manifest.cli_name == "enzyme-info"
    assert spec.manifest.id == SPEC.manifest.id
    assert set(InputModel.model_fields).isdisjoint(set(SettingsModel.model_fields))

    res = execute(
        InputModel(action="lookup", enzymes=["EcoRI", "NdeI", "BsaI", "FokI"]),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
    )
    assert res.catalog_size >= 600
    by_name = {e.name: e for e in res.enzymes}
    assert by_name["EcoRI"].site == "GAATTC"
    assert by_name["NdeI"].min_5prime_flank_bp >= 6
    assert len(by_name["NdeI"].recommended_clamp_seq) >= by_name["NdeI"].min_5prime_flank_bp
    assert by_name["BsaI"].is_type_iis is True
    assert by_name["FokI"].site == "GGATG"


def test_enzyme_info_compatible_ends_isoschizomers_and_cutters(tmp_path: Path) -> None:
    ctx = ActionContext(workspace_root=tmp_path)

    compat = execute(InputModel(action="compatible_ends", enzyme="BamHI"), SettingsModel(), ctx)
    bgl = next(m for m in compat.compatible_matches if m.enzyme == "BglII")
    assert bgl.hybrid_scar == "GGATCT"
    assert bgl.destroys_query_site is True
    assert bgl.destroys_partner_site is True

    isos = execute(InputModel(action="isoschizomers", enzyme="Sau3AI"), SettingsModel(), ctx)
    iso_names = {i.name for i in isos.isoschizomers}
    assert "MboI" in iso_names

    scar_res = execute(InputModel(action="search_motif", scar="GGATCT"), SettingsModel(), ctx)
    assert any("BamHI" in m.enzyme and "BglII" in m.enzyme for m in scar_res.compatible_matches)

    rec = SequenceRecord.from_sequence(
        "AAAAGAATTC" + "A" * 60 + "GGATCC" + "T" * 60,
        id="pSynReporter",
        topology="circular",
        features=[Feature(id="cds1", start=10, end=70, strand=1, type="CDS", label="sfGFP")],
    )
    uniq = execute(
        InputModel(action="unique_cutters", record=rec, outside_cds_only=True),
        SettingsModel(common_only=True),
        ctx,
    )
    uniq_names = {e.name for e in uniq.enzymes}
    assert {"EcoRI", "BamHI"} <= uniq_names

    non_cut = execute(
        InputModel(action="non_cutters", record=rec),
        SettingsModel(common_only=True),
        ctx,
    )
    non_names = {e.name for e in non_cut.enzymes}
    assert "NotI" in non_names
    assert "EcoRI" not in non_names

    flank = execute(
        InputModel(action="flank_check", sequence="CATATG" + "GCT" * 20, topology="linear", enzymes=["NdeI"]),
        SettingsModel(),
        ctx,
    )
    assert len(flank.flank_checks) == 1
    assert flank.flank_checks[0].passed is False

    with pytest.raises(KeyError):
        execute(InputModel(action="lookup", enzyme="NoSuchEnzymeXYZ"), SettingsModel(), ctx)


def test_enzyme_info_motif_fallback_for_cutters(tmp_path: Path) -> None:
    """`non_cutters` and `unique_cutters` accept `motif` as a fallback DNA sequence alias."""
    ctx = ActionContext(workspace_root=tmp_path)
    dna = "AAAAGAATTC" + "T" * 40

    uniq = execute(
        InputModel(action="unique_cutters", motif=dna),
        SettingsModel(common_only=True),
        ctx,
    )
    uniq_names = {e.name for e in uniq.enzymes}
    assert "EcoRI" in uniq_names

    non_cut = execute(
        InputModel(action="non_cutters", motif=dna),
        SettingsModel(common_only=True),
        ctx,
    )
    non_names = {e.name for e in non_cut.enzymes}
    assert "BamHI" in non_names
    assert "EcoRI" not in non_names

    with pytest.raises(ValueError, match="requires at least one construct"):
        execute(InputModel(action="non_cutters", motif="not_a_dna_seq_123!"), SettingsModel(), ctx)
