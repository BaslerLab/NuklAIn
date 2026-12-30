"""Offline and MockTransport unit tests for the `connectors` (`fetch`) tool.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import httpx
import pytest

from nuklain.registry import ActionContext
from nuklain.tools.connectors import InputModel, SettingsModel, execute, use_http_transport


def test_connectors_offline_genbank_and_output_save(tmp_path: Path) -> None:
    fixture = Path("tests/fixtures/origin_spanning.gb")
    out = execute(
        InputModel(
            action="fetch",
            provider="ncbi",
            accession="SYN_ORIGIN",
            offline_fixture=fixture,
            output_path=Path("saved_origin.nkl"),
        ),
        SettingsModel(use_cache=True),
        ActionContext(workspace_root=tmp_path),
    )

    assert out.provider == "ncbi"
    assert out.record is not None
    assert out.record.topology == "circular"
    assert out.record.current.length > 0
    assert out.cache_key.startswith("sha256:")
    assert out.cache_path.is_file()
    assert out.output_path == tmp_path / "saved_origin.nkl"
    assert out.output_path.is_file()


def test_connectors_offline_uniprot_json_and_pdb_crossrefs(tmp_path: Path) -> None:
    fixture = tmp_path / "nkl_syn_prot.json"
    fixture.write_text(
        json.dumps(
            {
                "primaryAccession": "Q9SYN01",
                "uniProtkbId": "SYNP_ECOLI",
                "proteinDescription": {
                    "recommendedName": {"fullName": {"value": "Synthetic reporter enzyme"}}
                },
                "organism": {"scientificName": "Escherichia coli"},
                "sequence": {"value": "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLK"},
                "features": [
                    {
                        "type": "Domain",
                        "description": "Reporter core",
                        "location": {"start": {"value": 2}, "end": {"value": 20}},
                    }
                ],
                "uniProtKBCrossReferences": [
                    {
                        "database": "PDB",
                        "id": "9SYN",
                        "properties": [{"key": "Chains", "value": "A/B=1-45"}],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )

    out = execute(
        InputModel(action="fetch", provider="uniprot", accession="Q9SYN01", offline_fixture=fixture),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
    )

    assert out.record is not None
    assert out.record.id == "Q9SYN01"
    assert out.record.molecule == "PROTEIN"
    assert out.record.topology == "linear"
    assert len(out.record.current.features) == 1
    assert out.record.current.features[0].start == 1
    assert out.record.current.features[0].end == 20
    assert len(out.structures_3d) == 2
    assert {ref.chain for ref in out.structures_3d} == {"A", "B"}
    assert all(ref.source == "pdb:9SYN" for ref in out.structures_3d)
    assert out.record.current.structures_3d == out.structures_3d


def test_connectors_offline_mmcif_entity_and_atom_fallback(tmp_path: Path) -> None:
    mmcif_entity = tmp_path / "9SYN.cif"
    mmcif_entity.write_text(
        """data_9SYN
_entry.id 9SYN
_struct.title 'Synthetic dimeric reporter complex'
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_seq_one_letter_code_can 'MVLSPADKTNVKAAWGKVGA'
_entity_poly.pdbx_strand_id A,B
""",
        encoding="utf-8",
    )

    out = execute(
        InputModel(action="fetch", provider="rcsb_pdb", accession="9SYN", offline_fixture=mmcif_entity),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
    )
    assert out.record is not None
    assert out.record.sequence_str() == "MVLSPADKTNVKAAWGKVGA"
    assert out.record.molecule == "PROTEIN"
    assert [ref.chain for ref in out.structures_3d] == ["A", "B"]
    assert all(ref.source == "pdb:9SYN" for ref in out.structures_3d)

    # Fallback: minimal _atom_site-only mmCIF without _entity_poly
    mmcif_atoms = tmp_path / "9ATM.cif"
    mmcif_atoms.write_text(
        """data_9ATM
_entry.id 9ATM
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.auth_asym_id
ATOM 1 CA MET A 1 10 A
ATOM 2 CA ALA A 2 11 A
ATOM 3 CA GLY A 3 12 A
ATOM 4 CA SER A 4 13 A
""",
        encoding="utf-8",
    )
    out_atoms = execute(
        InputModel(action="fetch", provider="rcsb_pdb", accession="9ATM", offline_fixture=mmcif_atoms),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
    )
    assert out_atoms.record is not None
    assert out_atoms.record.sequence_str() == "MAGS"
    assert out_atoms.structures_3d[0].residue_offset == 10
    assert out_atoms.structures_3d[0].chain == "A"


def test_connectors_offline_blast_formats(tmp_path: Path) -> None:
    json2_path = tmp_path / "blast.json"
    json2_path.write_text(
        json.dumps(
            {
                "BlastOutput2": [
                    {
                        "report": {
                            "results": {
                                "search": {
                                    "query_len": 120,
                                    "hits": [
                                        {
                                            "description": [
                                                {
                                                    "accession": "SYN_LOW",
                                                    "title": "Lower scoring synthetic hit",
                                                }
                                            ],
                                            "hsps": [
                                                {
                                                    "bit_score": 88.5,
                                                    "evalue": 1e-18,
                                                    "identity": 54,
                                                    "align_len": 60,
                                                    "gaps": 1,
                                                    "query_from": 1,
                                                    "query_to": 60,
                                                    "hit_from": 100,
                                                    "hit_to": 159,
                                                }
                                            ],
                                        },
                                        {
                                            "description": [
                                                {
                                                    "accession": "SYN_TOP",
                                                    "title": "Exact synthetic cassette",
                                                }
                                            ],
                                            "hsps": [
                                                {
                                                    "bit_score": 215.0,
                                                    "evalue": 2e-58,
                                                    "identity": 120,
                                                    "align_len": 120,
                                                    "gaps": 0,
                                                    "query_from": 1,
                                                    "query_to": 120,
                                                    "hit_from": 50,
                                                    "hit_to": 169,
                                                }
                                            ],
                                        },
                                    ],
                                }
                            }
                        }
                    }
                ]
            }
        ),
        encoding="utf-8",
    )

    out_json = execute(
        InputModel(action="blast", offline_fixture=json2_path),
        SettingsModel(max_hits=1),
        ActionContext(workspace_root=tmp_path),
    )
    assert out_json.provider == "ncbi_blast"
    assert len(out_json.hits) == 1
    assert out_json.hits[0].rank == 1
    assert out_json.hits[0].accession == "SYN_TOP"
    assert out_json.hits[0].identity_pct == 100.0
    assert out_json.hits[0].query_cover_pct == 100.0

    # XML BLAST parsing
    xml_path = tmp_path / "blast.xml"
    xml_path.write_text(
        """<BlastOutput>
  <BlastOutput_query-len>90</BlastOutput_query-len>
  <BlastOutput_iterations>
    <Iteration>
      <Iteration_hits>
        <Hit>
          <Hit_accession>SYN_XML_01</Hit_accession>
          <Hit_def>Synthetic XML subject</Hit_def>
          <Hit_hsps>
            <Hsp>
              <Hsp_bit-score>150.2</Hsp_bit-score>
              <Hsp_evalue>3e-40</Hsp_evalue>
              <Hsp_query-from>1</Hsp_query-from>
              <Hsp_query-to>90</Hsp_query-to>
              <Hsp_hit-from>10</Hsp_hit-from>
              <Hsp_hit-to>99</Hsp_hit-to>
              <Hsp_identity>89</Hsp_identity>
              <Hsp_gaps>0</Hsp_gaps>
              <Hsp_align-len>90</Hsp_align-len>
            </Hsp>
          </Hit_hsps>
        </Hit>
      </Iteration_hits>
    </Iteration>
  </BlastOutput_iterations>
</BlastOutput>""",
        encoding="utf-8",
    )
    out_xml = execute(
        InputModel(action="blast", provider="ncbi_blast", offline_fixture=xml_path),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
    )
    assert len(out_xml.hits) == 1
    assert out_xml.hits[0].accession == "SYN_XML_01"
    assert out_xml.hits[0].mismatches == 1

    # Tabular outfmt 6/7 parsing
    tsv_path = tmp_path / "blast.tsv"
    tsv_path.write_text(
        "# BLASTN 2.15.0+\nq1\tSYN_TSV_01\t98.50\t80\t1\t0\t1\t80\t200\t279\t1e-35\t142.0\tSynthetic TSV\n",
        encoding="utf-8",
    )
    out_tsv = execute(
        InputModel(action="blast", provider="ncbi_blast", offline_fixture=tsv_path),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
    )
    assert len(out_tsv.hits) == 1
    assert out_tsv.hits[0].accession == "SYN_TSV_01"
    assert out_tsv.hits[0].title == "Synthetic TSV"


def test_connectors_mock_transport_and_sha256_cache_lifecycle(tmp_path: Path) -> None:
    call_count = 0

    def _handler(request: httpx.Request) -> httpx.Response:
        nonlocal call_count
        call_count += 1
        if "eutils.ncbi.nlm.nih.gov" in str(request.url):
            gb = Path("tests/fixtures/origin_spanning.gb").read_text(encoding="utf-8")
            return httpx.Response(200, text=gb)
        if "data.rcsb.org/rest/v1/core/entry/" in str(request.url):
            return httpx.Response(
                200,
                json={
                    "rcsb_id": "9PDB",
                    "struct": {"title": "Mocked Crystal Reporter"},
                    "exptl": [{"method": "X-RAY DIFFRACTION"}],
                    "rcsb_entry_info": {"resolution_combined": [1.85]},
                },
            )
        if "data.rcsb.org/rest/v1/core/polymer_entity/" in str(request.url):
            return httpx.Response(
                200,
                json={
                    "entity_poly": {
                        "type": "polypeptide(L)",
                        "pdbx_seq_one_letter_code_can": "MSKGEELFTGVVPIL",
                        "pdbx_strand_id": "A,C",
                    }
                },
            )
        if "alphafold.ebi.ac.uk/api/prediction/" in str(request.url):
            return httpx.Response(
                200,
                json=[
                    {
                        "entryId": "AF-Q9SYN01-F1",
                        "uniprotAccession": "Q9SYN01",
                        "uniprotId": "SYNP_ECOLI",
                        "organismScientificName": "Escherichia coli",
                        "uniprotSequence": "MSKGEELFTGVVPILVELDGDV",
                        "globalMetricValue": 93.4,
                        "latestVersion": 4,
                    }
                ],
            )
        if "rest.uniprot.org" in str(request.url):
            return httpx.Response(
                200,
                json={
                    "primaryAccession": "Q9SYN02",
                    "uniProtkbId": "SYN2_ECOLI",
                    "sequence": {"value": "MKQLEDKVEELLSKNYHLENEVARLKKLV"},
                },
            )
        return httpx.Response(404, text="Not Found")

    transport = httpx.MockTransport(_handler)

    # 1. Miss then hit on NCBI with exact OutputModel parity
    inp_ncbi = InputModel(action="fetch", provider="ncbi", accession="SYN_ACC_01")
    out1 = execute(inp_ncbi, SettingsModel(use_cache=True), ActionContext(workspace_root=tmp_path), transport=transport)
    assert call_count == 1
    assert out1.record is not None
    assert out1.cache_path.is_file()

    out2 = execute(inp_ncbi, SettingsModel(use_cache=True), ActionContext(workspace_root=tmp_path), transport=transport)
    assert call_count == 1  # Served strictly from SHA-256 disk cache
    assert out2.model_dump(mode="json") == out1.model_dump(mode="json")

    # 2. Expire cache TTL on disk -> triggers refresh fetch
    envelope = json.loads(out1.cache_path.read_text(encoding="utf-8"))
    envelope["stored_epoch_s"] = time.time() - 48.0 * 3600.0
    out1.cache_path.write_text(json.dumps(envelope), encoding="utf-8")

    out3 = execute(
        inp_ncbi,
        SettingsModel(use_cache=True, cache_ttl_hours=24.0),
        ActionContext(workspace_root=tmp_path),
        transport=transport,
    )
    assert call_count == 2
    assert out3.model_dump(mode="json") == out1.model_dump(mode="json")

    # 3. use_cache=False bypasses cache
    execute(
        inp_ncbi,
        SettingsModel(use_cache=False),
        ActionContext(workspace_root=tmp_path),
        transport=transport,
    )
    assert call_count == 3

    # 4. RCSB PDB, AlphaFold DB, and UniProt via ContextVar transport hook
    with use_http_transport(transport):
        out_pdb = execute(
            InputModel(action="fetch", provider="rcsb_pdb", accession="9PDB"),
            SettingsModel(),
            ActionContext(workspace_root=tmp_path),
        )
        assert out_pdb.record is not None
        assert out_pdb.record.sequence_str() == "MSKGEELFTGVVPIL"
        assert [r.chain for r in out_pdb.structures_3d] == ["A", "C"]
        assert out_pdb.metadata["resolution_angstrom"] == 1.85

        out_af = execute(
            InputModel(action="fetch", provider="alphafold_db", accession="Q9SYN01"),
            SettingsModel(),
            ActionContext(workspace_root=tmp_path),
        )
        assert out_af.record is not None
        assert out_af.record.id == "AF-Q9SYN01-F1"
        assert out_af.structures_3d[0].source == "alphafold:Q9SYN01"
        assert out_af.metadata["global_plddt"] == 93.4

        out_up = execute(
            InputModel(action="fetch", provider="uniprot", accession="Q9SYN02"),
            SettingsModel(),
            ActionContext(workspace_root=tmp_path),
        )
        assert out_up.record is not None
        assert out_up.record.id == "Q9SYN02"


def test_connectors_mock_qblast_handshake_and_workspace_override(tmp_path: Path) -> None:
    # Override configs/connectors/endpoints.toml in workspace
    ws_ep = tmp_path / "configs" / "connectors" / "endpoints.toml"
    ws_ep.parent.mkdir(parents=True, exist_ok=True)
    ws_ep.write_text(
        """
schema = "nklconnectors/1.0"

[providers.ncbi_blast]
name = "Workspace Local BLAST Mirror"
base_url = "https://mock.local/blast"
submit_url = "https://mock.local/blast"
poll_url = "https://mock.local/blast"
default_program = "blastn"
default_database = "nt"
timeout_s = 15.0
poll_interval_s = 0.0
max_polls = 5
""",
        encoding="utf-8",
    )

    poll_stage = 0

    def _qblast_handler(request: httpx.Request) -> httpx.Response:
        nonlocal poll_stage
        assert request.url.host == "mock.local"
        if request.method == "POST":
            return httpx.Response(200, text="<!--QBlastInfoBegin\nRID = RID_SYN_99\nRTOE = 0\nQBlastInfoEnd-->")
        params = dict(request.url.params)
        if params.get("FORMAT_OBJECT") == "SearchInfo":
            poll_stage += 1
            status = "WAITING" if poll_stage == 1 else "READY"
            return httpx.Response(200, text=f"Status={status}\n")
        return httpx.Response(
            200,
            json={
                "hits": [
                    {
                        "accession": "SYN_BLAST_HIT",
                        "title": "Workspace mirror alignment",
                        "identity_pct": 97.5,
                        "alignment_length": 40,
                        "mismatches": 1,
                        "gaps": 0,
                        "query_start": 1,
                        "query_end": 40,
                        "subject_start": 100,
                        "subject_end": 139,
                        "evalue": 1e-12,
                        "bit_score": 73.1,
                    }
                ]
            },
        )

    out = execute(
        InputModel(
            action="blast",
            provider="ncbi_blast",
            sequence="ATGCGACTACGATCGATCGATCGATCGATCGATCGATCGA",
            database="nt",
        ),
        SettingsModel(blast_program="blastn", max_hits=5),
        ActionContext(workspace_root=tmp_path),
        transport=httpx.MockTransport(_qblast_handler),
    )

    assert poll_stage == 2
    assert len(out.hits) == 1
    assert out.hits[0].accession == "SYN_BLAST_HIT"
    assert out.metadata.get("rid") == "RID_SYN_99"


def test_connectors_error_handling(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="accession"):
        execute(InputModel(action="fetch", provider="ncbi"), SettingsModel(), ActionContext(workspace_root=tmp_path))

    with pytest.raises(ValueError, match="action='blast'"):
        execute(InputModel(action="blast", provider="ncbi_blast"), SettingsModel(), ActionContext(workspace_root=tmp_path))

    with pytest.raises(FileNotFoundError):
        execute(
            InputModel(action="fetch", provider="ncbi", offline_fixture=Path("missing.gb")),
            SettingsModel(),
            ActionContext(workspace_root=tmp_path),
        )

    transport_404 = httpx.MockTransport(lambda req: httpx.Response(404, text="Missing"))
    with pytest.raises(httpx.HTTPStatusError):
        execute(
            InputModel(action="fetch", provider="uniprot", accession="BAD_ACC"),
            SettingsModel(),
            ActionContext(workspace_root=tmp_path),
            transport=transport_404,
        )


def test_connectors_addgene_search_clarity_and_rejection(tmp_path: Path) -> None:
    """Schema descriptions clarify Addgene supports fetch-only, and action='search' rejects addgene."""
    action_desc = (InputModel.model_fields["action"].description or "").lower()
    provider_desc = (InputModel.model_fields["provider"].description or "").lower()
    assert "addgene" in action_desc and "fetch" in action_desc
    assert "addgene" in provider_desc and "vector_library" in provider_desc

    with pytest.raises(ValueError, match="does not support action='search'"):
        execute(
            InputModel(action="search", provider="addgene", query="pET28a"),
            SettingsModel(),
            ActionContext(workspace_root=tmp_path),
        )
