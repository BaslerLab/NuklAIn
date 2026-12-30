"""Wave 6 unit tests for bundled vectors, Addgene, NCBI esearch/locus, Ensembl REST, and offline local_blast.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import random
import time
import tomllib
from pathlib import Path

import httpx
import pytest
from nuklain.model import SequenceRecord, reverse_complement
from nuklain.registry import ActionContext
from nuklain.tools.connectors import InputModel, SettingsModel, execute
from nuklain.tools.primer_design import InputModel as PrimerInput
from nuklain.tools.primer_design import SettingsModel as PrimerSettings
from nuklain.tools.primer_design import execute as primer_execute
from nuklain.tools.seq_edit import InputModel as EditInput
from nuklain.tools.seq_edit import SettingsModel as EditSettings
from nuklain.tools.seq_edit import execute as edit_execute


def test_vector_library_36_vectors_search_and_fetch(tmp_path: Path) -> None:
    """Bundled vector library indexes >=40 annotated lab vectors (including canonical pBAD/pETDuet) cleanly."""
    idx_path = Path("configs/vectors/vectors_index.toml")
    assert idx_path.is_file()
    raw_text = idx_path.read_text(encoding="utf-8")
    assert "examples/" not in raw_text.lower()
    assert "pbad24" in raw_text.lower()
    idx_data = tomllib.loads(raw_text)
    assert len(idx_data["vectors"]) >= 40

    # Query KanR + ColE1 vectors
    kan_res = execute(
        InputModel(action="search", provider="vector_library", resistance="KanR", ori="ColE1"),
        SettingsModel(max_hits=20),
        ActionContext(workspace_root=tmp_path),
    )
    ids = {h.accession for h in kan_res.search_results}
    assert {"pET28a", "pET24a", "pEGFP_N1"} <= ids

    # Query yeast vectors
    yeast_res = execute(
        InputModel(action="search", provider="vector_library", host="S. cerevisiae"),
        SettingsModel(max_hits=20),
        ActionContext(workspace_root=tmp_path),
    )
    assert {"pRS316", "pRS426", "pRS315", "pRS413"} <= {h.accession for h in yeast_res.search_results}

    # Fetch by alias "pET-28a(+)" -> annotated circular SequenceRecord saved to workspace
    pet_out = execute(
        InputModel(
            action="fetch",
            provider="vector_library",
            accession="pET-28a(+)",
            output_path=Path("pET28a.nkl"),
        ),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
    )
    assert pet_out.record is not None
    assert pet_out.record.id == "pET28a"
    assert pet_out.record.topology == "circular"
    assert len(pet_out.record.current.features) >= 8
    assert (tmp_path / "pET28a.nkl").is_file()


def test_addgene_connector_public_and_api_key_modes(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Addgene connector supports both public sequence fetch and authenticated REST v1 JSON metadata."""
    sample_gb = Path("tests/fixtures/origin_spanning.gb").read_text(encoding="utf-8")
    seen_auth: list[str | None] = []
    calls = 0

    def _handler(request: httpx.Request) -> httpx.Response:
        nonlocal calls
        calls += 1
        seen_auth.append(request.headers.get("authorization"))
        url_str = str(request.url)
        if "api.developers.addgene.org/v1/plasmids/50005/" in url_str:
            return httpx.Response(
                200,
                json={
                    "id": 50005,
                    "name": "pSyn_Addgene_50005",
                    "bacterial_resistance": "Ampicillin",
                    "backbone": "pUC",
                    "sequences": {
                        "public_addgene_full_sequences": [
                            {"genbank_url": "https://www.addgene.org/50005/sequences/addgene-plasmid-50005-sequence.gbk"}
                        ]
                    },
                },
            )
        if url_str.endswith("/sequences/"):
            return httpx.Response(
                200,
                text='<html><a href="/50005/sequences/addgene-plasmid-50005-sequence.gbk">GenBank</a></html>',
            )
        if url_str.endswith(".gbk"):
            return httpx.Response(200, text=sample_gb)
        return httpx.Response(404)

    transport = httpx.MockTransport(_handler)

    # 1. Public mode (no ADDGENE_API_KEY)
    monkeypatch.delenv("ADDGENE_API_KEY", raising=False)
    out_pub = execute(
        InputModel(action="fetch", provider="addgene", accession="50005"),
        SettingsModel(use_cache=True),
        ActionContext(workspace_root=tmp_path),
        transport=transport,
    )
    assert out_pub.record is not None
    assert out_pub.metadata["addgene_id"] == "50005"
    assert out_pub.metadata["origin_url"] == "https://www.addgene.org/50005/"
    assert out_pub.metadata["has_api_key"] is False
    assert any(f.qualifiers.get("addgene_id") == "50005" for f in out_pub.record.current.features)

    # Cache hit avoids additional HTTP request
    prev_calls = calls
    execute(
        InputModel(action="fetch", provider="addgene", accession="50005"),
        SettingsModel(use_cache=True),
        ActionContext(workspace_root=tmp_path),
        transport=transport,
    )
    assert calls == prev_calls

    # 2. Authenticated REST v1 mode (with ADDGENE_API_KEY)
    monkeypatch.setenv("ADDGENE_API_KEY", "nkl_test_addgene_secret")
    out_api = execute(
        InputModel(action="fetch", provider="addgene", accession="50005"),
        SettingsModel(use_cache=True),
        ActionContext(workspace_root=tmp_path),
        transport=transport,
    )
    assert out_api.record is not None
    assert out_api.metadata["has_api_key"] is True
    assert out_api.metadata["bacterial_resistance"] == "Ampicillin"
    assert "Token nkl_test_addgene_secret" in seen_auth


def test_ncbi_search_and_targeted_locus_slice_with_features(tmp_path: Path) -> None:
    """NCBI connector supports esearch+esummary search and seq_start..seq_stop +/- flank_bp locus extraction."""
    # Build a 4 kb synthetic chromosomal contig GenBank fixture with a CDS at 1-based 2001..2600
    contig_seq = ("ATGCGTACGTAGCTAGCTAG" * 200)[:4000]
    full_contig = """LOCUS       NC_SYN_CHR              4000 bp    DNA     linear   BCT 01-JAN-2026
DEFINITION  Synthetic bacterial chromosome contig.
ACCESSION   NC_SYN_CHR
VERSION     NC_SYN_CHR.1
FEATURES             Location/Qualifiers
     source          1..4000
                     /organism="Vibrio cholerae"
     CDS             2001..2600
                     /gene="recA"
                     /product="recombinase A"
ORIGIN
"""
    for off in range(0, len(contig_seq), 60):
        full_contig += f"{off + 1:>9} {contig_seq[off:off+60].lower()}\n"
    full_contig += "//\n"

    captured_params: list[dict[str, str]] = []

    def _handler(request: httpx.Request) -> httpx.Response:
        url_str = str(request.url)
        params = dict(request.url.params)
        captured_params.append(params)
        if "esearch.fcgi" in url_str:
            return httpx.Response(200, json={"esearchresult": {"idlist": ["90001"]}})
        if "esummary.fcgi" in url_str:
            return httpx.Response(
                200,
                json={
                    "result": {
                        "uids": ["90001"],
                        "90001": {
                            "uid": "90001",
                            "accessionversion": "NC_SYN_CHR.1",
                            "title": "Vibrio cholerae synthetic chromosome",
                            "organism": "Vibrio cholerae",
                            "slen": 4000,
                        },
                    }
                },
            )
        if "efetch.fcgi" in url_str:
            return httpx.Response(200, text=full_contig)
        return httpx.Response(404)

    transport = httpx.MockTransport(_handler)

    search_out = execute(
        InputModel(action="search", provider="ncbi", query="Vibrio cholerae recA"),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
        transport=transport,
    )
    assert len(search_out.search_results) == 1
    assert search_out.search_results[0].accession == "NC_SYN_CHR.1"
    assert search_out.search_results[0].organism == "Vibrio cholerae"

    # Fetch [2001..2600] +/- 500 bp flank -> [1501..3100] (1600 bp); recA CDS remaps to [500..1100)
    locus_out = execute(
        InputModel(
            action="fetch",
            provider="ncbi",
            accession="NC_SYN_CHR.1",
            seq_start=2001,
            seq_stop=2600,
            flank_bp=500,
        ),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
        transport=transport,
    )
    assert locus_out.record is not None
    assert locus_out.record.current.length == 1600
    assert locus_out.record.sequence_str() == contig_seq[1500:3100]
    cds_feats = [f for f in locus_out.record.current.features if f.type == "CDS"]
    assert len(cds_feats) == 1
    assert cds_feats[0].start == 500
    assert cds_feats[0].end == 1100
    assert any(p.get("seq_start") == "1501" and p.get("seq_stop") == "3100" for p in captured_params)


def test_ensembl_rest_lookup_sequence_and_overlap_features(tmp_path: Path) -> None:
    """Ensembl REST connector resolves gene symbols and fetches sequence + exon/CDS overlap features."""

    def _handler(request: httpx.Request) -> httpx.Response:
        url_str = str(request.url)
        if "/lookup/symbol/homo_sapiens/SYNTP53" in url_str:
            return httpx.Response(
                200,
                json={
                    "id": "ENSG00000999999",
                    "display_name": "SYNTP53",
                    "species": "homo_sapiens",
                    "biotype": "protein_coding",
                    "seq_region_name": "17",
                    "start": 1001,
                    "end": 1300,
                    "strand": 1,
                    "description": "Synthetic tumor suppressor p53 locus",
                },
            )
        if "/sequence/id/ENSG00000999999" in url_str:
            return httpx.Response(
                200,
                json={
                    "id": "ENSG00000999999",
                    "molecule": "dna",
                    "seq": "ATG" + "GCT" * 98 + "TAA",
                },
            )
        if "/overlap/id/ENSG00000999999" in url_str:
            return httpx.Response(
                200,
                json=[
                    {"id": "ENSE0001", "feature_type": "exon", "start": 1001, "end": 1150},
                    {"id": "ENSP0001", "feature_type": "cds", "start": 1001, "end": 1300},
                ],
            )
        return httpx.Response(404)

    transport = httpx.MockTransport(_handler)
    search_out = execute(
        InputModel(action="search", provider="ensembl", query="SYNTP53", species="homo_sapiens"),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
        transport=transport,
    )
    assert search_out.search_results[0].accession == "ENSG00000999999"

    fetch_out = execute(
        InputModel(
            action="fetch",
            provider="ensembl",
            accession="SYNTP53",
            species="homo_sapiens",
            ensembl_seq_type="genomic",
        ),
        SettingsModel(),
        ActionContext(workspace_root=tmp_path),
        transport=transport,
    )
    assert fetch_out.record is not None
    assert fetch_out.record.id == "ENSG00000999999"
    assert fetch_out.record.current.length == 300
    assert {f.type for f in fetch_out.record.current.features} == {"exon", "CDS"}
    assert fetch_out.record.current.features[0].start == 0
    assert fetch_out.record.current.features[0].end == 150


def test_local_blast_200kb_tblastn_ortholog_to_primer_design(tmp_path: Path) -> None:
    """Offline local_blast finds an ~82% identity protein ortholog in a 200 kb genome in <1 s and chains to primers."""
    rng = random.Random(55)
    codons = {
        "A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT",
        "G": "GGT", "H": "CAT", "I": "ATT", "K": "AAA", "L": "CTG",
        "M": "ATG", "N": "AAT", "P": "CCG", "Q": "CAG", "R": "CGT",
        "S": "TCT", "T": "ACC", "V": "GTG", "W": "TGG", "Y": "TAT",
    }
    query_prot = "".join(rng.choice(list(codons)) for _ in range(180))
    # Create an ~83% identical ortholog encoded on the -1 strand at 0-based [110_000 .. 110_540)
    ortho_aa = list(query_prot)
    for i in range(5, 180, 6):
        ortho_aa[i] = rng.choice([aa for aa in codons if aa != ortho_aa[i]])
    ortho_dna = "".join(codons[aa] for aa in ortho_aa)
    rc_ortho = reverse_complement(ortho_dna)

    chr_bases = [rng.choice("ACGT") for _ in range(200_000)]
    chr_bases[110_000 : 110_000 + len(rc_ortho)] = list(rc_ortho)
    chr_seq = "".join(chr_bases)

    genome_fa = tmp_path / "syn_bacteria_200kb.fa"
    genome_fa.write_text(
        f">chr_contig_1 Synthetic 200kb bacterial chromosome\n{chr_seq}\n"
        f">chr_contig_2 Decoy plasmid\n{'ATGCTAGCTAGCATGC' * 200}\n",
        encoding="utf-8",
    )

    t0 = time.perf_counter()
    blast_out = execute(
        InputModel(
            action="blast",
            provider="local_blast",
            sequence=query_prot,
            subject_paths=[genome_fa],
        ),
        SettingsModel(blast_program="tblastn", max_hits=5, use_cache=False),
        ActionContext(workspace_root=tmp_path),
    )
    elapsed_s = time.perf_counter() - t0
    assert elapsed_s < 1.0, f"local_blast took {elapsed_s:.3f}s (expected < 1.0s)"
    assert len(blast_out.hits) >= 1
    top = blast_out.hits[0]
    assert top.accession == "chr_contig_1"
    assert top.identity_pct >= 75.0
    # Minus strand hit: subject_start > subject_end spanning ~110_001..110_540
    lo = min(top.subject_start, top.subject_end)
    hi = max(top.subject_start, top.subject_end)
    assert 109_990 <= lo <= 110_050
    assert 110_500 <= hi <= 110_550

    # Chain directly: slice +-300 bp flanking locus -> design cloning primers
    chr_rec = SequenceRecord.from_sequence(chr_seq, id="chr_contig_1", topology="linear")
    locus = edit_execute(
        EditInput(
            record=chr_rec,
            operation="slice",
            start=max(0, lo - 1 - 300),
            end=min(len(chr_seq), hi + 300),
        ),
        EditSettings(),
        ActionContext(workspace_root=tmp_path),
    ).record
    primers_out = primer_execute(
        PrimerInput(record=locus, mode="pair", target_start=300, target_end=locus.current.length - 300),
        PrimerSettings(),
        ActionContext(workspace_root=tmp_path),
    )
    assert primers_out.best_pair is not None
    assert primers_out.best_pair.amplicon_bp >= 500

    # Also verify blastn (DNA -> genome FASTA) and blastp (protein -> protein FASTA)
    bn_out = execute(
        InputModel(
            action="blast",
            provider="local_blast",
            sequence=ortho_dna[:120],
            subject_paths=[genome_fa],
        ),
        SettingsModel(blast_program="blastn", max_hits=3, use_cache=False),
        ActionContext(workspace_root=tmp_path),
    )
    assert bn_out.hits and bn_out.hits[0].accession == "chr_contig_1" and bn_out.hits[0].identity_pct >= 98.0

    prot_fa = tmp_path / "proteome.faa"
    prot_fa.write_text(f">prot_ortho\n{''.join(ortho_aa)}\n>prot_decoy\n{'ACDEFGHIKLMNPQRSTVWY' * 5}\n", encoding="utf-8")
    bp_out = execute(
        InputModel(
            action="blast",
            provider="local_blast",
            sequence=query_prot,
            subject_paths=[prot_fa],
        ),
        SettingsModel(blast_program="blastp", max_hits=3, use_cache=False),
        ActionContext(workspace_root=tmp_path),
    )
    assert bp_out.hits and bp_out.hits[0].accession == "prot_ortho" and bp_out.hits[0].identity_pct >= 75.0
