"""End-to-End Biologist Workflows B1-B10 for NuklAIn Workbench.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

Exercises all 10 biologist workflows (B1-B10) through real FastAPI daemon
routes, real I/O codecs, real tool/wizard engines, ChangeJournal atomic
transactions/reverts, and FredAgent driving an OpenAI-compatible mock SSE server
inside isolated ``tmp_path`` workspaces using 100% purely synthetic sequences.
"""

from __future__ import annotations

import base64
import json
import shutil
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any

from fastapi.testclient import TestClient
from nuklain.agent.fred import FredAgent, LLMProfile
from nuklain.daemon.server import create_daemon_app
from nuklain.io.genbank import dumps_genbank
from nuklain.io.snapgene_io import dumps_snapgene
from nuklain.model.sequence import Feature, SequenceRecord, Structure3DRef

REPO_ROOT = Path(__file__).resolve().parents[2]

_STANDARD_FORBIDDEN = (
    "GAATTC",  # EcoRI
    "GGATCC",  # BamHI
    "AAGCTT",  # HindIII
    "CTCGAG",  # XhoI
    "GGTCTC",  # BsaI
    "GAGACC",  # BsaI rc
    "CGTCTC",  # BsmBI
    "GAGACG",  # BsmBI rc
    "GCGGCCGC",  # NotI
    "CATATG",  # NdeI
)

_SENSE_CODONS = (
    "GCT", "GCC", "GCA", "GCG",  # A
    "CGT", "CGC", "AGA",         # R
    "AAC", "AAT",                # N
    "GAC", "GAT",                # D
    "TGC", "TGT",                # C
    "CAG", "CAA",                # Q
    "GAA", "GAG",                # E
    "GGT", "GGC", "GGA",         # G
    "CAC", "CAT",                # H
    "ATC", "ATT",                # I
    "CTG", "CTC", "TTG",         # L
    "AAG", "AAA",                # K
    "TTC", "TTT",                # F
    "CCG", "CCA", "CCT",         # P
    "TCT", "TCC", "AGC",         # S
    "ACT", "ACC", "ACG",         # T
    "TGG",                       # W
    "TAC", "TAT",                # Y
    "GTT", "GTC", "GTG",         # V
)

_CODON_TO_AA = {
    "ATG": "M", "TAA": "*", "TAG": "*", "TGA": "*",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "CGT": "R", "CGC": "R", "AGA": "R",
    "AAC": "N", "AAT": "N",
    "GAC": "D", "GAT": "D",
    "TGC": "C", "TGT": "C",
    "CAG": "Q", "CAA": "Q",
    "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G",
    "CAC": "H", "CAT": "H",
    "ATC": "I", "ATT": "I",
    "CTG": "L", "CTC": "L", "TTG": "L",
    "AAG": "K", "AAA": "K",
    "TTC": "F", "TTT": "F",
    "CCG": "P", "CCA": "P", "CCT": "P",
    "TCT": "S", "TCC": "S", "AGC": "S",
    "ACT": "T", "ACC": "T", "ACG": "T",
    "TGG": "W",
    "TAC": "Y", "TAT": "Y",
    "GTT": "V", "GTC": "V", "GTG": "V",
}

_COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def _revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def _has_forbidden(seq: str, forbidden: tuple[str, ...]) -> bool:
    for motif in forbidden:
        if motif in seq or _revcomp(motif) in seq:
            return True
    return False


def _syn_dna(
    length: int,
    *,
    seed: int = 17,
    forbidden: tuple[str, ...] = _STANDARD_FORBIDDEN,
) -> str:
    """Generate deterministic balanced (~50% GC) synthetic DNA free of forbidden motifs."""
    bases_cycle = ("A", "C", "G", "T")
    out: list[str] = []
    state = seed & 0xFFFFFFFF
    while len(out) < length:
        state = (1664525 * state + 1013904223) & 0xFFFFFFFF
        cand = bases_cycle[(state >> 16) & 3]
        if len(out) >= 2 and out[-1] == cand and out[-2] == cand:
            cand = bases_cycle[((state >> 16) + 1) & 3]
        out.append(cand)
        if len(out) >= 8 and forbidden:
            tail = "".join(out[-10:])
            if _has_forbidden(tail, forbidden):
                out[-1] = bases_cycle[(bases_cycle.index(out[-1]) + 2) % 4]
    seq = "".join(out)
    for motif in (*forbidden, *(_revcomp(m) for m in forbidden)):
        while motif in seq:
            idx = seq.index(motif)
            mid = idx + len(motif) // 2
            repl = "T" if seq[mid] != "T" else "C"
            seq = seq[:mid] + repl + seq[mid + 1 :]
    assert len(seq) == length
    return seq


def _syn_orf(
    n_codons: int,
    *,
    seed: int = 101,
    forbidden: tuple[str, ...] = _STANDARD_FORBIDDEN,
    pinned_codons: dict[int, str] | None = None,
) -> tuple[str, str]:
    """Generate an ATG...TAA synthetic ORF and its exact expected protein string."""
    pinned = pinned_codons or {}
    codons: list[str] = ["ATG"]
    aa: list[str] = ["M"]
    state = seed & 0xFFFFFFFF
    for idx in range(1, n_codons - 1):
        if idx in pinned:
            codon = pinned[idx]
        else:
            while True:
                state = (1664525 * state + 1013904223) & 0xFFFFFFFF
                codon = _SENSE_CODONS[state % len(_SENSE_CODONS)]
                trial = "".join(codons[-2:]) + codon
                if not _has_forbidden(trial, forbidden):
                    break
        codons.append(codon)
        aa.append(_CODON_TO_AA[codon])
    codons.append("TAA")
    dna = "".join(codons)
    if forbidden:
        assert not _has_forbidden(dna, forbidden), "Generated ORF hit forbidden motif"
    return dna, "".join(aa)


def _rec_seq(rec_dict: dict[str, Any]) -> str:
    return "".join(rec_dict["current"]["seq"]).upper()


def _rec_features(rec_dict: dict[str, Any]) -> list[dict[str, Any]]:
    return list(rec_dict["current"].get("features", []))


def _rec_primers(rec_dict: dict[str, Any]) -> list[dict[str, Any]]:
    return list(rec_dict["current"].get("primers", []))


def _open_map(*records: SequenceRecord) -> dict[str, dict[str, Any]]:
    """Build daemon ``open_records`` mapping keyed by construct id."""
    return {rec.id: rec.model_dump(mode="json", by_alias=True) for rec in records}


def _copy_ui_configs_to_workspace(workspace: Path) -> Path:
    """Copy workbench UI TOML configs into an isolated test workspace."""
    dst = workspace / "configs"
    dst.mkdir(parents=True, exist_ok=True)
    for fname in ("ui_settings.toml", "ui_palettes.toml", "ui_keybindings.toml"):
        src = REPO_ROOT / "configs" / fname
        if src.exists():
            shutil.copy2(src, dst / fname)
    return dst


def _auth_headers(app: Any) -> dict[str, str]:
    return {"Authorization": f"Bearer {app.state.session_token}"}


def _table_by_id(res_json: dict[str, Any], table_id: str) -> dict[str, Any]:
    for tbl in res_json.get("tables", []):
        if tbl.get("id") == table_id:
            return tbl
    raise AssertionError(
        f"Expected table {table_id!r}, found {[t.get('id') for t in res_json.get('tables', [])]}"
    )


def _construct_by_id(res_json: dict[str, Any], cid: str) -> dict[str, Any]:
    for c in res_json.get("constructs", []):
        if c.get("id") == cid:
            return c
    raise AssertionError(
        f"Expected construct {cid!r}, found {[c.get('id') for c in res_json.get('constructs', [])]}"
    )


def _translate_dna_exact(cds_seq: str) -> str:
    """Simple frame-0 translation for verification (stops at terminal stop)."""
    full_table = {
        **_CODON_TO_AA,
        "AGA": "R", "AGG": "R", "CGA": "R", "CGG": "R",
        "CTA": "L", "CTT": "L", "TTA": "L",
        "ATA": "I", "TCA": "S", "AGT": "S", "ACA": "T",
        "CCC": "P", "GTA": "V", "GGG": "G",
    }
    aa: list[str] = []
    for i in range(0, len(cds_seq) - 2, 3):
        codon = cds_seq[i : i + 3].upper()
        res = full_table[codon]
        if res == "*":
            break
        aa.append(res)
    return "".join(aa)


def _sse_bytes(chunks: list[dict[str, Any]]) -> bytes:
    lines = [f"data: {json.dumps(c)}\n\n" for c in chunks]
    lines.append("data: [DONE]\n\n")
    return "".join(lines).encode("utf-8")


# ---------------------------------------------------------------------------
# B1: Local binary (.dna) & text (.gb) upload + safe workspace save
# ---------------------------------------------------------------------------


def test_b1_local_binary_and_text_upload_and_safe_save(tmp_path: Path) -> None:
    """B1: Upload synthetic SnapGene .dna + GenBank .gb, reject unsafe saves, save safely."""
    prom_seq = _syn_dna(120, seed=11)
    cds_seq, _ = _syn_orf(90, seed=12)
    marker_seq = _syn_dna(240, seed=13)
    backbone = _syn_dna(1200, seed=14)
    vec_seq = backbone[:200] + prom_seq + cds_seq + marker_seq + backbone[200:]

    syn_vector = SequenceRecord.from_sequence(
        vec_seq,
        id="nkl_syn_vector",
        name="nkl_syn_vector",
        topology="circular",
        features=[
            Feature(
                id="f_prom",
                type="promoter",
                label="nkl_syn_prom",
                start=200,
                end=320,
                strand=1,
            ),
            Feature(
                id="f_cds",
                type="CDS",
                label="nkl_syn_cds",
                start=320,
                end=320 + len(cds_seq),
                strand=1,
                qualifiers={"gene": "nkl_syn_cds"},
            ),
            Feature(
                id="f_marker",
                type="CDS",
                label="nkl_syn_marker",
                start=320 + len(cds_seq),
                end=320 + len(cds_seq) + len(marker_seq),
                strand=1,
                qualifiers={"gene": "nkl_syn_marker"},
            ),
        ],
    )
    dna_bytes = dumps_snapgene(syn_vector)
    dna_b64 = base64.b64encode(dna_bytes).decode("ascii")

    ins_orf, _ = _syn_orf(75, seed=15)
    ins_seq = _syn_dna(40, seed=16) + ins_orf + _syn_dna(40, seed=17)
    syn_insert = SequenceRecord.from_sequence(
        ins_seq,
        id="nkl_syn_insert",
        name="nkl_syn_insert",
        topology="linear",
        features=[
            Feature(
                id="f_ins_cds",
                type="CDS",
                label="nkl_syn_insert_cds",
                start=40,
                end=40 + len(ins_orf),
                strand=1,
                qualifiers={"gene": "nkl_syn_insert_cds"},
            )
        ],
    )
    gb_text = dumps_genbank(syn_insert)

    app = create_daemon_app(workspace_root=tmp_path)
    headers = _auth_headers(app)
    with TestClient(app) as client:
        # 1. Binary SnapGene upload
        res_dna = client.post(
            "/api/sequences/open",
            headers=headers,
            json={"filename": "nkl_syn_vector.dna", "content_base64": dna_b64},
        )
        assert res_dna.status_code == 200, res_dna.text
        rec1 = res_dna.json()["record"]
        assert rec1["id"] == "nkl_syn_vector"
        assert rec1["topology"] == "circular"
        assert _rec_seq(rec1) == vec_seq
        labels1 = {f["label"] for f in _rec_features(rec1)}
        assert {"nkl_syn_prom", "nkl_syn_cds", "nkl_syn_marker"}.issubset(labels1)

        # 2. GenBank text upload via /api/constructs/import
        res_gb = client.post(
            "/api/constructs/import",
            headers=headers,
            json={
                "filename": "nkl_syn_insert.gb",
                "content": gb_text,
                "format": "genbank",
            },
        )
        assert res_gb.status_code == 200, res_gb.text
        rec2 = res_gb.json()["record"]
        assert rec2["id"] == "nkl_syn_insert"
        assert rec2["topology"] == "linear"
        assert _rec_seq(rec2) == ins_seq
        assert any(f["type"] == "CDS" for f in _rec_features(rec2))

        # 3. Reject unsafe upload/save paths targeting Examples/ or parent traversal
        bad_open = client.post(
            "/api/sequences/open",
            headers=headers,
            json={"filename": "Examples/nkl_syn_blocked.dna", "content_base64": dna_b64},
        )
        assert bad_open.status_code in (400, 403, 422)

        for unsafe_path in ("Examples/leak.nkl", "../outside.nkl", "/tmp/outside_b1.nkl"):
            bad_save = client.post(
                "/api/sequences/save",
                headers=headers,
                json={"record": rec1, "path": unsafe_path},
            )
            assert bad_save.status_code in (400, 403, 422), (unsafe_path, bad_save.text)

        # 4. Safe save inside workspace and reload
        safe_res = client.post(
            "/api/sequences/save",
            headers=headers,
            json={"record": rec1, "path": "constructs/nkl_syn_vector.nkl"},
        )
        assert safe_res.status_code == 200, safe_res.text
        saved_path = tmp_path / "constructs" / "nkl_syn_vector.nkl"
        assert saved_path.is_file()
        sha = safe_res.json()["sha256"]
        assert sha.startswith("sha256:") and len(sha) == 71

        reopen = client.post(
            "/api/sequences/open",
            headers=headers,
            json={"path": "constructs/nkl_syn_vector.nkl"},
        )
        assert reopen.status_code == 200, reopen.text
        assert _rec_seq(reopen.json()["record"]) == vec_seq


# ---------------------------------------------------------------------------
# B2: Plasmid inspection, CDS translation, digest + UI TOML edit & revert
# ---------------------------------------------------------------------------


def test_b2_plasmid_inspection_cds_translation_and_ui_toml_revert(tmp_path: Path) -> None:
    """B2: Translate CDS, run targeted & catalog digest, patch UI TOML, revert cleanly."""
    ui_dir = _copy_ui_configs_to_workspace(tmp_path)
    ui_toml_path = ui_dir / "ui_settings.toml"
    before_toml_bytes = ui_toml_path.read_bytes()

    cds_seq, expected_protein = _syn_orf(80, seed=21)
    seg0 = _syn_dna(150, seed=22)
    seg1 = _syn_dna(120, seed=23)
    seg2 = _syn_dna(150, seed=24)
    vec_seq = seg0 + "GAATTC" + seg1 + cds_seq + seg2 + "GGATCC" + _syn_dna(400, seed=25)
    cds_start = len(seg0) + 6 + len(seg1)
    cds_end = cds_start + len(cds_seq)

    plasmid = SequenceRecord.from_sequence(
        vec_seq,
        id="nkl_syn_b2_plasmid",
        name="nkl_syn_b2_plasmid",
        topology="circular",
        features=[
            Feature(
                id="cds_b2",
                type="CDS",
                label="nkl_syn_b2_orf",
                start=cds_start,
                end=cds_end,
                strand=1,
                qualifiers={"gene": "nkl_syn_b2_orf"},
            )
        ],
    )

    app = create_daemon_app(workspace_root=tmp_path)
    headers = _auth_headers(app)
    with TestClient(app) as client:
        open_res = client.post(
            "/api/sequences/open",
            headers=headers,
            json={
                "filename": "nkl_syn_b2_plasmid.gb",
                "content": dumps_genbank(plasmid),
            },
        )
        assert open_res.status_code == 200, open_res.text
        rec_dict = open_res.json()["record"]

        # 1. CDS translation via /api/tools/translate
        tr_res = client.post(
            "/api/tools/translate",
            headers=headers,
            json={"input": {"record": rec_dict, "mode": "cds"}},
        )
        assert tr_res.status_code == 200, tr_res.text
        tr_out = tr_res.json()["output"]
        assert tr_out["count"] == 1
        assert tr_out["results"][0]["protein"] == expected_protein
        assert tr_out["results"][0]["has_terminal_stop"] is True

        # 2. Targeted digest & full REBASE enzyme scan via /api/tools/digest
        dg_res = client.post(
            "/api/tools/digest",
            headers=headers,
            json={"input": {"record": rec_dict, "enzymes": ["EcoRI", "BamHI"]}},
        )
        assert dg_res.status_code == 200, dg_res.text
        dg_out = dg_res.json()["output"]
        assert dg_out["cut_count"] == 2
        assert len(dg_out["fragments"]) == 2
        assert sum(f["length"] for f in dg_out["fragments"]) == len(vec_seq)
        assert len(dg_out["gel_lanes"]) >= 1

        all_res = client.post(
            "/api/tools/digest",
            headers=headers,
            json={"input": {"record": rec_dict, "enzymes": ["all"]}},
        )
        assert all_res.status_code == 200, all_res.text
        all_out = all_res.json()["output"]
        assert "EcoRI" in all_out["enzymes_used"]
        assert "BamHI" in all_out["enzymes_used"]

        # 3. Initial UI settings + PATCH update + verify disk + revert
        init_ui = client.get("/api/ui/settings", headers=headers).json()["settings"]
        orig_width = init_ui["layout"]["fred_dock_width_px"]
        assert orig_width != 460

        patch_res = client.patch(
            "/api/ui/settings",
            headers=headers,
            json={
                "sequence_view": {"translation_mode": "cds_only"},
                "layout": {"fred_dock_width_px": 460},
            },
        )
        assert patch_res.status_code == 200, patch_res.text
        patched = patch_res.json()["settings"]
        assert patched["sequence_view"]["translation_mode"] == "cds_only"
        assert patched["layout"]["fred_dock_width_px"] == 460
        assert "fred_dock_width_px = 460" in ui_toml_path.read_text(encoding="utf-8")

        tx_id = patch_res.json().get("tx_id")
        if not tx_id:
            journal = client.get("/api/journal", headers=headers).json()
            assert journal["count"] >= 1
            tx_id = journal["entries"][0]["tx_id"]

        rev_res = client.post(f"/api/journal/{tx_id}/revert", headers=headers)
        assert rev_res.status_code == 200, rev_res.text

        restored_ui = client.get("/api/ui/settings", headers=headers).json()["settings"]
        assert restored_ui["layout"]["fred_dock_width_px"] == orig_width
        assert ui_toml_path.read_bytes() == before_toml_bytes


# ---------------------------------------------------------------------------
# B3: Primer design & PCR simulation wizard
# ---------------------------------------------------------------------------


def test_b3_primer_design_and_pcr_simulation_wizard(tmp_path: Path) -> None:
    """B3: Preview PCR wizard cleanly without disk writes, then run for amplicon + gel."""
    tpl_seq = _syn_dna(1200, seed=31)
    tpl = SequenceRecord.from_sequence(
        tpl_seq,
        id="nkl_syn_b3_tpl",
        name="nkl_syn_b3_tpl",
        topology="circular",
    )
    payload = {
        "inputs": {
            "template": "nkl_syn_b3_tpl",
            "target_start": 200,
            "target_end": 750,
            "product_name": "nkl_syn_b3_amplicon",
        },
        "open_records": _open_map(tpl),
        "active_construct_id": "nkl_syn_b3_tpl",
    }

    app = create_daemon_app(workspace_root=tmp_path)
    headers = _auth_headers(app)
    with TestClient(app) as client:
        prev = client.post("/api/wizards/pcr_primer/preview", headers=headers, json=payload)
        assert prev.status_code == 200, prev.text
        pjson = prev.json()
        assert pjson["status"] in ("ok", "warning"), pjson
        assert pjson["tx_id"] is None
        assert len(pjson["constructs"]) == 1
        assert len(pjson["gel_lanes"]) >= 1
        assert len(pjson["metrics"]) >= 1
        assert client.get("/api/journal", headers=headers).json()["count"] == 0

        run = client.post("/api/wizards/pcr_primer/run", headers=headers, json=payload)
        assert run.status_code == 200, run.text
        rjson = run.json()
        assert rjson["status"] in ("ok", "warning"), rjson
        assert rjson["tx_id"]
        amp = _construct_by_id(rjson, "nkl_syn_b3_amplicon")
        assert amp["topology"] == "linear"
        assert len(_rec_seq(amp)) == 550
        assert len(_rec_primers(amp)) >= 2
        assert len(rjson["gel_lanes"]) >= 1
        primers_tbl = _table_by_id(rjson, "primer_qc")
        assert len(primers_tbl["rows"]) >= 2


# ---------------------------------------------------------------------------
# B4: Restriction digest & ligation wizard
# ---------------------------------------------------------------------------


def test_b4_restriction_digest_and_ligation_wizard(tmp_path: Path) -> None:
    """B4: Run restriction_ligation preview + run to produce recombinant circular plasmid."""
    bb_left = _syn_dna(300, seed=41)
    stuffer = _syn_dna(220, seed=42)
    bb_right = _syn_dna(1080, seed=43)
    vec_seq = bb_left + "GAATTC" + stuffer + "GGATCC" + bb_right

    ins_core, _ = _syn_orf(160, seed=44)
    ins_seq = _syn_dna(25, seed=45) + "GAATTC" + ins_core + "GGATCC" + _syn_dna(25, seed=46)

    vec_rec = SequenceRecord.from_sequence(
        vec_seq,
        id="nkl_syn_b4_vector",
        name="nkl_syn_b4_vector",
        topology="circular",
        features=[
            Feature(id="f_ori", type="rep_origin", label="nkl_syn_ori", start=800, end=1200, strand=1)
        ],
    )
    ins_rec = SequenceRecord.from_sequence(
        ins_seq,
        id="nkl_syn_b4_insert",
        name="nkl_syn_b4_insert",
        topology="linear",
        features=[
            Feature(id="f_ins", type="CDS", label="nkl_syn_cargo", start=31, end=31 + len(ins_core), strand=1)
        ],
    )

    app = create_daemon_app(workspace_root=tmp_path)
    headers = _auth_headers(app)
    payload = {
        "inputs": {
            "vector": "nkl_syn_b4_vector",
            "insert": "nkl_syn_b4_insert",
            "vector_enzymes": "EcoRI, BamHI",
            "insert_enzymes": "EcoRI, BamHI",
            "product_name": "nkl_syn_b4_recombinant",
        },
        "open_records": _open_map(vec_rec, ins_rec),
    }

    with TestClient(app) as client:
        prev = client.post(
            "/api/wizards/restriction_ligation/preview",
            headers=headers,
            json=payload,
        )
        assert prev.status_code == 200, prev.text
        assert prev.json()["tx_id"] is None

        run = client.post(
            "/api/wizards/restriction_ligation/run",
            headers=headers,
            json=payload,
        )
        assert run.status_code == 200, run.text
        rjson = run.json()
        assert rjson["status"] in ("ok", "warning"), rjson
        assert rjson["tx_id"]

        recomb = _construct_by_id(rjson, "nkl_syn_b4_recombinant")
        assert recomb["topology"] == "circular"
        expected_len = len(bb_left) + 6 + len(ins_core) + 6 + len(bb_right)
        assert len(_rec_seq(recomb)) == expected_len
        assert len(rjson["gel_lanes"]) >= 2
        assert len(_table_by_id(rjson, "selected_fragments")["rows"]) >= 2


# ---------------------------------------------------------------------------
# B5: Gibson/HiFi & Golden Gate MoClo assemblies
# ---------------------------------------------------------------------------


def test_b5_gibson_and_golden_gate_moclo_assemblies(tmp_path: Path) -> None:
    """B5: Run gibson_hifi and golden_gate_moclo wizards (preview + run) on synthetic parts."""
    ov1 = _syn_dna(30, seed=51)
    ov2 = _syn_dna(30, seed=52)
    ov3 = _syn_dna(30, seed=53)
    core_v = _syn_dna(520, seed=54)
    core_a = _syn_dna(360, seed=55)
    core_b = _syn_dna(400, seed=56)

    gib_v = SequenceRecord.from_sequence(ov3 + core_v + ov1, id="nkl_syn_gib_vec", topology="linear")
    gib_a = SequenceRecord.from_sequence(ov1 + core_a + ov2, id="nkl_syn_gib_partA", topology="linear")
    gib_b = SequenceRecord.from_sequence(ov2 + core_b + ov3, id="nkl_syn_gib_partB", topology="linear")

    gib_payload = {
        "inputs": {
            "fragments": ["nkl_syn_gib_vec", "nkl_syn_gib_partA", "nkl_syn_gib_partB"],
            "circular_output": True,
            "product_name": "nkl_syn_gib_assembled",
        },
        "settings_overrides": {"min_overlap_bp": 20},
        "open_records": _open_map(gib_v, gib_a, gib_b),
    }

    gg_core1 = _syn_dna(500, seed=57)
    gg_core2 = _syn_dna(260, seed=58)
    gg_core3 = _syn_dna(320, seed=59)

    part_vec = SequenceRecord.from_sequence(
        _syn_dna(15, seed=60) + "GGTCTCA" + "GCTT" + gg_core1 + "GGAG" + "TGAGACC" + _syn_dna(15, seed=61),
        id="nkl_syn_gg_acceptor",
        topology="linear",
    )
    part_prom = SequenceRecord.from_sequence(
        _syn_dna(15, seed=62) + "GGTCTCA" + "GGAG" + gg_core2 + "AATG" + "TGAGACC" + _syn_dna(15, seed=63),
        id="nkl_syn_gg_prom",
        topology="linear",
    )
    part_cds = SequenceRecord.from_sequence(
        _syn_dna(15, seed=64) + "GGTCTCA" + "AATG" + gg_core3 + "GCTT" + "TGAGACC" + _syn_dna(15, seed=65),
        id="nkl_syn_gg_cds",
        topology="linear",
    )

    gg_payload = {
        "inputs": {
            "parts": ["nkl_syn_gg_acceptor", "nkl_syn_gg_prom", "nkl_syn_gg_cds"],
            "enzyme": "BsaI",
            "product_name": "nkl_syn_gg_assembled",
        },
        "open_records": _open_map(part_vec, part_prom, part_cds),
    }

    app = create_daemon_app(workspace_root=tmp_path)
    headers = _auth_headers(app)
    with TestClient(app) as client:
        # 1. Gibson HiFi preview + run
        g_prev = client.post("/api/wizards/gibson_hifi/preview", headers=headers, json=gib_payload)
        assert g_prev.status_code == 200, g_prev.text
        assert g_prev.json()["tx_id"] is None

        g_run = client.post("/api/wizards/gibson_hifi/run", headers=headers, json=gib_payload)
        assert g_run.status_code == 200, g_run.text
        gr = g_run.json()
        assert gr["status"] == "ok", gr
        assert gr["tx_id"]
        gib_asm = _construct_by_id(gr, "nkl_syn_gib_assembled")
        assert gib_asm["topology"] == "circular"
        expected_gib_len = len(core_v) + len(core_a) + len(core_b) + 90
        assert len(_rec_seq(gib_asm)) == expected_gib_len
        assert len(_table_by_id(gr, "junction_qc")["rows"]) == 3

        # 2. Golden Gate MoClo preview + run
        gg_prev = client.post(
            "/api/wizards/golden_gate_moclo/preview",
            headers=headers,
            json=gg_payload,
        )
        assert gg_prev.status_code == 200, gg_prev.text
        assert gg_prev.json()["tx_id"] is None

        gg_run = client.post(
            "/api/wizards/golden_gate_moclo/run",
            headers=headers,
            json=gg_payload,
        )
        assert gg_run.status_code == 200, gg_run.text
        ggr = gg_run.json()
        assert ggr["status"] in ("ok", "warning"), ggr
        assert ggr["tx_id"]
        gg_asm = _construct_by_id(ggr, "nkl_syn_gg_assembled")
        assert gg_asm["topology"] == "circular"
        expected_gg_len = len(gg_core1) + len(gg_core2) + len(gg_core3) + 12
        assert len(_rec_seq(gg_asm)) == expected_gg_len
        assert len(_table_by_id(ggr, "overhang_fidelity")["rows"]) == 3
        assert client.get("/api/journal", headers=headers).json()["count"] >= 2


# ---------------------------------------------------------------------------
# B6: Structure-guided 3D mutagenesis wizard
# ---------------------------------------------------------------------------


def test_b6_structure_guided_3d_mutagenesis_wizard(tmp_path: Path) -> None:
    """B6: Mutate a Structure3DRef-linked synthetic CDS codon and verify mutant + primers."""
    cds_seq, orig_prot = _syn_orf(70, seed=71, pinned_codons={9: "AAG"})
    assert orig_prot[9] == "K"
    flank_l = _syn_dna(200, seed=72)
    flank_r = _syn_dna(350, seed=73)
    vec_seq = flank_l + cds_seq + flank_r
    cds_start = len(flank_l)
    cds_end = cds_start + len(cds_seq)

    plasmid = SequenceRecord.from_sequence(
        vec_seq,
        id="nkl_syn_b6_plasmid",
        name="nkl_syn_b6_plasmid",
        topology="circular",
        features=[
            Feature(
                id="cds_b6",
                type="CDS",
                label="nkl_syn_b6_enzyme",
                start=cds_start,
                end=cds_end,
                strand=1,
                qualifiers={"gene": "nkl_syn_b6_enzyme"},
            )
        ],
        structures_3d=[
            Structure3DRef(
                id="nkl_syn_struct_a",
                source="pdb",
                chain="A",
                residue_offset=1,
                dna_start=cds_start,
                dna_end=cds_end,
            )
        ],
    )

    payload = {
        "inputs": {
            "construct": "nkl_syn_b6_plasmid",
            "edit_mode": "codon_swap",
            "residue_index": 10,
            "target_aa": "A",
            "product_name": "nkl_syn_b6_K10A",
        },
        "open_records": _open_map(plasmid),
        "active_construct_id": "nkl_syn_b6_plasmid",
    }

    app = create_daemon_app(workspace_root=tmp_path)
    headers = _auth_headers(app)
    with TestClient(app) as client:
        prev = client.post("/api/wizards/mutagenesis_3d/preview", headers=headers, json=payload)
        assert prev.status_code == 200, prev.text
        assert prev.json()["tx_id"] is None

        run = client.post("/api/wizards/mutagenesis_3d/run", headers=headers, json=payload)
        assert run.status_code == 200, run.text
        rjson = run.json()
        assert rjson["status"] in ("ok", "warning"), rjson
        assert rjson["tx_id"]

        mutant = _construct_by_id(rjson, "nkl_syn_b6_K10A")
        mut_cds = _rec_seq(mutant)[cds_start:cds_end]
        mut_prot = _translate_dna_exact(mut_cds)
        assert mut_prot[9] == "A"
        assert mut_prot[:9] == orig_prot[:9]
        assert mut_prot[10:] == orig_prot[10:]
        sdm_tbl = _table_by_id(rjson, "sdm_primers")
        assert len(sdm_tbl["rows"]) == 2
        assert len(rjson["molstar_annotations"]) >= 1


# ---------------------------------------------------------------------------
# B7: CRISPR SpCas9 HDR knock-in wizard
# ---------------------------------------------------------------------------


def test_b7_crispr_spcas9_hdr_knockin_wizard(tmp_path: Path) -> None:
    """B7: Rank SpCas9 NGG PAM gRNAs and generate HDR knock-in donor + edited locus."""
    up = _syn_dna(380, seed=81)
    pam_zone = "AGTCAGTCAGTCAGTCAGTCAGG" + "TGCATGCATGCATGCATGCAAGG" + "CCATGACTGACTGACTGACTTGG"
    down = _syn_dna(420, seed=82)
    locus_seq = up + pam_zone + down

    locus = SequenceRecord.from_sequence(
        locus_seq,
        id="nkl_syn_b7_locus",
        name="nkl_syn_b7_locus",
        topology="linear",
        features=[
            Feature(id="f_locus_exon", type="exon", label="nkl_syn_exon1", start=150, end=700, strand=1)
        ],
    )
    tag_seq = _syn_dna(66, seed=83)

    payload = {
        "inputs": {
            "locus": "nkl_syn_b7_locus",
            "target_start": 370,
            "target_end": 460,
            "cas_system": "SpCas9_NGG",
            "hdr_edit_pos": 415,
            "hdr_replace_len": 0,
            "hdr_alt_sequence": tag_seq,
        },
        "open_records": _open_map(locus),
    }

    app = create_daemon_app(workspace_root=tmp_path)
    headers = _auth_headers(app)
    with TestClient(app) as client:
        prev = client.post("/api/wizards/crispr_hdr/preview", headers=headers, json=payload)
        assert prev.status_code == 200, prev.text
        assert prev.json()["tx_id"] is None

        run = client.post("/api/wizards/crispr_hdr/run", headers=headers, json=payload)
        assert run.status_code == 200, run.text
        rjson = run.json()
        assert rjson["status"] == "ok", rjson
        assert rjson["tx_id"]

        sgrna_tbl = _table_by_id(rjson, "sgrna_candidates")
        assert len(sgrna_tbl["rows"]) >= 1
        assert any(
            str(row.get("pam", row.get("PAM", ""))).endswith("GG")
            for row in sgrna_tbl["rows"]
        )
        assert len(_table_by_id(rjson, "hdr_template")["rows"]) >= 1

        donor = _construct_by_id(rjson, "nkl_syn_b7_locus_hdr_donor")
        assert tag_seq in _rec_seq(donor)
        assert len(rjson["constructs"]) >= 2


# ---------------------------------------------------------------------------
# B8: Sanger trace / read alignment & verification wizard
# ---------------------------------------------------------------------------


def test_b8_sanger_trace_alignment_and_verification_wizard(tmp_path: Path) -> None:
    """B8: Align matching + mutated synthetic reads to reference and inspect variant calls."""
    ref_seq = _syn_dna(1400, seed=91)
    ref = SequenceRecord.from_sequence(
        ref_seq,
        id="nkl_syn_b8_ref",
        name="nkl_syn_b8_ref",
        topology="circular",
    )
    read_match = ref_seq[120:620]
    read_del = ref_seq[600:800] + ref_seq[804:1100]

    reads_payload = [
        {"name": "nkl_syn_b8_read_clean", "sequence": read_match, "strand": 1},
        {"name": "nkl_syn_b8_read_mut", "sequence": read_del, "strand": 1},
    ]

    payload = {
        "inputs": {
            "reference": "nkl_syn_b8_ref",
            "reads": reads_payload,
        },
        "open_records": _open_map(ref),
    }

    app = create_daemon_app(workspace_root=tmp_path)
    headers = _auth_headers(app)
    with TestClient(app) as client:
        prev = client.post(
            "/api/wizards/sequence_verification/preview",
            headers=headers,
            json=payload,
        )
        assert prev.status_code == 200, prev.text
        assert prev.json()["tx_id"] is None

        run = client.post(
            "/api/wizards/sequence_verification/run",
            headers=headers,
            json=payload,
        )
        assert run.status_code == 200, run.text
        rjson = run.json()
        assert rjson["tx_id"]
        assert rjson["status"] in ("ok", "warning")

        reads_tbl = _table_by_id(rjson, "read_alignments")
        assert len(reads_tbl["rows"]) == 2
        statuses = {row["read_id"]: row["status"] for row in reads_tbl["rows"]}
        assert statuses["nkl_syn_b8_read_clean"] == "PASS"
        assert statuses["nkl_syn_b8_read_mut"] in ("WARNING", "FAIL")

        var_tbl = _table_by_id(rjson, "variants")
        assert len(var_tbl["rows"]) >= 1
        assert any(str(row.get("kind", "")).startswith("DEL") for row in var_tbl["rows"])
        assert len(_table_by_id(rjson, "coverage_gaps")["rows"]) >= 1


# ---------------------------------------------------------------------------
# B9: High-throughput 96-well plate campaign wizard
# ---------------------------------------------------------------------------


def test_b9_high_throughput_96_well_plate_campaign_wizard(tmp_path: Path) -> None:
    """B9: Batch-design a multi-construct 96-well plate campaign and export artifacts."""
    vec1 = SequenceRecord.from_sequence(_syn_dna(900, seed=94), id="nkl_syn_ht_vec1", topology="circular")
    vec2 = SequenceRecord.from_sequence(_syn_dna(950, seed=95), id="nkl_syn_ht_vec2", topology="circular")
    ins1 = SequenceRecord.from_sequence(_syn_dna(320, seed=96), id="nkl_syn_ht_ins1", topology="linear")
    ins2 = SequenceRecord.from_sequence(_syn_dna(380, seed=97), id="nkl_syn_ht_ins2", topology="linear")

    payload = {
        "inputs": {
            "vectors": ["nkl_syn_ht_vec1", "nkl_syn_ht_vec2"],
            "inserts": ["nkl_syn_ht_ins1", "nkl_syn_ht_ins2"],
            "edits": "WT, GCTGCT",
            "assembly_method": "gibson",
            "plate_format": "96",
            "campaign_name": "nkl_syn_b9_plate",
        },
        "out_dir": "campaigns/b9_plate",
        "open_records": _open_map(vec1, vec2, ins1, ins2),
    }

    app = create_daemon_app(workspace_root=tmp_path)
    headers = _auth_headers(app)
    with TestClient(app) as client:
        prev = client.post(
            "/api/wizards/high_throughput_campaign/preview",
            headers=headers,
            json=payload,
        )
        assert prev.status_code == 200, prev.text
        assert prev.json()["tx_id"] is None
        assert not (tmp_path / "campaigns").exists()

        run = client.post(
            "/api/wizards/high_throughput_campaign/run",
            headers=headers,
            json=payload,
        )
        assert run.status_code == 200, run.text
        rjson = run.json()
        assert rjson["status"] == "ok", rjson
        assert rjson["tx_id"]

        heatmap = rjson["plate_heatmap"]
        assert isinstance(heatmap, dict)
        assert heatmap.get("plate_format") == 96
        wells = heatmap.get("wells", [])
        assert len(wells) == 8
        assert [w["well"] for w in wells] == [f"A{i:02d}" for i in range(1, 9)]

        plate_tbl = _table_by_id(rjson, "campaign_plate")
        assert len(plate_tbl["rows"]) == 8
        assert {"fwd_primer", "rev_primer", "status", "score"}.issubset(set(plate_tbl["columns"]))

        assert len(rjson["artifacts"]) >= 2
        for art in rjson["artifacts"]:
            art_path = Path(art["path"])
            if not art_path.is_absolute():
                art_path = tmp_path / art_path
            assert art_path.is_file()


# ---------------------------------------------------------------------------
# B10: Fred autonomous UI + workspace + wizard + byte-for-byte journal undo
# ---------------------------------------------------------------------------


def _start_mock_openai_sse_server(
    tool_calls_turn1: list[dict[str, Any]],
    final_answer_text: str,
) -> tuple[ThreadingHTTPServer, int, list[dict[str, Any]]]:
    """Run an in-process OpenAI-compatible SSE mock server on 127.0.0.1:0."""
    captured_requests: list[dict[str, Any]] = []
    turn_lock = threading.Lock()
    state = {"turn": 0}

    class _Handler(BaseHTTPRequestHandler):
        def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
            return

        def do_POST(self) -> None:  # noqa: N802
            length = int(self.headers.get("Content-Length", "0"))
            raw = self.rfile.read(length) if length else b"{}"
            req_json = json.loads(raw.decode("utf-8"))
            captured_requests.append(req_json)

            with turn_lock:
                cur_turn = state["turn"]
                state["turn"] += 1

            if cur_turn == 0:
                chunks = []
                for idx, tc in enumerate(tool_calls_turn1):
                    args_str = json.dumps(tc["arguments"])
                    chunks.append(
                        {
                            "choices": [
                                {
                                    "index": 0,
                                    "delta": {
                                        "tool_calls": [
                                            {
                                                "index": idx,
                                                "id": tc["id"],
                                                "type": "function",
                                                "function": {
                                                    "name": tc["name"],
                                                    "arguments": args_str,
                                                },
                                            }
                                        ]
                                    },
                                }
                            ]
                        }
                    )
                chunks.append({"choices": [{"index": 0, "delta": {}, "finish_reason": "tool_calls"}]})
            else:
                chunks = [
                    {"choices": [{"index": 0, "delta": {"content": final_answer_text}}]},
                    {"choices": [{"index": 0, "delta": {}, "finish_reason": "stop"}]},
                ]

            body = _sse_bytes(chunks)
            self.send_response(200)
            self.send_header("Content-Type", "text/event-stream")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

    server = ThreadingHTTPServer(("127.0.0.1", 0), _Handler)
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    return server, port, captured_requests


def test_b10_fred_autonomous_ui_wizard_workspace_and_journal_undo(tmp_path: Path) -> None:
    """B10: Drive Fred via local mock OpenAI HTTP server; verify autonomous tools & atomic revert."""
    ui_dir = _copy_ui_configs_to_workspace(tmp_path)
    ui_toml = ui_dir / "ui_settings.toml"
    notes_dir = tmp_path / "notes"
    notes_dir.mkdir(parents=True, exist_ok=True)
    note_file = notes_dir / "lab_log.md"
    note_file.write_text("# Lab Log\n\nInitial baseline note.\n", encoding="utf-8")

    pre_ui_bytes = ui_toml.read_bytes()
    pre_note_bytes = note_file.read_bytes()
    repo_ui_before = (REPO_ROOT / "configs" / "ui_settings.toml").read_bytes()

    tpl_seq = _syn_dna(1000, seed=110)
    tpl = SequenceRecord.from_sequence(
        tpl_seq,
        id="nkl_syn_b10_tpl",
        name="nkl_syn_b10_tpl",
        topology="circular",
    )
    tpl_dict = tpl.model_dump(mode="json", by_alias=True)

    tool_calls_turn1 = [
        {
            "id": "call_b10_ui_pane",
            "name": "ui_control",
            "arguments": {"input": {"action": "open_pane", "pane": "gel"}},
        },
        {
            "id": "call_b10_ui_settings",
            "name": "ui_control",
            "arguments": {
                "input": {
                    "action": "update_settings",
                    "fred_dock_width_px": 495,
                    "settings_patch": {"sequence_view": {"bases_per_row": 80}},
                }
            },
        },
        {
            "id": "call_b10_ws_create",
            "name": "workspace_ops",
            "arguments": {
                "input": {
                    "action": "write_file",
                    "path": "artifacts/b10_summary.md",
                    "content": "# B10 Autonomous Run\n\nConstruct amplicon prepared.\n",
                }
            },
        },
        {
            "id": "call_b10_ws_edit",
            "name": "workspace_ops",
            "arguments": {
                "input": {
                    "action": "write_file",
                    "path": "notes/lab_log.md",
                    "content": "# Lab Log\n\nUpdated autonomously by Fred.\n",
                }
            },
        },
        {
            "id": "call_b10_wizard",
            "name": "wizard_run",
            "arguments": {
                "input": {
                    "action": "run",
                    "wizard_id": "pcr_primer",
                    "inputs": {
                        "template": "nkl_syn_b10_tpl",
                        "target_start": 120,
                        "target_end": 540,
                        "product_name": "nkl_syn_b10_amplicon",
                    },
                }
            },
        },
    ]

    server, port, captured_reqs = _start_mock_openai_sse_server(
        tool_calls_turn1,
        "B10 workflow completed autonomously with gel pane, settings, notes, and PCR amplicon.",
    )

    try:
        profile = LLMProfile(
            name="mock_b10_local",
            base_url=f"http://127.0.0.1:{port}/v1",
            model="mock-b10",
            temperature=0.0,
            max_tokens=1024,
        )

        def _fred_factory(*, registry, recorder, workspace_root):
            return FredAgent(
                profile=profile,
                registry=registry,
                recorder=recorder,
                workspace_root=workspace_root,
                api_key="sk-local-mock",
            )

        app = create_daemon_app(workspace_root=tmp_path, fred_agent_factory=_fred_factory)
        headers = _auth_headers(app)

        with TestClient(app) as client:
            ui_now = client.get("/api/ui/settings", headers=headers).json()["settings"]
            assert ui_now["fred"]["confirm_policy"] == "autonomous_tracked"

            with client.websocket_connect(f"/api/fred/ws?token={app.state.session_token}") as ws:
                ws.send_json(
                    {
                        "type": "sync_state",
                        "replace": True,
                        "active_construct_id": "nkl_syn_b10_tpl",
                        "open_records": [tpl_dict],
                        "context": {"confirm_policy": "autonomous_tracked"},
                    }
                )
                ack = ws.receive_json()
                assert ack["type"] == "sync_ack"

                pre_open_records = {
                    cid: rec.model_dump(mode="json", by_alias=True)
                    for cid, rec in app.state.open_records.items()
                }
                assert set(pre_open_records.keys()) == {"nkl_syn_b10_tpl"}

                ws.send_json(
                    {
                        "type": "prompt",
                        "prompt": (
                            "Open the gel pane, widen dock to 495px, write B10 summary and log, "
                            "and design PCR primers on nkl_syn_b10_tpl."
                        ),
                    }
                )

                events: list[dict[str, Any]] = []
                while True:
                    ev = ws.receive_json()
                    events.append(ev)
                    if ev.get("type") in ("assistant_done", "error"):
                        break

            ev_types = [e.get("type") for e in events]
            assert "error" not in ev_types, events
            assert "assistant_done" in ev_types
            assert "ui_command" in ev_types
            assert "ui_settings_updated" in ev_types
            assert "journal_tx" in ev_types

            finished_tools = [e for e in events if e.get("type") == "tool_call_finished"]
            assert len(finished_tools) == 5
            assert all(e.get("status") == "ok" for e in finished_tools), finished_tools

            assert len(captured_reqs) == 2

            art_file = tmp_path / "artifacts" / "b10_summary.md"
            assert art_file.is_file()
            assert note_file.read_bytes() != pre_note_bytes
            assert ui_toml.read_bytes() != pre_ui_bytes
            assert "nkl_syn_b10_amplicon" in app.state.open_records

            journal_res = client.get("/api/journal", headers=headers).json()
            entries = journal_res["entries"]
            assert len(entries) >= 4
            for entry in entries:
                if not entry.get("reverted"):
                    rev = client.post(
                        f"/api/journal/{entry['tx_id']}/revert",
                        headers=headers,
                    )
                    assert rev.status_code == 200, rev.text

            assert not art_file.exists()
            assert note_file.read_bytes() == pre_note_bytes
            assert ui_toml.read_bytes() == pre_ui_bytes
            post_open_records = {
                cid: rec.model_dump(mode="json", by_alias=True)
                for cid, rec in app.state.open_records.items()
            }
            assert post_open_records == pre_open_records
            assert (REPO_ROOT / "configs" / "ui_settings.toml").read_bytes() == repo_ui_before
    finally:
        server.shutdown()
        server.server_close()
