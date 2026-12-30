"""Workspace, sequence, history, and UI asset routes for `nuklain-daemon`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import base64
import binascii
import hmac
import json
import math
import mimetypes
import os
import random
from pathlib import Path
from typing import Any, Literal

from fastapi import APIRouter, Depends, HTTPException, Query
from fastapi.responses import HTMLResponse, Response
from pydantic import BaseModel, ValidationError

import nuklain.identity as _identity
from nuklain import ATTRIBUTION, __version__
from nuklain.daemon.routes._deps import (
    DaemonStateDep,
    _has_examples_segment,
    _resolve_daemon_ui_config_dir,
    _resolve_safe_workspace_path,
    require_bearer,
)
from nuklain.daemon.ui_assets import ensure_ui_dist, resolve_ui_dist_dir
from nuklain.history.dag import checkout_state, record_operation
from nuklain.history.protocol import (
    build_cloning_protocol,
    build_construct_pedigree,
    compute_ancestor_provenance_spans,
    export_cloning_protocol,
)
from nuklain.io.dispatch import (
    detect_format,
    load_sequence,
    loads_sequence,
    normalize_format,
    save_sequence,
)
from nuklain.io.nkl_json import save_nkl
from nuklain.model.intervals import reverse_complement
from nuklain.model.sequence import Feature, Primer, SequenceRecord, Structure3DRef
from nuklain.ui_config import load_ui_config

_SKIP_WALK_DIRS: frozenset[str] = frozenset(
    {
        ".git",
        ".pixi",
        ".nuklain",
        ".workspace",
        ".venv",
        "venv",
        "node_modules",
        "target",
        "dist",
        "build",
        "__pycache__",
        ".pytest_cache",
        ".mypy_cache",
        ".ruff_cache",
        ".hypothesis",
    }
)

_ALLOWED_WORKSPACE_EXTS: frozenset[str] = frozenset(
    {
        ".nkl",
        ".nkl.gz",
        ".fa",
        ".fasta",
        ".fna",
        ".gb",
        ".gbk",
        ".embl",
        ".gff3",
        ".dna",
        ".rna",
        ".prot",
        ".ab1",
        ".abi",
        ".scf",
        ".fastq",
        ".fq",
        ".nklplan.toml",
    }
)

_ASSET_MEDIA_TYPES: dict[str, str] = {
    ".js": "application/javascript",
    ".mjs": "application/javascript",
    ".css": "text/css",
    ".svg": "image/svg+xml",
    ".html": "text/html",
    ".json": "application/json",
    ".png": "image/png",
    ".woff2": "font/woff2",
}

_CODON_TO_AA3: dict[str, str] = {
    "TTT": "PHE", "TTC": "PHE", "TTA": "LEU", "TTG": "LEU",
    "CTT": "LEU", "CTC": "LEU", "CTA": "LEU", "CTG": "LEU",
    "ATT": "ILE", "ATC": "ILE", "ATA": "ILE", "ATG": "MET",
    "GTT": "VAL", "GTC": "VAL", "GTA": "VAL", "GTG": "VAL",
    "TCT": "SER", "TCC": "SER", "TCA": "SER", "TCG": "SER",
    "CCT": "PRO", "CCC": "PRO", "CCA": "PRO", "CCG": "PRO",
    "ACT": "THR", "ACC": "THR", "ACA": "THR", "ACG": "THR",
    "GCT": "ALA", "GCC": "ALA", "GCA": "ALA", "GCG": "ALA",
    "TAT": "TYR", "TAC": "TYR", "TAA": "TER", "TAG": "TER",
    "CAT": "HIS", "CAC": "HIS", "CAA": "GLN", "CAG": "GLN",
    "AAT": "ASN", "AAC": "ASN", "AAA": "LYS", "AAG": "LYS",
    "GAT": "ASP", "GAC": "ASP", "GAA": "GLU", "GAG": "GLU",
    "TGT": "CYS", "TGC": "CYS", "TGA": "TER", "TGG": "TRP",
    "CGT": "ARG", "CGC": "ARG", "CGA": "ARG", "CGG": "ARG",
    "AGT": "SER", "AGC": "SER", "AGA": "ARG", "AGG": "ARG",
    "GGT": "GLY", "GGC": "GLY", "GGA": "GLY", "GGG": "GLY",
}

_SYN_CODONS: tuple[str, ...] = (
    "ATG", "GCT", "AGC", "AAA", "GGT", "GAA", "CTG", "TTC",
    "ACT", "GGT", "GTG", "GTT", "CCG", "ATT", "CTG", "GTG",
    "GAA", "CTG", "GAT", "GGC", "GAT", "GTG", "AAC", "GGT",
    "CAC", "AAA", "TTC", "AGC", "GTG", "CGT", "GGC", "GAA",
    "GGT", "GAA", "GGT", "GAT", "GCG", "ACC", "AAC", "GGC",
)


class SequenceOpenRequest(BaseModel):
    """JSON body accepted by `POST /api/sequences/open` and `/api/constructs/import`."""

    path: str | None = None
    content: str | None = None
    content_base64: str | None = None
    filename: str | None = None
    format: str | None = None
    name: str | None = None


class ConstructSyncRequest(BaseModel):
    """JSON body accepted by `POST /api/constructs/sync` for SHA-256 delta synchronization."""

    construct_hashes: dict[str, str] = {}
    open_records: dict[str, Any] | list[dict[str, Any]] | None = None
    replace: bool = False
    active_construct_id: str | None = None
    context: dict[str, Any] | None = None


class HistoryPedigreeRequest(BaseModel):
    """JSON body accepted by `POST /api/history/pedigree`."""

    record: dict[str, Any] | None = None
    record_id: str | None = None


class HistoryProtocolRequest(BaseModel):
    """JSON body accepted by `POST /api/history/protocol`."""

    record: dict[str, Any] | None = None
    record_id: str | None = None
    format: Literal["md", "html", "json"] = "md"
    save_to_workspace: bool = False
    output_path: str | None = None


class SequenceSaveRequest(BaseModel):
    """JSON body accepted by `POST /api/sequences/save`."""

    record: dict[str, Any]
    path: str
    format: str | None = None


class HistoryCheckoutRequest(BaseModel):
    """JSON body accepted by `POST /api/history/checkout`."""

    record: dict[str, Any] | None = None
    record_id: str | None = None
    target_op_id: str | None = None


def _workspace_file_ext(filename: str) -> str | None:
    low = filename.lower()
    if low.endswith(".nkl.gz"):
        return ".nkl.gz"
    if low.endswith(".nklplan.toml"):
        return ".nklplan.toml"
    suffix = Path(low).suffix
    return suffix if suffix in _ALLOWED_WORKSPACE_EXTS else None


def _sniff_inline_format(content: str, name: str | None) -> str | None:
    if name:
        try:
            return detect_format(Path(name))
        except ValueError:
            pass
    stripped = content.lstrip()
    if stripped.startswith("{"):
        try:
            parsed = json.loads(stripped)
        except json.JSONDecodeError:
            parsed = None
        if isinstance(parsed, dict):
            if parsed.get("schema") == "nkl/1.0":
                return "nkl"
            if "sequences" in parsed:
                return "opencloning"
    if stripped.startswith(">"):
        return "fasta"
    if stripped.startswith("LOCUS"):
        return "genbank"
    if stripped.startswith("ID   "):
        return "embl"
    if stripped.startswith("##gff-version"):
        return "gff3"
    return None


def _open_inline_sequence(
    *,
    content: str,
    fmt: str | None,
    name: str | None,
) -> SequenceRecord:
    if not content.strip():
        raise ValueError("Inline `content` must not be empty.")
    rec_id = Path(name).stem if name else None
    ext_hint = Path(name).suffix if name else None
    resolved_fmt = normalize_format(fmt) if fmt else _sniff_inline_format(content, name)
    if resolved_fmt is not None:
        rec = loads_sequence(content, resolved_fmt, record_id=rec_id, ext_hint=ext_hint)
    else:
        clean = "".join(content.split()).upper()
        if not clean or not all(ch in "ATGCRYSWKMBDHVNU" for ch in clean):
            raise ValueError("Unable to infer sequence format from inline content.")
        rec = SequenceRecord.from_sequence(
            clean,
            id=rec_id or "inline_record",
            name=name,
            topology="linear",
        )
    if name and rec.name is None and rec.id != name:
        rec = rec.model_copy(update={"name": name})
    return rec


def _build_demo_construct() -> tuple[SequenceRecord, list[dict[str, Any]]]:
    """Deterministically build the 5,400 bp `nkl_syn_workbench` record and 240 C-alpha residues."""
    rng = random.Random(4201)
    bases = ["A", "T", "G", "C"]
    seq_chars = [rng.choice(bases) for _ in range(5400)]

    def _write_span(start: int, motif: str) -> None:
        for offset, ch in enumerate(motif):
            seq_chars[(start + offset) % 5400] = ch

    _write_span(380, "TTGACAATTAATCATCGGCTCGTATAATGTGTGG")
    _write_span(490, "AAAAAAAAAAAA")
    _write_span(520, "AAGGAGGT")
    _write_span(560, "GAATTC")

    orf_codons: list[str] = ["ATG"]
    for idx in range(1, 240):
        orf_codons.append(_SYN_CODONS[(idx * 7 + 3) % len(_SYN_CODONS)])
    orf_dna = "".join(orf_codons)
    _write_span(600, orf_dna)
    _write_span(1320, "TAAGGATCCACTAGTAAGCTTGAGCTCGGTACC")

    base_seq = "".join(seq_chars)
    syn_fwd_seq = base_seq[576:600]
    syn_rev_seq = reverse_complement(base_seq[1320:1344], molecule="DNA")

    base_features = [
        Feature(
            id="syn_promoter_1",
            start=380,
            end=480,
            strand=1,
            type="promoter",
            label="syn_promoter_1",
            color="#059669",
        ),
        Feature(
            id="syn_rbs_1",
            start=520,
            end=560,
            strand=1,
            type="rbs",
            label="syn_rbs_1",
            color="#0D9488",
        ),
        Feature(
            id="syn_orf_reporter",
            start=600,
            end=1320,
            strand=1,
            type="CDS",
            label="syn_orf_reporter",
            color="#2563EB",
        ),
        Feature(
            id="syn_term_1",
            start=1360,
            end=1480,
            strand=1,
            type="terminator",
            label="syn_term_1",
            color="#DC2626",
        ),
        Feature(
            id="syn_ori_col",
            start=2400,
            end=3100,
            strand=1,
            type="rep_origin",
            label="syn_ori_col",
            color="#D97706",
        ),
        Feature(
            id="syn_reg_origin",
            start=5150,
            end=180,
            strand=1,
            type="regulatory",
            label="syn_reg_origin",
            color="#10B981",
        ),
    ]
    base_primers = [
        Primer(
            id="syn_fwd_1",
            name="syn_fwd_1",
            sequence=syn_fwd_seq,
            start=576,
            end=600,
            strand=1,
            tail_len=0,
            tm=61.4,
        ),
        Primer(
            id="syn_rev_1",
            name="syn_rev_1",
            sequence=syn_rev_seq,
            start=1320,
            end=1344,
            strand=-1,
            tail_len=0,
            tm=62.1,
        ),
    ]
    base_structs = [
        Structure3DRef(
            id="struct_syn_1",
            source="synthetic_ca",
            chain="A",
            dna_start=600,
            dna_end=1320,
            residue_offset=1,
        )
    ]

    rec0 = SequenceRecord.from_sequence(
        base_seq,
        id="nkl_syn_workbench",
        name="nkl_syn_workbench",
        molecule="DNA",
        topology="circular",
        features=base_features,
        primers=base_primers,
        structures_3d=base_structs,
        notes="Deterministic synthetic demo construct for NuklAIn workbench.",
    )
    rec1 = record_operation(
        rec0,
        tool="seq_edit",
        actor="user",
        timestamp_utc="2026-01-01T00:01:00Z",
        params={"action": "optimize_kozak_mcs"},
        fwd=[{"rep": [490, 502, "GAATTCGCCACC"]}],
    )
    rec2 = record_operation(
        rec1,
        tool="annotate",
        actor="agent",
        timestamp_utc="2026-01-01T00:02:00Z",
        params={"feature_id": "syn_tag_n"},
        fwd=[
            {
                "feat_add": {
                    "id": "syn_tag_n",
                    "start": 570,
                    "end": 600,
                    "strand": 1,
                    "type": "misc_feature",
                    "label": "syn_tag_n",
                    "color": "#8B5CF6",
                }
            }
        ],
    )

    residues_3d: list[dict[str, Any]] = []
    for idx in range(240):
        codon = orf_dna[idx * 3 : idx * 3 + 3]
        res_name = _CODON_TO_AA3.get(codon, "ALA")
        if idx < 20:
            angle = idx * (100.0 * math.pi / 180.0)
            x = 2.3 * math.cos(angle)
            y = 2.3 * math.sin(angle)
            z = -18.0 + idx * 0.9
        elif idx < 220:
            barrel_idx = idx - 20
            strand_idx = barrel_idx // 20
            pos_in_strand = barrel_idx % 20
            theta = (strand_idx / 10.0) * 2.0 * math.pi + pos_in_strand * 0.03
            direction = 1.0 if strand_idx % 2 == 0 else -1.0
            frac = pos_in_strand / 19.0
            z = direction * (-15.0 + 30.0 * frac)
            radius = 10.5 + 0.6 * math.sin(pos_in_strand * math.pi / 19.0)
            x = radius * math.cos(theta)
            y = radius * math.sin(theta)
        else:
            helix_idx = idx - 220
            angle = helix_idx * (100.0 * math.pi / 180.0)
            x = 2.3 * math.cos(angle)
            y = 2.3 * math.sin(angle)
            z = -14.0 + helix_idx * 1.45

        residues_3d.append(
            {
                "x": round(x, 3),
                "y": round(y, 3),
                "z": round(z, 3),
                "resSeq": idx + 1,
                "resName": res_name,
                "chain": "A",
            }
        )

    return rec2, residues_3d


def _sniff_upload_format(filename: str | None, requested_fmt: str | None) -> str:
    """Infer a supported `nuklain.io.dispatch` format from an uploaded filename or explicit format."""
    if requested_fmt:
        try:
            return normalize_format(requested_fmt)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
    if filename:
        safe_name = Path(filename).name
        if safe_name.lower().endswith(".nkl.gz"):
            return "nkl.gz"
        suffix = Path(safe_name).suffix.lower()
        if suffix in {".nkl", ".json"}:
            return "nkl"
        if suffix in {".fa", ".fasta", ".fna", ".prot"}:
            return "fasta"
        if suffix in {".gb", ".gbk", ".genbank"}:
            return "genbank"
        if suffix == ".embl":
            return "embl"
        if suffix == ".gff3":
            return "gff3"
        if suffix == ".dna":
            return "snapgene"
        if suffix == ".ab1":
            return "ab1"
        if suffix == ".abi":
            return "abi"
        if suffix == ".scf":
            return "scf"
        if suffix in {".fastq", ".fq"}:
            return "fastq"
        if suffix in {".tsv", ".csv"}:
            return suffix.lstrip(".")
    raise HTTPException(
        status_code=400,
        detail=(
            "Could not infer upload format; supply `format` or a recognized extension "
            "(.nkl, .gb, .fa, .dna, .embl, .gff3, .ab1, .abi, .scf, .fastq)."
        ),
    )


def _open_base64_upload(body: SequenceOpenRequest) -> SequenceRecord:
    """Decode a base64 local file upload (text or binary `.dna`/`.nkl.gz`/`.ab1`/`.scf`) into a `SequenceRecord`."""
    assert body.content_base64 is not None
    if body.filename:
        raw_parts = Path(body.filename.replace("\\", "/")).parts
        if _has_examples_segment(raw_parts):
            raise HTTPException(status_code=403, detail="Access to `Examples/` paths is forbidden.")
    try:
        raw_bytes = base64.b64decode(body.content_base64, validate=True)
    except (binascii.Error, ValueError) as exc:
        raise HTTPException(status_code=400, detail=f"Invalid base64 upload payload: {exc}") from exc

    fmt = _sniff_upload_format(body.filename, body.format)
    safe_name = Path(body.filename).name if body.filename else None
    rec_stem = Path(safe_name).stem if safe_name else None
    if rec_stem and rec_stem.lower().endswith(".nkl"):
        rec_stem = Path(rec_stem).stem

    binary_formats = {"snapgene", "nkl.gz", "ab1", "abi", "scf"}
    try:
        data: str | bytes = raw_bytes if fmt in binary_formats else raw_bytes.decode("utf-8")
        record = loads_sequence(
            data,
            fmt,
            record_id=body.name or rec_stem,
            ext_hint=Path(safe_name).suffix if safe_name else None,
        )
    except Exception as exc:
        raise HTTPException(status_code=400, detail=f"Failed to parse uploaded sequence ({fmt}): {exc}") from exc

    updates: dict[str, Any] = {}
    if body.name:
        updates["name"] = body.name
    elif safe_name and not record.name:
        updates["name"] = rec_stem
    if safe_name and safe_name.lower().endswith(".prot") and record.molecule != "PROTEIN":
        updates["molecule"] = "PROTEIN"
        updates["topology"] = "linear"
    return record.model_copy(update=updates) if updates else record


def _inject_bootstrap_html(
    html: str,
    *,
    token: str,
) -> str:
    payload = {
        "token": token,
        "version": __version__,
        "attribution": ATTRIBUTION,
    }
    safe_json = json.dumps(payload).replace("</", "<\\/")
    script = f"<script>window.__NUKLAIN_BOOTSTRAP__ = {safe_json};</script>"
    lower = html.lower()
    head_close = lower.find("</head>")
    if head_close != -1:
        return f"{html[:head_close]}{script}\n{html[head_close:]}"
    return f"{script}\n{html}"


def _fallback_index_html() -> str:
    return (
        "<!doctype html>\n"
        '<html lang="en">\n'
        "<head>\n"
        '  <meta charset="utf-8" />\n'
        "  <title>NuklAIn Workbench</title>\n"
        "</head>\n"
        "<body>\n"
        "  <main>\n"
        "    <h1>NuklAIn Workbench</h1>\n"
        f"    <p>{ATTRIBUTION}</p>\n"
        "    <p>UI bundle not built yet (<code>packages/ui/dist/index.html</code>).</p>\n"
        "  </main>\n"
        "</body>\n"
        "</html>\n"
    )


router = APIRouter()


@router.get("/api/health")
async def health(ctx: DaemonStateDep) -> dict[str, str]:
    return {
        "status": "ok",
        "version": __version__,
        "workspace_root": str(ctx.ws),
        "attribution": ATTRIBUTION,
    }


@router.get("/api/workspace/files", dependencies=[Depends(require_bearer)])
def list_workspace_files(ctx: DaemonStateDep) -> dict[str, Any]:
    ws = ctx.ws
    files: list[dict[str, Any]] = []
    for dirpath, dirnames, filenames in os.walk(ws, followlinks=False):
        current_dir = Path(dirpath)
        rel_dir = current_dir.relative_to(ws)
        depth = len(rel_dir.parts)
        if depth >= 3:
            dirnames[:] = []
        else:
            dirnames[:] = sorted(
                d
                for d in dirnames
                if d not in _SKIP_WALK_DIRS
                and d.lower() != "examples"
                and not d.endswith("_cache")
            )

        for fname in sorted(filenames):
            ext = _workspace_file_ext(fname)
            if ext is None:
                continue
            full = current_dir / fname
            if not full.is_file():
                continue
            rel = full.relative_to(ws)
            if _has_examples_segment(rel.parts):
                continue
            files.append(
                {
                    "path": rel.as_posix(),
                    "size": full.stat().st_size,
                    "ext": ext,
                }
            )

    files.sort(key=lambda item: str(item["path"]))
    return {"workspace_root": str(ws), "files": files}


@router.post("/api/sequences/open", dependencies=[Depends(require_bearer)])
def open_sequence(
    body: SequenceOpenRequest,
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    ws = ctx.ws
    api = ctx.api
    if body.path is not None and body.path.strip():
        resolved = _resolve_safe_workspace_path(ws, body.path)
        if not resolved.is_file():
            raise HTTPException(status_code=404, detail=f"File not found: `{body.path}`")
        try:
            rec = load_sequence(resolved, format=body.format)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        rel_path = resolved.relative_to(ws).as_posix()
        api.state.open_records[rec.id] = rec
        if rel_path.lower().endswith((".nkl", ".nkl.gz")):
            api.state.record_paths[rec.id] = resolved
        else:
            api.state.record_paths.pop(rec.id, None)
        return {
            "record": rec.model_dump(mode="json", by_alias=True),
            "path": rel_path,
        }

    if body.content is not None:
        try:
            rec = _open_inline_sequence(
                content=body.content,
                fmt=body.format,
                name=body.name,
            )
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        api.state.open_records[rec.id] = rec
        api.state.record_paths.pop(rec.id, None)
        return {
            "record": rec.model_dump(mode="json", by_alias=True),
            "path": None,
        }

    if body.content_base64:
        record = _open_base64_upload(body)
        api.state.open_records[record.id] = record
        api.state.active_construct_id = record.id
        api.state.record_paths.pop(record.id, None)
        return {
            "path": None,
            "record": record.model_dump(mode="json", by_alias=True),
        }
    raise HTTPException(
        status_code=400,
        detail="Either `path`, `content`, or `content_base64` must be provided.",
    )


@router.post("/api/constructs/import", dependencies=[Depends(require_bearer)])
def import_construct(
    body: SequenceOpenRequest,
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    return open_sequence(body, ctx)


@router.post("/api/sequences/save", dependencies=[Depends(require_bearer)])
def save_sequence_route(
    body: SequenceSaveRequest,
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    ws = ctx.ws
    api = ctx.api
    resolved = _resolve_safe_workspace_path(ws, body.path)
    try:
        rec = SequenceRecord.model_validate(body.record)
    except ValidationError as exc:
        raise HTTPException(status_code=422, detail=exc.errors()) from exc

    try:
        canon = normalize_format(body.format) if body.format else detect_format(resolved)
        if canon in {"nkl", "nkl.gz"}:
            save_nkl(rec, resolved, gzip_compress=(canon == "nkl.gz"))
        else:
            save_sequence(rec, resolved, format=canon, include_history=True)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc

    rel_path = resolved.relative_to(ws).as_posix()
    api.state.open_records[rec.id] = rec
    if canon in {"nkl", "nkl.gz"}:
        api.state.record_paths[rec.id] = resolved
    else:
        api.state.record_paths.pop(rec.id, None)

    return {
        "id": rec.id,
        "path": rel_path,
        "sha256": rec.current.sha256,
    }


@router.post("/api/sequences/demo", dependencies=[Depends(require_bearer)])
def open_demo_sequence(ctx: DaemonStateDep) -> dict[str, Any]:
    rec, residues_3d = _build_demo_construct()
    ctx.api.state.open_records[rec.id] = rec
    ctx.api.state.record_paths.pop(rec.id, None)
    return {
        "record": rec.model_dump(mode="json", by_alias=True),
        "residues_3d": residues_3d,
    }


@router.post("/api/constructs/sync", dependencies=[Depends(require_bearer)])
def sync_constructs_route(
    body: ConstructSyncRequest,
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    missing = ctx.sync_constructs_impl(
        construct_hashes=dict(body.construct_hashes),
        raw_open=body.open_records,
        replace=body.replace,
        active_construct_id=body.active_construct_id,
        context_obj=body.context,
    )
    return {
        "open_construct_ids": list(ctx.api.state.open_records.keys()),
        "missing_construct_ids": missing,
    }


@router.post("/api/history/checkout", dependencies=[Depends(require_bearer)])
async def history_checkout(
    body: HistoryCheckoutRequest,
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    api = ctx.api
    if body.record is not None:
        try:
            rec = SequenceRecord.model_validate(body.record)
        except ValidationError as exc:
            raise HTTPException(status_code=422, detail=exc.errors()) from exc
    elif body.record_id and body.record_id in api.state.open_records:
        rec = api.state.open_records[body.record_id]
    else:
        raise HTTPException(
            status_code=400,
            detail="Provide `record` payload or an open `record_id`.",
        )

    try:
        restored = checkout_state(rec, body.target_op_id)
    except (KeyError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc

    api.state.open_records[restored.id] = restored
    return {"record": restored.model_dump(mode="json", by_alias=True)}


@router.post("/api/history/pedigree", dependencies=[Depends(require_bearer)])
def history_pedigree_route(
    body: HistoryPedigreeRequest,
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    rec = ctx.resolve_record_for_history(body.record, body.record_id)
    cfg_dir = _resolve_daemon_ui_config_dir(ctx.ws, write=False)
    bundle = load_ui_config(cfg_dir)
    pedigree = build_construct_pedigree(rec)
    spans = compute_ancestor_provenance_spans(rec, palette=bundle.palettes.ancestor_palette)
    return {
        "pedigree": pedigree.model_dump(mode="json"),
        "provenance_spans": [sp.model_dump(mode="json") for sp in spans],
    }


@router.post("/api/history/protocol", dependencies=[Depends(require_bearer)])
def history_protocol_route(
    body: HistoryProtocolRequest,
    ctx: DaemonStateDep,
) -> dict[str, Any]:
    ws = ctx.ws
    rec = ctx.resolve_record_for_history(body.record, body.record_id)
    protocol = build_cloning_protocol(rec)
    markdown_str = export_cloning_protocol(rec, format="markdown")
    html_str = export_cloning_protocol(rec, format="html")
    saved_rel_path: str | None = None
    if body.save_to_workspace or body.output_path:
        if body.output_path and body.output_path.strip():
            target_path = _resolve_safe_workspace_path(ws, body.output_path.strip())
        else:
            raw_stem = (rec.name or rec.id or "construct").strip()
            safe_stem = "".join(
                ch if (ch.isalnum() or ch in {"_", "-", "."}) else "_"
                for ch in raw_stem
            ).strip("._-") or "construct"
            if safe_stem.lower() == "examples":
                safe_stem = "construct"
            ext = "md" if body.format == "md" else body.format
            target_path = _resolve_safe_workspace_path(ws, f"protocols/{safe_stem}_protocol.{ext}")
        target_path.parent.mkdir(parents=True, exist_ok=True)
        content_to_write = (
            html_str
            if body.format == "html"
            else export_cloning_protocol(rec, format="json")
            if body.format == "json"
            else markdown_str
        )
        target_path.write_text(content_to_write, encoding="utf-8", newline="\n")
        saved_rel_path = target_path.relative_to(ws).as_posix()
    return {
        "protocol": protocol.model_dump(mode="json"),
        "markdown": markdown_str,
        "html": html_str,
        "saved_path": saved_rel_path,
    }


@router.get("/", response_class=HTMLResponse)
def serve_ui_index(
    ctx: DaemonStateDep,
    token: str | None = Query(default=None),
) -> HTMLResponse:
    repo_root = _identity.find_repo_root(ctx.ws) or _identity.find_repo_root()
    dist_dir = ensure_ui_dist(repo_root=repo_root)
    index_path = dist_dir / "index.html" if dist_dir is not None else None
    if index_path is not None and index_path.is_file():
        html = index_path.read_text(encoding="utf-8")
    else:
        html = _fallback_index_html()

    valid_query_token = bool(token and hmac.compare_digest(token, ctx.session_token))
    if ctx.bootstrap_browser_token or valid_query_token:
        html = _inject_bootstrap_html(html, token=ctx.session_token)
        return HTMLResponse(content=html, headers={"Cache-Control": "no-store"})

    return HTMLResponse(content=html)


@router.get("/assets/{asset_path:path}")
def serve_ui_asset(
    asset_path: str,
    ctx: DaemonStateDep,
) -> Response:
    raw = asset_path.strip()
    if not raw or "\\" in raw:
        raise HTTPException(status_code=403, detail="Invalid asset path.")
    rel = Path(raw)
    if rel.is_absolute() or ".." in rel.parts or _has_examples_segment(rel.parts):
        raise HTTPException(status_code=403, detail="Asset path traversal forbidden.")

    repo_root = _identity.find_repo_root(ctx.ws) or _identity.find_repo_root()
    dist_dir = ensure_ui_dist(repo_root=repo_root) or resolve_ui_dist_dir(repo_root=repo_root)
    assets_root = (dist_dir / "assets").resolve()
    target = (assets_root / rel).resolve()
    if not target.is_relative_to(assets_root):
        raise HTTPException(status_code=403, detail="Asset path traversal forbidden.")
    if not target.is_file():
        raise HTTPException(status_code=404, detail=f"Asset not found: `{asset_path}`")

    suffix = target.suffix.lower()
    media_type = (
        _ASSET_MEDIA_TYPES.get(suffix)
        or mimetypes.guess_type(target.name)[0]
        or "application/octet-stream"
    )
    return Response(content=target.read_bytes(), media_type=media_type)
