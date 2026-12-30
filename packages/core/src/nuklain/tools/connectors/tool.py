"""Remote & offline biological database, vector library, and local/QBlast connector (`connectors` / CLI `fetch`).

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import contextlib
import contextvars
import html
import json
import os
import re
import shutil
import subprocess
import tempfile
import time
import tomllib
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Any

import httpx
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Seq import Seq

from nuklain import __version__
from nuklain.config import canonical_json_dumps, compute_settings_sha256
from nuklain.io.dispatch import load_sequence, load_sequences, save_sequence
from nuklain.model import (
    CircularInterval,
    Feature,
    MoleculeType,
    SequenceRecord,
    Structure3DRef,
    compute_seq_sha256,
    reverse_complement,
)
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.resources import resolve_config_dir, resolve_config_file
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.connectors.parsers import (
    _parse_fasta_fallback,
    parse_alphafold_json,
    parse_blast_output,
    parse_mmcif,
    parse_ncbi_payload,
    parse_qblast_put,
    parse_qblast_status,
    parse_rcsb_entry_json,
    parse_uniprot_payload,
)
from nuklain.tools.connectors.schema import (
    BlastHit,
    ConnectorProvider,
    InputModel,
    OutputModel,
    SearchHit,
    SettingsModel,
)

_MANIFEST = load_tool_manifest(__file__)

_HTTP_TRANSPORT_VAR: contextvars.ContextVar[httpx.BaseTransport | None] = contextvars.ContextVar(
    "nuklain_connectors_http_transport",
    default=None,
)

_BLOSUM62_CHARS = frozenset("ARNDCQEGHILKMFPSTWYVBZX*")
_WORKSPACE_BLAST_EXTS = frozenset(
    {".fa", ".fasta", ".fna", ".faa", ".gb", ".gbk", ".genbank", ".nkl", ".nkl.gz", ".embl"}
)
_SKIP_SCAN_DIRS = frozenset(
    {".git", ".pixi", ".nuklain", ".venv", "venv", "node_modules", "examples", "dist", "build", "__pycache__"}
)


@contextlib.contextmanager
def use_http_transport(transport: httpx.BaseTransport) -> Iterator[None]:
    """Bind an `httpx.BaseTransport` (e.g. `MockTransport`) for nested connector calls."""
    token = _HTTP_TRANSPORT_VAR.set(transport)
    try:
        yield
    finally:
        _HTTP_TRANSPORT_VAR.reset(token)


def _load_endpoints_config(workspace_root: Path) -> dict[str, dict[str, Any]]:
    """Load `configs/connectors/endpoints.toml`, preferring workspace override over repo/bundled root."""
    rel = Path("configs") / "connectors" / "endpoints.toml"
    cfg_path = resolve_config_file(rel, workspace_root=workspace_root)
    if cfg_path is None:
        raise FileNotFoundError(
            f"Could not locate {rel} in workspace, repository root, or bundled `_data`."
        )

    parsed = tomllib.loads(cfg_path.read_text(encoding="utf-8"))
    providers = parsed.get("providers")
    if not isinstance(providers, dict):
        raise ValueError(f"Invalid `[providers]` table in {cfg_path}.")
    return {str(k): dict(v) for k, v in providers.items() if isinstance(v, dict)}


def _resolve_vectors_dir(workspace_root: Path) -> Path:
    rel = Path("configs") / "vectors"
    vec_dir = resolve_config_dir(rel, workspace_root=workspace_root)
    if vec_dir is not None and (vec_dir / "vectors_index.toml").is_file():
        return vec_dir
    idx_file = resolve_config_file(rel / "vectors_index.toml", workspace_root=workspace_root)
    if idx_file is not None:
        return idx_file.parent
    raise FileNotFoundError(
        "Could not locate `configs/vectors/vectors_index.toml` in workspace, repo root, or bundled `_data`."
    )


def _effective_provider_and_db(
    inp: InputModel,
    provider_cfg: dict[str, dict[str, Any]],
) -> tuple[ConnectorProvider, str]:
    effective_provider: ConnectorProvider = (
        "ncbi_blast" if (inp.action == "blast" and inp.provider == "ncbi") else inp.provider
    )
    cfg = provider_cfg.get(effective_provider, {})
    if effective_provider == "ncbi" and inp.database in {"nt", "nucleotide"}:
        effective_db = str(cfg.get("default_db") or "nuccore")
    elif effective_provider == "ncbi_blast" and not inp.database.strip():
        effective_db = str(cfg.get("default_database") or "nt")
    elif effective_provider in {"vector_library", "addgene", "ensembl", "local_blast"}:
        effective_db = effective_provider
    else:
        effective_db = inp.database
    return effective_provider, effective_db


def _resolve_blast_query(inp: InputModel, ctx: ActionContext) -> str | None:
    if inp.sequence is not None and inp.sequence.strip():
        return "".join(inp.sequence.split()).upper()
    if inp.input_path is not None:
        resolved = resolve_tool_input_path(inp.input_path, ctx)
        rec = load_sequence(resolved)
        return rec.sequence_str()
    if inp.accession is not None and inp.accession.strip():
        return inp.accession.strip()
    return None


def _compute_cache_key(
    *,
    inp: InputModel,
    effective_provider: ConnectorProvider,
    effective_db: str,
    settings: SettingsModel,
    blast_query: str | None,
    fixture_digest: str | None,
    extra_digest: str | None = None,
) -> tuple[str, str]:
    key_payload: dict[str, Any] = {
        "action": inp.action,
        "provider": effective_provider,
        "accession": inp.accession.strip() if inp.accession else None,
        "database": effective_db,
        "blast_program": settings.blast_program if inp.action == "blast" else None,
        "max_hits": settings.max_hits if inp.action in {"blast", "search"} else None,
        "query_sha256": compute_seq_sha256(blast_query) if blast_query else None,
        "fixture_sha256": fixture_digest,
    }
    if inp.query:
        key_payload["query"] = inp.query.strip()
    if inp.species != "homo_sapiens":
        key_payload["species"] = inp.species
    if inp.seq_start is not None:
        key_payload["seq_start"] = inp.seq_start
    if inp.seq_stop is not None:
        key_payload["seq_stop"] = inp.seq_stop
    if inp.flank_bp:
        key_payload["flank_bp"] = inp.flank_bp
    if inp.strand is not None:
        key_payload["strand"] = inp.strand
    if inp.ensembl_seq_type != "cdna":
        key_payload["ensembl_seq_type"] = inp.ensembl_seq_type
    for filter_key in ("resistance", "ori", "promoter", "host", "tags"):
        val = getattr(inp, filter_key)
        if val:
            key_payload[filter_key] = val
    if effective_provider == "addgene":
        key_payload["has_addgene_key"] = bool(os.environ.get("ADDGENE_API_KEY", "").strip())
    if extra_digest is not None:
        key_payload["extra_digest"] = extra_digest

    raw_digest = compute_settings_sha256(key_payload)
    hex_digest = raw_digest.removeprefix("sha256:")
    return hex_digest, f"sha256:{hex_digest}"


def _read_cached_payload(
    cache_path: Path,
    ttl_hours: float,
) -> dict[str, Any] | None:
    if not cache_path.is_file() or ttl_hours <= 0.0:
        return None
    try:
        envelope = json.loads(cache_path.read_text(encoding="utf-8"))
    except Exception:
        return None
    if not isinstance(envelope, dict):
        return None
    stored_at = envelope.get("stored_epoch_s")
    payload = envelope.get("payload")
    if not isinstance(stored_at, (int, float)) or not isinstance(payload, dict):
        return None
    age_hours = (time.time() - float(stored_at)) / 3600.0
    if age_hours < 0.0 or age_hours > ttl_hours:
        return None
    return payload


def _write_cached_payload(
    cache_path: Path,
    cache_key: str,
    payload: dict[str, Any],
) -> None:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    envelope = {
        "schema": "nklconnector_cache/1.0",
        "cache_key": cache_key,
        "stored_epoch_s": time.time(),
        "payload": payload,
    }
    cache_path.write_text(canonical_json_dumps(envelope) + "\n", encoding="utf-8")


def _slice_record_locus(
    record: SequenceRecord,
    *,
    seq_start: int | None,
    seq_stop: int | None,
    flank_bp: int,
    strand: int | None,
) -> tuple[SequenceRecord, dict[str, Any]]:
    """Slice a full contig GenBank record to 1-based `[seq_start, seq_stop]` +/- `flank_bp` preserving features."""
    if seq_start is None and seq_stop is None:
        return record, {}
    raw_s = seq_start or 1
    raw_e = seq_stop or raw_s
    lo, hi = min(raw_s, raw_e), max(raw_s, raw_e)
    eff_start = max(1, lo - flank_bp)
    eff_stop = hi + flank_bp
    expected_len = eff_stop - eff_start + 1

    locus_meta = {
        "locus_start": eff_start,
        "locus_stop": eff_stop,
        "flank_bp": flank_bp,
    }

    # If NCBI already returned the pre-sliced sub-locus, preserve as-is.
    if record.current.length <= expected_len + 10 or record.current.length < eff_stop:
        return record, locus_meta

    full_seq = record.sequence_str()
    s0 = eff_start - 1
    e0 = min(len(full_seq), eff_stop)
    sub_seq = full_seq[s0:e0]
    sub_len = len(sub_seq)

    remapped_features: list[Feature] = []
    for feat in record.current.features:
        if feat.end <= s0 or feat.start >= e0:
            continue
        new_s = max(0, feat.start - s0)
        new_e = min(sub_len, feat.end - s0)
        if new_e <= new_s and feat.start != feat.end:
            continue
        quals = dict(feat.qualifiers)
        if feat.start < s0 or feat.end > e0:
            quals["partial_locus_clip"] = True
        remapped_features.append(
            feat.model_copy(
                deep=True,
                update={"start": new_s, "end": new_e, "qualifiers": quals},
            )
        )

    if strand == 2 and record.molecule != "PROTEIN":
        sub_seq = reverse_complement(sub_seq, record.molecule)
        flipped: list[Feature] = []
        for feat in remapped_features:
            iv = CircularInterval(start=feat.start, end=feat.end, strand=feat.strand).flip(sub_len, "linear")
            flipped.append(feat.model_copy(update={"start": iv.start, "end": iv.end, "strand": iv.strand}))
        remapped_features = flipped

    sliced = SequenceRecord.from_sequence(
        sub_seq,
        id=f"{record.id}_{eff_start}_{e0}",
        name=f"{record.name or record.id} ({eff_start}..{e0})",
        molecule=record.molecule,
        topology="linear",
        features=remapped_features,
        notes=record.current.notes,
    )
    return sliced, locus_meta


def _parse_ncbi_esummary_hits(
    esummary_json: dict[str, Any],
    *,
    database: str,
    max_hits: int,
) -> list[SearchHit]:
    result_block = esummary_json.get("result") or {}
    uids = result_block.get("uids")
    if not isinstance(uids, list):
        uids = [k for k in result_block if k != "uids" and isinstance(result_block[k], dict)]

    hits: list[SearchHit] = []
    for rank_idx, uid in enumerate(uids[:max_hits], start=1):
        entry = result_block.get(str(uid))
        if not isinstance(entry, dict):
            continue
        acc = str(
            entry.get("accessionversion")
            or entry.get("caption")
            or entry.get("extra")
            or uid
        ).strip()
        title = str(entry.get("title") or acc).strip()
        organism = str(entry.get("organism") or "").strip() or None
        raw_len = entry.get("slen")
        length_bp = int(raw_len) if isinstance(raw_len, (int, float)) and int(raw_len) > 0 else None
        hits.append(
            SearchHit(
                rank=rank_idx,
                accession=acc,
                title=title,
                organism=organism,
                length_bp=length_bp,
                database=database,
                metadata={
                    "uid": str(uid),
                    "taxid": entry.get("taxid"),
                    "biomol": entry.get("biomol"),
                    "topology": entry.get("topology"),
                },
            )
        )
    return hits


def _run_vector_library(
    inp: InputModel,
    settings: SettingsModel,
    ctx: ActionContext,
) -> dict[str, Any]:
    vec_dir = _resolve_vectors_dir(ctx.workspace_root)
    idx_data = tomllib.loads((vec_dir / "vectors_index.toml").read_text(encoding="utf-8"))
    vectors = [dict(v) for v in idx_data.get("vectors", []) if isinstance(v, dict)]

    if inp.action == "search":
        q_low = (inp.query or inp.accession or "").strip().lower()
        res_low = (inp.resistance or "").strip().lower()
        ori_low = (inp.ori or "").strip().lower()
        prom_low = (inp.promoter or "").strip().lower()
        host_low = (inp.host or "").strip().lower()
        tag_low = (inp.tags or "").strip().lower()

        matched: list[dict[str, Any]] = []
        for entry in vectors:
            if q_low:
                haystack = " ".join(
                    [
                        str(entry.get("id", "")),
                        str(entry.get("name", "")),
                        " ".join(str(x) for x in entry.get("aliases", [])),
                        str(entry.get("category", "")),
                        str(entry.get("host", "")),
                        " ".join(str(x) for x in entry.get("resistance", [])),
                        " ".join(str(x) for x in entry.get("ori", [])),
                        " ".join(str(x) for x in entry.get("promoters", [])),
                        " ".join(str(x) for x in entry.get("tags", [])),
                        str(entry.get("description", "")),
                    ]
                ).lower()
                if q_low not in haystack:
                    continue
            if res_low and not any(res_low in str(x).lower() for x in entry.get("resistance", [])):
                continue
            if ori_low and not any(ori_low in str(x).lower() for x in entry.get("ori", [])):
                continue
            if prom_low and not any(prom_low in str(x).lower() for x in entry.get("promoters", [])):
                continue
            if host_low and host_low not in str(entry.get("host", "")).lower():
                continue
            if tag_low and not any(tag_low in str(x).lower() for x in entry.get("tags", [])):
                continue
            matched.append(entry)

        hits = [
            SearchHit(
                rank=idx,
                accession=str(entry["id"]),
                title=f"{entry.get('name', entry['id'])} — {entry.get('description', '')}".strip(" —"),
                organism=str(entry.get("host", "")) or None,
                length_bp=int(entry["length_bp"]) if "length_bp" in entry else None,
                database=str(entry.get("category", "vector_library")),
                metadata={
                    "name": entry.get("name"),
                    "aliases": list(entry.get("aliases", [])),
                    "resistance": list(entry.get("resistance", [])),
                    "ori": list(entry.get("ori", [])),
                    "promoters": list(entry.get("promoters", [])),
                    "tags": list(entry.get("tags", [])),
                    "copy_number": entry.get("copy_number"),
                    "mcs_enzymes": list(entry.get("mcs_enzymes", [])),
                    "file": entry.get("file"),
                },
            )
            for idx, entry in enumerate(matched[: settings.max_hits], start=1)
        ]
        return {
            "resolved_accession": None,
            "record": None,
            "structures_3d": [],
            "hits": [],
            "search_results": [h.model_dump(mode="json") for h in hits],
            "metadata": {"source_format": "vectors_index_toml", "offline": True, "hit_count": len(hits)},
            "warnings": [],
        }

    if inp.action != "fetch":
        raise ValueError(f"Provider 'vector_library' supports action='search' or 'fetch', got {inp.action!r}.")

    target = (inp.accession or inp.query or "").strip()
    if not target:
        raise ValueError("`accession` is required when fetching from `vector_library`.")
    t_low = target.lower()

    chosen: dict[str, Any] | None = None
    for entry in vectors:
        if str(entry.get("id", "")).lower() == t_low:
            chosen = entry
            break
    if chosen is None:
        for entry in vectors:
            candidates = [str(entry.get("name", "")), *(str(a) for a in entry.get("aliases", []))]
            if any(c.lower() == t_low for c in candidates):
                chosen = entry
                break
    if chosen is None:
        raise ValueError(f"Vector {target!r} not found in `configs/vectors/vectors_index.toml`.")

    vec_path = vec_dir / str(chosen["file"])
    record = load_sequence(vec_path)
    meta = {
        "source_format": "nkl",
        "offline": True,
        "vector_id": chosen["id"],
        "name": chosen.get("name"),
        "host": chosen.get("host"),
        "category": chosen.get("category"),
        "copy_number": chosen.get("copy_number"),
        "resistance": list(chosen.get("resistance", [])),
        "ori": list(chosen.get("ori", [])),
        "promoters": list(chosen.get("promoters", [])),
        "tags": list(chosen.get("tags", [])),
        "mcs_enzymes": list(chosen.get("mcs_enzymes", [])),
    }
    return {
        "resolved_accession": str(chosen["id"]),
        "record": record.model_dump(mode="json", by_alias=True),
        "structures_3d": [],
        "hits": [],
        "search_results": [],
        "metadata": meta,
        "warnings": [],
    }


def _collect_local_blast_subjects(inp: InputModel, ctx: ActionContext) -> list[SequenceRecord]:
    subjects: list[SequenceRecord] = [r.model_copy(deep=True) for r in inp.subject_records]

    candidate_paths: list[Path] = [resolve_tool_input_path(p, ctx) for p in inp.subject_paths]
    if inp.offline_fixture is not None:
        fx = resolve_tool_input_path(inp.offline_fixture, ctx)
        if fx.is_file():
            candidate_paths.append(fx)

    if not candidate_paths and not subjects:
        ws = ctx.workspace_root
        if ws.is_dir():
            for dirpath, dirnames, filenames in os.walk(ws, followlinks=False):
                dirnames[:] = sorted(d for d in dirnames if d.lower() not in _SKIP_SCAN_DIRS)
                for fname in sorted(filenames):
                    p = Path(dirpath) / fname
                    low = fname.lower()
                    if low.endswith(".nkl.gz") or p.suffix.lower() in _WORKSPACE_BLAST_EXTS:
                        candidate_paths.append(p)

    seen_paths: set[Path] = set()
    for path in candidate_paths:
        resolved = path.resolve()
        if resolved in seen_paths or not path.is_file():
            continue
        seen_paths.add(resolved)
        try:
            subjects.extend(load_sequences(path))
        except Exception:
            continue
    return subjects


def _run_external_blast_cli(
    *,
    program: str,
    query_seq: str,
    subjects: Sequence[SequenceRecord],
    max_hits: int,
) -> list[BlastHit] | None:
    blast_bin = shutil.which(program)
    makeblastdb_bin = shutil.which("makeblastdb")
    if not blast_bin or not makeblastdb_bin:
        return None

    is_prot_db = program in {"blastp", "blastx"}
    db_recs = [
        r for r in subjects if (r.molecule == "PROTEIN") == is_prot_db and r.current.length > 0
    ]
    if not db_recs:
        return None

    with tempfile.TemporaryDirectory(prefix="nkl_local_blast_") as tmp:
        tmp_dir = Path(tmp)
        db_fa = tmp_dir / "subjects.fa"
        q_fa = tmp_dir / "query.fa"
        db_prefix = tmp_dir / "db"
        db_lines: list[str] = []
        for r in db_recs:
            db_lines.append(f">{r.id} {r.name or r.id}")
            db_lines.append(r.sequence_str())
        db_fa.write_text("\n".join(db_lines) + "\n", encoding="utf-8")
        q_fa.write_text(f">query\n{query_seq}\n", encoding="utf-8")

        mk = subprocess.run(
            [makeblastdb_bin, "-in", str(db_fa), "-dbtype", "prot" if is_prot_db else "nucl", "-out", str(db_prefix)],
            capture_output=True,
            text=True,
            timeout=15,
        )
        if mk.returncode != 0:
            return None

        res = subprocess.run(
            [
                blast_bin,
                "-query",
                str(q_fa),
                "-db",
                str(db_prefix),
                "-outfmt",
                "15",
                "-max_target_seqs",
                str(max_hits),
            ],
            capture_output=True,
            text=True,
            timeout=30,
        )
        if res.returncode != 0 or not res.stdout.strip():
            return None
        hits, _fmt = parse_blast_output(res.stdout, max_hits=max_hits)
        return hits


def _protein_kmer_clusters(
    query_aa: str,
    subj_aa: str,
    *,
    k: int,
) -> list[tuple[int, int, int]]:
    """Return top `(seed_count, subj_aa_start, subj_aa_end)` candidate windows."""
    q_len = len(query_aa)
    s_len = len(subj_aa)
    if q_len < k or s_len < k:
        return []

    q_seeds: dict[str, list[int]] = {}
    for qi in range(0, q_len - k + 1):
        q_seeds.setdefault(query_aa[qi : qi + k], []).append(qi)
    q_set = frozenset(q_seeds)

    clusters: dict[int, list[int]] = {}
    for si in range(0, s_len - k + 1):
        kmer = subj_aa[si : si + k]
        if kmer in q_set:
            for qi in q_seeds[kmer]:
                diag = (si - qi) // 8
                clusters.setdefault(diag, []).append(si)

    if not clusters:
        return []
    ranked = sorted(clusters.items(), key=lambda kv: -len(kv[1]))[:4]
    out: list[tuple[int, int, int]] = []
    pad = max(25, q_len // 3)
    for _diag, pos_list in ranked:
        if len(pos_list) < 2 and len(query_aa) >= 12:
            continue
        s_lo = max(0, min(pos_list) - pad)
        s_hi = min(s_len, max(pos_list) + q_len + pad)
        out.append((len(pos_list), s_lo, s_hi))
    if not out and ranked:
        pos_list = ranked[0][1]
        out.append((len(pos_list), max(0, min(pos_list) - pad), min(s_len, max(pos_list) + q_len + pad)))
    return out


def _dna_kmer_clusters(
    query_dna: str,
    subj_dna: str,
    *,
    k: int,
) -> list[tuple[int, int, int]]:
    q_len = len(query_dna)
    s_len = len(subj_dna)
    if q_len < k or s_len < k:
        return []

    q_seeds: dict[str, list[int]] = {}
    for qi in range(0, q_len - k + 1):
        q_seeds.setdefault(query_dna[qi : qi + k], []).append(qi)
    q_set = frozenset(q_seeds)

    clusters: dict[int, list[int]] = {}
    for si in range(0, s_len - k + 1):
        kmer = subj_dna[si : si + k]
        if kmer in q_set:
            for qi in q_seeds[kmer]:
                diag = (si - qi) // 24
                clusters.setdefault(diag, []).append(si)

    if not clusters:
        return []
    ranked = sorted(clusters.items(), key=lambda kv: -len(kv[1]))[:4]
    out: list[tuple[int, int, int]] = []
    pad = max(40, q_len // 3)
    for _diag, pos_list in ranked:
        if len(pos_list) < 2 and q_len >= 24:
            continue
        s_lo = max(0, min(pos_list) - pad)
        s_hi = min(s_len, max(pos_list) + q_len + pad)
        out.append((len(pos_list), s_lo, s_hi))
    if not out and ranked:
        pos_list = ranked[0][1]
        out.append((len(pos_list), max(0, min(pos_list) - pad), min(s_len, max(pos_list) + q_len + pad)))
    return out


def _evaluate_local_window_hsp(
    aligner: PairwiseAligner,
    subj_win: str,
    query_seq: str,
    *,
    win_offset: int,
    is_protein: bool,
) -> tuple[float, int, int, int, int, int, int, int, int] | None:
    """Align a candidate k-mer window locally and return `(bit_score, aln_len, matches, mismatches, gaps, ss, se, qs, qe)`."""
    aln = next(iter(aligner.align(subj_win, query_seq)))  # type: ignore[no-untyped-call]
    s_blocks, q_blocks = aln.aligned
    if len(s_blocks) == 0:
        return None

    ss = win_offset + int(s_blocks[0][0])
    se = win_offset + int(s_blocks[-1][1])
    qs = int(q_blocks[0][0])
    qe = int(q_blocks[-1][1])
    matches = 0
    mismatches = 0
    gaps = 0
    aln_len = 0

    for bi, ((bs, be), (bqs, bqe)) in enumerate(zip(s_blocks, q_blocks, strict=True)):
        bs_i, be_i = int(bs), int(be)
        bqs_i = int(bqs)
        for off in range(be_i - bs_i):
            aln_len += 1
            if subj_win[bs_i + off] == query_seq[bqs_i + off]:
                matches += 1
            else:
                mismatches += 1
        if bi + 1 < len(s_blocks):
            gap_c = (int(s_blocks[bi + 1][0]) - be_i) + (int(q_blocks[bi + 1][0]) - int(bqe))
            gaps += gap_c
            aln_len += gap_c

    if aln_len == 0:
        return None
    bit_sc = round(max(1.0, float(aln.score) * (0.35 if is_protein else 0.45)), 2)
    return bit_sc, aln_len, matches, mismatches, gaps, ss, se, qs, qe


def _run_local_blast(
    inp: InputModel,
    settings: SettingsModel,
    ctx: ActionContext,
    query_seq: str,
) -> dict[str, Any]:
    subjects = _collect_local_blast_subjects(inp, ctx)
    if not subjects:
        raise ValueError(
            "No subject sequences found for `local_blast` (supply `subject_paths`, `subject_records`, or sequence files in workspace)."
        )

    program = settings.blast_program
    ext_hits = _run_external_blast_cli(
        program=program,
        query_seq=query_seq,
        subjects=subjects,
        max_hits=settings.max_hits,
    )
    if ext_hits is not None:
        return {
            "resolved_accession": None,
            "record": None,
            "structures_3d": [],
            "hits": [h.model_dump(mode="json") for h in ext_hits],
            "search_results": [],
            "metadata": {
                "source_format": "blast_plus_cli",
                "offline": True,
                "program": program,
                "subject_count": len(subjects),
                "hit_count": len(ext_hits),
            },
            "warnings": [],
        }

    # Fast deterministic Python 6-frame k-mer seed + PairwiseAligner extension
    dna_aligner = PairwiseAligner(  # type: ignore[no-untyped-call]
        mode="local",
        match_score=2.0,
        mismatch_score=-3.0,
        open_gap_score=-5.0,
        extend_gap_score=-2.0,
    )
    blosum62 = substitution_matrices.load("BLOSUM62")  # type: ignore[no-untyped-call]
    prot_aligner = PairwiseAligner(  # type: ignore[no-untyped-call]
        mode="local",
        substitution_matrix=blosum62,
        open_gap_score=-10.0,
        extend_gap_score=-1.0,
    )

    total_db_len = max(1, sum(r.current.length for r in subjects))
    hits_collected: list[BlastHit] = []

    def _safe_prot(s: str) -> str:
        return "".join(ch if ch in _BLOSUM62_CHARS else "X" for ch in s.upper())

    if program == "blastn":
        q_dna = query_seq.upper().replace("U", "T")
        q_len = len(q_dna)
        k = min(11, max(6, q_len // 4))
        for subj in subjects:
            if subj.molecule == "PROTEIN" or subj.current.length < k:
                continue
            s_dna = subj.sequence_str().upper().replace("U", "T")
            s_len = len(s_dna)
            best_for_subj: BlastHit | None = None
            for strand, s_strand in ((1, s_dna), (-1, reverse_complement(s_dna, "DNA"))):
                for _cnt, win_s, win_e in _dna_kmer_clusters(q_dna, s_strand, k=k):
                    hsp = _evaluate_local_window_hsp(
                        dna_aligner,
                        s_strand[win_s:win_e],
                        q_dna,
                        win_offset=win_s,
                        is_protein=False,
                    )
                    if hsp is None:
                        continue
                    bit_sc, aln_len, matches, mismatches, gaps, ss, se, qs, qe = hsp
                    eval_est = max(1e-180, round((q_len * total_db_len) * (2.0 ** (-bit_sc)), 6))
                    subj_start_1 = (ss + 1) if strand == 1 else (s_len - ss)
                    subj_end_1 = se if strand == 1 else (s_len - se + 1)
                    cand = BlastHit(
                        rank=1,
                        accession=subj.id,
                        title=subj.name or subj.current.notes or subj.id,
                        identity_pct=round(100.0 * matches / aln_len, 3),
                        alignment_length=aln_len,
                        mismatches=mismatches,
                        gaps=gaps,
                        query_start=qs + 1,
                        query_end=qe,
                        subject_start=subj_start_1,
                        subject_end=subj_end_1,
                        evalue=eval_est,
                        bit_score=bit_sc,
                        query_cover_pct=round(100.0 * (qe - qs) / max(1, q_len), 2),
                    )
                    if best_for_subj is None or cand.bit_score > best_for_subj.bit_score:
                        best_for_subj = cand
            if best_for_subj is not None:
                hits_collected.append(best_for_subj)

    elif program == "blastp":
        q_prot = _safe_prot(query_seq)
        q_len = len(q_prot)
        k = 3 if q_len >= 9 else max(1, q_len)
        for subj in subjects:
            if subj.molecule != "PROTEIN" or subj.current.length < k:
                continue
            s_prot = _safe_prot(subj.sequence_str())
            best_for_subj = None
            for _cnt, win_s, win_e in _protein_kmer_clusters(q_prot, s_prot, k=k):
                hsp = _evaluate_local_window_hsp(
                    prot_aligner,
                    s_prot[win_s:win_e],
                    q_prot,
                    win_offset=win_s,
                    is_protein=True,
                )
                if hsp is None:
                    continue
                bit_sc, aln_len, matches, mismatches, gaps, ss, se, qs, qe = hsp
                eval_est = max(1e-180, round((q_len * total_db_len) * (2.0 ** (-bit_sc)), 6))
                cand = BlastHit(
                    rank=1,
                    accession=subj.id,
                    title=subj.name or subj.current.notes or subj.id,
                    identity_pct=round(100.0 * matches / aln_len, 3),
                    alignment_length=aln_len,
                    mismatches=mismatches,
                    gaps=gaps,
                    query_start=qs + 1,
                    query_end=qe,
                    subject_start=ss + 1,
                    subject_end=se,
                    evalue=eval_est,
                    bit_score=bit_sc,
                    query_cover_pct=round(100.0 * (qe - qs) / max(1, q_len), 2),
                )
                if best_for_subj is None or cand.bit_score > best_for_subj.bit_score:
                    best_for_subj = cand
            if best_for_subj is not None:
                hits_collected.append(best_for_subj)

    else:
        # tblastn / blastx / tblastx (6-frame translation search)
        if program == "tblastn":
            q_frames = [(1, 0, _safe_prot(query_seq))]
        else:
            q_dna = query_seq.upper().replace("U", "T")
            q_rc = reverse_complement(q_dna, "DNA")
            q_frames = []
            for st, q_str in ((1, q_dna), (-1, q_rc)):
                for fr in range(3):
                    trim = len(q_str) - ((len(q_str) - fr) % 3)
                    if trim - fr >= 9:
                        q_frames.append((st, fr, _safe_prot(str(Seq(q_str[fr:trim]).translate()))))  # type: ignore[no-untyped-call]

        for subj in subjects:
            if subj.molecule == "PROTEIN" and program in {"tblastn", "tblastx"}:
                continue
            s_raw = subj.sequence_str().upper().replace("U", "T")
            s_len = len(s_raw)
            if program == "blastx":
                s_frames: list[tuple[int, int, str]] = [(1, 0, _safe_prot(s_raw))]
            else:
                s_rc = reverse_complement(s_raw, "DNA")
                s_frames = []
                for st, s_str in ((1, s_raw), (-1, s_rc)):
                    for fr in range(3):
                        trim = len(s_str) - ((len(s_str) - fr) % 3)
                        if trim - fr >= 9:
                            s_frames.append((st, fr, _safe_prot(str(Seq(s_str[fr:trim]).translate()))))  # type: ignore[no-untyped-call]

            best_for_subj = None
            for _q_st, _q_fr, q_prot in q_frames:
                q_len = len(q_prot)
                k = 3 if q_len >= 9 else max(1, q_len)
                for s_st, s_fr, s_prot in s_frames:
                    for _cnt, win_s, win_e in _protein_kmer_clusters(q_prot, s_prot, k=k):
                        hsp = _evaluate_local_window_hsp(
                            prot_aligner,
                            s_prot[win_s:win_e],
                            q_prot,
                            win_offset=win_s,
                            is_protein=True,
                        )
                        if hsp is None:
                            continue
                        bit_sc, aln_len, matches, mismatches, gaps, aa_s, aa_e, qs, qe = hsp
                        eval_est = max(1e-180, round((q_len * (total_db_len / 3.0)) * (2.0 ** (-bit_sc)), 6))
                        if program == "blastx":
                            subj_start_1 = aa_s + 1
                            subj_end_1 = aa_e
                        else:
                            dna_s0 = s_fr + 3 * aa_s
                            dna_e0 = s_fr + 3 * aa_e
                            if s_st == 1:
                                subj_start_1 = dna_s0 + 1
                                subj_end_1 = dna_e0
                            else:
                                subj_start_1 = s_len - dna_s0
                                subj_end_1 = s_len - dna_e0 + 1
                        cand = BlastHit(
                            rank=1,
                            accession=subj.id,
                            title=subj.name or subj.current.notes or subj.id,
                            identity_pct=round(100.0 * matches / aln_len, 3),
                            alignment_length=aln_len,
                            mismatches=mismatches,
                            gaps=gaps,
                            query_start=qs + 1,
                            query_end=qe,
                            subject_start=subj_start_1,
                            subject_end=subj_end_1,
                            evalue=eval_est,
                            bit_score=bit_sc,
                            query_cover_pct=round(100.0 * (qe - qs) / max(1, q_len), 2),
                        )
                        if best_for_subj is None or cand.bit_score > best_for_subj.bit_score:
                            best_for_subj = cand
            if best_for_subj is not None:
                hits_collected.append(best_for_subj)

    sorted_hits = sorted(hits_collected, key=lambda h: (-h.bit_score, h.evalue, h.accession))[: settings.max_hits]
    renumbered = [h.model_copy(update={"rank": i}) for i, h in enumerate(sorted_hits, start=1)]
    return {
        "resolved_accession": None,
        "record": None,
        "structures_3d": [],
        "hits": [h.model_dump(mode="json") for h in renumbered],
        "search_results": [],
        "metadata": {
            "source_format": "local_kmer_pairalign",
            "offline": True,
            "program": program,
            "subject_count": len(subjects),
            "hit_count": len(renumbered),
        },
        "warnings": [],
    }


def _parse_addgene_payload(
    text: str,
    *,
    acc: str,
    meta: dict[str, Any],
) -> SequenceRecord:
    stripped = text.lstrip()
    if stripped.startswith("{"):
        data = json.loads(stripped)
        seq_str = str(data.get("sequence") or "").strip().upper()
        gb_text = str(data.get("genbank") or "").strip()
        if gb_text and "LOCUS " in gb_text[:200]:
            rec, _m = parse_ncbi_payload(gb_text, accession=f"addgene_{acc}", database="nuccore")
        elif seq_str:
            rec = SequenceRecord.from_sequence(
                seq_str,
                id=f"addgene_{acc}",
                name=str(data.get("name") or f"Addgene #{acc}"),
                molecule="DNA",
                topology="circular",
            )
        else:
            raise ValueError(f"Addgene JSON payload for #{acc} contained no sequence.")
    elif "LOCUS " in stripped[:200] or stripped.startswith(">"):
        rec, _m = parse_ncbi_payload(text, accession=f"addgene_{acc}", database="nuccore")
    else:
        # Extract sequence from HTML <pre> / <textarea> or raw DNA
        m = re.search(r"<(?:textarea|pre)[^>]*>(.*?)</(?:textarea|pre)>", text, re.DOTALL | re.IGNORECASE)
        candidate = html.unescape(m.group(1)).strip() if m else stripped
        if "LOCUS " in candidate[:200] or candidate.startswith(">"):
            rec, _m = parse_ncbi_payload(candidate, accession=f"addgene_{acc}", database="nuccore")
        else:
            dna = "".join(ch for ch in candidate.upper() if ch in "ACGTNRYSWKMBDHV")
            if len(dna) < 20:
                raise ValueError(f"Could not extract plasmid sequence from Addgene response for #{acc}.")
            rec = SequenceRecord.from_sequence(
                dna,
                id=f"addgene_{acc}",
                name=f"Addgene #{acc}",
                molecule="DNA",
                topology="circular",
            )

    source_url = f"https://www.addgene.org/{acc}/"
    # Store clean Addgene provenance in a `source` feature qualifier and record notes.
    feats = list(rec.current.features)
    src_idx = next((i for i, f in enumerate(feats) if f.type.lower() == "source"), None)
    if src_idx is not None:
        quals = dict(feats[src_idx].qualifiers)
        quals["addgene_id"] = acc
        quals["origin_url"] = source_url
        feats[src_idx] = feats[src_idx].model_copy(update={"qualifiers": quals})
    else:
        feats.insert(
            0,
            Feature(
                id=f"addgene_source_{acc}",
                start=0,
                end=rec.current.length,
                strand=1,
                type="source",
                label=f"Addgene #{acc}",
                qualifiers={"addgene_id": acc, "origin_url": source_url},
            ),
        )
    notes_extra = f"Addgene #{acc} ({source_url})"
    notes = f"{rec.current.notes}; {notes_extra}" if rec.current.notes else notes_extra
    return rec.model_copy(
        update={
            "current": rec.current.model_copy(update={"features": feats, "notes": notes}),
        }
    )


def _fetch_addgene_remote(
    client: httpx.Client,
    *,
    accession: str,
    cfg: dict[str, Any],
    headers: dict[str, str],
) -> dict[str, Any]:
    acc = accession.strip().lstrip("#").removeprefix("addgene:").strip()
    source_url = f"https://www.addgene.org/{acc}/"
    api_key = os.environ.get("ADDGENE_API_KEY", "").strip()
    meta: dict[str, Any] = {
        "addgene_id": acc,
        "origin_url": source_url,
        "has_api_key": bool(api_key),
        "offline": False,
    }
    raw_seq_payload: str | None = None

    if api_key:
        api_tpl = str(cfg.get("api_plasmid_url_template") or "https://api.developers.addgene.org/v1/plasmids/{accession}/")
        api_headers = {**headers, "Authorization": f"Token {api_key}", "Accept": "application/json"}
        resp = client.get(api_tpl.format(accession=acc), headers=api_headers)
        resp.raise_for_status()
        data = resp.json()
        if isinstance(data, dict):
            meta["source_format"] = "addgene_api_v1"
            for key in ("name", "bacterial_resistance", "selectable_markers", "backbone", "growth_temp", "copy_number", "pi"):
                if key in data and data[key] is not None:
                    meta[key] = data[key]
            seqs_block = data.get("sequences") or {}
            if isinstance(seqs_block, dict):
                full_list = seqs_block.get("public_addgene_full_sequences") or seqs_block.get("full_sequences") or []
                if isinstance(full_list, list) and full_list and isinstance(full_list[0], dict):
                    first = full_list[0]
                    if isinstance(first.get("genbank"), str):
                        raw_seq_payload = first["genbank"]
                    elif isinstance(first.get("sequence"), str):
                        raw_seq_payload = json.dumps({"name": data.get("name"), "sequence": first["sequence"]})
                    elif isinstance(first.get("genbank_url") or first.get("url"), str):
                        seq_url = str(first.get("genbank_url") or first.get("url"))
                        s_resp = client.get(seq_url, headers=headers)
                        s_resp.raise_for_status()
                        raw_seq_payload = s_resp.text
            if raw_seq_payload is None and (data.get("sequence") or data.get("genbank")):
                raw_seq_payload = json.dumps(data)

    if raw_seq_payload is None:
        gbk_tpl = str(cfg.get("genbank_url_template") or "https://www.addgene.org/{accession}/sequences/addgene-plasmid-{accession}-sequence.gbk")
        resp = client.get(gbk_tpl.format(accession=acc), headers=headers)
        if resp.status_code == 200 and ("LOCUS " in resp.text[:250] or resp.text.lstrip().startswith((">", "{"))):
            raw_seq_payload = resp.text
            meta.setdefault("source_format", "addgene_genbank")
        else:
            page_tpl = str(cfg.get("plasmid_page_url_template") or "https://www.addgene.org/{accession}/sequences/")
            page_resp = resp if resp.status_code == 200 else client.get(page_tpl.format(accession=acc), headers=headers)
            page_resp.raise_for_status()
            gbk_link = re.search(r'href=["\']([^"\']+\.gbk?)["\']', page_resp.text, re.IGNORECASE)
            if gbk_link:
                target_url = gbk_link.group(1)
                if target_url.startswith("/"):
                    target_url = f"https://www.addgene.org{target_url}"
                dl_resp = client.get(target_url, headers=headers)
                dl_resp.raise_for_status()
                raw_seq_payload = dl_resp.text
                meta.setdefault("source_format", "addgene_genbank")
            else:
                raw_seq_payload = page_resp.text
                meta.setdefault("source_format", "addgene_html")

    record = _parse_addgene_payload(raw_seq_payload, acc=acc, meta=meta)
    return {
        "resolved_accession": acc,
        "record": record.model_dump(mode="json", by_alias=True),
        "structures_3d": [],
        "hits": [],
        "search_results": [],
        "metadata": meta,
        "warnings": [],
    }


def _fetch_ensembl_remote(
    client: httpx.Client,
    *,
    action: str,
    accession: str | None,
    query: str | None,
    species: str,
    seq_type: str,
    max_hits: int,
    cfg: dict[str, Any],
    headers: dict[str, str],
) -> dict[str, Any]:
    base_url = str(cfg.get("base_url") or "https://rest.ensembl.org").rstrip("/")
    sp = (species or str(cfg.get("default_species") or "homo_sapiens")).strip().lower().replace(" ", "_")
    json_headers = {**headers, "Accept": "application/json"}

    if action == "search":
        symbol = (query or accession or "").strip()
        if not symbol:
            raise ValueError("`query` or `accession` is required for `ensembl` search.")
        sym_tpl = str(cfg.get("lookup_symbol_url_template") or f"{base_url}/lookup/symbol/{{species}}/{{symbol}}")
        resp = client.get(sym_tpl.format(species=sp, symbol=symbol), params={"content-type": "application/json"}, headers=json_headers)
        resp.raise_for_status()
        data = resp.json()
        entries = data if isinstance(data, list) else ([data] if isinstance(data, dict) else [])
        hits: list[SearchHit] = []
        for idx, item in enumerate(entries[:max_hits], start=1):
            eid = str(item.get("id") or symbol)
            start_v = item.get("start")
            end_v = item.get("end")
            length_bp = (int(end_v) - int(start_v) + 1) if isinstance(start_v, int) and isinstance(end_v, int) else None
            hits.append(
                SearchHit(
                    rank=idx,
                    accession=eid,
                    title=str(item.get("description") or item.get("display_name") or eid),
                    organism=str(item.get("species") or sp),
                    length_bp=length_bp,
                    database="ensembl",
                    metadata={
                        "display_name": item.get("display_name"),
                        "biotype": item.get("biotype"),
                        "seq_region_name": item.get("seq_region_name"),
                        "start": start_v,
                        "end": end_v,
                        "strand": item.get("strand"),
                        "assembly_name": item.get("assembly_name"),
                    },
                )
            )
        return {
            "resolved_accession": hits[0].accession if hits else None,
            "record": None,
            "structures_3d": [],
            "hits": [],
            "search_results": [h.model_dump(mode="json") for h in hits],
            "metadata": {"source_format": "ensembl_lookup", "offline": False, "species": sp, "hit_count": len(hits)},
            "warnings": [],
        }

    if not accession:
        raise ValueError("`accession` is required for Ensembl fetch.")

    target = accession.strip()
    lookup_meta: dict[str, Any] = {}
    stable_id = target

    # Resolve gene symbol -> Ensembl stable ID when target isn't an ENS* identifier
    if not re.match(r"^ENS[A-Z]*[GTPE]\d+", target, re.IGNORECASE):
        sym_tpl = str(cfg.get("lookup_symbol_url_template") or f"{base_url}/lookup/symbol/{{species}}/{{symbol}}")
        sym_resp = client.get(sym_tpl.format(species=sp, symbol=target), params={"content-type": "application/json"}, headers=json_headers)
        if sym_resp.status_code == 200:
            sdata = sym_resp.json()
            if isinstance(sdata, dict) and sdata.get("id"):
                stable_id = str(sdata["id"])
                lookup_meta = dict(sdata)

    if not lookup_meta:
        lid_tpl = str(cfg.get("lookup_id_url_template") or f"{base_url}/lookup/id/{{id}}")
        with contextlib.suppress(Exception):
            l_resp = client.get(lid_tpl.format(id=stable_id), params={"content-type": "application/json"}, headers=json_headers)
            if l_resp.status_code == 200 and isinstance(l_resp.json(), dict):
                lookup_meta = dict(l_resp.json())

    seq_tpl = str(cfg.get("sequence_id_url_template") or f"{base_url}/sequence/id/{{id}}")
    seq_resp = client.get(
        seq_tpl.format(id=stable_id),
        params={"type": seq_type, "content-type": "application/json"},
        headers=json_headers,
    )
    seq_resp.raise_for_status()
    s_text = seq_resp.text.lstrip()

    mol_hint: MoleculeType = "PROTEIN" if seq_type == "protein" else "DNA"
    if s_text.startswith(">"):
        rec = _parse_fasta_fallback(seq_resp.text, default_molecule=mol_hint)
        seq_str = rec.sequence_str()
    else:
        sjson = seq_resp.json()
        seq_str = str(sjson.get("seq") or "").strip().upper()
        if not seq_str:
            raise ValueError(f"Ensembl `/sequence/id/{stable_id}` returned an empty sequence.")
        raw_mol = str(sjson.get("molecule") or "").lower()
        if "protein" in raw_mol or seq_type == "protein":
            mol_hint = "PROTEIN"
        elif "rna" in raw_mol:
            mol_hint = "RNA"

    features: list[Feature] = []
    if seq_type == "genomic":
        ov_tpl = str(cfg.get("overlap_id_url_template") or f"{base_url}/overlap/id/{{id}}")
        with contextlib.suppress(Exception):
            ov_resp = client.get(
                ov_tpl.format(id=stable_id),
                params={"feature": ["exon", "cds", "transcript"], "content-type": "application/json"},
                headers=json_headers,
            )
            if ov_resp.status_code == 200 and isinstance(ov_resp.json(), list):
                g_start = lookup_meta.get("start")
                g_end = lookup_meta.get("end")
                g_strand = int(lookup_meta.get("strand") or 1)
                seq_len = len(seq_str)
                for idx, feat in enumerate(ov_resp.json(), start=1):
                    if not isinstance(feat, dict):
                        continue
                    f_s = feat.get("start")
                    f_e = feat.get("end")
                    if not (isinstance(f_s, int) and isinstance(f_e, int)):
                        continue
                    if isinstance(g_start, int) and isinstance(g_end, int):
                        if g_strand == -1:
                            loc_s = max(0, g_end - f_e)
                            loc_e = min(seq_len, g_end - f_s + 1)
                        else:
                            loc_s = max(0, f_s - g_start)
                            loc_e = min(seq_len, f_e - g_start + 1)
                    else:
                        loc_s = max(0, f_s - 1)
                        loc_e = min(seq_len, f_e)
                    if loc_e <= loc_s:
                        continue
                    ftype_raw = str(feat.get("feature_type") or "misc_feature").lower()
                    ftype = "CDS" if ftype_raw == "cds" else ("exon" if ftype_raw == "exon" else ftype_raw)
                    features.append(
                        Feature(
                            id=str(feat.get("id") or f"ens_{idx}"),
                            start=loc_s,
                            end=loc_e,
                            strand=1,
                            type=ftype,
                            label=str(feat.get("id") or ftype),
                            qualifiers={
                                "ensembl_id": feat.get("id"),
                                "biotype": feat.get("biotype"),
                            },
                        )
                    )

    disp_name = str(lookup_meta.get("display_name") or stable_id)
    desc = str(lookup_meta.get("description") or "") or None
    record = SequenceRecord.from_sequence(
        seq_str,
        id=stable_id,
        name=disp_name,
        molecule=mol_hint,
        topology="linear",
        features=features,
        notes=desc,
    )
    meta = {
        "source_format": "ensembl_rest",
        "offline": False,
        "stable_id": stable_id,
        "display_name": disp_name,
        "species": lookup_meta.get("species") or sp,
        "biotype": lookup_meta.get("biotype"),
        "seq_type": seq_type,
        "seq_region_name": lookup_meta.get("seq_region_name"),
        "genomic_start": lookup_meta.get("start"),
        "genomic_end": lookup_meta.get("end"),
        "strand": lookup_meta.get("strand"),
        "feature_count": len(features),
    }
    return {
        "resolved_accession": stable_id,
        "record": record.model_dump(mode="json", by_alias=True),
        "structures_3d": [],
        "hits": [],
        "search_results": [],
        "metadata": meta,
        "warnings": [],
    }


def _load_offline_fixture(
    fixture_path: Path,
    *,
    inp: InputModel,
    provider: ConnectorProvider,
    database: str,
    max_hits: int,
) -> dict[str, Any]:
    text = fixture_path.read_text(encoding="utf-8")
    ext = fixture_path.suffix.lower()
    stripped = text.lstrip()
    accession = inp.accession

    if inp.action == "search" and provider == "ncbi":
        data = json.loads(stripped)
        search_hits = _parse_ncbi_esummary_hits(data, database=database, max_hits=max_hits)
        return {
            "resolved_accession": None,
            "record": None,
            "structures_3d": [],
            "hits": [],
            "search_results": [h.model_dump(mode="json") for h in search_hits],
            "metadata": {"source_format": "ncbi_esummary_json", "offline": True, "hit_count": len(search_hits)},
            "warnings": [],
        }

    if inp.action == "blast":
        hits, fmt = parse_blast_output(text, max_hits=max_hits)
        return {
            "resolved_accession": accession,
            "record": None,
            "structures_3d": [],
            "hits": [h.model_dump(mode="json") for h in hits],
            "search_results": [],
            "metadata": {"source_format": fmt, "offline": True, "hit_count": len(hits)},
            "warnings": [],
        }

    is_mmcif = ext in {".cif", ".mmcif"} or (
        stripped.startswith("data_")
        and ("_atom_site." in text[:4000] or "_entity_poly." in text[:4000])
    )
    if is_mmcif:
        record, refs, meta = parse_mmcif(text, accession=accession, provider=provider)
        meta["offline"] = True
        return {
            "resolved_accession": record.id if record else accession,
            "record": record.model_dump(mode="json", by_alias=True) if record else None,
            "structures_3d": [r.model_dump(mode="json") for r in refs],
            "hits": [],
            "search_results": [],
            "metadata": meta,
            "warnings": [],
        }

    if provider == "ncbi":
        record, meta = parse_ncbi_payload(text, accession=accession, database=database)
        record, locus_meta = _slice_record_locus(
            record,
            seq_start=inp.seq_start,
            seq_stop=inp.seq_stop,
            flank_bp=inp.flank_bp,
            strand=inp.strand,
        )
        meta.update(locus_meta)
        meta["offline"] = True
        return {
            "resolved_accession": record.id,
            "record": record.model_dump(mode="json", by_alias=True),
            "structures_3d": [r.model_dump(mode="json") for r in record.current.structures_3d],
            "hits": [],
            "search_results": [],
            "metadata": meta,
            "warnings": [],
        }

    if provider == "addgene":
        acc = (accession or fixture_path.stem).strip().lstrip("#").removeprefix("addgene:")
        meta = {"addgene_id": acc, "origin_url": f"https://www.addgene.org/{acc}/", "offline": True}
        record = _parse_addgene_payload(text, acc=acc, meta=meta)
        return {
            "resolved_accession": acc,
            "record": record.model_dump(mode="json", by_alias=True),
            "structures_3d": [],
            "hits": [],
            "search_results": [],
            "metadata": meta,
            "warnings": [],
        }

    if provider == "ensembl":
        mol_hint: MoleculeType = "PROTEIN" if inp.ensembl_seq_type == "protein" else "DNA"
        if stripped.startswith(">"):
            record = _parse_fasta_fallback(text, default_molecule=mol_hint)
        else:
            data = json.loads(stripped)
            seq_val = str(data.get("seq") or data.get("sequence") or "").strip().upper()
            sid = str(data.get("id") or accession or fixture_path.stem)
            record = SequenceRecord.from_sequence(seq_val, id=sid, name=sid, molecule=mol_hint, topology="linear")
        return {
            "resolved_accession": record.id,
            "record": record.model_dump(mode="json", by_alias=True),
            "structures_3d": [],
            "hits": [],
            "search_results": [],
            "metadata": {"source_format": "ensembl_fixture", "offline": True},
            "warnings": [],
        }

    if provider == "uniprot":
        record, refs, meta = parse_uniprot_payload(text, accession=accession)
        meta["offline"] = True
        return {
            "resolved_accession": record.id,
            "record": record.model_dump(mode="json", by_alias=True),
            "structures_3d": [r.model_dump(mode="json") for r in refs],
            "hits": [],
            "search_results": [],
            "metadata": meta,
            "warnings": [],
        }

    if provider == "rcsb_pdb":
        if stripped.startswith("{"):
            record, refs, meta = parse_rcsb_entry_json(json.loads(stripped), accession=accession)
        else:
            record = _parse_fasta_fallback(text, default_molecule="PROTEIN")
            pdb_id = (accession or record.id).upper()
            refs = [
                Structure3DRef(
                    id=f"{pdb_id}_A",
                    source=f"pdb:{pdb_id}",
                    chain="A",
                    dna_start=0,
                    dna_end=0,
                    residue_offset=1,
                )
            ]
            record = record.model_copy(
                update={"current": record.current.model_copy(update={"structures_3d": refs})}
            )
            meta = {"source_format": "fasta", "pdb_id": pdb_id}
        meta["offline"] = True
        return {
            "resolved_accession": accession or (record.id if record else None),
            "record": record.model_dump(mode="json", by_alias=True) if record else None,
            "structures_3d": [r.model_dump(mode="json") for r in refs],
            "hits": [],
            "search_results": [],
            "metadata": meta,
            "warnings": [],
        }

    if provider == "alphafold_db":
        if stripped.startswith("{") or stripped.startswith("["):
            record, refs, meta = parse_alphafold_json(json.loads(stripped), accession=accession)
        else:
            record = _parse_fasta_fallback(text, default_molecule="PROTEIN")
            entry_id = f"AF-{accession}-F1" if accession else record.id
            refs = [
                Structure3DRef(
                    id=entry_id,
                    source=f"alphafold:{accession or record.id}",
                    chain="A",
                    dna_start=0,
                    dna_end=0,
                    residue_offset=1,
                )
            ]
            record = record.model_copy(
                update={"current": record.current.model_copy(update={"structures_3d": refs})}
            )
            meta = {"source_format": "fasta", "entry_id": entry_id}
        meta["offline"] = True
        return {
            "resolved_accession": accession or (record.id if record else None),
            "record": record.model_dump(mode="json", by_alias=True) if record else None,
            "structures_3d": [r.model_dump(mode="json") for r in refs],
            "hits": [],
            "search_results": [],
            "metadata": meta,
            "warnings": [],
        }

    raise ValueError(f"Unsupported offline fixture combination action={inp.action!r}, provider={provider!r}.")


def _fetch_remote(
    client: httpx.Client,
    *,
    inp: InputModel,
    provider: ConnectorProvider,
    database: str,
    blast_query: str | None,
    settings: SettingsModel,
    cfg: dict[str, Any],
    is_mocked: bool,
) -> dict[str, Any]:
    headers = {"User-Agent": str(cfg.get("user_agent") or f"NuklAIn/{__version__}")}
    action = inp.action
    accession = inp.accession

    if action == "search":
        if provider == "ncbi":
            term = (inp.query or inp.accession or "").strip()
            if not term:
                raise ValueError("`query` (or `accession`) is required for NCBI search.")
            esearch_url = str(cfg.get("esearch_url") or f"{cfg.get('base_url')}/esearch.fcgi")
            esummary_url = str(cfg.get("esummary_url") or f"{cfg.get('base_url')}/esummary.fcgi")
            es_resp = client.get(
                esearch_url,
                params={"db": database, "term": term, "retmax": str(settings.max_hits), "retmode": "json"},
                headers=headers,
            )
            es_resp.raise_for_status()
            es_json = es_resp.json()
            idlist = (es_json.get("esearchresult") or {}).get("idlist") or []
            if not idlist:
                return {
                    "resolved_accession": None,
                    "record": None,
                    "structures_3d": [],
                    "hits": [],
                    "search_results": [],
                    "metadata": {"source_format": "ncbi_esearch", "offline": False, "hit_count": 0},
                    "warnings": [],
                }
            sum_resp = client.get(
                esummary_url,
                params={"db": database, "id": ",".join(str(uid) for uid in idlist), "retmode": "json"},
                headers=headers,
            )
            sum_resp.raise_for_status()
            search_hits = _parse_ncbi_esummary_hits(sum_resp.json(), database=database, max_hits=settings.max_hits)
            return {
                "resolved_accession": search_hits[0].accession if search_hits else None,
                "record": None,
                "structures_3d": [],
                "hits": [],
                "search_results": [h.model_dump(mode="json") for h in search_hits],
                "metadata": {"source_format": "ncbi_esummary", "offline": False, "hit_count": len(search_hits)},
                "warnings": [],
            }
        if provider == "ensembl":
            return _fetch_ensembl_remote(
                client,
                action="search",
                accession=accession,
                query=inp.query,
                species=inp.species,
                seq_type=inp.ensembl_seq_type,
                max_hits=settings.max_hits,
                cfg=cfg,
                headers=headers,
            )
        raise ValueError(f"Provider {provider!r} does not support action='search'.")

    if action == "blast":
        if not blast_query:
            raise ValueError("BLAST query requires `sequence`, `input_path`, or `accession`.")
        submit_url = str(cfg.get("submit_url") or cfg.get("base_url"))
        poll_url = str(cfg.get("poll_url") or submit_url)
        max_polls = int(cfg.get("max_polls") or 30)
        poll_interval = 0.0 if is_mocked else float(cfg.get("poll_interval_s") or 10.0)

        put_resp = client.post(
            submit_url,
            data={
                "CMD": "Put",
                "PROGRAM": settings.blast_program,
                "DATABASE": database,
                "QUERY": blast_query,
                "HITLIST_SIZE": str(settings.max_hits),
                "FORMAT_TYPE": "JSON2_S",
            },
            headers=headers,
        )
        put_resp.raise_for_status()
        put_text = put_resp.text

        if "BlastOutput2" in put_text or '"hits"' in put_text or "<BlastOutput" in put_text:
            blast_hits, fmt = parse_blast_output(put_text, max_hits=settings.max_hits)
            return {
                "resolved_accession": accession,
                "record": None,
                "structures_3d": [],
                "hits": [h.model_dump(mode="json") for h in blast_hits],
                "search_results": [],
                "metadata": {"source_format": fmt, "offline": False, "hit_count": len(blast_hits)},
                "warnings": [],
            }

        rid, _rtoe = parse_qblast_put(put_text)
        if not rid:
            raise RuntimeError("NCBI QBlast Put response did not contain a valid RID.")

        for _ in range(max_polls):
            status_resp = client.get(
                poll_url,
                params={"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid},
                headers=headers,
            )
            status_resp.raise_for_status()
            status = parse_qblast_status(status_resp.text)
            if status == "READY":
                break
            if status in {"FAILED", "UNKNOWN"}:
                raise RuntimeError(f"NCBI QBlast job {rid!r} ended with status {status!r}.")
            if poll_interval > 0.0:
                time.sleep(poll_interval)
        else:
            raise TimeoutError(f"NCBI QBlast job {rid!r} exceeded max_polls={max_polls}.")

        result_resp = client.get(
            poll_url,
            params={"CMD": "Get", "FORMAT_TYPE": "JSON2_S", "RID": rid},
            headers=headers,
        )
        result_resp.raise_for_status()
        blast_hits, fmt = parse_blast_output(result_resp.text, max_hits=settings.max_hits)
        return {
            "resolved_accession": accession,
            "record": None,
            "structures_3d": [],
            "hits": [h.model_dump(mode="json") for h in blast_hits],
            "search_results": [],
            "metadata": {"source_format": fmt, "offline": False, "rid": rid, "hit_count": len(blast_hits)},
            "warnings": [],
        }

    if not accession:
        raise ValueError("`accession` is required for remote sequence/structure fetch.")

    if provider == "ncbi":
        efetch_url = str(cfg.get("efetch_url") or cfg.get("base_url"))
        rettype = "gp" if database in {"protein", "nr"} else str(cfg.get("default_rettype") or "gbwithparts")
        retmode = str(cfg.get("default_retmode") or "text")
        params: dict[str, str] = {"db": database, "id": accession, "rettype": rettype, "retmode": retmode}
        if inp.seq_start is not None or inp.seq_stop is not None:
            raw_s = inp.seq_start or 1
            raw_e = inp.seq_stop or raw_s
            lo, hi = min(raw_s, raw_e), max(raw_s, raw_e)
            params["seq_start"] = str(max(1, lo - inp.flank_bp))
            params["seq_stop"] = str(hi + inp.flank_bp)
            if inp.strand is not None:
                params["strand"] = str(inp.strand)
        resp = client.get(efetch_url, params=params, headers=headers)
        resp.raise_for_status()
        record, meta = parse_ncbi_payload(resp.text, accession=accession, database=database)
        record, locus_meta = _slice_record_locus(
            record,
            seq_start=inp.seq_start,
            seq_stop=inp.seq_stop,
            flank_bp=inp.flank_bp,
            strand=inp.strand,
        )
        meta.update(locus_meta)
        meta["offline"] = False
        return {
            "resolved_accession": record.id,
            "record": record.model_dump(mode="json", by_alias=True),
            "structures_3d": [r.model_dump(mode="json") for r in record.current.structures_3d],
            "hits": [],
            "search_results": [],
            "metadata": meta,
            "warnings": [],
        }

    if provider == "addgene":
        return _fetch_addgene_remote(client, accession=accession, cfg=cfg, headers=headers)

    if provider == "ensembl":
        return _fetch_ensembl_remote(
            client,
            action="fetch",
            accession=accession,
            query=inp.query,
            species=inp.species,
            seq_type=inp.ensembl_seq_type,
            max_hits=settings.max_hits,
            cfg=cfg,
            headers=headers,
        )

    if provider == "uniprot":
        url_tpl = str(cfg.get("entry_url_template") or f"{cfg.get('base_url')}/{{accession}}.json")
        resp = client.get(url_tpl.format(accession=accession), headers=headers)
        resp.raise_for_status()
        record, refs, meta = parse_uniprot_payload(resp.text, accession=accession)
        meta["offline"] = False
        return {
            "resolved_accession": record.id,
            "record": record.model_dump(mode="json", by_alias=True),
            "structures_3d": [r.model_dump(mode="json") for r in refs],
            "hits": [],
            "search_results": [],
            "metadata": meta,
            "warnings": [],
        }

    if provider == "rcsb_pdb":
        acc_upper = accession.strip().upper()
        entry_tpl = str(cfg.get("entry_url_template") or f"{cfg.get('base_url')}/{{accession}}")
        resp = client.get(entry_tpl.format(accession=acc_upper), headers=headers)
        resp.raise_for_status()
        text = resp.text
        pdb_record: SequenceRecord | None
        if text.lstrip().startswith("data_"):
            pdb_record, refs, meta = parse_mmcif(text, accession=acc_upper, provider=provider)
        elif text.lstrip().startswith(">"):
            pdb_record = _parse_fasta_fallback(text, default_molecule="PROTEIN")
            refs = [
                Structure3DRef(
                    id=f"{acc_upper}_A",
                    source=f"pdb:{acc_upper}",
                    chain="A",
                    dna_start=0,
                    dna_end=0,
                    residue_offset=1,
                )
            ]
            pdb_record = pdb_record.model_copy(
                update={"current": pdb_record.current.model_copy(update={"structures_3d": refs})}
            )
            meta = {"source_format": "fasta", "pdb_id": acc_upper}
        else:
            entry_json = resp.json()
            polymer_json: dict[str, Any] | None = None
            fasta_text: str | None = None
            if not entry_json.get("sequence") and not entry_json.get("entity_poly"):
                poly_tpl = cfg.get("polymer_entity_url_template")
                if isinstance(poly_tpl, str) and poly_tpl:
                    poly_resp = client.get(poly_tpl.format(accession=acc_upper), headers=headers)
                    if poly_resp.status_code == 200:
                        polymer_json = poly_resp.json()
                if polymer_json is None:
                    fasta_tpl = cfg.get("fasta_url_template")
                    if isinstance(fasta_tpl, str) and fasta_tpl:
                        fasta_resp = client.get(fasta_tpl.format(accession=acc_upper), headers=headers)
                        if fasta_resp.status_code == 200:
                            fasta_text = fasta_resp.text
            pdb_record, refs, meta = parse_rcsb_entry_json(
                entry_json,
                polymer_data=polymer_json,
                fasta_text=fasta_text,
                accession=acc_upper,
            )
        meta["offline"] = False
        return {
            "resolved_accession": acc_upper,
            "record": pdb_record.model_dump(mode="json", by_alias=True) if pdb_record else None,
            "structures_3d": [r.model_dump(mode="json") for r in refs],
            "hits": [],
            "search_results": [],
            "metadata": meta,
            "warnings": [],
        }

    if provider == "alphafold_db":
        pred_tpl = str(cfg.get("prediction_url_template") or f"{cfg.get('base_url')}/prediction/{{accession}}")
        resp = client.get(pred_tpl.format(accession=accession.strip()), headers=headers)
        resp.raise_for_status()
        text = resp.text
        af_record: SequenceRecord | None
        if text.lstrip().startswith("data_"):
            af_record, refs, meta = parse_mmcif(text, accession=accession, provider=provider)
        else:
            af_record, refs, meta = parse_alphafold_json(resp.json(), accession=accession)
        meta["offline"] = False
        return {
            "resolved_accession": af_record.id if af_record else accession,
            "record": af_record.model_dump(mode="json", by_alias=True) if af_record else None,
            "structures_3d": [r.model_dump(mode="json") for r in refs],
            "hits": [],
            "search_results": [],
            "metadata": meta,
            "warnings": [],
        }

    raise ValueError(f"Provider {provider!r} only supports action='blast' (got {action!r}).")


def execute(
    inp: InputModel,
    settings: SettingsModel,
    ctx: ActionContext,
    *,
    transport: httpx.BaseTransport | None = None,
    client: httpx.Client | None = None,
) -> OutputModel:
    """Search, fetch biological entries/vectors, or run remote/local BLAST with SHA-256 disk cache."""
    provider_cfg = _load_endpoints_config(ctx.workspace_root)
    effective_provider, effective_db = _effective_provider_and_db(inp, provider_cfg)

    resolved_fixture: Path | None = None
    fixture_digest: str | None = None
    if inp.offline_fixture is not None:
        resolved_fixture = resolve_tool_input_path(inp.offline_fixture, ctx)
        if not resolved_fixture.is_file():
            raise FileNotFoundError(f"Offline fixture file not found: {resolved_fixture}")
        fixture_digest = compute_seq_sha256(resolved_fixture.read_text(encoding="utf-8", errors="replace"))

    blast_query = _resolve_blast_query(inp, ctx) if inp.action == "blast" else None

    if inp.action == "fetch" and not (inp.accession and inp.accession.strip()) and inp.query and inp.query.strip():
        inp = inp.model_copy(update={"accession": inp.query.strip()})

    if inp.action == "fetch" and resolved_fixture is None and not (inp.accession and inp.accession.strip()):
        raise ValueError("`accession` or `offline_fixture` must be provided when action='fetch'.")
    if inp.action == "blast" and resolved_fixture is None and not blast_query:
        raise ValueError(
            "One of `sequence`, `input_path`, `accession`, or `offline_fixture` is required when action='blast'."
        )
    if inp.action == "search" and effective_provider not in {"vector_library", "ncbi", "ensembl"}:
        raise ValueError(
            f"Provider {effective_provider!r} does not support action='search' (use 'vector_library', 'ncbi', or 'ensembl')."
        )

    extra_digest: str | None = None
    if effective_provider == "local_blast":
        subj_sig = [str(p) for p in inp.subject_paths] + [r.current.sha256 for r in inp.subject_records]
        extra_digest = compute_settings_sha256({"subjects": subj_sig})

    hex_digest, cache_key = _compute_cache_key(
        inp=inp,
        effective_provider=effective_provider,
        effective_db=effective_db,
        settings=settings,
        blast_query=blast_query,
        fixture_digest=fixture_digest,
        extra_digest=extra_digest,
    )
    cache_path = ctx.workspace_root / ".nuklain" / "cache" / "connectors" / f"{hex_digest}.json"

    cached_payload: dict[str, Any] | None = None
    if settings.use_cache:
        cached_payload = _read_cached_payload(cache_path, settings.cache_ttl_hours)

    if cached_payload is not None:
        payload = cached_payload
    elif effective_provider == "vector_library" and resolved_fixture is None:
        payload = _run_vector_library(inp, settings, ctx)
        if settings.use_cache:
            _write_cached_payload(cache_path, cache_key, payload)
    elif effective_provider == "local_blast":
        if not blast_query:
            if resolved_fixture is not None:
                payload = _load_offline_fixture(
                    resolved_fixture,
                    inp=inp,
                    provider=effective_provider,
                    database=effective_db,
                    max_hits=settings.max_hits,
                )
            else:
                raise ValueError("`local_blast` requires a query `sequence`, `input_path`, or `accession`.")
        else:
            payload = _run_local_blast(inp, settings, ctx, blast_query)
        if settings.use_cache:
            _write_cached_payload(cache_path, cache_key, payload)
    elif resolved_fixture is not None:
        payload = _load_offline_fixture(
            resolved_fixture,
            inp=inp,
            provider=effective_provider,
            database=effective_db,
            max_hits=settings.max_hits,
        )
        if settings.use_cache:
            _write_cached_payload(cache_path, cache_key, payload)
    else:
        bound_transport = transport if transport is not None else _HTTP_TRANSPORT_VAR.get()
        is_mocked = (bound_transport is not None) or (client is not None)
        cfg = provider_cfg.get(effective_provider, {})
        timeout_s = float(settings.timeout_s or cfg.get("timeout_s") or 30.0)

        if client is not None:
            payload = _fetch_remote(
                client,
                inp=inp,
                provider=effective_provider,
                database=effective_db,
                blast_query=blast_query,
                settings=settings,
                cfg=cfg,
                is_mocked=True,
            )
        else:
            with httpx.Client(transport=bound_transport, timeout=timeout_s, follow_redirects=True) as http_client:
                payload = _fetch_remote(
                    http_client,
                    inp=inp,
                    provider=effective_provider,
                    database=effective_db,
                    blast_query=blast_query,
                    settings=settings,
                    cfg=cfg,
                    is_mocked=is_mocked,
                )
        if settings.use_cache:
            _write_cached_payload(cache_path, cache_key, payload)

    rec_raw = payload.get("record")
    record = SequenceRecord.model_validate(rec_raw) if isinstance(rec_raw, dict) else None
    refs = [Structure3DRef.model_validate(r) for r in payload.get("structures_3d", [])]
    hits = [BlastHit.model_validate(h) for h in payload.get("hits", [])]
    search_results = [SearchHit.model_validate(s) for s in payload.get("search_results", [])]
    metadata = dict(payload.get("metadata") or {})
    warnings = list(payload.get("warnings") or [])
    resolved_accession = payload.get("resolved_accession") or inp.accession

    written_path: Path | None = None
    if inp.output_path is not None:
        if record is None:
            warnings.append("`output_path` was requested, but no SequenceRecord was produced to save.")
        else:
            target_out = resolve_tool_output_path(inp.output_path, ctx)
            written_path = save_sequence(record, target_out)

    return OutputModel(
        action=inp.action,
        provider=effective_provider,
        accession=str(resolved_accession) if resolved_accession is not None else None,
        database=effective_db,
        cache_key=cache_key,
        cache_path=cache_path,
        record=record,
        structures_3d=refs,
        hits=hits,
        search_results=search_results,
        output_path=written_path,
        metadata=metadata,
        warnings=warnings,
    )


SPEC = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
