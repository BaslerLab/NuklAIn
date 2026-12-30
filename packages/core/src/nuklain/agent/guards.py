"""Context-safety, anti-loop, and handle-only execution guards for Fred.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import uuid
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, Field

from nuklain.config import canonical_json_dumps
from nuklain.model.sequence import SequenceRecord
from nuklain.registry.loader import ToolRegistry

_SEQUENCE_FILE_SUFFIXES: tuple[str, ...] = (
    ".nkl.gz",
    ".nkl",
    ".gb",
    ".gbk",
    ".genbank",
    ".dna",
    ".fa",
    ".fasta",
    ".fna",
    ".embl",
)

_CAPPED_LIST_KEYS: frozenset[str] = frozenset(
    {
        "cuts",
        "orfs",
        "features",
        "hits",
        "fragments",
        "blocked_sites",
        "off_targets",
        "windows",
        "entries",
        "records",
        "primers",
        "files",
        "transactions",
        "mutations",
        "cut_sites",
        "cds_checks",
        "forbidden_cuts",
    }
)

_LONG_SEQ_STRING_KEYS: frozenset[str] = frozenset(
    {"sequence", "seq", "amplicon_seq", "protein", "dna", "rna"}
)

_MULTI_FRAGMENT_TOOLS: frozenset[str] = frozenset({"gibson", "golden_gate", "ligation", "soe_pcr"})
_NO_CONSTRUCT_TOOLS: frozenset[str] = frozenset(
    {"campaign_run", "connectors", "example_gc_window", "logs", "ui_control", "wizard_run", "workspace_ops"}
)
_IUPAC_SEQ_CHARS: frozenset[str] = frozenset("ATGCRYSWKMBDHVNU")

_FENCE_BLOCK_RE = re.compile(r"^\s*```(?:[a-zA-Z0-9_-]+)?\s*\n?(.*?)\n?\s*```\s*$", re.DOTALL)
_LEADING_FENCE_RE = re.compile(r"^\s*```(?:[a-zA-Z0-9_-]+)?\s*", re.IGNORECASE)
_TRAILING_TICKS_RE = re.compile(r"\s*`+\s*$")


class ConstructDigestCard(BaseModel):
    """Compact <350-token digest card summarizing a `SequenceRecord` for LLM context."""

    kind: Literal["construct_digest"] = "construct_digest"
    id: str
    name: str | None = None
    molecule: str = "DNA"
    topology: str = "circular"
    length: int
    sha256: str = ""
    head_op: str | None = None
    feature_count: int = 0
    top_features: list[dict[str, Any]] = Field(default_factory=list)
    primer_count: int = 0


def _is_sequence_record_mapping(value: Mapping[str, Any]) -> bool:
    current = value.get("current")
    return (
        isinstance(value.get("id"), str)
        and isinstance(current, Mapping)
        and "length" in current
        and ("seq" in current or "sha256" in current)
    )


def summarize_sequence_record(rec_or_mapping: SequenceRecord | Mapping[str, Any]) -> ConstructDigestCard:
    """Convert any `SequenceRecord` or serialized record mapping into a compact `ConstructDigestCard`."""
    if isinstance(rec_or_mapping, SequenceRecord):
        rec_dict = rec_or_mapping.model_dump(mode="json", by_alias=True)
    else:
        rec_dict = dict(rec_or_mapping)

    raw_current = rec_dict.get("current")
    current: Mapping[str, Any] = raw_current if isinstance(raw_current, Mapping) else {}
    raw_len = current.get("length")
    if isinstance(raw_len, int):
        length = raw_len
    else:
        seq_val = current.get("seq")
        if isinstance(seq_val, list):
            length = sum(len(str(chunk)) for chunk in seq_val)
        elif isinstance(seq_val, str):
            length = len(seq_val)
        else:
            length = 0

    raw_features = current.get("features")
    features: list[Mapping[str, Any]] = (
        [f for f in raw_features if isinstance(f, Mapping)]
        if isinstance(raw_features, list)
        else []
    )
    top_features: list[dict[str, Any]] = []
    for feat in features[:8]:
        fid = str(feat.get("id") or "")[:40]
        label = str(feat.get("label") or fid)[:48]
        ftype = str(feat.get("type") or "misc_feature")[:24]
        top_features.append(
            {
                "id": fid,
                "type": ftype,
                "label": label,
                "start": feat.get("start"),
                "end": feat.get("end"),
                "strand": feat.get("strand", 1),
            }
        )

    raw_primers = current.get("primers")
    primer_count = len(raw_primers) if isinstance(raw_primers, list) else 0

    raw_name = rec_dict.get("name")
    name_str = str(raw_name)[:64] if raw_name is not None else None

    return ConstructDigestCard(
        id=str(rec_dict.get("id") or "unknown")[:64],
        name=name_str,
        molecule=str(rec_dict.get("molecule") or "DNA"),
        topology=str(rec_dict.get("topology") or "circular"),
        length=length,
        sha256=str(current.get("sha256") or "")[:71],
        head_op=str(rec_dict["head_op"])[:40] if rec_dict.get("head_op") is not None else None,
        feature_count=len(features),
        top_features=top_features,
        primer_count=primer_count,
    )


def _compact_schema_node(
    node: Any,
    defs: Mapping[str, Any],
    *,
    prop_name: str | None = None,
    depth: int = 0,
) -> dict[str, Any]:
    """Recursively compact a Pydantic JSON schema node, dropping heavy `$defs`."""
    if not isinstance(node, Mapping) or depth > 4:
        return {"type": "object"}

    if "$ref" in node:
        ref_name = str(node["$ref"]).rsplit("/", 1)[-1]
        if ref_name == "SequenceRecord":
            return {"type": "string"}
        if ref_name in {"CampaignPlan", "GibsonFragmentSpec", "GoldenGateFragmentSpec", "LigationFragmentSpec"}:
            return {"type": "object"}
        if ref_name == "ActorType":
            return {"type": "string"}
        resolved = defs.get(ref_name)
        if isinstance(resolved, Mapping):
            if "enum" in resolved or resolved.get("type") in {"string", "integer", "number", "boolean"}:
                return _compact_schema_node(resolved, defs, prop_name=prop_name, depth=depth + 1)
            return {"type": str(resolved.get("type") or "object")}
        return {"type": "string"}

    if "anyOf" in node and isinstance(node["anyOf"], list):
        non_null = [
            sub for sub in node["anyOf"] if isinstance(sub, Mapping) and sub.get("type") != "null"
        ]
        if len(non_null) == 1:
            return _compact_schema_node(non_null[0], defs, prop_name=prop_name, depth=depth + 1)
        if non_null:
            return _compact_schema_node(non_null[0], defs, prop_name=prop_name, depth=depth + 1)

    out: dict[str, Any] = {}
    if "enum" in node:
        out["enum"] = list(node["enum"])
    if "const" in node:
        out["const"] = node["const"]

    schema_type = node.get("type")
    if schema_type is not None:
        out["type"] = schema_type

    if schema_type == "array":
        items = node.get("items")
        out["items"] = (
            _compact_schema_node(items, defs, depth=depth + 1)
            if isinstance(items, Mapping)
            else {"type": "string"}
        )
    elif schema_type == "object":
        raw_props = node.get("properties")
        if isinstance(raw_props, Mapping) and depth == 0:
            compact_props: dict[str, Any] = {}
            for k, v in raw_props.items():
                key_str = str(k)
                if key_str == "actor":
                    continue
                if key_str == "record":
                    compact_props["construct_id"] = {"type": "string"}
                    continue
                if key_str == "records":
                    compact_props["record_ids"] = {
                        "type": "array",
                        "items": {"type": "string"},
                    }
                    continue
                compact_props[key_str] = _compact_schema_node(
                    v, defs, prop_name=key_str, depth=depth + 1
                )
            out["properties"] = compact_props
            if isinstance(node.get("required"), list):
                req = [
                    "construct_id" if str(r) == "record" else ("record_ids" if str(r) == "records" else str(r))
                    for r in node["required"]
                ]
                if req:
                    out["required"] = req

    if not out:
        out["type"] = "string"
    return out


def _trim_summary(text: str, max_len: int = 56) -> str:
    clean = " ".join(text.strip().split())
    if len(clean) <= max_len:
        return clean
    return clean[: max_len - 3].rstrip() + "..."


_KEEP_COMPACT_PROPS: frozenset[str] = frozenset(
    {
        "action",
        "operation",
        "mode",
        "construct_id",
        "input_path",
        "record_ids",
        "records",
        "fragments",
        "sequence",
        "sequences",
        "reference",
        "query",
        "reads",
        "enzymes",
        "enzyme",
        "fwd_primer",
        "rev_primer",
        "start",
        "end",
        "position",
        "target_start",
        "target_end",
        "target_feature",
        "whole_plasmid",
        "simulate_pcr",
        "fwd_enzyme",
        "rev_enzyme",
        "fwd_tail",
        "rev_tail",
        "flank_bp",
        "name_prefix",
        "background_construct_ids",
        "output_path",
        "to_format",
        "protocol_format",
        "provider",
        "accession",
        "target_op_id",
        "target",
        "wizard_id",
        "path",
        "content",
        "argv",
        "pattern",
        "limit",
        "preset",
        "destination_vector",
        "inserts",
        "n_variants",
        "feature_type",
        "feature_label",
        "feature_id",
        "primer_name",
        "primer_sequence",
        "primer_id",
        "linker_id",
        "product_id",
        "product_name",
        "allow_mass_deletion",
        "site_action",
        "mutation_pos",
        "alt_sequence",
    }
)


def _compact_tool_input_schema(spec: Any) -> dict[str, Any]:
    tool_id = spec.manifest.id
    raw_schema = spec.input_model.model_json_schema()
    defs = raw_schema.get("$defs")
    defs_map: Mapping[str, Any] = defs if isinstance(defs, Mapping) else {}
    compact_in = _compact_schema_node(raw_schema, defs_map, depth=0)
    props = compact_in.get("properties")
    if isinstance(props, dict):
        if tool_id in _MULTI_FRAGMENT_TOOLS:
            props.setdefault(
                "record_ids",
                {"type": "array", "items": {"type": "string"}},
            )
            if tool_id == "soe_pcr":
                props["fragments"] = {
                    "type": "array",
                    "items": {
                        "type": "object",
                        "properties": {
                            "construct_id": {"type": "string"},
                            "input_path": {"type": "string"},
                            "start": {"type": "integer"},
                            "end": {"type": "integer"},
                            "strand": {"type": "integer"},
                            "linker_id": {"type": "string"},
                            "spacer_seq": {"type": "string"},
                            "strip_stop_codon": {"type": "boolean"},
                        },
                    },
                }
            elif "fragments" in props:
                props["fragments"] = {
                    "type": "array",
                    "items": {
                        "type": "object",
                        "properties": {
                            "construct_id": {"type": "string"},
                            "input_path": {"type": "string"},
                        },
                    },
                }
            props.pop("sequences", None)
        elif tool_id not in _NO_CONSTRUCT_TOOLS and "construct_id" not in props:
            if "record" in (raw_schema.get("properties") or {}) or tool_id in {
                "align",
                "cloning_strategy",
                "enzyme_info",
            }:
                props["construct_id"] = {"type": "string"}
    return compact_in


def build_compact_mcp_tools(registry: ToolRegistry) -> list[dict[str, Any]]:
    """Produce slim MCP tool definitions (<36,000 bytes total) with construct handles."""
    return [
        {
            "name": entry.spec.manifest.id,
            "description": _trim_summary(entry.spec.manifest.summary, max_len=140),
            "inputSchema": _compact_tool_input_schema(entry.spec),
        }
        for entry in registry.list_entries()
    ]


def build_compact_agent_tools(
    registry: ToolRegistry,
    *,
    max_budget_chars: int = 35_500,
) -> list[dict[str, Any]]:
    """Produce unified ergonomic OpenAI tool definitions (<36,000 chars total) using construct handles."""
    tools: list[dict[str, Any]] = [
        {
            "type": "function",
            "function": {
                "name": "read_tool_docs",
                "description": "Read README and citations for a tool ID.",
                "parameters": {
                    "type": "object",
                    "properties": {"tool_id": {"type": "string"}},
                    "required": ["tool_id"],
                },
            },
        },
        {
            "type": "function",
            "function": {
                "name": "load_skill",
                "description": "Load detailed cloning/QC skill playbook by skill_id.",
                "parameters": {
                    "type": "object",
                    "properties": {"skill_id": {"type": "string"}},
                    "required": ["skill_id"],
                },
            },
        },
    ]

    for spec in registry.list_tools():
        tool_id = spec.manifest.id
        compact_in = _compact_tool_input_schema(spec)
        tools.append(
            {
                "type": "function",
                "function": {
                    "name": tool_id,
                    "description": _trim_summary(spec.manifest.summary),
                    "parameters": {
                        "type": "object",
                        "properties": {
                            "input": compact_in,
                            "settings": {"type": "object"},
                        },
                        "required": ["input"],
                    },
                },
            }
        )

    # Tiered compaction only engages if extensions push total schema size near ceiling.
    if len(json.dumps(tools)) >= max_budget_chars - 500:
        for item in tools:
            fn = item.get("function")
            if isinstance(fn, dict) and isinstance(fn.get("description"), str):
                fn["description"] = _trim_summary(fn["description"], max_len=36)

    if len(json.dumps(tools)) >= max_budget_chars:
        for item in tools:
            fn = item.get("function")
            if not isinstance(fn, dict):
                continue
            params = fn.get("parameters")
            if not isinstance(params, dict):
                continue
            top_props = params.get("properties")
            if not isinstance(top_props, dict):
                continue
            inp_obj = top_props.get("input")
            if not isinstance(inp_obj, dict):
                continue
            in_props = inp_obj.get("properties")
            if isinstance(in_props, dict) and len(in_props) > 8:
                req_set = set(str(r) for r in inp_obj.get("required", []) if isinstance(r, str))
                keep = req_set | _KEEP_COMPACT_PROPS
                pruned = {k: v for k, v in in_props.items() if k in keep}
                if pruned:
                    for pk, pv in pruned.items():
                        if isinstance(pv, dict) and isinstance(pv.get("enum"), list) and len(pv["enum"]) > 12:
                            pruned[pk] = {"type": str(pv.get("type") or "string")}
                    inp_obj["properties"] = pruned
                    inp_obj["additionalProperties"] = True

    if len(json.dumps(tools)) >= max_budget_chars:
        for item in tools:
            fn = item.get("function")
            if not isinstance(fn, dict):
                continue
            fn["description"] = _trim_summary(str(fn.get("description") or fn.get("name", "")), max_len=24)
            params = fn.get("parameters")
            if isinstance(params, dict) and isinstance(params.get("properties"), dict):
                params["properties"].pop("settings", None)
                inp_obj = params["properties"].get("input")
                if isinstance(inp_obj, dict) and isinstance(inp_obj.get("properties"), dict):
                    in_props = inp_obj["properties"]
                    for k, v in list(in_props.items()):
                        if isinstance(v, dict) and "items" in v and isinstance(v["items"], dict):
                            in_props[k] = {"type": "array", "items": {"type": str(v["items"].get("type") or "string")}}

    return tools


def _has_sequence_suffix(path_str: str) -> bool:
    low = path_str.strip().lower()
    return any(low.endswith(ext) for ext in _SEQUENCE_FILE_SUFFIXES)


def _compact_value(
    value: Any,
    *,
    key_name: str = "",
    max_list_rows: int = 25,
    preserve_docs: bool = False,
) -> Any:
    if isinstance(value, SequenceRecord):
        return summarize_sequence_record(value).model_dump(mode="json")

    if isinstance(value, Mapping):
        if _is_sequence_record_mapping(value):
            return summarize_sequence_record(value).model_dump(mode="json")

        out: dict[str, Any] = {}
        for raw_k, raw_v in value.items():
            k = str(raw_k)
            if k == "replay_spec":
                continue
            out[k] = _compact_value(
                raw_v,
                key_name=k,
                max_list_rows=max_list_rows,
                preserve_docs=preserve_docs,
            )
        return out

    if isinstance(value, (list, tuple)):
        items = [
            _compact_value(
                item,
                key_name=key_name,
                max_list_rows=max_list_rows,
                preserve_docs=preserve_docs,
            )
            for item in value
        ]
        if len(items) > max_list_rows and (key_name in _CAPPED_LIST_KEYS or len(items) > max_list_rows):
            return {
                "items": items[:max_list_rows],
                "total_count": len(items),
                "truncated": True,
            }
        return items

    if isinstance(value, str):
        if preserve_docs and key_name in {"docs", "instructions"}:
            return value if len(value) <= 8000 else f"{value[:7800]}\n...[docs truncated]"
        if key_name in _LONG_SEQ_STRING_KEYS and len(value) > 300:
            return (
                f"{value[:60]}...[{len(value)} chars omitted; use seq_inspect.inspect_window]"
                f"...{value[-30:]}"
            )
        if len(value) > 4000:
            return f"{value[:1200]}...[{len(value)} chars total; truncated]"
        return value

    return value


def _write_blob_json(full_payload: Mapping[str, Any], workspace_root: Path) -> tuple[str, str]:
    raw_text = canonical_json_dumps(dict(full_payload))
    raw_bytes = raw_text.encode("utf-8")
    sha_hex = hashlib.sha256(raw_bytes).hexdigest()
    blobs_dir = workspace_root.resolve() / ".nuklain" / "blobs"
    blobs_dir.mkdir(parents=True, exist_ok=True)
    target = blobs_dir / f"{sha_hex}.json"
    if not target.is_file() or target.stat().st_size != len(raw_bytes):
        tmp = blobs_dir / f".{sha_hex}.{uuid.uuid4().hex}.tmp"
        with tmp.open("wb") as fh:
            fh.write(raw_bytes)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, target)
    return f".nuklain/blobs/{sha_hex}.json", f"sha256:{sha_hex}"


_PRIMER_DESIGN_COMPACT_CANDIDATE_KEYS: tuple[str, ...] = (
    "id",
    "name",
    "direction",
    "sequence",
    "binding_tm",
    "full_tm",
    "tail_len",
    "start",
    "end",
    "qc_passed",
    "penalty",
)

_SPILL_PRESERVE_KEYS: tuple[str, ...] = (
    "record_id",
    "mode",
    "polymerase",
    "output_path",
    "order_sheet_path",
    "best_pair",
    "primers",
    "oligo_order_tsv",
    "warnings",
    "engine_used",
    "reaction_conditions",
    "oligo_order_rows",
)


def _compact_primer_summary(primer_obj: Any) -> Any:
    if not isinstance(primer_obj, Mapping):
        return primer_obj
    return {
        key: primer_obj[key]
        for key in _PRIMER_DESIGN_COMPACT_CANDIDATE_KEYS
        if key in primer_obj
    }


def _compact_pair_summary(pair_obj: Any) -> Any:
    if not isinstance(pair_obj, Mapping):
        return pair_obj
    out: dict[str, Any] = {}
    for key in (
        "rank",
        "amplicon_bp",
        "tm_diff",
        "recommended_anneal_tm",
        "heterodimer_dg",
        "qc_passed",
        "penalty",
    ):
        if key in pair_obj:
            out[key] = pair_obj[key]
    if "forward" in pair_obj:
        out["forward"] = _compact_primer_summary(pair_obj["forward"])
    if "reverse" in pair_obj:
        out["reverse"] = _compact_primer_summary(pair_obj["reverse"])
    return out


def _compact_primer_design_payload(compacted: dict[str, Any], *, max_chars: int) -> None:
    """Keep high-value `primer_design` fields inline while trimming bulky pair/candidate lists."""
    target = compacted.get("output") if isinstance(compacted.get("output"), dict) else compacted
    if not isinstance(target, dict):
        return

    raw_pairs = target.get("pairs")
    if isinstance(raw_pairs, dict) and isinstance(raw_pairs.get("items"), list):
        raw_pairs = raw_pairs["items"]
    if isinstance(raw_pairs, list):
        target["pairs"] = raw_pairs[:3]

    raw_cands = target.get("candidates")
    if isinstance(raw_cands, dict) and isinstance(raw_cands.get("items"), list):
        raw_cands = raw_cands["items"]
    if isinstance(raw_cands, list):
        target["candidates"] = raw_cands[:4]

    raw_matrix = target.get("pool_matrix")
    if isinstance(raw_matrix, list) and len(raw_matrix) > 25:
        target["pool_matrix"] = {
            "items": raw_matrix[:25],
            "total_count": len(raw_matrix),
            "truncated": True,
        }

    if len(canonical_json_dumps(compacted)) <= max_chars:
        return

    # Summarize secondary ranked pairs/candidates while keeping `best_pair` and order data intact.
    if isinstance(target.get("pairs"), list):
        target["pairs"] = [_compact_pair_summary(p) for p in target["pairs"][:3]]
    if isinstance(target.get("candidates"), list):
        target["candidates"] = [_compact_primer_summary(c) for c in target["candidates"][:4]]

    if len(canonical_json_dumps(compacted)) <= max_chars:
        return

    if isinstance(target.get("candidates"), list):
        target["candidates"] = target["candidates"][:2]
    if isinstance(target.get("pairs"), list):
        target["pairs"] = target["pairs"][:2]


def compact_tool_result_for_llm(
    tool_id: str,
    result_dict: Mapping[str, Any],
    *,
    workspace_root: Path | None = None,
    max_chars: int = 12_000,
    max_list_rows: int = 25,
) -> dict[str, Any]:
    """Compact tool output JSON for Fred's message history, spilling huge payloads to blobs."""
    if tool_id == "workspace_ops":
        output_obj = result_dict.get("output") if isinstance(result_dict.get("output"), Mapping) else result_dict
        if isinstance(output_obj, Mapping) and output_obj.get("action") == "read_file":
            path_val = str(output_obj.get("path") or "")
            content_val = output_obj.get("content")
            if _has_sequence_suffix(path_val) and isinstance(content_val, str):
                if len(content_val.encode("utf-8")) > 4096:
                    return {
                        "tool_id": "workspace_ops",
                        "status": "error",
                        "error": (
                            f"Refused raw read_file of sequence file `{path_val}` (> 4 KB). "
                            f"Use `seq_inspect` with `input_path='{path_val}'` "
                            "(`overview`, `query_features`, `inspect_window`) instead."
                        ),
                    }

    compacted = _compact_value(
        dict(result_dict),
        max_list_rows=max_list_rows,
        preserve_docs=(tool_id in {"read_tool_docs", "load_skill"}),
    )
    if not isinstance(compacted, dict):
        compacted = {"value": compacted}

    if tool_id == "primer_design":
        _compact_primer_design_payload(compacted, max_chars=max_chars)

    compact_json = canonical_json_dumps(compacted)
    if len(compact_json) <= max_chars:
        return compacted

    ws = (workspace_root or Path(".")).resolve()
    blob_rel, blob_sha = _write_blob_json(result_dict, ws)
    output_sub = compacted.get("output")
    summary_text = ""
    if isinstance(output_sub, Mapping) and output_sub.get("summary"):
        summary_text = str(output_sub["summary"])[:300]
    elif compacted.get("summary"):
        summary_text = str(compacted["summary"])[:300]

    spilled: dict[str, Any] = {
        "tool_id": tool_id,
        "status": compacted.get("status", "ok"),
        "blob_saved": True,
        "blob_path": blob_rel,
        "blob_sha256": blob_sha,
        "compact_chars": len(compact_json),
        "summary": summary_text or f"Output of `{tool_id}` was compacted.",
        "note": (
            f"Tool output exceeded {max_chars} chars and was compacted into internal storage `{blob_rel}`. "
            "Do NOT call `workspace_ops.read_file` on `.nuklain/blobs/` paths (internal storage only). "
            "Use `construct_id` handles and `seq_inspect` (`query_features`, `inspect_window`) to query details."
        ),
    }

    source_map = output_sub if isinstance(output_sub, Mapping) else compacted
    for key in _SPILL_PRESERVE_KEYS:
        if key in spilled or key not in source_map:
            continue
        val = source_map[key]
        if val is None:
            continue
        if len(canonical_json_dumps(val)) <= 4000:
            candidate = {**spilled, key: val}
            if len(canonical_json_dumps(candidate)) <= max_chars:
                spilled[key] = val
                continue
        if key == "best_pair":
            compact_bp = _compact_pair_summary(val)
            candidate = {**spilled, key: compact_bp}
            if len(canonical_json_dumps(candidate)) <= max_chars:
                spilled[key] = compact_bp

    return spilled


def _looks_like_inline_dna(raw: str, min_len: int) -> tuple[bool, int]:
    cleaned = "".join(raw.split()).upper()
    if len(cleaned) <= min_len:
        return False, len(cleaned)
    n_iupac = sum(1 for ch in cleaned if ch in _IUPAC_SEQ_CHARS)
    return (n_iupac / len(cleaned)) >= 0.85, len(cleaned)


class NoRawDnaWriteGuard:
    """Block LLM-authored raw DNA strings exceeding `max_inline_dna_bases` (default 120 bp)."""

    def __init__(self, *, max_inline_dna_bases: int = 120) -> None:
        self.max_inline_dna_bases = max_inline_dna_bases

    def check(
        self,
        tool_id: str,
        inp_dict: Mapping[str, Any],
        *,
        workspace_root: Path | None = None,
    ) -> str | None:
        """Return a helpful error string if `inp_dict` violates handle-only rules, else `None`."""
        limit = self.max_inline_dna_bases

        if tool_id == "workspace_ops":
            action = str(inp_dict.get("action") or "")
            path_str = str(inp_dict.get("path") or "")
            norm_path_low = path_str.replace("\\", "/").lower()
            if action in {"read_file", "write_file"} and ".nuklain/blobs" in norm_path_low:
                return (
                    f"Refused `workspace_ops.{action}` on internal `.nuklain/blobs/` storage (`{path_str}`). "
                    "Reference constructs via `construct_id` and inspect sequences with `seq_inspect`."
                )
            if action == "read_file" and path_str and _has_sequence_suffix(path_str) and workspace_root is not None:
                try:
                    ws = workspace_root.resolve()
                    p_obj = Path(path_str)
                    cand = p_obj.resolve() if p_obj.is_absolute() else (ws / p_obj).resolve()
                    if cand.is_relative_to(ws) and cand.is_file() and cand.stat().st_size > 4096:
                        return (
                            f"Refused raw `workspace_ops.read_file` on sequence file `{path_str}` "
                            f"({cand.stat().st_size} bytes > 4 KB). Use `seq_inspect` with "
                            f"`input_path='{path_str}'` (`overview`, `query_features`, `inspect_window`) instead."
                        )
                except OSError:
                    pass
            if action == "write_file" and path_str and _has_sequence_suffix(path_str):
                content = inp_dict.get("content")
                if isinstance(content, str):
                    body_lines = [ln for ln in content.splitlines() if not ln.lstrip().startswith(">")]
                    is_dna, n_bases = _looks_like_inline_dna("".join(body_lines), limit)
                    if is_dna:
                        return (
                            f"NoRawDnaWriteGuard blocked writing {n_bases} bp of inline DNA via `workspace_ops.write_file`. "
                            "Use `pcr`, `digest`, `gibson`, `golden_gate`, `convert`, or handle-based `seq_edit`."
                        )
            return None

        raw_seq = inp_dict.get("sequence")
        if isinstance(raw_seq, str):
            is_dna, n_bases = _looks_like_inline_dna(raw_seq, limit)
            if is_dna:
                return (
                    f"NoRawDnaWriteGuard blocked LLM-authored inline DNA `sequence` ({n_bases} bp > {limit} bp) "
                    f"on `{tool_id}`. Use construct handles (`construct_id`, `input_path`, `record_ids`) with "
                    "`pcr`, `digest`, `gibson`, `golden_gate`, or handle-based `seq_edit`."
                )

        raw_seqs = inp_dict.get("sequences")
        if isinstance(raw_seqs, list):
            for idx, item in enumerate(raw_seqs):
                if isinstance(item, str):
                    is_dna, n_bases = _looks_like_inline_dna(item, limit)
                    if is_dna:
                        return (
                            f"NoRawDnaWriteGuard blocked inline DNA `sequences[{idx}]` ({n_bases} bp > {limit} bp) "
                            f"on `{tool_id}`. Pass construct handles (`record_ids`, `input_paths`) instead."
                        )

        raw_frags = inp_dict.get("fragments")
        if isinstance(raw_frags, list):
            for idx, frag in enumerate(raw_frags):
                if isinstance(frag, Mapping) and isinstance(frag.get("sequence"), str):
                    is_dna, n_bases = _looks_like_inline_dna(frag["sequence"], limit)
                    if is_dna:
                        return (
                            f"NoRawDnaWriteGuard blocked inline DNA `fragments[{idx}].sequence` ({n_bases} bp > {limit} bp) "
                            f"on `{tool_id}`. Reference open constructs via `construct_id`, `record_ids`, or `input_path`."
                        )

        return None

    def enforce(
        self,
        tool_id: str,
        inp_dict: Mapping[str, Any],
        *,
        workspace_root: Path | None = None,
    ) -> None:
        """Raise `ValueError` when a guard violation is detected."""
        reason = self.check(tool_id, inp_dict, workspace_root=workspace_root)
        if reason is not None:
            raise ValueError(reason)


def validate_agent_tool_call_guards(
    tool_id: str,
    inp_dict: Mapping[str, Any],
    *,
    max_inline_dna_bases: int = 120,
    workspace_root: Path | None = None,
) -> str | None:
    """Validate LLM tool call inputs against handle-only DNA and bounded file-read guards."""
    return NoRawDnaWriteGuard(max_inline_dna_bases=max_inline_dna_bases).check(
        tool_id,
        inp_dict,
        workspace_root=workspace_root,
    )


_SENTENCE_SPLIT_RE = re.compile(r"(?:(?<!\.)(?<!\d)[.](?=\s|$)|[!?]+(?=\s|$)|\n+)")
_WORD_TOKEN_RE = re.compile(r"[a-z0-9_]+")
_PATH_MASK_RE = re.compile(r"(?:/|[A-Za-z]:\\)[^\s\"'`]{16,}")
_SHA_MASK_RE = re.compile(r"sha256:[0-9a-fA-F]{12,}")
_MD_RULE_RE = re.compile(r"\|[:\-\s|]+\|")


def _mask_repetitive_tokens(text: str) -> str:
    masked = _PATH_MASK_RE.sub("<PATH>", text)
    masked = _SHA_MASK_RE.sub("<SHA>", masked)
    return _MD_RULE_RE.sub("<RULE>", masked)


class ReasoningLoopGuard:
    """Detect runaway length, sliding-window n-gram repeats, or paraphrased sentence loops."""

    def __init__(
        self,
        *,
        max_thinking_chars: int = 32_000,
        ngram_len: int = 72,
        max_repeats: int = 5,
        window_chars: int = 3_500,
        jaccard_threshold: float = 0.88,
        jaccard_consecutive: int = 3,
        min_sentence_words: int = 4,
    ) -> None:
        self.max_thinking_chars = max_thinking_chars
        self.ngram_len = ngram_len
        self.max_repeats = max_repeats
        self.window_chars = window_chars
        self.jaccard_threshold = jaccard_threshold
        self.jaccard_consecutive = jaccard_consecutive
        self.min_sentence_words = min_sentence_words
        self.total_chars: int = 0
        self.tripped: bool = False
        self.reason: str | None = None
        self._buf: str = ""
        self._buf_offset: int = 0
        self._scan_pos: int = 0
        self._positions: dict[str, list[int]] = {}
        self._sent_buf: str = ""
        self._recent_sentences: list[frozenset[str]] = []

    def reset(self) -> None:
        """Reset streamed character counters, sliding-window n-grams, and sentence loop state."""
        self.total_chars = 0
        self.tripped = False
        self.reason = None
        self._buf = ""
        self._buf_offset = 0
        self._scan_pos = 0
        self._positions.clear()
        self._sent_buf = ""
        self._recent_sentences.clear()

    def _feed_sentences(self, delta: str) -> str | None:
        self._sent_buf += delta
        parts = _SENTENCE_SPLIT_RE.split(self._sent_buf)
        if len(parts) <= 1:
            if len(self._sent_buf) > 4000:
                self._sent_buf = self._sent_buf[-2000:]
            return None
        self._sent_buf = parts[-1]
        for raw_sent in parts[:-1]:
            words = _WORD_TOKEN_RE.findall(raw_sent.lower())
            if len(words) < self.min_sentence_words:
                continue
            tok_set = frozenset(words)
            self._recent_sentences.append(tok_set)
            if len(self._recent_sentences) > self.jaccard_consecutive:
                self._recent_sentences.pop(0)
            if len(self._recent_sentences) == self.jaccard_consecutive:
                all_similar = True
                for idx in range(self.jaccard_consecutive - 1):
                    a = self._recent_sentences[idx]
                    b = self._recent_sentences[idx + 1]
                    union_len = len(a | b)
                    sim = (len(a & b) / union_len) if union_len > 0 else 0.0
                    if sim < self.jaccard_threshold:
                        all_similar = False
                        break
                if all_similar:
                    self.tripped = True
                    self.reason = (
                        f"ReasoningLoopGuard triggered: {self.jaccard_consecutive} consecutive "
                        f"sentences matched with Jaccard similarity >= {self.jaccard_threshold:.2f}."
                    )
                    return self.reason
        return None

    def feed(self, delta: str) -> str | None:
        """Feed a streamed reasoning/prose chunk; return trip reason when loop/budget guard fires."""
        if self.tripped:
            return self.reason
        if not delta:
            return None

        self.total_chars += len(delta)
        if self.total_chars > self.max_thinking_chars:
            self.tripped = True
            self.reason = (
                f"ReasoningLoopGuard triggered: reasoning exceeded max_thinking_chars "
                f"({self.total_chars} > {self.max_thinking_chars})."
            )
            return self.reason

        sent_trip = self._feed_sentences(delta)
        if sent_trip is not None:
            return sent_trip

        self._buf += _mask_repetitive_tokens(delta)
        n = self.ngram_len
        limit = len(self._buf) - n + 1
        while self._scan_pos < limit:
            chunk = self._buf[self._scan_pos : self._scan_pos + n]
            stripped = chunk.strip()
            # Ignore pure whitespace or markdown divider bars (`----`, `====`)
            if len(stripped) >= 8 and not (set(stripped) <= {"-", "=", "_", "*", "~", " "}):
                global_end = self._buf_offset + self._scan_pos + n
                window_floor = global_end - self.window_chars
                occs = self._positions.get(chunk)
                if occs is None:
                    self._positions[chunk] = [global_end]
                else:
                    if (self._buf_offset + self._scan_pos) >= occs[-1]:
                        pruned = [pos for pos in occs if pos >= window_floor]
                        pruned.append(global_end)
                        self._positions[chunk] = pruned
                        if len(pruned) >= self.max_repeats:
                            self.tripped = True
                            self.reason = (
                                f"ReasoningLoopGuard triggered: {n}-char pattern repeated "
                                f"{len(pruned)} times within {self.window_chars}-char window "
                                f"(>= {self.max_repeats})."
                            )
                            return self.reason
            self._scan_pos += 1

        max_keep = max(self.window_chars, 500) + n
        if len(self._buf) > max_keep * 2:
            drop = len(self._buf) - max_keep
            self._buf = self._buf[drop:]
            self._buf_offset += drop
            self._scan_pos = max(0, self._scan_pos - drop)
            cutoff = self._buf_offset - self.window_chars
            for key in list(self._positions.keys()):
                kept = [p for p in self._positions[key] if p >= cutoff]
                if kept:
                    self._positions[key] = kept
                else:
                    del self._positions[key]

        return None


class ToolCycleGuard:
    """Detect repeated identical non-error tool calls and A <-> B oscillation cycles."""

    def __init__(
        self,
        *,
        max_identical_calls: int = 2,
        max_oscillation_cycles: int = 3,
    ) -> None:
        self.max_identical_calls = max_identical_calls
        self.max_oscillation_cycles = max_oscillation_cycles
        self._call_history: list[tuple[str, str]] = []
        self._tool_history: list[str] = []
        self._sig_counts: dict[tuple[str, str], int] = {}
        self._hinted_sigs: set[tuple[str, str]] = set()
        self._hinted_oscillations: set[tuple[str, str]] = set()
        self.hint_given: bool = False
        self.tripped: bool = False
        self.last_reason: str | None = None

    def reset(self) -> None:
        """Reset tracked tool call history and oscillation counters."""
        self._call_history.clear()
        self._tool_history.clear()
        self._sig_counts.clear()
        self._hinted_sigs.clear()
        self._hinted_oscillations.clear()
        self.hint_given = False
        self.tripped = False
        self.last_reason = None

    @staticmethod
    def canonicalize(tool_id: str, args: Mapping[str, Any]) -> tuple[str, str]:
        """Return canonical `(tool_id, canonical_args_json)` tuple."""
        return (tool_id.strip(), canonical_json_dumps(dict(args)))

    def record_call(
        self,
        tool_id: str,
        args: Mapping[str, Any],
    ) -> tuple[Literal["ok", "hint", "break"], str | None]:
        """Record a non-error tool call; return `('ok'|'hint'|'break', message)`."""
        sig = self.canonicalize(tool_id, args)
        self._call_history.append(sig)
        self._tool_history.append(sig[0])
        count = self._sig_counts.get(sig, 0) + 1
        self._sig_counts[sig] = count

        if len(self._call_history) >= 4:
            a, b, c, d = self._call_history[-4:]
            if a == c and b == d and a != b:
                pair_sorted = sorted((a[0], b[0]))
                pair_key = (pair_sorted[0], pair_sorted[1])
                if self.hint_given or pair_key in self._hinted_oscillations:
                    self.tripped = True
                    self.last_reason = (
                        f"ToolCycleGuard stopped execution: `{a[0]}` <-> `{b[0]}` "
                        "oscillation cycle repeated after remediation hint."
                    )
                    return "break", self.last_reason

        if count >= self.max_identical_calls:
            if sig in self._hinted_sigs or self.hint_given:
                self.tripped = True
                self.last_reason = (
                    f"ToolCycleGuard stopped execution: `{tool_id}` repeated identical "
                    f"arguments {count} times after remediation hint."
                )
                return "break", self.last_reason
            self._hinted_sigs.add(sig)
            self.hint_given = True
            return (
                "hint",
                f"ToolCycleGuard remediation hint: `{tool_id}` called {count} times with identical "
                "arguments. Change strategy: call `read_tool_docs`, adjust arguments, or synthesize "
                "your final response without repeating the call.",
            )

        needed = self.max_oscillation_cycles * 2
        if len(self._tool_history) >= needed:
            tail = self._tool_history[-needed:]
            t_a, t_b = tail[0], tail[1]
            if t_a != t_b and all(tail[i] == (t_a if i % 2 == 0 else t_b) for i in range(needed)):
                pair_sorted2 = sorted((t_a, t_b))
                pair_key2 = (pair_sorted2[0], pair_sorted2[1])
                if pair_key2 in self._hinted_oscillations or self.hint_given:
                    self.tripped = True
                    self.last_reason = (
                        f"ToolCycleGuard stopped execution: alternating `{t_a}` <-> `{t_b}` "
                        "tool cycle persisted after remediation hint."
                    )
                    return "break", self.last_reason
                self._hinted_oscillations.add(pair_key2)
                self.hint_given = True
                return (
                    "hint",
                    f"ToolCycleGuard remediation hint: alternating `{t_a}` <-> `{t_b}` tool cycle "
                    f"detected ({self.max_oscillation_cycles} repeats). Change strategy: call "
                    "`read_tool_docs`, modify inputs, or synthesize your final response.",
                )

        return "ok", None


class RepeatErrorBreaker:
    """Stop retry loops after repeated identical tool errors and attach remediation guidance."""

    def __init__(self, *, max_identical_errors: int = 2) -> None:
        self.max_identical_errors = max_identical_errors
        self._error_counts: dict[tuple[str, str], int] = {}
        self._last_error_step: dict[tuple[str, str], int] = {}
        self.tripped: bool = False
        self.last_guidance: str | None = None

    @staticmethod
    def build_remediation_guidance(tool_id: str, error: str) -> str:
        """Generate targeted remediation guidance for a repeated tool failure."""
        low = error.lower()
        hints: list[str] = []
        if "json" in low:
            hints.append("Emit strict plain JSON tool arguments with double-quoted keys and no markdown fences.")
        if "norawdnawriteguard" in low or "inline dna" in low:
            hints.append("Pass `construct_id` / `input_path` / `record_ids` instead of typing raw DNA.")
        if "read_file" in low or "seq_inspect" in low:
            hints.append("Use `seq_inspect` (`overview`, `query_features`, `inspect_window`) for sequence files.")
        if "enzyme" in low:
            hints.append(
                f"Verify REBASE enzyme names (`EcoRI`, `BsaI`, etc.) via `read_tool_docs(tool_id='{tool_id}')` or `seq_inspect`."
            )
        if "validation" in low or "extra_forbidden" in low or "field required" in low or "invalidtoolargumenterror" in low:
            hints.append(f"Call `read_tool_docs(tool_id='{tool_id}')` to verify exact required schema keys.")
        if ("not found" in low or "unknown" in low) and "enzyme" not in low:
            hints.append("Verify open construct IDs in Live Workspace Context or list files via `workspace_ops`.")
        if not hints:
            hints.append(f"Inspect parameters with `read_tool_docs(tool_id='{tool_id}')` or change strategy.")
        return f"RepeatErrorBreaker tripped on `{tool_id}` after identical error: {error}. Remediation: {' '.join(hints)}"

    def record_success(self, tool_id: str) -> None:
        """Clear error streak counters for `tool_id` after a successful call."""
        for key in [k for k in self._error_counts if k[0] == tool_id]:
            del self._error_counts[key]
            self._last_error_step.pop(key, None)

    def record_error(self, tool_id: str, error: str, *, step: int | None = None) -> str | None:
        """Record a tool error; return remediation guidance if identical errors repeat across steps."""
        norm_err = " ".join(error.strip().split())
        key = (tool_id, norm_err)
        if step is not None and self._last_error_step.get(key) == step:
            return None
        if step is not None:
            self._last_error_step[key] = step
        count = self._error_counts.get(key, 0) + 1
        self._error_counts[key] = count
        if count >= self.max_identical_errors:
            self.tripped = True
            self.last_guidance = self.build_remediation_guidance(tool_id, error)
            return self.last_guidance
        return None


_COMPACT_KEEP_KEYS: tuple[str, ...] = (
    "status",
    "summary",
    "error",
    "product_id",
    "output_path",
    "record_id",
    "wizard_id",
)


def _estimate_prompt_tokens(
    messages: Sequence[Mapping[str, Any]],
    tools: Sequence[Mapping[str, Any]] | None = None,
    *,
    tools_chars: int | None = None,
) -> int:
    msg_chars = sum(len(json.dumps(dict(m), default=str, ensure_ascii=False)) for m in messages)
    if tools_chars is None:
        tools_chars = len(json.dumps(list(tools), default=str, ensure_ascii=False)) if tools else 0
    total_chars = msg_chars + tools_chars
    return math.ceil(total_chars / 3.0) + len(messages) * 8 + 64


def _summarize_tool_message_content(raw_content: str) -> str:
    try:
        parsed = json.loads(raw_content)
    except Exception:
        parsed = None
    if isinstance(parsed, dict):
        compact: dict[str, Any] = {}
        for key in _COMPACT_KEEP_KEYS:
            if key in parsed and parsed[key] is not None:
                val = parsed[key]
                if isinstance(val, str):
                    compact[key] = val[:300]
                elif isinstance(val, (int, float, bool)):
                    compact[key] = val
                else:
                    compact[key] = str(val)[:300]
        compact["compacted"] = True
        compact["original_chars"] = len(raw_content)
        return json.dumps(compact, default=str, ensure_ascii=False)
    return json.dumps(
        {
            "compacted": True,
            "preview": raw_content[:300],
            "original_chars": len(raw_content),
        },
        ensure_ascii=False,
    )


def clamp_completion_max_tokens(
    requested_max: int,
    messages: Sequence[Mapping[str, Any]],
    tools: Sequence[Mapping[str, Any]] | None = None,
    model_ctx_limit: int = 48_000,
) -> int:
    """Clamp `max_tokens` so `estimated_prompt_tokens + max_tokens <= model_ctx_limit`."""
    est_prompt_tokens = _estimate_prompt_tokens(messages, tools)
    available = model_ctx_limit - est_prompt_tokens
    if available <= 1:
        return 1
    return max(1, min(int(requested_max), available))


def compact_conversation_history(
    messages: Sequence[Mapping[str, Any]],
    *,
    tools: Sequence[Mapping[str, Any]] | None = None,
    model_ctx_limit: int = 48_000,
    min_output_tokens: int = 4096,
) -> tuple[list[dict[str, Any]], bool]:
    """Shrink prior tool payloads and drop oldest completed turns to preserve output budget."""
    msgs: list[dict[str, Any]] = [dict(m) for m in messages]
    if not msgs:
        return msgs, False

    tools_chars = len(json.dumps(list(tools), default=str, ensure_ascii=False)) if tools else 0
    target_prompt_tokens = max(8192, model_ctx_limit - min_output_tokens)
    est = _estimate_prompt_tokens(msgs, tools, tools_chars=tools_chars)
    if est <= target_prompt_tokens:
        return msgs, False

    mutated = False
    current_turn_start = len(msgs)
    for idx in range(len(msgs) - 1, -1, -1):
        if msgs[idx].get("role") == "user":
            current_turn_start = idx
            break

    # Stage 1: Compact prior-turn tool responses (> 500 chars) while keeping full turn structure.
    for idx in range(current_turn_start):
        if msgs[idx].get("role") == "tool":
            raw_content = str(msgs[idx].get("content") or "")
            if len(raw_content) > 500:
                msgs[idx]["content"] = _summarize_tool_message_content(raw_content)
                mutated = True

    if mutated:
        est = _estimate_prompt_tokens(msgs, tools, tools_chars=tools_chars)
        if est <= target_prompt_tokens:
            return msgs, True

    # Stage 2: Compact older tool responses inside the active turn (excluding the tail).
    active_tail_cutoff = max(current_turn_start, len(msgs) - 4)
    for idx in range(current_turn_start, active_tail_cutoff):
        if msgs[idx].get("role") == "tool":
            raw_content = str(msgs[idx].get("content") or "")
            if len(raw_content) > 1500:
                msgs[idx]["content"] = _summarize_tool_message_content(raw_content)
                mutated = True

    if mutated:
        est = _estimate_prompt_tokens(msgs, tools, tools_chars=tools_chars)
        if est <= target_prompt_tokens:
            return msgs, True

    # Stage 3: Drop oldest completed turns wholesale so assistant/tool_call/tool pairs stay intact.
    while len(msgs) > 2 and est > target_prompt_tokens and current_turn_start > 1:
        next_user_idx: int | None = None
        for k in range(2, min(current_turn_start + 1, len(msgs))):
            if msgs[k].get("role") == "user":
                next_user_idx = k
                break
        if next_user_idx is None:
            break
        del msgs[1:next_user_idx]
        current_turn_start -= next_user_idx - 1
        mutated = True
        est = _estimate_prompt_tokens(msgs, tools, tools_chars=tools_chars)

    return msgs, mutated


def parse_fenced_tool_arguments(raw_str: str | None) -> dict[str, Any]:
    """Safely parse tool-call JSON arguments, stripping markdown fences and trailing backticks."""
    if raw_str is None:
        return {}
    stripped = raw_str.strip()
    if not stripped:
        return {}

    candidates: list[str] = [stripped]

    fenced_match = _FENCE_BLOCK_RE.match(stripped)
    if fenced_match:
        candidates.append(fenced_match.group(1).strip())

    no_lead = _LEADING_FENCE_RE.sub("", stripped)
    no_both = _TRAILING_TICKS_RE.sub("", no_lead).strip()
    if no_both and no_both not in candidates:
        candidates.append(no_both)

    if stripped.startswith("`") and stripped.endswith("`"):
        inner_tick = stripped.strip("`").strip()
        if inner_tick and inner_tick not in candidates:
            candidates.append(inner_tick)

    last_exc: json.JSONDecodeError | None = None
    for cand in candidates:
        try:
            parsed = json.loads(cand)
            return parsed if isinstance(parsed, dict) else {"value": parsed}
        except json.JSONDecodeError as exc:
            last_exc = exc

    assert last_exc is not None
    raise last_exc
