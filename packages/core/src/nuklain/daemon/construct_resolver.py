"""In-memory open-construct resolution and record sanitization for Fred tool calls.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import copy
import re
from collections.abc import Mapping
from pathlib import Path
from typing import Any

from nuklain.model.sequence import CurrentState, SequenceRecord
from nuklain.registry.recorder import InvalidToolArgumentError

_SINGLE_CONSTRUCT_TOOLS: frozenset[str] = frozenset(
    {
        "annotate",
        "codon_optimize",
        "convert",
        "crispr_design",
        "digest",
        "pcr",
        "primer_design",
        "protein_props",
        "render_figure",
        "seq_edit",
        "seq_inspect",
        "seq_ops",
        "translate",
    }
)

_MULTI_FRAGMENT_TOOLS: frozenset[str] = frozenset({"gibson", "golden_gate", "ligation", "soe_pcr"})

_SEQUENCE_ONLY_TOOLS: frozenset[str] = frozenset({"connectors", "example_gc_window"})

_NON_CONSTRUCT_TOOLS: frozenset[str] = frozenset(
    {"campaign_run", "logs", "ui_control", "wizard_run", "workspace_ops"}
)

_ENZYME_CONSTRUCT_ACTIONS: frozenset[str] = frozenset({"non_cutters", "unique_cutters", "flank_check"})

_SEQUENCE_RECORD_ALLOWED_KEYS: frozenset[str] = frozenset(
    {
        *SequenceRecord.model_fields.keys(),
        *(
            field.alias
            for field in SequenceRecord.model_fields.values()
            if field.alias is not None
        ),
    }
)

_CURRENT_STATE_ALLOWED_KEYS: frozenset[str] = frozenset(
    {
        *CurrentState.model_fields.keys(),
        *(
            field.alias
            for field in CurrentState.model_fields.values()
            if field.alias is not None
        ),
    }
)


_KNOWN_SEQ_EXTS: tuple[str, ...] = (
    ".nkl.gz",
    ".oc.json",
    ".nkl",
    ".dna",
    ".gbk",
    ".gb",
    ".genbank",
    ".embl",
    ".fasta",
    ".fa",
    ".fna",
    ".fastq",
    ".fq",
    ".ab1",
    ".abi",
    ".scf",
)

_CAMEL_RE_1 = re.compile(r"([A-Z]+)([A-Z][a-z])")
_CAMEL_RE_2 = re.compile(r"([a-z0-9])([A-Z])")


def _camel_to_snake(name: str) -> str:
    step1 = _CAMEL_RE_2.sub(r"\1_\2", _CAMEL_RE_1.sub(r"\1_\2", name))
    return step1.replace("-", "_").lower()


def _strip_seq_ext(token: str) -> str:
    clean = token.strip()
    low = clean.lower()
    for ext in _KNOWN_SEQ_EXTS:
        if low.endswith(ext):
            return clean[: len(clean) - len(ext)]
    return clean


def _normalize_ref_key(token: str) -> str:
    stripped = _strip_seq_ext(Path(token.strip()).name if ("/" in token or "\\" in token) else token.strip())
    return stripped.lower().replace("-", "").replace("_", "").replace(" ", "")


def _is_existing_workspace_file(token: str, workspace_root: Path | None) -> bool:
    try:
        p = Path(token)
        if p.is_file():
            return True
        if workspace_root is not None and not p.is_absolute():
            ws = workspace_root.resolve()
            cand = (ws / p).resolve()
            return cand.is_relative_to(ws) and cand.is_file()
    except OSError:
        return False
    return False


def normalize_agent_tool_args(
    tool_id: str,
    raw_args: Mapping[str, Any],
    spec: Any = None,
) -> tuple[dict[str, Any], dict[str, Any] | None, list[str]]:
    """Normalize nested/flat envelopes, settings extraction, camelCase keys, and safe aliases."""
    notes: list[str] = []
    in_fields: set[str] = set()
    set_fields: set[str] = set()
    if spec is not None:
        in_fields = set(spec.input_model.model_fields.keys())
        set_fields = set(spec.settings_model.model_fields.keys())

    raw_map = dict(raw_args)
    settings_dict: dict[str, Any] = {}
    if isinstance(raw_map.get("input"), Mapping) and "input" not in in_fields:
        inp_dict = copy.deepcopy(dict(raw_map["input"]))
        raw_settings = raw_map.get("settings")
        if isinstance(raw_settings, Mapping):
            settings_dict = copy.deepcopy(dict(raw_settings))
        for extra_k, extra_v in raw_map.items():
            if extra_k not in {"input", "settings"} and extra_k not in inp_dict:
                inp_dict[extra_k] = copy.deepcopy(extra_v)
    else:
        inp_dict = copy.deepcopy(raw_map)
        if isinstance(inp_dict.get("settings"), Mapping) and "settings" not in in_fields:
            settings_dict = copy.deepcopy(dict(inp_dict.pop("settings")))

    # Normalize camelCase -> snake_case for known settings and input fields.
    if set_fields:
        norm_settings: dict[str, Any] = {}
        for sk, sv in settings_dict.items():
            s_snake = _camel_to_snake(str(sk))
            if str(sk) in set_fields or s_snake not in set_fields:
                norm_settings[str(sk)] = sv
            else:
                norm_settings[s_snake] = sv
                notes.append(f"Normalized setting `{sk}` -> `{s_snake}`.")
        settings_dict = norm_settings

    # Lift top-level settings fields (or camelCase settings fields) out of inp_dict.
    for k in list(inp_dict.keys()):
        ks = str(k)
        k_snake = _camel_to_snake(ks)
        if ks in set_fields and ks not in in_fields:
            settings_dict.setdefault(ks, inp_dict.pop(k))
        elif ks not in in_fields and k_snake in set_fields and k_snake not in in_fields:
            settings_dict.setdefault(k_snake, inp_dict.pop(k))
            notes.append(f"Normalized top-level setting `{ks}` -> `{k_snake}`.")
        elif ks not in in_fields and k_snake in in_fields and k_snake not in inp_dict:
            inp_dict[k_snake] = inp_dict.pop(k)
            notes.append(f"Normalized input key `{ks}` -> `{k_snake}`.")

    # Unambiguous parameter aliases when the canonical key is absent.
    if "path" in inp_dict and "path" not in in_fields and "input_path" in in_fields and "input_path" not in inp_dict:
        inp_dict["input_path"] = inp_dict.pop("path")
        notes.append("Mapped alias `path` -> `input_path`.")

    if tool_id in {"primer_design", "crispr_design"}:
        if "start" in inp_dict and "target_start" not in inp_dict:
            inp_dict["target_start"] = inp_dict.pop("start")
            notes.append("Mapped alias `start` -> `target_start`.")
        if "end" in inp_dict and "target_end" not in inp_dict:
            inp_dict["target_end"] = inp_dict.pop("end")
            notes.append("Mapped alias `end` -> `target_end`.")

    if tool_id == "primer_design":
        bound_keys = ("fwd_start", "fwd_end", "rev_start", "rev_end")
        if (
            any(bk in inp_dict for bk in bound_keys)
            and "target_start" not in inp_dict
            and "target_end" not in inp_dict
        ):
            coords = [
                int(inp_dict[bk])
                for bk in bound_keys
                if isinstance(inp_dict.get(bk), int) and not isinstance(inp_dict.get(bk), bool)
            ]
            if len(coords) >= 2:
                lo, hi = min(coords), max(coords)
                if hi > lo:
                    for bk in bound_keys:
                        inp_dict.pop(bk, None)
                    inp_dict["target_start"] = lo
                    inp_dict["target_end"] = hi
                    notes.append(
                        f"Mapped `fwd_start`/`rev_end` coordinates to target interval [{lo}, {hi})."
                    )
        if "product_name" in inp_dict and "name_prefix" not in inp_dict:
            inp_dict["name_prefix"] = inp_dict.pop("product_name")
            notes.append("Mapped alias `product_name` -> `name_prefix`.")

    if tool_id == "convert":
        if "file_path" in inp_dict and "output_path" not in inp_dict:
            inp_dict["output_path"] = inp_dict.pop("file_path")
            notes.append("Mapped alias `file_path` -> `output_path`.")
        if "format" in inp_dict and "to_format" not in inp_dict:
            inp_dict["to_format"] = inp_dict.pop("format")
            notes.append("Mapped alias `format` -> `to_format`.")

    if tool_id == "seq_inspect" and "format" in inp_dict and "protocol_format" not in inp_dict:
        inp_dict["protocol_format"] = inp_dict.pop("format")
        notes.append("Mapped alias `format` -> `protocol_format`.")

    return inp_dict, (settings_dict or None), notes


def _assert_construct_id_matches_record(
    explicit_ref: Any,
    raw_record: Mapping[str, Any] | SequenceRecord | None,
    open_records: Mapping[str, dict[str, Any]],
) -> None:
    if not isinstance(explicit_ref, str) or raw_record is None:
        return
    ref_str = explicit_ref.strip()
    if not ref_str or ref_str.lower() in {"active", "current"}:
        return
    if isinstance(raw_record, SequenceRecord):
        rec_id = raw_record.id
        rec_name = raw_record.name or ""
    else:
        rec_id = str(raw_record.get("id") or "")
        rec_name = str(raw_record.get("name") or "")
    ref_norm = _normalize_ref_key(ref_str)
    rec_norms = {k for k in (_normalize_ref_key(rec_id), _normalize_ref_key(rec_name)) if k}
    if ref_norm in rec_norms:
        return
    cid, open_rec = _lookup_open_construct(ref_str, open_records, None, treat_as_path=False)
    if open_rec is not None and cid is not None:
        open_id = str(open_rec.get("id") or cid)
        if _normalize_ref_key(open_id) in rec_norms:
            return
    raise InvalidToolArgumentError(
        f"Construct mismatch: `construct_id='{ref_str}'` does not match inline `record` (`id='{rec_id}'`)."
    )


def sanitize_sequence_record_dict(raw: Any) -> dict[str, Any]:
    """Strip UI-only keys from a construct payload and normalize valid `SequenceRecord` fields."""
    if isinstance(raw, SequenceRecord):
        return raw.model_dump(mode="json", by_alias=True)
    if not isinstance(raw, Mapping):
        raise TypeError(f"Expected SequenceRecord or mapping, got {type(raw).__name__}")

    # Unwrap UI/API envelopes like `{"record": {...}, "residues_3d": [...]}`.
    candidate: Mapping[str, Any]
    if "record" in raw and "current" not in raw and isinstance(raw["record"], Mapping):
        candidate = raw["record"]
    else:
        candidate = raw

    filtered: dict[str, Any] = {
        str(k): copy.deepcopy(v)
        for k, v in candidate.items()
        if str(k) in _SEQUENCE_RECORD_ALLOWED_KEYS
    }

    current_val = filtered.get("current")
    if isinstance(current_val, Mapping):
        filtered["current"] = {
            str(k): copy.deepcopy(v)
            for k, v in current_val.items()
            if str(k) in _CURRENT_STATE_ALLOWED_KEYS
        }

    try:
        validated = SequenceRecord.model_validate(filtered)
        return validated.model_dump(mode="json", by_alias=True)
    except Exception:
        return filtered


def _extract_sequence_string(record_dict: Mapping[str, Any]) -> str:
    """Return uppercase contiguous sequence text from a `SequenceRecord`-like dict."""
    current = record_dict.get("current")
    if isinstance(current, Mapping):
        seq = current.get("seq")
        if isinstance(seq, str):
            return "".join(seq.split()).upper()
        if isinstance(seq, list):
            return "".join(str(chunk) for chunk in seq).upper()
    return ""


def _match_in_mapping(
    token: str,
    records_map: Mapping[str, dict[str, Any]],
) -> tuple[str | None, dict[str, Any] | None]:
    if not records_map:
        return None, None
    if token in records_map:
        return token, sanitize_sequence_record_dict(records_map[token])

    token_stem = _strip_seq_ext(Path(token).name if ("/" in token or "\\" in token) else token)
    token_low = token.lower()
    stem_low = token_stem.lower()
    norm_q = _normalize_ref_key(token)

    for cid, rec in records_map.items():
        if cid.lower() == token_low or _strip_seq_ext(cid).lower() == token_low:
            return cid, sanitize_sequence_record_dict(rec)

    for cid, rec in records_map.items():
        rec_name = rec.get("name")
        if isinstance(rec_name, str):
            rname_low = rec_name.strip().lower()
            if rname_low in {token_low, stem_low}:
                return cid, sanitize_sequence_record_dict(rec)

    if not ("/" in token or "\\" in token):
        for cid, rec in records_map.items():
            if cid.lower() == stem_low or _strip_seq_ext(cid).lower() == stem_low:
                return cid, sanitize_sequence_record_dict(rec)
        for cid, rec in records_map.items():
            rec_name = str(rec.get("name") or "")
            if _normalize_ref_key(cid) == norm_q or (
                rec_name and _normalize_ref_key(rec_name) == norm_q
            ):
                return cid, sanitize_sequence_record_dict(rec)

    return None, None


def _lookup_open_construct(
    ref: Any,
    open_records: Mapping[str, dict[str, Any]],
    active_construct_id: str | None,
    *,
    treat_as_path: bool = False,
    workspace_root: Path | None = None,
    ephemeral_records: Mapping[str, dict[str, Any]] | None = None,
    preserve_existing_disk_file: bool = False,
) -> tuple[str | None, dict[str, Any] | None]:
    """Resolve `"active"`, ID, display name, ephemeral fragments, workspace files, or stock vectors."""
    if not isinstance(ref, str):
        return None, None
    token = ref.strip()
    if not token:
        return None, None

    if token.lower() in {"active", "current"}:
        target_id = (
            active_construct_id
            if active_construct_id and active_construct_id in open_records
            else (next(iter(open_records), None))
        )
        if target_id and target_id in open_records:
            return target_id, sanitize_sequence_record_dict(open_records[target_id])
        return None, None

    # Do not shadow an actual file on disk when preserving source-format path semantics.
    disk_exists = _is_existing_workspace_file(token, workspace_root)
    if treat_as_path and disk_exists:
        if preserve_existing_disk_file or token not in open_records:
            return None, None

    cid, matched = _match_in_mapping(token, open_records)
    if matched is not None:
        return cid, matched

    if ephemeral_records:
        cid, matched = _match_in_mapping(token, ephemeral_records)
        if matched is not None:
            return cid, matched

    # Fuzzy fallback on prefix/suffix variations (e.g. "hcp2_core_fix" -> "hcp2_core")
    candidates = {**(ephemeral_records or {}), **open_records}
    token_clean = token.lower().removesuffix("_fix").removesuffix("_modified").removesuffix("_v2").removesuffix("_core").strip()
    for known_id, known_rec in candidates.items():
        k_clean = known_id.lower().strip()
        if token_clean and (k_clean == token_clean or k_clean.startswith(token_clean) or token_clean.startswith(k_clean)):
            return known_id, sanitize_sequence_record_dict(known_rec)

    if workspace_root is not None and not (preserve_existing_disk_file and disk_exists):
        try:
            from nuklain.tools.ui_control.tool import resolve_and_load_construct_for_ui

            loaded = resolve_and_load_construct_for_ui(token, workspace_root)
            if loaded is not None:
                loaded_dict, _rel = loaded
                sanitized = sanitize_sequence_record_dict(loaded_dict)
                loaded_id = str(sanitized.get("id") or _strip_seq_ext(Path(token).name))
                return loaded_id, sanitized
        except Exception:
            pass

    return None, None


def _resolve_fragment_entry(
    item: Any,
    open_records: Mapping[str, dict[str, Any]],
    active_construct_id: str | None,
    notes: list[str],
    idx: int,
    *,
    workspace_root: Path | None = None,
    ephemeral_records: Mapping[str, dict[str, Any]] | None = None,
) -> Any:
    """Resolve one `fragments` entry for `ligation`, `gibson`, `golden_gate`, or `soe_pcr`."""
    if isinstance(item, str):
        cid, resolved = _lookup_open_construct(
            item,
            open_records,
            active_construct_id,
            treat_as_path=True,
            workspace_root=workspace_root,
            ephemeral_records=ephemeral_records,
        )
        if resolved is not None:
            notes.append(f"Resolved fragments[{idx}]='{item}' to construct '{cid}'.")
            return {"record": resolved}
        return item

    if not isinstance(item, Mapping):
        return item

    frag = copy.deepcopy(dict(item))
    explicit_ref: Any = None
    for key in ("construct_id", "record_id"):
        if key in frag:
            val = frag.pop(key)
            if explicit_ref is None and val is not None:
                explicit_ref = val

    if isinstance(frag.get("record"), str):
        rec_ref = frag["record"]
        cid, resolved = _lookup_open_construct(
            rec_ref,
            open_records,
            active_construct_id,
            treat_as_path=False,
            workspace_root=workspace_root,
            ephemeral_records=ephemeral_records,
        )
        if resolved is not None:
            frag["record"] = resolved
            notes.append(f"Resolved fragments[{idx}].record='{rec_ref}' to construct '{cid}'.")
        else:
            frag.pop("record", None)
            notes.append(f"Unresolved fragments[{idx}].record='{rec_ref}'.")
    elif isinstance(frag.get("record"), Mapping) or isinstance(frag.get("record"), SequenceRecord):
        _assert_construct_id_matches_record(explicit_ref, frag["record"], open_records)
        frag["record"] = sanitize_sequence_record_dict(frag["record"])

    if "record" not in frag and explicit_ref is not None:
        cid, resolved = _lookup_open_construct(
            explicit_ref,
            open_records,
            active_construct_id,
            treat_as_path=False,
            workspace_root=workspace_root,
            ephemeral_records=ephemeral_records,
        )
        if resolved is not None:
            frag["record"] = resolved
            notes.append(f"Resolved fragments[{idx}] reference '{explicit_ref}' to '{cid}'.")
        else:
            notes.append(f"Unresolved fragment construct reference '{explicit_ref}'.")

    inp_path = frag.get("input_path")
    if "record" not in frag and isinstance(inp_path, str):
        cid, resolved = _lookup_open_construct(
            inp_path,
            open_records,
            active_construct_id,
            treat_as_path=True,
            workspace_root=workspace_root,
            ephemeral_records=ephemeral_records,
        )
        if resolved is not None:
            frag.pop("input_path", None)
            frag["record"] = resolved
            notes.append(
                f"Resolved fragments[{idx}].input_path='{inp_path}' to construct '{cid}'."
            )

    return frag


def _resolve_multi_fragment_inputs(
    raw: dict[str, Any],
    open_records: Mapping[str, dict[str, Any]],
    active_construct_id: str | None,
    notes: list[str],
    *,
    workspace_root: Path | None = None,
    ephemeral_records: Mapping[str, dict[str, Any]] | None = None,
) -> None:
    """Resolve `fragments`, `records`, `construct_ids`, `record_ids`, and `input_paths`."""
    # Remove single-construct stray helper keys on multi-fragment tools (`extra="forbid"`).
    for stray in ("construct_id", "record_id"):
        if stray in raw:
            raw.pop(stray, None)

    injected_records: list[dict[str, Any]] = []
    for ref_list_key in ("construct_ids", "record_ids"):
        if ref_list_key in raw:
            refs = raw.pop(ref_list_key)
            if isinstance(refs, list):
                for ref in refs:
                    cid, resolved = _lookup_open_construct(
                        ref,
                        open_records,
                        active_construct_id,
                        treat_as_path=False,
                        workspace_root=workspace_root,
                        ephemeral_records=ephemeral_records,
                    )
                    if resolved is not None:
                        injected_records.append(resolved)
                        notes.append(
                            f"Resolved {ref_list_key} entry '{ref}' to construct '{cid}'."
                        )
                    else:
                        notes.append(f"Unresolved {ref_list_key} entry '{ref}'.")

    if isinstance(raw.get("records"), list):
        clean_records: list[Any] = []
        for entry in raw["records"]:
            if isinstance(entry, str):
                cid, resolved = _lookup_open_construct(
                    entry,
                    open_records,
                    active_construct_id,
                    treat_as_path=False,
                    workspace_root=workspace_root,
                    ephemeral_records=ephemeral_records,
                )
                if resolved is not None:
                    clean_records.append(resolved)
                    notes.append(f"Resolved records entry '{entry}' to construct '{cid}'.")
                else:
                    notes.append(f"Unresolved records entry '{entry}'.")
            else:
                clean_records.append(sanitize_sequence_record_dict(entry))
        raw["records"] = clean_records + injected_records
    elif injected_records:
        raw["records"] = injected_records

    if isinstance(raw.get("input_paths"), list) and (open_records or ephemeral_records or workspace_root):
        paths = list(raw["input_paths"])
        resolved_pairs: list[tuple[bool, Any]] = []
        any_resolved = False
        for entry in paths:
            if isinstance(entry, str):
                cid, resolved = _lookup_open_construct(
                    entry,
                    open_records,
                    active_construct_id,
                    treat_as_path=True,
                    workspace_root=workspace_root,
                    ephemeral_records=ephemeral_records,
                )
                if resolved is not None:
                    any_resolved = True
                    resolved_pairs.append((True, resolved))
                    notes.append(
                        f"Resolved input_paths entry '{entry}' to construct '{cid}'."
                    )
                    continue
            resolved_pairs.append((False, entry))

        if any_resolved:
            raw.pop("input_paths", None)
            if all(flag for flag, _ in resolved_pairs):
                existing_raw = raw.get("records")
                existing: list[Any] = list(existing_raw) if isinstance(existing_raw, list) else []
                raw["records"] = [*existing, *(val for _, val in resolved_pairs)]
            else:
                frags_raw = raw.get("fragments")
                fragments: list[Any] = list(frags_raw) if isinstance(frags_raw, list) else []
                for is_rec, val in resolved_pairs:
                    fragments.append({"record": val} if is_rec else {"input_path": val})
                raw["fragments"] = fragments

    if isinstance(raw.get("fragments"), list):
        raw["fragments"] = [
            _resolve_fragment_entry(
                entry,
                open_records,
                active_construct_id,
                notes,
                idx,
                workspace_root=workspace_root,
                ephemeral_records=ephemeral_records,
            )
            for idx, entry in enumerate(raw["fragments"])
        ]


def _resolve_sequence_only_inputs(
    tool_name: str,
    raw: dict[str, Any],
    open_records: Mapping[str, dict[str, Any]],
    active_construct_id: str | None,
    notes: list[str],
    *,
    workspace_root: Path | None = None,
    ephemeral_records: Mapping[str, dict[str, Any]] | None = None,
) -> None:
    """Resolve construct references into raw `sequence` for `example_gc_window` / `connectors`."""
    explicit_ref: Any = None
    has_explicit_ref = False
    for key in ("construct_id", "record_id", "record"):
        if key in raw:
            val = raw.pop(key)
            has_explicit_ref = True
            if explicit_ref is None and val is not None:
                explicit_ref = val

    resolved_rec: dict[str, Any] | None = None
    if explicit_ref is not None:
        if isinstance(explicit_ref, Mapping) or isinstance(explicit_ref, SequenceRecord):
            resolved_rec = sanitize_sequence_record_dict(explicit_ref)
        else:
            cid, resolved = _lookup_open_construct(
                explicit_ref,
                open_records,
                active_construct_id,
                treat_as_path=False,
                workspace_root=workspace_root,
                ephemeral_records=ephemeral_records,
            )
            if resolved is not None:
                resolved_rec = resolved
                notes.append(f"Resolved construct reference '{explicit_ref}' to '{cid}'.")
            else:
                notes.append(f"Unresolved construct reference '{explicit_ref}'.")

    path_key = "input_file" if "input_file" in raw else "input_path"
    if resolved_rec is None and isinstance(raw.get(path_key), str):
        path_val = raw[path_key]
        cid, resolved = _lookup_open_construct(
            path_val,
            open_records,
            active_construct_id,
            treat_as_path=True,
            workspace_root=workspace_root,
            ephemeral_records=ephemeral_records,
        )
        if resolved is not None:
            raw.pop(path_key, None)
            resolved_rec = resolved
            notes.append(f"Resolved {path_key}='{path_val}' to construct '{cid}'.")

    if (
        resolved_rec is None
        and not has_explicit_ref
        and tool_name == "example_gc_window"
        and not raw.get("sequence")
        and not raw.get("input_file")
        and active_construct_id
        and active_construct_id in open_records
    ):
        resolved_rec = sanitize_sequence_record_dict(open_records[active_construct_id])
        notes.append(f"Auto-injected active construct '{active_construct_id}'.")

    if resolved_rec is not None and not raw.get("sequence"):
        seq = _extract_sequence_string(resolved_rec)
        if seq:
            raw["sequence"] = seq
        if tool_name == "example_gc_window" and "topology" not in raw and resolved_rec.get("topology"):
            raw["topology"] = resolved_rec["topology"]


def _resolve_align_inputs(
    raw: dict[str, Any],
    open_records: Mapping[str, dict[str, Any]],
    active_construct_id: str | None,
    notes: list[str],
    *,
    workspace_root: Path | None = None,
    ephemeral_records: Mapping[str, dict[str, Any]] | None = None,
) -> None:
    """Resolve `reference`, `record`, `query`, `sequences`, and `reads` for `align`."""
    for single_key in ("reference", "record", "query"):
        val = raw.get(single_key)
        if isinstance(val, Mapping) or isinstance(val, SequenceRecord):
            raw[single_key] = sanitize_sequence_record_dict(val)
        elif isinstance(val, str):
            cid, resolved = _lookup_open_construct(
                val,
                open_records,
                active_construct_id,
                treat_as_path=True,
                workspace_root=workspace_root,
                ephemeral_records=ephemeral_records,
            )
            if resolved is not None:
                raw[single_key] = resolved
                notes.append(f"Resolved align.{single_key}='{val}' to construct '{cid}'.")

    for ref_alias in ("construct_id", "record_id"):
        if ref_alias in raw:
            alias_val = raw.pop(ref_alias)
            if alias_val is not None:
                if isinstance(raw.get("reference"), Mapping):
                    _assert_construct_id_matches_record(alias_val, raw["reference"], open_records)
                elif isinstance(raw.get("record"), Mapping):
                    _assert_construct_id_matches_record(alias_val, raw["record"], open_records)
                elif raw.get("reference") is None and raw.get("record") is None:
                    cid, resolved = _lookup_open_construct(
                        alias_val,
                        open_records,
                        active_construct_id,
                        treat_as_path=False,
                        workspace_root=workspace_root,
                        ephemeral_records=ephemeral_records,
                    )
                    if resolved is not None:
                        raw["reference"] = resolved
                        notes.append(
                            f"Resolved align.{ref_alias}='{alias_val}' to reference '{cid}'."
                        )

    for list_key in ("sequences", "reads"):
        items = raw.get(list_key)
        if isinstance(items, list):
            new_items: list[Any] = []
            for idx, entry in enumerate(items):
                if isinstance(entry, Mapping) or isinstance(entry, SequenceRecord):
                    new_items.append(sanitize_sequence_record_dict(entry))
                elif isinstance(entry, str):
                    cid, resolved = _lookup_open_construct(
                        entry,
                        open_records,
                        active_construct_id,
                        treat_as_path=True,
                        workspace_root=workspace_root,
                        ephemeral_records=ephemeral_records,
                    )
                    if resolved is not None:
                        new_items.append(resolved)
                        notes.append(
                            f"Resolved align.{list_key}[{idx}]='{entry}' to construct '{cid}'."
                        )
                    else:
                        new_items.append(entry)
                else:
                    new_items.append(entry)
            raw[list_key] = new_items

    mode = str(raw.get("mode") or "")
    has_ref = any(
        raw.get(k) is not None
        for k in ("reference", "record", "reference_path", "reference_sequence")
    )
    if (
        not has_ref
        and (mode in {"pairwise", "verify_plasmid"} or (not mode and (raw.get("query") or raw.get("reads"))))
        and active_construct_id
        and active_construct_id in open_records
    ):
        raw["reference"] = sanitize_sequence_record_dict(open_records[active_construct_id])
        notes.append(f"Auto-injected active open construct '{active_construct_id}' as align.reference.")


def _resolve_strategy_or_enzyme_inputs(
    tool_name: str,
    raw: dict[str, Any],
    open_records: Mapping[str, dict[str, Any]],
    active_construct_id: str | None,
    notes: list[str],
    *,
    workspace_root: Path | None = None,
    ephemeral_records: Mapping[str, dict[str, Any]] | None = None,
) -> None:
    """Resolve construct handles on `cloning_strategy` and `enzyme_info` without over-injecting."""
    for single_key in ("record", "destination_vector", "vector", "insert"):
        val = raw.get(single_key)
        if isinstance(val, Mapping) or isinstance(val, SequenceRecord):
            raw[single_key] = sanitize_sequence_record_dict(val)
        elif isinstance(val, str):
            cid, resolved = _lookup_open_construct(
                val,
                open_records,
                active_construct_id,
                treat_as_path=True,
                workspace_root=workspace_root,
                ephemeral_records=ephemeral_records,
            )
            if resolved is not None:
                raw[single_key] = resolved
                notes.append(f"Resolved {tool_name}.{single_key}='{val}' to '{cid}'.")

    for alias_key in ("construct_id", "record_id"):
        if alias_key in raw:
            alias_val = raw.pop(alias_key)
            if alias_val is not None:
                if isinstance(raw.get("record"), Mapping):
                    _assert_construct_id_matches_record(alias_val, raw["record"], open_records)
                elif raw.get("record") is None:
                    cid, resolved = _lookup_open_construct(
                        alias_val,
                        open_records,
                        active_construct_id,
                        treat_as_path=False,
                        workspace_root=workspace_root,
                        ephemeral_records=ephemeral_records,
                    )
                    if resolved is not None:
                        raw["record"] = resolved
                        notes.append(f"Resolved {tool_name}.{alias_key}='{alias_val}' to '{cid}'.")

    for list_key in ("records", "inserts", "construct_ids", "record_ids"):
        items = raw.get(list_key)
        if isinstance(items, list):
            resolved_list: list[Any] = []
            for entry in items:
                if isinstance(entry, Mapping) or isinstance(entry, SequenceRecord):
                    resolved_list.append(sanitize_sequence_record_dict(entry))
                elif isinstance(entry, str):
                    cid, resolved = _lookup_open_construct(
                        entry,
                        open_records,
                        active_construct_id,
                        treat_as_path=True,
                        workspace_root=workspace_root,
                        ephemeral_records=ephemeral_records,
                    )
                    if resolved is not None:
                        resolved_list.append(resolved)
                        notes.append(f"Resolved {tool_name}.{list_key}='{entry}' to '{cid}'.")
                    else:
                        resolved_list.append(entry)
                else:
                    resolved_list.append(entry)
            if list_key in {"construct_ids", "record_ids"}:
                raw.pop(list_key, None)
                existing_raw = raw.get("records")
                existing = list(existing_raw) if isinstance(existing_raw, list) else []
                raw["records"] = existing + resolved_list
            else:
                raw[list_key] = resolved_list

    if (
        tool_name == "enzyme_info"
        and str(raw.get("action") or "") in _ENZYME_CONSTRUCT_ACTIONS
        and raw.get("record") is None
        and not raw.get("records")
        and not raw.get("input_path")
        and not raw.get("sequence")
        and not raw.get("motif")
        and active_construct_id
        and active_construct_id in open_records
    ):
        raw["record"] = sanitize_sequence_record_dict(open_records[active_construct_id])
        notes.append(f"Auto-injected active open construct '{active_construct_id}' for enzyme_info.")


def resolve_construct_inputs(
    tool_name: str,
    args: Mapping[str, Any],
    open_records: Mapping[str, dict[str, Any]],
    active_construct_id: str | None = None,
    *,
    workspace_root: Path | None = None,
    ephemeral_records: Mapping[str, dict[str, Any]] | None = None,
) -> tuple[dict[str, Any], list[str]]:
    """Resolve `"active"`, open constructs, ephemeral intermediates, workspace files, and stock vectors."""
    raw = copy.deepcopy(dict(args))
    notes: list[str] = []
    tool = (tool_name or "").strip()

    if tool == "ui_control":
        if raw.get("construct_id") == "active" and active_construct_id:
            raw["construct_id"] = active_construct_id
            notes.append(f"Resolved ui_control.construct_id='active' to '{active_construct_id}'.")
        return raw, notes

    if tool == "wizard_run":
        if raw.get("action", "run") == "run" and open_records:
            inputs_val = raw.get("inputs")
            if inputs_val is None or not isinstance(inputs_val, Mapping):
                inputs_dict: dict[str, Any] = {}
            else:
                inputs_dict = dict(inputs_val)
            if "open_records" not in inputs_dict:
                inputs_dict["open_records"] = {
                    cid: sanitize_sequence_record_dict(rec)
                    for cid, rec in open_records.items()
                }
                notes.append(
                    f"Bridged {len(open_records)} open construct(s) into wizard_run.inputs.open_records."
                )
            if active_construct_id and "active_construct_id" not in inputs_dict:
                inputs_dict["active_construct_id"] = active_construct_id
            raw["inputs"] = inputs_dict
        return raw, notes

    if tool in _NON_CONSTRUCT_TOOLS:
        return raw, notes

    if tool in _MULTI_FRAGMENT_TOOLS:
        _resolve_multi_fragment_inputs(
            raw,
            open_records,
            active_construct_id,
            notes,
            workspace_root=workspace_root,
            ephemeral_records=ephemeral_records,
        )
        return raw, notes

    if tool in _SEQUENCE_ONLY_TOOLS:
        _resolve_sequence_only_inputs(
            tool,
            raw,
            open_records,
            active_construct_id,
            notes,
            workspace_root=workspace_root,
            ephemeral_records=ephemeral_records,
        )
        return raw, notes

    if tool == "align":
        _resolve_align_inputs(
            raw,
            open_records,
            active_construct_id,
            notes,
            workspace_root=workspace_root,
            ephemeral_records=ephemeral_records,
        )
        return raw, notes

    if tool in {"enzyme_info", "cloning_strategy"}:
        _resolve_strategy_or_enzyme_inputs(
            tool,
            raw,
            open_records,
            active_construct_id,
            notes,
            workspace_root=workspace_root,
            ephemeral_records=ephemeral_records,
        )
        return raw, notes

    # Single-construct tools (and unknown/plugin tools that accept `record`).
    if isinstance(raw.get("record"), Mapping) or isinstance(raw.get("record"), SequenceRecord):
        raw["record"] = sanitize_sequence_record_dict(raw["record"])

    explicit_ref: Any = None
    has_explicit_ref = False
    for key in ("construct_id", "record_id"):
        if key in raw:
            val = raw.pop(key)
            if val is not None:
                has_explicit_ref = True
                if explicit_ref is None:
                    explicit_ref = val

    if isinstance(raw.get("record"), Mapping) and explicit_ref is not None:
        _assert_construct_id_matches_record(explicit_ref, raw["record"], open_records)

    if isinstance(raw.get("record"), str):
        has_explicit_ref = True
        explicit_ref = raw.pop("record")

    if raw.get("record") is None and explicit_ref is not None:
        cid, resolved = _lookup_open_construct(
            explicit_ref,
            open_records,
            active_construct_id,
            treat_as_path=False,
            workspace_root=workspace_root,
            ephemeral_records=ephemeral_records,
        )
        if resolved is not None:
            raw["record"] = resolved
            notes.append(f"Resolved construct reference '{explicit_ref}' to '{cid}'.")
        else:
            raw.pop("record", None)
            notes.append(f"Unresolved construct reference '{explicit_ref}'.")

    if raw.get("record") is None and isinstance(raw.get("input_path"), str):
        inp_path = raw["input_path"]
        cid, resolved = _lookup_open_construct(
            inp_path,
            open_records,
            active_construct_id,
            treat_as_path=True,
            workspace_root=workspace_root,
            ephemeral_records=ephemeral_records,
            preserve_existing_disk_file=(tool == "convert"),
        )
        if resolved is not None:
            raw.pop("input_path", None)
            raw["record"] = resolved
            notes.append(f"Resolved input_path='{inp_path}' to construct '{cid}'.")

    # Auto-inject active open construct when caller omitted sequence source on single-construct tools.
    if (
        tool in _SINGLE_CONSTRUCT_TOOLS
        and not has_explicit_ref
        and raw.get("record") is None
        and not raw.get("input_path")
        and not raw.get("input_paths")
        and not raw.get("sequence")
        and not raw.get("protein_sequence")
        and active_construct_id
        and active_construct_id in open_records
    ):
        # Do not force `record` onto `render_figure` when rendering standalone gel lanes/sizes.
        if tool != "render_figure" or (
            raw.get("gel_lanes") is None and raw.get("fragment_sizes") is None
        ):
            raw["record"] = sanitize_sequence_record_dict(open_records[active_construct_id])
            notes.append(f"Auto-injected active open construct '{active_construct_id}'.")

    if tool == "primer_design" and isinstance(raw.get("background_construct_ids"), list):
        target_rec = raw.get("record") if isinstance(raw.get("record"), Mapping) else None
        target_id = str(target_rec.get("id") or "") if target_rec else ""
        target_name = str(target_rec.get("name") or "") if target_rec else ""
        target_norms = {k for k in (_normalize_ref_key(target_id), _normalize_ref_key(target_name)) if k}
        kept_bg_ids: list[Any] = []
        extra_bg_seqs: list[str] = list(raw.get("background_sequences") or []) if isinstance(raw.get("background_sequences"), list) else []
        for entry in raw["background_construct_ids"]:
            if not isinstance(entry, str) or not entry.strip():
                kept_bg_ids.append(entry)
                continue
            token = entry.strip()
            if token.lower() in {"active", "current"}:
                if active_construct_id and active_construct_id in open_records:
                    active_rec = open_records[active_construct_id]
                    active_norm = _normalize_ref_key(str(active_rec.get("id") or active_construct_id))
                    if active_norm in target_norms or not target_norms:
                        notes.append(
                            f"Skipped background_construct_ids entry '{entry}' (matches active target construct)."
                        )
                        continue
                    seq_str = _extract_sequence_string(active_rec)
                    if seq_str:
                        extra_bg_seqs.append(seq_str)
                        notes.append(
                            f"Resolved background_construct_ids entry '{entry}' to open construct '{active_construct_id}'."
                        )
                        continue
                notes.append(f"Skipped background_construct_ids entry '{entry}' (refers to active template).")
                continue
            if target_norms and _normalize_ref_key(token) in target_norms:
                notes.append(f"Skipped background_construct_ids entry '{entry}' (matches target construct).")
                continue
            cid, matched = _match_in_mapping(token, open_records)
            if matched is None and ephemeral_records:
                cid, matched = _match_in_mapping(token, ephemeral_records)
            if matched is not None:
                matched_norms = {
                    k
                    for k in (
                        _normalize_ref_key(str(matched.get("id") or cid or "")),
                        _normalize_ref_key(str(matched.get("name") or "")),
                    )
                    if k
                }
                if target_norms and (matched_norms & target_norms):
                    notes.append(f"Skipped background_construct_ids entry '{entry}' (matches target construct '{cid}').")
                    continue
                seq_str = _extract_sequence_string(matched)
                if seq_str:
                    extra_bg_seqs.append(seq_str)
                    notes.append(f"Resolved background_construct_ids entry '{entry}' to open construct '{cid}'.")
                    continue
            kept_bg_ids.append(entry)
        raw["background_construct_ids"] = kept_bg_ids
        if extra_bg_seqs:
            raw["background_sequences"] = extra_bg_seqs

    return raw, notes


def merge_additive_record_edits(
    existing_raw: Mapping[str, Any],
    incoming_raw: Mapping[str, Any],
    *,
    tool_name: str,
    operation: str | None = None,
) -> dict[str, Any]:
    """Merge parallel `primer_design` or `seq_edit(annotate|add_primer)` edits on identical sequence."""
    existing = sanitize_sequence_record_dict(existing_raw)
    incoming = sanitize_sequence_record_dict(incoming_raw)
    is_additive_tool = tool_name == "primer_design" or (
        tool_name == "seq_edit" and operation in {"annotate", "add_primer"}
    )
    if not is_additive_tool:
        return incoming

    ex_cur = existing.get("current") or {}
    in_cur = incoming.get("current") or {}
    if (
        ex_cur.get("length") != in_cur.get("length")
        or ex_cur.get("sha256") != in_cur.get("sha256")
        or not ex_cur.get("sha256")
    ):
        return incoming

    merged_primers: list[dict[str, Any]] = []
    seen_p_ids: set[str] = set()
    seen_p_sigs: set[tuple[Any, ...]] = set()
    for p in [*(in_cur.get("primers") or []), *(ex_cur.get("primers") or [])]:
        if not isinstance(p, Mapping):
            continue
        pid = str(p.get("id") or "")
        sig = (str(p.get("sequence") or ""), p.get("start"), p.get("end"), p.get("strand"))
        if (pid and pid in seen_p_ids) or sig in seen_p_sigs:
            continue
        if pid:
            seen_p_ids.add(pid)
        seen_p_sigs.add(sig)
        merged_primers.append(dict(p))
    merged_primers.sort(key=lambda p: (int(p.get("start") or 0), int(p.get("end") or 0), str(p.get("name") or "")))

    merged_features: list[dict[str, Any]] = []
    seen_f_ids: set[str] = set()
    for f in [*(in_cur.get("features") or []), *(ex_cur.get("features") or [])]:
        if not isinstance(f, Mapping):
            continue
        fid = str(f.get("id") or "")
        if fid and fid in seen_f_ids:
            continue
        if fid:
            seen_f_ids.add(fid)
        merged_features.append(dict(f))
    merged_features.sort(key=lambda f: (int(f.get("start") or 0), int(f.get("end") or 0), str(f.get("id") or "")))

    incoming["current"] = {
        **dict(in_cur),
        "primers": merged_primers,
        "features": merged_features,
    }
    return sanitize_sequence_record_dict(incoming)


def extract_ephemeral_records_from_output(
    out_obj: Mapping[str, Any],
) -> list[dict[str, Any]]:
    """Extract construct/fragment `SequenceRecord` dicts produced by a tool output."""
    collected: list[dict[str, Any]] = []
    for key in ("record", "amplicon_record", "output_record"):
        val = out_obj.get(key)
        if isinstance(val, (Mapping, SequenceRecord)):
            collected.append(sanitize_sequence_record_dict(val))

    frags = out_obj.get("fragments")
    if isinstance(frags, list):
        for fr in frags:
            if isinstance(fr, Mapping) and isinstance(fr.get("record"), (Mapping, SequenceRecord)):
                collected.append(sanitize_sequence_record_dict(fr["record"]))
            elif isinstance(fr, (Mapping, SequenceRecord)) and "current" in fr:
                collected.append(sanitize_sequence_record_dict(fr))

    recs = out_obj.get("records")
    if isinstance(recs, list):
        for item in recs:
            if isinstance(item, (Mapping, SequenceRecord)):
                collected.append(sanitize_sequence_record_dict(item))

    wiz_res = out_obj.get("result")
    if isinstance(wiz_res, Mapping) and isinstance(wiz_res.get("constructs"), list):
        for item in wiz_res["constructs"]:
            if isinstance(item, (Mapping, SequenceRecord)):
                collected.append(sanitize_sequence_record_dict(item))
    return collected
