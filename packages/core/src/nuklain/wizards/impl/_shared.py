"""Shared helper functions and types for built-in NuklAIn wizard handlers.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import csv
import fnmatch
import io
import re
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel

from nuklain.io.dispatch import load_sequence, loads_sequence
from nuklain.model.intervals import Topology, reverse_complement
from nuklain.model.sequence import Feature, SequenceRecord
from nuklain.registry.loader import ToolRegistry
from nuklain.registry.recorder import BiologicalFailureError, run_tool
from nuklain.registry.spec import ActionContext, ActionResult
from nuklain.render.gel_renderer import STANDARD_LADDERS, agarose_relative_mobility
from nuklain.tools.cloning_strategy.schema import OligoOrderEntry, OligoVendor
from nuklain.tools.cloning_strategy.schema import SettingsModel as StrategySettings
from nuklain.tools.cloning_strategy.tool import classify_oligo_tier, format_oligo_order_tsv
from nuklain.tools.digest.enzymes import resolve_enzymes
from nuklain.tools.digest.schema import EnzymeDefinition, TerminalEnd
from nuklain.tools.primer_design.thermo import (
    PolymerasePreset,
    SaltCorrection,
    TmMethod,
    calc_gc_percent,
    calc_heterodimer,
    calc_tm,
    calc_tm_pure_nn,
    evaluate_primer_thermo,
)
from nuklain.tools.translate.codon_tables import get_genetic_code
from nuklain.wizards.schema import (
    WizardDefinition,
    WizardRunRequest,
    WizardRunResult,
    WizardValidationError,
)

_IUPAC_DNA_RE = re.compile(r"^[ACGTRYKMSWBDHVN]+$")
_STRICT_ACGT_RE = re.compile(r"^[ACGT]+$")

_PEPTIDE_TAG_DNA: dict[str, str] = {
    "his6": "CATCATCATCATCATCAT",
    "6xhis": "CATCATCATCATCATCAT",
    "flag": "GACTACAAAGACGATGACGACAAG",
    "myc": "GAACAAAAACTCATCTCAGAAGAGGATCTG",
    "ha": "TACCCATACGATGTTCCAGATTACGCT",
    "strep": "TGGAGCCACCCGCAGTTCGAAAAG",
    "v5": "GGTAAGCCTATCCCTAACCCTCTCCTCGGTCTCGATTCTACG",
}

WizardHandlerFn = Callable[
    [WizardDefinition, WizardRunRequest, dict[str, Any], dict[str, Any], ToolRegistry, Path, bool],
    WizardRunResult,
]


def _normalize_actor(actor: str) -> Literal["user", "agent", "pipeline"]:
    if actor == "agent":
        return "agent"
    if actor == "user":
        return "user"
    return "pipeline"


def _pick_float(
    request_inputs: Mapping[str, Any],
    inputs: Mapping[str, Any],
    settings: Mapping[str, Any],
    key: str,
    default: float,
) -> float:
    raw = inputs.get(key) if key in request_inputs else settings.get(key, default)
    return float(default if raw is None or raw == "" else raw)


def _pick_int(
    request_inputs: Mapping[str, Any],
    inputs: Mapping[str, Any],
    settings: Mapping[str, Any],
    key: str,
    default: int,
) -> int:
    raw = inputs.get(key) if key in request_inputs else settings.get(key, default)
    return int(default if raw is None or raw == "" else raw)


def _assert_safe_path(raw_path: Path) -> None:
    parts = [part.lower() for part in raw_path.parts]
    if "examples" in parts or raw_path.name.lower() == "llm_profiles.toml":
        raise WizardValidationError(f"Access to restricted path is forbidden: {raw_path}")


def _safe_existing_file(text: str, repo_root: Path | None = None) -> Path | None:
    if "\n" in text or len(text) > 240:
        return None
    root = repo_root or Path.cwd()
    candidate = Path(text)
    if not candidate.is_absolute():
        candidate = root / candidate
    try:
        _assert_safe_path(candidate)
        if candidate.is_file():
            return candidate
        for ext in (".nkl", ".dna", ".gb", ".gbk", ".fasta", ".fa"):
            with_ext = candidate.with_suffix(ext)
            if with_ext.is_file():
                return with_ext
        vec_path = root / "configs" / "vectors" / f"{Path(text).name}.nkl"
        if vec_path.is_file():
            return vec_path
        vec_path_raw = root / "configs" / "vectors" / Path(text).name
        if vec_path_raw.is_file():
            return vec_path_raw
    except OSError:
        return None
    return None


def _serialize_tool_payload(value: Any) -> Any:
    if isinstance(value, BaseModel):
        return value.model_dump(mode="python")
    if isinstance(value, dict):
        return {k: _serialize_tool_payload(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_serialize_tool_payload(item) for item in value]
    return value


def _clean_dna(seq: str, field_label: str) -> str:
    cleaned = re.sub(r"\s+", "", seq).upper()
    if not cleaned:
        raise WizardValidationError(f"'{field_label}' cannot be empty")
    if not _IUPAC_DNA_RE.match(cleaned):
        raise WizardValidationError(
            f"'{field_label}' contains non-IUPAC DNA characters: {cleaned[:40]}"
        )
    return cleaned


def _coerce_record_mapping(raw: Mapping[str, Any], fallback_id: str) -> SequenceRecord:
    if "current" in raw:
        return SequenceRecord.model_validate(dict(raw))
    seq_val = raw.get("sequence") or raw.get("seq")
    if not isinstance(seq_val, str) or not seq_val.strip():
        raise WizardValidationError(f"Construct dict '{fallback_id}' is missing DNA sequence")
    clean = _clean_dna(seq_val, fallback_id)
    topology = raw.get("topology", "circular")
    topo: Literal["linear", "circular"] = "linear" if topology == "linear" else "circular"
    return SequenceRecord.from_sequence(
        clean,
        id=str(raw.get("id") or fallback_id),
        name=str(raw.get("name") or raw.get("id") or fallback_id),
        topology=topo,
    )


def _resolve_construct(
    value: Any,
    *,
    open_records: Mapping[str, dict[str, Any]],
    active_construct_id: str | None,
    field_label: str,
    fallback_id: str = "construct",
) -> SequenceRecord:
    if value in (None, "", "active"):
        if active_construct_id and active_construct_id in open_records:
            return _coerce_record_mapping(open_records[active_construct_id], active_construct_id)
        raise WizardValidationError(f"Missing required construct for '{field_label}'")

    if isinstance(value, SequenceRecord):
        return value

    if isinstance(value, Mapping):
        return _coerce_record_mapping(value, str(value.get("id") or fallback_id))

    if isinstance(value, Path):
        _assert_safe_path(value)
        if not value.is_file():
            raise WizardValidationError(f"Construct file not found for '{field_label}': {value}")
        return load_sequence(value)

    if isinstance(value, str):
        stripped = value.strip()
        if not stripped:
            raise WizardValidationError(f"Missing required construct for '{field_label}'")
        if stripped in open_records:
            return _coerce_record_mapping(open_records[stripped], stripped)
        if stripped.startswith(">"):
            return loads_sequence(stripped, "fasta")
        if stripped.startswith("LOCUS "):
            return loads_sequence(stripped, "genbank")
        candidate_path = _safe_existing_file(stripped)
        if candidate_path is not None:
            return load_sequence(candidate_path)
        clean = _clean_dna(stripped, field_label)
        return SequenceRecord.from_sequence(clean, id=fallback_id, name=fallback_id, topology="linear")

    raise WizardValidationError(
        f"Unsupported construct input type for '{field_label}': {type(value).__name__}"
    )


def _split_multi_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    cur_id = ""
    buf: list[str] = []
    for line in text.splitlines():
        line_s = line.strip()
        if not line_s:
            continue
        if line_s.startswith(">"):
            if cur_id and buf:
                records.append((cur_id, "".join(buf)))
            cur_id = line_s[1:].split()[0] or f"seq_{len(records) + 1}"
            buf = []
        else:
            buf.append(line_s)
    if buf:
        records.append((cur_id or f"seq_{len(records) + 1}", "".join(buf)))
    return records


def _resolve_sequence_list(
    value: Any,
    *,
    open_records: Mapping[str, dict[str, Any]],
    active_construct_id: str | None,
    field_label: str,
) -> list[SequenceRecord]:
    if value is None or value == "":
        raise WizardValidationError(f"Missing required sequence list for '{field_label}'")

    if isinstance(value, str):
        stripped = value.strip()
        if stripped.startswith(">"):
            parsed = _split_multi_fasta(stripped)
            if not parsed:
                raise WizardValidationError(f"Empty FASTA input for '{field_label}'")
            return [
                SequenceRecord.from_sequence(
                    _clean_dna(seq, name), id=name, name=name, topology="linear"
                )
                for name, seq in parsed
            ]
        tokens = [tok.strip() for tok in re.split(r"[\n,;]+", stripped) if tok.strip()]
        return [
            _resolve_construct(
                tok,
                open_records=open_records,
                active_construct_id=active_construct_id,
                field_label=f"{field_label}[{idx}]",
                fallback_id=f"{field_label}_{idx + 1}",
            )
            for idx, tok in enumerate(tokens)
        ]

    if isinstance(value, (list, tuple)):
        items: list[SequenceRecord] = []
        for idx, item in enumerate(value):
            items.append(
                _resolve_construct(
                    item,
                    open_records=open_records,
                    active_construct_id=active_construct_id,
                    field_label=f"{field_label}[{idx}]",
                    fallback_id=f"{field_label}_{idx + 1}",
                )
            )
        if not items:
            raise WizardValidationError(f"'{field_label}' must contain at least one sequence")
        return items

    raise WizardValidationError(f"'{field_label}' must be a list or delimited sequence text")


def _resolve_enzyme_list(value: Any, field_label: str) -> list[str]:
    if isinstance(value, str):
        items = [tok.strip() for tok in re.split(r"[,;\s]+", value.strip()) if tok.strip()]
    elif isinstance(value, (list, tuple)):
        items = [str(tok).strip() for tok in value if str(tok).strip()]
    else:
        items = []
    if not items:
        raise WizardValidationError(f"'{field_label}' requires at least one restriction enzyme")
    return items


def _make_table(
    table_id: str,
    title: str,
    columns: list[str],
    rows: list[dict[str, Any]],
) -> dict[str, Any]:
    return {"id": table_id, "title": title, "columns": columns, "rows": rows}


def _build_gel_lanes(
    ladder_name: str,
    gel_percent: float,
    sample_lanes: list[tuple[str, list[tuple[int, str]]]],
) -> list[dict[str, Any]]:
    ladder_key = ladder_name if ladder_name in STANDARD_LADDERS else "1kb_plus"
    ladder_sizes = sorted(STANDARD_LADDERS[ladder_key], reverse=True)
    lanes: list[dict[str, Any]] = [
        {
            "name": f"Ladder ({ladder_key})",
            "is_ladder": True,
            "bands": [
                {
                    "size_bp": int(bp),
                    "relative_mobility": round(
                        agarose_relative_mobility(int(bp), gel_percent=gel_percent), 4
                    ),
                    "intensity": 0.9 if bp in (1000, 3000, 5000) else 0.7,
                    "label": f"{bp} bp",
                }
                for bp in ladder_sizes
            ],
        }
    ]
    for lane_name, bands in sample_lanes:
        sorted_bands = sorted(bands, key=lambda item: item[0], reverse=True)
        lanes.append(
            {
                "name": lane_name,
                "is_ladder": False,
                "bands": [
                    {
                        "size_bp": int(bp),
                        "relative_mobility": round(
                            agarose_relative_mobility(max(50, int(bp)), gel_percent=gel_percent), 4
                        ),
                        "intensity": 0.95,
                        "label": label,
                    }
                    for bp, label in sorted_bands
                ],
            }
        )
    return lanes


def _write_optional_artifact(
    artifact_id: str,
    title: str,
    kind: str,
    filename: str,
    content: str,
    *,
    out_dir: str | None,
    preview: bool,
) -> dict[str, Any]:
    """Build an artifact dict and persist to `out_dir/filename` when not in preview mode."""
    written_path: str | None = None
    if out_dir and not preview:
        target_dir = Path(out_dir)
        _assert_safe_path(target_dir)
        target_dir.mkdir(parents=True, exist_ok=True)
        target_file = target_dir / filename
        target_file.write_text(content, encoding="utf-8")
        written_path = str(target_file)

    return {
        "id": artifact_id,
        "title": title,
        "kind": kind,
        "filename": filename,
        "content": content,
        "path": written_path,
    }


def _make_csv_artifact(
    artifact_id: str,
    title: str,
    filename: str,
    columns: list[str],
    rows: list[dict[str, Any]],
    *,
    out_dir: str | None,
    preview: bool,
) -> dict[str, Any]:
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=columns, extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow(row)
    return _write_optional_artifact(
        artifact_id,
        title,
        "csv",
        filename,
        buf.getvalue(),
        out_dir=out_dir,
        preview=preview,
    )


def _call_tool(
    tool_id: str,
    inp: Mapping[str, Any],
    *,
    settings_overrides: Mapping[str, Any] | None,
    tool_registry: ToolRegistry,
    repo_root: Path,
    step_logs: list[dict[str, Any]],
    step_id: str,
) -> ActionResult[Any]:
    ctx = ActionContext(workspace_root=repo_root, surface="python")
    try:
        res = run_tool(
            tool_id,
            _serialize_tool_payload(dict(inp)),
            settings_overrides=settings_overrides,
            ctx=ctx,
            registry=tool_registry,
        )
    except BiologicalFailureError as exc:
        step_logs.append({"step_id": step_id, "tool": tool_id, "status": "error", "error": str(exc)})
        raise WizardValidationError(str(exc)) from exc
    except Exception as exc:
        step_logs.append({"step_id": step_id, "tool": tool_id, "status": "error", "error": str(exc)})
        raise WizardValidationError(f"Tool '{tool_id}' failed: {exc}") from exc

    step_logs.append(
        {
            "step_id": step_id,
            "tool": tool_id,
            "status": res.status,
            "warnings": list(res.warnings),
        }
    )
    return res


def _build_primer_oligo_tsv_artifact(
    primer_items: Sequence[tuple[str, str, str]],
    *,
    vendor: str,
    product_name: str,
    out_dir: str | None,
    preview: bool,
) -> dict[str, Any]:
    """Build a vendor-formatted oligo order `.tsv` artifact flagging >60 nt primers."""
    strat_settings = StrategySettings()
    vendor_typed: OligoVendor = vendor if vendor in {"IDT", "Eurofins", "Microsynth", "Twist"} else "IDT"  # type: ignore[assignment]
    entries: list[OligoOrderEntry] = []
    for name, seq, note in primer_items:
        clean = "".join(seq.split()).upper()
        tier, unit_cost, scale, purif, warn = classify_oligo_tier(
            len(clean), strat_settings, vendor=vendor_typed
        )
        entries.append(
            OligoOrderEntry(
                name=name,
                sequence_5_to_3=clean,
                length_nt=len(clean),
                scale_nmol=scale,
                purification=purif,
                five_prime_mod="None",
                synthesis_tier=tier,
                unit_cost_usd=unit_cost,
                estimated_cost_usd=round(len(clean) * unit_cost, 2),
                cost_tier_warning=warn,
                notes=note,
            )
        )
    safe_base = re.sub(r"[^A-Za-z0-9_.-]+", "_", product_name) or "oligos"
    return _write_optional_artifact(
        "oligos_tsv",
        f"Oligo Order Sheet ({vendor_typed})",
        "csv",
        f"{safe_base}_oligos.tsv",
        format_oligo_order_tsv(entries),
        out_dir=out_dir,
        preview=preview,
    )


def _find_cds_feature(rec: SequenceRecord, cds_id: str | None) -> Feature | None:
    if cds_id:
        for feat in rec.current.features:
            if feat.id == cds_id or feat.label == cds_id:
                return feat
        raise WizardValidationError(f"CDS feature '{cds_id}' not found on construct '{rec.id}'")
    for feat in rec.current.features:
        if feat.type.upper() == "CDS":
            return feat
    return None


def _plate_geometry(plate_format: int) -> tuple[list[str], list[int]]:
    if plate_format == 384:
        return list("ABCDEFGHIJKLMNOP"), list(range(1, 25))
    return list("ABCDEFGH"), list(range(1, 13))


def _make_tsv_artifact(
    artifact_id: str,
    title: str,
    filename: str,
    columns: list[str],
    rows: list[dict[str, Any]],
    *,
    out_dir: str | None,
    preview: bool,
) -> dict[str, Any]:
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=columns, delimiter="\t", extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow(row)
    return _write_optional_artifact(
        artifact_id,
        title,
        "csv",
        filename,
        buf.getvalue(),
        out_dir=out_dir,
        preview=preview,
    )


def _normalize_tm_settings(
    settings: Mapping[str, Any],
) -> tuple[str, TmMethod, SaltCorrection, float, int, int, float, float]:
    polymerase = str(settings.get("polymerase", "Q5"))
    tm_raw = str(settings.get("tm_method", "santalucia1998"))
    tm_method: TmMethod = "breslauer1986" if tm_raw == "breslauer1986" else "santalucia1998"
    salt_raw = str(settings.get("salt_correction", "owczarzy2008"))
    if salt_raw == "owczarzy2004":
        salt_corr: SaltCorrection = "owczarzy2004"
    elif salt_raw == "santalucia1998":
        salt_corr = "santalucia1998"
    else:
        salt_corr = "owczarzy2008"
    target_tm = float(settings.get("target_tm", 60.0))
    min_len = int(settings.get("min_primer_len", settings.get("min_len", 18)))
    max_len = int(settings.get("max_primer_len", settings.get("max_len", 30)))
    max_hairpin_tm = float(settings.get("max_hairpin_tm", 47.0))
    min_dimer_dg = float(settings.get("min_dimer_dg", -6.0))
    return polymerase, tm_method, salt_corr, target_tm, min_len, max_len, max_hairpin_tm, min_dimer_dg


def _design_anchored_primer(
    anchor_sense_seq: str,
    *,
    direction: Literal["forward", "reverse"],
    tail_seq: str,
    target_tm: float,
    preset: PolymerasePreset,
    tm_method: TmMethod,
    salt_correction: SaltCorrection,
    min_len: int,
    max_len: int,
    max_hairpin_tm: float,
    min_dimer_dg: float,
) -> dict[str, Any]:
    """Select an optimal-length terminal-anchored primer binding sequence and evaluate thermo QC."""
    clean = anchor_sense_seq.upper()
    n_avail = len(clean)
    lo = max(12, min(min_len, n_avail))
    hi = max(lo, min(max_len, n_avail))
    if n_avail < 12:
        raise WizardValidationError(
            f"Primer binding region ({n_avail} bp) is shorter than minimum 12 bp."
        )

    if lo == hi:
        best_bind = clean[:lo] if direction == "forward" else reverse_complement(clean[-lo:])
    else:
        best_bind = ""
        best_score = float("inf")
        for length in range(lo, hi + 1):
            cand = clean[:length] if direction == "forward" else reverse_complement(clean[-length:])
            if set(cand) <= {"A", "C", "G", "T"}:
                cand_tm = calc_tm_pure_nn(
                    cand,
                    na_mm=preset.na_mm,
                    mg_mm=preset.mg_mm,
                    dntp_mm=preset.dntp_mm,
                    primer_conc_nm=preset.primer_conc_nm,
                    salt_correction=salt_correction,
                )
            else:
                cand_tm = calc_tm(
                    cand,
                    na_mm=preset.na_mm,
                    mg_mm=preset.mg_mm,
                    dntp_mm=preset.dntp_mm,
                    primer_conc_nm=preset.primer_conc_nm,
                    tm_method=tm_method,
                    salt_correction=salt_correction,
                )
            gc_clamp = cand[-1] in {"G", "C"}
            score = abs(cand_tm - target_tm) + (0.0 if gc_clamp else 1.2)
            if score < best_score:
                best_score = score
                best_bind = cand

    full_seq = f"{tail_seq}{best_bind}".upper()
    if set(full_seq) <= {"A", "C", "G", "T"} and set(best_bind) <= {"A", "C", "G", "T"}:
        thermo = evaluate_primer_thermo(
            full_seq,
            best_bind,
            na_mm=preset.na_mm,
            mg_mm=preset.mg_mm,
            dntp_mm=preset.dntp_mm,
            primer_conc_nm=preset.primer_conc_nm,
            tm_method=tm_method,
            salt_correction=salt_correction,
        )
        b_tm = float(thermo.binding_tm)
        f_tm = float(thermo.full_tm)
        hp_tm = float(thermo.hairpin_tm)
        hd_dg = float(thermo.homodimer_dg)
        gc_pct = float(thermo.gc_percent)
        gc_clamp = bool(thermo.gc_clamp)
    else:
        b_tm = calc_tm(
            best_bind,
            na_mm=preset.na_mm,
            mg_mm=preset.mg_mm,
            dntp_mm=preset.dntp_mm,
            primer_conc_nm=preset.primer_conc_nm,
            tm_method=tm_method,
            salt_correction=salt_correction,
        )
        f_tm = b_tm
        hp_tm = 0.0
        hd_dg = 0.0
        gc_pct = calc_gc_percent(full_seq)
        gc_clamp = best_bind[-1] in {"G", "C"}

    tail_len = len(tail_seq)
    eff_max_hp = max_hairpin_tm + (max(15.0, 0.75 * tail_len) if tail_len else 0.0)
    eff_min_dimer = min_dimer_dg - (max(4.5, 0.38 * tail_len) if tail_len else 0.0)
    qc_ok = hp_tm <= eff_max_hp and hd_dg >= eff_min_dimer
    return {
        "sequence": full_seq,
        "binding_seq": best_bind,
        "tail_seq": tail_seq,
        "length_bp": len(full_seq),
        "binding_length_bp": len(best_bind),
        "gc_pct": round(gc_pct, 2),
        "gc_clamp": gc_clamp,
        "binding_tm_c": round(b_tm, 2),
        "full_tm_c": round(f_tm, 2),
        "hairpin_tm_c": round(hp_tm, 2),
        "homodimer_dg": round(hd_dg, 2),
        "qc_ok": qc_ok,
    }


def _design_anchored_pair(
    fwd_anchor_sense_seq: str,
    rev_anchor_sense_seq: str,
    *,
    fwd_tail: str,
    rev_tail: str,
    target_tm: float,
    preset: PolymerasePreset,
    tm_method: TmMethod,
    salt_correction: SaltCorrection,
    min_len: int,
    max_len: int,
    max_hairpin_tm: float,
    min_dimer_dg: float,
) -> tuple[dict[str, Any], dict[str, Any], float, float]:
    """Design a Tm-matched anchored primer pair jointly optimizing length and secondary structure."""

    def _candidates(clean_seq: str, direction: Literal["forward", "reverse"], tail: str) -> list[dict[str, Any]]:
        clean = clean_seq.upper()
        lo = max(12, min(max(14, min_len - 3), len(clean)))
        hi = max(lo, min(max_len + 4, len(clean)))
        tail_len = len(tail)
        eff_max_hp = max_hairpin_tm + (max(15.0, 0.75 * tail_len) if tail_len else 0.0)
        eff_min_dimer = min_dimer_dg - (max(4.5, 0.38 * tail_len) if tail_len else 0.0)
        raw_cands: list[dict[str, Any]] = []
        for length in range(lo, hi + 1):
            sense_slice = clean[:length] if direction == "forward" else clean[-length:]
            bind = sense_slice if direction == "forward" else reverse_complement(sense_slice)
            tm_val = (
                calc_tm_pure_nn(
                    bind,
                    na_mm=preset.na_mm,
                    mg_mm=preset.mg_mm,
                    dntp_mm=preset.dntp_mm,
                    primer_conc_nm=preset.primer_conc_nm,
                    salt_correction=salt_correction,
                )
                if set(bind) <= {"A", "C", "G", "T"}
                else calc_tm(
                    bind,
                    na_mm=preset.na_mm,
                    mg_mm=preset.mg_mm,
                    dntp_mm=preset.dntp_mm,
                    primer_conc_nm=preset.primer_conc_nm,
                    tm_method=tm_method,
                    salt_correction=salt_correction,
                )
            )
            len_pen = 1.5 if length < min_len or length > max_len else 0.0
            gc_pen = 0.0 if bind[-1] in {"G", "C"} else 0.6
            raw_cands.append(
                {
                    "length": length,
                    "sense_slice": sense_slice,
                    "bind": bind,
                    "tm": float(tm_val),
                    "base_pen": len_pen + gc_pen,
                    "thermo_pen": 0.0,
                    "full_seq": f"{tail}{bind}".upper(),
                }
            )
        raw_cands.sort(key=lambda item: abs(item["tm"] - target_tm) + item["base_pen"])
        top = raw_cands[:6]
        for item in top:
            full_s = item["full_seq"]
            bind_s = item["bind"]
            if set(full_s) <= {"A", "C", "G", "T"} and set(bind_s) <= {"A", "C", "G", "T"}:
                th = evaluate_primer_thermo(
                    full_s,
                    bind_s,
                    na_mm=preset.na_mm,
                    mg_mm=preset.mg_mm,
                    dntp_mm=preset.dntp_mm,
                    primer_conc_nm=preset.primer_conc_nm,
                    tm_method=tm_method,
                    salt_correction=salt_correction,
                )
                hp_pen = max(0.0, float(th.hairpin_tm) - eff_max_hp) * 2.5
                hd_pen = max(0.0, eff_min_dimer - float(th.homodimer_dg)) * 3.0
                item["thermo_pen"] = hp_pen + hd_pen
        return top

    fwd_cands = _candidates(fwd_anchor_sense_seq, "forward", fwd_tail)
    rev_cands = _candidates(rev_anchor_sense_seq, "reverse", rev_tail)
    scored_pairs: list[tuple[float, dict[str, Any], dict[str, Any]]] = []
    for fc in fwd_cands:
        for rc in rev_cands:
            delta = abs(fc["tm"] - rc["tm"])
            dev = abs(fc["tm"] - target_tm) + abs(rc["tm"] - target_tm)
            base_score = (delta * 2.0) + (0.35 * dev) + fc["base_pen"] + rc["base_pen"] + fc["thermo_pen"] + rc["thermo_pen"]
            scored_pairs.append((base_score, fc, rc))
    scored_pairs.sort(key=lambda item: item[0])

    max_tail = max(len(fwd_tail), len(rev_tail))
    eff_min_het = min_dimer_dg - (max(4.5, 0.38 * max_tail) if max_tail else 0.0)
    best_pair_tuple: tuple[float, str, str] = (
        float("inf"),
        scored_pairs[0][1]["sense_slice"],
        scored_pairs[0][2]["sense_slice"],
    )
    for base_score, fc, rc in scored_pairs[:3]:
        het = _safe_heterodimer_dg(fc["full_seq"], rc["full_seq"], preset)
        het_pen = max(0.0, eff_min_het - het) * 3.0
        total_score = base_score + het_pen
        if total_score < best_pair_tuple[0]:
            best_pair_tuple = (total_score, fc["sense_slice"], rc["sense_slice"])

    _, best_f_sense, best_r_sense = best_pair_tuple
    fwd_p = _design_anchored_primer(
        best_f_sense,
        direction="forward",
        tail_seq=fwd_tail,
        target_tm=target_tm,
        preset=preset,
        tm_method=tm_method,
        salt_correction=salt_correction,
        min_len=len(best_f_sense),
        max_len=len(best_f_sense),
        max_hairpin_tm=max_hairpin_tm,
        min_dimer_dg=min_dimer_dg,
    )
    rev_p = _design_anchored_primer(
        best_r_sense,
        direction="reverse",
        tail_seq=rev_tail,
        target_tm=target_tm,
        preset=preset,
        tm_method=tm_method,
        salt_correction=salt_correction,
        min_len=len(best_r_sense),
        max_len=len(best_r_sense),
        max_hairpin_tm=max_hairpin_tm,
        min_dimer_dg=min_dimer_dg,
    )
    tm_delta = round(abs(fwd_p["binding_tm_c"] - rev_p["binding_tm_c"]), 2)
    het_dg = _safe_heterodimer_dg(fwd_p["sequence"], rev_p["sequence"], preset)
    return fwd_p, rev_p, tm_delta, het_dg


def _safe_heterodimer_dg(fwd_seq: str, rev_seq: str, preset: PolymerasePreset) -> float:
    if set(fwd_seq) <= {"A", "C", "G", "T"} and set(rev_seq) <= {"A", "C", "G", "T"}:
        het = calc_heterodimer(
            fwd_seq,
            rev_seq,
            na_mm=preset.na_mm,
            mg_mm=preset.mg_mm,
            dntp_mm=preset.dntp_mm,
            primer_conc_nm=preset.primer_conc_nm,
        )
        return round(float(het.dg_kcal), 2)
    return 0.0


def _plate_well_coords(index0: int, plate_format: int) -> tuple[int, str, str, str, int]:
    """Return `(plate_num, plate_name, well_id, row_char, col_num)` for 0-based index."""
    rows_letters, cols_nums = _plate_geometry(plate_format)
    n_cols = len(cols_nums)
    per_plate = len(rows_letters) * n_cols
    plate_num = 1 + (index0 // per_plate)
    within = index0 % per_plate
    row_char = rows_letters[within // n_cols]
    col_num = cols_nums[within % n_cols]
    return plate_num, f"Plate_{plate_num:02d}", f"{row_char}{col_num:02d}", row_char, col_num


def _feature_names(feat: Feature) -> list[str]:
    names = [feat.id, feat.label]
    for key in ("gene", "locus_tag", "Name", "product"):
        val = feat.qualifiers.get(key)
        if isinstance(val, str) and val.strip():
            names.append(val.strip())
    return [n for n in dict.fromkeys(n.strip() for n in names if n and n.strip())]


def _match_target_filter(feat: Feature, filter_expr: str) -> bool:
    cleaned = filter_expr.strip()
    if not cleaned or cleaned.lower() in {"*", "all"}:
        return True
    tokens = [tok.strip() for tok in re.split(r"[,;\n\s]+", cleaned) if tok.strip()]
    if not tokens:
        return True
    names = _feature_names(feat)
    for tok in tokens:
        tok_low = tok.lower()
        for name in names:
            if fnmatch.fnmatchcase(name.lower(), tok_low):
                return True
    return False


def _translate_dna_codons(dna: str, genetic_code: int) -> tuple[str, int]:
    """Translate codon-aligned DNA returning `(aa_string, internal_stop_count)`."""
    table = get_genetic_code(genetic_code)
    n_codons = len(dna) // 3
    aas: list[str] = []
    internal_stops = 0
    for idx in range(n_codons):
        codon = dna[idx * 3 : idx * 3 + 3]
        if set(codon) <= {"A", "C", "G", "T"}:
            aa = table.translate_codon(codon)
        else:
            aa = "X"
        aas.append(aa)
        if aa == "*" and idx < n_codons - 1:
            internal_stops += 1
    return "".join(aas), internal_stops


def _unwrap_linear_slice(seq: str, topology: Topology, start: int, end: int) -> str:
    n = len(seq)
    if n == 0:
        return ""
    if topology == "circular":
        s = start % n
        e = end % n
        if s < e:
            return seq[s:e]
        if s == e:
            return seq[s:] + seq[:s]
        return seq[s:] + seq[:e]
    return seq[max(0, start) : min(n, end)]


def _linearize_destination_vector(
    dest_vec: SequenceRecord,
    *,
    cloning_method: str,
    vec_enzymes_raw: Any,
    gg_enzyme: str,
    tool_registry: ToolRegistry,
    repo_root: Path,
    step_logs: list[dict[str, Any]],
    actor: Literal["user", "agent", "pipeline"],
) -> tuple[SequenceRecord, TerminalEnd | None, TerminalEnd | None, list[EnzymeDefinition], list[str]]:
    """Prepare linearized destination vector once for pilot or batch ORF cloning."""
    warnings: list[str] = []
    vec_enzymes: list[str] = []
    if vec_enzymes_raw not in (None, "", []):
        vec_enzymes = _resolve_enzyme_list(vec_enzymes_raw, "vector_enzymes")

    if cloning_method == "restriction_ligation":
        if not vec_enzymes:
            raise WizardValidationError(
                "restriction_ligation requires 'vector_enzymes' (e.g., 'EcoRI, BamHI' or 'NcoI, XhoI')."
            )
        dig = _call_tool(
            "digest",
            {"record": dest_vec, "enzymes": vec_enzymes, "actor": actor},
            settings_overrides={"sort_by": "size", "dephosphorylate": False, "inherit_features": True},
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id="digest_destination_vector",
        ).output
        if dig.cut_count < 1 or not dig.fragments:
            raise WizardValidationError(
                f"Destination vector '{dest_vec.id}' has no cut sites for {vec_enzymes}."
            )
        vfrag = dig.fragments[0]
        enz_defs = resolve_enzymes(vec_enzymes, workspace_root=repo_root)
        return vfrag.record, vfrag.left_end, vfrag.right_end, enz_defs, [*dig.warnings, *warnings]

    if cloning_method == "golden_gate":
        active_gg = vec_enzymes[0] if vec_enzymes else gg_enzyme
        enz_def = resolve_enzymes([active_gg], workspace_root=repo_root)[0]
        dig = _call_tool(
            "digest",
            {"record": dest_vec, "enzymes": [enz_def.name], "actor": actor},
            settings_overrides={"sort_by": "size", "dephosphorylate": False, "inherit_features": True},
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id="digest_gg_vector",
        ).output
        if dig.cut_count < 1 or not dig.fragments:
            raise WizardValidationError(
                f"Destination vector '{dest_vec.id}' has no {enz_def.name} cut sites for Golden Gate cloning."
            )
        vfrag = dig.fragments[0]
        return vfrag.record, vfrag.left_end, vfrag.right_end, [enz_def], [*dig.warnings, *warnings]

    # Gibson cloning
    if vec_enzymes:
        dig = _call_tool(
            "digest",
            {"record": dest_vec, "enzymes": vec_enzymes, "actor": actor},
            settings_overrides={"sort_by": "size", "dephosphorylate": False, "inherit_features": True},
            tool_registry=tool_registry,
            repo_root=repo_root,
            step_logs=step_logs,
            step_id="linearize_gibson_vector",
        ).output
        if dig.cut_count < 1 or not dig.fragments:
            raise WizardValidationError(
                f"Destination vector '{dest_vec.id}' has no cut sites for {vec_enzymes}."
            )
        vfrag = dig.fragments[0]
        enz_defs = resolve_enzymes(vec_enzymes, workspace_root=repo_root)
        return vfrag.record, vfrag.left_end, vfrag.right_end, enz_defs, [*dig.warnings, *warnings]

    if dest_vec.topology == "circular":
        lin_rec = SequenceRecord.from_sequence(
            dest_vec.sequence_str(),
            id=f"{dest_vec.id}_linear",
            name=f"{dest_vec.name or dest_vec.id} linearized",
            topology="linear",
            features=[f.model_copy(deep=True) for f in dest_vec.current.features if f.start <= f.end],
        )
        return lin_rec, None, None, [], warnings
    return dest_vec, None, None, [], warnings
