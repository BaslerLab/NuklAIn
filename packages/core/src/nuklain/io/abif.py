"""Classic Sanger ABIF (`.ab1`/`.abi`), Staden `.scf`, and `.fastq` I/O with FWO_1 trace mapping,
Mott quality trimming, and heterozygous/mixed-colony double-peak detection.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import io
import math
import struct
import warnings
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any, Literal

from Bio import BiopythonWarning, SeqIO
from pydantic import BaseModel, ConfigDict, Field

from nuklain.model import Feature, SequenceRecord

ABIF_TRACE_FEATURE_ID = "__nkl_abif_trace"

_ABIF_HEADER_FMT = ">H4sI2H3I"
_ABIF_DIR_FMT = ">4sI2H4I"
_ABIF_DIR_SIZE = struct.calcsize(_ABIF_DIR_FMT)

_SCF_HEADER_FMT = ">4sIIIIIIII4sIIII"
_SCF_HEADER_SIZE = struct.calcsize(_SCF_HEADER_FMT)

_BASE_ORDER = ("A", "C", "G", "T")
_IUPAC_PAIR_MAP: dict[frozenset[str], str] = {
    frozenset({"A", "G"}): "R",
    frozenset({"C", "T"}): "Y",
    frozenset({"G", "C"}): "S",
    frozenset({"A", "T"}): "W",
    frozenset({"G", "T"}): "K",
    frozenset({"A", "C"}): "M",
}


class DoublePeakCall(BaseModel):
    """Detected heterozygous or mixed-colony secondary chromatogram peak."""

    pos: int = Field(description="0-based basecall coordinate along the trace sequence.")
    primary_base: str = Field(description="Dominant base channel at this peak.")
    secondary_base: str = Field(description="Secondary base channel exceeding ratio threshold.")
    called_base: str = Field(description="Original basecaller character at `pos`.")
    iupac_call: str = Field(description="2-base IUPAC ambiguity symbol combining primary and secondary bases.")
    primary_signal: int = Field(description="Normalized (0..1000) primary channel peak signal.")
    secondary_signal: int = Field(description="Normalized (0..1000) secondary channel peak signal.")
    ratio: float = Field(description="Secondary-to-primary signal amplitude ratio.")
    phred: int = Field(description="Phred basecall quality score at `pos`.")
    in_trimmed: bool = Field(description="True when `pos` lies inside the quality-trimmed `[trim_start, trim_end)` region.")


class AbifTraceMetadata(BaseModel):
    """Compact normalized Sanger chromatogram / Phred QC metadata stored in feature qualifiers."""

    model_config = ConfigDict(populate_by_name=True)

    schema_version: str = Field(default="nklabif/1.0", alias="schema")
    format: Literal["ab1", "abi", "scf", "fastq"]
    sample_id: str
    dye_order: str = "GATC"
    basecalls: str
    phred: list[int]
    peak_locations: list[int]
    trace_len: int
    trim_start: int
    trim_end: int
    trace_a: list[int] = Field(default_factory=list)
    trace_c: list[int] = Field(default_factory=list)
    trace_g: list[int] = Field(default_factory=list)
    trace_t: list[int] = Field(default_factory=list)
    double_peaks: list[DoublePeakCall] = Field(default_factory=list)
    iupac_sequence: str = ""
    trimmed_sequence: str = ""
    trimmed_iupac_sequence: str = ""


def mott_quality_trim(
    phred: Sequence[int],
    *,
    cutoff: float = 0.05,
) -> tuple[int, int]:
    """Compute Richard Mott / Phred quality-trim `[trim_start, trim_end)` 0-based half-open bounds."""
    n = len(phred)
    if n == 0:
        return 0, 0
    best_sum = 0.0
    best_start = 0
    best_end = 0
    cur_sum = 0.0
    cur_start = 0

    for idx, q_raw in enumerate(phred):
        q = max(0, min(99, int(q_raw)))
        score = cutoff - (10.0 ** (-q / 10.0))
        if cur_sum <= 0.0 and score > 0.0:
            cur_start = idx
            cur_sum = score
        else:
            cur_sum += score
            if cur_sum < 0.0:
                cur_sum = 0.0
        if cur_sum > best_sum:
            best_sum = cur_sum
            best_start = cur_start
            best_end = idx + 1

    if best_sum <= 0.0 or best_end <= best_start:
        return 0, 0
    return best_start, best_end


def _decode_abif_tag_data(elem_code: int, elem_num: int, raw_data: bytes) -> Any:
    """Decode a single ABIF directory entry payload safely."""
    if elem_num <= 0 or not raw_data:
        return b"" if elem_code in {2, 18, 19} else ()
    if elem_code == 1:  # byte / uint8 (Phred PCON)
        return tuple(raw_data[:elem_num])
    if elem_code == 2:  # char array
        return raw_data[:elem_num]
    if elem_code == 3:  # unsigned 16-bit word
        count = min(elem_num, len(raw_data) // 2)
        return struct.unpack(f">{count}H", raw_data[: count * 2])
    if elem_code == 4:  # signed 16-bit short (DATA9-12, PLOC)
        count = min(elem_num, len(raw_data) // 2)
        return struct.unpack(f">{count}h", raw_data[: count * 2])
    if elem_code == 5:  # signed 32-bit long
        count = min(elem_num, len(raw_data) // 4)
        return struct.unpack(f">{count}i", raw_data[: count * 4])
    if elem_code == 7:  # 32-bit float
        count = min(elem_num, len(raw_data) // 4)
        return struct.unpack(f">{count}f", raw_data[: count * 4])
    if elem_code == 18:  # Pascal string (length byte + text)
        plen = raw_data[0] if raw_data else 0
        return raw_data[1 : 1 + plen]
    if elem_code == 19:  # C null-terminated string
        return raw_data.split(b"\x00", 1)[0]
    return raw_data


def _read_abif_tags(raw_bytes: bytes) -> dict[str, Any]:
    """Parse ABIF header and directory tags directly from raw binary bytes."""
    if len(raw_bytes) < 4 + struct.calcsize(_ABIF_HEADER_FMT) or raw_bytes[:4] != b"ABIF":
        raise ValueError("Invalid ABIF payload: missing 'ABIF' magic header.")

    hdr_size = struct.calcsize(_ABIF_HEADER_FMT)
    header = struct.unpack(_ABIF_HEADER_FMT, raw_bytes[4 : 4 + hdr_size])
    elem_size = int(header[4]) or _ABIF_DIR_SIZE
    elem_num = int(header[5])
    dir_offset = int(header[7])

    tags: dict[str, Any] = {}
    for idx in range(elem_num):
        entry_off = dir_offset + idx * elem_size
        if entry_off + _ABIF_DIR_SIZE > len(raw_bytes):
            break
        tag_name_b, tag_num, elem_code, _esize, count, data_size, data_offset, _handle = struct.unpack(
            _ABIF_DIR_FMT,
            raw_bytes[entry_off : entry_off + _ABIF_DIR_SIZE],
        )
        try:
            tag_name = tag_name_b.decode("ascii", errors="replace")
        except Exception:
            continue
        key = f"{tag_name}{tag_num}"
        if data_size <= 4:
            payload_off = entry_off + 20
        else:
            payload_off = data_offset
        if payload_off < 0 or payload_off + data_size > len(raw_bytes):
            continue
        raw_chunk = raw_bytes[payload_off : payload_off + data_size]
        tags[key] = _decode_abif_tag_data(elem_code, count, raw_chunk)
    return tags


def _as_text(val: Any) -> str:
    if isinstance(val, bytes):
        return val.decode("ascii", errors="replace").strip("\x00 \t\r\n")
    if isinstance(val, str):
        return val.strip("\x00 \t\r\n")
    if isinstance(val, (tuple, list)):
        return "".join(chr(int(x)) for x in val).strip("\x00 \t\r\n")
    return ""


def _as_phred_list(val: Any) -> list[int]:
    if isinstance(val, bytes):
        return [max(0, min(99, int(b))) for b in val]
    if isinstance(val, str):
        return [max(0, min(99, ord(c))) for c in val]
    if isinstance(val, (tuple, list)):
        return [max(0, min(99, int(x))) for x in val]
    return []


def _as_int_list(val: Any) -> list[int]:
    if isinstance(val, (tuple, list)):
        return [int(x) for x in val]
    return []


def _normalize_and_downsample_traces(
    channels_raw: dict[str, list[int]],
    peak_locs_raw: list[int],
    *,
    max_trace_points: int = 4096,
) -> tuple[dict[str, list[int]], list[int], int]:
    """Normalize 4-channel traces to `0..1000` and downsample cleanly when `> max_trace_points`."""
    raw_len = max((len(v) for v in channels_raw.values()), default=0)
    if raw_len == 0:
        return {b: [] for b in _BASE_ORDER}, list(peak_locs_raw), 0

    clamped: dict[str, list[int]] = {}
    global_max = 1
    for base in _BASE_ORDER:
        arr = [max(0, int(x)) for x in channels_raw.get(base, [])]
        if len(arr) < raw_len:
            arr.extend([0] * (raw_len - len(arr)))
        if arr:
            local_max = max(arr)
            if local_max > global_max:
                global_max = local_max
        clamped[base] = arr

    norm: dict[str, list[int]] = {
        base: [min(1000, round(val * 1000.0 / global_max)) for val in clamped[base]]
        for base in _BASE_ORDER
    }

    if raw_len <= max_trace_points:
        scaled_peaks = [max(0, min(raw_len - 1, int(p))) for p in peak_locs_raw]
        return norm, scaled_peaks, raw_len

    step = math.ceil(raw_len / max_trace_points)
    ds_len = (raw_len + step - 1) // step
    ds_traces: dict[str, list[int]] = {
        base: [
            max(norm[base][i * step : min(raw_len, (i + 1) * step)])
            for i in range(ds_len)
        ]
        for base in _BASE_ORDER
    }
    scaled_peaks = [max(0, min(ds_len - 1, int(p) // step)) for p in peak_locs_raw]
    # Preserve exact normalized channel amplitudes at called peak coordinates after bin reduction.
    for raw_p, ds_p in zip(peak_locs_raw, scaled_peaks, strict=False):
        rp = max(0, min(raw_len - 1, int(raw_p)))
        for base in _BASE_ORDER:
            ds_traces[base][ds_p] = norm[base][rp]

    return ds_traces, scaled_peaks, ds_len


def _detect_double_peaks(
    basecalls: str,
    phred: Sequence[int],
    channels_norm: Mapping[str, Sequence[int]],
    peak_locs: Sequence[int],
    *,
    trim_start: int,
    trim_end: int,
    secondary_peak_ratio: float = 0.25,
) -> list[DoublePeakCall]:
    """Flag mixed/heterozygous double peaks (`secondary / primary >= threshold`) inside trimmed bounds."""
    trace_len = min((len(channels_norm[b]) for b in _BASE_ORDER), default=0)
    if trace_len == 0 or not basecalls or len(peak_locs) != len(basecalls):
        return []

    global_peak_max = max(
        (max(channels_norm[b]) if channels_norm[b] else 0 for b in _BASE_ORDER),
        default=0,
    )
    min_primary = max(25, int(0.04 * global_peak_max))
    avg_spacing = trace_len / max(1, len(basecalls))
    win = 1 if avg_spacing >= 6.0 else 0

    calls: list[DoublePeakCall] = []
    for idx, called in enumerate(basecalls):
        in_trimmed = trim_start <= idx < trim_end
        if not in_trimmed:
            continue
        p = max(0, min(trace_len - 1, int(peak_locs[idx])))
        lo = max(0, p - win)
        hi = min(trace_len, p + win + 1)
        amps = sorted(
            ((max(channels_norm[b][lo:hi]), b) for b in _BASE_ORDER),
            key=lambda item: (-item[0], item[1]),
        )
        v1, b1 = amps[0]
        v2, b2 = amps[1]
        if v1 < min_primary or v2 <= 0:
            continue
        ratio = v2 / float(v1)
        if ratio + 1e-9 >= secondary_peak_ratio:
            iupac = _IUPAC_PAIR_MAP.get(frozenset({b1, b2}), "N")
            calls.append(
                DoublePeakCall(
                    pos=idx,
                    primary_base=b1,
                    secondary_base=b2,
                    called_base=called,
                    iupac_call=iupac,
                    primary_signal=int(v1),
                    secondary_signal=int(v2),
                    ratio=round(ratio, 4),
                    phred=int(phred[idx]) if idx < len(phred) else 0,
                    in_trimmed=True,
                )
            )
    return calls


def _build_abif_record(
    *,
    fmt: Literal["ab1", "abi", "scf", "fastq"],
    sample_id: str,
    dye_order: str,
    basecalls: str,
    phred: list[int],
    channels_raw: dict[str, list[int]],
    peak_locs_raw: list[int],
    secondary_peak_ratio: float = 0.25,
    trim_cutoff: float = 0.05,
    max_trace_points: int = 4096,
    notes: str | None = None,
) -> SequenceRecord:
    clean_seq = "".join(basecalls.split()).upper().replace("U", "T")
    n = len(clean_seq)
    if len(phred) < n:
        phred = [*phred, *([30] * (n - len(phred)))]
    elif len(phred) > n:
        phred = phred[:n]

    if channels_raw and any(channels_raw.values()):
        raw_len = max(len(v) for v in channels_raw.values())
        if not peak_locs_raw and n > 0 and raw_len > 0:
            step = max(1, raw_len // n)
            peak_locs_raw = [min(raw_len - 1, idx * step + step // 2) for idx in range(n)]
        elif len(peak_locs_raw) < n and raw_len > 0:
            last = peak_locs_raw[-1] if peak_locs_raw else 0
            peak_locs_raw = [*peak_locs_raw, *([last] * (n - len(peak_locs_raw)))]
        elif len(peak_locs_raw) > n:
            peak_locs_raw = peak_locs_raw[:n]
        norm_traces, scaled_peaks, trace_len = _normalize_and_downsample_traces(
            channels_raw,
            peak_locs_raw,
            max_trace_points=max_trace_points,
        )
    else:
        norm_traces = {b: [] for b in _BASE_ORDER}
        scaled_peaks = []
        trace_len = 0

    trim_start, trim_end = mott_quality_trim(phred, cutoff=trim_cutoff)
    double_peaks = _detect_double_peaks(
        clean_seq,
        phred,
        norm_traces,
        scaled_peaks,
        trim_start=trim_start,
        trim_end=trim_end,
        secondary_peak_ratio=secondary_peak_ratio,
    )

    iupac_chars = list(clean_seq)
    for dp in double_peaks:
        if 0 <= dp.pos < len(iupac_chars):
            iupac_chars[dp.pos] = dp.iupac_call
    iupac_seq = "".join(iupac_chars)
    trimmed_seq = clean_seq[trim_start:trim_end] if trim_end > trim_start else ""
    trimmed_iupac = iupac_seq[trim_start:trim_end] if trim_end > trim_start else ""

    trace_meta = AbifTraceMetadata(
        format=fmt,
        sample_id=sample_id,
        dye_order=dye_order,
        basecalls=clean_seq,
        phred=phred,
        peak_locations=scaled_peaks,
        trace_len=trace_len,
        trim_start=trim_start,
        trim_end=trim_end,
        trace_a=norm_traces["A"],
        trace_c=norm_traces["C"],
        trace_g=norm_traces["G"],
        trace_t=norm_traces["T"],
        double_peaks=double_peaks,
        iupac_sequence=iupac_seq,
        trimmed_sequence=trimmed_seq,
        trimmed_iupac_sequence=trimmed_iupac,
    )
    trace_payload = trace_meta.model_dump(mode="json", by_alias=True)

    features: list[Feature] = [
        Feature(
            id=ABIF_TRACE_FEATURE_ID,
            start=0,
            end=n,
            strand=1,
            type="abif_trace",
            label=f"Trace QC ({fmt.upper()}, trim {trim_start}..{trim_end})",
            color="#0EA5E9",
            qualifiers={"abif_trace": trace_payload},
        )
    ]

    note_parts = [notes] if notes else []
    note_parts.append(
        f"{fmt.upper()} read: {n} bp, trimmed=[{trim_start}, {trim_end}) ({len(trimmed_seq)} bp), "
        f"double_peaks={len(double_peaks)}"
    )
    return SequenceRecord.from_sequence(
        clean_seq,
        id=sample_id,
        name=sample_id,
        molecule="DNA",
        topology="linear",
        features=features,
        notes="; ".join(note_parts),
    )


def extract_abif_trace(record: SequenceRecord) -> dict[str, Any] | None:
    """Return normalized chromatogram/quality metadata attached to `record`, if present."""
    for feat in record.current.features:
        if feat.id == ABIF_TRACE_FEATURE_ID or feat.type == "abif_trace":
            payload = feat.qualifiers.get("abif_trace")
            if isinstance(payload, dict):
                return dict(payload)
    return None


def loads_abif(
    raw_bytes: bytes,
    *,
    record_id: str | None = None,
    fmt: Literal["ab1", "abi"] = "ab1",
    secondary_peak_ratio: float = 0.25,
    trim_cutoff: float = 0.05,
    max_trace_points: int = 4096,
) -> SequenceRecord:
    """Parse binary ABIF (`.ab1` / `.abi`) bytes into a validated `SequenceRecord` with trace QC."""
    bio_raw: dict[str, Any] = {}
    bio_seq = ""
    bio_phred: list[int] = []
    bio_id: str | None = None

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", BiopythonWarning)
        try:
            bio_rec = SeqIO.read(io.BytesIO(raw_bytes), "abi")  # type: ignore[no-untyped-call]
            bio_seq = str(getattr(bio_rec, "seq", "") or "").upper()
            bio_phred = [
                max(0, min(99, int(q)))
                for q in getattr(bio_rec, "letter_annotations", {}).get("phred_quality", [])
            ]
            annot = getattr(bio_rec, "annotations", {}) or {}
            if isinstance(annot.get("abif_raw"), dict):
                bio_raw = dict(annot["abif_raw"])
            raw_bio_id = str(getattr(bio_rec, "id", "") or "").strip()
            if raw_bio_id and raw_bio_id != "<unknown id>":
                bio_id = raw_bio_id
        except Exception:
            if not raw_bytes.startswith(b"ABIF"):
                raise

    direct_tags = _read_abif_tags(raw_bytes) if raw_bytes.startswith(b"ABIF") else {}
    merged = {**bio_raw, **direct_tags}

    basecalls = (
        _as_text(merged.get("PBAS2"))
        or _as_text(merged.get("PBAS1"))
        or bio_seq
    )
    if not basecalls:
        raise ValueError("ABIF file contains no basecalled sequence (PBAS2/PBAS1).")

    phred = (
        _as_phred_list(merged.get("PCON2"))
        or _as_phred_list(merged.get("PCON1"))
        or bio_phred
        or [30] * len(basecalls)
    )

    raw_fwo = _as_text(merged.get("FWO_1")).upper()
    if len(raw_fwo) == 4 and set(raw_fwo) <= set(_BASE_ORDER):
        dye_order = raw_fwo
    else:
        dye_order = "GATC"

    channels_raw: dict[str, list[int]] = {b: [] for b in _BASE_ORDER}
    for ch_idx, base_char in enumerate(dye_order):
        tag_key = f"DATA{9 + ch_idx}"
        if tag_key in merged:
            channels_raw[base_char] = _as_int_list(merged[tag_key])

    peak_locs = _as_int_list(merged.get("PLOC2")) or _as_int_list(merged.get("PLOC1"))
    smpl = _as_text(merged.get("SMPL1"))
    sample_id = (record_id or smpl or bio_id or "abif_read").strip() or "abif_read"

    return _build_abif_record(
        fmt=fmt,
        sample_id=sample_id,
        dye_order=dye_order,
        basecalls=basecalls,
        phred=phred,
        channels_raw=channels_raw,
        peak_locs_raw=peak_locs,
        secondary_peak_ratio=secondary_peak_ratio,
        trim_cutoff=trim_cutoff,
        max_trace_points=max_trace_points,
    )


def load_abif(
    path: Path | str,
    *,
    record_id: str | None = None,
    secondary_peak_ratio: float = 0.25,
    trim_cutoff: float = 0.05,
    max_trace_points: int = 4096,
) -> SequenceRecord:
    """Load an ABIF `.ab1`/`.abi` file from disk into a `SequenceRecord` with trace QC."""
    src = Path(path)
    raw = src.read_bytes()
    fmt: Literal["ab1", "abi"] = "abi" if src.suffix.lower() == ".abi" else "ab1"
    if not raw.startswith(b"ABIF"):
        # Allow test fixtures that monkeypatch `Bio.SeqIO.read(str(path), "abi")`.
        try:
            bio_rec = SeqIO.read(str(src), "abi")  # type: ignore[no-untyped-call]
            seq_str = str(getattr(bio_rec, "seq", "") or "").upper()
            phred = [
                max(0, min(99, int(q)))
                for q in getattr(bio_rec, "letter_annotations", {}).get("phred_quality", [])
            ]
            if seq_str:
                return _build_abif_record(
                    fmt=fmt,
                    sample_id=record_id or src.stem,
                    dye_order="GATC",
                    basecalls=seq_str,
                    phred=phred or [30] * len(seq_str),
                    channels_raw={},
                    peak_locs_raw=[],
                    secondary_peak_ratio=secondary_peak_ratio,
                    trim_cutoff=trim_cutoff,
                    max_trace_points=max_trace_points,
                )
        except Exception:
            pass
    return loads_abif(
        raw,
        record_id=record_id or src.stem,
        fmt=fmt,
        secondary_peak_ratio=secondary_peak_ratio,
        trim_cutoff=trim_cutoff,
        max_trace_points=max_trace_points,
    )


def _scf_v3_undelta(values: Sequence[int], mod_mask: int) -> list[int]:
    """Decode Staden SCF v3 double-delta encoded trace samples."""
    out = [int(v) for v in values]
    prev = 0
    for i in range(len(out)):
        prev = (prev + out[i]) & mod_mask
        out[i] = prev
    prev = 0
    for i in range(len(out)):
        prev = (prev + out[i]) & mod_mask
        out[i] = prev
    return out


def loads_scf(
    raw_bytes: bytes,
    *,
    record_id: str | None = None,
    secondary_peak_ratio: float = 0.25,
    trim_cutoff: float = 0.05,
    max_trace_points: int = 4096,
) -> SequenceRecord:
    """Parse Staden Standard Chromatogram Format (`.scf` v2/v3) bytes into a `SequenceRecord`."""
    if len(raw_bytes) < _SCF_HEADER_SIZE or raw_bytes[:4] != b".scf":
        raise ValueError("Invalid SCF payload: missing '.scf' magic header.")

    (
        _magic,
        samples_n,
        samples_off,
        bases_n,
        _left_clip,
        _right_clip,
        bases_off,
        _comments_size,
        _comments_off,
        version_b,
        sample_size,
        _code_set,
        _priv_size,
        _priv_off,
    ) = struct.unpack(_SCF_HEADER_FMT, raw_bytes[:_SCF_HEADER_SIZE])

    if sample_size not in (1, 2):
        sample_size = 1
    version_str = version_b.decode("ascii", errors="replace").strip("\x00 ")
    is_v3 = version_str >= "3.00"
    fmt_char = "B" if sample_size == 1 else "H"
    mod_mask = 0xFF if sample_size == 1 else 0xFFFF

    channels_raw: dict[str, list[int]] = {b: [] for b in _BASE_ORDER}
    if samples_n > 0:
        if is_v3:
            chan_bytes = samples_n * sample_size
            for idx, base in enumerate(_BASE_ORDER):
                start = samples_off + idx * chan_bytes
                end = start + chan_bytes
                if end <= len(raw_bytes):
                    vals = struct.unpack(f">{samples_n}{fmt_char}", raw_bytes[start:end])
                    channels_raw[base] = _scf_v3_undelta(vals, mod_mask)
        else:
            total = samples_n * 4
            end = samples_off + total * sample_size
            if end <= len(raw_bytes):
                vals = struct.unpack(f">{total}{fmt_char}", raw_bytes[samples_off:end])
                for idx, base in enumerate(_BASE_ORDER):
                    channels_raw[base] = [int(vals[j * 4 + idx]) for j in range(samples_n)]

    peak_locs: list[int] = []
    phred: list[int] = []
    called_chars: list[str] = []

    if bases_n > 0:
        if is_v3:
            p_off = bases_off
            probs_off = p_off + bases_n * 4
            bases_str_off = probs_off + bases_n * 4
            if bases_str_off + bases_n <= len(raw_bytes):
                peak_locs = list(struct.unpack(f">{bases_n}I", raw_bytes[p_off:probs_off]))
                prob_a = raw_bytes[probs_off : probs_off + bases_n]
                prob_c = raw_bytes[probs_off + bases_n : probs_off + 2 * bases_n]
                prob_g = raw_bytes[probs_off + 2 * bases_n : probs_off + 3 * bases_n]
                prob_t = raw_bytes[probs_off + 3 * bases_n : probs_off + 4 * bases_n]
                seq_bytes = raw_bytes[bases_str_off : bases_str_off + bases_n]
                for i in range(bases_n):
                    ch = chr(seq_bytes[i]).upper()
                    called_chars.append(ch)
                    if ch == "A":
                        phred.append(int(prob_a[i]))
                    elif ch == "C":
                        phred.append(int(prob_c[i]))
                    elif ch == "G":
                        phred.append(int(prob_g[i]))
                    elif ch == "T":
                        phred.append(int(prob_t[i]))
                    else:
                        phred.append(max(prob_a[i], prob_c[i], prob_g[i], prob_t[i]))
        else:
            rec_fmt = ">I4Bc3B"
            rec_sz = struct.calcsize(rec_fmt)
            for i in range(bases_n):
                off = bases_off + i * rec_sz
                if off + rec_sz > len(raw_bytes):
                    break
                p_idx, pa, pc, pg, pt, base_b, _s1, _s2, _s3 = struct.unpack(
                    rec_fmt, raw_bytes[off : off + rec_sz]
                )
                ch = base_b.decode("ascii", errors="replace").upper()
                peak_locs.append(int(p_idx))
                called_chars.append(ch)
                prob_map = {"A": pa, "C": pc, "G": pg, "T": pt}
                phred.append(int(prob_map.get(ch, max(pa, pc, pg, pt))))

    basecalls = "".join(called_chars)
    if not basecalls:
        raise ValueError("SCF file contains no called bases.")

    return _build_abif_record(
        fmt="scf",
        sample_id=(record_id or "scf_read").strip() or "scf_read",
        dye_order="ACGT",
        basecalls=basecalls,
        phred=phred,
        channels_raw=channels_raw,
        peak_locs_raw=peak_locs,
        secondary_peak_ratio=secondary_peak_ratio,
        trim_cutoff=trim_cutoff,
        max_trace_points=max_trace_points,
    )


def load_scf(
    path: Path | str,
    *,
    record_id: str | None = None,
    secondary_peak_ratio: float = 0.25,
    trim_cutoff: float = 0.05,
    max_trace_points: int = 4096,
) -> SequenceRecord:
    """Load an `.scf` chromatogram file from disk into a `SequenceRecord`."""
    src = Path(path)
    return loads_scf(
        src.read_bytes(),
        record_id=record_id or src.stem,
        secondary_peak_ratio=secondary_peak_ratio,
        trim_cutoff=trim_cutoff,
        max_trace_points=max_trace_points,
    )


def loads_fastq(
    text: str,
    *,
    record_id: str | None = None,
    trim_cutoff: float = 0.05,
) -> list[SequenceRecord]:
    """Parse single- or multi-record FASTQ (Phred+33) into `SequenceRecord` objects."""
    if not text.strip():
        raise ValueError("Empty FASTQ payload.")
    records: list[SequenceRecord] = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", BiopythonWarning)
        for idx, bio_rec in enumerate(SeqIO.parse(io.StringIO(text), "fastq"), start=1):  # type: ignore[no-untyped-call]
            seq_str = str(bio_rec.seq).upper()
            if not seq_str:
                continue
            phred = [
                max(0, min(99, int(q)))
                for q in bio_rec.letter_annotations.get("phred_quality", [])
            ]
            rid = (record_id if idx == 1 and record_id else None) or str(bio_rec.id or f"fastq_{idx}")
            desc = str(bio_rec.description or "").strip()
            notes = desc if desc and desc != rid else None
            records.append(
                _build_abif_record(
                    fmt="fastq",
                    sample_id=rid,
                    dye_order="ACGT",
                    basecalls=seq_str,
                    phred=phred or [30] * len(seq_str),
                    channels_raw={},
                    peak_locs_raw=[],
                    trim_cutoff=trim_cutoff,
                    notes=notes,
                )
            )
    if not records:
        raise ValueError("No FASTQ records found in payload.")
    return records


def load_fastq(
    path: Path | str,
    *,
    record_id: str | None = None,
    trim_cutoff: float = 0.05,
) -> list[SequenceRecord]:
    """Load one or more FASTQ records from disk into `SequenceRecord` objects."""
    src = Path(path)
    return loads_fastq(
        src.read_text(encoding="utf-8"),
        record_id=record_id,
        trim_cutoff=trim_cutoff,
    )


def dumps_fastq(records: SequenceRecord | Sequence[SequenceRecord]) -> str:
    """Serialize one or more `SequenceRecord` instances to Phred+33 FASTQ text."""
    items = [records] if isinstance(records, SequenceRecord) else list(records)
    if not items:
        raise ValueError("Cannot serialize an empty sequence list to FASTQ.")
    lines: list[str] = []
    for rec in items:
        seq = rec.sequence_str()
        trace = extract_abif_trace(rec)
        raw_phred = trace.get("phred") if isinstance(trace, dict) else None
        if isinstance(raw_phred, list) and len(raw_phred) == len(seq):
            qual_str = "".join(chr(max(0, min(93, int(q))) + 33) for q in raw_phred)
        else:
            qual_str = "I" * len(seq)  # Phred 40
        header = f"@{rec.id} {rec.name}" if rec.name and rec.name != rec.id else f"@{rec.id}"
        lines.extend([header, seq, "+", qual_str])
    return "\n".join(lines) + "\n"


def build_synthetic_abif_bytes(
    sequence: str,
    *,
    phred: Sequence[int] | None = None,
    fwo_order: str = "GATC",
    sample_id: str = "syn_ab1",
    samples_per_base: int = 10,
    secondary_peaks: Mapping[int, tuple[str, float]] | None = None,
    use_v1_tags: bool = False,
) -> bytes:
    """Construct a valid binary ABIF `.ab1` file with Gaussian trace peaks and custom `FWO_1` order."""
    clean_seq = "".join(sequence.split()).upper()
    if not clean_seq:
        raise ValueError("Synthetic ABIF sequence must be non-empty.")
    fwo = fwo_order.upper()
    if len(fwo) != 4 or set(fwo) != set(_BASE_ORDER):
        raise ValueError(f"Invalid FWO_1 dye order {fwo_order!r}; expected permutation of 'GATC'.")

    n = len(clean_seq)
    quals = (
        [max(0, min(99, int(q))) for q in phred]
        if phred is not None
        else [40] * n
    )
    if len(quals) != n:
        raise ValueError(f"Length of `phred` ({len(quals)}) must match sequence length ({n}).")

    step = max(4, samples_per_base)
    trace_len = n * step + step
    peaks: list[int] = [idx * step + step // 2 for idx in range(n)]
    sigma = max(1.2, step * 0.22)
    sec_map = dict(secondary_peaks or {})

    traces: dict[str, list[int]] = {b: [12] * trace_len for b in _BASE_ORDER}
    for idx, base in enumerate(clean_seq):
        center = peaks[idx]
        q_val = quals[idx]
        primary_amp = max(80.0, 220.0 + q_val * 35.0)
        primary_ch = base if base in _BASE_ORDER else "A"
        sec_info = sec_map.get(idx)
        lo = max(0, center - step)
        hi = min(trace_len, center + step + 1)
        for s_idx in range(lo, hi):
            dist = s_idx - center
            gauss = math.exp(-0.5 * (dist / sigma) ** 2)
            traces[primary_ch][s_idx] += round(primary_amp * gauss)
            if sec_info is not None:
                sec_base, sec_ratio = sec_info
                sec_ch = sec_base.upper()
                if sec_ch in _BASE_ORDER and sec_ch != primary_ch:
                    traces[sec_ch][s_idx] += round(primary_amp * float(sec_ratio) * gauss)

    tag_num = 1 if use_v1_tags else 2
    smpl_bytes = sample_id.encode("ascii", errors="replace")[:250]
    pstring_smpl = bytes([len(smpl_bytes)]) + smpl_bytes

    tags: list[tuple[str, int, int, int, int, bytes]] = [
        ("PBAS", tag_num, 2, 1, n, clean_seq.encode("ascii")),
        ("PCON", tag_num, 2, 1, n, bytes(quals)),
        ("PLOC", tag_num, 4, 2, n, struct.pack(f">{n}h", *peaks)),
        ("FWO_", 1, 2, 1, 4, fwo.encode("ascii")),
        ("SMPL", 1, 18, 1, len(pstring_smpl), pstring_smpl),
    ]
    for ch_idx, base_char in enumerate(fwo):
        arr = traces[base_char]
        tags.append(
            ("DATA", 9 + ch_idx, 4, 2, len(arr), struct.pack(f">{len(arr)}h", *arr))
        )

    entries: list[bytes] = []
    data_chunks: list[bytes] = []
    offset = 128
    for name, num, elem_code, elem_size, elem_num, payload in tags:
        if len(payload) <= 4:
            padded = payload.ljust(4, b"\x00")
            data_offset = struct.unpack(">I", padded)[0]
        else:
            data_offset = offset
            data_chunks.append(payload)
            offset += len(payload)
        entries.append(
            struct.pack(
                _ABIF_DIR_FMT,
                name.encode("ascii"),
                num,
                elem_code,
                elem_size,
                elem_num,
                len(payload),
                data_offset,
                0,
            )
        )

    dir_offset = offset
    header = b"ABIF" + struct.pack(
        _ABIF_HEADER_FMT,
        101,
        b"tdir",
        1,
        1023,
        _ABIF_DIR_SIZE,
        len(entries),
        len(entries) * _ABIF_DIR_SIZE,
        dir_offset,
    )
    header = header.ljust(128, b"\x00")
    return header + b"".join(data_chunks) + b"".join(entries)
