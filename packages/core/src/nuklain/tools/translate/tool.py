"""6-frame, annotated CDS, and circular-aware ORF translator and ActionSpec export.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import cast

from nuklain.io.dispatch import load_sequence, normalize_format, save_sequence, save_sequences
from nuklain.model import MoleculeType, SequenceRecord, Strand, Topology, reverse_complement
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.tools._common import (
    load_tool_manifest,
    resolve_tool_input_path,
    resolve_tool_output_path,
)
from nuklain.tools.translate.codon_tables import (
    GeneticCodeTable,
    get_genetic_code,
    normalize_start_codons,
)
from nuklain.tools.translate.schema import (
    InputModel,
    OutputModel,
    SettingsModel,
    TranslatedEntry,
    ValidFrame,
    resolve_frames,
)

_MANIFEST = load_tool_manifest(__file__)

_VALID_DNA_CHARS = frozenset("ACGTNRYWSKMBDHV")


def _clean_nucleic(raw: str) -> str:
    return "".join(raw.split()).upper().replace("U", "T")


def _extract_circular_span(seq: str, start: int, length: int) -> str:
    if length <= 0:
        return ""
    seq_len = len(seq)
    s = start % seq_len
    if s + length <= seq_len:
        return seq[s : s + length]
    first = seq_len - s
    return seq[s:] + seq[: length - first]


def _fwd_span_to_bounds(
    start: int,
    length_nt: int,
    seq_len: int,
    topology: Topology,
) -> tuple[int, int, bool]:
    if length_nt == 0:
        pos = start % seq_len if (topology == "circular" and seq_len > 0) else start
        return pos, pos, False
    if topology == "linear":
        return start, start + length_nt, False
    s = start % seq_len
    if length_nt == seq_len:
        if s == 0:
            return 0, seq_len, False
        return s, s, True
    end = (s + length_nt) % seq_len
    if end == 0:
        end = seq_len
    return s, end, s > end


def _rc_span_to_fwd_bounds(
    r_start: int,
    length_nt: int,
    seq_len: int,
    topology: Topology,
) -> tuple[int, int, bool]:
    if length_nt == 0:
        return 0, 0, False
    if topology == "linear":
        r_end = r_start + length_nt
        return seq_len - r_end, seq_len - r_start, False
    rs = r_start % seq_len
    if length_nt == seq_len:
        if rs == 0:
            return 0, seq_len, False
        pos = (seq_len - rs) % seq_len
        return pos, pos, True
    fwd_end = (seq_len - rs) % seq_len
    fwd_start = (seq_len - rs - length_nt) % seq_len
    if fwd_end == 0 and fwd_start > 0:
        fwd_end = seq_len
    return fwd_start, fwd_end, fwd_start > fwd_end


def _translate_coding_dna(
    dna: str,
    *,
    table: GeneticCodeTable,
    allowed_starts: frozenset[str],
    translate_start_as_met: bool,
    strip_terminal_stop: bool,
    stop_symbol: str,
    allow_start_met: bool = True,
) -> tuple[str, str | None, str | None, bool, bool, int]:
    """Translate a multiple-of-3 coding DNA span (`dna`) into protein + codon diagnostics."""
    n_codons = len(dna) // 3
    if n_codons == 0:
        return "", None, None, False, False, 0

    codons = [dna[i * 3 : (i + 1) * 3] for i in range(n_codons)]
    first_codon = codons[0]
    last_codon = codons[-1]
    has_valid_start = table.is_start_codon(first_codon, allowed_starts=allowed_starts)
    has_terminal_stop = table.is_stop_codon(last_codon)
    stop_codon = last_codon if has_terminal_stop else None

    aas: list[str] = []
    limit = n_codons - 1 if (has_terminal_stop and strip_terminal_stop) else n_codons
    for idx in range(limit):
        codon = codons[idx]
        if idx == 0 and allow_start_met and translate_start_as_met and has_valid_start:
            aas.append("M")
        elif idx == n_codons - 1 and has_terminal_stop and not strip_terminal_stop:
            aas.append(stop_symbol)
        else:
            aas.append(table.translate_codon(codon, stop_symbol=stop_symbol))

    protein = "".join(aas)
    internal_stops = protein[:-1].count(stop_symbol) if (has_terminal_stop and not strip_terminal_stop) else protein.count(stop_symbol)
    return protein, first_codon, stop_codon, has_valid_start, has_terminal_stop, internal_stops


def _translate_frame_mode(
    *,
    seq: str,
    rc_seq: str,
    topology: Topology,
    table: GeneticCodeTable,
    allowed_starts: frozenset[str],
    frames: list[ValidFrame],
    stop_symbol: str,
) -> list[TranslatedEntry]:
    seq_len = len(seq)
    entries: list[TranslatedEntry] = []

    for frame in frames:
        strand: Strand = 1 if frame > 0 else -1
        phase = (frame - 1) if frame > 0 else ((-frame) - 1)
        source_seq = seq if strand == 1 else rc_seq

        if topology == "circular":
            n_codons = seq_len // 3
            length_nt = n_codons * 3
            dna = _extract_circular_span(source_seq, phase, length_nt)
            start, end, wraps = (
                _fwd_span_to_bounds(phase, length_nt, seq_len, topology)
                if strand == 1
                else _rc_span_to_fwd_bounds(phase, length_nt, seq_len, topology)
            )
        else:
            n_codons = max(0, (seq_len - phase) // 3)
            length_nt = n_codons * 3
            dna = source_seq[phase : phase + length_nt]
            start, end, wraps = (
                _fwd_span_to_bounds(phase, length_nt, seq_len, topology)
                if strand == 1
                else _rc_span_to_fwd_bounds(phase, length_nt, seq_len, topology)
            )

        protein = "".join(
            table.translate_codon(dna[i : i + 3], stop_symbol=stop_symbol)
            for i in range(0, length_nt, 3)
        )
        start_codon = dna[:3] if length_nt >= 3 else None
        last_codon = dna[-3:] if length_nt >= 3 else None
        has_terminal_stop = bool(last_codon and table.is_stop_codon(last_codon))
        stop_codon = last_codon if has_terminal_stop else None
        has_valid_start = bool(
            start_codon and table.is_start_codon(start_codon, allowed_starts=allowed_starts)
        )
        frame_label = f"+{frame}" if frame > 0 else str(frame)
        entries.append(
            TranslatedEntry(
                id=f"frame_{frame_label}",
                label=f"Frame {frame_label}",
                kind="frame",
                frame=frame,
                strand=strand,
                start=start,
                end=end,
                wraps_origin=wraps,
                length_nt=length_nt,
                length_aa=len(protein),
                protein=protein,
                start_codon=start_codon,
                stop_codon=stop_codon,
                has_valid_start=has_valid_start,
                has_terminal_stop=has_terminal_stop,
                internal_stops=protein.count(stop_symbol),
            )
        )
    return entries


def _translate_cds_mode(
    *,
    record: SequenceRecord,
    seq: str,
    topology: Topology,
    table: GeneticCodeTable,
    allowed_starts: frozenset[str],
    cds_ids: list[str] | None,
    settings: SettingsModel,
    warnings: list[str],
) -> list[TranslatedEntry]:
    seq_len = len(seq)
    cds_features = [f for f in record.current.features if f.type.upper() == "CDS"]

    if cds_ids is not None:
        wanted = set(cds_ids)
        matched = [f for f in cds_features if f.id in wanted or f.label in wanted]
        found_keys = {f.id for f in matched} | {f.label for f in matched if f.label}
        missing = sorted(wanted - found_keys)
        if missing:
            raise ValueError(
                f"Requested CDS feature ID(s)/label(s) not found in `{record.id}`: {missing}."
            )
        cds_features = matched

    if not cds_features:
        warnings.append(f"No annotated CDS features found in record `{record.id}`.")
        return []

    cds_features = sorted(cds_features, key=lambda f: (f.start, f.end, f.strand, f.id))
    entries: list[TranslatedEntry] = []

    for feat in cds_features:
        raw_cds = (
            feat.to_interval()
            .extract(seq, topology=topology, orient_by_strand=True, molecule="DNA")
            .upper()
            .replace("U", "T")
        )
        raw_codon_start = feat.qualifiers.get("codon_start", 1)
        try:
            codon_start = int(raw_codon_start[0] if isinstance(raw_codon_start, list) else raw_codon_start)
        except (TypeError, ValueError, IndexError):
            codon_start = 1
        if codon_start not in (1, 2, 3):
            warnings.append(
                f"CDS `{feat.id}` has invalid codon_start={raw_codon_start!r}; defaulting to 1."
            )
            codon_start = 1

        cds_dna = raw_cds[codon_start - 1 :] if codon_start > 1 else raw_cds
        remainder = len(cds_dna) % 3
        if remainder != 0:
            warnings.append(
                f"CDS `{feat.label or feat.id}` nucleotide length ({len(cds_dna)} bp) is not a multiple of 3; "
                f"truncating {remainder} trailing base(s)."
            )
            cds_dna = cds_dna[: len(cds_dna) - remainder]

        protein, start_codon, stop_codon, has_valid_start, has_terminal_stop, internal_stops = (
            _translate_coding_dna(
                cds_dna,
                table=table,
                allowed_starts=allowed_starts,
                translate_start_as_met=settings.translate_start_as_met,
                strip_terminal_stop=settings.strip_terminal_stop,
                stop_symbol=settings.stop_symbol,
                allow_start_met=(codon_start == 1),
            )
        )
        if internal_stops > 0:
            warnings.append(
                f"CDS `{feat.label or feat.id}` contains {internal_stops} internal stop codon(s) "
                f"under NCBI table {table.id} ({table.name})."
            )
        if codon_start == 1 and start_codon is not None and not has_valid_start:
            warnings.append(
                f"CDS `{feat.label or feat.id}` begins with non-start codon `{start_codon}` "
                f"under NCBI table {table.id}."
            )

        if feat.strand == 1:
            phase = (feat.start + (codon_start - 1)) % 3
            frame = cast(ValidFrame, phase + 1)
        else:
            r_start = (((seq_len - feat.end) % seq_len) + (codon_start - 1)) % 3
            frame = cast(ValidFrame, -(r_start + 1))

        entries.append(
            TranslatedEntry(
                id=feat.id,
                label=feat.label or feat.id,
                kind="cds",
                frame=frame,
                strand=feat.strand,
                start=feat.start,
                end=feat.end,
                wraps_origin=(topology == "circular" and feat.start > feat.end),
                length_nt=len(cds_dna),
                length_aa=len(protein),
                protein=protein,
                start_codon=start_codon,
                stop_codon=stop_codon,
                has_valid_start=has_valid_start,
                has_terminal_stop=has_terminal_stop,
                internal_stops=internal_stops,
                is_5prime_partial=(codon_start > 1 or not has_valid_start),
                is_3prime_partial=not has_terminal_stop,
            )
        )
    return entries


def _make_orf_entry(
    *,
    strand_seq: str,
    strand: Strand,
    r_start: int,
    orf_nt: int,
    seq_len: int,
    topology: Topology,
    table: GeneticCodeTable,
    allowed_starts: frozenset[str],
    settings: SettingsModel,
    is_5p_partial: bool,
    is_3p_partial: bool,
) -> TranslatedEntry:
    dna = (
        _extract_circular_span(strand_seq, r_start, orf_nt)
        if topology == "circular"
        else strand_seq[r_start : r_start + orf_nt]
    )
    protein, start_codon, stop_codon, has_valid_start, has_terminal_stop, internal_stops = (
        _translate_coding_dna(
            dna,
            table=table,
            allowed_starts=allowed_starts,
            translate_start_as_met=settings.translate_start_as_met,
            strip_terminal_stop=settings.strip_terminal_stop,
            stop_symbol=settings.stop_symbol,
            allow_start_met=not is_5p_partial,
        )
    )
    start, end, wraps = (
        _fwd_span_to_bounds(r_start, orf_nt, seq_len, topology)
        if strand == 1
        else _rc_span_to_fwd_bounds(r_start, orf_nt, seq_len, topology)
    )
    phase = r_start % 3
    frame = cast(ValidFrame, (phase + 1) if strand == 1 else -(phase + 1))
    return TranslatedEntry(
        id="",
        label="",
        kind="orf",
        frame=frame,
        strand=strand,
        start=start,
        end=end,
        wraps_origin=wraps,
        length_nt=orf_nt,
        length_aa=len(protein),
        protein=protein,
        start_codon=start_codon,
        stop_codon=stop_codon,
        has_valid_start=has_valid_start,
        has_terminal_stop=has_terminal_stop,
        internal_stops=internal_stops,
        is_5prime_partial=is_5p_partial,
        is_3prime_partial=is_3p_partial,
    )


def _scan_circular_orfs(
    *,
    strand_seq: str,
    strand: Strand,
    table: GeneticCodeTable,
    allowed_starts: frozenset[str],
    requested_frames: set[ValidFrame],
    settings: SettingsModel,
) -> list[TranslatedEntry]:
    seq_len = len(strand_seq)
    if seq_len < 3:
        return []
    num_cycles = 3 if seq_len % 3 == 0 else 1
    found: list[TranslatedEntry] = []

    for cycle_start in range(num_cycles):
        cycle_positions: list[int] = []
        pos = cycle_start
        while True:
            cycle_positions.append(pos)
            pos = (pos + 3) % seq_len
            if pos == cycle_start:
                break

        cycle_len = len(cycle_positions)
        codons = [_extract_circular_span(strand_seq, p, 3) for p in cycle_positions]
        is_stop = [table.is_stop_codon(c) for c in codons]
        is_start = [table.is_start_codon(c, allowed_starts=allowed_starts) for c in codons]
        stop_indices = [idx for idx, flag in enumerate(is_stop) if flag]

        if not stop_indices:
            if settings.allow_partial_ends:
                max_codons = seq_len // 3
                if max_codons >= settings.min_orf_aa:
                    start_idx = next((i for i, fl in enumerate(is_start) if fl), None)
                    if start_idx is not None:
                        r_start = cycle_positions[start_idx]
                        entry = _make_orf_entry(
                            strand_seq=strand_seq,
                            strand=strand,
                            r_start=r_start,
                            orf_nt=max_codons * 3,
                            seq_len=seq_len,
                            topology="circular",
                            table=table,
                            allowed_starts=allowed_starts,
                            settings=settings,
                            is_5p_partial=False,
                            is_3p_partial=True,
                        )
                        if entry.frame in requested_frames:
                            found.append(entry)
            continue

        first_stop = stop_indices[0]
        active_starts: list[int] = []
        for offset in range(1, cycle_len + 1):
            idx = (first_stop + offset) % cycle_len
            if is_start[idx]:
                active_starts.append(offset)
            if is_stop[idx]:
                if active_starts:
                    valid_starts = [
                        st for st in active_starts if (offset - st + 1) * 3 <= seq_len
                    ]
                    if valid_starts:
                        picked = valid_starts if settings.nested_orfs else [valid_starts[0]]
                        for st_off in picked:
                            n_codons_with_stop = offset - st_off + 1
                            n_aa = n_codons_with_stop - 1
                            if n_aa >= settings.min_orf_aa:
                                start_cycle_idx = (first_stop + st_off) % cycle_len
                                r_start = cycle_positions[start_cycle_idx]
                                entry = _make_orf_entry(
                                    strand_seq=strand_seq,
                                    strand=strand,
                                    r_start=r_start,
                                    orf_nt=n_codons_with_stop * 3,
                                    seq_len=seq_len,
                                    topology="circular",
                                    table=table,
                                    allowed_starts=allowed_starts,
                                    settings=settings,
                                    is_5p_partial=False,
                                    is_3p_partial=False,
                                )
                                if entry.frame in requested_frames:
                                    found.append(entry)
                active_starts.clear()

    return found


def _scan_linear_orfs(
    *,
    strand_seq: str,
    strand: Strand,
    table: GeneticCodeTable,
    allowed_starts: frozenset[str],
    requested_frames: set[ValidFrame],
    settings: SettingsModel,
) -> list[TranslatedEntry]:
    seq_len = len(strand_seq)
    if seq_len < 3:
        return []
    found: list[TranslatedEntry] = []

    for phase in (0, 1, 2):
        frame = cast(ValidFrame, (phase + 1) if strand == 1 else -(phase + 1))
        if frame not in requested_frames:
            continue
        n_codons = (seq_len - phase) // 3
        if n_codons <= 0:
            continue

        codons = [strand_seq[phase + i * 3 : phase + (i + 1) * 3] for i in range(n_codons)]
        is_stop = [table.is_stop_codon(c) for c in codons]
        is_start = [table.is_start_codon(c, allowed_starts=allowed_starts) for c in codons]

        pending_5p_partial = settings.allow_partial_ends and not is_start[0]
        active_starts: list[int] = []

        for idx in range(n_codons):
            if is_start[idx]:
                active_starts.append(idx)
            if is_stop[idx]:
                if pending_5p_partial and idx >= settings.min_orf_aa:
                    found.append(
                        _make_orf_entry(
                            strand_seq=strand_seq,
                            strand=strand,
                            r_start=phase,
                            orf_nt=(idx + 1) * 3,
                            seq_len=seq_len,
                            topology="linear",
                            table=table,
                            allowed_starts=allowed_starts,
                            settings=settings,
                            is_5p_partial=True,
                            is_3p_partial=False,
                        )
                    )
                if active_starts:
                    picked = active_starts if settings.nested_orfs else [active_starts[0]]
                    for st_idx in picked:
                        if (idx - st_idx) >= settings.min_orf_aa:
                            found.append(
                                _make_orf_entry(
                                    strand_seq=strand_seq,
                                    strand=strand,
                                    r_start=phase + st_idx * 3,
                                    orf_nt=(idx - st_idx + 1) * 3,
                                    seq_len=seq_len,
                                    topology="linear",
                                    table=table,
                                    allowed_starts=allowed_starts,
                                    settings=settings,
                                    is_5p_partial=False,
                                    is_3p_partial=False,
                                )
                            )
                pending_5p_partial = False
                active_starts.clear()

        if settings.allow_partial_ends:
            if pending_5p_partial and n_codons >= settings.min_orf_aa:
                found.append(
                    _make_orf_entry(
                        strand_seq=strand_seq,
                        strand=strand,
                        r_start=phase,
                        orf_nt=n_codons * 3,
                        seq_len=seq_len,
                        topology="linear",
                        table=table,
                        allowed_starts=allowed_starts,
                        settings=settings,
                        is_5p_partial=True,
                        is_3p_partial=True,
                    )
                )
            if active_starts:
                picked = active_starts if settings.nested_orfs else [active_starts[0]]
                for st_idx in picked:
                    if (n_codons - st_idx) >= settings.min_orf_aa:
                        found.append(
                            _make_orf_entry(
                                strand_seq=strand_seq,
                                strand=strand,
                                r_start=phase + st_idx * 3,
                                orf_nt=(n_codons - st_idx) * 3,
                                seq_len=seq_len,
                                topology="linear",
                                table=table,
                                allowed_starts=allowed_starts,
                                settings=settings,
                                is_5p_partial=False,
                                is_3p_partial=True,
                            )
                        )

    return found


def _translate_orf_mode(
    *,
    seq: str,
    rc_seq: str,
    topology: Topology,
    table: GeneticCodeTable,
    allowed_starts: frozenset[str],
    frames: list[ValidFrame],
    settings: SettingsModel,
) -> list[TranslatedEntry]:
    requested = set(frames)
    raw_orfs: list[TranslatedEntry] = []

    if topology == "circular":
        if any(f > 0 for f in requested):
            raw_orfs.extend(
                _scan_circular_orfs(
                    strand_seq=seq,
                    strand=1,
                    table=table,
                    allowed_starts=allowed_starts,
                    requested_frames=requested,
                    settings=settings,
                )
            )
        if any(f < 0 for f in requested):
            raw_orfs.extend(
                _scan_circular_orfs(
                    strand_seq=rc_seq,
                    strand=-1,
                    table=table,
                    allowed_starts=allowed_starts,
                    requested_frames=requested,
                    settings=settings,
                )
            )
    else:
        if any(f > 0 for f in requested):
            raw_orfs.extend(
                _scan_linear_orfs(
                    strand_seq=seq,
                    strand=1,
                    table=table,
                    allowed_starts=allowed_starts,
                    requested_frames=requested,
                    settings=settings,
                )
            )
        if any(f < 0 for f in requested):
            raw_orfs.extend(
                _scan_linear_orfs(
                    strand_seq=rc_seq,
                    strand=-1,
                    table=table,
                    allowed_starts=allowed_starts,
                    requested_frames=requested,
                    settings=settings,
                )
            )

    raw_orfs.sort(
        key=lambda e: (
            -e.length_aa,
            0 if e.strand == 1 else 1,
            e.start,
            e.end,
            e.protein,
        )
    )
    labeled: list[TranslatedEntry] = []
    for idx, item in enumerate(raw_orfs, 1):
        frame_str = f"+{item.frame}" if (item.frame or 0) > 0 else str(item.frame)
        labeled.append(
            item.model_copy(
                update={
                    "id": f"orf_{idx:04d}",
                    "label": f"ORF {idx} ({frame_str}: {item.start}..{item.end}, {item.length_aa} aa)",
                }
            )
        )
    return labeled


def _save_output_file(out: OutputModel, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    suffix = path.suffix.lower()
    if suffix == ".json":
        payload = json.dumps(out.model_dump(mode="json"), indent=2, sort_keys=True) + "\n"
        path.write_text(payload, encoding="utf-8", newline="\n")
        return path
    if suffix in {".tsv", ".csv"}:
        delim = "\t" if suffix == ".tsv" else ","
        fields = [
            "id",
            "label",
            "kind",
            "frame",
            "strand",
            "start",
            "end",
            "wraps_origin",
            "length_nt",
            "length_aa",
            "start_codon",
            "stop_codon",
            "has_valid_start",
            "has_terminal_stop",
            "internal_stops",
            "is_5prime_partial",
            "is_3prime_partial",
            "protein",
        ]
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter=delim, lineterminator="\n")
            writer.writeheader()
            for entry in out.results:
                writer.writerow(entry.model_dump(mode="json"))
        return path

    # Sequence export formats (FASTA / .nkl / etc.)
    records = [
        SequenceRecord.from_sequence(
            entry.protein,
            id=entry.id,
            name=entry.label or None,
            molecule="PROTEIN",
            topology="linear",
        )
        for entry in out.results
        if entry.protein
    ]
    if not records:
        raise ValueError("Cannot export empty translation results to a sequence file.")
    fmt = normalize_format(path.suffix if not path.name.lower().endswith(".nkl.gz") else ".nkl.gz")
    if fmt in {"nkl", "nkl.gz", "snapgene", "opencloning"}:
        return save_sequence(records[0], path)
    return save_sequences(records, path)


def execute(inp: InputModel, settings: SettingsModel, ctx: ActionContext) -> OutputModel:
    """Translate DNA/RNA records or raw sequences across frames, CDS annotations, or ORFs."""
    if inp.record is not None:
        record = inp.record
        if inp.topology is not None and inp.topology != record.topology:
            record = record.model_copy(update={"topology": inp.topology})
        if inp.molecule is not None and inp.molecule != record.molecule:
            record = record.model_copy(update={"molecule": inp.molecule})
    elif inp.input_path is not None:
        resolved_in = resolve_tool_input_path(inp.input_path, ctx)
        record = load_sequence(resolved_in)
        if inp.topology is not None and inp.topology != record.topology:
            record = record.model_copy(update={"topology": inp.topology})
        if inp.molecule is not None and inp.molecule != record.molecule:
            record = record.model_copy(update={"molecule": inp.molecule})
    elif inp.sequence is not None:
        cleaned_raw = "".join(inp.sequence.split()).upper()
        if not cleaned_raw:
            raise ValueError("Input `sequence` for `translate` must be non-empty.")
        inferred_mol: MoleculeType = inp.molecule or (
            "RNA" if ("U" in cleaned_raw and "T" not in cleaned_raw) else "DNA"
        )
        record = SequenceRecord.from_sequence(
            cleaned_raw,
            id="translate_input",
            molecule=inferred_mol,
            topology=inp.topology or "linear",
        )
    else:
        raise ValueError("Provide `record`, `input_path`, or `sequence` to `translate`.")

    if record.molecule == "PROTEIN":
        raise ValueError("Cannot translate a PROTEIN sequence; provide a DNA or RNA sequence.")

    dna_seq = _clean_nucleic(record.sequence_str())
    if not dna_seq:
        raise ValueError("Input nucleotide sequence for `translate` must be non-empty.")

    invalid = sorted({ch for ch in dna_seq if ch not in _VALID_DNA_CHARS})
    if invalid:
        raise ValueError(f"Sequence contains invalid IUPAC nucleotide character(s): {invalid}.")

    table = get_genetic_code(settings.genetic_code)
    allowed_starts = (
        normalize_start_codons(settings.start_codons)
        if settings.start_codons is not None
        else table.start_codons
    )
    resolved_frames = resolve_frames(settings.frames)
    warnings: list[str] = []

    if table.dual_coding_stops:
        warnings.append(
            f"NCBI genetic code {table.id} ({table.name}) has context-dependent dual-coding "
            f"codon(s) {sorted(table.dual_coding_stops)} (sense internally, stop at 3' termination)."
        )

    rc_seq = reverse_complement(dna_seq, molecule="DNA")

    if inp.mode == "frame":
        results = _translate_frame_mode(
            seq=dna_seq,
            rc_seq=rc_seq,
            topology=record.topology,
            table=table,
            allowed_starts=allowed_starts,
            frames=resolved_frames,
            stop_symbol=settings.stop_symbol,
        )
    elif inp.mode == "cds":
        results = _translate_cds_mode(
            record=record,
            seq=dna_seq,
            topology=record.topology,
            table=table,
            allowed_starts=allowed_starts,
            cds_ids=inp.cds_ids,
            settings=settings,
            warnings=warnings,
        )
    else:
        results = _translate_orf_mode(
            seq=dna_seq,
            rc_seq=rc_seq,
            topology=record.topology,
            table=table,
            allowed_starts=allowed_starts,
            frames=resolved_frames,
            settings=settings,
        )

    out_path: Path | None = None
    prelim = OutputModel(
        record_id=record.id,
        topology=record.topology,
        molecule=record.molecule,
        sequence_length_nt=len(dna_seq),
        mode=inp.mode,
        genetic_code=table.id,
        genetic_code_name=table.name,
        count=len(results),
        results=results,
        output_path=None,
        warnings=warnings,
    )
    if inp.output_path is not None:
        resolved_out = resolve_tool_output_path(inp.output_path, ctx)
        out_path = _save_output_file(prelim, resolved_out)
        prelim = prelim.model_copy(update={"output_path": out_path})

    return prelim


SPEC: ActionSpec[InputModel, SettingsModel, OutputModel] = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
