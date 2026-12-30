# Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""Execution logic and ActionSpec registration for ``protein_props``."""

from __future__ import annotations

import csv
from pathlib import Path

from nuklain.config import canonical_json_dumps
from nuklain.io.dispatch import load_sequence
from nuklain.model.intervals import CircularInterval, MoleculeType, Topology
from nuklain.model.sequence import SequenceRecord
from nuklain.registry.spec import ActionContext, ActionSpec
from nuklain.tools._common import load_tool_manifest
from nuklain.tools.protein_props.properties import (
    EXTENDED_VALID_AAS,
    compute_protein_metrics,
)
from nuklain.tools.protein_props.proteases import (
    analyze_proteases,
    normalize_protease_list,
)
from nuklain.tools.protein_props.schema import (
    InputModel,
    OutputModel,
    PeptideFragmentModel,
    ProteaseDigestModel,
    ProteaseSiteModel,
    SettingsModel,
)
from nuklain.tools.translate.codon_tables import GeneticCodeTable, get_genetic_code

_NUCLEIC_AMBIG_LETTERS: frozenset[str] = frozenset("ACGTRYSWKMBDHVNU")
_PROTEIN_ONLY_LETTERS: frozenset[str] = frozenset("EFILOPQJX*")


def _resolve_workspace_path(workspace_root: Path, path: Path) -> Path:
    return path if path.is_absolute() else (workspace_root / path).resolve()


def _infer_molecule_for_record(
    rec: SequenceRecord,
    inp: InputModel,
    source_path: Path | None,
) -> MoleculeType:
    if inp.molecule is not None:
        return inp.molecule
    if inp.cds_feature_id is not None:
        return "RNA" if rec.molecule == "RNA" else "DNA"
    if source_path is not None and source_path.suffix.lower() in {".faa", ".pep"}:
        return "PROTEIN"
    seq_upper = "".join(rec.sequence_str().split()).upper()
    if any(ch in _PROTEIN_ONLY_LETTERS for ch in seq_upper):
        return "PROTEIN"
    return rec.molecule


def _resolve_source_sequence(
    inp: InputModel,
    ctx: ActionContext,
) -> tuple[str, str, Topology, MoleculeType, list[tuple[str, CircularInterval, dict[str, str]]]]:
    has_record = inp.record is not None
    has_path = inp.input_path is not None
    has_seq = inp.sequence is not None
    if sum((has_record, has_path, has_seq)) != 1:
        raise ValueError(
            "Provide exactly one of 'record', 'input_path', or 'sequence'."
        )

    if inp.interval is not None and (inp.start is not None or inp.end is not None):
        raise ValueError("Provide either 'interval' or 'start'/'end', not both.")
    if (inp.start is None) != (inp.end is None):
        raise ValueError("Both 'start' and 'end' must be specified together.")
    if inp.cds_feature_id is not None and (
        inp.interval is not None or inp.start is not None
    ):
        raise ValueError(
            "Cannot combine 'cds_feature_id' with 'interval' or 'start'/'end'."
        )

    if inp.record is not None:
        rec = inp.record
        molecule = _infer_molecule_for_record(rec, inp, None)
        topology = inp.topology if inp.topology is not None else rec.topology
        features = [(f.id, f.to_interval(), f.qualifiers) for f in rec.current.features]
        return rec.id, rec.sequence_str(), topology, molecule, features

    if inp.input_path is not None:
        resolved = _resolve_workspace_path(ctx.workspace_root, inp.input_path)
        rec = load_sequence(resolved)
        molecule = _infer_molecule_for_record(rec, inp, resolved)
        topology = inp.topology if inp.topology is not None else rec.topology
        features = [(f.id, f.to_interval(), f.qualifiers) for f in rec.current.features]
        return rec.id, rec.sequence_str(), topology, molecule, features

    assert inp.sequence is not None
    seq_clean = "".join(inp.sequence.split()).upper()
    if inp.cds_feature_id is not None:
        raise ValueError("'cds_feature_id' requires a 'record' or 'input_path' with annotated features.")
    topology = inp.topology if inp.topology is not None else "linear"
    if inp.molecule is not None:
        molecule = inp.molecule
    elif inp.strand == -1:
        molecule = "DNA"
    elif (
        any(ch in _PROTEIN_ONLY_LETTERS for ch in seq_clean)
        or not all(ch in _NUCLEIC_AMBIG_LETTERS for ch in seq_clean)
    ):
        # Validate protein alphabet eagerly if non-nucleic letters exist
        unknown = [ch for ch in seq_clean if ch not in EXTENDED_VALID_AAS]
        if unknown:
            raise ValueError(
                f"Invalid sequence symbol(s): {', '.join(sorted(set(unknown)))}."
            )
        molecule = "PROTEIN"
    else:
        molecule = "PROTEIN"
    return "inline_protein", seq_clean, topology, molecule, []


def _translate_coding_nt(
    nt_seq: str,
    table: GeneticCodeTable,
    *,
    translate_start_as_met: bool,
    strip_terminal_stop: bool,
    warnings: list[str],
) -> str:
    dna = nt_seq.upper().replace("U", "T")
    n_codons = len(dna) // 3
    if len(dna) % 3 != 0:
        warnings.append(
            f"Coding nucleotide length ({len(dna)} nt) is not a multiple of 3; trailing bases ignored."
        )
    if n_codons == 0:
        raise ValueError("Selected nucleic acid region is shorter than one complete codon (3 nt).")

    aa_chars: list[str] = []
    for idx in range(n_codons):
        codon = dna[3 * idx : 3 * idx + 3]
        if idx == 0 and translate_start_as_met and codon in table.start_codons:
            aa_chars.append("M")
        else:
            aa_chars.append(table.translate_codon(codon, stop_symbol="*"))

    if strip_terminal_stop and aa_chars and aa_chars[-1] == "*":
        aa_chars.pop()
    return "".join(aa_chars)


def _extract_target_protein(
    raw_seq: str,
    topology: Topology,
    molecule: MoleculeType,
    features: list[tuple[str, CircularInterval, dict[str, str]]],
    inp: InputModel,
    settings: SettingsModel,
    warnings: list[str],
) -> tuple[str, bool]:
    # Build explicit interval if start/end or interval object provided
    explicit_interval: CircularInterval | None = inp.interval
    if explicit_interval is None and inp.start is not None and inp.end is not None:
        explicit_interval = CircularInterval(start=inp.start, end=inp.end, strand=inp.strand)

    if molecule == "PROTEIN":
        if inp.cds_feature_id is not None:
            raise ValueError("Cannot extract 'cds_feature_id' from a PROTEIN sequence.")
        if explicit_interval is not None:
            if explicit_interval.strand == -1:
                raise ValueError("Cannot use strand=-1 on a PROTEIN sequence.")
            sub = explicit_interval.extract(
                raw_seq,
                topology=topology,
                orient_by_strand=False,
                molecule="PROTEIN",
            )
            return sub, False
        if inp.strand == -1:
            raise ValueError("Cannot use strand=-1 on a PROTEIN sequence.")
        return raw_seq, False

    # Nucleic acid (DNA or RNA) input -> translate target region first
    table = get_genetic_code(settings.genetic_code)
    codon_offset = 0

    if inp.cds_feature_id is not None:
        matched = [f for f in features if f[0] == inp.cds_feature_id]
        if not matched:
            raise ValueError(
                f"CDS feature {inp.cds_feature_id!r} not found in input record."
            )
        _, cds_interval, qualifiers = matched[0]
        raw_codon_start = qualifiers.get("codon_start", "1")
        try:
            codon_start = int(raw_codon_start)
        except ValueError:
            codon_start = 1
        if codon_start not in {1, 2, 3}:
            codon_start = 1
        codon_offset = codon_start - 1
        nt_sub = cds_interval.extract(
            raw_seq,
            topology=topology,
            orient_by_strand=True,
            molecule=molecule,
        )[codon_offset:]
    elif explicit_interval is not None:
        nt_sub = explicit_interval.extract(
            raw_seq,
            topology=topology,
            orient_by_strand=True,
            molecule=molecule,
        )
    else:
        full_interval = CircularInterval(start=0, end=len(raw_seq), strand=inp.strand)
        nt_sub = full_interval.extract(
            raw_seq,
            topology=topology,
            orient_by_strand=True,
            molecule=molecule,
        )

    protein = _translate_coding_nt(
        nt_sub,
        table,
        translate_start_as_met=settings.translate_start_as_met,
        strip_terminal_stop=settings.strip_terminal_stop,
        warnings=warnings,
    )
    return protein, True


def _write_output(output_path: Path, out: OutputModel) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    suffix = output_path.suffix.lower()
    if suffix == ".json":
        output_path.write_text(
            canonical_json_dumps(out.model_dump(mode="json")) + "\n",
            encoding="utf-8",
        )
        return
    if suffix == ".tsv":
        with output_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
            writer.writerow(["metric", "value"])
            for field_name in (
                "record_id",
                "source_molecule",
                "translated_from_dna",
                "length_aa",
                "mw_avg_da",
                "mw_mono_da",
                "pi",
                "ph",
                "charge_at_ph",
                "eps_reduced",
                "eps_cystine",
                "abs_0_1_pct_reduced",
                "abs_0_1_pct_cystine",
                "gravy",
                "aromaticity",
                "aliphatic_index",
                "instability_index",
                "stability",
            ):
                writer.writerow([field_name, getattr(out, field_name)])
        return
    raise ValueError(
        f"Unsupported output extension {output_path.suffix!r} for protein_props; use '.json' or '.tsv'."
    )


def execute(
    inp: InputModel,
    settings: SettingsModel,
    ctx: ActionContext,
) -> OutputModel:
    """Compute polypeptide properties and protease cleavage maps."""
    canonical_proteases = normalize_protease_list(settings.proteases)
    record_id, raw_seq, topology, source_molecule, features = _resolve_source_sequence(inp, ctx)

    warnings: list[str] = []
    target_protein, translated_from_dna = _extract_target_protein(
        raw_seq,
        topology,
        source_molecule,
        features,
        inp,
        settings,
        warnings,
    )

    metrics = compute_protein_metrics(target_protein, ph=settings.ph)
    warnings.extend(metrics.warnings)

    hits, per_protease, combined = analyze_proteases(
        metrics.protein_sequence,
        canonical_proteases,
    )

    hits_by_protease: dict[str, list[ProteaseSiteModel]] = {p: [] for p in canonical_proteases}
    hit_models: list[ProteaseSiteModel] = []
    for hit in hits:
        model = ProteaseSiteModel(
            protease=hit.protease,
            cut_offset_0=hit.cut_offset_0,
            cut_offset_1=hit.cut_offset_1,
            p1_position_1=hit.p1_position_1,
            recognition_start_0=hit.recognition_start_0,
            recognition_end_0=hit.recognition_end_0,
            recognition_seq=hit.recognition_seq,
            p1_residue=hit.p1_residue,
            p1_prime_residue=hit.p1_prime_residue,
        )
        hit_models.append(model)
        hits_by_protease[hit.protease].append(model)

    digest_models: list[ProteaseDigestModel] = []
    for prot in canonical_proteases:
        prot_hits = hits_by_protease[prot]
        frag_models = [
            PeptideFragmentModel(
                index=f.index,
                start_0=f.start_0,
                end_0=f.end_0,
                start_1=f.start_1,
                end_1=f.end_1,
                length_aa=f.length_aa,
                sequence=f.sequence,
                mw_avg_da=f.mw_avg_da,
                mw_mono_da=f.mw_mono_da,
            )
            for f in per_protease[prot]
        ]
        digest_models.append(
            ProteaseDigestModel(
                protease=prot,
                cleavage_count=len(prot_hits),
                cut_offsets_0=[h.cut_offset_0 for h in prot_hits],
                cut_offsets_1=[h.cut_offset_1 for h in prot_hits],
                fragments=frag_models,
            )
        )

    combined_models = [
        PeptideFragmentModel(
            index=f.index,
            start_0=f.start_0,
            end_0=f.end_0,
            start_1=f.start_1,
            end_1=f.end_1,
            length_aa=f.length_aa,
            sequence=f.sequence,
            mw_avg_da=f.mw_avg_da,
            mw_mono_da=f.mw_mono_da,
        )
        for f in combined
    ]

    resolved_output: Path | None = None
    if inp.output_path is not None:
        resolved_output = _resolve_workspace_path(ctx.workspace_root, inp.output_path)

    out = OutputModel(
        record_id=record_id,
        source_molecule=source_molecule,
        translated_from_dna=translated_from_dna,
        cds_feature_id=inp.cds_feature_id,
        protein_sequence=metrics.protein_sequence,
        length_aa=metrics.length_aa,
        mw_avg_da=metrics.mw_avg_da,
        mw_mono_da=metrics.mw_mono_da,
        pi=metrics.pi,
        ph=settings.ph,
        charge_at_ph=metrics.charge_at_ph,
        eps_reduced=metrics.eps_reduced,
        eps_cystine=metrics.eps_cystine,
        abs_0_1_pct_reduced=metrics.abs_0_1_pct_reduced,
        abs_0_1_pct_cystine=metrics.abs_0_1_pct_cystine,
        gravy=metrics.gravy,
        aromaticity=metrics.aromaticity,
        aliphatic_index=metrics.aliphatic_index,
        instability_index=metrics.instability_index,
        stability="stable" if metrics.is_stable else "unstable",
        aa_counts=metrics.aa_counts,
        aa_fractions=metrics.aa_fractions,
        cleavage_sites=hit_models,
        protease_digests=digest_models,
        combined_fragments=combined_models,
        output_path=resolved_output,
        warnings=warnings,
    )

    if resolved_output is not None:
        _write_output(resolved_output, out)

    return out


_MANIFEST = load_tool_manifest(__file__)

SPEC: ActionSpec[InputModel, SettingsModel, OutputModel] = ActionSpec(
    manifest=_MANIFEST,
    input_model=InputModel,
    settings_model=SettingsModel,
    output_model=OutputModel,
    execute_fn=execute,
    readme_path=Path(__file__).with_name("README.md"),
)
