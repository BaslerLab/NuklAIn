# Genome & Multi-ORF Library Cloning Wizard (`genome_orf_library`)

## Purpose

Clones individual or genome-wide sets of annotated CDSs/ORFs into entry or expression backbones via Gibson, Golden Gate, or Restriction-Ligation using a **Pilot-1 -> Scale-All** workflow and declarative CDS modifiers (`nuklain.wizards.modifiers`).

## Workflow Steps

1. **Select Genome & Destination Vector**: Pick the source construct (genome/operon/contig) and destination vector, plus cloning strategy and optional linearization enzymes.
2. **Filter ORFs & Modifiers**: Filter ORFs by glob/ID/size, optionally pick a `pilot_target`, and enable CDS modifiers (`normalize_alt_start_to_atg`, `strip_start_codon`, `strip_stop_codon`, `n_terminal_adapter`).
3. **Configure Plate & Output**: Choose 96- or 384-well plate layout and optional `out_dir`.

## Settings (`settings.toml`)

- `cloning_method`, `plate_format`, `min_overlap_bp`, `golden_gate_enzyme`.
- `polymerase`, `target_tm`, `tm_method`, `salt_correction`, `min_primer_len`, `max_primer_len`.
- `genetic_code` (default `11` for bacterial genomes) and `max_constructs` (up to `5000`).
- `[cds_modifiers]` defaults (`keep_native`, `n_terminal_trim_codons`, `three_prime_adapter`, `extra_hooks`).

## Outputs

- **`pilot_report`**: Single-ORF assembled plasmid, 5'/3' fusion junction translations, forward/reverse primers with Tm/hairpin QC, and internal cut alerts (`pilot_one` / `preview`).
- **Plate Heatmap & Batch Summary**: Construct/oligo layouts across `Plate_01..Plate_K`.
- **TSV & Plan Exports**: `primers_order.tsv`, `constructs_qc.tsv`, and validated `.nklplan.toml` when `out_dir` is set.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
