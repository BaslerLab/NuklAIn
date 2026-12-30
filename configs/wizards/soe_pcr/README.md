# Overlap Extension PCR (SOE-PCR) Wizard (`soe_pcr`)

## Purpose

Designs and simulates scarless 2-to-8 fragment Overlap Extension PCR (`soe_pcr`) assemblies with optional in-frame linkers (`GGGGS`, `(GGGGS)3`, `EAAAK2`, `GSG`, `TEV`, or custom DNA spacers). Generates outer (`F_1`, `R_N`) and chimeric junction primers, screens junction hairpins and $2N$-primer cross-dimers, predicts Stage 1 + Stage 2 agarose gel bands, verifies fused CDS reading frames, and exports vendor-ready oligo order sheets.

## Settings (`settings.toml`)

- `polymerase`, `target_tm`, `dmso_pct`, `cycles`: Thermodynamic and cycling settings.
- `target_overlap_tm`, `min_overlap_bp`, `max_overlap_bp`: Junction overlap optimization bounds.
- `max_hairpin_tm`, `min_dimer_dg`: Secondary-structure QC thresholds.
- `check_frame`: Validates continuous translation across fused junctions.
- `gel_percent`, `ladder`: Virtual gel prediction settings.

## Outputs

- **Construct**: Linear spliced `SequenceRecord` with multi-parent `HistoryNode(tool="soe_pcr")` provenance.
- **Tables**: Stage 1/2 primer table, junction translation preview, and 2-stage thermocycler program.
- **Gel & CSV**: Predicted Stage 1 + Stage 2 gel lanes and vendor `.tsv` oligo order sheet.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
