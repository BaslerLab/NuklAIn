# PCR & Primer Design Wizard (`pcr_primer`)

## Purpose

Designs thermodynamic forward/reverse primer pairs with optional 5' restriction or assembly overhang tails, or evaluates user-supplied primers directly, then simulates PCR amplification and virtual agarose gel mobility.

## Workflow Steps

1. **Select Template & Mode**: Choose an open construct, sequence file, or DNA string and pick `design_pair` or `manual_primers`.
2. **Configure Target & Tails**: Enter target coordinates (`[target_start, target_end)`) or primer oligos plus optional 5' tails.

## Settings (`settings.toml`)

- `polymerase`: `Q5`, `Phusion`, `Taq`, or `Platinum_II`.
- `target_tm`, `min_len`, `max_len`, `max_tm_delta`, `max_hairpin_tm`, `min_dimer_dg`, `gc_clamp`.
- `gel_percent` and `ladder` (`1kb_plus`, `1kb`, `100bp`).

## Outputs

- **Construct**: Annotated PCR amplicon `SequenceRecord`.
- **Table**: Primer thermodynamic QC table (binding/full Tm, hairpin Tm, homodimer dG, GC%).
- **Gel**: Ladder + amplicon virtual gel lanes.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
