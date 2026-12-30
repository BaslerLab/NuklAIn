# Colony PCR & Diagnostic Digest Wizard (`colony_pcr_diagnostic_digest`)

## Purpose

Designs directional vector-insert junction colony PCR primers (producing a specific positive band on the cloned plasmid and `NO_AMPLICON` on empty vector or inverted insert) and evaluates single/paired commercial restriction digests to maximize agarose gel separation across Correct Clone, Empty Vector, and Inverted Insert.

## Workflow Steps

1. **Select Cloned Construct & Insert**: Provide the recombinant construct, insert feature label or `[start, end)` span, and an optional parental empty vector.
2. **Screening Options**: Optionally restrict candidate restriction enzymes or specify desired colony PCR amplicon range.

## Settings (`settings.toml`)

- `polymerase` (`Taq` default), `target_tm`, `min_primer_len`, `max_primer_len`.
- `gel_percent`, `ladder`, `max_diagnostic_fragments`, `max_enzyme_candidates`, `enzyme_catalog`.

## Outputs

- **Colony PCR Primers Table**: Vector forward + insert reverse oligos with exact positive band vs `NO_AMPLICON` negative controls.
- **Diagnostic Digests Table**: Top commercial enzymes / pairs scored for separating Correct Clone, Empty Vector, and Inverted Insert.
- **Synthetic Gel (`gel_lanes`)**: Ladder + Colony PCR lanes + top diagnostic digest lanes.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
