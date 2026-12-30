# Gibson / HiFi Assembly Wizard (`gibson_hifi`)

## Purpose

Computes multi-fragment Gibson / NEBuilder HiFi assembly across **2 to 8 ordered DNA fragments** (supporting whole constructs, sub-intervals `id[start:end]`, feature extractions `id@feature`, reverse-complement orientations `~id`, `insert_records`, and bridged ssDNA overlaps). Evaluates overlap length, SantaLucia/Owczarzy melting temperature (`overlap_tm_c`), 50 °C chewed-back ssDNA overhang hairpin folding (`max_ssdna_hairpin_dg = -4.0 kcal/mol`), `>=16 bp` homologous repeat collisions, NEB 2–3 vs 4–8 fragment reaction kinetics, overhang amplification primers, and junction reading-frame continuity.

## Settings (`settings.toml`)

- `min_overlap_bp` / `max_overlap_bp`: Allowed homology overlap bounds.
- `overlap_tm_c`: Minimum recommended junction overlap Tm before warning.
- `target_tm`, `polymerase`: Amplification primer parameters.
- `max_ssdna_hairpin_dg`: Minimum acceptable 50 °C ssDNA junction hairpin ΔG (`-4.0 kcal/mol`).
- `repeat_check_bp`: Shared repeat length (`16 bp`) screened against homologous recombination deletions.

## Outputs

- **Construct**: Circular or linear assembled `SequenceRecord`.
- **Tables**: Junction overlap/hairpin QC, overhang PCR primers, and NEBuilder HiFi reaction kinetics.
- **CSV/TSV**: Vendor-ready oligonucleotide order sheet flagging primers `>60 nt`.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
