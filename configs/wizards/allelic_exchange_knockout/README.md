# Allelic Exchange Knockout & Screening Wizard (`allelic_exchange_knockout`)

## Purpose

Automates clean scarless bacterial gene deletion design across single (`pilot_one`) or batched (`batch_scale`) loci: extracts upstream/downstream homology arms, checks overlapping neighboring ORFs, designs `UF`/`UR`/`DF`/`DR` Gibson/SOE assembly primers for a suicide vector, and designs outer chromosomal flanking screening primers predicting `WT bp` vs `Knockout bp` PCR bands.

## Workflow Steps

1. **Select Genome, Genes & Suicide Vector**: Choose genome construct, target gene IDs/globs or `start..end` locus span, and suicide backbone.
2. **Configure Homology Arms & Scaling**: Set `arm_length_bp`, optional N/C-terminal codon preservation (`preserve_start_codons` / `preserve_stop_codons`), `pilot_target`, and plate export.

## Settings (`settings.toml`)

- `arm_length_bp`, `gibson_overlap_bp`, `outer_flank_offset_bp`, `min_neighbor_clearance_bp`.
- `polymerase`, `target_tm`, `min_primer_len`, `max_primer_len`, `gel_percent`, `ladder`.

## Outputs

- **Suicide Knockout Plasmids (`pKO_<gene>`)**: Circular assembled knockout constructs.
- **Primers & Screening Tables**: `UF`/`UR`/`DF`/`DR` assembly primers + outer `Screen_F`/`Screen_R` primers with `WT bp` vs `Knockout bp` bands and neighbor boundary notes.
- **Virtual Gel**: Agarose comparison of `WT` vs `KO` screening PCR bands.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
