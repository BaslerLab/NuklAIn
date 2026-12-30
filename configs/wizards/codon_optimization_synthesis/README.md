# Codon Optimization & Synthesis Tiling Wizard (`codon_optimization_synthesis`)

## Purpose

Optimizes coding sequence codon usage for `ecoli_k12`, `s_cerevisiae`, or `human` with 100% amino-acid preservation while deterministically removing forbidden restriction sites (`BsaI`, `BsmBI`, `EcoRI`, `BamHI`, etc.) and suppressing homopolymers (`>= 6` bp), reporting Sharp & Li CAI and GC% improvements, and tiling long sequences into overlapping synthesis blocks.

## Workflow Steps

1. **Select CDS & Host Organism**: Choose the input CDS or construct and target expression host.
2. **Configure Domestication & Synthesis Tiling**: Set avoided restriction enzymes, max homopolymer threshold, max fragment length, and Gibson or scarless Golden Gate overlap adapters.

## Settings (`settings.toml`)

- `host_organism` (`ecoli_k12`, `s_cerevisiae`, `human`), `genetic_code`, `golden_gate_enzyme`.
- `max_homopolymer_bp` (`5` = suppresses `>= 6` bp runs), `max_tile_bp`, `tile_overlap_bp`.

## Outputs

- **Optimized Construct**: SequenceRecord updated cleanly via `seq_edit`.
- **Metrics Table**: Before/after length, CAI, GC%, avoided sites, homopolymers, and amino-acid identity.
- **Synthesis Tiles Table**: Overlapping DNA blocks ready for gene synthesis ordering and Gibson or Golden Gate assembly.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
