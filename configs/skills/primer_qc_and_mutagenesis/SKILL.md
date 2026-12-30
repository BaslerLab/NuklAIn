---
name: primer_qc_and_mutagenesis
description: Primer Design v2 (off-target screen, 3' dG, primer3_core, check_pool), PCR Tm/Ta/DMSO rules, and silent SDM watermarks.
triggers: [primer, tm, ta, dmso, mutagenesis, sdm, quikchange, off-target, hairpin, dimer, check_pool, silent_site, domesticate]
---

# Primer QC, PCR `Tm`/`Ta` & Mutagenesis Playbook

## Primer Design v2 (`primer_design`)

- **Select Engine:** Use `"nuklain_thal"` (default) for exact fixed-junction cloning/SDM/clamping, or `"primer3_core"` for unconstrained flanking primer optimization.
- **Off-Target & 3' Stability Screening:**
  - Always pass `background_construct_ids` when host/plasmid mispriming is possible; reject candidates with secondary 3'-anchored matches.
  - Enforce 3'-pentamer `end_stability_dg` within `[-9.5, -5.0] kcal/mol` and screen chimeric overhang tails (`tail_len > 0`) for 3'-end snapback hairpins (`full_hairpin_tm`).
- **Restriction Clamps & Multiplex QC:**
  - Pass `fwd_enzyme`/`rev_enzyme` to auto-prepend exact recognition site + `recommended_clamp_seq` (with `in_frame=True` when coding fusion frame matters).
  - Run `primer_design(mode="check_pool")` across `2..32` primers before multiplex PCR or SOE-PCR to detect cross-dimers (`ΔG < -6.0 kcal/mol`).
  - Export vendor order sheets (`.tsv`/`.csv`) for IDT, Eurofins, Microsynth, or Twist; highlight any oligo `> 60 nt`.

## PCR `Tm` / `Ta` & Mutagenesis Rules

- **Polymerase Annealing Rules (`pcr`):**
  - `Q5` / `Phusion`: `min(fwd_tm, rev_tm) + 3 °C` (capped at `72 °C`), adjusted by `-0.6 °C / % DMSO`.
  - `Taq`: `min(fwd_tm, rev_tm) - 5 °C` (`adds_3prime_a=True`).
  - Keep `|fwd_tm - rev_tm| <= 5 °C`. Never leave `annealing_temp_c` mismatched beyond `tm_tolerance_c`.
- **Site-Directed Mutagenesis & Silent Watermarks:**
  - Prefer **Q5 back-to-back** (non-overlapping 5' ends, requires T4 PNK/KLD phosphorylation or `phosphorylate_primers=True`) over overlapping QuikChange for large deletions/insertions.
  - Use **`seq_edit(operation="silent_site")`** to silently domesticate internal `BsaI`/`BsmBI`/`BamHI`/`EcoRI` sites inside CDS features or introduce/remove diagnostic restriction watermarks within 1–2 nt without altering translated amino acids.

## Canonical Call Examples

- `primer_design({"construct_id": "active", "target_start": 100, "target_end": 820, "fwd_enzyme": "EcoRI", "rev_enzyme": "HindIII", "simulate_pcr": true})`
- `seq_edit({"construct_id": "active", "operation": "silent_site", "enzyme": "BsaI", "site_action": "domesticate"})`

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
