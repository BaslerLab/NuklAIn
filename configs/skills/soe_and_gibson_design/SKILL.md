---
name: soe_and_gibson_design
description: Design 2-8 fragment SOE-PCR fusions and NEBuilder HiFi / Gibson assemblies with linker guardrails and 50 C hairpin QC.
triggers: [soe, soe-pcr, overlap extension, gibson, hifi, nebuilder, fusion, linker, multi-fragment]
---

# SOE-PCR & Multi-Fragment Gibson Assembly Playbook

## When to Use `soe_pcr` vs `gibson`

1. **Choose `soe_pcr`** when seamlessly splicing **2–8 PCR fragments** (domain deletions, scarless junctions, linker-mediated protein fusions) without needing a pre-linearized vector in the same step, or when you want explicit Stage 1 amplicon + Stage 2 overlap-extension thermocycler tables.
2. **Choose `gibson`** (or `wizard_run` -> `gibson_hifi`) when assembling **2–8 dsDNA fragments or bridged ssDNA oligos / gBlocks** directly into a linearized plasmid backbone at `50 °C`.
3. **Check Variant Scale (`>= 3` variants or `> 60 nt` tails):** Call `load_skill("multistage_cloning")` and run `cloning_strategy` before ordering long Ultramer primers.

## Execution Rules

- **Verify Linkers & Reading Frame:** Use curated linkers/protease sites/tags from `configs/features/linkers_tags.toml` (`GGGGS`, `(GGGGS)3`, `EAAAK2`, `GSG`, `TEV`, `HRV_3C`, `Factor_Xa`, `His6`, `Strep_II`, `3xFLAG`, `sfGFP`). Verify whether an upstream CDS requires stop-codon stripping before a C-terminal tag or linker.
- **Thermodynamic & Homology Guardrails:**
  - Target junction overlap `Tm` around `60 °C` (`18–36 bp` for SOE-PCR; `20 bp` for 2–3 Gibson parts; `25–40 bp` for 4–8 Gibson parts).
  - Inspect ssDNA overhang folding at `50 °C`: reject or redesign junctions with stable overhang hairpins (`ΔG < -4.0 kcal/mol`) that block annealed strand invasion.
  - Screen against internal homologous repeats `>= 16 bp` and 2N cross-dimers (`min_dimer_dg >= -6.0 kcal/mol`).
- **Kinetics & Ratios:**
  - `2–3` fragments: `15 min` at `50 °C`, `1:2` vector:insert molar ratio.
  - `4–8` fragments: `60 min` at `50 °C`, `1:1` equimolar ratio.
- **Post-Assembly Verification:** Always run `seq_inspect(action="verify_construct")` on the assembled product to check CDS start/stop integrity, frame preservation, and forbidden internal Type IIS sites.

## Canonical Call Examples

- `soe_pcr({"fragments": [{"record": "part_a", "linker_id": "GGGGS", "strip_stop_codon": true}, {"record": "part_b"}], "product_id": "fusion_a_b"})`
- `gibson({"fragments": [{"record": "vec_lin"}, {"record": "insert_pcr"}], "product_id": "gibson_clone"})`

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
