---
name: restriction_end_hacks
description: Zero-hallucination REBASE lookups, 5'-OH PCR phosphorylation rules, Dam/Dcm/CpG bypasses, compatible-end scars, and 5' clamps.
triggers: [enzyme, restriction, digest, ligation, rsap, pnk, dpni, compatible, isoschizomer, dam, dcm, overhang, clamp]
---

# Restriction End Physics, Compatible Scars & Bench Hacks

## Zero-Hallucination REBASE Rule

- **NEVER recall or guess** recognition sequences, cut offsets, buffer percentages, methylation blocks, or heat-inactivation temperatures from memory.
- **ALWAYS** query `enzyme_info` (`lookup`, `search_motif`, `compatible_ends`, `isoschizomers`, `non_cutters`, `unique_cutters`, `flank_check`) or `digest`.

## Critical Wet-Lab Physics & Bench Hacks

1. **5'-OH Synthetic PCR Amplicons vs rSAP/CIP Vectors:**
   - Unmodified PCR primers synthesize with **5'-OH**, not 5'-P (`phosphorylate_primers=False`).
   - Ligations between an **unphosphorylated PCR product** and a **dephosphorylated (rSAP/CIP) vector** fail because neither end carries a 5'-phosphate for T4 DNA Ligase.
   - **Fixes:** (a) Digest flanking primer restriction sites to expose 5'-P sticky/blunt ends, (b) treat PCR product or primers with **T4 PNK**, or (c) leave one partner 5'-phosphorylated.
2. **NEB 5'-Flanking Base Clamps:**
   - Many enzymes cut poorly (`< 10%` efficiency) near linear DNA ends (e.g., `NdeI` requires `>= 6–8 bp` 5' flank).
   - Always check `enzyme_info(action="flank_check")` on linear fragments and use `primer_design` with `fwd_enzyme`/`rev_enzyme` to auto-prepend `recommended_clamp_seq`.
3. **Compatible Cohesive-End Scars & Parental `DpnI`:**
   - Use `enzyme_info(action="compatible_ends")` for cohesive-end swaps (e.g., `BamHI` `G↓GATCC` + `BglII` `A↓GATCT` form a `GGATCT` hybrid scar resistant to both enzymes, enabling directional selection!).
   - When cloning from Dam+ plasmid PCR templates, add **`DpnI`** (`37 °C`) to selectively digest methylated parental plasmid DNA while leaving unmethylated PCR amplicons intact.
   - Use `enzyme_info(action="isoschizomers")` to swap Dam/Dcm-blocked cutters (e.g., `MboI` vs Dam-insensitive `Sau3AI` or heat-inactivatable alternatives).

## Canonical Call Examples

- `enzyme_info({"action": "lookup", "enzymes": ["EcoRI", "HindIII"]})`
- `enzyme_info({"action": "flank_check", "enzymes": ["NdeI", "XhoI"], "flank_bp": 4})`

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
