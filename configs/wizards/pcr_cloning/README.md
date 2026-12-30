# PCR & Restriction Cloning Wizard (`pcr_cloning`)

The **PCR Amplification & Directional Restriction Cloning Wizard** automates the end-to-end standard cloning workflow:
1. **Primer Design**: Generates forward and reverse primers with protective 5' clamps, restriction enzyme recognition sites, and reading-frame preservation.
2. **PCR Simulation**: Simulates high-fidelity amplification (Q5/Phusion) producing the insert amplicon.
3. **Double Digestion**: Cleaves the destination vector backbone and insert amplicon with selected REBASE restriction enzymes.
4. **Directional Ligation**: Joins the sticky ends, tracking phosphodiester bond formation and origin orientation.
5. **UI Workbench Display**: Loads the cloned recombinant construct directly into the active workbench tabs and Circular/Linear Map viewers.
6. **Artifact Generation**: Outputs ready-to-order IDT/Eurofins Oligo TSV files and bench protocols.

## Canonical Call via `wizard_run`

```json
{
  "wizard_id": "pcr_cloning",
  "action": "run",
  "inputs": {
    "vector": "pET15b",
    "insert_template": "pBAD24_Hcp2_only.dna",
    "fwd_enzyme": "NdeI",
    "rev_enzyme": "BamHI",
    "product_name": "pET15b_Hcp2",
    "open_in_ui": true
  }
}
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
