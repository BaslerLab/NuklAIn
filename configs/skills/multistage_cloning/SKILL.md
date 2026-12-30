---
name: multistage_cloning
description: Compare 1-stage direct cloning vs 2-stage Type IIS Entry Vector architectures using oligo synthesis tiers and break-even N*.
triggers: [entry vector, multistage, multi-stage, variant, library, sweep, ultramer, cost, cloning_strategy]
---

# Multi-Stage Entry Vector & Cost Break-Even Playbook

## Decision Thresholds

Trigger **`cloning_strategy`** whenever a user plans:
- Chimeric primers **`> 60 nt`** (crossing from cheap `$0.25/nt` standard desalt into `$0.75/nt` PAGE or `$1.40/nt` Ultramer synthesis tiers), OR
- **`>= 3` construct variants** sharing a destination backbone, tag, promoter, or linker (`n_variants >= 3`), OR
- **`5–8+` fragment assemblies** or repetitive/toxic inserts where hierarchical sub-assembly avoids recombination/failure risk.

## Execution Workflow

1. **Run `cloning_strategy`** with the destination vector handle, insert part(s), optional `linker_id`/`tag_id`, and planned `n_variants`:
   - **Route A (Direct 1-Stage Gibson / SOE-PCR / RE):** Fast for `1–2` constructs, penalizes repeated long `>60 nt` overhang primers across variants.
   - **Route B (2-Stage Reusable Entry Vector -> `BsaI` / `SapI` Dropout Destination):** Builds one universal Entry Vector carrying promoter/tag/linker elements + `lacZ`/`sfGFP` dropout cassette once, reducing every subsequent variant to short `<= 35 nt` desalt primers.
   - **Route C (Hierarchical 2-Stage Sub-Assembly):** Splits 5–8+ fragment or repeat-prone builds into clean 3–4 fragment intermediates.
2. **Present the Quantitative Trade-off:** Always report `breakeven_variants` ($N^*$), oligo length tier warnings (`> 60 nt`), bench step count, and total cost comparison across routes before mutating workspace constructs.
3. **Execute When Confirmed:** Launch `wizard_run` (`wizard_id="multistage_entry_vector"`) or construct Stage 1 Entry Vector + Stage 2 Recombined Construct preserving full multi-parent `AncestorRef`/`HistoryNode` pedigree and export the 2-stage protocol + vendor Oligo Order `.tsv`.

## Canonical Call Examples

- `cloning_strategy({"vector": "pBAD24", "inserts": ["gene_a"], "tag_ids": ["His6"], "n_variants": 8, "entry_enzyme": "BsaI"})`

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
