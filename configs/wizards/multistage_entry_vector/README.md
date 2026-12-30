# Multi-Stage Entry Vector & Dropout Cloning Wizard (`multistage_entry_vector`)

## Purpose

Designs and executes a complete **2-Stage Entry Vector -> Type IIS Destination** workflow:

1. Evaluates **Direct 1-Stage** vs **2-Stage Entry Vector** vs **Hierarchical Sub-Assembly** via `cloning_strategy`, reporting exact oligo synthesis tier jumps (`>60 nt`) and variant break-even count $N^*$.
2. Constructs the **Stage 1 Entry Vector** carrying shared flanking tags/linkers (`His6`, `(GGGGS)3`, `TEV`, etc.), promoter/terminator parts, and an outward-facing `BsaI`/`BsmBI`/`SapI` `sfGFP` or `lacZ` visual dropout cassette.
3. Amplifies the initial insert with universal short `<=35 nt` Type IIS primers and executes Stage 2 Golden Gate recombination, emitting **both** constructs with linked `AncestorRef`/`HistoryNode` pedigree, junction translation verification, a 2-stage quantitative protocol, and a vendor-ready `.tsv` oligo order sheet.

## Settings (`settings.toml`)

- `cloning_method`: Type IIS destination strategy (`BsaI_MoClo`, `SapI`, `BsmBI`, `Gibson_to_Entry`).
- `polymerase`, `target_tm`: Amplification primer parameters.
- `min_fidelity`, `genetic_code`: Overhang fidelity gate and CDS translation table.

## Outputs

- **Constructs**: Both `stage1_entry_vector` and `stage2_recombined_construct` with linked 2-stage pedigree DAG.
- **Tables & Artifacts**: Cost/break-even comparison, junction translations, oligo order `.tsv`, and quantitative 2-stage bench protocol.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
