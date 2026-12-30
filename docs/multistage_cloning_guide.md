# NuklAIn Multi-Stage Cloning, Entry Vector & Oligo Strategy Guide

[Repository README](../README.md) · [Cloning Strategy Tool](../packages/core/src/nuklain/tools/cloning_strategy/README.md) · [Multi-Stage Entry Vector Wizard](../configs/wizards/multistage_entry_vector/README.md) · [SOE-PCR Wizard](../configs/wizards/soe_pcr/README.md) · [Gibson / HiFi Wizard](../configs/wizards/gibson_hifi/README.md)

---

## 1. Overview: Why Split Monolithic Assemblies into Two Stages?

When building one plasmid construct with a short tag or linker, **Direct 1-Stage** cloning (`gibson_hifi`, `soe_pcr`, or standard restriction/ligation) is almost always fastest and cheapest. However, bench success drops sharply and synthesis cost spikes when two physical bottlenecks appear:

1. **Oligo Synthesis Tier Jumps (`>60 nt`):** Appending a composite fusion tag (e.g., `(GGGGS)3` + `His6` + overlap = `85–110 nt`) to each ORF primer pushes oligos out of standard desalt synthesis (`<=60 nt`, `$0.25/nt`) into PAGE/HPLC-purified (`61–90 nt`, `$0.75/nt`) or Ultramer (`91–200 nt`, `$1.40/nt`) tiers, increasing primer cost 3x–5.6x and elevating 5'-truncation/indel rates during oligo synthesis.
2. **Combinatorial Family Size ($N \ge N^*$):** Cloning $N$ homologous or domain-swapped ORFs into the same tagged vector in 1 stage forces you to pay the chimeric tail penalty on every single variant.
3. **High Part Count or Repeats ($\ge 5$ parts or $\ge 16\text{ bp}$ shared identity):** One-pot Gibson/HiFi exonuclease chews back identical terminators, scar linkers, or homologous regions, causing mis-priming and truncated vector dropouts.

NuklAIn addresses all three failure modes with the `cloning_strategy` optimizer (`nkl strategy`), two-stage Type IIS Entry Vector automation (`multistage_entry_vector`), 2–8 part **SOE-PCR** (`soe_pcr`), upgraded 2–8 part **Gibson / HiFi** (`gibson_hifi`), and quantitative wet-lab bench protocols in `nuklain.history.protocol`.

---

## 2. Oligo Synthesis Tiers & Break-Even Formula ($N^*$)

### 2.1 Synthesis Tier Economics (`cloning_strategy`)

By default (`packages/core/src/nuklain/tools/cloning_strategy/schema.py`), `cloning_strategy` models four vendor length regimes:

| Synthesis Tier ID | Length Regime | Default Unit Cost | Primary Operational Impact |
| :--- | :--- | :--- | :--- |
| `desalt_<=60nt` | $\le 60\text{ nt}$ | `$0.25 / nt` | Standard desalt; next-day turnaround; low oligo indel rate |
| `page_61_90nt` | $61\text{–}90\text{ nt}$ | `$0.75 / nt` | 3x cost jump; PAGE/HPLC purification yield loss; secondary structure risk |
| `ultramer_91_200nt` | $91\text{–}200\text{ nt}$ | `$1.40 / nt` | 5.6x cost jump; longer lead time; higher screening needed for junction mutations |
| `gene_fragment_>200bp` | $> 200\text{ bp}$ | `$0.08 / bp` | dsDNA synthesis block instead of ssDNA oligo PCR tailing |

### 2.2 Break-Even Variant Count ($N^*$)

For a cloning campaign over $N$ variants comparing **Route A (`direct_1stage`)** against **Route B (`entry_vector_2stage`)**:

$$C_{\text{direct}}(N) = C_{\text{fixed, direct}} + N \cdot c_{\text{var, direct}}$$

$$C_{\text{entry}}(N) = C_{\text{fixed, entry}} + N \cdot c_{\text{var, entry}}$$

where:
- $C_{\text{fixed, direct}}$ covers one-time backbone linearization primers plus `direct_setup_reagent_usd` (`$18.00`).
- $C_{\text{fixed, entry}}$ covers constructing and sequence-verifying the reusable Stage 1 Entry Vector (`entry_stage1_reagent_qc_usd = $325.00` plus entry construction primers).
- $c_{\text{var, direct}}$ includes per-variant long chimeric insert primers plus `direct_per_variant_reagent_usd` (`$18.00`).
- $c_{\text{var, entry}}$ includes only short `<=35 nt` universal Type IIS primers (`20 nt` binding core + `15 nt` Type IIS clamp/recognition/overhang tail = `35 nt` desalt oligo) plus `entry_per_variant_reagent_usd` (`$16.00`).

Whenever $c_{\text{var, entry}} < c_{\text{var, direct}}$, the total cost break-even point $N^*$ is:

$$N^* = \left\lceil \frac{C_{\text{fixed, entry}} - C_{\text{fixed, direct}}}{c_{\text{var, direct}} - c_{\text{var, entry}}} \right\rceil$$

With default pricing and a `65 nt` chimeric insert tail (`85 nt` full primer pair in `page_61_90nt` tier vs `35 nt` in `desalt_<=60nt`):
- Direct 1-stage per-variant cost: $2 \times 85 \times \$0.75 + \$18.00 = \$145.50$ per variant.
- Entry vector Stage 2 per-variant cost: $2 \times 35 \times \$0.25 + \$16.00 = \$33.50$ per variant (saving `$112.00` per variant).
- Fixed investment delta: `entry_vector_2stage` pays ~$325` Stage 1 setup upfront $\implies$ **$N^* = 4$ variants**.
- Consequently: for **$N = 1\text{–}3$**, `direct_1stage` wins; once **$N \ge 4$**, `entry_vector_2stage` is both cheaper and uses cleaner desalt primers.

`cloning_strategy` reports both the full reagent+QC break-even (`breakeven_variants`) and the pure oligonucleotide break-even (`oligo_breakeven_variants`), plus a full `cost_curve` over `N = 1..max(12, 2*N)`.

---

## 3. Architecture of a Two-Stage Type IIS Entry Vector

```mermaid
flowchart LR
    Backbone["Backbone pSynReporter"] --> Stage1["Stage 1: Build Entry Vector"]
    Dropout["Dropout Marker (sfGFP or lacZ) + Baked Linker/Tag"] --> Stage1
    Stage1 --> EntryVec["Verified Entry Vector (Type IIS Sites + Dropout)"]
    EntryVec --> Stage2["Stage 2: One-Pot Type IIS Digest/Ligate (BsaI / SapI / BsmBI)"]
    ORFs["Variant ORFs amplified with <=35 nt Desalt Primers"] --> Stage2
    Stage2 --> Products["Final Tagged Constructs + Linked 2-Stage DAG Pedigree"]
```

### 3.1 Dropout Cassette Layout

The `multistage_entry_vector` wizard constructs an intermediate Entry Vector containing:
1. Optional **N-terminal tag and linker** (e.g., `His6` or `Strep_II` + `(GGGGS)3`) baked once into the Entry Vector backbone upstream of the left Type IIS overhang (verified once before cloning any ORFs).
2. Divergent Type IIS recognition sites oriented so that restriction digestion **excises both recognition sites cleanly** along with an internal visible dropout marker (`sfGFP` fluorescence loss in *E. coli* or `lacZ` blue-to-white screening).
3. Optional flanking **promoter and terminator parts** enclosing the recombined expression cassette cleanly in Stage 1.

### 3.2 Selecting Between `BsaI`, `SapI`, and `BsmBI`

| Enzyme | Recognition / Cut | Default Overhang (`left` / `right`) | Optimal Temp | When to Choose |
| :--- | :--- | :--- | :--- | :--- |
| `BsaI` | `GGTCTC (1/5)` (4 bp) | `AATG` / `GCTT` | `37 °C` | Default general-purpose MoClo / Golden Gate enzyme; wide ligase compatibility |
| `BsmBI` | `CGTCTC (1/5)` (4 bp) | `AATG` / `GCTT` | `55 °C` | Higher-temperature alternative when ORFs contain internal `BsaI` sites |
| `SapI` | `GCTCTTC (1/4)` (3 bp) | `ATG` / `GCT` | `37 °C` | Rare 7 bp cutter with 3 bp (single-codon) scarless overhangs for strict CDS frame continuity |

> [!TIP]
> Avoid using a Type IIS enzyme whose recognition motif appears internally inside your backbone or variant ORFs, or run Stage 2 as sequential digestion + heat-inactivation followed by ligation if needed.

### 3.3 When to Switch to `hierarchical_2stage`

When an individual construct requires **$\ge 5$ ordered fragments** in a single assembly or contains **shared repeats $\ge 16\text{ bp}$** (such as identical `(GGGGS)` linker repeats or tandem regulatory modules), `cloning_strategy` recommends **`hierarchical_2stage`**: assemble stable sub-modules (e.g., `Parts 1+2` and `Parts 3+4+5`) first as sequence-verified intermediate donors before combining them in Stage 2.

---

## 4. Two-Stage Provenance DAG & Quantitative Wet-Lab Protocols

Every construct generated by `multistage_entry_vector` preserves a complete multi-stage provenance Directed Acyclic Graph (DAG):

1. **Stage 1 Record (`{entry_name}`):** Records parent backbone and dropout/linker/tag construction as a `HistoryNode`, exported alongside Stage 2 constructs.
2. **Stage 2 Record (`{entry_name}_{orf_id}`):** Records its `HistoryNode` (`multistage_entry_vector` / `golden_gate`) carrying `AncestorRef` links back to the materialized **Stage 1 Entry Vector** and the amplified ORF.
3. Call `build_construct_pedigree(stage2_record)` and `compute_ancestor_provenance_spans(stage2_record)` to trace exact parent base coordinates across both stages.

### 4.1 Quantitative Wet-Lab Protocol Computations (`nuklain.history.protocol`)

Passing any single- or multi-stage `SequenceRecord` into `build_cloning_protocol` or `export_cloning_protocol` generates an executable bench protocol containing:

- **Polymerase-Specific Numeric Thermocycling:**
  - Nearest-neighbor template-binding $T_m$ plus polymerase offset loaded from `configs/cloning_standards/polymerases.toml` (e.g., `Q5`: `+3.0 °C` capped at `72.0 °C`; `Taq`: `-5.0 °C`; `Phusion`: `+3.0 °C`; DMSO adjustment of `-0.6 °C` per `% DMSO`).
  - Quantitative extension time `ceil(amplicon_kb * extension_sec_per_kb)` (`20.0 s/kb` for `Q5`, `60.0 s/kb` for `Taq`).
  - Step-level `thermocycler_program` blocks (`denature`, `anneal`, `extend`, `cycles`).
- **Circular Template `DpnI` Digestion Advisories:**
  - Whenever PCR uses a **circular plasmid template** (`SourceTopology == circular` or `ancestor.topology == "circular"`), the step emits an explicit `DpnI` advisory (`20 U DpnI` at `37 °C` for `15–60 min`) to destroy methylated parental plasmid background before transformation.
- **Enzyme-Specific Digest Temperatures & All Excised Bands:**
  - Every restriction enzyme pulls `opt_temp_c` and heat-inactivation parameters from REBASE/enzyme catalog metadata (e.g., `SmaI` at `25 °C`, `BsmBI` at `55 °C`, `EcoRI`/`BsaI` at `37 °C`), splitting incompatible temperatures into sequential digest phases and reporting **every excised band** (`excised_byproduct_bp`, e.g., excised `sfGFP` dropout cassette size).
- **Mass (`pmol -> ng`) & Optional Volume (`ng/uL -> uL`) Pipetting Tables:**
  - Computes DNA mass from length via $m\ (\text{ng}) = \text{pmol} \times \text{bp} \times 0.66$ (`backbone_ng` default `100 ng` at `1:1`, `1:2`, `1:3`, or `1:5` molar ratio). When `stock_concentrations_ng_ul` are supplied, computes exact microliter pipetting volumes (`volume_ul = mass_ng / stock_ng_ul`).
- **Agarose Gel % Recommendation & All Bands:**
  - Selects `0.8%` (large plasmids `>4 kb` or high dynamic range), `1.2%` (standard `500–4000 bp` digests/amplicons), or `1.8%` (small `<500 bp` products/excised linkers) with matching DNA ladder (`1kb_plus` or `100bp`) and lists all expected linear and excised bands.
- **Mandatory Wet-Lab Controls:**
  - Every generated cloning protocol explicitly includes all five standard controls: **`NTC` (No-Template Control)**, **`Uncut`**, **`Vector-Only`**, **`Parental (-)`**, and **`Positive (+)`**.

---

## 5. Practical CLI & Wizard Workflows (Synthetic Examples)

### 5.1 Comparing 2 vs 6 Synthetic Variants with `nkl strategy`

```bash
# Case 1 (N=2, 65 nt tail): Stage 1 setup exceeds per-variant savings -> direct_1stage
nkl strategy --vector pSynReporter.nkl --insert-paths sfGFP_var1.fa --insert-paths sfGFP_var2.fa \
  --n-variants 2 --tail-len-nt 65 --json

# Case 2 (N=6, 65 nt tail, (GGGGS)3 + His6 fusion): N >= N* (4) -> entry_vector_2stage
nkl strategy --vector pSynReporter.nkl --insert-length-bp 714 \
  --n-variants 6 --tail-len-nt 65 --linker-ids "(GGGGS)3" --tag-ids His6 \
  --entry-enzyme BsaI --vendor IDT --output-path oligos_entry.tsv --json
```

In Case 2:
- **Direct 1-Stage** produces `85 nt` chimeric insert primers (`page_61_90nt` tier) and triggers `synthesis_tier_jump_triggered = true`.
- **Entry Vector 2-Stage** keeps Stage 2 insert primers at `35 nt` (`desalt_<=60nt` tier), reports `breakeven_variants = 4`, and exports a ready-to-order vendor `.tsv` file (`Name`, `Sequence_5_to_3`, `Length_nt`, `Scale_nmol`, `Purification`, `5prime_Mod`, `Notes/Cost_Tier_Warning`).

### 5.2 Running the 4-Step `multistage_entry_vector` Wizard

```bash
nkl wizard run multistage_entry_vector \
  --inputs '{"vector": "pSynReporter.nkl", "insert": "orfA.fa", "inserts": ["orfB.fa", "orfC.fa"], "cloning_method": "BsaI_MoClo", "dropout_marker": "sfGFP", "linker_id": "(GGGGS)3", "tag_id": "His6", "planned_variants": 6, "chimeric_tail_nt": 65, "entry_vector_name": "pSyn_Entry", "product_name": "pSyn_ORF_A", "vendor": "IDT"}' \
  --out-dir ./build_entry
```

Outputs produced in `./build_entry` (and in UI Workbench Wizard Modals):
1. `constructs[0]` (`stage1_entry_vector`): **Stage 1 Entry Vector** (`pSyn_Entry`) with `BsaI` sites flanking `sfGFP` dropout + baked `His6`/`(GGGGS)3`.
2. `constructs[1]` (`stage2_recombined_construct`): **Stage 2 Recombined Construct** (`pSyn_ORF_A`) with `HistoryNode` pedigree linked to `pSyn_Entry`.
3. Tables: `strategy_comparison` (`Direct vs Entry Vector Cost & Break-Even`), `junction_translations` (`Stage 2 Junction Translations`, `in_frame_ok`), and `oligo_order_sheet` (`Stage 1 + Stage 2 Oligo Order Sheet`, with `<=35 nt` Stage 2 desalt primers).
4. Artifacts: `multistage_protocol` (2-stage quantitative bench protocol `.md`) and `oligos_tsv` (vendor oligo order sheet `.tsv`).

### 5.3 Multi-Part `soe_pcr` & Upgraded `gibson_hifi` (2–8 Parts)

- **`soe_pcr` Wizard (`4` steps):** Supply 2–8 ordered parts (with optional linkers from `configs/features/linkers_tags.toml` such as `(GGGGS)3`, `TEV`, `GSG`, `His6`). Calls the deterministic `soe_pcr` tool to design `2N` outer and chimeric overlap primers (`50–65 °C` overlap $T_m$), check CDS junction translation frames, build 2-stage SOE thermocycling conditions (`Stage 1` amplicon PCR + `Stage 2` overlap extension), simulate Stage 1 & Stage 2 gel lanes, and export vendor `.tsv` oligos.
- **`gibson_hifi` Wizard (`2–8` ordered parts):** Supports `part_1..part_8`, ordered `fragments`, or backwards-compatible `insert_records`, optional `(start:end)` coordinate sub-slicing via `part_intervals`, `50 °C` ssDNA hairpin screening (`max_ssdna_hairpin_dg = -4.0 kcal/mol`), `>=16 bp` junction/fragment repeat detection, NEB HiFi recommended incubation kinetics (`15 min` for 2–3 parts vs `60 min` for 4+ parts; `1:2` vs `1:1` molar ratio), and `.tsv` oligo export.

### 5.4 Using Fred (`nkl fred`) for Automated Multi-Stage Design

When driving NuklAIn through the Fred copilot (`nkl fred`), Fred selects `cloning_strategy`, `soe_pcr`, or the `multistage_entry_vector` / `gibson_hifi` wizards whenever a request involves `>= 4` variants, fusion linkers/tags pushing tails `>60 nt`, or `>= 5`-part assemblies, preserving single-transcript reproducibility and full DAG pedigree logs in `.nuklain/`.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
