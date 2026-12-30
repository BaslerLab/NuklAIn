# Multi-Stage Cloning Strategy & Break-Even Optimizer (`cloning_strategy`)

## 1. Purpose & Scope

The `cloning_strategy` tool (`nkl strategy`) evaluates whether a planned cloning campaign should be executed via:

1. **Route A — Direct 1-Stage Assembly (`direct_1stage`)**: Single-step Gibson/HiFi, SOE-PCR, or restriction-ligation directly into the destination vector.
2. **Route B — 2-Stage Reusable Type IIS Entry Vector (`entry_vector_2stage`)**: Build and sequence-verify one reusable Entry Vector carrying shared promoters, tags, linkers, and a visual `sfGFP`/`lacZ` Type IIS (`BsaI`/`BsmBI`/`SapI`) dropout cassette once, then insert each variant with short `<=35 nt` standard-desalt primers.
3. **Route C — Hierarchical 2-Stage Sub-Assembly (`hierarchical_2stage`)**: Split `>=5`-part, repeat-rich, or potentially toxic assemblies into two verified `<=4`-fragment intermediate blocks prior to final destination integration.

`cloning_strategy` models realistic oligonucleotide synthesis tier jumps (`<=60 nt` desalt vs `61-90 nt` PAGE vs `91-200 nt` Ultramer vs `>200 bp` dsDNA gene fragments), exact variant break-even counts $N^*$, total cost curves, failure risk factors, and vendor-ready `.tsv`/`.csv` oligo order sheets without requiring any external lab freezer inventory database.

## 2. Scientific Basis & Cost Equations

1. **Oligonucleotide Synthesis Tier Step Function**:
   Each primer of length $L$ nucleotides is assigned to a synthesis tier $T(L)$:
   - $L \le 60\text{ nt}$: Standard desalt (`$0.25/nt`)
   - $61 \le L \le 90\text{ nt}$: PAGE/HPLC purified (`$0.75/nt`)
   - $91 \le L \le 200\text{ nt}$: Ultramer (`$1.40/nt`)
   - $L > 200\text{ nt}$: Synthetic dsDNA gene fragment (`$0.08/bp`)
2. **Total Cost & Break-Even Variant Count ($N^*$)**:
   For fixed setup cost $F_r$ and per-variant marginal cost $V_r$ of route $r$ across $N$ variants:
   $$C_r(N) = F_r + N \cdot V_r, \qquad N^* = \left\lceil \frac{F_B - F_A}{V_A - V_B} \right\rceil \quad (\text{when } V_A > V_B).$$
   When chimeric 1-stage primers cross `>60 nt` (e.g. `85 nt` overhang + linker + tag tails), $V_A$ jumps from desalt pricing to PAGE/Ultramer pricing, making a reusable Type IIS Entry Vector ($V_B$ using `<=35 nt` universal overhangs) strictly cheaper once $N \ge N^*$.
3. **Homologous Repeat & Complexity Risk**:
   Detects shared k-mers $\ge 16\text{ bp}$ (Gibson exonuclease deletion risk) and multi-fragment combinatorial drop-off (`>=5` parts), flagging when 2-stage hierarchical or Entry Vector cloning substantially improves colony accuracy.

## 3. Settings Reference

| Setting | Type | Default | Description |
| --- | --- | --- | --- |
| `desalt_max_nt` | `int` | `60` | Maximum oligo length eligible for standard desalt synthesis. |
| `page_max_nt` | `int` | `90` | Maximum oligo length for PAGE/purified pricing tier. |
| `ultramer_max_nt` | `int` | `200` | Maximum ssDNA oligo length before dsDNA gene fragment tier. |
| `desalt_cost_per_nt` | `float` | `0.25` | Price per nucleotide (USD) for standard desalt oligos. |
| `page_cost_per_nt` | `float` | `0.75` | Price per nucleotide (USD) for PAGE/purified oligos (`61-90 nt`). |
| `ultramer_cost_per_nt` | `float` | `1.40` | Price per nucleotide (USD) for Ultramer oligos (`91-200 nt`). |
| `gene_fragment_cost_per_bp` | `float` | `0.08` | Price per bp (USD) for synthetic dsDNA fragments (`>200 bp`). |
| `entry_stage1_reagent_qc_usd` | `float` | `325.0` | One-time Stage 1 Entry Vector cloning, miniprep, and sequencing QC cost. |
| `entry_universal_tail_nt` | `int` | `15` | Type IIS 5' clamp + site + spacer + overhang tail length (nt) for Stage 2 primers. |
| `repeat_check_min_bp` | `int` | `16` | Minimum shared repeat length (bp) flagged for deletion risk. |
| `max_direct_parts_before_hierarchical` | `int` | `5` | Part count threshold favoring 2-stage hierarchical assembly. |

## 4. Runnable Examples

Compare Direct 1-Stage (`85 nt` chimeric primers) vs a 2-Stage `BsaI` Entry Vector across `6` variants via CLI:

```bash
nkl strategy \
  --vector-length-bp 4200 \
  --insert-length-bp 720 \
  --tail-len-nt 65 \
  --n-variants 6 \
  --entry-enzyme BsaI \
  --vendor IDT \
  --output-path strategy_oligos.tsv
```

Evaluate break-even variant count in Python:

```python
from pathlib import Path
from nuklain.registry.spec import ActionContext
from nuklain.tools.cloning_strategy import InputModel, SettingsModel, execute

res_small = execute(
    InputModel(tail_len_nt=65, n_variants=2, entry_enzyme="BsaI"),
    SettingsModel(),
    ActionContext(workspace_root=Path(".")),
)
assert res_small.recommended_route == "direct_1stage"

res_series = execute(
    InputModel(tail_len_nt=65, n_variants=5, entry_enzyme="BsaI"),
    SettingsModel(),
    ActionContext(workspace_root=Path(".")),
)
assert res_series.recommended_route == "entry_vector_2stage"
assert res_series.breakeven_variants is not None and res_series.breakeven_variants <= 4
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
