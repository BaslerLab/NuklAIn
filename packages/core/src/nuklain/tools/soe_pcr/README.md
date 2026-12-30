# `soe_pcr` — Splicing by Overlap Extension PCR (2–8 Fragments)

---

## 1. Purpose & Scope

`soe_pcr` (`nkl soe-pcr`) designs chimeric junction overlap primers and simulates two-stage Splicing by Overlap Extension PCR (SOE-PCR) across **2 to 8 DNA fragments**. It supports extracting coordinate intervals `[start, end)` on either `+1` or `-1` strands, inserting curated in-frame linkers, protease sites, or epitope tags from `configs/features/linkers_tags.toml` (`linker_id`) or raw spacers (`spacer_seq`), verifying reading frames across fused CDS junctions, simulating Stage 1 individual amplicons and Stage 2 full-length splicing, predicting agarose gel lanes, and exporting vendor-ready oligo order sheets.

---

## 2. Scientific Basis

SOE-PCR replaces restriction sites with $18\text{–}36\text{ bp}$ complementary duplex overlaps engineered onto internal primer tails $(R_k, F_{k+1})$:

1. **Junction overlap optimization**: Overlaps centered across each junction (and any embedded linker DNA) are scanned across $[\text{min\_overlap\_bp}, \text{max\_overlap\_bp}]$ to match $\text{target\_overlap\_tm}$ ($60.0\,^\circ\text{C} \pm 2.5\,^\circ\text{C}$) while avoiding intramolecular hairpins and self-complementary palindromes.
2. **$2N$-primer cross-dimer QC**: Every non-partner primer pair is evaluated via Primer3 Thal `calc_heterodimer`, while complementary junction partners $(R_k, F_{k+1})$ are checked for $3'$-end mispriming (`calc_end_stability`).
3. **Two-stage amplification**: Stage 1 amplifies individual tailed amplicons with polymerase-calibrated $T_a$; Stage 2 performs primerless overlap extension followed by outer-primer ($F_1 + R_N$) full-length amplification.

---

## 3. Settings Reference

| Setting | Type | Default | Description |
| --- | --- | --- | --- |
| `polymerase` | `str` | `"Q5"` | Polymerase preset from `configs/cloning_standards/polymerases.toml`. |
| `target_tm` | `float` | `60.0` | Target template-annealing core $T_m$ ($^\circ\text{C}$). |
| `target_overlap_tm` | `float` | `60.0` | Target junction overlap $T_m$ ($^\circ\text{C}$). |
| `min_overlap_bp` / `max_overlap_bp` | `int` | `18` / `36` | Allowed overlap duplex length window (bp). |
| `min_dimer_dg` | `float` | `-6.0` | Minimum allowed $2N$ cross-dimer $\Delta G$ (kcal/mol). |
| `dmso_pct` | `float` | `0.0` | DMSO concentration (% v/v, $-0.6\,^\circ\text{C}/\%$). |
| `phosphorylate_primers` | `bool` | `false` | Whether primers carry $5'$-phosphate (default $5'$-OH). |
| `check_frame` | `bool` | `true` | Verify CDS reading frames across fused junctions. |

---

## 4. Runnable Examples

```python
from pathlib import Path
from nuklain.model import Feature, SequenceRecord
from nuklain.registry.spec import ActionContext
from nuklain.tools.soe_pcr import InputModel, SettingsModel, SoeFragmentSpec, execute

frag1 = SequenceRecord.from_sequence(
    "ATG" + "GCTGAACAG" * 10,
    id="partA",
    topology="linear",
    features=[Feature(id="cdsA", start=0, end=93, strand=1, type="CDS", label="partA")],
)
frag2 = SequenceRecord.from_sequence(
    "GTCACC" * 12 + "TAA",
    id="partB",
    topology="linear",
    features=[Feature(id="cdsB", start=0, end=75, strand=1, type="CDS", label="partB")],
)
res = execute(
    InputModel(
        fragments=[
            SoeFragmentSpec(record=frag1, linker_id="GGGGS3"),
            SoeFragmentSpec(record=frag2),
        ]
    ),
    SettingsModel(polymerase="Q5"),
    ActionContext(workspace_root=Path(".")),
)
assert res.frame_check_passed
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
