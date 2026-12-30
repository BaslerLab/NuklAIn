# `enzyme_info` — Authoritative REBASE Restriction Enzyme Intelligence

---

## 1. Purpose & Scope

`enzyme_info` (`nkl enzyme-info`) exposes NuklAIn's merged commercial REBASE database combining Biopython `Bio.Restriction.CommOnly` (~623 commercially available Type II and Type IIS enzymes) with curated wet-lab metadata from `configs/enzymes/rebase_commercial.toml` (`min_5prime_flank_bp`, `recommended_clamp_seq`, rCutSmart buffer activity, heat inactivation, Dam/Dcm/CpG methylation sensitivity, compatible cohesive ends, and isoschizomers).

- **Zero-hallucination reference**: Never guess recognition sites, cut offsets, or compatible overhangs from memory—query `enzyme_info`.
- **Seven deterministic actions**: `lookup`, `search_motif`, `compatible_ends`, `isoschizomers`, `non_cutters`, `unique_cutters`, and `flank_check`.

---

## 2. Scientific Basis

Every entry in `enzyme_info` merges REBASE Type II/IIS cleavage offsets ($\text{cut}_{\text{top}}$, $\text{cut}_{\text{bottom}}$ relative to the $5' \to 3'$ recognition motif) with empirical cleavage efficiency near linear DNA termini (`min_5prime_flank_bp`), methylation blocking (`Dam` `GATC`, `Dcm` `CCWGG`, `CpG` `CG`), and sticky-end scar checking:

- **Compatible-end hybrid scar test**: Given enzyme $A$ and partner $B$ producing identical cohesive polarity and sequence, `compatible_ends` constructs the ligated junction scar and evaluates whether it remains cleavable by $A$, $B$, or neither (e.g., `BamHI` + `BglII` $\to$ `GGATCT`, resistant to both enzymes).
- **Terminal flanking cleavage rules**: Linear amplicons bearing sites within $<\text{min\_5prime\_flank\_bp}$ of a free DNA end suffer severe cleavage loss (e.g., `NdeI` requires $\ge 7\text{ bp}$); `flank_check` verifies clearance and returns low-dimer `recommended_clamp_seq` primers.

---

## 3. Settings Reference

| Setting | Type | Default | Description |
| --- | --- | --- | --- |
| `preset` | `"all" \| "common" \| "unique" \| "six_cutters" \| "type_iis"` | `"all"` | Catalog subset filter for browsing and screening. |
| `common_only` | `bool` | `false` | Restrict `search_motif`, `non_cutters`, and `unique_cutters` to curated common enzymes. |
| `methylation_state` | `dict[str, bool]` | `{"dam": true, "dcm": true, "cpg": false}` | Host methylation profile applied during cutter scans. |
| `include_blunt_in_compatible` | `bool` | `false` | Include all blunt-end partners when querying a blunt cutter. |
| `max_results` | `int` | `100` | Maximum records returned per query (`1..1000`). |

---

## 4. Runnable Examples

```bash
nkl enzyme-info --action lookup --enzyme NdeI --json
nkl enzyme-info --action compatible_ends --enzyme BamHI --json
```

```python
from pathlib import Path
from nuklain.registry.spec import ActionContext
from nuklain.tools.enzyme_info import InputModel, SettingsModel, execute

res = execute(
    InputModel(action="compatible_ends", enzyme="BamHI"),
    SettingsModel(),
    ActionContext(workspace_root=Path(".")),
)
assert any(m.enzyme == "BglII" and m.destroys_query_site for m in res.compatible_matches)
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
