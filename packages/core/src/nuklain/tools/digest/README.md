# `digest` — Restriction Endonuclease Digestion & Virtual Gel Simulation

---

## 1. Purpose & Scope

The `digest` tool performs deterministic, REBASE-aligned in silico Type II and Type IIS restriction digestion on linear and circular DNA molecules (`SequenceRecord`, sequence file via `input_path`, or raw `sequence`), tracks host Dam/Dcm/CpG methylation blocking and `DpnI` Dam-dependent cleavage, computes agarose gel electrophoretic mobilities, and materializes every digested fragment as an independent linear `SequenceRecord` carrying full terminal overhang metadata (`left_end`, `right_end`) and `HistoryNode(tool="digest", ...)` DAG provenance.

- **Catalog support**: Merges Biopython's full `Bio.Restriction.CommOnly` database (~623 commercial restriction enzymes via `get_merged_rebase_catalog(preset=...)`) with curated NEB/REBASE metadata in `configs/enzymes/rebase_commercial.toml` (62 commercial Type II & Type IIS enzymes, including `min_5prime_flank_bp`, `recommended_clamp_seq`, rCutSmart % activity, compatible cohesive partners, and star-activity notes), `configs/enzymes/lab_freezer_sample.toml`, custom workspace TOML overrides, `"all"`, or inline `Name:SITE:cut_top:cut_bottom` specifications.
- **Circular topology invariance & linear 5'-flank QC**: Scans origin-spanning recognition sites seamlessly on both `+1` and `-1` strands without duplicating palindromic sites, warns when a cleavage site on a linear amplicon sits closer than `min_5prime_flank_bp` to a physical DNA end, and resolves inherited `left_end`/`right_end` overhangs from `digest`, `pcr`, and `soe_pcr` history nodes.
- **Diagnostic Digest Mode**: Supports `action="suggest_diagnostic"` to rank single/double enzyme digests that separate plasmids by band separation ratio and gel window `[desired_min_band_bp, desired_max_band_bp]`.
- **Downstream compatibility**: Writes terminal overhang metadata (`__nkl_left_end`, `__nkl_right_end` features) onto every fragment `SequenceRecord` and returns `DigestFragment` models plus `gel_lanes` JSON ready for `ligation` and `render_figure(view_mode="gel")`.

---

## 2. Scientific Basis & Equations

### 2.1 Strand-Aware IUPAC Recognition & Phosphodiester Cut Coordinates

Each enzyme specifies an IUPAC recognition motif $S$ of length $L$, top-strand cut offset $\text{cut}_{\text{top}}$ relative to site start, and bottom-strand cut offset $\text{cut}_{\text{bottom}}$ in top-strand coordinates (extending outside $[0, L)$ for Type IIS enzymes such as `BsaI` `GGTCTC` with $\text{cut}_{\text{top}} = 7, \text{cut}_{\text{bottom}} = 11$).

- **Top strand (`+1`)** match starting at $p$:

$$\text{top\_cut} = (p + \text{cut}_{\text{top}}) \bmod N, \qquad \text{bot\_cut} = (p + \text{cut}_{\text{bottom}}) \bmod N$$

- **Bottom strand (`-1`)** match of reverse-complement $\overline{S}$ starting at $p$ (skipped when $S$ is palindromic to prevent duplicate cleavage events):

$$\text{top\_cut} = (p + L - \text{cut}_{\text{bottom}}) \bmod N, \qquad \text{bot\_cut} = (p + L - \text{cut}_{\text{top}}) \bmod N$$

### 2.2 Terminal Overhang Geometry & Polarity

On every cut between $\text{top\_cut}$ and $\text{bot\_cut}$, `TerminalEnd.overhang_seq` always stores the $5' \to 3'$ sequence of the protruding single strand:

- **5' overhang** ($\text{cut}_{\text{top}} < \text{cut}_{\text{bottom}}$ on `+1`): let $O = \text{seq}[\text{top\_cut} : \text{bot\_cut}]$. The upstream fragment's `right_end` carries $\text{rc}(O)$ (`5prime`), and the downstream fragment's `left_end` carries $O$ (`5prime`).
- **3' overhang** ($\text{cut}_{\text{top}} > \text{cut}_{\text{bottom}}$ on `+1`): let $O = \text{seq}[\text{bot\_cut} : \text{top\_cut}]$. The upstream fragment's `right_end` carries $O$ (`3prime`), and the downstream fragment's `left_end` carries $\text{rc}(O)$ (`3prime`).
- **Blunt** ($\text{cut}_{\text{top}} = \text{cut}_{\text{bottom}}$): both ends carry empty `overhang_seq = ""` (`blunt`).

Two terminal ends $A$ and $B$ anneal cleanly iff $A.\text{overhang\_type} = B.\text{overhang\_type}$ and $A.\text{overhang\_seq} = \text{rc}(B.\text{overhang\_seq})$ (or both are `blunt`).

### 2.3 Dam, Dcm & CpG Methylation Rules

- **Dam** methylates $N^6$-adenine in palindromic `GATC` sites (`A` at offsets $+1$ on `+1` strand and $+2$ on `-1` strand).
- **Dcm** methylates $C^5$-cytosine at internal cytosines in `CCWGG` ($W \in \{A, T\}$, offsets $+1$ and $+3$).
- **CpG** methylates $C^5$-cytosine at `CG` dinucleotides (offsets $0$ and $+1$).

A site is marked blocked in `OutputModel.blocked_sites` whenever an active methylated position falls inside the closed recognition footprint $[p, p + L)$ and the enzyme flag (`dam_blocked`, `dcm_blocked`, or `cpg_blocked`) is true. Conversely, enzymes with `methylation_required = "dam"` (such as `DpnI`) cleave only when an overlapping `GATC` site is Dam-methylated.

### 2.4 Helling / Southern Agarose Gel Relative Mobility

Relative electrophoretic migration $R_f \in [0.04, 0.96]$ follows logarithmic molecular-weight scaling (Helling, Goodman & Boyer 1974; Southern 1979) parameterized by agarose percentage $c$ (`gel_percent`) and ladder span $[\text{bp}_{\min}, \text{bp}_{\max}]$:

$$u(L) = \frac{\log_{10}(\text{bp}_{\max}) - \log_{10}(\text{clamp}(L, \text{bp}_{\min}, \text{bp}_{\max}))}{\log_{10}(\text{bp}_{\max}) - \log_{10}(\text{bp}_{\min})}$$

$$\alpha(c) = \max\bigl(0.55,\; 1.0 + 0.18\,(c - 1.0)\bigr), \qquad R_f(L, c) = 0.04 + 0.92 \cdot u(L)^{\alpha(c)}$$

Larger agarose concentration $c$ steepens sieving retardation ($\alpha(c) > 1$), compressing high-molecular-weight migration relative to smaller bands.

---

## 3. Settings Reference

Settings are exposed in `SettingsModel` (inheriting `deterministic: bool = True` and `seed: int = 0` from `BaseToolSettings`):

| Setting | Type | Default | Description |
| --- | --- | --- | --- |
| `enzyme_catalog` | `str` | `"configs/enzymes/rebase_commercial.toml"` | Catalog path (workspace-first, repo fallback) or preset `"rebase_commercial"` / `"lab_freezer_sample"`. |
| `methylation_state` | `dict[str, bool]` | `{"dam": true, "dcm": true, "cpg": false}` | Host methylation profile (`dam`, `dcm`, `cpg`) controlling site blocking and `DpnI` activity. |
| `use_record_methylation` | `bool` | `true` | Overlay non-empty `record.current.methylation` entries on top of `methylation_state`. |
| `gel_percent` | `float` | `1.0` | Agarose concentration (% w/v, bounded `[0.3, 4.0]`) for Helling/Southern $R_f$ calculation. |
| `ladder` | `str` | `"1kb_plus"` | Reference DNA ladder (`"1kb_plus"`, `"1kb"`, `"100bp"`, `"lambda_hindiii"`, or comma-separated bp sizes). |
| `inherit_features` | `bool` | `true` | Remap and truncate parent `features`, `primers`, and `structures_3d` onto each fragment. |
| `sort_by` | `"size" \| "position"` | `"size"` | Fragment output ordering (largest-first vs. 5'-to-3' parent cut coordinate order). |
| `dephosphorylate` | `bool` | `false` | Simulate alkaline phosphatase (CIP/rSAP) removal of 5'-phosphates on digested termini. |
| `deterministic` | `bool` | `true` | Enforce deterministic execution and ordering (inherited from `BaseToolSettings`). |
| `seed` | `int` | `0` | Deterministic PRNG seed (inherited from `BaseToolSettings`). |

---

## 4. Runnable Examples

### Python API Example (`digest` -> `ligation` round-trip preparation)

```python
from pathlib import Path
from nuklain.model import SequenceRecord
from nuklain.registry.spec import ActionContext
from nuklain.tools.digest import InputModel, SettingsModel, execute

construct = SequenceRecord.from_sequence(
    id="nkl_syn_vector",
    sequence="AAAAGAATTCCCCCCCGGATCCAATTTTT",
    topology="circular",
    molecule="DNA",
)
ctx = ActionContext(workspace_root=Path("."))
out = execute(
    InputModel(record=construct, enzymes=["EcoRI", "BamHI"]),
    SettingsModel(gel_percent=1.2, ladder="1kb_plus", sort_by="size"),
    ctx,
)
print([(frag.id, frag.length, frag.left_end.overhang_seq, frag.rf) for frag in out.fragments])
```

### CLI Examples (`nkl digest`)

```bash
# Digest a plasmid with EcoRI and BamHI on a 1.0% agarose gel and export JSON summary
nkl digest \
  --input-path nkl_syn_plasmid.nkl \
  --enzymes EcoRI,BamHI \
  --gel-percent 1.0 \
  --ladder 1kb_plus \
  --output-path digest_summary.json

# Simulate alkaline phosphatase (CIP) vector dephosphorylation with the lab freezer enzyme set
nkl digest \
  --input-path nkl_syn_plasmid.nkl \
  --enzymes EcoRI,NotI \
  --enzyme-catalog configs/enzymes/lab_freezer_sample.toml \
  --dephosphorylate \
  --output-dir digested_fragments/
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
