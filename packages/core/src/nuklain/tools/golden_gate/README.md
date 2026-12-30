# Golden Gate Type IIS Assembly (`golden_gate`)

## 1. Purpose & Scope

The `golden_gate` tool simulates one-pot Type IIS restriction digestion and scar-free directional overhang ligation (`BsaI`, `BsmBI`, `BbsI`, `SapI`, `PaqCI`, or any Type IIS enzyme defined in `configs/enzymes/rebase_commercial.toml`). Excised segments that lose their generating terminal recognition sites are joined through a deterministic Watson-Crick overhang ring-closure graph to yield a circular (or fallback linear) `SequenceRecord` (`OutputModel`).

Beyond structural assembly, `golden_gate` scores junction orthogonality offline using bundled Potapov et al. (2018) / Pryor et al. (2020) T4 DNA ligase fidelity tables in `configs/cloning_standards/moclo_ytk.toml`, optionally validates MoClo / Yeast Toolkit (YTK) Level 0 and Level 1 syntax grammars, scans for undomesticated internal recognition sites, proposes synonymous silent CDS codon substitutions (`suggest_domestication`), and preserves multi-parent `HistoryNode` DAG provenance.

## 2. Scientific Basis & Equations

1. **Type IIS Offset Cleavage & Site Drop-off** (Engler et al., 2008, *PLoS ONE* 3:e3647):
   Type IIS enzymes recognize asymmetric dsDNA motifs and cleave outside their recognition sequence to generate 4-nt (`BsaI`, `BsmBI`, `BbsI`, `PaqCI`) or 3-nt (`SapI`) 5' sticky ends. Excised insert/backbone arcs bordered by inward-facing recognition sites lose both flanking recognition motifs and become permanently immune to re-cleavage, driving directional one-pot ring closure.
2. **Offline T4 Ligase Assembly Fidelity** (Potapov et al., 2018, *ACS Synth Biol* 7:2665–2674; Pryor et al., 2020, *PLoS ONE* 15:e0238592):
   For the overhang end pool $U = \bigcup_{i=1}^{M} \{o_i, \overline{o_i}\}$, each junction $o_i$ receives a pairwise correct/total ligation ratio
   $$f_i = p_{\text{dir}}(o_i)\cdot \frac{M(o_i, \overline{o_i})}{M(o_i, \overline{o_i}) + \sum_{y \neq \overline{o_i}} M(o_i, y) + \sum_{y \neq o_i} M(\overline{o_i}, y)}, \qquad F = \prod_{i=1}^{M} f_i$$
   where $M(x, y)$ sums Watson-Crick counts, empirical overhang pair overrides, G:T wobble and non-G:T mismatch terms from `moclo_ytk.toml`, and $p_{\text{dir}}$ penalizes palindromic ($o_i = \overline{o_i}$) or duplicated junctions. Assemblies with $F < \text{min\_fidelity}$ raise `BiologicalFailureError`.
3. **Synonymous Codon Domestication**:
   Internal Type IIS motifs overlapping annotated `CDS` features are checked across overlapping codons using NCBI genetic code tables; single-nucleotide substitutions that eliminate the recognition motif while preserving the encoded amino acid (`translate(mut_codon) == translate(orig_codon)`) are emitted deterministically.

## 3. Settings Reference

| Setting | Type | Default | Description |
| --- | --- | --- | --- |
| `enzyme` | `str` | `"BsaI"` | Type IIS enzyme name or motif (`BsaI`, `BsmBI`, `BbsI`, `SapI`, `PaqCI`). |
| `enzyme_catalog` | `str` | `"configs/enzymes/rebase_commercial.toml"` | Path to enzyme catalog TOML. |
| `methylation_state` | `dict[str, bool]` | `{"dam": true, "dcm": true, "cpg": false}` | Host DNA methylation marks affecting restriction cleavage. |
| `use_record_methylation` | `bool` | `true` | Merge input record methylation marks into effective host methylation. |
| `circular_only` | `bool` | `true` | Require closed circular ring assembly (`false` permits open linear fallback). |
| `allow_flip` | `bool` | `true` | Permit reverse-complement orientation of excised parts to close the overhang ring. |
| `inherit_features` | `bool` | `true` | Remap non-terminal annotations onto the assembled construct. |
| `fidelity_dataset` | `str` | `"auto"` | Fidelity matrix key in `moclo_ytk.toml` (`"auto"` resolves by enzyme). |
| `min_fidelity` | `float` | `0.85` | Minimum Potapov/Pryor `fidelity_score`; below raises `BiologicalFailureError`. |
| `suggest_domestication` | `bool` | `true` | Emit synonymous silent codon mutations for internal sites inside `CDS` features. |
| `require_domesticated` | `bool` | `false` | Raise `BiologicalFailureError` if any internal recognition site survives assembly. |
| `genetic_code` | `int` | `1` | NCBI translation table ID for synonymous codon searches. |
| `standard` | `StandardName` | `"none"` | Modular grammar check (`none`, `moclo`, `moclo_l0`, `moclo_l1`, `ytk`, `ytk_l0`, `ytk_l1`). |
| `standards_config` | `str` | `"configs/cloning_standards/moclo_ytk.toml"` | Path to MoClo/YTK standards and offline fidelity tables. |

## 4. Runnable Examples

Assemble MoClo Level 0 parts (`nkl_syn_part1.gb`, `nkl_syn_dest.gb`) using `BsaI` via the `nkl` CLI:

```bash
nkl golden-gate \
  --input-paths nkl_syn_part1.gb \
  --input-paths nkl_syn_dest.gb \
  --enzyme BsaI \
  --standard moclo_l0 \
  --min-fidelity 0.85 \
  --output-path nkl_syn_moclo_construct.nkl
```

Run Golden Gate assembly with Potapov/Pryor fidelity scoring and domestication checks in Python:

```python
from pathlib import Path
from nuklain.model import SequenceRecord
from nuklain.registry.spec import ActionContext
from nuklain.tools.golden_gate import InputModel, SettingsModel, execute

donor = SequenceRecord.from_sequence(
    "AAAAAGGTCTCAGGAG" + "ACGT" * 6 + "AATGAGAGACCCCTTTT",
    id="nkl_syn_donor",
    topology="circular",
)
dest = SequenceRecord.from_sequence(
    "TTTT" * 6 + "GGAG" + "TGAGACCGGGGGGTCTCA" + "AATG",
    id="nkl_syn_dest",
    topology="circular",
)

result = execute(
    InputModel(fragments=[donor, dest]),
    SettingsModel(enzyme="BsaI", min_fidelity=0.85),
    ActionContext(workspace_root=Path(".")),
)
assert result.fidelity_score >= 0.85
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
