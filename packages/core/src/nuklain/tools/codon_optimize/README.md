# `codon_optimize` — Multi-Host CDS Codon Optimizer & Protein Back-Translator

## 1. Purpose & Scope

`codon_optimize` (`nkl codon-optimize`) performs deterministic codon optimization for DNA coding sequences (`CDS`) and de novo back-translation from amino-acid sequences across five curated expression hosts configured in `configs/cloning_standards/codon_tables.toml`:

- `ecoli_k12` (*Escherichia coli* K-12, NCBI genetic code `11`)
- `human` (*Homo sapiens*, NCBI genetic code `1`)
- `s_cerevisiae` (*Saccharomyces cerevisiae*, NCBI genetic code `1`; alias `yeast_sc`)
- `cho` (*Cricetulus griseus*, NCBI genetic code `1`)
- `insect_sf9` (*Spodoptera frugiperda* Sf9, NCBI genetic code `1`)

Beyond maximizing host Codon Adaptation Index (CAI), the optimizer deterministically removes forbidden REBASE restriction enzyme sites (forward and reverse-complement), user-specified IUPAC motifs, and homopolymers exceeding `max_homopolymer_bp`, and smooths sliding `gc_window_bp` GC% windows into `[gc_min_pct, gc_max_pct]` while enforcing a strict 100% amino-acid identity invariant. When operating on an in-memory `SequenceRecord` or DNA sequence file, it returns an updated `output_record` carrying an immutable `HistoryNode`.

## 2. Scientific Basis & Algorithm

### 2.1 Codon Adaptation Index (CAI)

Relative synonymous codon adaptiveness weights $w_c = f_c / \max_{c' \equiv \mathrm{aa}(c)} f_{c'} \in (0, 1]$ are loaded from `configs/cloning_standards/codon_tables.toml`. Following Sharp & Li (1987), the geometric-mean CAI across $N_{\mathrm{eff}}$ sense codons (excluding single-codon `ATG`, `TGG`, and stop codons) is:

$$\mathrm{CAI} = \exp\!\left(\frac{1}{N_{\mathrm{eff}}} \sum_{i=1}^{N_{\mathrm{eff}}} \ln \max(w_{\min}, w_{c_i})\right)$$

### 2.2 Multi-Pass Deterministic Optimization & Domestication

1. **Initial High-CAI Pass:** Extracts the target CDS (or validates `protein_sequence`) under `Bio.Data.CodonTable` for `genetic_code` and selects the highest-CAI synonymous codon per residue (with deterministic lexicographic tie-breaking).
2. **Motif & Homopolymer Repair Pass:** Iteratively scans for REBASE recognition sites (both strands), explicit `avoid_motifs`, and homopolymer runs $> \text{max\_homopolymer\_bp}$, resolving each span via single-codon or 2-codon joint synonymous swaps ranked by maximum host CAI weight.
3. **Sliding GC-Window Smoothing:** Scans sliding windows of width `gc_window_bp` and swaps synonymous codons toward `[gc_min_pct, gc_max_pct]` without re-introducing forbidden sites or homopolymers.
4. **Amino-Acid Invariance Verification:** Re-translates the final DNA sequence and rejects any candidate failing 100% amino-acid identity.

## 3. Settings Reference

| Setting | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `max_repair_passes` | `int` | `250` | Maximum repair iterations for forbidden motifs, homopolymers, and GC windows. |
| `min_cai_weight` | `float` | `0.01` | Minimum codon weight floor used in geometric-mean CAI calculation. |
| `enforce_atg_start` | `bool` | `true` | Standardize recognized N-terminal initiation codons to canonical `ATG`. |
| `deterministic` | `bool` | `true` | Inherited determinism flag from `BaseToolSettings`. |
| `seed` | `int` | `0` | Inherited canonical seed from `BaseToolSettings`. |

## 4. Runnable Examples

Optimize a gene from a file for *E. coli* K-12 while removing `BsaI` and `BsmBI` sites via CLI (`cli_name = "codon-optimize"`):

```bash
nkl codon-optimize --input-path gene.nkl --host-organism ecoli_k12 --avoid-enzymes BsaI --avoid-enzymes BsmBI --output-path gene_opt.nkl --json
```

Back-translate a protein sequence for *S. cerevisiae* (`yeast_sc` alias) in Python:

```python
from nuklain.registry.spec import ActionContext
from nuklain.tools.codon_optimize import InputModel, SettingsModel, execute

out = execute(
    InputModel(
        protein_sequence="MKVLPAGDTYFQWRHCSN*",
        host_organism="yeast_sc",
        avoid_enzymes=["EcoRI", "BsaI"],
    ),
    SettingsModel(),
    ActionContext(),
)
assert out.host_organism == "s_cerevisiae"
assert out.amino_acid_sequence == "MKVLPAGDTYFQWRHCSN*"
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
