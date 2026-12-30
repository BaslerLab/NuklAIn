# `protein_props` (`nkl protein`)

Deterministic polypeptide physicochemical calculator and endoprotease cleavage predictor matching ExPASy ProtParam and PeptideCutter standards.

## 1. Purpose & Scope

- **Direct protein or coding-DNA input**: Accepts an inline `sequence`, an on-disk `input_path` (`.nkl`, `.gb`, `.embl`, `.faa`, `.fasta`, SnapGene), or a `SequenceRecord`. When a DNA/RNA record, `interval`/`start`..`end`, or `cds_feature_id` is supplied, the coding sequence is extracted (including circular origin-wrapping and `-1` strand intervals) and translated with the configured NCBI genetic code before property computation.
- **Physicochemical properties**: ExPASy-calibrated average and monoisotopic molecular weights, Bjellqvist isoelectric point (`pI`) and pH-dependent net charge, Pace et al. 280 nm molar extinction coefficients (reduced and cystine forms) and 0.1% absorbances, Kyte-Doolittle GRAVY, Lobry aromaticity, Ikai aliphatic index, and Guruprasad instability index.
- **Protease cleavage mapping**: Deterministic sequence scanning for `TEV`, `3C`, `Thrombin`, `Xa`, `Trypsin`, `AspN`, `Chymotrypsin`, and `GluC`, reporting both 0-based cut boundaries and 1-based cleavage offsets alongside exact hydrolyzed fragment average/monoisotopic masses.

## 2. Scientific Basis & Equations

### 2.1 Molecular Weight (ExPASy Average & IUPAC/NIST Monoisotopic)

For a polypeptide $P = r_1 r_2 \dots r_L$:

$$
MW_{\text{avg}} = m^{\text{avg}}_{\text{H}_2\text{O}} + \sum_{i=1}^{L} m^{\text{avg}}_{\text{res}}(r_i), \qquad
MW_{\text{mono}} = m^{\text{mono}}_{\text{H}_2\text{O}} + \sum_{i=1}^{L} m^{\text{mono}}_{\text{res}}(r_i)
$$

with $m^{\text{avg}}_{\text{H}_2\text{O}} = 18.01528\text{ Da}$ and $m^{\text{mono}}_{\text{H}_2\text{O}} = 18.010564684\text{ Da}$ computed from $^{12}\text{C}=12.0$, $^{1}\text{H}=1.00782503223$, $^{14}\text{N}=14.00307400443$, $^{16}\text{O}=15.99491461957$, $^{32}\text{S}=31.9720711744$, and $^{80}\text{Se}=79.9165218\text{ Da}$. Every peptide bond cleavage adds one $\text{H}_2\text{O}$ across each resulting fragment.

### 2.2 Bjellqvist et al. (1993) Isoelectric Point & Net Charge

Net charge at $\text{pH}$ sums Henderson-Hasselbalch ionization across basic side chains ($\text{K}=10.00$, $\text{R}=12.00$, $\text{H}=5.98$), N-terminal residue-specific $\text{p}K_a$ ($7.50$ default; overrides for $\text{A,M,S,P,T,V,E}$), acidic side chains ($\text{D}=4.05$, $\text{E}=4.45$, $\text{C}=9.00$, $\text{Y}=10.00$), and C-terminal $\text{p}K_a$ ($3.55$ default; $\text{D}=4.55$, $\text{E}=4.75$):

$$
Z(\text{pH}) = \sum_{b \in \text{pos}} \frac{1}{1 + 10^{\text{pH} - \text{p}K_b}} - \sum_{a \in \text{neg}} \frac{1}{1 + 10^{\text{p}K_a - \text{pH}}}
$$

Isoelectric point $\text{pI}$ solves $Z(\text{pI}) = 0$ via 64-step monotonic bisection on $[0, 14]$.

### 2.3 Pace et al. (1995) Molar Extinction Coefficient at 280 nm

$$
\varepsilon_{\text{reduced}} = 5500\,n_W + 1490\,n_Y, \qquad
\varepsilon_{\text{cystine}} = \varepsilon_{\text{reduced}} + 125\lfloor n_C / 2 \rfloor
$$

$$
A^{0.1\%}_{280} = \frac{\varepsilon_{280}}{MW_{\text{avg}}}
$$

### 2.4 Hydropathy, Aromaticity, Aliphatic & Instability Indices

- **GRAVY** (Kyte & Doolittle 1982): $\frac{1}{L}\sum_i \text{KD}(r_i)$
- **Aromaticity** (Lobry & Gautier 1994): $(n_F + n_W + n_Y) / L$
- **Aliphatic index** (Ikai 1980): $X_A + 2.9 X_V + 3.9(X_I + X_L)$ where $X_a = 100\,n_a / L$
- **Instability index** (Guruprasad et al. 1990): $\frac{10}{L}\sum_{i=1}^{L-1}\text{DIWV}(r_i, r_{i+1})$ ($< 40$: stable)

## 3. Settings Reference

| Setting | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `ph` | `float` | `7.0` | Target pH ($[0.0, 14.0]$) for `charge_at_ph`. |
| `genetic_code` | `int` | `1` | Assigned NCBI genetic code ID used when input is DNA/RNA. |
| `translate_start_as_met` | `bool` | `true` | Force first codon to `M` when it is an alternative start codon in the selected code. |
| `strip_terminal_stop` | `bool` | `true` | Strip trailing `*` stop codon after translating DNA/RNA. |
| `proteases` | `list[str]` | `["TEV", "3C", "Thrombin", "Xa", "Trypsin"]` | Endoproteases to scan (`TEV`, `3C`, `Thrombin`, `Xa`, `Trypsin`, `AspN`, `Chymotrypsin`, `GluC`). |
| `deterministic` | `bool` | `true` | Inherited `BaseToolSettings` determinism flag. |
| `seed` | `int` | `0` | Inherited `BaseToolSettings` seed (unused; computation is exact). |

## 4. Runnable Examples

```bash
# Compute properties and default protease cleavage map for an inline protein
nkl protein --sequence MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG --ph 7.4

# Analyze an annotated CDS directly from a GenBank or NuklAIn record using bacterial code 11
nkl protein --input-path plasmid.nkl --cds-feature-id cds_synA --genetic-code 11 --proteases TEV --proteases 3C

# Export full JSON report
nkl protein --sequence MSENLYFQGGSLVPRGS --output-path report.json
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
