# `crispr_design` — PAM Scanner, gRNA Ranker, Cloning Oligos & HDR Arms

## 1. Purpose & Scope

`crispr_design` (`nkl crispr`) scans linear and circular origin-wrapping DNA/RNA sequences on both strands (`+1` and `-1`) for Cas PAM recognition motifs, ranks candidate guide RNAs (gRNAs), indexes local off-target sequence similarity, formats paired annealed cloning oligonucleotides, and extracts flanking Homology-Directed Repair (HDR) homology arms:

- **Configurable Cas PAM Presets & Custom Motifs**: Loads canonical Cas PAM specifications (`SpCas9_NGG`, `SpCas9_NAG`, `SaCas9_NNGRRT`, `Cas12a_TTTV`, `SpCas9_NG`) from `configs/features/crispr_elements.toml` (checking workspace overrides before repository defaults) and supports arbitrary IUPAC custom PAM patterns, spacer lengths, and cut offsets (`cas_system = "custom"`).
- **Circular-Invariant Coordinate Arithmetic**: Uses `CircularInterval` across both strands so origin-spanning spacers, PAMs, cleavage positions, and HDR homology arms behave invariantly under any circular origin rotation.
- **Deterministic gRNA Ranking**: Scores candidates using position-weighted nucleotide preferences inspired by Doench et al. (2014, 2016), GC-range constraints (`gc_min`, `gc_max`), RNA Pol III poly-T terminator checks (`avoid_poly_t`), internal restriction-site checks, and local off-target uniqueness, ordered deterministically by `(-score, interval.start, strand, sequence)`.
- **Annealed Cloning Oligos & HDR Arms**: Generates complementary 5'-overhang oligonucleotide pairs for `BbsI`, `BsaI`, `BsmBI`, `SapI`, or custom vector overhangs (with optional U6 `+1 G` initiation adjustment), plus `hdr_arm_bp` left/right homology arm intervals around each cleavage site.

## 2. Scientific Basis & Equations

### 2.1 IUPAC PAM Scanning & Cleavage Geometry

Every base $b$ in a candidate window $W$ matches an IUPAC motif code $m$ iff their nucleotide bit-sets satisfy $E(b) \subseteq E(m)$. Let $k = \text{spacer\_len}$ and $p = \lvert P \rvert$ be the PAM length:

- **3′-PAM systems** (`SpCas9`, `SaCas9`, `pam_side = "3prime"`): `[spacer (k nt)][PAM (p nt)]`, primary cut at $\text{pam\_start} + \text{cut\_offset\_from\_pam}$ (e.g. $-3\;\mathrm{bp}$ upstream of `NGG` inside the spacer, blunt $\text{overhang\_bp} = 0$).
- **5′-PAM systems** (`Cas12a`, `pam_side = "5prime"`): `[PAM (p nt)][spacer (k nt)]`, staggered cuts at $\text{pam\_end} + 18$ (non-target strand) and $\text{pam\_end} + 23$ (target strand, $\text{overhang\_bp} = 5$).

Reverse-strand (`strand = -1`) matches at 5′→3′ index $r$ on the reverse complement map back to forward 0-based half-open `[start, end)` bounds modulo $L$:

$$\mathrm{start} = (L - r - \ell) \bmod L, \qquad \mathrm{end} = (L - r) \bmod L$$

with `end = L` when `end == 0` and `start > 0`.

### 2.2 Position-Weighted On-Target & Combined Score

Following Doench et al. (2014, *Nat Biotechnol* 32:1262–1267; 2016, *Nat Biotechnol* 34:184–191), the position-weighted linear predictor $z$ sums PAM-proximal nucleotide weights $w_{\text{pos}}$ (e.g., favoring `G` and disfavoring `C` at PAM-adjacent spacer position $-1$, favoring `C` at $-4/-5$, and favoring `C` at the variable `N` of `NGG` and `G` at the $+1$ 3′ flank), seed dinucleotide terms $w_{\text{dinuc}}$, seed GC balance $z_{\text{seed}}$, and spacer GC fraction $f_{\text{GC}}$ relative to $[gc_{\min}, gc_{\max}]$:

$$\mathrm{on\_target} = \sigma\!\left(0.10 + z_{\text{seq}} + z_{\text{GC}} + z_{\text{seed}}\right) = \frac{1}{1 + \exp\!\left(-(0.10 + z_{\text{seq}} + z_{\text{GC}} + z_{\text{seed}})\right)}$$

where inside $[gc_{\min}, gc_{\max}]$, $z_{\text{GC}} = 0.20 - 1.2(f_{\text{GC}} - 0.50)^2$, and outside $[gc_{\min}, gc_{\max}]$, $z_{\text{GC}} = -0.75 - 3.5\,\Delta_{\text{out}}$.

### 2.3 Local 0–3 bp Mismatch Index & Combined Ranking Score

Using $(m_{\max} + 1)$-part pigeonhole seed partitioning across all $2L$ circular (or $2(L - k + 1)$ linear) $k$-mer windows on both strands, each candidate records non-self exact matches ($N_0^{\text{off}}$) and $1, 2, 3$-bp mismatch hits ($N_1, N_2, N_3$):

$$\mathrm{specificity} = \frac{1}{1 + 0.80\,N_0^{\text{off}} + 0.35\,N_1 + 0.12\,N_2 + 0.03\,N_3}$$

$$\mathrm{score} = \mathrm{on\_target} \times M_{\text{QC}} \times \mathrm{specificity} \in [0, 1]$$

where $M_{\text{QC}}$ applies deterministic multiplicative penalties for out-of-range GC ($\times 0.50$), Pol III `TTTT` terminator tracts when `avoid_poly_t = true` ($\times 0.30$), internal cloning restriction sites ($\times 0.35$), hairpin stems $\ge 5\;\mathrm{bp}$ ($\times 0.80$), and non-T 4-mer homopolymers ($\times 0.90$). Candidates sort deterministically by `(-score, interval.start, strand, sequence)`.

### 2.4 Standard Vector Cloning Overhangs & HDR Arms

- **`BbsI`** (e.g., pX330/pSpCas9(BB), Ran et al. 2013): `5'-CACC-` (fwd) / `5'-AAAC-` (rev), internal site `GAAGAC`, U6 `+1 G` prepended when `prepend_u6_g = true` and spacer does not start with `G`.
- **`BsaI`** (e.g., pGL3-U6-sgRNA): `5'-ACCG-` (fwd) / `5'-AAAC-` (rev), internal site `GGTCTC`.
- **`BsmBI`** (e.g., lentiCRISPRv2): `5'-CACC-` (fwd) / `5'-AAAC-` (rev), internal site `CGTCTC`.
- **`SapI`**: `5'-ACC-` (fwd) / `5'-AAC-` (rev), internal site `GCTCTTC`.
- **HDR Arms**: Around `cut_position`, `left_interval` spans `[cut_position - hdr_arm_bp, cut_position)` and `right_interval` spans `[cut_position, cut_position + hdr_arm_bp)` via `CircularInterval`.

## 3. Settings Reference

| Setting | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `cas_system` | `str` | `"SpCas9_NGG"` | Preset from `crispr_elements.toml` (`SpCas9_NGG`, `SpCas9_NAG`, `SaCas9`, `Cas12a_TTTV`, `SpCas9_NG`) or `"custom"`. |
| `pam_pattern` | `str \| null` | `null` | Custom IUPAC PAM pattern override (required when `cas_system = "custom"`). |
| `pam_side` | `"3prime" \| "5prime" \| null` | `null` | Override PAM side relative to spacer (`"3prime"` or `"5prime"`). |
| `spacer_len` | `int \| null` | `null` | Override guide spacer length in nt (`15–30`). |
| `cut_offset_from_pam` | `int \| null` | `null` | Override signed cleavage offset relative to spacer-PAM junction. |
| `overhang_bp` | `int \| null` | `null` | Override staggered cut overhang length in bp (`0–15`). |
| `cloning_enzyme` | `str` | `"BbsI"` | Vector overhang spec (`"BbsI"`, `"BsaI"`, `"BsmBI"`, `"SapI"`, `"custom"`, `"none"`). |
| `cloning_fwd_overhang` | `str \| null` | `null` | Custom 5′ overhang prepended to the forward cloning oligo. |
| `cloning_rev_overhang` | `str \| null` | `null` | Custom 5′ overhang prepended to the reverse cloning oligo. |
| `prepend_u6_g` | `bool` | `true` | Prepend 5′ `G` (and 3′ `C` on reverse oligo) when spacer lacks a 5′ `G` under U6 cloning. |
| `gc_min` | `float` | `0.30` | Minimum preferred spacer GC fraction in `[0.0, 1.0]`. |
| `gc_max` | `float` | `0.80` | Maximum preferred spacer GC fraction in `[0.0, 1.0]`. |
| `avoid_poly_t` | `bool` | `true` | Penalize spacers containing Pol III terminator `TTTT` tracts. |
| `hdr_arm_bp` | `int` | `500` | Left and right HDR homology arm length in bp (`0–5000`). |
| `max_mismatches` | `int` | `3` | Maximum Hamming mismatches (`0–3`) tracked in the local similarity index. |
| `require_qc_pass` | `bool` | `false` | Exclude candidates failing GC, poly-T, or internal cloning site checks. |
| `max_candidates` | `int` | `50` | Maximum number of ranked candidates returned (`1–5000`). |
| `deterministic` | `bool` | `true` | Inherited determinism flag from `BaseToolSettings`. |
| `seed` | `int` | `0` | Inherited canonical seed from `BaseToolSettings`. |

## 4. Runnable Examples

Scan a circular plasmid target window for `SpCas9_NGG` guides with `BbsI` cloning oligos and 250 bp HDR arms via CLI (`cli_name = "crispr"`):

```bash
nkl crispr --input-path plasmid.nkl --target-start 120 --target-end 480 --cas-system SpCas9_NGG --cloning-enzyme BbsI --hdr-arm-bp 250 --json
```

Design `Cas12a_TTTV` guides on a synthetic circular DNA sequence in Python:

```python
from nuklain.registry.spec import ActionContext
from nuklain.tools.crispr_design import InputModel, SettingsModel, execute

seq = "AACGTTTGACTCGATCGATCGATCGATCGCTAGAGGATCGATCGTAGCTAGCTAGCTACGTACGTACGTTTACGTACGATCGATCGATCGATCGA"
res = execute(
    InputModel(sequence=seq, topology="circular"),
    SettingsModel(cas_system="Cas12a_TTTV", cloning_enzyme="BsaI", hdr_arm_bp=30),
    ActionContext(),
)
assert res.best_candidate is not None
assert res.best_candidate.overhang_bp == 5
assert len(res.best_candidate.hdr_arms.left_sequence) == 30
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
