# `align` (`nkl align`) — Sequence Alignment, Sanger `.ab1` & Nanopore Plasmid QC

## 1. Purpose & Scope

The `align` tool (exposed on the CLI as `nkl align`) provides deterministic sequence alignment and cloning verification across three integrated modes:

1. **`pairwise`**: Circular- and strand-aware alignment (`ref + ref` origin-wrapping across position `0`, testing both `+1` and `-1` strands) using `Bio.Align.PairwiseAligner`, returning alignment identity %, query/reference coverage, mapped `[ref_start, ref_end)` bounds, extended CIGAR (`=`, `X`, `I`, `D`, `S`), wrapped ASCII alignments, variant calls (`SNP`, `INS`, `DEL`), and **translated CDS codon/frame impact** (`synonymous`, `missense`, `nonsense`, `frameshift`, `inframe_indel`).
2. **`msa`**: Progressive center-star multi-sequence alignment across 2–50 DNA, RNA, or protein sequences emitting gapped aligned sequences, per-column conservation scores, a gap-aware IUPAC consensus `SequenceRecord`, and an $N \times N$ pairwise identity matrix.
3. **`verify_plasmid`**: Supports both multi-read Sanger contig QC (`.ab1`/`.abi`/`.scf`/`.fastq`/`.fasta` with Mott quality trimming, per-base depth/quality tracks, consensus diffs, uncovered coverage gaps, and ABIF `>=25%` heterozygous double-peak alerts) and **whole-plasmid Nanopore circular permutation verification** (`Plasmidsaurus`-style `.fastq`/`.fasta`, automatically recovering circular origin rotation offset and strand, rotating onto reference coordinates, and reporting exact mutations + `PASS`/`FAIL`).

## 2. Scientific Basis & Equations

### 2.1 Dynamic Programming Alignment & Circular Coordinate Mapping
Pairwise alignment maximizes Gotoh affine-gap Needleman-Wunsch / Smith-Waterman scores via `Bio.Align.PairwiseAligner` (DNA default: $+2$ match, $-3$ mismatch, $-5$ gap open, $-2$ gap extend; protein: `BLOSUM62`, $-10$ open, $-1$ extend). On circular plasmids of length $L$, the target is doubled ($T_2 = T + T$) and any mapped block coordinate $t$ projects modulo $L$:

$$
\text{ref\_pos} = t \bmod L, \qquad \text{identity\_pct} = \frac{100 \cdot N_{\text{match}}}{N_{\text{match}} + N_{\text{mismatch}} + N_{\text{gap}}}
$$

### 2.2 Mott Phred Quality Trimming & Double-Peak Amplitude Ratio
ABIF/FASTQ Phred scores $Q_i$ are trimmed using Richard Mott's cumulative error-probability score with threshold $p_c$ (`trim_cutoff = 0.05`):

$$
s_i = p_c - 10^{-Q_i / 10}
$$

Inside the trimmed span $[\text{trim\_start}, \text{trim\_end})$, 4-channel `FWO_1`-mapped chromatogram peaks $(v_1 \ge v_2)$ trigger an IUPAC heterozygous/mixed-colony alert whenever $v_2 / v_1 \ge \text{secondary\_peak\_ratio}$ (default `0.25`).

### 2.3 Progressive MSA Conservation & Whole-Plasmid Permutation Recovery
For $N$ sequences in `msa`, the center sequence $C = \arg\max_i \sum_{j \ne i} \text{id}(i,j)$ anchors pairwise merges with shared gap-slot insertion alignment. Column conservation is the modal residue fraction across all $N$ rows, and columns exceeding `consensus_gap_threshold` occupancy emit the minimal IUPAC ambiguity code covering observed bases.

For whole-plasmid Nanopore contigs, k-mer anchors near `ref[0]` locate the circular cut point `q_origin_idx` and oriented strand (`+1`/`-1`), rotating the de-novo assembly seamlessly into native reference coordinates before exact anchor-guided variant extraction.

## 3. Settings Reference

Settings are resolved cleanly via `SettingsModel` (`ActionSpec` / CLI `--<setting>` / `[tools.align]` in `.nuklain/config.toml`):

| Setting | Type | Default | Description |
| --- | --- | --- | --- |
| `alignment_mode` | `Literal` | `"semi_global"` | Pairwise gap boundary mode (`semi_global`, `global`, `local`). |
| `allow_reverse_complement` | `bool` | `true` | Test both `+1` and `-1` strands on nucleic acid queries. |
| `circular_aware` | `bool` | `true` | Double circular references and auto-rotate permuted Nanopore contigs. |
| `trim_quality` | `bool` | `true` | Apply Mott Phred trimming bounds to `.ab1`/`.abi`/`.scf`/`.fastq` reads. |
| `trim_cutoff` | `float` | `0.05` | Mott error-probability cutoff (`0.05` $\approx Q13$). |
| `secondary_peak_ratio` | `float` | `0.25` | Minimum secondary/primary ABIF peak amplitude ratio for mixed-peak calls. |
| `match_score` | `float` | `2.0` | Nucleic acid match score. |
| `mismatch_score` | `float` | `-3.0` | Nucleic acid mismatch penalty. |
| `open_gap_score` | `float` | `-5.0` | Affine gap open penalty. |
| `extend_gap_score` | `float` | `-2.0` | Affine gap extension penalty. |
| `min_identity_pct` | `float` | `98.0` | Minimum identity (%) required for `verify_plasmid` `PASS`. |
| `min_coverage_pct` | `float` | `99.0` | Minimum reference coverage (%) required for `verify_plasmid` `PASS`. |
| `genetic_code` | `int` | `1` | NCBI translation table ID for CDS codon impact predictions. |
| `consensus_gap_threshold` | `float` | `0.5` | Minimum non-gap column occupancy for `msa` consensus emission. |
| `deterministic` | `bool` | `true` | Enforce deterministic execution without wall-clock randomness. |
| `seed` | `int` | `0` | Deterministic PRNG seed reserved for pipeline compatibility. |

## 4. Runnable Examples

### CLI Usage

```bash
# Pairwise circular- and strand-aware read alignment against an annotated plasmid
nkl align \
  --mode pairwise \
  --reference-path plasmid.gb \
  --query-path sanger_read.ab1 \
  --json

# Whole-plasmid Nanopore circular verification
nkl align \
  --mode verify_plasmid \
  --reference-path plasmid.nkl \
  --input-path nanopore_assembly.fastq \
  --json

# Progressive multi-sequence alignment with IUPAC consensus export
nkl align \
  --mode msa \
  --input-path homologs.fa \
  --output-path msa_consensus.nkl
```

### Python SDK Usage

```python
from pathlib import Path
from nuklain.registry import ActionContext
from nuklain.tools.align import InputModel, SettingsModel, execute

out = execute(
    InputModel(
        mode="verify_plasmid",
        reference_path=Path("plasmid.nkl"),
        reads=[Path("fwd_read.ab1"), Path("rev_read.ab1")],
    ),
    SettingsModel(secondary_peak_ratio=0.25),
    ActionContext(workspace_root=Path(".")),
)
print(out.verdict, out.coverage_pct, len(out.variants), len(out.double_peak_alerts))
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
