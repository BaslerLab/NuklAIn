# `annotate` — Automated Sequence Feature & Domain Annotator

## 1. Purpose & Scope

The `annotate` tool performs deterministic, offline-capable sequence feature discovery across linear and circular DNA/RNA constructs. It loads canonical feature dictionaries (such as `configs/features/plasmid_core.toml`) as well as user-supplied TOML or FASTA motif libraries, detects both direct and origin-spanning (`start > end`) features on `+1` and `-1` strands, attaches non-duplicate `Feature` intervals to the `SequenceRecord`, and appends a reversible `HistoryNode(tool="annotate")` entry to the provenance DAG.

Capabilities:
- Nucleotide k-mer seed indexing with banded Smith-Waterman local alignment (`dna`) for mutated or truncated regulatory and coding features.
- Bitmask IUPAC degeneracy matching (`iupac`) for motifs containing ambiguity symbols (`R, Y, S, W, K, M, B, D, H, V, N`).
- Six-frame translated peptide matching (`protein`) across standard reading frames `+0, +1, +2, -0, -1, -2` to detect codon-optimized CDS and protease/affinity tags (`dna+protein` when detected by both channels).
- Deterministic overlap resolution for competing annotations at the same locus.

## 2. Scientific Basis & Equations

### 2.1 Seed Indexing & Circular Modulo-`L` Coordinate Arithmetic
Given a sequence $S$ of length $L$, circular feature detection searches the doubled target $S_2 = S + S$ while restricting seed origins to $0 \le p < L$ and reverse-complement frames $R_2 = \mathrm{rc}(S_2)$:

$$
\text{diag} = (t_{\text{anchor}} - q_{\text{anchor}}) \bmod L
$$

For a match of span length $\ell$ ($1 \le \ell < L$) on the `+1` strand:
$$
\text{start} = s \bmod L, \qquad \text{end} = \begin{cases} L & \text{if } (s + \ell) \bmod L = 0 \\ (s + \ell) \bmod L & \text{otherwise} \end{cases}
$$

When $\text{start} > \text{end}$, `wraps_origin = true` indicates an origin-spanning interval covering $[ \text{start}, L ) \cup [0, \text{end})$.
For a reverse-complement match starting at $r_{\text{start}}$ on $R_2$:
$$
\text{start}_{\text{fwd}} = (2L - r_{\text{start}} - \ell) \bmod L
$$

### 2.2 Adaptive Seed Length, Alignment Metrics, and Scoring
For query length $m$ and maximum tolerated edit budget $e = \max\left(1,\; m - \lfloor m \cdot \text{min\_coverage} \cdot \text{min\_identity} \rfloor\right)$, pigeonhole seed selection uses:
$$
k_{\text{seed}} = \min\!\left(\text{kmer\_size},\; \max\!\left(4,\; \left\lfloor \frac{m}{e + 1} \right\rfloor\right)\right)
$$

Candidate diagonal clusters undergo an exact/ungapped fast path followed (if imperfect) by banded Smith-Waterman alignment ($+2$ match, $-3$ mismatch, $-4$ linear gap). Let $M$, $X$, and $G$ denote aligned matches, mismatches, and gap columns over aligned query span $|Q_{\text{aln}}|$:

$$
\text{identity} = \frac{M}{M + X + G}, \qquad \text{coverage} = \frac{|Q_{\text{aln}}|}{m}
$$

$$
\text{score} = \text{coverage} \times \text{identity} \times \text{length\_bp}
$$

When `resolve_overlaps = true`, candidate hits are greedily accepted in deterministic order of `(-round(score, 9), start, id, strand_rank)`.

## 3. Settings Reference

Settings are resolved cleanly via `SettingsModel` (`ActionSpec` / CLI `--<setting>` / `[tools.annotate]` in `.nuklain/config.toml`):

| Setting | Type | Default | Description |
| --- | --- | --- | --- |
| `feature_libraries` | `list[str]` | `["plasmid_core"]` | Ordered library names under `configs/features/` or explicit `.toml`/`.fasta` paths (workspace overrides repo root). |
| `min_identity` | `float` | `0.9` | Minimum alignment fractional identity in `(0.0, 1.0]`. |
| `min_coverage` | `float` | `0.85` | Minimum fractional library part coverage in `(0.0, 1.0]`. |
| `resolve_overlaps` | `bool` | `true` | Greedily resolve overlapping hits by `(-score, start, id)`. |
| `search_protein` | `bool` | `true` | Enable 6-frame translated interval matching for coding CDS and peptide motifs. |
| `kmer_size` | `int` | `8` | Upper-bound nucleotide k-mer seed size (`3..31`) used for indexing. |
| `deterministic` | `bool` | `true` | Enforce deterministic execution without wall-clock metadata. |
| `seed` | `int` | `0` | Deterministic PRNG seed (unused by exact matching). |

## 4. Runnable Examples

### CLI Usage

```bash
# Annotate a circular GenBank or NKL construct with bundled plasmid parts and save output
nkl annotate --input-path construct.gb --output-path construct_annotated.nkl

# Annotate raw DNA sequence with a custom FASTA library and strict thresholds
nkl annotate \
  --sequence TAATACGACTCACTATAGGGATGACCATGATTACGCCAAGC \
  --custom-library-path custom_parts.fasta \
  --min-identity 0.95 \
  --min-coverage 0.9
```

### Python SDK Usage

```python
from pathlib import Path
from nuklain.registry import ActionContext
from nuklain.tools.annotate import InputModel, SettingsModel, execute

inp = InputModel(
    sequence="TAATACGACTCACTATAGGGAAAGGAGGACAGCTATGAGCAAGGGCGAGGAGCTGTTCACC",
    topology="circular",
)
settings = SettingsModel(feature_libraries=["plasmid_core"], min_identity=0.9)
ctx = ActionContext(workspace_root=Path("."))

result = execute(inp, settings, ctx)
print(f"Discovered {result.hits_found} features on {result.record_id}")
for hit in result.hits:
    print(hit.id, hit.start, hit.end, hit.strand, hit.matched_via, hit.score)
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
