# `translate` — 6-Frame, CDS, and Circular-Aware ORF Translator

## 1. Purpose & Scope

`translate` (`nkl translate`) performs deterministic DNA and RNA translation across all 27 official assigned NCBI Genetic Codes (`1–6`, `9–16`, `21–33`) in three modes:

- **`mode = "frame"`**: 1-frame, 3-frame, 6-frame, or custom-frame conceptual translation across circular or linear sequences (wrapping codons across coordinate `0` on circular templates).
- **`mode = "cds"`**: Extraction and translation of annotated `CDS` features, including origin-spanning (`start > end`) and reverse-strand (`strand = -1`) features, honoring `codon_start` offsets and alternative start codons.
- **`mode = "orf"`**: Origin-rotation-invariant circular and linear open reading frame discovery controlled by `genetic_code`, `min_orf_aa`, `start_codons`, `allow_partial_ends`, and `frames`.

Unassigned NCBI genetic code IDs (`7, 8, 17, 18, 19, 20`, `< 1`, or `> 33`) are rejected with an explicit validation error.

## 2. Scientific Basis & Equations

### 2.1 NCBI Genetic Codes & IUPAC Ambiguity Expansion

Each assigned genetic code $T \in \{1..6, 9..16, 21..33\}$ defines a codon-to-amino-acid map $\tau_T : \{A, C, G, T\}^3 \to \mathcal{A} \cup \{\text{*}\}$, a stop codon set $\Sigma^{\mathrm{stop}}_T$, and an initiation codon set $\Sigma^{\mathrm{start}}_T$. Degenerate IUPAC codons $c = (b_1, b_2, b_3)$ expand over their base sets $E(b_i) \subseteq \{A, C, G, T\}$:

$$\mathrm{trans}_T(c) = \begin{cases} a, & \text{if } \{ \tau_T(x) : x \in E(b_1)\times E(b_2)\times E(b_3) \} = \{a\} \\ \text{X}, & \text{otherwise} \end{cases}$$

When `translate_start_as_met = true` in `cds` or `orf` mode, an initiation codon $c_0 \in \Sigma^{\mathrm{start}}_T$ (e.g., `GTG` or `TTG` in NCBI Table 11) is translated as `M` (`fMet`/`Met`), and a terminal stop codon $c_{\text{end}} \in \Sigma^{\mathrm{stop}}_T$ is stripped when `strip_terminal_stop = true` while preserving `stop_codon` metadata.

### 2.2 Circular Cycle Decomposition & Rotation Invariance

On a circular DNA molecule of length $L$, the codon advance operator $p \mapsto (p + 3) \bmod L$ partitions $\{0, \dots, L-1\}$ into $\gcd(L, 3)$ disjoint directed cycles (`3` frames when $3 \mid L$, `1` full-ring cycle when $3 \nmid L$). Within every cycle containing at least one stop codon, scanning from immediately downstream of a stop codon back to that stop codon partitions the ring into canonical stop-to-stop blocks independent of origin coordinate `0`, ensuring exact invariance under any circular origin shift $\Delta \in [0, L)$.

### 2.3 Reverse-Strand Coordinate Mapping

A reverse-strand coding block of length $\ell$ starting at index $r$ on the reverse-complement sequence maps to forward-strand 0-based half-open `[start, end)` bounds:

$$\text{start} = (L - r - \ell) \bmod L, \qquad \text{end} = (L - r) \bmod L$$

with `end = L` when `end == 0` and `start > 0`, and `wraps_origin = (start > end)` on circular constructs.

## 3. Settings Reference

| Setting | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `genetic_code` | `int` | `1` | Official assigned NCBI genetic code ID (`1–6, 9–16, 21–33`). |
| `frames` | `int \| list[int]` | `6` | Frame count (`1`, `3`, `6`) or explicit list from `[1, 2, 3, -1, -2, -3]`. |
| `min_orf_aa` | `int` | `30` | Minimum ORF length in amino acids (excluding terminal stop) for `mode="orf"`. |
| `start_codons` | `list[str] \| null` | `null` | Override initiation codons (defaults to active table's `start_codons`). |
| `allow_partial_ends` | `bool` | `false` | Allow 5'- or 3'-truncated partial ORFs in `mode="orf"`. |
| `translate_start_as_met` | `bool` | `true` | Translate recognized initiation codons as `'M'` in `cds` and `orf` modes. |
| `strip_terminal_stop` | `bool` | `true` | Strip terminal stop symbol from `cds` and `orf` peptide sequences. |
| `stop_symbol` | `str` | `"*"` | Single-character stop symbol used in conceptual frame translations. |
| `nested_orfs` | `bool` | `false` | Include internal alternative-start ORFs sharing a downstream stop codon. |
| `deterministic` | `bool` | `true` | Inherited determinism flag from `BaseToolSettings`. |
| `seed` | `int` | `0` | Inherited canonical seed from `BaseToolSettings`. |

## 4. Runnable Examples

Translate all annotated CDS features on a circular plasmid using Bacterial code 11 via CLI (`cli_name = "translate"`):

```bash
nkl translate --input-path plasmid.nkl --mode cds --genetic-code 11 --json
```

Scan a circular construct for ORFs in Python (`mode="orf"`):

```python
from nuklain.model import SequenceRecord
from nuklain.registry.spec import ActionContext
from nuklain.tools.translate import InputModel, SettingsModel, execute

plasmid = SequenceRecord.from_sequence(
    "TTTTAAATGAAACCCGGGTTTCCCAAAGGGTTTCCCAAATAA",
    id="nkl_syn_orf_demo",
    topology="circular",
)
out = execute(
    InputModel(record=plasmid, mode="orf"),
    SettingsModel(genetic_code=11, min_orf_aa=10, frames=6),
    ActionContext(),
)
assert out.count >= 1
assert out.results[0].protein.startswith("M")
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
