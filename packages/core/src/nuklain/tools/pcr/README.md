# `pcr` — 3′-Anchored In-Silico PCR Simulator

## 1. Purpose & Scope

`pcr` (`nkl pcr`) simulates polymerase chain reaction amplification on linear and circular (origin-wrapping) DNA templates using IUPAC-aware 3′-anchored hybridization scanning. It extracts the productive double-stranded linear amplicon (incorporating any 5′ primer overhang tails or engineered mismatches), remaps completely contained template features, attaches bound `Primer` metadata, records parent `ancestors` and a reversible `HistoryNode(tool="pcr", ...)` DAG step, and surfaces secondary binding or self-priming `off_targets`.

## 2. Scientific Basis & Equations

### 2.1 3′-Anchored Primer Hybridization Scan

DNA polymerases extend solely from a base-paired 3′ hydroxyl group. For each candidate 3′ template coordinate $p \in [0, L)$ on the top ($+1$) and bottom ($-1$) strands (visited strictly once across circular wrap), `pcr` verifies exact IUPAC complementarity over the terminal `min_3prime_match` nucleotides:

$$\forall j \in \{0, \dots, k_{\min}-1\}: \quad \mathrm{IUPAC}(P_{m-1-j}) \cap \mathrm{IUPAC}(T_{(p \mp j) \bmod L}) \neq \emptyset$$

It then maximizes the 3′-anchored hybridization score $\mathrm{matches} - 2\cdot\mathrm{mismatches}$ subject to $\mathrm{mismatches} \le \mathrm{max\_mismatches}$, partitioning any unpaired 5′ suffix into `tail_sequence` (`tail_len`) carried into the synthesized amplicon.

### 2.2 Productive Amplicon Geometry & Circular Origin Wrapping

On circular templates of length $L$, a converging `+1` hit starting at $s_+$ (`match_length` $L_+$) and `-1` hit ending at $e_-$ (`match_length` $L_-$) cover clockwise template span:

$$W_{\mathrm{tmpl}} = \begin{cases} L, & (e_- - s_+) \bmod L = 0 \\ (e_- - s_+) \bmod L, & \text{otherwise} \end{cases}$$

Yielding exact amplicon sequence $P_{\mathrm{fwd}} \parallel T_{\mathrm{internal}} \parallel \mathrm{rc}(P_{\mathrm{rev}})$ without duplicate hits across coordinate $0$. Candidate products exceeding `max_amplicon_bp` or lacking convergent priming raise `BiologicalFailureError`.

### 2.3 Buffer-Matched Primer $T_m$, Annealing Schedule & End Chemistry

Primer binding melting temperatures use the active polymerase's salt/dNTP/oligo profile from `configs/cloning_standards/polymerases.toml` (with explicit overrides via `tm_method`, `salt_correction`, `na_mm`, `mg_mm`, `dntp_mm`, `primer_conc_nm`). Recommended annealing temperature follows polymerase rules (`Q5`/`Phusion`: $\min(\min(T_m) + 3, 72)^\circ\text{C}$; `Taq`: $\min(T_m) - 5^\circ\text{C}$; `Platinum_II`: $60^\circ\text{C}$ universal) minus DMSO depression ($0.75\times\text{dmso\_pct}^\circ\text{C}$), emitting a warning if `annealing_temp_c` deviates beyond `tm_tolerance_c` or if `tm_diff_c > max_tm_diff_c`. Full cycling protocols are emitted in `thermocycler_program`, and amplicon `HistoryNode.params` records strand-accurate `left_end` / `right_end` chemistry (`phosphorylated = phosphorylate_primers`, default `False` for 5′-OH synthetic primers; `3prime` `"A"` overhang when `adds_3prime_a=true`, `"blunt"` otherwise).

## 3. Settings Reference

| Setting | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `min_3prime_match` | `int` | `12` | Minimum exact 3′-terminal matching bases (`4..40`). |
| `max_mismatches` | `int` | `2` | Maximum mismatches tolerated 5′ of the 3′ anchor (`0..10`). |
| `max_amplicon_bp` | `int` | `25000` | Maximum allowed productive amplicon length in bp. |
| `inherit_features` | `bool` | `true` | Inherit and coordinate-remap contained template features. |
| `polymerase` | `str` | `"Q5"` | Polymerase preset from `polymerases.toml` (`Q5`, `Phusion`, `Taq`, `Platinum_II`). |
| `annealing_temp_c` | `float \| null` | `null` | Optional experimental annealing temperature override (°C). |
| `min_binding_tm_c` | `float \| null` | `null` | Optional minimum required primer binding $T_m$ threshold (°C). |
| `max_tm_diff_c` | `float` | `5.0` | Maximum forward-vs-reverse binding $\lvert \Delta T_m \rvert$ warning threshold (°C). |
| `tm_tolerance_c` | `float` | `5.0` | Maximum $|\text{annealing\_temp\_c} - T_a^{\text{rec}}|$ warning tolerance (°C). |
| `tm_method` | `str` | `"santalucia1998"` | Nearest-neighbor $T_m$ parameter set (`santalucia1998`, `breslauer1986`). |
| `salt_correction` | `str` | `"owczarzy2008"` | Ion correction model (`owczarzy2004`, `owczarzy2008`, `santalucia1998`). |
| `dmso_pct` | `float` | `0.0` | Reaction DMSO percentage (0–10%; lowers effective $T_a$ by $0.75^\circ\text{C}/\%$). |
| `cycles` | `int` | `30` | PCR amplification cycle count (`1..50`) recorded in `thermocycler_program`. |
| `phosphorylate_primers` | `bool` | `false` | Whether primers carry synthetic 5′-phosphates (5′-OH by default). |
| `deterministic` | `bool` | `true` | Inherited determinism flag from `BaseToolSettings`. |
| `seed` | `int` | `0` | Inherited canonical seed from `BaseToolSettings`. |

## 4. Runnable Examples

Run in-silico PCR on a circular plasmid via CLI (`cli_name = "pcr"`):

```bash
nkl pcr --input-path plasmid.nkl --fwd-primer ATGGCTAGCAAAGGAAGAAG --rev-primer TTATTTGTATAGTTCATCCATGC --output-path amplicon.nkl --polymerase Q5 --json
```

Run `pcr` with a 5′-tailed primer and inspect DAG provenance in Python:

```python
from nuklain.model import SequenceRecord
from nuklain.registry.spec import ActionContext
from nuklain.tools.pcr import InputModel, SettingsModel, execute

template = SequenceRecord.from_sequence(
    "ATGGCTAGCAAAGGAAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTTAATGGGCACAAATTTTCTGTCAGTGGAGAG",
    id="pDemo",
    topology="circular",
)
res = execute(
    InputModel(
        record=template,
        fwd_primer="AAGCTTGCTAGCAAAGGAAGAAGAAC",
        rev_primer="CTCTCCACTGACAGAAAATTTGTG",
    ),
    SettingsModel(polymerase="Q5", min_3prime_match=12),
    ActionContext(),
)
assert res.record.topology == "linear"
assert res.record.history[-1].tool == "pcr"
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
