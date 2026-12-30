# `primer_design` — Nearest-Neighbor Primer & Mutagenesis Designer

## 1. Purpose & Scope

`primer_design` (`nkl primers`) designs thermodynamically balanced oligonucleotide primer pairs, sequencing primer-walk sets, and checks primer pools across five cloning workflows on linear and circular origin-wrapping templates:

- **`pair`**: Standard PCR amplification of `[target_start, target_end)` (including circular origin-wrapping targets where `target_start > target_end`) with optional external flanking window `flank_bp` and selectable `engine` (`"nuklain_thal"` or `"primer3_core"` via `primer3.bindings.design_primers`).
- **`overhang`**: 5′-tailed cloning or assembly primers (`fwd_tail`, `rev_tail`, or automatic `fwd_enzyme`/`rev_enzyme` restriction tails padded with REBASE `min_5prime_flank_bp` clamps and optional `in_frame` coding spacers), reporting binding/full $T_m$, chimeric snapback check, and full secondary-structure QC.
- **`sdm`**: Site-directed mutagenesis primers introducing substitutions, insertions, or deletions at `mutation_pos` with `alt_sequence`, supporting both QuikChange-style `"overlapping"` primers and NEB Q5 `"back_to_back"` inverse-PCR primers.
- **`check_pool`**: Evaluates 2–32 multiplexed primers (`pool_primers`) across the full $N \times N$ homodimer/heterodimer matrix and pool $T_m$ spread.
- **`sequencing`**: Designs tiled Sanger sequencing walk primers across `[target_start, target_end)` (or the full construct when omitted) with configurable `read_length_bp` and `walk_overlap_bp`, optional `bidirectional` sense/antisense reads, and `include_flanking_junctions` primers placed `50–150 bp` upstream/downstream of cloning junctions when space permits. Reports `sequencing_primers`, `sequencing_coverage_pct`, and `uncovered_intervals`.

Results optionally export vendor-formatted oligo synthesis order sheets (`order_sheet_path`, `order_vendor`) with automatic HPLC/PAGE purification thresholds.

## 2. Scientific Basis & Equations

### 2.1 Nearest-Neighbor Duplex Melting Temperature ($T_m$)

Following **SantaLucia (1998)** (or **Breslauer et al., 1986** when `tm_method = "breslauer1986"`), oligonucleotide hybridization enthalpy $\Delta H^\circ$ and entropy $\Delta S^\circ$ sum dinucleotide steps plus terminal initiation and self-complementarity symmetry corrections:

$$T_m^{(1\,\mathrm{M}\;\mathrm{Na}^+)} = \frac{\Delta H^\circ}{\Delta S^\circ + R \ln\!\left(\frac{C_T}{f_{\mathrm{sym}}}\right)} - 273.15$$

where $R = 1.9872\;\mathrm{cal\cdot mol^{-1}\cdot K^{-1}}$, $C_T$ is total primer strand concentration, and $f_{\mathrm{sym}} = 1$ for self-complementary oligos or $4$ otherwise.

### 2.2 Salt & Divalent Cation Corrections

- **SantaLucia (1998)** (`salt_correction = "santalucia1998"`): Converts free $\mathrm{Mg^{2+}}$ via von Ahsen et al. (2001), $[\mathrm{Na}_{\mathrm{eq}}^+] = [\mathrm{Na}^+] + 120\sqrt{\max(0, [\mathrm{Mg}^{2+}] - [\mathrm{dNTP}])}$ (mM), adjusting entropy by $\Delta S^\circ_{\mathrm{corr}} = \Delta S^\circ + 0.368(N - 1)\ln[\mathrm{Na}_{\mathrm{eq}}^+]$.
- **Owczarzy et al. (2004)** (`salt_correction = "owczarzy2004"`): Empirical $1/T_m$ correction for GC fraction $f_{\mathrm{GC}}$ and $\ln[\mathrm{Na}_{\mathrm{eq}}^+]$:
  $$\frac{1}{T_m} = \frac{1}{T_m^{(1\,\mathrm{M})}} + (4.29 f_{\mathrm{GC}} - 3.95)\times 10^{-5}\ln[\mathrm{Na}_{\mathrm{eq}}^+] + 9.40\times 10^{-6}(\ln[\mathrm{Na}_{\mathrm{eq}}^+])^2$$
- **Owczarzy et al. (2008)** (`salt_correction = "owczarzy2008"`): Solves dNTP-chelated free $[\mathrm{Mg}^{2+}]_{\mathrm{free}}$ ($K_a = 3\times 10^4\;\mathrm{M}^{-1}$) and evaluates the competition ratio $R_{\mathrm{ion}} = \sqrt{[\mathrm{Mg}^{2+}]_{\mathrm{free}}}/[\mathrm{Mon}^+]$.

### 2.3 Secondary Structure, 3′-Anchor Off-Targets & Snapback QC

Intramolecular hairpins, homodimers, heterodimers, chimeric tail snapback folding (`max_snapback_dg`), and 3′-pentamer duplex stability (`end_stability_dg`, optimal target window `[-9.5, -5.0]` kcal/mol) are computed at $37\;^\circ\mathrm{C}$ using Primer3's Thal thermodynamic alignment engine (`calc_hairpin`, `calc_homodimer`, `calc_heterodimer`, `calc_end_stability`). Candidate primers are additionally scanned cyclically across the template and any `background_sequences`, `background_paths`, or `background_construct_ids` for unintended `off_target_anchor_bp`-mer 3′ mispriming hits. Individual primers are ranked deterministically by `(penalty, start, length, sequence)`:

$$\mathrm{penalty}(p) = \lvert T_m^{\mathrm{bind}}(p) - T_m^{\mathrm{target}} \rvert + P_{\mathrm{hairpin}} + P_{\mathrm{homodimer}} + P_{\mathrm{end\_stab}} + P_{\mathrm{snapback}} + P_{\mathrm{off\_target}} + \varepsilon_{\mathrm{tie}}$$

### 2.4 Sanger Sequencing Primer-Walk Tiling (`mode = "sequencing"`)

For Sanger primer walking across an interval of length $L_{\mathrm{target}}$ (including circular origin-wrapping intervals), each forward primer with 3′-end coordinate $u_i$ yields a read covering $[u_i,\, u_i + R)$ and each reverse primer with 3′-end coordinate $v_j$ covers $[v_j - R,\, v_j)$, where $R = \mathrm{read\_length\_bp}$ and step size $S = R - \mathrm{walk\_overlap\_bp}$. When `include_flanking_junctions = true` and flanking space permits, initial junction primers are anchored $50\text{–}150\;\mathrm{bp}$ upstream of `target_start` ($+1$) and downstream of `target_end` ($-1$). Every candidate is scored within the $55\text{–}65\;^\circ\mathrm{C}$ $T_m$ window, GC%, 3′-clamp, hairpin/homodimer QC, and template/background 3′-anchor off-target screening, and the union of clipped reads yields `sequencing_coverage_pct` and any `uncovered_intervals`.

## 3. Settings Reference

Presets in `configs/cloning_standards/polymerases.toml` (`Q5`, `Phusion`, `Taq`, `Platinum_II`) supply default `na_mm`, `mg_mm`, `dntp_mm`, `primer_conc_nm`, and `target_tm` values unless explicitly overridden.

| Setting | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `engine` | `str` | `"nuklain_thal"` | Primer selection backend (`"nuklain_thal"` or `"primer3_core"`). |
| `target_tm` | `float` | `60.0` | Target template-binding melting temperature (°C). |
| `tm_method` | `str` | `"santalucia1998"` | Nearest-neighbor table (`santalucia1998`, `breslauer1986`). |
| `salt_correction` | `str` | `"owczarzy2008"` | Ion correction model (`owczarzy2004`, `owczarzy2008`, `santalucia1998`). |
| `polymerase` | `str` | `"Q5"` | Polymerase preset from `polymerases.toml` (`Q5`, `Phusion`, `Taq`, `Platinum_II`). |
| `na_mm` | `float` | `50.0` | Monovalent cation concentration (mM). |
| `mg_mm` | `float` | `2.0` | Divalent $\mathrm{Mg^{2+}}$ concentration (mM). |
| `dntp_mm` | `float` | `0.2` | Total dNTP concentration (mM). |
| `primer_conc_nm` | `float` | `500.0` | Oligonucleotide strand concentration (nM). |
| `min_len` | `int` | `18` | Minimum template-binding length (nt). |
| `max_len` | `int` | `32` | Maximum template-binding length (nt). |
| `max_hairpin_tm` | `float` | `47.0` | Maximum acceptable intramolecular hairpin $T_m$ (°C). |
| `min_dimer_dg` | `float` | `-6.0` | Minimum acceptable homodimer/heterodimer $\Delta G_{37}$ (kcal/mol). |
| `min_end_stability_dg` | `float` | `-9.5` | Lower 3′-pentamer $\Delta G_{37}$ threshold flagging non-specific 3′ mispriming. |
| `max_end_stability_dg` | `float` | `-5.0` | Upper 3′-pentamer $\Delta G_{37}$ target bound. |
| `off_target_anchor_bp` | `int` | `8` | 3′-anchor k-mer length scanned against template/background off-target sites. |
| `max_snapback_dg` | `float` | `-5.0` | Chimeric 5′-tail snapback hairpin $\Delta G_{37}$ threshold (kcal/mol). |
| `order_vendor` | `str` | `"IDT"` | Target oligo vendor format (`IDT`, `Eurofins`, `Microsynth`, `Twist`). |
| `purification_threshold_nt` | `int` | `60` | Oligo length threshold switching desalted to HPLC/PAGE purification. |
| `phosphorylate_primers` | `bool` | `false` | Add 5′-phosphate `/5Phos/` modification to exported oligo order sheets. |
| `gc_clamp` | `bool` | `true` | Prefer primers ending with a 3′ G or C clamp. |
| `max_candidates` | `int` | `5` | Number of ranked pairs and per-strand candidates returned. |
| `deterministic` | `bool` | `true` | Inherited determinism flag from `BaseToolSettings`. |
| `seed` | `int` | `0` | Inherited canonical seed from `BaseToolSettings`. |

## 4. Runnable Examples

Design overhang cloning primers on a circular construct via CLI (`cli_name = "primers"`):

```bash
nkl primers --input-path plasmid.nkl --mode overhang --target-start 120 --target-end 780 --fwd-tail AAGCTTAGGCCT --rev-tail GGATCCAAGCTT --polymerase Q5 --json
```

Design `back_to_back` SDM primers introducing a substitution in Python:

```python
from nuklain.model import SequenceRecord
from nuklain.registry.spec import ActionContext
from nuklain.tools.primer_design import InputModel, SettingsModel, execute

template = SequenceRecord.from_sequence("ATGGCTAGCAAAGGAAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTTAATGGGCACAAATTTTCTGTCAGTGGAGAG", id="pDemo", topology="circular")
res = execute(
    InputModel(record=template, mode="sdm", sdm_style="back_to_back", mutation_pos=30, alt_sequence="TTT"),
    SettingsModel(polymerase="Q5", min_len=18, max_len=28),
    ActionContext(),
)
assert res.best_pair is not None
assert res.best_pair.forward.tail_sequence == "TTT"
```

Design bidirectional Sanger sequencing walk & junction primers via CLI:

```bash
nkl primers --input-path plasmid.nkl --mode sequencing --target-start 200 --target-end 1600 --read-length-bp 700 --walk-overlap-bp 120 --order-sheet-path seq_orders.tsv --json
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
