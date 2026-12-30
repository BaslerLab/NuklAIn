# Gibson & Terminal-Homology Assembly (`gibson`)

## 1. Purpose & Scope

The `gibson` tool simulates seamless homology-directed DNA assembly across two or more linear or circular DNA fragments (`InputModel`), producing a verified circular or linear `SequenceRecord` (`OutputModel`) with remapped annotations, deduplicated overlap regions, optional homology-tail PCR primer pairs, optional CDS reading-frame checks, and full multi-parent history DAG provenance.

When input fragments already share exact terminal overlaps within `[min_overlap_bp, max_overlap_bp]`, `gibson` solves the directed suffix-prefix overlap graph for an optimal closed cycle (`circular_output = true`) or open linear path (`circular_output = false`). When native terminal overlaps are absent and `design_primers = true`, it deterministically bridges consecutive fragments in input order using split homology tails of length `min_overlap_bp`.

## 2. Scientific Basis & Equations

1. **Directed Suffix-Prefix Overlap Graph** (Gibson et al., 2009, *Nat Methods* 6:343–345):
   For every ordered pair of oriented fragments $(u, v)$ with sequences $S_u, S_v$ of lengths $L_u, L_v$, the exact overlap weight $k(u, v)$ is the largest integer in
   $$[\text{min\_overlap\_bp},\; \min(\text{max\_overlap\_bp}, L_u - 1, L_v - 1)]$$
   such that $S_u[L_u - k : L_u] = S_v[0 : k]$.
2. **Seamless Junction Deduplication**:
   Along a closed Hamiltonian cycle $(v_0, \dots, v_{N-1})$ with junction overlaps $(k_0, \dots, k_{N-1})$, each fragment contributes $S_{v_m}[0 : L_{v_m} - k_m]$ so junction sequences appear exactly once and the assembled length is $L_{\text{total}} = \sum_{m=0}^{N-1} (L_{v_m} - k_m)$. Candidate solutions are ranked deterministically by total overlap sum, minimum junction overlap, reverse-complement flip count, and canonical fragment index order.
3. **Thermodynamic Primer Design, Bridging & 50 °C Overhang QC**:
   When `design_primers = true`, binding cores in $[\text{min\_primer\_len}, \text{max\_primer\_len}]$ are evaluated using SantaLucia (1998) nearest-neighbor thermodynamics and Owczarzy et al. (2008) salt corrections parameterized from `configs/cloning_standards/polymerases.toml` (`polymerase`), selecting lengths closest to `target_tm`. Every junction's overlap sequence is screened on both strands for $50\;^\circ\text{C}$ ssDNA hairpin stability (warning when $\Delta G_{50} < -4.0\;\mathrm{kcal/mol}$) and overlap $T_m$. Fragments are also checked for internal homologous repeats ($\ge 16\;\mathrm{bp}$ direct or inverted) outside native terminal junctions, and `recommended_kinetics` reports NEB HiFi isothermal guidelines (`15-20 bp / 15 min @ 50 C / 1:2` for 2–3 parts vs. `25-30 bp / 60 min @ 50 C / 1:1` for 4+ parts or `part_kind="ssdna_oligo"` bridging).
4. **Multi-Parent Provenance**:
   The output `SequenceRecord` records `HistoryNode(tool="gibson", parents=[...], timestamp_utc=None)` and embeds all parent sequence `AncestorRef` entries while remapping non-terminal features modulo circular origin or linear offset.

## 3. Settings Reference

| Setting | Type | Default | Description |
| --- | --- | --- | --- |
| `min_overlap_bp` | `int` | `20` | Minimum exact terminal homology overlap (bp) required at each junction. |
| `max_overlap_bp` | `int` | `80` | Maximum exact terminal homology overlap (bp) considered per junction. |
| `circular_output` | `bool` | `true` | Assemble fragments into a circular plasmid (`true`) or linear molecule (`false`). |
| `allow_flip` | `bool` | `true` | Allow reverse-complementing fragments to satisfy terminal overlaps. |
| `design_primers` | `bool` | `false` | Generate forward/reverse Gibson amplification primers (bridges non-overlapping parts). |
| `target_tm` | `float` | `60.0` | Target binding-core melting temperature (°C) for designed primers. |
| `polymerase` | `str` | `"Q5"` | Polymerase buffer preset name in `configs/cloning_standards/polymerases.toml`. |
| `tm_method` | `TmMethod` | `"santalucia1998"` | Thermodynamic Tm formula (`"santalucia1998"`, `"breslauer1986"`, `"wallace"`). |
| `salt_correction` | `SaltCorrection` | `"owczarzy2008"` | Salt correction model (`"owczarzy2008"`, `"santalucia1998"`, `"schildkraut1965"`). |
| `min_primer_len` | `int` | `18` | Minimum template-binding primer length (nt) before homology tail addition. |
| `max_primer_len` | `int` | `32` | Maximum template-binding primer length (nt) before homology tail addition. |
| `check_frame` | `bool` | `false` | Validate translation reading frame of every annotated `CDS` on the product. |
| `require_frame_ok` | `bool` | `false` | Raise `BiologicalFailureError` if any CDS fails frame checking. |
| `inherit_features` | `bool` | `true` | Remap non-terminal features onto the assembled construct and deduplicate junction copies. |
| `genetic_code` | `int` | `1` | NCBI translation table ID used by `check_frame`. |
| `allow_internal_stops` | `bool` | `false` | Permit internal stop codons when `check_frame` evaluates CDS integrity. |

## 4. Runnable Examples

Assemble two synthetic overlapping fragments (`nkl_syn_vec.gb` and `nkl_syn_ins.gb`) via the `nkl` CLI:

```bash
nkl gibson \
  --input-paths nkl_syn_vec.gb \
  --input-paths nkl_syn_ins.gb \
  --min-overlap-bp 20 \
  --circular-output \
  --check-frame \
  --output-path nkl_syn_assembled.nkl
```

Design bridging homology-tail primers for two non-overlapping fragments in Python:

```python
from pathlib import Path
from nuklain.model import SequenceRecord
from nuklain.registry.spec import ActionContext
from nuklain.tools.gibson import InputModel, SettingsModel, execute

vec = SequenceRecord.from_sequence("A" * 60 + "CGTACGTAGCTA" * 5, id="nkl_syn_vec", topology="linear")
ins = SequenceRecord.from_sequence("ATG" + "GCT" * 20 + "TAA", id="nkl_syn_ins", topology="linear")

result = execute(
    InputModel(fragments=[vec, ins]),
    SettingsModel(design_primers=True, target_tm=60.0, min_overlap_bp=20),
    ActionContext(workspace_root=Path(".")),
)
assert result.bridged_without_native_overlap is True
assert len(result.primers) == 2
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
