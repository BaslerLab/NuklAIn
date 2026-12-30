# `ligation` — Sticky-End, Blunt & Klenow DNA Ligation Assembly

---

## 1. Purpose & Scope

The `ligation` tool simulates T4/T7 DNA ligase phosphodiester joining across two or more linear DNA fragments (`SequenceRecord` objects, digested `DigestFragment` outputs, file paths via `input_paths`, or explicit raw sequences with `TerminalEnd` specifications). It resolves complementary 5' and 3' sticky overhangs, optional fragment 180-degree flips, blunt-end assembly, alkaline-phosphatase (CIP/rSAP) single-strand nick validation, Klenow 5' fill-in / 3' chew-back blunting, closed circular plasmid closure vs. linear concatenation, split-feature re-merging across junctions, and multi-parent `HistoryNode(tool="ligation", ...)` DAG recording.

- **Seamless `digest` -> `ligation` interoperability**: Reads `__nkl_left_end` / `__nkl_right_end` terminal metadata written by `digest`, or accepts explicit `left_end` / `right_end` overrides on `LigationFragmentSpec`.
- **Deterministic solver**: Uses lexicographically tie-broken orientation/order backtracking preferring ring closure (`circular_only=True` or natural complementary closure of the terminal fragment pair) before linear concatenation.
- **Full DAG lineage**: Embeds all contributing parental `AncestorRef` snapshots (`seq` + SHA-256) and emits `HistoryNode(tool="ligation", parents=[...])` so `checkout_state` can recover every input fragment.

---

## 2. Scientific Basis & Equations

### 2.1 Watson-Crick Overhang Complementarity & Strand Flip Invariance

Under `digest` / `ligation` conventions, each `TerminalEnd` stores:

- `overhang_type` $\in \{\text{"5prime"}, \text{"3prime"}, \text{"blunt"}\}$
- `overhang_seq`: the $5' \to 3'$ base sequence of the protruding single strand
- `phosphorylated`: boolean presence of a 5'-phosphate group

Given an upstream fragment's `right_end` $A$ and a downstream fragment's `left_end` $B$:

- **Blunt junction**: compatible iff $A.\text{overhang\_type} = B.\text{overhang\_type} = \text{"blunt"}$ and `allow_blunt=True`.
- **Sticky junction**: compatible iff:

$$A.\text{overhang\_type} = B.\text{overhang\_type} \in \{\text{"5prime"}, \text{"3prime"}\} \quad \land \quad A.\text{overhang\_seq} = \text{rc}(B.\text{overhang\_seq})$$

Because single-stranded overhangs are self-contained $5' \to 3'$ protrusions on opposite duplex strands, flipping a double-stranded fragment $180^\circ$ (`orientation = -1`) transforms its top-strand core via $\text{rc}(\cdot)$ and cleanly exchanges `left_end` $\leftrightarrow$ `right_end` while preserving both ends' `overhang_type` and `overhang_seq`.

### 2.2 Fragment Top-Strand Length Conservation Across Ligation

When top-strand sequences of fragments digested with Type II/IIS enzymes follow `[top_cut_i, top_cut_{i+1})`, every overhang's unpaired top-strand overhang bases belong to exactly one of the two adjacent fragments:

- At a **5' overhang** cut, the overhang top strand belongs to the downstream fragment (`right_frag`), whereas at a **3' overhang** cut, the overhang top strand belongs to the upstream fragment (`left_frag`).
- Consequently, direct top-strand concatenation of ordered compatible fragments reproduces exact junction phosphodiester geometry with total length:

$$L_{\text{assembled}} = \sum_{k=1}^{M} L_k$$

### 2.3 Klenow Polymerase Fill-In & 3' Exonuclease Blunting

When `allow_klenow_fill=True`, DNA Polymerase I Large (Klenow) fragment blunts incompatible sticky termini prior to blunt joining:

- **5' overhang** of length $d$: $5' \to 3'$ polymerase fills in the recessed 3' strand on a left end (already covered in stored top strand length) and extends the top strand of a `right_end` with $\text{rc}(\text{overhang\_seq})$.
- **3' overhang** of length $d$: $3' \to 5'$ proofreading exonuclease removes $d$ protruding 3' bases from the top strand of a `right_end` (`seq[:-d]`), while left-end bottom strand chewback preserves stored top-strand bases.

### 2.4 Phosphodiester Catalysis & Single-Strand Nick Rules

T4 DNA ligase requires a 5'-phosphate and 3'-hydroxyl at each phosphodiester bond (`require_5_phosphate=True`):

- Both ends phosphorylated (`True, True`): sealed double-stranded junction (`nicked = False`).
- One end phosphorylated (`True, False` or `False, True`, typical for rSAP/CIP-treated vector + phosphorylated PCR/digested insert): sealed with one single-strand nick (`nicked = True`) if `allow_nicked_ligation=True`, emitting a deterministic warning.
- Both ends unphosphorylated (`False, False`, e.g., unphosphorylated PCR amplicon + dephosphorylated rSAP vector): catalysis fails deterministically with `BiologicalFailureError` whenever `require_5_phosphate=True`, advising T4 PNK phosphorylation or phosphorylated primers.
- **Hybrid compatible scars & `DpnI` cleanup**: When distinct cohesive enzymes with matching overhangs ligate into a non-recuttable hybrid junction (e.g., `BamHI` + `BglII` $\to$ `GGATCT`), `ligation` emits a hybrid-scar warning; when any fragment originates from PCR on a circular plasmid template, it emits a `DpnI` template-cleanup advisory.

---

## 3. Settings Reference

Settings are exposed in `SettingsModel` (inheriting `deterministic: bool = True` and `seed: int = 0` from `BaseToolSettings`):

| Setting | Type | Default | Description |
| --- | --- | --- | --- |
| `allow_blunt` | `bool` | `true` | Allow blunt-end DNA ligation junctions. |
| `require_5_phosphate` | `bool` | `true` | Require at least one 5'-phosphate across every ligated junction. |
| `allow_nicked_ligation` | `bool` | `true` | Permit junctions carrying one 5'-phosphate (recording `nicked=True` and a warning). |
| `allow_klenow_fill` | `bool` | `false` | Apply Klenow 5' fill-in / 3' chew-back to blunt all non-blunt ends before assembly. |
| `circular_only` | `bool` | `false` | Require closed circular assembly; raise `BiologicalFailureError` if ends cannot close. |
| `allow_flip` | `bool` | `true` | Evaluate $180^\circ$ inverted fragment orientations (`-1`) deterministically during assembly. |
| `inherit_features` | `bool` | `true` | Remap source features onto the assembled construct and merge split features across junctions. |
| `deterministic` | `bool` | `true` | Enforce deterministic search and tie-breaking order (inherited from `BaseToolSettings`). |
| `seed` | `int` | `0` | Deterministic PRNG seed (inherited from `BaseToolSettings`). |

---

## 4. Runnable Examples

### Python API Example (`digest` -> `ligation` circular cloning)

```python
from pathlib import Path
from nuklain.model import SequenceRecord
from nuklain.registry.spec import ActionContext
from nuklain.tools.digest import InputModel as DigestInput, SettingsModel as DigestSettings, execute as run_digest
from nuklain.tools.ligation import InputModel as LigInput, SettingsModel as LigSettings, execute as run_ligation

plasmid = SequenceRecord.from_sequence(
    id="nkl_syn_backbone",
    sequence="AAAAGAATTCGGGGGGGGGGATCCAAAACCCC",
    topology="circular",
    molecule="DNA",
)
ctx = ActionContext(workspace_root=Path("."))
dig = run_digest(DigestInput(record=plasmid, enzymes=["EcoRI", "BamHI"]), DigestSettings(), ctx)
lig = run_ligation(
    LigInput(records=[frag.record for frag in dig.fragments], product_id="nkl_syn_reconstructed"),
    LigSettings(circular_only=True, allow_blunt=False),
    ctx,
)
print(lig.topology, lig.length, lig.junctions)
```

### CLI Examples (`nkl ligate`)

```bash
# Ligate digested fragment .nkl files into a closed circular plasmid
nkl ligate \
  --input-paths frag_backbone.nkl,frag_insert.nkl \
  --circular-only \
  --no-allow-blunt \
  --product-id nkl_syn_assembled \
  --output-path nkl_syn_assembled.nkl

# Blunt-clone incompatible overhang fragments via Klenow treatment
nkl ligate \
  --input-paths frag_a.nkl,frag_b.nkl \
  --allow-klenow-fill \
  --output-path nkl_syn_klenow.nkl
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
