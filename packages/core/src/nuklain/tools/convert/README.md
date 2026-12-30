# `convert` — Multi-Format Sequence & Provenance Converter

## Overview

`convert` translates sequence records, annotations, primers, and cloning provenance graphs deterministically across all NuklAIn-supported formats:

- **Native Compact JSON** (`.nkl`, `.nkl.gz`): Full `nkl/1.0` schema including 80-column chunked sequences, features, primers, 3D links, ancestors, and reversible history DAG patches.
- **SnapGene Binary** (`.dna`, `.rna`, `.prot`): Bidirectional conversion via `sgffp` preserving sequences, topology, methylation flags, notes, features, primers, and TLV/LZMA cloning history trees.
- **INSDC Flatfiles** (`.gb`, `.gbk`, `.embl`): Full feature tables including origin-spanning circular `join(...)` and `complement(join(...))` intervals, qualifiers, and optional structured cloning history summaries.
- **OpenCloning JSON** (`.oc.json`): LinkML-compatible provenance graph and embedded `TextFileSequence` serialization.
- **GFF3** (`.gff3`), **FASTA / Multi-FASTA** (`.fa`, `.fasta`, `.fna`, `.faa`), and **TSV / CSV** summary tables (`.tsv`, `.csv`).

## Scientific Basis

Format semantics adhere to standard community data specifications:

- **Circular Interval Wrapping**: Internal coordinates use 0-based half-open intervals `[start, end)` mapped to 1-based inclusive INSDC/GFF3 coordinates (`[start + 1, end]`). Circular origin-wrapping features (`start > end`) map to `join(start+1..L, 1..end)` or `complement(join(start+1..L, 1..end))` in GenBank/EMBL and `start+1 .. L+end` in GFF3.
- **SnapGene Binary TLV/LZMA**: Uses `sgffp` to decode and encode uncompressed/compressed sequence blocks (`0`, `1`, `21`, `32`), features (`10`), primers (`5`), notes (`6`), and history trees/snapshots (`7`, `11`, `30`).
- **OpenCloning Provenance DAG**: Maps `AncestorRef` leaves and `HistoryNode` operations onto LinkML `sequences`, `sources`, and `primers` collections.

## Settings

| Setting | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `to_format` | `str` | `"nkl"` | Target format (`nkl`, `nkl.gz`, `snapgene`, `genbank`, `embl`, `fasta`, `gff3`, `opencloning`, `tsv`, `csv`). |
| `embed_ancestors` | `bool` | `true` | Embed full ancestor sequences inside `.nkl` and `.oc.json` outputs. |
| `include_history` | `bool` | `true` | Preserve cloning history DAG/tree or comment summaries on export. |
| `line_width` | `int` | `80` | Sequence wrap width in characters for FASTA/GFF3 output (`0` disables wrapping). |
| `gzip` | `bool` | `false` | Compress native `.nkl` output with gzip (`.nkl.gz`). |
| `deterministic` | `bool` | `true` | Inherited determinism flag from `BaseToolSettings`. |
| `seed` | `int` | `0` | Inherited canonical seed from `BaseToolSettings`. |

## Examples

Convert a GenBank plasmid to native `.nkl`:

```bash
nkl convert --input-path tests/fixtures/origin_spanning.gb --output-path out.nkl --to-format nkl
```

Convert a SnapGene `.dna` construct to OpenCloning `.oc.json` via Python:

```python
from pathlib import Path
from nuklain.registry.spec import ActionContext
from nuklain.tools.convert import InputModel, SettingsModel, execute

result = execute(
    InputModel(input_path=Path("plasmid.dna"), output_path=Path("plasmid.oc.json")),
    SettingsModel(to_format="opencloning", include_history=True),
    ActionContext(),
)
assert result.record_count == 1
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
