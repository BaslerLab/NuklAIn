# `seq_edit` — Circular & Linear Sequence Editor

## Overview

`seq_edit` performs immutable, coordinate-safe sequence, annotation, and provenance edits on DNA, RNA, and protein `SequenceRecord` constructs (`nkl/1.0`):

- **Sequence & Coordinate Edits**: `slice`, `insert`, `delete`, `replace`, `revcomp` (full-construct or sub-interval inversion), and `set_origin` (circular plasmid rotation).
- **Silent Codon Mutagenesis (`silent_site`)**: Synonymously removes restriction sites inside annotated `+1`/`-1` CDS features (`site_action="domesticate"` or `"remove"`) or silently engineers diagnostic watermark sites (`"introduce"` or `"watermark"`) using `configs/features/linkers_tags.toml` codon weights while guaranteeing zero amino-acid changes across every CDS on the construct.
- **Annotations**: `annotate` (`add`, `update`, `remove`) supporting origin-spanning intervals (`start > end`) on circular sequences.
- **Provenance Time-Travel**: `history_restore` (branching or direct DAG checkout) and `history_diff` (state comparison between any two history nodes).

## Scientific Basis

Every coordinate calculation uses half-open `[start, end)` modular arithmetic on a ring of length $L$:

- **Origin-Spanning Features**: When $start > end$ on a circular sequence, the covered interval represents $[start, L) \cup [0, end)$. Insertions, deletions, replacements, rotations (`set_origin`), and reverse-complements (`revcomp`) transform both contiguous and origin-wrapping features and primer binding intervals consistently.
- **Reversible Delta DAG**: Each mutation emits a `HistoryNode` storing `fwd` and `rev` patches (`ins`, `del`, `rep`, `rot`, `feat_add`, `feat_del`), enabling $< 1\text{ ms}$ non-destructive state checkout via `nuklain.history.dag`.
- **Reading-Frame Guard**: Non-multiple-of-3 insertions, deletions, or replacements overlapping a `CDS` annotation emit deterministic frameshift warnings when `shift_reading_frames` is enabled.

## Settings

| Setting | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `preserve_features` | `bool` | `true` | Preserve and remap features and primers across edits. |
| `shift_reading_frames` | `bool` | `true` | Emit deterministic warnings when an indel inside a `CDS` shifts the reading frame. |
| `target_op_id` | `str \| null` | `null` | Default target operation ID for `history_restore` and `history_diff`. |
| `branch_on_restore` | `bool` | `true` | Append a branching `HistoryNode` on restore instead of rewinding `head_op`. |
| `deterministic` | `bool` | `true` | Inherited determinism flag from `BaseToolSettings`. |
| `seed` | `int` | `0` | Inherited canonical seed from `BaseToolSettings`. |

## Examples

Rotate a circular plasmid's origin to base 120 via CLI (`cli_name = "edit"`):

```bash
nkl edit --input-path plasmid.nkl --output-path rotated.nkl --operation set_origin --position 120
```

Insert bases and restore a historical state in Python:

```python
from nuklain.model import SequenceRecord
from nuklain.registry.spec import ActionContext
from nuklain.tools.seq_edit import InputModel, SettingsModel, execute

rec = SequenceRecord.from_sequence("ATGCGATCGATC", id="pDemo", topology="circular")
step1 = execute(
    InputModel(record=rec, operation="insert", position=4, sequence="AAAA"),
    SettingsModel(),
    ActionContext(),
).record
restored = execute(
    InputModel(record=step1, operation="history_restore", target_op_id="__root__"),
    SettingsModel(branch_on_restore=True),
    ActionContext(),
).record
assert restored.sequence_str() == rec.sequence_str()
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
