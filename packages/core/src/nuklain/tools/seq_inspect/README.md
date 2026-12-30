# `seq_inspect` — Bounded Construct Inspector & Verification Tool

## Purpose

`seq_inspect` provides deterministic, context-bounded read-only inspection across `SequenceRecord` (`.nkl`) and disk sequence constructs without flooding LLM context windows with multi-hundred-kilobase raw DNA strings. Supported actions:

- `overview`: construct length, topology, SHA-256, GC%, feature type counts, primer count, unique REBASE cutters, and 3D chain links.
- `query_features`: paginated feature search/filter by `query`, `feature_type`, `strand`, `min_len`/`max_len`, and `[region_start, region_end)` with `offset` and `limit` (default `25`).
- `inspect_window`: bounded sequence slice (`<= 2,500` bp default) returning DNA bases, codon/CDS translation, overlapping features and primers, and restriction cut sites.
- `inspect_selection`: summarizes the user's active Workbench selection (`1-based` coords, length bp/aa, GC%, SantaLucia Tm for `12–60 bp`, bounded `<= 250 bp` DNA preview, overlapping features/primers, and restriction cuts).
- `verify_construct`: checks annotated CDS start/stop codons, premature internal stop codons, junction continuity, integrity, and forbidden internal restriction sites.
- `audit_construct`: comprehensive in-silico construct QC audit combining CDS frame/stop validation (both strands & origin-wrapping) with homopolymer run detection (`>= max_homopolymer_bp`), sliding GC window extremes (`<25%` or `>75%` over `gc_window_bp`), O(N) direct/inverted exact repeats (`>= min_repeat_bp`), Type IIS domestication checks (`BsaI`/`BsmBI`/`BbsI`/`SapI`), and Dam/Dcm methylation advisories, emitting a scored `qc_report`.
- `diff_history`: compares the active construct state against a historical `target_op_id` via `nuklain.history.dag`.
- `export_protocol`: renders deterministic wet-lab bench cloning reactions, enzyme/primer tables, colony PCR sizes, and Materials & Methods prose (`markdown`, `html`, or `json`).

## Scientific Basis

Coordinate filtering and window extraction use 0-based half-open `[start, end)` modular ring arithmetic across linear and origin-wrapping circular intervals (`CircularInterval`). Coding-region verification and translation apply official NCBI genetic code tables (`1`–`33`). The `audit_construct` pipeline scans sliding GC% windows, homopolymer tracts, O(N) k-mer direct and reverse-complement inverted repeats, REBASE Type IIS recognition motifs (`BsaI`, `BsmBI`, `BbsI`, `SapI`), and Dam (`GATC`) / Dcm (`CCWGG`) methylation overlaps against common cloning enzyme sites. Historical diffing uses reversible forward/reverse patches from `nuklain.history.dag`.

## Settings

| Setting | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `max_window_bp` | `int` | `2500` | Maximum allowed slice width in bp for `inspect_window` (`1..50,000`). |
| `genetic_code` | `int` | `11` | Official NCBI genetic code table ID (`1..33`) used for CDS verification and translation. |
| `enzyme_catalog` | `str` | `"configs/enzymes/rebase_commercial.toml"` | Restriction enzyme catalog path or name. |
| `default_forbidden_enzymes` | `list[str]` | `["BsaI", "BsmBI", "BbsI", "Esp3I"]` | Default forbidden internal sites checked by `verify_construct`. |
| `max_cut_sites_overview` | `int` | `25` | Maximum unique-cutter summaries returned in `overview`. |
| `deterministic` | `bool` | `true` | Inherited determinism flag from `BaseToolSettings`. |
| `seed` | `int` | `0` | Inherited canonical seed from `BaseToolSettings`. |

## Examples

Inspect overview or query features from CLI (`cli_name = "seq-inspect"`):

```bash
nkl seq-inspect --input-path plasmid.nkl --action overview --json
nkl seq-inspect --input-path plasmid.nkl --action query_features --feature-type CDS --limit 25 --json
nkl seq-inspect --input-path plasmid.nkl --action inspect_window --start 0 --end 120 --json
nkl seq-inspect --input-path plasmid.nkl --action audit_construct --json
```

Verify a construct and export a Markdown cloning protocol in Python:

```python
from nuklain.model import SequenceRecord
from nuklain.registry.spec import ActionContext
from nuklain.tools.seq_inspect import InputModel, SettingsModel, execute

rec = SequenceRecord.from_sequence("ATGGCTAAATAA", id="pTest", topology="circular")
res = execute(InputModel(record=rec, action="overview"), SettingsModel(), ActionContext())
assert res.length == 12
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
