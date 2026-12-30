# `connectors` (`nkl fetch`) — Biological Database, Bundled Vector & BLAST Connectors

## 1. Purpose & Scope

The `connectors` tool (exposed on the CLI as `nkl fetch`) provides a declarative, deterministic interface for searching and retrieving sequences, annotations, and 3D structure references across public repositories and offline workspace resources:

- **Offline Bundled Vector Library (`vector_library`)**: Search and load 36 curated standard cloning, bacterial expression, CRISPR, mammalian, yeast shuttle, and MoClo vectors from `configs/vectors/` (`vectors_index.toml`) filtered by resistance, origin, promoter, host, or fusion tags.
- **Addgene Plasmid Repository (`addgene`)**: Fetch public Addgene plasmid GenBank/sequence records by plasmid ID (or full REST v1 metadata when `ADDGENE_API_KEY` is configured), storing attribution URLs cleanly in feature qualifiers and disk cache.
- **NCBI Entrez (`ncbi`)**: Run `action="search"` (`esearch.fcgi` + `esummary.fcgi`) by organism, gene, or keyword and `action="fetch"` for full accessions or **targeted chromosomal locus extraction** (`seq_start`, `seq_stop`, `flank_bp`, `strand`) with remapped GenBank features.
- **Ensembl REST (`ensembl`)**: Resolve gene symbols (`lookup/symbol`) and fetch genomic, cDNA, CDS, or protein sequences plus exon/CDS annotations (`sequence/id`, `overlap/id`).
- **UniProtKB, RCSB PDB & AlphaFold DB (`uniprot`, `rcsb_pdb`, `alphafold_db`)**: Retrieve protein sequences, domains, and `Structure3DRef` mappings.
- **Dual Local + Remote BLAST (`local_blast` & `ncbi_blast`)**: Run `<1 s` offline homology searches (`blastn`, `blastp`, `tblastn`, `blastx`, `tblastx`) against workspace/genome `.fa`/`.gb`/`.nkl` files (invoking local BLAST+ when installed or deterministic 6-frame k-mer seeding + `Bio.Align.PairwiseAligner` extension), alongside remote NCBI QBlast (`ncbi_blast`).

All responses are persisted in `<workspace_root>/.nuklain/cache/connectors/` via SHA-256 disk caching and support `offline_fixture` replay as well as `httpx.BaseTransport` injection.

## 2. Scientific Basis & Equations

### 2.1 Deterministic Cache Addressing & Freshness Model
Every normalized query specification $Q = (\text{action}, \text{provider}, \text{accession}, \text{query}, \text{locus}, \text{database}, \text{program}, \text{max\_hits}, H(\text{query}), H(\text{fixture}))$ is serialized using canonical sorted-key JSON (`canonical_json_dumps`) and hashed via SHA-256:

$$
k_{\text{cache}} = \text{SHA256}\big(\mathrm{canonical\_json}(Q)\big)
$$

A cached disk artifact at `.nuklain/cache/connectors/<k_cache>.json` is valid when `use_cache = true`, `cache_ttl_hours > 0`, and elapsed age satisfies:

$$
0 \le \frac{t_{\text{now}} - t_{\text{stored}}}{3600} \le \text{cache\_ttl\_hours}
$$

### 2.2 Alignment Statistics, Locus Projection & Local Seeding
For BLAST HSPs (`ncbi_blast` and `local_blast`), identity, query coverage, and Karlin-Altschul $E$-value estimates are computed as:

$$
\text{identity\_pct} = \frac{100 \cdot N_{\text{id}}}{L_{\text{aln}}}, \qquad \text{query\_cover\_pct} = \frac{100 \cdot (|q_{\text{end}} - q_{\text{start}}| + 1)}{L_Q}, \qquad E \approx m \cdot n \cdot 2^{-S'}
$$

Targeted chromosomal slices (`seq_start`, `seq_stop`, `flank_bp`) project 1-based genomic features `[f_start, f_end)` onto local `[0, slice_len)` coordinates and invert strands consistently when `strand = 2` (minus strand).

## 3. Settings Reference

Settings are resolved cleanly via `SettingsModel` (`ActionSpec` / CLI `--<setting>` / `[tools.connectors]` in `.nuklain/config.toml`):

| Setting | Type | Default | Description |
| --- | --- | --- | --- |
| `blast_program` | `Literal` | `"blastn"` | BLAST algorithm (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`). |
| `cache_ttl_hours` | `float` | `24.0` | Disk cache entry lifetime in hours (`0` forces bypass). |
| `timeout_s` | `float` | `30.0` | HTTP request timeout in seconds for remote REST endpoints. |
| `max_hits` | `int` | `10` | Maximum number of ranked BLAST or search hits returned (`1..500`). |
| `use_cache` | `bool` | `true` | Enable reading/writing `.nuklain/cache/connectors/` cache artifacts. |
| `deterministic` | `bool` | `true` | Keep `OutputModel` free of non-deterministic wall-clock metadata. |
| `seed` | `int` | `0` | Deterministic PRNG seed reserved for pipeline compatibility. |

## 4. Runnable Examples

### CLI Usage

```bash
# Search bundled standard plasmids by resistance and origin
nkl fetch --action search --provider vector_library --resistance KanR --ori ColE1 --json

# Load a bundled vector into the workspace as an annotated .nkl construct
nkl fetch --action fetch --provider vector_library --accession pET28a --output-path pET28a.nkl

# Offline tblastn ortholog hunt against a workspace bacterial genome
nkl fetch --action blast --provider local_blast --blast-program tblastn --sequence MSKGEELFTGVVPIL --subject-paths genome.gb --json
```

### Python SDK Usage

```python
from pathlib import Path
from nuklain.registry import ActionContext
from nuklain.tools.connectors import InputModel, SettingsModel, execute

vec_out = execute(
    InputModel(action="fetch", provider="vector_library", accession="pET-28a(+)"),
    SettingsModel(),
    ActionContext(workspace_root=Path(".")),
)
print(vec_out.record.id, vec_out.record.current.length)
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
