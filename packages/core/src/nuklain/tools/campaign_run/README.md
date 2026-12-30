# Cloning Campaign Pipeline (`campaign_run`)

## Purpose & Scope

`campaign_run` orchestrates reproducible, end-to-end multi-construct cloning batches defined in `.nklplan.toml` (`schema = "nklplan/1.0"`). For a shared destination vector and an arbitrary batch of synthetic inserts (such as `nkl_syn_vec_01` and `nkl_syn_ins_001`..`250`), the pipeline:

1. Prepares the linearized vector once via `digest`, `inverse_pcr`, or `cut_coords`, preserving full upstream provenance.
2. Executes per-insert overhang primer design (`primer_design`), virtual PCR amplification (`pcr`), DNA assembly (`gibson`, `golden_gate`, or `ligation`), and translation frame/stop QC across a `ProcessPoolExecutor`.
3. Collects worker results strictly sorted by `input_index`, assigns deterministic `96`-well or `384`-well oligo plate coordinates, writes construct sequence artifacts (`.nkl`, `.dna`, `.gb`), TSV sheets (`primers_order.tsv`, `campaign_qc.tsv`), canonical `campaign_manifest.json`, and deterministic HTML/Markdown reports (`campaign_report.md`, `campaign_report.html`).

## Scientific Basis & Equations

Primer binding thermodynamics follow nearest-neighbor free energy parameters (`SantaLucia, 1998`) with polymerase-specific divalent magnesium and monovalent salt corrections (`Owczarzy et al., 2004/2008`). Isothermal overlapping homology tails target uniform melting temperatures around `[assembly].overlap_bp` (`Gibson et al., 2009`), while Type IIS assembly (`Engler et al., 2008`) evaluates overhang orthogonality and one-pot ligase mismatch fidelity using empirically measured ligation profiles (`Potapov et al., 2018`):

$$
F_{\text{overall}} = \prod_{j=1}^{J} \frac{w_{j,\text{WC}}}{w_{j,\text{WC}} + \sum_{k \neq \text{WC}} w_{j,k}}
$$

Frame verification enforces `(fusion_offset % 3) == 0` across the vector tag and insert reading frame and validates internal vs. terminal stop codons against the requested NCBI genetic code table. Output equivalence between `workers = 1` and parallel execution (`workers = N`) is invariant because worker results are keyed and ordered by `input_index`, wall-clock timestamps are omitted (`timestamp_utc = None`), and manifest digests are computed exclusively over normalized relative paths.

## Settings Reference

### Input Parameters (`InputModel`)

| Field | Type | Default | Description |
| --- | --- | --- | --- |
| `plan_path` | `str \| Path \| None` | `None` | Path to `.nklplan.toml` plan file resolved workspace-first (`ctx.workspace_root` then repo root). |
| `plan_data` | `dict \| CampaignPlan \| None` | `None` | Inline plan mapping or validated `CampaignPlan` object. |
| `out_dir` | `str \| Path \| None` | `None` | Override output directory specified by `[outputs].dir`. |

### Execution Settings (`SettingsModel`)

| Setting | Type | Default | Description |
| --- | --- | --- | --- |
| `workers_override` | `int \| None` | `None` | Override `[campaign].workers` passed to `ProcessPoolExecutor`. |
| `fail_fast` | `bool` | `false` | Abort immediately on the first biological or validation error instead of recording `FAIL` in `campaign_qc.tsv`. |
| `plate_format_override` | `"96" \| "384" \| None` | `None` | Override `[primer_settings].plate_format`. |
| `export_formats_override` | `list[str] \| None` | `None` | Override `[outputs].formats` (e.g., `["nkl", "dna", "gb"]`). |

## Runnable Examples

Create a `.nklplan.toml` specification referencing synthetic backbone `nkl_syn_vec_01.nkl` and inserts `nkl_syn_inserts.fa`:

```toml
schema = "nklplan/1.0"
campaign_name = "syn_gibson_batch"
seed = 0
workers = 4

[inputs]
backbone = "nkl_syn_vec_01.nkl"
inserts = "nkl_syn_inserts.fa"

[backbone_prep]
method = "digest"
enzymes = ["EcoRI", "BamHI"]
keep_fragment = "largest"

[assembly]
method = "gibson"
overlap_bp = 25
in_frame_check = { feature = "His6_Nterm", stop_codon_policy = "allow_one_terminal" }

[primer_settings]
target_tm = 60.0
polymerase = "Q5"
plate_format = "384"

[outputs]
dir = "campaign_out"
formats = ["nkl", "dna", "gb"]
export_primers_tsv = true
export_qc_tsv = true
export_summary_report = true
```

Run via the dedicated CLI subcommand or JSON output mode:

```bash
nkl campaign run syn_gibson.nklplan.toml --workers 8 --out-dir campaign_out --json
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
