# High-Throughput Campaign & Plate Wizard (`high_throughput_campaign`)

## Purpose

Generates combinatorial cloning matrices (`vectors × inserts × edits`) across 96-well (`A01`–`H12`) or 384-well (`A01`–`P24`) plates, performs batched assembly and GC/junction QC, builds a structured `plate_heatmap`, and exports a cherry-pick / primer order CSV, self-contained HTML QC summary report, and `.nkl.json` construct archive.

## Outputs

- **Plate Heatmap**: Row/column grid and well QC records (`well`, `construct_name`, `status`, `score`, `gc_pct`, `junction_ok`).
- **CSV Artifact**: Cherry-pick and primer synthesis order CSV.
- **HTML QC Report**: Self-contained campaign summary HTML report with pass/warn/fail counts and per-well QC table.
- **`.nkl.json` Archive**: Portable NuklAIn bundle of assembled constructs and well metadata.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
