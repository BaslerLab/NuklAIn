---
name: wetlab_protocol_writer
description: Generate quantitative bench protocols (Ta C, stock uL mixes, enzyme opt_temp_c, gel %, controls) strictly from export_protocol.
triggers: [protocol, materials and methods, bench, pipetting, thermocycler, export_protocol, oligo order]
---

# Quantitative Wet-Lab Protocol Writer Playbook

## Grounded Protocol Generation Rule

- **NEVER invent** annealing temperatures, pipetting volumes, digestion temperatures, or gel band sizes by hand.
- **ALWAYS call `seq_inspect(action="export_protocol", protocol_format="markdown"|"html"|"json")`** (or `digest(action="suggest_diagnostic")`) and ground your response strictly in the returned protocol and `output_path`.

## Required Quantitative Elements to Verify & Present

1. **PCR Thermocycler Table:**
   - Polymerase (`Q5`, `Phusion`, `Taq`, `Platinum_II`), initial denaturation, cycle denaturation, computed `effective_ta_c` / `recommended_ta_c` (reflecting `-0.6 °C / % DMSO`), exact extension time (`ceil(kb * extension_sec_per_kb)` at polymerase `extension_temp_c`), and final extension + `4 °C` hold.
2. **Digestion Conditions:**
   - Actual enzyme `opt_temp_c` (`25 °C` for `SmaI`, `55 °C` for `BsmBI`, `37 °C` standard), `heat_inactivation_temp_c` / column cleanup, and `DpnI` template removal step after PCR from Dam+ plasmid DNA.
3. **Molar Mass & Pipetting Table:**
   - `pmol -> ng` insert/vector masses from actual construct lengths (e.g. `100 ng` vector + `1:2` or `1:1` insert ratios), and `µL` volumes when stock concentrations (`ng/µL`) are supplied.
4. **Agarose Gel & Controls Box:**
   - Recommended agarose % (`0.8%`, `1.2%`, `1.8%`) + ladder + **all** bands (including excised stuffer/byproduct fragments) alongside `PCR Water NTC`, `Uncut Control`, `Vector-Only Self-Ligation Control`, `Parental Digest (-)`, and `Positive Clone (+)`.
5. **Saved Path & Oligo Order Sheet:**
   - Always report the exact saved `output_path` (`protocols/...`) and flag any oligo `> 60 nt` requiring PAGE/Ultramer synthesis.

## Canonical Call Examples

- `seq_inspect({"construct_id": "active", "action": "export_protocol", "protocol_format": "markdown", "output_path": "protocols/bench_protocol.md"})`
- `digest({"action": "suggest_diagnostic", "construct_id": "pBAD24_clone", "parental_paths": ["pBAD24"], "top_n": 3})`

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
