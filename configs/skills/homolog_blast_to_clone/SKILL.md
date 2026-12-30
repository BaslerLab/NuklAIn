---
name: homolog_blast_to_clone
description: End-to-end genome mining via ncbi search/locus, ensembl, vector_library, addgene, local_blast, align, and cloning.
triggers: [blast, homolog, ortholog, ncbi, addgene, ensembl, vector_library, genome, locus, fetch]
---

# Genome Mining & Homolog-to-Clone Playbook

## End-to-End Mining & Cloning Pipeline

1. **Find Reference Vector / Sequence (`connectors`):**
   - Standard lab plasmids: query `connectors(provider="vector_library", action="search"|"fetch")` first (`pUC19`, `pET28a`, `pLentiCRISPR_v2`, `pRS316`, etc.) — instant and offline.
   - Public Addgene IDs: `connectors(provider="addgene", action="fetch", accession="<id>")`.
   - Organism/gene search: `connectors(provider="ncbi", action="search", query="...")` then targeted chromosomal slice `connectors(provider="ncbi", action="fetch", accession=..., seq_start=..., seq_stop=..., flank_bp=1000)`.
   - Eukaryotic transcripts/annotations: `connectors(provider="ensembl", ...)`.
2. **Fast Ortholog Hunting (`local_blast` vs `ncbi_blast`):**
   - Prefer `connectors(provider="local_blast", action="blast", blast_program="tblastn"|"blastn"|"blastp", ...)` against workspace `.gb`/`.fa` genomes/chromosomes (`< 1 s`, zero network wait). Use `provider="ncbi_blast"` only when searching remote NCBI databases.
3. **Inspect, Extract & Align:**
   - Inspect hit coordinates with `seq_inspect(action="query_features"|"inspect_window")`, extract the target locus + flanking arms via `seq_edit(operation="slice")`, and compare homologs via `align(mode="pairwise"|"msa")`.
4. **Domesticate & Clone:**
   - Check internal forbidden Type IIS/cloning sites (`seq_inspect(action="verify_construct")`) -> remove silently with `seq_edit(operation="silent_site")` -> design clamped primers (`primer_design` with `fwd_enzyme`/`rev_enzyme` or Gibson/SOE overhangs) -> simulate `pcr` + assembly -> verify final construct.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
