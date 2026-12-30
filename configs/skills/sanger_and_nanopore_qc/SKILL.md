---
name: sanger_and_nanopore_qc
description: Verify plasmids from Sanger .ab1/.abi/.scf traces and circularly permuted Nanopore .fastq/.fasta assemblies using align.
triggers: [sanger, ab1, abi, scf, chromatogram, trace, nanopore, plasmidsaurus, verify_plasmid, double peak, frameshift, snp]
---

# Sanger Trace & Whole-Plasmid Nanopore QC Playbook

## Tool Routing (`align`)

1. **Single Read vs Reference (`align(mode="pairwise")`):**
   - Handles circular references seamlessly (`ref + ref` origin wrapping) and tests both `+1` and `-1` strands.
   - Reports identity %, coverage, mapped `[ref_start, ref_end)`, SNPs/indels, and **CDS codon/frame impacts** (`synonymous`, `missense`, `nonsense`, `frameshift`, `inframe_indel`).
2. **Multi-Read Sanger or Whole-Plasmid Nanopore (`align(mode="verify_plasmid")`):**
   - **Sanger (`.ab1`, `.abi`, `.scf`, `.fastq`):** Maps forward/reverse reads onto the active plasmid reference, builds per-base coverage, flags uncovered gaps (`coverage == 0`), and reports **ABIF secondary-peak alerts** (`>= 25%` second channel peak ratio inside Phred-trimmed regions indicating mixed colonies / polyclonal templates or plasmid subpopulations!).
   - **Whole-Plasmid Nanopore (`Plasmidsaurus` `.fastq`/`.fasta`):** Automatically finds circular origin rotation offset and strand (`+1`/`-1`), rotates de-novo assembly onto reference coordinates, and lists exact SNPs, indels, or insertion elements with `PASS / FAIL` verdict.
3. **Diagnostic Checklist for Failed Clones:**
   - If Sanger shows clean trace but a frameshift/missense near primer binding site -> likely oligo synthesis `n-1` deletion; screen another colony or re-verify primer QC.
   - If `>= 25%` double peaks appear across a region -> mixed colony (`re-streak for single colonies` and re-sequence).
   - If `verify_plasmid` reports coverage gaps -> design an additional sequencing primer inside the uncovered span.

## Canonical Call Examples

- `align({"mode": "verify_plasmid", "reference": "pBAD24_clone", "reads": ["reads/clone1_F.ab1", "reads/clone1_R.ab1"], "verify_kind": "sanger"})`
- `align({"mode": "pairwise", "reference": "pBAD24_clone", "query_path": "reads/clone1_F.ab1"})`

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
