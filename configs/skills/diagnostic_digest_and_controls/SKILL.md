---
name: diagnostic_digest_and_controls
description: Rank diagnostic restriction enzymes separating positive clones from empty vector and wrong-orientation isomers with full gel controls.
triggers: [diagnostic, gel, colony screen, control lane, wrong orientation, parental, uncut, digest]
---

# Diagnostic Digest & Mandatory Wet-Lab Controls Playbook

## Diagnostic Digest Selection (`digest(action="suggest_diagnostic")`)

1. Provide `assembled_record` plus `parental_records` (empty/parental plasmid, and optionally an inverted-orientation isomer if blunt or single-enzyme ligation was used).
2. `digest(action="suggest_diagnostic")` ranks enzyme combinations across:
   - Minimum resolvable fragment size **`>= 180 bp`** (avoid losing tiny bands off the bottom of the gel),
   - Pairwise band spacing ratio **`>= 1.25x`** within the same lane so bands separate crisply,
   - Unique diagnostic delta vs negative/wrong-orientation controls (`>= 100 bp` difference or distinct band count),
   - Buffer compatibility (`rCutSmart`) and matching `opt_temp_c`.

## Mandatory Agarose Gel & Transformation Controls

Always include and report every control lane and wet-lab check:
- **DNA Ladder** matched to fragment range (`1 kb Plus` or `100 bp` depending on smallest diagnostic band).
- **Uncut Supercoiled Control** (distinguishes partial/failed digest from true linearization).
- **Parental / Empty Vector (-)** digested with the same enzyme mix.
- **Wrong-Orientation (-)** digest pattern when non-directional ligation or single-site insertion is possible.
- **Positive Clone (+)** showing **all** expected bands, including excised stuffer/byproduct fragments.
- **No-Template Control (NTC)** for PCR/colony PCR and **Vector-Only Self-Ligation Control** for transformation background assessment.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
