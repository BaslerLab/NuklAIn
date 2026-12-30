# Pull Request Checklist

## Summary

<!-- Describe the purpose, scope, and architectural impact of this change. -->

- Related issue: `#...`

## Change Type

- [ ] Core biological tool (`packages/core/src/nuklain/tools/`)
- [ ] Drop-in plugin (`plugins/`)
- [ ] Desktop wrapper / sidecar (`packages/desktop/`)
- [ ] Web / Dockview UI (`packages/ui/`)
- [ ] Documentation / Workflows / Packaging

## Mandatory NuklAIn Invariants

- [ ] **Attribution:** Every created or modified `.py`, `.md`, `.html`, `.sh`, `.ps1`, `.ts`, and `.tsx` file includes the exact attribution string (`Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)`).
- [ ] **Determinism & Multi-Surface Parity:** Outputs are strictly deterministic (canonical sorting, seeded RNG, explicit coordinates) and parity holds across Python API, CLI flags, TOML `--settings`, MCP, and GUI.
- [ ] **Circular Origin & Provenance:** Sequence edits and interval extractions handle origin-wrapping circular coordinates and preserve `.nkl` history DAG reversibility.
- [ ] **Confidentiality (`Examples/` Zero-Leak):** Zero filenames, stems, sequences, annotations, or origin metadata from `Examples/` appear in code, fixtures, tests, docs, or commit messages.
- [ ] **Documentation HTML Sync:** Every modified `.md` file has an up-to-date sibling `.html` (`python -B scripts/md_to_html.py --check`).
- [ ] **Verification Gates Passed:** `pixi run check`, `pixi run test`, and `pixi run build-desktop` pass cleanly with zero warnings.

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
