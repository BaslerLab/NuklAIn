# NuklAIn Workbench UI (`@nuklain/ui`)

> **Attribution:** Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

---

## Overview

`@nuklain/ui` is the offline-first TypeScript Workbench UI for the NuklAIn sequence engineering daemon (`nuklain serve`). It is authored in strict, framework-free TypeScript compatible with both `tsc` and Node.js v22 native type-stripping (`node --no-warnings --experimental-strip-types`), with zero external runtime npm dependencies.

Key modules under `packages/ui/`:

- **Transport & State (`src/api/client.ts`, `src/state/store.ts`)**: Typed `DaemonClient` + WebSocket `FredWsController` and observable `WorkbenchStore` tracking opened `SequenceRecord` tabs, active construct selection spans, highlighted features, linked 3D residue selections (`chain:resSeq`), Dockview-compatible pane layout (`Circular Map`, `Linear Map`, `Sequence & Translation`, `Enzymes`, `Primers`, `Virtual Gel`, `History DAG`, `3D Structure (Mol*)`, `Tools`), and Fred checkpoint/revert state.
- **60–120 FPS Viewers (`src/viewers/`)**:
  - `circular_map.ts`: Polar wedge arcs with automatic `start > end` origin wraparound splitting, radial lane stacking, tick/restriction-cut marks, drag selection across origin `0`, and Canvas 2D renderer.
  - `linear_map.ts`: Viewport-culled linear tracks for high-speed pan and zoom (`< 8 ms/frame` on 50 kb constructs).
  - `sequence_editor.ts`: Row-virtualized nucleotide, reverse-complement, and 1/3/6-frame amino-acid tracks backed by direct chunk slicing without full-string joins, plus inline `seq_edit` actions (`insert`, `delete`, `replace`, `set_origin`, `flip`).
  - `gel_viewer.ts`: Virtual agarose gel lane layout and SVG/Canvas painter using Helling-Southern semi-log mobility calibration.
  - `history_dag.ts`: Interactive lineage DAG viewer supporting branching edits and `< 1 ms` daemon checkout via `/api/history/checkout`.
  - `molstar_viewer.ts`: Exact bidirectional 1D codon `<->` 3D residue mapping across `+1` and `-1` strands and circular origin wraparound, mounting `window.molstar` when available with a built-in interactive Canvas 3D C-alpha backbone/sphere fallback renderer.
- **Workspace Chrome & Fred Prompt Dock (`src/components/`)**:
  - `tabs/dock_workspace.ts`: Responsive split Dockview pane controller, workspace sequence picker, **Load Demo Construct** loader, enzyme/primer summary views, and schema-driven dynamic `ActionSpec` tool runner generated from `/api/tools`.
  - `fred/fred_dock.ts`: Collapsible live WebSocket Fred prompt dock displaying streaming reasoning text, live tool step cards (`running`, `ok`, `warning`, `error`, arguments, `duration_ms`, results), **Stop** button, destructive-write confirmation guard, and one-click **Revert** to pre-prompt checkpoints.
- **Zero-Dependency Builder (`scripts/build_dist.ts`)**: Emits `packages/ui/dist/index.html`, `dist/assets/styles.css`, `dist/assets/app.js`, and `dist/assets/esm/**/*.js` using `node:module` `stripTypeScriptTypes` and validates every emitted JavaScript module with `node --check`.

---

## Scientific Basis

1. **Vectorized Construct & Sequence Coordinates**:
   Construct records follow 0-based half-open intervals `[start, end)` on circular or linear DNA molecules of length $L$. Features or `Structure3DRef` spans with `start > end` on `"circular"` topology represent origin-spanning regions `[start, L)` $\cup$ `[0, end)` rather than reversed spans.
2. **NCBI Table 1 Codon Translation**:
   Nucleotide coding translation in `sequence_editor.ts` implements the Standard Genetic Code (NCBI Translation Table 1), computing circular modular indices `(i % L + L) % L` for origin-spanning frames `+1..+3` and reverse-complement frames `-1..-3`.
3. **1D Codon `<->` 3D Structure Bidirectional Mapping**:
   Given a `Structure3DRef` span `(dna_start, dna_end)` and strand $s \in \{+1, -1\}$ on a construct of length $L$:
   - On `+1` strand, residue ordinal $k = \lfloor \Delta / 3 \rfloor$ where $\Delta = (p - \text{dna\_start}) \bmod L$ maps to `res_start + k`.
   - On `-1` strand, genomic positions walk backward modulo $L$ from $\text{dna\_end} - 1$ (`(dna_end - 1 - p) mod L`), mapping coding codons in 5'→3' transcript order to `res_start + k` and recovering exact `[codon_start, codon_end]` spans (including codons split across bp `0`).
4. **Agarose Gel Electrophoresis Mobility**:
   `gel_viewer.ts` adapts the Helling & Southern semi-logarithmic relative mobility relation ($R_f$ vs. $\log_{10}(\text{bp})$ scaled by gel percentage and reference ladder bounds) to position fragments monotonically within the chamber.

---

## Settings

Runtime configuration relies on standard daemon bootstrap parameters and `NUKLAIN_UI_DIST`:

| Setting / Source | Purpose | Default |
|---|---|---|
| `window.__NUKLAIN_BOOTSTRAP__.token` | Bearer token injected by daemon HTML shell | `""` |
| URL query `?token=...` | Explicit token override for local browser sessions | `""` |
| `NUKLAIN_UI_DIST` | Optional target output directory for `scripts/build_dist.ts` | `packages/ui/dist` |
| `WorkbenchStore` `confirmDestructive` | Pause mutating Fred prompts behind explicit confirmation | `true` |
| `CircularLayoutOptions` / `LinearLayoutOptions` | Track radius, lane spacing, tick density, `autoScanEnzymes` | Balanced publication presets |
| `SequenceRowBuildOptions` | `frames` (`1`, `3`, `6`, `none`), `charsPerRow`, `viewStartRow`, `visibleRows` | `charsPerRow = 60`, `frames = "3"` |

---

## Examples

### Build Offline Bundle (`packages/ui/dist/`)

```bash
node --no-warnings --experimental-strip-types packages/ui/scripts/build_dist.ts
```

### Run Unit Tests & Gate 7 `< 8 ms/frame` 50 kb Benchmark

```bash
node --no-warnings --experimental-strip-types --test packages/ui/tests/ui_viewers_and_perf.test.ts
```

### Synthetic Construct & 1D<->3D Round-Trip Inspection

```ts
import { dnaPosToResidue, residueToDnaCodon } from "./src/viewers/molstar_viewer.ts";

// Synthetic construct id: "nkl_syn_workbench_demo"
const hit = dnaPosToResidue(syntheticRecord, 120, 1);
if (hit) {
  const codon = residueToDnaCodon(syntheticRecord, hit.chain, hit.resSeq, 1);
  console.log({ hit, codon });
}
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
