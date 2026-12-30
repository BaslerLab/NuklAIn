# `render_figure` — Deterministic Plasmid Map, Sequence & Virtual Gel Renderer

## 1. Purpose & Scope

`render_figure` builds a declarative, collision-free `FigureSceneGraph` (`nklfig/1.0`) from any `SequenceRecord`, digested fragment list, or `gel_lanes` JSON specification and exports byte-identical graphics across four output formats and four visualization modes:

- **View Modes (`view_mode`)**:
  - `circular`: Concentric circular plasmid map with directional feature arcs, coordinate ticks, primer arrows, restriction callouts, elbow leader polylines, and dual-hemisphere outer label rails.
  - `linear`: Linear construct map with interval-colored feature/enzyme/primer swimlanes and coordinate ruler.
  - `sequence`: Wrapped double-strand (or protein) nucleotide grid with aligned feature bars, cut markers, and non-overlapping row annotation lanes.
  - `gel`: Virtual agarose gel electrophoresis chamber supporting explicit `gel_lanes` JSON, digested `fragment_sizes`, or automatic in-silico digest previews.
- **Export Formats (`format`)**: `svg` (UTF-8 XML), `png` (`resvg_py` + Pillow deterministic DPI metadata), `jpg` (alpha-composited onto preset background), and `pdf` (true vector ReportLab `Canvas(..., invariant=1)`).
- **Presets (`configs/figure_presets/*.toml`)**: `publication_light`, `snapgene_classic`, `compact_qc`, and `gel_default`.

## 2. Scientific Basis & Equations

### 2.1 Collision-Free Label Layout Solver

1. **Circular Dual-Hemisphere Sweep**:
   Sequence midpoint angles $\theta_i = 2\pi p_i / L$ (clockwise from 12 o'clock) partition callouts into right ($\theta_i \in [0, \pi)$) and left ($\theta_i \in [\pi, 2\pi)$) hemispheres sorted top-to-bottom by anchor coordinate $y_i = c_y - R \cos\theta_i$. When vertical label stack height exceeds the available canvas budget, labels distribute cleanly into alternating outer columns connected by 3-point elbow polylines.
2. **Interval-Coloring Swimlanes**:
   Overlapping circular features, linear arrows, and horizontal annotation labels are partitioned greedily into minimal conflict-free lanes ordered deterministically by `(start, end, id)`.
3. **Strict Pairwise AABB Verification**:
   Every placed text box $B_i = [x_i, y_i, w_i, h_i]$ undergoes iterative repulsion and deterministic fallback sweeping until pairwise intersection count satisfies:
   $$\text{collisions} = \sum_{i < j} \mathbf{1}\big(B_i \cap B_j \neq \emptyset\big) = 0$$

### 2.2 Virtual Agarose Gel Log-Mobility Model

Following Helling et al. (1974) and Southern (1979), relative electrophoretic mobility $m \in [0.04, 0.96]$ of a DNA fragment of length $L_{\text{bp}}$ at agarose percentage $c$ (% w/v) scales inversely with $\log_{10}(L_{\text{bp}})$:

$$u = \frac{\log_{10}(L_{\max}) - \log_{10}(\operatorname{clamp}(L_{\text{bp}}, L_{\min}, L_{\max}))}{\log_{10}(L_{\max}) - \log_{10}(L_{\min})}, \qquad m(L_{\text{bp}}, c) = 0.04 + 0.92 \cdot u^{\max(0.55,\, 1 + 0.18(c - 1.0))}$$

### 2.3 Byte-Identical Export Determinism

No wall-clock timestamps, random UUIDs, or OS-specific absolute paths are written into SVG comments, PNG chunks, JPEG headers, or ReportLab PDF metadata (`invariant=1`), yielding identical SHA-256 hashes across CLI, TOML `--settings`, MCP, and Python invocations.

## 3. Settings Reference

| Setting | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `preset` | `str` | `"publication_light"` | Preset name (`publication_light`, `snapgene_classic`, `compact_qc`, `gel_default`) or `.toml` path. |
| `view_mode` | `str` | `"circular"` | Visualization mode: `circular`, `linear`, `sequence`, or `gel`. |
| `format` | `str` | `"svg"` | Output format: `svg`, `png`, `jpg`, or `pdf`. |
| `dpi` | `int` | `300` | Raster DPI and image metadata (`72..1200`). |
| `width_px` | `int \| null` | `null` | Optional canvas/raster width override in pixels (`100..8000`). |
| `height_px` | `int \| null` | `null` | Optional canvas height override in pixels (`100..8000`). |
| `show_features` | `bool` | `true` | Render annotated sequence features. |
| `show_enzymes` | `bool` | `true` | Scan and annotate restriction cut sites. |
| `show_primers` | `bool` | `true` | Render primer binding arrows. |
| `show_ticks` | `bool` | `true` | Render coordinate ticks and bp labels. |
| `show_labels` | `bool` | `true` | Render collision-solved labels and leader lines. |
| `unique_cutters_only` | `bool` | `false` | Filter enzyme callouts to single-cutters (`cut_count == 1`). |
| `max_enzymes` | `int` | `24` | Maximum enzyme callouts placed (`0..200`). |
| `gel_percent` | `float \| null` | `null` | Optional agarose gel concentration override (% w/v, `0.3..4.0`). |
| `ladder_name` | `str` | `"1kb_plus"` | Standard reference ladder (`1kb_plus`, `1kb`, `100bp`). |
| `include_base64` | `bool` | `false` | Always include base64 payload in `OutputModel.content_base64`. |
| `deterministic` | `bool` | `true` | Inherited determinism flag from `BaseToolSettings`. |
| `seed` | `int` | `0` | Inherited canonical seed from `BaseToolSettings`. |

## 4. Runnable Examples

Render a circular publication-style plasmid PDF via CLI (`cli_name = "render"`):

```bash
nkl render --input-path plasmid.nkl --output-path plasmid_map.pdf --preset publication_light --view-mode circular --format pdf
```

Render a virtual agarose gel PNG from digested fragment sizes in Python:

```python
from nuklain.registry.spec import ActionContext
from nuklain.tools.render_figure import InputModel, SettingsModel, execute

res = execute(
    InputModel(fragment_sizes=[4200, 1650, 720]),
    SettingsModel(preset="gel_default", view_mode="gel", format="png"),
    ActionContext(),
)
assert res.layout_diagnostics.collisions == 0
assert res.output_sha256.startswith("sha256:")
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
