# Contributing to NuklAIn

Thank you for contributing to **NuklAIn**! Human contributors and autonomous coding agents must satisfy all repository invariants below before committing or opening a pull request.

## Environment Setup

```bash
pixi install
pixi run check
pixi run test
pixi run build-desktop
```

## Mandatory Project Attribution

Every `.py` (including `__init__.py`), `.sh`, `.ps1`, `.ts`, `.tsx`, `.md`, and `.html` file created or modified in the repository must include the exact attribution string:

```text
Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
```

In Markdown files, keep the URL bare inside parentheses so `scripts/check_attribution_and_docs.py` matches it verbatim.

## Five-File Tool & Plugin Contract

Every built-in tool (`packages/core/src/nuklain/tools/<id>/`) and drop-in plugin (`plugins/<id>/`) must include:

1. `manifest.toml` — Tool ID, `cli_name`, version, category, deterministic flag, UI view mode, and non-empty `[[scientific_sources]]`.
2. `README.md` — Four required sections covering Purpose & Scope, Scientific Basis & Equations, Settings Reference, and Runnable CLI/TOML/MCP Examples, including the project attribution line.
3. `README.html` — Rendered deterministically with `pixi run docs` (`python -B scripts/md_to_html.py`).
4. `schema.py` — Typed Pydantic v2 `InputModel`, `SettingsModel`, and `OutputModel` with disjoint field names across `InputModel` and `SettingsModel` and no Pydantic field types hidden under `if TYPE_CHECKING:`.
5. `tool.py` + `tests/` — Pure deterministic execution (`execute` + `SPEC`), circular-origin rotation invariance tests (`Hypothesis`), and multi-surface CLI/TOML/Override/MCP parity tests.

## Confidential Local Test Files (`Examples/`)

An optional local gitignored `Examples/` directory may exist on a developer machine. Never inspect, list, read, print, commit, or reference any filename, stem, sequence, feature, annotation, length, or origin software from `Examples/` anywhere in code, fixtures, tests, docs, or commit messages. Use strictly neutral synthetic identifiers (`nkl_syn_...`).

## Desktop Wrapper & Release Packaging

The Tauri v2 desktop wrapper lives under `packages/desktop/src-tauri/` and orchestrates `nuklain-daemon` on `127.0.0.1` with a CSPRNG bearer token:

```bash
pixi run build-ui
python -B packages/desktop/scripts/build_sidecar.py --check
python -B packages/desktop/scripts/bundle_desktop.py --check
```

## Required Checks Before Submitting

```bash
pixi run docs
pixi run check
pixi run test
pixi run build-desktop
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
