# NuklAIn — Wave 0 Completion Record (Pixi Bootstrap & Contract Spine)

[Development Progress Dashboard](../dev_history/progress.md) · [Architecture & Swarm Plan](../dev_history/plan.md) · [Wave 5 Record](wave_5.md) · [Agentic & MCP Guide](../agentic_mcp_guide.md) · [Repository README](../../README.md)

---

## Summary

- **Wave:** Wave 0 — Pixi Bootstrap & Contract Spine
- **Status:** `COMPLETED`
- **Git Commit:** `ed2eba87fde98ff2e7e187dd3dd87a85c1312b2e` (`ed2eba8`)
- **Commit Date:** `2026-11-14 16:50:55 +0100`
- **Commit Message:** `Wave 0: NuklAIn contract spine, Pixi lock, and CI gates`
- **Repository Footprint:** `47 files changed, 9909 insertions(+)`

Wave 0 locked the single-source project identity, cross-platform Pixi environment (`linux-64` and `win-64`), pure-Python contract spine (`SequenceRecord`, `CircularInterval`, `ActionSpec`, `HistoryStore`/`LogStore` protocols, `ConfigResolver`), TypeScript schema codegen, documentation-to-HTML sync tooling, and automated attribution/confidentiality CI gates.

---

## Locked Environment & Tooling

- **Pixi Manifest & Lockfile:** [`pixi.toml`](../../pixi.toml) and `pixi.lock` (1,949 lines) pinned for `linux-64` and `win-64` on `conda-forge` + PyPI editable installation:
  - Python `3.12.*`
  - Node.js `>=20,<23` and `pnpm >=9`
  - Quality & test tooling: `pytest >=8.3`, `pytest-asyncio >=0.24`, `hypothesis >=6.112`, `ruff >=0.7`, `mypy >=1.13`
  - Standard Pixi tasks: `check`, `test`, `docs`, `nkl`, `ui`, `build-desktop`
- **Workspace & Package Config:** [`pyproject.toml`](../../pyproject.toml) (Ruff, `mypy --strict`, pytest `asyncio_mode = "auto"`) and [`packages/core/pyproject.toml`](../../packages/core/pyproject.toml) (Hatchling wheel build, runtime bio/MCP/OpenAI/FastAPI/rendering dependencies, entry points `nkl`, `nuklain`, `nuklain-daemon`).

---

## Deliverables Landed (`ed2eba8`, 47 Files)

### 1. Identity, Governance & Documentation

- `identity.toml` — Canonical single-source tokens (`NuklAIn`, `Fred`, `nuklain`, `nkl`, `nuklain-daemon`, `.nkl`, `.nklplan.toml`, `.nuklain`, `MIT`, `ch.unibas.biozentrum.basler.nuklain`, deferred `https://github.com/<org>/nuklain`).
- `LICENSE` (MIT), `CITATION.cff`, `.gitignore` (excludes `Examples/`, `.pixi/`, `.nuklain/`, caches, secrets).
- `README.md` + `README.html`, `plan.md` + `plan.html`, `CONTRIBUTING.md` + `CONTRIBUTING.html`, `SECURITY.md` + `SECURITY.html`, `packages/core/README.md` + `packages/core/README.html`.
- `configs/storage.toml`, `configs/logging.toml`, `configs/llm_profiles.toml`, `configs/prompts/fred_system.md` + `configs/prompts/fred_system.html`.
- GitHub Actions workflows: `.github/workflows/ci.yml` (`ubuntu-latest` + `windows-latest`), `.github/workflows/docs.yml`, `.github/workflows/release.yml`.

### 2. Core Contract Spine (`packages/core/src/nuklain/` — 14 Source Files)

| Module | Role in Wave 0 Spine |
| :--- | :--- |
| `packages/core/src/nuklain/__init__.py` | Root `nuklain` package exports |
| `packages/core/src/nuklain/identity.py` | `Identity` loader and `find_repo_root()` from `identity.toml` |
| `packages/core/src/nuklain/config.py` | `ConfigResolver` implementing 4-layer precedence (`Defaults < configs/*.toml < --settings < overrides`) and canonical SHA-256 hashing |
| `packages/core/src/nuklain/model/__init__.py` | Public model exports |
| `packages/core/src/nuklain/model/intervals.py` | `CircularInterval` origin-spanning math (`spans_origin`, `length`, `contains`, `extract`, `rotate`, `flip`) |
| `packages/core/src/nuklain/model/sequence.py` | `SequenceRecord` (`schema = "nkl/1.0"`), 80-column chunked sequence representation, `HistoryPatch` / `HistoryNode` / feature / primer models, `reverse_complement` |
| `packages/core/src/nuklain/registry/__init__.py` | Public registry exports |
| `packages/core/src/nuklain/registry/spec.py` | `BaseToolSettings`, `ActionSpec`, and typed execution contracts |
| `packages/core/src/nuklain/storage/__init__.py` | Public storage protocol and redaction exports |
| `packages/core/src/nuklain/storage/protocols.py` | `HistoryStore` / `LogStore` `Protocol` interfaces and recursive `redact_secrets()` |
| `packages/core/src/nuklain/cli/__init__.py` | CLI package init |
| `packages/core/src/nuklain/cli/app.py` | Skeleton Typer CLI preserving `--version` and attribution epilog |
| `packages/core/src/nuklain/daemon/__init__.py` | Daemon package init |
| `packages/core/src/nuklain/daemon/server.py` | Skeleton FastAPI localhost daemon (`/api/health`) |

### 3. Automation Scripts, TS Codegen & Baseline Tests

- `scripts/md_to_html.py` — Deterministic offline Markdown-to-HTML renderer with `--check` sync verification, sticky TOC, GitHub alerts, and Pygments highlighting.
- `scripts/check_attribution_and_docs.py` — Enforces mandatory attribution across `.py`/`.sh`/`.ps1`/`.ts`/`.tsx`/`.md`/`.html`, validates 5-file tool/plugin contracts, and scans tracked files for zero `Examples/` leaks.
- `scripts/generate_ts_schemas.py` -> generated `packages/ui/src/generated/schemas.ts` (567 lines).
- `tests/__init__.py`, `tests/unit/__init__.py`, `tests/unit/test_wave0_spine.py` (5 unit tests covering locked identity, circular interval wrap/rotation/flip, `SequenceRecord` 80-col chunking & schema alias, 4-layer config precedence & hash stability, and recursive `redact_secrets`).

---

## Verification Gate Results (Baseline `ed2eba8`)

| Check | Scope | Result |
| :--- | :--- | :--- |
| **Unit Tests (`pytest`)** | `tests/unit/test_wave0_spine.py` | **PASSED (5/5 tests)** |
| **Static Typing (`mypy --strict`)** | All 14 source files in `packages/core/src/nuklain` | **PASSED (0 errors)** |
| **Lint (`ruff check`)** | `packages`, `scripts`, `tests` | **PASSED** |
| **HTML Sync (`md_to_html.py --check`)** | All Wave 0 Markdown + `.html` siblings | **PASSED** |
| **Attribution & Zero-Leak (`check_attribution_and_docs.py`)** | All non-ignored repository files | **PASSED** |
| **Cross-Platform Pixi Lock** | `pixi.lock` resolved for `linux-64` & `win-64` | **PASSED** |

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
