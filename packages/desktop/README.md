# NuklAIn Desktop Wrapper (Tauri v2)

## Purpose & Scope

`packages/desktop` provides the native cross-platform **Tauri v2** desktop shell (`NuklAIn`, identifier `ch.unibas.biozentrum.basler.nuklain`) and Python sidecar packaging scripts (`build_sidecar.py`, `bundle_desktop.py`) for **Linux** (`.AppImage`, `.deb`) and **Windows 11** (`.msi`, `.exe` via NSIS).

Rather than embedding a separate Python interpreter inside JavaScript or invoking per-command subprocesses, the Rust shell spawns and supervises a single pre-warmed `nuklain-daemon` HTTP/WebSocket sidecar bound strictly to `127.0.0.1` and opens the compiled `packages/ui/dist` workbench inside a `1400×900` native WebView window.

## Scientific & Architectural Basis

All molecular biology computations, cloning algorithms, restriction/primer thermodynamics, provenance DAG updates, and **Fred** AI agent tool executions remain inside NuklAIn's pure deterministic Python core (`packages/core/src/nuklain`). The Tauri v2 wrapper enforces strict process and security isolation:

1. **Loopback Ephemeral Port Binding:** On startup, `src-tauri/src/lib.rs` binds `127.0.0.1:0` to allocate a free local TCP port and spawns `nuklain-daemon --host 127.0.0.1 --port <port> --token <token>`.
2. **CSPRNG Session Bearer Authentication:** A 256-bit (32-byte) URL-safe random token is generated from OS entropy (`getrandom`) per launch and verified in constant time (`hmac.compare_digest`) by FastAPI REST and `/ws/fred` WebSocket handlers.
3. **Health-Checked WebView Bootstrap:** Rust polls `GET http://127.0.0.1:<port>/api/health` and navigates the `main` WebView window to `http://127.0.0.1:<port>/?token=<token>`, where the daemon injects `window.__NUKLAIN_BOOTSTRAP__` with `Cache-Control: no-store`.
4. **Clean Child Supervision:** Window close and application exit events deterministically terminate the supervised `nuklain-daemon` child process so no background daemon lingers after exit.

## Settings & Configuration Reference

### `tauri.conf.json` & Capabilities

| Field / Path | Value / Role | Notes |
| :--- | :--- | :--- |
| `productName` | `"NuklAIn"` | Application display name across Windows/Linux installers |
| `identifier` | `"ch.unibas.biozentrum.basler.nuklain"` | Canonical bundle ID synced with `identity.toml` |
| `build.frontendDist` | `"../../ui/dist"` | Static UI bundle produced by `pixi run build-ui` |
| `app.windows[0]` | `1400×900`, title `"NuklAIn — Sequence & Fred AI Workbench"` | Main Dockview & Mol* desktop window |
| `bundle.targets` | `["msi", "nsis", "appimage", "deb"]` | Target native installers for Windows 11 and Linux |
| `bundle.externalBin` | `["binaries/nuklain-daemon"]` | Sidecar binary staged per Rust target triple |
| `capabilities/default.json` | `"core:default"` + scoped `binaries/nuklain-daemon` `shell:allow-execute`/`shell:allow-spawn` | Minimal least-privilege Tauri v2 permission grant |

### Sidecar & Bundle Script Flags

| Script | Flag | Description |
| :--- | :--- | :--- |
| `build_sidecar.py` | `--check` | Emit canonical JSON readiness report without writing files |
| `build_sidecar.py` | `--dry-run` | Print planned staging target & bundler mode without writing files |
| `build_sidecar.py` | `--target <triple>` | Override Rust target triple (e.g. `x86_64-pc-windows-msvc`) |
| `build_sidecar.py` | `--out-dir <path>` | Override output directory (defaults to `src-tauri/binaries`) |
| `build_sidecar.py` | `--mode {auto,pyinstaller,wrapper}` | Select PyInstaller standalone one-file binary or Pixi/Python launcher wrapper |
| `bundle_desktop.py` | `--check` | Validate `tauri.conf.json`, `Cargo.toml`, icons, capabilities, Rust sources, UI dist, and sidecar |
| `bundle_desktop.py` | `--dry-run` | Validate configuration and emit planned native bundle steps |
| `bundle_desktop.py` | `--build` | Stage sidecar and run `cargo tauri build` (requires `cargo` + `cargo-tauri`) |
| `bundle_desktop.py` | `--skip-ui-build` | Skip `ensure_ui_dist()` during offline/CI validation |

## Runnable CLI, Build & Release Examples

### Validate Desktop Configuration & Sidecar Readiness

```bash
pixi run build-desktop
python -B packages/desktop/scripts/build_sidecar.py --check
python -B packages/desktop/scripts/bundle_desktop.py --check --skip-ui-build
```

### Stage Sidecar Binary for Host or Cross Target

```bash
python -B packages/desktop/scripts/build_sidecar.py --dry-run
python -B packages/desktop/scripts/build_sidecar.py --target x86_64-unknown-linux-gnu --out-dir /tmp/nkl-bin
```

### Full Native Desktop Installer Build (Requires Rust + `tauri-cli` + PyInstaller)

```bash
pixi run build-ui
python -B packages/desktop/scripts/build_sidecar.py --mode pyinstaller
python -B packages/desktop/scripts/bundle_desktop.py --build
```

---

*Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)*
