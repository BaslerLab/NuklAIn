"""Automated Wave 5 Visual, Layout, Settings-Cycle & Toast Audit Runner for NuklAIn UI.

Starts an ephemeral live `nuklain-daemon` FastAPI server in an isolated workspace,
seeds a demonstration plasmid via `POST /api/sequences/demo`, exercises
`GET/PATCH/POST /api/ui/settings` + `/api/ui/diagnostics`, runs a Node v22
TypeScript harness against the real `packages/ui/src/` state store and SVG/Canvas
viewers across target viewports (`1024x768`, `1280x720`, `1920x1080`), and optionally
drives Playwright Chromium when installed.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import argparse
import contextlib
import json
import os
import secrets
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import time
import urllib.error
import urllib.request
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import uvicorn

REPO_ROOT = Path(__file__).resolve().parents[1]
CORE_SRC = REPO_ROOT / "packages" / "core" / "src"
if str(CORE_SRC) not in sys.path:
    sys.path.insert(0, str(CORE_SRC))

from nuklain.daemon.server import create_daemon_app  # noqa: E402
from nuklain.identity import find_repo_root  # noqa: E402

ATTRIBUTION = (
    "Developed with Google Antigravity by Marek Basler — "
    "Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"
)

DEFAULT_VIEWPORTS: tuple[str, ...] = ("1024x768", "1280x720", "1920x1080")


def normalize_viewports(
    viewports: Sequence[str | tuple[int, int] | list[int]] | None,
) -> list[tuple[int, int]]:
    """Normalize viewport specifications (`'WxH'` strings or `(w, h)` tuples)."""
    raw_items = list(viewports) if viewports else list(DEFAULT_VIEWPORTS)
    parsed: list[tuple[int, int]] = []
    for item in raw_items:
        if isinstance(item, str):
            text = item.strip().lower()
            if "x" not in text:
                raise ValueError(f"Invalid viewport `{item}`; expected WxH.")
            w_str, h_str = text.split("x", 1)
            w, h = int(w_str), int(h_str)
        elif isinstance(item, (tuple, list)) and len(item) == 2:
            w, h = int(item[0]), int(item[1])
        else:
            raise ValueError(f"Unsupported viewport value: {item!r}")
        if w < 320 or h < 240:
            raise ValueError(f"Viewport too small: {w}x{h}")
        parsed.append((w, h))
    return parsed


def _free_tcp_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.bind(("127.0.0.1", 0))
        return int(sock.getsockname()[1])


def _http_json(
    url: str,
    *,
    method: str = "GET",
    token: str | None = None,
    payload: dict[str, Any] | None = None,
    timeout: float = 15.0,
) -> dict[str, Any]:
    headers: dict[str, str] = {"Accept": "application/json"}
    if token:
        headers["Authorization"] = f"Bearer {token}"
    data_bytes: bytes | None = None
    if payload is not None:
        headers["Content-Type"] = "application/json"
        data_bytes = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(url, data=data_bytes, method=method, headers=headers)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        raw = resp.read().decode("utf-8")
        parsed = json.loads(raw) if raw.strip() else {}
        return parsed if isinstance(parsed, dict) else {"value": parsed}


def _http_text(url: str, *, timeout: float = 10.0) -> str:
    req = urllib.request.Request(url, method="GET")
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def _poll_health(base_url: str, timeout_s: float = 10.0) -> dict[str, Any]:
    deadline = time.monotonic() + timeout_s
    last_err: Exception | None = None
    while time.monotonic() < deadline:
        try:
            data = _http_json(f"{base_url}/api/health", timeout=1.5)
            if data.get("status") == "ok":
                return data
        except Exception as exc:
            last_err = exc
        time.sleep(0.05)
    raise RuntimeError(f"Ephemeral daemon failed healthcheck: {last_err}")


@contextlib.contextmanager
def _ephemeral_daemon(daemon_ws: Path, token: str):
    """Run `create_daemon_app` in a background uvicorn thread and tear down cleanly."""
    app = create_daemon_app(
        token=token,
        workspace_root=daemon_ws,
        bootstrap_browser_token=True,
    )
    port = _free_tcp_port()
    config = uvicorn.Config(app, host="127.0.0.1", port=port, log_level="error")
    server = uvicorn.Server(config)
    server.install_signal_handlers = lambda: None  # type: ignore[method-assign]
    thread = threading.Thread(target=server.run, name="nkl-visual-audit-daemon", daemon=True)
    thread.start()
    base_url = f"http://127.0.0.1:{port}"
    try:
        _poll_health(base_url)
        yield base_url
    finally:
        server.should_exit = True
        thread.join(timeout=5.0)


def _resolve_node_binary() -> str:
    pixi_node = REPO_ROOT / ".pixi" / "envs" / "default" / "bin" / "node"
    if pixi_node.is_file():
        return str(pixi_node)
    found = shutil.which("node")
    if found:
        return found
    raise RuntimeError("Node.js v22+ runtime is required for `ui_visual_cycle` TypeScript audit.")


_NODE_AUDIT_SCRIPT = r"""
import fs from "node:fs";
import path from "node:path";
import { pathToFileURL } from "node:url";

const inputPath = process.argv[2];
const payload = JSON.parse(fs.readFileSync(inputPath, "utf8"));
const uiSrc = path.resolve(payload.uiSrcDir);

// Lightweight headless CSS target and canvas 2D recorder for Node v22 TypeScript verification.
class HeadlessCssTarget {
  props = {};
  style = {
    setProperty: (name, value) => {
      this.props[name] = value;
    },
  };
}

class RecordingCanvas2DContext {
  fillStyles = [];
  strokeStyles = [];
  textCalls = [];
  fillStyle = "#000000";
  strokeStyle = "#000000";
  lineWidth = 1;
  lineCap = "butt";
  lineJoin = "miter";
  font = "10px sans-serif";
  textAlign = "left";
  textBaseline = "alphabetic";
  globalAlpha = 1;
  setTransform() {}
  clearRect() {}
  save() {}
  restore() {}
  translate() {}
  rotate() {}
  beginPath() {}
  closePath() {}
  moveTo() {}
  lineTo() {}
  arc() {}
  ellipse() {}
  quadraticCurveTo() {}
  bezierCurveTo() {}
  rect() {}
  clip() {}
  setLineDash() {}
  fillRect() {
    this.fillStyles.push(String(this.fillStyle));
  }
  strokeRect() {
    this.strokeStyles.push(String(this.strokeStyle));
  }
  fill() {
    this.fillStyles.push(String(this.fillStyle));
  }
  stroke() {
    this.strokeStyles.push(String(this.strokeStyle));
  }
  strokeText() {
    this.strokeStyles.push(String(this.strokeStyle));
  }
  fillText(text, x, y) {
    this.fillStyles.push(String(this.fillStyle));
    this.textCalls.push({ text: String(text), x, y, fillStyle: String(this.fillStyle) });
  }
  measureText(text) {
    return { width: String(text).length * 6 };
  }
}

function rectsOverlap(a, b) {
  return !(
    a.x + a.w <= b.x ||
    b.x + b.w <= a.x ||
    a.y + a.h <= b.y ||
    b.y + b.h <= a.y
  );
}

function auditShellAndViewersAtViewport(
  viewportW,
  viewportH,
  store,
  record,
  builders,
) {
  const layout = store.getState().layout;
  const menubarH = 36;
  const footerH = 24;
  const bottomTabsH = 32;
  const mainH = Math.max(0, viewportH - menubarH - footerH);

  const railW = layout.activityRailOpen ? Math.max(32, layout.activityRailWidthPx || 44) : 0;
  const flyoutW = layout.explorerOpen ? Math.max(180, layout.explorerWidthPx || 240) : 0;
  const resizerLeftW = layout.explorerOpen ? 5 : 0;
  const fredW =
    layout.fredDockOpen && layout.fredDockMode !== "bottom"
      ? layout.fredDockMode === "wide"
        ? Math.min(Math.round(viewportW * 0.42), 560)
        : Math.max(220, layout.fredDockWidthPx || 380)
      : 0;
  const resizerRightW = layout.fredDockOpen ? 5 : 0;
  const centerW = Math.max(0, viewportW - railW - flyoutW - resizerLeftW - fredW - resizerRightW);

  const panes = [
    { id: "menubar", w: viewportW, h: menubarH, visible: true },
    { id: "footer", w: viewportW, h: footerH, visible: true },
    { id: "activity_rail", w: railW, h: mainH, visible: layout.activityRailOpen },
    { id: "left_flyout", w: flyoutW, h: mainH, visible: layout.explorerOpen },
    { id: "center_workspace", w: centerW, h: mainH, visible: true },
    { id: "fred_dock", w: fredW, h: mainH, visible: layout.fredDockOpen },
  ];

  const primaryW = layout.splitEnabled
    ? Math.max(0, Math.floor((centerW - 5) * layout.splitRatio))
    : centerW;
  const secondaryW = layout.splitEnabled ? Math.max(0, centerW - 5 - primaryW) : 0;
  const viewerH = Math.max(0, mainH - bottomTabsH);

  panes.push({ id: "primary_pane", w: primaryW, h: viewerH, visible: true });
  if (layout.splitEnabled) {
    panes.push({ id: "secondary_pane", w: secondaryW, h: viewerH, visible: true });
  }

  let zeroSizedVisiblePanes = 0;
  for (const pane of panes) {
    if (pane.visible && (pane.w <= 0 || pane.h <= 0)) {
      zeroSizedVisiblePanes += 1;
    }
  }

  // Interactive strip boxes: 7 menu triggers + 3 right-aligned controls in menubar,
  // 8 bottom tab pills in center workspace, footer left/right status pills.
  const interactiveBoxes = [];
  let cursorX = 12;
  const menuLabels = ["File", "Edit", "View", "Cloning", "Design", "Wizards", "Help"];
  for (const lbl of menuLabels) {
    const bw = lbl.length * 7 + 16;
    interactiveBoxes.push({ id: `menu:${lbl}`, x: cursorX, y: 6, w: bw, h: 24, containerW: viewportW });
    cursorX += bw + 2;
  }
  const bottomTabs = ["Map", "Sequence", "Enzymes", "Primers", "Gel", "History", "3D Mol*"];
  let tabX = railW + flyoutW + resizerLeftW + 8;
  const tabY = viewportH - footerH - bottomTabsH + 4;
  for (const t of bottomTabs) {
    const bw = Math.min(Math.max(38, Math.floor((centerW - 64) / bottomTabs.length) - 4), 72);
    interactiveBoxes.push({
      id: `tab:${t}`,
      x: tabX,
      y: tabY,
      w: bw,
      h: 24,
      containerW: railW + flyoutW + resizerLeftW + centerW,
    });
    tabX += bw + 3;
  }

  let clippedControls = 0;
  let offscreenControls = 0;
  let overlappingInteractivePairs = 0;
  for (const box of interactiveBoxes) {
    if (box.w <= 0 || box.x + box.w > box.containerW) {
      clippedControls += 1;
    }
    if (box.x < 0 || box.y < 0 || box.x + box.w > viewportW || box.y + box.h > viewportH) {
      offscreenControls += 1;
    }
  }
  for (let i = 0; i < interactiveBoxes.length; i += 1) {
    for (let j = i + 1; j < interactiveBoxes.length; j += 1) {
      if (rectsOverlap(interactiveBoxes[i], interactiveBoxes[j])) {
        overlappingInteractivePairs += 1;
      }
    }
  }

  // Run real viewer geometry + canvas rendering inside computed pane bounds.
  const circW = Math.max(160, primaryW);
  const circH = Math.max(200, viewerH);
  const circLayout = builders.buildCircularLayoutGeometry(record, {
    width: circW,
    height: circH,
    showFeatures: true,
    showEnzymes: true,
    showPrimers: true,
    labelStyle: "leader",
    colorMode: "feature_type",
  });
  const circCtx = new RecordingCanvas2DContext();
  builders.renderCircularMapCanvas(circCtx, circLayout, { darkTheme: false });

  const linW = Math.max(160, secondaryW || primaryW);
  const linH = Math.max(200, viewerH);
  const linLayout = builders.buildLinearLayoutGeometry(record, 0, record.current.length, linW, linH, {
    showFeatures: true,
    showEnzymes: true,
    showPrimers: true,
  });
  const linCtx = new RecordingCanvas2DContext();
  builders.renderLinearMapCanvas(linCtx, linLayout, { darkTheme: false });

  const seqWindow = builders.buildSequenceRows(record, {
    charsPerRow: 60,
    startRow: 0,
    visibleRows: 120,
    showFeatures: true,
    showEnzymes: true,
    showPrimers: true,
  });
  const dagLayout = builders.buildHistoryDagLayout(record, { activeHeadOp: record.head_op });

  let minContrastRatio = 21;
  let whiteOnWhiteCount = 0;
  let totalLabelsChecked = 0;
  const checkContrast = (fgHex, bgHex) => {
    const ratio = builders.computeContrastRatio(fgHex, bgHex);
    totalLabelsChecked += 1;
    if (ratio < minContrastRatio) {
      minContrastRatio = ratio;
    }
    if (ratio < 4.5) {
      whiteOnWhiteCount += 1;
    }
  };
  for (const arc of circLayout.arcs) {
    checkContrast(arc.text_color, arc.effective_fill);
  }
  for (const fc of circLayout.featureCallouts) {
    checkContrast(fc.textColor, fc.effectiveFill);
  }
  for (const arr of linLayout.arrows) {
    checkContrast(arr.text_color, arr.effective_fill);
  }
  for (const fc of linLayout.featureCallouts) {
    checkContrast(fc.textColor, fc.effectiveFill);
  }
  for (const row of seqWindow.rows) {
    for (const sp of row.feature_spans) {
      const paint = builders.normalizeFeaturePaint(sp.color, "#FFFFFF", false, 0.92);
      checkContrast(paint.textColor, paint.effectiveFill);
    }
  }

  let overlappingLinearEnzymePills = 0;
  const visLinPills = linLayout.cutTicks.filter((c) => c.visiblePill).map((c) => c.pillBbox);
  for (let i = 0; i < visLinPills.length; i += 1) {
    for (let j = i + 1; j < visLinPills.length; j += 1) {
      const a = visLinPills[i];
      const b = visLinPills[j];
      if (!(a.x + a.width <= b.x || b.x + b.width <= a.x || a.y + a.height <= b.y || b.y + b.height <= a.y)) {
        overlappingLinearEnzymePills += 1;
      }
    }
  }

  let overlappingCircularCallouts = 0;
  const visCircPills = [
    ...circLayout.cutTicks.filter((c) => c.visiblePill).map((c) => c.pillBbox),
    ...circLayout.featureCallouts.map((c) => c.pillBbox),
  ];
  for (let i = 0; i < visCircPills.length; i += 1) {
    for (let j = i + 1; j < visCircPills.length; j += 1) {
      const a = visCircPills[i];
      const b = visCircPills[j];
      if (!(a.x + a.width <= b.x || b.x + b.width <= a.x || a.y + a.height <= b.y || b.y + b.height <= a.y)) {
        overlappingCircularCallouts += 1;
      }
    }
  }

  const geometryValid =
    Number.isFinite(circLayout.backboneRadius) &&
    circLayout.backboneRadius > 0 &&
    circLayout.arcs.length > 0 &&
    linLayout.arrows.length > 0 &&
    seqWindow.rows.length > 0 &&
    dagLayout.nodes.length >= 1;

  return {
    viewport: `${viewportW}x${viewportH}`,
    width: viewportW,
    height: viewportH,
    centerWorkspaceWidthPx: centerW,
    primaryPaneWidthPx: primaryW,
    secondaryPaneWidthPx: secondaryW,
    clippedControls,
    offscreenControls,
    overlappingInteractivePairs,
    zeroSizedVisiblePanes,
    geometryValid,
    whiteOnWhiteCount,
    minContrastRatio: Math.round(minContrastRatio * 100) / 100,
    totalLabelsChecked,
    overlappingLinearEnzymePills,
    overlappingCircularCallouts,
    circularArcColors: circLayout.arcs.map((a) => ({ id: a.feature_id, feature_type: a.feature_type, color: a.color })),
    circularCanvasFillStyles: [...new Set(circCtx.fillStyles)],
    linearFeatureColors: linLayout.arrows.map((f) => ({ id: f.feature_id, feature_type: f.feature_type, color: f.color })),
    linearCanvasFillStyles: [...new Set(linCtx.fillStyles)],
    sequenceSpanColors: seqWindow.rows.flatMap((r) => r.feature_spans.map((s) => ({ feature_type: s.feature_type, color: s.color }))),
  };
}

async function main() {
  const storeMod = await import(pathToFileURL(path.join(uiSrc, "state", "store.ts")).href);
  const mathMod = await import(pathToFileURL(path.join(uiSrc, "state", "selection_math.ts")).href);
  const circMod = await import(pathToFileURL(path.join(uiSrc, "viewers", "circular_map.ts")).href);
  const linMod = await import(pathToFileURL(path.join(uiSrc, "viewers", "linear_map.ts")).href);
  const seqMod = await import(pathToFileURL(path.join(uiSrc, "viewers", "sequence_editor.ts")).href);
  const dagMod = await import(pathToFileURL(path.join(uiSrc, "viewers", "history_dag.ts")).href);

  const builders = {
    computeContrastRatio: mathMod.computeContrastRatio,
    normalizeFeaturePaint: mathMod.normalizeFeaturePaint,
    buildCircularLayoutGeometry: circMod.buildCircularLayoutGeometry,
    renderCircularMapCanvas: circMod.renderCircularMapCanvas,
    buildLinearLayoutGeometry: linMod.buildLinearLayoutGeometry,
    renderLinearMapCanvas: linMod.renderLinearMapCanvas,
    buildSequenceRows: seqMod.buildSequenceRows,
    buildHistoryDagLayout: dagMod.buildHistoryDagLayout,
  };

  const cssRoot = new HeadlessCssTarget();
  const store = new storeMod.WorkbenchStore();
  store.openConstruct(payload.record, { activate: true });

  // Verify default state before patching.
  store.applyUiConfig(payload.initialSettings, cssRoot);
  const defaultComplementHidden =
    store.getState().showComplementStrand === false &&
    store.getState().uiConfig.sequence_view.show_complement_strand === false;

  // Apply patched settings from daemon PATCH /api/ui/settings.
  store.applyUiConfig(payload.patchedSettings, cssRoot);
  const patchedFeatureColor = store.getState().uiConfig.palettes.feature_colors.CDS;
  const patchedComplementEnabled =
    store.getState().showComplementStrand === true &&
    store.getState().uiConfig.sequence_view.show_complement_strand === true;

  // Propagate feature color override through WorkbenchStore + SnapGene white/yellow features (#ffffff, #ffff00).
  store.recolorFeatures({ featureType: "CDS", color: patchedFeatureColor });
  const baseRec = store.getActiveConstruct();
  const baseLen = Math.max(240, baseRec.current.length);
  const snapWhiteProm = {
    id: "snapgene_white_promoter",
    start: 12,
    end: Math.min(baseLen - 20, 72),
    strand: 1,
    type: "promoter",
    label: "P_snap_white",
    color: "#ffffff",
    qualifiers: { color: "#ffffff" },
  };
  const snapYellowTerm = {
    id: "snapgene_yellow_terminator",
    start: Math.min(baseLen - 60, 120),
    end: Math.min(baseLen - 10, 170),
    strand: 1,
    type: "terminator",
    label: "T_snap_yellow",
    color: "#ffff00",
    qualifiers: { color: "#ffff00" },
  };
  const snapShortLeader = {
    id: "snapgene_short_rbs",
    start: Math.min(baseLen - 14, 190),
    end: Math.min(baseLen - 4, 202),
    strand: 1,
    type: "rbs",
    label: "RBS_short",
    color: "#ccffcc",
    qualifiers: { color: "#ccffcc" },
  };
  const themedRecord = {
    ...baseRec,
    current: {
      ...baseRec.current,
      features: [
        ...baseRec.current.features.map((feat) => ({
          ...feat,
          color:
            feat.qualifiers?.color ||
            store.getState().uiConfig.palettes.feature_colors[feat.type] ||
            feat.color,
        })),
        snapWhiteProm,
        snapYellowTerm,
        snapShortLeader,
      ],
    },
  };
  store.updateConstruct(themedRecord);
  const updatedRecord = store.getActiveConstruct();

  const viewportReports = payload.viewports.map(([w, h]) =>
    auditShellAndViewersAtViewport(w, h, store, updatedRecord, builders),
  );

  // Check collapse/expand at 1280x720: collapsing left flyout (0 px) & Fred dock (0 px) expands center workspace.
  const baseAudit = auditShellAndViewersAtViewport(1280, 720, store, updatedRecord, builders);
  store.setExplorerWidthPx(0);
  const afterFlyoutCollapse = auditShellAndViewersAtViewport(1280, 720, store, updatedRecord, builders);
  store.setFredDockWidthPx(0);
  const afterBothCollapsed = auditShellAndViewersAtViewport(1280, 720, store, updatedRecord, builders);
  const collapseExpandsCenter =
    !store.getState().layout.explorerOpen &&
    !store.getState().layout.fredDockOpen &&
    afterFlyoutCollapse.centerWorkspaceWidthPx > baseAudit.centerWorkspaceWidthPx &&
    afterBothCollapsed.centerWorkspaceWidthPx > afterFlyoutCollapse.centerWorkspaceWidthPx &&
    afterBothCollapsed.zeroSizedVisiblePanes === 0;

  // Restore open drawers before toast checks.
  store.setExplorerWidthPx(240);
  store.setFredDockWidthPx(380);

  // Check toast auto-dismissal + hover/pause guard.
  store.pushToast("Visual audit info toast", "info");
  const firstToast = store.getState().toasts[store.getState().toasts.length - 1];
  const expectedExpiryMs =
    (firstToast.createdAtMs ?? Date.now()) + (firstToast.timeoutMs ?? 4000);
  store.setToastPaused(firstToast.id, true);
  store.pruneExpiredToasts(expectedExpiryMs + 2000);
  const retainedWhileHovered = store.getState().toasts.some((t) => t.id === firstToast.id);
  store.setToastPaused(firstToast.id, false);
  store.pruneExpiredToasts(expectedExpiryMs + 2000);
  const dismissedAfterExpiry = !store.getState().toasts.some((t) => t.id === firstToast.id);

  // Full mountWorkbench smoke check against the live daemon HTTP endpoints.
  let mountWorkbenchVerified = false;
  let mountError = null;
  const prevDoc = globalThis.document;
  const prevWin = globalThis.window;
  const prevWs = globalThis.WebSocket;
  try {
    class AuditClassList {
      constructor(el) { this.el = el; }
      _set() { return new Set((this.el.className || "").split(/\s+/).filter(Boolean)); }
      _sync(s) { this.el.className = Array.from(s).join(" "); }
      add(...ns) { const s = this._set(); for (const n of ns) s.add(n); this._sync(s); }
      remove(...ns) { const s = this._set(); for (const n of ns) s.delete(n); this._sync(s); }
      toggle(n, f) { const s = this._set(); const h = s.has(n); const nxt = f !== undefined ? Boolean(f) : !h; if (nxt) s.add(n); else s.delete(n); this._sync(s); return nxt; }
      contains(n) { return this._set().has(n); }
    }
    class AuditEl {
      constructor(tag) {
        this.tagName = String(tag).toUpperCase();
        this.className = "";
        this.id = "";
        this.children = [];
        this.parentElement = null;
        this.dataset = {};
        this.style = { setProperty(k, v) { this[k] = v; }, removeProperty(k) { delete this[k]; } };
        this.attributes = {};
        this.listeners = {};
        this.hidden = false;
        this.disabled = false;
        this.checked = false;
        this.value = "";
        this.textContent = "";
        this._innerHTML = "";
        this.clientWidth = 640;
        this.clientHeight = 480;
        this.scrollWidth = 640;
        this.scrollHeight = 480;
        this.scrollTop = 0;
        this.width = 640;
        this.height = 480;
        this.classList = new AuditClassList(this);
      }
      get innerHTML() { return this._innerHTML; }
      set innerHTML(v) { this._innerHTML = String(v); this.children = []; }
      get options() { return this.children.filter((c) => c.tagName === "OPTION"); }
      append(...ns) { for (const n of ns) this.appendChild(typeof n === "string" ? new AuditEl("#text") : n); }
      appendChild(n) {
        if (!n) return n;
        if (n.tagName === "#FRAG") { for (const c of n.children) this.appendChild(c); return n; }
        n.parentElement = this;
        this.children.push(n);
        return n;
      }
      insertBefore(n, r) { n.parentElement = this; const i = this.children.indexOf(r); if (i >= 0) this.children.splice(i, 0, n); else this.children.push(n); return n; }
      removeChild(n) { const i = this.children.indexOf(n); if (i >= 0) this.children.splice(i, 1); return n; }
      remove() { if (this.parentElement) this.parentElement.removeChild(this); }
      setAttribute(k, v) { this.attributes[k] = String(v); }
      getAttribute(k) { return this.attributes[k] ?? null; }
      removeAttribute(k) { delete this.attributes[k]; }
      addEventListener(t, fn) { (this.listeners[t] ??= []).push(fn); }
      removeEventListener(t, fn) { if (this.listeners[t]) this.listeners[t] = this.listeners[t].filter((x) => x !== fn); }
      getBoundingClientRect() { return { left: 0, top: 0, right: this.clientWidth, bottom: this.clientHeight, width: this.clientWidth, height: this.clientHeight }; }
      contains(o) { let c = o; while (c) { if (c === this) return true; c = c.parentElement; } return false; }
      _matches(sel) { const t = sel.trim(); return t.startsWith(".") ? t.slice(1).split(".").every((c) => this.classList.contains(c)) : this.tagName.toLowerCase() === t.toLowerCase(); }
      querySelectorAll(sel) { const out = []; const walk = (n) => { for (const ch of n.children) { if (ch._matches(sel)) out.push(ch); walk(ch); } }; walk(this); return out; }
      querySelector(sel) { return this.querySelectorAll(sel)[0] ?? null; }
      getContext() { return new RecordingCanvas2DContext(); }
    }
    const auditRoot = new AuditEl("div");
    auditRoot.id = "nuklain-app";
    globalThis.document = {
      documentElement: new AuditEl("html"),
      body: new AuditEl("body"),
      createElement: (t) => new AuditEl(t),
      createElementNS: (_ns, t) => new AuditEl(t),
      createDocumentFragment: () => new AuditEl("#frag"),
      createTextNode: (txt) => { const e = new AuditEl("#text"); e.textContent = txt; return e; },
      getElementById: (id) => (id === "nuklain-app" ? auditRoot : null),
      addEventListener: () => {},
      removeEventListener: () => {},
      querySelector: (s) => auditRoot.querySelector(s),
      querySelectorAll: (s) => auditRoot.querySelectorAll(s),
    };
    globalThis.window = {
      innerWidth: 1280,
      innerHeight: 800,
      devicePixelRatio: 1,
      addEventListener: () => {},
      removeEventListener: () => {},
      getComputedStyle: () => ({ display: "flex", visibility: "visible", opacity: "1", overflow: "auto", overflowX: "auto" }),
      __NUKLAIN_BOOTSTRAP__: { token: payload.token || "tok" },
    };
    globalThis.WebSocket = class {
      constructor() { this.readyState = 1; const t = setTimeout(() => this.onopen?.({}), 5); t.unref?.(); }
      send() {}
      close() {}
    };
    const mainMod = await import(pathToFileURL(path.join(uiSrc, "main.ts")).href);
    const mounted = mainMod.mountWorkbench(auditRoot, { baseUrl: payload.baseUrl, token: payload.token });
    await mounted.ready;
    mounted.store.openConstruct(payload.record, { activate: true });
    await new Promise((r) => setTimeout(r, 20));
    const fredOk = Boolean(
      auditRoot.querySelector(".nkl-fred-host.nkl-fred-dock") &&
      auditRoot.querySelector(".nkl-fred-composer") &&
      auditRoot.querySelector(".nkl-fred-timeline")
    );
    const mainOk = Boolean(
      auditRoot.querySelector(".nkl-workspace-host.nkl-workspace") &&
      auditRoot.querySelector(".nkl-pane-body.nkl-circular-viewer") &&
      mounted.store.getState().layout.splitEnabled === false
    );
    mounted.store.setActivePane("sequence", "primary");
    await new Promise((r) => setTimeout(r, 15));
    const seqBars = auditRoot.querySelectorAll(".nkl-seq-feat-bar");
    const seqBadges = auditRoot.querySelectorAll(".nkl-seq-enz-badge");
    const seqOk = Boolean(
      auditRoot.querySelector(".nkl-pane-body.nkl-seq-editor") &&
      auditRoot.querySelector(".nkl-seq-ruler-track") &&
      auditRoot.querySelector(".nkl-seq-feature-lanes") &&
      seqBars.length > 0 &&
      seqBadges.length > 0
    );
    mountWorkbenchVerified = fredOk && mainOk && seqOk;
    if (!mountWorkbenchVerified && !mountError) {
      mountError = JSON.stringify({
        fredOk,
        mainOk,
        seqOk,
        activePrimaryPane: mounted.store.getState().layout.activePrimaryPane,
        splitEnabled: mounted.store.getState().layout.splitEnabled,
        rulerCount: auditRoot.querySelectorAll(".nkl-seq-ruler-track").length,
        featLaneCount: auditRoot.querySelectorAll(".nkl-seq-feature-lanes").length,
      });
    }
    mounted.destroy();
  } catch (err) {
    mountError = String(err && err.stack ? err.stack : err);
  } finally {
    globalThis.document = prevDoc;
    globalThis.window = prevWin;
    globalThis.WebSocket = prevWs;
  }

  // Verify feature color propagation into circular, linear, sequence viewers and CSS vars.
  const circHasTargetColor = viewportReports.every(
    (vp) =>
      vp.circularArcColors.some((c) => c.feature_type === "CDS" && c.color.toLowerCase() === "#e11d48") &&
      vp.circularCanvasFillStyles.some((c) => c.toLowerCase() === "#e11d48"),
  );
  const linHasTargetColor = viewportReports.every(
    (vp) =>
      vp.linearFeatureColors.some((c) => c.feature_type === "CDS" && c.color.toLowerCase() === "#e11d48") &&
      vp.linearCanvasFillStyles.some((c) => c.toLowerCase() === "#e11d48"),
  );
  const seqHasTargetColor = viewportReports.every((vp) =>
    vp.sequenceSpanColors.some((c) => c.feature_type === "CDS" && c.color.toLowerCase() === "#e11d48"),
  );

  const report = {
    defaultComplementHidden,
    patchedComplementEnabled,
    patchedFeatureColor,
    tomlColorPropagated:
      patchedFeatureColor === "#e11d48" &&
      circHasTargetColor &&
      linHasTargetColor &&
      seqHasTargetColor &&
      Boolean(cssRoot.props["--nkl-accent-primary"]),
    collapseExpandsCenter: {
      verified: collapseExpandsCenter,
      baselineCenterWidthPx: baseAudit.centerWorkspaceWidthPx,
      afterFlyoutCollapseCenterWidthPx: afterFlyoutCollapse.centerWorkspaceWidthPx,
      afterBothCollapsedCenterWidthPx: afterBothCollapsed.centerWorkspaceWidthPx,
    },
    toastAutoDismiss: {
      verified: retainedWhileHovered && dismissedAfterExpiry,
      infoTimeoutMs: store.getState().uiConfig.notifications?.info_timeout_ms ?? 4000,
      retainedWhileHovered,
      dismissedAfterExpiry,
    },
    mountWorkbench: {
      verified: mountWorkbenchVerified,
      error: mountError,
    },
    viewports: viewportReports,
  };

  console.log(JSON.stringify(report));
  process.exit(0);
}

main().catch((err) => {
  console.error(err);
  process.exit(1);
});
"""


def _try_optional_playwright(
    base_url: str,
    token: str,
    viewports: list[tuple[int, int]],
) -> dict[str, Any]:
    """Run an optional headless Chromium audit ONLY when Playwright + browser binary are installed."""
    try:
        from playwright.sync_api import sync_playwright  # type: ignore[import-not-found]
    except Exception as exc:
        return {"available": False, "reason": f"playwright_not_installed: {exc}"}

    browser_results: list[dict[str, Any]] = []
    try:
        with sync_playwright() as pw:
            browser = pw.chromium.launch(headless=True)
            try:
                page = browser.new_page()
                for w, h in viewports:
                    page.set_viewport_size({"width": w, "height": h})
                    page.goto(f"{base_url}/?token={token}", wait_until="domcontentloaded")
                    page.wait_for_timeout(300)
                    metrics = page.evaluate(
                        """() => ({
                            innerWidth: window.innerWidth,
                            scrollWidth: document.documentElement.scrollWidth,
                            rootPresent: Boolean(document.querySelector('.nkl-shell') || document.body)
                        })"""
                    )
                    browser_results.append({"viewport": f"{w}x{h}", "metrics": metrics})
            finally:
                browser.close()
        return {"available": True, "viewports": browser_results}
    except Exception as exc:
        return {"available": False, "reason": f"playwright_launch_failed: {exc}"}


def run_visual_audit_cycle(
    workspace_root: Path | None = None,
    viewports: Sequence[str | tuple[int, int] | list[int]] = DEFAULT_VIEWPORTS,
    out_dir: Path | None = None,
    headless: bool = True,
) -> dict[str, Any]:
    """Run the end-to-end Wave 5 UI settings, layout, viewer, and toast audit cycle."""
    _ = headless  # Passed to optional Playwright mode when installed.
    resolved_ws = Path(workspace_root).resolve() if workspace_root is not None else REPO_ROOT
    repo_root = find_repo_root(resolved_ws) or REPO_ROOT
    ui_src_dir = repo_root / "packages" / "ui" / "src"
    if not ui_src_dir.is_dir():
        raise FileNotFoundError(f"UI TypeScript source directory not found: {ui_src_dir}")

    parsed_viewports = normalize_viewports(viewports)
    target_out = (
        Path(out_dir).resolve()
        if out_dir is not None
        else Path(tempfile.mkdtemp(prefix="nuklain_ui_audit_"))
    )
    target_out.mkdir(parents=True, exist_ok=True)
    report_path = target_out / "audit_report.json"

    errors: list[str] = []
    token = secrets.token_urlsafe(24)

    with tempfile.TemporaryDirectory(prefix="nkl_audit_ws_") as tmp_str:
        tmp_dir = Path(tmp_str)
        daemon_ws = tmp_dir / "workspace"
        daemon_ws.mkdir(parents=True, exist_ok=True)
        src_configs = repo_root / "configs"
        if src_configs.is_dir():
            dst_configs = daemon_ws / "configs"
            dst_configs.mkdir(parents=True, exist_ok=True)
            for fname in ("ui_settings.toml", "ui_palettes.toml", "ui_keybindings.toml"):
                src_file = src_configs / fname
                if src_file.is_file():
                    shutil.copy2(src_file, dst_configs / fname)

        with _ephemeral_daemon(daemon_ws, token) as base_url:
            html_index = _http_text(f"{base_url}/")
            if "NuklAIn" not in html_index:
                errors.append("Root GET / did not return expected NuklAIn workbench HTML.")

            demo_payload = _http_json(
                f"{base_url}/api/sequences/demo",
                method="POST",
                token=token,
                payload={},
            )
            demo_record = demo_payload.get("record")
            if not isinstance(demo_record, dict) or not demo_record.get("id"):
                raise RuntimeError("POST /api/sequences/demo returned invalid record payload.")

            initial_res = _http_json(f"{base_url}/api/ui/settings", method="GET", token=token)
            initial_settings = initial_res.get("settings")
            if not isinstance(initial_settings, dict):
                raise RuntimeError("GET /api/ui/settings missing `settings` dict.")

            default_comp = bool(
                initial_settings.get("sequence_view", {}).get("show_complement_strand", True)
            )
            if default_comp:
                errors.append("Default sequence_view.show_complement_strand expected False.")

            patch_res = _http_json(
                f"{base_url}/api/ui/settings",
                method="PATCH",
                token=token,
                payload={
                    "patch": {
                        "palettes": {"feature_colors": {"CDS": "#e11d48"}},
                        "sequence_view": {"show_complement_strand": True},
                    },
                    "actor": "ui_visual_cycle",
                    "summary": "Wave 5 visual audit live settings mutation",
                },
            )
            patched_settings = patch_res.get("settings")
            if not isinstance(patched_settings, dict):
                raise RuntimeError("PATCH /api/ui/settings missing `settings` dict.")

            node_bin = _resolve_node_binary()
            node_input = tmp_dir / "audit_input.json"
            node_script = tmp_dir / "run_audit.mjs"
            node_input.write_text(
                json.dumps(
                    {
                        "uiSrcDir": str(ui_src_dir),
                        "record": demo_record,
                        "initialSettings": initial_settings,
                        "patchedSettings": patched_settings,
                        "viewports": [[w, h] for w, h in parsed_viewports],
                        "baseUrl": base_url,
                        "token": token,
                    }
                ),
                encoding="utf-8",
            )
            node_script.write_text(_NODE_AUDIT_SCRIPT, encoding="utf-8")

            proc = subprocess.run(
                [node_bin, "--no-warnings", "--experimental-strip-types", str(node_script), str(node_input)],
                cwd=str(repo_root),
                capture_output=True,
                text=True,
                env={**os.environ, "NODE_NO_WARNINGS": "1"},
                check=False,
            )
            if proc.returncode != 0:
                raise RuntimeError(
                    f"Node TypeScript visual audit failed (rc={proc.returncode}): {proc.stderr or proc.stdout}"
                )
            node_report = json.loads(proc.stdout.strip())

            playwright_info = _try_optional_playwright(base_url, token, parsed_viewports)
            mode = "playwright_plus_node" if playwright_info.get("available") else "daemon_node_harness"

            reset_res = _http_json(
                f"{base_url}/api/ui/settings/reset",
                method="POST",
                token=token,
                payload={},
            )
            reset_settings = reset_res.get("settings", {})
            settings_reset_verified = (
                reset_settings.get("sequence_view", {}).get("show_complement_strand") is False
                and reset_settings.get("palettes", {}).get("feature_colors", {}).get("CDS", "").lower()
                != "#e11d48"
            )
            if not settings_reset_verified:
                errors.append("POST /api/ui/settings/reset did not restore default settings.")

            vp_reports = node_report.get("viewports", [])
            for vp in vp_reports:
                vp_name = vp.get("viewport", "?")
                if vp.get("clippedControls", 1) != 0:
                    errors.append(f"{vp_name}: clippedControls={vp.get('clippedControls')}")
                if vp.get("offscreenControls", 1) != 0:
                    errors.append(f"{vp_name}: offscreenControls={vp.get('offscreenControls')}")
                if vp.get("overlappingInteractivePairs", 1) != 0:
                    errors.append(
                        f"{vp_name}: overlappingInteractivePairs={vp.get('overlappingInteractivePairs')}"
                    )
                if vp.get("zeroSizedVisiblePanes", 1) != 0:
                    errors.append(f"{vp_name}: zeroSizedVisiblePanes={vp.get('zeroSizedVisiblePanes')}")
                if not vp.get("geometryValid", False):
                    errors.append(f"{vp_name}: viewer geometry invalid")
                if vp.get("whiteOnWhiteCount", 1) != 0:
                    errors.append(f"{vp_name}: whiteOnWhiteCount={vp.get('whiteOnWhiteCount')}")
                if float(vp.get("minContrastRatio", 0.0)) < 4.5:
                    errors.append(
                        f"{vp_name}: minContrastRatio={vp.get('minContrastRatio')} < 4.5"
                    )
                if vp.get("overlappingLinearEnzymePills", 1) != 0:
                    errors.append(
                        f"{vp_name}: overlappingLinearEnzymePills={vp.get('overlappingLinearEnzymePills')}"
                    )
                if vp.get("overlappingCircularCallouts", 1) != 0:
                    errors.append(
                        f"{vp_name}: overlappingCircularCallouts={vp.get('overlappingCircularCallouts')}"
                    )

            wcag_contrast_verified = all(
                vp.get("whiteOnWhiteCount", 1) == 0 and float(vp.get("minContrastRatio", 0.0)) >= 4.5
                for vp in vp_reports
            )

            toml_color_verified = bool(node_report.get("tomlColorPropagated", False))
            if not toml_color_verified:
                errors.append("Live TOML CDS feature color `#e11d48` propagation check failed.")
            if not node_report.get("patchedComplementEnabled", False):
                errors.append("Live sequence_view.show_complement_strand=True propagation failed.")
            collapse_verified = bool(node_report.get("collapseExpandsCenter", {}).get("verified", False))
            if not collapse_verified:
                errors.append("Collapsing left flyout and Fred dock did not cleanly expand workspace.")
            toast_verified = bool(node_report.get("toastAutoDismiss", {}).get("verified", False))
            if not toast_verified:
                errors.append("Info toast auto-dismissal / hover-pause verification failed.")
            mount_verified = bool(node_report.get("mountWorkbench", {}).get("verified", False))
            if not mount_verified:
                errors.append(
                    f"mountWorkbench DOM verification failed: {node_report.get('mountWorkbench', {}).get('error') or 'missing Fred/Workspace hosts'}"
                )

            full_report: dict[str, Any] = {
                "ok": len(errors) == 0,
                "mode": mode,
                "attribution": ATTRIBUTION,
                "viewports": vp_reports,
                "toml_color_verified": toml_color_verified,
                "wcag_contrast_verified": wcag_contrast_verified,
                "default_complement_hidden_verified": bool(node_report.get("defaultComplementHidden", False)),
                "patched_complement_enabled_verified": bool(node_report.get("patchedComplementEnabled", False)),
                "collapse_expands_center_verified": collapse_verified,
                "toast_auto_dismiss_verified": toast_verified,
                "mount_workbench_verified": mount_verified,
                "settings_reset_verified": settings_reset_verified,
                "checks": {
                    "default_show_complement_strand": False,
                    "patched_cds_color": node_report.get("patchedFeatureColor"),
                    "collapse_metrics": node_report.get("collapseExpandsCenter"),
                    "toast_metrics": node_report.get("toastAutoDismiss"),
                    "optional_playwright": playwright_info,
                    "settings_reset_verified": settings_reset_verified,
                },
                "errors": errors,
                "report_path": str(report_path),
            }

            diag_post = _http_json(
                f"{base_url}/api/ui/diagnostics",
                method="POST",
                token=token,
                payload=full_report,
            )
            diag_get = _http_json(f"{base_url}/api/ui/diagnostics", method="GET", token=token)
            diagnostics_stored = bool(diag_post.get("stored")) and diag_get.get("ok") == full_report["ok"]
            if not diagnostics_stored:
                errors.append("POST/GET /api/ui/diagnostics roundtrip failed.")
                full_report["ok"] = False
            full_report["diagnostics_stored"] = diagnostics_stored

            report_path.write_text(json.dumps(full_report, indent=2) + "\n", encoding="utf-8")
            return full_report


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run NuklAIn Wave 5 automated UI visual/layout/TOML/toast audit cycle."
    )
    parser.add_argument("--workspace", type=Path, default=None, help="Workspace root directory.")
    parser.add_argument(
        "--viewports",
        nargs="+",
        default=list(DEFAULT_VIEWPORTS),
        help="Viewport sizes as WxH (e.g. 1024x768 1280x720 1920x1080).",
    )
    parser.add_argument("--out-dir", type=Path, default=None, help="Directory to write audit_report.json.")
    parser.add_argument("--json", action="store_true", help="Print JSON audit report to stdout.")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint for `scripts/ui_visual_cycle.py`."""
    args = _build_arg_parser().parse_args(list(argv) if argv is not None else None)
    report = run_visual_audit_cycle(
        workspace_root=args.workspace,
        viewports=args.viewports,
        out_dir=args.out_dir,
    )
    if args.json:
        print(json.dumps(report, indent=2))
    else:
        print(
            f"UI Visual Audit {'PASS' if report['ok'] else 'FAIL'} "
            f"({report['mode']}, {len(report['viewports'])} viewports) -> {report['report_path']}"
        )
        for err in report.get("errors", []):
            print(f"  ERROR: {err}", file=sys.stderr)
    return 0 if report.get("ok") else 1


if __name__ == "__main__":
    raise SystemExit(main())
