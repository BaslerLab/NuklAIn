// NuklAIn Workbench browser entrypoint and application mount controller.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import {
  ATTRIBUTION,
  type SequenceRecordTS,
  type WizardManifestTS,
} from "./generated/schemas.ts";
import { DaemonClient, type FredWsController } from "./api/client.ts";
import { WorkbenchStore } from "./state/store.ts";
import { ConstructQcModal, DockWorkspace } from "./components/tabs/dock_workspace.ts";
import { FredDockPanel, syncMissingConstructsForAck } from "./components/fred/fred_dock.ts";
import { JournalDrawer } from "./components/fred/journal_drawer.ts";
import {
  CommandPaletteModal,
  FileDialogsModal,
  FileExplorerSidebar,
  HelpModal,
  MenuBar,
  UiSettingsModal,
  escapeHtml,
} from "./components/shell/index.ts";
import { AnnotationDialog, SequenceContextMenu } from "./components/sequence/index.ts";
import { PlateHeatmapModal, WizardHostModal } from "./components/wizards/index.ts";
import { runUiAudit } from "./diagnostics/ui_inspector.ts";
import { setGlobalEnzymeCatalog } from "./viewers/sequence_editor.ts";

export interface MountedWorkbenchApp {
  store: WorkbenchStore;
  client: DaemonClient;
  menuBar: MenuBar;
  explorer: FileExplorerSidebar;
  workspace: DockWorkspace;
  fredPanel: FredDockPanel;
  settingsModal: UiSettingsModal;
  ready: Promise<void>;
  destroy: () => void;
}

function normalizeWizardManifests(items: readonly unknown[]): WizardManifestTS[] {
  const out: WizardManifestTS[] = [];
  for (const item of items) {
    if (typeof item !== "object" || item === null) continue;
    const obj = item as Record<string, unknown>;
    if (typeof obj.wizard_id === "string") {
      out.push(obj as unknown as WizardManifestTS);
    } else if (
      typeof obj.manifest === "object" &&
      obj.manifest !== null &&
      typeof (obj.manifest as Record<string, unknown>).wizard_id === "string"
    ) {
      out.push(obj.manifest as WizardManifestTS);
    }
  }
  return out;
}

export function mountWorkbench(
  rootElement?: HTMLElement | null,
  clientOptions?: { baseUrl?: string; token?: string },
): MountedWorkbenchApp {
  const target =
    rootElement ??
    (typeof document !== "undefined" ? document.getElementById("nuklain-app") : null);
  if (!target) {
    throw new Error("Unable to locate `#nuklain-app` mount element.");
  }

  target.dataset.mounted = "1";
  target.innerHTML = "";
  target.className = "nkl-shell";

  const client = new DaemonClient(clientOptions);
  const store = new WorkbenchStore();
  let wsController: FredWsController | null = null;
  let lastConstructSyncKey = "";
  let destroyed = false;

  // Top desktop Menu Bar host
  const menuHost = document.createElement("header");
  menuHost.className = "nkl-menubar-host";

  // Middle row: 44px Activity Rail + Collapsible Flyout + Center Canvas + Fred Dock
  const mainRow = document.createElement("div");
  mainRow.className = "nkl-main-row";

  const activityRailHost = document.createElement("nav");
  activityRailHost.className = "nkl-activity-rail-host";
  activityRailHost.setAttribute("aria-label", "Workbench Activity Rail");

  const explorerHost = document.createElement("aside");
  explorerHost.className = "nkl-explorer-host";

  const explorerResizer = document.createElement("div");
  explorerResizer.className = "nkl-explorer-resizer";
  explorerResizer.title = "Drag to resize Left Flyout";

  const workspaceHost = document.createElement("div");
  workspaceHost.className = "nkl-workspace-host";

  const fredResizer = document.createElement("div");
  fredResizer.className = "nkl-fred-resizer";
  fredResizer.title = "Drag to resize Fred Copilot panel";

  const fredHost = document.createElement("aside");
  fredHost.className = "nkl-fred-host";

  mainRow.append(
    activityRailHost,
    explorerHost,
    explorerResizer,
    workspaceHost,
    fredResizer,
    fredHost,
  );

  // Compact 24px Status Footer
  const footer = document.createElement("footer");
  footer.className = "nkl-footer-bar";

  const footerAttr = document.createElement("span");
  footerAttr.className = "nkl-footer-attribution";
  footerAttr.textContent = ATTRIBUTION;

  const footerAgentPill = document.createElement("span");
  footerAgentPill.className = "nkl-footer-agent-pill";
  footerAgentPill.textContent = "Agent: fred-local";

  const daemonPill = document.createElement("span");
  daemonPill.className = "nkl-daemon-pill";
  daemonPill.textContent = "Daemon: connecting...";

  const wsBadge = document.createElement("span");
  wsBadge.className = "nkl-ws-badge is-closed";
  wsBadge.textContent = "closed";

  const statusStrip = document.createElement("div");
  statusStrip.className = "nkl-status-strip";

  const footerActions = document.createElement("div");
  footerActions.className = "nkl-footer-actions";
  const makeFooterToggle = (label: string, title: string, onClick: () => void) => {
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = "nkl-footer-toggle-btn";
    btn.textContent = label;
    btn.title = title;
    btn.addEventListener("click", onClick);
    return btn;
  };
  footerActions.append(
    makeFooterToggle("Rail", "Toggle Activity Rail", () => {
      store.setActivityRailOpen(!store.getState().layout.activityRailOpen);
    }),
    makeFooterToggle("Layers", "Toggle Sequence Layer Strip", () => {
      store.setShowLayerStrip(!store.getState().layout.showLayerStrip);
    }),
    makeFooterToggle("Fred", "Toggle Fred Assistant Dock", () => {
      store.setFredDockOpen(!store.getState().layout.fredDockOpen);
    }),
  );

  footer.append(footerAttr, footerAgentPill, daemonPill, wsBadge, statusStrip, footerActions);

  // Overlay & toast layer
  const overlayRoot = document.createElement("div");
  overlayRoot.className = "nkl-overlay-root";
  const paletteHost = document.createElement("div");
  const fileDialogsHost = document.createElement("div");
  const helpHost = document.createElement("div");
  const settingsHost = document.createElement("div");
  const contextMenuHost = document.createElement("div");
  const annotationHost = document.createElement("div");
  const wizardHostEl = document.createElement("div");
  const plateHostEl = document.createElement("div");
  const journalHostEl = document.createElement("div");
  const constructQcHostEl = document.createElement("div");
  const toastStackEl = document.createElement("div");
  toastStackEl.className = "nkl-toast-stack";
  toastStackEl.setAttribute("aria-live", "polite");

  overlayRoot.append(
    paletteHost,
    fileDialogsHost,
    helpHost,
    settingsHost,
    contextMenuHost,
    annotationHost,
    wizardHostEl,
    plateHostEl,
    journalHostEl,
    constructQcHostEl,
    toastStackEl,
  );

  target.append(menuHost, mainRow, footer, overlayRoot);

  // Instantiate Workbench modules
  const settingsModal = new UiSettingsModal(settingsHost, store, client);
  const explorer = new FileExplorerSidebar(explorerHost, store, client, {
    railContainer: activityRailHost,
    onOpenSettings: () => settingsModal.open(),
  });
  const workspace = new DockWorkspace(workspaceHost, store, client);
  const fredPanel = new FredDockPanel(fredHost, store, client, () => wsController);
  const menuBar = new MenuBar(menuHost, store, client, {
    onOpenSettings: () => settingsModal.open(),
    onTriggerUpload: () => explorer.triggerUploadDialog(),
    onSave: () => void workspace.saveActiveConstruct(),
  });
  const paletteModal = new CommandPaletteModal(paletteHost, store, client, {
    onOpenSettings: () => settingsModal.open(),
    onSave: () => void workspace.saveActiveConstruct(),
  });
  const fileDialogsModal = new FileDialogsModal(fileDialogsHost, store, client);
  const helpModal = new HelpModal(helpHost, store, client);
  const contextMenu = new SequenceContextMenu(contextMenuHost, store, client);
  const annotationDialog = new AnnotationDialog(annotationHost, store, client);
  const wizardHostModal = new WizardHostModal(wizardHostEl, store, client);
  const plateHeatmapModal = new PlateHeatmapModal(plateHostEl, store);
  const journalDrawer = new JournalDrawer(journalHostEl, store, client);
  const constructQcModal = new ConstructQcModal(constructQcHostEl, store, client);

  // Drag-resize Left Flyout width (viewport-clamped, 180..480 px)
  explorerResizer.addEventListener("mousedown", (ev) => {
    ev.preventDefault();
    const onMove = (moveEv: MouseEvent) => {
      const rect = mainRow.getBoundingClientRect();
      const layout = store.getState().layout;
      const railW = layout.activityRailOpen ? layout.activityRailWidthPx : 0;
      const vw = rect.width > 0 ? rect.width : (typeof window !== "undefined" ? window.innerWidth : 1280);
      const maxW = Math.max(180, Math.min(480, vw - railW - (layout.fredDockOpen ? 280 : 0) - 220));
      const nextWidth = Math.min(maxW, Math.max(180, moveEv.clientX - rect.left - railW));
      store.setExplorerWidthPx(nextWidth);
    };
    const onUp = () => {
      window.removeEventListener("mousemove", onMove);
      window.removeEventListener("mouseup", onUp);
    };
    window.addEventListener("mousemove", onMove);
    window.addEventListener("mouseup", onUp);
  });

  // Drag-resize Fred Copilot width (280..900 px, viewport-clamped) or bottom height (160..600 px)
  fredResizer.addEventListener("mousedown", (ev) => {
    ev.preventDefault();
    const onMove = (moveEv: MouseEvent) => {
      const rect = mainRow.getBoundingClientRect();
      const layout = store.getState().layout;
      if (layout.fredDockMode === "bottom") {
        const rawHeight = rect.bottom - moveEv.clientY;
        const maxH = Math.max(180, Math.min(600, rect.height - 160));
        const clamped = Math.min(maxH, Math.max(160, rawHeight));
        store.setFredDockHeightPx(clamped);
      } else {
        const vw = rect.width > 0 ? rect.width : (typeof window !== "undefined" ? window.innerWidth : 1280);
        const railW = layout.activityRailOpen ? layout.activityRailWidthPx : 0;
        const flyW = layout.activeFlyout !== null ? layout.flyoutWidthPx : 0;
        const maxW = Math.max(280, Math.min(900, vw - railW - flyW - 220));
        const rawWidth = rect.right - moveEv.clientX;
        const clamped = Math.min(maxW, Math.max(280, rawWidth));
        store.setFredDockWidthPx(clamped);
      }
    };
    const onUp = () => {
      window.removeEventListener("mousemove", onMove);
      window.removeEventListener("mouseup", onUp);
    };
    window.addEventListener("mousemove", onMove);
    window.addEventListener("mouseup", onUp);
  });

  const syncedConstructHashes = new Map<string, string>();
  const syncConstructsToWs = () => {
    if (!wsController || !wsController.isOpen()) {
      return;
    }
    const state = store.getState();
    const hashes = store.getConstructHashes();
    const syncKey = JSON.stringify({
      active: state.activeConstructId,
      hashes,
    });
    if (syncKey === lastConstructSyncKey) {
      return;
    }
    lastConstructSyncKey = syncKey;

    const deltaOpenRecords: Record<string, SequenceRecordTS> = {};
    for (const c of state.constructs) {
      const h = hashes[c.id];
      if (syncedConstructHashes.get(c.id) !== h) {
        deltaOpenRecords[c.id] = c;
      }
    }

    try {
      wsController.syncState({
        construct_hashes: hashes,
        ...(Object.keys(deltaOpenRecords).length > 0 ? { open_records: deltaOpenRecords } : {}),
        active_construct_id: state.activeConstructId,
        context: store.toWorkspaceContext(),
      });
      for (const [id, h] of Object.entries(hashes)) {
        syncedConstructHashes.set(id, h);
      }
    } catch {
      // Best-effort sync; prompt submission also forwards construct hashes & deltas.
    }
  };

  let handlingFetch = false;
  const processPendingFetch = async (req: { provider: string; accession: string }) => {
    if (handlingFetch) return;
    handlingFetch = true;
    store.clearPendingFetchRequest();
    try {
      const tools = store.getState().tools;
      const hasDatabaseFetch = tools.some((t) => t.tool_id === "database_fetch");
      const hasConnectors = tools.some((t) => t.tool_id === "connectors");
      const primaryTool = hasDatabaseFetch ? "database_fetch" : hasConnectors ? "connectors" : "database_fetch";
      const payload = {
        action: "fetch",
        provider: req.provider,
        accession: req.accession,
      };
      let res;
      try {
        res = await client.invokeTool(primaryTool, payload);
      } catch (err) {
        if (primaryTool === "database_fetch" && !hasDatabaseFetch) {
          res = await client.invokeTool("connectors", payload);
        } else {
          throw err;
        }
      }
      const maybeRec =
        (res.output?.record as SequenceRecordTS | undefined) ??
        ((res.output?.records as SequenceRecordTS[] | undefined)?.[0]);
      if (maybeRec && maybeRec.id && maybeRec.current) {
        store.openConstruct(maybeRec, { activate: true });
        store.pushToast(`Fetched ${req.provider}: ${req.accession}`, "ok");
      } else {
        store.pushToast(`Fetched ${req.provider}: ${req.accession}`, "info");
      }
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      store.pushError(`Fetch failed (${req.provider} ${req.accession}): ${msg}`);
      store.pushToast(`Fetch failed: ${msg}`, "error");
    } finally {
      handlingFetch = false;
    }
  };

  let handlingExport = false;
  const triggerBlobDownload = (blob: Blob, filename: string) => {
    if (typeof document === "undefined" || typeof URL === "undefined" || typeof URL.createObjectURL !== "function") {
      return;
    }
    const url = URL.createObjectURL(blob);
    const link = document.createElement("a");
    link.href = url;
    link.download = filename;
    document.body?.appendChild(link);
    link.click();
    link.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  };

  const processPendingExport = async (req: {
    constructId: string | null;
    view: string;
    format: "svg" | "png" | "jpg" | "pdf";
    outputPath: string | null;
  }) => {
    if (handlingExport) return;
    handlingExport = true;
    store.clearPendingExportRequest();
    try {
      const active = store.getActiveConstruct();
      const baseName = (req.constructId || active?.id || "construct").replace(/[^a-zA-Z0-9._-]/g, "_");
      const filename = req.outputPath || `${baseName}_${req.view}.${req.format}`;
      const paneSvg = workspaceHost.querySelector(".nkl-pane-body svg") as SVGSVGElement | null;
      const paneCanvas = workspaceHost.querySelector(".nkl-pane-body canvas") as HTMLCanvasElement | null;

      if (req.format === "svg") {
        let svgMarkup = "";
        if (paneSvg && typeof XMLSerializer !== "undefined") {
          svgMarkup = new XMLSerializer().serializeToString(paneSvg);
        } else if (paneCanvas && typeof paneCanvas.toDataURL === "function") {
          const dataUrl = paneCanvas.toDataURL("image/png");
          const w = paneCanvas.width || 800;
          const h = paneCanvas.height || 600;
          svgMarkup = `<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}"><image href="${dataUrl}" width="${w}" height="${h}"/></svg>`;
        } else {
          svgMarkup = `<svg xmlns="http://www.w3.org/2000/svg" width="640" height="120"><text x="16" y="48" font-family="sans-serif" font-size="14">NuklAIn Export (${escapeHtml(baseName)} · ${escapeHtml(req.view)})</text></svg>`;
        }
        if (typeof Blob !== "undefined") {
          triggerBlobDownload(new Blob([svgMarkup], { type: "image/svg+xml;charset=utf-8" }), filename);
        }
      } else if (paneCanvas && typeof paneCanvas.toBlob === "function") {
        const mime = req.format === "jpg" ? "image/jpeg" : "image/png";
        await new Promise<void>((resolve) => {
          paneCanvas.toBlob((blob) => {
            if (blob) {
              triggerBlobDownload(blob, filename);
            }
            resolve();
          }, mime);
        });
      }
      store.pushToast(`Exported ${filename}`, "ok");
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      store.pushToast(`Export failed: ${msg}`, "error");
    } finally {
      handlingExport = false;
    }
  };

  let lastToastRenderKey = "";
  const syncShellState = () => {
    const state = store.getState();
    const layout = state.layout;
    if (typeof document !== "undefined") {
      document.documentElement.setAttribute("data-theme", state.theme);
    }

    const vw = typeof window !== "undefined" && window.innerWidth > 0 ? window.innerWidth : 1280;

    // 44px Left Activity Rail
    const railW = layout.activityRailOpen ? Math.max(36, layout.activityRailWidthPx) : 0;
    activityRailHost.hidden = !layout.activityRailOpen;
    activityRailHost.style.display = layout.activityRailOpen ? "flex" : "none";
    activityRailHost.style.flex = `0 0 ${railW}px`;
    activityRailHost.style.width = `${railW}px`;

    // Collapsible Left Flyout (0 px when activeFlyout === null)
    const flyoutOpen = layout.activeFlyout !== null;
    const maxFlyout = Math.max(180, Math.min(480, vw - railW - (layout.fredDockOpen ? 280 : 0) - 220));
    const flyoutW = flyoutOpen
      ? Math.min(maxFlyout, Math.max(180, layout.flyoutWidthPx || layout.explorerWidthPx))
      : 0;
    explorerHost.hidden = !flyoutOpen;
    explorerHost.style.display = flyoutOpen ? "flex" : "none";
    explorerHost.style.flex = `0 0 ${flyoutW}px`;
    explorerHost.style.width = `${flyoutW}px`;
    explorerResizer.hidden = !flyoutOpen;
    explorerResizer.style.display = flyoutOpen ? "" : "none";

    // Fred dock placement, visibility & dimensions (0 px collapse when closed)
    const fredOpen = layout.fredDockOpen && layout.fredDockWidthPx > 0;
    fredHost.hidden = !fredOpen;
    fredResizer.hidden = !fredOpen;
    fredHost.style.display = fredOpen ? "flex" : "none";
    fredResizer.style.display = fredOpen ? "" : "none";
    fredHost.dataset.dockMode = layout.fredDockMode;
    mainRow.classList.toggle("is-fred-bottom", layout.fredDockMode === "bottom");
    mainRow.classList.toggle("is-fred-wide", layout.fredDockMode === "wide");
    if (!fredOpen) {
      fredHost.style.flex = "0 0 0px";
      fredHost.style.width = "0px";
      fredHost.style.height = "";
    } else if (layout.fredDockMode === "bottom") {
      const h = Math.min(600, Math.max(160, layout.fredDockHeightPx));
      fredHost.style.flex = `0 0 ${h}px`;
      fredHost.style.width = "100%";
      fredHost.style.height = `${h}px`;
    } else {
      const maxFredW = Math.max(280, Math.min(900, vw - railW - flyoutW - 220));
      const desiredW =
        layout.fredDockMode === "wide"
          ? Math.max(520, layout.fredDockWidthPx)
          : Math.max(280, layout.fredDockWidthPx);
      const w = Math.min(maxFredW, desiredW);
      fredHost.style.flex = `0 0 ${w}px`;
      fredHost.style.width = `${w}px`;
      fredHost.style.height = "auto";
    }

    // 24px Status Footer
    footer.hidden = !layout.showStatusFooter;
    footer.style.display = layout.showStatusFooter ? "flex" : "none";
    const active = store.getActiveConstruct();
    const activeAgent = state.fred.activeAgent || state.fred.activeProfile || "fred-local";
    footerAgentPill.textContent = `Agent: ${activeAgent}`;
    wsBadge.textContent = state.fred.wsStatus;
    wsBadge.className = `nkl-ws-badge is-${state.fred.wsStatus}`;
    const selText = state.selection
      ? `${state.selection[0] + 1}..${state.selection[1]}${active?.topology === "circular" && state.selection[0] > state.selection[1] ? " (wrap)" : ""}`
      : "none";
    const resText = state.highlightedResidues.length > 0 ? state.highlightedResidues.slice(0, 3).join(", ") : "none";
    const lenText = active ? `${active.current.length.toLocaleString()} bp` : "0 bp";
    statusStrip.innerHTML =
      `<span><strong>${escapeHtml(active?.id ?? "—")}</strong> (${escapeHtml(lenText)})</span>` +
      `<span>Selection: <code>${escapeHtml(selText)}</code></span>` +
      `<span>3D: <code>${escapeHtml(resText)}</code></span>`;

    // Toasts position & hover-pause rendering
    const notif = state.uiConfig.notifications;
    toastStackEl.className =
      notif?.position === "top-right" ? "nkl-toast-stack is-top-right" : "nkl-toast-stack is-bottom-right";

    const toastKey = state.toasts.map((t) => `${t.id}:${t.level}:${t.message}`).join("|");
    if (toastKey !== lastToastRenderKey) {
      lastToastRenderKey = toastKey;
      toastStackEl.innerHTML = "";
      for (const toast of state.toasts) {
        const card = document.createElement("div");
        card.className = `nkl-toast is-${toast.level}`;
        card.innerHTML = `<span class="nkl-toast-msg">${escapeHtml(toast.message)}</span>`;
        if (notif?.pause_on_hover !== false) {
          card.addEventListener("mouseenter", () => store.setToastPaused(toast.id, true));
          card.addEventListener("mouseleave", () => store.setToastPaused(toast.id, false));
        }
        const closeBtn = document.createElement("button");
        closeBtn.type = "button";
        closeBtn.className = "nkl-toast-close";
        closeBtn.textContent = "×";
        closeBtn.setAttribute("aria-label", "Dismiss notification");
        closeBtn.addEventListener("click", () => store.dismissToast(toast.id));
        card.appendChild(closeBtn);
        toastStackEl.appendChild(card);
      }
    }

    if (state.pendingFetchRequest) {
      void processPendingFetch(state.pendingFetchRequest);
    }
    if (state.pendingExportRequest) {
      void processPendingExport(state.pendingExportRequest);
    }

    syncConstructsToWs();
  };

  const unsubShell = store.subscribe(syncShellState);
  syncShellState();

  const toastPruneTimer = setInterval(() => {
    store.pruneExpiredToasts();
  }, 400);
  (toastPruneTimer as unknown as { unref?: () => void }).unref?.();

  if (typeof window !== "undefined") {
    (window as unknown as Record<string, unknown>).__NUKLAIN_AUDIT__ = () => runUiAudit(target, store);
  }

  const onGlobalKeyDown = (ev: KeyboardEvent) => {
    const key = ev.key.toLowerCase();
    if ((ev.ctrlKey || ev.metaKey) && key === "k") {
      ev.preventDefault();
      store.setCommandPaletteOpen(!store.getState().commandPaletteOpen);
      return;
    }
    if ((ev.ctrlKey || ev.metaKey) && ev.shiftKey && key === "s") {
      ev.preventDefault();
      store.openFileDialog("save_as");
      return;
    }
    if ((ev.ctrlKey || ev.metaKey) && key === "s") {
      ev.preventDefault();
      void workspace.saveActiveConstruct();
      return;
    }
    if (ev.key === "F1") {
      ev.preventDefault();
      store.openHelpModal("guide:quickstart");
      return;
    }
    if (ev.key === "Escape") {
      const st = store.getState();
      if (st.contextMenu.open) {
        store.closeContextMenu();
      } else if (st.commandPaletteOpen) {
        store.setCommandPaletteOpen(false);
      }
    }
  };
  if (typeof window !== "undefined" && typeof window.addEventListener === "function") {
    window.addEventListener("keydown", onGlobalKeyDown);
    window.addEventListener("resize", syncShellState);
  }

  const bootstrap = async () => {
    let healthyVersion = "";
    let healthyStatus = "";
    for (let attempt = 0; attempt < 5; attempt++) {
      if (destroyed) {
        return;
      }
      try {
        const h = await client.health();
        healthyVersion = h.version;
        healthyStatus = h.status;
        break;
      } catch {
        if (attempt < 4 && !destroyed) {
          await new Promise<void>((resolve) => {
            const t = setTimeout(resolve, 250);
            (t as unknown as { unref?: () => void }).unref?.();
          });
        }
      }
    }
    if (destroyed) {
      return;
    }
    if (!healthyStatus) {
      daemonPill.textContent = "Daemon offline (local mode)";
      return;
    }
    daemonPill.textContent = `Daemon v${healthyVersion} (${healthyStatus})`;

    if (!client.hasToken()) {
      daemonPill.textContent += " · no bearer token";
      return;
    }

    await Promise.allSettled([
      client.listTools().then((res) => {
        if (!destroyed) store.setTools(res.tools);
      }),
      client.listWorkspaceFiles().then((res) => {
        if (!destroyed) store.setWorkspaceMeta(res.workspace_root, res.files);
      }),
      client
        .listFredProfiles()
        .then((res) => {
          if (!destroyed) store.setFredProfiles(res.profiles, res.active_profile);
        }),
      client
        .listAgents()
        .then((res) => {
          if (!destroyed) store.setAgents(res.agents ?? [], res.active_agent);
        }),
      client
        .getUiSettings()
        .then((res) => {
          if (destroyed) return;
          const cssTarget =
            typeof document !== "undefined" ? document.documentElement : null;
          store.applyUiConfig(res.settings, cssTarget);
        }),
      client
        .listWizards()
        .then((res) => {
          if (destroyed) return;
          const catalog = normalizeWizardManifests(res.wizards ?? []);
          store.updateWizardHost({ catalog });
        }),
      client
        .listEnzymes("all")
        .then((res) => {
          if (destroyed) return;
          if (Array.isArray(res.enzymes) && res.enzymes.length > 0) {
            setGlobalEnzymeCatalog(res.enzymes);
            store.setEnzymeCatalog(res.enzymes);
          }
        })
        .catch(() => {}),
      client
        .listEnzymeSets()
        .then((res) => {
          if (destroyed) return;
          if (Array.isArray(res.sets)) {
            store.setEnzymeSets(res.sets);
          }
        })
        .catch(() => {}),
    ]);

    if (destroyed) {
      return;
    }

    try {
      wsController = client.connectFredWs();
      store.setFredWsStatus(wsController.getStatus());
      wsController.onStatusChange((st) => {
        store.setFredWsStatus(st);
        if (st === "open") {
          syncedConstructHashes.clear();
          lastConstructSyncKey = "";
          syncConstructsToWs();
        }
      });
      wsController.onEvent((ev) => {
        store.applyFredEvent(ev);
        if (ev.type === "sync_ack") {
          void syncMissingConstructsForAck(ev, store, client);
        } else if (ev.type === "tool_call_finished" && ev.result && typeof ev.result.output === "object" && ev.result.output !== null) {
          const outObj = ev.result.output as Record<string, unknown>;
          const outPath = typeof outObj.output_path === "string" ? outObj.output_path.trim() : "";
          if (outPath) {
            store.pushToast(`Saved workspace file: ${outPath}`, "ok");
            void client
              .listWorkspaceFiles()
              .then((wf) => store.setWorkspaceMeta(wf.workspace_root, wf.files))
              .catch(() => {});
          }
        }
      });
    } catch (err) {
      store.pushError(err instanceof Error ? err.message : String(err));
    }
  };

  const ready = bootstrap();

  return {
    store,
    client,
    menuBar,
    explorer,
    workspace,
    fredPanel,
    settingsModal,
    ready,
    destroy: () => {
      destroyed = true;
      clearInterval(toastPruneTimer);
      if (typeof window !== "undefined") {
        window.removeEventListener?.("keydown", onGlobalKeyDown);
        window.removeEventListener?.("resize", syncShellState);
        const winRec = window as unknown as Record<string, unknown>;
        delete winRec.__NUKLAIN_AUDIT__;
      }
      unsubShell();
      wsController?.close();
      menuBar.destroy();
      explorer.destroy();
      workspace.destroy();
      fredPanel.destroy();
      paletteModal.destroy();
      fileDialogsModal.destroy();
      helpModal.destroy();
      settingsModal.destroy();
      contextMenu.destroy();
      annotationDialog.destroy();
      wizardHostModal.destroy();
      plateHeatmapModal.destroy();
      journalDrawer.destroy();
      constructQcModal.destroy();
    },
  };
}
