// Runtime DOM/Canvas layout & style self-inspector for Wave 5 layout verification (browser & Node stub safe).
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { WorkbenchStore } from "../state/store.ts";

export interface UiAuditRect {
  left: number;
  top: number;
  right: number;
  bottom: number;
  width: number;
  height: number;
}

export interface UiAuditClippedControl {
  selector: string;
  text: string;
  scrollWidth: number;
  clientWidth: number;
  scrollHeight: number;
  clientHeight: number;
}

export interface UiAuditOffscreenControl {
  selector: string;
  text: string;
  rect: UiAuditRect;
}

export interface UiAuditOverlapPair {
  a: string;
  b: string;
  overlapWidth: number;
  overlapHeight: number;
}

export interface UiAuditCanvasAssertions {
  svgCount: number;
  nonZeroSvgCount: number;
  canvasCount: number;
  nonZeroCanvasCount: number;
  activePane: string | null;
  secondaryPane: string | null;
  splitEnabled: boolean;
}

export interface UiAuditReport {
  ok: boolean;
  viewport: { width: number; height: number };
  clippedControls: UiAuditClippedControl[];
  offscreenControls: UiAuditOffscreenControl[];
  overlappingInteractivePairs: UiAuditOverlapPair[];
  zeroSizedVisiblePanes: string[];
  missingScrollContainers: string[];
  computedStyles: Record<string, string | number | boolean | null>;
  canvasAssertions: UiAuditCanvasAssertions;
  notes: string[];
}

function describeElement(el: Element): string {
  const tag = (el.tagName || "el").toLowerCase();
  const htmlEl = el as HTMLElement;
  const idPart = htmlEl.id ? `#${htmlEl.id}` : "";
  const rawCls = typeof htmlEl.className === "string" ? htmlEl.className.trim() : "";
  const clsPart = rawCls
    ? `.${rawCls
        .split(/\s+/)
        .filter(Boolean)
        .slice(0, 2)
        .join(".")}`
    : "";
  const paneAttr = htmlEl.dataset?.pane ? `[data-pane="${htmlEl.dataset.pane}"]` : "";
  return `${tag}${idPart}${clsPart}${paneAttr}`;
}

function safeQueryAll(root: ParentNode | null, selector: string): HTMLElement[] {
  if (!root || typeof (root as { querySelectorAll?: unknown }).querySelectorAll !== "function") {
    return [];
  }
  try {
    return Array.from(root.querySelectorAll(selector)) as HTMLElement[];
  } catch {
    return [];
  }
}

function safeQueryOne(root: ParentNode | null, selector: string): HTMLElement | null {
  if (!root || typeof (root as { querySelector?: unknown }).querySelector !== "function") {
    return null;
  }
  try {
    return root.querySelector(selector) as HTMLElement | null;
  } catch {
    return null;
  }
}

function safeGetRect(el: HTMLElement): UiAuditRect | null {
  const fn = (el as { getBoundingClientRect?: () => DOMRect }).getBoundingClientRect;
  if (typeof fn !== "function") {
    return null;
  }
  try {
    const r = fn.call(el);
    if (
      typeof r?.width !== "number" ||
      typeof r?.height !== "number" ||
      !Number.isFinite(r.width) ||
      !Number.isFinite(r.height)
    ) {
      return null;
    }
    return {
      left: r.left,
      top: r.top,
      right: r.right,
      bottom: r.bottom,
      width: r.width,
      height: r.height,
    };
  } catch {
    return null;
  }
}

function safeGetStyle(el: HTMLElement): Partial<CSSStyleDeclaration> | null {
  if (typeof window !== "undefined" && typeof window.getComputedStyle === "function") {
    try {
      return window.getComputedStyle(el);
    } catch {
      return el.style ?? null;
    }
  }
  return el.style ?? null;
}

function isElementVisible(el: HTMLElement, stopAt: ParentNode | null): boolean {
  let cur: HTMLElement | null = el;
  let guard = 0;
  while (cur && guard < 40) {
    guard++;
    if (cur.hidden) {
      return false;
    }
    if (typeof cur.getAttribute === "function" && cur.getAttribute("aria-hidden") === "true") {
      return false;
    }
    const style = safeGetStyle(cur);
    if (style?.display === "none" || style?.visibility === "hidden" || style?.opacity === "0") {
      return false;
    }
    if (stopAt && cur === (stopAt as unknown as HTMLElement)) {
      break;
    }
    cur = cur.parentElement;
  }
  return true;
}

export function runUiAudit(
  root?: ParentNode | null,
  store?: WorkbenchStore | null,
  viewport?: { width: number; height: number },
): UiAuditReport {
  const resolvedViewport =
    viewport ??
    (typeof window !== "undefined" &&
    typeof window.innerWidth === "number" &&
    window.innerWidth > 0 &&
    typeof window.innerHeight === "number" &&
    window.innerHeight > 0
      ? { width: window.innerWidth, height: window.innerHeight }
      : { width: 1280, height: 800 });

  const resolvedRoot: ParentNode | null =
    root ??
    (typeof document !== "undefined"
      ? (document.querySelector(".nkl-shell") ?? document.body ?? document)
      : null);

  const notes: string[] = [];
  const clippedControls: UiAuditClippedControl[] = [];
  const offscreenControls: UiAuditOffscreenControl[] = [];
  const overlappingInteractivePairs: UiAuditOverlapPair[] = [];
  const zeroSizedVisiblePanes: string[] = [];
  const missingScrollContainers: string[] = [];
  const computedStyles: Record<string, string | number | boolean | null> = {};

  const state = store ? store.getState() : null;
  if (!resolvedRoot) {
    notes.push("No DOM root available; skipping DOM geometry checks.");
    return {
      ok: true,
      viewport: resolvedViewport,
      clippedControls,
      offscreenControls,
      overlappingInteractivePairs,
      zeroSizedVisiblePanes,
      missingScrollContainers,
      computedStyles,
      canvasAssertions: {
        svgCount: 0,
        nonZeroSvgCount: 0,
        canvasCount: 0,
        nonZeroCanvasCount: 0,
        activePane: state?.layout.activePrimaryPane ?? null,
        secondaryPane: state?.layout.activeSecondaryPane ?? null,
        splitEnabled: Boolean(state?.layout.splitEnabled && !state?.layout.secondaryHidden),
      },
      notes,
    };
  }

  // Detect whether real browser layout rects exist
  const shellEl =
    safeQueryOne(resolvedRoot, ".nkl-shell") ??
    ((resolvedRoot as HTMLElement).className?.includes?.("nkl-shell")
      ? (resolvedRoot as HTMLElement)
      : null);
  const shellRect = shellEl ? safeGetRect(shellEl) : null;
  const hasRealLayout = Boolean(shellRect && shellRect.width > 0 && shellRect.height > 0);
  if (!hasRealLayout) {
    notes.push("Running under non-layout DOM stub or hidden root; geometric rect checks limited.");
  }

  // Record shell component computed styles / dimensions
  const metricSelectors: readonly { key: string; selector: string; dim: "width" | "height" }[] = [
    { key: "menubarHeight", selector: ".nkl-menubar", dim: "height" },
    { key: "activityRailWidth", selector: ".nkl-activity-rail", dim: "width" },
    { key: "explorerWidth", selector: ".nkl-explorer", dim: "width" },
    { key: "bottomTabsHeight", selector: ".nkl-bottom-tabs", dim: "height" },
    { key: "footerHeight", selector: ".nkl-footer-bar", dim: "height" },
    { key: "fredDockWidth", selector: ".nkl-fred-dock", dim: "width" },
  ];
  for (const m of metricSelectors) {
    const el = safeQueryOne(resolvedRoot, m.selector);
    if (!el) {
      computedStyles[m.key] = null;
      continue;
    }
    const r = safeGetRect(el);
    const st = safeGetStyle(el);
    if (r) {
      computedStyles[m.key] = Math.round(m.dim === "height" ? r.height : r.width);
    } else if (st) {
      computedStyles[m.key] =
        m.dim === "height" ? (st.height || st.minHeight || null) : (st.width || st.minWidth || null);
    }
    computedStyles[`${m.key}Display`] = st?.display ?? null;
  }

  // Check visible panes for non-zero size
  const paneSelectors = [
    ".nkl-menubar",
    ".nkl-workspace",
    ".nkl-dock-grid",
    ".nkl-pane-body",
    ".nkl-bottom-tabs",
    ".nkl-footer-bar",
  ];
  if (hasRealLayout) {
    for (const sel of paneSelectors) {
      const els = safeQueryAll(resolvedRoot, sel);
      for (const el of els) {
        if (!isElementVisible(el, resolvedRoot)) {
          continue;
        }
        const rect = safeGetRect(el);
        if (rect && (rect.width <= 0 || rect.height <= 0)) {
          zeroSizedVisiblePanes.push(describeElement(el));
        }
      }
    }
  }

  // Verify collapsed panels truly take 0px when closed
  const explorerHost = safeQueryOne(resolvedRoot, ".nkl-explorer-host");
  if (explorerHost && state && state.layout.activeFlyout === null && hasRealLayout) {
    const r = safeGetRect(explorerHost);
    if (r && r.width > 1) {
      notes.push(`Expected collapsed flyout width <= 1px, got ${Math.round(r.width)}px.`);
    }
  }
  const fredHost = safeQueryOne(resolvedRoot, ".nkl-fred-host");
  if (fredHost && state && !state.layout.fredDockOpen && hasRealLayout) {
    const r = safeGetRect(fredHost);
    if (r && r.width > 1) {
      notes.push(`Expected collapsed Fred dock width <= 1px, got ${Math.round(r.width)}px.`);
    }
  }

  // Verify overflow scroll containers on panels that need scrollbars
  const scrollSelectors = [".nkl-pane-body", ".nkl-flyout-body", ".nkl-fred-timeline", ".nkl-seq-scroll"];
  for (const sel of scrollSelectors) {
    for (const el of safeQueryAll(resolvedRoot, sel)) {
      if (!isElementVisible(el, resolvedRoot)) {
        continue;
      }
      const st = safeGetStyle(el);
      const oy = st?.overflowY ?? st?.overflow ?? "";
      if (hasRealLayout && (oy === "hidden" || oy === "clip") && el.scrollHeight > el.clientHeight + 4) {
        missingScrollContainers.push(describeElement(el));
      }
    }
  }

  // Interactive controls: clipped text, offscreen bounds, and overlap pairs
  const interactive = safeQueryAll(
    resolvedRoot,
    'button, a[href], select, input:not([type="hidden"]), textarea, [role="button"]',
  );
  const measuredBoxes: { selector: string; el: HTMLElement; rect: UiAuditRect }[] = [];

  for (const el of interactive) {
    if (!isElementVisible(el, resolvedRoot)) {
      continue;
    }
    const rect = safeGetRect(el);
    if (!rect || rect.width <= 0 || rect.height <= 0) {
      continue;
    }
    const selector = describeElement(el);
    const text = (el.textContent || el.getAttribute?.("aria-label") || "").trim().slice(0, 48);

    // Offscreen check
    if (
      rect.right > resolvedViewport.width + 2 ||
      rect.left < -2 ||
      rect.bottom > resolvedViewport.height + 2 ||
      rect.top < -2
    ) {
      offscreenControls.push({ selector, text, rect });
    }

    // Clipped label check on non-ellipsis buttons/tabs
    const st = safeGetStyle(el);
    const isEllipsis = st?.textOverflow === "ellipsis";
    const isInputLike = el.tagName === "INPUT" || el.tagName === "TEXTAREA" || el.tagName === "SELECT";
    if (
      !isEllipsis &&
      !isInputLike &&
      typeof el.scrollWidth === "number" &&
      typeof el.clientWidth === "number" &&
      el.clientWidth > 0 &&
      (st?.overflowX === "hidden" || st?.overflow === "hidden") &&
      el.scrollWidth > el.clientWidth + 3
    ) {
      clippedControls.push({
        selector,
        text,
        scrollWidth: el.scrollWidth,
        clientWidth: el.clientWidth,
        scrollHeight: el.scrollHeight,
        clientHeight: el.clientHeight,
      });
    }

    if (measuredBoxes.length < 150) {
      measuredBoxes.push({ selector, el, rect });
    }
  }

  for (let i = 0; i < measuredBoxes.length; i++) {
    const a = measuredBoxes[i]!;
    for (let j = i + 1; j < measuredBoxes.length; j++) {
      const b = measuredBoxes[j]!;
      if (a.el.contains(b.el) || b.el.contains(a.el)) {
        continue;
      }
      const ox = Math.min(a.rect.right, b.rect.right) - Math.max(a.rect.left, b.rect.left);
      const oy = Math.min(a.rect.bottom, b.rect.bottom) - Math.max(a.rect.top, b.rect.top);
      if (ox > 3 && oy > 3) {
        overlappingInteractivePairs.push({
          a: a.selector,
          b: b.selector,
          overlapWidth: Math.round(ox),
          overlapHeight: Math.round(oy),
        });
      }
    }
  }

  // SVG & Canvas assertions inside visible workspace panes
  const svgs = safeQueryAll(resolvedRoot, ".nkl-pane-body svg");
  let nonZeroSvgCount = 0;
  for (const svg of svgs) {
    const r = safeGetRect(svg);
    const hasAttrs = Boolean(svg.getAttribute("viewBox") || svg.getAttribute("width"));
    if ((r && r.width > 0 && r.height > 0) || (!hasRealLayout && hasAttrs)) {
      nonZeroSvgCount++;
    }
  }

  const canvases = safeQueryAll(resolvedRoot, ".nkl-pane-body canvas") as unknown as HTMLCanvasElement[];
  let nonZeroCanvasCount = 0;
  for (const canvas of canvases) {
    const r = safeGetRect(canvas as unknown as HTMLElement);
    if ((canvas.width > 0 && canvas.height > 0 && (!r || (r.width > 0 && r.height > 0)))) {
      nonZeroCanvasCount++;
    }
  }

  const canvasAssertions: UiAuditCanvasAssertions = {
    svgCount: svgs.length,
    nonZeroSvgCount,
    canvasCount: canvases.length,
    nonZeroCanvasCount,
    activePane: state?.layout.activePrimaryPane ?? null,
    secondaryPane: state?.layout.activeSecondaryPane ?? null,
    splitEnabled: Boolean(state?.layout.splitEnabled && !state?.layout.secondaryHidden),
  };

  const ok =
    clippedControls.length === 0 &&
    offscreenControls.length === 0 &&
    overlappingInteractivePairs.length === 0 &&
    zeroSizedVisiblePanes.length === 0 &&
    missingScrollContainers.length === 0;

  return {
    ok,
    viewport: resolvedViewport,
    clippedControls,
    offscreenControls,
    overlappingInteractivePairs,
    zeroSizedVisiblePanes,
    missingScrollContainers,
    computedStyles,
    canvasAssertions,
    notes,
  };
}
