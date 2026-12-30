// v0.2.0 UI feature tests for Construct QC Audit menu, command palette action, modal rendering, and issue click-to-select coordinate sync.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import assert from "node:assert/strict";
import test, { afterEach } from "node:test";

import { DaemonClient } from "../src/api/client.ts";
import {
  buildCommandPaletteItems,
  filterCommandPaletteItems,
} from "../src/components/shell/command_palette.ts";
import {
  executeMenuAction,
  runConstructQcAudit,
  WORKBENCH_MENUS,
} from "../src/components/shell/menu_bar.ts";
import { ConstructQcModal } from "../src/components/tabs/dock_workspace.ts";
import type { SequenceRecordTS } from "../src/generated/schemas.ts";
import { type ConstructQcReportTS, WorkbenchStore } from "../src/state/store.ts";

function makeRecord(id: string, seq: string): SequenceRecordTS {
  return {
    schema: "nkl/1.0",
    id,
    name: id,
    molecule: "DNA",
    topology: "circular",
    head_op: null,
    current: {
      length: seq.length,
      sha256: `sha256:${id.padEnd(64, "0").slice(0, 64)}`,
      seq: [seq],
      features: [
        {
          id: "cds_main",
          start: 20,
          end: 44,
          strand: 1,
          type: "CDS",
          label: "gfp_mini",
          qualifiers: {},
        },
      ],
      primers: [],
      structures_3d: [],
      methylation: {},
      notes: null,
    },
    ancestors: {},
    history: [],
  };
}

// --- Lightweight DOM shim for ConstructQcModal tests ---

const VOID_TAGS = new Set(["br", "hr", "img", "input", "meta", "link"]);

function decodeEntities(raw: string): string {
  return raw
    .replace(/&quot;/g, '"')
    .replace(/&#39;/g, "'")
    .replace(/&lt;/g, "<")
    .replace(/&gt;/g, ">")
    .replace(/&amp;/g, "&");
}

function camelToDataAttr(prop: string): string {
  return "data-" + prop.replace(/[A-Z]/g, (m) => `-${m.toLowerCase()}`);
}

function dataAttrToCamel(attr: string): string {
  return attr.slice(5).replace(/-([a-z])/g, (_m, ch: string) => ch.toUpperCase());
}

class MiniTextNode {
  nodeType = 3;
  parentElement: MiniElement | null = null;
  textContent: string;
  constructor(text: string) {
    this.textContent = text;
  }
}

class MiniClassList {
  private el: MiniElement;
  constructor(el: MiniElement) {
    this.el = el;
  }
  private tokens(): string[] {
    const raw = this.el.getAttribute("class") ?? "";
    return raw.trim() ? raw.trim().split(/\s+/) : [];
  }
  contains(cls: string): boolean {
    return this.tokens().includes(cls);
  }
  add(...tokens: string[]): void {
    const set = new Set(this.tokens());
    for (const t of tokens) if (t) set.add(t);
    this.el.setAttribute("class", Array.from(set).join(" "));
  }
  remove(...tokens: string[]): void {
    const drop = new Set(tokens);
    this.el.setAttribute(
      "class",
      this.tokens()
        .filter((t) => !drop.has(t))
        .join(" "),
    );
  }
  toggle(cls: string, force?: boolean): boolean {
    const shouldHave = force !== undefined ? force : !this.contains(cls);
    if (shouldHave) {
      this.add(cls);
      return true;
    }
    this.remove(cls);
    return false;
  }
}

interface ParsedSelector {
  tag: string | null;
  classes: string[];
  attrs: Array<{ name: string; value: string | null }>;
}

function parseSelector(raw: string): ParsedSelector {
  let rest = raw.trim();
  let tag: string | null = null;
  const tm = rest.match(/^[A-Za-z_][A-Za-z0-9_-]*/);
  if (tm) {
    tag = tm[0].toUpperCase();
    rest = rest.slice(tm[0].length);
  }
  const classes: string[] = [];
  const attrs: Array<{ name: string; value: string | null }> = [];
  while (rest.length > 0) {
    if (rest[0] === ".") {
      const m = rest.slice(1).match(/^[A-Za-z0-9_-]+/);
      if (!m) break;
      classes.push(m[0]);
      rest = rest.slice(1 + m[0].length);
    } else if (rest[0] === "[") {
      const closeIdx = rest.indexOf("]");
      if (closeIdx < 0) break;
      const body = rest.slice(1, closeIdx).trim();
      rest = rest.slice(closeIdx + 1);
      const eqIdx = body.indexOf("=");
      if (eqIdx < 0) {
        attrs.push({ name: body.toLowerCase(), value: null });
      } else {
        const name = body.slice(0, eqIdx).trim().toLowerCase();
        let val = body.slice(eqIdx + 1).trim();
        if ((val.startsWith('"') && val.endsWith('"')) || (val.startsWith("'") && val.endsWith("'"))) {
          val = val.slice(1, -1);
        }
        attrs.push({ name, value: val });
      }
    } else {
      break;
    }
  }
  return { tag, classes, attrs };
}

function matchesSel(el: MiniElement, sel: string): boolean {
  const comp = parseSelector(sel);
  if (comp.tag && el.tagName !== comp.tag) return false;
  for (const cls of comp.classes) if (!el.classList.contains(cls)) return false;
  for (const attr of comp.attrs) {
    if (!el.hasAttribute(attr.name)) return false;
    if (attr.value !== null && el.getAttribute(attr.name) !== attr.value) return false;
  }
  return true;
}

class MiniElement {
  nodeType = 1;
  tagName: string;
  parentElement: MiniElement | null = null;
  childNodes: Array<MiniElement | MiniTextNode> = [];
  style: { display: string; setProperty: (k: string, v: string) => void } = {
    display: "",
    setProperty: () => {},
  };
  classList: MiniClassList;
  dataset: Record<string, string | undefined>;
  onclick: ((ev: { target: unknown }) => void) | null = null;
  disabled = false;
  private attrs = new Map<string, string>();
  private listeners = new Map<string, Array<(ev: unknown) => void>>();
  private ownerDoc: MiniDocument;

  constructor(tagName: string, ownerDoc: MiniDocument) {
    this.tagName = tagName.toUpperCase();
    this.ownerDoc = ownerDoc;
    this.classList = new MiniClassList(this);
    const self = this;
    this.dataset = new Proxy<Record<string, string | undefined>>(
      {},
      {
        get(_t, prop) {
          return typeof prop === "string"
            ? self.getAttribute(camelToDataAttr(prop)) ?? undefined
            : undefined;
        },
        set(_t, prop, value) {
          if (typeof prop === "string") {
            if (value === undefined) self.removeAttribute(camelToDataAttr(prop));
            else self.setAttribute(camelToDataAttr(prop), String(value));
          }
          return true;
        },
        ownKeys() {
          const keys: string[] = [];
          for (const k of self.attrs.keys()) {
            if (k.startsWith("data-")) keys.push(dataAttrToCamel(k));
          }
          return keys;
        },
      },
    );
  }

  get children(): MiniElement[] {
    return this.childNodes.filter((n): n is MiniElement => n.nodeType === 1);
  }

  get className(): string {
    return this.getAttribute("class") ?? "";
  }

  set className(val: string) {
    this.setAttribute("class", val);
  }

  get textContent(): string {
    return this.childNodes.map((n) => n.textContent).join("");
  }

  set textContent(val: string) {
    this.childNodes = [];
    if (val) this.appendChild(new MiniTextNode(String(val)));
  }

  private _rawHtml = "";

  get innerHTML(): string {
    return this._rawHtml;
  }

  set innerHTML(html: string) {
    this._rawHtml = String(html);
    this.childNodes = [];
    if (!html) return;
    const root = new MiniElement("div", this.ownerDoc);
    const stack: MiniElement[] = [root];
    const tokenRe = /<(\/?)([A-Za-z][A-Za-z0-9_-]*)([^>]*?)(\/?)>|([^<]+)/g;
    for (const m of html.matchAll(tokenRe)) {
      const isClose = m[1] === "/";
      const tag = m[2];
      const attrStr = m[3] ?? "";
      const selfClose = m[4] === "/";
      const textChunk = m[5];
      if (textChunk !== undefined) {
        stack[stack.length - 1]?.appendChild(new MiniTextNode(decodeEntities(textChunk)));
        continue;
      }
      if (!tag) continue;
      const lowerTag = tag.toLowerCase();
      if (isClose) {
        for (let i = stack.length - 1; i >= 1; i--) {
          if (stack[i].tagName.toLowerCase() === lowerTag) {
            stack.length = i;
            break;
          }
        }
        continue;
      }
      const el = this.ownerDoc.createElement(tag);
      const attrRe = /([A-Za-z_:][A-Za-z0-9_.:-]*)(?:\s*=\s*(?:"([^"]*)"|'([^']*)'|([^\s"'=<>`]+)))?/g;
      for (const am of attrStr.matchAll(attrRe)) {
        const k = (am[1] ?? "").toLowerCase();
        if (!k) continue;
        const v = decodeEntities(am[2] ?? am[3] ?? am[4] ?? "");
        el.setAttribute(k, v);
        if (k === "disabled") el.disabled = true;
      }
      stack[stack.length - 1]?.appendChild(el);
      if (!selfClose && !VOID_TAGS.has(lowerTag)) stack.push(el);
    }
    for (const child of root.childNodes) {
      this.appendChild(child);
    }
  }

  getAttribute(name: string): string | null {
    return this.attrs.get(name.toLowerCase()) ?? null;
  }

  setAttribute(name: string, value: string): void {
    this.attrs.set(name.toLowerCase(), String(value));
  }

  hasAttribute(name: string): boolean {
    return this.attrs.has(name.toLowerCase());
  }

  removeAttribute(name: string): void {
    this.attrs.delete(name.toLowerCase());
  }

  appendChild<T extends MiniElement | MiniTextNode>(node: T): T {
    node.parentElement = this;
    this.childNodes.push(node);
    return node;
  }

  addEventListener(type: string, fn: (ev: unknown) => void): void {
    const arr = this.listeners.get(type) ?? [];
    arr.push(fn);
    this.listeners.set(type, arr);
  }

  click(): void {
    if (this.disabled) return;
    const ev = { type: "click", target: this };
    for (const fn of [...(this.listeners.get("click") ?? [])]) fn(ev);
    if (typeof this.onclick === "function") this.onclick(ev);
  }

  querySelectorAll(selector: string): MiniElement[] {
    const out: MiniElement[] = [];
    const walk = (node: MiniElement): void => {
      for (const ch of node.children) {
        if (matchesSel(ch, selector)) out.push(ch);
        walk(ch);
      }
    };
    walk(this);
    return out;
  }

  querySelector(selector: string): MiniElement | null {
    const walk = (node: MiniElement): MiniElement | null => {
      for (const ch of node.children) {
        if (matchesSel(ch, selector)) return ch;
        const hit = walk(ch);
        if (hit) return hit;
      }
      return null;
    };
    return walk(this);
  }
}

class MiniDocument {
  createElement(tagName: string): MiniElement {
    return new MiniElement(tagName, this);
  }
}

class MiniWindow {
  private listeners = new Map<string, Array<(ev: unknown) => void>>();
  addEventListener(type: string, fn: (ev: unknown) => void): void {
    const arr = this.listeners.get(type) ?? [];
    arr.push(fn);
    this.listeners.set(type, arr);
  }
  removeEventListener(type: string, fn: (ev: unknown) => void): void {
    const arr = this.listeners.get(type);
    if (!arr) return;
    this.listeners.set(
      type,
      arr.filter((item) => item !== fn),
    );
  }
  dispatchEvent(ev: { type: string; key?: string }): void {
    for (const fn of [...(this.listeners.get(ev.type) ?? [])]) fn(ev);
  }
}

const gAny = globalThis as unknown as { window?: unknown; document?: unknown };
const origWindow = gAny.window;
const origDocument = gAny.document;

afterEach(() => {
  if (origWindow === undefined) delete gAny.window;
  else gAny.window = origWindow;
  if (origDocument === undefined) delete gAny.document;
  else gAny.document = origDocument;
});

test("Construct QC Audit appears in Tools menu and Ctrl+K Command Palette", () => {
  const toolsMenu = WORKBENCH_MENUS.find((m) => m.id === "tools");
  assert.ok(toolsMenu);
  assert.ok(
    toolsMenu.entries.some(
      (e) => e.id === "tools.construct_qc_audit" && e.label === "Run Construct QC Audit",
    ),
  );

  const store = new WorkbenchStore();
  const client = new DaemonClient({
    baseUrl: "http://127.0.0.1:8765",
    token: "nkl_syn_token",
    fetchImpl: async () => new Response("{}", { status: 200 }),
  });

  const allItems = buildCommandPaletteItems(store, client);
  const qcItem = allItems.find((i) => i.id === "menu:tools.construct_qc_audit");
  assert.ok(qcItem);
  assert.equal(qcItem.title, "Run Construct QC Audit");
  assert.equal(qcItem.category, "Tools");

  const filtered = filterCommandPaletteItems(allItems, "qc audit");
  assert.ok(filtered.some((i) => i.id === "menu:tools.construct_qc_audit"));
});

test("Run Construct QC Audit invokes POST /api/tools/seq_inspect, renders modal, and click-to-select syncs Map & Sequence coordinates", async () => {
  const doc = new MiniDocument();
  const win = new MiniWindow();
  gAny.document = doc;
  gAny.window = win;

  const store = new WorkbenchStore();
  const rec = makeRecord("pSynQc", "ATGC".repeat(30));
  store.openConstruct(rec, { activate: true });

  const sampleReport: ConstructQcReportTS = {
    status: "fail",
    score: 68,
    summary_counts: {
      error: 1,
      warn: 1,
      info: 0,
      total: 2,
      cds_checked: 1,
    },
    issues: [
      {
        severity: "error",
        category: "cds_frame",
        start: 20,
        end: 44,
        feature_id: "cds_main",
        message: "CDS `gfp_mini` QC: 1 internal premature stop codon(s).",
      },
      {
        severity: "warn",
        category: "type_iis_site",
        start: 60,
        end: 66,
        feature_id: null,
        message: "Internal Type IIS BsaI site at [60, 66) requires domestication.",
      },
    ],
  };

  const requests: Array<{ url: string; body: Record<string, unknown> }> = [];
  const client = new DaemonClient({
    baseUrl: "http://127.0.0.1:8765",
    token: "nkl_syn_token",
    fetchImpl: async (input, init) => {
      const parsedBody = init?.body ? (JSON.parse(String(init.body)) as Record<string, unknown>) : {};
      requests.push({ url: String(input), body: parsedBody });
      return new Response(
        JSON.stringify({
          tool_id: "seq_inspect",
          status: "warning",
          output: {
            action: "audit_construct",
            summary: "Construct QC Audit for `pSynQc`: status=FAIL, score=68/100.",
            qc_report: sampleReport,
          },
          effective_settings: {},
          settings_sha256: "abc",
          warnings: [],
        }),
        { status: 200, headers: { "Content-Type": "application/json" } },
      );
    },
  });

  const modalHost = doc.createElement("div");
  const modal = new ConstructQcModal(
    modalHost as unknown as HTMLElement,
    store,
    client,
  );

  // Trigger via menu dispatcher
  await executeMenuAction("tools.construct_qc_audit", { store, client });

  assert.equal(requests.length, 1);
  assert.equal(requests[0].url, "http://127.0.0.1:8765/api/tools/seq_inspect");
  const sentInput = requests[0].body.input as Record<string, unknown>;
  assert.equal(sentInput.action, "audit_construct");
  assert.equal((sentInput.record as SequenceRecordTS).id, "pSynQc");

  // Modal renders report summary and both issue rows
  const qcState = store.getState().constructQc;
  assert.equal(qcState.open, true);
  assert.equal(qcState.report?.score, 68);
  assert.ok(modalHost.innerHTML.includes("FAIL"));
  assert.ok(modalHost.innerHTML.includes("68/100"));

  const rows = modalHost.querySelectorAll(".nkl-qc-issue-row");
  assert.equal(rows.length, 2);

  // Clicking first issue row selects [20, 44), selects feature `cds_main`, and jumps sequence view
  rows[0].click();
  assert.deepEqual(store.getState().selection, [20, 44]);
  assert.deepEqual(store.getState().selectedFeatures, ["cds_main"]);
  assert.equal(store.getState().sequenceJumpTarget?.bp, 20);
  assert.equal(rows[0].classList.contains("is-selected"), true);

  // Clicking second issue row selects [60, 66) and jumps to 60
  rows[1].click();
  assert.deepEqual(store.getState().selection, [60, 66]);
  assert.equal(store.getState().sequenceJumpTarget?.bp, 60);
  assert.equal(rows[1].classList.contains("is-selected"), true);
  assert.equal(rows[0].classList.contains("is-selected"), false);

  // Escape key closes modal cleanly
  win.dispatchEvent({ type: "keydown", key: "Escape" });
  assert.equal(store.getState().constructQc.open, false);

  modal.destroy();
});

test("Construct QC Audit handles empty workspace and backend errors gracefully", async () => {
  const store = new WorkbenchStore();
  let fetchCalls = 0;
  const failingClient = new DaemonClient({
    baseUrl: "http://127.0.0.1:8765",
    token: "nkl_syn_token",
    fetchImpl: async () => {
      fetchCalls += 1;
      return new Response(JSON.stringify({ detail: "Simulated backend failure" }), {
        status: 500,
        headers: { "Content-Type": "application/json" },
      });
    },
  });

  // No construct loaded -> warning toast, no network call
  await runConstructQcAudit(store, failingClient);
  assert.equal(fetchCalls, 0);
  assert.ok(store.getState().toasts.some((t) => t.level === "warning"));

  // With construct loaded + failing daemon -> error surfaced in constructQc modal state
  store.openConstruct(makeRecord("pErr", "ATGCATGCATGC"), { activate: true });
  await runConstructQcAudit(store, failingClient);
  assert.equal(fetchCalls, 1);
  assert.equal(store.getState().constructQc.open, true);
  assert.equal(store.getState().constructQc.loading, false);
  assert.ok((store.getState().constructQc.error ?? "").length > 0);
});
