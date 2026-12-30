// Wave 4 tests for History DAG diff, 96/384-well Plate QC Heatmap, Wizard Gallery & 4-step Wizard Host lifecycle, and Journal Drawer atomic revert.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import assert from "node:assert/strict";
import test, { afterEach } from "node:test";

import { DaemonClient } from "../src/api/client.ts";
import {
  executeJournalTxRevert,
  JournalDrawer,
} from "../src/components/fred/journal_drawer.ts";
import {
  PlateHeatmapModal,
  plateToCsv,
  renderPlateHeatmapSvg,
} from "../src/components/wizards/plate_heatmap.ts";
import { WizardGalleryPanel } from "../src/components/wizards/wizard_gallery.ts";
import { WizardHostModal } from "../src/components/wizards/wizard_host_modal.ts";
import type {
  HistoryNodeTS,
  JournalEntryTS,
  SequenceRecordTS,
  UiConfigBundleTS,
  WizardDefinitionTS,
  WizardManifestTS,
  WizardRunResultTS,
} from "../src/generated/schemas.ts";
import {
  createDefaultUiConfig,
  WorkbenchStore,
} from "../src/state/store.ts";
import { computeHistoryNodeDiff } from "../src/viewers/history_dag.ts";

function chunkSeq(seq: string, width = 80): string[] {
  const out: string[] = [];
  for (let i = 0; i < seq.length; i += width) {
    out.push(seq.slice(i, i + width));
  }
  return out;
}

function makeSyntheticSeq(length: number, offset = 0): string {
  const motif = "ATGCTAGCTGATCGATCGATGCTAGC";
  let out = "";
  let idx = offset;
  while (out.length < length) {
    const start = idx % motif.length;
    out += motif.slice(start) + motif;
    idx += 5;
  }
  return out.slice(0, length);
}

function makeSyntheticRecord(opts: {
  id: string;
  seq: string;
  name?: string;
  topology?: "circular" | "linear";
  history?: HistoryNodeTS[];
  head_op?: string | null;
}): SequenceRecordTS {
  const hist = opts.history ?? [];
  return {
    schema: "nkl/1.0",
    id: opts.id,
    name: opts.name ?? opts.id,
    molecule: "DNA",
    topology: opts.topology ?? "circular",
    head_op: opts.head_op ?? (hist.length > 0 ? hist[hist.length - 1].op : null),
    current: {
      length: opts.seq.length,
      sha256: `sha256:${opts.id.padEnd(64, "0").slice(0, 64)}`,
      seq: chunkSeq(opts.seq),
      features: [],
      primers: [],
      structures_3d: [],
      methylation: {},
      notes: null,
    },
    ancestors: {},
    history: hist,
  };
}

async function flushMicrotasks(ticks = 6): Promise<void> {
  for (let i = 0; i < ticks; i++) {
    await new Promise<void>((resolve) => setTimeout(resolve, 0));
  }
}

// --- Lightweight deterministic DOM & Window shim ---

const VOID_TAGS = new Set(["br", "hr", "img", "input", "meta", "link"]);

function decodeEntities(raw: string): string {
  return raw
    .replace(/&quot;/g, '"')
    .replace(/&#39;/g, "'")
    .replace(/&lt;/g, "<")
    .replace(/&gt;/g, ">")
    .replace(/&amp;/g, "&");
}

function encodeEntities(raw: string): string {
  return raw
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

function camelToDataAttr(prop: string): string {
  return "data-" + prop.replace(/[A-Z]/g, (m) => `-${m.toLowerCase()}`);
}

function dataAttrToCamel(attr: string): string {
  return attr.slice(5).replace(/-([a-z])/g, (_m, ch: string) => ch.toUpperCase());
}

class FakeTextNode {
  nodeType: number;
  parentElement: FakeElement | null;
  private _text: string;

  constructor(text: string) {
    this.nodeType = 3;
    this.parentElement = null;
    this._text = text;
  }

  get textContent(): string {
    return this._text;
  }

  set textContent(val: string) {
    this._text = String(val ?? "");
  }
}

interface FakeEventLike {
  type: string;
  key?: string;
  target?: unknown;
  currentTarget?: unknown;
  bubbles?: boolean;
  defaultPrevented?: boolean;
  preventDefault?: () => void;
  stopPropagation?: () => void;
}

class FakeClassList {
  private el: FakeElement;

  constructor(el: FakeElement) {
    this.el = el;
  }

  private getTokens(): string[] {
    const raw = this.el.getAttribute("class") ?? "";
    return raw.trim() ? raw.trim().split(/\s+/) : [];
  }

  contains(cls: string): boolean {
    return this.getTokens().includes(cls);
  }

  add(...tokens: string[]): void {
    const set = new Set(this.getTokens());
    for (const t of tokens) {
      if (t) set.add(t);
    }
    this.el.setAttribute("class", Array.from(set).join(" "));
  }

  remove(...tokens: string[]): void {
    const drop = new Set(tokens);
    const next = this.getTokens().filter((t) => !drop.has(t));
    this.el.setAttribute("class", next.join(" "));
  }

  toggle(cls: string, force?: boolean): boolean {
    const has = this.contains(cls);
    const shouldHave = force !== undefined ? force : !has;
    if (shouldHave) {
      this.add(cls);
      return true;
    }
    this.remove(cls);
    return false;
  }
}

interface ParsedCompoundSelector {
  tag: string | null;
  id: string | null;
  classes: string[];
  attrs: Array<{ name: string; value: string | null }>;
}

function parseCompoundSelector(raw: string): ParsedCompoundSelector {
  let rest = raw.trim();
  let tag: string | null = null;
  const tagMatch = rest.match(/^[A-Za-z_][A-Za-z0-9_-]*/);
  if (tagMatch) {
    tag = tagMatch[0].toUpperCase();
    rest = rest.slice(tagMatch[0].length);
  }

  let id: string | null = null;
  const classes: string[] = [];
  const attrs: Array<{ name: string; value: string | null }> = [];

  while (rest.length > 0) {
    if (rest[0] === "#") {
      const m = rest.slice(1).match(/^[A-Za-z0-9_-]+/);
      if (!m) break;
      id = m[0];
      rest = rest.slice(1 + m[0].length);
    } else if (rest[0] === ".") {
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
        if (
          (val.startsWith('"') && val.endsWith('"')) ||
          (val.startsWith("'") && val.endsWith("'"))
        ) {
          val = val.slice(1, -1);
        }
        attrs.push({ name, value: val });
      }
    } else {
      break;
    }
  }
  return { tag, id, classes, attrs };
}

function matchesCompound(el: FakeElement, comp: ParsedCompoundSelector): boolean {
  if (comp.tag && el.tagName !== comp.tag) return false;
  if (comp.id && el.id !== comp.id) return false;
  for (const cls of comp.classes) {
    if (!el.classList.contains(cls)) return false;
  }
  for (const attr of comp.attrs) {
    if (!el.hasAttribute(attr.name)) return false;
    if (attr.value !== null && el.getAttribute(attr.name) !== attr.value) return false;
  }
  return true;
}

function matchesSelector(el: FakeElement, selector: string): boolean {
  const alts = selector
    .split(",")
    .map((s) => s.trim())
    .filter(Boolean);
  for (const alt of alts) {
    const parts = alt.split(/\s+/).filter(Boolean);
    if (parts.length === 0) continue;
    const targetComp = parseCompoundSelector(parts[parts.length - 1]);
    if (!matchesCompound(el, targetComp)) continue;

    let ok = true;
    let cur: FakeElement | null = el.parentElement;
    for (let i = parts.length - 2; i >= 0; i--) {
      const ancComp = parseCompoundSelector(parts[i]);
      while (cur && !matchesCompound(cur, ancComp)) {
        cur = cur.parentElement;
      }
      if (!cur) {
        ok = false;
        break;
      }
      cur = cur.parentElement;
    }
    if (ok) return true;
  }
  return false;
}

function parseAttributes(rawAttrs: string): Array<[string, string]> {
  const out: Array<[string, string]> = [];
  const re = /([A-Za-z_:][A-Za-z0-9_.:-]*)(?:\s*=\s*(?:"([^"]*)"|'([^']*)'|([^\s"'=<>`]+)))?/g;
  for (const m of rawAttrs.matchAll(re)) {
    const key = (m[1] ?? "").toLowerCase();
    if (!key) continue;
    const rawVal = m[2] ?? m[3] ?? m[4] ?? "";
    out.push([key, decodeEntities(rawVal)]);
  }
  return out;
}

function parseHtmlFragment(html: string, doc: FakeDocument): Array<FakeElement | FakeTextNode> {
  const root = doc.createElement("div");
  const stack: FakeElement[] = [root];
  const tokenRe = /<(\/?)([A-Za-z][A-Za-z0-9_-]*)([^>]*?)(\/?)>|([^<]+)/g;

  for (const m of html.matchAll(tokenRe)) {
    const isClose = m[1] === "/";
    const tag = m[2];
    const attrStr = m[3] ?? "";
    const selfClose = m[4] === "/";
    const textChunk = m[5];

    if (textChunk !== undefined) {
      const decoded = decodeEntities(textChunk);
      if (decoded.length > 0) {
        stack[stack.length - 1].appendChild(doc.createTextNode(decoded));
      }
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

    const el = doc.createElement(tag);
    for (const [k, v] of parseAttributes(attrStr)) {
      el.setAttribute(k, v);
      if (k === "disabled") el.disabled = true;
      if (k === "checked") el.checked = true;
      if (k === "selected") el.selected = true;
      if (k === "open") el.open = true;
    }
    stack[stack.length - 1].appendChild(el);
    if (!selfClose && !VOID_TAGS.has(lowerTag)) {
      stack.push(el);
    }
  }

  for (const child of root.childNodes) {
    child.parentElement = null;
  }
  return root.childNodes;
}

class FakeStyle {
  display = "";
  private props = new Map<string, string>();

  setProperty(name: string, value: string): void {
    this.props.set(name, value);
  }

  getPropertyValue(name: string): string {
    return this.props.get(name) ?? "";
  }
}

class FakeElement {
  nodeType: number;
  tagName: string;
  parentElement: FakeElement | null;
  childNodes: Array<FakeElement | FakeTextNode>;
  style: FakeStyle;
  classList: FakeClassList;
  dataset: Record<string, string | undefined>;
  onclick: ((ev: FakeEventLike) => void) | null;
  type: string;
  placeholder: string;
  disabled: boolean;
  hidden: boolean;
  checked: boolean;
  selected: boolean;
  open: boolean;
  min: string;
  max: string;
  step: string;
  rows: number;
  cols: number;
  href: string;
  download: string;
  title: string;
  private _value: string | null;
  private attrs: Map<string, string>;
  private listeners: Map<string, Array<(ev: FakeEventLike) => void>>;
  private ownerDoc: FakeDocument;

  constructor(tagName: string, ownerDoc: FakeDocument) {
    this.nodeType = 1;
    this.tagName = tagName.toUpperCase();
    this.ownerDoc = ownerDoc;
    this.parentElement = null;
    this.childNodes = [];
    this.style = new FakeStyle();
    this.attrs = new Map();
    this.listeners = new Map();
    this.classList = new FakeClassList(this);
    this.onclick = null;
    this.type = "";
    this.placeholder = "";
    this.disabled = false;
    this.hidden = false;
    this.checked = false;
    this.selected = false;
    this.open = false;
    this.min = "";
    this.max = "";
    this.step = "";
    this.rows = 2;
    this.cols = 20;
    this.href = "";
    this.download = "";
    this.title = "";
    this._value = null;

    const self = this;
    this.dataset = new Proxy<Record<string, string | undefined>>(
      {},
      {
        get(_target, prop): string | undefined {
          if (typeof prop !== "string") return undefined;
          return self.getAttribute(camelToDataAttr(prop)) ?? undefined;
        },
        set(_target, prop, value): boolean {
          if (typeof prop === "string") {
            if (value === undefined) {
              self.removeAttribute(camelToDataAttr(prop));
            } else {
              self.setAttribute(camelToDataAttr(prop), String(value));
            }
          }
          return true;
        },
        ownKeys(): string[] {
          const keys: string[] = [];
          for (const k of self.attrs.keys()) {
            if (k.startsWith("data-")) {
              keys.push(dataAttrToCamel(k));
            }
          }
          return keys;
        },
        getOwnPropertyDescriptor(_target, prop) {
          if (typeof prop === "string") {
            const val = self.getAttribute(camelToDataAttr(prop));
            if (val !== null) {
              return { enumerable: true, configurable: true, value: val };
            }
          }
          return undefined;
        },
      },
    );
  }

  get children(): FakeElement[] {
    return this.childNodes.filter((n): n is FakeElement => n.nodeType === 1);
  }

  get childElementCount(): number {
    return this.children.length;
  }

  get className(): string {
    return this.getAttribute("class") ?? "";
  }

  set className(val: string) {
    this.setAttribute("class", val);
  }

  get id(): string {
    return this.getAttribute("id") ?? "";
  }

  set id(val: string) {
    this.setAttribute("id", val);
  }

  get htmlFor(): string {
    return this.getAttribute("for") ?? "";
  }

  set htmlFor(val: string) {
    this.setAttribute("for", val);
  }

  get value(): string {
    if (this.tagName === "SELECT") {
      if (this._value !== null) {
        return this._value;
      }
      const opts = this.querySelectorAll("option");
      const selOpt = opts.find((o) => o.selected);
      if (selOpt) return selOpt.value;
      return opts[0]?.value ?? "";
    }
    return this._value ?? "";
  }

  set value(val: string) {
    const str = String(val ?? "");
    this._value = str;
    if (this.tagName === "SELECT") {
      for (const opt of this.querySelectorAll("option")) {
        opt.selected = opt.value === str;
      }
    }
  }

  get textContent(): string {
    return this.childNodes.map((n) => n.textContent).join("");
  }

  set textContent(val: string) {
    this.childNodes = [];
    const str = String(val ?? "");
    if (str.length > 0) {
      this.appendChild(this.ownerDoc.createTextNode(str));
    }
  }

  get innerHTML(): string {
    return this.childNodes
      .map((n) => {
        if (n.nodeType === 3) {
          return encodeEntities(n.textContent);
        }
        const el = n as FakeElement;
        const tag = el.tagName.toLowerCase();
        const attrPairs: string[] = [];
        for (const [k, v] of el.attrs.entries()) {
          attrPairs.push(`${k}="${encodeEntities(v)}"`);
        }
        const openTag = attrPairs.length > 0 ? `<${tag} ${attrPairs.join(" ")}>` : `<${tag}>`;
        if (VOID_TAGS.has(tag)) return openTag;
        return `${openTag}${el.innerHTML}</${tag}>`;
      })
      .join("");
  }

  set innerHTML(html: string) {
    this.childNodes = [];
    if (!html) return;
    const parsed = parseHtmlFragment(String(html), this.ownerDoc);
    for (const node of parsed) {
      this.appendChild(node);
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

  appendChild<T extends FakeElement | FakeTextNode>(node: T): T {
    if (node.parentElement) {
      node.parentElement.removeChild(node);
    }
    node.parentElement = this;
    this.childNodes.push(node);
    return node;
  }

  removeChild(node: FakeElement | FakeTextNode): void {
    const idx = this.childNodes.indexOf(node);
    if (idx >= 0) {
      this.childNodes.splice(idx, 1);
      node.parentElement = null;
    }
  }

  append(...nodes: Array<FakeElement | FakeTextNode | string>): void {
    for (const n of nodes) {
      if (typeof n === "string") {
        this.appendChild(this.ownerDoc.createTextNode(n));
      } else {
        this.appendChild(n);
      }
    }
  }

  remove(): void {
    if (this.parentElement) {
      this.parentElement.removeChild(this);
    }
  }

  addEventListener(type: string, fn: (ev: FakeEventLike) => void): void {
    const list = this.listeners.get(type) ?? [];
    list.push(fn);
    this.listeners.set(type, list);
  }

  removeEventListener(type: string, fn: (ev: FakeEventLike) => void): void {
    const list = this.listeners.get(type);
    if (!list) return;
    this.listeners.set(
      type,
      list.filter((item) => item !== fn),
    );
  }

  dispatchEvent(ev: FakeEventLike): boolean {
    const eventObj: FakeEventLike = {
      ...ev,
      target: ev.target ?? this,
      bubbles: ev.bubbles ?? true,
      preventDefault: () => {
        eventObj.defaultPrevented = true;
      },
      stopPropagation: () => {
        eventObj.bubbles = false;
      },
    };

    let cur: FakeElement | null = this;
    while (cur) {
      eventObj.currentTarget = cur;
      const list = cur.listeners.get(eventObj.type) ?? [];
      for (const fn of [...list]) {
        fn(eventObj);
      }
      if (eventObj.type === "click" && typeof cur.onclick === "function") {
        cur.onclick(eventObj);
      }
      if (!eventObj.bubbles) break;
      cur = cur.parentElement;
    }
    return !eventObj.defaultPrevented;
  }

  click(): void {
    if (this.disabled) return;
    this.dispatchEvent({ type: "click", bubbles: true });
  }

  closest(selector: string): FakeElement | null {
    let cur: FakeElement | null = this;
    while (cur) {
      if (matchesSelector(cur, selector)) return cur;
      cur = cur.parentElement;
    }
    return null;
  }

  querySelectorAll(selector: string): FakeElement[] {
    const results: FakeElement[] = [];
    const walk = (node: FakeElement): void => {
      for (const child of node.children) {
        if (matchesSelector(child, selector)) {
          results.push(child);
        }
        walk(child);
      }
    };
    walk(this);
    return results;
  }

  querySelector(selector: string): FakeElement | null {
    const walk = (node: FakeElement): FakeElement | null => {
      for (const child of node.children) {
        if (matchesSelector(child, selector)) return child;
        const found = walk(child);
        if (found) return found;
      }
      return null;
    };
    return walk(this);
  }
}

class FakeDocument {
  documentElement: FakeElement;
  body: FakeElement;
  private listeners: Map<string, Array<(ev: FakeEventLike) => void>>;

  constructor() {
    this.listeners = new Map();
    this.documentElement = new FakeElement("html", this);
    this.body = new FakeElement("body", this);
    this.documentElement.appendChild(this.body);
  }

  createElement(tagName: string): FakeElement {
    return new FakeElement(tagName, this);
  }

  createTextNode(text: string): FakeTextNode {
    return new FakeTextNode(text);
  }

  querySelector(selector: string): FakeElement | null {
    return this.body.querySelector(selector);
  }

  querySelectorAll(selector: string): FakeElement[] {
    return this.body.querySelectorAll(selector);
  }

  addEventListener(type: string, fn: (ev: FakeEventLike) => void): void {
    const list = this.listeners.get(type) ?? [];
    list.push(fn);
    this.listeners.set(type, list);
  }

  removeEventListener(type: string, fn: (ev: FakeEventLike) => void): void {
    const list = this.listeners.get(type);
    if (!list) return;
    this.listeners.set(
      type,
      list.filter((item) => item !== fn),
    );
  }

  dispatchEvent(ev: FakeEventLike): void {
    const list = this.listeners.get(ev.type) ?? [];
    for (const fn of [...list]) {
      fn(ev);
    }
  }
}

class FakeWindow {
  private listeners: Map<string, Array<(ev: FakeEventLike) => void>>;

  constructor() {
    this.listeners = new Map();
  }

  addEventListener(type: string, fn: (ev: FakeEventLike) => void): void {
    const list = this.listeners.get(type) ?? [];
    list.push(fn);
    this.listeners.set(type, list);
  }

  removeEventListener(type: string, fn: (ev: FakeEventLike) => void): void {
    const list = this.listeners.get(type);
    if (!list) return;
    this.listeners.set(
      type,
      list.filter((item) => item !== fn),
    );
  }

  dispatchEvent(ev: FakeEventLike): void {
    const list = this.listeners.get(ev.type) ?? [];
    for (const fn of [...list]) {
      fn(ev);
    }
  }
}

interface InstalledDom {
  doc: FakeDocument;
  win: FakeWindow;
  createdBlobUrls: string[];
  revokedBlobUrls: string[];
}

const gAny = globalThis as unknown as {
  document?: unknown;
  window?: unknown;
};
const origDocument = gAny.document;
const origWindow = gAny.window;
const origCreateObjectURL = URL.createObjectURL;
const origRevokeObjectURL = URL.revokeObjectURL;

function installDomShim(): InstalledDom {
  const doc = new FakeDocument();
  const win = new FakeWindow();
  const createdBlobUrls: string[] = [];
  const revokedBlobUrls: string[] = [];

  gAny.document = doc;
  gAny.window = win;
  URL.createObjectURL = () => {
    const u = `blob:nkl-syn-${createdBlobUrls.length + 1}`;
    createdBlobUrls.push(u);
    return u;
  };
  URL.revokeObjectURL = (url: string) => {
    revokedBlobUrls.push(url);
  };

  return { doc, win, createdBlobUrls, revokedBlobUrls };
}

afterEach(() => {
  if (origDocument === undefined) {
    delete gAny.document;
  } else {
    gAny.document = origDocument;
  }
  if (origWindow === undefined) {
    delete gAny.window;
  } else {
    gAny.window = origWindow;
  }
  URL.createObjectURL = origCreateObjectURL;
  URL.revokeObjectURL = origRevokeObjectURL;
});

// --- Tests ---

test("computeHistoryNodeDiff resolves ins/del/rep length delta and feature/primer deltas across sibling branches", () => {
  const history: HistoryNodeTS[] = [
    {
      op: "op_base",
      parents: [],
      tool: "seq_edit",
      actor: "user",
      timestamp_utc: "2026-11-15T00:00:00Z",
      params: {},
      patch: {
        fwd: [{ ins: [0, "ATGC"] }, { feat_add: { id: "feat_backbone" } }],
        rev: [{ del: [0, 4] }, { feat_del: "feat_backbone" }],
      },
    },
    {
      op: "op_branch_a1",
      parents: ["op_base"],
      tool: "seq_edit",
      actor: "agent",
      timestamp_utc: "2026-11-15T00:01:00Z",
      params: {},
      patch: {
        fwd: [
          { ins: [10, "GGGGGGGGGG"] },
          { feat_add: { id: "feat_a_tag" } },
          { primer_add: { id: "prm_a1" } },
        ],
        rev: [
          { del: [10, 20] },
          { feat_del: "feat_a_tag" },
          { primer_del: "prm_a1" },
        ],
      },
    },
    {
      op: "op_branch_a2",
      parents: ["op_branch_a1"],
      tool: "seq_edit",
      actor: "user",
      timestamp_utc: "2026-11-15T00:02:00Z",
      params: {},
      patch: {
        fwd: [{ del: [50, 54] }, { rot: 12 }],
        rev: [{ ins: [50, "ACGT"] }, { rot: -12 }],
      },
    },
    {
      op: "op_branch_b1",
      parents: ["op_base"],
      tool: "seq_edit",
      actor: "pipeline",
      timestamp_utc: "2026-11-15T00:03:00Z",
      params: {},
      patch: {
        fwd: [
          { rep: [20, 25, "TTTTTTTTTTTTTTT"] },
          { feat_add: { id: "feat_b_cds" } },
          { feat_del: "feat_backbone" },
          { primer_add: { id: "prm_b1" } },
        ],
        rev: [
          { rep: [20, 35, "AAAAA"] },
          { feat_del: "feat_b_cds" },
          { feat_add: { id: "feat_backbone" } },
          { primer_del: "prm_b1" },
        ],
      },
    },
  ];

  const rec = makeSyntheticRecord({
    id: "nkl_syn_hist_diff",
    seq: makeSyntheticSeq(250),
    history,
    head_op: "op_branch_a2",
  });

  // Root -> descendant op_branch_a2 (+4 + 10 - 4 = +10 bp)
  const fromRoot = computeHistoryNodeDiff(rec, "__root__", "op_branch_a2");
  assert.equal(fromRoot.lengthDeltaBp, 10);
  assert.deepEqual([...fromRoot.addedFeatures].sort(), ["feat_a_tag", "feat_backbone"]);
  assert.deepEqual(fromRoot.removedFeatures, []);
  assert.deepEqual(fromRoot.addedPrimers, ["prm_a1"]);
  assert.deepEqual(fromRoot.removedPrimers, []);
  assert.deepEqual(
    fromRoot.opsBetween.map((o) => o.op),
    ["op_base", "op_branch_a1", "op_branch_a2"],
  );

  // Sibling diff: op_branch_a2 -> op_branch_b1
  // Rev op_branch_a2 (+4), Rev op_branch_a1 (-10, -feat_a_tag, -prm_a1), Fwd op_branch_b1 (+10, +feat_b_cds, -feat_backbone, +prm_b1)
  const sibling = computeHistoryNodeDiff(rec, "op_branch_a2", "op_branch_b1");
  assert.equal(sibling.lengthDeltaBp, 4);
  assert.deepEqual(sibling.addedFeatures, ["feat_b_cds"]);
  assert.deepEqual([...sibling.removedFeatures].sort(), ["feat_a_tag", "feat_backbone"]);
  assert.deepEqual(sibling.addedPrimers, ["prm_b1"]);
  assert.deepEqual(sibling.removedPrimers, ["prm_a1"]);
  assert.deepEqual(
    sibling.opsBetween.map((o) => o.op),
    ["op_branch_a2", "op_branch_a1", "op_branch_b1"],
  );

  // Self diff is zero
  const selfDiff = computeHistoryNodeDiff(rec, "op_branch_a1", "op_branch_a1");
  assert.equal(selfDiff.lengthDeltaBp, 0);
  assert.equal(selfDiff.opsBetween.length, 0);
});

test("96-well & 384-well Plate QC SVG rendering, CSV export, and PlateHeatmapModal lifecycle", () => {
  const dom = installDomShim();

  const plate96: Record<string, unknown> = {
    plate_format: 96,
    wells: [
      {
        well: "A1",
        status: "ok",
        label: "Clone_A1",
        construct_id: "nkl_syn_plate_c1",
        metric: 99.8,
        identity_pct: 100.0,
        coverage: 100.0,
        tm: 61.5,
      },
      {
        well: "B3",
        status: "warning",
        label: "Clone_B3",
        construct_id: "nkl_syn_plate_c1",
        metric: 84.2,
        identity_pct: 98.5,
        coverage: 94.0,
        tm: 55.2,
        notes: "Low 3' coverage",
      },
      {
        well: "C5",
        status: "error",
        label: "Clone_C5",
        metric: 12.0,
        notes: 'Check "junction", repeat',
      },
    ],
  };

  const svg96 = renderPlateHeatmapSvg(plate96);
  assert.ok(svg96.includes('data-plate-format="96"'));
  assert.equal((svg96.match(/class="nkl-plate-well"/g) ?? []).length, 96);
  assert.ok(svg96.includes('fill="#16a34a" stroke="#e2e8f0" stroke-width="1.2" data-well="A1" data-row="0" data-col="0" data-status="ok"'));
  assert.ok(svg96.includes('fill="#d97706" stroke="#e2e8f0" stroke-width="1.2" data-well="B3" data-row="1" data-col="2" data-status="warning"'));
  assert.ok(svg96.includes('fill="#dc2626" stroke="#e2e8f0" stroke-width="1.2" data-well="C5" data-row="2" data-col="4" data-status="error"'));
  assert.ok(svg96.includes('fill="#334155" stroke="#475569" stroke-width="1" data-well="H12" data-row="7" data-col="11" data-status="empty"'));

  const csv96 = plateToCsv(plate96);
  const csv96Lines = csv96.split("\n");
  assert.equal(csv96Lines.length, 97);
  assert.equal(csv96Lines[0], "well,row,col,status,label,construct_id,metric,identity_pct,coverage,tm,notes");
  assert.ok(csv96Lines[1].startsWith("A1,A,1,ok,Clone_A1,nkl_syn_plate_c1,99.8,100,100,61.5,"));
  assert.ok(csv96Lines[96].startsWith("H12,H,12,empty,"));
  assert.ok(csv96.includes('"Check ""junction"", repeat"'));

  // 384-well plate
  const plate384: Record<string, unknown> = {
    plate_format: 384,
    wells: {
      A1: { status: "ok", label: "HT_001", metric: 100 },
      P24: { status: "error", label: "HT_384", notes: "Frameshift" },
    },
  };
  const svg384 = renderPlateHeatmapSvg(plate384);
  assert.ok(svg384.includes('data-plate-format="384"'));
  assert.equal((svg384.match(/class="nkl-plate-well"/g) ?? []).length, 384);
  assert.ok(svg384.includes('data-well="A1" data-row="0" data-col="0" data-status="ok"'));
  assert.ok(svg384.includes('data-well="P24" data-row="15" data-col="23" data-status="error"'));

  const csv384Lines = plateToCsv(plate384).split("\n");
  assert.equal(csv384Lines.length, 385);
  assert.ok(csv384Lines[1].startsWith("A1,A,1,ok,HT_001"));
  assert.ok(csv384Lines[384].startsWith("P24,P,24,error,HT_384"));

  // PlateHeatmapModal interaction & destroy
  const store = new WorkbenchStore();
  store.openConstruct(
    makeSyntheticRecord({ id: "nkl_syn_plate_c1", name: "pSynPlate", seq: makeSyntheticSeq(400) }),
    { activate: true },
  );
  const modalRoot = dom.doc.createElement("div");
  dom.doc.body.appendChild(modalRoot);
  const modal = new PlateHeatmapModal(modalRoot as unknown as HTMLElement, store);
  assert.equal(modalRoot.style.display, "none");

  store.openPlateHeatmap(plate96, "Synthetic 96-Well QC");
  assert.equal(modalRoot.style.display, "flex");
  assert.ok(modalRoot.innerHTML.includes("Passed: 1"));
  assert.ok(modalRoot.innerHTML.includes("Warning: 1"));
  assert.ok(modalRoot.innerHTML.includes("Failed: 1"));
  assert.ok(modalRoot.innerHTML.includes("Empty: 93"));

  // Click well B3 inside SVG
  const wellB3 = modalRoot.querySelector('[data-well="B3"]');
  assert.ok(wellB3);
  wellB3.click();
  assert.equal(wellB3.classList.contains("is-selected"), true);

  const inspector = modalRoot.querySelector(".nkl-plate-inspector");
  assert.ok(inspector);
  assert.ok(inspector.textContent.includes("Well B3"));
  assert.ok(inspector.textContent.includes("Low 3' coverage"));
  assert.ok(inspector.querySelector('[data-open-construct="nkl_syn_plate_c1"]'));

  // Download CSV button creates & revokes blob URL + pushes toast
  const csvBtn = modalRoot.querySelector('[data-plate-action="csv"]');
  assert.ok(csvBtn);
  csvBtn.click();
  assert.equal(dom.createdBlobUrls.length, 1);
  assert.equal(dom.revokedBlobUrls.length, 1);
  assert.ok(store.getState().toasts.some((t) => t.message.includes("synthetic_96_well_qc.csv")));

  // Escape closes modal
  dom.win.dispatchEvent({ type: "keydown", key: "Escape" });
  assert.equal(store.getState().plateHeatmap.open, false);
  assert.equal(modalRoot.style.display, "none");

  // destroy() unsubscribes and removes window keydown handler
  store.openPlateHeatmap(plate96, "Reopened QC");
  assert.equal(store.getState().plateHeatmap.open, true);
  modal.destroy();
  dom.win.dispatchEvent({ type: "keydown", key: "Escape" });
  assert.equal(store.getState().plateHeatmap.open, true);
});

test("WizardGalleryPanel filtering & WizardHostModal 4-step lifecycle with mocked DaemonClient", async () => {
  const dom = installDomShim();

  const qcManifest: WizardManifestTS = {
    wizard_id: "nkl_syn_wiz_qc",
    title: "Synthetic Colony QC",
    category: "campaign",
    summary: "Validate synthetic clones across 96 wells",
    version: "1.2.0",
    icon: "grid",
    driver: "builtin",
    handler: null,
    steps: [
      { id: "inputs", title: "Inputs", description: "Select construct", field_ids: ["template_id", "strict_qc"] },
      { id: "settings", title: "Settings", description: "Method parameters", field_ids: [] },
      { id: "preview", title: "Preview", description: "Dry run", field_ids: [] },
      { id: "commit", title: "Commit", description: "Run and inspect", field_ids: [] },
    ],
    fields: [
      {
        id: "template_id",
        label: "Template Construct",
        type: "construct",
        required: true,
        default: "",
        options: [],
        help: "Active construct",
        step_id: "inputs",
      },
      {
        id: "strict_qc",
        label: "Strict Junction QC",
        type: "boolean",
        required: false,
        default: true,
        options: [],
        help: "Require 100% junction match",
        step_id: "inputs",
      },
    ],
    pipeline: [],
    outputs: [
      { id: "out_constructs", title: "Constructs", kind: "construct" },
      { id: "out_plate", title: "Plate QC", kind: "plate_heatmap" },
    ],
    tags: ["qc", "plate"],
    examples: [],
  };

  const pcrManifest: WizardManifestTS = {
    wizard_id: "nkl_syn_wiz_pcr",
    title: "Synthetic PCR Designer",
    category: "pcr",
    summary: "Design PCR primers for synthetic DNA",
    version: "1.0.0",
    icon: "flask",
    driver: "builtin",
    handler: null,
    steps: [],
    fields: [],
    pipeline: [],
    outputs: [],
    tags: ["pcr"],
    examples: [],
  };

  const qcDef: WizardDefinitionTS = {
    manifest: qcManifest,
    settings: { min_tm: 58, enzyme_panel: "TypeIIS" },
    settings_schema: {
      min_tm: { type: "number", label: "Minimum Tm", unit: "°C", min: 45, max: 75, step: 0.5 },
      enzyme_panel: { type: "string", label: "Enzyme Panel", options: ["TypeIIS", "Standard6"] },
    },
    dir_path: "configs/wizards/nkl_syn_wiz_qc",
    readme_path: null,
  };

  const generatedConstruct = makeSyntheticRecord({
    id: "nkl_syn_wiz_product_01",
    name: "pSynProduct_01",
    seq: makeSyntheticSeq(650, 2),
  });

  const plate96 = {
    plate_format: 96,
    wells: [
      { well: "A1", status: "ok", label: "pSynProduct_01", construct_id: "nkl_syn_wiz_product_01" },
      { well: "A2", status: "warning", label: "pSynProduct_02" },
    ],
  };

  const patchedCalls: Array<Record<string, unknown>> = [];
  const previewPayloads: Array<Record<string, unknown>> = [];
  const runPayloads: Array<Record<string, unknown>> = [];

  const mockClient = new DaemonClient({
    baseUrl: "http://127.0.0.1:8765",
    token: "nkl_syn_wiz_tok",
    fetchImpl: async (url, init) => {
      const method = (init?.method ?? "GET").toUpperCase();
      const body = init?.body ? (JSON.parse(String(init.body)) as Record<string, unknown>) : {};
      const pathname = new URL(url).pathname;

      if (method === "GET" && pathname === "/api/wizards") {
        return new Response(JSON.stringify({ wizards: [qcManifest, pcrManifest] }), {
          status: 200,
          headers: { "Content-Type": "application/json" },
        });
      }
      if (method === "GET" && pathname === "/api/wizards/nkl_syn_wiz_qc") {
        return new Response(JSON.stringify(qcDef), {
          status: 200,
          headers: { "Content-Type": "application/json" },
        });
      }
      if (method === "PATCH" && pathname === "/api/wizards/nkl_syn_wiz_qc/settings") {
        patchedCalls.push(body);
        const updated = {
          ...qcDef,
          settings: { ...qcDef.settings, ...body },
          tx_id: "tx_wiz_set_01",
        };
        return new Response(JSON.stringify(updated), {
          status: 200,
          headers: { "Content-Type": "application/json" },
        });
      }
      if (method === "POST" && pathname === "/api/wizards/nkl_syn_wiz_qc/preview") {
        previewPayloads.push(body);
        const res: WizardRunResultTS = {
          wizard_id: "nkl_syn_wiz_qc",
          status: "warning",
          summary: "Preview completed with 1 Tm warning",
          inputs: (body.inputs as Record<string, unknown>) ?? {},
          settings_used: (body.settings_overrides as Record<string, unknown>) ?? {},
          constructs: [],
          tables: [
            {
              title: "Clone Preview",
              columns: ["well", "status"],
              rows: [{ well: "A1", status: "ok" }],
            },
          ],
          plate_heatmap: null,
          gel_lanes: [{ name: "Preview_Amplicon", fragment_sizes_bp: [950, 320] }],
          molstar_annotations: [],
          artifacts: [],
          metrics: { pass_rate: "95%" },
          step_logs: [{ status: "warning", message: "Well A2 below Tm threshold" }],
          tx_id: null,
          duration_ms: 14.2,
        };
        return new Response(JSON.stringify(res), {
          status: 200,
          headers: { "Content-Type": "application/json" },
        });
      }
      if (method === "POST" && pathname === "/api/wizards/nkl_syn_wiz_qc/run") {
        runPayloads.push(body);
        const res: WizardRunResultTS = {
          wizard_id: "nkl_syn_wiz_qc",
          status: "ok",
          summary: "Committed 1 synthetic product construct",
          inputs: (body.inputs as Record<string, unknown>) ?? {},
          settings_used: { min_tm: 62 },
          constructs: [generatedConstruct as unknown as Record<string, unknown>],
          tables: [],
          plate_heatmap: plate96,
          gel_lanes: [{ name: "Product_Digest", fragment_sizes_bp: [1200, 450] }],
          molstar_annotations: [],
          artifacts: [{ title: "Plate CSV", path: "outputs/plate_qc.csv" }],
          metrics: { clones_passed: 1 },
          step_logs: [],
          tx_id: "tx_wiz_run_01",
          duration_ms: 28.5,
        };
        return new Response(JSON.stringify(res), {
          status: 200,
          headers: { "Content-Type": "application/json" },
        });
      }
      return new Response(JSON.stringify({ error: `Unexpected route ${method} ${pathname}` }), {
        status: 404,
      });
    },
  });

  const store = new WorkbenchStore();
  const baseConstruct = makeSyntheticRecord({
    id: "nkl_syn_base_01",
    name: "pSynBase",
    seq: makeSyntheticSeq(500),
  });
  store.openConstruct(baseConstruct, { activate: true });

  const galleryEl = dom.doc.createElement("div");
  const hostEl = dom.doc.createElement("div");
  dom.doc.body.append(galleryEl, hostEl);

  const gallery = new WizardGalleryPanel(galleryEl as unknown as HTMLElement, store, mockClient);
  const hostModal = new WizardHostModal(hostEl as unknown as HTMLElement, store, mockClient);

  await flushMicrotasks();
  assert.equal(galleryEl.querySelectorAll(".nkl-wizard-card").length, 2);

  // Filter by category tab
  const campaignTab = galleryEl.querySelector('[data-category="campaign"]');
  assert.ok(campaignTab);
  campaignTab.click();
  let visibleCards = galleryEl.querySelectorAll(".nkl-wizard-card");
  assert.equal(visibleCards.length, 1);
  assert.equal(visibleCards[0].dataset.wizardId, "nkl_syn_wiz_qc");

  // Reset to All and filter by search query
  const allTab = galleryEl.querySelector('[data-category="all"]');
  assert.ok(allTab);
  allTab.click();
  const searchInput = galleryEl.querySelector(".nkl-wizard-search");
  assert.ok(searchInput);
  searchInput.value = "pcr";
  searchInput.dispatchEvent({ type: "input" });
  visibleCards = galleryEl.querySelectorAll(".nkl-wizard-card");
  assert.equal(visibleCards.length, 1);
  assert.equal(visibleCards[0].dataset.wizardId, "nkl_syn_wiz_pcr");

  // Clear search and launch QC wizard
  searchInput.value = "";
  searchInput.dispatchEvent({ type: "input" });
  const launchBtn = galleryEl.querySelector('[data-launch-wizard="nkl_syn_wiz_qc"]');
  assert.ok(launchBtn);
  launchBtn.click();

  await flushMicrotasks();
  assert.equal(store.getState().wizardHost.open, true);
  assert.equal(store.getState().wizardHost.activeWizardId, "nkl_syn_wiz_qc");
  assert.equal(store.getState().wizardHost.inputs.template_id, "nkl_syn_base_01");
  assert.equal(store.getState().wizardHost.inputs.strict_qc, true);
  assert.equal(hostEl.style.display, "flex");

  const templateSelect = hostEl.querySelector("#nkl-wiz-in-template_id");
  assert.ok(templateSelect);
  assert.equal(templateSelect.value, "nkl_syn_base_01");

  // Step 2: Settings & Save Defaults to TOML
  const step2Btn = hostEl.querySelector('[data-step-index="1"]');
  assert.ok(step2Btn);
  step2Btn.click();

  const saveTomlBtnBefore = hostEl.querySelector('[data-wizard-action="save-toml"]');
  assert.ok(saveTomlBtnBefore);
  assert.equal(saveTomlBtnBefore.disabled, true);

  const minTmInput = hostEl.querySelector("#nkl-wiz-set-min_tm");
  assert.ok(minTmInput);
  minTmInput.value = "62";
  minTmInput.dispatchEvent({ type: "input" });
  assert.equal(store.getState().wizardHost.settingsPatch.min_tm, 62);
  assert.equal(saveTomlBtnBefore.disabled, false);

  saveTomlBtnBefore.click();
  await flushMicrotasks();
  assert.equal(patchedCalls.length, 1);
  assert.deepEqual(patchedCalls[0], { min_tm: 62 });
  assert.deepEqual(store.getState().wizardHost.settingsPatch, {});
  assert.equal(store.getState().wizardHost.definition?.settings.min_tm, 62);

  // Step 3: Dry Run Preview QC
  const step3Btn = hostEl.querySelector('[data-step-index="2"]');
  assert.ok(step3Btn);
  step3Btn.click();

  const runPreviewBtn = hostEl.querySelector('[data-wizard-action="run-preview"]');
  assert.ok(runPreviewBtn);
  runPreviewBtn.click();
  await flushMicrotasks();

  assert.equal(previewPayloads.length, 1);
  assert.equal(previewPayloads[0].active_construct_id, "nkl_syn_base_01");
  assert.equal(store.getState().constructs.length, 1, "preview must not mutate open constructs");
  assert.ok(hostEl.innerHTML.includes("Preview completed with 1 Tm warning"));
  assert.ok(hostEl.innerHTML.includes("Well A2 below Tm threshold"));
  assert.ok(hostEl.querySelector(".nkl-wizard-gel-preview"));

  // Step 4: Execute & Commit
  const step4Btn = hostEl.querySelector('[data-step-index="3"]');
  assert.ok(step4Btn);
  step4Btn.click();

  const commitBtn = hostEl.querySelector('[data-wizard-action="execute-commit"]');
  assert.ok(commitBtn);
  commitBtn.click();
  await flushMicrotasks();

  assert.equal(runPayloads.length, 1);
  assert.equal(store.getState().constructs.length, 2);
  assert.equal(store.getState().activeConstructId, "nkl_syn_wiz_product_01");
  assert.equal(store.getState().digestPreviewLanes.length, 1);
  assert.deepEqual(store.getState().digestPreviewLanes[0].fragmentSizesBp, [1200, 450]);
  assert.ok(hostEl.innerHTML.includes("tx_wiz_run_01"));

  const openPlateBtn = hostEl.querySelector('[data-wizard-action="open-plate"]');
  assert.ok(openPlateBtn);
  openPlateBtn.click();
  assert.equal(store.getState().plateHeatmap.open, true);
  assert.deepEqual(store.getState().plateHeatmap.plateData, plate96);

  gallery.destroy();
  hostModal.destroy();
});

test("JournalDrawer & executeJournalTxRevert restore constructs, ui_settings, and refresh journal/files", async () => {
  const dom = installDomShim();

  const restoredRecord = makeSyntheticRecord({
    id: "nkl_syn_j_edit",
    name: "pSynJournalEdit",
    seq: makeSyntheticSeq(400),
  });
  const mutatedRecord = makeSyntheticRecord({
    id: "nkl_syn_j_edit",
    name: "pSynJournalEdit",
    seq: makeSyntheticSeq(200),
  });
  const transientCreatedRecord = makeSyntheticRecord({
    id: "nkl_syn_j_created",
    name: "pSynTransient",
    seq: makeSyntheticSeq(150, 3),
  });

  const restoredUiConfig: UiConfigBundleTS = createDefaultUiConfig();
  restoredUiConfig.layout.fred_dock_width_px = 360;
  restoredUiConfig.sequence_view.bases_per_row = 80;

  const modifiedUiConfig: UiConfigBundleTS = createDefaultUiConfig();
  modifiedUiConfig.layout.fred_dock_width_px = 470;
  modifiedUiConfig.sequence_view.bases_per_row = 120;

  let revertedFlag = false;
  let revertCalls = 0;
  let uiSettingsCalls = 0;

  const entryCommitted: JournalEntryTS = {
    tx_id: "tx_j_01",
    timestamp: "2026-11-15T01:20:00Z",
    actor: "fred",
    summary: "Trimmed plasmid, created transient product, and widened dock",
    status: "committed",
    reverted_at: null,
    mutations: [
      {
        kind: "construct_op",
        construct_id: "nkl_syn_j_edit",
        existed_before: true,
        before_construct: restoredRecord as unknown as Record<string, unknown>,
        after_construct: mutatedRecord as unknown as Record<string, unknown>,
        detail: { op: "delete" },
      },
      {
        kind: "construct_op",
        construct_id: "nkl_syn_j_created",
        existed_before: false,
        before_construct: null,
        after_construct: transientCreatedRecord as unknown as Record<string, unknown>,
        detail: { op: "create" },
      },
      {
        kind: "config_edit",
        path: "configs/ui_settings.toml",
        existed_before: true,
        detail: { fred_dock_width_px: 470 },
      },
    ],
    metadata: {},
  };

  const entryOlderReverted: JournalEntryTS = {
    tx_id: "tx_j_00",
    timestamp: "2026-11-15T01:10:00Z",
    actor: "user",
    summary: "Earlier edit",
    status: "reverted",
    reverted_at: "2026-11-15T01:12:00Z",
    mutations: [],
    metadata: {},
  };

  const mockClient = new DaemonClient({
    baseUrl: "http://127.0.0.1:8765",
    token: "nkl_syn_j_tok",
    fetchImpl: async (url, init) => {
      const method = (init?.method ?? "GET").toUpperCase();
      const pathname = new URL(url).pathname;

      if (method === "GET" && pathname === "/api/journal") {
        const list = [
          revertedFlag
            ? { ...entryCommitted, status: "reverted", reverted_at: "2026-11-15T01:25:00Z" }
            : entryCommitted,
          entryOlderReverted,
        ];
        return new Response(JSON.stringify({ entries: list }), {
          status: 200,
          headers: { "Content-Type": "application/json" },
        });
      }
      if (method === "POST" && pathname === "/api/journal/tx_j_01/revert") {
        revertCalls++;
        revertedFlag = true;
        return new Response(
          JSON.stringify({
            ok: true,
            entry: { ...entryCommitted, status: "reverted", reverted_at: "2026-11-15T01:25:00Z" },
            open_records: [restoredRecord],
            ui_settings: restoredUiConfig,
          }),
          { status: 200, headers: { "Content-Type": "application/json" } },
        );
      }
      if (method === "GET" && pathname === "/api/ui/settings") {
        uiSettingsCalls++;
        return new Response(JSON.stringify({ settings: restoredUiConfig }), {
          status: 200,
          headers: { "Content-Type": "application/json" },
        });
      }
      if (method === "GET" && pathname === "/api/workspace/files") {
        return new Response(
          JSON.stringify({
            workspace_root: "/tmp/nkl_syn_j_ws",
            files: [{ path: "constructs/restored_plasmid.nkl", ext: ".nkl", size: 840 }],
          }),
          { status: 200, headers: { "Content-Type": "application/json" } },
        );
      }
      return new Response(JSON.stringify({ error: `Unexpected ${method} ${pathname}` }), {
        status: 404,
      });
    },
  });

  const store = new WorkbenchStore();
  store.applyUiConfig(modifiedUiConfig);
  store.openConstruct(mutatedRecord, { activate: true, dirty: true });
  store.openConstruct(transientCreatedRecord, { activate: false, dirty: true });
  assert.equal(store.getState().layout.fredDockWidthPx, 470);
  assert.equal(store.getState().basesPerRow, 120);

  const drawerEl = dom.doc.createElement("div");
  dom.doc.body.appendChild(drawerEl);
  const drawer = new JournalDrawer(drawerEl as unknown as HTMLElement, store, mockClient);
  assert.equal(drawerEl.hidden, true);

  store.openJournalDrawer(true);
  await flushMicrotasks();

  assert.equal(drawerEl.hidden, false);
  const cards = drawerEl.querySelectorAll(".nkl-journal-entry");
  assert.equal(cards.length, 2);
  assert.equal(cards[0].dataset.txId, "tx_j_01");
  assert.equal(cards[1].dataset.txId, "tx_j_00");

  const olderBtn = cards[1].querySelector(".nkl-journal-revert-btn");
  assert.ok(olderBtn);
  assert.equal(olderBtn.disabled, true);
  assert.equal(olderBtn.textContent, "Reverted");

  const revertBtn = cards[0].querySelector(".nkl-journal-revert-btn");
  assert.ok(revertBtn);
  assert.equal(revertBtn.disabled, false);
  assert.equal(revertBtn.textContent, "Revert Tx");

  // Trigger 1-click atomic revert
  revertBtn.click();
  await flushMicrotasks();

  assert.equal(revertCalls, 1);
  assert.equal(uiSettingsCalls, 1);
  assert.equal(store.getState().constructs.length, 1);
  assert.equal(store.getState().constructs[0].id, "nkl_syn_j_edit");
  assert.equal(store.getState().constructs[0].current.length, 400);
  assert.equal(store.getState().layout.fredDockWidthPx, 360);
  assert.equal(store.getState().basesPerRow, 80);
  assert.equal(store.getState().workspaceFiles.length, 1);
  assert.equal(store.getState().workspaceFiles[0].path, "constructs/restored_plasmid.nkl");

  const updatedRevertBtn = drawerEl.querySelector('.nkl-journal-entry[data-tx-id="tx_j_01"] .nkl-journal-revert-btn');
  assert.ok(updatedRevertBtn);
  assert.equal(updatedRevertBtn.disabled, true);
  assert.equal(updatedRevertBtn.textContent, "Reverted");

  drawer.destroy();

  // Verify executeJournalTxRevert falls back to response.ui_settings if GET /api/ui/settings fails
  const fallbackStore = new WorkbenchStore();
  fallbackStore.applyUiConfig(modifiedUiConfig);
  fallbackStore.openConstruct(mutatedRecord, { activate: true });

  const fallbackClient = new DaemonClient({
    baseUrl: "http://127.0.0.1:8765",
    token: "nkl_syn_j_fb",
    fetchImpl: async (url, init) => {
      const pathname = new URL(url).pathname;
      const method = (init?.method ?? "GET").toUpperCase();
      if (method === "POST" && pathname === "/api/journal/tx_j_01/revert") {
        return new Response(
          JSON.stringify({
            ok: true,
            entry: { ...entryCommitted, status: "reverted" },
            open_records: [restoredRecord],
            ui_settings: restoredUiConfig,
          }),
          { status: 200, headers: { "Content-Type": "application/json" } },
        );
      }
      if (pathname === "/api/ui/settings") {
        return new Response(JSON.stringify({ error: "settings offline" }), { status: 500 });
      }
      return new Response(JSON.stringify({ workspace_root: ".", files: [], entries: [] }), {
        status: 200,
        headers: { "Content-Type": "application/json" },
      });
    },
  });

  await executeJournalTxRevert("tx_j_01", fallbackStore, fallbackClient, {
    refreshJournal: false,
  });
  assert.equal(fallbackStore.getState().constructs[0].current.length, 400);
  assert.equal(fallbackStore.getState().layout.fredDockWidthPx, 360);
  assert.equal(fallbackStore.getState().basesPerRow, 80);
});
