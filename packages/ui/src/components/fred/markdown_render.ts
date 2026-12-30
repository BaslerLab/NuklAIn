// Single-pass O(N) safe GFM Markdown renderer, inline DNA folder, and clickable 1D/3D coordinate chips.
// Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)

import type { WorkbenchStore } from "../../state/store.ts";
import { residueToDnaCodon } from "../../viewers/molstar_viewer.ts";

export interface ParsedBpRange {
  start1: number;
  end1: number;
  start0: number;
  end0: number;
}

export interface ParsedResidueRef {
  chain: string;
  resSeq: number;
  ref: string;
}

export interface RenderFredMarkdownOptions {
  maxInlineDnaBases?: number;
}

const DEFAULT_MAX_INLINE_DNA_BASES = 120;
const SAFE_HTTP_URL_RE = /^https?:\/\/[^\s<>"']+$/i;
const STANDALONE_BP_RE =
  /^(?:(?:bp|nt)\s+)?(\d{1,3}(?:,\d{3})+|\d+)\.\.(\d{1,3}(?:,\d{3})+|\d+)(?:\s*bp)?$/i;
const STANDALONE_RESIDUE_RE = /^(?:[Cc]hain\s+)?([A-Z]):(\d{1,5})$/;
const DNA_ONLY_RE = /^[ACGTUNacgtun]+$/;

export function escapeMarkdownHtml(text: string): string {
  return text
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");
}

function parseGroupedInt(raw: string): number | null {
  if (!raw) {
    return null;
  }
  const digits = raw.includes(",") ? raw.replace(/,/g, "") : raw;
  if (!/^\d+$/.test(digits)) {
    return null;
  }
  const value = Number.parseInt(digits, 10);
  if (!Number.isSafeInteger(value) || value < 0) {
    return null;
  }
  return value;
}

export function parseBpRangeText(raw: string): ParsedBpRange | null {
  const match = raw.trim().match(STANDALONE_BP_RE);
  if (!match) {
    return null;
  }
  const start1 = parseGroupedInt(match[1] ?? "");
  const end1 = parseGroupedInt(match[2] ?? "");
  if (start1 === null || end1 === null) {
    return null;
  }
  return {
    start1,
    end1,
    start0: Math.max(0, start1 - 1),
    end0: end1,
  };
}

export function parseResidueRefText(raw: string): ParsedResidueRef | null {
  const match = raw.trim().match(STANDALONE_RESIDUE_RE);
  if (!match) {
    return null;
  }
  const chain = match[1] ?? "";
  const resSeq = Number.parseInt(match[2] ?? "", 10);
  if (!chain || !Number.isSafeInteger(resSeq) || resSeq <= 0) {
    return null;
  }
  return {
    chain,
    resSeq,
    ref: `${chain}:${resSeq}`,
  };
}

function buildBpChipHtml(label: string, start1: number, end1: number): string {
  const start0 = Math.max(0, start1 - 1);
  const safeLabel = escapeMarkdownHtml(label);
  return (
    `<button type="button" class="nkl-coord-chip is-bp" ` +
    `data-coord-kind="bp" data-bp-start="${start1}" data-bp-end="${end1}" ` +
    `title="Select bases ${start1}..${end1} (0-based [${start0}, ${end1}))">` +
    `${safeLabel}</button>`
  );
}

function buildResidueChipHtml(label: string, chain: string, resSeq: number): string {
  const ref = `${chain}:${resSeq}`;
  const safeLabel = escapeMarkdownHtml(label);
  const safeRef = escapeMarkdownHtml(ref);
  const safeChain = escapeMarkdownHtml(chain);
  return (
    `<button type="button" class="nkl-coord-chip is-residue" ` +
    `data-coord-kind="residue" data-residue-ref="${safeRef}" ` +
    `data-chain="${safeChain}" data-res-seq="${resSeq}" ` +
    `title="Highlight 3D residue ${safeRef}">` +
    `${safeLabel}</button>`
  );
}

function buildDnaFoldHtml(dnaSeq: string): string {
  const escaped = escapeMarkdownHtml(dnaSeq);
  return `<details class="nkl-dna-fold"><summary>DNA snippet (${dnaSeq.length} bp)</summary><code>${escaped}</code></details>`;
}

function isDigitChar(code: number): boolean {
  return code >= 48 && code <= 57;
}

function isUpperAlpha(code: number): boolean {
  return code >= 65 && code <= 90;
}

function isAsciiAlphaNum(code: number): boolean {
  return (
    (code >= 48 && code <= 57) ||
    (code >= 65 && code <= 90) ||
    (code >= 97 && code <= 122)
  );
}

function isResidueBoundaryChar(code: number): boolean {
  return isAsciiAlphaNum(code) || code === 95 || code === 45; // _ or -
}

function isResidueTrailingForbidden(code: number): boolean {
  return isAsciiAlphaNum(code) || code === 95 || code === 58; // _ or :
}

function isDnaBaseCode(code: number): boolean {
  switch (code) {
    case 65: // A
    case 67: // C
    case 71: // G
    case 84: // T
    case 85: // U
    case 78: // N
    case 97: // a
    case 99: // c
    case 103: // g
    case 116: // t
    case 117: // u
    case 110: // n
      return true;
    default:
      return false;
  }
}

function isWhitespaceCode(code: number): boolean {
  return code === 32 || code === 9 || code === 10 || code === 13;
}

function tryConsumeGroupedInt(
  text: string,
  start: number,
): { value: number; end: number } | null {
  const len = text.length;
  if (start >= len || !isDigitChar(text.charCodeAt(start))) {
    return null;
  }
  let p = start;
  let commaGroupMode = false;
  let groupDigits = 0;

  // Read initial digit run
  while (p < len && isDigitChar(text.charCodeAt(p))) {
    p++;
  }
  const firstRunLen = p - start;

  if (p < len && text.charCodeAt(p) === 44 /* ',' */ && firstRunLen >= 1 && firstRunLen <= 3) {
    // Check if valid ,ddd groups follow
    let probe = p;
    let validGroups = false;
    while (probe < len && text.charCodeAt(probe) === 44) {
      if (
        probe + 3 < len &&
        isDigitChar(text.charCodeAt(probe + 1)) &&
        isDigitChar(text.charCodeAt(probe + 2)) &&
        isDigitChar(text.charCodeAt(probe + 3)) &&
        (probe + 4 >= len || !isDigitChar(text.charCodeAt(probe + 4)))
      ) {
        validGroups = true;
        commaGroupMode = true;
        groupDigits += 3;
        probe += 4;
      } else {
        break;
      }
    }
    if (validGroups) {
      p = probe;
    }
  }

  if (!commaGroupMode && firstRunLen > 12) {
    return null;
  }
  const val = parseGroupedInt(text.slice(start, p));
  if (val === null) {
    return null;
  }
  return { value: val, end: p };
}

function tryMatchBpChipAt(
  text: string,
  i: number,
): { end: number; html: string } | null {
  const len = text.length;
  if (i > 0) {
    const prev = text.charCodeAt(i - 1);
    if (isDigitChar(prev) || prev === 46 /* '.' */) {
      return null;
    }
  }

  let p = i;
  const c0 = text.charCodeAt(i);
  const startsWithPrefix =
    c0 === 98 || c0 === 66 || c0 === 110 || c0 === 78; // b/B/n/N
  if (startsWithPrefix && p + 2 < len) {
    const two = text.slice(p, p + 2).toLowerCase();
    if ((two === "bp" || two === "nt") && isWhitespaceCode(text.charCodeAt(p + 2))) {
      if (i > 0 && isAsciiAlphaNum(text.charCodeAt(i - 1))) {
        return null;
      }
      p += 2;
      while (p < len && (text.charCodeAt(p) === 32 || text.charCodeAt(p) === 9)) {
        p++;
      }
    }
  }

  const num1 = tryConsumeGroupedInt(text, p);
  if (!num1) {
    return null;
  }
  p = num1.end;
  if (p + 1 >= len || text.charCodeAt(p) !== 46 || text.charCodeAt(p + 1) !== 46) {
    return null;
  }
  p += 2;

  const num2 = tryConsumeGroupedInt(text, p);
  if (!num2) {
    return null;
  }
  p = num2.end;

  // Optional trailing `\s*bp`
  let probe = p;
  while (probe < len && (text.charCodeAt(probe) === 32 || text.charCodeAt(probe) === 9)) {
    probe++;
  }
  if (
    probe + 1 < len &&
    (text.charCodeAt(probe) === 98 || text.charCodeAt(probe) === 66) &&
    (text.charCodeAt(probe + 1) === 112 || text.charCodeAt(probe + 1) === 80)
  ) {
    const afterBp = probe + 2;
    if (
      afterBp >= len ||
      (!isDigitChar(text.charCodeAt(afterBp)) && text.charCodeAt(afterBp) !== 46)
    ) {
      p = afterBp;
    }
  }

  if (p < len) {
    const nextCode = text.charCodeAt(p);
    if (isDigitChar(nextCode) || nextCode === 46 /* '.' */) {
      return null;
    }
  }

  const label = text.slice(i, p);
  return {
    end: p,
    html: buildBpChipHtml(label, num1.value, num2.value),
  };
}

function tryMatchResidueChipAt(
  text: string,
  i: number,
): { end: number; html: string } | null {
  const len = text.length;
  if (i > 0 && isResidueBoundaryChar(text.charCodeAt(i - 1))) {
    return null;
  }

  let p = i;
  const ch = text.charCodeAt(i);
  if (
    (ch === 67 || ch === 99) &&
    p + 6 < len &&
    text.slice(p, p + 5).toLowerCase() === "chain" &&
    (text.charCodeAt(p + 5) === 32 || text.charCodeAt(p + 5) === 9)
  ) {
    p += 5;
    while (p < len && (text.charCodeAt(p) === 32 || text.charCodeAt(p) === 9)) {
      p++;
    }
  }

  if (p + 2 >= len || !isUpperAlpha(text.charCodeAt(p)) || text.charCodeAt(p + 1) !== 58 /* ':' */) {
    return null;
  }
  const chain = text[p] ?? "";
  p += 2;
  const digitStart = p;
  while (p < len && isDigitChar(text.charCodeAt(p)) && p - digitStart < 6) {
    p++;
  }
  const digitCount = p - digitStart;
  if (digitCount < 1 || digitCount > 5) {
    return null;
  }
  if (p < len && isResidueTrailingForbidden(text.charCodeAt(p))) {
    return null;
  }
  const resSeq = Number.parseInt(text.slice(digitStart, p), 10);
  if (!Number.isSafeInteger(resSeq) || resSeq <= 0) {
    return null;
  }
  return {
    end: p,
    html: buildResidueChipHtml(text.slice(i, p), chain, resSeq),
  };
}

function tryMatchBareUrlAt(text: string, i: number): { end: number; url: string } | null {
  let prefixLen = 0;
  if (text.startsWith("https://", i) || text.startsWith("HTTPS://", i)) {
    prefixLen = 8;
  } else if (text.startsWith("http://", i) || text.startsWith("HTTP://", i)) {
    prefixLen = 7;
  } else {
    return null;
  }
  let p = i + prefixLen;
  const len = text.length;
  while (p < len) {
    const code = text.charCodeAt(p);
    if (
      isWhitespaceCode(code) ||
      code === 60 || // <
      code === 62 || // >
      code === 34 || // "
      code === 39 || // '
      code === 41 // )
    ) {
      break;
    }
    p++;
  }
  while (p > i + prefixLen) {
    const tail = text.charCodeAt(p - 1);
    if (
      tail === 46 || // .
      tail === 44 || // ,
      tail === 59 || // ;
      tail === 58 || // :
      tail === 33 || // !
      tail === 63 // ?
    ) {
      p--;
    } else {
      break;
    }
  }
  if (p <= i + prefixLen) {
    return null;
  }
  const candidate = text.slice(i, p);
  if (!SAFE_HTTP_URL_RE.test(candidate)) {
    return null;
  }
  return { end: p, url: candidate };
}

function shouldFoldDna(seq: string, maxInlineDnaBases: number): boolean {
  const minThreshold = maxInlineDnaBases < 8 ? 8 : maxInlineDnaBases;
  if (seq.length <= minThreshold) {
    return false;
  }
  return DNA_ONLY_RE.test(seq);
}

interface InlineOptions {
  allowLinks: boolean;
  allowChips: boolean;
  allowEmphasis: boolean;
  maxInlineDnaBases: number;
  depth: number;
}

/**
 * Single-pass O(N) inline tokenizer using monotonic delimiter lookahead caches
 * so unbalanced backticks, brackets, or asterisks never backtrack quadratically.
 */
function renderInlineLinear(rawText: string, opts: InlineOptions): string {
  const n = rawText.length;
  if (n === 0) {
    return "";
  }

  const out: string[] = [];
  let plainStart = 0;

  // Monotonic lookahead caches (-2 = uninitialized, -1 = none left)
  let cachedBacktick = -2;
  let cachedCloseBracket = -2;
  let cachedNextOpenBracket = -2;
  let cachedDoubleStar = -2;
  let cachedSingleStar = -2;

  const flushPlain = (upTo: number) => {
    if (upTo > plainStart) {
      out.push(escapeMarkdownHtml(rawText.slice(plainStart, upTo)));
    }
  };

  let i = 0;
  while (i < n) {
    const code = rawText.charCodeAt(i);

    // 1) Inline code spans (`...`)
    if (code === 96 /* '`' */) {
      if (cachedBacktick !== -1 && cachedBacktick <= i) {
        cachedBacktick = rawText.indexOf("`", i + 1);
      }
      if (cachedBacktick === -1) {
        // No closing backtick left anywhere: flush rest of string cleanly
        i++;
        continue;
      }
      const codeBody = rawText.slice(i + 1, cachedBacktick);
      if (codeBody.includes("\n")) {
        i++;
        continue;
      }
      flushPlain(i);
      const trimmed = codeBody.trim();
      let emitted = "";
      if (opts.allowChips) {
        const bp = parseBpRangeText(trimmed);
        if (bp) {
          emitted = `<code class="nkl-md-code-coord">${buildBpChipHtml(trimmed, bp.start1, bp.end1)}</code>`;
        } else {
          const res = parseResidueRefText(trimmed);
          if (res) {
            emitted = `<code class="nkl-md-code-coord">${buildResidueChipHtml(trimmed, res.chain, res.resSeq)}</code>`;
          }
        }
      }
      if (!emitted) {
        if (trimmed && shouldFoldDna(trimmed, opts.maxInlineDnaBases)) {
          emitted = buildDnaFoldHtml(trimmed);
        } else {
          emitted = `<code>${escapeMarkdownHtml(codeBody)}</code>`;
        }
      }
      out.push(emitted);
      i = cachedBacktick + 1;
      plainStart = i;
      continue;
    }

    // 2) Markdown links [label](url)
    if (opts.allowLinks && code === 91 /* '[' */) {
      if (cachedCloseBracket !== -1 && cachedCloseBracket <= i) {
        cachedCloseBracket = rawText.indexOf("]", i + 1);
      }
      if (cachedCloseBracket === -1) {
        i++;
        continue;
      }
      if (
        cachedCloseBracket + 1 < n &&
        rawText.charCodeAt(cachedCloseBracket + 1) === 40 /* '(' */
      ) {
        if (cachedNextOpenBracket !== -1 && cachedNextOpenBracket <= i) {
          cachedNextOpenBracket = rawText.indexOf("[", i + 1);
        }
        const label = rawText.slice(i + 1, cachedCloseBracket);
        if (
          !label.includes("\n") &&
          (cachedNextOpenBracket === -1 || cachedNextOpenBracket > cachedCloseBracket)
        ) {
          const closeParen = rawText.indexOf(")", cachedCloseBracket + 2);
          if (closeParen !== -1) {
            const rawUrl = rawText.slice(cachedCloseBracket + 2, closeParen);
            if (!rawUrl.includes("\n") && SAFE_HTTP_URL_RE.test(rawUrl.trim())) {
              flushPlain(i);
              const safeHref = escapeMarkdownHtml(rawUrl.trim());
              const renderedLabel = renderInlineLinear(label, {
                allowLinks: false,
                allowChips: false,
                allowEmphasis: opts.allowEmphasis,
                maxInlineDnaBases: opts.maxInlineDnaBases,
                depth: opts.depth + 1,
              });
              out.push(
                `<a class="nkl-md-link" href="${safeHref}" target="_blank" rel="noopener noreferrer">${renderedLabel}</a>`,
              );
              i = closeParen + 1;
              plainStart = i;
              continue;
            }
          }
        }
      }
      i++;
      continue;
    }

    // 3) Bare http(s) URLs
    if (opts.allowLinks && (code === 104 /* 'h' */ || code === 72 /* 'H' */)) {
      const urlHit = tryMatchBareUrlAt(rawText, i);
      if (urlHit) {
        flushPlain(i);
        const safeHref = escapeMarkdownHtml(urlHit.url);
        out.push(
          `<a class="nkl-md-link" href="${safeHref}" target="_blank" rel="noopener noreferrer">${safeHref}</a>`,
        );
        i = urlHit.end;
        plainStart = i;
        continue;
      }
    }

    // 4) Bold (**...**) and Italic (*...*)
    if (opts.allowEmphasis && opts.depth < 3 && code === 42 /* '*' */) {
      let runLen = 1;
      while (i + runLen < n && rawText.charCodeAt(i + runLen) === 42) {
        runLen++;
      }
      if (runLen >= 3) {
        // Treat runs of 3+ stars cleanly in O(runLen) without backtracking
        i += runLen;
        continue;
      }
      if (runLen === 2) {
        if (cachedDoubleStar !== -1 && cachedDoubleStar <= i + 1) {
          cachedDoubleStar = rawText.indexOf("**", i + 2);
        }
        if (cachedDoubleStar !== -1) {
          const inner = rawText.slice(i + 2, cachedDoubleStar);
          if (inner.length > 0 && !inner.includes("\n")) {
            flushPlain(i);
            const innerHtml = renderInlineLinear(inner, {
              ...opts,
              depth: opts.depth + 1,
            });
            out.push(`<strong>${innerHtml}</strong>`);
            i = cachedDoubleStar + 2;
            plainStart = i;
            continue;
          }
        }
        i += 2;
        continue;
      }
      // runLen === 1
      if (cachedSingleStar !== -1 && cachedSingleStar <= i) {
        let probe = i + 1;
        cachedSingleStar = -1;
        while (probe < n) {
          const star = rawText.indexOf("*", probe);
          if (star === -1) {
            break;
          }
          const nextIsStar = star + 1 < n && rawText.charCodeAt(star + 1) === 42;
          const prevIsStar = star > i + 1 && rawText.charCodeAt(star - 1) === 42;
          if (!nextIsStar && !prevIsStar) {
            cachedSingleStar = star;
            break;
          }
          let skip = star + 1;
          while (skip < n && rawText.charCodeAt(skip) === 42) {
            skip++;
          }
          probe = skip;
        }
      }
      if (cachedSingleStar !== -1 && cachedSingleStar > i + 1) {
        const inner = rawText.slice(i + 1, cachedSingleStar);
        if (!inner.includes("\n")) {
          flushPlain(i);
          const innerHtml = renderInlineLinear(inner, {
            ...opts,
            depth: opts.depth + 1,
          });
          out.push(`<em>${innerHtml}</em>`);
          i = cachedSingleStar + 1;
          plainStart = i;
          continue;
        }
      }
      i++;
      continue;
    }

    // 5) Coordinate chips (1D bp ranges and 3D residue Chain:ResSeq)
    if (opts.allowChips) {
      if (
        isDigitChar(code) ||
        code === 98 ||
        code === 66 ||
        code === 110 ||
        code === 78
      ) {
        const bpHit = tryMatchBpChipAt(rawText, i);
        if (bpHit) {
          flushPlain(i);
          out.push(bpHit.html);
          i = bpHit.end;
          plainStart = i;
          continue;
        }
      }
      if (isUpperAlpha(code) || code === 99 /* 'c' */) {
        const resHit = tryMatchResidueChipAt(rawText, i);
        if (resHit) {
          flushPlain(i);
          out.push(resHit.html);
          i = resHit.end;
          plainStart = i;
          continue;
        }
      }
    }

    // 6) Inline long DNA sequence folding (> maxInlineDnaBases)
    if (
      isDnaBaseCode(code) &&
      (i === 0 || !isAsciiAlphaNum(rawText.charCodeAt(i - 1)))
    ) {
      let j = i + 1;
      while (j < n && isDnaBaseCode(rawText.charCodeAt(j))) {
        j++;
      }
      const endOk = j === n || !isAsciiAlphaNum(rawText.charCodeAt(j));
      if (endOk) {
        const dnaRun = rawText.slice(i, j);
        if (shouldFoldDna(dnaRun, opts.maxInlineDnaBases)) {
          flushPlain(i);
          out.push(buildDnaFoldHtml(dnaRun));
          i = j;
          plainStart = i;
          continue;
        }
      }
      if (j > i + 1) {
        i = j;
        continue;
      }
    }

    i++;
  }

  flushPlain(n);
  return out.join("");
}

function renderInline(
  rawText: string,
  options: { allowLinks?: boolean; allowChips?: boolean; maxInlineDnaBases?: number } = {},
): string {
  return renderInlineLinear(rawText, {
    allowLinks: options.allowLinks ?? true,
    allowChips: options.allowChips ?? true,
    allowEmphasis: true,
    maxInlineDnaBases: options.maxInlineDnaBases ?? DEFAULT_MAX_INLINE_DNA_BASES,
    depth: 0,
  });
}

function splitTableRow(line: string): string[] {
  let trimmed = line.trim();
  if (trimmed.startsWith("|")) {
    trimmed = trimmed.slice(1);
  }
  if (trimmed.endsWith("|") && !trimmed.endsWith("\\|")) {
    trimmed = trimmed.slice(0, -1);
  }
  const cells: string[] = [];
  let current = "";
  for (let i = 0; i < trimmed.length; i++) {
    const ch = trimmed[i];
    if (ch === "\\" && trimmed[i + 1] === "|") {
      current += "|";
      i++;
      continue;
    }
    if (ch === "|") {
      cells.push(current.trim());
      current = "";
      continue;
    }
    current += ch;
  }
  cells.push(current.trim());
  return cells;
}

type TableAlign = "left" | "center" | "right" | null;

function parseTableSeparator(line: string): TableAlign[] | null {
  if (!line.includes("|")) {
    return null;
  }
  const cells = splitTableRow(line);
  if (cells.length === 0) {
    return null;
  }
  const aligns: TableAlign[] = [];
  for (const cell of cells) {
    if (cell.length < 2) {
      return null;
    }
    let start = 0;
    let end = cell.length;
    const left = cell[0] === ":";
    if (left) start++;
    const right = cell[end - 1] === ":";
    if (right) end--;
    if (end - start < 2) {
      return null;
    }
    for (let k = start; k < end; k++) {
      if (cell[k] !== "-") {
        return null;
      }
    }
    if (left && right) {
      aligns.push("center");
    } else if (right) {
      aligns.push("right");
    } else if (left) {
      aligns.push("left");
    } else {
      aligns.push(null);
    }
  }
  return aligns;
}

function alignClass(align: TableAlign | undefined): string {
  if (!align) {
    return "";
  }
  return ` class="nkl-md-align-${align}"`;
}

function parseFenceOpen(trimmed: string): string | null {
  if (!trimmed.startsWith("```")) {
    return null;
  }
  const rest = trimmed.slice(3).trim();
  for (let i = 0; i < rest.length; i++) {
    const ch = rest[i] ?? "";
    if (!/[A-Za-z0-9_+.-]/.test(ch)) {
      return null;
    }
  }
  return rest;
}

function isHorizontalRuleLine(trimmed: string): boolean {
  if (trimmed.length < 3) {
    return false;
  }
  const marker = trimmed[0];
  if (marker !== "-" && marker !== "*" && marker !== "_") {
    return false;
  }
  let count = 0;
  for (let i = 0; i < trimmed.length; i++) {
    const ch = trimmed[i];
    if (ch === marker) {
      count++;
    } else if (ch !== " " && ch !== "\t") {
      return false;
    }
  }
  return count >= 3;
}

function parseHeadingLine(trimmed: string): { level: number; body: string } | null {
  let hashes = 0;
  while (hashes < trimmed.length && hashes < 7 && trimmed[hashes] === "#") {
    hashes++;
  }
  if (hashes < 1 || hashes > 6) {
    return null;
  }
  if (hashes >= trimmed.length || (trimmed[hashes] !== " " && trimmed[hashes] !== "\t")) {
    return null;
  }
  let end = trimmed.length;
  while (end > hashes && (trimmed[end - 1] === " " || trimmed[end - 1] === "\t")) {
    end--;
  }
  while (end > hashes && trimmed[end - 1] === "#") {
    end--;
  }
  const body = trimmed.slice(hashes + 1, end).trim();
  if (!body) {
    return null;
  }
  return { level: Math.min(4, hashes), body };
}

function parseUnorderedListLine(line: string): string | null {
  let p = 0;
  while (p < line.length && (line[p] === " " || line[p] === "\t")) {
    p++;
  }
  if (p + 1 >= line.length) {
    return null;
  }
  const marker = line[p];
  if (marker !== "-" && marker !== "*" && marker !== "+") {
    return null;
  }
  if (line[p + 1] !== " " && line[p + 1] !== "\t") {
    return null;
  }
  p += 2;
  while (p < line.length && (line[p] === " " || line[p] === "\t")) {
    p++;
  }
  return p < line.length ? line.slice(p) : null;
}

function parseOrderedListLine(line: string): string | null {
  let p = 0;
  while (p < line.length && (line[p] === " " || line[p] === "\t")) {
    p++;
  }
  const digStart = p;
  while (p < line.length && isDigitChar(line.charCodeAt(p))) {
    p++;
  }
  if (p === digStart || p + 1 >= line.length || line[p] !== ".") {
    return null;
  }
  if (line[p + 1] !== " " && line[p + 1] !== "\t") {
    return null;
  }
  p += 2;
  while (p < line.length && (line[p] === " " || line[p] === "\t")) {
    p++;
  }
  return p < line.length ? line.slice(p) : null;
}

function isBlockStarter(lines: readonly string[], idx: number): boolean {
  const line = lines[idx] ?? "";
  const trimmed = line.trim();
  if (!trimmed) {
    return true;
  }
  if (trimmed.startsWith("```")) {
    return true;
  }
  if (parseHeadingLine(trimmed) !== null) {
    return true;
  }
  if (isHorizontalRuleLine(trimmed)) {
    return true;
  }
  if (trimmed.startsWith(">")) {
    return true;
  }
  if (parseUnorderedListLine(line) !== null || parseOrderedListLine(line) !== null) {
    return true;
  }
  if (
    line.includes("|") &&
    idx + 1 < lines.length &&
    parseTableSeparator(lines[idx + 1] ?? "") !== null
  ) {
    return true;
  }
  return false;
}

function splitLinesFast(markdown: string): string[] {
  const lines: string[] = [];
  const len = markdown.length;
  let start = 0;
  for (let i = 0; i < len; i++) {
    const ch = markdown.charCodeAt(i);
    if (ch === 10 /* \n */ || ch === 13 /* \r */) {
      lines.push(markdown.slice(start, i));
      if (ch === 13 && i + 1 < len && markdown.charCodeAt(i + 1) === 10) {
        i++;
      }
      start = i + 1;
    }
  }
  lines.push(markdown.slice(start));
  return lines;
}

function renderBlocks(
  lines: readonly string[],
  depth: number,
  maxInlineDnaBases: number,
): string {
  const blocks: string[] = [];
  let i = 0;

  while (i < lines.length) {
    const line = lines[i] ?? "";
    const trimmed = line.trim();

    if (!trimmed) {
      i++;
      continue;
    }

    // 1) Fenced code block (supports unclosed fences while streaming)
    const fenceLang = parseFenceOpen(trimmed);
    if (fenceLang !== null) {
      i++;
      const codeLines: string[] = [];
      while (i < lines.length) {
        const cur = lines[i] ?? "";
        if (cur.trim() === "```") {
          i++;
          break;
        }
        codeLines.push(cur);
        i++;
      }
      const badge = fenceLang
        ? `<div class="nkl-md-code-lang">${escapeMarkdownHtml(fenceLang)}</div>`
        : "";
      const codeHtml = escapeMarkdownHtml(codeLines.join("\n"));
      blocks.push(
        `<div class="nkl-md-code-wrap">${badge}<pre class="nkl-code-pre nkl-md-pre"><code>${codeHtml}</code></pre></div>`,
      );
      continue;
    }

    // 2) GFM Pipe Table
    if (line.includes("|") && i + 1 < lines.length) {
      const aligns = parseTableSeparator(lines[i + 1] ?? "");
      if (aligns !== null) {
        const headers = splitTableRow(line);
        const colCount = Math.max(headers.length, aligns.length);
        i += 2;

        const thParts: string[] = [];
        for (let colIdx = 0; colIdx < colCount; colIdx++) {
          const text = headers[colIdx] ?? "";
          thParts.push(
            `<th${alignClass(aligns[colIdx])}>${renderInline(text, { maxInlineDnaBases })}</th>`,
          );
        }

        const rowsHtml: string[] = [];
        while (i < lines.length) {
          const rowLine = lines[i] ?? "";
          const rowTrimmed = rowLine.trim();
          if (!rowTrimmed || !rowLine.includes("|") || rowTrimmed.startsWith("```")) {
            break;
          }
          const cells = splitTableRow(rowLine);
          const tdParts: string[] = [];
          for (let colIdx = 0; colIdx < colCount; colIdx++) {
            const text = cells[colIdx] ?? "";
            tdParts.push(
              `<td${alignClass(aligns[colIdx])}>${renderInline(text, { maxInlineDnaBases })}</td>`,
            );
          }
          rowsHtml.push(`<tr>${tdParts.join("")}</tr>`);
          i++;
        }

        const tbodyHtml = rowsHtml.length > 0 ? `<tbody>${rowsHtml.join("")}</tbody>` : "";
        blocks.push(
          `<div class="nkl-md-table-wrap"><table class="nkl-md-table"><thead><tr>${thParts.join("")}</tr></thead>${tbodyHtml}</table></div>`,
        );
        continue;
      }
    }

    // 3) Headings (# .. ######)
    const heading = parseHeadingLine(trimmed);
    if (heading) {
      blocks.push(
        `<h${heading.level} class="nkl-md-h${heading.level}">${renderInline(heading.body, { maxInlineDnaBases })}</h${heading.level}>`,
      );
      i++;
      continue;
    }

    // 4) Horizontal rule
    if (isHorizontalRuleLine(trimmed)) {
      blocks.push(`<hr class="nkl-md-hr" />`);
      i++;
      continue;
    }

    // 5) Blockquote
    if (trimmed.startsWith(">")) {
      const quoteLines: string[] = [];
      while (i < lines.length) {
        const qTrim = (lines[i] ?? "").trim();
        if (!qTrim.startsWith(">")) {
          break;
        }
        const stripped = qTrim[1] === " " ? qTrim.slice(2) : qTrim.slice(1);
        quoteLines.push(stripped);
        i++;
      }
      const innerHtml =
        depth < 4
          ? renderBlocks(quoteLines, depth + 1, maxInlineDnaBases)
          : `<p class="nkl-md-p">${renderInline(quoteLines.join(" "), { maxInlineDnaBases })}</p>`;
      blocks.push(`<blockquote class="nkl-md-quote">${innerHtml}</blockquote>`);
      continue;
    }

    // 6) Unordered list
    if (parseUnorderedListLine(line) !== null) {
      const items: string[] = [];
      while (i < lines.length) {
        const itemBody = parseUnorderedListLine(lines[i] ?? "");
        if (itemBody === null) {
          break;
        }
        items.push(`<li>${renderInline(itemBody, { maxInlineDnaBases })}</li>`);
        i++;
      }
      blocks.push(`<ul class="nkl-md-list">${items.join("")}</ul>`);
      continue;
    }

    // 7) Ordered list
    if (parseOrderedListLine(line) !== null) {
      const items: string[] = [];
      while (i < lines.length) {
        const itemBody = parseOrderedListLine(lines[i] ?? "");
        if (itemBody === null) {
          break;
        }
        items.push(`<li>${renderInline(itemBody, { maxInlineDnaBases })}</li>`);
        i++;
      }
      blocks.push(`<ol class="nkl-md-list">${items.join("")}</ol>`);
      continue;
    }

    // 8) Paragraph (group until blank line or next block starter)
    const paraLines: string[] = [line];
    i++;
    while (i < lines.length && !isBlockStarter(lines, i)) {
      paraLines.push(lines[i] ?? "");
      i++;
    }
    const paraHtml = paraLines
      .map((pl) => renderInline(pl, { maxInlineDnaBases }))
      .join("<br />");
    blocks.push(`<p class="nkl-md-p">${paraHtml}</p>`);
  }

  return blocks.join("");
}

/**
 * Safely render untrusted Fred assistant Markdown into HTML in O(N) linear time
 * with GFM pipe tables, fenced code blocks, headings, lists, blockquotes,
 * safe http(s) links, long inline DNA sequence folding, and clickable 1D/3D coordinate chips.
 */
export function renderFredMarkdown(
  markdown: string,
  options: RenderFredMarkdownOptions = {},
): string {
  if (!markdown || !markdown.trim()) {
    return "";
  }
  const maxInlineDnaBases =
    typeof options.maxInlineDnaBases === "number" && Number.isFinite(options.maxInlineDnaBases)
      ? Math.max(0, Math.floor(options.maxInlineDnaBases))
      : DEFAULT_MAX_INLINE_DNA_BASES;
  return renderBlocks(splitLinesFast(markdown), 0, maxInlineDnaBases);
}

interface MinimalElementLike {
  className?: string;
  classList?: { contains(name: string): boolean };
  dataset?: Record<string, string | undefined>;
  parentElement?: MinimalElementLike | null;
  closest?: (selector: string) => MinimalElementLike | null;
}

function findCoordChipTarget(rawTarget: EventTarget | null): MinimalElementLike | null {
  const el = rawTarget as MinimalElementLike | null;
  if (!el) {
    return null;
  }
  if (typeof el.closest === "function") {
    return el.closest(".nkl-coord-chip");
  }
  let cur: MinimalElementLike | null | undefined = el;
  while (cur) {
    if (cur.classList?.contains("nkl-coord-chip")) {
      return cur;
    }
    if (
      typeof cur.className === "string" &&
      cur.className.split(/\s+/).includes("nkl-coord-chip")
    ) {
      return cur;
    }
    cur = cur.parentElement;
  }
  return null;
}

function focusSequencePaneAtBp(store: WorkbenchStore, start0: number): void {
  const layout = store.getState().layout;
  if (layout.activePrimaryPane !== "sequence") {
    store.setActivePane("sequence", "primary");
  }

  if (typeof document === "undefined" || typeof document.querySelector !== "function") {
    return;
  }

  const scrollIntoPlace = () => {
    const rec = store.getActiveConstruct();
    const scrollEl = document.querySelector(".nkl-seq-scroll") as HTMLElement | null;
    if (scrollEl && rec && rec.current.length > 0) {
      const totalHeight = Math.max(scrollEl.scrollHeight, 120);
      const frac = Math.max(0, Math.min(1, start0 / rec.current.length));
      scrollEl.scrollTop = Math.max(0, Math.floor(frac * totalHeight) - 64);
      if (scrollEl.tabIndex < 0) {
        scrollEl.tabIndex = -1;
      }
      if (typeof scrollEl.focus === "function") {
        scrollEl.focus({ preventScroll: true });
      }
    }
    const markEl = document.querySelector(".nkl-seq-sel") as HTMLElement | null;
    if (markEl && typeof markEl.scrollIntoView === "function") {
      markEl.scrollIntoView({ block: "nearest" });
    }
  };

  scrollIntoPlace();
  setTimeout(scrollIntoPlace, 0);
}

function focusMolstarPane(store: WorkbenchStore): void {
  const layout = store.getState().layout;
  if (layout.activePrimaryPane !== "molstar") {
    store.setActivePane("molstar", "primary");
  }
}

/**
 * Attach delegated click handling for `.nkl-coord-chip` buttons rendered inside
 * Fred's timeline, syncing 1D selections or 3D residue + codon highlights.
 */
export function bindCoordinateChips(
  container: HTMLElement,
  store: WorkbenchStore,
): () => void {
  const onClick = (ev: Event): void => {
    const chip = findCoordChipTarget(ev.target);
    if (!chip) {
      return;
    }
    const kind = chip.dataset?.coordKind;
    if (kind === "bp") {
      const start1 = Number(chip.dataset?.bpStart);
      const end1 = Number(chip.dataset?.bpEnd);
      if (!Number.isFinite(start1) || !Number.isFinite(end1)) {
        return;
      }
      const start0 = Math.max(0, Math.trunc(start1) - 1);
      const end0 = Math.max(0, Math.trunc(end1));
      store.setSelection([start0, end0], { recordSnapshot: true });
      focusSequencePaneAtBp(store, start0);
      return;
    }

    if (kind === "residue") {
      const ref = chip.dataset?.residueRef;
      const chain = chip.dataset?.chain;
      const resSeq = Number(chip.dataset?.resSeq);
      if (!ref || !chain || !Number.isFinite(resSeq)) {
        return;
      }
      const active = store.getActiveConstruct();
      const codon = active ? residueToDnaCodon(active, chain, resSeq) : null;
      store.highlightResidues([ref], codon ? [codon.start, codon.end] : undefined);
      focusMolstarPane(store);
    }
  };

  container.addEventListener("click", onClick);
  return () => {
    container.removeEventListener("click", onClick);
  };
}
