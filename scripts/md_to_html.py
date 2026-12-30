#!/usr/bin/env python3
"""Markdown-to-HTML documentation renderer for the project.

Converts `.md` files into self-contained, offline-ready `.html` files with a
sticky Table of Contents, GitHub-style alerts, syntax-highlighted code blocks,
light/dark theme toggle, and print-friendly PDF layout.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import argparse
import html
import re
import sys
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

ATTRIBUTION_TEXT = (
    "Developed with Google Antigravity by Marek Basler — "
    "Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)"
)
ATTRIBUTION_URL = "https://www.biozentrum.unibas.ch/basler"
VERSION = "0.2.0"

IGNORED_DIRS = frozenset(
    {
        ".git",
        ".pixi",
        ".nuklain",
        ".workspace",
        "Examples",
        "Agents_Scripts",
        "github_repo_staging",
        "orders",
        "primers",
        "protocols",
        "pET15b_Hcp2_build",
        "node_modules",
        ".venv",
        "venv",
        "target",
        "dist",
        "build",
        "__pycache__",
        ".pytest_cache",
        ".mypy_cache",
        ".ruff_cache",
        ".hypothesis",
        ".tox",
    }
)

ALERT_LABELS = {
    "NOTE": ("Note", "note"),
    "TIP": ("Tip", "tip"),
    "IMPORTANT": ("Important", "important"),
    "WARNING": ("Warning", "warning"),
    "CAUTION": ("Caution", "caution"),
}

try:
    import markdown_it  # type: ignore[import-not-found]
    HAS_MARKDOWN_IT = True
except ImportError:
    markdown_it = None  # type: ignore[assignment]
    HAS_MARKDOWN_IT = False

try:
    from pygments import highlight as pygments_highlight  # type: ignore[import-not-found]
    from pygments.formatters import HtmlFormatter  # type: ignore[import-not-found]
    from pygments.lexers import get_lexer_by_name  # type: ignore[import-not-found]
    from pygments.util import ClassNotFound  # type: ignore[import-not-found]

    HAS_PYGMENTS = True
except ImportError:
    pygments_highlight = None  # type: ignore[assignment]
    HtmlFormatter = None  # type: ignore[assignment]
    get_lexer_by_name = None  # type: ignore[assignment]
    ClassNotFound = Exception  # type: ignore[assignment,misc]
    HAS_PYGMENTS = False


@dataclass(frozen=True)
class Heading:
    """Extracted heading metadata for Table of Contents generation."""

    level: int
    heading_id: str
    text: str


def _highlight_code(code: str, lang: str) -> str:
    """Syntax-highlight code using Pygments when available."""
    clean_lang = (lang or "").strip().split()[0].lower() if lang else ""
    if not clean_lang or not HAS_PYGMENTS:
        return ""
    assert get_lexer_by_name is not None and pygments_highlight is not None and HtmlFormatter is not None
    try:
        lexer = get_lexer_by_name(clean_lang, stripall=False)
    except ClassNotFound:
        return ""
    formatter = HtmlFormatter(nowrap=True)
    return pygments_highlight(code, lexer, formatter)


def _pygments_css() -> str:
    """Return light and dark Pygments CSS scoped cleanly to pre code blocks."""
    if not HAS_PYGMENTS:
        return ""
    assert HtmlFormatter is not None
    light_defs = HtmlFormatter(style="friendly").get_style_defs("pre code")
    dark_defs = HtmlFormatter(style="github-dark").get_style_defs('[data-theme="dark"] pre code')
    return f"{light_defs}\n{dark_defs}"


# ---------------------------------------------------------------------------
# Pure-stdlib Markdown fallback renderer (used only if markdown-it-py missing)
# ---------------------------------------------------------------------------

_INLINE_CODE_RE = re.compile(r"`([^`]+)`")
_INLINE_IMG_RE = re.compile(r"!\[([^\]]*)\]\(([^)\s]+)(?:\s+\"([^\"]*)\")?\)")
_INLINE_LINK_RE = re.compile(r"\[([^\]]+)\]\(([^)\s]+)(?:\s+\"([^\"]*)\")?\)")
_INLINE_BOLD_RE = re.compile(r"(\*\*|__)(?=\S)(.+?)(?<=\S)\1")
_INLINE_ITALIC_RE = re.compile(r"(?<!\*)\*(?!\*)(?=\S)(.+?)(?<=\S)\*(?!\*)")
_INLINE_STRIKE_RE = re.compile(r"~~(?=\S)(.+?)(?<=\S)~~")
_AUTOLINK_RE = re.compile(r"(?<![\"'>=])(https?://[^\s<>\)]+)")


def _render_inline_fallback(text: str) -> str:
    """Render inline Markdown syntax safely using only the Python standard library."""
    placeholders: list[str] = []

    def stash(html_fragment: str) -> str:
        idx = len(placeholders)
        placeholders.append(html_fragment)
        return f"\x00PH{idx}\x00"

    def code_repl(match: re.Match[str]) -> str:
        return stash(f"<code>{html.escape(match.group(1))}</code>")

    text = _INLINE_CODE_RE.sub(code_repl, text)

    def img_repl(match: re.Match[str]) -> str:
        alt = html.escape(match.group(1), quote=True)
        src = html.escape(match.group(2), quote=True)
        title = f' title="{html.escape(match.group(3), quote=True)}"' if match.group(3) else ""
        return stash(f'<img src="{src}" alt="{alt}"{title}>')

    text = _INLINE_IMG_RE.sub(img_repl, text)

    def link_repl(match: re.Match[str]) -> str:
        label = html.escape(match.group(1))
        href = html.escape(match.group(2), quote=True)
        title = f' title="{html.escape(match.group(3), quote=True)}"' if match.group(3) else ""
        return stash(f'<a href="{href}"{title}>{label}</a>')

    text = _INLINE_LINK_RE.sub(link_repl, text)

    escaped = html.escape(text)
    escaped = _AUTOLINK_RE.sub(r'<a href="\1">\1</a>', escaped)
    escaped = _INLINE_BOLD_RE.sub(r"<strong>\2</strong>", escaped)
    escaped = _INLINE_ITALIC_RE.sub(r"<em>\1</em>", escaped)
    escaped = _INLINE_STRIKE_RE.sub(r"<s>\1</s>", escaped)

    for idx, fragment in enumerate(placeholders):
        escaped = escaped.replace(f"\x00PH{idx}\x00", fragment)
    return escaped


def _is_table_separator(line: str) -> bool:
    stripped = line.strip()
    if "|" not in stripped:
        return False
    cells = [c.strip() for c in stripped.strip("|").split("|")]
    return bool(cells) and all(bool(re.fullmatch(r":?-{3,}:?", c)) for c in cells)


def _split_table_row(line: str) -> list[str]:
    stripped = line.strip()
    if stripped.startswith("|"):
        stripped = stripped[1:]
    if stripped.endswith("|"):
        stripped = stripped[:-1]
    return [c.strip() for c in stripped.split("|")]


def _render_markdown_fallback(source: str) -> str:
    """Minimal GFM-compatible stdlib Markdown parser fallback."""
    lines = source.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    out: list[str] = []
    i = 0
    n = len(lines)

    while i < n:
        line = lines[i]
        stripped = line.strip()

        if not stripped:
            i += 1
            continue

        # Fenced code block
        fence_match = re.match(r"^(`{3,}|~{3,})\s*([^\s`]*)", stripped)
        if fence_match:
            fence = fence_match.group(1)
            lang = fence_match.group(2)
            i += 1
            code_lines: list[str] = []
            while i < n and not lines[i].strip().startswith(fence[0] * len(fence)):
                code_lines.append(lines[i])
                i += 1
            i += 1
            code_text = "\n".join(code_lines)
            if code_text:
                code_text += "\n"
            highlighted = _highlight_code(code_text, lang)
            cls = f' class="language-{html.escape(lang, quote=True)}"' if lang else ""
            body = highlighted if highlighted else html.escape(code_text)
            out.append(f"<pre><code{cls}>{body}</code></pre>")
            continue

        # ATX Heading
        heading_match = re.match(r"^(#{1,6})\s+(.*?)(?:\s+#+)?\s*$", line)
        if heading_match:
            level = len(heading_match.group(1))
            content = _render_inline_fallback(heading_match.group(2))
            out.append(f"<h{level}>{content}</h{level}>")
            i += 1
            continue

        # Horizontal rule
        if re.fullmatch(r"(?:-\s*){3,}|(?:\*\s*){3,}|(?:_\s*){3,}", stripped):
            out.append("<hr>")
            i += 1
            continue

        # Blockquote
        if stripped.startswith(">"):
            quote_lines: list[str] = []
            while i < n and lines[i].strip().startswith(">"):
                quote_lines.append(re.sub(r"^\s*>\s?", "", lines[i]))
                i += 1
            inner_html = _render_markdown_fallback("\n".join(quote_lines))
            out.append(f"<blockquote>\n{inner_html}\n</blockquote>")
            continue

        # Pipe table
        if "|" in line and i + 1 < n and _is_table_separator(lines[i + 1]):
            headers = _split_table_row(line)
            i += 2
            rows: list[list[str]] = []
            while i < n and "|" in lines[i] and lines[i].strip():
                rows.append(_split_table_row(lines[i]))
                i += 1
            thead = "".join(f"<th>{_render_inline_fallback(h)}</th>" for h in headers)
            tbody_rows = []
            for row in rows:
                padded = row + [""] * max(0, len(headers) - len(row))
                tds = "".join(
                    f"<td>{_render_inline_fallback(cell)}</td>" for cell in padded[: len(headers)]
                )
                tbody_rows.append(f"<tr>{tds}</tr>")
            out.append(
                f"<table>\n<thead><tr>{thead}</tr></thead>\n"
                f"<tbody>\n{''.join(tbody_rows)}\n</tbody>\n</table>"
            )
            continue

        # Lists (unordered or ordered)
        ul_match = re.match(r"^(\s*)[-*+]\s+(.*)$", line)
        ol_match = re.match(r"^(\s*)\d+[.)]\s+(.*)$", line)
        if ul_match or ol_match:
            tag = "ul" if ul_match else "ol"
            items: list[str] = []
            while i < n:
                cur = lines[i]
                if tag == "ul":
                    m = re.match(r"^(\s*)[-*+]\s+(.*)$", cur)
                else:
                    m = re.match(r"^(\s*)\d+[.)]\s+(.*)$", cur)
                if not m:
                    break
                items.append(f"<li>{_render_inline_fallback(m.group(2))}</li>")
                i += 1
            out.append(f"<{tag}>\n" + "\n".join(items) + f"\n</{tag}>")
            continue

        # Paragraph
        para_lines: list[str] = [line]
        i += 1
        while i < n:
            nxt = lines[i]
            nxt_s = nxt.strip()
            if (
                not nxt_s
                or re.match(r"^(#{1,6})\s+", nxt)
                or re.match(r"^(`{3,}|~{3,})", nxt_s)
                or nxt_s.startswith(">")
                or re.match(r"^(\s*)[-*+]\s+", nxt)
                or re.match(r"^(\s*)\d+[.)]\s+", nxt)
                or ("|" in nxt and i + 1 < n and _is_table_separator(lines[i + 1]))
            ):
                break
            para_lines.append(nxt)
            i += 1
        out.append(f"<p>{_render_inline_fallback(' '.join(p.strip() for p in para_lines))}</p>")

    return "\n".join(out)


def _has_linkify() -> bool:
    """Return True when linkify-it-py is installed for markdown-it-py."""
    try:
        import linkify_it  # type: ignore[import-not-found]  # noqa: F401
    except ImportError:
        return False
    return True


def _render_markdown_raw(source: str) -> str:
    """Render Markdown to raw body HTML via markdown-it-py or stdlib fallback."""
    if HAS_MARKDOWN_IT:
        assert markdown_it is not None
        use_linkify = _has_linkify()
        md = markdown_it.MarkdownIt(
            "gfm-like",
            {
                "html": True,
                "linkify": use_linkify,
                "typographer": False,
                "highlight": lambda code, lang, _attrs: _highlight_code(code, lang),
            },
        )
        if not use_linkify:
            md.disable("linkify")
        md.enable(["table", "strikethrough"])
        return md.render(source)
    return _render_markdown_fallback(source)


# ---------------------------------------------------------------------------
# Post-processing (Slugs, TOC, GitHub Alerts, .md -> .html Links, Tables)
# ---------------------------------------------------------------------------

_TAG_STRIP_RE = re.compile(r"<[^>]+>")
_HEADING_RE = re.compile(r"<h([1-6])(?:\s+[^>]*)?>(.*?)</h\1>", re.DOTALL)
_SLUG_INVALID_RE = re.compile(r"[^a-z0-9\-\s]")
_ALERT_BQ_RE = re.compile(
    r"<blockquote>\s*<p>\s*\[!(NOTE|TIP|IMPORTANT|WARNING|CAUTION)\]\s*(?:<br\s*/?>|\n)?(.*?)</blockquote>",
    re.DOTALL,
)
_MD_HREF_RE = re.compile(
    r'href=(["\'])((?![a-zA-Z][a-zA-Z0-9+.-]*:|#|//)[^"\']*?)\.md(#[^"\']*)?\1'
)
_TASK_LI_RE = re.compile(r"<li>\s*\[([ xX])\]\s+")


def _slugify(text: str, seen: dict[str, int]) -> str:
    plain = html.unescape(_TAG_STRIP_RE.sub("", text)).strip().lower()
    slug = _SLUG_INVALID_RE.sub("", plain)
    slug = re.sub(r"\s+", "-", slug).strip("-") or "section"
    count = seen.get(slug, 0)
    seen[slug] = count + 1
    return slug if count == 0 else f"{slug}-{count + 1}"


def _inject_heading_ids(body_html: str) -> tuple[str, list[Heading]]:
    seen: dict[str, int] = {}
    headings: list[Heading] = []

    def replace_heading(match: re.Match[str]) -> str:
        level = int(match.group(1))
        inner = match.group(2)
        plain = html.unescape(_TAG_STRIP_RE.sub("", inner)).strip()
        heading_id = _slugify(inner, seen)
        if 1 <= level <= 4 and plain:
            headings.append(Heading(level=level, heading_id=heading_id, text=plain))
        return (
            f'<h{level} id="{heading_id}">{inner}'
            f'<a class="header-anchor" href="#{heading_id}" aria-hidden="true">#</a>'
            f"</h{level}>"
        )

    updated = _HEADING_RE.sub(replace_heading, body_html)
    return updated, headings


def _transform_alerts(body_html: str) -> str:
    def replace_alert(match: re.Match[str]) -> str:
        kind = match.group(1).upper()
        title, css_kind = ALERT_LABELS[kind]
        rest = match.group(2).lstrip()
        if rest.startswith("</p>"):
            rest = rest[4:].lstrip()
        elif rest:
            rest = f"<p>{rest}"
        return (
            f'<div class="alert alert-{css_kind}" role="note">\n'
            f'  <div class="alert-title">{html.escape(title)}</div>\n'
            f'  <div class="alert-body">{rest}</div>\n'
            f"</div>"
        )

    return _ALERT_BQ_RE.sub(replace_alert, body_html)


def _rewrite_md_links(body_html: str) -> str:
    def replace_href(match: re.Match[str]) -> str:
        quote = match.group(1)
        stem = match.group(2)
        anchor = match.group(3) or ""
        return f"href={quote}{stem}.html{anchor}{quote}"

    return _MD_HREF_RE.sub(replace_href, body_html)


def _wrap_tables(body_html: str) -> str:
    body_html = body_html.replace("<table>", '<div class="table-wrap"><table>')
    body_html = body_html.replace("</table>", "</table></div>")
    return body_html


def _style_task_lists(body_html: str) -> str:
    def replace_task(match: re.Match[str]) -> str:
        checked = " checked" if match.group(1).lower() == "x" else ""
        return (
            '<li class="task-item">'
            f'<input type="checkbox" disabled{checked}> '
        )

    return _TASK_LI_RE.sub(replace_task, body_html)


def _build_toc_html(headings: list[Heading]) -> str:
    if len(headings) < 3:
        return ""
    items = []
    for h in headings:
        items.append(
            f'<li class="toc-item toc-level-{h.level}">'
            f'<a href="#{html.escape(h.heading_id, quote=True)}">{html.escape(h.text)}</a>'
            f"</li>"
        )
    return (
        '<aside class="toc-sidebar" aria-label="Table of Contents">\n'
        '  <nav class="toc-nav">\n'
        '    <div class="toc-title">Contents</div>\n'
        '    <ul class="toc-list">\n'
        + "\n".join(f"      {item}" for item in items)
        + "\n    </ul>\n  </nav>\n</aside>"
    )


def _strip_doc_attribution_blocks(source: str) -> str:
    """Remove duplicate top/bottom attribution callouts when HTML renders `.doc-footer`."""
    cleaned = re.sub(
        r"(?ms)^>\s*\[!IMPORTANT\]\s*\n>\s*\*{0,2}Developed with Google Antigravity by Marek Basler[^\n]*\n(?:>\s*\n)*",
        "",
        source,
    )
    cleaned = re.sub(
        r"(?ms)\n*(?:^---\s*\n+)?^\*{0,2}(?:Attribution:\s*)?Developed with Google Antigravity by Marek Basler[^\n]*\*{0,2}\s*\Z",
        "\n",
        cleaned,
    )
    return cleaned


def render_document(source: str, source_name: str) -> str:
    """Render a complete self-contained HTML5 document from Markdown source."""
    raw_body = _render_markdown_raw(_strip_doc_attribution_blocks(source))
    body_with_ids, headings = _inject_heading_ids(raw_body)
    processed_body = _transform_alerts(body_with_ids)
    processed_body = _rewrite_md_links(processed_body)
    processed_body = _style_task_lists(processed_body)
    processed_body = _wrap_tables(processed_body)

    toc_html = _build_toc_html(headings)
    title_text = next((h.text for h in headings if h.level == 1), source_name)
    layout_class = "doc-layout has-toc" if toc_html else "doc-layout no-toc"
    pygments_css = _pygments_css()

    return _HTML_TEMPLATE.format(
        title=html.escape(title_text),
        source_name=html.escape(source_name),
        attribution_url=html.escape(ATTRIBUTION_URL, quote=True),
        layout_class=layout_class,
        toc_html=toc_html,
        body_html=processed_body,
        pygments_css=pygments_css,
    )


_HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en" data-theme="light">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1.0">
  <title>{title}</title>
  <style>
    :root {{
      --bg: #ffffff;
      --bg-subtle: #f6f8fa;
      --bg-code: #f4f6f9;
      --fg: #1f2328;
      --fg-muted: #59636e;
      --border: #d1d9e0;
      --accent: #0969da;
      --accent-soft: #ddf4ff;
      --header-bg: #f8fafc;
      --note-border: #0969da;
      --note-bg: #f0f7ff;
      --tip-border: #1a7f37;
      --tip-bg: #f0fbf4;
      --important-border: #8250df;
      --important-bg: #f6f2ff;
      --warning-border: #9a6700;
      --warning-bg: #fff8e5;
      --caution-border: #cf222e;
      --caution-bg: #fff0f1;
    }}
    [data-theme="dark"] {{
      --bg: #0d1117;
      --bg-subtle: #161b22;
      --bg-code: #161b22;
      --fg: #e6edf3;
      --fg-muted: #8b949e;
      --border: #30363d;
      --accent: #58a6ff;
      --accent-soft: #13233a;
      --header-bg: #11161d;
      --note-border: #388bfd;
      --note-bg: #0f1d2e;
      --tip-border: #3fb950;
      --tip-bg: #0f2418;
      --important-border: #a371f7;
      --important-bg: #1c162b;
      --warning-border: #d29922;
      --warning-bg: #272011;
      --caution-border: #f85149;
      --caution-bg: #2b1416;
    }}
    * {{ box-sizing: border-box; }}
    html {{ scroll-behavior: smooth; }}
    body {{
      margin: 0;
      background: var(--bg);
      color: var(--fg);
      font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
      font-size: 16px;
      line-height: 1.65;
    }}
    a {{ color: var(--accent); text-decoration: none; }}
    a:hover {{ text-decoration: underline; }}
    .top-banner {{
      position: sticky;
      top: 0;
      z-index: 20;
      display: flex;
      flex-wrap: wrap;
      align-items: center;
      justify-content: space-between;
      gap: 0.75rem;
      padding: 0.65rem 1.5rem;
      background: var(--header-bg);
      border-bottom: 1px solid var(--border);
      font-size: 0.875rem;
    }}
    .banner-meta {{
      display: flex;
      flex-wrap: wrap;
      align-items: center;
      gap: 0.5rem 1rem;
    }}
    .source-pill {{
      font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
      font-size: 0.8rem;
      padding: 0.15rem 0.5rem;
      border-radius: 6px;
      background: var(--bg-subtle);
      border: 1px solid var(--border);
    }}
    .attribution {{ color: var(--fg-muted); }}
    .theme-btn {{
      cursor: pointer;
      padding: 0.3rem 0.7rem;
      border-radius: 6px;
      border: 1px solid var(--border);
      background: var(--bg);
      color: var(--fg);
      font-size: 0.82rem;
      font-weight: 500;
    }}
    .theme-btn:hover {{ background: var(--bg-subtle); }}
    .doc-layout {{
      max-width: 1380px;
      margin: 0 auto;
      padding: 1.5rem;
      display: grid;
      gap: 2rem;
    }}
    .doc-layout.has-toc {{
      grid-template-columns: 270px minmax(0, 1fr);
      align-items: start;
    }}
    .doc-layout.no-toc {{
      max-width: 960px;
      grid-template-columns: minmax(0, 1fr);
    }}
    .toc-sidebar {{
      position: sticky;
      top: 4rem;
      max-height: calc(100vh - 5rem);
      overflow-y: auto;
      padding: 0.85rem 1rem;
      background: var(--bg-subtle);
      border: 1px solid var(--border);
      border-radius: 8px;
      font-size: 0.86rem;
    }}
    .toc-title {{
      font-weight: 700;
      text-transform: uppercase;
      letter-spacing: 0.04em;
      font-size: 0.75rem;
      color: var(--fg-muted);
      margin-bottom: 0.5rem;
    }}
    .toc-list {{
      list-style: none;
      margin: 0;
      padding: 0;
    }}
    .toc-item {{ margin: 0.25rem 0; line-height: 1.35; }}
    .toc-item a {{ color: var(--fg); display: block; padding: 0.1rem 0; }}
    .toc-item a:hover {{ color: var(--accent); }}
    .toc-level-1 {{ font-weight: 700; margin-top: 0.45rem; }}
    .toc-level-2 {{ padding-left: 0.5rem; font-weight: 600; }}
    .toc-level-3 {{ padding-left: 1.1rem; font-size: 0.82rem; color: var(--fg-muted); }}
    .toc-level-4 {{ padding-left: 1.7rem; font-size: 0.8rem; color: var(--fg-muted); }}
    .doc-content {{ min-width: 0; }}
    .doc-content h1, .doc-content h2, .doc-content h3, .doc-content h4 {{
      scroll-margin-top: 4.5rem;
      line-height: 1.3;
      margin-top: 1.8em;
      margin-bottom: 0.65em;
    }}
    .doc-content h1 {{
      margin-top: 0.2em;
      font-size: 2rem;
      padding-bottom: 0.4rem;
      border-bottom: 2px solid var(--border);
    }}
    .doc-content h2 {{
      font-size: 1.45rem;
      padding-bottom: 0.3rem;
      border-bottom: 1px solid var(--border);
    }}
    .doc-content h3 {{ font-size: 1.18rem; }}
    .header-anchor {{
      opacity: 0;
      margin-left: 0.45rem;
      color: var(--fg-muted);
      font-weight: 400;
      text-decoration: none;
    }}
    h1:hover .header-anchor, h2:hover .header-anchor,
    h3:hover .header-anchor, h4:hover .header-anchor {{ opacity: 1; }}
    code {{
      font-family: ui-monospace, SFMono-Regular, "JetBrains Mono", Menlo, Consolas, monospace;
      font-size: 0.88em;
      background: var(--bg-code);
      padding: 0.15em 0.38em;
      border-radius: 5px;
    }}
    .code-wrapper {{ position: relative; margin: 1rem 0; }}
    pre {{
      margin: 0;
      padding: 1rem 1.15rem;
      background: var(--bg-code);
      border: 1px solid var(--border);
      border-radius: 8px;
      overflow-x: auto;
      font-size: 0.88rem;
      line-height: 1.5;
    }}
    pre code {{ background: transparent; padding: 0; font-size: inherit; }}
    .copy-btn {{
      position: absolute;
      top: 0.45rem;
      right: 0.45rem;
      cursor: pointer;
      padding: 0.2rem 0.55rem;
      font-size: 0.75rem;
      border-radius: 5px;
      border: 1px solid var(--border);
      background: var(--bg);
      color: var(--fg-muted);
      opacity: 0.85;
    }}
    .copy-btn:hover {{ opacity: 1; color: var(--fg); }}
    .table-wrap {{
      width: 100%;
      overflow-x: auto;
      margin: 1rem 0;
      border: 1px solid var(--border);
      border-radius: 8px;
    }}
    table {{
      width: 100%;
      border-collapse: collapse;
      font-size: 0.92rem;
    }}
    th, td {{
      padding: 0.55rem 0.85rem;
      border-bottom: 1px solid var(--border);
      border-right: 1px solid var(--border);
      text-align: left;
      vertical-align: top;
    }}
    th:last-child, td:last-child {{ border-right: none; }}
    tr:last-child td {{ border-bottom: none; }}
    thead th {{ background: var(--bg-subtle); font-weight: 600; }}
    tbody tr:nth-child(even) {{ background: color-mix(in srgb, var(--bg-subtle) 55%, transparent); }}
    blockquote {{
      margin: 1rem 0;
      padding: 0.4rem 1rem;
      border-left: 4px solid var(--border);
      color: var(--fg-muted);
      background: var(--bg-subtle);
      border-radius: 0 6px 6px 0;
    }}
    .alert {{
      margin: 1rem 0;
      padding: 0.75rem 1rem;
      border-left: 4px solid var(--note-border);
      background: var(--note-bg);
      border-radius: 0 8px 8px 0;
    }}
    .alert-title {{ font-weight: 700; font-size: 0.9rem; margin-bottom: 0.25rem; }}
    .alert-note {{ border-left-color: var(--note-border); background: var(--note-bg); }}
    .alert-note .alert-title {{ color: var(--note-border); }}
    .alert-tip {{ border-left-color: var(--tip-border); background: var(--tip-bg); }}
    .alert-tip .alert-title {{ color: var(--tip-border); }}
    .alert-important {{ border-left-color: var(--important-border); background: var(--important-bg); }}
    .alert-important .alert-title {{ color: var(--important-border); }}
    .alert-warning {{ border-left-color: var(--warning-border); background: var(--warning-bg); }}
    .alert-warning .alert-title {{ color: var(--warning-border); }}
    .alert-caution {{ border-left-color: var(--caution-border); background: var(--caution-bg); }}
    .alert-caution .alert-title {{ color: var(--caution-border); }}
    .alert-body > :first-child {{ margin-top: 0; }}
    .alert-body > :last-child {{ margin-bottom: 0; }}
    .task-item {{ list-style: none; margin-left: -1.2rem; }}
    .visual-diagram {{
      margin: 1.5rem 0;
      padding: 1rem;
      background: var(--bg-subtle);
      border: 1px solid var(--border);
      border-radius: 10px;
      text-align: center;
      overflow-x: auto;
    }}
    .visual-diagram svg {{
      max-width: 100%;
      height: auto;
      display: block;
      margin: 0 auto;
      border-radius: 6px;
    }}
    .visual-diagram figcaption {{
      margin-top: 0.75rem;
      font-size: 0.88rem;
      color: var(--fg-muted);
      text-align: center;
    }}
    hr {{ border: 0; border-top: 1px solid var(--border); margin: 2rem 0; }}
    .doc-footer {{
      margin-top: 3rem;
      padding-top: 1.25rem;
      border-top: 1px solid var(--border);
      font-size: 0.88rem;
      color: var(--fg-muted);
    }}
    @media (max-width: 960px) {{
      .doc-layout.has-toc {{ grid-template-columns: minmax(0, 1fr); }}
      .toc-sidebar {{ position: static; max-height: none; }}
    }}
    @media print {{
      .top-banner, .toc-sidebar, .copy-btn, .header-anchor {{ display: none !important; }}
      .doc-layout {{ display: block; max-width: 100%; padding: 0; }}
      body {{ font-size: 11pt; background: #fff; color: #000; }}
      pre, .table-wrap, .alert {{ break-inside: avoid; }}
    }}
    {pygments_css}
  </style>
</head>
<body>
  <header class="top-banner">
    <div class="banner-meta">
      <span class="source-pill">{source_name}</span>
    </div>
    <button class="theme-btn" type="button" id="theme-toggle">Dark mode</button>
  </header>

  <div class="{layout_class}">
    {toc_html}
    <main class="doc-content">
      {body_html}
      <footer class="doc-footer">Developed with Google Antigravity by <strong>Marek Basler</strong> — Biozentrum, University of Basel (<a href="{attribution_url}" target="_blank" rel="noopener">{attribution_url}</a>)</footer>
    </main>
  </div>

  <script>
    (function () {{
      var root = document.documentElement;
      var btn = document.getElementById("theme-toggle");
      try {{
        var saved = localStorage.getItem("doc-theme");
        if (saved === "dark" || saved === "light") {{
          root.setAttribute("data-theme", saved);
        }}
      }} catch (_e) {{}}
      function syncLabel() {{
        var isDark = root.getAttribute("data-theme") === "dark";
        if (btn) btn.textContent = isDark ? "Light mode" : "Dark mode";
      }}
      syncLabel();
      if (btn) {{
        btn.addEventListener("click", function () {{
          var next = root.getAttribute("data-theme") === "dark" ? "light" : "dark";
          root.setAttribute("data-theme", next);
          try {{ localStorage.setItem("doc-theme", next); }} catch (_e) {{}}
          syncLabel();
        }});
      }}
      document.querySelectorAll("pre").forEach(function (pre) {{
        if (pre.parentElement && pre.parentElement.classList.contains("code-wrapper")) return;
        var wrap = document.createElement("div");
        wrap.className = "code-wrapper";
        pre.parentNode.insertBefore(wrap, pre);
        wrap.appendChild(pre);
        var copy = document.createElement("button");
        copy.type = "button";
        copy.className = "copy-btn";
        copy.textContent = "Copy";
        copy.addEventListener("click", function () {{
          var text = pre.innerText || pre.textContent || "";
          if (navigator.clipboard && navigator.clipboard.writeText) {{
            navigator.clipboard.writeText(text).then(function () {{
              copy.textContent = "Copied";
              setTimeout(function () {{ copy.textContent = "Copy"; }}, 1400);
            }});
          }}
        }});
        wrap.appendChild(copy);
      }});
    }})();
  </script>
</body>
</html>
"""


def _discover_markdown_files(raw_paths: Iterable[Path]) -> list[Path]:
    """Deterministically discover all .md files beneath given files or directories."""
    found: set[Path] = set()
    for target in raw_paths:
        if not target.exists():
            raise FileNotFoundError(f"Path does not exist: {target}")
        if target.is_file():
            if target.suffix.lower() == ".md":
                found.add(target.resolve())
            continue
        for item in sorted(target.rglob("*.md")):
            rel_parts = item.relative_to(target).parts[:-1]
            if any(part in IGNORED_DIRS or part.startswith(".") for part in rel_parts):
                continue
            found.add(item.resolve())
    return sorted(found)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Render Markdown documentation files into sibling self-contained HTML files.",
        epilog=ATTRIBUTION_TEXT,
    )
    parser.add_argument(
        "paths",
        nargs="*",
        type=Path,
        help="Markdown files or directories to scan recursively (default: repository root).",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify sibling .html files exist and match fresh renders; exit 1 if stale or missing.",
    )
    parser.add_argument(
        "-q",
        "--quiet",
        action="store_true",
        help="Suppress per-file status messages.",
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {VERSION} — {ATTRIBUTION_TEXT}",
    )
    args = parser.parse_args(argv)

    repo_root = Path(__file__).resolve().parent.parent
    targets = args.paths if args.paths else [repo_root]

    try:
        md_files = _discover_markdown_files(targets)
    except FileNotFoundError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    if not md_files:
        if not args.quiet:
            print("No Markdown files found.")
        return 0

    stale_or_missing: list[Path] = []
    written = 0

    for md_path in md_files:
        html_path = md_path.with_suffix(".html")
        source_text = md_path.read_text(encoding="utf-8")
        try:
            display_name = md_path.relative_to(repo_root).as_posix()
        except ValueError:
            display_name = md_path.name
        rendered = render_document(source_text, display_name)

        if args.check:
            if not html_path.exists():
                stale_or_missing.append(html_path)
                print(f"MISSING: {html_path}", file=sys.stderr)
                continue
            existing = html_path.read_text(encoding="utf-8").replace("\r\n", "\n")
            if existing != rendered:
                stale_or_missing.append(html_path)
                print(f"OUT-OF-DATE: {html_path}", file=sys.stderr)
            elif not args.quiet:
                print(f"OK: {html_path}")
        else:
            existing = (
                html_path.read_text(encoding="utf-8").replace("\r\n", "\n")
                if html_path.exists()
                else None
            )
            if existing != rendered:
                html_path.write_text(rendered, encoding="utf-8", newline="\n")
                written += 1
                if not args.quiet:
                    print(f"RENDERED: {html_path}")
            elif not args.quiet:
                print(f"UNCHANGED: {html_path}")

    if args.check:
        if stale_or_missing:
            print(
                f"Check failed: {len(stale_or_missing)} HTML file(s) missing or stale. "
                "Run `python3 scripts/md_to_html.py`.",
                file=sys.stderr,
            )
            return 1
        if not args.quiet:
            print(f"Check passed: {len(md_files)} Markdown file(s) up to date.")
        return 0

    if not args.quiet:
        print(f"Processed {len(md_files)} Markdown file(s); updated {written} HTML file(s).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
