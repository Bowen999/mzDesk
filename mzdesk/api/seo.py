"""Server-side SEO and AI-discoverability helpers for mzDesk.

Generates /robots.txt, /sitemap.xml, /llms.txt, /llms-full.txt, and route-aware HTML metadata
(meta tags, Open Graph, Twitter Card, Schema.org JSON-LD, and crawler-readable fallback HTML)
injected into the built SPA index.html.
"""
from __future__ import annotations

import datetime as _dt
import html as _html
import json
import re
from pathlib import Path
from xml.sax.saxutils import escape as _xml_escape

from mzdesk import __version__
from mzdesk import spec as spec_module
from mzdesk.spec import MODULES, PIPELINES, SUBGROUPS, is_deferred

SITE_URL = "https://mzdesk.com"
OG_IMAGE = f"{SITE_URL}/og-image.png"
OG_IMAGE_WIDTH = 1200
OG_IMAGE_HEIGHT = 630
GITHUB_URL = "https://github.com/Bowen999/mzDesk"
LICENSE_URL = "https://opensource.org/licenses/MIT"

DOCS = Path(__file__).resolve().parents[1] / "docs"

# Keep aligned with GENERAL_PAGES in mzdesk/api/app.py and web/src/docs/outline.ts.
GENERAL_PAGE_TITLES: dict[str, str] = {
    "overview": "Overview",
    "quick-start": "Quick Start",
    "local-version": "Local Version",
    "workflows-and-modules": "Workflows and Modules",
    "inputs": "Inputs and Formats",
    "reading-results": "Reading Results",
    "session-report": "Session Report",
    "privacy": "Privacy and Internet Search",
    "cli": "Command Line and Settings",
    "faq": "FAQ",
    "changelog": "Changelog",
    "licenses": "Licenses and Based On",
    "feedback": "Feedback",
    "contact": "Contact Us",
}

_GENERAL_PAGE_SUMMARIES: dict[str, str] = {
    "overview": "What mzDesk does, how workflows and modules fit together, and the web vs. local version.",
    "quick-start": "Run your first MS/MS annotation in three minutes and learn the screen layout.",
    "local-version": "One-command offline installation for macOS, Windows, and Linux.",
    "workflows-and-modules": "Full catalog of all workflows and modules with inputs and outputs.",
    "inputs": "Accepted compound identifiers, structures, and 11 mass spectrum file formats.",
    "reading-results": "How confidence levels (Schymanski 2a–5), scores, and isomer checks work.",
    "session-report": "Export an offline HTML and JSON zip archive with exact tool versions.",
    "privacy": "How mzdesk.com handles data in memory and how offline local runs work.",
    "cli": "Command-line options, offline setup commands, and environment variables.",
    "faq": "Common questions on formats, confidence levels, privacy, and local installation.",
    "changelog": "Release history and recent changes in mzDesk.",
    "licenses": "MIT license and underlying open-source engines, models, and databases.",
    "feedback": "How to report bugs or suggest improvements.",
    "contact": "How to get in touch with the mzDesk team.",
}

_LLMS_FULL_GENERAL_PAGES = (
    "overview",
    "quick-start",
    "local-version",
    "workflows-and-modules",
    "inputs",
    "reading-results",
    "session-report",
    "privacy",
    "faq",
    "cli",
)

_HIGH_PRIORITY_DOCS = frozenset({"overview", "quick-start", "local-version", "workflows-and-modules", "faq"})
_LOW_PRIORITY_DOCS = frozenset({"changelog", "licenses", "feedback", "contact"})

_AI_AND_SEARCH_BOTS = (
    "Googlebot",
    "Bingbot",
    "OAI-SearchBot",
    "GPTBot",
    "ChatGPT-User",
    "ClaudeBot",
    "Claude-SearchBot",
    "Claude-User",
    "PerplexityBot",
    "Perplexity-User",
    "Google-Extended",
    "Applebot",
    "Applebot-Extended",
    "Amazonbot",
    "Bytespider",
    "CCBot",
    "Meta-ExternalAgent",
)

_DISALLOW_PATHS = ("/api/", "/stats", "/reports", "/dev/", "/download/", "/lib/")

_HOME_TITLE = "mzDesk — Small-Molecule & Lipid Mass Spectrometry Workbench"
_HOME_DESCRIPTION = (
    "Free, no-code workbench for small-molecule and lipid mass spectrometry. "
    "Annotate MS/MS spectra, explain lipid fragments, search libraries, and plan LC-MS methods."
)
_HOME_FEATURES = [
    "ESI MS/MS annotation workflow combining MassBank, GNPS, BUDDY, MS-FINDER, and FRIGID",
    "EI-MS (GC-MS) annotation with derivatization marker checks, NEIMS, and Kovats RI",
    "Lipid shorthand standardization (LIPID+, LIPID MAPS) and MS2 fragment explanation",
    "Targeted LC-MS and GC-MS method planning across platform, separation, ionization, and adducts",
    "Spectral cleanup, similarity mirror plots, library search, CCS checks, and GNPS dataset search",
    "Offline local version for macOS, Windows, and Linux with reproducible Session Reports",
]

_FIG_LINE_RE = re.compile(r"^\s*!\[[^\]]*\]\(fig:[^)]+\)\s*$", re.M)
_FIG_INLINE_RE = re.compile(r"!\[[^\]]*\]\(fig:[^)]+\)")
_REL_DOC_LINK_RE = re.compile(r"\]\((/docs(?:/[^)\s]+)?)\)")
_MD_LINK_RE = re.compile(r"\[([^\]]+)\]\(([^)]+)\)")
_HTML_TAG_RE = re.compile(r"<[^>]+>")
_SAFE_LINK_PREFIXES = ("/", "#", "https://", "http://", "mailto:")

_HEAD_RE = re.compile(r"(<head\b[^>]*>)(.*?)(</head>)", re.S | re.I)
_ROOT_DIV_RE = re.compile(r"<div\s+id=[\"']root[\"']\s*>\s*</div>", re.I)
_STRIP_HEAD_PATTERNS = (
    re.compile(r"<title\b[^>]*>.*?</title>\s*", re.S | re.I),
    re.compile(r"<meta\b[^>]*\b(?:name|property)\s*=\s*[\"'](?:description|robots|og:[^\"']+|twitter:[^\"']+)[\"'][^>]*/?>\s*", re.I),
    re.compile(r"<link\b[^>]*\brel\s*=\s*[\"']canonical[\"'][^>]*/?>\s*", re.I),
    re.compile(r"<script\b[^>]*\btype\s*=\s*[\"']application/ld\+json[\"'][^>]*>.*?</script>\s*", re.S | re.I),
)


def _active_modules() -> list[dict]:
    return [m for m in MODULES if not is_deferred(m)]


def _active_subgroups() -> list[dict]:
    return [s for s in SUBGROUPS if s["id"] not in spec_module.DEFERRED_SUBGROUPS]


def _active_pipelines() -> list[dict]:
    return list(PIPELINES)


def _read_doc(page_id: str) -> str:
    path = DOCS / f"{page_id}.md"
    try:
        return path.read_text(encoding="utf-8") if path.is_file() else ""
    except OSError:
        return ""


def _doc_lastmod(page_id: str | None = None) -> str:
    if page_id:
        path = DOCS / f"{page_id}.md"
        try:
            if path.is_file():
                return _dt.datetime.fromtimestamp(path.stat().st_mtime, tz=_dt.timezone.utc).strftime("%Y-%m-%d")
        except OSError:
            pass
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%d")


def _newest_doc_lastmod() -> str:
    newest = 0.0
    try:
        for p in DOCS.glob("*.md"):
            newest = max(newest, p.stat().st_mtime)
    except OSError:
        newest = 0.0
    if newest > 0:
        return _dt.datetime.fromtimestamp(newest, tz=_dt.timezone.utc).strftime("%Y-%m-%d")
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%d")


def _strip_md_inline(text: str) -> str:
    text = _FIG_INLINE_RE.sub("", text)
    text = _MD_LINK_RE.sub(r"\1", text)
    text = re.sub(r"`([^`]+)`", r"\1", text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"\1", text)
    text = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"\1", text)
    text = _HTML_TAG_RE.sub("", text)
    return " ".join(text.split())


def _is_fig_caption(line: str) -> bool:
    s = line.strip()
    return len(s) >= 3 and s.startswith("*") and s.endswith("*") and not s.startswith("**") and not s.endswith("**")


def _truncate(text: str, limit: int = 160) -> str:
    text = " ".join(text.split())
    if len(text) <= limit:
        return text
    cut = text[: limit - 1].rsplit(" ", 1)[0].rstrip(" ,;:-")
    return (cut or text[: limit - 1]) + "…"


def _fit_sentences(text: str, limit: int = 160, min_len: int = 50) -> str | None:
    """Return as many complete sentences as fit within `limit`, or None if the first sentence is too short/long."""
    text = " ".join(text.split())
    if len(text) <= limit:
        return text
    sentences = re.split(r"(?<=[.!?])\s+(?=[A-Z0-9])", text)
    picked: list[str] = []
    for s in sentences:
        cand = " ".join((*picked, s))
        if len(cand) <= limit:
            picked.append(s)
        else:
            break
    joined = " ".join(picked)
    return joined if len(joined) >= min_len else None


def _doc_lead_description(md: str, fallback: str) -> str:
    if not md:
        return _truncate(fallback)
    para: list[str] = []
    in_fence = False
    skip_caption = False
    for raw in md.splitlines():
        line = raw.strip()
        if line.startswith(("```", "~~~")):
            in_fence = not in_fence
            skip_caption = False
            continue
        if in_fence:
            continue
        if _FIG_LINE_RE.match(raw):
            skip_caption = True
            if para:
                break
            continue
        if skip_caption:
            skip_caption = False
            if _is_fig_caption(raw):
                continue
        if not line:
            if para:
                break
            continue
        if line.startswith("#") or line.startswith("|"):
            if para:
                break
            continue
        if _is_fig_caption(raw) and not para:
            continue
        para.append(line)
    plain = _strip_md_inline(" ".join(para))
    if not plain:
        return _truncate(fallback)
    fitted = _fit_sentences(plain, limit=160)
    if fitted is not None and not (fitted.startswith("Give ") and "Get " not in fitted and fallback):
        return fitted
    if fallback and len(fallback) <= 160:
        return fallback
    return _truncate(plain)


def _clean_markdown_for_llms(md: str, *, drop_h1: bool = False, heading_offset: int = 0) -> str:
    out: list[str] = []
    in_fence = False
    dropped_h1 = False
    skip_caption = False
    for raw in md.splitlines():
        stripped = raw.strip()
        if stripped.startswith(("```", "~~~")):
            in_fence = not in_fence
            skip_caption = False
            out.append(raw)
            continue
        if in_fence:
            out.append(raw)
            continue
        if _FIG_LINE_RE.match(raw):
            skip_caption = True
            continue
        if skip_caption:
            skip_caption = False
            if _is_fig_caption(raw):
                continue
        line = _FIG_INLINE_RE.sub("", raw)
        line = _REL_DOC_LINK_RE.sub(rf"]({SITE_URL}\1)", line)
        if drop_h1 and not dropped_h1 and line.startswith("# ") and not line.startswith("## "):
            dropped_h1 = True
            continue
        if heading_offset and re.match(r"^#{1,6}\s+", line):
            hashes, rest = line.split(" ", 1)
            new_level = min(6, len(hashes) + heading_offset)
            line = "#" * new_level + " " + rest
        out.append(line)
    text = "\n".join(out)
    text = re.sub(r"\n{3,}", "\n\n", text)
    return text.strip()


def parse_faq_entries(md: str) -> list[tuple[str, str]]:
    """Extract (question, plain_answer) pairs from ### headings in mzdesk/docs/faq.md."""
    entries: list[tuple[str, str]] = []
    question: str | None = None
    buf: list[str] = []
    in_fence = False

    def flush() -> None:
        nonlocal question, buf
        if question is not None:
            answer = _strip_md_inline("\n".join(buf))
            if answer:
                entries.append((question, answer))
        question = None
        buf = []

    for raw in md.splitlines():
        line = raw.strip()
        if line.startswith(("```", "~~~")):
            in_fence = not in_fence
            continue
        if in_fence:
            continue
        if line.startswith("### "):
            flush()
            question = _strip_md_inline(line[4:])
        elif line.startswith("## ") or line.startswith("# "):
            flush()
        elif question is not None:
            if not _FIG_LINE_RE.match(raw):
                buf.append(line)
    flush()
    return entries


# ---------------------------------------------------------------- robots.txt
def render_robots_txt() -> str:
    # List Disallow rules before Allow: / so both RFC 9309 (longest-match) and legacy (first-match) parsers honor them.
    rules = [*(f"Disallow: {p}" for p in _DISALLOW_PATHS), "Allow: /"]
    lines = [
        "# mzDesk allows search engines and AI assistants to index public pages and documentation.",
        f"# Machine-readable overview: {SITE_URL}/llms.txt",
        "",
        "User-agent: *",
        *rules,
        "",
        *(f"User-agent: {bot}" for bot in _AI_AND_SEARCH_BOTS),
        *rules,
        "",
        f"Sitemap: {SITE_URL}/sitemap.xml",
        "",
    ]
    return "\n".join(lines)


# ---------------------------------------------------------------- sitemap.xml
def render_sitemap_xml() -> str:
    modules = _active_modules()
    pipelines = _active_pipelines()
    newest = _newest_doc_lastmod()

    entries: list[tuple[str, str, str, str]] = [
        (f"{SITE_URL}/", newest, "weekly", "1.0"),
        (f"{SITE_URL}/docs", newest, "weekly", "0.8"),
        (f"{SITE_URL}/llms.txt", newest, "weekly", "0.6"),
    ]
    for p in pipelines:
        entries.append((f"{SITE_URL}/pipelines/{p['id']}", _doc_lastmod(p["id"]), "monthly", "0.9"))
    for m in modules:
        entries.append((f"{SITE_URL}/modules/{m['id']}", _doc_lastmod(m["id"]), "monthly", "0.8"))
    for page_id in GENERAL_PAGE_TITLES:
        prio = "0.8" if page_id in _HIGH_PRIORITY_DOCS else ("0.5" if page_id in _LOW_PRIORITY_DOCS else "0.7")
        entries.append((f"{SITE_URL}/docs/{page_id}", _doc_lastmod(page_id), "monthly", prio))
    for p in pipelines:
        entries.append((f"{SITE_URL}/docs/{p['id']}", _doc_lastmod(p["id"]), "monthly", "0.7"))
    for m in modules:
        entries.append((f"{SITE_URL}/docs/{m['id']}", _doc_lastmod(m["id"]), "monthly", "0.7"))

    parts = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">',
    ]
    for loc, lastmod, changefreq, priority in entries:
        parts.append(
            f"  <url><loc>{_xml_escape(loc)}</loc><lastmod>{lastmod}</lastmod>"
            f"<changefreq>{changefreq}</changefreq><priority>{priority}</priority></url>"
        )
    parts.append("</urlset>\n")
    return "\n".join(parts)


# ---------------------------------------------------------------- llms.txt & llms-full.txt
def _grouped_modules(modules: list[dict]) -> list[tuple[str, list[dict]]]:
    groups: list[tuple[str, list[dict]]] = []
    sub_ids = {s["id"] for s in _active_subgroups()}
    for s in _active_subgroups():
        items = [m for m in modules if m.get("subgroup") == s["id"]]
        if items:
            groups.append((s["title"], items))
    ungrouped = [m for m in modules if not m.get("subgroup") or m.get("subgroup") not in sub_ids]
    if ungrouped:
        groups.append(("Calculator", ungrouped))
    return groups


def render_llms_txt() -> str:
    modules = _active_modules()
    pipelines = _active_pipelines()
    lines = [
        "# mzDesk",
        "",
        "> Free, no-code workbench for small-molecule and lipid mass spectrometry. "
        "Annotate MS/MS and EI spectra, explain lipid fragments, search MassBank and GNPS, "
        "check CCS values, and plan targeted LC-MS methods on the web or offline.",
        "",
        "## At a glance",
        "",
        f"- **Web app**: [{SITE_URL}]({SITE_URL}) — free to use with no account or sign-up.",
        f"- **Local desktop version**: offline install for macOS, Windows, and Linux — see [Local Version]({SITE_URL}/docs/local-version).",
        f"- **Open source**: MIT license — [github.com/Bowen999/mzDesk]({GITHUB_URL}).",
        f"- **Scope**: v{__version__} includes {len(pipelines)} multi-step workflows and {len(modules)} focused modules.",
        "",
        "## Workflows",
        "",
    ]
    for p in pipelines:
        based = f" (Built on {', '.join(p['based_on'])})" if p.get("based_on") else ""
        lines.append(
            f"- [{p['title']}]({SITE_URL}/pipelines/{p['id']}): {p['one_liner']}{based}. "
            f"[Docs]({SITE_URL}/docs/{p['id']})"
        )

    lines.extend(["", "## Modules", ""])
    for group_title, items in _grouped_modules(modules):
        lines.append(f"### {group_title}")
        lines.append("")
        for m in items:
            lines.append(
                f"- [{m['title']}]({SITE_URL}/modules/{m['id']}): {m['one_liner']}. "
                f"[Docs]({SITE_URL}/docs/{m['id']})"
            )
        lines.append("")

    lines.extend(["## Documentation", ""])
    for page_id, title in GENERAL_PAGE_TITLES.items():
        summary = _GENERAL_PAGE_SUMMARIES.get(page_id, "")
        lines.append(f"- [{title}]({SITE_URL}/docs/{page_id}): {summary}")

    lines.extend([
        "",
        "## More",
        "",
        f"- [Complete documentation in one Markdown file]({SITE_URL}/llms-full.txt)",
        f"- [XML Sitemap]({SITE_URL}/sitemap.xml)",
        f"- [Source code on GitHub]({GITHUB_URL})",
        "",
    ])
    return "\n".join(lines)


def render_llms_full_txt() -> str:
    modules = _active_modules()
    pipelines = _active_pipelines()
    sections: list[str] = [
        "# mzDesk — Complete Documentation & Tool Reference",
        "",
        "> Free, open-source small-molecule and lipid mass spectrometry workbench "
        f"(v{__version__}, MIT license). Available online at {SITE_URL} and offline on macOS, Windows, and Linux.",
        "",
        f"- Web app: {SITE_URL}",
        f"- Concise index: {SITE_URL}/llms.txt",
        f"- Source code: {GITHUB_URL}",
        "",
        "## General Documentation",
    ]
    for page_id in _LLMS_FULL_GENERAL_PAGES:
        title = GENERAL_PAGE_TITLES[page_id]
        body = _clean_markdown_for_llms(_read_doc(page_id), drop_h1=True, heading_offset=2)
        sections.extend([
            "",
            f"### {title}",
            f"URL: {SITE_URL}/docs/{page_id}",
            "",
            body,
        ])

    sections.extend(["", "## Workflows"])
    for p in pipelines:
        based = ", ".join(p.get("based_on", ())) or "mzDesk"
        stages = " → ".join(s["title"] for s in p.get("stages", ()))
        body = _clean_markdown_for_llms(_read_doc(p["id"]), drop_h1=True, heading_offset=2)
        sections.extend([
            "",
            f"### {p['title']}",
            f"- App URL: {SITE_URL}/pipelines/{p['id']}",
            f"- Docs URL: {SITE_URL}/docs/{p['id']}",
            f"- Summary: {p['one_liner']}",
            f"- Built on: {based}",
            f"- Steps: {stages}",
            "",
            body,
        ])

    sections.extend(["", "## Modules"])
    for group_title, items in _grouped_modules(modules):
        sections.extend(["", f"### {group_title}"])
        for m in items:
            based = ", ".join(m.get("based_on", ())) or "mzDesk"
            body = _clean_markdown_for_llms(_read_doc(m["id"]), drop_h1=True, heading_offset=3)
            sections.extend([
                "",
                f"#### {m['title']}",
                f"- App URL: {SITE_URL}/modules/{m['id']}",
                f"- Docs URL: {SITE_URL}/docs/{m['id']}",
                f"- Summary: {m['one_liner']}",
                f"- Built on: {based}",
                "",
                body,
            ])

    return "\n".join(sections).strip() + "\n"


# ---------------------------------------------------------------- Markdown -> clean semantic HTML
def _safe_href(raw_url: str) -> str | None:
    url = raw_url.strip()
    if not url:
        return None
    low = url.lower()
    if any(low.startswith(p) for p in _SAFE_LINK_PREFIXES):
        return url
    return None


def _render_inline_md(text: str) -> str:
    """Convert inline markdown (code, links, bold, italic) to escaped HTML."""
    tokens: list[str] = []

    def stash(fragment: str) -> str:
        idx = len(tokens)
        tokens.append(fragment)
        return f"\x00TOK{idx}\x00"

    # Extract inline code first so markdown symbols inside code stay literal.
    def repl_code(m: re.Match[str]) -> str:
        return stash(f"<code>{_html.escape(m.group(1))}</code>")

    text = _FIG_INLINE_RE.sub("", text)
    text = re.sub(r"`([^`]+)`", repl_code, text)

    # Extract links before escaping.
    def repl_link(m: re.Match[str]) -> str:
        label = _html.escape(m.group(1))
        href = _safe_href(m.group(2))
        if href is None:
            return stash(label)
        return stash(f'<a href="{_html.escape(href, quote=True)}">{label}</a>')

    text = _MD_LINK_RE.sub(repl_link, text)
    escaped = _html.escape(text)
    escaped = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", escaped)
    escaped = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<em>\1</em>", escaped)
    # Restore safe chemical sub/sup tags if written in docs.
    escaped = re.sub(r"&lt;(/?(?:sub|sup))&gt;", r"<\1>", escaped)
    # Expand tokens in reverse order so nested tokens (e.g. inline code inside a link) resolve cleanly.
    for idx in range(len(tokens) - 1, -1, -1):
        escaped = escaped.replace(f"\x00TOK{idx}\x00", tokens[idx])
    return escaped


def _is_table_sep(line: str) -> bool:
    s = line.strip().strip("|")
    if not s or "-" not in s:
        return False
    return all(re.fullmatch(r"\s*:?-+:?\s*", cell) is not None for cell in s.split("|"))


def _split_table_row(line: str) -> list[str]:
    return [cell.strip() for cell in line.strip().strip("|").split("|")]


def markdown_to_html(md: str, *, drop_h1: bool = False) -> str:
    """Lightweight stdlib Markdown -> semantic HTML for crawler fallback content."""
    if not md:
        return ""
    lines = md.splitlines()
    out: list[str] = []
    i, n = 0, len(lines)
    dropped_h1 = False

    while i < n:
        raw = lines[i]
        stripped = raw.strip()
        if _FIG_LINE_RE.match(raw):
            i += 1
            if i < n and _is_fig_caption(lines[i]):
                i += 1
            continue
        if not stripped:
            i += 1
            continue

        # Fenced code block
        fence_m = re.match(r"^(```|~~~)", stripped)
        if fence_m:
            marker = fence_m.group(1)
            code_lines: list[str] = []
            i += 1
            while i < n and not lines[i].strip().startswith(marker):
                code_lines.append(lines[i])
                i += 1
            i += 1
            out.append(f"<pre><code>{_html.escape(chr(10).join(code_lines))}</code></pre>")
            continue

        # Heading
        h_m = re.match(r"^(#{1,4})\s+(.*)$", stripped)
        if h_m:
            level = len(h_m.group(1))
            if drop_h1 and level == 1 and not dropped_h1:
                dropped_h1 = True
                i += 1
                continue
            tag = f"h{min(4, level + 1)}" if drop_h1 and level < 4 else f"h{level}"
            out.append(f"<{tag}>{_render_inline_md(h_m.group(2))}</{tag}>")
            i += 1
            continue

        # Table
        if "|" in stripped and i + 1 < n and _is_table_sep(lines[i + 1]):
            headers = _split_table_row(stripped)
            i += 2
            rows: list[list[str]] = []
            while i < n and "|" in lines[i].strip() and lines[i].strip():
                rows.append(_split_table_row(lines[i]))
                i += 1
            th = "".join(f"<th>{_render_inline_md(c)}</th>" for c in headers)
            tb = "".join(
                "<tr>" + "".join(f"<td>{_render_inline_md(c)}</td>" for c in row) + "</tr>"
                for row in rows
            )
            out.append(f"<table><thead><tr>{th}</tr></thead><tbody>{tb}</tbody></table>")
            continue

        # Unordered list
        if re.match(r"^[-*]\s+", stripped):
            items: list[str] = []
            while i < n and re.match(r"^\s*[-*]\s+", lines[i]):
                item_text = re.sub(r"^\s*[-*]\s+", "", lines[i]).strip()
                items.append(f"<li>{_render_inline_md(item_text)}</li>")
                i += 1
            out.append(f"<ul>{''.join(items)}</ul>")
            continue

        # Ordered list
        if re.match(r"^\d+\.\s+", stripped):
            items = []
            while i < n and re.match(r"^\s*\d+\.\s+", lines[i]):
                item_text = re.sub(r"^\s*\d+\.\s+", "", lines[i]).strip()
                items.append(f"<li>{_render_inline_md(item_text)}</li>")
                i += 1
            out.append(f"<ol>{''.join(items)}</ol>")
            continue

        # Paragraph
        para_lines: list[str] = []
        while i < n:
            cur = lines[i].strip()
            if (
                not cur
                or _FIG_LINE_RE.match(lines[i])
                or cur.startswith(("#", "```", "~~~"))
                or re.match(r"^[-*]\s+", cur)
                or re.match(r"^\d+\.\s+", cur)
                or ("|" in cur and i + 1 < n and _is_table_sep(lines[i + 1]))
            ):
                break
            para_lines.append(cur)
            i += 1
        if para_lines:
            out.append(f"<p>{_render_inline_md(' '.join(para_lines))}</p>")

    return "\n".join(out)


# ---------------------------------------------------------------- JSON-LD & SPA HTML rendering
def _json_ld_script(obj: dict) -> str:
    raw = json.dumps(obj, ensure_ascii=False, separators=(",", ":"))
    # RFC 8259-valid escape preventing </script> and <!-- HTML comment breakouts inside <script>.
    safe = raw.replace("<", "\\u003c")
    return f'<script type="application/ld+json">{safe}</script>'


def _breadcrumb_ld(crumbs: list[tuple[str, str]]) -> dict:
    return {
        "@context": "https://schema.org",
        "@type": "BreadcrumbList",
        "itemListElement": [
            {"@type": "ListItem", "position": idx, "name": name, "item": url}
            for idx, (name, url) in enumerate(crumbs, start=1)
        ],
    }


def _web_app_ld(name: str, url: str, description: str, *, include_full: bool = False) -> dict:
    data: dict = {
        "@context": "https://schema.org",
        "@type": ["SoftwareApplication", "WebApplication"] if include_full else "WebApplication",
        "name": name,
        "url": url,
        "description": description,
        "applicationCategory": "ScientificApplication",
        "operatingSystem": "Web, macOS, Windows, Linux",
        "isAccessibleForFree": True,
        "offers": {"@type": "Offer", "price": "0", "priceCurrency": "USD"},
        "license": LICENSE_URL,
        "softwareVersion": __version__,
    }
    if include_full:
        data["codeRepository"] = GITHUB_URL
        data["image"] = OG_IMAGE
        data["featureList"] = _HOME_FEATURES
    else:
        data["isPartOf"] = {"@type": "WebSite", "name": "mzDesk", "url": SITE_URL}
    return data


def _tech_article_ld(headline: str, url: str, description: str) -> dict:
    return {
        "@context": "https://schema.org",
        "@type": "TechArticle",
        "headline": headline,
        "description": description,
        "url": url,
        "isPartOf": {"@type": "WebSite", "name": "mzDesk", "url": SITE_URL},
        "publisher": {"@type": "Organization", "name": "mzDesk", "url": SITE_URL},
    }


def _describe_tool(title: str, one_liner: str, based_on: list[str] | None, *, kind: str) -> str:
    engines = [b for b in (based_on or []) if b != "mzDesk"]
    base = f"{title}: {one_liner.rstrip('.')}."
    built = f" Built on {', '.join(engines)}." if engines else ""
    full_tail = " Free online and offline in mzDesk."
    short_tail = " Free in mzDesk."
    for suffix in (built + full_tail, built + short_tail, built, full_tail, short_tail, ""):
        cand = base + suffix
        if len(cand) <= 160:
            return cand
    return _truncate(base)


def _home_fallback_html(modules: list[dict], pipelines: list[dict]) -> str:
    parts = [
        "<main>",
        "<h1>mzDesk</h1>",
        f"<p>{_html.escape(_HOME_DESCRIPTION)}</p>",
        "<p>Use mzDesk directly in your browser with no account, or install the "
        '<a href="/docs/local-version">local version</a> on macOS, Windows, or Linux.</p>',
        '<nav aria-label="Workflows">',
        "<h2>Workflows</h2>",
        "<ul>",
    ]
    for p in pipelines:
        parts.append(
            f'<li><a href="/pipelines/{_html.escape(p["id"], quote=True)}">'
            f'{_html.escape(p["title"])}</a>: {_html.escape(p["one_liner"])}</li>'
        )
    parts.append("</ul></nav>")
    parts.append('<nav aria-label="Modules"><h2>Modules</h2>')
    for group_title, items in _grouped_modules(modules):
        parts.append(f"<h3>{_html.escape(group_title)}</h3><ul>")
        for m in items:
            parts.append(
                f'<li><a href="/modules/{_html.escape(m["id"], quote=True)}">'
                f'{_html.escape(m["title"])}</a>: {_html.escape(m["one_liner"])}</li>'
            )
        parts.append("</ul>")
    parts.append("</nav>")
    parts.append(
        '<nav aria-label="Documentation"><h2>Documentation</h2><ul>'
        '<li><a href="/docs/overview">Overview</a></li>'
        '<li><a href="/docs/quick-start">Quick Start</a></li>'
        '<li><a href="/docs/local-version">Local Version</a></li>'
        '<li><a href="/docs/workflows-and-modules">Workflows and Modules</a></li>'
        '<li><a href="/docs/inputs">Inputs and Formats</a></li>'
        '<li><a href="/docs/reading-results">Reading Results</a></li>'
        '<li><a href="/docs/faq">FAQ</a></li>'
        '<li><a href="/llms.txt">llms.txt</a></li>'
        "</ul></nav></main>"
    )
    return "\n".join(parts)


def _docs_index_fallback_html(modules: list[dict], pipelines: list[dict]) -> str:
    overview = markdown_to_html(_read_doc("overview"), drop_h1=True)
    parts = [
        "<main>",
        "<h1>mzDesk Documentation</h1>",
        overview,
        '<nav aria-label="Documentation contents">',
        "<h2>Guides and Reference</h2><ul>",
    ]
    for page_id, title in GENERAL_PAGE_TITLES.items():
        parts.append(f'<li><a href="/docs/{page_id}">{_html.escape(title)}</a></li>')
    parts.append("</ul><h2>Workflows</h2><ul>")
    for p in pipelines:
        parts.append(f'<li><a href="/docs/{_html.escape(p["id"], quote=True)}">{_html.escape(p["title"])}</a></li>')
    parts.append("</ul><h2>Modules</h2><ul>")
    for m in modules:
        parts.append(f'<li><a href="/docs/{_html.escape(m["id"], quote=True)}">{_html.escape(m["title"])}</a></li>')
    parts.append('</ul><p><a href="/">Open mzDesk</a></p></nav></main>')
    return "\n".join(parts)


def _normalize_route(path: str) -> str | None:
    """Return clean '/...' route path, or None if malformed / oversized / traversal."""
    if not isinstance(path, str) or len(path) > 512 or "\x00" in path or "\\" in path:
        return None
    stripped = path.strip("/")
    if not stripped:
        return "/"
    segments = stripped.split("/")
    if any(seg in ("", ".", "..") or any(ord(ch) < 32 for ch in seg) for seg in segments):
        return None
    return "/" + "/".join(segments)


def _route_meta(path: str) -> dict:
    modules = _active_modules()
    pipelines = _active_pipelines()
    mod_by_id = {m["id"]: m for m in modules}
    pipe_by_id = {p["id"]: p for p in pipelines}
    route = _normalize_route(path)

    # 1. Home page
    if route == "/":
        return {
            "title": _HOME_TITLE,
            "description": _HOME_DESCRIPTION,
            "canonical": f"{SITE_URL}/",
            "og_type": "website",
            "noindex": False,
            "json_ld": [_web_app_ld("mzDesk", f"{SITE_URL}/", _HOME_DESCRIPTION, include_full=True)],
            "fallback": _home_fallback_html(modules, pipelines),
        }

    # 2. Internal / non-indexable routes
    if route is None or route in ("/stats", "/reports", "/dev") or route.startswith(("/stats/", "/reports/", "/dev/")):
        return {
            "title": "mzDesk",
            "description": _HOME_DESCRIPTION,
            "canonical": None,
            "og_type": "website",
            "noindex": True,
            "json_ld": [],
            "fallback": '<main><h1>mzDesk</h1><p><a href="/">Open mzDesk</a></p></main>',
        }

    parts = route.lstrip("/").split("/")

    # 3. Module page: /modules/{id}
    if len(parts) == 2 and parts[0] == "modules" and parts[1] in mod_by_id:
        m = mod_by_id[parts[1]]
        title = f"{m['title']} — mzDesk"
        desc = _describe_tool(m["title"], m["one_liner"], m.get("based_on"), kind="module")
        url = f"{SITE_URL}/modules/{m['id']}"
        doc_html = markdown_to_html(_read_doc(m["id"]), drop_h1=True)
        based = ", ".join(m.get("based_on", ()))
        based_p = f"<p>Based on {_html.escape(based)}.</p>" if based else ""
        fallback = "\n".join([
            "<main>",
            f"<h1>{_html.escape(m['title'])}</h1>",
            f"<p>{_html.escape(m['one_liner'])}</p>",
            based_p,
            doc_html,
            f'<p><a href="/docs/{_html.escape(m["id"], quote=True)}">Read {_html.escape(m["title"])} documentation</a> · '
            '<a href="/">All tools in mzDesk</a></p>',
            "</main>",
        ])
        return {
            "title": title,
            "description": desc,
            "canonical": url,
            "og_type": "website",
            "noindex": False,
            "json_ld": [
                _web_app_ld(title, url, desc),
                _breadcrumb_ld([
                    ("mzDesk", f"{SITE_URL}/"),
                    ("Modules", f"{SITE_URL}/docs/workflows-and-modules"),
                    (m["title"], url),
                ]),
            ],
            "fallback": fallback,
        }

    # 4. Workflow / pipeline page: /pipelines/{id}
    if len(parts) == 2 and parts[0] == "pipelines" and parts[1] in pipe_by_id:
        p = pipe_by_id[parts[1]]
        title = f"{p['title']} — mzDesk"
        desc = _describe_tool(p["title"], p["one_liner"], p.get("based_on"), kind="workflow")
        url = f"{SITE_URL}/pipelines/{p['id']}"
        stages_html = "".join(f"<li>{_html.escape(s['title'])}</li>" for s in p.get("stages", ()))
        doc_html = markdown_to_html(_read_doc(p["id"]), drop_h1=True)
        based = ", ".join(p.get("based_on", ()))
        based_p = f"<p>Based on {_html.escape(based)}.</p>" if based else ""
        fallback = "\n".join([
            "<main>",
            f"<h1>{_html.escape(p['title'])}</h1>",
            f"<p>{_html.escape(p['one_liner'])}</p>",
            based_p,
            f"<h2>Workflow steps</h2><ol>{stages_html}</ol>" if stages_html else "",
            doc_html,
            f'<p><a href="/docs/{_html.escape(p["id"], quote=True)}">Read {_html.escape(p["title"])} documentation</a> · '
            '<a href="/">All tools in mzDesk</a></p>',
            "</main>",
        ])
        return {
            "title": title,
            "description": desc,
            "canonical": url,
            "og_type": "website",
            "noindex": False,
            "json_ld": [
                _web_app_ld(title, url, desc),
                _breadcrumb_ld([
                    ("mzDesk", f"{SITE_URL}/"),
                    ("Workflows", f"{SITE_URL}/docs/workflows-and-modules"),
                    (p["title"], url),
                ]),
            ],
            "fallback": fallback,
        }

    # 5. Docs index: /docs
    if route == "/docs":
        url = f"{SITE_URL}/docs"
        desc = _doc_lead_description(_read_doc("overview"), _HOME_DESCRIPTION)
        return {
            "title": "mzDesk Docs — Mass Spectrometry Documentation",
            "description": desc,
            "canonical": url,
            "og_type": "article",
            "noindex": False,
            "json_ld": [
                _tech_article_ld("mzDesk Documentation", url, desc),
                _breadcrumb_ld([("mzDesk", f"{SITE_URL}/"), ("Docs", url)]),
            ],
            "fallback": _docs_index_fallback_html(modules, pipelines),
        }

    # 6. Individual Docs page: /docs/{id}
    if len(parts) == 2 and parts[0] == "docs":
        doc_id = parts[1]
        doc_title: str | None = None
        app_link: str | None = None
        fallback_desc = _HOME_DESCRIPTION
        if doc_id in GENERAL_PAGE_TITLES:
            doc_title = GENERAL_PAGE_TITLES[doc_id]
            fallback_desc = _GENERAL_PAGE_SUMMARIES.get(doc_id, _HOME_DESCRIPTION)
        elif doc_id in mod_by_id:
            m = mod_by_id[doc_id]
            doc_title = m["title"]
            app_link = f"/modules/{doc_id}"
            fallback_desc = _describe_tool(m["title"], m["one_liner"], m.get("based_on"), kind="module")
        elif doc_id in pipe_by_id:
            p = pipe_by_id[doc_id]
            doc_title = p["title"]
            app_link = f"/pipelines/{doc_id}"
            fallback_desc = _describe_tool(p["title"], p["one_liner"], p.get("based_on"), kind="workflow")

        if doc_title is not None:
            md = _read_doc(doc_id)
            title = f"{doc_title} — mzDesk Docs"
            desc = _doc_lead_description(md, fallback_desc)
            url = f"{SITE_URL}/docs/{doc_id}"
            schemas: list[dict] = []
            if doc_id == "faq":
                qa = parse_faq_entries(md)
                schemas.append({
                    "@context": "https://schema.org",
                    "@type": "FAQPage",
                    "mainEntity": [
                        {
                            "@type": "Question",
                            "name": q,
                            "acceptedAnswer": {"@type": "Answer", "text": a},
                        }
                        for q, a in qa
                    ],
                })
            else:
                schemas.append(_tech_article_ld(doc_title, url, desc))
            schemas.append(
                _breadcrumb_ld([
                    ("mzDesk", f"{SITE_URL}/"),
                    ("Docs", f"{SITE_URL}/docs"),
                    (doc_title, url),
                ])
            )
            body_html = markdown_to_html(md) or f"<h1>{_html.escape(doc_title)}</h1>"
            open_p = (
                f'<p><a href="{_html.escape(app_link, quote=True)}">Open {_html.escape(doc_title)} in mzDesk</a></p>'
                if app_link
                else ""
            )
            fallback = f'<main><article>{body_html}{open_p}</article><p><a href="/docs">All documentation</a> · <a href="/">mzDesk</a></p></main>'
            return {
                "title": title,
                "description": desc,
                "canonical": url,
                "og_type": "article",
                "noindex": False,
                "json_ld": schemas,
                "fallback": fallback,
            }

    # 7. Unknown or deferred path: do not index, never echo untrusted path text
    return {
        "title": "mzDesk",
        "description": _HOME_DESCRIPTION,
        "canonical": None,
        "og_type": "website",
        "noindex": True,
        "json_ld": [],
        "fallback": '<main><h1>mzDesk</h1><p><a href="/">Open mzDesk</a></p></main>',
    }


def _build_head_tags(meta: dict) -> str:
    esc = lambda s: _html.escape(str(s), quote=True)
    title = esc(meta["title"])
    desc = esc(meta["description"])
    tags = [
        f"<title>{title}</title>",
        f'<meta name="description" content="{desc}" />',
    ]
    if meta["noindex"]:
        tags.append('<meta name="robots" content="noindex, nofollow" />')
    if meta["canonical"]:
        canon = esc(meta["canonical"])
        tags.append(f'<link rel="canonical" href="{canon}" />')
        tags.append(f'<meta property="og:url" content="{canon}" />')
    tags.extend([
        f'<meta property="og:title" content="{title}" />',
        f'<meta property="og:description" content="{desc}" />',
        f'<meta property="og:type" content="{esc(meta["og_type"])}" />',
        '<meta property="og:site_name" content="mzDesk" />',
        f'<meta property="og:image" content="{esc(OG_IMAGE)}" />',
        f'<meta property="og:image:width" content="{OG_IMAGE_WIDTH}" />',
        f'<meta property="og:image:height" content="{OG_IMAGE_HEIGHT}" />',
        '<meta name="twitter:card" content="summary_large_image" />',
        f'<meta name="twitter:title" content="{title}" />',
        f'<meta name="twitter:description" content="{desc}" />',
        f'<meta name="twitter:image" content="{esc(OG_IMAGE)}" />',
    ])
    for schema in meta["json_ld"]:
        tags.append(_json_ld_script(schema))
    return "\n    ".join(tags)


def render_spa_html(index_html: str, path: str) -> str:
    """Inject route-specific SEO head tags, JSON-LD, and crawler fallback HTML into index.html."""
    meta = _route_meta(path)
    head_block = _build_head_tags(meta)

    def replace_head(m: re.Match[str]) -> str:
        open_tag, body, close_tag = m.group(1), m.group(2), m.group(3)
        cleaned = body
        for pat in _STRIP_HEAD_PATTERNS:
            cleaned = pat.sub("", cleaned)
        return f"{open_tag}{cleaned.rstrip()}\n    {head_block}\n  {close_tag}"

    rendered = _HEAD_RE.sub(replace_head, index_html, count=1)
    if meta["fallback"]:
        fallback_block = f'<div id="root"><div class="seo-fallback">{meta["fallback"]}</div></div>'
        rendered = _ROOT_DIV_RE.sub(lambda _: fallback_block, rendered, count=1)
    return rendered
