"""Opt-in non-commercial setup for WHO International Pharmacopoeia (Ph.Int. 13th ed., 2025).

Usage (requires explicit non-commercial confirmation under CC BY-NC-SA 3.0 IGO):

    python -m mzdesk.methods.phint_setup --accept-non-commercial-license

Downloads live monograph JSON/JS files politely from ``https://digicollections.net/phint/``,
parses LC / GC operating conditions, resolves monograph compounds via CAS / INN against
PubChem PUG REST (cached locally in ``resolve_cache.json``), and builds the local index
(``phint_index.npz`` + ``phint_methods.json`` + ``ATTRIBUTION.md`` + ``LICENSE.txt``)
inside ``~/.mzdesk/data/methods/phint/`` (overridable via ``MZDESK_PHINT_DIR``).

WHO Ph.Int. data is NEVER bundled in mzDesk or committed to the repository.
"""
from __future__ import annotations

import argparse
import html as html_mod
import json
import os
import re
import shutil
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import date
from html.parser import HTMLParser
from pathlib import Path

from mzdesk.methods import compound_index as ci
from mzdesk.methods import phint

USER_AGENT = "mzDesk-phint-setup/1.0 (non-commercial research; https://github.com/mzDesk)"
PUG_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PUBCHEM_PROPS = "Title,SMILES,ConnectivitySMILES,InChIKey"
PUBCHEM_MIN_INTERVAL = 0.25          # <= 4 req/s
WHO_MIN_INTERVAL = 0.08              # polite pacing across worker pool (~12 req/s max)

TARGET_PREFIXES = ("6.1.", "6.2.2.", "6.3.2.", "10.5.")

NUM = r"(\d+(?:\.\d+)?)"

# ---------------------------------------------------------------- license gate
LICENSE_BANNER = (
    "WHO International Pharmacopoeia (Ph.Int., 13th ed., 2025)\n"
    "  Citation : The International Pharmacopoeia [electronic resource] - 13th ed.\n"
    "             Geneva: World Health Organization; 2025. https://doi.org/10.2471/B09310.\n"
    "  Licence  : CC BY-NC-SA 3.0 IGO (NON-COMMERCIAL USE ONLY)\n"
    "             https://creativecommons.org/licenses/by-nc-sa/3.0/igo/\n"
    "  Licensing: https://www.who.int/about/licensing\n"
    "\n"
    "Commercial use is NOT permitted under CC BY-NC-SA 3.0 IGO without prior written\n"
    "permission from the World Health Organization.\n"
)


def confirm_non_commercial_license(accepted: bool) -> None:
    """Require explicit non-commercial confirmation before downloading any WHO Ph.Int. data."""
    if accepted:
        return
    if sys.stdin.isatty():
        print(LICENSE_BANNER, flush=True)
        try:
            ans = input("Do you confirm that your use is non-commercial under CC BY-NC-SA 3.0 IGO? [y/N]: ")
        except EOFError:
            ans = ""
        if ans.strip().lower() in ("y", "yes"):
            return
        raise SystemExit(
            "Aborted: WHO International Pharmacopoeia is licensed under CC BY-NC-SA 3.0 IGO "
            "(non-commercial use only). See https://www.who.int/about/licensing for commercial permissions."
        )
    raise SystemExit(
        "Refused: WHO International Pharmacopoeia is licensed under CC BY-NC-SA 3.0 IGO "
        "(non-commercial use only; see https://www.who.int/about/licensing).\n"
        f"Re-run with --accept-non-commercial-license to confirm non-commercial use:\n"
        f"  {phint.SETUP_COMMAND}"
    )


# ---------------------------------------------------------------- polite HTTP
class _RateLimiter:
    def __init__(self, min_interval: float):
        self._min = min_interval
        self._lock = threading.Lock()
        self._last = 0.0

    def wait(self) -> None:
        with self._lock:
            now = time.monotonic()
            gap = self._min - (now - self._last)
            if gap > 0:
                time.sleep(gap)
            self._last = time.monotonic()


def _http_get_text(url: str, *, limiter: _RateLimiter | None = None, timeout: int = 30, retries: int = 4) -> tuple[str, str]:
    """GET URL -> (final_url, decoded text). Retries transient HTTP/network failures with backoff."""
    last_err: Exception | None = None
    for attempt in range(retries):
        if limiter is not None:
            limiter.wait()
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read().decode("utf-8-sig", "replace")
                return resp.geturl(), raw
        except urllib.error.HTTPError as exc:
            last_err = exc
            if exc.code in (400, 404):
                raise
            if exc.code in (429, 500, 502, 503, 504):
                time.sleep(min(15.0, 1.5 * (2 ** attempt)))
                continue
            raise
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_err = exc
            time.sleep(min(15.0, 1.5 * (2 ** attempt)))
    raise RuntimeError(f"Failed to fetch {url}: {last_err}")


def strip_amd_json(raw: str) -> dict:
    """Strip RequireJS/AMD define(...) wrapper from WHO Ph.Int. .js files and parse JSON."""
    text = raw.lstrip("\ufeff").strip()
    m = re.match(r"^define\s*\(\s*(\{.*\})\s*\)\s*;?\s*$", text, re.S)
    if m:
        return json.loads(m.group(1))
    start = text.find("{")
    end = text.rfind("}")
    if start != -1 and end > start:
        return json.loads(text[start:end + 1])
    raise ValueError("Could not locate JSON object inside AMD define(...) wrapper.")


def detect_edition(base_url: str = phint.BASE_URL) -> str:
    """Dynamically read the active Ph.Int. edition path (e.g. '202502') from digicollections.net/phint/."""
    final_url, body = _http_get_text(base_url)
    m_url = re.search(r"/phint/(\d{6})/", final_url)
    if m_url:
        return m_url.group(1)
    # Strip JS comments before locating window.location redirect
    no_comments = re.sub(r"/\*.*?\*/", "", body, flags=re.S)
    no_comments = re.sub(r"//[^\n]*", "", no_comments)
    m_loc = re.search(r"""window\.location(?:\.href)?\s*=\s*['"]([^'"]+)['"]""", no_comments)
    if m_loc:
        target = m_loc.group(1).strip().lstrip("/")
        m_ed = re.match(r"(\d{6})(?:/|$)", target)
        if m_ed:
            return m_ed.group(1)
    m_any = re.search(r"""['"](\d{6})/index\.html['"]""", body)
    if m_any:
        return m_any.group(1)
    raise RuntimeError(f"Could not detect WHO Ph.Int. edition path from {base_url}")


def _edition_label_from_title(title: str) -> str:
    ordinals = {
        "tenth": "10th ed.", "eleventh": "11th ed.", "twelfth": "12th ed.",
        "thirteenth": "13th ed.", "fourteenth": "14th ed.", "fifteenth": "15th ed.",
    }
    low = (title or "").lower()
    for word, lbl in ordinals.items():
        if word in low:
            return lbl
    m = re.search(r"(\d+)(?:st|nd|rd|th)\s+edition", low)
    if m:
        n = m.group(1)
        suf = "th" if 11 <= int(n) % 100 <= 13 else {1: "st", 2: "nd", 3: "rd"}.get(int(n) % 10, "th")
        return f"{n}{suf} ed."
    return phint.DEFAULT_EDITION_LABEL


def collect_monographs(toc: dict) -> list[dict]:
    """Walk b.toc.js and collect all leaf entries under 6.1.*, 6.2.2.*, 6.3.2.*, 10.5.*."""
    out: list[dict] = []

    def walk(node: dict) -> None:
        sid = str(node.get("id") or "")
        children = node.get("c") or []
        if not children:
            for pref in TARGET_PREFIXES:
                if sid.startswith(pref):
                    out.append({"id": sid, "title_html": str(node.get("t") or ""), "group": pref.rstrip(".")})
                    break
            return
        for ch in children:
            if isinstance(ch, dict):
                walk(ch)

    walk(toc)
    return out


def fetch_toc_and_monographs(
    edition: str,
    raw_dir: Path,
    *,
    fetch_workers: int = 4,
    redownload: bool = False,
    log=print,
) -> tuple[dict, list[dict], dict[str, dict]]:
    """Fetch b.toc.js and all target b.<id>.js files, caching raw JSON locally inside raw_dir."""
    ed_dir = raw_dir / edition
    ed_dir.mkdir(parents=True, exist_ok=True)
    limiter = _RateLimiter(WHO_MIN_INTERVAL)

    toc_path = ed_dir / "b.toc.json"
    if toc_path.is_file() and not redownload:
        toc = json.loads(toc_path.read_text(encoding="utf-8"))
    else:
        toc_url = f"{phint.BASE_URL}{edition}/data/b/b.toc.js"
        _, raw_toc = _http_get_text(toc_url, limiter=limiter)
        toc = strip_amd_json(raw_toc)
        tmp = toc_path.with_suffix(".json.part")
        tmp.write_text(json.dumps(toc, ensure_ascii=False), encoding="utf-8")
        os.replace(tmp, toc_path)

    items = collect_monographs(toc)
    log(f"TOC ({edition}): {len(items)} target monographs across 6.1, 6.2.2, 6.3.2, 10.5")

    docs: dict[str, dict] = {}
    to_fetch: list[dict] = []
    for item in items:
        p = ed_dir / f"b.{item['id']}.json"
        if p.is_file() and not redownload:
            try:
                docs[item["id"]] = json.loads(p.read_text(encoding="utf-8"))
                continue
            except ValueError:
                pass
        to_fetch.append(item)

    if to_fetch:
        log(f"Downloading {phint.BASE_URL}{edition}/ ({len(to_fetch)} monograph files)")
        done = 0
        failed: list[str] = []

        def _fetch_one(item: dict) -> tuple[str, dict | None]:
            sid = item["id"]
            url = f"{phint.BASE_URL}{edition}/data/b/b.{sid}.js"
            try:
                _, raw = _http_get_text(url, limiter=limiter)
                doc = strip_amd_json(raw)
                p = ed_dir / f"b.{sid}.json"
                tmp = p.with_suffix(".json.part")
                tmp.write_text(json.dumps(doc, ensure_ascii=False), encoding="utf-8")
                os.replace(tmp, p)
                return sid, doc
            except Exception as exc:  # noqa: BLE001
                log(f"  warning: failed to fetch {sid}: {exc}")
                return sid, None

        workers = max(1, min(int(fetch_workers), 6))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futs = [pool.submit(_fetch_one, it) for it in to_fetch]
            for fut in as_completed(futs):
                sid, doc = fut.result()
                done += 1
                if doc is not None:
                    docs[sid] = doc
                else:
                    failed.append(sid)
                if done % 100 == 0 or done == len(to_fetch):
                    log(f"  fetched {done}/{len(to_fetch)} monographs")
        if failed:
            log(f"  warning: {len(failed)} monographs could not be downloaded: {', '.join(failed[:10])}")
    else:
        log(f"Using {len(docs)} cached monograph files from {ed_dir}")

    return toc, items, docs


# ---------------------------------------------------------------- HTML block parser
class _HtmlBlockParser(HTMLParser):
    """Parse WHO Ph.Int. monograph HTML into semantic blocks (paragraphs, list items, tables)."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.blocks: list[dict] = []
        self._in_table = 0
        self._table_rows: list[list[str]] = []
        self._cur_row: list[str] | None = None
        self._cur_cell: list[str] | None = None
        self._cur_p: list[tuple[str, bool]] | None = None  # [(text, is_bold)]
        self._bold_depth = 0
        self._ol_stack: list[tuple[str, int]] = []          # [(ol_style, counter)]
        self._ul_depth = 0
        self._bq_depth = 0
        self._li_stack: list[dict] = []                     # active list item context
        self._heading_depth = 0

    def _flush_p(self) -> None:
        if self._cur_p is None:
            return
        chunks = self._cur_p
        self._cur_p = None
        full = _clean_ws("".join(t for t, _ in chunks))
        if not full:
            return
        # Leading bold prefix (ignoring leading whitespace/punctuation)
        lead_parts: list[str] = []
        seen_text = False
        all_bold = True
        for txt, is_b in chunks:
            if not txt.strip():
                if seen_text and is_b:
                    lead_parts.append(" ")
                continue
            if not seen_text:
                seen_text = True
                if is_b:
                    lead_parts.append(txt)
                else:
                    all_bold = False
                    break
            else:
                if is_b and all_bold:
                    lead_parts.append(txt)
                else:
                    all_bold = False
        lead_bold = _clean_ws("".join(lead_parts))
        if not all_bold:
            # Re-compute pure leading bold span up to first non-bold text
            lb: list[str] = []
            for txt, is_b in chunks:
                if not txt.strip():
                    if lb:
                        lb.append(" ")
                    continue
                if is_b:
                    lb.append(txt)
                else:
                    break
            lead_bold = _clean_ws("".join(lb))
        li_ctx = self._li_stack[-1] if self._li_stack else None
        self.blocks.append({
            "kind": "p",
            "text": full,
            "lead_bold": lead_bold,
            "all_bold": all_bold or self._heading_depth > 0,
            "in_ul": self._ul_depth > 0,
            "in_ol": bool(self._ol_stack),
            "ol_type": li_ctx["ol_type"] if li_ctx else None,
            "ol_idx": li_ctx["ol_idx"] if li_ctx else None,
            "in_bq": self._bq_depth > 0,
        })

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        t = tag.lower()
        ad = {k.lower(): (v or "") for k, v in attrs}
        if t == "table":
            self._flush_p()
            self._in_table += 1
            if self._in_table == 1:
                self._table_rows = []
            return
        if self._in_table:
            if t == "tr":
                self._cur_row = []
            elif t in ("td", "th"):
                self._cur_cell = []
            elif t in ("br", "p") and self._cur_cell is not None and self._cur_cell:
                self._cur_cell.append(" ")
            return

        if t in ("strong", "b"):
            self._bold_depth += 1
        elif t in ("h1", "h2", "h3", "h4", "h5", "h6"):
            self._flush_p()
            self._heading_depth += 1
            self._cur_p = []
        elif t == "ol":
            self._flush_p()
            style = ad.get("style", "") + " " + ad.get("type", "")
            ol_type = "alpha" if ("upper-alpha" in style.lower() or ad.get("type") == "A") else "num"
            self._ol_stack.append((ol_type, 0))
        elif t == "ul":
            self._flush_p()
            self._ul_depth += 1
        elif t == "blockquote":
            self._flush_p()
            self._bq_depth += 1
        elif t == "li":
            self._flush_p()
            ol_type = None
            ol_idx = None
            if self._ol_stack:
                ot, cnt = self._ol_stack[-1]
                cnt += 1
                self._ol_stack[-1] = (ot, cnt)
                ol_type, ol_idx = ot, cnt
            self._li_stack.append({"ol_type": ol_type, "ol_idx": ol_idx})
            self._cur_p = []
        elif t == "p":
            self._flush_p()
            self._cur_p = []
        elif t == "br":
            if self._cur_p is not None:
                self._cur_p.append((" ", self._bold_depth > 0))

    def handle_endtag(self, tag: str) -> None:
        t = tag.lower()
        if t == "table" and self._in_table:
            self._in_table -= 1
            if self._in_table == 0 and self._table_rows:
                self.blocks.append({"kind": "table", "rows": self._table_rows})
                self._table_rows = []
            return
        if self._in_table:
            if t in ("td", "th") and self._cur_cell is not None:
                if self._cur_row is not None:
                    self._cur_row.append(_clean_ws("".join(self._cur_cell)))
                self._cur_cell = None
            elif t == "tr" and self._cur_row is not None:
                if any(c for c in self._cur_row):
                    self._table_rows.append(self._cur_row)
                self._cur_row = None
            return

        if t in ("strong", "b"):
            self._bold_depth = max(0, self._bold_depth - 1)
        elif t in ("h1", "h2", "h3", "h4", "h5", "h6"):
            self._flush_p()
            self._heading_depth = max(0, self._heading_depth - 1)
        elif t == "p":
            self._flush_p()
        elif t == "li":
            self._flush_p()
            if self._li_stack:
                self._li_stack.pop()
        elif t == "ol":
            self._flush_p()
            if self._ol_stack:
                self._ol_stack.pop()
        elif t == "ul":
            self._flush_p()
            self._ul_depth = max(0, self._ul_depth - 1)
        elif t == "blockquote":
            self._flush_p()
            self._bq_depth = max(0, self._bq_depth - 1)

    def handle_data(self, data: str) -> None:
        if not data:
            return
        if self._in_table:
            if self._cur_cell is not None:
                self._cur_cell.append(data)
            return
        if self._cur_p is None:
            if data.strip():
                self._cur_p = [(data, self._bold_depth > 0)]
        else:
            self._cur_p.append((data, self._bold_depth > 0))


def _clean_ws(s: str) -> str:
    s = html_mod.unescape(s or "")
    s = s.replace("\u00a0", " ").replace("\u200b", "")
    return re.sub(r"\s+", " ", s).strip()


def strip_html(s: str) -> str:
    return _clean_ws(re.sub(r"<[^>]+>", "", s or ""))


def parse_html_blocks(body_html: str) -> list[dict]:
    p = _HtmlBlockParser()
    p.feed(body_html or "")
    p._flush_p()
    return p.blocks


# ---------------------------------------------------------------- monograph title & CAS extraction
_LATIN_HINT_RE = re.compile(
    r"\b(?:acidum|compressi|capsulae|injectio|solutio|suspensio|pulvis|unguentum|cremor|guttae|infusio|"
    r"suppositoria|dispersio|natricum|kalicum|calcicum|magnesicum|hydrochloridum|hydrobromidum|sulfas|phosphas|"
    r"acetas|citras|tartras|maleas|fumaras|mesilas|nitras|bromidum|chloridum|iodidum|monohydricum|"
    r"dihydricum|trihydricum|anhydricum|peroralum|intraveno|ad\s+injectionem|dispersibili|gummi|oleum|"
    r"aethanolum|aqua|alcoholum|et)\b|[a-z]+(?:um|ii|is|as|ae|us)\b",
    re.I,
)


def clean_monograph_title(title_html: str) -> str:
    """'Dolutegravir sodium (Dolutegravirum natricum)' -> 'Dolutegravir sodium'."""
    t = strip_html(title_html)
    # Strip balanced trailing parenthetical Latin pharmacopoeial title (may contain nested '(18F)')
    if t.endswith(")"):
        depth = 0
        start = -1
        for i in range(len(t) - 1, -1, -1):
            if t[i] == ")":
                depth += 1
            elif t[i] == "(":
                depth -= 1
                if depth == 0:
                    start = i
                    break
        if start > 2:
            inside = t[start + 1:-1].strip()
            prefix = t[:start].strip()
            # Keep non-Latin clarifications like '(MeNP)' or '(18F)' or '(RS001)'
            if inside and len(inside) >= 5 and _LATIN_HINT_RE.search(inside) and not re.fullmatch(r"[A-Z0-9\-]+", inside):
                t = prefix
    return re.sub(r"\s+", " ", t).strip(" .")


def cas_ok(s: str) -> bool:
    m = re.fullmatch(r"(\d{2,7})-(\d{2})-(\d)", (s or "").strip())
    if not m:
        return False
    digits = (m.group(1) + m.group(2))[::-1]
    return sum((i + 1) * int(d) for i, d in enumerate(digits)) % 10 == int(m.group(3))


def extract_monograph_metadata(blocks: list[dict], title_html: str) -> dict:
    """Extract clean title, CAS numbers, other names, and definition text from monograph header blocks."""
    title = clean_monograph_title(title_html)
    cas_list: list[str] = []
    other_names: list[str] = []
    definition = ""
    chemical_name = ""

    for b in blocks[:25]:
        if b["kind"] != "p":
            continue
        txt = b["text"]
        lb = (b["lead_bold"] or "").lower().strip(" .:")
        if lb in ("requirements", "identity tests", "assay", "related substances"):
            if lb != "requirements":
                break
        if "cas" in txt.lower() or lb.startswith("cas"):
            for m in re.finditer(r"\b(\d{2,7}-\d{2}-\d)\b", txt):
                if cas_ok(m.group(1)) and m.group(1) not in cas_list:
                    cas_list.append(m.group(1))
        if lb.startswith("other name"):
            rest = re.sub(r"^other\s+names?\.?\s*:?\s*", "", txt, flags=re.I).strip(" .;")
            for part in re.split(r"[;,]", rest):
                p = part.strip(" .")
                if p and len(p) > 2:
                    other_names.append(p)
        elif lb.startswith("chemical name"):
            chemical_name = re.sub(r"^chemical\s+names?\.?\s*:?\s*", "", txt, flags=re.I).strip()
        elif lb.startswith("definition"):
            definition = txt

    return {
        "title": title,
        "cas": cas_list,
        "other_names": other_names,
        "chemical_name": chemical_name,
        "definition": definition,
    }


# ---------------------------------------------------------------- section & chromatography parsing
_META_HEADINGS = {
    "molecular formula", "relative molecular mass", "graphic formula", "chemical name", "chemical names",
    "cas registry number", "cas registry numbers", "other name", "other names", "description", "solubility",
    "category", "storage", "additional information", "labelling", "labeling", "requirements", "definition",
    "manufacture", "impurities", "impureties", "references", "reference", "bibliography",
    "introduction", "introduction and scope", "background", "general", "packaging and storage",
    "stability information", "action and use", "expiry date", "warning", "caution",
}

_NON_SECTION_BOLD_RE = re.compile(
    r"^(?:mobile\s+phase|solution|diluent|buffer|note|notes|table|figure|system\s+suitability|"
    r"chromatographic\s+conditions?|operating\s+conditions?|preparation\s+of|test\s+solution|"
    r"reference\s+solution|standard\s+solution|blank\s+solution|resolution\s+solution|"
    r"sensitivity\s+solution|acceptance\s+criteria|limits?|calculation|procedure|reagents?|"
    r"method\s+[a-z0-9]|test\s+[a-z0-9]|either\s+|for\s+solution|inject|use\s+|prepare\s+|"
    r"warning|caution|attention)\b",
    re.I,
)

_LC_CUE_RE = re.compile(
    r"\b(?:high-performance\s+liquid\s+chromatography|liquid\s+chromatography|ion\s+chromatography|"
    r"size-exclusion\s+chromatography|hplc|uhplc|uplc)\b",
    re.I,
)
_GC_CUE_RE = re.compile(
    r"\b(?:gas\s+chromatography|gas-liquid\s+chromatography|gc-fid|gc-ms|headspace\s+gas)\b",
    re.I,
)
_TLC_CUE_RE = re.compile(
    r"\b(?:thin-layer\s+chromatography|high-performance\s+thin-layer\s+chromatography|hptlc|paper\s+chromatography)\b",
    re.I,
)
_TLC_BODY_RE = re.compile(
    r"\bas\s+the\s+coating\s+substance\b|\bapply\s+separately\s+to\s+the\s+plate\b|\bchromatographic\s+chamber\b",
    re.I,
)
_XREF_RE = re.compile(
    r"(?:using|proceed|perform)\s+(?:the\s+)?(?:same\s+)?(?:chromatographic\s+)?(?:conditions?|procedure|method|system)"
    r"[^.;]{0,70}?\b(?:described|given|specified|detailed)\s+(?:above\s+|below\s+)?(?:under|in)\s+[\"'“”]?"
    r"([^\"'“”.;,]+?)(?=\s*\b(?:but|except|with|modifying|setting|changing|and\s+(?:a|an|using))\b|[\"'“”.;,]|$)",
    re.I,
)
_SEE_UNDER_RE = re.compile(
    r"\bsee\s+(?:the\s+)?(?:test|method|procedure)\s+(?:described|given)\s+(?:above\s+|below\s+)?under\s+[\"'“”]?"
    r"([^\"'“”.;,]+?)(?=\s*\b(?:but|except|with)\b|[\"'“”.;,]|$)",
    re.I,
)


def _is_section_heading(b: dict) -> tuple[bool, str]:
    """Return (is_heading, clean_heading_label) for a monograph top-level section paragraph."""
    if b["kind"] != "p":
        return False, ""
    if b["in_ul"] or b["in_ol"] or b["in_bq"]:
        return False, ""
    lb = (b["lead_bold"] or "").strip()
    if not lb:
        return False, ""
    # Strip trailing period/colon and embedded section numbers like '(.1.4)'
    head = lb.strip(" .:;–-")
    head_clean = re.sub(r"\s*\([^)]*\)\s*$", "", head).strip() if re.search(r"\(\s*\d+\.\d+", head) else head
    if not head_clean or len(head_clean) > 130:
        return False, ""
    low = head_clean.lower()
    if low in _META_HEADINGS:
        return True, "__META__:" + low
    if _NON_SECTION_BOLD_RE.match(head_clean):
        return False, ""
    # Bold text must start the paragraph (not a bold word midway through)
    if not b["text"].startswith(lb[:min(12, len(lb))]):
        return False, ""
    # Avoid sentences that are bolded notes
    if len(head_clean.split()) > 16 and not b["all_bold"]:
        return False, ""
    return True, head_clean


def segment_monograph_sections(blocks: list[dict], default_title: str) -> list[dict]:
    """Split a monograph's blocks into top-level test sections."""
    sections: list[dict] = []
    cur: dict | None = None
    in_meta = True

    for b in blocks:
        is_h, label = _is_section_heading(b)
        if is_h:
            if label.startswith("__META__:"):
                meta_name = label.split(":", 1)[1]
                if meta_name == "impurities":
                    # Stop at trailing Impurities glossary
                    cur = None
                    in_meta = True
                elif meta_name == "requirements":
                    in_meta = False
                    cur = None
                else:
                    in_meta = True
                    cur = None
                continue
            in_meta = False
            cur = {"heading": label, "blocks": [b]}
            sections.append(cur)
        else:
            if cur is not None:
                cur["blocks"].append(b)
            elif not in_meta or _LC_CUE_RE.search(b.get("text", "")) or _GC_CUE_RE.search(b.get("text", "")):
                # e.g. 10.5.3 goes straight from Chemical name into the HPLC-MS/MS procedure
                if cur is None and (_LC_CUE_RE.search(b.get("text", "")) or _GC_CUE_RE.search(b.get("text", ""))):
                    in_meta = False
                    cur = {"heading": default_title, "blocks": [b]}
                    sections.append(cur)
                elif cur is not None:
                    cur["blocks"].append(b)
    return sections


def _split_submethods(section: dict) -> list[dict]:
    """Split one section into individual chromatographic sub-methods (Method A/B, Procedure A1/A2, multi-LC/GC)."""
    heading = section["heading"]
    blocks = section["blocks"]

    # 1. Group by <ol> upper-alpha items when present (e.g. Assay Method A = HPLC, Method B = titration)
    has_ol_items = any(b["kind"] == "p" and b["in_ol"] and b["ol_idx"] is not None for b in blocks)
    chunks: list[tuple[str, list[dict]]] = []
    if has_ol_items:
        preamble: list[dict] = []
        by_ol: dict[int, list[dict]] = {}
        ol_order: list[int] = []
        last_ol: int | None = None
        for b in blocks:
            if b["kind"] == "p" and b["in_ol"] and b["ol_idx"] is not None:
                idx = b["ol_idx"]
                if idx not in by_ol:
                    by_ol[idx] = []
                    ol_order.append(idx)
                by_ol[idx].append(b)
                last_ol = idx
            elif b["kind"] == "table" and last_ol is not None:
                by_ol[last_ol].append(b)
            elif last_ol is None:
                preamble.append(b)
            else:
                # Blocks after the <ol> end
                by_ol[last_ol].append(b)
        for idx in ol_order:
            letter = chr(ord("A") + idx - 1) if 1 <= idx <= 26 else str(idx)
            chunks.append((f"Method {letter}", preamble + by_ol[idx]))
    else:
        # 2. Check for lettered letter-prefix paragraphs ("A. Carry out...", "B. Carry out...")
        letter_starts = [
            i for i, b in enumerate(blocks)
            if b["kind"] == "p" and re.match(r"^[A-F](?:\.\d)?\.?\s+(?:Carry\s+out|Perform|Proceed|See\s+the|Use\s+|Determine|The\s+|Suspend|Dissolve)", b["text"])
        ]
        if len(letter_starts) >= 2:
            pre = blocks[:letter_starts[0]]
            for k, start_i in enumerate(letter_starts):
                end_i = letter_starts[k + 1] if k + 1 < len(letter_starts) else len(blocks)
                m_lbl = re.match(r"^([A-F](?:\.\d)?)\b", blocks[start_i]["text"])
                sub = m_lbl.group(1) if m_lbl else str(k + 1)
                chunks.append((f"Method {sub}", pre + blocks[start_i:end_i]))
        else:
            chunks.append(("", blocks))

    # 3. Within each chunk, split multi-procedure paragraphs (e.g. Ibuprofen A1 / A2 or multiple "Carry out ... HPLC/GC")
    final_subs: list[dict] = []
    for sub_label, cblocks in chunks:
        # Check for "In procedure A1 ..." / "In procedure A2 ..."
        proc_starts = [
            i for i, b in enumerate(cblocks)
            if b["kind"] == "p" and re.match(r"^In\s+procedure\s+([A-Z]?\d+[a-z]?)\b", b["text"], re.I)
        ]
        if len(proc_starts) >= 2:
            pre = cblocks[:proc_starts[0]]
            for k, si in enumerate(proc_starts):
                ei = proc_starts[k + 1] if k + 1 < len(proc_starts) else len(cblocks)
                mp = re.match(r"^In\s+procedure\s+([A-Z]?\d+[a-z]?)\b", cblocks[si]["text"], re.I)
                pname = mp.group(1) if mp else str(k + 1)
                final_subs.append({"heading": heading, "sub_label": pname, "blocks": pre + cblocks[si:ei]})
            continue

        # Check for multiple distinct "Carry out the test as described under ... (High-performance liquid|Liquid|Gas) chromatography"
        carry_starts = [
            i for i, b in enumerate(cblocks)
            if b["kind"] == "p"
            and re.search(r"carry\s+out\s+the\s+(?:test|assay|determination|examination)\s+as\s+described\s+under", b["text"], re.I)
            and (_LC_CUE_RE.search(b["text"]) or _GC_CUE_RE.search(b["text"]))
        ]
        if len(carry_starts) >= 2:
            # Include any preceding bold sub-heading paragraph right before each carry_start
            adj_starts = []
            for si in carry_starts:
                if si > 0 and cblocks[si - 1]["kind"] == "p" and cblocks[si - 1]["all_bold"] and len(cblocks[si - 1]["text"]) < 100:
                    adj_starts.append(si - 1)
                else:
                    adj_starts.append(si)
            for k, si in enumerate(adj_starts):
                ei = adj_starts[k + 1] if k + 1 < len(adj_starts) else len(cblocks)
                seg_blocks = cblocks[si:ei]
                # Try to derive a meaningful sub-label (e.g. from bold subheading or "For <drug>" or Method 1/2)
                derived = sub_label
                if seg_blocks and seg_blocks[0]["kind"] == "p" and seg_blocks[0]["all_bold"] and seg_blocks[0]["text"].lower() != heading.lower():
                    derived = seg_blocks[0]["text"].strip(" .:")
                elif not derived:
                    derived = f"Method {k + 1}"
                final_subs.append({"heading": heading, "sub_label": derived, "blocks": seg_blocks})
            continue

        # Also check for sub-methods labeled "E.1 ...", "E.2 ..." inside one <li> (like Dolutegravir Identity test E)
        dot_starts = [
            i for i, b in enumerate(cblocks)
            if b["kind"] == "p" and re.match(r"^[A-F]\.\d+\s+", b["text"])
        ]
        if len(dot_starts) >= 2:
            for k, si in enumerate(dot_starts):
                ei = dot_starts[k + 1] if k + 1 < len(dot_starts) else len(cblocks)
                m = re.match(r"^([A-F]\.\d+)\s+", cblocks[si]["text"])
                final_subs.append({"heading": heading, "sub_label": m.group(1) if m else sub_label, "blocks": cblocks[si:ei]})
            continue

        final_subs.append({"heading": heading, "sub_label": sub_label, "blocks": cblocks})

    return final_subs


def _fnum(s: str) -> int | float:
    v = float(s)
    return int(v) if v.is_integer() else v


# ---------------------------------------------------------------- packing, column, mobile phase, detector extractors
_LC_PACKING_RULES = [
    # C18-PFP MUST come before C18 and PFP
    (r"(?:octadecyl\w*.*pentafluorophenyl|pentafluorophenyl.*octadecyl\w*|c18[- /]*pfp)", "C18-PFP"),
    # Chiral phases before silica
    (r"cellulose|amylose|cyclodextrin|chiral|optical\s+resolution|enantiomer|albumin|glycoprotein|ovomucoid|teicoplanin|vancomycin|crown\s+ether|dinitrobenzoyl", "Chiral"),
    # Reversed-phase C18 / C8 / C4 / C1 / PFP / Phenyl / CN / NH2 / Diol
    (r"octadecylsilyl|octadecasilyl|octadecyl|\bods\b|\bc18\b", "C18"),
    (r"octylsilyl|octasilyl|\bc8\b|octyl\s+(?:groups?|silica)", "C8"),
    (r"pentafluorophenyl|\bpfp\b", "PFP"),
    (r"phenylhexyl|phenylsilyl|diphenyl|phenyl\s+groups?|bonded\s+phenyl|phenyl[- ]modified|phenyl\s+silica", "Phenyl"),
    (r"cyanopropylsilyl|cyanopropyl|cyanosilyl|nitrile\s+groups?|cyano\s+groups?", "CN"),
    (r"aminopropylsilyl|aminopropyl|aminosilyl|amino\s+groups?", "NH2"),
    (r"butylsilyl|\bc4\b", "C4"),
    (r"hexylsilyl|\bc6\b", "C6"),
    (r"trimethylsilyl|methylsilyl|\bc1\b", "C1"),
    (r"\bdiol\b|dihydroxypropyl", "Diol"),
    # Ion-exchange
    (r"anion[- ]exchange|cation[- ]exchange|ion[- ]exchange|strongly\s+basic|weakly\s+basic|strongly\s+acidic|weakly\s+acidic|quaternary\s+ammonium|sulfonic\s+acid|sulfopropyl|diethylaminoethyl|carboxymethyl|resin\s+for\s+chromatography", "IEX"),
    # Polymer-RP
    (r"styrene[- ]divinylbenzene|polystyrene|divinylbenzene|polymethacrylate|polymeric\s+(?:reversed|rp|stationary)|vinyl\s+alcohol\s+copolymer", "Polymer-RP"),
    # Size exclusion
    (r"size[- ]exclusion|gel\s+filtration|dextran|agarose", "SEC"),
    # HILIC / bare silica
    (r"\bhilic\b|zwitterionic|amide[- ]bonded|silica\s+gel", "Silica/HILIC"),
]

_GC_PACKING_RULES = [
    (r"macrogol|polyethylene\s*glycol|\bpeg\b|carbowax|wax\b", "PEG"),
    (r"(?<!\d)6\s*%\s*cyanopropyl\s*phenyl", "6% cyanopropylphenyl"),
    (r"cyano(?:propyl|ethyl)", "cyanopropyl-silicone"),
    (r"(?<!\d)5\s*%\s*(?:di)?phenyl", "5% phenyl"),
    (r"(?<!\d)35\s*%\s*(?:di)?phenyl", "35% phenyl"),
    (r"(?<!\d)50\s*%\s*(?:di)?phenyl", "50% phenyl"),
    (r"poly\s*\(?\s*dimethyl\s*\)?\s*\(?\s*diphenyl\s*\)?\s*siloxane|phenyl[- ]?methyl|methylphenyl", "phenyl-methylpolysiloxane"),
    (r"poly\s*\(?\s*dimethyl\s*\)?\s*siloxane|dimethylpolysiloxane|dimethyl\s*silicone|methyl\s*silicone|methylpolysiloxane|polydimethylsiloxane|methylsilicone", "dimethylpolysiloxane"),
    (r"ethylvinyl[- ]?benzene[- ]?divinylbenzene|divinylbenzene|porapak|chromosorb|tenax|porous\s+polymer", "porous polymer"),
    (r"molecular\s+sieve", "molecular sieve"),
    (r"silica\s+gel", "silica gel"),
    (r"squalane|apiezon|silanized\s+kieselguhr|diatomaceous", "packed"),
]

# Non-period-breaking sentence segment (allows decimal points like 1.8, 4.6, 0.32 and WHO typos like "R. 0.2 g")
_SENT = r"(?:[^.]|\.(?=\d)|(?<=\bR)\.(?=\s+\d))*"


def _extract_column(cond_text: str, is_gc: bool) -> dict:
    """Extract packing class, column ID (mm), length (mm), particle/film (µm), column temp (°C or program)."""
    out: dict = {
        "packing_class": None,
        "column_style": None,
        "column_id_mm": None,
        "column_length_mm": None,
        "particle_or_film_um": None,
        "column_temp_c": None,
    }
    # Isolate the column description sentence(s) without stopping on decimal points (4.6, 1.8, 0.32, 1.0)
    col_span = cond_text
    m_col = re.search(
        r"(?:using\s+|use\s+)?(?:a\s+|two\s+)?(?:stainless[- ]steel|fused[- ]silica|capillary|glass|quartz|polyetheretherketone|peek|steel|chromatographic)?\s*"
        r"(?:capillary\s+)?(?:glass\s+|quartz\s+|fused[- ]silica\s+)?column\b" + _SENT + r"\.(?:\s*(?:The\s+column|It\s+is|Packed|Coated|Maintain)" + _SENT + r"\.)?",
        cond_text,
        re.I,
    )
    if m_col:
        col_span = m_col.group(0)
    col_low = col_span.lower()
    full_low = cond_text.lower()

    if is_gc:
        if "capillary" in col_low or "fused" in col_low or "quartz" in col_low:
            out["column_style"] = "capillary"
        elif "glass" in col_low or "packed" in col_low or "stainless" in col_low:
            out["column_style"] = "packed"

    # Packing class
    rules = _GC_PACKING_RULES if is_gc else _LC_PACKING_RULES
    for pat, cls in rules:
        if re.search(pat, col_low):
            out["packing_class"] = cls
            break
    if not out["packing_class"] and col_low != full_low:
        for pat, cls in rules:
            if re.search(pat, full_low):
                out["packing_class"] = cls
                break

    # Dimensions: pattern 1: "(25 cm x 4.6 mm)" or "(4.6 mm × 15 cm)" or "(30 m × 0.53 mm)"
    unit_to_mm = {"mm": 1.0, "cm": 10.0, "m": 1000.0, "meter": 1000.0, "meters": 1000.0, "metre": 1000.0, "metres": 1000.0}
    m_dim = re.search(
        NUM + r"\s*(mm|cm|m)\s*(?:×|x|by)\s*" + NUM + r"\s*(mm|cm|m)\b",
        col_span,
        re.I,
    )
    if not m_dim:
        m_dim = re.search(
            NUM + r"\s*(mm|cm|m)\s*(?:×|x|by)\s*" + NUM + r"\s*(mm|cm|m)\b",
            cond_text,
            re.I,
        )
    if m_dim:
        v1 = float(m_dim.group(1)) * unit_to_mm[m_dim.group(2).lower()]
        v2 = float(m_dim.group(3)) * unit_to_mm[m_dim.group(4).lower()]
        out["column_id_mm"] = _fnum(f"{min(v1, v2):g}")
        out["column_length_mm"] = _fnum(f"{max(v1, v2):g}")
    else:
        # Pattern 2: "1.8 m long and 3.0 mm in internal diameter" or "50 meters long, 0.32 mm in internal diameter"
        m_len = (
            re.search(NUM + r"\s*(mm|cm|meters?|metres?|m)\s*(?:long|in\s+length)", col_span, re.I)
            or re.search(r"length\s*(?:of|:)?\s*(?:about\s*)?" + NUM + r"\s*(mm|cm|meters?|metres?|m)\b", col_span, re.I)
        )
        m_id = (
            re.search(NUM + r"\s*mm\s*(?:in\s*)?(?:internal|inside|inner)?\s*diam", col_span, re.I)
            or re.search(r"(?:internal|inside|inner)\s*diameter\s*(?:of|:)?\s*(?:about\s*)?" + NUM + r"\s*mm\b", col_span, re.I)
        )
        if m_len:
            out["column_length_mm"] = _fnum(f"{float(m_len.group(1)) * unit_to_mm[m_len.group(2).lower()]:g}")
        if m_id:
            out["column_id_mm"] = _fnum(m_id.group(1))

    # Particle size or GC film thickness (STRICTLY from col_span to avoid 0.45 µm syringe filters!)
    m_um = (
        re.search(r"\(\s*(?:film\s+thickness\s+of\s+)?(?:about\s*)?" + NUM + r"(?:\s*(?:to|–|-)\s*" + NUM + r")?\s*[µμu]m\s*\)", col_span, re.I)
        or re.search(r"(?:particle\s+(?:size|diameter)|film\s+thickness|thickness|layer)\s*(?:of|:)?\s*(?:about\s*)?" + NUM + r"\s*[µμu]m", col_span, re.I)
        or re.search(NUM + r"\s*[µμu]m\s*(?:particles?|particle\s+size|film|thick|layer|silica|end-?capped)", col_span, re.I)
    )
    if m_um:
        val = float(m_um.group(1))
        if 0.05 <= val <= 50.0:
            out["particle_or_film_um"] = _fnum(f"{val:g}")

    # Column temperature (or GC oven temperature programme, allowing a period between hold and ramp sentences)
    if is_gc:
        m_prog = re.search(
            r"(?:column|oven)[^;]{0,80}?(?:at|from)\s+" + NUM + r"\s*°\s*C.{0,180}?(?:increase|raise|ramp|programmed|heating).{0,100}?\bto\s+" + NUM + r"\s*°\s*C",
            cond_text,
            re.I,
        )
        if m_prog:
            t1, t2 = _fnum(m_prog.group(1)), _fnum(m_prog.group(2))
            tail = cond_text[m_prog.end():m_prog.end() + 180]
            m_more = re.search(r"(?:increase|raise|then).{0,90}?\bto\s+" + NUM + r"\s*°\s*C", tail, re.I)
            if m_more:
                t2 = _fnum(m_more.group(1))
            out["column_temp_c"] = f"{t1}→{t2} °C"
        elif re.search(r"temperature\s+program", cond_text, re.I):
            out["column_temp_c"] = "temperature programme"

    if out["column_temp_c"] is None:
        m_temp = (
            re.search(r"maintain\s+(?:the\s+)?(?:temperature\s+of\s+the\s+)?column\s+(?:temperature\s+)?at\s+(?:a\s+temperature\s+of\s+)?(?:about\s*)?" + NUM + r"(?:\s*±\s*\d+(?:\.\d+)?)?\s*°\s*C", cond_text, re.I)
            or re.search(r"column\s+(?:is\s+)?maintained\s+at\s+(?:about\s*)?" + NUM + r"(?:\s*±\s*\d+(?:\.\d+)?)?\s*°\s*C", cond_text, re.I)
            or re.search(r"column\s+(?:oven\s+)?temperature\s*(?:of|:)?\s*(?:about\s*)?" + NUM + r"(?:\s*±\s*\d+(?:\.\d+)?)?\s*°\s*C", cond_text, re.I)
            or (re.search(r"maintained\s+at\s+(?:about\s*)?" + NUM + r"(?:\s*±\s*\d+(?:\.\d+)?)?\s*°\s*C", col_span, re.I) if m_col else None)
        )
        if m_temp:
            tval = float(m_temp.group(1))
            if 5 <= tval <= 450:
                out["column_temp_c"] = _fnum(f"{tval:g}")
        elif re.search(r"column[^.]{0,50}\b(?:ambient|room)\s+temperature", cond_text, re.I):
            out["column_temp_c"] = "ambient"

    return out


def _compact_reagent(text: str) -> str:
    """Turn verbose WHO reagent prose into compact chromatographic notation."""
    s = _clean_ws(text).strip(" .;:,")
    # Strip trailing preparation clause if already concise before it
    s = re.sub(r"\bfor\s+chromatography\b", "", s, flags=re.I)
    s = re.sub(r"\bgradient\s+grade\b", "", s, flags=re.I)
    s = re.sub(r"\(\s*~\s*[\d.]+\s*g/[lL]\s*\)\s*TS\d*", "", s)
    s = re.sub(r"\(\s*[\d.]+\s*mol/[lL]\s*\)\s*VS", lambda m: m.group(0).replace("VS", "").strip(), s)
    # Standard solvent abbreviations
    replacements = [
        (r"\bacetonitrile\s+R\d?\b|\bacetonitrile\b", "ACN"),
        (r"\bmethanol\s+R\d?\b|\bmethanol\b", "MeOH"),
        (r"\btetrahydrofuran\s+R\d?\b|\btetrahydrofuran\b", "THF"),
        (r"\b2-propanol\s+R\d?\b|\bisopropanol\s+R\d?\b|\b2-propanol\b", "IPA"),
        (r"\bethanol\s+R\d?\b", "EtOH"),
        (r"\bwater\s+R\d?\b", "water"),
        (r"\btrifluoroacetic\s+acid\s+R\d?\b|\btrifluoroacetic\s+acid\b", "TFA"),
        (r"\bglacial\s+acetic\s+acid\s+R\d?\b|\banhydrous\s+acetic\s+acid\s+R\d?\b", "acetic acid"),
        (r"\banhydrous\s+formic\s+acid\s+R\d?\b|\bformic\s+acid\s+R\d?\b|\bformic\s+acid\b", "formic acid"),
        (r"\bphosphoric\s+acid\s+R\d?\b|\borthophosphoric\s+acid\s+R\d?\b|\bphosphoric\s+acid\b", "H3PO4"),
        (r"\btriethylamine\s+R\d?\b|\btriethylamine\b", "TEA"),
        (r"\bdiethylamine\s+R\d?\b", "diethylamine"),
        (r"\bn-hexane\s+R\d?\b|\bhexane\s+R\d?\b", "hexane"),
        (r"\bheptane\s+R\d?\b", "heptane"),
        (r"\bdichloromethane\s+R\d?\b", "DCM"),
        (r"\bchloroform\s+R\d?\b", "CHCl3"),
        (r"\bethyl\s+acetate\s+R\d?\b", "EtOAc"),
        (r"\bammonium\s+formate\s+R\d?\b", "ammonium formate"),
        (r"\bammonium\s+acetate\s+R\d?\b", "ammonium acetate"),
        (r"\bpotassium\s+dihydrogen\s+phosphate\s+R\d?\b", "KH2PO4"),
        (r"\bdipotassium\s+hydrogen\s+phosphate\s+R\d?\b", "K2HPO4"),
        (r"\bsodium\s+dihydrogen\s+phosphate\s+R\d?\b", "NaH2PO4"),
        (r"\bdisodium\s+hydrogen\s+phosphate\s+R\d?\b", "Na2HPO4"),
        (r"\bsodium\s+hydroxide\s+R\d?\b", "NaOH"),
        (r"\bpotassium\s+hydroxide\s+R\d?\b", "KOH"),
        (r"\bammonia\s+R\d?\b", "NH3"),
        (r"\bdisodium\s+edetate\s+R\d?\b", "Na2EDTA"),
    ]
    for pat, rep in replacements:
        s = re.sub(pat, rep, s, flags=re.I)
    # Remove trailing pharmacopoeia reagent suffixes " R", " R1", " TS", " VS", " RS"
    s = re.sub(r"\b(?:TS\d?|VS|RS|R\d?)\b(?=[,.;:\s)]|$)", "", s)
    # Compact "(a) mixture of ..." volume ratios (check 3-component before 2-component!)
    s = re.sub(r"^(?:a\s+)?mixture\s+of\s+", "", s, flags=re.I)
    s = re.sub(r"^solution\s+prepared\s+as\s+follows:\s*", "", s, flags=re.I)
    s = re.sub(r"^dissolve\s+", "", s, flags=re.I)
    m_vol3 = re.fullmatch(
        r"(\d+(?:\.\d+)?)\s+volumes?\s+of\s+(?:the\s+)?([A-Za-z0-9\-\s()./]{2,28}?),\s*(\d+(?:\.\d+)?)\s+volumes?\s+of\s+(?:the\s+)?([A-Za-z0-9\-\s()./]{2,28}?)\s+and\s+(\d+(?:\.\d+)?)\s+volumes?\s+of\s+(?:the\s+)?([A-Za-z0-9\-\s()./]{2,28})",
        s,
        re.I,
    )
    if m_vol3:
        v1, s1, v2, s2, v3, s3 = m_vol3.groups()
        s = f"{s1.strip()}/{s2.strip()}/{s3.strip()} {v1}:{v2}:{v3}"
    else:
        m_vol2 = re.fullmatch(
            r"(\d+(?:\.\d+)?)\s+volumes?\s+of\s+(?:the\s+)?([A-Za-z0-9\-\s()./]{2,36}?)\s+and\s+(\d+(?:\.\d+)?)\s+volumes?\s+of\s+(?:the\s+)?([A-Za-z0-9\-\s()./]{2,36})",
            s,
            re.I,
        )
        if m_vol2:
            v1, s1, v2, s2 = m_vol2.groups()
            s = f"{s1.strip()}/{s2.strip()} {v1}:{v2}"
    # Compact "0.4 volumes of formic acid, 15 volumes of MeOH and 85 volumes of water" inside a larger phrase
    s = re.sub(
        r"(\d+(?:\.\d+)?)\s+volumes?\s+of\s+([A-Za-z0-9\- ]{2,20}?),\s*(\d+(?:\.\d+)?)\s+volumes?\s+of\s+([A-Za-z0-9\- ]{2,20}?)\s+and\s+(\d+(?:\.\d+)?)\s+volumes?\s+of\s+([A-Za-z0-9\- ]{2,20})\b",
        lambda m: f"{m.group(2).strip()}/{m.group(4).strip()}/{m.group(6).strip()} {m.group(1)}:{m.group(3)}:{m.group(5)}",
        s,
        flags=re.I,
    )
    s = re.sub(r"\s*,\s*pH\s*=\s*", " (pH ", s)
    if "(pH " in s and ")" not in s.split("(pH ", 1)[1]:
        s = re.sub(r"\(pH\s+([\d.]+)", r"(pH \1)", s)
    s = re.sub(r"\s+([,;.)])", r"\1", s)
    s = re.sub(r"\s{2,}", " ", s).strip(" .;:,")
    if len(s) > 105:
        s = s[:102].rstrip(" ,;:-") + "…"
    return phint.sanitize_text(s)


def _parse_gradient_table(blocks: list[dict]) -> list[dict] | None:
    """Parse HTML gradient table from section blocks into structured rows."""
    for b in blocks:
        if b["kind"] != "table":
            continue
        rows = b["rows"]
        if len(rows) < 2:
            continue
        header = [c.lower() for c in rows[0]]
        if not any("time" in h for h in header):
            continue
        if not any("mobile" in h or "%" in h or "phase" in h for h in header):
            continue
        # Locate columns for time, A, B, C, comments
        t_col = next((i for i, h in enumerate(header) if "time" in h), 0)
        a_col = next((i for i, h in enumerate(header) if "phase a" in h or re.search(r"\ba\b", h)), None)
        b_col = next((i for i, h in enumerate(header) if "phase b" in h or re.search(r"\bb\b", h)), None)
        if b_col is None and a_col is not None and a_col + 1 < len(header) and ("mobile" in header[a_col + 1] or "%" in header[a_col + 1]):
            b_col = a_col + 1  # handles typo in 6.2.2.50: "Mobile phase (% v/v)" without "B"
        comm_col = next((i for i, h in enumerate(header) if "comment" in h or "mode" in h or "elution" in h), None)

        if b_col is None and a_col is None:
            continue

        def _parse_range(cell: str) -> tuple[float | None, float | None]:
            c = cell.replace("–", "-").replace("—", "-").replace("→", " to ")
            m2 = re.search(NUM + r"\s*(?:to\s*|-)\s*" + NUM, c, re.I)
            if m2:
                return float(m2.group(1)), float(m2.group(2))
            m1 = re.search(NUM, c)
            if m1:
                v = float(m1.group(1))
                return v, v
            return None, None

        parsed_rows: list[dict] = []
        for r in rows[1:]:
            if t_col >= len(r):
                continue
            t0, t1 = _parse_range(r[t_col])
            if t0 is None:
                continue
            a0, a1 = _parse_range(r[a_col]) if (a_col is not None and a_col < len(r)) else (None, None)
            b0, b1 = _parse_range(r[b_col]) if (b_col is not None and b_col < len(r)) else (None, None)
            if b0 is None and a0 is not None:
                b0 = round(100.0 - a0, 2)
                b1 = round(100.0 - a1, 2) if a1 is not None else b0
            if b0 is None:
                continue
            comment = r[comm_col].strip() if (comm_col is not None and comm_col < len(r)) else ""
            parsed_rows.append({
                "t0": _fnum(f"{t0:g}"),
                "t1": _fnum(f"{t1:g}") if t1 is not None else _fnum(f"{t0:g}"),
                "a0": _fnum(f"{a0:g}") if a0 is not None else None,
                "a1": _fnum(f"{a1:g}") if a1 is not None else None,
                "b0": _fnum(f"{b0:g}"),
                "b1": _fnum(f"{b1:g}") if b1 is not None else _fnum(f"{b0:g}"),
                "comment": phint.sanitize_text(comment),
            })
        if parsed_rows:
            return parsed_rows
    return None


def _extract_mobile_phase(blocks: list[dict], cond_text: str, is_gc: bool) -> dict:
    """Extract mobile phase A/B/C or isocratic description, gradient table, pH, solvents, flow rate, carrier gas."""
    out: dict = {
        "elution_mode": None,
        "mobile_a": None,
        "mobile_b": None,
        "mobile_c": None,
        "mobile_isocratic": None,
        "mobile_phase_ph": None,
        "organic_solvents": [],
        "gradient_table": None,
        "carrier_gas": None,
        "split_ratio": None,
        "flow_rate_value": None,
        "flow_rate_unit": None,
    }

    if is_gc:
        # Carrier gas
        m_cg = (
            re.search(r"(?:use\s+|using\s+)((?:helium|nitrogen|hydrogen|argon)(?:\s+for\s+chromatography)?(?:\s+R)?(?:\s+or\s+(?:helium|nitrogen|hydrogen|argon)(?:\s+for\s+chromatography)?(?:\s+R)?)?)\s+as\s+(?:the\s+)?carrier\s+gas", cond_text, re.I)
            or re.search(r"carrier\s+gas[:\s]+(?:is\s+)?((?:helium|nitrogen|hydrogen|argon)(?:\s+or\s+(?:helium|nitrogen|hydrogen|argon))?)", cond_text, re.I)
        )
        if m_cg:
            cg = re.sub(r"\bfor\s+chromatography\b|\bR\b", "", m_cg.group(1), flags=re.I).strip()
            out["carrier_gas"] = re.sub(r"\s+", " ", cg).lower()
        # Split ratio ("split ratio of 1:10", "split injection ratio of 1:20")
        m_sp = re.search(r"split(?:\s+injection)?(?:\s+ratio)?\s*(?:of|:)?\s*(\d+\s*:\s*\d+)", cond_text, re.I)
        if m_sp:
            out["split_ratio"] = re.sub(r"\s+", "", m_sp.group(1))
        # Flow rate or linear velocity
        m_fl = (
            re.search(r"flow\s+rate\s*(?:of|:)?\s*(?:about\s*)?" + NUM + r"\s*(mL(?:\s*per\s*minute|/min(?:ute)?)|cm(?:\s*per\s*second|/s))", cond_text, re.I)
            or re.search(r"linear\s+velocity\s*(?:of|:)?\s*(?:about\s*)?" + NUM + r"\s*(cm(?:\s*per\s*second|/s))", cond_text, re.I)
        )
        if m_fl:
            out["flow_rate_value"] = _fnum(m_fl.group(1))
            out["flow_rate_unit"] = "cm/s" if "cm" in m_fl.group(2).lower() else "mL/min"
        return out

    # LC gradient table
    grad = _parse_gradient_table(blocks)
    if grad:
        out["gradient_table"] = grad
        out["elution_mode"] = "gradient"

    # Extract Mobile phase A / B / C lines from paragraphs/list items AND 2-col mobile-phase tables
    raw_mp: dict[str, str] = {}
    for b in blocks:
        if b["kind"] == "p":
            t = b["text"]
            for m in re.finditer(r"\bMobile\s+phase\s+([ABC])\s*[:\-–]\s*(.+?)(?=(?:\s*;?\s*(?:and\s+)?Mobile\s+phase\s+[ABC]\s*[:\-–])|$)", t, re.I):
                letter = m.group(1).upper()
                val = m.group(2).strip(" ;.")
                if letter not in raw_mp and val:
                    raw_mp[letter] = val
        elif b["kind"] == "table":
            for row in b["rows"]:
                if len(row) >= 2:
                    m_tbl = re.fullmatch(r"Mobile\s+phase\s+([ABC])\s*[:\-–]?", row[0].strip(), re.I)
                    if m_tbl:
                        letter = m_tbl.group(1).upper()
                        val = " ".join(row[1:]).strip(" ;.")
                        if letter not in raw_mp and val:
                            raw_mp[letter] = val

    # Collect inline buffer/solution definitions to enrich bare references like "phosphoric acid solution"
    buf_defs: list[str] = []
    for b in blocks:
        if b["kind"] != "p":
            continue
        if re.match(r"^(?:Prepare\s+(?:the\s+|a\s+)?(?:buffer|phosphate|acetate|citrate|formate|phosphoric|sulfuric|acetic|solvent\s+mixture|aqueous))", b["text"], re.I):
            buf_defs.append(b["text"])

    def _enrich_eluent(raw_val: str) -> str:
        low_v = raw_val.lower()
        # If raw_val is just a short buffer name ("phosphoric acid solution", "acetate buffer pH 4.2", "buffer solution"),
        # see if a Prepare sentence defines its molarity/composition/pH
        if len(raw_val) < 45 and not re.search(r"\d+\s*(?:g|mg|mL|%|mM|mol|volumes?)", raw_val):
            for bd in buf_defs:
                # Match by keyword overlap
                head = re.sub(r"^prepare\s+(?:the\s+|a\s+)?", "", bd, flags=re.I)
                head_name = re.split(r"\s+by\s+|\s+as\s+follows|\s+consisting\s+of", head, maxsplit=1, flags=re.I)[0].lower()
                if any(tok in head_name for tok in re.findall(r"[a-z]{5,}", low_v)):
                    # Try concise enrichment (e.g. "1.2 mL of phosphoric acid ... to 1000 mL" -> "0.12% H3PO4 (aq)")
                    m_dil = re.search(r"diluting\s+" + NUM + r"\s*mL\s+of\s+([a-z\s]+?)\s*(?:\([^)]*\))?\s*(?:TS|R)?\s*to\s+1000\s*mL\s+with\s+water", bd, re.I)
                    if m_dil:
                        pct = round(float(m_dil.group(1)) / 10.0, 3)
                        acid = _compact_reagent(m_dil.group(2))
                        return f"{_fnum(f'{pct:g}')}% {acid} (aq)"
                    m_ph = re.search(r"\bpH\s*(?:to|=|of)?\s*" + NUM, bd, re.I)
                    if m_ph and "ph" not in low_v:
                        raw_val = f"{raw_val} (pH {m_ph.group(1)})"
                    break
        return _compact_reagent(raw_val)

    if raw_mp:
        if "A" in raw_mp:
            out["mobile_a"] = _enrich_eluent(raw_mp["A"])
        if "B" in raw_mp:
            out["mobile_b"] = _enrich_eluent(raw_mp["B"])
        if "C" in raw_mp:
            out["mobile_c"] = _enrich_eluent(raw_mp["C"])
        if out["elution_mode"] is None:
            out["elution_mode"] = "gradient" if ("gradient" in cond_text.lower() or "B" in raw_mp) else "isocratic"
    else:
        # Isocratic mobile phase extraction
        out["elution_mode"] = "gradient" if "gradient elution" in cond_text.lower() else "isocratic"
        m_iso = (
            re.search(r"As\s+the\s+mobile\s+phase,?\s+use\s+(.+?)(?=\.\s*(?:Operate|Maintain|As\s+a\s+detector|Prepare\s+|Inject|For\s+solution|The\s+test)|$)", cond_text, re.I)
            or re.search(r"Use\s+(?:the\s+following\s+mobile\s+phase[:\s]+|as\s+(?:the\s+)?mobile\s+phase[,:\s]+)(.+?)(?=\.\s*(?:Operate|Maintain|As\s+a\s+detector|Prepare\s+|Inject|For\s+solution|The\s+test)|$)", cond_text, re.I)
            or re.search(r"mobile\s+phase\s+(?:consisting\s+of|consists\s+of|is\s+a\s+mixture\s+of|of)\s+(.+?)(?=\.\s*(?:Operate|Maintain|As\s+a\s+detector|Prepare\s+|Inject|For\s+solution|The\s+test)|$)", cond_text, re.I)
        )
        if m_iso:
            iso_raw = m_iso.group(1).strip(" .;")
            # If it references "the above solvent mixture", expand from the preceding "Prepare a solvent mixture consisting of ..."
            if "above solvent mixture" in iso_raw.lower():
                m_sm = re.search(r"Prepare\s+(?:a\s+)?solvent\s+mixture\s+consisting\s+of\s+(" + _SENT + r")", cond_text, re.I)
                if m_sm:
                    iso_raw = re.sub(r"the\s+above\s+solvent\s+mixture", m_sm.group(1).strip(), iso_raw, flags=re.I)
            # Clean "a filtered and degassed solution of"
            iso_raw = re.sub(r"^(?:a\s+)?(?:filtered\s+and\s+degassed\s+|degassed\s+)?(?:solution\s+of\s+)?", "", iso_raw, flags=re.I)
            # If it starts with "dissolve ... . Mix 420 volumes of this solution with 580 volumes of methanol R"
            m_mix = re.search(r"^(.+?)\.\s*Mix\s+(\d+(?:\.\d+)?)\s+volumes?\s+of\s+this\s+solution\s+with\s+(\d+(?:\.\d+)?)\s+volumes?\s+of\s+(.+)$", iso_raw, re.I)
            if m_mix:
                buf_desc, v1, v2, org = m_mix.groups()
                iso_raw = f"{_compact_reagent(org)} / {_compact_reagent(buf_desc)} {v2}:{v1}"
            else:
                iso_raw = _compact_reagent(iso_raw)
            out["mobile_isocratic"] = iso_raw

    # Mobile phase pH
    mp_blob = " ".join(x for x in [raw_mp.get("A", ""), raw_mp.get("B", ""), out.get("mobile_isocratic") or "", " ".join(buf_defs)] if x)
    m_ph = re.search(r"\bpH\s*(?:of|to|=|about)?\s*" + NUM + r"(?!\s*(?:g|mg|mL|%|mol|mmol|nm|mm))", mp_blob, re.I)
    if m_ph:
        ph_v = float(m_ph.group(1))
        if 0.5 <= ph_v <= 14.0:
            out["mobile_phase_ph"] = _fnum(f"{ph_v:g}")

    # Organic solvents detected in mobile phase
    solv_src = (mp_blob or cond_text[:600]).lower()
    for pat, label in (
        (r"\bacetonitrile\b|\bacn\b", "ACN"),
        (r"\bmethanol\b|\bmeoh\b", "MeOH"),
        (r"\btetrahydrofuran\b|\bthf\b", "THF"),
        (r"\b2-propanol\b|\bisopropanol\b|\bipa\b", "IPA"),
        (r"\bethanol\b|\betoh\b", "EtOH"),
        (r"\bhexane\b", "hexane"),
        (r"\bheptane\b", "heptane"),
    ):
        if re.search(pat, solv_src):
            out["organic_solvents"].append(label)

    # Flow rate
    m_flow = (
        re.search(r"flow\s+rate\s*(?:of|:)?\s*(?:about\s*)?" + NUM + r"\s*(?:to\s*" + NUM + r"\s*)?(mL\s*(?:per\s*minute|/min(?:ute)?)|µL\s*(?:per\s*minute|/min(?:ute)?))", cond_text, re.I)
        or re.search(r"at\s+(?:a\s+rate\s+of\s+)?" + NUM + r"\s*mL(?:\s*per\s*minute|/min(?:ute)?)", cond_text, re.I)
    )
    if m_flow:
        out["flow_rate_value"] = _fnum(m_flow.group(1))
        unit_str = m_flow.group(3) if m_flow.lastindex and m_flow.lastindex >= 3 else "mL/min"
        out["flow_rate_unit"] = "µL/min" if "µl" in (unit_str or "").lower() else "mL/min"

    return out


def _extract_detector(cond_text: str, is_gc: bool, blocks: list[dict] | None = None) -> dict:
    """Extract detector type and wavelength(s) cleanly — NEVER outputting forbidden MS/MS jargon."""
    out: dict = {
        "detector_type": None,
        "wavelength_nm": None,
        "wavelengths_nm": [],
        "wavelength_range_nm": None,
        "fluor_ex_nm": None,
        "fluor_em_nm": None,
        "ms_ionization": None,
    }
    low = cond_text.lower()

    # Collect ALL sentences mentioning detector / detection / spectrophotometer / ionization / conductivity / mass / fluorescence / radioactivity
    sents = re.split(r"(?<=[.!?])\s+(?=[A-Z])", cond_text)
    det_sents = [
        s for s in sents
        if re.search(
            r"\b(?:detector|detection|spectrophotometer|wavelength|diode[- ]array|fluorescen|fluorimet|fluoromet|"
            r"flame[- ]ionization|helium\s+ionization|electron[- ]capture|thermal[- ]conductivity|refract|amperometric|"
            r"electrochemical|conductivity|mass\s+spectrom|radioactivity|evaporative\s+light|charged\s+aerosol)\b",
            s,
            re.I,
        )
    ]
    search_zone = " ".join(det_sents) if det_sents else cond_text
    zlow = search_zone.lower()

    # Extract safe polarity hint from any non-forbidden table rows (e.g. "Polarity: | Positive" in 10.5.3)
    table_pol = ""
    for b in (blocks or []):
        if b["kind"] == "table":
            for row in b["rows"]:
                if len(row) >= 2 and "polarity" in row[0].lower():
                    val = row[1].lower()
                    if "positive" in val:
                        table_pol = "+"
                    elif "negative" in val:
                        table_pol = "-"

    # 1. Tandem MS / MS
    if re.search(r"triple[- ]quadrupole|tandem\s+mass|ms/ms|hplc-ms/ms|lc-ms/ms|gc-ms/ms", low):
        out["detector_type"] = "MS/MS"
        ion = None
        if "apci" in low or "atmospheric pressure chemical ionization" in low:
            ion = "APCI"
        elif "electrospray" in low or re.search(r"\besi\b", low):
            ion = "ESI"
        elif "electron ionization" in low or re.search(r"\bei\b", low):
            ion = "EI"
        pol = table_pol
        if not pol:
            if re.search(r"polarity\s*[:\s]*positive|positive\s+(?:ion|mode|esi|apci)", low):
                pol = "+"
            elif re.search(r"polarity\s*[:\s]*negative|negative\s+(?:ion|mode|esi|apci)", low):
                pol = "-"
        if ion:
            out["ms_ionization"] = f"{ion}{pol}"
        return out

    if re.search(r"mass\s+spectrom", zlow) or re.search(r"as\s+a\s+detector[^.]*mass\s+spectrom", low):
        out["detector_type"] = "MS"
        if "electrospray" in low or re.search(r"\besi\b", low):
            out["ms_ionization"] = f"ESI{table_pol}"
        elif "apci" in low:
            out["ms_ionization"] = f"APCI{table_pol}"
        return out

    # 2. GC detectors
    if re.search(r"flame[- ]ionization|\bfid\b", zlow) or (is_gc and re.search(r"flame[- ]ionization|\bfid\b", low)):
        out["detector_type"] = "FID"
        return out
    if re.search(r"helium\s+ionization", zlow):
        out["detector_type"] = "HID"
        return out
    if re.search(r"electron[- ]capture|\becd\b", zlow):
        out["detector_type"] = "ECD"
        return out
    if re.search(r"thermal[- ]conductivity|\btcd\b", zlow):
        out["detector_type"] = "TCD"
        return out
    if re.search(r"nitrogen[- ]phosph", zlow):
        out["detector_type"] = "NPD"
        return out

    # 3. Radioactivity + paired detector (radiopharmaceuticals)
    has_rad = bool(re.search(r"radioactivity\s+detector|detectors?\s+for\s+radioactivity|scintillation\s+detector", zlow))

    # 4. Diode array detector
    if re.search(r"(?:photo)?diode[- ]array", zlow):
        out["detector_type"] = "radioactivity + DAD" if has_rad else "DAD"
        m_rng = re.search(r"(\d{3})\s*nm\s*(?:to|–|-)\s*(\d{3})\s*nm", search_zone, re.I)
        if m_rng:
            out["wavelength_range_nm"] = f"{m_rng.group(1)}–{m_rng.group(2)} nm"
        m_wl = re.search(r"wavelength\s+of\s+(?:about\s*)?(\d{3})\s*nm", search_zone, re.I)
        if m_wl:
            out["wavelength_nm"] = int(m_wl.group(1))
        return out

    # 5. Fluorescence
    if re.search(r"fluorescen|fluorimet|fluoromet|spectrofluor", zlow):
        out["detector_type"] = "fluorescence"
        m_ex = re.search(r"excitation(?:\s+wavelength)?\s*(?:of|at|:)?\s*(?:about\s*)?(\d{3})\s*nm", cond_text, re.I)
        m_em = re.search(r"emission(?:\s+wavelength)?\s*(?:of|at|:)?\s*(?:about\s*)?(\d{3})\s*nm", cond_text, re.I)
        if m_ex:
            out["fluor_ex_nm"] = int(m_ex.group(1))
        if m_em:
            out["fluor_em_nm"] = int(m_em.group(1))
        return out

    # 6. Electrochemical / amperometric / conductivity / RI / ELSD / CAD
    if re.search(r"pulsed\s+amperometric|amperometric", zlow):
        out["detector_type"] = "radioactivity + amperometric" if has_rad else "amperometric"
        return out
    if re.search(r"electrochemical", zlow):
        out["detector_type"] = "radioactivity + electrochemical" if has_rad else "electrochemical"
        return out
    if re.search(r"refractive\s+index|refractomet", zlow):
        out["detector_type"] = "radioactivity + RI" if has_rad else "RI"
        return out
    if re.search(r"evaporative\s+light|elsd", zlow):
        out["detector_type"] = "ELSD"
        return out
    if re.search(r"charged\s+aerosol|\bcad\b", zlow):
        out["detector_type"] = "CAD"
        return out
    if re.search(r"(?<!thermal )conductivity", zlow):
        out["detector_type"] = "radioactivity + conductivity" if has_rad else "conductivity"
        return out

    # 7. UV / Visible spectrophotometer
    wls: list[int] = []
    for m in re.finditer(r"(?:wavelength(?:s)?\s+(?:of\s+)?(?:about\s*)?|using\s+|at\s+)(\d{3})\s*nm(?:\s*(?:and|,)\s*(\d{3})\s*nm)?", search_zone, re.I):
        for grp in (m.group(1), m.group(2)):
            if grp:
                v = int(grp)
                if 185 <= v <= 800 and v not in wls:
                    wls.append(v)
    if not wls:
        for m in re.finditer(r"(?:set\s+at\s+(?:a\s+)?wavelength\s+of|detection\s+wavelength\s*(?:of|:)?|wavelength\s+of)\s*(?:about\s*)?(\d{3})\s*nm", cond_text, re.I):
            v = int(m.group(1))
            if 185 <= v <= 800 and v not in wls:
                wls.append(v)

    if wls or re.search(r"ultraviolet|uv\b|spectrophotometer", zlow):
        is_vis = bool(wls and min(wls) >= 400 and "ultraviolet" not in zlow)
        base = "visible" if is_vis else "UV"
        out["detector_type"] = f"radioactivity + {base}" if has_rad else base
        if wls:
            out["wavelength_nm"] = wls[0]
            out["wavelengths_nm"] = wls
        return out

    if has_rad:
        out["detector_type"] = "radioactivity"
        return out

    return out


def _operating_conditions_text(blocks: list[dict]) -> str:
    """Collect operating-conditions paragraphs across the sub-method (even when placed after solution prep).

    Explicitly excludes sample-solution preparation, chromatogram evaluation, and any sentence mentioning
    forbidden MS/MS acquisition terminology.
    """
    parts: list[str] = []
    # Paragraphs that are purely sample prep / peak evaluation / calculations
    skip_para_re = re.compile(
        r"^(?:Prepare\s+the\s+following\s+solutions?|Prepare\s+a\s+set\s+of|Prepare\s+the\s+sample\s+solutions?|"
        r"Prepare\s+as\s+a\s+diluent|For\s+solution\s*\(?[1A]|Set\s+the\s+ion\s+source|"
        r"Monitor\s+the\s+|Use\s+the\s+chromatogram|In\s+the\s+chromatogram|The\s+test\s+is\s+not\s+valid|"
        r"The\s+impurities|Measure\s+the\s+areas?|Calculate\s+the|Plot\s+the|The\s+area\s+of\s+any)",
        re.I,
    )
    # Operating-condition cues that may appear even inside/after a solution-prep paragraph!
    op_cue_re = re.compile(
        r"\b(?:column|mobile\s+phase|gradient\s+elution|flow\s+rate|linear\s+velocity|carrier\s+gas|"
        r"split(?:\s+injection)?\s+ratio|as\s+a\s+detector|detector|spectrophotometer|wavelength|"
        r"maintain\s+(?:the\s+)?(?:temperature|column)|maintained\s+at|temperature\s+of\s+the\s+column|"
        r"chromatographic\s+conditions|using\s+the\s+(?:same\s+)?conditions|chromatography)\b",
        re.I,
    )
    for b in blocks:
        if b["kind"] != "p":
            continue
        t = b["text"]
        if skip_para_re.match(t):
            # Still salvage any trailing operating-condition sentence inside the same paragraph (e.g. "Operate with a flow rate...")
            sents = re.split(r"(?<=[.!?])\s+(?=[A-Z])", t)
            salvaged = [
                s.strip() for s in sents
                if re.match(r"^(?:Operate|Maintain|As\s+a\s+detector|Use\s+(?:helium|nitrogen|hydrogen|split|a\s+))", s.strip(), re.I)
                and not phint.FORBIDDEN_TERMS_RE.search(s)
            ]
            if salvaged:
                parts.append(" ".join(salvaged))
            continue
        if parts and not op_cue_re.search(t) and re.match(r"^(?:Inject\s+|For\s+the\s+|Dissolve\s+|Dilute\s+|Transfer\s+|Weigh\s+)", t, re.I):
            continue
        safe_sents = [
            s.strip() for s in re.split(r"(?<=[.!?])\s+(?=[A-Z])", t)
            if s.strip() and not phint.FORBIDDEN_TERMS_RE.search(s)
        ]
        if safe_sents:
            parts.append(" ".join(safe_sents))
    return _clean_ws(" ".join(parts))


def _build_condition_summary(rec: dict) -> str:
    """Create a concise, human-readable operating-conditions summary guaranteed free of forbidden terms."""
    bits = []
    col = phint.column_text(rec)
    if col and col != "—":
        bits.append(f"Column: {col}")
    mob = phint.mobile_phase_text(rec)
    if mob and mob != "—":
        bits.append(f"Mobile phase: {mob}" if rec.get("technique") != "GC" else f"Carrier / conditions: {mob}")
    det = phint.detector_text(rec)
    if det and det != "—":
        bits.append(f"Detector: {det}")
    return phint.sanitize_text("; ".join(bits))


def _norm_sec_key(name: str) -> str:
    s = re.sub(r"[\"'“”()]", " ", (name or "").lower())
    s = re.sub(r"\s+", " ", s).strip(" .,:;")
    return s


def parse_monograph_methods(sid: str, doc: dict, edition: str, edition_label: str) -> tuple[dict, list[dict]]:
    """Parse one Ph.Int. monograph -> (metadata dict, list of structured LC/GC method records)."""
    title_html = str(doc.get("t") or "")
    body_html = str(doc.get("b") or "")
    blocks = parse_html_blocks(body_html)
    meta = extract_monograph_metadata(blocks, title_html)
    monograph = meta["title"]

    # Default heading for investigative monographs like 10.5.3 that omit an explicit bold section header
    default_heading = monograph
    if sid.startswith("10.5."):
        if "1-methyl-4-nitroso" in monograph.lower() or "menp" in monograph.lower():
            default_heading = "MeNP limit test (HPLC-MS/MS)"
        elif "diethylene glycol" in monograph.lower():
            default_heading = "DEG / EG limit test"
        elif "levomethorphan" in monograph.lower():
            default_heading = "Levomethorphan limit test"

    sections = segment_monograph_sections(blocks, default_heading)
    raw_entries: list[dict] = []

    for sec in sections:
        submethods = _split_submethods(sec)
        for sub in submethods:
            sblocks = sub["blocks"]
            full_text = _clean_ws(" ".join(b["text"] for b in sblocks if b["kind"] == "p"))
            if not full_text:
                continue

            # Determine technique (must be LC or GC, NOT TLC/HPTLC/paper chromatography)
            has_lc = bool(_LC_CUE_RE.search(full_text))
            has_gc = bool(_GC_CUE_RE.search(full_text))
            has_tlc = bool(_TLC_CUE_RE.search(full_text))
            if not has_lc and not has_gc:
                # Could still be a cross-reference like "See the test described below under Assay"
                if _SEE_UNDER_RE.search(full_text) or _XREF_RE.search(full_text):
                    pass
                else:
                    continue

            # Require procedural chromatography cues (not just a literature mention in an intro paragraph)
            is_proc = bool(
                re.search(r"carry\s+out\s+the\s+(?:test|assay|determination|examination)|using\s+a\s+[^.]{0,40}column|use\s+a\s+[^.]{0,40}column|as\s+the\s+mobile\s+phase|gradient\s+elution|flow\s+rate|carrier\s+gas|using\s+the\s+(?:same\s+)?(?:chromatographic\s+)?conditions", full_text, re.I)
            )
            if not is_proc:
                continue

            # If a submethod is TLC (including WHO's occasional "Liquid chromatography, using silica gel R5 as the coating substance" typo), skip!
            if _TLC_BODY_RE.search(full_text) and not re.search(r"\bcolumn\b", full_text, re.I):
                continue
            if has_tlc and not has_lc and not has_gc:
                continue

            cond_text = _operating_conditions_text(sblocks)
            if not cond_text:
                cond_text = full_text[:1200]

            # Decide GC vs LC from the operating conditions zone itself
            c_gc = bool(_GC_CUE_RE.search(cond_text))
            c_lc = bool(_LC_CUE_RE.search(cond_text))
            if c_gc and not c_lc:
                technique = "GC"
            elif c_lc:
                technique = "LC"
            elif has_gc and not has_lc:
                technique = "GC"
            else:
                technique = "LC"

            # Check if this submethod is a cross-reference to another section in the same monograph
            m_xref = _XREF_RE.search(cond_text) or _SEE_UNDER_RE.search(cond_text)
            has_own_column = bool(re.search(r"(?:stainless[- ]steel|fused[- ]silica|capillary|glass|quartz|steel)\s+(?:capillary\s+)?column|\bcolumn\s*\(\s*\d", cond_text, re.I))
            xref_target = m_xref.group(1).strip() if (m_xref and not has_own_column) else None

            col = _extract_column(cond_text, is_gc=(technique == "GC"))
            mob = _extract_mobile_phase(sblocks, cond_text, is_gc=(technique == "GC"))
            det = _extract_detector(cond_text, is_gc=(technique == "GC"), blocks=sblocks)

            # If it's neither a valid xref nor has at least a column or mobile phase or detector, skip
            if not xref_target and not col["packing_class"] and not col["column_length_mm"] and not mob["mobile_a"] and not mob["mobile_isocratic"] and not mob["carrier_gas"]:
                continue

            raw_entries.append({
                "section_id": sid,
                "edition": edition,
                "edition_label": edition_label,
                "monograph": monograph,
                "heading": sub["heading"],
                "sub_label": sub["sub_label"],
                "technique": technique,
                "xref_target": xref_target,
                "raw_text_lower": full_text[:1500].lower(),
                **col,
                **mob,
                **det,
            })

    # Resolve intra-monograph cross-references (e.g. 4-Aminophenol -> Assay with 272 nm override)
    non_xref = [e for e in raw_entries if not e["xref_target"]]
    by_key: dict[str, dict] = {}
    for e in non_xref:
        k_full = _norm_sec_key(f"{e['heading']} {e['sub_label']}")
        k_head = _norm_sec_key(e["heading"])
        by_key.setdefault(k_full, e)
        by_key.setdefault(k_head, e)

    resolved: list[dict] = []
    for e in raw_entries:
        if e["xref_target"]:
            tk = _norm_sec_key(e["xref_target"])
            target = by_key.get(tk)
            if target is None:
                # Partial prefix match (e.g. "assay, method a" -> "assay")
                for bk, cand in by_key.items():
                    if bk and (tk.startswith(bk) or bk.startswith(tk)):
                        target = cand
                        break
            if target is None:
                continue
            # Inherit missing fields from target
            merged = dict(target)
            merged["heading"] = e["heading"]
            merged["sub_label"] = e["sub_label"]
            merged["raw_text_lower"] = e["raw_text_lower"]
            merged["xref_target"] = e["xref_target"]
            for field in (
                "packing_class", "column_style", "column_id_mm", "column_length_mm", "particle_or_film_um",
                "column_temp_c", "mobile_a", "mobile_b", "mobile_c", "mobile_isocratic", "gradient_table",
                "flow_rate_value", "flow_rate_unit", "carrier_gas", "split_ratio",
            ):
                if e.get(field) is not None:
                    merged[field] = e[field]
            # Detector override (e.g. different wavelength 272 nm or DAD)
            if e.get("detector_type") or e.get("wavelength_nm"):
                if e.get("detector_type"):
                    merged["detector_type"] = e["detector_type"]
                if e.get("wavelength_nm"):
                    merged["wavelength_nm"] = e["wavelength_nm"]
                    merged["wavelengths_nm"] = e["wavelengths_nm"] or [e["wavelength_nm"]]
                if e.get("wavelength_range_nm"):
                    merged["wavelength_range_nm"] = e["wavelength_range_nm"]
                if e.get("fluor_ex_nm"):
                    merged["fluor_ex_nm"] = e["fluor_ex_nm"]
                    merged["fluor_em_nm"] = e["fluor_em_nm"]
            # Check whether the cross-reference actually changes any chromatographic condition
            same_cond = (
                phint.column_text(merged) == phint.column_text(target)
                and phint.mobile_phase_text(merged) == phint.mobile_phase_text(target)
                and phint.detector_text(merged) == phint.detector_text(target)
            )
            if same_cond:
                # Skip pure-duplicate Identity / Dissolution / Uniformity / cross-refs with zero parameter change
                continue
            resolved.append(merged)
        else:
            resolved.append(e)

    # Deduplicate identical conditions within the same monograph & assign clean test_label + test_idx
    heading_counts: dict[str, int] = {}
    for e in resolved:
        heading_counts[e["heading"]] = heading_counts.get(e["heading"], 0) + 1

    records: list[dict] = []
    seen_sig: set[tuple[str, str, str, str]] = set()
    for e in resolved:
        heading = e["heading"].strip(" .:")
        sub = (e["sub_label"] or "").strip(" .:")
        # Shorten overly long headings like "Impurity A (dolutegravir enantiomer), impurity B and G (dolutegravir diastereomers)"
        if len(heading) > 48 and heading.lower().startswith("impurity "):
            heading = re.sub(r"\s*\([^)]*\)", "", heading).strip(" ,.")
        if heading_counts.get(e["heading"], 0) > 1 and sub and sub.lower() not in heading.lower():
            test_label = f"{heading} ({sub})"
        else:
            test_label = heading

        sig = (test_label.lower(), phint.column_text(e), phint.mobile_phase_text(e), phint.detector_text(e))
        if sig in seen_sig:
            continue
        seen_sig.add(sig)

        rec = {k: v for k, v in e.items() if k not in ("heading", "sub_label", "xref_target", "raw_text_lower")}
        rec["test_label"] = phint.sanitize_text(test_label)
        rec["test_idx"] = len(records) + 1
        rec["condition_summary"] = _build_condition_summary(rec)
        rec["_raw_hint"] = e["raw_text_lower"]
        records.append(rec)

    return meta, records


# ---------------------------------------------------------------- dosage-form -> API & PubChem resolution
_DOSAGE_SUFFIX_RE = re.compile(
    r"\b(?:"
    r"(?:dispersible|chewable|effervescent|gastro-resistant|prolonged-release|film-coated|coated|scored|vaginal|sublingual|oral|paediatric|pediatric)\s+tablets?|"
    r"(?:hard|soft|gastro-resistant|prolonged-release)\s+capsules?|"
    r"(?:concentrated\s+)?(?:oral|topical|cutaneous|ophthalmic|rectal|vaginal|sterile|buffered|concentrate\s+for)\s+(?:solution|suspension|emulsion|powder|gel|drops?)|"
    r"powder\s+for\s+(?:oral\s+(?:solution|suspension)|injection|infusion|intravenous\s+infusion)|"
    r"granules\s+for\s+oral\s+(?:solution|suspension)|"
    r"intravenous\s+infusion|for\s+injection|for\s+infusion|injection\s+concentrate|"
    r"(?:eye|ear|nasal|oral)\s+(?:drops?|ointment|gel|solution|suspension)|"
    r"ophthalmic\s+(?:ointment|solution|drops?)|"
    r"tablets?|capsules?|injection|infusion|solution|suspension|dispersion|syrup|elixir|cream|ointment|gel|lotion|"
    r"suppositories|pessaries|paste|powder|granules|implant|inhalation|spray|aerosol|drops?|"
    r"and\s+oral\s+solution"
    r")\b.*$",
    re.I,
)

_SALT_WORDS = {
    "hydrochloride", "hydrobromide", "hydroiodide", "sulfate", "sulphate", "sodium", "potassium",
    "calcium", "magnesium", "hydrate", "anhydrous", "maleate", "mesilate", "mesylate", "besilate",
    "besylate", "tartrate", "citrate", "phosphate", "acetate", "fumarate", "succinate", "nitrate",
    "oxalate", "lactate", "gluconate", "monohydrate", "dihydrate", "trihydrate", "hemihydrate",
    "sesquihydrate", "tosilate", "tosylate", "bitartrate", "bromide", "chloride", "iodide",
    "hydrogen", "disodium", "dipotassium", "ammonium", "benzoate", "palmitate", "stearate",
    "propionate", "valerate", "pivoxil", "axetil", "cilexetil", "medoxomil", "etabonate",
    "embonate", "pamoate", "dicloxacillin", "estolate", "ethylsuccinate", "hyclate", "dicetate",
    "diacetate", "dipropionate", "hemisuccinate", "decanoate", "enantate", "enanthate", "cypionate",
    "undecanoate", "furoate", "acetonide", "dipivoxil", "alafenamide", "disoproxil", "zinc",
    "aluminium", "aluminum", "bismuth", "ferrous", "ferric", "silver", "meglumine", "trometamol",
    "lysine", "arginine", "edisylate", "esylate", "isethionate", "laurilsulfate", "lauryl",
    "methylsulfate", "saccharate", "salicylate", "tannate", "thiocyanate", "xinafoate", "dispersion",
}

# Keep prodrug esters that are part of the pharmacologically distinct chemical structure (e.g. tenofovir disoproxil)
_KEEP_PRODRUG = {"disoproxil", "alafenamide", "pivoxil", "axetil", "cilexetil", "medoxomil", "dipivoxil"}
_PURE_SALTS = _SALT_WORDS - _KEEP_PRODRUG

_NO_STRUCTURE_RE = re.compile(
    r"\b(?:insulin|heparin|globulin|interferon|vaccine|antitoxin|toxoid|albumin|somatropin|"
    r"erythropoietin|epoetin|filgrastim|streptokinase|urokinase|oxytocin|vasopressin|"
    r"polymyxin|bacitracin|nystatin|colistin|teicoplanin|bleomycin|actinomycin|dextran|"
    r"macrogol|polyethylene\s+glycol|polysorbate|povidone|cellulose|hypromellose|carmellose|"
    r"starch|gelatin|alginate|acacia|bentonite|kaolin|talc|paraffin|petrolatum|lanolin|"
    r"beeswax|wool\s+fat|castor\s+oil|olive\s+oil|arachis\s+oil|sesame\s+oil|charcoal|"
    r"water\s+for\s+injections?|purified\s+water|oxygen|nitrous\s+oxide|carbon\s+dioxide)\b",
    re.I,
)


def strip_salts(name: str) -> str:
    """'Dolutegravir sodium' -> 'Dolutegravir'; 'Tenofovir disoproxil fumarate' -> 'Tenofovir disoproxil'."""
    words = re.sub(r"\s*\([^)]*\)", "", name).strip().split()
    while len(words) > 1 and words[-1].lower() in _PURE_SALTS:
        words.pop()
    while len(words) > 1 and words[0].lower() in _PURE_SALTS:
        words.pop(0)
    return " ".join(words)


def extract_dosage_apis(title: str, definition: str = "") -> list[str]:
    """Extract API name(s) from a 6.2.2 dosage-form title (handling single-API and multi-API FDCs)."""
    base = _DOSAGE_SUFFIX_RE.sub("", title).strip(" ,;-")
    # Strip trailing qualifier like "with clavulanic acid" -> keep as second API
    base = re.sub(r"\bwith\b", " and ", base, flags=re.I)
    # Split on ", " and " and " and " / " and " + "
    parts = re.split(r"\s*,\s*|\s+\band\b\s+|\s*/\s*|\s*\+\s*", base)
    apis: list[str] = []
    for p in parts:
        cleaned = re.sub(r"\s*\([^)]*\)", "", p).strip(" .,:;-")
        if cleaned and len(cleaned) >= 3:
            apis.append(cleaned)
    return apis


def extract_radiopharm_apis(title: str, meta: dict) -> list[str]:
    """Extract base small-molecule carrier from 6.3.2 radiopharmaceutical titles (e.g. Fludeoxyglucose (18F) -> fludeoxyglucose)."""
    # Strip isotope tags like (18F), (99mTc), (131I), (67Ga), (11C), (68Ga), (177Lu), (153Sm), (90Y)
    t = re.sub(r"\(\s*\d{1,3}m?[A-Z][a-z]?\s*\)", "", title)
    t = _DOSAGE_SUFFIX_RE.sub("", t)
    t = re.sub(r"\b(?:complex|labelled|labeled)\b", "", t, flags=re.I)
    t = re.sub(r"\s+", " ", t).strip(" ,;-")
    out = [t] if t and len(t) >= 3 else []
    for o in meta.get("other_names") or []:
        oc = re.sub(r"\b(?:injection|solution|capsules?)\b", "", o, flags=re.I).strip()
        if oc and oc.lower() not in {x.lower() for x in out}:
            out.append(oc)
    return out


class PubChemResolver:
    """Polite, rate-limited PubChem PUG REST resolver with persistent local JSON cache."""

    def __init__(self, cache_path: Path):
        self.cache_path = Path(cache_path)
        self.limiter = _RateLimiter(PUBCHEM_MIN_INTERVAL)
        self.data: dict[str, dict | None] = {}
        self.dirty = 0
        self.requests = 0
        if self.cache_path.is_file():
            try:
                self.data = json.loads(self.cache_path.read_text(encoding="utf-8"))
            except ValueError:
                self.data = {}

    def save(self) -> None:
        if not self.dirty:
            return
        self.cache_path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.cache_path.with_suffix(".json.part")
        tmp.write_text(json.dumps(self.data, ensure_ascii=False), encoding="utf-8")
        os.replace(tmp, self.cache_path)
        self.dirty = 0

    def _query_pug(self, query: str) -> dict | None:
        key = "q:" + query.strip().lower()
        if key in self.data:
            return self.data[key]
        url = f"{PUG_URL}/compound/name/{urllib.parse.quote(query.strip(), safe='')}/property/{PUBCHEM_PROPS}/JSON"
        result: dict | None = None
        network_failed = False
        for attempt in range(4):
            self.limiter.wait()
            self.requests += 1
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
            try:
                with urllib.request.urlopen(req, timeout=25) as r:
                    js = json.loads(r.read().decode("utf-8", "replace"))
                    props = (js.get("PropertyTable") or {}).get("Properties") or []
                    if props:
                        p = props[0]
                        smi = p.get("SMILES") or p.get("ConnectivitySMILES") or p.get("CanonicalSMILES")
                        if smi:
                            result = {
                                "cid": p.get("CID"),
                                "smiles": smi,
                                "inchikey": p.get("InChIKey"),
                                "title": p.get("Title") or query,
                            }
                    break
            except urllib.error.HTTPError as exc:
                if exc.code in (400, 404):
                    result = None
                    break
                if exc.code in (429, 500, 502, 503, 504):
                    time.sleep(min(12.0, 1.5 * (2 ** attempt)))
                    continue
                network_failed = True
                break
            except (urllib.error.URLError, TimeoutError, OSError, ValueError):
                time.sleep(min(12.0, 1.5 * (2 ** attempt)))
                if attempt == 3:
                    network_failed = True
        if not network_failed:
            self.data[key] = result
            self.dirty += 1
            if self.dirty >= 20:
                self.save()
        return result

    def resolve(self, name: str, cas_list: list[str] | None = None, alt_names: list[str] | None = None) -> dict | None:
        """Resolve CAS -> exact name -> salt-stripped name -> alt names via PubChem."""
        if _NO_STRUCTURE_RE.search(name or ""):
            return None
        queries: list[str] = []
        for c in (cas_list or []):
            if cas_ok(c):
                queries.append(c)
        if name:
            queries.append(name)
            stripped = strip_salts(name)
            if stripped.lower() != name.lower():
                queries.append(stripped)
            # Also try replacing British INN spelling quirks if needed (e.g. sulph->sulf, -barbitone)
            if "sodium " in name.lower():
                queries.append(re.sub(r"^sodium\s+", "", name, flags=re.I) + " sodium")
        for alt in (alt_names or []):
            if alt:
                queries.append(alt)
                sa = strip_salts(alt)
                if sa.lower() != alt.lower():
                    queries.append(sa)

        seen: set[str] = set()
        for q in queries:
            ql = q.strip().lower()
            if not ql or ql in seen:
                continue
            seen.add(ql)
            hit = self._query_pug(q)
            if hit and hit.get("smiles"):
                # Verify RDKit can normalize it cleanly
                try:
                    norm = ci.normalize(hit["smiles"])
                except ValueError:
                    continue
                return {
                    "name": name or hit.get("title") or q,
                    "smiles": hit["smiles"],
                    "norm_smiles": norm.smiles,
                    "inchikey": norm.inchikey,
                    "cid": hit.get("cid"),
                    "pubchem_title": hit.get("title"),
                }
        return None


# ---------------------------------------------------------------- build pipeline
def _assert_no_forbidden_terms(records: list[dict]) -> None:
    """Fail hard if any forbidden MS/MS acquisition term ever appears anywhere in serialized methods."""
    for i, r in enumerate(records):
        blob = json.dumps(r, ensure_ascii=False)
        m = phint.FORBIDDEN_TERMS_RE.search(blob)
        if m:
            raise AssertionError(
                f"Forbidden term {m.group(0)!r} found in Ph.Int. record {i} ({r.get('section_id')} / {r.get('test_label')})"
            )


def write_attribution_and_license(out_dir: Path, stats: dict, edition: str, edition_label: str) -> None:
    """Persist ATTRIBUTION.md and LICENSE.txt alongside phint_index.npz and phint_methods.json."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    today = date.today().isoformat()

    (out_dir / "ATTRIBUTION.md").write_text(
        "# WHO International Pharmacopoeia (Ph.Int.) data used by mzDesk\n\n"
        f"* Citation: {phint.CITATION}\n"
        f"* Source: {phint.BASE_URL}{edition}/index.html ({edition_label}, build `{edition}`)\n"
        f"* Licence: {phint.LICENCE} ({phint.LICENCE_URL})\n"
        f"* Commercial licensing inquiries: {phint.WHO_LICENSING_URL}\n"
        "* Opt-in local build: mzDesk NEVER bundles WHO Ph.Int. data. This index was downloaded and\n"
        "  built locally by the user after explicit confirmation of non-commercial use.\n"
        f"* Coverage: {stats['records']} LC / GC methods across {stats['monographs_with_methods']} monographs\n"
        f"  ({stats['compounds']} unique compounds, {stats['entries']} compound-method links).\n"
        "* Derived files (`phint_index.npz`, `phint_methods.json`) carry the same CC BY-NC-SA 3.0 IGO\n"
        "  licence (attribution, non-commercial use only, share alike).\n"
        f"* Built {today} with `{stats['charge_method']}` charge classes.\n",
        encoding="utf-8",
    )

    (out_dir / "LICENSE.txt").write_text(
        "WHO International Pharmacopoeia — Licence & Non-Commercial Notice\n"
        "=================================================================\n\n"
        f"Source citation:\n  {phint.CITATION}\n\n"
        "Licence:\n"
        "  Creative Commons Attribution-NonCommercial-ShareAlike 3.0 IGO\n"
        "  (CC BY-NC-SA 3.0 IGO)\n"
        f"  Summary   : {phint.LICENCE_URL}\n"
        f"  Legalcode : {phint.LICENCE_URL}legalcode\n"
        f"  WHO terms : {phint.WHO_LICENSING_URL}\n\n"
        "Key terms:\n"
        "  - Attribution: You must cite the World Health Organization as shown above.\n"
        "  - NonCommercial: You may NOT use this material for commercial purposes without\n"
        "    prior written permission from the World Health Organization.\n"
        "  - ShareAlike: Derived works (including phint_index.npz and phint_methods.json)\n"
        "    must be distributed under the same CC BY-NC-SA 3.0 IGO licence.\n\n"
        f"Local opt-in confirmation recorded on {today}.\n",
        encoding="utf-8",
    )


def build_from_docs(
    toc: dict,
    items: list[dict],
    docs: dict[str, dict],
    edition: str,
    out_dir: Path,
    *,
    method: str | None = None,
    workers: int = 1,
    log=print,
    cfg: ci.Config = ci.CONFIG,
) -> dict:
    """Parse all fetched monographs, resolve compounds, and build phint_index.npz + phint_methods.json."""
    started = time.time()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    method = method or ci.best_charge_method()
    if method == ci.METHOD_MOLGPKA and not ci.molgpka_available()[0]:
        raise SystemExit(f"MolGpKa weights are not installed: {ci.molgpka_available()[1]}")

    toc_title = strip_html(str(toc.get("t") or "The International Pharmacopoeia, Thirteenth Edition"))
    edition_label = _edition_label_from_title(toc_title)

    # 1. Parse every monograph (metadata + LC/GC methods)
    meta_by_sid: dict[str, dict] = {}
    records_by_sid: dict[str, list[dict]] = {}
    api61_index: dict[str, dict] = {}       # normalized API name -> {title, cas, other_names}

    for item in items:
        sid = item["id"]
        doc = docs.get(sid)
        if not doc:
            continue
        meta, recs = parse_monograph_methods(sid, doc, edition, edition_label)
        meta_by_sid[sid] = meta
        if recs:
            records_by_sid[sid] = recs
        if sid.startswith("6.1."):
            entry = {"title": meta["title"], "cas": meta["cas"], "other_names": meta["other_names"]}
            keys = {
                meta["title"].lower(),
                strip_salts(meta["title"]).lower(),
                *(o.lower() for o in meta["other_names"]),
                *(strip_salts(o).lower() for o in meta["other_names"]),
            }
            for k in keys:
                if k and len(k) >= 3:
                    # Prefer entries that have a CAS number
                    if k not in api61_index or (entry["cas"] and not api61_index[k]["cas"]):
                        api61_index[k] = entry

    total_raw_methods = sum(len(v) for v in records_by_sid.values())
    log(f"Parsed {total_raw_methods} LC / GC methods across {len(records_by_sid)} monographs ({time.time() - started:.1f} s)")

    # 2. Map every monograph with methods -> candidate analyte specs [(name, cas_list, alt_names, role)]
    resolver = PubChemResolver(out_dir / "resolve_cache.json")
    resolved_by_name: dict[str, dict | None] = {}

    def _resolve_api(name: str, cas_list: list[str] | None = None, alt_names: list[str] | None = None) -> dict | None:
        lk = name.strip().lower()
        # Enrich from 6.1 API catalog whenever available (gives official CAS!)
        cat = api61_index.get(lk) or api61_index.get(strip_salts(name).lower())
        use_cas = list(cas_list or [])
        use_alts = list(alt_names or [])
        canonical = name
        if cat:
            for c in cat["cas"]:
                if c not in use_cas:
                    use_cas.append(c)
            for o in cat["other_names"]:
                if o not in use_alts:
                    use_alts.append(o)
            canonical = cat["title"]
        cache_key = f"{canonical.lower()}|{','.join(use_cas)}"
        if cache_key not in resolved_by_name:
            resolved_by_name[cache_key] = resolver.resolve(canonical, use_cas, use_alts)
        return resolved_by_name[cache_key]

    all_records: list[dict] = []
    index_rows: list[tuple[str, int, float, str, int]] = []
    unresolved_monographs: list[str] = []

    for item in items:
        sid = item["id"]
        recs = records_by_sid.get(sid)
        if not recs:
            continue
        meta = meta_by_sid[sid]
        title = meta["title"]

        # Determine analyte candidates [(name, cas, alts, role)] for this monograph
        monograph_targets: list[tuple[str, list[str], list[str], int]] = []
        if sid.startswith("6.1."):
            monograph_targets.append((title, meta["cas"], meta["other_names"], 0))
        elif sid.startswith("6.2.2."):
            for api_name in extract_dosage_apis(title, meta.get("definition", "")):
                monograph_targets.append((api_name, [], [], 0))
        elif sid.startswith("6.3.2."):
            for api_name in extract_radiopharm_apis(title, meta):
                monograph_targets.append((api_name, meta["cas"], [], 0))
        elif sid.startswith("10.5."):
            low_t = title.lower()
            if "levomethorphan" in low_t:
                monograph_targets.append(("Levomethorphan", [], [], 0))
                monograph_targets.append(("Dextromethorphan", [], [], 0))
            elif "diethylene glycol" in low_t:
                monograph_targets.append(("Diethylene glycol", ["111-46-6"], [], 0))
                monograph_targets.append(("Ethylene glycol", ["107-21-1"], [], 0))
            elif "1-methyl-4-nitroso" in low_t or "menp" in low_t:
                monograph_targets.append(("1-Methyl-4-nitrosopiperazine", meta["cas"] or ["16339-07-4"], ["1-nitroso-4-methylpiperazine"], 0))
                monograph_targets.append(("Rifampicin", [], [], 1))
            else:
                monograph_targets.append((title, meta["cas"], meta["other_names"], 0))

        # Resolve targets via PubChem (with 6.1 CAS enrichment + persistent cache)
        resolved_targets: list[tuple[str, dict, int]] = []
        for tname, tcas, talts, trole in monograph_targets:
            hit = _resolve_api(tname, tcas, talts)
            if hit:
                resolved_targets.append((tname, hit, trole))

        if not resolved_targets:
            unresolved_monographs.append(f"{sid} {title}")
            continue

        primary_names = [tname for tname, _hit, trole in resolved_targets if trole == 0]

        for rec in recs:
            raw_hint = rec.pop("_raw_hint", "")
            # For multi-API FDC monographs (6.2.2.* with >=2 APIs), narrow analytes if the test clearly targets a subset
            linked = resolved_targets
            if sid.startswith("6.2.2.") and len(resolved_targets) >= 2:
                tl_low = (rec.get("test_label") or "").lower()
                # Check if specific API names appear in the test heading/sub-label
                in_label = [rt for rt in resolved_targets if strip_salts(rt[0]).lower() in tl_low]
                if in_label:
                    linked = in_label
                elif "related substances" in tl_low or "impurity" in tl_low:
                    # Check which API RS / peaks are actually mentioned in the sub-method text
                    in_body = [rt for rt in resolved_targets if strip_salts(rt[0]).lower() in raw_hint]
                    if in_body:
                        linked = in_body

            rec_out = dict(rec)
            rec_out["analytes"] = [rt[0] for rt in linked]
            rec_out["primary_analytes"] = primary_names or rec_out["analytes"]
            ref_idx = len(all_records)
            all_records.append(rec_out)

            for tname, hit, trole in linked:
                disp = strip_salts(tname) if sid.startswith("6.2.2.") else tname
                index_rows.append((hit["smiles"], ref_idx, float("nan"), disp, trole))

    resolver.save()
    log(f"Resolved {len(all_records)} methods ({len(index_rows)} compound-method links; "
        f"{resolver.requests} PubChem API calls; {len(unresolved_monographs)} monographs unresolved)")

    # Hard assertion: zero forbidden terms anywhere in serialized records or formatted texts
    _assert_no_forbidden_terms(all_records)

    # 3. Build CompoundIndex
    started_idx = time.time()
    meta_idx = {
        "source": "Ph.Int.",
        "source_name": phint.SOURCE_NAME,
        "edition": edition,
        "edition_label": edition_label,
        "toc_title": toc_title,
        "doi": phint.DOI,
        "licence": phint.LICENCE,
        "built": date.today().isoformat(),
        "n_records": len(all_records),
    }
    log(f"Building the WHO Ph.Int. index ({len(index_rows):,} entries) ...")
    index, skipped, fallbacks = ci.CompoundIndex.build(
        index_rows, meta_idx, method, cfg=cfg, workers=workers, dedupe_refs=True,
    )
    index.meta["skipped_entries"] = skipped

    # Verify formatted outputs for every compound have zero forbidden terms
    tmp_lib = phint.PhIntLib(index=index, records=all_records, meta=index.meta)
    for comp_i in range(len(index)):
        for entry in phint.entries_for_compound(tmp_lib, comp_i):
            for field_val in (entry["label"], entry["test"], entry["column"], entry["mobile"], entry["detector"], entry["monograph"], *entry["help"]):
                m = phint.FORBIDDEN_TERMS_RE.search(str(field_val or ""))
                if m:
                    raise AssertionError(f"Forbidden term {m.group(0)!r} in formatted entry {entry['group_key']}")

    # 4. Save index, methods JSON, ATTRIBUTION.md, LICENSE.txt
    index.save(out_dir / phint.INDEX_FILE)
    methods_path = out_dir / phint.METHODS_FILE
    tmp_m = methods_path.with_suffix(".json.part")
    with open(tmp_m, "w", encoding="utf-8") as f:
        json.dump(
            {
                "edition": edition,
                "edition_label": edition_label,
                "toc_title": toc_title,
                "licence": phint.LICENCE,
                "citation": phint.CITATION,
                "built": date.today().isoformat(),
                "records": all_records,
            },
            f,
            ensure_ascii=False,
            separators=(",", ":"),
        )
    os.replace(tmp_m, methods_path)

    index_bytes = (out_dir / phint.INDEX_FILE).stat().st_size + methods_path.stat().st_size
    stats = {
        "edition": edition,
        "edition_label": edition_label,
        "monographs_total": len(items),
        "monographs_with_methods": len(records_by_sid),
        "records": len(all_records),
        "compounds": len(index),
        "entries": int(index.meta["n_entries"]),
        "skipped_entries": skipped,
        "unresolved_monographs": len(unresolved_monographs),
        "charge_method": method,
        "charge_fallbacks": fallbacks,
        "pubchem_requests": resolver.requests,
        "index_seconds": time.time() - started_idx,
        "seconds": time.time() - started,
        "index_bytes": index_bytes,
    }
    write_attribution_and_license(out_dir, stats, edition, edition_label)
    return stats


def setup(
    *,
    accept_non_commercial: bool = False,
    force: bool = False,
    redownload: bool = False,
    workers: int | None = None,
    fetch_workers: int = 4,
    method: str | None = None,
    clean: bool = False,
    out_dir: Path | None = None,
) -> Path:
    confirm_non_commercial_license(accept_non_commercial)
    out = Path(out_dir) if out_dir else phint.phint_dir()
    if phint.installed(out) and not force:
        print(f"WHO Ph.Int. index already exists in {out} (use --force to rebuild).")
        return out

    started = time.time()
    edition = detect_edition()
    print(f"Detected WHO Ph.Int. edition: {edition} ({phint.BASE_URL}{edition}/)", flush=True)
    raw_dir = out / "raw"
    toc, items, docs = fetch_toc_and_monographs(
        edition, raw_dir, fetch_workers=fetch_workers, redownload=redownload,
    )
    workers = workers or max(1, min(4, (os.cpu_count() or 2) - 1))
    stats = build_from_docs(toc, items, docs, edition, out, method=method, workers=workers)
    if clean:
        shutil.rmtree(raw_dir, ignore_errors=True)
        print(f"Removed cached raw monograph files in {raw_dir}.", flush=True)

    print(
        f"WHO Ph.Int. ({stats['edition_label']}, {stats['edition']}): "
        f"{stats['records']} LC / GC methods across {stats['monographs_with_methods']} monographs, "
        f"{stats['compounds']} unique compounds, {stats['entries']} compound-method entries "
        f"({stats['index_bytes'] / 1e6:.2f} MB) in {time.time() - started:.1f} s; "
        f"charge classes: {stats['charge_method']}"
        + (f" ({stats['charge_fallbacks']} fallbacks)" if stats["charge_fallbacks"] else ""),
        flush=True,
    )
    print(f"Licence: {phint.LICENCE} — see {out / 'ATTRIBUTION.md'} and {out / 'LICENSE.txt'}.", flush=True)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description=(
            "Opt-in non-commercial setup for WHO International Pharmacopoeia (Ph.Int. 13th ed., 2025). "
            "Licensed under CC BY-NC-SA 3.0 IGO (non-commercial use only)."
        )
    )
    ap.add_argument(
        "--accept-non-commercial-license",
        action="store_true",
        help="explicitly confirm non-commercial use under WHO CC BY-NC-SA 3.0 IGO (required in non-interactive runs)",
    )
    ap.add_argument("--force", action="store_true", help="rebuild the index even if already installed (reuses cached downloads)")
    ap.add_argument("--redownload", action="store_true", help="re-download TOC and monograph JS files from digicollections.net/phint/")
    ap.add_argument("--workers", type=int, default=None, help="processes for compound descriptor computation")
    ap.add_argument("--fetch-workers", type=int, default=4, help="concurrent HTTP workers for polite WHO fetching (default: 4, max: 6)")
    ap.add_argument("--functional-groups", action="store_true", help="use functional-group charge classes even if MolGpKa is installed")
    ap.add_argument("--clean", action="store_true", help="delete cached raw monograph JSON files after building the index")
    ap.add_argument("--out-dir", type=Path, default=None, help="override output directory (default: ~/.mzdesk/data/methods/phint)")
    args = ap.parse_args(argv)
    setup(
        accept_non_commercial=args.accept_non_commercial_license,
        force=args.force,
        redownload=args.redownload,
        workers=args.workers,
        fetch_workers=args.fetch_workers,
        method=ci.METHOD_FG if args.functional_groups else None,
        clean=args.clean,
        out_dir=args.out_dir,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
