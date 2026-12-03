"""Tests for server-side SEO & AI-discoverability: robots.txt, sitemap.xml, llms.txt, llms-full.txt, and SPA HTML metadata."""
import json
import re
import urllib.robotparser
import xml.etree.ElementTree as ET

import pytest
from fastapi.testclient import TestClient

from mzdesk import __version__, spec
from mzdesk.api import app as app_module
from mzdesk.api import security, seo

client = TestClient(app_module.app)

# Capture the true release deferred sets at import time (before conftest.py's held_back_pages_on clears them).
_REAL_DEFERRED_SUBGROUPS = spec.DEFERRED_SUBGROUPS
_REAL_DEFERRED_MODULES = spec.DEFERRED_MODULES

_MINIMAL_INDEX = """<!doctype html>
<html lang="en">
  <head>
    <meta charset="UTF-8" />
    <meta name="viewport" content="width=device-width, initial-scale=1.0" />
    <title>mzDesk</title>
    <script>window.__t = 1;</script>
  </head>
  <body>
    <div id="root"></div>
    <script>window.__s = 1;</script>
  </body>
</html>
"""

_PREPOPULATED_INDEX = """<!doctype html>
<html lang="en">
  <head>
    <meta charset="UTF-8" />
    <meta name="viewport" content="width=device-width, initial-scale=1.0" />
    <title>mzDesk — Default Title</title>
    <meta name="description" content="Default description." />
    <link rel="canonical" href="https://mzdesk.com/" />
    <meta property="og:title" content="mzDesk" />
    <meta property="og:description" content="Default OG." />
    <meta property="og:image" content="https://mzdesk.com/og-image.png" />
    <meta name="twitter:card" content="summary_large_image" />
    <script type="application/ld+json">{"@context":"https://schema.org","@type":"WebSite"}</script>
    <script>window.__t = 1;</script>
  </head>
  <body>
    <div id="root"></div>
    <script>window.__s = 1;</script>
  </body>
</html>
"""


@pytest.fixture
def release_scope(monkeypatch):
    """Restore the real deferred module/subgroup sets so release-visibility assertions match production."""
    monkeypatch.setattr(spec, "DEFERRED_SUBGROUPS", _REAL_DEFERRED_SUBGROUPS)
    monkeypatch.setattr(spec, "DEFERRED_MODULES", _REAL_DEFERRED_MODULES)


def _extract_json_ld(html: str) -> list[dict]:
    blocks = re.findall(r'<script\s+type="application/ld\+json">(.*?)</script>', html, re.S)
    return [json.loads(b) for b in blocks]


def test_general_pages_stay_in_sync_with_app():
    assert tuple(seo.GENERAL_PAGE_TITLES) == app_module.GENERAL_PAGES


# ---------------------------------------------------------------- robots.txt
def test_robots_txt_allows_search_and_ai_crawlers_and_blocks_internal_routes():
    r = client.get("/robots.txt")
    assert r.status_code == 200
    assert r.headers["content-type"].startswith("text/plain")
    assert r.headers["cache-control"] == "public, max-age=3600"
    assert r.headers["x-content-type-options"] == "nosniff"

    head = client.head("/robots.txt")
    assert head.status_code == 200 and head.content == b""

    body = r.text
    assert "User-agent: *" in body
    assert "Sitemap: https://mzdesk.com/sitemap.xml" in body
    for bot in ("Googlebot", "Bingbot", "OAI-SearchBot", "GPTBot", "ChatGPT-User", "ClaudeBot",
                "Claude-SearchBot", "Claude-User", "PerplexityBot", "Perplexity-User",
                "Google-Extended", "Applebot", "Applebot-Extended", "Amazonbot", "Bytespider",
                "CCBot", "Meta-ExternalAgent"):
        assert f"User-agent: {bot}" in body

    rp = urllib.robotparser.RobotFileParser()
    rp.parse(body.splitlines())
    for agent in ("*", "GPTBot", "OAI-SearchBot", "ClaudeBot", "PerplexityBot", "Googlebot"):
        for allowed in ("/", "/modules/ms2_fragments", "/pipelines/lipid_fragments", "/docs/faq", "/llms.txt"):
            assert rp.can_fetch(agent, allowed), (agent, allowed)
        for blocked in ("/api/spec", "/stats", "/reports", "/dev/blocks", "/download/x.whl", "/lib/3Dmol-min.js"):
            assert not rp.can_fetch(agent, blocked), (agent, blocked)


# ---------------------------------------------------------------- sitemap.xml
def test_sitemap_xml_is_valid_and_covers_only_active_public_routes(release_scope):
    r = client.get("/sitemap.xml")
    assert r.status_code == 200
    assert r.headers["content-type"].startswith("application/xml")
    assert r.headers["cache-control"] == "public, max-age=3600"
    assert client.head("/sitemap.xml").status_code == 200

    root = ET.fromstring(r.text)
    ns = {"sm": "http://www.sitemaps.org/schemas/sitemap/0.9"}
    urls = root.findall("sm:url", ns)
    locs = [u.findtext("sm:loc", default="", namespaces=ns) for u in urls]
    assert len(locs) == len(set(locs)), "sitemap URLs must be unique"

    for u in urls:
        lastmod = u.findtext("sm:lastmod", default="", namespaces=ns)
        assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", lastmod), lastmod
        assert u.findtext("sm:changefreq", default="", namespaces=ns) in {"daily", "weekly", "monthly", "yearly"}
        prio = float(u.findtext("sm:priority", default="-1", namespaces=ns))
        assert 0.0 <= prio <= 1.0

    loc_set = set(locs)
    for expected in (
        "https://mzdesk.com/",
        "https://mzdesk.com/docs",
        "https://mzdesk.com/llms.txt",
        "https://mzdesk.com/pipelines/lipid_fragments",
        "https://mzdesk.com/pipelines/esi_ms2_annotation",
        "https://mzdesk.com/modules/ms2_fragments",
        "https://mzdesk.com/modules/identity",
        "https://mzdesk.com/docs/faq",
        "https://mzdesk.com/docs/overview",
        "https://mzdesk.com/docs/lipid_fragments",
        "https://mzdesk.com/docs/ms2_fragments",
    ):
        assert expected in loc_set

    # Deferred modules and internal pages must not appear.
    for excluded in ("mrm", "icp_isotopes", "icp_sp", "met_shift", "stability", "nca"):
        assert f"https://mzdesk.com/modules/{excluded}" not in loc_set
        assert f"https://mzdesk.com/docs/{excluded}" not in loc_set
    for internal in ("/stats", "/reports", "/dev/blocks", "/api/"):
        assert not any(internal in loc for loc in locs), internal


# ---------------------------------------------------------------- llms.txt & llms-full.txt
def test_llms_txt_and_llms_full_txt_are_clean_and_complete(release_scope):
    r = client.get("/llms.txt")
    assert r.status_code == 200
    assert r.headers["content-type"].startswith("text/markdown")
    assert r.headers["cache-control"] == "public, max-age=3600"
    assert client.head("/llms.txt").status_code == 200

    txt = r.text
    assert txt.startswith("# mzDesk\n")
    assert "fig:" not in txt
    for needle in (
        "https://mzdesk.com/pipelines/lipid_fragments",
        "https://mzdesk.com/modules/ms2_fragments",
        "https://mzdesk.com/docs/faq",
        "https://mzdesk.com/llms-full.txt",
        "https://mzdesk.com/sitemap.xml",
        "https://github.com/Bowen999/mzDesk",
    ):
        assert needle in txt
    assert "/modules/icp_isotopes" not in txt
    assert "/modules/mrm" not in txt

    rf = client.get("/llms-full.txt")
    assert rf.status_code == 200
    assert rf.headers["content-type"].startswith("text/markdown")
    assert client.head("/llms-full.txt").status_code == 200

    full = rf.text
    assert "fig:" not in full
    assert "Each module group has its own colour" not in full
    assert "](/docs/" not in full, "relative docs links should be expanded to absolute URLs"
    assert "https://mzdesk.com/docs/local-version" in full
    assert "Lipid Fragment Explanation" in full
    assert "Fragment Explanation" in full
    assert "Do I need an account?" in full
    assert "/modules/icp_isotopes" not in full
    assert "/modules/met_shift" not in full


# ---------------------------------------------------------------- render_spa_html
@pytest.mark.parametrize("template", [_MINIMAL_INDEX, _PREPOPULATED_INDEX], ids=["minimal", "prepopulated"])
def test_render_spa_html_home_has_single_title_and_software_schema(template, release_scope):
    out = seo.render_spa_html(template, "")
    assert len(re.findall(r"<title\b[^>]*>.*?</title>", out, re.S | re.I)) == 1
    assert len(re.findall(r'<meta\b[^>]*name="description"', out, re.I)) == 1
    assert len(re.findall(r'<link\b[^>]*rel="canonical"', out, re.I)) == 1
    assert len(re.findall(r'<meta\b[^>]*property="og:title"', out, re.I)) == 1

    assert "<title>mzDesk — Small-Molecule &amp; Lipid Mass Spectrometry Workbench</title>" in out
    assert '<link rel="canonical" href="https://mzdesk.com/" />' in out
    assert '<meta property="og:image" content="https://mzdesk.com/og-image.png" />' in out
    assert '<meta property="og:image:width" content="1200" />' in out
    assert '<meta property="og:image:height" content="630" />' in out
    assert '<meta name="twitter:card" content="summary_large_image" />' in out
    assert 'name="robots"' not in out

    schemas = _extract_json_ld(out)
    assert len(schemas) == 1
    app_ld = schemas[0]
    assert "SoftwareApplication" in app_ld["@type"] and "WebApplication" in app_ld["@type"]
    assert app_ld["applicationCategory"] == "ScientificApplication"
    assert app_ld["isAccessibleForFree"] is True
    assert app_ld["offers"]["price"] == "0"
    assert app_ld["softwareVersion"] == __version__
    assert app_ld["codeRepository"] == "https://github.com/Bowen999/mzDesk"
    assert len(app_ld["featureList"]) >= 4

    assert '<div id="root"><div class="seo-fallback">' in out
    assert 'href="/pipelines/lipid_fragments"' in out
    assert 'href="/modules/ms2_fragments"' in out
    assert 'href="/docs/faq"' in out
    assert "fig:" not in out


def test_render_spa_html_pipeline_and_module_pages(release_scope):
    pipe_html = seo.render_spa_html(_PREPOPULATED_INDEX, "pipelines/lipid_fragments")
    assert len(re.findall(r"<title\b", pipe_html, re.I)) == 1
    assert "<title>Lipid Fragment Explanation — mzDesk</title>" in pipe_html
    assert '<link rel="canonical" href="https://mzdesk.com/pipelines/lipid_fragments" />' in pipe_html
    schemas = _extract_json_ld(pipe_html)
    assert [s["@type"] for s in schemas] == ["WebApplication", "BreadcrumbList"]
    assert '<div id="root"><div class="seo-fallback">' in pipe_html
    assert "Lipid Fragment Explanation" in pipe_html and "fig:" not in pipe_html

    mod_html = seo.render_spa_html(_PREPOPULATED_INDEX, "/modules/ms2_fragments")
    assert len(re.findall(r"<title\b", mod_html, re.I)) == 1
    assert "<title>Fragment Explanation — mzDesk</title>" in mod_html
    assert '<link rel="canonical" href="https://mzdesk.com/modules/ms2_fragments" />' in mod_html
    schemas = _extract_json_ld(mod_html)
    assert [s["@type"] for s in schemas] == ["WebApplication", "BreadcrumbList"]
    assert 'href="/docs/ms2_fragments"' in mod_html


def test_render_spa_html_docs_and_faq_json_ld(release_scope):
    docs_html = seo.render_spa_html(_MINIMAL_INDEX, "docs")
    assert '<link rel="canonical" href="https://mzdesk.com/docs" />' in docs_html
    assert [s["@type"] for s in _extract_json_ld(docs_html)] == ["TechArticle", "BreadcrumbList"]
    assert '<div id="root"><div class="seo-fallback">' in docs_html and "fig:" not in docs_html

    overview_html = seo.render_spa_html(_MINIMAL_INDEX, "docs/overview")
    assert "<title>Overview — mzDesk Docs</title>" in overview_html
    assert '<link rel="canonical" href="https://mzdesk.com/docs/overview" />' in overview_html
    assert [s["@type"] for s in _extract_json_ld(overview_html)] == ["TechArticle", "BreadcrumbList"]
    assert "fig:" not in overview_html
    assert "Each module group has its own colour" not in overview_html

    faq_html = seo.render_spa_html(_PREPOPULATED_INDEX, "docs/faq")
    assert "<title>FAQ — mzDesk Docs</title>" in faq_html
    assert '<link rel="canonical" href="https://mzdesk.com/docs/faq" />' in faq_html
    schemas = _extract_json_ld(faq_html)
    assert [s["@type"] for s in schemas] == ["FAQPage", "BreadcrumbList"]
    entities = schemas[0]["mainEntity"]
    assert len(entities) >= 16
    for q in entities:
        assert q["@type"] == "Question" and q["name"].endswith("?")
        ans = q["acceptedAnswer"]["text"]
        assert q["acceptedAnswer"]["@type"] == "Answer" and len(ans) > 15
        assert "](" not in ans and "fig:" not in ans

    # Nested inline code inside markdown link renders cleanly without leftover placeholder tokens.
    local_html = seo.render_spa_html(_MINIMAL_INDEX, "docs/local-version")
    assert "\x00TOK" not in local_html
    assert '<a href="/docs/cli#download-components"><code>mzdesk setup</code></a>' in local_html


@pytest.mark.parametrize("path", [
    "stats",
    "/stats",
    "reports",
    "dev/blocks",
    "modules/icp_isotopes",
    "docs/icp_isotopes",
    "%00",
    "a\x00b",
    "../../etc/passwd",
    pytest.param("a" * 5000, id="5000-chars"),
    'modules/"><script>alert(1)</script>',
    'docs/</script><img src=x onerror=alert(1)>',
])
def test_render_spa_html_internal_deferred_and_malformed_paths_are_safe_noindex(path, release_scope):
    out = seo.render_spa_html(_PREPOPULATED_INDEX, path)
    assert '<meta name="robots" content="noindex, nofollow" />' in out
    assert 'rel="canonical"' not in out
    assert _extract_json_ld(out) == []
    assert "<script>alert(1)</script>" not in out
    assert "onerror=alert" not in out
    assert "etc/passwd" not in out


def test_json_ld_escapes_closing_script_tag_with_valid_json():
    payload = {"text": "</script><script>alert(1)</script><!--x"}
    tag = seo._json_ld_script(payload)
    assert "</script><script>" not in tag
    assert "<!--" not in tag
    assert "\\u003c" in tag
    parsed = _extract_json_ld(tag)
    assert parsed == [payload]


def test_all_public_meta_descriptions_are_complete_and_within_limit(release_scope):
    routes = (
        ["/", "/docs"]
        + [f"/pipelines/{p['id']}" for p in seo._active_pipelines()]
        + [f"/modules/{m['id']}" for m in seo._active_modules()]
        + [f"/docs/{pid}" for pid in seo.GENERAL_PAGE_TITLES]
        + [f"/docs/{p['id']}" for p in seo._active_pipelines()]
        + [f"/docs/{m['id']}" for m in seo._active_modules()]
    )
    for route in routes:
        desc = seo._route_meta(route)["description"]
        assert 20 <= len(desc) <= 165, (route, len(desc), desc)
        assert not desc.endswith("…"), (route, desc)
        assert " in mzDesk:" not in desc, (route, desc)


def test_security_csp_ignores_json_ld_but_hashes_executable_inline_scripts():
    hashes = security.inline_script_hashes(_PREPOPULATED_INDEX)
    assert len(hashes) == 2
    assert all(h.startswith("'sha256-") for h in hashes)


def test_live_spa_route_injects_seo_and_caches_static_assets(release_scope):
    if not (app_module.STATIC / "index.html").is_file():
        pytest.skip("frontend not built (mzdesk/static/index.html missing)")
    r = client.get("/docs/faq")
    assert r.status_code == 200
    assert r.headers["content-type"].startswith("text/html")
    assert r.headers["cache-control"] == "no-cache"
    assert "<title>FAQ — mzDesk Docs</title>" in r.text
    assert '<div id="root"><div class="seo-fallback">' in r.text
    assert len(re.findall(r"<title\b", r.text, re.I)) == 1
    assert "script-src 'self' 'sha256-" in r.headers["content-security-policy"]
    assert client.head("/docs/faq").status_code == 200

    if (app_module.STATIC / "favicon.svg").is_file():
        fav = client.get("/favicon.svg")
        assert fav.status_code == 200
        assert fav.headers["cache-control"] == "public, max-age=86400"
