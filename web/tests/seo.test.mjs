import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { dirname, join } from "node:path";
import { after, test } from "node:test";
import { fileURLToPath } from "node:url";
import vm from "node:vm";
import { startSsr } from "./ssr-helper.mjs";

const webRoot = dirname(dirname(fileURLToPath(import.meta.url)));
const html = readFileSync(join(webRoot, "index.html"), "utf8");
const bareScripts = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map(m => m[1]);

const ssr = await startSsr("seo");
const { pageTitle } = await ssr.load("/src/App.tsx");
after(() => ssr.close());

const spec = {
  pipelines: [
    { id: "esi_ms2_annotation", title: "MS/MS Annotation" },
    { id: "lipid_fragments", title: "Lipid Fragment Explanation" },
  ],
  modules: [
    { id: "identity", title: "Identity" },
    { id: "ms2_fragments", title: "Fragment Explanation" },
  ],
};

test("index.html keeps default SEO title/description, 2 bare inline scripts, and the html.js anti-flash rule", () => {
  assert.equal(bareScripts.length, 2, "keep exactly 2 bare <script> tags for splash.test.mjs and CSP hashes");
  assert.match(html, /<title>mzDesk — Small-Molecule &amp; Lipid Mass Spectrometry Tools<\/title>/);
  assert.match(html, /<meta name="description" content="Free, no-code web and offline desktop tools[^"]+" \/>/);
  assert.match(html, /html\.js \.seo-fallback \{ display: none; \}/);
  assert.match(html, /<div id="root"><\/div>/);
});

test("the head inline script marks html.js before first paint even when web storage is blocked", () => {
  for (const blocked of [false, true]) {
    const root = { className: "", setAttribute() {} };
    const thrower = { getItem() { throw new Error("blocked"); }, setItem() { throw new Error("blocked"); } };
    const store = {};
    const sandbox = {
      document: { documentElement: root },
      localStorage: blocked ? thrower : { getItem: () => null },
      sessionStorage: blocked ? thrower : { getItem: k => store[k] ?? null, setItem: (k, v) => { store[k] = v; } },
    };
    vm.createContext(sandbox);
    vm.runInContext(bareScripts[0], sandbox);
    assert.match(root.className, /\bjs\b/);
  }
});

test("web/public/og-image.png is a crisp 1200x630 PNG under 150 KB", () => {
  const buf = readFileSync(join(webRoot, "public", "og-image.png"));
  assert.deepEqual([...buf.subarray(0, 8)], [0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a], "valid PNG signature");
  assert.equal(buf.toString("ascii", 12, 16), "IHDR");
  const width = buf.readUInt32BE(16);
  const height = buf.readUInt32BE(20);
  assert.equal(width, 1200);
  assert.equal(height, 630);
  assert.ok(buf.length < 150 * 1024, `expected og-image.png < 150 KB, got ${(buf.length / 1024).toFixed(1)} KB`);
});

test("pageTitle formats module, workflow, docs, localized, and fallback routes naturally", () => {
  assert.equal(pageTitle("/modules/identity", spec), "Identity — mzDesk");
  assert.equal(pageTitle("/modules/ms2_fragments/", spec), "Fragment Explanation — mzDesk");
  assert.equal(pageTitle("/modules/unknown", spec), "mzDesk");

  assert.equal(pageTitle("/pipelines/lipid_fragments", spec), "Lipid Fragment Explanation — mzDesk");
  assert.equal(pageTitle("/pipelines/unknown", spec), "mzDesk");

  assert.equal(pageTitle("/docs", spec), "Docs — mzDesk");
  assert.equal(pageTitle("/docs/overview", spec), "Overview — mzDesk Docs");
  assert.equal(pageTitle("/docs/faq", spec), "FAQ — mzDesk Docs");
  assert.equal(pageTitle("/docs/faq/", spec), "FAQ — mzDesk Docs");
  assert.equal(pageTitle("/docs/lipid_fragments", spec), "Lipid Fragment Explanation — mzDesk Docs");
  assert.equal(pageTitle("/docs/ms2_fragments", spec), "Fragment Explanation — mzDesk Docs");
  assert.equal(pageTitle("/docs/unknown", spec), "Docs — mzDesk");

  assert.equal(pageTitle("/", spec), "mzDesk");
  assert.equal(pageTitle("/stats", spec), "mzDesk");
  assert.equal(pageTitle("/reports", spec), "mzDesk");
  assert.equal(pageTitle("/dev/blocks", spec), "mzDesk");
  assert.equal(pageTitle("/modules/identity", null), "mzDesk");

  const localized = { modules: [{ id: "identity", title: "化合物信息" }], pipelines: [] };
  assert.equal(pageTitle("/modules/identity", localized), "化合物信息 — mzDesk");
});
