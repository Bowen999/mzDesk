import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { readFileSync } from "node:fs";
import { dirname, join } from "node:path";
import { after, afterEach, test } from "node:test";
import { fileURLToPath } from "node:url";
import { React, startSsr } from "./ssr-helper.mjs";

// The formats block (components/Formats.tsx): a row of tabs and one code box. Lipid Short Name's Structure as CXSMILES also sends the tab order
// ("order") and tabs without text, each with the sentence why ("reasons"); the other formats blocks (Structure & formats, Reference Spectra,
// spectrum formats) send neither and look as before.
const ssr = await startSsr("formats");
const { FormatsBlock, formatTabs, reasonSentences } = await ssr.load("/src/components/Formats.tsx");
const { OutputBlock, OutputList } = await ssr.load("/src/components/Outputs.tsx");
const { MAX_REPORT_ROWS, ReportModeContext } = await ssr.load("/src/report/mode.ts");
const { setDictionary, setLang } = await ssr.load("/src/i18n/index.ts");
after(() => ssr.close());
afterEach(() => setLang("en"));

const h = React.createElement;
const here = dirname(fileURLToPath(import.meta.url));
const repo = dirname(dirname(here));
const LANGS = ["zh", "ja", "de", "fr", "es"];
const locale = lang => JSON.parse(readFileSync(join(here, `../src/i18n/locales/${lang}.json`), "utf8"));

const block = { id: "cxsmiles", type: "formats", label: "Structure as CXSMILES", title: "CXSMILES" };
const ILL = "CCCCCCCC/C=C\\CCCCCCCC(=O)OC";
const NAMED = "CCC=CCC(=O)OC |Sg:n:1:a:ht| constrain(a=14)";
const SPECIES = "The name gives only the sum composition, not the chains.";
const ORDER = ["Illustrative", "From the name"];

const Report = props => h(ReportModeContext.Provider, { value: { maxRows: MAX_REPORT_ROWS, track() {} } }, h(OutputBlock, props));
const screen = (data, b = block) => ssr.render(OutputBlock, { block: b, data, status: "none" });
const report = (data, b = block) => ssr.render(Report, { block: b, data, status: "none" });
/** The format tabs (not the compound row), the open one in brackets. */
const tabs = html => {
  const row = html.match(/<div class="tabs" role="tablist">(.*?)<\/div>/)?.[1] ?? "";
  return [...row.matchAll(/aria-selected="(true|false)"[^>]*>(.*?)<\/button>/g)].map(m => (m[1] === "true" ? `[${m[2]}]` : m[2]));
};
const labels = html => [...html.matchAll(/<div class="fig-label">(.*?)<\/div>/g)].map(m => m[1]);
const code = text => `<pre class="code">${text}</pre>`;
const reasonLine = text => `<p class="formats-reason">${text}</p>`;

test("the tabs follow data.order whatever the key order of formats; the first tab with a text is open, with Copy", () => {
  const html = screen({ order: ORDER, formats: { "From the name": NAMED, Illustrative: ILL }, reasons: {} });
  assert.deepEqual(tabs(html), ["[Illustrative]", "From the name"]);
  assert.ok(html.includes(code(ILL)));
  assert.match(html, /class="copy"/);
  assert.ok(!html.includes(NAMED), "one tab at a time");
});

test("a tab in reasons is still a tab; the first tab with a text is open even when a reason comes first", () => {
  const html = screen({ order: ORDER, formats: { "From the name": NAMED }, reasons: { Illustrative: "No illustrative structure for this lipid class." } });
  assert.deepEqual(tabs(html), ["Illustrative", "[From the name]"]);
  assert.ok(html.includes(code(NAMED)));
  assert.ok(!html.includes("No illustrative structure"), "the reason shows only when its tab is open");
});

test("an open tab without text shows its sentence, muted, outside the code box and without Copy", () => {
  const html = screen({ order: ORDER, formats: {}, reasons: { "From the name": SPECIES } });
  assert.deepEqual(tabs(html), ["[From the name]"]);
  assert.ok(html.includes(reasonLine(SPECIES)));
  assert.doesNotMatch(html, /<pre|class="copy"/);
});

test("report: every tab in order, a text in its code box and a reason as a muted line; no tabs, no Copy", () => {
  const html = report({ order: ORDER, formats: { Illustrative: ILL }, reasons: { "From the name": SPECIES } });
  assert.deepEqual(labels(html), ORDER);
  assert.ok(html.includes(code(ILL)) && html.includes(reasonLine(SPECIES)));
  assert.ok(html.indexOf(ILL) < html.indexOf(SPECIES));
  assert.doesNotMatch(html, /role="tab|class="copy"/);
});

test("the tab names and the reason are translated; the CXSMILES text is not", () => {
  setDictionary("zh", locale("zh"));
  setLang("zh");
  const data = { order: ORDER, formats: { Illustrative: ILL }, reasons: { "From the name": SPECIES } };
  const html = screen(data);
  assert.deepEqual(tabs(html), ["[示意]", "按名称"]);
  assert.ok(html.includes(code(ILL)));
  assert.match(html, /<button type="button" class="copy">复制<\/button>/);
  const rep = report(data);
  assert.deepEqual(labels(rep), ["示意", "按名称"]);
  assert.ok(rep.includes(reasonLine("该名称只给出总组成，未给出各条链。")));
  assert.ok(!rep.includes(SPECIES));
});

test("other formats blocks are unchanged: key order, format names as written (Peak list too), sets with a compound row", () => {
  setDictionary("zh", locale("zh"));
  setLang("zh");
  assert.equal(locale("zh")["Peak list"], "峰列表", "the dictionary has an entry that a format tab must not use");
  const spectrum = { id: "formats", type: "formats", label: "Cleaned spectrum in every format", title: "Formats" };
  const html = screen({ formats: { "Peak list": "69.04 18", MSP: "Num Peaks: 1", JSON: "[]" } }, spectrum);
  assert.deepEqual(tabs(html), ["[Peak list]", "MSP", "JSON"]);
  assert.ok(html.includes(code("69.04 18")));
  assert.deepEqual(labels(report({ formats: { "Peak list": "69.04 18", MSP: "Num Peaks: 1" } }, spectrum)), ["Peak list", "MSP"]);

  const compounds = { id: "formats", type: "formats", label: "Structure in every format", title: "Structure formats" };
  const sets = { sets: [{ label: "Caffeine", formats: { SMILES: "Cn1cnc2c1c(=O)n(C)c(=O)n2C", InChI: "InChI=1S/C8H10N4O2" } }, { label: "Aspirin", formats: { SMILES: "CC(=O)Oc1ccccc1C(=O)O" } }] };
  const two = screen(sets, compounds);
  assert.match(two, /class="tabs compound-tabs"/);
  assert.deepEqual(tabs(two), ["[SMILES]", "InChI"]);
  assert.ok(two.includes(code("Cn1cnc2c1c(=O)n(C)c(=O)n2C")) && !two.includes("CC(=O)Oc1ccccc1C(=O)O"));
  assert.deepEqual(labels(report(sets, compounds)), ["Caffeine", "SMILES", "InChI", "Aspirin", "SMILES"]);
});

test("formatTabs: order first (names without text or reason skipped, each once), then other formats, then other reasons", () => {
  assert.deepEqual(formatTabs({ formats: { b: "1", a: "2" } }), ["b", "a"]);
  assert.deepEqual(formatTabs({ order: ["B", "X", "A", "B"], formats: { A: "1", C: "3" }, reasons: { B: "why", D: "why" } }), ["B", "A", "C", "D"]);
  assert.deepEqual(formatTabs({ formats: {}, reasons: {} }), []);
});

test("after a live run a formats block whose only tab is a reason is shown; one with neither text nor reason is hidden", () => {
  const other = { id: "other", type: "formats", label: "Other formats", title: "Other formats" };
  const html = ssr.render(OutputList, { blocks: [block, other], live: true,
    outputs: { cxsmiles: { order: ORDER, formats: {}, reasons: { "From the name": SPECIES } }, other: { formats: {}, reasons: {} } } });
  assert.ok(html.includes(reasonLine(SPECIES)));
  assert.match(html, />CXSMILES</);
  assert.doesNotMatch(html, /Other formats/);
});

// ---------------------------------------------------------------- the real runner (needs Python; skipped when it cannot run)
const PY = String.raw`
import inspect, json, re
from mzdesk.api.runners import lipid
from mzdesk.lipid import cxsmiles, texts
from mzdesk.spec import spec
block = next(b for m in spec()["modules"] if m["id"] == "lipid_short_name" for b in m["outputs"] if b.get("id") == "cxsmiles")
runs = {n: lipid.run_lipid_short_name({"name": n})["outputs"].get("cxsmiles") for n in ("PC 16:0_18:1", "PC 34:1")}
print(json.dumps({"tabs": [cxsmiles.ILLUSTRATIVE, cxsmiles.FROM_NAME], "reasons": list(texts.CX_REASON_TEXT.values()),
                  "no_structure": re.findall(r'return None, None, \[\], "([^"]+)"', inspect.getsource(lipid.illustrate)),
                  "block": block, "runs": runs}))
`;
function lipidRun() {
  for (const python of [process.env.MZDESK_PYTHON, "/opt/anaconda3/bin/python3", "python3"].filter(Boolean)) {
    try { return JSON.parse(execFileSync(python, ["-c", PY], { cwd: repo, encoding: "utf8", maxBuffer: 64e6, stdio: ["ignore", "pipe", "ignore"] })); } catch { /* try the next */ }
  }
  return null;
}

test("every tab name and reason the runner sends is listed for translation and translated in every language; real runs draw", { timeout: 120_000 }, ctx => {
  const real = lipidRun();
  if (!real) { ctx.skip("python with mzdesk is not available"); return; }
  assert.deepEqual(real.tabs, ORDER);
  assert.ok(real.no_structure.length >= 3, "the no-structure sentences of illustrate() were found");
  const listed = new Set(reasonSentences(s => s));
  const sentences = [...real.reasons, ...real.no_structure];
  assert.deepEqual(sentences.filter(s => !listed.has(s)), [], "a reason the frontend does not list is not in source/ui.json");
  const ui = new Set(JSON.parse(readFileSync(join(here, "../src/i18n/source/ui.json"), "utf8")));
  for (const s of [...ORDER, ...sentences]) assert.ok(ui.has(s), `source/ui.json lists ${s}`);
  for (const lang of LANGS) {
    const words = locale(lang);
    assert.deepEqual([...ORDER, ...sentences].filter(s => !String(words[s] ?? "").trim()), [], `${lang}.json`);
  }

  const both = real.runs["PC 16:0_18:1"], species = real.runs["PC 34:1"];
  const html = screen(both, real.block);
  assert.deepEqual(tabs(html), ["[Illustrative]", "From the name"]);
  assert.ok(html.includes(code(both.formats.Illustrative)));
  assert.deepEqual(species.reasons, { "From the name": SPECIES });
  const rep = report(species, real.block);
  assert.deepEqual(labels(rep), ORDER);
  assert.ok(rep.includes(code(species.formats.Illustrative)) && rep.includes(reasonLine(SPECIES)));
});
