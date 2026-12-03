import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { dirname, join } from "node:path";
import { after, test } from "node:test";
import { fileURLToPath } from "node:url";
import { React, startSsr } from "./ssr-helper.mjs";

const webRoot = dirname(dirname(fileURLToPath(import.meta.url)));
const ssr = await startSsr("figure-legend");
const { FigureView, legendSwatchColor } = await ssr.load("/src/components/Figure.tsx");
const { OutputBlock } = await ssr.load("/src/components/Outputs.tsx");
const { darkColors } = await ssr.load("/src/darkColors.ts");
const { setDictionary, setLang } = await ssr.load("/src/i18n/index.ts");
const { ReportModeContext } = await ssr.load("/src/report/mode.ts");
const { setThemePref } = await ssr.load("/src/themeMode.ts");
after(() => {
  setThemePref("light");
  setLang("en");
  return ssr.close();
});

const h = React.createElement;
const SAMPLE_SVG = '<svg xmlns="http://www.w3.org/2000/svg" width="400" height="200"><circle cx="50" cy="50" r="14" fill="#95ACE7"/><circle cx="100" cy="50" r="14" fill="#A5D0CB"/><circle cx="150" cy="50" r="14" fill="#C0B3E3"/><circle cx="200" cy="50" r="14" fill="#DF9DCC"/></svg>';
const SAMPLE_LEGEND = [
  { key: "db", color: "#95ACE7", label: "C=C position assumed" },
  { key: "fg", color: "#A5D0CB", label: "Group position assumed" },
  { key: "split", color: "#C0B3E3", label: "Chains split by default rule" },
  { key: "sn", color: "#DF9DCC", label: "sn position assumed" },
];
const EXPECTED_DARK = { db: "#576484", fg: "#5F7676", split: "#6C6782", sn: "#7C5C77" };

test("SVG figure without legend renders inside .fig-svg-stage without a legend footer", () => {
  setThemePref("light");
  setLang("en");
  const html = ssr.render(FigureView, { data: { svg: SAMPLE_SVG } });
  assert.match(html, /^<div class="fig-svg-stage"><img class="fig-img svg"/);
  assert.doesNotMatch(html, /fig-svg-wrap|fig-legend/);

  const emptyLegend = ssr.render(FigureView, { data: { svg: SAMPLE_SVG, legend: [] } });
  assert.doesNotMatch(emptyLegend, /fig-legend/);
});

test("SVG figure with legend renders accessible HTML legend bar with matching light swatches", () => {
  setThemePref("light");
  setLang("en");
  const html = ssr.render(FigureView, { data: { svg: SAMPLE_SVG, legend: SAMPLE_LEGEND } });
  assert.match(html, /<div class="fig-svg-wrap"><div class="fig-svg-stage"><img class="fig-img svg"/);
  assert.match(html, /<ul class="fig-legend" role="list" aria-label="Legend">/);
  assert.equal((html.match(/class="fig-legend-item" role="listitem"/g) ?? []).length, 4);
  for (const item of SAMPLE_LEGEND) {
    assert.ok(html.includes(`<span class="fig-legend-label">${item.label}</span>`), `label ${item.label} rendered`);
    assert.ok(html.includes(`background-color:${item.color}`), `light swatch ${item.color} rendered`);
  }
});

test("dark mode transforms legend swatch colours via darkColors to match the recoloured SVG", () => {
  setThemePref("dark");
  setLang("en");
  try {
    const html = ssr.render(FigureView, { data: { svg: SAMPLE_SVG, legend: SAMPLE_LEGEND } });
    const imgMatch = /src="data:image\/svg\+xml;charset=utf-8,([^"]+)"/.exec(html);
    assert.ok(imgMatch, "renders data URL SVG");
    const decodedSvg = decodeURIComponent(imgMatch[1]);
    for (const item of SAMPLE_LEGEND) {
      const darkHex = darkColors(item.color, false);
      assert.equal(darkHex, EXPECTED_DARK[item.key], `balanced dark halo for ${item.key}`);
      assert.equal(legendSwatchColor(item.color, true), darkHex);
      assert.ok(html.includes(`background-color:${darkHex}`), `dark swatch ${darkHex} rendered for ${item.key}`);
      assert.ok(decodedSvg.includes(darkHex), `dark SVG contains matching ${item.key} highlight hex`);
    }
  } finally {
    setThemePref("light");
  }
});

test("HTML legend localizes all four legend labels and aria-label when language switches", () => {
  setThemePref("light");
  const zh = JSON.parse(readFileSync(join(webRoot, "src/i18n/locales/zh.json"), "utf8"));
  setDictionary("zh", zh);
  setLang("zh");
  try {
    const html = ssr.render(FigureView, { data: { svg: SAMPLE_SVG, legend: SAMPLE_LEGEND } });
    assert.ok(html.includes(`aria-label="${zh.Legend}"`), "legend aria-label localized");
    for (const item of SAMPLE_LEGEND) {
      assert.ok(zh[item.label], `zh.json translates ${item.label}`);
      assert.ok(html.includes(`<span class="fig-legend-label">${zh[item.label]}</span>`), `renders localized ${item.label}`);
    }
    // Custom unknown label passes through cleanly
    const custom = ssr.render(FigureView, { data: { svg: SAMPLE_SVG, legend: [{ key: "x", color: "#B5C9F6", label: "Custom highlight" }] } });
    assert.ok(custom.includes(`<span class="fig-legend-label">Custom highlight</span>`));
  } finally {
    setLang("en");
  }
});

test("report mode inherits the HTML legend bar cleanly inside a figure OutputBlock", () => {
  setThemePref("light");
  setLang("en");
  const block = { id: "structure", type: "figure", label: "Illustrative structure" };
  const data = { svg: SAMPLE_SVG, legend: SAMPLE_LEGEND.slice(0, 2) };
  const html = ssr.render(() => h(
    ReportModeContext.Provider,
    { value: { maxRows: 500, track() {} } },
    h(OutputBlock, { block, data, status: "none" }),
  ));
  assert.match(html, /<div class="fig-label">Illustrative structure/);
  assert.match(html, /<ul class="fig-legend" role="list" aria-label="Legend">/);
  assert.equal((html.match(/class="fig-legend-item"/g) ?? []).length, 2);
  assert.ok(html.includes("C=C position assumed"));
  assert.ok(html.includes("Group position assumed"));
});

test("theme.css defines the legend divider, centered flex layout, swatch border and print fidelity", () => {
  const css = readFileSync(join(webRoot, "src/theme.css"), "utf8");
  assert.match(css, /\.fig-legend\s*\{[^}]*display:\s*flex[^}]*flex-wrap:\s*wrap[^}]*justify-content:\s*center/);
  assert.match(css, /\.fig-legend\s*\{[^}]*border-top:\s*1px solid var\(--line\)/);
  assert.match(css, /\.fig-legend-swatch\s*\{[^}]*border:\s*1px solid var\(--fig-swatch-border\)[^}]*print-color-adjust:\s*exact/);
  assert.match(css, /--fig-swatch-border:/);
});
