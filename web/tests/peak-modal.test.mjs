import assert from "node:assert/strict";
import { after, test } from "node:test";
import { React, startSsr } from "./ssr-helper.mjs";

const ssr = await startSsr("peak-modal");
const { RowsTable, cellKind, cellSearchText, cellText, isChipList, nowrapColumns } = await ssr.load("/src/components/Blocks.tsx");
const { FormulaText, formatSignedPpm } = await ssr.load("/src/components/PeakModal.tsx");
const { ReportModeContext } = await ssr.load("/src/report/mode.ts");
after(() => ssr.close());

const h = React.createElement;
const reportMode = { maxRows: 500, track() {} };

const diagModal = {
  mz: 184.0733, rel: 100, on: true, kind: "Diagnostic · PC headgroup", role: "diagnostic", clickable: true,
  rows: [["Ion formula", "C5H15NO4P+"], ["Theor. m/z", "184.0733"], ["Mass error", "+0.0 ppm"]],
  annotations: [{ role: "diagnostic", label: "PC head", name: "Phosphocholine headgroup", ion_type: "Headgroup", formula: "C5H15NO4P+", theo_mz: 184.0733, err_ppm: 0.0 }],
};

const kindCell = {
  kind_tags: [
    { role: "diagnostic", label: "Diagnostic · PC head", detail: "Phosphocholine headgroup" },
    { role: "fragment", label: "MetFrag fragment" },
  ],
  text: "Diagnostic · PC head; MetFrag fragment",
  modal: diagModal,
};

const tailOtherKind = {
  kind_tags: [{ role: "tail_other", label: "18:1 (other)", detail: "Other possible PC tail chain" }],
  text: "18:1 (other)",
  modal: { ...diagModal, mz: 281.2486, role: "tail_other", kind: "Class tail · 18:1 (other)" },
};

const backboneKind = {
  kind_tags: [{ role: "diagnostic", label: "PO3-", detail: "Phosphate backbone", generic_backbone: true }],
  text: "Diagnostic · PO3-",
};

const structSvgCell = {
  svg: '<svg xmlns="http://www.w3.org/2000/svg" width="120" height="80"><path d="M0 0"/></svg>',
  img: "data:image/png;base64,AA",
  smiles: "C[N+](C)(C)CCOP(=O)([O-])O",
  modal: diagModal,
};

test("cellText, cellKind, cellSearchText and isChipList handle structured kind_tags and structure cells cleanly for CSV export and filtering", () => {
  assert.equal(cellText(kindCell), "Diagnostic · PC head; MetFrag fragment");
  assert.equal(cellText({ kind_tags: [{ role: "tail_input", label: "16:0" }, { role: "tail_input", label: "12:0" }] }), "16:0 · 12:0");
  assert.equal(cellText(structSvgCell), "");
  assert.equal(cellKind(kindCell), "other");
  assert.equal(cellKind(structSvgCell), "other");
  assert.equal(cellSearchText(kindCell), "Diagnostic · PC head; MetFrag fragment");
  assert.equal(cellSearchText(structSvgCell), "");
  assert.equal(isChipList(["Kind"], [[kindCell]]), false);
  assert.equal(isChipList(["Structure"], [[structSvgCell]]), false);
});

test("nowrapColumns lets multi-tag Kind cells wrap while single short tags stay on one line", () => {
  assert.deepEqual(nowrapColumns(2, [["184.0733", tailOtherKind]]), [true, true]);
  assert.deepEqual(nowrapColumns(2, [["184.0733", kindCell]]), [true, false]);
});

test("RowsTable renders clickable SVG structure and Kind tag buttons on screen, and plain static markup in report mode", () => {
  const columns = ["Observed m/z", "Kind", "Fragment structure"];
  const rows = [
    ["184.0733", kindCell, structSvgCell],
    ["281.2486", tailOtherKind, ""],
    ["78.9591", backboneKind, { img: "data:image/png;base64,BB" }],
  ];
  const screenHtml = ssr.render(RowsTable, { columns, rows, empty: "empty" });
  assert.match(screenHtml, /class="cell-struct-btn"/);
  assert.match(screenHtml, /data:image\/svg\+xml/);
  assert.match(screenHtml, /class="cell-kind-btn"/);
  assert.match(screenHtml, /pk-role-diagnostic/);
  assert.match(screenHtml, /pk-role-diagnostic is-backbone/);
  assert.match(screenHtml, /pk-role-tail_other/);
  assert.match(screenHtml, /18:1 \(other\)/);
  assert.match(screenHtml, /class="cell-img"/, "PNG fallback renders when no SVG is present");

  const reportHtml = ssr.render(
    () => h(ReportModeContext.Provider, { value: reportMode }, h(RowsTable, { columns, rows, empty: "empty" })),
  );
  assert.doesNotMatch(reportHtml, /<button/, "report mode emits no interactive buttons");
  assert.match(reportHtml, /class="cell-svg-static"/);
  assert.match(reportHtml, /data:image\/svg\+xml/);
  assert.match(reportHtml, /pk-role-diagnostic/);
  assert.match(reportHtml, /18:1 \(other\)/);
});

test("FormulaText renders clean chemical subscripts and charge superscripts, and formatSignedPpm avoids negative zero", () => {
  assert.equal(ssr.render(FormulaText, { text: "C5H15NO4P+" }), '<span class="pm-formula">C<sub>5</sub>H<sub>15</sub>NO<sub>4</sub>P<sup>+</sup></span>');
  assert.equal(ssr.render(FormulaText, { text: "C16H31O2-" }), '<span class="pm-formula">C<sub>16</sub>H<sub>31</sub>O<sub>2</sub><sup>−</sup></span>');
  assert.equal(formatSignedPpm(0.42), "+0.4");
  assert.equal(formatSignedPpm(-1.26), "−1.3");
  assert.equal(formatSignedPpm(-0.02), "0.0");
  assert.equal(formatSignedPpm(null), "—");
});
