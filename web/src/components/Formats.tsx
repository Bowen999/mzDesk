import { useEffect, useState } from "react";
import { useT, type TFn } from "../i18n";
import { useReportMode } from "../report/mode";
import type { Block, BlockData, FormatSet } from "../types";
import { HelpButton, helpLines } from "./Help";
import { MiddleEllipsis } from "./MiddleEllipsis";

/** The formats block (Outputs.tsx) and its Copy button; the Selected spectrum block of Reference Spectra (ReferenceSpectrum.tsx) shows the same block. */
export function CopyButton({ text }: { text: string }) {
  const t = useT();
  const [done, setDone] = useState(false);
  return <button type="button" className="copy" onClick={() => navigator.clipboard?.writeText(text).then(() => { setDone(true); setTimeout(() => setDone(false), 1200); })}>{done ? t("Copied") : t("Copy")}</button>;
}

/** The reason sentences of Structure as CXSMILES (CX_REASON_TEXT in mzdesk/lipid/texts.py; the no-structure sentences of illustrate() in
 *  mzdesk/api/runners/lipid.py). A reason is shown through t(); these literal t() calls let extract-i18n.mjs list them in source/ui.json. */
export const reasonSentences = (t: TFn) => [
  t("The name gives only the sum composition, not the chains."),
  t("The name does not give the type of every oxygen."),
  t("The name does not say which chain is which (ether, sphingoid base, N-acyl, acid or alcohol)."),
  t("The name does not give the full head group."),
  t("The drawing uses a stand-in for the sugar the name gives."),
  t("The name does not say which OH carries the ester."),
  t("Positions or C=C geometry in the name cannot be written."),
  t("The glycerol positions of the chains cannot be written for this name."),
  t("A group position is given on a chain whose C=C positions are not."),
  t("An epoxide, COOH or aldehyde group without a position cannot be written."),
  t("Branched chains cannot be written."),
  t("No structure template for this lipid class."),
  t("No structure can be written for this name."),
  t("No illustrative structure for this lipid class."),
  t("Branched chain: structure not drawn."),
  t("No illustrative structure for this name."),
];

/** A tab's label: the two tabs of Structure as CXSMILES are translated; a format name (SMILES, MSP, Peak list) is shown as the run wrote it. */
function tabLabel(name: string, t: TFn): string {
  switch (name) {
    case "Illustrative": return t("Illustrative");
    case "From the name": return t("From the name");
    default: return name;
  }
}

const has = (o: Record<string, string> | undefined, key: string) => !!o && Object.prototype.hasOwnProperty.call(o, key);

/** The tabs of one set, in order: `order` first (a name with neither a text nor a reason is skipped), then any other format, then any other reason. */
export function formatTabs(set: Pick<FormatSet, "formats" | "order" | "reasons">): string[] {
  const listed = new Set([...Object.keys(set.formats ?? {}), ...Object.keys(set.reasons ?? {})]);
  return [...new Set([...(set.order ?? []).filter(n => listed.has(n)), ...listed])];
}

/** 同一内容的多种格式：一排小标签 + 一个代码框；记住上次选的标签。
 *  Several compounds (Structure & formats) add a compound tab row; the format tab stays selected when switching.
 *  A tab in `reasons` has no text: it shows the sentence why, muted, without the code box or Copy. */
export function FormatsBlock({ block, data, empty }: { block: Block; data?: BlockData; empty: string }) {
  const t = useT();
  const report = useReportMode();
  const [tab, setTab] = useState("");
  const [setIndex, setSetIndex] = useState(0);
  useEffect(() => setSetIndex(0), [data]);
  const sets = data?.sets ?? [];
  const single: FormatSet = { label: "", formats: data?.formats ?? {}, order: data?.order, reasons: data?.reasons };
  const active = sets.length ? (sets[Math.min(setIndex, sets.length - 1)] ?? sets[0]) : single;
  const names = formatTabs(active);
  // the tab picked last; else the first one with a text
  const cur = names.includes(tab) ? tab : (names.find(n => has(active.formats, n)) ?? names[0]);
  const text = cur !== undefined && has(active.formats, cur) ? active.formats[cur] : undefined;
  const reason = cur !== undefined && text === undefined && has(active.reasons, cur) ? active.reasons![cur] : undefined;
  const title = block.title ?? block.label;
  // the report has no tabs: every format of every compound, one after the other; a tab without text shows its reason
  if (report) return (
    <div className="out">
      <h4 className="out-title">{title}</h4>
      {(sets.length ? sets : [single]).map((set, i) => (
        <div key={i}>
          {sets.length > 1 && <div className="fig-label">{set.label}</div>}
          {formatTabs(set).map(name => <div key={name}><div className="fig-label">{tabLabel(name, t)}</div>
            {has(set.formats, name) ? <pre className="code">{set.formats[name]}</pre> : <p className="formats-reason">{t(set.reasons![name])}</p>}</div>)}
        </div>))}
    </div>);
  return (
    <div className="out">
      <h4 className="out-title">{title}<HelpButton lines={helpLines(block.help, data?.help)} label={t("Help: {name}", { name: title ?? "" })} />{text !== undefined && <CopyButton text={text} />}</h4>
      {sets.length > 1 && (
        <div className="tabs compound-tabs" role="tablist" aria-label={t("Compound")}>
          {sets.map((s, i) => <button key={`${s.label}-${i}`} type="button" role="tab" aria-selected={i === Math.min(setIndex, sets.length - 1)}
            className={"tab" + (i === Math.min(setIndex, sets.length - 1) ? " on" : "")} onClick={() => setSetIndex(i)}>
            <MiddleEllipsis text={s.label} maxWidth={216} /></button>)}
        </div>)}
      {names.length > 0 && (
        <div className="tabs" role="tablist">
          {names.map(n => <button key={n} type="button" role="tab" aria-selected={n === cur} className={"tab" + (n === cur ? " on" : "")} onClick={() => setTab(n)}>{tabLabel(n, t)}</button>)}
        </div>)}
      {reason !== undefined ? <p className="formats-reason">{t(reason)}</p> : <pre className="code">{text ?? `— ${block.label} (${empty}) —`}</pre>}
    </div>);
}
