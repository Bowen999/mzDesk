import { useEffect, useMemo, useState } from "react";
import type React from "react";
import { specContext, useT } from "../i18n";
import { useReportMode } from "../report/mode";
import type { Block, BlockData, CardValue, Cell, Help, ReferenceBlockData, ReferenceTarget, Row } from "../types";
import "../outputs-v2.css";
import { ChipList, Chips, FilterField, GroupTable, PageNav, Portal, Reaction, RowsTable, isChipList, nowrapColumns, numericColumns, rowSearchText } from "./Blocks";
import { CompoundCompare } from "./CompoundCompare";
import { FigureView } from "./Figure";
import { CopyButton, FormatsBlock } from "./Formats";
import { FragmentProvider } from "./FragmentDialog";
import { GroupMap } from "./GroupMap";
import { ReferenceSelectionContext, type ReferenceSelection } from "./referenceContext";
import { ReferenceSpectrum } from "./ReferenceSpectrum";
import { HelpButton, RichText, emphasize, helpLines } from "./Help";

/** 一个输出块。有数据就画结果；没数据时画格式（空表只有表头，卡片是 —，图是虚线框）。
 *  status：pending = 还没运行；none = 运行了但这个块没有结果；off = 这个块还没接引擎。
 *
 *  Generic blocks (data contracts: components/Blocks.tsx header, spec helpers in mzdesk/spec.py):
 *  every block takes `help` (spec) + data.help (runtime) -> a "?" popover after its title; new types: portal, chips, reaction, grouptable;
 *  extended: table (rich cells, row help, count pill, data.columns overriding the spec columns), cards (style "metric", per-item help), notes (collapsed). */
type Status = "pending" | "none" | "off";

/** Block title row: title, optional count pill, "?" (help from spec + runtime + `extra`), optional "not connected yet" tag.
 *  A block with help but no title still gets a bare "?" row. */
function Title({ block, data, status, extra }: { block: Block; data?: BlockData; status?: Status; extra?: string[] }) {
  const t = useT();
  const lines = helpLines(block.help, data?.help, extra);
  if (!block.title && !lines.length) return null;
  const count = data?.count;
  return (
    <h4 className="out-title">
      {block.title}
      {count !== undefined && count !== null && <span className="count-pill">{count}</span>}
      <HelpButton lines={lines} label={block.title ? t("Help: {name}", { name: block.title }) : t("Help")} />
      {status === "off" && <span className="tag">{t("not connected yet")}</span>}
    </h4>);
}

/** The optional one-line note a table / grouptable block carries under its title (e.g. where the data came from); on screen and in the report. */
export function BlockNote({ note }: { note?: string }) {
  return note ? <p className="out-note"><RichText text={note} /></p> : null;
}

function cardParts(v: CardValue | undefined): [string, string | undefined, string[]] {
  if (v === undefined) return ["—", undefined, []];
  return typeof v === "string" ? [v, undefined, []] : [v.value, v.note, helpLines(v.help)];
}

const FOLD_AT = 14;                 // a table longer than this shows its first FOLD_SHOW rows and a button for the rest
const FOLD_SHOW = 8;

/** A long table without its own pages: the first rows, then "Show all N rows". Short tables are never folded. */
function FoldedTable({ rows, ...rest }: { columns: string[]; rows: Row[]; rowHelp?: boolean; columnHelp?: Record<string, Help>; empty: string; compact?: boolean }) {
  const t = useT();
  const [all, setAll] = useState(false);
  useEffect(() => setAll(false), [rows]);
  const { numeric, nowrap } = useMemo(() => {       // over every row, so "Show all" does not move a column
    const numeric = numericColumns(rest.columns.length, rows);
    return { numeric, nowrap: nowrapColumns(rest.columns.length, rows, numeric) };
  }, [rest.columns.length, rows]);
  return (
    <>
      <RowsTable {...rest} rows={all ? rows : rows.slice(0, FOLD_SHOW)} numeric={numeric} nowrap={nowrap} />
      <button type="button" className="fold-more" aria-expanded={all} onClick={() => setAll(v => !v)}>{all ? t("Show fewer rows") : t("Show all {n} rows", { n: rows.length })}</button>
    </>
  );
}

/** Pagination and search operate only on the rows returned for the preview, never on the full download. */
function ResultTable({ block, data, empty }: { block: Block; data?: BlockData; empty: string }) {
  const t = useT();
  const report = useReportMode();
  const rows = data?.rows ?? [];
  const columns = data?.columns ?? block.columns ?? [];
  const size = block.page_size && block.page_size > 0 ? block.page_size : 0;
  const isMethodTable = block.id === "exact" && columns.length === 6;
  const [page, setPage] = useState(0);
  const [filter, setFilter] = useState("");
  const [methodQuick, setMethodQuick] = useState<"all" | "ms" | "rp" | "hilic" | "gc">("all");
  const [hideVoid, setHideVoid] = useState(false);
  useEffect(() => { setPage(0); setFilter(""); setMethodQuick("all"); setHideVoid(false); }, [data]);
  // which columns are numbers (right-aligned) is decided over every preview row, so paging or filtering never moves a column
  const { numeric, nowrap } = useMemo(() => {
    const numeric = numericColumns(columns.length, rows);
    return { numeric, nowrap: nowrapColumns(columns.length, rows, numeric) };
  }, [columns.length, rows]);
  if (!size) {
    const props = { columns, rows, rowHelp: block.row_help, columnHelp: block.column_help, empty, compact: block.compact };
    return !report && rows.length > FOLD_AT ? <FoldedTable {...props} /> : <RowsTable {...props} numeric={numeric} nowrap={nowrap} />;
  }
  if (report) {         // no pages, no filter: every row (RowsTable caps a very long table and says so)
    const count = typeof data?.count === "number" ? data.count : rows.length;
    return <div className="result-table">
      {count > rows.length && <p className="result-table-note">{t("Preview: first {shown} of {total} results.", { shown: rows.length, total: count.toLocaleString("en-US") })}</p>}
      <RowsTable columns={columns} rows={rows} rowHelp={block.row_help} columnHelp={block.column_help} empty={empty} compact={block.compact} numeric={numeric} nowrap={nowrap} />
    </div>;
  }
  const searchable = rowSearchText;
  const needle = filter.trim().toLocaleLowerCase();
  const filtered = rows.filter(row => {
    const txt = searchable(row);
    if (needle && !txt.includes(needle)) return false;
    if (isMethodTable) {
      if (hideVoid && txt.includes("(void?)")) return false;
      if (methodQuick === "ms" && !/\b(ms|hrms|esi|apci|qtof|orbitrap|tof|qqq|mass)\b/.test(txt)) return false;
      if (methodQuick === "rp" && !/\b(c18|c8|rp|ods|t3|pfp|phenyl|biphenyl|l1\b|l7\b|l11\b)\b/.test(txt)) return false;
      if (methodQuick === "hilic" && !/\b(hilic|amide|zic|amino|silica|diol|l3\b|l8\b|l114)\b/.test(txt)) return false;
      if (methodQuick === "gc" && !/\b(gc|fid|ei|db-|hp-|rtx-|inertcap|ov-101|ov-17|ov-225|wax|capillary|kovats|fame)\b/.test(txt)) return false;
    }
    return true;
  });
  const pages = Math.max(1, Math.ceil(filtered.length / size));
  const current = Math.min(page, pages - 1);
  const start = current * size;
  const total = typeof data?.count === "number" ? data.count : rows.length;
  const limited = total > rows.length;
  const controls = rows.length > size || (isMethodTable && rows.length > 1);
  const hasActiveFilter = !!needle || methodQuick !== "all" || hideVoid;
  const range = { from: start + 1, to: Math.min(start + size, filtered.length), total: filtered.length };
  return <div className="result-table">
    {controls && <div className="result-table-tools">
      <FilterField label={t("Filter preview")} placeholder={t("Search these rows")} ariaLabel={block.title ? t("Filter {name} preview", { name: block.title }) : t("Filter table preview")}
        value={filter} onChange={v => { setFilter(v); setPage(0); }} />
      {isMethodTable && (
        <div className="quick-pills method-quick">
          {([["all", t("All")], ["ms", t("MS only")], ["rp", "RP"], ["hilic", "HILIC"], ["gc", "GC"]] as const).map(([key, label]) => (
            <button key={key} type="button" className={"quick-pill" + (methodQuick === key ? " on" : "")}
              onClick={() => { setMethodQuick(key); setPage(0); }}>{label}</button>
          ))}
          <label className="quick-check">
            <input type="checkbox" checked={hideVoid} onChange={e => { setHideVoid(e.target.checked); setPage(0); }} />
            {t("Hide void RT")}
          </label>
        </div>
      )}
      <span className="result-table-count" aria-live="polite">
        {filtered.length ? (hasActiveFilter ? t("{from}–{to} of {total} matching preview rows", range) : t("{from}–{to} of {total} preview rows", range))
          : hasActiveFilter ? t("No matching preview rows") : t("No preview rows")}
      </span>
    </div>}
    {limited && <p className="result-table-note">{t("Preview: first {shown} of {total} results. Filtering only searches this preview.", { shown: rows.length, total: total.toLocaleString() })}</p>}
    <RowsTable key={`${current}:${needle}:${methodQuick}:${hideVoid}`} columns={columns} rows={filtered.slice(start, start + size)} rowHelp={block.row_help} columnHelp={block.column_help}
      empty={hasActiveFilter ? t("No preview rows match this filter.") : empty} compact={block.compact} numeric={numeric} nowrap={nowrap} />
    {rows.length > size && <PageNav current={current} pages={pages} label={block.title ? t("{name} pages", { name: block.title }) : t("Table pages")} onPage={setPage} />}
  </div>;
}

export function OutputBlock({ block, data, status }: { block: Block; data?: BlockData; status: Status }) {
  const t = useT();
  const report = useReportMode();
  const empty = status === "none" ? t("no result") : status === "off" ? t("not connected yet") : t("empty");
  const shown = data ? undefined : status;
  switch (block.type) {
    case "heading": return <h4 className="out-title">{block.title}<HelpButton lines={helpLines(block.help, data?.help)} label={t("Help: {name}", { name: block.title ?? "" })} /></h4>;
    case "table": {
      const list = !!data?.rows && !block.page_size && isChipList(data.columns ?? block.columns ?? [], data.rows);
      return (
        <div className="out">
          <Title block={block} data={data} status={shown} />
          <BlockNote note={data?.note} />
          {list ? <ChipList rows={data!.rows!} column={(data!.columns ?? block.columns ?? [])[0]} />
            : <FragmentProvider query={data?.fragments}><ResultTable block={block} data={data} empty={empty} /></FragmentProvider>}
          {block.caption && <small>{block.caption}</small>}
        </div>);
    }
    case "grouptable": return (
      <div className="out">
        <Title block={block} data={data} status={shown} />
        <BlockNote note={data?.note} />
        {data?.groups?.length ? <GroupTable columns={block.columns!} groups={data.groups} rowHelp={block.row_help} pageSize={block.page_size} compact={block.compact} name={block.title} /> : <div className="placeholder-box">{empty}</div>}
        {block.caption && <small>{block.caption}</small>}
      </div>);
    case "cards": return (
      <div className="out">
        <Title block={block} data={data} status={shown} />
        <div className={"cards" + (block.style === "metric" ? " metric" : "")}>{block.items!.filter(it => !(it.optional && data && data.values?.[it.label] === undefined)).map(it => {
          const [value, note, vhelp] = cardParts(data?.values?.[it.label]);
          const lines = helpLines(it.help, vhelp);
          const label = t(it.label, specContext(block.id, it.label));          // a cards label stays English in the spec (it is the key into the run's values): the dictionary translates it here
          return (
            <div className={"card" + (data ? "" : " blank")} key={it.label}>
              <div className="card-label">{label}<HelpButton lines={lines} label={t("Help: {name}", { name: label })} /></div>
              <div className="card-value">{value}</div>
              {(note ?? it.unit) && <div className="card-unit">{note ?? it.unit}</div>}
            </div>);
        })}</div>
      </div>);
    case "portal": return (
      <div className="out">
        <Title block={block} data={data} status={shown} />
        {data?.tiles?.length ? <Portal tiles={data.tiles} /> : <div className="placeholder-box">{empty}</div>}
      </div>);
    case "chips": return (
      <div className="out">
        <Title block={block} data={data} status={shown} />
        {data?.chips?.length ? <Chips chips={data.chips} /> : <div className="placeholder-box">{empty}</div>}
      </div>);
    case "reaction":
      // after a run with no options there is nothing to draw: render nothing, not even the title (before the run the title is the format preview)
      if ((!!data || status === "none") && !data?.options?.length) return null;
      return (
      <div className="out">
        <Title block={block} data={data} status={shown} />
        {data?.options?.length
          // the report has no option buttons: every option, each with its label
          ? report ? data.options.map((o, i) => <div key={i}><div className="fig-label"><RichText text={o.label} /></div><Reaction svg={data.svg} options={[o]} /></div>)
            : <Reaction svg={data.svg} options={data.options} />
          : <div className="placeholder-box">{empty}</div>}
      </div>);
    case "groupmap": return (
      <div className="out">
        <Title block={block} data={data} status={shown} />
        {data?.found?.length && data.svg
          // the report cannot pick a group: one panel per group
          ? report ? data.found.map((g, i) => <GroupMap key={i} svg={data.svg!} found={[g]} />) : <GroupMap svg={data.svg} found={data.found} />
          : <div className="placeholder-box">{empty}</div>}
      </div>);
    case "figure":
      if (data) return (
        <div className="out">
          <div className="fig-label">{block.label}<HelpButton lines={helpLines(block.help, data.help)} label={t("Help: {name}", { name: block.label ?? "" })} /></div>
          <FigureView data={data} />
        </div>);
      return <div className="out placeholder-box">[{empty}] {block.label}</div>;
    case "compare": return (
      <div className="out">
        <Title block={block} data={data} status={shown} />
        {data?.compounds?.length ? <CompoundCompare items={data.compounds} /> : <div className="placeholder-box">{empty}</div>}
      </div>);
    case "code": return (
      <div className="out">
        <h4 className="out-title">{block.title ?? block.label}<HelpButton lines={helpLines(block.help, data?.help)} label={t("Help: {name}", { name: block.title ?? block.label ?? "" })} />{data?.text && <CopyButton text={data.text} />}</h4>
        <pre className="code">{data?.text ?? `— ${block.label} (${empty}) —`}</pre>
      </div>);
    case "formats": return <FormatsBlock block={block} data={data} empty={empty} />;
    case "refspectrum": {
      const ref = data as unknown as ReferenceBlockData | undefined;
      return (
        <div className="out">
          <Title block={block} data={data} status={shown} />
          {ref?.record ? <ReferenceSpectrum data={ref} /> : <div className="placeholder-box">{empty}</div>}
        </div>);
    }
    case "downloads": return (
      <div className="out">
        <Title block={block} data={data} status={shown} />
        <div className="download-list">{data?.files?.map(file => <button key={file.name} type="button" className="btn secondary" onClick={() => {
          const url = URL.createObjectURL(new Blob([file.content], { type: file.mime ?? "text/plain;charset=utf-8" }));
          const a = document.createElement("a"); a.href = url; a.download = file.name; a.click();
          setTimeout(() => URL.revokeObjectURL(url), 1000);
        }}>{t("Download {name}", { name: file.name })}</button>)}</div>
      </div>);
    case "notes": {
      const items = data?.items ?? [];
      if (block.collapsed) {
        // collapsed: the items live in the "?" next to the title; without a title, a small "Details" disclosure.
        // After a run with no items there is nothing to show: render nothing, not even the title. (Before the run the title is the format preview.)
        const ran = !!data || status === "none";
        if (ran && !items.length) return null;
        if (block.title && !report) return <div className="out"><Title block={block} data={data} status={shown} extra={items} /></div>;
        const lines = helpLines(block.help, data?.help);
        if (!items.length && !lines.length) return null;
        return (
          <div className="out">
            <details className="out-details">
              <summary>{block.title || t("Details")}</summary>
              <ul className="notes">{[...lines, ...items].map((t, i) => <li key={i}><RichText text={emphasize(t)} /></li>)}</ul>
            </details>
          </div>);
      }
      return (
        <div className="out">
          <Title block={block} data={data} status={shown} />
          {items.length ? <ul className="notes">{items.map((t, i) => <li key={i}><RichText text={emphasize(t)} /></li>)}</ul> : <div className="placeholder-box">{empty}</div>}
        </div>);
    }
    case "button": return <button className="btn secondary" disabled>{block.label}</button>;
    default: return <div className="out">unknown block {block.type}</div>;
  }
}

/** Where a block sits in the results grid and how loud it is.
 *  span: "full" = whole width; "half" = shares a row with another half block on wide screens (spec `span` wins).
 *  tier: "hero" = metric cards, no frame (they sit right under the verdict); "card" = framed (figures, wide tables, tiles);
 *        "quiet" = no frame, just a title and a hairline (chips, notes, short tables, lists of short values).
 *  `data` (after a run) lets a list adapt to its length: a short list of chips shares a row, a long one takes the whole width. */
export function blockLayout(b: Block, d?: BlockData): { span: "half" | "full"; tier: "hero" | "card" | "quiet" } {
  const columns = d?.columns ?? b.columns ?? [];
  const list = b.type === "table" && !b.page_size && !!d?.rows && isChipList(columns, d.rows);
  const narrowTable = (b.type === "table") && columns.length <= 3;
  const tier = b.type === "cards" ? "hero" : narrowTable || b.type === "chips" || b.type === "notes" || b.type === "downloads" ? "quiet" : "card";
  const span = b.span ?? (list ? (d!.rows!.length > 24 ? "full" : "half") : narrowTable || b.type === "chips" || b.type === "notes" ? "half" : "full");
  return { span, tier };
}

/** No rows / chips / tiles / items: after a run such a block is hidden instead of showing an empty frame. */
function isEmpty(b: Block, d: BlockData): boolean {
  switch (b.type) {
    case "table": return !(d.rows?.length);
    case "grouptable": return !(d.groups?.length);
    case "chips": return !(d.chips?.length);
    case "portal": return !(d.tiles?.length);
    case "reaction": return !(d.options?.length);
    case "notes": return !(d.items?.length) && !helpLines(d.help).length;
    // a tab with only a reason (Structure as CXSMILES) still counts
    case "formats": return ![d, ...(d.sets ?? [])].some(s => Object.keys(s.formats ?? {}).length || Object.keys(s.reasons ?? {}).length);
    case "compare": return !(d.compounds?.length);
    case "groupmap": return !(d.found?.length);
    case "downloads": return !d.files?.length;
    case "refspectrum": return !(d as unknown as ReferenceBlockData).record;
    case "code": return !d.text;
    default: return false;
  }
}

/** Grey stand-in for a block before the run (or while it runs): its title and the rough shape of its content. */
function Skeleton({ block }: { block: Block }) {
  const title = block.title ?? block.label;
  const shape = block.type === "figure" || block.type === "refspectrum" ? <div className="sk sk-figure" />
    : block.type === "cards" ? <div className="sk-cards">{(block.items ?? [1, 2, 3]).slice(0, 5).map((_, i) => <div key={i} className="sk sk-card" />)}</div>
    : block.type === "chips" ? <div className="sk-row">{[56, 72, 64, 88].map((w, i) => <div key={i} className="sk sk-pill" style={{ width: w }} />)}</div>
    : <div className="sk-lines"><div className="sk sk-line" /><div className="sk sk-line" /><div className="sk sk-line short" /></div>;
  return <div className="out skeleton" aria-hidden="true">{title && <div className="out-title">{title}</div>}{shape}</div>;
}

/** 一组输出块。outputs 为 null = 还没运行。live = 模块已接引擎（没 id 的块标成 not connected yet）。
 *  Live module: before the run every block is a skeleton (busy = shimmering); after it, blocks without results are hidden.
 *  Placeholder module (live = false): the blocks show their format, as before. */
export function OutputList({ blocks, exclude = [], hide = [], outputs = null, live = false, busy = false }:
  { blocks: Block[]; exclude?: string[]; hide?: string[]; outputs?: Record<string, BlockData> | null; live?: boolean; busy?: boolean }) {
  const report = useReportMode();
  // the report is a file: "Download" and placeholder buttons would do nothing (the files are in report.json)
  // hide: block ids that say nothing the page does not already say (see coveredCards)
  const shown = blocks.filter(b => (!b.key || !exclude.includes(b.key)) && !(b.id && hide.includes(b.id)) && !(report && (b.type === "downloads" || b.type === "button")));
  const skeleton = live && (busy || !outputs);
  // Reference Spectra: a click on a table row picks the record the Selected spectrum block shows; a new run goes back to the run's own record
  const refBlock = shown.find(b => b.type === "refspectrum" && b.id);
  const runRecord = refBlock && outputs ? (outputs[refBlock.id!] as unknown as ReferenceBlockData | undefined)?.record : undefined;
  const [picked, setPicked] = useState<{ target: ReferenceTarget; n: number } | null>(null);
  useEffect(() => setPicked(null), [outputs]);
  const selection = useMemo<ReferenceSelection | null>(() => {
    if (report || !runRecord || busy) return null;
    return { current: picked?.target ?? { library: runRecord.library, row: runRecord.row, accession: runRecord.accession },
      select: target => setPicked(prev => ({ target, n: (prev?.n ?? 0) + 1 })), picked: picked?.n ?? 0 };
  }, [report, runRecord, busy, picked]);
  let n = 0;
  return (
    <ReferenceSelectionContext.Provider value={selection}>
    <div className={"outputs" + (skeleton ? " is-skeleton" : "") + (busy ? " is-busy" : "") + (outputs && !busy ? " has-data" : "")}>
      {shown.map((b, i) => {
        const data = b.id && outputs ? outputs[b.id] : undefined;
        const { span, tier } = blockLayout(b, data);
        const cls = `block span-${span} tier-${tier}`;
        if (skeleton) {
          if (b.type === "heading" || b.type === "button" || (b.type === "notes" && b.collapsed)) return null;
          return <div key={b.id ?? i} className={cls}><Skeleton block={b} /></div>;
        }
        const status: Status = live && !b.id ? "off" : outputs ? "none" : "pending";
        if (live && outputs && (status === "none" && !data || data && isEmpty(b, data))) return null;
        const el = <OutputBlock block={b} data={data} status={status} />;
        return <div key={b.id ?? i} className={cls} style={{ "--i": n++ } as React.CSSProperties}>{el}</div>;
      })}
    </div>
    </ReferenceSelectionContext.Provider>
  );
}

/** Ids of the cards blocks whose every value is already written in the verdict: the page says it once (the verdict, which is the one that is stressed). */
export function coveredCards(blocks: Block[], outputs: Record<string, BlockData> | null | undefined, verdict: string | null | undefined): string[] {
  if (!verdict || !outputs) return [];
  const plain = verdict.replace(/<[^>]+>/g, "");
  return blocks.filter(b => {
    if (b.type !== "cards" || !b.id) return false;
    const values = Object.values(outputs[b.id]?.values ?? {}).map(v => (typeof v === "string" ? v : v.value)).filter(v => v && v !== "—");
    return values.length > 0 && values.every(v => plain.includes(v));
  }).map(b => b.id as string);
}
