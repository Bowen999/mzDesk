import { useMemo, useRef, useState } from "react";
import { runDetectabilityBatch } from "../api";
import { useT } from "../i18n";
import type { BatchResult, BatchRow, Spec } from "../types";
import { useNetworkGuard } from "./NetworkDialog";
import { StructureHover } from "./StructureHover";

export type BatchTarget = "targeted_method" | "platform_fit" | "separation" | "adducts";

const SAMPLE_BATCH = [
  "Name\tSMILES",
  "Caffeine\tCN1C=NC2=C1C(=O)N(C(=O)N2C)C",
  "Ibuprofen\tCC(C)Cc1ccc(cc1)C(C)C(=O)O",
  "D-Glucose\tOC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
  "Cholesterol\tC[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C",
  "PFOS\tO=S(=O)(O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F",
].join("\n");

const DEFAULT_ADDITIVES = [
  "Formic acid",
  "Ammonium formate + Formic acid",
  "Ammonium formate",
  "Ammonium acetate + Acetic acid",
  "Ammonium acetate",
  "Acetic acid",
  "Ammonium bicarbonate / NH4OH",
  "TFA (0.1%)",
  "None",
];

const DEFAULT_INSTRUMENTS = ["Any", "LC-MS (ESI)", "LC-MS (APCI / APPI)", "GC-MS"];

function countLines(text: string): number {
  const lines = text.split(/\r?\n/).map(s => s.trim()).filter(s => s && !s.startsWith("#"));
  if (lines.length > 1 && /^(name|compound|smiles|structure|inchi|label|id)\b/i.test(lines[0])) {
    return lines.length - 1;
  }
  return lines.length;
}

function mightNeedNetwork(text: string, enrichNames: boolean): boolean {
  if (enrichNames) return true;
  const lines = text.split(/\r?\n/).map(s => s.trim()).filter(s => s && !s.startsWith("#"));
  for (const ln of lines.slice(0, 50)) {
    const parts = ln.split(/\t|,/);
    const candidate = (parts.length >= 2 ? parts[1] : parts[0]).trim();
    if (!candidate || /^(name|compound|smiles|structure|inchi|label|id)$/i.test(candidate)) continue;
    if (candidate.startsWith("InChI=")) continue;
    // Plain alphabetic words with spaces or hyphens are usually names needing online lookup
    if (/^[A-Za-z][A-Za-z0-9\s,'-]{2,}$/.test(candidate) && !/[=#()\[\]@\\/]/.test(candidate)) {
      return true;
    }
  }
  return false;
}

function downloadFile(file: { name: string; content: string; mime?: string }) {
  const url = URL.createObjectURL(new Blob([file.content], { type: file.mime ?? "text/plain;charset=utf-8" }));
  const a = document.createElement("a");
  a.href = url;
  a.download = file.name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function verdictTone(verdict: string, status: string): string {
  if (status === "error" || verdict === "Error" || verdict === "Unlikely" || verdict === "No" || verdict === "poor") return "bad";
  if (verdict === "Yes" || verdict === "good" || verdict === "high") return "good";
  if (verdict === "Possible" || verdict === "possible" || verdict === "medium") return "warn";
  return "neutral";
}

export function BatchPanel({
  target,
  spec,
  onOpenSingle,
}: {
  target: BatchTarget;
  spec: Spec;
  onOpenSingle: (smiles: string) => void;
}) {
  const t = useT();
  const guard = useNetworkGuard();
  const fileRef = useRef<HTMLInputElement | null>(null);
  const limits = spec.batch_limits ?? { smiles: spec.hosted ? 100 : 500, names: spec.hosted ? 30 : 100 };

  const [text, setText] = useState("");
  const [additive, setAdditive] = useState("Formic acid");
  const [ph, setPh] = useState(target === "separation" ? "2.7" : "");
  const [alkali, setAlkali] = useState(true);
  const [instrument, setInstrument] = useState("Any");
  const [ionMode, setIonMode] = useState("Positive");
  const [enrichNames, setEnrichNames] = useState(false);

  const [busy, setBusy] = useState(false);
  const [error, setError] = useState("");
  const [netNote, setNetNote] = useState("");
  const [result, setResult] = useState<BatchResult | null>(null);
  const [filterText, setFilterText] = useState("");
  const [statusFilter, setStatusFilter] = useState("all");

  const lineCount = useMemo(() => countLines(text), [text]);

  const handleUpload = async (files: FileList | null) => {
    const f = files?.[0];
    if (!f) return;
    if (f.size > 2_000_000) {
      setError(t("Choose a file of at most 2 MB."));
      return;
    }
    try {
      const content = await f.text();
      setText(content);
      setError("");
    } catch {
      setError(t("Could not read the file. Please choose it again."));
    } finally {
      if (fileRef.current) fileRef.current.value = "";
    }
  };

  const runBatch = async () => {
    if (busy) return;
    if (!text.trim()) {
      setError(t("Enter at least one compound (one SMILES, InChI or name per line)."));
      return;
    }
    setError("");
    setNetNote("");

    let allowNetwork = true;
    if (!spec.hosted && mightNeedNetwork(text, enrichNames)) {
      const allowed = await guard.confirm([
        t("Compound names or database IDs in your batch will be resolved online via PubChem."),
      ]);
      if (!allowed) {
        allowNetwork = false;
        setNetNote(t("Internet search is off: only SMILES and InChI rows will be processed."));
      }
    }

    setBusy(true);
    try {
      const options: Record<string, any> = {};
      if (target === "targeted_method") {
        options.additive = additive;
        if (ph.trim() !== "") options.ph = Number(ph);
        options.alkali = alkali;
        options.instrument = instrument;
        options.enrich_names = enrichNames;
      } else if (target === "separation") {
        options.ph = ph.trim() !== "" ? Number(ph) : 2.7;
      } else if (target === "adducts") {
        options.ion_mode = ionMode;
        options.additive = additive;
        if (ph.trim() !== "") options.ph = Number(ph);
        options.alkali = alkali;
      }
      const res = await runDetectabilityBatch({ target, text, options, allow_network: allowNetwork });
      setResult(res);
      setFilterText("");
      setStatusFilter("all");
    } catch (e: any) {
      setError(e?.message || String(e));
    } finally {
      setBusy(false);
    }
  };

  const filteredRows = useMemo(() => {
    if (!result) return [];
    const needle = filterText.trim().toLowerCase();
    return result.rows.filter((r: BatchRow) => {
      if (statusFilter === "error" && r.status !== "error") return false;
      if (statusFilter === "yes" && r.verdict !== "Yes") return false;
      if (statusFilter === "possible" && r.verdict !== "Possible") return false;
      if (statusFilter === "unlikely" && r.verdict !== "Unlikely") return false;
      if (needle) {
        const hay = (r.cells.join(" ") + " " + r.smiles).toLowerCase();
        if (!hay.includes(needle)) return false;
      }
      return true;
    });
  }, [result, filterText, statusFilter]);

  return (
    <div className="batch-panel">
      <div className="panel">
        <div className="batch-head">
          <span className="batch-limits">
            {t("Limits: up to {smiles} SMILES / InChI or {names} names per batch", { smiles: limits.smiles, names: limits.names })}
          </span>
          {lineCount > 0 && (
            <span className={"batch-count" + (lineCount > limits.smiles ? " over" : "")}>
              {t("{n} compounds", { n: lineCount })}
            </span>
          )}
        </div>

        <label className="field wide">
          <span className="field-label-text">{t("Compound list (one per line, or Name + SMILES CSV/TSV)")}</span>
          <textarea
            className="mono batch-textarea"
            rows={7}
            placeholder={t("Paste SMILES, InChI, compound names, or two columns: Name<tab>SMILES")}
            value={text}
            onChange={e => setText(e.target.value)}
          />
        </label>

        {target !== "platform_fit" && (
          <div className="fields batch-options">
            {target === "adducts" && (
              <div className="field">
                <span className="field-label-text">{t("Ion mode")}</span>
                <div className="radio-row">
                  {([["Positive", t("Positive")], ["Negative", t("Negative")], ["Both", t("Both")]] as const).map(([m, label]) => (
                    <label key={m}>
                      <input type="radio" name="batch-ion-mode" checked={ionMode === m} onChange={() => setIonMode(m)} /> {label}
                    </label>
                  ))}
                </div>
              </div>
            )}

            {(target === "targeted_method" || target === "adducts") && (
              <label className="field">
                <span className="field-label-text">{t("Mobile phase additive")}</span>
                <select value={additive} onChange={e => setAdditive(e.target.value)}>
                  {DEFAULT_ADDITIVES.map(a => <option key={a} value={a}>{t(a)}</option>)}
                </select>
              </label>
            )}

            <label className="field">
              <span className="field-label-text">{target === "separation" ? t("Mobile phase pH") : t("Mobile phase pH (optional)")}</span>
              <input
                type="number"
                min={0}
                max={14}
                step={0.1}
                placeholder={target === "separation" ? "2.7" : t("Auto")}
                value={ph}
                onChange={e => setPh(e.target.value)}
              />
            </label>

            {target === "targeted_method" && (
              <label className="field">
                <span className="field-label-text">{t("Instrument")}</span>
                <select value={instrument} onChange={e => setInstrument(e.target.value)}>
                  {DEFAULT_INSTRUMENTS.map(inst => <option key={inst} value={inst}>{t(inst)}</option>)}
                </select>
              </label>
            )}

            {(target === "targeted_method" || target === "adducts") && (
              <label className="field check">
                <span className="check-line">
                  <input type="checkbox" checked={alkali} onChange={e => setAlkali(e.target.checked)} /> {t("Sodium / potassium present")}
                </span>
              </label>
            )}

            {target === "targeted_method" && (
              <label className="field check">
                <span className="check-line">
                  <input type="checkbox" checked={enrichNames} onChange={e => setEnrichNames(e.target.checked)} /> {t("Look up PubChem names for SMILES (slower)")}
                </span>
              </label>
            )}
          </div>
        )}

        <div className="actions">
          <button type="button" className="btn" disabled={busy} aria-busy={busy} onClick={runBatch}>
            {busy ? <><span className="spinner" aria-hidden="true" />{t("Running batch…")}</> : t("Run batch")}
          </button>
          <input ref={fileRef} type="file" accept=".csv,.tsv,.txt" style={{ display: "none" }} onChange={e => void handleUpload(e.target.files)} />
          <button type="button" className="btn secondary" disabled={busy} onClick={() => fileRef.current?.click()}>
            {t("Upload CSV / TSV")}
          </button>
          <button type="button" className="btn secondary" disabled={busy} onClick={() => { setText(SAMPLE_BATCH); setError(""); }}>
            {t("Load sample batch")}
          </button>
          <button type="button" className="btn ghost" disabled={busy} onClick={() => { setText(""); setResult(null); setError(""); setNetNote(""); }}>
            {t("Clear")}
          </button>
          {netNote && <span className="msg">{netNote}</span>}
        </div>
      </div>

      {error && <div className="alert error" role="alert">{error}</div>}

      {result && (
        <div className="batch-results">
          <div className="cards metric batch-summary">
            <div className="card"><div className="card-label">{t("Total")}</div><div className="card-value">{result.summary.total}</div></div>
            <div className="card"><div className="card-label">{t("Succeeded")}</div><div className="card-value">{result.summary.succeeded}</div></div>
            {result.summary.failed > 0 && (
              <div className="card"><div className="card-label">{t("Errors")}</div><div className="card-value">{result.summary.failed}</div></div>
            )}
            {target === "targeted_method" && (
              <>
                <div className="card"><div className="card-label">{t("Yes")}</div><div className="card-value">{result.summary.yes ?? 0}</div></div>
                <div className="card"><div className="card-label">{t("Possible")}</div><div className="card-value">{result.summary.possible ?? 0}</div></div>
                <div className="card"><div className="card-label">{t("Unlikely")}</div><div className="card-value">{result.summary.unlikely ?? 0}</div></div>
              </>
            )}
            <div className="card"><div className="card-label">{t("Elapsed")}</div><div className="card-value">{result.summary.elapsed_s} s</div></div>
          </div>

          <div className="batch-toolbar">
            <div className="batch-filters">
              <input
                type="search"
                className="batch-search"
                placeholder={t("Filter batch rows…")}
                value={filterText}
                onChange={e => setFilterText(e.target.value)}
              />
              <div className="quick-pills">
                <button type="button" className={"quick-pill" + (statusFilter === "all" ? " on" : "")} onClick={() => setStatusFilter("all")}>{t("All")}</button>
                {target === "targeted_method" && (
                  <>
                    <button type="button" className={"quick-pill" + (statusFilter === "yes" ? " on" : "")} onClick={() => setStatusFilter("yes")}>{t("Yes")}</button>
                    <button type="button" className={"quick-pill" + (statusFilter === "possible" ? " on" : "")} onClick={() => setStatusFilter("possible")}>{t("Possible")}</button>
                    <button type="button" className={"quick-pill" + (statusFilter === "unlikely" ? " on" : "")} onClick={() => setStatusFilter("unlikely")}>{t("Unlikely")}</button>
                  </>
                )}
                {result.summary.failed > 0 && (
                  <button type="button" className={"quick-pill" + (statusFilter === "error" ? " on" : "")} onClick={() => setStatusFilter("error")}>{t("Errors")}</button>
                )}
              </div>
            </div>
            <div className="download-list">
              {result.downloads.map(f => (
                <button key={f.name} type="button" className="btn secondary" onClick={() => downloadFile(f)}>
                  {t("Download {name}", { name: f.name })}
                </button>
              ))}
            </div>
          </div>

          <div className="table-wrap wide">
            <table className="out-table">
              <thead>
                <tr>
                  {result.columns.map(col => <th key={col}>{t(col)}</th>)}
                  <th>{t("Action")}</th>
                </tr>
              </thead>
              <tbody>
                {filteredRows.length === 0 ? (
                  <tr><td colSpan={result.columns.length + 1} className="empty">{t("No batch rows match this filter.")}</td></tr>
                ) : filteredRows.map(r => (
                  <tr key={r.index} className={r.status === "error" ? "batch-row-error" : undefined}>
                    {r.cells.map((cell, ci) => (
                      <td key={ci}>
                        {ci === 1 && r.smiles ? (
                          <StructureHover smiles={r.smiles}>{cell}</StructureHover>
                        ) : (target === "targeted_method" && ci === 4) || (r.status === "error" && ci === r.cells.length - 1) ? (
                          <span className={"badge tone-" + verdictTone(r.verdict, r.status)}>{cell}</span>
                        ) : cell}
                      </td>
                    ))}
                    <td className="nowrap">
                      {r.smiles && (
                        <button type="button" className="link-btn" onClick={() => onOpenSingle(r.smiles)}>
                          {t("Open")}
                        </button>
                      )}
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        </div>
      )}
      {guard.dialog}
    </div>
  );
}
