import { useEffect, useId, useLayoutEffect, useRef, useState, type PointerEvent } from "react";
import { createPortal } from "react-dom";
import { useT } from "../i18n";
import type { PeakAnnotation, PeakCard } from "../types";
import { CopyButton } from "./Formats";
import { fetchDepiction } from "./StructureHover";
import { ThemedSvg } from "./ThemedSvg";
import "./peak-modal.css";

export const ZOOM_MIN = 100;
export const ZOOM_MAX = 250;
export const ZOOM_STEP = 25;

/** Clamp structure zoom percentage to valid 25% increments in [100, 250]. */
export function clampZoom(v: number): number {
  if (!Number.isFinite(v)) return ZOOM_MIN;
  const snapped = Math.round(v / ZOOM_STEP) * ZOOM_STEP;
  return Math.min(ZOOM_MAX, Math.max(ZOOM_MIN, snapped));
}

const useIsoLayoutEffect = typeof window !== "undefined" ? useLayoutEffect : useEffect;

/** C5H15NO4P+ -> C₅H₁₅NO₄P⁺ with clean subscripts and trailing charge superscript. */
export function FormulaText({ text }: { text: string }) {
  const m = /^(.*?)([+-])$/.exec(text.trim());
  const body = m ? m[1] : text.trim();
  const charge = m ? m[2] : "";
  const parts = body.split(/(\d+)/).filter(Boolean);
  return (
    <span className="pm-formula">
      {parts.map((p, i) => (/^\d+$/.test(p) ? <sub key={i}>{p}</sub> : p))}
      {charge && <sup>{charge === "-" ? "−" : "+"}</sup>}
    </span>
  );
}

/** +0.4 / −0.7 / 0.0 (never −0.0). */
export function formatSignedPpm(v: number | null | undefined, digits = 1): string {
  if (v === null || v === undefined || !Number.isFinite(v)) return "—";
  const abs = Math.abs(v).toFixed(digits);
  return Number(abs) === 0 ? abs : `${v > 0 ? "+" : "−"}${abs}`;
}

/** Normalize formula for equality comparison (ignores whitespace and trailing +/- charge sign). */
export function baseFormula(f: string | null | undefined): string {
  return (f ?? "").trim().replace(/[+\-−]+$/, "").replace(/\s+/g, "");
}

const cleanVal = (v: string | null | undefined) => {
  const s = (v ?? "").trim();
  return !s || s === "—" || s === "-" ? "" : s;
};

export interface PeakRuleLine {
  ann: PeakAnnotation;
  diffTheo: boolean;
  diffFormula: boolean;
}

export interface PeakSummary {
  obsMz: string;
  theoMz: string;
  massErr: string;
  relIntensity: string;
  neutralLoss: string;
  formula: string;
  rules: PeakRuleLine[];
  extraRows: [string, string][];
}

const RE_OBS = /^observed\s*m\/z$/i;
const RE_THEO = /^theor(?:etical)?\.?\s*m\/z$/i;
const RE_ERR = /^(?:mass\s*error|[Δ∆]\s*ppm|delta\s*ppm)$/i;
const RE_REL = /^rel\.?\s*intensity/i;
const RE_NL = /^neutral\s*loss$/i;
const RE_FORMULA = /^(?:ion\s*)?formula$/i;

/**
 * Deduplicate and group a PeakCard's raw rows + lipid annotations into a single unified summary:
 * m/z (observed / theoretical / Δ ppm), signal (rel. intensity / neutral loss), formula, lipid rules
 * (omitting values already shown in the primary rows unless a secondary rule differs), and extras.
 */
export function buildPeakSummary(peak: PeakCard, dec = 4): PeakSummary {
  let obsRow = "", theoRow = "", errRow = "", relRow = "", nlRow = "", formulaRow = "";
  const extraRows: [string, string][] = [];
  for (const [rawKey, rawVal] of peak.rows ?? []) {
    const k = rawKey.trim();
    const v = cleanVal(rawVal);
    if (RE_OBS.test(k)) { if (!obsRow && v) obsRow = v; }
    else if (RE_THEO.test(k)) { if (!theoRow && v) theoRow = v; }
    else if (RE_ERR.test(k)) { if (!errRow && v) errRow = v.replace(/^-/, "−"); }
    else if (RE_REL.test(k)) { if (!relRow && v) relRow = v; }
    else if (RE_NL.test(k)) { if (!nlRow && v) nlRow = v; }
    else if (RE_FORMULA.test(k)) { if (!formulaRow && v) formulaRow = v; }
    else if (v) { extraRows.push([k, v]); }
  }

  const annotations = peak.annotations ?? [];
  const primary = annotations[0];
  const obsMz = Number.isFinite(peak.mz) ? peak.mz.toFixed(dec) : obsRow;
  const theoMz = theoRow || (primary && Number.isFinite(primary.theo_mz) ? primary.theo_mz.toFixed(dec) : "");
  const massErr = errRow || (primary && Number.isFinite(primary.err_ppm) ? `${formatSignedPpm(primary.err_ppm)} ppm` : "");
  const relIntensity = relRow || (Number.isFinite(peak.rel) ? `${Math.abs(peak.rel).toFixed(1)} %` : "");
  const neutralLoss = nlRow;
  const formula = formulaRow || cleanVal(annotations.find(a => cleanVal(a.formula))?.formula);

  const primaryTheoNum = theoMz ? Number(theoMz) : Number.NaN;
  const primaryBaseFormula = baseFormula(formula);

  const rules: PeakRuleLine[] = annotations.map(ann => {
    const diffTheo = Number.isFinite(ann.theo_mz) && Number.isFinite(primaryTheoNum)
      ? Math.abs(ann.theo_mz - primaryTheoNum) > 0.0001
      : false;
    const annBase = baseFormula(ann.formula);
    const diffFormula = Boolean(annBase) && Boolean(primaryBaseFormula) && annBase !== primaryBaseFormula;
    return { ann, diffTheo, diffFormula };
  });

  return { obsMz, theoMz, massErr, relIntensity, neutralLoss, formula, rules, extraRows };
}

/**
 * Enlarged minimalist peak & fragment structure dialog, opened from either a spectrum peak click
 * (Figure.tsx) or a Peaks table cell click (Blocks.tsx). Structure renders large on top with zoom
 * controls; all remaining metadata is grouped without duplication in one clean table underneath.
 */
export function PeakModal({ peak, dec = 4, onClose }: { peak: PeakCard; dec?: number; onClose: () => void }) {
  const t = useT();
  const titleId = useId();
  const card = useRef<HTMLDivElement>(null);
  const closeRef = useRef(onClose);
  closeRef.current = onClose;

  const [fetchedSvg, setFetchedSvg] = useState<string | null | undefined>(undefined);
  const [zoom, setZoom] = useState(ZOOM_MIN);
  const [dragging, setDragging] = useState(false);
  const canvasRef = useRef<HTMLDivElement>(null);
  const anchorRef = useRef<{ cx: number; cy: number } | null>(null);
  const dragRef = useRef<{ id: number; x: number; y: number; left: number; top: number } | null>(null);
  const needsFetch = !peak.svg && Boolean(peak.smiles);
  useEffect(() => {
    if (!needsFetch || !peak.smiles) { setFetchedSvg(undefined); return; }
    let alive = true;
    setFetchedSvg(undefined);
    fetchDepiction(peak.smiles).then(svg => { if (alive) setFetchedSvg(svg); });
    return () => { alive = false; };
  }, [needsFetch, peak.smiles]);

  // Reset zoom when switching peaks or structures
  useEffect(() => {
    anchorRef.current = null;
    dragRef.current = null;
    setDragging(false);
    setZoom(ZOOM_MIN);
  }, [peak.svg, peak.img, peak.smiles]);

  const changeZoom = (next: number) => {
    const clamped = clampZoom(next);
    if (clamped === zoom) return;
    const el = canvasRef.current;
    if (el && clamped > ZOOM_MIN) {
      anchorRef.current = {
        cx: (el.scrollLeft + el.clientWidth / 2) / (el.scrollWidth || 1),
        cy: (el.scrollTop + el.clientHeight / 2) / (el.scrollHeight || 1),
      };
    } else {
      anchorRef.current = null;
    }
    setZoom(clamped);
  };

  // Preserve focal center (or snap to origin at 100%) when zoom level changes
  useIsoLayoutEffect(() => {
    const el = canvasRef.current;
    if (!el) return;
    if (zoom <= ZOOM_MIN) {
      el.scrollLeft = 0;
      el.scrollTop = 0;
      return;
    }
    const anchor = anchorRef.current ?? { cx: 0.5, cy: 0.5 };
    anchorRef.current = null;
    el.scrollLeft = Math.max(0, anchor.cx * el.scrollWidth - el.clientWidth / 2);
    el.scrollTop = Math.max(0, anchor.cy * el.scrollHeight - el.clientHeight / 2);
  }, [zoom]);

  const onCanvasPointerDown = (e: PointerEvent<HTMLDivElement>) => {
    if (zoom <= ZOOM_MIN || e.button !== 0) return;
    const el = canvasRef.current;
    if (!el) return;
    dragRef.current = { id: e.pointerId, x: e.clientX, y: e.clientY, left: el.scrollLeft, top: el.scrollTop };
    el.setPointerCapture(e.pointerId);
    setDragging(true);
  };
  const onCanvasPointerMove = (e: PointerEvent<HTMLDivElement>) => {
    const d = dragRef.current, el = canvasRef.current;
    if (!d || !el || d.id !== e.pointerId) return;
    el.scrollLeft = d.left - (e.clientX - d.x);
    el.scrollTop = d.top - (e.clientY - d.y);
  };
  const onCanvasPointerEnd = (e: PointerEvent<HTMLDivElement>) => {
    const d = dragRef.current, el = canvasRef.current;
    if (!d || d.id !== e.pointerId) return;
    dragRef.current = null;
    if (el?.hasPointerCapture(e.pointerId)) el.releasePointerCapture(e.pointerId);
    setDragging(false);
  };

  // Esc closes, Tab stays inside, page behind does not scroll, focus returns to trigger on close
  useEffect(() => {
    const previous = document.activeElement as HTMLElement | null;
    const overflow = document.body.style.overflow;
    document.body.style.overflow = "hidden";
    card.current?.focus({ preventScroll: true });
    const key = (e: KeyboardEvent) => {
      if (e.key === "Escape") { e.preventDefault(); e.stopPropagation(); closeRef.current(); return; }
      if (e.key !== "Tab" || !card.current) return;
      const nodes = Array.from(card.current.querySelectorAll<HTMLElement>("button:not([disabled]), a[href], summary, [tabindex]:not([tabindex='-1'])"))
        .filter(n => n.offsetParent !== null);
      if (!nodes.length) { e.preventDefault(); return; }
      const first = nodes[0], last = nodes[nodes.length - 1], active = document.activeElement;
      if (e.shiftKey && (active === first || active === card.current || !card.current.contains(active))) { e.preventDefault(); last.focus(); }
      else if (!e.shiftKey && (active === last || !card.current.contains(active))) { e.preventDefault(); first.focus(); }
    };
    document.addEventListener("keydown", key, true);
    return () => { document.removeEventListener("keydown", key, true); document.body.style.overflow = overflow; previous?.focus?.(); };
  }, []);

  const svg = peak.svg || fetchedSvg || "";
  const hasStructure = Boolean(peak.svg || peak.img || peak.smiles);
  const hasMedia = Boolean(svg || peak.img);
  const annotations = peak.annotations ?? [];
  const summary = buildPeakSummary(peak, dec);

  const roleText = (ann: PeakAnnotation) =>
    ann.role === "diagnostic"
      ? (ann.generic_backbone ? t("Diagnostic · Backbone") : t("Diagnostic"))
      : ann.role === "tail_input" ? t("Input tail") : t("Class tail (other)");

  // Slim header: primary role pill(s) + concise title (never repeats m/z or formula)
  const headerBadges: { key: string; cls: string; text: string }[] = [];
  const seenRole = new Set<string>();
  for (const ann of annotations) {
    const key = ann.role === "diagnostic" && ann.generic_backbone ? "diagnostic:backbone" : ann.role;
    if (seenRole.has(key)) continue;
    seenRole.add(key);
    headerBadges.push({
      key,
      cls: `pk-role-${ann.role}` + (ann.role === "diagnostic" && ann.generic_backbone ? " is-backbone" : ""),
      text: roleText(ann),
    });
  }

  let headerTitle = "";
  const rawKind = (peak.kind ?? "").trim();
  if (annotations.length > 0) {
    headerTitle = annotations[0].name || annotations[0].label || rawKind || t("Peak details");
  } else if (peak.role && (peak.role === "diagnostic" || peak.role === "tail_input" || peak.role === "tail_other" || peak.role === "fragment" || peak.role === "precursor")) {
    const split = rawKind.split(/\s*·\s*/);
    if (split.length >= 2) {
      headerBadges.push({ key: peak.role, cls: `pk-role-${peak.role}`, text: split[0] });
      headerTitle = split.slice(1).join(" · ");
    } else {
      headerBadges.push({ key: peak.role, cls: `pk-role-${peak.role}`, text: rawKind || t("Peak details") });
      headerTitle = t("Peak details");
    }
  } else {
    headerTitle = rawKind || t("Peak details");
  }

  // Only show a separate Kind row when there are no annotations and peak.kind adds information beyond the header
  const headerCombined = headerBadges.map(b => b.text).join(" · ");
  const showKindRow = annotations.length === 0
    && Boolean(rawKind)
    && rawKind !== headerTitle
    && rawKind !== headerCombined
    && rawKind !== `${headerCombined} · ${headerTitle}`;

  const hasMzRow = Boolean(summary.obsMz || summary.theoMz || summary.massErr);
  const hasSignalRow = Boolean(summary.relIntensity || summary.neutralLoss);
  const hasTable = hasMzRow || hasSignalRow || Boolean(summary.formula) || summary.rules.length > 0 || showKindRow || summary.extraRows.length > 0 || Boolean(peak.smiles);

  return createPortal(
    <div className="dialog-overlay pm-overlay" onMouseDown={e => { if (e.target === e.currentTarget) closeRef.current(); }}>
      <div className={"pm-card" + (hasStructure ? "" : " no-struct")} role="dialog" aria-modal="true" aria-labelledby={titleId} tabIndex={-1} ref={card}>
        <header className="pm-head">
          <div className="pm-head-main">
            {headerBadges.length > 0 && (
              <div className="pk-tags">{headerBadges.map(b => <span key={b.key} className={`pk-tag ${b.cls}`}>{b.text}</span>)}</div>
            )}
            <h2 id={titleId}>{headerTitle}</h2>
          </div>
          <button type="button" className="fv-close" onClick={onClose} aria-label={t("Close")}>×</button>
        </header>

        <div className="pm-body">
          {hasStructure && (
            <div className="pm-stage">
              {hasMedia && (
                <div className="pm-zoom-bar">
                  <button type="button" className="pm-zoom-btn" onClick={() => changeZoom(zoom - ZOOM_STEP)} disabled={zoom <= ZOOM_MIN} aria-label={t("Zoom out")} title={t("Zoom out")}>−</button>
                  <button type="button" className="pm-zoom-pct" onClick={() => changeZoom(ZOOM_MIN)} disabled={zoom === ZOOM_MIN} aria-label={t("Reset zoom")} title={t("Reset zoom")}>{zoom}%</button>
                  <button type="button" className="pm-zoom-btn" onClick={() => changeZoom(zoom + ZOOM_STEP)} disabled={zoom >= ZOOM_MAX} aria-label={t("Zoom in")} title={t("Zoom in")}>+</button>
                </div>
              )}
              <div
                className={"pm-stage-canvas" + (zoom > ZOOM_MIN ? " is-zoomed" : "") + (dragging ? " is-dragging" : "")}
                ref={canvasRef}
                onPointerDown={onCanvasPointerDown}
                onPointerMove={onCanvasPointerMove}
                onPointerUp={onCanvasPointerEnd}
                onPointerCancel={onCanvasPointerEnd}
              >
                <div className="pm-stage-inner" style={zoom > ZOOM_MIN ? { width: `${zoom}%`, height: `${zoom}%` } : undefined}>
                  {svg ? (
                    <ThemedSvg svg={svg} className="pm-struct-svg" alt={t("fragment structure")} />
                  ) : peak.img ? (
                    <img className="pm-struct-img" src={peak.img} alt={t("fragment structure")} />
                  ) : (
                    <span className="pm-stage-msg">{fetchedSvg === undefined ? t("Drawing…") : t("No structure to draw")}</span>
                  )}
                </div>
              </div>
            </div>
          )}

          {(hasTable || !hasStructure) && (
            <div className="pm-details">
              {hasTable && (
                <table className="pm-table">
                  <tbody>
                    {hasMzRow && (
                      <tr>
                        <th scope="row">{t("m/z")}</th>
                        <td>
                          <div className="pm-group">
                            {summary.obsMz && (
                              <span className="pm-kv">
                                {(summary.theoMz || summary.massErr) && <span className="pm-k">{t("Observed")}</span>}
                                <span className="pm-v is-primary">{summary.obsMz}</span>
                              </span>
                            )}
                            {summary.theoMz && (
                              <span className="pm-kv">
                                <span className="pm-k">{t("Theoretical")}</span>
                                <span className="pm-v">{summary.theoMz}</span>
                              </span>
                            )}
                            {summary.massErr && (
                              <span className="pm-kv">
                                <span className="pm-k">Δ</span>
                                <span className="pm-v">{summary.massErr}</span>
                              </span>
                            )}
                          </div>
                        </td>
                      </tr>
                    )}

                    {hasSignalRow && (
                      <tr>
                        <th scope="row">
                          {summary.relIntensity && summary.neutralLoss
                            ? t("Spectrum")
                            : summary.relIntensity ? t("Rel. intensity") : t("Neutral loss")}
                        </th>
                        <td>
                          <div className="pm-group">
                            {summary.relIntensity && (
                              <span className="pm-kv">
                                {summary.neutralLoss && <span className="pm-k">{t("Rel. intensity")}</span>}
                                <span className="pm-v">{summary.relIntensity}</span>
                              </span>
                            )}
                            {summary.neutralLoss && (
                              <span className="pm-kv">
                                {summary.relIntensity && <span className="pm-k">{t("Neutral loss")}</span>}
                                <span className="pm-v">{summary.neutralLoss}</span>
                              </span>
                            )}
                          </div>
                        </td>
                      </tr>
                    )}

                    {summary.formula && (
                      <tr>
                        <th scope="row">{t("Formula")}</th>
                        <td><span className="pm-formula-val"><FormulaText text={summary.formula} /></span></td>
                      </tr>
                    )}

                    {summary.rules.length > 0 && (
                      <tr>
                        <th scope="row">{t("Lipid rules")}</th>
                        <td>
                          <ul className="pm-rule-list">
                            {summary.rules.map(({ ann, diffTheo, diffFormula }, i) => {
                              const roleCls = `pk-role-${ann.role}` + (ann.role === "diagnostic" && ann.generic_backbone ? " is-backbone" : "");
                              return (
                                <li key={`${ann.role}-${ann.label}-${ann.theo_mz}-${i}`} className="pm-rule-item">
                                  <span className={`pk-tag is-compact ${roleCls}`}>{roleText(ann)}</span>
                                  {ann.chain && <span className="pm-rule-chain">{ann.chain}</span>}
                                  <span className="pm-rule-name">{ann.name}</span>
                                  {ann.ion_type && !ann.name.toLowerCase().includes(ann.ion_type.toLowerCase()) && (
                                    <span className="pm-rule-type">({ann.ion_type})</span>
                                  )}
                                  {diffFormula && ann.formula && (
                                    <span className="pm-rule-diff"><FormulaText text={ann.formula} /></span>
                                  )}
                                  {diffTheo && (
                                    <span className="pm-rule-diff">{ann.theo_mz.toFixed(dec)} ({formatSignedPpm(ann.err_ppm)} ppm)</span>
                                  )}
                                </li>
                              );
                            })}
                          </ul>
                        </td>
                      </tr>
                    )}

                    {showKindRow && (
                      <tr>
                        <th scope="row">{t("Kind")}</th>
                        <td>{rawKind}</td>
                      </tr>
                    )}

                    {summary.extraRows.map(([label, value], i) => (
                      <tr key={`${label}-${i}`}>
                        <th scope="row">{label}</th>
                        <td className="pm-mono">{value}</td>
                      </tr>
                    ))}

                    {peak.smiles && (
                      <tr>
                        <th scope="row">{t("SMILES")}</th>
                        <td>
                          <div className="pm-smiles-cell">
                            <code>{peak.smiles}</code>
                            <CopyButton text={peak.smiles} />
                          </div>
                        </td>
                      </tr>
                    )}
                  </tbody>
                </table>
              )}

              {!hasStructure && <p className="pm-no-struct-note">{t("No 2D structure for this peak.")}</p>}
            </div>
          )}
        </div>
      </div>
    </div>,
    document.body,
  );
}
