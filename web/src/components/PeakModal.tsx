import { useEffect, useId, useRef, useState } from "react";
import { createPortal } from "react-dom";
import { useT } from "../i18n";
import type { PeakAnnotation, PeakCard } from "../types";
import { CopyButton } from "./Formats";
import { fetchDepiction } from "./StructureHover";
import { ThemedSvg } from "./ThemedSvg";
import "./peak-modal.css";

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

function AnnotationCard({ ann }: { ann: PeakAnnotation }) {
  const t = useT();
  const roleLabel = ann.role === "diagnostic"
    ? (ann.generic_backbone ? t("Diagnostic · Backbone") : t("Diagnostic"))
    : ann.role === "tail_input" ? t("Input tail") : t("Class tail (other)");
  const roleCls = `pk-role-${ann.role}` + (ann.role === "diagnostic" && ann.generic_backbone ? " is-backbone" : "");
  const showSub = ann.label && ann.label.toLowerCase() !== ann.name.toLowerCase();
  return (
    <article className={`pm-ann pk-role-${ann.role}`}>
      <div className="pm-ann-top">
        <span className={`pk-tag ${roleCls}`}>{roleLabel}</span>
        {ann.chain && <span className="pm-ann-chain">{ann.chain}</span>}
        {ann.ion_type && <span className="pm-ann-type">{ann.ion_type}</span>}
      </div>
      <div className="pm-ann-name">
        {ann.name}
        {showSub && <span className="pm-ann-sub">({ann.label})</span>}
      </div>
      <div className="pm-ann-meta">
        {ann.formula && <span><FormulaText text={ann.formula} /></span>}
        <span>{t("Theor. m/z")} <strong>{ann.theo_mz.toFixed(4)}</strong></span>
        <span>Δ <strong>{formatSignedPpm(ann.err_ppm)} ppm</strong></span>
      </div>
    </article>
  );
}

/**
 * Enlarged peak & fragment structure dialog, opened from either a spectrum peak click (Figure.tsx)
 * or a Peaks table cell click (Blocks.tsx). Renders a crisp SVG structure when available (or fetches
 * one from /api/depict for a SMILES, falling back to PNG), and cleanly omits the image stage for
 * rule-only peaks that have no chemical structure.
 */
export function PeakModal({ peak, dec = 4, onClose }: { peak: PeakCard; dec?: number; onClose: () => void }) {
  const t = useT();
  const titleId = useId();
  const card = useRef<HTMLDivElement>(null);
  const closeRef = useRef(onClose);
  closeRef.current = onClose;

  const [fetchedSvg, setFetchedSvg] = useState<string | null | undefined>(undefined);
  const needsFetch = !peak.svg && Boolean(peak.smiles);
  useEffect(() => {
    if (!needsFetch || !peak.smiles) { setFetchedSvg(undefined); return; }
    let alive = true;
    setFetchedSvg(undefined);
    fetchDepiction(peak.smiles).then(svg => { if (alive) setFetchedSvg(svg); });
    return () => { alive = false; };
  }, [needsFetch, peak.smiles]);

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
      else if (!e.shiftKey && active === last) { e.preventDefault(); first.focus(); }
    };
    document.addEventListener("keydown", key, true);
    return () => { document.removeEventListener("keydown", key, true); document.body.style.overflow = overflow; previous?.focus?.(); };
  }, []);

  const svg = peak.svg || fetchedSvg || "";
  const hasStructure = Boolean(peak.svg || peak.img || peak.smiles);
  const annotations = peak.annotations ?? [];
  const hasMz = Number.isFinite(peak.mz);
  const hasRel = Number.isFinite(peak.rel);

  // Deduplicate role badges for the modal header
  const headerBadges: { key: string; cls: string; text: string }[] = [];
  const seenRole = new Set<string>();
  for (const ann of annotations) {
    const key = ann.role === "diagnostic" && ann.generic_backbone ? "diagnostic:backbone" : ann.role;
    if (seenRole.has(key)) continue;
    seenRole.add(key);
    headerBadges.push({
      key,
      cls: `pk-role-${ann.role}` + (ann.role === "diagnostic" && ann.generic_backbone ? " is-backbone" : ""),
      text: ann.role === "diagnostic"
        ? (ann.generic_backbone ? t("Diagnostic · Backbone") : t("Diagnostic"))
        : ann.role === "tail_input" ? t("Input tail") : t("Class tail (other)"),
    });
  }
  if (!headerBadges.length && peak.role && (peak.role === "diagnostic" || peak.role === "tail_input" || peak.role === "tail_other" || peak.role === "fragment" || peak.role === "precursor")) {
    headerBadges.push({ key: peak.role, cls: `pk-role-${peak.role}`, text: peak.kind || t("Peak details") });
  }

  // Extract ion formula for the header pill (from rows or first annotation)
  const formulaRow = (peak.rows ?? []).find(([k]) => /ion formula/i.test(k));
  const headerFormula = formulaRow?.[1] || annotations.find(a => a.formula)?.formula || "";

  // Build metadata grid items (ensure Observed m/z and Rel. intensity appear cleanly without duplicates)
  const metaRows: [string, string][] = [];
  const hasRow = (re: RegExp) => (peak.rows ?? []).some(([k]) => re.test(k));
  if (hasMz && !hasRow(/^observed m\/z$/i)) metaRows.push([t("Observed m/z"), peak.mz.toFixed(dec)]);
  for (const [k, v] of peak.rows ?? []) metaRows.push([k, v]);
  if (hasRel && !hasRow(/rel\.?\s*intensity/i)) metaRows.push([t("Rel. intensity"), `${Math.abs(peak.rel).toFixed(1)} %`]);

  return createPortal(
    <div className="dialog-overlay pm-overlay" onMouseDown={e => { if (e.target === e.currentTarget) closeRef.current(); }}>
      <div className={"pm-card" + (hasStructure ? "" : " no-struct")} role="dialog" aria-modal="true" aria-labelledby={titleId} tabIndex={-1} ref={card}>
        <header className="pm-head">
          <div className="pm-head-text">
            {headerBadges.length > 0
              ? <div className="pk-tags">{headerBadges.map(b => <span key={b.key} className={`pk-tag ${b.cls}`}>{b.text}</span>)}</div>
              : <div className="pm-kicker">{peak.kind || t("Peak details")}</div>}
            <div className="pm-title-row">
              <h2 id={titleId}>{hasMz ? `m/z ${peak.mz.toFixed(dec)}` : (peak.kind || t("Peak details"))}</h2>
              {headerFormula && headerFormula !== "—" && <span className="pm-formula-pill"><FormulaText text={headerFormula} /></span>}
            </div>
            {headerBadges.length > 0 && peak.kind && !(headerBadges.length === 1 && headerBadges[0].text === peak.kind) && <div className="pm-sub">{peak.kind}</div>}
          </div>
          <button type="button" className="fv-close" onClick={onClose} aria-label={t("Close")}>×</button>
        </header>

        <div className="pm-body">
          {hasStructure && (
            <div className="pm-stage">
              <div className="pm-stage-canvas">
                {svg ? (
                  <ThemedSvg svg={svg} className="pm-struct-svg" alt={t("fragment structure")} />
                ) : peak.img ? (
                  <img className="pm-struct-img" src={peak.img} alt={t("fragment structure")} />
                ) : (
                  <span className="pm-stage-msg">{fetchedSvg === undefined ? t("Drawing…") : t("No structure to draw")}</span>
                )}
              </div>
              {peak.smiles && (
                <div className="pm-smiles">
                  <span className="pm-smiles-label">{t("SMILES")}</span>
                  <code>{peak.smiles}</code>
                  <CopyButton text={peak.smiles} />
                </div>
              )}
            </div>
          )}

          {annotations.length > 0 && (
            <section aria-label={t("Lipid fragment rules")}>
              <h3 className="pm-section-head">
                {t("Lipid fragment rules")}
                <span className="pm-count">{annotations.length}</span>
              </h3>
              <div className="pm-ann-list">
                {annotations.map((ann, i) => <AnnotationCard key={`${ann.role}-${ann.label}-${ann.theo_mz}-${i}`} ann={ann} />)}
              </div>
            </section>
          )}

          {metaRows.length > 0 && (
            <section aria-label={t("Peak measurements")}>
              <h3 className="pm-section-head">{t("Peak measurements")}</h3>
              <dl className="pm-meta-grid">
                {metaRows.map(([label, value], i) => (
                  <div key={`${label}-${i}`}>
                    <dt>{label}</dt>
                    <dd>{/ion formula/i.test(label) && value !== "—" ? <FormulaText text={value} /> : value}</dd>
                  </div>
                ))}
              </dl>
            </section>
          )}

          {!hasStructure && <p className="pm-no-struct-note">{t("No 2D structure for this peak.")}</p>}
        </div>
      </div>
    </div>,
    document.body,
  );
}
