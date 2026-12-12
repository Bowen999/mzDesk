import type { PeakAnnotation, PeakCard } from "../types";

const GENERIC_ION_TYPES = new Set(["Headgroup ion", "Headgroup NL", "Phosphate backbone"]);

export type HoverTag = { key: string; cls: string; text: string };

/**
 * Build compact role pills for the spectrum HoverCard. When a peak has multiple matched rules
 * (e.g. an exact-mass isomer collision), append each rule's specific ion type so secondary pills
 * explain how they matched instead of showing bare chain labels.
 */
export function hoverAnnotationTags(annotations: PeakAnnotation[] | undefined, limit = 3): { tags: HoverTag[]; overflow: number } {
  if (!annotations?.length) return { tags: [], overflow: 0 };
  const unique: PeakAnnotation[] = [];
  const seen = new Set<string>();
  for (const ann of annotations) {
    const key = `${ann.role}:${ann.label}:${ann.ion_type ?? ""}`;
    if (seen.has(key)) continue;
    seen.add(key);
    unique.push(ann);
  }
  const showType = unique.length > 1;
  const tags = unique.slice(0, limit).map(ann => {
    const ionType = (ann.ion_type ?? "").trim();
    const addType = showType
      && Boolean(ionType)
      && !GENERIC_ION_TYPES.has(ionType)
      && !ann.label.toLowerCase().includes(ionType.toLowerCase());
    return {
      key: `${ann.role}:${ann.label}:${ionType}`,
      cls: `pk-role-${ann.role}` + (ann.role === "diagnostic" && ann.generic_backbone ? " is-backbone" : ""),
      text: addType ? `${ann.label} · ${ionType}` : ann.label,
    };
  });
  return { tags, overflow: Math.max(0, unique.length - tags.length) };
}

type Axis = { _offset: number; _length: number; l2p: (value: number) => number };
export type PeakHit = { index: number; x: number; y0: number; y1: number; tipVisible: boolean };
export type PointerDown = { x: number; y: number; button: number };

/** Maximum pointer travel (px) between mousedown and click to count as a peak click rather than a Plotly drag-zoom. */
export const PEAK_CLICK_MOVE_PX = 4;

/** Whether clicking this peak should open the enlarged PeakModal. */
export function isPeakClickable(p: PeakCard | null | undefined): boolean {
  if (!p) return false;
  if (typeof p.clickable === "boolean") return p.clickable;
  return Boolean(p.svg || p.img || p.smiles || (p.annotations && p.annotations.length > 0));
}

/** Distinguish a genuine primary single-click from a Plotly drag-zoom or double-click zoom reset. */
export function isPeakClick(down: PointerDown | null, up: { x: number; y: number; detail?: number }, maxMove = PEAK_CLICK_MOVE_PX): boolean {
  if (!down || down.button !== 0) return false;
  if (up.detail !== undefined && up.detail > 1) return false;
  return Math.hypot(up.x - down.x, up.y - down.y) <= maxMove;
}

/** The common stick traces share a baseline; MetFrag starts slightly below zero. */
export function stickBaseline(traces: any[]): number {
  const trace = traces.find(t => t.mode === "lines" && t.hoverinfo === "skip" && Array.isArray(t.y) && Number.isFinite(t.y[0]));
  return trace?.y[0] ?? 0;
}

/** Find the nearest visible stick, including its full length and a small target around its tip. */
export function hitPeak(peaks: PeakCard[], xa: Axis, ya: Axis, x: number, y: number, baseline = 0, radius = 7): PeakHit | null {
  const px = x - xa._offset, py = y - ya._offset;
  if (px < 0 || px > xa._length || py < 0 || py > ya._length) return null;
  const base = ya.l2p(baseline);
  let best: PeakHit | null = null, bestDistance = radius * radius;
  for (let index = 0; index < peaks.length; index++) {
    const peak = peaks[index], sx = xa.l2p(peak.mz), tip = ya.l2p(peak.rel);
    if (!Number.isFinite(sx) || !Number.isFinite(tip) || sx < 0 || sx > xa._length) continue;
    if (Math.max(base, tip) < 0 || Math.min(base, tip) > ya._length) continue;
    const y0 = Math.max(0, Math.min(ya._length, base)), y1 = Math.max(0, Math.min(ya._length, tip));
    const dx = px - sx, dy = py - Math.max(Math.min(y0, y1), Math.min(Math.max(y0, y1), py));
    const distance = dx * dx + dy * dy;
    if (distance <= bestDistance && (!best || distance < bestDistance)) {
      bestDistance = distance;
      best = { index, x: xa._offset + sx, y0: ya._offset + y0, y1: ya._offset + y1, tipVisible: tip >= 0 && tip <= ya._length };
    }
  }
  return best;
}

/** Place the measured card beside the pointer, flipping and clamping it at viewport edges. */
export function hoverCardPosition(x: number, y: number, width: number, height: number, viewportWidth: number, viewportHeight: number) {
  const margin = 6, gap = 16;
  const right = x + gap, left = x - gap - width;
  const preferred = right + width <= viewportWidth - margin ? right : left >= margin ? left : right;
  return {
    left: Math.max(margin, Math.min(preferred, viewportWidth - width - margin)),
    top: Math.max(margin, Math.min(y - height / 2, viewportHeight - height - margin)),
  };
}
