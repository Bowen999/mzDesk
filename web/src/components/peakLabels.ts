import type { PeakCard } from "../types";

/** A peak gets an m/z label only when it is at least this fraction of the base peak of its half (the upper or the lower half of a mirror plot). */
export const MIN_LABEL_FRACTION = 0.05;
/** A peak this close (Da) to a dotted precursor line is the precursor peak: it is labelled whatever its height. */
export const PRECURSOR_WINDOW = 0.02;

/** The peak at a precursor: its card says so ("Precursor ion", "Near precursor m/z"), or it lies within `window` Da of a dotted precursor line (mirror plots). */
export const isPrecursorPeak = (p: PeakCard, precursorXs: number[], window = PRECURSOR_WINDOW) =>
  /precursor/i.test(p.kind) || precursorXs.some(x => Math.abs(p.mz - x) <= window);

/** Whether this peak should bypass the 5 % base-peak label threshold and use leader-line fallback when crowded.
 *  An explicit `force_label: false` opts a colored peak (such as excess `tail_other` peaks) out of forced labelling. */
export const isForcedLabel = (p: PeakCard): boolean =>
  p.force_label === true || (Boolean(p.color) && p.force_label !== false);

/**
 * Label placement priority (higher placed first when de-overlapping):
 *   Diagnostic headgroup (6) > Diagnostic backbone (5) > Input tail (4) > Forced other class tail (3) > other colored/forced (2) > explained/matched (1) > rest / uncapped tail_other (0).
 */
export function labelPriority(p: PeakCard): number {
  if (p.role === "diagnostic") {
    const diag = (p.annotations ?? []).filter(a => a.role === "diagnostic");
    const backboneOnly = diag.length > 0 && diag.every(a => a.generic_backbone);
    return backboneOnly ? 5 : 6;
  }
  if (p.role === "tail_input") return 4;
  if (p.role === "tail_other") return p.force_label === false ? 0 : 3;
  if (isForcedLabel(p)) return 2;
  if (p.on) return 1;
  return 0;
}

/** Order candidate peak indices for label collision avoidance: priority first, then tallest peaks first. */
export function sortLabelCandidates(peaks: PeakCard[], indices: number[]): number[] {
  return [...indices].sort((a, b) =>
    (labelPriority(peaks[b]) - labelPriority(peaks[a])) || (Math.abs(peaks[b].rel) - Math.abs(peaks[a].rel)));
}

/**
 * Which of `indices` (the peaks in view) may carry an m/z label: the main peaks of each half, forced/coloured peaks, and the precursor.
 * This is the single place the label threshold lives (Figure.tsx peakLabels). The hover card of a peak is never affected.
 *  - when `onlyColored` is true (FragmentDialog), ONLY peaks with their own `color` are labelled;
 *  - base peak: the tallest |rel| among `indices` in the same half (rel >= 0 is the upper half, rel < 0 the lower half of a mirror plot);
 *    after a zoom it is the tallest peak in view, so a region of small peaks is still labelled;
 *  - a peak with `force_label`, its own `color`, or a precursor peak (card kind, or within `precursorWindow` of a precursor line) is always eligible;
 *  - a half without a positive base peak (all zero) has nothing to compare against: its peaks stay eligible.
 */
export function labelEligible(peaks: PeakCard[], indices: number[], precursorXs: number[] = [], minFraction = MIN_LABEL_FRACTION,
  precursorWindow = PRECURSOR_WINDOW, onlyColored = false): Set<number> {
  const eligible = new Set<number>();
  if (onlyColored) {
    for (const i of indices) if (peaks[i].color) eligible.add(i);
    return eligible;
  }
  const half = (i: number) => (peaks[i].rel < 0 ? "lower" : "upper");
  const base = { upper: 0, lower: 0 };
  for (const i of indices) base[half(i)] = Math.max(base[half(i)], Math.abs(peaks[i].rel));
  for (const i of indices) {
    const p = peaks[i], top = base[half(i)];
    if (isForcedLabel(p) || isPrecursorPeak(p, precursorXs, precursorWindow) || !(top > 0) || Math.abs(p.rel) >= minFraction * top) eligible.add(i);
  }
  return eligible;
}
