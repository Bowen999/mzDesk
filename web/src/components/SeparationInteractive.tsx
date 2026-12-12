import { useT } from "../i18n";
import type { BlockData, PhProfile, StatusChip } from "../types";

export const PH_PRESETS = [
  { ph: 2.7, label: "2.7 · FA" },
  { ph: 3.2, label: "3.2 · NH4FA+FA" },
  { ph: 4.7, label: "4.7 · NH4OAc+AcOH" },
  { ph: 6.8, label: "6.8 · NH4OAc" },
  { ph: 9.5, label: "9.5 · High-pH" },
];

const fmtLogD = (v: number) => (v < 0 ? `−${Math.abs(v).toFixed(2)}` : v.toFixed(2));
const fmtCharge = (q: number) => (q === 0 ? "0" : q > 0 ? `+${q}` : `−${Math.abs(q)}`);
const fmtNeutral = (f: number) => (f >= 0.001 ? `${(100 * f).toFixed(1)} %` : f > 0 ? "< 0.1 %" : "0 %");

/** Client-side mirror of mzdesk/platform_fit/separation_rules.py mode_rows() for instant 0-ms pH scrubbing. */
function computeModes(profile: PhProfile, ph: number, idx: number): StatusChip[] {
  const logd = profile.logd[idx];
  const q = profile.charge[idx];
  const f = profile.f_neutral[idx];
  const { tpsa, permanent, aromatic } = profile;
  const charged = f < 0.5;
  const polarHeadLipid = permanent && logd !== null && logd > 2.0 && tpsa >= 60.0;

  // 1. RP (C18)
  let rpLvl: string, rpWhy: string;
  if (logd === null) {
    rpLvl = "possible"; rpWhy = "permanently charged: retention on C18 rests on the lipophilic tail";
  } else if (logd >= 1.0) {
    rpLvl = "good"; rpWhy = `logD ${fmtLogD(logd)} at pH ${ph.toFixed(1)} is at least 1: well retained on C18`;
  } else if (logd >= 0.0) {
    rpLvl = "possible"; rpWhy = `logD ${fmtLogD(logd)} at pH ${ph.toFixed(1)} (between 0 and 1): moderate C18 retention`;
  } else {
    rpLvl = "poor"; rpWhy = `logD ${fmtLogD(logd)} at pH ${ph.toFixed(1)} is below 0: poorly retained on standard C18`;
  }

  // 2. Polar-RP (T3 / PFP)
  const lowPrp = aromatic && tpsa < 100 ? -1.5 : -1.2;
  let prpLvl: string, prpWhy: string;
  if (logd === null) {
    prpLvl = "poor"; prpWhy = "permanently charged without defined logD; use HILIC or IEX";
  } else if (logd >= lowPrp && logd < 1.5) {
    prpLvl = "good";
    prpWhy = `logD ${fmtLogD(logd)} at pH ${ph.toFixed(1)}: 100 % aqueous-compatible Polar-RP (HSS T3 / PFP) retains where C18 elutes early`;
  } else if ((logd >= -2.0 && logd < lowPrp) || (logd >= 1.5 && logd < 2.5)) {
    prpLvl = "possible"; prpWhy = `logD ${fmtLogD(logd)} at pH ${ph.toFixed(1)} can run on HSS T3 / polar-embedded RP or PFP`;
  } else {
    prpLvl = "poor";
    prpWhy = logd >= 2.5
      ? `logD ${fmtLogD(logd)} is lipophilic; standard C18/C8 is preferred`
      : `logD ${fmtLogD(logd)} is too polar even for aqueous RP; use HILIC`;
  }

  // 3. HILIC
  let hilLvl: string, hilWhy: string;
  if (logd === null) {
    hilLvl = "good"; hilWhy = "permanently charged: polar retention fits HILIC";
  } else if (logd < 0.0 || (tpsa >= 100 && logd < 1.0)) {
    hilLvl = "good"; hilWhy = `polar at pH ${ph.toFixed(1)} (logD ${fmtLogD(logd)}, TPSA ${tpsa.toFixed(0)} Å²): well retained on HILIC`;
  } else if (polarHeadLipid) {
    hilLvl = "possible"; hilWhy = `polar headgroup lipid (TPSA ${tpsa.toFixed(0)} Å²): HILIC separates by lipid class`;
  } else if (logd > 2.0) {
    hilLvl = "poor"; hilWhy = `logD ${fmtLogD(logd)} is above 2: too non-polar for HILIC (elutes in void volume)`;
  } else {
    hilLvl = "possible"; hilWhy = `moderate polarity (logD ${fmtLogD(logd)}, TPSA ${tpsa.toFixed(0)} Å²): HILIC possible`;
  }

  // 4. Ion-pair RP
  let ipLvl: string, ipWhy: string;
  if (charged && (logd === null || logd < 0.5)) {
    ipLvl = "possible"; ipWhy = "charged and polar: ion-pairing retains on RP (not MS-friendly; avoid non-volatile ion-pair reagents in ESI)";
  } else if (charged) {
    ipLvl = "poor"; ipWhy = "charged, but already retained on plain RP (logD ≥ 0.5)";
  } else {
    ipLvl = "poor"; ipWhy = "mostly neutral at this pH: ion-pairing only acts on ions";
  }

  // 5. Mixed-mode / IEX
  let iexLvl: string, iexWhy: string;
  if (permanent) {
    iexLvl = "possible"; iexWhy = "permanent charge: mixed-mode or ion-exchange column retains well";
  } else if (Math.abs(q) >= 2) {
    iexLvl = "possible"; iexWhy = `net charge ${fmtCharge(q)} at pH ${ph.toFixed(1)}: ion exchange or mixed-mode column retains well`;
  } else if (charged && logd !== null && logd < -1.0) {
    iexLvl = "possible"; iexWhy = `charged (${fmtCharge(q)}) and polar (logD ${fmtLogD(logd)}): mixed-mode / IEX retains well`;
  } else {
    iexLvl = "poor"; iexWhy = charged ? "singly charged with moderate logD: RP / Polar-RP / HILIC preferred over IEX" : "mostly neutral at this pH: ion exchange requires charge";
  }

  return [
    { label: "RP", level: rpLvl, value: rpLvl, help: rpWhy },
    { label: "Polar-RP (T3 / PFP)", level: prpLvl, value: prpLvl, help: prpWhy },
    { label: "HILIC", level: hilLvl, value: hilLvl, help: hilWhy },
    { label: "Ion-pair RP", level: ipLvl, value: ipLvl, help: ipWhy },
    { label: "Mixed-mode / IEX", level: iexLvl, value: iexLvl, help: iexWhy },
  ];
}

/** Return a copy of separation outputs updated for `livePh` using the precomputed `ph_profile` (zero backend calls). */
export function applyLivePh(outputs: Record<string, BlockData>, livePh: number): Record<string, BlockData> {
  const fig = outputs.ph_curves;
  const profile = fig?.ph_profile;
  if (!profile || !profile.ph.length) return outputs;

  // Find nearest grid index
  let best = 0;
  let bestDist = Infinity;
  for (let i = 0; i < profile.ph.length; i++) {
    const d = Math.abs(profile.ph[i] - livePh);
    if (d < bestDist) { bestDist = d; best = i; }
  }
  const ph = profile.ph[best];
  const logd = profile.logd[best];
  const q = profile.charge[best];
  const pCharge = profile.p_charge[best];
  const f = profile.f_neutral[best];

  let logdCard: { value: string; note: string };
  if (logd === null) {
    logdCard = { value: "—", note: "not defined" };
  } else if (profile.permanent) {
    logdCard = { value: fmtLogD(logd), note: `pH ${ph}, ionic-partition estimate from logP ${fmtLogD(profile.logp)}` };
  } else {
    const shift = logd - profile.logp;
    logdCard = {
      value: fmtLogD(logd),
      note: `pH ${ph}, logP ${fmtLogD(profile.logp)}` + (Math.abs(shift) >= 0.05 ? ` (${fmtLogD(shift)} from ionization)` : ", no ionization"),
    };
  }
  const zwitterion = q === 0 && f < 0.5 * pCharge;
  const chargeNote = `${Math.round(100 * pCharge)} % of molecules` + (zwitterion ? "; mostly zwitterion" : "");

  // Update vertical pH line inside the Plotly figure layout (shallow clone)
  let nextFig = fig;
  if (fig?.plotly?.layout) {
    const shapes = (fig.plotly.layout.shapes ?? []).map((sh: any) =>
      sh.type === "line" && sh.x0 === sh.x1 ? { ...sh, x0: ph, x1: ph } : sh,
    );
    const annotations = (fig.plotly.layout.annotations ?? []).map((an: any) =>
      typeof an.text === "string" && an.text.startsWith("pH ") ? { ...an, x: ph, text: `pH ${ph}` } : an,
    );
    nextFig = {
      ...fig,
      plotly: {
        ...fig.plotly,
        layout: { ...fig.plotly.layout, shapes, annotations },
      },
    };
  }

  return {
    ...outputs,
    ph_summary: {
      ...outputs.ph_summary,
      values: {
        "logD at pH": logdCard,
        "Dominant charge state": { value: fmtCharge(q), note: chargeNote },
        "Fraction neutral": { value: fmtNeutral(f) },
      },
    },
    ph_curves: nextFig,
    modes: {
      ...outputs.modes,
      chips: computeModes(profile, ph, best),
    },
  };
}

/** Interactive pH exploration bar rendered directly above Separation results (updates curves, cards and modes in 0 ms). */
export function SeparationPhBar({ ph, onChange }: { ph: number; onChange: (ph: number) => void }) {
  const t = useT();
  return (
    <div className="ph-live-bar" role="region" aria-label={t("Live pH explorer")}>
      <div className="ph-live-top">
        <span className="ph-live-label">{t("Interactive pH explorer")}</span>
        <div className="ph-live-controls">
          <input
            type="range"
            min={1}
            max={13}
            step={0.1}
            value={ph}
            aria-label={t("Mobile phase pH")}
            onChange={e => onChange(Number(e.target.value))}
          />
          <input
            type="number"
            className="slider-num"
            min={1}
            max={13}
            step={0.1}
            value={ph}
            aria-label={t("Mobile phase pH")}
            onChange={e => {
              const v = Number(e.target.value);
              if (Number.isFinite(v)) onChange(Math.min(13, Math.max(1, Math.round(v * 10) / 10)));
            }}
          />
        </div>
      </div>
      <div className="ph-presets">
        {PH_PRESETS.map(p => (
          <button
            key={p.ph}
            type="button"
            className={"ph-preset" + (Math.abs(ph - p.ph) < 0.05 ? " on" : "")}
            onClick={() => onChange(p.ph)}
          >
            {p.label}
          </button>
        ))}
      </div>
    </div>
  );
}
