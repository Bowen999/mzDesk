"""Separation page rules: finite-ion logD, net charge, TPSA, MW, aromaticity -> separation mode recommendations and mobile-phase pH guidance.

Pure rules, no ML weights. Every threshold lives in Thresholds.
Modes evaluated:
  RP (C18)            logD >= 1.0 good; 0.0 <= logD < 1.0 possible; logD < 0.0 poor
  Polar-RP (T3 / PFP) -1.2 <= logD < 1.5 (or down to -1.5 for aromatic compounds with TPSA < 100) good;
                      -2.0 <= logD < -1.2 or 1.5 <= logD < 2.5 possible; else poor
  HILIC               logD < 0.0 good, or TPSA >= 100 and logD < 1.0 good; zwitterionic/permanently charged with polar head
                      (TPSA >= 60, logD > 2) possible (class-based HILIC lipidomics); logD > 2.0 poor; else possible
  Ion-pair RP         charged (f_neutral < 0.5) and logD < 0.5 possible (not MS-friendly); else poor
  Mixed-mode / IEX    permanent charge, |net charge| >= 2, or charged with logD < -1.0 possible; else poor
  SEC                 only shown when MW > 5000 Da (proteins / polymers)
  Chiral              advisory note only (not mixed into primary retention-mode chips)
"""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Thresholds:
    rp_good: float = 1.0                   # RP (C18): logD >= this -> good
    rp_possible: float = 0.0               # RP (C18): logD >= this -> possible; below -> poor
    polar_rp_low: float = -1.2             # Polar-RP (HSS T3 / PFP): good lower bound
    polar_rp_arom_low: float = -1.5        # Polar-RP: lower bound for aromatic/ring compounds (e.g. caffeine)
    polar_rp_arom_tpsa: float = 100.0
    polar_rp_high: float = 1.5             # Polar-RP: good upper bound
    polar_rp_possible_low: float = -2.0
    polar_rp_possible_high: float = 2.5
    hilic_good: float = 0.0                # HILIC: logD < this -> good
    hilic_good_polar_logd: float = 1.0     # HILIC: ... or TPSA >= tpsa_high and logD < this -> good
    tpsa_high: float = 100.0               # Å²
    hilic_poor: float = 2.0                # HILIC: logD > this -> poor (unless permanent polar-head lipid)
    hilic_head_tpsa: float = 60.0          # permanent charge + TPSA >= this -> class-based HILIC lipidomics possible
    ion_pair_logd: float = 0.5             # ion-pair RP: charged and logD < this -> possible
    charged_below: float = 0.5             # "charged at this pH" = fraction of fully uncharged molecules below this
    mixed_mode_charge: int = 2             # mixed-mode / IEX: |dominant net charge| >= this -> possible
    mixed_mode_polar_logd: float = -1.0    # charged and logD < this -> mixed-mode / IEX possible
    sec_mw: float = 5000.0                 # SEC: MW > this -> good (Da); omitted below this
    window: float = 2.0                    # site is >99 % one form outside pKa ± window
    neutral_fraction: float = 0.9          # "neutral form dominates" for the pH hint
    max_site_notes: int = 10               # per-site pH lines shown (closest to chosen pH)


THRESHOLDS = Thresholds()
PH_MIN, PH_MAX = 0.0, 14.0
MINUS = "−"
ZWITTERION_NOTE = "zwitterion: logD uses an empirical −2.0 log-unit ionic-partition offset from neutral logP"


def charge_text(q):
    return "0" if q == 0 else (f"+{q}" if q > 0 else f"{MINUS}{-q}")


def logd_text(x):
    return "n/a" if x is None else (f"{x:.1f}".replace("-", MINUS))


def _num(x):
    """A threshold for display: -1 -> '−1', 0.5 -> '0.5'."""
    return f"{x:g}".replace("-", MINUS)


def chiral_note(n_stereo, n_unassigned=0, meso=False):
    """Short advisory sentence when chiral separation is relevant for enantiomers (None when achiral)."""
    if not n_stereo:
        return None
    if meso:
        return f"Chiral: not needed ({n_stereo} stereocentre{'s' if n_stereo > 1 else ''}, meso / achiral)."
    extra = f" ({n_unassigned} unspecified in input)" if n_unassigned else ""
    return f"Chiral column needed only for enantiomer separation ({n_stereo} stereocentre{'s' if n_stereo > 1 else ''}{extra})."


def mode_rows(*, ph, logd, tpsa, mw, charge, f_neutral, permanent, fixed_charge, n_stereo=0, n_unassigned=0, meso=False, aromatic=False, th=THRESHOLDS):
    """-> [[mode, recommendation, reason], ...] in order: RP, Polar-RP, HILIC, Ion-pair RP, Mixed-mode / ion exchange (+ SEC if MW > 5000)."""
    at = f"at pH {ph:g}"
    rows = []

    # ---- RP (C18)
    if logd is None:
        rows.append(["RP", "possible", "permanently charged: retention on C18 rests on the lipophilic tail"])
    elif logd >= th.rp_good:
        rows.append(["RP", "good", f"logD {logd_text(logd)} {at} is at least {_num(th.rp_good)}: well retained on C18"])
    elif logd >= th.rp_possible:
        rows.append(["RP", "possible", f"logD {logd_text(logd)} {at} is between {_num(th.rp_possible)} and {_num(th.rp_good)}: moderate C18 retention"])
    else:
        rows.append(["RP", "poor", f"logD {logd_text(logd)} {at} is below {_num(th.rp_possible)}: elutes near the void volume on standard C18"])

    # ---- Polar-RP (HSS T3 / PFP / Phenyl-Hexyl)
    prp_lo = th.polar_rp_arom_low if (aromatic and tpsa < th.polar_rp_arom_tpsa) else th.polar_rp_low
    if logd is None:
        rows.append(["Polar-RP", "possible", "permanently charged: polar-embedded RP or PFP can retain aromatic / moderately lipophilic ions"])
    elif prp_lo <= logd < th.polar_rp_high:
        why_arom = " (aromatic π–π / polar interaction)" if (aromatic and logd < th.polar_rp_low) else ""
        rows.append(["Polar-RP", "good", f"logD {logd_text(logd)} {at} is in [{_num(prp_lo)}, {_num(th.polar_rp_high)}){why_arom}: well suited for HSS T3, polar-embedded C18 or PFP"])
    elif th.polar_rp_possible_low <= logd < prp_lo or th.polar_rp_high <= logd < th.polar_rp_possible_high:
        rows.append(["Polar-RP", "possible", f"logD {logd_text(logd)} {at}: usable on polar-embedded RP / PFP, though {'HILIC' if logd < prp_lo else 'standard C18'} is more direct"])
    else:
        rows.append(["Polar-RP", "poor", f"logD {logd_text(logd)} {at}: {'too polar — use HILIC or IEX' if logd < th.polar_rp_possible_low else 'strongly lipophilic — standard C18 / C8 is simpler'}"])

    # ---- HILIC
    if logd is None:
        rows.append(["HILIC", "good", "permanently charged: polar headgroup retains in HILIC"])
    elif logd < th.hilic_good:
        rows.append(["HILIC", "good", f"logD {logd_text(logd)} {at} is below {_num(th.hilic_good)}: polar, well retained in HILIC"])
    elif tpsa >= th.tpsa_high and logd < th.hilic_good_polar_logd:
        rows.append(["HILIC", "good", f"TPSA {tpsa:.0f} Å² ≥ {th.tpsa_high:g} and logD {logd_text(logd)} {at} < {_num(th.hilic_good_polar_logd)}: polar"])
    elif permanent and logd > th.hilic_poor and tpsa >= th.hilic_head_tpsa:
        rows.append(["HILIC", "possible", f"permanent charge with polar headgroup (TPSA {tpsa:.0f} Å²) despite lipophilic logD {logd_text(logd)}: class-based HILIC lipidomics works"])
    elif logd > th.hilic_poor:
        rows.append(["HILIC", "poor", f"logD {logd_text(logd)} {at} is above {_num(th.hilic_poor)}: too lipophilic for HILIC retention"])
    else:
        rows.append(["HILIC", "possible", f"logD {logd_text(logd)} {at} is between {_num(th.hilic_good)} and {_num(th.hilic_poor)}; TPSA {tpsa:.0f} Å²"])

    # ---- Ion-pair RP
    charged = permanent or f_neutral < th.charged_below
    if charged and (logd is None or logd < th.ion_pair_logd):
        rows.append(["Ion-pair RP", "possible", "charged " + at + (" and logD is not defined" if logd is None else f" with logD {logd_text(logd)} below {_num(th.ion_pair_logd)}")
                     + ": an ion-pair reagent adds retention but is not MS-friendly"])
    elif not charged:
        rows.append(["Ion-pair RP", "poor", f"{100 * f_neutral:.0f} % of molecules are uncharged {at}: nothing to pair"])
    else:
        rows.append(["Ion-pair RP", "poor", f"charged {at} but logD {logd_text(logd)} is at least {_num(th.ion_pair_logd)}: plain RP already retains it"])

    # ---- Mixed-mode / ion exchange
    kind = "cation" if charge > 0 or (permanent and fixed_charge > 0) else "anion"
    if permanent:
        rows.append(["Mixed-mode / ion exchange", "possible", f"permanent charge ({charge_text(fixed_charge)}): {kind} exchange or mixed-mode"])
    elif abs(charge) >= th.mixed_mode_charge:
        rows.append(["Mixed-mode / ion exchange", "possible", f"net charge {charge_text(charge)} {at} (|q| ≥ {th.mixed_mode_charge}): {kind} exchange or mixed-mode"])
    elif charged and logd is not None and logd < th.mixed_mode_polar_logd:
        rows.append(["Mixed-mode / ion exchange", "possible", f"charged and very polar (logD {logd_text(logd)} {at}): {kind} exchange or mixed-mode can help"])
    else:
        rows.append(["Mixed-mode / ion exchange", "poor", f"net charge {charge_text(charge)} {at}, not permanently charged: RP or HILIC is simpler"])

    # ---- SEC (only shown when actually applicable: MW > 5000 Da)
    if mw > th.sec_mw:
        rows.append(["SEC", "good", f"MW {mw:.0f} Da is above {th.sec_mw:g}: proteins / polymers"])
    return rows


MODE_LABELS = {"Mixed-mode / ion exchange": "Mixed-mode / IEX", "Polar-RP": "Polar-RP (T3 / PFP)"}
MODE_LEVELS = {"good": "good", "possible": "possible", "poor": "poor"}


def mode_chips(rows):
    """mode_rows -> [(chip label, chip level, help)]."""
    return [(MODE_LABELS.get(mode, mode), MODE_LEVELS[rec], reason) for mode, rec, reason in rows if rec in MODE_LEVELS]


def _intervals(mask, ph):
    """Consecutive True runs of ``mask`` on the pH grid -> [(lo, hi), ...]."""
    out, start = [], None
    for i, m in enumerate(mask):
        if m and start is None:
            start = i
        if start is not None and (not m or i == len(mask) - 1):
            end = i if m else i - 1
            out.append((float(ph[start]), float(ph[end])))
            start = None
    return out


def _range_text(ranges):
    return " or ".join(f"{lo:g}–{hi:g}" if hi > lo else f"{lo:g}" for lo, hi in ranges)


def site_window_text(site, th=THRESHOLDS):
    lo, hi = site.pka - th.window, site.pka + th.window
    below, above = ("neutral", "anion") if site.kind == "acid" else ("cation", "neutral")
    parts = []
    if lo > PH_MIN:
        parts.append(f"{below} at pH ≤ {lo:.1f}")
    if hi < PH_MAX:
        parts.append(f"{above} at pH ≥ {hi:.1f}")
    return f"{site.label} ({site.kind}, pKa {site.pka:.1f}): >99 % " + (" / ".join(parts) if parts else "one form over the whole range")


def robust_ph_ranges(sites, ph_grid, th=THRESHOLDS):
    """pH ranges in which every site is >99 % one form (outside pKa ± window for all sites)."""
    ok = np.ones(len(ph_grid), dtype=bool)
    for s in sites:
        ok &= (ph_grid <= s.pka - th.window + 1e-9) | (ph_grid >= s.pka + th.window - 1e-9)
    return _intervals(ok, ph_grid)


def neutral_ph_ranges(f_neutral, ph_grid, th=THRESHOLDS):
    return _intervals(f_neutral >= th.neutral_fraction, ph_grid)


def ph_notes(sites, ph, ph_grid, f_neutral, logp, permanent, th=THRESHOLDS):
    """Notes about the mobile-phase pH: the window of every site, the robust ranges, and whether ``ph`` is on a slope."""
    if not sites:
        return ["No ionizable site found: the molecule stays in one charge state over the whole pH range, so retention does not depend on pH."]
    shown = sorted(sorted(sites, key=lambda s: (abs(s.pka - ph), s.atom))[:th.max_site_notes], key=lambda s: (s.pka, s.atom))
    items = [site_window_text(s, th) for s in shown]
    if len(sites) > len(shown):
        items.append(f"{len(sites) - len(shown)} more sites not listed here (the ranges below use all {len(sites)}); see the table.")
    ranges = robust_ph_ranges(sites, ph_grid, th)
    if ranges:
        items.append(f"Robust mobile-phase pH (every site >99 % one form, pKa ± {th.window:g}): pH {_range_text(ranges)}.")
    else:
        items.append(f"No pH between {PH_MIN:g} and {PH_MAX:g} keeps every site >99 % one form: retention depends on pH however it is set.")
    near = [s for s in sites if abs(ph - s.pka) < th.window]
    if near:
        items.append(f"pH {ph:g} is within ± {th.window:g} of the pKa of " + ", ".join(f"{s.label} ({s.pka:.1f})" for s in near)
                     + ": a small pH shift changes charge and retention, so buffer well.")
    if not permanent:
        neutral = neutral_ph_ranges(f_neutral, ph_grid, th)
        if neutral:
            top = logp + float(np.log10(f_neutral.max()))
            items.append(f"The uncharged form is at least {100 * th.neutral_fraction:.0f} % of the molecules at pH {_range_text(neutral)} (logD up to {logd_text(top)}).")
        else:
            items.append(f"The uncharged form never reaches {100 * th.neutral_fraction:.0f} % at any pH (zwitterion or close sites): logD stays below logP.")
    return items
