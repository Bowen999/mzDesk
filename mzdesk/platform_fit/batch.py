"""Batch processing for Detectability (Targeted Method, Platform, Separation, Adducts).

Accepts multi-line pasted text or CSV/TSV files containing SMILES, InChI, compound names / database IDs,
or two-column ``Label,SMILES`` / ``Label\\tSMILES`` rows.

Limits:
  - Hosted (MZDESK_HOSTED=1): up to 100 SMILES/InChI rows, up to 30 Name/ID rows requiring online lookup.
  - Local:                    up to 500 SMILES/InChI rows, up to 100 Name/ID rows requiring online lookup.

Per-row errors never abort the batch: invalid structures or unresolved names are reported in place
with status="error" so the rest of the table and CSV/TSV export remain complete.
"""
from __future__ import annotations

import csv
import io
import re
import time
from dataclasses import dataclass

from mzdesk.api.common import InputError

TARGETS = ("targeted_method", "platform_fit", "separation", "adducts")
HOSTED_LIMITS = {"smiles": 100, "names": 30}
LOCAL_LIMITS = {"smiles": 500, "names": 100}

_HEADER_TOKENS = frozenset({
    "smiles", "canonical_smiles", "isomeric_smiles", "structure", "inchi", "compound",
    "name", "compound_name", "label", "id", "identifier", "query", "metabolite", "analyte",
})
_STRUCT_HEADERS = frozenset({"smiles", "canonical_smiles", "isomeric_smiles", "structure", "inchi"})
_LABEL_HEADERS = frozenset({"name", "compound_name", "label", "compound", "id", "identifier", "metabolite", "analyte"})


def limits(hosted: bool) -> dict:
    return dict(HOSTED_LIMITS if hosted else LOCAL_LIMITS)


@dataclass
class BatchEntry:
    index: int
    raw: str
    label: str
    query: str
    kind: str                # "SMILES" | "InChI" | "Name"
    needs_network: bool


def _try_local_structure(token: str):
    """Return (kind, canonical_smiles, warning) if token parses locally as InChI or SMILES, else None."""
    from rdkit import Chem
    from mzdesk.identity import resolve

    s = (token or "").strip()
    if not s:
        return None
    if s.startswith("InChI="):
        mol = Chem.MolFromInchi(s)
        if mol is not None:
            return "InChI", Chem.MolToSmiles(mol), ""
        return "InChI", None, "InChI could not be parsed."

    detected = resolve.detect(s)
    if detected == "SMILES":
        mol, repaired = resolve.parse_smiles(s)
        if mol is not None:
            smi = Chem.MolToSmiles(mol)
            warn = f"Aromatic N repaired ([nH]): {smi}." if repaired else ""
            return "SMILES", smi, warn
    # Also accept repaired SMILES that resolve.detect might label as Name (e.g. unbracketed pyrrole `n`)
    if any(ch in s for ch in "=#()[]@/\\0123456789") and " " not in s and detected == "Name":
        mol, repaired = resolve.parse_smiles(s)
        if mol is not None:
            smi = Chem.MolToSmiles(mol)
            warn = f"Aromatic N repaired ([nH]): {smi}." if repaired else ""
            return "SMILES", smi, warn
    return None


def _split_row(line: str, delim: str | None) -> list[str]:
    if delim is None:
        return [line.strip()]
    reader = csv.reader([line], delimiter=delim)
    return [c.strip() for c in next(reader, [line.strip()])]


def _detect_delimiter(lines: list[str]) -> str | None:
    sample = lines[:10]
    if any("\t" in ln for ln in sample):
        return "\t"
    # Check CSV only if commas are used as column separators (not solely inside SMILES or chemical names like "1,2-...")
    comma_rows = 0
    for ln in sample:
        parts = _split_row(ln, ",")
        if len(parts) >= 2:
            comma_rows += 1
    if comma_rows == len(sample) and len(sample) >= 1:
        # Confirm header or two-column structure/label pattern rather than a single IUPAC name with commas
        first = _split_row(sample[0], ",")
        if any(c.lower().strip() in _HEADER_TOKENS for c in first):
            return ","
        if len(first) == 2 and (_try_local_structure(first[0]) is not None or _try_local_structure(first[1]) is not None):
            return ","
    return None


def parse_entries(text: str) -> list[BatchEntry]:
    """Parse pasted lines or CSV/TSV text into BatchEntry objects."""
    if not isinstance(text, str) or not text.strip():
        raise InputError("Enter at least one compound (one SMILES, InChI or name per line).")
    raw_lines = [ln.strip() for ln in text.replace("\r\n", "\n").replace("\r", "\n").split("\n")]
    lines = [ln for ln in raw_lines if ln and not ln.startswith("#")]
    if not lines:
        raise InputError("Enter at least one compound (one SMILES, InChI or name per line).")

    delim = _detect_delimiter(lines)
    struct_col = label_col = None
    start = 0
    if delim is not None:
        head = [c.lower().strip() for c in _split_row(lines[0], delim)]
        if any(c in _HEADER_TOKENS for c in head):
            start = 1
            for i, col in enumerate(head):
                if col in _STRUCT_HEADERS and struct_col is None:
                    struct_col = i
                elif col in _LABEL_HEADERS and label_col is None:
                    label_col = i
            if struct_col is None:
                struct_col = label_col if label_col is not None else 0
                if label_col == struct_col:
                    label_col = None
    else:
        if lines[0].lower().strip() in _HEADER_TOKENS and len(lines) > 1:
            start = 1

    entries: list[BatchEntry] = []
    for idx, ln in enumerate(lines[start:], start=1):
        cols = _split_row(ln, delim)
        cols = [c for c in cols]
        if not any(cols):
            continue
        label = ""
        query = ""
        if struct_col is not None and struct_col < len(cols):
            query = cols[struct_col].strip()
            if label_col is not None and label_col < len(cols):
                label = cols[label_col].strip()
            if not query and label:
                query, label = label, ""
        elif len(cols) >= 2:
            c0, c1 = cols[0].strip(), cols[1].strip()
            # Prefer whichever column parses locally as a SMILES or InChI
            p0 = _try_local_structure(c0)
            p1 = _try_local_structure(c1)
            if p1 is not None and p0 is None:
                label, query = c0, c1
            elif p0 is not None and p1 is None:
                query, label = c0, c1
            elif p1 is not None:
                label, query = c0, c1
            else:
                label, query = c0, c1
        else:
            query = cols[0].strip()

        if not query:
            continue
        local = _try_local_structure(query)
        if local is not None:
            kind = local[0]
            needs_net = False
        else:
            kind = "Name"
            needs_net = True
        entries.append(BatchEntry(index=len(entries) + 1, raw=ln, label=label or query, query=query, kind=kind, needs_network=needs_net))

    if not entries:
        raise InputError("No valid compound rows found in input.")
    return entries


def check_limits(entries: list[BatchEntry], hosted: bool) -> dict:
    lim = limits(hosted)
    n_total = len(entries)
    n_names = sum(1 for e in entries if e.needs_network)
    if n_total > lim["smiles"]:
        raise InputError(f"Batch limit exceeded: {n_total} compounds submitted, maximum is {lim['smiles']}"
                         + (" on the hosted server (use the local version for up to 500)." if hosted else "."))
    if n_names > lim["names"]:
        raise InputError(f"Name / ID lookup limit exceeded: {n_names} names/IDs require online lookup, maximum is {lim['names']}"
                         + (" on the hosted server (paste SMILES/InChI for up to 100, or use the local version)." if hosted
                            else " (paste SMILES/InChI for up to 500)."))
    return {"total": n_total, "names": n_names, "structures": n_total - n_names, "limits": lim}


def _resolve_entry(entry: BatchEntry, name_cache: dict, last_net: list[float], allow_network: bool):
    """Return (smiles, inchikey, formula, mw, warnings, error)."""
    from rdkit import Chem
    from rdkit.Chem import Descriptors, inchi, rdMolDescriptors
    from mzdesk.identity import resolve

    warns = []
    smiles = None
    if not entry.needs_network:
        parsed = _try_local_structure(entry.query)
        if parsed is None or parsed[1] is None:
            return None, "", "", None, [], (parsed[2] if parsed else "Could not parse structure.")
        smiles = parsed[1]
        if parsed[2]:
            warns.append(parsed[2])
    else:
        key = entry.query.lower()
        if key in name_cache:
            cached = name_cache[key]
            if isinstance(cached, Exception):
                return None, "", "", None, [], str(cached)
            smiles = cached
        else:
            if not allow_network:
                return None, "", "", None, [], "Online lookup is disabled; enter SMILES or InChI instead."
            # Respect PubChem 5 req/s rate limit across uncached lookups
            wait = 0.22 - (time.monotonic() - last_net[0])
            if last_net[0] > 0 and wait > 0:
                time.sleep(wait)
            last_net[0] = time.monotonic()
            try:
                smiles = resolve.to_smiles(entry.query)
                name_cache[key] = smiles
            except Exception as exc:  # noqa: BLE001
                name_cache[key] = exc
                return None, "", "", None, [], str(exc)

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, "", "", None, [], "RDKit could not parse resolved SMILES."
    try:
        ik = inchi.MolToInchiKey(mol) or ""
    except Exception:  # noqa: BLE001
        ik = ""
    formula = rdMolDescriptors.CalcMolFormula(mol)
    mw = float(Descriptors.MolWt(mol))
    if len(Chem.GetMolFrags(mol)) > 1:
        warns.append("Salt/mixture: largest organic component analyzed.")
    if any(a.GetIsotope() for a in mol.GetAtoms()):
        warns.append("Isotope labels present (m/z calculated for unlabelled compound).")
    return smiles, ik, formula, mw, warns, None


def _cell_plain(val) -> str:
    if isinstance(val, dict):
        return str(val.get("badge") or val.get("text") or "")
    return str(val if val is not None else "")


def _export_csv_tsv(prefix: str, columns: list[str], export_rows: list[list[str]]) -> list[dict]:
    files = []
    for ext, delim, mime in (("csv", ",", "text/csv;charset=utf-8"),
                             ("tsv", "\t", "text/tab-separated-values;charset=utf-8")):
        buf = io.StringIO()
        w = csv.writer(buf, delimiter=delim, lineterminator="\n")
        w.writerow(columns)
        w.writerows(export_rows)
        files.append({"name": f"{prefix}.{ext}", "content": buf.getvalue(), "mime": mime})
    return files


# ---------------------------------------------------------------- target runners
def _run_targeted_one(entry: BatchEntry, smiles: str, ik: str, formula: str, mw: float, base_warns: list[str], opts: dict):
    from mzdesk.platform_fit import adduct_rules as ar
    from mzdesk.workflows import targeted_method as tm
    from mzdesk.workflows import targeted_rules as rules

    additive = opts["additive"]
    ph = opts["ph"]
    ph_given = opts["ph_given"]
    alkali = opts["alkali"]
    instrument = opts["instrument"]
    enrich_names = opts["enrich_names"]

    q = tm.Query(smiles=smiles, name=entry.label, ph=ph, ph_given=ph_given,
                 additive=additive, instrument=instrument, alkali=alkali,
                 skip_lookup=not enrich_names, warnings=list(base_warns))
    step5_blocks = []

    def _capture(step_id, status, _note, blocks):
        if step_id == 5 and blocks:
            step5_blocks[:] = blocks

    res = tm.run_query(q, progress=_capture)

    sheet_blk = next((b for b in res["blocks"] if b["id"] == "method_sheet"), None)
    sheet = {}
    if sheet_blk:
        for r in sheet_blk["data"]["rows"]:
            sheet[r[0]] = _cell_plain(r[1])

    # Extract 2nd ion from Step 5 (Adducts) if present
    second_ion = "—"
    if step5_blocks:
        ion_rows = step5_blocks[0]["data"].get("rows") or []
        main_ion_txt = sheet.get("Main ion", "")
        pol_txt = sheet.get("Polarity", "")
        want_sign = "-" if "−" in pol_txt or "-" in pol_txt else "+"
        for r in ion_rows:
            cells = r["cells"] if isinstance(r, dict) else r
            ion_name = _cell_plain(cells[0])
            ion_mz = _cell_plain(cells[2])
            if not ion_name or ion_name == main_ion_txt:
                continue
            is_neg = ion_name.endswith("-") or ion_name.endswith("−")
            if (want_sign == "-" and is_neg) or (want_sign == "+" and not is_neg):
                second_ion = f"{ion_name} ({ion_mz})"
                break

    verdict = sheet.get("Can it be measured", "—")
    warns = [w for w in res.get("warnings", []) if "PubChem" not in w]
    status_txt = "; ".join(warns[:2]) if warns else "OK"
    row_dict = {
        "index": entry.index,
        "status": "ok",
        "smiles": smiles,
        "inchikey": ik,
        "label": entry.label,
        "verdict": verdict,
        "platform": sheet.get("Platform", "—"),
        "cells": [
            str(entry.index),
            entry.label,
            formula,
            f"{mw:.2f}",
            verdict,
            sheet.get("Platform", "—"),
            sheet.get("Column", "—"),
            sheet.get("Mobile phase / pH", "—"),
            sheet.get("Polarity", "—"),
            sheet.get("Main ion", "—"),
            sheet.get("Theoretical m/z", "—"),
            second_ion,
            sheet.get("Derivatization", "—"),
            sheet.get("Non-MS alternative", "—"),
            sheet.get("Published methods", "—"),
            status_txt,
        ],
    }
    return row_dict


def _run_platform_one(entry: BatchEntry, smiles: str, ik: str, formula: str, mw: float, base_warns: list[str], opts: dict):
    from mzdesk.platform_fit import platform_engine as pe_plat

    res = pe_plat.assess(smiles)
    by_label = {t["label"]: t for t in res.tiles}

    def tile_str(name):
        t = by_label.get(name)
        if not t:
            return "—"
        st = t["status"]
        val = t.get("value") or ""
        return f"{st}" + (f" ({val})" if val and val != st else "")

    cil_ch = ", ".join(res.cil["short"]) if res.cil["short"] else "—"
    warns = list(base_warns) + [w for w in res.warnings if w not in base_warns]
    return {
        "index": entry.index,
        "status": "ok",
        "smiles": smiles,
        "inchikey": ik,
        "label": entry.label,
        "verdict": "Yes" if res.best_platform != "No direct platform" else "No",
        "platform": res.best_platform,
        "cells": [
            str(entry.index),
            entry.label,
            formula,
            f"{mw:.2f}",
            res.best_platform,
            tile_str("RP LC-MS"),
            tile_str("HILIC LC-MS"),
            tile_str("Lipidomics"),
            tile_str("CIL Metabolomics"),
            tile_str("LC-APCI / APPI"),
            tile_str("GC-MS"),
            cil_ch,
            "; ".join(warns[:2]) if warns else "OK",
        ],
    }


def _run_separation_one(entry: BatchEntry, smiles: str, ik: str, formula: str, mw: float, base_warns: list[str], opts: dict):
    from mzdesk.platform_fit import pka_engine as pe
    from mzdesk.platform_fit import separation_rules as sr

    ph = opts["ph"]
    a = pe.analyze_with_fallback(smiles)
    st = a.at(ph)
    q_dom, f = st["charge"], st["f_neutral"]
    aromatic = any(at.GetIsAromatic() for at in a.mol.GetAtoms())
    rows = sr.mode_rows(ph=ph, logd=st["logd"], tpsa=a.tpsa, mw=a.mw, charge=q_dom, f_neutral=f, permanent=a.permanent,
                        fixed_charge=a.fixed_charge, n_stereo=a.n_stereo, n_unassigned=a.n_unassigned, meso=a.meso, aromatic=aromatic)
    by_mode = {r[0]: r[1] for r in rows}
    order = {"good": 2, "possible": 1, "poor": 0}
    best = max(rows, key=lambda r: order.get(r[1], -1))
    ranges = sr.robust_ph_ranges(a.sites, a.ph)
    robust = "pH-independent" if not a.sites else (", ".join(f"{lo:.1f}–{hi:.1f}" for lo, hi in ranges) if ranges else "none")
    logd_s = sr.logd_text(st["logd"]) if st["logd"] is not None else "—"
    f_s = f"{100 * f:.1f}%" if f >= 0.001 else ("<0.1%" if f > 0 else "0%")
    warns = list(base_warns) + [w for w in a.notes if not w.startswith(("Input neutralized", "Permanent charge"))]
    return {
        "index": entry.index,
        "status": "ok",
        "smiles": smiles,
        "inchikey": ik,
        "label": entry.label,
        "verdict": best[1],
        "platform": best[0],
        "cells": [
            str(entry.index),
            entry.label,
            formula,
            sr.logd_text(a.logp),
            logd_s,
            sr.charge_text(q_dom),
            f_s,
            f"{best[0]} ({best[1]})",
            by_mode.get("RP", "—"),
            by_mode.get("Polar-RP (T3 / PFP)", "—"),
            by_mode.get("HILIC", "—"),
            by_mode.get("Ion-pair", "—"),
            by_mode.get("Mixed-mode / IEX", "—"),
            robust,
            "; ".join(warns[:2]) if warns else "OK",
        ],
    }


def _run_adducts_one(entry: BatchEntry, smiles: str, ik: str, formula: str, mw: float, base_warns: list[str], opts: dict):
    from mzdesk.platform_fit import adduct_rules as ar

    mode = opts["ion_mode"]
    additive = opts["additive"]
    ph = opts["ph"]
    alkali = opts["alkali"]
    res = ar.predict(smiles, mode, additive, alkali=alkali, ph=ph)
    top = res.ions[0] if res.ions else None
    top3 = ", ".join(f"{i.adduct} ({i.mz:.4f})" for i in res.ions[:3]) if res.ions else "—"
    warns = list(base_warns) + [w for w in res.warnings if not w.startswith(("Input neutralized", "Permanent charge"))]
    return {
        "index": entry.index,
        "status": "ok",
        "smiles": smiles,
        "inchikey": ik,
        "label": entry.label,
        "verdict": top.likelihood if top else "none",
        "platform": top.adduct if top else "none",
        "cells": [
            str(entry.index),
            entry.label,
            res.formula or formula,
            mode,
            top.adduct if top else "none expected",
            f"{top.mz:.4f}" if top and top.mz is not None else "—",
            top.likelihood if top else "—",
            top3,
            "; ".join(warns[:2]) if warns else "OK",
        ],
    }


COLUMNS = {
    "targeted_method": ["#", "Compound", "Formula", "MW", "Verdict", "Platform", "Column", "Mobile phase / pH",
                        "Polarity", "Main ion", "Theoretical m/z", "2nd ion", "Derivatization", "Non-MS", "Published methods", "Notes"],
    "platform_fit": ["#", "Compound", "Formula", "MW", "Best platform", "RP LC-MS", "HILIC LC-MS", "Lipidomics",
                     "CIL Metabolomics", "LC-APCI / APPI", "GC-MS", "CIL channels", "Notes"],
    "separation": ["#", "Compound", "Formula", "logP", "logD @ pH", "Charge", "% Neutral", "Best mode",
                   "RP", "Polar-RP", "HILIC", "Ion-pair", "Mixed-mode / IEX", "Robust pH", "Notes"],
    "adducts": ["#", "Compound", "Formula", "Ion mode", "Dominant ion", "m/z", "Likelihood", "Top 3 ions", "Notes"],
}


def run_batch(target: str, text: str, options: dict | None = None, *, hosted: bool = False, allow_network: bool = True) -> dict:
    """Execute a Detectability batch screening run and return table rows, summary stats and CSV/TSV downloads."""
    from mzdesk.platform_fit import adduct_rules as ar
    from mzdesk.spec import TARGETED_INSTRUMENTS

    if target not in TARGETS:
        raise InputError(f"Unsupported batch target '{target}'. Must be one of: {', '.join(TARGETS)}.")
    entries = parse_entries(text)
    meta = check_limits(entries, hosted)
    raw_opts = options or {}

    # Validate target-specific options
    additive = str(raw_opts.get("additive") or "Formic acid").strip()
    if additive not in ar.ADDITIVES:
        raise InputError(f"Mobile phase additive must be one of: {', '.join(ar.ADDITIVES)}.")
    raw_ph = raw_opts.get("ph")
    ph_given = raw_ph is not None and str(raw_ph).strip() != ""
    if ph_given:
        try:
            ph = float(raw_ph)
        except (TypeError, ValueError):
            raise InputError("pH must be a number between 0 and 14.") from None
        if not 0.0 <= ph <= 14.0:
            raise InputError("pH must be between 0 and 14.")
    else:
        ph = 2.7 if target == "separation" else ar.additive(additive).ph
    alkali = True if raw_opts.get("alkali") is None else bool(raw_opts.get("alkali"))
    instrument = str(raw_opts.get("instrument") or "Any").strip()
    if instrument == "LC-MS":
        instrument = "LC-MS (ESI)"
    if instrument not in TARGETED_INSTRUMENTS:
        raise InputError(f"Instrument must be one of: {', '.join(TARGETED_INSTRUMENTS)}.")
    ion_mode = str(raw_opts.get("ion_mode") or "Positive").strip()
    if ion_mode not in ar.POLARITIES:
        raise InputError(f"Ion mode must be one of: {', '.join(ar.POLARITIES)}.")
    enrich_names = bool(raw_opts.get("enrich_names", False))

    opts = {
        "additive": additive,
        "ph": ph,
        "ph_given": ph_given,
        "alkali": alkali,
        "instrument": instrument,
        "ion_mode": ion_mode,
        "enrich_names": enrich_names,
    }
    runner = {
        "targeted_method": _run_targeted_one,
        "platform_fit": _run_platform_one,
        "separation": _run_separation_one,
        "adducts": _run_adducts_one,
    }[target]
    cols = list(COLUMNS[target])
    if target == "separation":
        cols[4] = f"logD (pH {ph:g})"

    t0 = time.perf_counter()
    name_cache: dict = {}
    last_net = [0.0]
    rows = []
    export_rows = []
    export_cols = cols + ["SMILES", "InChIKey"]

    for entry in entries:
        smiles, ik, formula, mw, warns, err = _resolve_entry(entry, name_cache, last_net, allow_network)
        if err is not None:
            pad = ["—"] * (len(cols) - 3)
            cells = [str(entry.index), entry.label] + pad + [f"Error: {err}"]
            rows.append({"index": entry.index, "status": "error", "smiles": "", "inchikey": "",
                         "label": entry.label, "verdict": "Error", "platform": "—", "cells": cells})
            export_rows.append(cells + ["", ""])
            continue
        try:
            r = runner(entry, smiles, ik, formula, mw, warns, opts)
        except Exception as exc:  # noqa: BLE001 — isolate per-row failures
            pad = ["—"] * (len(cols) - 3)
            cells = [str(entry.index), entry.label] + pad + [f"Error: {exc}"]
            r = {"index": entry.index, "status": "error", "smiles": smiles, "inchikey": ik,
                 "label": entry.label, "verdict": "Error", "platform": "—", "cells": cells}
        rows.append(r)
        export_rows.append(r["cells"] + [r["smiles"], r["inchikey"]])

    elapsed_s = round(time.perf_counter() - t0, 2)
    ok_rows = [r for r in rows if r["status"] == "ok"]
    err_rows = [r for r in rows if r["status"] != "ok"]
    summary = {
        "total": len(rows),
        "succeeded": len(ok_rows),
        "failed": len(err_rows),
        "elapsed_s": elapsed_s,
        "limits": meta["limits"],
    }
    if target == "targeted_method":
        summary["yes"] = sum(1 for r in ok_rows if r["verdict"] == "Yes")
        summary["possible"] = sum(1 for r in ok_rows if r["verdict"] == "Possible")
        summary["unlikely"] = sum(1 for r in ok_rows if r["verdict"] == "Unlikely")

    downloads = _export_csv_tsv(f"mzdesk_{target}_batch", export_cols, export_rows)
    return {
        "status": "ok",
        "target": target,
        "columns": cols,
        "rows": rows,
        "summary": summary,
        "downloads": downloads,
        "options": opts,
    }
