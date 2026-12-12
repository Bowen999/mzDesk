"""Known methods: published chromatography methods for a compound, plus the methods of the most similar compounds.

Sources (commercial-safe defaults):
  - Japanese Pharmacopoeia 18 (bundled, jp18.py)
  - RepoRT (downloaded once, report.py / report_setup.py)
  - MassBank AC$CHROMATOGRAPHY (downloaded once, massbank_methods.py / massbank_setup.py)
  - EPA & NIOSH official analytical methods (bundled US Federal Public Domain, epa_niosh.py)
  - GC-MS Metabolomics (MoNA FiehnLib + Osaka Univ. FukusakiLab; downloaded once, gcms_methods.py / gcms_setup.py)
  - FDA & Food (bundled US FDA Public Domain CAM / LIB 4422 / PAM I + optional Zenodo CC BY 4.0 OpenFood, fda_food.py / food_setup.py)
Opt-in non-commercial source (excluded from DEFAULT_SOURCES):
  - WHO Ph.Int. 13th ed. (CC BY-NC-SA 3.0 IGO; never bundled; opt-in via phint_setup.py --accept-non-commercial-license)

1. Exact: same connectivity key (first 14 characters of the InChIKey after largest fragment + neutralisation).
2. Similar (always computed, listed after the exact hits): score = w_structure * Tanimoto(Morgan r2, 2048 bits) + w_properties * mean(property terms);
   the property terms are exp(-|dlogP|/s), exp(-|dTPSA|/s), exp(-|dMW|/s) and the agreement of the charge class at pH 2.7 and 7.4
   (compound_index.Config holds every weight, scale and cut-off).
``search`` returns the structured result; ``page_outputs`` turns it into the blocks of the page (summary cards, exact-match table, grouped table of
the similar compounds; everything long sits behind "?" popovers, builders in mzdesk/api/blocks.py).
"""
import re
from dataclasses import dataclass, field

from mzdesk.api import blocks as bl
from mzdesk.methods import compound_index as ci
from mzdesk.methods import jp18, report

SOURCE_JP = "Japanese Pharmacopoeia"
SOURCE_REPORT = "RepoRT"
SOURCE_MASSBANK = "MassBank"
SOURCE_EPA_NIOSH = "EPA & NIOSH"
SOURCE_GCMS = "GC-MS Metabolomics"
SOURCE_FDA_FOOD = "FDA & Food"
SOURCE_PHINT = "WHO Ph.Int."

SOURCES = (SOURCE_JP, SOURCE_REPORT, SOURCE_MASSBANK, SOURCE_EPA_NIOSH, SOURCE_GCMS, SOURCE_FDA_FOOD, SOURCE_PHINT)
DEFAULT_SOURCES = (SOURCE_JP, SOURCE_REPORT, SOURCE_MASSBANK, SOURCE_EPA_NIOSH, SOURCE_GCMS, SOURCE_FDA_FOOD)
SHORT_NAME = {
    SOURCE_JP: "JP18",
    SOURCE_REPORT: "RepoRT",
    SOURCE_MASSBANK: "MassBank",
    SOURCE_EPA_NIOSH: "EPA/NIOSH",
    SOURCE_GCMS: "GC-MS",
    SOURCE_FDA_FOOD: "FDA/Food",
    SOURCE_PHINT: "Ph.Int.",
}
MISSING = "—"
MIN_RETAINED_RT = 2.0               # min: LC peaks below this likely elute near the void volume (unretained)


class QueryError(ValueError):
    """The query structure cannot be used."""


class IndexProblem(RuntimeError):
    """An index is stale or unreadable (not the user's input)."""


@dataclass
class Method:
    """One method (a row of the exact-match table or of a similar compound's group)."""
    source: str                    # badge label: "JP18" | "RepoRT" | "MassBank" | "EPA" | "NIOSH" | "FiehnLib" | "FDA" | "OpenFood" | "Ph.Int." ...
    compound: str
    match: str                     # "exact · same stereo" | "exact · stereo differs / not specified" | "similar"
    similarity: float | None       # None for exact hits shown as 1.00
    test: str
    column: str
    mobile: str
    detector: str
    rt: str | None
    reference: tuple               # (text, href or None)
    block_id: str | None = None    # JP only
    condition: str | None = None   # JP only: printed conditions
    label: str = ""                # text of the "Test / dataset" cell: JP "Purity (4) · p. 623", RepoRT "0382 AA_LC1 (RP)"
    monograph: str | None = None   # JP / Ph.Int.: shown before the label when it is not the compound's own monograph
    help: list = field(default_factory=list)       # test, reference and conditions / gradient lines for the row's "?"
    badge_tone: str = "report"     # UI badge tone: "jp" | "report" | "good" | "warn" | "neutral"
    is_lc_rt_min: bool = False     # True ONLY when rt is an LC retention time in minutes (eligible for void-RT check)


@dataclass
class SimilarCompound:
    name: str
    smiles: str
    key14: str
    score: float
    tanimoto: float
    d_logp: float
    d_tpsa: float
    d_mw: float
    q_low: int
    q_neutral: int
    sources: list
    methods: list = field(default_factory=list)


@dataclass
class Result:
    query: ci.Query
    exact: list
    similar: list
    searched: list                 # sources searched
    status: dict                   # source -> short description
    warnings: list
    cfg: ci.Config
    report_installed: bool | None = None       # None when RepoRT was not asked for
    report_commit: str = ""
    n_datasets: int = 0
    n_jp: int = 0
    # The true number of exact-match methods per source (keyed by SHORT_NAME; always includes "JP18" and "RepoRT"):
    # ``exact`` lists at most cfg.max_exact_per_source per compound & source, this counts them all.
    exact_totals: dict = field(default_factory=lambda: {"JP18": 0, "RepoRT": 0})
    licences: list = field(default_factory=list)
    missing_setup: dict = field(default_factory=dict)   # source -> setup command for requested but uninstalled sources

    @property
    def match(self):
        return "exact" if self.exact else "similar" if self.similar else "none"

    @property
    def methods(self):
        return self.exact + [m for s in self.similar for m in s.methods]


# ---------------------------------------------------------------- method rows
def _jp_method(jp, group, name, match, similarity, stereo_block=None, ik2_of=None, role_of=None):
    """One JP18 row for a group of records with identical conditions. Match: "exact · same stereo", "similar" ...; when the compound is only the
    monograph's substance and the test measures something else, " · monograph substance (test measures: ...)" is added."""
    r = jp.records[group[0]]
    text = jp18.test_text(r)
    if len(group) > 1:
        text += f" (+{len(group) - 1} more with identical conditions)"
    if stereo_block is not None:
        match = f"exact · {'same stereo' if ik2_of(group[0]) == stereo_block else 'stereo differs / not specified'}"
    if role_of and role_of(group[0]):
        head, _, tail = match.partition(" · ")
        match = f"{head} · monograph substance (test measures: {jp18.measures_text(r)})" + (f" · {tail}" if tail else "")
    reference = jp18.reference(r)
    more = f" (+{len(group) - 1})" if len(group) > 1 else ""
    page = r.get("page_printed") or r.get("page")
    label = _short_test(r) + (f" · p. {page}" if page else "") + more
    block_id = r["block_id"] + more
    condition = jp18.condition_text(r, jp.by_block)
    return Method(source="JP18", compound=name, match=match, similarity=similarity, test=text, column=jp18.column_text(r),
                  mobile=jp18.mobile_phase_text(r), detector=jp18.detector_text(r), rt=None, reference=reference, block_id=block_id, condition=condition,
                  label=label, monograph=r.get("monograph") or None,
                  help=[f"Test: {text}", f"Reference: {reference[0]}, block {block_id}", f"Printed conditions: {condition}"],
                  badge_tone="jp", is_lc_rt_min=False)


def _report_method(rep, ds_idx, rts, name, match, similarity, stereo_block=None, ik2s=()):
    ds = rep.datasets[ds_idx]
    if stereo_block is not None:
        match = f"exact · {'same stereo' if stereo_block in ik2s else 'stereo differs / not specified'}"
    reference = report.reference(ds)
    gradient = _gradient_points(ds)
    return Method(source="RepoRT", compound=name, match=match, similarity=similarity, test=report.dataset_title(ds),
                  column=report.column_text(ds), mobile=report.mobile_phase_text(ds), detector="MS", rt=ci.rt_text(rts),
                  reference=reference, label=report.dataset_title(ds),
                  help=[f"Reference: {reference[0]}"] + ([gradient] if gradient else []),
                  badge_tone="report", is_lc_rt_min=True)


def _dict_method(entry, name, match, similarity, stereo_block=None):
    """Convert a standardized 14-key entry dict (from MassBank / EPA-NIOSH / GC-MS / FDA-Food / Ph.Int.) into a Method."""
    if stereo_block is not None:
        blocks = entry.get("stereo_blocks") or ()
        match = f"exact · {'same stereo' if stereo_block in blocks else 'stereo differs / not specified'}"
    ref = entry.get("reference") or ("", None)
    return Method(
        source=entry["source"],
        compound=name,
        match=match,
        similarity=similarity,
        test=entry.get("test") or entry.get("label") or "",
        column=entry.get("column") or MISSING,
        mobile=entry.get("mobile") or MISSING,
        detector=entry.get("detector") or MISSING,
        rt=entry.get("rt"),
        reference=(ref[0], ref[1]),
        label=entry.get("label") or entry.get("test") or "",
        monograph=entry.get("monograph") or None,
        help=list(entry.get("help") or []),
        badge_tone=entry.get("badge_tone") or "report",
        is_lc_rt_min=bool(entry.get("is_lc_rt_min", False)),
    )


def _short_test(r):
    """"Purity (4)" from "Purity (4) 1,1′-[3,3′-dithiobis...]-L-diproline"; a short label is kept, a long one is cut."""
    t = r.get("test_label") or r.get("entry") or "Operating conditions"
    m = re.match(r"^(.*?\(\d+\))\s", t)
    if m:
        return m.group(1)
    return t if len(t) <= 40 else t[:39].rstrip() + "…"


def _gradient_points(ds):
    """"Gradient, % B: 0 min 5, 2 min 5, 13 min 95" from the dataset's gradient table (the varying eluent; B alone when there are two); "" when there is none."""
    g = ds.get("gradient") or {}
    t = g.get("t") or []
    letters = [L for L in "ABCD" if g.get(L)]
    if len(t) < 2 or not letters:
        return ""
    varying = [L for L in letters if max(g[L]) - min(g[L]) > 1e-9]
    show = "B" if varying in (["A", "B"], ["B"]) or not varying else varying[0]
    pts = [f"{x:g} min {round(v, 1):g}" for x, v in zip(t, g[show])]
    return f"Gradient, % {show}: " + ", ".join(pts[:12]) + (" …" if len(pts) > 12 else "")


def _jp_groups(jp, comp):
    """(groups of records with identical conditions, record -> stereo block, record -> role) of a compound."""
    refs, _rts, ik2 = jp.index.entries(comp)
    ids = [int(x) for x in refs]
    ik2_of = {int(r): bytes(k).decode() for r, k in zip(refs, ik2)}
    role = {int(r): int(x) for r, x in zip(refs, jp.index.roles(comp))}
    return jp18.groups(jp.records, ids, role), (lambda i: ik2_of[i]), (lambda i: role[i])


def _report_datasets(rep, comp):
    """{dataset index: ([rt, ...], {stereo blocks})} of a compound, best documented dataset first."""
    refs, rts, ik2 = rep.index.entries(comp)
    out = {}
    for r, t, k in zip(refs, rts, ik2):
        rec = out.setdefault(int(r), ([], set()))
        rec[0].append(float(t))
        rec[1].add(bytes(k).decode())
    return dict(sorted(out.items(), key=lambda kv: (report.metadata_gaps(rep.datasets[kv[0]]), kv[0])))


# ---------------------------------------------------------------- search
def search(
    smiles,
    sources=DEFAULT_SOURCES,
    cfg=ci.CONFIG,
    report_path=None,
    jp_dir=None,
    massbank_path=None,
    epa_dir=None,
    gcms_path=None,
    fda_dir=None,
    food_path=None,
    phint_path=None,
):
    """Methods for the compound (exact) and for the most similar compounds. Raises QueryError for a structure that cannot be used."""
    try:
        q = ci.make_query(smiles, cfg)
    except ValueError as exc:
        raise QueryError(str(exc)) from None
    warnings = [f"Structure: {n}." for n in q.norm.notes]
    if q.method != ci.METHOD_MOLGPKA:
        warnings.append("MolGpKa weights are not installed (python -m mzdesk.platform_fit.pka_setup): the charge class comes from functional groups.")
    sources = [s for s in SOURCES if s in set(sources)]
    res = Result(query=q, exact=[], similar=[], searched=[], status={}, warnings=warnings, cfg=cfg)
    for s in sources:
        res.exact_totals.setdefault(SHORT_NAME[s], 0)

    jp = rep = None
    # extra_libs: list of (lib_id, source_group, lib, entries_fn, rebuild_cmd)
    extra_libs = []

    if SOURCE_JP in sources:
        jp = jp18.load(cache_dir=jp_dir)
        _check(jp.index, cfg, "JP18")
        res.searched.append(SOURCE_JP)
        res.n_jp = len(jp.records)
        res.status[SOURCE_JP] = f"{len(jp.records)} LC / GC methods"

    if SOURCE_REPORT in sources:
        rep = report.load(report_path)
        res.report_installed = rep is not None
        if rep is None:
            res.status[SOURCE_REPORT] = f"not installed: run {report.SETUP_COMMAND}"
            res.missing_setup[SOURCE_REPORT] = report.SETUP_COMMAND
            warnings.append(f"RepoRT is not installed, so it was not searched: run {report.SETUP_COMMAND}.")
        else:
            _check(rep.index, cfg, "RepoRT")
            res.searched.append(SOURCE_REPORT)
            res.n_datasets, res.report_commit = len(rep.datasets), rep.commit
            res.status[SOURCE_REPORT] = f"{len(rep.datasets)} datasets, commit {rep.commit[:7]}"

    if SOURCE_MASSBANK in sources:
        from mzdesk.methods import massbank_methods as mbm
        mb = mbm.load(massbank_path)
        if mb is None:
            res.status[SOURCE_MASSBANK] = f"not installed: run {mbm.SETUP_COMMAND}"
            res.missing_setup[SOURCE_MASSBANK] = mbm.SETUP_COMMAND
            warnings.append(f"MassBank methods index is not installed: run {mbm.SETUP_COMMAND}.")
        else:
            _check(mb.index, cfg, "MassBank")
            res.searched.append(SOURCE_MASSBANK)
            res.status[SOURCE_MASSBANK] = mb.status_text()
            res.licences.append(mb.licence_note())
            extra_libs.append((SOURCE_MASSBANK, SOURCE_MASSBANK, mb, mbm.entries_for_compound, mbm.SETUP_COMMAND))

    if SOURCE_EPA_NIOSH in sources:
        from mzdesk.methods import epa_niosh
        epa = epa_niosh.load(cache_dir=epa_dir)
        if epa is not None:
            _check(epa.index, cfg, "EPA & NIOSH")
            res.searched.append(SOURCE_EPA_NIOSH)
            res.status[SOURCE_EPA_NIOSH] = epa.status_text()
            res.licences.append(epa.licence_note())
            extra_libs.append((SOURCE_EPA_NIOSH, SOURCE_EPA_NIOSH, epa, epa_niosh.entries_for_compound, None))

    if SOURCE_GCMS in sources:
        from mzdesk.methods import gcms_methods
        gcms = gcms_methods.load(gcms_path)
        if gcms is None:
            res.status[SOURCE_GCMS] = f"not installed: run {gcms_methods.SETUP_COMMAND}"
            res.missing_setup[SOURCE_GCMS] = gcms_methods.SETUP_COMMAND
            warnings.append(f"GC-MS Metabolomics index is not installed: run {gcms_methods.SETUP_COMMAND}.")
        else:
            _check(gcms.index, cfg, "GC-MS Metabolomics")
            res.searched.append(SOURCE_GCMS)
            res.status[SOURCE_GCMS] = gcms.status_text()
            res.licences.append(gcms.licence_note())
            extra_libs.append((SOURCE_GCMS, SOURCE_GCMS, gcms, gcms_methods.entries_for_compound, gcms_methods.SETUP_COMMAND))

    if SOURCE_FDA_FOOD in sources:
        from mzdesk.methods import fda_food
        fda_lib = fda_food.load_fda(cache_dir=fda_dir) if fda_food.DATA_FILE.is_file() else None
        food_lib = fda_food.load_open_food(food_path)
        parts_status = []
        if fda_lib is not None:
            _check(fda_lib.index, cfg, "FDA")
            parts_status.append(fda_lib.status_text())
            res.licences.append(fda_lib.licence_note())
            extra_libs.append(("FDA", SOURCE_FDA_FOOD, fda_lib, fda_food.entries_for_compound, None))
        if food_lib is not None:
            _check(food_lib.index, cfg, "OpenFood")
            parts_status.append(food_lib.status_text())
            res.licences.append(food_lib.licence_note())
            extra_libs.append(("OpenFood", SOURCE_FDA_FOOD, food_lib, fda_food.entries_for_compound, fda_food.SETUP_COMMAND))
        else:
            parts_status.append(f"OpenFood optional: run {fda_food.SETUP_COMMAND}")
        if fda_lib is not None or food_lib is not None:
            res.searched.append(SOURCE_FDA_FOOD)
            res.status[SOURCE_FDA_FOOD] = "; ".join(parts_status)
        else:
            res.status[SOURCE_FDA_FOOD] = f"not installed: run {fda_food.SETUP_COMMAND}"
            res.missing_setup[SOURCE_FDA_FOOD] = fda_food.SETUP_COMMAND
            warnings.append(f"FDA & Food index is not installed: run {fda_food.SETUP_COMMAND}.")

    if SOURCE_PHINT in sources:
        from mzdesk.methods import phint
        phi = phint.load(phint_path)
        if phi is None:
            res.status[SOURCE_PHINT] = f"not installed (opt-in non-commercial): run {phint.SETUP_COMMAND}"
            res.missing_setup[SOURCE_PHINT] = phint.SETUP_COMMAND
            warnings.append(f"WHO Ph.Int. is not installed (CC BY-NC-SA 3.0 IGO, non-commercial use only): run {phint.SETUP_COMMAND}.")
        else:
            _check(phi.index, cfg, "WHO Ph.Int.")
            res.searched.append(SOURCE_PHINT)
            res.status[SOURCE_PHINT] = phi.status_text()
            res.licences.append(phi.licence_note())
            extra_libs.append((SOURCE_PHINT, SOURCE_PHINT, phi, phint.entries_for_compound, phint.SETUP_COMMAND))

    for lib, cmd in [(jp, None), (rep, report.SETUP_COMMAND)] + [(x[2], x[4]) for x in extra_libs]:
        if lib is not None and lib.index.charge_method != q.method:
            warnings.append(f"Charge classes: the query used {q.method}, the {lib.index.meta.get('source')} index {lib.index.charge_method}"
                            + (f" (rebuild with {cmd} --force after installing MolGpKa)" if cmd else "") + ".")

    _exact(res, q, jp, rep, extra_libs)
    _similar(res, q, jp, rep, extra_libs)
    return res


def _check(index, cfg, label):
    try:
        index.check(cfg)
    except ValueError as exc:
        raise IndexProblem(f"{label}: {exc}") from None


def _max_rt(rt_text):
    """Longest RT (min) parsed from an LC retention-time string ('7.09 / 7.31'), or None."""
    if not rt_text:
        return None
    nums = [float(x) for x in re.findall(r"\d+(?:\.\d+)?", str(rt_text))]
    return max(nums) if nums else None


def _is_void_rt(m):
    """True when an LC method's RT (min) is below MIN_RETAINED_RT (likely unretained near the dead time)."""
    if not (getattr(m, "is_lc_rt_min", False) or m.source == "RepoRT"):
        return False
    rt = _max_rt(m.rt)
    return rt is not None and rt < MIN_RETAINED_RT


def _is_ms_detector(m):
    det = (m.detector or "").strip().upper()
    return det.startswith("MS") or det.startswith("HRMS")


def _exact_sort_key(item):
    """Order exact methods: retained MS methods first, then other LC/GC methods (UV/FID/etc.), then likely-unretained void-time LC methods."""
    idx, m = item
    if _is_void_rt(m):
        tier = 2
    elif _is_ms_detector(m):
        tier = 0
    else:
        tier = 1
    return (tier, idx)


def _exact(res, q, jp, rep, extra_libs=()):
    cfg = res.cfg
    stereo = q.norm.stereo_block
    if jp is not None:
        for comp in jp.index.exact(q.norm.key14):
            groups, ik2_of, role_of = _jp_groups(jp, comp)
            name = jp.index.names[comp] or q.norm.smiles
            res.exact_totals["JP18"] += len(groups)
            res.exact += [_jp_method(jp, g, name, "exact", None, stereo, ik2_of, role_of) for g in groups[:cfg.max_exact_per_source]]
            if len(groups) > cfg.max_exact_per_source:
                res.warnings.append(f"JP18: {len(groups)} distinct conditions for this compound; the first {cfg.max_exact_per_source} are shown.")
    if rep is not None:
        for comp in rep.index.exact(q.norm.key14):
            name = rep.index.names[comp] or q.norm.smiles
            datasets = list(_report_datasets(rep, comp).items())
            res.exact_totals["RepoRT"] += len(datasets)
            # Prefer retained datasets before void-time datasets when capping to max_exact_per_source
            retained = [(ds_idx, rec) for ds_idx, rec in datasets if max(rec[0], default=0.0) >= MIN_RETAINED_RT]
            void = [(ds_idx, rec) for ds_idx, rec in datasets if max(rec[0], default=0.0) < MIN_RETAINED_RT]
            picked = (retained + void)[:cfg.max_exact_per_source]
            for ds_idx, (rts, ik2s) in picked:
                res.exact.append(_report_method(rep, ds_idx, rts, name, "exact", None, stereo, ik2s))
            if len(datasets) > cfg.max_exact_per_source:
                res.warnings.append(f"RepoRT: this compound is in {len(datasets)} datasets; the {cfg.max_exact_per_source} best documented (retained first) are shown.")

    # Group extra_libs by logical source_group so FDA + OpenFood share one per-source cap & total under FDA/Food.
    grouped_methods: dict[str, list[Method]] = {}
    for _lib_id, src_group, lib, entries_fn, _cmd in extra_libs:
        for comp in lib.index.exact(q.norm.key14):
            name = lib.index.names[comp] or q.norm.smiles
            entries = entries_fn(lib, int(comp))
            bucket = grouped_methods.setdefault(src_group, [])
            for e in entries:
                bucket.append(_dict_method(e, name, "exact", None, stereo))
    for src_group, ms in grouped_methods.items():
        short = SHORT_NAME[src_group]
        res.exact_totals[short] = res.exact_totals.get(short, 0) + len(ms)
        # Prefer retained MS methods before non-MS, and void-time LC methods last when capping.
        ordered = [m for _, m in sorted(enumerate(ms), key=_exact_sort_key)]
        res.exact.extend(ordered[:cfg.max_exact_per_source])
        if len(ms) > cfg.max_exact_per_source:
            res.warnings.append(f"{short}: {len(ms)} methods for this compound; the first {cfg.max_exact_per_source} are shown.")

    res.exact = [m for _, m in sorted(enumerate(res.exact), key=_exact_sort_key)]


def _ranked(libs, q, cfg):
    """Similar compounds over all sources, best first, one at a time: yields (key14, {lib_id: compound row}, stats).

    Each source is scored with one vectorised pass; the sources are merged lazily by score, and a compound found in multiple is yielded once
    (the compound itself is left out).
    """
    per = []
    for name, lib in libs:
        scores = lib.index.score(q, cfg)
        per.append((name, lib, scores, lib.index.candidates(scores, q.norm.key14, cfg)))
    ptr = [0] * len(per)
    seen = set()
    while True:
        best = None
        for i, (_name, lib, scores, rows) in enumerate(per):
            if ptr[i] < len(rows):
                c = rows[ptr[i]]
                order = (-float(scores.total[c]), -float(scores.structure[c]), bytes(lib.index.ik14[c]))
                if best is None or order < best[0]:
                    best = (order, i, int(c))
        if best is None:
            return
        order, i, c = best
        ptr[i] += 1
        key = order[2].decode()
        if key in seen:
            continue
        seen.add(key)
        name, lib, scores, _rows = per[i]
        parts = {n: int(hit[0]) for n, other in libs if len(hit := other.index.exact(key))}
        yield key, parts, {"score": -order[0], "tanimoto": float(scores.structure[c]), "d_logp": float(lib.index.logp[c] - q.logp),
                           "d_tpsa": float(lib.index.tpsa[c] - q.tpsa), "d_mw": float(lib.index.mw[c] - q.mw),
                           "q_low": int(lib.index.q_low[c]), "q_neutral": int(lib.index.q_neutral[c])}


def _similar(res, q, jp, rep, extra_libs=()):
    cfg = res.cfg
    libs = []
    lib_source = {}
    extra_map = {}
    if jp is not None:
        libs.append((SOURCE_JP, jp))
        lib_source[SOURCE_JP] = SOURCE_JP
    if rep is not None:
        libs.append((SOURCE_REPORT, rep))
        lib_source[SOURCE_REPORT] = SOURCE_REPORT
    for lib_id, src_group, lib, entries_fn, _cmd in extra_libs:
        libs.append((lib_id, lib))
        lib_source[lib_id] = src_group
        extra_map[lib_id] = (lib, entries_fn)
    if not libs:
        return

    used = {}                                                    # dataset/method group_key -> similar hits already listed from it
    for key, parts, c in _ranked(libs, q, cfg):
        names = []
        label = None
        for lib_id, lib in libs:
            if lib_id in parts:
                comp = parts[lib_id]
                names.append(lib.index.names[comp])
                label = label or lib.index.smiles[comp]
        name = next((n for n in names if n and not ci.is_id_like(n)), None) or next((n for n in names if n), None) or label

        # Build per-lib candidate queues (method, group_key_or_None) so multiple matching sources contribute round-robin.
        queues = []
        if SOURCE_JP in parts:
            comp = parts[SOURCE_JP]
            groups, _ik2_of, role_of = _jp_groups(jp, comp)
            queues.append([(_jp_method(jp, g, name, "similar", c["score"], role_of=role_of), None) for g in groups])
        if SOURCE_REPORT in parts:
            comp = parts[SOURCE_REPORT]
            report_hits = sorted(((ds, rts) for ds, (rts, _k) in _report_datasets(rep, comp).items()),
                                 key=lambda h: (used.get(("RepoRT", h[0]), 0), report.metadata_gaps(rep.datasets[h[0]]), h[0]))
            queues.append([(_report_method(rep, ds, rts, name, "similar", c["score"]), ("RepoRT", ds)) for ds, rts in report_hits])
        for lib_id, (lib, entries_fn) in extra_map.items():
            if lib_id not in parts:
                continue
            comp = parts[lib_id]
            entries = entries_fn(lib, comp)
            indexed = [(e, e.get("group_key"), i) for i, e in enumerate(entries)]
            indexed.sort(key=lambda item: (used.get(item[1], 0) if item[1] is not None else 0, item[2]))
            queues.append([(_dict_method(e, name, "similar", c["score"]), gk) for e, gk, _ in indexed])

        methods = []
        while len(methods) < cfg.max_methods_per_similar and any(queues):
            progressed = False
            for q_items in queues:
                while q_items and len(methods) < cfg.max_methods_per_similar:
                    m, gk = q_items.pop(0)
                    if gk is not None and used.get(gk, 0) >= cfg.max_similar_per_dataset:
                        continue
                    if gk is not None:
                        used[gk] = used.get(gk, 0) + 1
                    methods.append(m)
                    progressed = True
                    break
            if not progressed:
                break

        if not methods:
            continue
        matched_sources = {lib_source[lid] for lid in parts}
        res.similar.append(SimilarCompound(name=name, smiles=label, key14=key, score=c["score"], tanimoto=c["tanimoto"], d_logp=c["d_logp"],
                                           d_tpsa=c["d_tpsa"], d_mw=c["d_mw"], q_low=c["q_low"], q_neutral=c["q_neutral"],
                                           sources=[s for s in SOURCES if s in matched_sources], methods=methods))
        if len(res.similar) >= cfg.max_similar:
            break


# ---------------------------------------------------------------- page blocks
def _q(c):
    return ci.CHARGE_NAMES[int(c)]


def _signed(v, nd):
    r = round(float(v), nd)
    return f"{'+' if r >= 0 else '−'}{abs(r):.{nd}f}"


def _short(src):
    return SHORT_NAME.get(src, src)


def _where(sources):
    return " + ".join(_short(x) for x in sources)


def _match_notes(m):
    """The parts of the match string that matter in the row's "?": monograph substance and a stereo difference (same stereo is the default and not said)."""
    notes = []
    for part in m.match.split(" · ")[1:]:
        if part == "same stereo":
            continue
        measures = re.search(r"\(test measures: (.*)\)$", part)
        notes.append(f"Monograph substance: the test measures {measures.group(1)}." if part.startswith("monograph substance") and measures
                     else part[:1].upper() + part[1:] + ".")
    return notes


_ELUENT = re.compile(r"^[A-D]: ")


def _phase_cell(mobile):
    """Mobile phase for the table: one line per eluent ("A: …", "B: …"), then the rest (gradient · flow, or JP18's
    "isocratic · methanol · pH 3.0") on one line. The page shows each line separately."""
    parts = [p.strip() for p in mobile.split("; ") if p.strip()]
    eluents = [p for p in parts if _ELUENT.match(p)]
    rest = " · ".join(p for p in parts if not _ELUENT.match(p))
    return "\n".join(eluents + ([rest] if rest else [])) or mobile


def _method_row(m, compound):
    """Source badge, Test / dataset (linked to the reference / DOI), Column, Mobile phase, Detector, RT / RI; the row's "?" has the rest."""
    text = m.label
    if m.monograph and m.monograph.strip().lower() != (compound or "").strip().lower():
        text = f"{m.monograph}: {text}"
    tone = m.badge_tone or ("jp" if m.source == "JP18" else "report")
    badge = bl.badge(m.source, tone)
    if _is_void_rt(m):
        rt_cell = bl.hinted(f"{m.rt} (void?)", f"RT < {MIN_RETAINED_RT:g} min: likely elutes near the void volume (poorly retained).")
    else:
        rt_cell = m.rt or MISSING
    return bl.row([badge, bl.link(text, m.reference[1]), m.column, _phase_cell(m.mobile), m.detector, rt_cell], help=_match_notes(m) + m.help)


def _title(name):
    return name if len(name) <= 60 else name[:59] + "…"


def page_outputs(res):
    """Result -> {block id: data} for the Known methods page: summary cards, the exact matches and the similar compounds (one collapsible group each)."""
    cfg = res.cfg
    methods = res.methods
    n_exact, n_sim = len(res.exact), len(methods) - len(res.exact)
    if res.exact:
        same = any("same stereo" in m.match for m in res.exact)
        note = "same stereo" if same else "stereo differs / not specified"
        if all("monograph substance" in m.match for m in res.exact):
            note = "monograph substance only; " + note
        match = {"value": "exact", "note": note}
    elif res.similar:
        best = res.similar[0]
        match = {"value": "similar", "note": f"best: {best.name} ({best.score:.2f})"}
    else:
        match = {"value": "none", "note": f"no compound with score ≥ {cfg.min_score:g} and Tanimoto ≥ {cfg.min_structure:g}"}
    searched = ", ".join(_short(s) for s in res.searched) or MISSING
    if len(res.missing_setup) == 1:
        miss_src, miss_cmd = next(iter(res.missing_setup.items()))
        sources_note = f"{_short(miss_src)} not installed: run {miss_cmd}"
    elif len(res.missing_setup) > 1:
        sources_note = f"{', '.join(_short(s) for s in res.missing_setup)} not installed (see ? for setup commands)"
    else:
        sources_note = ""
    groups = [bl.group(_title(s.name), [_method_row(m, s.name) for m in s.methods], meta=f"{s.score:.2f} · {len(s.methods)} method{'' if len(s.methods) == 1 else 's'}",
                       help=_similar_help(s, res), smiles=s.smiles) for s in res.similar]
    return {
        "summary": {"values": {
            "Match": match,
            "Methods found": {"value": str(len(methods)), "note": f"{n_exact} exact · {n_sim} for {len(res.similar)} similar compounds"},
            "Sources": {"value": searched, **({"note": sources_note} if sources_note else {}), "help": _sources_help(res)}}},
        "exact": bl.table_data([_method_row(m, m.compound) for m in res.exact], count=n_exact),
        "similar": bl.grouptable_data(groups, count=len(res.similar), help=_score_help(res)),
    }


def _score_help(res):
    """How the similarity score is made, the query's own properties and the cut-offs (the "?" of the Similar compounds block)."""
    q, cfg = res.query, res.cfg
    items = [
        f"Score = {cfg.w_structure:g} × Tanimoto + {cfg.w_properties:g} × property similarity (logP, TPSA, MW, charge class). Δ = library compound − query.",
        f"Query: logP {q.logp:.2f}, TPSA {q.tpsa:.1f} Å², MW {q.mw:.1f}; charge class {_q(q.q_low)} at pH {cfg.ph_acidic:g}, {_q(q.q_neutral)} at pH {cfg.ph_neutral:g}.",
        f"Listed: score ≥ {cfg.min_score:g} and Tanimoto ≥ {cfg.min_structure:g}.",
    ]
    if not res.similar:
        items.append(f"No compound reached the score cut-off of {cfg.min_score:g} (with Tanimoto ≥ {cfg.min_structure:g}) in the sources searched.")
    return items


def _similar_help(s, res):
    """Why one compound is similar: Tanimoto, the property differences and the charge classes (the "?" of its group)."""
    q, cfg = res.query, res.cfg
    items = [f"Tanimoto {s.tanimoto:.2f}; ΔlogP {_signed(s.d_logp, 1)}, ΔTPSA {_signed(s.d_tpsa, 0)} Å², ΔMW {_signed(s.d_mw, 0)}.",
             f"Charge class at pH {cfg.ph_acidic:g}: {_q(q.q_low)} (query) vs {_q(s.q_low)}; at pH {cfg.ph_neutral:g}: {_q(q.q_neutral)} vs {_q(s.q_neutral)}.",
             f"In {_where(s.sources)}. SMILES: {s.smiles}"]
    return items


def _sources_help(res):
    """What was searched (counts, commit) and the licence / citation of each source (the "?" of the Sources card)."""
    items = [f"{_short(s)}: {t}" for s, t in res.status.items()]
    if SOURCE_JP in res.searched:
        items.append(jp18.LICENCE_NOTE)
    if res.report_installed:
        items.append(f"Data: RepoRT (Kretschmer et al., Nat. Methods 2024), {report.LICENCE}; commit {res.report_commit[:10]}, {res.n_datasets} datasets.")
    elif res.report_installed is False:
        items.append(f"RepoRT is not installed: run {report.SETUP_COMMAND}.")
    items.extend(res.licences)
    return items
