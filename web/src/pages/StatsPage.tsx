import { useMemo, useRef, useState, type FormEvent, type ReactNode } from "react";
import { ApiError, getStats, isStatsIgnored, setStatsIgnored, type Stats, type StatsTask } from "../api";
import { WorldMap, type MapMetric } from "../components/WorldMap";
import { countryName } from "../components/worldMapPaths";
import type { Spec } from "../types";
import "./stats.css";

type ChartMode = "visitors" | "traffic";
type TaskFilter = "all" | "workflow" | "module";
type CityFilter = "all" | "activated";

function DeltaBadge({ value, unit = "%" }: { value: number | null | undefined; unit?: "%" | " pp" }) {
  if (value === null || value === undefined) return <span className="stats-delta flat">prior 0</span>;
  if (Math.abs(value) < 0.05) return <span className="stats-delta flat">0.0{unit}</span>;
  const sign = value > 0 ? "+" : "";
  const tone = value > 0 ? "up" : "down";
  return <span className={`stats-delta ${tone}`}>{sign}{value.toFixed(1)}{unit}</span>;
}

function RateBar({ pct }: { pct: number }) {
  const clamped = Math.max(0, Math.min(100, pct));
  return (
    <span className="stats-rate-cell">
      <span className="stats-mini-bar" aria-hidden="true"><i style={{ width: `${clamped}%` }} /></span>
      <span>{pct.toFixed(1)}%</span>
    </span>
  );
}

/** /stats: growth, conversion & geography analytics. Hardcoded English (maintainer-only); password stays in page memory. */
export function StatsPage({ spec }: { spec: Spec }) {
  const [pw, setPw] = useState("");
  const [days, setDays] = useState(30);
  const [data, setData] = useState<Stats | null>(null);
  const [err, setErr] = useState("");
  const [busy, setBusy] = useState(false);
  const [chartMode, setChartMode] = useState<ChartMode>("visitors");
  const [hoverDay, setHoverDay] = useState<number | null>(null);
  const [mapMetric, setMapMetric] = useState<MapMetric>("visitors");
  const [selectedCountry, setSelectedCountry] = useState<string | null>(null);
  const [cityFilter, setCityFilter] = useState<CityFilter>("all");
  const [taskFilter, setTaskFilter] = useState<TaskFilter>("all");
  const [ignoreBrowser, setIgnoreBrowser] = useState(() => isStatsIgnored());
  const request = useRef(0);

  const toggleIgnoreBrowser = () => {
    const next = !ignoreBrowser;
    setStatsIgnored(next);
    setIgnoreBrowser(next);
  };

  const taskTitle = (id: string) =>
    spec.pipelines.find(p => p.id === id)?.title
    ?? spec.modules.find(m => m.id === id)?.title
    ?? id;

  const load = async (d = days) => {
    const mine = ++request.current;
    setBusy(true); setErr("");
    try {
      const next = await getStats(pw, d);
      if (mine !== request.current) return;
      setData(next);
      setDays(next.days);
      setHoverDay(null);
    } catch (e) {
      if (mine !== request.current) return;
      setErr(e instanceof ApiError && e.message ? e.message : String(e));
    } finally {
      if (mine === request.current) setBusy(false);
    }
  };
  const submit = (e: FormEvent) => { e.preventDefault(); void load(); };

  const tasksList: StatsTask[] = useMemo(() => {
    if (!data) return [];
    if (data.tasks) return data.tasks;
    return data.modules.map(m => ({
      module: m.module,
      kind: spec.pipelines.some(p => p.id === m.module) ? "workflow" : "module",
      users: 0,
      runs: m.runs,
      errors: m.errors,
      error_pct: m.runs ? (100 * m.errors) / m.runs : 0,
      avg_ms: m.avg_ms,
      median_ms: m.avg_ms,
    }));
  }, [data, spec.pipelines]);

  if (!data) return (
    <div className="page stats-page">
      <div className="module-heading">
        <div className="module-heading-copy">
          <h1>Growth & usage analytics</h1>
          <p className="stats-heading-sub">Conversion funnel, visitor geography, acquisition channels, and task adoption.</p>
        </div>
      </div>
      <form className="panel stats-login" onSubmit={submit}>
        <label className="field">Password<input type="password" autoComplete="current-password" value={pw} onChange={e => setPw(e.target.value)} autoFocus /></label>
        <div className="actions"><button className="btn" disabled={busy || !pw}>{busy ? "Checking…" : "Show statistics"}</button>{err && <span className="msg stats-err">{err}</span>}</div>
      </form>
    </div>
  );

  const tot = data.totals;
  const g = data.growth;
  const k = g?.current;
  const deltas = g?.deltas;
  const funnel = data.funnel ?? [];
  const geo = data.geography ?? {
    mapped_visitors: 0,
    unmapped_visitors: 0,
    countries: [],
    mapped_city_visitors: 0,
    unmapped_city_visitors: 0,
    cities: [],
  };
  const allCities = geo.cities ?? [];
  const mappedCityVisitors = geo.mapped_city_visitors ?? 0;
  const unmappedCityVisitors = geo.unmapped_city_visitors ?? 0;
  const countryCities = selectedCountry ? allCities.filter(c => c.country === selectedCountry) : allCities;
  const activatedCityCount = countryCities.filter(c => c.activated > 0).length;
  const shownCities = cityFilter === "activated" ? countryCities.filter(c => c.activated > 0) : countryCities;
  const channels = data.channels ?? [];
  const intent = data.intent;

  const dailyMax = Math.max(
    1,
    ...data.daily.map(d => (chartMode === "visitors" ? Math.max(d.visitors, d.activated ?? 0) : Math.max(d.views, d.runs))),
  );
  const inspectedDay = hoverDay !== null ? data.daily[hoverDay] : data.daily[data.daily.length - 1];

  const workflowCount = tasksList.filter(item => item.kind === "workflow").length;
  const moduleCount = tasksList.filter(item => item.kind === "module").length;
  const shownTasks = taskFilter === "all" ? tasksList : tasksList.filter(item => item.kind === taskFilter);

  const totalIntentRuns = intent ? Math.max(1, intent.own_runs + intent.example_runs + intent.untracked_runs) : 1;

  return (
    <div className="page stats-page">
      <div className="module-heading">
        <div className="module-heading-copy">
          <h1>Growth & usage analytics</h1>
          <p className="stats-heading-sub">Visitor activation funnel, geographic origin, channel conversion, and task performance.</p>
        </div>
      </div>

      <div className="stats-bar">
        <div className="chip-row">
          {[7, 30, 90, 365].map(d => (
            <button key={d} type="button" className={"chip" + (d === days ? " on" : "")} onClick={() => void load(d)}>
              {d} days
            </button>
          ))}
        </div>
        {g && <span className="stats-window-tag">{g.window.start} → {g.window.end} vs prior {data.days}d</span>}
        <span className={"msg" + (err ? " stats-err" : "")}>
          {err || (busy ? "Loading…" : `Updated ${new Date(data.generated).toLocaleString()}`)}
        </span>
        <button
          type="button"
          className={"chip stats-ignore-toggle" + (ignoreBrowser ? " on" : "")}
          aria-pressed={ignoreBrowser}
          onClick={toggleIgnoreBrowser}
          title="Stored in this browser's localStorage: skips recording page views, runs, and exports from this browser to /stats"
        >
          <i className="stats-ignore-dot" aria-hidden="true" />
          {ignoreBrowser ? "Excluding this browser" : "Exclude this browser"}
        </button>
        <button type="button" className="btn secondary" onClick={() => void load()} disabled={busy}>Refresh</button>
      </div>

      <div className="outputs has-data">
        {/* 1. Growth KPI Cards */}
        {k && (
          <div className="block span-full tier-hero">
            <div className="out">
              <div className="stats-kpi-grid">
                <div className="stats-kpi-card">
                  <div className="stats-kpi-top">
                    <span className="stats-kpi-label">Unique visitors ({data.days}d)</span>
                    <DeltaBadge value={deltas?.visitors} />
                  </div>
                  <div className="stats-kpi-main">
                    <span className="stats-kpi-val">{k.visitors.toLocaleString()}</span>
                    <span className="stats-kpi-inline">{k.views.toLocaleString()} views</span>
                  </div>
                  <div className="stats-kpi-sub">
                    {k.new_visitors.toLocaleString()} new · {k.returning_visitors.toLocaleString()} returning
                  </div>
                </div>

                <div className="stats-kpi-card">
                  <div className="stats-kpi-top">
                    <span className="stats-kpi-label">Activation rate</span>
                    <DeltaBadge value={deltas?.activation_rate_pp} unit=" pp" />
                  </div>
                  <div className="stats-kpi-main">
                    <span className="stats-kpi-val">{k.activation_rate.toFixed(1)}%</span>
                    <span className="stats-kpi-inline">{k.activated_users.toLocaleString()} activated</span>
                  </div>
                  <div className="stats-kpi-sub">
                    {k.runs_per_activated.toFixed(2)} runs / active user · {k.opened_users.toLocaleString()} opened task
                  </div>
                </div>

                <div className="stats-kpi-card">
                  <div className="stats-kpi-top">
                    <span className="stats-kpi-label">Engaged users & reliability</span>
                    <DeltaBadge value={deltas?.engaged_users} />
                  </div>
                  <div className="stats-kpi-main">
                    <span className="stats-kpi-val">{k.engaged_users.toLocaleString()}</span>
                    <span className="stats-kpi-inline">{k.engaged_rate.toFixed(1)}% of visitors</span>
                  </div>
                  <div className="stats-kpi-sub">
                    Task success {k.success_rate.toFixed(1)}% ({k.succeeded_runs.toLocaleString()}/{k.runs.toLocaleString()} runs)
                  </div>
                </div>

                <div className="stats-kpi-card">
                  <div className="stats-kpi-top">
                    <span className="stats-kpi-label">High-intent conversions</span>
                    <DeltaBadge value={deltas?.high_intent} />
                  </div>
                  <div className="stats-kpi-main">
                    <span className="stats-kpi-val">{k.high_intent.toLocaleString()}</span>
                    <span className="stats-kpi-inline">installs + exports</span>
                  </div>
                  <div className="stats-kpi-sub">
                    {k.downloads.total} local ({k.downloads.install_sh} sh · {k.downloads.install_ps1} ps1 · {k.downloads.wheel} whl) · {k.exports} report exports
                  </div>
                </div>
              </div>
            </div>
          </div>
        )}

        {/* Horizon quick strip */}
        <div className="block span-full tier-hero">
          <div className="out">
            <div className="stats-horizon-strip">
              <div className="stats-horizon-item"><span>Today</span><b>{tot.today.visitors}</b><em>visitors · {tot.today.runs} runs · {tot.today.views} views</em></div>
              <div className="stats-horizon-item"><span>Last 7d</span><b>{tot["7d"].visitors}</b><em>visitors · {tot["7d"].runs} runs · {tot["7d"].views} views</em></div>
              <div className="stats-horizon-item"><span>Last {data.days}d</span><b>{tot.range.visitors}</b><em>visitors · {tot.range.runs} runs · {tot.range.views} views</em></div>
              <div className="stats-horizon-item"><span>All time</span><b>{tot.all.visitors}</b><em>visitors · {tot.all.runs} runs · {tot.all.views} views</em></div>
            </div>
          </div>
        </div>

        {/* 2. Visual Conversion Funnel */}
        {funnel.length > 0 && (
          <div className="block span-full tier-card">
            <div className="out">
              <h4 className="out-title">Visitor conversion funnel ({data.days} days)</h4>
              <div className="stats-funnel">
                {funnel.map((step, idx) => (
                  <div key={step.id} className="stats-funnel-step">
                    <div className="stats-funnel-head">
                      <span className="stats-funnel-idx"><i>{idx + 1}</i>{step.label}</span>
                      {idx > 0 && <span className="stats-funnel-step-conv" title="Conversion from previous step">→ {step.step_pct.toFixed(1)}%</span>}
                    </div>
                    <div className="stats-funnel-nums">
                      <span className="stats-funnel-users">{step.users.toLocaleString()}</span>
                      <span className="stats-funnel-overall">{step.overall_pct.toFixed(1)}% of visitors</span>
                    </div>
                    <div className="stats-funnel-track" aria-hidden="true">
                      <div className="stats-funnel-fill" style={{ width: `${Math.max(step.users > 0 ? 2 : 0, step.overall_pct)}%` }} />
                    </div>
                    <div className="stats-funnel-note">{step.note}</div>
                  </div>
                ))}
              </div>
            </div>
          </div>
        )}

        {/* 3. Daily Growth & Activation Chart */}
        <div className="block span-full tier-card">
          <div className="out">
            <div className="stats-chart-head">
              <h4 className="out-title">Daily growth & activation</h4>
              <div className="stats-chart-meta">
                {inspectedDay && (
                  <span className="stats-day-readout">
                    {inspectedDay.day}: {inspectedDay.visitors} visitors · {inspectedDay.activated ?? 0} activated · {inspectedDay.views} views · {inspectedDay.runs} runs
                  </span>
                )}
                <span className="stats-legend">
                  {chartMode === "visitors" ? (
                    <><i className="lg-visitors" />visitors <i className="lg-activated" />activated</>
                  ) : (
                    <><i className="lg-views" />views <i className="lg-runs" />runs</>
                  )}
                </span>
                <div className="stats-seg" role="tablist" aria-label="Daily chart series">
                  <button type="button" role="tab" aria-selected={chartMode === "visitors"} className={"stats-seg-btn" + (chartMode === "visitors" ? " on" : "")} onClick={() => setChartMode("visitors")}>
                    Visitors & activated
                  </button>
                  <button type="button" role="tab" aria-selected={chartMode === "traffic"} className={"stats-seg-btn" + (chartMode === "traffic" ? " on" : "")} onClick={() => setChartMode("traffic")}>
                    Views & runs
                  </button>
                </div>
              </div>
            </div>
            <div className="stats-chart-scroll">
              <div className="stats-chart-inner" style={{ minWidth: `${data.daily.length * 6}px` }}>
                <div className="stats-chart" role="img" aria-label="Daily activity chart" onMouseLeave={() => setHoverDay(null)}>
                  {data.daily.map((d, idx) => {
                    const a = chartMode === "visitors" ? d.visitors : d.views;
                    const b = chartMode === "visitors" ? (d.activated ?? 0) : d.runs;
                    const clsA = chartMode === "visitors" ? "visitors" : "views";
                    const clsB = chartMode === "visitors" ? "activated" : "runs";
                    return (
                      <div
                        key={d.day}
                        className="stats-col"
                        onMouseEnter={() => setHoverDay(idx)}
                        title={`${d.day}: ${d.visitors} visitors, ${d.activated ?? 0} activated, ${d.views} views, ${d.runs} runs`}
                      >
                        <span className={`bar ${clsA}`} style={{ height: `${(100 * a) / dailyMax}%` }} />
                        <span className={`bar ${clsB}`} style={{ height: `${(100 * b) / dailyMax}%` }} />
                      </div>
                    );
                  })}
                </div>
                <div className="stats-axis"><span>{data.daily[0]?.day}</span><span>{data.daily[data.daily.length - 1]?.day}</span></div>
              </div>
            </div>
          </div>
        </div>

        {/* 4. User Origin World Map + Ranked Region Conversion Table */}
        <div className="block span-full tier-card">
          <div className="out">
            <h4 className="out-title">
              User origin conversion
              <span className="count-pill">{geo.countries.length} {geo.countries.length === 1 ? "region" : "regions"}</span>
            </h4>
            <div className="stats-geo-grid">
              <WorldMap
                countries={geo.countries}
                metric={mapMetric}
                onMetricChange={setMapMetric}
                selectedCountry={selectedCountry}
                onSelectCountry={setSelectedCountry}
              />
              <div>
                <div className="table-wrap stats-geo-table-wrap">
                  <table className="out-table">
                    <thead>
                      <tr>
                        <th>Country / Region</th>
                        <th className="num">Visitors</th>
                        <th className="num">Share</th>
                        <th className="num">Activated</th>
                        <th className="num">Conv. %</th>
                        <th className="num">Runs</th>
                      </tr>
                    </thead>
                    <tbody>
                      {geo.countries.length ? geo.countries.map(c => {
                        const isSel = selectedCountry === c.country;
                        return (
                          <tr
                            key={c.country}
                            className={"stats-country-row" + (isSel ? " is-selected" : "")}
                            onClick={() => setSelectedCountry(isSel ? null : c.country)}
                          >
                            <td><span className="stats-iso-pill">{c.country}</span> {countryName(c.country)}</td>
                            <td className="num">{c.visitors}</td>
                            <td className="num">{c.share_pct.toFixed(1)}%</td>
                            <td className="num">{c.activated}</td>
                            <td className="num">{c.activation_pct.toFixed(1)}%</td>
                            <td className="num">{c.runs}</td>
                          </tr>
                        );
                      }) : (
                        <tr><td colSpan={6} className="empty">No region-mapped visitors in this window yet</td></tr>
                      )}
                    </tbody>
                  </table>
                </div>
                <p className="stats-geo-note">
                  <b>{geo.mapped_visitors.toLocaleString()}</b> mapped visitors
                  {geo.unmapped_visitors > 0 && (
                    <> · <b>{geo.unmapped_visitors.toLocaleString()}</b> unmapped (historical events recorded prior to v1.2.6 before location lookup was enabled, or local/private addresses)</>
                  )}. Click any region or row to cross-highlight.
                </p>
                <p className="stats-geo-note">
                  Map geometry, region codes, and location labels are based on Natural Earth 110m, ISO 3166-1 alpha-2, and offline IP geolocation registries (DB-IP City Lite / RIR allocations) for technical traffic statistics only and do not reflect any political position.
                </p>
              </div>
            </div>

            <div className="stats-city-section">
              <div className="stats-chart-head">
                <div className="stats-city-title-group">
                  <h4 className="out-title">
                    Cities
                    <span className="count-pill">{shownCities.length}</span>
                  </h4>
                  {selectedCountry && (
                    <button
                      type="button"
                      className="chip on stats-clear-country"
                      onClick={() => setSelectedCountry(null)}
                      title="Clear region filter"
                    >
                      Filtered: {selectedCountry} · {countryName(selectedCountry)} ×
                    </button>
                  )}
                </div>
                <div className="stats-seg" role="tablist" aria-label="Filter cities">
                  <button
                    type="button"
                    role="tab"
                    aria-selected={cityFilter === "all"}
                    className={"stats-seg-btn" + (cityFilter === "all" ? " on" : "")}
                    onClick={() => setCityFilter("all")}
                  >
                    All cities ({countryCities.length})
                  </button>
                  <button
                    type="button"
                    role="tab"
                    aria-selected={cityFilter === "activated"}
                    className={"stats-seg-btn" + (cityFilter === "activated" ? " on" : "")}
                    onClick={() => setCityFilter("activated")}
                  >
                    Activated only ({activatedCityCount})
                  </button>
                </div>
              </div>

              <div className="table-wrap stats-city-table-wrap">
                <table className="out-table">
                  <thead>
                    <tr>
                      <th>City</th>
                      <th className="num">Visitors</th>
                      <th className="num">Activated</th>
                      <th className="num">Conv. %</th>
                      <th className="num">Runs</th>
                    </tr>
                  </thead>
                  <tbody>
                    {shownCities.length ? shownCities.map(c => (
                      <tr key={`${c.country}|${c.region}|${c.city}`}>
                        <td>
                          <span className="stats-city-cell">
                            {c.country && <span className="stats-iso-pill">{c.country}</span>}
                            <span className="stats-city-name">{c.city}</span>
                            {c.region && <span className="stats-city-region">{c.region}</span>}
                          </span>
                        </td>
                        <td className="num">{c.visitors}</td>
                        <td className="num">{c.activated}</td>
                        <td className="num">{c.activation_pct.toFixed(1)}%</td>
                        <td className="num">{c.runs}</td>
                      </tr>
                    )) : (
                      <tr>
                        <td colSpan={5} className="empty">
                          {allCities.length === 0 ? (
                            "No city-mapped visits in this window yet (historical pre-city visits, local/private addresses, or the server's optional offline city .mmdb database is not configured)."
                          ) : selectedCountry && countryCities.length === 0 ? (
                            <>
                              No city-mapped visits in {countryName(selectedCountry)} ({selectedCountry}) in this window.{" "}
                              <button type="button" className="stats-inline-reset" onClick={() => setSelectedCountry(null)}>
                                Show all regions
                              </button>
                            </>
                          ) : (
                            <>
                              No activated visitors with a mapped city{selectedCountry ? ` in ${countryName(selectedCountry)}` : ""} in this window.{" "}
                              <button type="button" className="stats-inline-reset" onClick={() => setCityFilter("all")}>
                                Show all cities
                              </button>
                            </>
                          )}
                        </td>
                      </tr>
                    )}
                  </tbody>
                </table>
              </div>

              <p className="stats-geo-note">
                <b>{mappedCityVisitors.toLocaleString()}</b> city-mapped visitors
                {unmappedCityVisitors > 0 && (
                  <> · <b>{unmappedCityVisitors.toLocaleString()}</b> without city (pre-city history, local/private addresses, or no city .mmdb)</>
                )}.
              </p>
            </div>
          </div>
        </div>

        {/* 5a. Channel / Referrer Conversion */}
        <div className="block span-half tier-card">
          <div className="out">
            <h4 className="out-title">Acquisition channels & conversion<span className="count-pill">{channels.length}</span></h4>
            <div className="table-wrap">
              <table className="out-table">
                <thead>
                  <tr>
                    <th>Channel / Referrer</th>
                    <th className="num">Visitors</th>
                    <th className="num">Activated</th>
                    <th className="num">Conversion</th>
                    <th className="num">Runs</th>
                  </tr>
                </thead>
                <tbody>
                  {channels.length ? channels.map(ch => (
                    <tr key={ch.channel}>
                      <td>{ch.channel}</td>
                      <td className="num">{ch.visitors}</td>
                      <td className="num">{ch.activated}</td>
                      <td className="num"><RateBar pct={ch.conversion_pct} /></td>
                      <td className="num">{ch.runs}</td>
                    </tr>
                  )) : (
                    <tr><td colSpan={5} className="empty">nothing yet</td></tr>
                  )}
                </tbody>
              </table>
            </div>
          </div>
        </div>

        {/* 5b. Input Intent: Built-in Example vs Own Input */}
        {intent && (
          <div className="block span-half tier-card">
            <div className="out">
              <h4 className="out-title">Input intent (own data vs example)</h4>
              <div className="stats-intent-bar" role="img" aria-label="Share of own-input vs example runs">
                <span className="stats-intent-seg own" style={{ width: `${(100 * intent.own_runs) / totalIntentRuns}%` }} title={`Own input: ${intent.own_runs} runs`} />
                <span className="stats-intent-seg example" style={{ width: `${(100 * intent.example_runs) / totalIntentRuns}%` }} title={`Example: ${intent.example_runs} runs`} />
                {intent.untracked_runs > 0 && (
                  <span className="stats-intent-seg legacy" style={{ width: `${(100 * intent.untracked_runs) / totalIntentRuns}%` }} title={`Pre-v1.2.6 untracked: ${intent.untracked_runs} runs`} />
                )}
              </div>
              <div className="stats-intent-grid">
                <div className="stats-intent-box">
                  <div className="stats-intent-box-head"><span className="stats-intent-dot own" />Own input</div>
                  <div className="stats-intent-box-val">{intent.own_runs.toLocaleString()} runs</div>
                  <div className="stats-intent-box-sub">{intent.own_users.toLocaleString()} unique daily users</div>
                </div>
                <div className="stats-intent-box">
                  <div className="stats-intent-box-head"><span className="stats-intent-dot example" />Built-in example</div>
                  <div className="stats-intent-box-val">{intent.example_runs.toLocaleString()} runs</div>
                  <div className="stats-intent-box-sub">{intent.example_users.toLocaleString()} unique daily users</div>
                </div>
              </div>
              <div className="stats-intent-bridge">
                <b>Example → Own-data handoff:</b>{" "}
                {intent.example_users > 0
                  ? `${intent.example_to_own_users} of ${intent.example_users} example users (${intent.example_to_own_pct.toFixed(1)}%) also ran their own input the same day.`
                  : "No example runs recorded in this window yet."}
                {intent.untracked_runs > 0 && ` (${intent.untracked_runs.toLocaleString()} historical pre-v1.2.6 runs had no source tag.)`}
              </div>
            </div>
          </div>
        )}

        {/* 5c. Workflows vs Modules Adoption Table */}
        <div className="block span-full tier-card">
          <div className="out">
            <div className="stats-chart-head">
              <h4 className="out-title">Workflows & modules adoption<span className="count-pill">{shownTasks.length}</span></h4>
              <div className="stats-seg" role="tablist" aria-label="Filter tasks by kind">
                <button type="button" role="tab" aria-selected={taskFilter === "all"} className={"stats-seg-btn" + (taskFilter === "all" ? " on" : "")} onClick={() => setTaskFilter("all")}>
                  All ({tasksList.length})
                </button>
                <button type="button" role="tab" aria-selected={taskFilter === "workflow"} className={"stats-seg-btn" + (taskFilter === "workflow" ? " on" : "")} onClick={() => setTaskFilter("workflow")}>
                  Workflows ({workflowCount})
                </button>
                <button type="button" role="tab" aria-selected={taskFilter === "module"} className={"stats-seg-btn" + (taskFilter === "module" ? " on" : "")} onClick={() => setTaskFilter("module")}>
                  Modules ({moduleCount})
                </button>
              </div>
            </div>
            <div className="table-wrap">
              <table className="out-table">
                <thead>
                  <tr>
                    <th>Task</th>
                    <th>Type</th>
                    <th className="num">Unique users</th>
                    <th className="num">Runs</th>
                    <th className="num">Error %</th>
                    <th className="num">Median time</th>
                    <th className="num">Avg time</th>
                  </tr>
                </thead>
                <tbody>
                  {shownTasks.length ? shownTasks.map(item => (
                    <tr key={item.module}>
                      <td>{taskTitle(item.module)}</td>
                      <td>
                        <span className={`stats-kind-pill ${item.kind}`}>
                          {item.kind === "workflow" ? "Workflow" : "Module"}
                        </span>
                      </td>
                      <td className="num">{item.users}</td>
                      <td className="num">{item.runs}</td>
                      <td className="num">{item.error_pct.toFixed(1)}% {item.errors > 0 ? `(${item.errors})` : ""}</td>
                      <td className="num">{(item.median_ms / 1000).toFixed(1)} s</td>
                      <td className="num">{(item.avg_ms / 1000).toFixed(1)} s</td>
                    </tr>
                  )) : (
                    <tr><td colSpan={7} className="empty">nothing yet</td></tr>
                  )}
                </tbody>
              </table>
            </div>
          </div>
        </div>

        {/* Operational diagnostics */}
        <SimpleTable title="Top pages" cols={["Page", "Views"]} rows={data.pages.map(p => [p.path, p.views])} half numCols={[1]} />
        <SimpleTable title="Browsers" cols={["Browser", "Visitors"]} rows={data.browsers.map(b => [b.browser, b.visitors])} half numCols={[1]} />
        <SimpleTable
          title="Recent errors"
          cols={["Time (UTC)", "Task", "Status"]}
          rows={data.errors.map(e => [e.time.replace("T", " ").slice(0, 16), taskTitle(e.module), e.status])}
          numCols={[2]}
        />
      </div>

      <p className="stats-note">
        Visitors are counted once per day per browser; no IP addresses are stored. ISO 3166-1 country/region codes, subdivisions, and cities are resolved in memory from offline IP databases with no raw IP stored or logged;
        same-browser returning status is an anonymous boolean with no cross-day server ID. Bots are left out of totals.
      </p>
    </div>
  );
}

function SimpleTable({
  title, cols, rows, half, numCols = [],
}: {
  title: string; cols: string[]; rows: ReactNode[][]; half?: boolean; numCols?: number[];
}) {
  return (
    <div className={`block ${half ? "span-half tier-quiet" : "span-full tier-quiet"}`}>
      <div className="out">
        <h4 className="out-title">{title}<span className="count-pill">{rows.length}</span></h4>
        <div className="table-wrap">
          <table className="out-table">
            <thead>
              <tr>{cols.map((c, j) => <th key={c} className={numCols.includes(j) ? "num" : undefined}>{c}</th>)}</tr>
            </thead>
            <tbody>
              {rows.length ? rows.map((r, i) => (
                <tr key={i}>{r.map((c, j) => <td key={j} className={numCols.includes(j) ? "num" : undefined}>{c}</td>)}</tr>
              )) : (
                <tr><td colSpan={cols.length} className="empty">nothing yet</td></tr>
              )}
            </tbody>
          </table>
        </div>
      </div>
    </div>
  );
}
