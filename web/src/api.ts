import type { BatchResult, FragmentJob, Job, ReferenceView, RunResult, Spec } from "./types";

/** 后端返回的错误：message 给用户看，log 是外部工具（如 MetFrag）的输出末尾。 */
export class ApiError extends Error {
  log: string;
  constructor(message: string, log = "") { super(message); this.log = log; }
}

async function json<T>(url: string, init?: RequestInit): Promise<T> {
  const r = await fetch(url, init);
  if (!r.ok) {
    let detail = `${r.status} ${r.statusText}`, log = "";
    try { const body = await r.json(); detail = typeof body.detail === "string" ? body.detail : JSON.stringify(body.detail); log = body.log ?? ""; }
    catch { /* not JSON */ }
    throw new ApiError(detail, log);
  }
  return r.json();
}
const post = <T,>(url: string, body: unknown, extraHeaders?: Record<string, string>) =>
  json<T>(url, { method: "POST", headers: { "Content-Type": "application/json", ...extraHeaders }, body: JSON.stringify(body) });

function consumeRunSource(): "example" | "own" {
  try {
    const win = (typeof window !== "undefined" ? window : undefined) as { __mzdeskRunSource?: string } | undefined;
    const raw = win?.__mzdeskRunSource;
    if (win) win.__mzdeskRunSource = "own";
    return raw === "example" ? "example" : "own";
  } catch {
    return "own";
  }
}

export const STATS_IGNORE_KEY = "mzdesk_stats_ignore";

export function isStatsIgnored(): boolean {
  try {
    return typeof localStorage !== "undefined" && localStorage.getItem(STATS_IGNORE_KEY) === "1";
  } catch {
    return false;
  }
}

export function setStatsIgnored(ignore: boolean): void {
  try {
    if (typeof localStorage === "undefined") return;
    if (ignore) localStorage.setItem(STATS_IGNORE_KEY, "1");
    else localStorage.removeItem(STATS_IGNORE_KEY);
  } catch { /* ignore */ }
}

function runHeaders(): Record<string, string> {
  const headers: Record<string, string> = { "X-MzDesk-Source": consumeRunSource() };
  if (isStatsIgnored()) headers["X-MzDesk-No-Stats"] = "1";
  return headers;
}

/** Where the app is served: "/" (mzdesk.com and the local version); a sub-path only when built with MZDESK_BASE=/sub/ npm run build. */
export const BASE = import.meta.env.BASE_URL;
export const getSpec = () => json<Spec>(`${BASE}api/spec`);

/** What the results depend on (GET /api/versions): mzDesk, Python, engines, models, data, online services. Names, versions, dates and counts only.
 *  An online service has no version (kind "online"); a version of null with a detail means "not installed here" or "unknown". */
export type VersionEntry = {
  version: string | null;
  kind: "python-package" | "engine" | "model" | "data" | "online" | "mzdesk";
  detail: string | null;
};
export type Versions = { mzdesk: string; python: string; checked_at: string; components: Record<string, VersionEntry> };
export const getVersions = (signal?: AbortSignal) => json<Versions>(`${BASE}api/versions`, { signal });

/** The long notes of a page (Docs page): markdown text. */
export const getDocs = (id: string) => json<{ id: string; markdown: string }>(`${BASE}api/docs/${id}`);
export const runModule = (id: string, inputs: unknown) =>
  post<RunResult>(`${BASE}api/modules/${id}/run`, inputs, runHeaders());
/** A workflow runs as a background job: start it, then poll getJob until its status is not "running". */
export const startPipeline = (id: string, inputs: unknown) =>
  post<{ job_id: string; status: string }>(`${BASE}api/pipelines/${id}/run`, inputs, runHeaders());
export const getJob = (jobId: string) => json<Job>(`${BASE}api/pipelines/jobs/${jobId}`);

/** The fragment view ("View" button): computed when asked. Start the job, then poll it until its status is done or error. */
export const startFragments = (body: unknown) => post<{ job_id: string; status: string }>(`${BASE}api/fragments/run`, body);
export const getFragmentJob = (jobId: string) => json<FragmentJob>(`${BASE}api/fragments/jobs/${jobId}`);
/** Reference Spectra: one clicked row's record, plot, peaks and formats (answers at once, no job). */
export const getReferenceSpectrum = (body: unknown, signal?: AbortSignal) =>
  json<ReferenceView>(`${BASE}api/reference/spectrum`, { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body), signal });
/** Detectability batch screening (Targeted Method, Platform, Separation, Adducts). */
export const runDetectabilityBatch = (body: { target: string; text: string; options?: Record<string, any>; allow_network?: boolean }) =>
  post<BatchResult>(`${BASE}api/detectability/batch`, body, runHeaders());

/** The local version only (mzdesk/api/local.py): first-use downloads ("components") and the update check. See setup.ts. */
export type LocalComponent = { id: string; title: string; size: string; installed: boolean; supported: boolean; ask: boolean; note: string };
export type SetupMissing = { id: string; title: string; size: string; ask: boolean; why: string };
export type SetupBlocked = { id: string; title: string; message: string; link: string | null };
export type SetupUnsupported = { id: string; title: string; message: string };
export type SetupNeeds = { missing: SetupMissing[]; blocked: SetupBlocked[]; unsupported: SetupUnsupported[] };
/** One component of an install job. `step`, `progress`, `got_mb` and `total_mb` come from newer servers only (all optional):
 *  step = what the running component does right now ("Unpacking"; "" when unknown); progress = 0..1 of the file downloading right now
 *  (null when unknown, and null again when the next file starts), got_mb / total_mb = the same in megabytes. */
export type SetupJobComponent = {
  id: string; title: string; status: "waiting" | "running" | "done" | "error"; detail: string;
  step?: string; progress?: number | null; got_mb?: number | null; total_mb?: number | null;
};
export type SetupJob = {
  status: "running" | "done" | "error" | "cancelled"; current: string | null; elapsed_s: number;
  components: SetupJobComponent[]; log: string[]; error: string;
};
export type UpdateInfo = { current: string; latest: string | null; newer: boolean; released: string | null; notes: string; command: string; checked_at: string | null };
export const getLocalStatus = () => json<{ local: boolean; platform: string; components: LocalComponent[] }>(`${BASE}api/local/status`);
/** What a Run needs before it can start. `target` is "module:<id>" or "workflow:<id>"; `inputs` the form values the run sends. */
export const getSetupNeeds = (target: string, inputs: unknown) => post<SetupNeeds>(`${BASE}api/local/needs`, { target, inputs });
export const startInstall = (ids: string[]) => post<{ job_id: string }>(`${BASE}api/local/install`, { ids });
export const getInstallJob = (jobId: string) => json<SetupJob>(`${BASE}api/local/jobs/${jobId}`);
export const cancelInstall = (jobId: string) => post<{ ok: boolean }>(`${BASE}api/local/jobs/${jobId}/cancel`, {});
export const getUpdate = () => json<UpdateInfo>(`${BASE}api/update`);

/** Anonymous same-browser returning flag: compares stored YYYY-MM-DD in localStorage without sending any date or ID. */
function checkReturningToday(): boolean {
  try {
    const now = new Date();
    const today = `${now.getFullYear()}-${String(now.getMonth() + 1).padStart(2, "0")}-${String(now.getDate()).padStart(2, "0")}`;
    const seen = localStorage.getItem("mzdesk_seen_day") || "";
    if (/^\d{4}-\d{2}-\d{2}$/.test(seen) && seen < today) {
      localStorage.setItem("mzdesk_seen_day", today);
      localStorage.setItem("mzdesk_returning_day", today);
      return true;
    }
    if (!seen || seen > today) localStorage.setItem("mzdesk_seen_day", today);
    return localStorage.getItem("mzdesk_returning_day") === today;
  } catch {
    return false;
  }
}

/** Page view beacon for the stats page (fire and forget; never shows an error). */
export function trackView(path: string) {
  try {
    if (isStatsIgnored()) return;
    const returning = checkReturningToday();
    void fetch(`${BASE}api/track`, { method: "POST", headers: { "Content-Type": "application/json" }, keepalive: true,
      body: JSON.stringify({ path, ref: document.referrer, returning }) }).catch(() => undefined);
  } catch { /* ignore */ }
}

/** Client-side conversion event beacon (e.g. session report zip export). */
export function trackEvent(kind: "export", module: string) {
  try {
    if (isStatsIgnored()) return;
    const returning = checkReturningToday();
    const path = typeof window !== "undefined" ? window.location.pathname : "";
    void fetch(`${BASE}api/track`, { method: "POST", headers: { "Content-Type": "application/json" }, keepalive: true,
      body: JSON.stringify({ kind, module, path, returning }) }).catch(() => undefined);
  } catch { /* ignore */ }
}

export type StatsDownloads = { total: number; install_sh: number; install_ps1: number; wheel: number };
export type StatsKpis = {
  visitors: number; new_visitors: number; returning_visitors: number; views: number;
  opened_users: number; activated_users: number; activation_rate: number;
  succeeded_users: number; engaged_users: number; engaged_rate: number;
  runs: number; succeeded_runs: number; success_rate: number; runs_per_activated: number;
  exports: number; export_users: number; downloads: StatsDownloads; high_intent: number;
};
export type StatsFunnelStep = { id: string; label: string; users: number; step_pct: number; overall_pct: number; note: string };
export type StatsCountry = {
  country: string; visitors: number; share_pct: number; activated: number;
  activation_pct: number; runs: number; downloads: number;
};
export type StatsCity = {
  country: string; region: string; city: string;
  visitors: number; share_pct: number; activated: number;
  activation_pct: number; runs: number; downloads: number;
};
export type StatsChannel = { channel: string; visitors: number; activated: number; conversion_pct: number; runs: number };
export type StatsIntent = {
  example_runs: number; example_users: number; own_runs: number; own_users: number;
  untracked_runs: number; untracked_users: number; example_to_own_users: number; example_to_own_pct: number;
};
export type StatsTask = {
  module: string; kind: "workflow" | "module"; users: number; runs: number;
  errors: number; error_pct: number; avg_ms: number; median_ms: number;
};
export type Stats = {
  days: number; generated: string;
  totals: Record<"today" | "7d" | "range" | "all", { views: number; runs: number; visitors: number }>;
  daily: { day: string; views: number; runs: number; visitors: number; activated?: number }[];
  modules: { module: string; runs: number; errors: number; avg_ms: number }[];
  pages: { path: string; views: number }[];
  referrers: { host: string; views: number }[];
  browsers: { browser: string; visitors: number }[];
  errors: { time: string; module: string; status: number }[];
  growth?: {
    window: { start: string; end: string; prev_start: string; prev_end: string };
    current: StatsKpis; previous: StatsKpis;
    deltas: {
      visitors: number | null; activated_users: number | null; engaged_users: number | null;
      runs: number | null; high_intent: number | null;
      activation_rate_pp: number | null; success_rate_pp: number | null; engaged_rate_pp: number | null;
    };
  };
  funnel?: StatsFunnelStep[];
  geography?: {
    mapped_visitors: number; unmapped_visitors: number; countries: StatsCountry[];
    mapped_city_visitors?: number; unmapped_city_visitors?: number; cities?: StatsCity[];
  };
  channels?: StatsChannel[];
  intent?: StatsIntent;
  tasks?: StatsTask[];
};
export const getStats = (password: string, days: number) => post<Stats>(`${BASE}api/stats`, { password, days });

/** The sidebar's Send feedback form. Images are data URLs, already scaled down by the browser. */
export type FeedbackResult = { ok: boolean; delivered: boolean; note: string; ref?: string };
export const sendFeedback = (body: {
  message: string; page: string; website: string;
  images: { name: string; data: string }[];
}) => post<FeedbackResult>(`${BASE}api/feedback`, body);

/** A page that failed to draw: the error, its stack and the page path (no form data). Fire and forget; resolves to the report's reference, or "" when it could not be sent. */
export async function reportCrash(error: Error, componentStack = ""): Promise<string> {
  try {
    const r = await post<{ ok: boolean; ref: string }>(`${BASE}api/crash`, {
      message: error.message || String(error), stack: `${error.stack ?? ""}${componentStack ? `\n--- components${componentStack}` : ""}`, page: window.location.pathname,
    });
    return r.ref;
  } catch { return ""; }
}

/** The maintainer's reports page (admin password, checked by the server). */
export type ReportRow = { id: string; time: string; last: string; kind: "feedback" | "crash"; page: string; title: string; version: string; count: number; images: number };
export type ReportFull = Omit<ReportRow, "images"> & { body: string; detail: string; browser: string; images: { name: string; src: string }[] };
export const getReports = (password: string) => post<{ reports: ReportRow[]; channels: string[] }>(`${BASE}api/reports`, { password });
export const getReport = (password: string, id: string) => post<ReportFull>(`${BASE}api/reports/${id}`, { password });
export const deleteReport = (password: string, id: string) => post<{ ok: boolean }>(`${BASE}api/reports/${id}/delete`, { password });
