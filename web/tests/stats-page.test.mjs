import assert from "node:assert/strict";
import { after, test } from "node:test";
import { startSsr } from "./ssr-helper.mjs";

const ssr = await startSsr("stats-page");
const { StatsPage } = await ssr.load("/src/pages/StatsPage.tsx");
const { countryName } = await ssr.load("/src/components/worldMapPaths.ts");
const api = await ssr.load("/src/api.ts");
after(() => ssr.close());

function makeStorage() {
  const store = new Map();
  return {
    getItem: key => (store.has(key) ? store.get(key) : null),
    setItem: (key, val) => store.set(key, String(val)),
    removeItem: key => store.delete(key),
    _store: store,
  };
}

test("stats page starts with password gate and hides analytics", () => {
  const html = ssr.render(StatsPage, {
    spec: { modules: [], pipelines: [], subgroups: [], general_pages: [] },
  });
  assert.match(html, /<h1>Growth &amp; usage analytics<\/h1>/);
  assert.match(html, /type="password"/);
  assert.match(html, /Show statistics/);
  assert.doesNotMatch(html, /stats-city-section/);
  assert.doesNotMatch(html, /stats-ignore-toggle/);
});

test("world map region labels use China (mainland)", () => {
  assert.equal(countryName("CN"), "China (mainland)");
});

test("maintainer browser opt-out skips tracking beacons and adds X-MzDesk-No-Stats header", async () => {
  const prevStorage = globalThis.localStorage;
  const prevFetch = globalThis.fetch;
  const prevDoc = globalThis.document;
  const storage = makeStorage();
  const calls = [];
  globalThis.localStorage = storage;
  globalThis.document = { ...prevDoc, referrer: "https://example.com/" };
  globalThis.fetch = async (url, init) => {
    calls.push({ url, init });
    return { ok: true, json: async () => ({ ok: true }) };
  };

  try {
    assert.equal(api.isStatsIgnored(), false);
    api.setStatsIgnored(true);
    assert.equal(storage.getItem(api.STATS_IGNORE_KEY), "1");
    assert.equal(api.isStatsIgnored(), true);

    api.trackView("/modules/properties");
    api.trackEvent("export", "session_report");
    assert.equal(calls.length, 0);
    assert.equal(storage.getItem("mzdesk_seen_day"), null);

    await api.runModule("properties", { structure: { mode: "SMILES / InChI", value: "CCO" } });
    await api.startPipeline("targeted_method", {});
    assert.equal(calls.length, 2);
    assert.equal(calls[0].init.headers["X-MzDesk-No-Stats"], "1");
    assert.equal(calls[0].init.headers["X-MzDesk-Source"], "own");
    assert.equal(calls[1].init.headers["X-MzDesk-No-Stats"], "1");

    api.setStatsIgnored(false);
    assert.equal(api.isStatsIgnored(), false);
    assert.equal(storage.getItem(api.STATS_IGNORE_KEY), null);

    api.trackView("/modules/properties");
    await api.runModule("properties", {});
    assert.equal(calls.length, 4);
    assert.equal(calls[2].url.endsWith("api/track"), true);
    assert.equal(calls[3].init.headers["X-MzDesk-No-Stats"], undefined);
  } finally {
    globalThis.localStorage = prevStorage;
    globalThis.fetch = prevFetch;
    globalThis.document = prevDoc;
  }
});
