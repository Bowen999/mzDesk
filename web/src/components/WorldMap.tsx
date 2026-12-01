import { useMemo, useRef, useState, type MouseEvent } from "react";
import type { StatsCountry } from "../api";
import { useTheme } from "../themeMode";
import {
  COUNTRY_PATHS_MAP,
  MAP_GRATICULE_PATH,
  MAP_NEUTRAL_LAND_PATH,
  MAP_OUTLINE_PATH,
  MAP_VIEWBOX,
  WORLD_COUNTRY_PATHS,
  countryName,
} from "./worldMapPaths";

export type MapMetric = "visitors" | "activated" | "runs";

const METRIC_LABELS: { id: MapMetric; label: string }[] = [
  { id: "visitors", label: "Visitors" },
  { id: "activated", label: "Activated" },
  { id: "runs", label: "Runs" },
];

function mixRgb(a: [number, number, number], b: [number, number, number], u: number): string {
  const clamped = Math.max(0, Math.min(1, u));
  const r = Math.round(a[0] + (b[0] - a[0]) * clamped);
  const g = Math.round(a[1] + (b[1] - a[1]) * clamped);
  const bl = Math.round(a[2] + (b[2] - a[2]) * clamped);
  return `rgb(${r}, ${g}, ${bl})`;
}

function choroplethColor(val: number, maxVal: number, dark: boolean): string {
  if (val <= 0 || maxVal <= 0) return "var(--stats-map-empty)";
  // Square-root perceptual ramp so smaller research hubs remain clearly visible alongside top countries
  const u = maxVal === 1 ? 0.65 : Math.sqrt(val / maxVal);
  return dark
    ? mixRgb([45, 72, 128], [142, 180, 255], u)
    : mixRgb([194, 214, 250], [30, 68, 163], u);
}

type HoverState = { code: string; x: number; y: number };

export function WorldMap({
  countries,
  metric,
  onMetricChange,
  selectedCountry,
  onSelectCountry,
}: {
  countries: StatsCountry[];
  metric: MapMetric;
  onMetricChange: (m: MapMetric) => void;
  selectedCountry: string | null;
  onSelectCountry: (code: string | null) => void;
}) {
  const { dark } = useTheme();
  const stageRef = useRef<HTMLDivElement>(null);
  const [hover, setHover] = useState<HoverState | null>(null);

  const byCode = useMemo(() => {
    const map = new Map<string, StatsCountry>();
    for (const row of countries) map.set(row.country.toUpperCase(), row);
    return map;
  }, [countries]);

  const maxVal = useMemo(() => {
    let m = 0;
    for (const row of countries) {
      const v = row[metric];
      if (v > m) m = v;
    }
    return m;
  }, [countries, metric]);

  const moveHover = (code: string, e: MouseEvent) => {
    const rect = stageRef.current?.getBoundingClientRect();
    if (!rect) return;
    setHover({ code, x: e.clientX - rect.left, y: e.clientY - rect.top });
  };

  const hoveredEntry = hover ? byCode.get(hover.code) : undefined;
  const selectedShape = selectedCountry ? COUNTRY_PATHS_MAP.get(selectedCountry) : undefined;
  const stageW = stageRef.current?.clientWidth ?? 560;
  const stageH = stageRef.current?.clientHeight ?? 280;
  const tipLeft = hover ? Math.max(8, Math.min(hover.x + 14, stageW - 218)) : 0;
  const tipTop = hover ? (hover.y > stageH - 115 ? Math.max(8, hover.y - 98) : hover.y + 14) : 0;

  return (
    <div className="stats-map-wrap">
      <div className="stats-map-toolbar">
        <div className="stats-seg" role="tablist" aria-label="Map metric">
          {METRIC_LABELS.map(item => (
            <button
              key={item.id}
              type="button"
              role="tab"
              aria-selected={metric === item.id}
              className={"stats-seg-btn" + (metric === item.id ? " on" : "")}
              onClick={() => onMetricChange(item.id)}
            >
              {item.label}
            </button>
          ))}
        </div>
        {selectedCountry && (
          <button type="button" className="chip on stats-clear-country" onClick={() => onSelectCountry(null)}>
            {selectedCountry} · {countryName(selectedCountry)} ×
          </button>
        )}
        <div className="stats-map-scale" aria-label="Color scale">
          <span>0</span>
          <i className="stats-scale-bar" />
          <span>{maxVal.toLocaleString()}</span>
        </div>
      </div>

      <div ref={stageRef} className="stats-map-stage" onMouseLeave={() => setHover(null)}>
        <svg viewBox={MAP_VIEWBOX} className="stats-map-svg" role="img" aria-label="User origin world map">
          <path d={MAP_OUTLINE_PATH} className="stats-map-ocean" />
          <path d={MAP_GRATICULE_PATH} className="stats-map-graticule" />
          <path d={MAP_NEUTRAL_LAND_PATH} className="stats-map-neutral" />
          {WORLD_COUNTRY_PATHS.map(shape => {
            const entry = byCode.get(shape.code);
            const val = entry ? entry[metric] : 0;
            const active = val > 0 || (entry?.visitors ?? 0) > 0 || (entry?.downloads ?? 0) > 0;
            const isSelected = selectedCountry === shape.code;
            return (
              <path
                key={shape.code}
                d={shape.d}
                fill={choroplethColor(val, maxVal, dark)}
                className={
                  "stats-map-country"
                  + (active ? " has-data" : "")
                  + (shape.micro ? " is-micro" : "")
                  + (isSelected ? " is-selected" : "")
                }
                tabIndex={active ? 0 : -1}
                aria-label={`${shape.name}: ${entry?.visitors ?? 0} visitors, ${entry?.runs ?? 0} runs`}
                onMouseEnter={e => moveHover(shape.code, e)}
                onMouseMove={e => moveHover(shape.code, e)}
                onClick={() => onSelectCountry(isSelected ? null : shape.code)}
                onKeyDown={e => {
                  if (e.key === "Enter" || e.key === " ") {
                    e.preventDefault();
                    onSelectCountry(isSelected ? null : shape.code);
                  }
                }}
              />
            );
          })}
          {selectedShape && (
            <path d={selectedShape.d} className="stats-map-selected-outline" pointerEvents="none" />
          )}
        </svg>

        {hover && (
          <div className="stats-map-tip" style={{ left: `${tipLeft}px`, top: `${tipTop}px` }}>
            <div className="stats-map-tip-head">
              <span className="stats-iso-pill">{hover.code}</span>
              <b>{countryName(hover.code)}</b>
            </div>
            {hoveredEntry ? (
              <div className="stats-map-tip-rows">
                <div><span>Visitors</span><b>{hoveredEntry.visitors.toLocaleString()} <em>({hoveredEntry.share_pct.toFixed(1)}%)</em></b></div>
                <div><span>Activated</span><b>{hoveredEntry.activated.toLocaleString()} <em>({hoveredEntry.activation_pct.toFixed(1)}%)</em></b></div>
                <div><span>Task runs</span><b>{hoveredEntry.runs.toLocaleString()}</b></div>
                {hoveredEntry.downloads > 0 && <div><span>Local installs</span><b>{hoveredEntry.downloads.toLocaleString()}</b></div>}
              </div>
            ) : (
              <div className="stats-map-tip-empty">No mapped activity in this window</div>
            )}
          </div>
        )}
      </div>
    </div>
  );
}
