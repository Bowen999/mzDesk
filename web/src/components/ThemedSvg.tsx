import { useMemo } from "react";
import { darkColors } from "../darkColors";
import { useTheme } from "../themeMode";

/** An SVG drawn for a white page (RDKit structures), recoloured in the dark theme. */
export function ThemedSvg({ svg, className = "fig-img svg", alt = "", keep }: { svg: string; className?: string; alt?: string; keep?: string[] }) {
  const { dark } = useTheme();
  const keepKey = keep?.join(",") ?? "";          // `keep`: colours that stay as drawn in the dark theme (the fragment view's palette)
  const src = useMemo(() => `data:image/svg+xml;charset=utf-8,${encodeURIComponent(dark ? darkColors(svg, false, keep) : svg)}`, [svg, dark, keepKey]);
  return <img className={className} alt={alt} src={src} />;
}
