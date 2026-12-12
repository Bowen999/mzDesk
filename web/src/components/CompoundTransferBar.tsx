import { useNavigate } from "react-router-dom";
import { useT } from "../i18n";
import { queueCompoundTransfer, type StructurePayload } from "../transfer";
import type { Spec } from "../types";

const DETECTABILITY_ORDER = [
  { kind: "pipeline" as const, id: "targeted_method" },
  { kind: "module" as const, id: "platform_fit" },
  { kind: "module" as const, id: "separation" },
  { kind: "module" as const, id: "ionization" },
  { kind: "module" as const, id: "adducts" },
  { kind: "module" as const, id: "non_ms" },
  { kind: "module" as const, id: "derivatization" },
  { kind: "module" as const, id: "known_methods" },
];

/** Compact bar allowing one-click compound transfer across Detectability modules and Targeted Method without re-typing. */
export function CompoundTransferBar({
  currentId,
  structure,
  spec,
}: {
  currentId: string;
  structure: StructurePayload | undefined;
  spec: Spec;
}) {
  const t = useT();
  const navigate = useNavigate();
  const rawVal = String(structure?.value ?? "").trim();
  if (!rawVal) return null;

  const titleOf = (kind: "module" | "pipeline", id: string) =>
    kind === "pipeline"
      ? spec.pipelines.find(p => p.id === id)?.title ?? id
      : spec.modules.find(m => m.id === id)?.title ?? id;

  const targets = DETECTABILITY_ORDER.filter(item => item.id !== currentId);

  const openIn = (kind: "module" | "pipeline", id: string) => {
    const path = kind === "pipeline" ? `/pipelines/${id}` : `/modules/${id}`;
    const payload: StructurePayload = {
      mode: structure?.mode || "Name / ID / Formula",
      value: rawVal,
      label: structure?.label ?? "",
      molfile: structure?.molfile ?? "",
      buffers: {
        ...(structure?.buffers ?? {}),
        [structure?.mode || "Name / ID / Formula"]: { value: rawVal, molfile: structure?.molfile ?? "" },
      },
    };
    queueCompoundTransfer(path, { structure: payload });
    navigate(path);
  };

  return (
    <div className="transfer-bar" role="region" aria-label={t("Open this compound in another tool")}>
      <span className="transfer-label">{t("Open compound in:")}</span>
      <div className="transfer-links">
        {targets.map(item => (
          <button
            key={item.id}
            type="button"
            className="transfer-btn"
            onClick={() => openIn(item.kind, item.id)}
          >
            {titleOf(item.kind, item.id)}
          </button>
        ))}
      </div>
    </div>
  );
}
