import { useEffect } from "react";

export type StructurePayload = {
  mode: string;
  value: string;
  label?: string;
  molfile?: string;
  buffers?: Record<string, { value: string; molfile?: string }>;
};

export type CompoundTransfer = {
  structure: StructurePayload;
  extra?: Record<string, any>;
};

type Listener = (payload: CompoundTransfer) => void;

const pending = new Map<string, CompoundTransfer>();
const listeners = new Map<string, Set<Listener>>();

/** Queue a compound transfer for `targetPath` (e.g. "/modules/adducts" or "/pipelines/targeted_method").
 *  If the target page is already mounted, it receives the payload immediately; otherwise it consumes it on mount. */
export function queueCompoundTransfer(targetPath: string, payload: CompoundTransfer) {
  const subs = listeners.get(targetPath);
  if (subs && subs.size > 0) {
    for (const fn of subs) fn(payload);
  } else {
    pending.set(targetPath, payload);
  }
}

/** Subscribe a mounted page to incoming compound transfers targeted at `path`. */
export function useIncomingTransfer(path: string, onReceive: (payload: CompoundTransfer) => void) {
  useEffect(() => {
    let set = listeners.get(path);
    if (!set) {
      set = new Set();
      listeners.set(path, set);
    }
    set.add(onReceive);
    const queued = pending.get(path);
    if (queued) {
      pending.delete(path);
      onReceive(queued);
    }
    return () => {
      const s = listeners.get(path);
      if (s) {
        s.delete(onReceive);
        if (s.size === 0) listeners.delete(path);
      }
    };
  }, [path, onReceive]);
}

/** Build a clean structure field value from a raw SMILES string. */
export function smilesStructureValue(smiles: string): StructurePayload {
  return {
    mode: "SMILES / InChI",
    value: smiles,
    label: "",
    buffers: { "SMILES / InChI": { value: smiles, molfile: "" } },
  };
}
