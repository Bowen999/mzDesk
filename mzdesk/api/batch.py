"""FastAPI endpoint for Detectability batch screening (Targeted Method, Platform, Separation, Adducts).

POST /api/detectability/batch
Request JSON:
  {
    "target": "targeted_method" | "platform_fit" | "separation" | "adducts",
    "text": "multi-line SMILES / InChI / Name or CSV/TSV",
    "options": { ... target-specific options ... },
    "allow_network": true   // optional; defaults to true on hosted server
  }
"""
from __future__ import annotations

import os
import time

from fastapi import APIRouter, HTTPException, Request

from mzdesk.api import reports, security, stats
from mzdesk.api.common import InputError, clean
from mzdesk.platform_fit import batch as batch_engine

router = APIRouter()


def current_limits() -> dict:
    hosted = os.environ.get("MZDESK_HOSTED") == "1"
    return batch_engine.limits(hosted)


@router.post("/api/detectability/batch")
def run_detectability_batch(body: dict, request: Request):
    hosted = os.environ.get("MZDESK_HOSTED") == "1"
    target = str(body.get("target") or "").strip()
    text = body.get("text")
    options = body.get("options") if isinstance(body.get("options"), dict) else {}
    allow_network = True if hosted else bool(body.get("allow_network", True))

    t0, status = time.perf_counter(), 200
    try:
        result = batch_engine.run_batch(target, text, options, hosted=hosted, allow_network=allow_network)
        return clean(result)
    except InputError as exc:
        status = 400
        raise HTTPException(400, str(exc)) from None
    except Exception as exc:  # noqa: BLE001
        status = 500
        ref = reports.record_crash(exc, f"batch {target}", {"target": target, "lines": len(str(text or "").splitlines())})
        raise HTTPException(500, f"Batch {target} failed: {type(exc).__name__}: {security.scrub(exc)} (ref {ref})") from None
    finally:
        stats.record(request, "run", module=f"batch_{target or 'unknown'}", status=status,
                     ms=round(1000 * (time.perf_counter() - t0)), source="own")
