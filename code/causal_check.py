#!/usr/bin/env python3
"""Pre-specified causal-priority checks and the fallback decision.

The Idea asks for a causal design first, but explicitly allows a return to
association when pre-trends, supply-shock controls, or spatial alignment are
insufficient.  This script records that decision instead of implying that an
event contrast is causal merely because weather timing is plausibly external.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu


from repo_paths import PROCESSED, RESULTS

EVENTS = PROCESSED / "compound_humid_heat_events.csv"
PANEL = PROCESSED / "eia_nasa_hourly_panel.csv"
OUT = RESULTS


def run(events_path: Path = EVENTS, panel_path: Path = PANEL, outdir: Path = OUT) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    e = pd.read_csv(events_path)
    rows = []
    for tier in ["dry", "transition", "humid"]:
        z = pd.to_numeric(e.loc[e.climate_tier == tier, "pre_slope"], errors="coerce").dropna().to_numpy(float)
        rows.append({"climate_tier": tier, "n": int(len(z)), "mean_pre_slope": float(z.mean()), "median_pre_slope": float(np.median(z))})
    d = e.loc[e.climate_tier == "dry", "pre_slope"].dropna().to_numpy(float)
    h = e.loc[e.climate_tier == "humid", "pre_slope"].dropna().to_numpy(float)
    mw = mannwhitneyu(d, h, alternative="two-sided")
    pretrend = {
        "dry_minus_humid_mean_pre_slope": float(d.mean() - h.mean()),
        "mannwhitney_p_two_sided": float(mw.pvalue),
        # This is a descriptive parallel-pretrend screen, not proof of causal
        # identification.  A p>=.10 is treated as no detectable violation.
        "parallel_pretrend_screen_pass": bool(mw.pvalue >= 0.10),
    }
    pd.DataFrame(rows).to_csv(outdir / "causal_pretrend_by_climate.csv", index=False)

    # Check the actual EIA panel schema for the pre-specified supply-shock
    # controls in research_idea.md.  They are absent because this pilot uses
    # the demand endpoint only; this triggers the documented fallback.
    p = pd.read_csv(panel_path, nrows=5)
    control_names = [c for c in p.columns if any(k in c.lower() for k in ["forecast", "generation", "interchange", "outage", "net"])]
    decision = {
        "causal_priority_attempted": True,
        "pretrend": pretrend,
        "supply_shock_control_columns_found": control_names,
        "supply_shock_control_screen_pass": bool(control_names),
        "hifld_area_weighted_exposure": False,
        "station_and_grid_spatial_alignment_screen_pass": False,
        "fallback_triggered": True,
        "fallback_reason": [
            "demand-only EIA endpoint lacks the pre-specified generation/interchange/outage controls",
            "pilot uses fixed representative points/stations rather than frozen BA-area weighting",
        ],
        "final_estimand": "descriptive cross-climate association in event recovery time; no causal claim",
    }
    (outdir / "causal_check.json").write_text(json.dumps(decision, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(decision, indent=2, ensure_ascii=False))
    return decision


if __name__ == "__main__":
    run()
