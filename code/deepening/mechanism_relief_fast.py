#!/usr/bin/env python3
"""Fast, reproducible weather-relief moderation and robustness checks."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

from repo_paths import MECHANISMS, RESULTS

FEATURES = MECHANISMS / "mechanism_event_features.csv"
TOL = RESULTS / "robustness_tolerance_events.csv"
OUT = MECHANISMS


def load() -> pd.DataFrame:
    d = pd.read_csv(FEATURES)
    if TOL.exists():
        t = pd.read_csv(TOL, usecols=["event_id", "recovery_hours"]).rename(columns={"recovery_hours": "recovery_alt"})
        d = d.merge(t, on="event_id", how="left", validate="one_to_one")
    d["dry"] = (d.climate_tier == "dry").astype(int)
    return d[d.climate_tier.isin(["dry", "humid"])].copy()


def design(z: pd.DataFrame, relief: str) -> tuple[np.ndarray, list[str]]:
    cols = ["dry", relief, "peak_excess", "duration", "pre_slope", "source_agreement"]
    x = z[cols].apply(pd.to_numeric, errors="coerce").fillna(z[cols].median()).fillna(0)
    arr = x.to_numpy(float)
    med = float(z[relief].median())
    r = arr[:, 1] - med
    X = np.column_stack([np.ones(len(z)), arr[:, 0], r, arr[:, 0] * r, arr[:, 2:]])
    for y in [2023, 2024, 2025]:
        X = np.column_stack([X, (z.year.to_numpy() == y).astype(float)])
    return X, ["Intercept", "dry", relief, f"dry:{relief}", "peak_excess", "duration", "pre_slope", "source_agreement", "year_2023", "year_2024", "year_2025"]


def fit_one(z: pd.DataFrame, relief: str, outcome: str, reps: int = 2000, seed: int = 20261210) -> dict:
    z = z.dropna(subset=[relief, outcome, "peak_excess", "duration", "pre_slope", "source_agreement"]).copy()
    X, names = design(z, relief)
    y = z[outcome].to_numpy(float)
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    # statsmodels HC3 for transparent p/CI on the main fit
    zz = z.copy(); zz["relief_c"] = zz[relief] - zz[relief].median()
    f = smf.ols(f"{outcome} ~ dry * relief_c + peak_excess + duration + pre_slope + source_agreement + C(year)", zz).fit(cov_type="HC3")
    term = "dry:relief_c"
    ci = f.conf_int().loc[term].to_numpy(float)
    q25, q75 = z[relief].quantile([.25, .75])
    med = {c: float(z[c].median()) for c in ["peak_excess", "duration", "pre_slope", "source_agreement"]}
    medrel = float(z[relief].median())
    def pred(dd: int, rr: float, b: np.ndarray) -> float:
        return float(b @ np.array([1, dd, rr-medrel, dd*(rr-medrel), med["peak_excess"], med["duration"], med["pre_slope"], med["source_agreement"], 0, 1, 0]))
    gap25 = pred(1, q25, beta) - pred(0, q25, beta)
    gap75 = pred(1, q75, beta) - pred(0, q75, beta)
    shrink = gap25 - gap75
    rng = np.random.default_rng(seed)
    bs = np.empty(reps)
    # Event-level bootstrap within the same dry/humid sample; the BA-cluster
    # leave-one-out table is written separately as a stress check.
    for i in range(reps):
        idx = rng.integers(0, len(z), len(z))
        b = z.iloc[idx].reset_index(drop=True)
        xb, _ = design(b, relief)
        bb = np.linalg.lstsq(xb, b[outcome].to_numpy(float), rcond=None)[0]
        q1, q3 = b[relief].quantile([.25, .75]); mr = float(b[relief].median())
        medb = {c: float(b[c].median()) for c in ["peak_excess", "duration", "pre_slope", "source_agreement"]}
        def pr(dd, rr):
            return float(bb @ np.array([1, dd, rr-mr, dd*(rr-mr), medb["peak_excess"], medb["duration"], medb["pre_slope"], medb["source_agreement"], 0, 1, 0]))
        bs[i] = (pr(1, q1)-pr(0, q1)) - (pr(1, q3)-pr(0, q3))
    blo, bhi = np.quantile(bs, [.025, .975])
    return {"analysis": f"{outcome}_{relief}", "outcome": outcome, "relief": relief, "n": len(z), "interaction_coef": float(f.params[term]), "interaction_ci_low": float(ci[0]), "interaction_ci_high": float(ci[1]), "interaction_p_hc3": float(f.pvalues[term]), "q25": float(q25), "q75": float(q75), "gap_q25": float(gap25), "gap_q75": float(gap75), "gap_shrink": float(shrink), "bootstrap_ci_low": float(blo), "bootstrap_ci_high": float(bhi), "bootstrap_reps": reps, "shrink_positive_ci": bool(blo > 0)}


def leave_one_ba(z: pd.DataFrame, relief: str, outcome: str) -> pd.DataFrame:
    rows = []
    for ba in sorted(z.ba.unique()):
        q = z[z.ba != ba]
        try:
            r = fit_one(q, relief, outcome, reps=300, seed=20261300)
            r["excluded_ba"] = ba
            rows.append(r)
        except Exception as exc:
            rows.append({"excluded_ba": ba, "error": repr(exc)})
    return pd.DataFrame(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    d = load()
    rows = []
    for h in [3, 6, 12]:
        rows.append(fit_one(d, f"wbt_drop_{h}h", "recovery_hours", reps=1200, seed=20261200+h))
    rows.append(fit_one(d, "station_wbt_drop_6h", "recovery_hours", reps=1200, seed=20261220))
    rows.append(fit_one(d, "wbt_drop_6h", "recovery_alt", reps=1200, seed=20261221))
    pd.DataFrame(rows).to_csv(OUT / "mechanism_relief_moderation.csv", index=False)
    leave_one_ba(d, "wbt_drop_6h", "recovery_hours").to_csv(OUT / "mechanism_relief_leave_one_ba.csv", index=False)
    meta = {"n_events": int(len(d)), "windows": [3, 6, 12], "bootstrap_reps": 1200, "interpretation": "positive gap_shrink means higher post-peak relief narrows dry-minus-humid recovery gap; interaction is moderation evidence, not causal intervention."}
    (OUT / "mechanism_relief_manifest.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(meta, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
