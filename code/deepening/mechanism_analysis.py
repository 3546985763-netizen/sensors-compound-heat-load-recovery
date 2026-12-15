#!/usr/bin/env python3
"""Main mechanism-path tests for the frozen RQ1 event table.

The script deliberately treats mediation as statistical pathway evidence, not
causal mediation: climate tier is a BA-level exposure and the pilot lacks the
full supply-shock controls required for a causal claim.  It nevertheless
implements the pre-specified pathway tests, event/cluster bootstrap intervals,
alternative recovery outcomes, and weather-relief moderation checks.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import norm

from repo_paths import MECHANISMS, RESULTS

FEATURES = MECHANISMS / "mechanism_event_features.csv"
TOLERANCE = RESULTS / "robustness_tolerance_events.csv"
OUT = MECHANISMS


def _prep(path: Path = FEATURES) -> pd.DataFrame:
    d = pd.read_csv(path)
    if TOLERANCE.exists():
        t = pd.read_csv(TOLERANCE, usecols=["event_id", "recovery_hours"]).rename(columns={"recovery_hours": "recovery_alt"})
        d = d.merge(t, on="event_id", how="left", validate="one_to_one")
    d["dry"] = (d["climate_tier"] == "dry").astype(int)
    d = d[d["climate_tier"].isin(["dry", "humid"])].copy()
    d["year"] = d["year"].astype(int)
    return d


def _year_cols(d: pd.DataFrame) -> list[str]:
    cols = []
    for y in [2023, 2024, 2025]:
        c = f"year_{y}"
        d[c] = (d["year"] == y).astype(float)
        cols.append(c)
    return cols


def _matrix(d: pd.DataFrame, cols: list[str]) -> np.ndarray:
    z = d[cols].apply(pd.to_numeric, errors="coerce")
    z = z.replace([np.inf, -np.inf], np.nan)
    z = z.fillna(z.median()).fillna(0)
    return np.column_stack([np.ones(len(z)), z.to_numpy(float)])


def _fit(y: np.ndarray, X: np.ndarray) -> np.ndarray:
    return np.linalg.lstsq(X, np.asarray(y, float), rcond=None)[0]


def _path_once(d: pd.DataFrame, mediator: str, outcome: str, controls_m: list[str], controls_y: list[str]) -> dict[str, float]:
    years = _year_cols(d)
    dm = _matrix(d, ["dry"] + controls_m + years)
    dy = _matrix(d, ["dry", mediator] + controls_y + years)
    dt = _matrix(d, ["dry"] + controls_y + years)
    a = float(_fit(d[mediator].to_numpy(float), dm)[1])
    by = _fit(d[outcome].to_numpy(float), dy)
    b = float(by[2 - 1])  # intercept,dry,mediator -> index 2
    # index is explicit for readability; dy columns are [1, dry, mediator,...]
    b = float(by[2])
    direct = float(by[1])
    total = float(_fit(d[outcome].to_numpy(float), dt)[1])
    return {"a_climate_to_mediator": a, "b_mediator_to_outcome": b, "indirect": a*b, "direct": direct, "total": total, "n": len(d)}


def _resample_events(d: pd.DataFrame, rng: np.random.Generator, cluster: bool = False) -> pd.DataFrame:
    if not cluster:
        idx = rng.integers(0, len(d), len(d))
        return d.iloc[idx].reset_index(drop=True)
    parts = []
    for ba, g in d.groupby("ba"):
        idx = rng.integers(0, len(g), len(g))
        parts.append(g.iloc[idx])
    return pd.concat(parts, ignore_index=True)


def mediation(d: pd.DataFrame, mediator: str, outcome: str = "recovery_hours", label: str = "", controls_m: list[str] | None = None, controls_y: list[str] | None = None, reps: int = 1000, seed: int = 20261130) -> dict[str, float | str | bool]:
    controls_m = controls_m or []
    controls_y = controls_y or []
    d = d.dropna(subset=[mediator, outcome, "dry"]).copy()
    base = _path_once(d, mediator, outcome, controls_m, controls_y)
    rng = np.random.default_rng(seed)
    vals = np.empty(reps)
    cluster_vals = np.empty(max(500, reps // 3))
    for i in range(reps):
        vals[i] = _path_once(_resample_events(d, rng, False), mediator, outcome, controls_m, controls_y)["indirect"]
    for i in range(len(cluster_vals)):
        cluster_vals[i] = _path_once(_resample_events(d, rng, True), mediator, outcome, controls_m, controls_y)["indirect"]
    lo, hi = np.quantile(vals, [.025, .975])
    clo, chi = np.quantile(cluster_vals, [.025, .975])
    # A two-sided bootstrap sign p-value is descriptive; CI is the primary
    # decision rule.  Thresholds are fixed in research_plan.md.
    p_sign = 2 * min(float(np.mean(vals <= 0)), float(np.mean(vals >= 0)))
    return {"analysis": label, "mediator": mediator, "outcome": outcome, **base,
            "event_boot_ci_low": float(lo), "event_boot_ci_high": float(hi),
            "event_boot_p_sign": float(min(1, p_sign)),
            "cluster_boot_ci_low": float(clo), "cluster_boot_ci_high": float(chi),
            "cluster_boot_reps": int(len(cluster_vals)),
            "indirect_positive_ci": bool(lo > 0),
            "indirect_positive_cluster_ci": bool(clo > 0)}


def moderation(d: pd.DataFrame, outcome: str, relief: str, label: str, reps: int = 500, seed: int = 20261210) -> dict[str, float | str | bool]:
    z = d.dropna(subset=[outcome, relief, "peak_excess", "duration", "pre_slope"]).copy()
    # Center relief so the climate main effect is interpretable at typical
    # relief; year indicators are fixed, not tuned to significance.
    z["relief_c"] = z[relief] - z[relief].median()
    formula = f"{outcome} ~ dry * relief_c + peak_excess + duration + pre_slope + source_agreement + C(year)"
    fit = smf.ols(formula, data=z).fit(cov_type="HC3")
    inter = fit.params.get("dry:relief_c", np.nan)
    inter_p = fit.pvalues.get("dry:relief_c", np.nan)
    inter_ci = fit.conf_int().loc["dry:relief_c"].to_numpy(float) if "dry:relief_c" in fit.params else [np.nan, np.nan]
    q25, q75 = z[relief].quantile([.25, .75])
    # Prediction gap dry-humid at low/high relief, holding controls at pooled
    # medians and year 2024.  This is a transparent moderation estimand.
    med = {c: float(z[c].median()) for c in ["peak_excess", "duration", "pre_slope", "source_agreement"]}
    def pred(dry: int, rel: float) -> float:
        row = pd.DataFrame([{**med, "dry": dry, "relief_c": rel-z[relief].median(), "year": 2024}])
        return float(fit.predict(row).iloc[0])
    gap25 = pred(1, q25) - pred(0, q25)
    gap75 = pred(1, q75) - pred(0, q75)
    shrink = gap25 - gap75
    rng = np.random.default_rng(seed)
    bs = np.empty(reps)
    # Numpy bootstrap avoids thousands of expensive statsmodels formula fits.
    # The design order is [intercept, dry, relief, dry×relief, peak, duration,
    # pre_slope, source_agreement, year_2023, year_2024, year_2025].
    def fast_gap(b: pd.DataFrame) -> float:
        medrel = float(b[relief].median())
        q1, q3 = b[relief].quantile([.25, .75])
        cols = ["dry", relief, "peak_excess", "duration", "pre_slope", "source_agreement"]
        xx = b[cols].apply(pd.to_numeric, errors="coerce").fillna(b[cols].median()).fillna(0)
        arr = xx.to_numpy(float)
        X = np.column_stack([np.ones(len(b)), arr[:, 0], arr[:, 1]-medrel, arr[:, 0]*(arr[:, 1]-medrel), arr[:, 2:]])
        for yy in [2023, 2024, 2025]:
            X = np.column_stack([X, (b["year"].to_numpy() == yy).astype(float)])
        beta = np.linalg.lstsq(X, b[outcome].to_numpy(float), rcond=None)[0]
        med = {c: float(b[c].median()) for c in ["peak_excess", "duration", "pre_slope", "source_agreement"]}
        def pr(dd, rr):
            return float(beta @ np.array([1, dd, rr-medrel, dd*(rr-medrel), med["peak_excess"], med["duration"], med["pre_slope"], med["source_agreement"], 0, 1, 0]))
        return (pr(1, q1)-pr(0, q1)) - (pr(1, q3)-pr(0, q3))
    for i in range(reps):
        bs[i] = fast_gap(_resample_events(z, rng, False))
    bs = bs[np.isfinite(bs)]
    blo, bhi = np.quantile(bs, [.025, .975]) if len(bs) else (np.nan, np.nan)
    return {"analysis": label, "outcome": outcome, "relief": relief, "n": len(z),
            "interaction_coef": float(inter), "interaction_ci_low": float(inter_ci[0]), "interaction_ci_high": float(inter_ci[1]), "interaction_p_hc3": float(inter_p),
            "relief_q25": float(q25), "relief_q75": float(q75), "gap_at_q25": float(gap25), "gap_at_q75": float(gap75), "gap_shrink_q25_to_q75": float(shrink),
            "bootstrap_shrink_ci_low": float(blo), "bootstrap_shrink_ci_high": float(bhi), "bootstrap_n": int(len(bs)),
            "shrink_positive_ci": bool(np.isfinite(blo) and blo > 0)}


def adaptation_interactions(d: pd.DataFrame) -> pd.DataFrame:
    rows = []
    z = d.dropna(subset=["recovery_hours", "peak_excess", "wbt_excess_peak", "duration", "pre_slope"]).copy()
    for outcome, label in [("peak_excess", "F2_peak_sensitivity"), ("recovery_hours", "F2_recovery_sensitivity")]:
        if outcome == "peak_excess":
            f = smf.ols("peak_excess ~ dry * wbt_excess_peak + duration + C(year)", z).fit(cov_type="HC3")
        else:
            f = smf.ols("recovery_hours ~ dry * wbt_excess_peak + peak_excess + duration + pre_slope + source_agreement + C(year)", z).fit(cov_type="HC3")
        term = "dry:wbt_excess_peak"
        ci = f.conf_int().loc[term]
        rows.append({"analysis": label, "n": int(f.nobs), "interaction_coef": float(f.params[term]), "ci_low": float(ci[0]), "ci_high": float(ci[1]), "p_hc3": float(f.pvalues[term])})
    return pd.DataFrame(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    d = _prep()
    # Main F1 and F3 pathway tests, plus prespecified outcome and sample checks.
    rows = []
    rows.append(mediation(d, "peak_excess", label="F1_main_capped", controls_m=["duration", "wbt_peak", "source_agreement"], controls_y=["duration", "wbt_peak", "pre_slope", "source_agreement"], seed=20261130))
    rows.append(mediation(d[d.censored == 0], "peak_excess", label="F1_uncensored", controls_m=["duration", "wbt_peak", "source_agreement"], controls_y=["duration", "wbt_peak", "pre_slope", "source_agreement"], seed=20261131))
    rows.append(mediation(d, "peak_excess", outcome="recovery_alt", label="F1_tolerance10_twohours", controls_m=["duration", "wbt_peak", "source_agreement"], controls_y=["duration", "wbt_peak", "pre_slope", "source_agreement"], seed=20261132))
    # Alternative monotone peak measurement and a cumulative-exposure pathway.
    d["peak_excess_log"] = np.log1p(np.maximum(d["peak_excess"], -0.99))
    rows.append(mediation(d, "peak_excess_log", label="F1_log_peak_measure", controls_m=["duration", "wbt_peak", "source_agreement"], controls_y=["duration", "wbt_peak", "pre_slope", "source_agreement"], seed=20261133))
    rows.append(mediation(d, "duration", label="F3_duration_main", controls_m=["wbt_peak", "source_agreement"], controls_y=["peak_excess", "pre_slope", "source_agreement", "wbt_peak"], seed=20261134))
    rows.append(mediation(d, "cumulative_wbt_excess", label="F3_cumulative_main", controls_m=["wbt_peak", "source_agreement"], controls_y=["peak_excess", "pre_slope", "source_agreement", "wbt_peak"], seed=20261135))
    pd.DataFrame(rows).to_csv(OUT / "mechanism_mediation.csv", index=False)

    # Weather relief moderation, all three windows and an alternative outcome.
    relief_rows = []
    for h in [3, 6, 12]:
        relief_rows.append(moderation(d, "recovery_hours", f"wbt_drop_{h}h", f"B3_NASA_WBT_{h}h", seed=20261200+h))
    # Independent source and alternative recovery are robustness checks, not
    # additional hypotheses.
    relief_rows.append(moderation(d, "recovery_hours", "station_wbt_drop_6h", "B3_GHCNh_WBT_6h", seed=20261220))
    relief_rows.append(moderation(d, "recovery_alt", "wbt_drop_6h", "B3_tolerance10_WBT_6h", seed=20261221))
    pd.DataFrame(relief_rows).to_csv(OUT / "mechanism_relief_moderation.csv", index=False)
    adaptation_interactions(d).to_csv(OUT / "mechanism_adaptation_interactions.csv", index=False)

    meta = {"n_events": int(len(d)), "dry_humid_only": True, "mediation_bootstrap_reps": 1000, "cluster_bootstrap_reps": 500, "relief_bootstrap_reps": 500, "note": "Statistical pathway/moderation evidence; causal mediation is not claimed."}
    (OUT / "mechanism_analysis_manifest.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(meta, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
