#!/usr/bin/env python3
"""Reproducible robustness and falsification checks for the deepening study.

This script is intentionally separate from the exploratory feature builder.
It freezes the dry-versus-humid event sample, records the exact interaction
specifications used for F2/B4, and implements interval-based checks for the
unsupported F3 cumulative-exposure path and the B3 weather-relief path.

The estimands are descriptive pathway/moderation estimands.  No result here is
interpreted as a causal intervention effect because climate tier is a BA-level
exposure and the pilot lacks complete outage/dispatch controls.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
import patsy
import statsmodels.formula.api as smf
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

from repo_paths import COMMON, MECHANISMS, PROCESSED, RESULTS

EVENT_FEATURES = MECHANISMS / "mechanism_event_features.csv"
EVENTS = PROCESSED / "compound_humid_heat_events.csv"
PANEL = PROCESSED / "hourly_multisource_panel.csv"
BASELINE = COMMON / "climate_baseline_2001_2021_summary.csv"
TOLERANCE = RESULTS / "robustness_tolerance_events.csv"
OUT = MECHANISMS

# The RQ1 raw gap is fixed before any mechanism variables are used.  A quarter
# of this gap is the pre-specified “meaningful mitigation” bound for B3.
RAW_RQ1_GAP_H = 3.5618178
MEANINGFUL_RELIEF_H = 0.25 * RAW_RQ1_GAP_H


def load_events() -> pd.DataFrame:
    d = pd.read_csv(EVENT_FEATURES)
    if TOLERANCE.exists():
        t = pd.read_csv(TOLERANCE, usecols=["event_id", "recovery_hours"])
        t = t.rename(columns={"recovery_hours": "recovery_alt"})
        d = d.merge(t, on="event_id", how="left", validate="one_to_one")
    b = pd.read_csv(BASELINE, usecols=["ba", "baseline_wbt_mean", "baseline_wbt_p90"])
    d = d.merge(b, on="ba", how="left", validate="many_to_one")
    d["dry"] = (d["climate_tier"] == "dry").astype(int)
    d = d[d["climate_tier"].isin(["dry", "humid"])].copy()
    d["year"] = d["year"].astype(int)
    return d


def _fit(formula: str, d: pd.DataFrame):
    return smf.ols(formula, data=d).fit(cov_type="HC3")


def _interaction_row(fit, term: str, label: str, n: int, **extra: object) -> dict[str, object]:
    ci = fit.conf_int().loc[term]
    return {
        "analysis": label,
        "term": term,
        "n": int(n),
        "coef": float(fit.params[term]),
        "ci_low": float(ci.iloc[0]),
        "ci_high": float(ci.iloc[1]),
        "p_hc3": float(fit.pvalues[term]),
        **extra,
    }


def station_peak_excess() -> pd.DataFrame:
    """Build an independent GHCNh peak WBT-excess measure.

    The station value is taken at the frozen NASA-defined load peak, and the
    pre-existing BA-specific NASA q75 threshold is retained.  This avoids
    redefining event timing from the station source while testing measurement
    robustness of the intensity interaction.
    """

    e = pd.read_csv(EVENTS)
    for c in ["start", "end", "peak_time"]:
        e[c] = pd.to_datetime(e[c], utc=True, errors="coerce")
    p = pd.read_csv(PANEL)
    p["period"] = pd.to_datetime(p["period"], utc=True, errors="coerce")
    p["station_wbt"] = pd.to_numeric(p["station_wbt"], errors="coerce")
    rows: list[dict[str, object]] = []
    for r in e.itertuples(index=False):
        g = p[(p["ba"] == r.ba) & (p["period"] == r.peak_time)]
        value = float(g["station_wbt"].iloc[0]) if len(g) and pd.notna(g["station_wbt"].iloc[0]) else np.nan
        rows.append({"event_id": r.event_id, "station_wbt_excess_peak": value - float(r.threshold_wbt_q75) if np.isfinite(value) else np.nan})
    return pd.DataFrame(rows)


def f2_interactions(d: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Main climate-sensitivity interaction and measurement/leave-BA checks."""

    rows: list[dict[str, object]] = []
    z = d.dropna(subset=["recovery_hours", "wbt_excess_peak", "peak_excess", "duration", "pre_slope", "source_agreement", "year"]).copy()
    f = _fit(
        "recovery_hours ~ dry * wbt_excess_peak + peak_excess + duration + pre_slope + source_agreement + C(year)",
        z,
    )
    rows.append(_interaction_row(f, "dry:wbt_excess_peak", "F2_recovery_main", len(z)))
    f = _fit("peak_excess ~ dry * wbt_excess_peak + duration + C(year)", z)
    rows.append(_interaction_row(f, "dry:wbt_excess_peak", "F2_peak_path", len(z)))

    # A continuous 2001--2021 background is a direct alternative to the
    # two-tier label.  Standardisation makes the two background definitions
    # comparable; the negative sign means lower-background BAs are more
    # sensitive to the same event intensity.
    for bg in ["baseline_wbt_mean", "baseline_wbt_p90"]:
        zz = d.dropna(subset=["recovery_hours", bg, "wbt_excess_peak", "peak_excess", "duration", "pre_slope", "source_agreement", "year"]).copy()
        for c in [bg, "wbt_excess_peak"]:
            zz[c] = (zz[c] - zz[c].mean()) / zz[c].std(ddof=1)
        f = _fit(
            f"recovery_hours ~ {bg} * wbt_excess_peak + peak_excess + duration + pre_slope + source_agreement + C(year)",
            zz,
        )
        rows.append(_interaction_row(f, f"{bg}:wbt_excess_peak", f"F2_{bg}_standardized", len(zz)))

    # Independent station exposure at the same frozen load peak.
    st = station_peak_excess()
    zz = d.merge(st, on="event_id", how="left", validate="one_to_one")
    zz = zz.dropna(subset=["recovery_hours", "station_wbt_excess_peak", "peak_excess", "duration", "pre_slope", "source_agreement", "year"])
    f = _fit(
        "recovery_hours ~ dry * station_wbt_excess_peak + peak_excess + duration + pre_slope + source_agreement + C(year)",
        zz,
    )
    rows.append(_interaction_row(f, "dry:station_wbt_excess_peak", "F2_GHCNh_station_peak", len(zz)))

    # Leave-one-BA pressure test.  It is reported as a sign/precision check,
    # not as six independent confirmatory tests.
    loo_rows: list[dict[str, object]] = []
    for ba in sorted(z["ba"].unique()):
        q = z[z["ba"] != ba].copy()
        if q["dry"].nunique() < 2:
            continue
        f = _fit(
            "recovery_hours ~ dry * wbt_excess_peak + peak_excess + duration + pre_slope + source_agreement + C(year)",
            q,
        )
        loo_rows.append(_interaction_row(f, "dry:wbt_excess_peak", f"F2_leave_out_{ba}", len(q), omitted_ba=ba))

    # Holm correction is applied to the pre-specified F2 interaction family;
    # leave-one-BA rows are diagnostic stability checks and are not added to
    # the multiplicity family.
    core = pd.DataFrame(rows)
    reject, p_adj, _, _ = multipletests(core["p_hc3"].to_numpy(float), method="holm")
    core["p_holm_family"] = p_adj
    core["holm_reject_05"] = reject
    return core, pd.DataFrame(loo_rows)


def f2_pre_stress(d: pd.DataFrame) -> pd.DataFrame:
    """Active precision/equivalence check for the initial pre-event proxy.

    A quarter of the pooled standard deviation is fixed as a meaningful
    between-climate difference.  Wide intervals are retained as uncertainty,
    never relabelled as a refutation.
    """
    rows = []
    for variable in ["pre_slope", "pre_volatility"]:
        z = d.dropna(subset=[variable, "duration", "peak_excess", "source_agreement", "year"]).copy()
        f = _fit(f"{variable} ~ dry + duration + peak_excess + source_agreement + C(year)", z)
        ci = f.conf_int().loc["dry"]
        bound = 0.25 * float(z[variable].std(ddof=1))
        rows.append({
            "variable": variable,
            "n": int(len(z)),
            "adjusted_dry_minus_humid": float(f.params["dry"]),
            "ci_low": float(ci.iloc[0]),
            "ci_high": float(ci.iloc[1]),
            "p_hc3": float(f.pvalues["dry"]),
            "pooled_sd": float(z[variable].std(ddof=1)),
            "meaningful_bound_25pct_sd": bound,
            "equivalence_within_bound": bool(ci.iloc[0] > -bound and ci.iloc[1] < bound),
            "status": "未获支持且精度不足" if not (ci.iloc[0] > -bound and ci.iloc[1] < bound) else "有意义差异被排除",
        })
    return pd.DataFrame(rows)


def _design(d: pd.DataFrame, cols: list[str]) -> np.ndarray:
    """Numeric design matrix with an intercept and fixed year indicators."""
    x = d[cols].astype(float).to_numpy()
    return np.column_stack([np.ones(len(d)), x])


def _path(d: pd.DataFrame, mediator: str, outcome: str, cm: list[str], cy: list[str]) -> float:
    years = ["year_2023", "year_2024", "year_2025"]
    z = d.copy()
    for y in [2023, 2024, 2025]:
        z[f"year_{y}"] = (z["year"] == y).astype(float)
    xm = _design(z, ["dry"] + cm + years)
    xy = _design(z, ["dry", mediator] + cy + years)
    a = np.linalg.lstsq(xm, z[mediator].to_numpy(float), rcond=None)[0][1]
    by = np.linalg.lstsq(xy, z[outcome].to_numpy(float), rcond=None)[0]
    return float(a * by[2])


def _resample(d: pd.DataFrame, rng: np.random.Generator, cluster: bool = False) -> pd.DataFrame:
    if not cluster:
        return d.iloc[rng.integers(0, len(d), len(d))].reset_index(drop=True)
    parts = []
    for _, g in d.groupby("ba", sort=True):
        parts.append(g.iloc[rng.integers(0, len(g), len(g))])
    return pd.concat(parts, ignore_index=True)


def mediation_bootstrap(d: pd.DataFrame, mediator: str, outcome: str, label: str, cm: list[str], cy: list[str], reps: int = 3000, cluster_reps: int = 1000, seed: int = 20261130) -> dict[str, object]:
    z = d.dropna(subset=["dry", mediator, outcome] + cm + cy + ["year", "ba"]).copy()
    base = _path(z, mediator, outcome, cm, cy)
    rng = np.random.default_rng(seed)
    vals = np.empty(reps)
    for i in range(reps):
        vals[i] = _path(_resample(z, rng), mediator, outcome, cm, cy)
    cvals = np.empty(cluster_reps)
    for i in range(cluster_reps):
        cvals[i] = _path(_resample(z, rng, True), mediator, outcome, cm, cy)
    lo, hi = np.quantile(vals, [.025, .975])
    clo, chi = np.quantile(cvals, [.025, .975])
    return {
        "analysis": label,
        "mediator": mediator,
        "outcome": outcome,
        "n": int(len(z)),
        "indirect": float(base),
        "event_boot_ci_low": float(lo),
        "event_boot_ci_high": float(hi),
        "cluster_boot_ci_low": float(clo),
        "cluster_boot_ci_high": float(chi),
        "event_boot_reps": int(reps),
        "cluster_boot_reps": int(cluster_reps),
        "ci_excludes_zero": bool(lo > 0 or hi < 0),
        "ci_excludes_meaningful_1h": bool(lo > 1.0 or hi < -1.0),
    }


def f1_f3_mediation(d: pd.DataFrame) -> pd.DataFrame:
    cm_f1 = ["duration", "wbt_peak", "source_agreement"]
    cy_f1 = ["duration", "wbt_peak", "pre_slope", "source_agreement"]
    cm_f3 = ["wbt_peak", "source_agreement"]
    cy_f3 = ["peak_excess", "pre_slope", "source_agreement", "wbt_peak"]
    unc = d[d["censored"] == 0].copy()
    rows = [
        mediation_bootstrap(d, "peak_excess", "recovery_hours", "F1_main_capped", cm_f1, cy_f1, seed=20261130),
        mediation_bootstrap(d, "peak_excess", "recovery_alt", "F1_tolerance10_twohours", cm_f1, cy_f1, seed=20261131),
        mediation_bootstrap(unc, "peak_excess", "recovery_hours", "F1_uncensored", cm_f1, cy_f1, seed=20261132),
        mediation_bootstrap(d.assign(peak_excess_log=np.log1p(np.maximum(d["peak_excess"], -0.99))), "peak_excess_log", "recovery_hours", "F1_log_peak_measure", cm_f1, cy_f1, seed=20261133),
        mediation_bootstrap(d, "duration", "recovery_hours", "F3_duration_capped", cm_f3, cy_f3, seed=20261134),
        mediation_bootstrap(d, "duration", "recovery_alt", "F3_duration_tolerance10", cm_f3, cy_f3, seed=20261135),
        mediation_bootstrap(unc, "duration", "recovery_hours", "F3_duration_uncensored", cm_f3, cy_f3, seed=20261136),
        mediation_bootstrap(d, "cumulative_wbt_excess", "recovery_hours", "F3_cumulative_capped", cm_f3, cy_f3, seed=20261137),
        mediation_bootstrap(d, "cumulative_wbt_excess", "recovery_alt", "F3_cumulative_tolerance10", cm_f3, cy_f3, seed=20261138),
    ]
    return pd.DataFrame(rows)


def _moderation_bootstrap(d: pd.DataFrame, intensity: str, outcome: str, label: str, reps: int = 3000, seed: int = 20261140) -> dict[str, object]:
    z = d.dropna(subset=[intensity, outcome, "peak_excess", "duration", "pre_slope", "source_agreement", "year", "dry"]).copy()
    formula = f"{outcome} ~ dry * {intensity} + peak_excess + duration + pre_slope + source_agreement + C(year)"
    fit = _fit(formula, z)
    term = f"dry:{intensity}"
    q25, q75 = z[intensity].quantile([.25, .75])
    # The interaction is the change in dry-minus-humid gap per unit intensity.
    # Positive values mean reducing intensity is protective for the dry gap.
    gap_change = float(fit.params[term] * (q75 - q25))
    # Bootstrap the fixed formula design with NumPy rather than repeatedly
    # invoking Patsy/Statsmodels; this makes the 3,000-replicate audit fast and
    # avoids a hidden change in factor coding across resamples.
    yy, xx = patsy.dmatrices(formula, data=z, return_type="dataframe")
    col = list(xx.columns).index(term)
    yv = np.asarray(yy).ravel()
    xv = np.asarray(xx)
    rng = np.random.default_rng(seed)
    vals = np.empty(reps)
    for i in range(reps):
        idx = rng.integers(0, len(z), len(z))
        coef = np.linalg.lstsq(xv[idx], yv[idx], rcond=None)[0][col]
        vals[i] = float(coef * (z[intensity].iloc[idx].quantile(.75) - z[intensity].iloc[idx].quantile(.25)))
    vals = vals[np.isfinite(vals)]
    lo, hi = np.quantile(vals, [.025, .975])
    row = _interaction_row(fit, term, label, len(z), q25=float(q25), q75=float(q75), gap_change_q25_q75=gap_change,
                           gap_change_boot_ci_low=float(lo), gap_change_boot_ci_high=float(hi), boot_reps=int(len(vals)))
    row["protective_low_intensity"] = bool(lo > 0)
    return row


def b4_intensity_mitigation(d: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for intensity, label in [("wbt_excess_peak", "B4_NASA_peak_intensity"), ("mean_wbt_excess", "B4_NASA_mean_intensity")]:
        rows.append(_moderation_bootstrap(d, intensity, "recovery_hours", label, seed=20261150 + len(rows)))
        rows.append(_moderation_bootstrap(d, intensity, "recovery_alt", label + "_tolerance10", seed=20261160 + len(rows)))
    st = station_peak_excess()
    z = d.merge(st, on="event_id", how="left", validate="one_to_one")
    rows.append(_moderation_bootstrap(z.rename(columns={"station_wbt_excess_peak": "station_intensity"}), "station_intensity", "recovery_hours", "B4_GHCNh_station_intensity", seed=20261170))
    return pd.DataFrame(rows)


def b3_relief_equivalence(d: pd.DataFrame) -> pd.DataFrame:
    """Interval-bound the meaningful weather-relief claim.

    A positive ``gap_shrink`` means the dry-minus-humid gap is smaller at high
    relief than at low relief.  The pre-specified meaningful bound is 0.89 h
    (25% of the frozen RQ1 gap).  NASA windows are the primary measurement;
    GHCNh and tolerance-outcome rows are explicitly retained as precision
    boundaries rather than silently dropped.
    """

    rows = []
    for h in [3, 6, 12]:
        relief = f"wbt_drop_{h}h"
        outcome = "recovery_hours"
        z = d.dropna(subset=[relief, outcome, "peak_excess", "duration", "pre_slope", "source_agreement", "year"]).copy()
        z["relief_c"] = z[relief] - z[relief].median()
        formula = f"{outcome} ~ dry * relief_c + peak_excess + duration + pre_slope + source_agreement + C(year)"
        fit = _fit(formula, z)
        term = "dry:relief_c"
        q25, q75 = z[relief].quantile([.25, .75])
        # Low-to-high relief gap shrink; negative values are opposite to the
        # proposed protective pathway.
        shrink = float(-fit.params[term] * (q75 - q25))
        rng = np.random.default_rng(20261200 + h)
        vals = np.empty(3000)
        yy, xx = patsy.dmatrices(formula, data=z, return_type="dataframe")
        col = list(xx.columns).index(term)
        yv = np.asarray(yy).ravel()
        xv = np.asarray(xx)
        for i in range(len(vals)):
            idx = rng.integers(0, len(z), len(z))
            coef = np.linalg.lstsq(xv[idx], yv[idx], rcond=None)[0][col]
            vals[i] = float(-coef * (z[relief].iloc[idx].quantile(.75) - z[relief].iloc[idx].quantile(.25)))
        vals = vals[np.isfinite(vals)]
        lo, hi = np.quantile(vals, [.025, .975])
        row = _interaction_row(fit, term, f"B3_NASA_{h}h", len(z), relief_window_h=h, gap_shrink_q25_q75=shrink,
                               shrink_boot_ci_low=float(lo), shrink_boot_ci_high=float(hi), meaningful_bound_h=MEANINGFUL_RELIEF_H,
                               boot_reps=int(len(vals)))
        row["excludes_meaningful_25pct_shrink"] = bool(hi < MEANINGFUL_RELIEF_H)
        rows.append(row)

    # Two planned external/measurement checks from the existing moderation
    # table are copied into this machine-readable equivalence table.  They are
    # not re-labelled as refutation when their upper bound is wide.
    existing = OUT / "mechanism_relief_moderation.csv"
    if existing.exists():
        old = pd.read_csv(existing)
        # ``mechanism_relief_fast.py`` uses outcome-prefixed labels; the
        # earlier moderation script used the shorter labels.  Accept both so
        # the audit does not depend on which compatible runner produced the
        # table.
        aliases = {
            "B3_GHCNh_WBT_6h": ["B3_GHCNh_WBT_6h", "recovery_hours_station_wbt_drop_6h"],
            "B3_tolerance10_WBT_6h": ["B3_tolerance10_WBT_6h", "recovery_alt_wbt_drop_6h"],
        }
        for label, names in aliases.items():
            q = old[old["analysis"].isin(names)]
            if q.empty:
                continue
            r = q.iloc[0]
            rows.append({
                "analysis": label,
                "term": "dry:relief",
                "n": int(r["n"]),
                "coef": float(r["interaction_coef"]),
                "ci_low": float(r["interaction_ci_low"]),
                "ci_high": float(r["interaction_ci_high"]),
                "p_hc3": float(r["interaction_p_hc3"]),
                "gap_shrink_q25_q75": float(r.get("gap_shrink_q25_to_q75", r.get("gap_shrink", np.nan))),
                "shrink_boot_ci_low": float(r.get("bootstrap_shrink_ci_low", r.get("bootstrap_ci_low", np.nan))),
                "shrink_boot_ci_high": float(r.get("bootstrap_shrink_ci_high", r.get("bootstrap_ci_high", np.nan))),
                "meaningful_bound_h": MEANINGFUL_RELIEF_H,
                "excludes_meaningful_25pct_shrink": bool(float(r.get("bootstrap_shrink_ci_high", r.get("bootstrap_ci_high", np.nan))) < MEANINGFUL_RELIEF_H),
                "boot_reps": int(r.get("bootstrap_n", r.get("bootstrap_reps", 0))),
            })
    return pd.DataFrame(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    d = load_events()
    f2, f2_loo = f2_interactions(d)
    f2.to_csv(OUT / "f2_interaction_robustness.csv", index=False)
    f2_loo.to_csv(OUT / "f2_leave_one_ba.csv", index=False)
    f2_pre_stress(d).to_csv(OUT / "f2_pre_stress_refutation.csv", index=False)
    f1f3 = f1_f3_mediation(d)
    f1f3.to_csv(OUT / "f1_f3_mediation_robustness.csv", index=False)
    b4 = b4_intensity_mitigation(d)
    b4.to_csv(OUT / "b4_intensity_mitigation.csv", index=False)
    b3 = b3_relief_equivalence(d)
    b3.to_csv(OUT / "b3_relief_equivalence.csv", index=False)
    manifest = {
        "n_dry_humid_events": int(len(d)),
        "raw_rq1_gap_h": RAW_RQ1_GAP_H,
        "meaningful_relief_bound_h": MEANINGFUL_RELIEF_H,
        "bootstrap": {"mediation_event": 3000, "mediation_cluster": 1000, "moderation": 3000, "b3_nasa": 3000},
        "outputs": ["f2_interaction_robustness.csv", "f2_leave_one_ba.csv", "f2_pre_stress_refutation.csv", "f1_f3_mediation_robustness.csv", "b4_intensity_mitigation.csv", "b3_relief_equivalence.csv"],
        "interpretation": "All estimates are descriptive pathway/moderation checks; no causal intervention claim.",
    }
    (OUT / "mechanism_robustness_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(manifest, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
