#!/usr/bin/env python3
"""Construct event-level pathway and relief variables for mechanism tests.

This file is an exploratory data product for the parent deepening analysis. It
does not alter the frozen RQ1 event table.  All variables are deterministic
functions of the existing NASA/GHCNh hourly panel and the event windows.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu, pearsonr, spearmanr

from repo_paths import MECHANISMS, PROCESSED

EVENTS = PROCESSED / "compound_humid_heat_events.csv"
PANEL = PROCESSED / "hourly_multisource_panel.csv"
OUT = MECHANISMS


def _window_stats(g: pd.DataFrame, peak: pd.Timestamp, hours: int) -> dict[str, float]:
    """Post-peak weather relief in a fixed inclusive horizon."""
    w = g[(g["period"] > peak) & (g["period"] <= peak + pd.Timedelta(hours=hours))]
    if len(w) == 0:
        return {f"{c}_{hours}h": np.nan for c in ["wbt_drop", "t_drop", "rh_drop", "wind_change", "precip_sum"]}
    p = g.loc[g["period"] == peak].iloc[0]
    return {
        f"wbt_drop_{hours}h": float(p["wbt_nasa"] - w["wbt_nasa"].mean()),
        f"t_drop_{hours}h": float(p["T2M"] - w["T2M"].mean()),
        f"rh_drop_{hours}h": float(p["RH2M"] - w["RH2M"].mean()),
        f"wind_change_{hours}h": float(w["WS10M"].mean() - p["WS10M"]),
        f"precip_sum_{hours}h": float(w["PRECTOT"].fillna(0).sum()),
    }


def _station_window_stats(g: pd.DataFrame, peak: pd.Timestamp, hours: int) -> dict[str, float]:
    """Same relief measures from the independent GHCNh wet-bulb series."""
    w = g[(g["period"] > peak) & (g["period"] <= peak + pd.Timedelta(hours=hours))]
    p = g.loc[g["period"] == peak]
    key = f"station_wbt_drop_{hours}h"
    if len(w) == 0 or len(p) == 0 or pd.isna(p["station_wbt"].iloc[0]):
        return {key: np.nan}
    return {key: float(p["station_wbt"].iloc[0] - w["station_wbt"].mean())}


def build_mechanism_events() -> pd.DataFrame:
    e = pd.read_csv(EVENTS, parse_dates=["start", "end", "peak_time"])
    e["peak_time"] = pd.to_datetime(e["peak_time"], utc=True)
    p = pd.read_csv(PANEL, parse_dates=["period"])
    p["period"] = pd.to_datetime(p["period"], utc=True)
    for c in ["load_mwh", "T2M", "RH2M", "WS10M", "PRECTOT", "wbt_nasa", "station_wbt", "wbt_q75"]:
        if c in p:
            p[c] = pd.to_numeric(p[c], errors="coerce")
    by_ba = {ba: g.sort_values("period").reset_index(drop=True) for ba, g in p.groupby("ba")}
    rows = []
    for _, r in e.iterrows():
        g = by_ba[r.ba]
        peak = pd.Timestamp(r.peak_time)
        # nearest exact UTC observation; all frozen events have an exact match
        ix = np.flatnonzero(g["period"].eq(peak).to_numpy())
        if len(ix) == 0:
            continue
        k = int(ix[0])
        seg = g[(g.period >= pd.Timestamp(r.start)) & (g.period <= pd.Timestamp(r.end))]
        if len(seg) == 0:
            continue
        wbt_thr = float(r.threshold_wbt_q75)
        rows.append({
            "event_id": r.event_id,
            "ba": r.ba,
            "year": int(r.year),
            "climate_tier": r.climate_tier,
            "climate_wbt_mean": float(r.climate_wbt_mean),
            "peak_time": peak,
            "recovery_hours": float(r.recovery_hours),
            "censored": int(r.censored),
            "duration": float(r.duration),
            "peak_excess": float(r.peak_excess),
            "peak_load_mwh": float(r.peak_load_mwh),
            "wbt_peak": float(r.wbt_peak),
            "wbt_mean": float(r.wbt_mean),
            "wbt_excess_peak": float(r.wbt_peak - wbt_thr),
            "cumulative_wbt_excess": float(np.maximum(seg["wbt_nasa"] - wbt_thr, 0).sum()),
            "mean_wbt_excess": float(np.maximum(seg["wbt_nasa"] - wbt_thr, 0).mean()),
            "pre_slope": float(r.pre_slope),
            "pre_volatility": float(r.pre_volatility),
            "source_agreement": float(r.source_agreement),
            "peak_hour": int(r.peak_hour),
            "event_wind_mean": float(seg["WS10M"].mean()),
            "event_precip_sum": float(seg["PRECTOT"].fillna(0).sum()),
            **_window_stats(g, peak, 3),
            **_window_stats(g, peak, 6),
            **_window_stats(g, peak, 12),
            **_station_window_stats(g, peak, 3),
            **_station_window_stats(g, peak, 6),
            **_station_window_stats(g, peak, 12),
        })
    return pd.DataFrame(rows)


def group_contrasts(d: pd.DataFrame, cols: list[str]) -> pd.DataFrame:
    out = []
    for c in cols:
        a = d.loc[d.climate_tier == "dry", c].dropna().to_numpy(float)
        b = d.loc[d.climate_tier == "humid", c].dropna().to_numpy(float)
        if len(a) < 2 or len(b) < 2:
            continue
        u = mannwhitneyu(a, b, alternative="two-sided")
        out.append({"variable": c, "n_dry": len(a), "n_humid": len(b), "dry_mean": a.mean(), "humid_mean": b.mean(), "dry_minus_humid": a.mean()-b.mean(), "mw_p_two_sided": u.pvalue})
    return pd.DataFrame(out)


def regression_table(d: pd.DataFrame, formula: str, label: str) -> pd.DataFrame:
    fit = smf.ols(formula, data=d).fit(cov_type="HC3")
    return pd.DataFrame({
        "analysis": label,
        "term": fit.params.index,
        "coef": fit.params.values,
        "se_hc3": fit.bse.values,
        "p": fit.pvalues.values,
        "ci_low": fit.conf_int()[0].values,
        "ci_high": fit.conf_int()[1].values,
        "n": fit.nobs,
        "r2": fit.rsquared,
    })


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    d = build_mechanism_events()
    d.to_csv(OUT / "mechanism_event_features.csv", index=False)
    group_contrasts(d, ["peak_excess", "duration", "cumulative_wbt_excess", "mean_wbt_excess", "pre_slope", "pre_volatility", "wbt_drop_3h", "wbt_drop_6h", "wbt_drop_12h", "wind_change_6h", "precip_sum_6h"]).to_csv(OUT / "mechanism_group_contrasts.csv", index=False)

    # Formation-path regressions.  These are pathway evidence, not causal
    # mediation claims, because climate tier is a BA-level exposure.
    regs = []
    regs.append(regression_table(d, "peak_excess ~ C(climate_tier, Treatment(reference='dry')) + duration + peak_hour + C(year)", "F1_peak_amplification"))
    regs.append(regression_table(d, "recovery_hours ~ C(climate_tier, Treatment(reference='dry')) + peak_excess + duration + pre_slope + source_agreement + C(year)", "F1_outcome_path"))
    regs.append(regression_table(d, "recovery_hours ~ C(climate_tier, Treatment(reference='dry')) + cumulative_wbt_excess + duration + peak_excess + pre_slope + C(year)", "F3_cumulative_exposure"))
    regs.append(regression_table(d, "recovery_hours ~ C(climate_tier, Treatment(reference='dry')) + pre_slope + pre_volatility + duration + peak_excess + C(year)", "F2_pre_event_stress"))
    # Relief/moderation models.  Interactions are the direct mitigation test.
    regs.append(regression_table(d, "recovery_hours ~ C(climate_tier, Treatment(reference='dry')) * wbt_drop_6h + peak_excess + duration + pre_slope + C(year)", "B3_wbt_relief"))
    regs.append(regression_table(d, "recovery_hours ~ C(climate_tier, Treatment(reference='dry')) * wind_change_6h + peak_excess + duration + pre_slope + C(year)", "B3_wind_relief"))
    pd.concat(regs, ignore_index=True).to_csv(OUT / "mechanism_regressions.csv", index=False)

    # Correlations for direct relief predictors, separately for uncensored
    # observations to avoid treating a cap as a literal recovery time.
    corr_rows = []
    for sample, z in [("all", d), ("uncensored", d[d.censored == 0])]:
        for x in ["wbt_drop_3h", "wbt_drop_6h", "wbt_drop_12h", "wind_change_6h", "precip_sum_6h", "duration", "peak_excess", "cumulative_wbt_excess"]:
            q = z[[x, "recovery_hours"]].dropna()
            if len(q) < 10:
                continue
            pr = pearsonr(q[x], q.recovery_hours)
            sr = spearmanr(q[x], q.recovery_hours)
            corr_rows.append({"sample": sample, "x": x, "n": len(q), "pearson_r": pr.statistic, "pearson_p": pr.pvalue, "spearman_r": sr.statistic, "spearman_p": sr.pvalue})
    pd.DataFrame(corr_rows).to_csv(OUT / "mechanism_correlations.csv", index=False)

    meta = {"n_events": int(len(d)), "censored_rate": float(d.censored.mean()), "features": [c for c in d.columns if c not in ["event_id", "ba"]], "note": "Event-level pathway/moderation evidence; not causal mediation."}
    (OUT / "mechanism_exploration_manifest.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print(json.dumps(meta, indent=2, ensure_ascii=False, default=str))


if __name__ == "__main__":
    main()
