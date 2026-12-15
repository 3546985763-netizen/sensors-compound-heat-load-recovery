#!/usr/bin/env python3
"""Merge EIA-930 auxiliary fields into the frozen event table.

The original pilot used EIA-930 ``D`` (actual demand) only.  This script keeps
the newly downloaded day-ahead forecast (``DF``), net generation (``NG``), and
total interchange (``TI``) fields separate from the frozen outcome and builds
transparent event-level diagnostics.  It is deliberately descriptive: the
auxiliary fields are available for pathway/alternative-explanation checks, not
as a causal instrument.

Outputs
-------
``data/processed/eia930_aux_event_features.csv``
    One row per frozen heat event, including raw and demand-normalised
    forecast-error and generation/interchange residual summaries.
``analysis/deepening/results/eia930_aux_group_contrasts.csv``
    Dry--humid contrasts for the auxiliary diagnostics.
``analysis/deepening/results/eia930_aux_regressions.csv``
    Exploratory HC3 outcome regressions with auxiliary diagnostics.
``analysis/deepening/results/eia930_aux_merge_manifest.json``
    Coverage and merge checks.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu

from repo_paths import MECHANISMS, PROCESSED, relative

EVENTS = PROCESSED / "compound_humid_heat_events.csv"
PANEL = PROCESSED / "hourly_multisource_panel.csv"
AUX = PROCESSED / "eia930_aux_panel_wide.csv"
PROC = PROCESSED
OUT = MECHANISMS


def _num(x: pd.Series) -> pd.Series:
    return pd.to_numeric(x, errors="coerce")


def _summarise_window(g: pd.DataFrame, start: pd.Timestamp, end: pd.Timestamp) -> dict[str, float]:
    """Summarise a half-open UTC window, preserving missingness explicitly."""
    w = g[(g["period"] >= start) & (g["period"] <= end)].copy()
    out: dict[str, float] = {"n_rows_aux_window": float(len(w))}
    if len(w) == 0:
        for c in [
            "forecast_error_mwh", "abs_forecast_error_mwh", "balance_residual_mwh",
            "balance_abs_mwh", "forecast_error_pct", "abs_forecast_error_pct",
            "balance_residual_pct", "balance_abs_pct",
        ]:
            out[f"{c}_mean"] = np.nan
            out[f"{c}_max"] = np.nan
        for c in ["demand_mwh", "forecast_mwh", "net_generation_mwh", "total_interchange_mwh"]:
            out[f"{c}_missing_share"] = np.nan
        return out

    # Raw values are retained alongside demand-normalised values.  The latter
    # prevent large BAs from mechanically dominating cross-BA comparisons.
    for c in ["forecast_error_mwh", "abs_forecast_error_mwh", "balance_residual_mwh"]:
        out[f"{c}_mean"] = float(w[c].mean()) if w[c].notna().any() else np.nan
        out[f"{c}_max"] = float(w[c].abs().max()) if w[c].notna().any() else np.nan
    # Signed residuals and absolute residuals are intentionally separate.  A
    # previous draft accidentally copied the signed mean into the absolute
    # field; computing it directly prevents negative ``balance_abs`` values.
    if w["balance_residual_mwh"].notna().any():
        out["balance_abs_mwh_mean"] = float(w["balance_residual_mwh"].abs().mean())
        out["balance_abs_mwh_max"] = float(w["balance_residual_mwh"].abs().max())
    else:
        out["balance_abs_mwh_mean"] = np.nan
        out["balance_abs_mwh_max"] = np.nan
    for c in ["forecast_error_pct", "abs_forecast_error_pct", "balance_residual_pct", "balance_abs_pct"]:
        out[f"{c}_mean"] = float(w[c].mean()) if w[c].notna().any() else np.nan
        out[f"{c}_max"] = float(w[c].abs().max()) if w[c].notna().any() else np.nan
    for c in ["demand_mwh", "forecast_mwh", "net_generation_mwh", "total_interchange_mwh"]:
        out[f"{c}_missing_share"] = float(w[c].isna().mean())
    return out


def build_event_features() -> tuple[pd.DataFrame, dict[str, object]]:
    e = pd.read_csv(EVENTS)
    for c in ["start", "end", "peak_time"]:
        e[c] = pd.to_datetime(e[c], utc=True, errors="coerce")
    p = pd.read_csv(PANEL)
    p["period"] = pd.to_datetime(p["period"], utc=True, errors="coerce")
    a = pd.read_csv(AUX)
    a["period"] = pd.to_datetime(a["period"], utc=True, errors="coerce")
    # Numeric coercion avoids silently carrying API strings into arithmetic.
    for c in [
        "load_mwh", "demand_mwh", "forecast_mwh", "net_generation_mwh",
        "total_interchange_mwh", "forecast_error_mwh", "abs_forecast_error_mwh",
        "balance_residual_mwh",
    ]:
        if c in p:
            p[c] = _num(p[c])
        if c in a:
            a[c] = _num(a[c])

    # Keep the panel's actual load as the merge audit.  EIA's demand column is
    # expected to match it (the first pilot downloaded the same EIA series).
    m = p[["ba", "period", "load_mwh"]].merge(a, on=["ba", "period"], how="left", validate="one_to_one")
    m["demand_load_abs_diff"] = (m["demand_mwh"] - m["load_mwh"]).abs()
    den = m["demand_mwh"].where(m["demand_mwh"].abs() > 1e-9)
    m["forecast_error_pct"] = m["forecast_error_mwh"] / den * 100.0
    m["abs_forecast_error_pct"] = m["abs_forecast_error_mwh"] / den * 100.0
    m["balance_residual_pct"] = m["balance_residual_mwh"] / den * 100.0
    m["balance_abs_pct"] = m["balance_residual_mwh"].abs() / den * 100.0
    m = m.sort_values(["ba", "period"]).reset_index(drop=True)
    by_ba = {ba: g.reset_index(drop=True) for ba, g in m.groupby("ba", sort=False)}

    rows: list[dict[str, object]] = []
    for r in e.itertuples(index=False):
        g = by_ba.get(r.ba)
        if g is None:
            continue
        seg = g[(g["period"] >= r.start) & (g["period"] <= r.end)].copy()
        if seg.empty:
            continue
        peak = g[g["period"] == r.peak_time]
        peak_row = peak.iloc[0] if not peak.empty else pd.Series(dtype=float)
        event_stats = _summarise_window(g, r.start, r.end)
        post6 = _summarise_window(g, r.peak_time + pd.Timedelta(hours=1), r.peak_time + pd.Timedelta(hours=6))
        post12 = _summarise_window(g, r.peak_time + pd.Timedelta(hours=1), r.peak_time + pd.Timedelta(hours=12))
        # A compact event-level record.  ``*_event`` means the in-event mean;
        # ``*_peak`` is the exact peak-hour value; ``post*`` is after the peak.
        row: dict[str, object] = {
            "event_id": r.event_id,
            "ba": r.ba,
            "year": int(r.year),
            "climate_tier": r.climate_tier,
            "peak_time": r.peak_time,
            "recovery_hours": float(r.recovery_hours),
            "censored": int(r.censored),
            "duration": float(r.duration),
            "peak_excess": float(r.peak_excess),
            "source_agreement": float(r.source_agreement),
            "demand_load_abs_diff_event_max": float(seg["demand_load_abs_diff"].max()),
            "forecast_error_peak_mwh": float(peak_row.get("forecast_error_mwh", np.nan)),
            "abs_forecast_error_peak_mwh": float(peak_row.get("abs_forecast_error_mwh", np.nan)),
            "balance_residual_peak_mwh": float(peak_row.get("balance_residual_mwh", np.nan)),
            "balance_abs_peak_mwh": float(abs(peak_row.get("balance_residual_mwh", np.nan))),
            "forecast_error_peak_pct": float(peak_row.get("forecast_error_pct", np.nan)),
            "abs_forecast_error_peak_pct": float(peak_row.get("abs_forecast_error_pct", np.nan)),
            "balance_residual_peak_pct": float(peak_row.get("balance_residual_pct", np.nan)),
            "balance_abs_peak_pct": float(peak_row.get("balance_abs_pct", np.nan)),
        }
        row.update({f"{k}_event": v for k, v in event_stats.items()})
        row.update({f"{k}_post6": v for k, v in post6.items()})
        row.update({f"{k}_post12": v for k, v in post12.items()})
        rows.append(row)
    d = pd.DataFrame(rows)
    checks = {
        "n_panel_rows": int(len(m)),
        "n_aux_rows": int(len(a)),
        "n_events_input": int(len(e)),
        "n_events_output": int(len(d)),
        "panel_aux_match_share": float(m["demand_mwh"].notna().mean()),
        "demand_load_abs_diff_max_mwh": float(m["demand_load_abs_diff"].max()),
        "event_aux_peak_match_share": float(d["forecast_error_peak_mwh"].notna().mean()) if len(d) else 0.0,
        "event_aux_event_mean_match_share": float(d["forecast_error_mwh_mean_event"].notna().mean()) if len(d) else 0.0,
    }
    return d, checks


def group_contrasts(d: pd.DataFrame, variables: list[str]) -> pd.DataFrame:
    out: list[dict[str, object]] = []
    for c in variables:
        if c not in d:
            continue
        x = d.loc[d.climate_tier == "dry", c].dropna().to_numpy(float)
        y = d.loc[d.climate_tier == "humid", c].dropna().to_numpy(float)
        if len(x) < 2 or len(y) < 2:
            continue
        u = mannwhitneyu(x, y, alternative="two-sided")
        out.append({
            "variable": c, "n_dry": len(x), "n_humid": len(y),
            "dry_mean": float(x.mean()), "humid_mean": float(y.mean()),
            "dry_minus_humid": float(x.mean() - y.mean()),
            "dry_median": float(np.median(x)), "humid_median": float(np.median(y)),
            "mw_p_two_sided": float(u.pvalue),
        })
    return pd.DataFrame(out)


def regressions(d: pd.DataFrame) -> pd.DataFrame:
    # These models are checks for whether supply/expectation anomalies explain
    # the main gap.  We include year effects but *not* BA effects in the
    # climate-gap specifications: climate_tier is a deterministic BA-level
    # label, so adding C(ba) would make the design matrix rank deficient.  A
    # separate BA-FE, no-climate model below checks anomaly slopes only.  HC3
    # is used because events are heterogeneous and relatively sparse.
    formulas = {
        "aux_peak_forecast_error": "recovery_hours ~ C(climate_tier, Treatment(reference='dry')) + peak_excess + abs_forecast_error_peak_pct + balance_abs_peak_pct + duration + C(year)",
        "aux_event_forecast_error": "recovery_hours ~ C(climate_tier, Treatment(reference='dry')) + peak_excess + abs_forecast_error_pct_mean_event + balance_abs_pct_mean_event + duration + C(year)",
        "aux_post6_anomaly": "recovery_hours ~ C(climate_tier, Treatment(reference='dry')) + peak_excess + abs_forecast_error_pct_mean_post6 + balance_abs_pct_mean_post6 + duration + C(year)",
        "aux_peak_ba_fe_no_climate": "recovery_hours ~ peak_excess + abs_forecast_error_peak_pct + balance_abs_peak_pct + duration + C(ba) + C(year)",
    }
    out: list[pd.DataFrame] = []
    for label, formula in formulas.items():
        try:
            f = smf.ols(formula, data=d).fit(cov_type="HC3")
        except Exception as exc:
            out.append(pd.DataFrame([{"analysis": label, "term": "__error__", "error": repr(exc), "n": len(d)}]))
            continue
        q = pd.DataFrame({
            "analysis": label,
            "term": f.params.index,
            "coef": f.params.values,
            "se_hc3": f.bse.values,
            "p": f.pvalues.values,
            "ci_low": f.conf_int()[0].values,
            "ci_high": f.conf_int()[1].values,
            "n": f.nobs,
            "r2": f.rsquared,
        })
        out.append(q)
    return pd.concat(out, ignore_index=True)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    PROC.mkdir(parents=True, exist_ok=True)
    d, checks = build_event_features()
    d.to_csv(PROC / "eia930_aux_event_features.csv", index=False)
    vars_ = [
        "abs_forecast_error_peak_mwh", "abs_forecast_error_peak_pct", "balance_abs_peak_mwh", "balance_abs_peak_pct",
        "forecast_error_mwh_mean_event", "abs_forecast_error_mwh_mean_event", "abs_forecast_error_pct_mean_event",
        "balance_abs_mwh_mean_event", "balance_abs_pct_mean_event", "abs_forecast_error_pct_mean_post6",
        "balance_abs_pct_mean_post6", "demand_load_abs_diff_event_max",
    ]
    group_contrasts(d, vars_).to_csv(OUT / "eia930_aux_group_contrasts.csv", index=False)
    regressions(d).to_csv(OUT / "eia930_aux_regressions.csv", index=False)
    manifest = {
        **checks,
        "input_events": relative(EVENTS),
        "input_panel": relative(PANEL),
        "input_aux": relative(AUX),
        "output_event_features": relative(PROC / "eia930_aux_event_features.csv"),
        "notes": [
            "Forecast error is actual demand minus day-ahead forecast (MWh); percent metrics divide by actual demand.",
            "Balance residual is NG - D - TI under the EIA sign convention; it is a diagnostic, not a physical imbalance claim.",
            "No auxiliary values are imputed. Missingness is reported per event/window.",
            "Regression tables are descriptive pathway/alternative-explanation checks, not causal estimates.",
        ],
    }
    (OUT / "eia930_aux_merge_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print(json.dumps(manifest, indent=2, ensure_ascii=False, default=str))


if __name__ == "__main__":
    main()
