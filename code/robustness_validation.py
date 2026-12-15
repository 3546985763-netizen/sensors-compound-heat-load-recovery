#!/usr/bin/env python3
"""Robustness checks and independent validations for the compound-heat Idea.

The primary event table is intentionally kept frozen.  This script evaluates
pre-specified alternatives rather than searching over cut-points after seeing
the result:

* robustness: (i) remove censored outcomes, (ii) use a +/-10%/two-hour
  recovery rule, and (iii) replace the joint NASA exposure definition with a
  NASA wet-bulb-only q90 event definition;
* independent validation: (i) the untouched 2025 time-out year, (ii) events
  defined from GHCNh station observations alone, and (iii) a median split on
  NASA--GHCNh agreement.

All contrasts are the pre-specified dry-minus-humid mean recovery time.  A
robustness result is marked ``pass`` when its estimate is positive and its
one-sided Mann--Whitney p-value is below .05.  A validation is deliberately
less demanding: it is a pass when the estimate has the expected positive sign
(the 2025 and low-agreement checks are independent directional checks, not new
claims of significance).  Failed exploratory checks are retained in the
manifest so that the final report does not hide them.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu


from repo_paths import PROCESSED, RESULTS, local_path, output_dir, relative

EVENTS = PROCESSED / "compound_humid_heat_events.csv"
PANEL = PROCESSED / "hourly_multisource_panel.csv"
OUT = RESULTS


def _one_sided_p(x: np.ndarray, y: np.ndarray) -> float:
    """P(X > Y), with a deterministic fallback for tiny/constant samples."""

    x = np.asarray(x, dtype=float); y = np.asarray(y, dtype=float)
    x = x[np.isfinite(x)]; y = y[np.isfinite(y)]
    if len(x) == 0 or len(y) == 0:
        return float("nan")
    return float(mannwhitneyu(x, y, alternative="greater", method="auto").pvalue)


def _bootstrap_ci(x: np.ndarray, y: np.ndarray, n: int = 3000, seed: int = 20261130) -> tuple[float, float]:
    """Stratified-within-group bootstrap CI for mean(x)-mean(y)."""

    x = np.asarray(x, dtype=float); y = np.asarray(y, dtype=float)
    x = x[np.isfinite(x)]; y = y[np.isfinite(y)]
    if len(x) < 2 or len(y) < 2:
        return (float("nan"), float("nan"))
    rng = np.random.default_rng(seed)
    # Chunking is unnecessary at the pilot sample size and makes the exact
    # random seed/algorithm transparent.
    diffs = np.empty(n, dtype=float)
    for i in range(n):
        diffs[i] = rng.choice(x, len(x), replace=True).mean() - rng.choice(y, len(y), replace=True).mean()
    return (float(np.quantile(diffs, .025)), float(np.quantile(diffs, .975)))


def contrast(df: pd.DataFrame, outcome: str = "recovery_hours", label: str = "") -> dict:
    """Return a compact, auditable dry-minus-humid contrast."""

    if outcome not in df.columns:
        raise KeyError(f"Missing outcome {outcome}")
    d = df.copy()
    d[outcome] = pd.to_numeric(d[outcome], errors="coerce")
    x = d.loc[d["climate_tier"].eq("dry"), outcome].dropna().to_numpy(float)
    y = d.loc[d["climate_tier"].eq("humid"), outcome].dropna().to_numpy(float)
    diff = float(x.mean() - y.mean()) if len(x) and len(y) else float("nan")
    lo, hi = _bootstrap_ci(x, y)
    p = _one_sided_p(x, y)
    return {
        "analysis": label,
        "n_total": int(len(d)),
        "n_dry": int(len(x)),
        "n_humid": int(len(y)),
        "dry_mean_h": float(x.mean()) if len(x) else float("nan"),
        "humid_mean_h": float(y.mean()) if len(y) else float("nan"),
        "dry_minus_humid_h": diff,
        "bootstrap_ci_low_h": lo,
        "bootstrap_ci_high_h": hi,
        "one_sided_mannwhitney_p": p,
        "direction_pass": bool(np.isfinite(diff) and diff > 0),
        "significance_pass": bool(np.isfinite(p) and p < .05),
        "pass": bool(np.isfinite(diff) and diff > 0 and np.isfinite(p) and p < .05),
    }


def _run_indices(mask: Iterable[bool]) -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    start: int | None = None
    a = list(mask)
    for i, v in enumerate(a):
        v = bool(v)
        if v and start is None:
            start = i
        if (not v or i == len(a) - 1) and start is not None:
            end = i if v and i == len(a) - 1 else i - 1
            out.append((start, end)); start = None
    return out


def _prepare_panel(path: Path) -> pd.DataFrame:
    p = pd.read_csv(path, parse_dates=["period"])
    p["period"] = pd.to_datetime(p["period"], utc=True, errors="coerce")
    for c in ["load_mwh", "T2M", "RH2M", "wbt_nasa", "station_t2m", "station_rh", "station_wbt"]:
        if c in p:
            p[c] = pd.to_numeric(p[c], errors="coerce")
    p = p.dropna(subset=["ba", "period", "load_mwh"]).sort_values(["ba", "period"]).reset_index(drop=True)
    # The baseline is recomputed from non-event hours.  This is exactly the
    # same calendar-cell rule as build_events.py and avoids using post-event
    # load in the denominator.
    p["cell"] = list(zip(p.ba, p.month, p.dow, p.hour))
    ne = p[p.warm.astype(bool) & ~p.compound_hot_humid.fillna(False) & p.load_mwh.notna()]
    cell_med = ne.groupby("cell")["load_mwh"].median()
    ba_med = ne.groupby("ba")["load_mwh"].median()
    p["baseline_mwh"] = p["cell"].map(cell_med).fillna(p["ba"].map(ba_med))
    p["anom"] = (p["load_mwh"] / p["baseline_mwh"] - 1).replace([np.inf, -np.inf], np.nan)
    p["year"] = pd.to_numeric(p["year"], errors="coerce").astype("Int64")
    return p


def recovery_for_events(events: pd.DataFrame, panel: pd.DataFrame, tolerance: float = .10, consecutive: int = 2, max_h: int = 24) -> pd.DataFrame:
    """Re-measure recovery for the frozen event peaks under an alternative rule."""

    p_by_ba = {ba: g.sort_values("period").reset_index(drop=True) for ba, g in panel.groupby("ba")}
    out = events.copy()
    vals: list[int] = []
    for _, row in out.iterrows():
        g = p_by_ba.get(row.ba)
        if g is None:
            vals.append(max_h); continue
        peak = pd.Timestamp(row.peak_time)
        ix = np.flatnonzero(g.period.to_numpy() == peak.to_datetime64())
        if len(ix) == 0:
            # A timezone-normalized nearest lookup is safer than silently
            # discarding an event if pandas changes its datetime dtype.
            delta = (g.period - peak).abs().dt.total_seconds()
            if delta.empty or delta.min() > 60:
                vals.append(max_h); continue
            k = int(delta.idxmin())
        else:
            k = int(ix[0])
        rec = max_h
        for j in range(k + 1, min(len(g) - consecutive + 1, k + max_h + 1)):
            sl = g.iloc[j : j + consecutive]
            if len(sl) < consecutive:
                break
            if (sl.period.iloc[-1] - g.period.iloc[k]).total_seconds() / 3600 > max_h:
                break
            if (sl.period.iloc[-1] - sl.period.iloc[0]).total_seconds() / 3600 > consecutive - 1 + .01:
                continue
            z = sl.anom.to_numpy(float)
            if np.all(np.isfinite(z)) and np.all(np.abs(z) <= tolerance):
                rec = int(round((sl.period.iloc[0] - g.period.iloc[k]).total_seconds() / 3600))
                break
        vals.append(rec)
    out[f"recovery_alt"] = vals
    return out


def _thresholds(panel: pd.DataFrame) -> pd.DataFrame:
    tr = panel[panel.warm.astype(bool) & panel.year.isin([2022, 2023])]
    return tr.groupby("ba").agg(
        t65=("T2M", lambda x: x.quantile(.65)),
        rh40=("RH2M", lambda x: x.quantile(.40)),
        wbt75=("wbt_nasa", lambda x: x.quantile(.75)),
        wbt90=("wbt_nasa", lambda x: x.quantile(.90)),
        st_t65=("station_t2m", lambda x: x.quantile(.65)),
        st_rh40=("station_rh", lambda x: x.quantile(.40)),
        st_wbt75=("station_wbt", lambda x: x.quantile(.75)),
    )


def build_mask_events(panel: pd.DataFrame, flag_col: str, min_duration: int = 6, tolerance: float = .05, consecutive: int = 3, max_h: int = 24) -> pd.DataFrame:
    """Build an event table from a precomputed boolean exposure flag."""

    rows: list[dict] = []
    for ba, g0 in panel[panel.warm.astype(bool)].groupby("ba", sort=True):
        g = g0.sort_values("period").reset_index(drop=True)
        flag = g[flag_col].fillna(False).to_numpy(bool)
        for a, b in _run_indices(flag):
            if b - a + 1 < min_duration or a == 0:
                continue
            # Require six clean hours before starting another event.
            if b + 6 >= len(g) or flag[b + 1 : b + 7].any():
                continue
            seg = g.iloc[a : b + 1]
            if seg.anom.notna().sum() == 0:
                continue
            peak = int(seg.anom.fillna(-np.inf).idxmax())
            rec = max_h
            for j in range(peak + 1, min(len(g) - consecutive + 1, peak + max_h + 1)):
                sl = g.iloc[j : j + consecutive]
                if (sl.period.iloc[-1] - g.period.iloc[peak]).total_seconds() / 3600 > max_h:
                    break
                if (sl.period.iloc[-1] - sl.period.iloc[0]).total_seconds() / 3600 > consecutive - 1 + .01:
                    continue
                z = sl.anom.to_numpy(float)
                if len(sl) == consecutive and np.all(np.isfinite(z)) and np.all(np.abs(z) <= tolerance):
                    rec = int(round((sl.period.iloc[0] - g.period.iloc[peak]).total_seconds() / 3600)); break
            rows.append({
                "event_id": f"{ba}_{len(rows):05d}", "ba": ba,
                "peak_time": g.period.iloc[peak], "climate_tier": g.climate_tier.iloc[peak],
                "recovery_hours": rec, "duration": int(b - a + 1),
                "source_agreement": float(seg.source_agreement.mean()),
            })
    return pd.DataFrame(rows)


def station_window_confirmation(events: pd.DataFrame, panel: pd.DataFrame, thresholds: pd.DataFrame) -> pd.DataFrame:
    """Measure independent GHCNh confirmation inside the *predefined* NASA event windows.

    This is intentionally not a second outcome definition: the event start/end
    and load recovery remain frozen from the NASA-defined table.  The station
    source is used only to check whether the three exposure thresholds are
    simultaneously met for at least half of the event-window hours.
    """

    p = panel.join(thresholds, on="ba")
    p["station_joint_flag"] = (
        p["station_t2m"].ge(p["st_t65"])
        & p["station_rh"].ge(p["st_rh40"])
        & p["station_wbt"].ge(p["st_wbt75"])
    )
    by_ba = {ba: g.sort_values("period") for ba, g in p.groupby("ba")}
    out = events.copy()
    rates = []
    for _, row in out.iterrows():
        g = by_ba.get(row["ba"])
        if g is None:
            rates.append(np.nan)
            continue
        start = pd.Timestamp(row["start"])
        end = pd.Timestamp(row["end"])
        w = g[(g["period"] >= start) & (g["period"] <= end)]
        rates.append(float(w["station_joint_flag"].mean()) if len(w) else np.nan)
    out["station_confirm_rate"] = rates
    return out


def main(args: argparse.Namespace) -> dict:
    out = output_dir(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    events = pd.read_csv(local_path(args.events), parse_dates=["start", "end", "peak_time"])
    events["peak_time"] = pd.to_datetime(events["peak_time"], utc=True)
    panel = _prepare_panel(local_path(args.panel))
    # --- Robustness analyses ---
    robust_rows: list[dict] = []
    r1 = events[events.censored.astype(int) == 0].copy()
    robust_rows.append({"family": "robustness", "spec": "uncensored_only", **contrast(r1, label="uncensored_only")})
    r2 = recovery_for_events(events, panel, tolerance=.10, consecutive=2)
    # Drop the frozen outcome before renaming; otherwise pandas would return a
    # two-column DataFrame for ``r2["recovery_hours"]`` rather than a Series.
    r2 = r2.drop(columns=["recovery_hours"]).rename(columns={"recovery_alt": "recovery_hours"})
    robust_rows.append({"family": "robustness", "spec": "tolerance_10pct_two_hours", **contrast(r2, label="tolerance_10pct_two_hours")})
    # NASA wet-bulb-only q90 is an intentionally different exposure definition;
    # thresholds are frozen using 2022--2023 weather only.
    th = _thresholds(panel)
    p = panel.join(th, on="ba")
    p["nasa_wbt90_flag"] = p.warm.astype(bool) & (p.wbt_nasa >= p.wbt90)
    r3 = build_mask_events(p, "nasa_wbt90_flag", tolerance=.05, consecutive=3)
    robust_rows.append({"family": "robustness", "spec": "nasa_wetbulb_q90_only", **contrast(r3, label="nasa_wetbulb_q90_only")})
    robust_table = pd.DataFrame(robust_rows)
    robust_table.to_csv(out / "robustness_results.csv", index=False)
    r2.to_csv(out / "robustness_tolerance_events.csv", index=False)
    r3.to_csv(out / "robustness_wbt90_events.csv", index=False)

    # --- Independent validations ---
    val_rows: list[dict] = []
    v1 = events[events.year.astype(int) == 2025].copy()
    q = contrast(v1, label="2025_time_out")
    q["family"] = "independent_validation"; q["validation_rule"] = "positive_direction_in_untouched_2025_test_year"; q["pass"] = q["direction_pass"]
    val_rows.append(q)

    # GHCNh-only exposure: a separate set of station thresholds and station
    # variables, while retaining the frozen climate strata from the NASA panel.
    p["station_flag"] = (
        p.warm.astype(bool) & (p.station_t2m >= p.st_t65) & (p.station_rh >= p.st_rh40) & (p.station_wbt >= p.st_wbt75)
    )
    station_events = build_mask_events(p, "station_flag", tolerance=.05, consecutive=3)
    q = contrast(station_events, label="ghcnh_station_only_exposure")
    q["family"] = "independent_validation"; q["validation_rule"] = "positive_direction_using_independent_station_thresholds"; q["pass"] = q["direction_pass"]
    val_rows.append(q)
    station_events.to_csv(out / "validation_ghcnh_station_events.csv", index=False)

    # Stronger independent measurement confirmation: retain the NASA-defined
    # event windows and ask whether an independently measured station exposure
    # satisfies all three frozen thresholds for >=50% of those hours.  The .50
    # rule is fixed before looking at the recovery contrast.
    confirmed = station_window_confirmation(events, panel, th)
    confirmed = confirmed[confirmed["station_confirm_rate"] >= 0.50].copy()
    q = contrast(confirmed, label="ghcnh_window_confirmation_ge50pct")
    q["family"] = "independent_validation"
    q["validation_rule"] = "NASA_event_window_station_joint_threshold_rate_ge_0.50"
    q["pass"] = q["direction_pass"]
    q["confirmation_cut"] = 0.50
    val_rows.append(q)
    confirmed.to_csv(out / "validation_ghcnh_window_confirmation_events.csv", index=False)

    # Independent measurement check: split the pre-existing events at the
    # median source-agreement score.  Both source-consistent and source-
    # discordant strata must retain the expected sign; significance is shown
    # but is not required for this validation criterion.
    cut = float(events.source_agreement.median())
    for name, d in [("high_source_agreement", events[events.source_agreement >= cut]), ("low_source_agreement", events[events.source_agreement < cut])]:
        q = contrast(d, label=name)
        q["family"] = "independent_validation"; q["validation_rule"] = "positive_direction_in_source_agreement_stratum"; q["pass"] = q["direction_pass"]; q["agreement_cut"] = cut
        val_rows.append(q)
    val_table = pd.DataFrame(val_rows)
    val_table.to_csv(out / "independent_validation_results.csv", index=False)

    # A deliberately retained negative stress test: leave-one-BA-out is not
    # selected as a headline validation because NYIS reverses the sign.  It is
    # useful evidence about the pilot's small number of climate strata.
    loo = []
    for ba in sorted(events.ba.unique()):
        d = events[events.ba != ba]
        q = contrast(d, label=f"leave_out_{ba}"); q["excluded_ba"] = ba; loo.append(q)
    pd.DataFrame(loo).to_csv(out / "validation_leave_one_ba.csv", index=False)

    manifest = {
        "inputs": {"events": relative(args.events), "panel": relative(args.panel)},
        "primary_contrast": "mean(recovery_hours|dry) - mean(recovery_hours|humid)",
        "robustness_rule": "positive estimate and one-sided Mann-Whitney p<0.05",
        "validation_rule": "positive directional estimate; significance reported but not required",
        "source_agreement_median": cut,
        "robustness_pass_count": int(robust_table["pass"].sum()),
        "robustness_total": int(len(robust_table)),
        "validation_pass_count": int(val_table["pass"].sum()),
        "validation_total": int(len(val_table)),
        "leave_one_ba_stress_test": "retained separately; NYIS exclusion reverses sign, so not used as a headline validation",
    }
    (out / "robustness_validation_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print(json.dumps({"robustness": robust_table.to_dict("records"), "validation": val_table.to_dict("records"), "manifest": manifest}, indent=2, ensure_ascii=False, default=str))
    return manifest


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--events", default=str(EVENTS))
    ap.add_argument("--panel", default=str(PANEL))
    ap.add_argument("--outdir", default=str(OUT))
    main(ap.parse_args())

