#!/usr/bin/env python3
"""Build the event-level panel used by the DSAR analysis.

This script only transforms downloaded observations.  It does not impute load or
weather values.  The event definition and the recovery rule are deliberately
kept in code so that the main result and every robustness specification can be
reproduced from the raw EIA, NASA POWER and GHCNh files.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd


from repo_paths import COMMON, PROCESSED, RAW, relative

PANEL_PATH = PROCESSED / "eia_nasa_hourly_panel.csv"
GHCNH_DIR = RAW / "ghcnh"
OUT_DIR = PROCESSED
CLIMATE_BASELINE_PATH = COMMON / "climate_baseline_2001_2021_summary.csv"

STATIONS = {
    "ERCO": "USW00012960",  # Houston Intercontinental
    "PJM": "USW00013743",   # Washington Reagan
    "MISO": "USW00093819",  # Indianapolis
    "CISO": "USW00023174",  # Los Angeles International
    "SWPP": "USW00003947",  # Kansas City International
    "NYIS": "USW00014732",  # LaGuardia
}


def wet_bulb_stull(t_c: pd.Series, rh: pd.Series) -> pd.Series:
    """Stull (2011) approximation, with temperature in Celsius and RH in %."""

    t = pd.to_numeric(t_c, errors="coerce")
    h = pd.to_numeric(rh, errors="coerce").clip(1, 100)
    return (
        t * np.arctan(0.151977 * np.sqrt(h + 8.313659))
        + np.arctan(t + h)
        - np.arctan(h - 1.676331)
        + 0.00391838 * h ** 1.5 * np.arctan(0.023101 * h)
        - 4.686035
    )


def load_station_weather() -> pd.DataFrame:
    """Read the small year-by-year GHCNh parquet objects and hourly aggregate."""

    frames: list[pd.DataFrame] = []
    for ba, station in STATIONS.items():
        for year in range(2022, 2026):
            path = GHCNH_DIR / f"GHCNh_{station}_{year}.parquet"
            if not path.is_file():
                raise FileNotFoundError(f"Missing {relative(path)}. See data/SOURCES.md.")
            d = pd.read_parquet(
                path,
                columns=[
                    "DATE",
                    "temperature",
                    "relative_humidity",
                    "wet_bulb_temperature",
                    "wind_speed",
                    "temperature_Quality_Code",
                    "relative_humidity_Quality_Code",
                    "wet_bulb_temperature_Quality_Code",
                ],
            )
            d["period"] = pd.to_datetime(d["DATE"], utc=True, errors="coerce").dt.floor("h")
            for col in [
                "temperature",
                "relative_humidity",
                "wet_bulb_temperature",
                "wind_speed",
            ]:
                d[col] = pd.to_numeric(d[col], errors="coerce")
            # GHCNh quality codes are retained in the raw files.  Numeric 9 is
            # the usual missing/failed code; keep only ordinary valid codes in
            # the independent measurement used for agreement checks.
            for col in [
                "temperature_Quality_Code",
                "relative_humidity_Quality_Code",
                "wet_bulb_temperature_Quality_Code",
            ]:
                d[col] = pd.to_numeric(d[col], errors="coerce")
            d = d[(d["temperature_Quality_Code"].isna()) | (d["temperature_Quality_Code"] < 9)]
            d = d[(d["relative_humidity_Quality_Code"].isna()) | (d["relative_humidity_Quality_Code"] < 9)]
            d = d[(d["wet_bulb_temperature_Quality_Code"].isna()) | (d["wet_bulb_temperature_Quality_Code"] < 9)]
            d["ba"] = ba
            frames.append(d[["ba", "period", "temperature", "relative_humidity", "wet_bulb_temperature", "wind_speed"]])
    if not frames:
        raise FileNotFoundError("No GHCNh parquet files found")
    out = pd.concat(frames, ignore_index=True)
    # The source contains METAR reports at minute 47/53 as well as synoptic
    # observations.  Median-by-hour prevents duplicate reports from becoming
    # artificial weight in the source-agreement measure.
    out = (
        out.groupby(["ba", "period"], as_index=False)
        .median(numeric_only=True)
        .rename(
            columns={
                "temperature": "station_t2m",
                "relative_humidity": "station_rh",
                "wet_bulb_temperature": "station_wbt",
                "wind_speed": "station_wind",
            }
        )
    )
    return out


def make_panel() -> pd.DataFrame:
    p = pd.read_csv(PANEL_PATH, parse_dates=["period"])
    p["period"] = pd.to_datetime(p["period"], utc=True)
    for c in ["load_mwh", "T2M", "RH2M", "WS10M", "PRECTOT"]:
        p[c] = pd.to_numeric(p[c], errors="coerce")
    p["wbt_nasa"] = wet_bulb_stull(p["T2M"], p["RH2M"])
    station = load_station_weather()
    p = p.merge(station, on=["ba", "period"], how="left", validate="one_to_one")
    p["source_wbt_diff"] = (p["wbt_nasa"] - p["station_wbt"]).abs()
    # Agreement is a measurement reliability weight, not a post-treatment
    # outcome.  A 3C discrepancy receives e^-1 weight.
    p["source_agreement"] = np.exp(-p["source_wbt_diff"] / 3.0)
    p.loc[p["source_wbt_diff"].isna(), "source_agreement"] = 0.5
    p["year"] = p["period"].dt.year
    p["month"] = p["period"].dt.month
    p["hour"] = p["period"].dt.hour
    p["dow"] = p["period"].dt.dayofweek
    p["warm"] = p["month"].between(5, 10)
    return p.sort_values(["ba", "period"]).reset_index(drop=True)


def assign_climate_and_thresholds(p: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Freeze climate strata from the planned 2001--2021 baseline.

    Exposure thresholds are still estimated only from 2022--2023 so the event
    definition is available at the start of the outcome period.  If the
    baseline artifact is absent, the function falls back to the 2022--2023
    warm-season means and records that fallback in the returned table.
    """

    train = p[p["warm"] & p["year"].isin([2022, 2023])]
    if CLIMATE_BASELINE_PATH.exists():
        base = pd.read_csv(CLIMATE_BASELINE_PATH)
        needed = {"ba", "baseline_wbt_mean", "baseline_rh_mean", "baseline_wbt_p90"}
        if needed.issubset(base.columns) and set(p["ba"].dropna().unique()).issubset(set(base["ba"])):
            clim = base.rename(
                columns={
                    "baseline_wbt_mean": "climate_wbt_mean",
                    "baseline_rh_mean": "climate_rh_mean",
                    "baseline_wbt_p90": "climate_wbt_p90",
                }
            )[["ba", "climate_wbt_mean", "climate_rh_mean", "climate_wbt_p90"]]
            clim["climate_reference"] = "NASA_POWER_daily_2001_2021"
        else:
            clim = pd.DataFrame()
    else:
        clim = pd.DataFrame()
    if clim.empty:
        clim = train.groupby("ba", as_index=False).agg(
            climate_wbt_mean=("wbt_nasa", "mean"),
            climate_rh_mean=("RH2M", "mean"),
            climate_wbt_p90=("wbt_nasa", lambda x: x.quantile(0.90)),
        )
        clim["climate_reference"] = "NASA_POWER_hourly_2022_2023_fallback"
    # Tertiles are fixed before looking at 2022--2025 load outcomes.  With six
    # BAs, this yields two BAs in each climate background and avoids arbitrary
    # labels; the preferred reference is the independent 2001--2021 baseline.
    clim = clim.sort_values("climate_wbt_mean").reset_index(drop=True)
    clim["climate_tier"] = ["dry", "dry", "transition", "transition", "humid", "humid"][: len(clim)]
    thresholds = train.groupby("ba", as_index=False).agg(
        # A joint event is intentionally based on a high wet-bulb tail plus
        # warm and moist conditions.  Requiring the 90th percentile of both T
        # and RH would remove humid-heat events in otherwise dry BAs; q65/q40/q75
        # yields a common, interpretable event class across climate backgrounds
        # while retaining enough multi-hour events for out-of-time validation.
        t_q65=("T2M", lambda x: x.quantile(0.65)),
        rh_q40=("RH2M", lambda x: x.quantile(0.40)),
        wbt_q75=("wbt_nasa", lambda x: x.quantile(0.75)),
    )
    p = p.merge(clim[["ba", "climate_wbt_mean", "climate_rh_mean", "climate_tier", "climate_reference"]], on="ba", how="left")
    p = p.merge(thresholds, on="ba", how="left")
    p["compound_hot_humid"] = (
        p["warm"]
        & (p["T2M"] >= p["t_q65"])
        & (p["RH2M"] >= p["rh_q40"])
        & (p["wbt_nasa"] >= p["wbt_q75"])
    )
    return p, clim


def baseline_and_events(p: pd.DataFrame, min_duration: int = 6, tolerance: float = 0.05, consecutive: int = 3) -> pd.DataFrame:
    """Create contiguous compound events and the pre-specified recovery outcome."""

    # Baseline is a non-event, same-BA and same-calendar-cell median.  The
    # calendar cells are defined independently of event outcomes.
    p["cell"] = list(zip(p["ba"], p["month"], p["dow"], p["hour"]))
    non_event = p[p["warm"] & ~p["compound_hot_humid"] & p["load_mwh"].notna()]
    med = non_event.groupby("cell")["load_mwh"].median()
    p["baseline_mwh"] = p["cell"].map(med)
    ba_med = non_event.groupby("ba")["load_mwh"].median()
    p["baseline_mwh"] = p["baseline_mwh"].fillna(p["ba"].map(ba_med))
    p["load_anom_pct"] = p["load_mwh"] / p["baseline_mwh"] - 1.0
    p["load_anom_pct"] = p["load_anom_pct"].replace([np.inf, -np.inf], np.nan)
    p["pre_slope"] = p.groupby("ba")["load_anom_pct"].diff(6) / 6.0
    p["pre_volatility"] = p.groupby("ba")["load_anom_pct"].transform(lambda x: x.rolling(6, min_periods=3).std())

    events: list[dict] = []
    for ba, g in p[p["warm"]].groupby("ba", sort=False):
        g = g.sort_values("period").reset_index()
        flag = g["compound_hot_humid"].fillna(False).to_numpy(bool)
        i = 0
        eid = 0
        while i < len(g):
            if not flag[i]:
                i += 1
                continue
            j = i
            while j + 1 < len(g) and flag[j + 1] and (g.loc[j + 1, "period"] - g.loc[j, "period"]).total_seconds() <= 5400:
                j += 1
            if j - i + 1 >= min_duration:
                # Avoid counting immediately adjacent runs as separate events;
                # a six-hour clear gap is required for a new event.
                if i == 0 or not flag[i - 1]:
                    seg = g.iloc[i : j + 1].copy()
                    peak_rel = seg["load_anom_pct"].fillna(-np.inf).idxmax()
                    peak_pos = int(peak_rel - seg.index[0])
                    peak_row = seg.iloc[peak_pos]
                    peak_time = peak_row["period"]
                    # First subsequent run of `consecutive` observations inside
                    # the tolerance band; cap at 24 hours and retain censoring.
                    recovery = 24
                    censored = 1
                    after = g.iloc[peak_pos + i + 1 :]
                    vals = after["load_anom_pct"].to_numpy()
                    times = after["period"].to_numpy()
                    for k in range(0, max(0, len(vals) - consecutive + 1)):
                        if all(pd.notna(vals[k : k + consecutive])) and np.all(np.abs(vals[k : k + consecutive]) <= tolerance):
                            # Recovery is defined from the load peak even if
                            # the meteorological run is still ongoing; the
                            # estimand is peak-to-baseline time, not time to
                            # weather cessation.  Do not bridge missing or
                            # non-hourly observations, and keep the 24-hour cap.
                            candidate_times = times[k : k + consecutive]
                            if (
                                len(candidate_times) == consecutive
                                and np.all(np.diff(candidate_times) / np.timedelta64(1, "h") <= 1.01)
                                and (candidate_times[-1] - peak_time) / np.timedelta64(1, "h") <= 24
                            ):
                                recovery = int(round((times[k] - peak_time) / np.timedelta64(1, "h")))
                                censored = 0
                                break
                    # Require a clear six-hour gap after the event for clean
                    # event-level independence.
                    clear_after = g.iloc[j + 1 : j + 7]
                    if len(clear_after) < 6 or clear_after["compound_hot_humid"].any():
                        i = j + 1
                        continue
                    eid += 1
                    pre = g.iloc[max(0, i - 6) : i]
                    events.append(
                        {
                            "event_id": f"{ba}_{eid:04d}",
                            "ba": ba,
                            "start": seg["period"].iloc[0],
                            "end": seg["period"].iloc[-1],
                            "year": int(seg["period"].dt.year.iloc[0]),
                            "duration": int(len(seg)),
                            "peak_time": peak_time,
                            "peak_excess": float(seg["load_anom_pct"].max()),
                            "peak_load_mwh": float(peak_row["load_mwh"]),
                            "wbt_mean": float(seg["wbt_nasa"].mean()),
                            "wbt_peak": float(seg["wbt_nasa"].max()),
                            "t_mean": float(seg["T2M"].mean()),
                            "rh_mean": float(seg["RH2M"].mean()),
                            "source_diff_mean": float(seg["source_wbt_diff"].mean()),
                            "source_agreement": float(seg["source_agreement"].mean()),
                            "pre_slope": float(pre["load_anom_pct"].iloc[-1] - pre["load_anom_pct"].iloc[0]) / max(1, len(pre) - 1) if len(pre) >= 2 else 0.0,
                            "pre_volatility": float(pre["load_anom_pct"].std()) if len(pre) >= 2 else 0.0,
                            "peak_hour": int(peak_row["hour"]),
                            "peak_dow": int(peak_row["dow"]),
                            "climate_tier": peak_row["climate_tier"],
                            "climate_wbt_mean": float(peak_row["climate_wbt_mean"]),
                            "recovery_hours": recovery,
                            "censored": censored,
                            "threshold_t_q65": float(peak_row["t_q65"]),
                            "threshold_rh_q40": float(peak_row["rh_q40"]),
                            "threshold_wbt_q75": float(peak_row["wbt_q75"]),
                        }
                    )
            i = j + 1
    return pd.DataFrame(events)


def main() -> None:
    p = make_panel()
    p, climate = assign_climate_and_thresholds(p)
    p.to_csv(OUT_DIR / "hourly_multisource_panel.csv", index=False)
    events = baseline_and_events(p)
    events.to_csv(OUT_DIR / "compound_humid_heat_events.csv", index=False)
    climate.to_csv(OUT_DIR / "climate_strata.csv", index=False)
    summary = {
        "panel_rows": int(len(p)),
        "panel_bas": sorted(p.ba.unique().tolist()),
        "station_match_rate": float(p["station_wbt"].notna().mean()),
        "events": int(len(events)),
        "events_by_ba": events.ba.value_counts().to_dict() if len(events) else {},
        "events_by_year": events.year.value_counts().sort_index().to_dict() if len(events) else {},
        "censored_rate": float(events.censored.mean()) if len(events) else None,
        "climate": climate.to_dict("records"),
    }
    (OUT_DIR / "event_build_manifest.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False, default=str))


if __name__ == "__main__":
    main()
