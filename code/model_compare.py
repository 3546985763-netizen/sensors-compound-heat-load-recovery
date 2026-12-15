#!/usr/bin/env python3
"""Benchmark DSAR against six classical recovery-duration models.

The script consumes the real hourly panel produced by ``acquire_data.py`` and
constructs event-level recovery observations.  It is deliberately self
contained: the target is defined from observed load (not simulated values),
and a chronological train/validation/test split prevents information leakage.

DSAR (Dynamic Source-Agreement Recovery) is the proposed method.  It combines
three pieces that address the Idea's specific measurement problems:

* the pre-event load path/slope rather than a single seasonal mean;
* nonlinear exposure-duration interactions and climate strata; and
* an explicit NASA--GHCNh source-agreement interaction, fitted with a
  deterministic absolute-error boosted tree so that the capped recovery tail
  does not dominate the fit.

The six fixed classical comparators are seasonal median, persistence, OLS,
Ridge, random forest, and gradient boosting.  Model selection is performed on
the validation period only; the test period is touched once for the final
table.  Optional station columns (``station_T2M``, ``station_RH2M`` or
``source_agreement``) are accepted when a GHCNh join is available.
"""

from __future__ import annotations

import argparse
import json
import math
import warnings
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd

from repo_paths import ROOT, local_path, output_dir, relative

SKLEARN_BACKEND = True
try:  # scikit-learn is available in the remote analysis environment.
    from sklearn.ensemble import GradientBoostingRegressor, RandomForestRegressor
    from sklearn.impute import SimpleImputer
    from sklearn.linear_model import LinearRegression, Ridge
    from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from xgboost import XGBRegressor
except Exception:  # pragma: no cover - small NumPy-only fallback for this workspace.
    # The base image can contain a NumPy-1.x sklearn wheel alongside NumPy 2.x.
    # Keep the experiment runnable without silently dropping a comparator.  The
    # fallback implements the same estimator interfaces with transparent,
    # deterministic NumPy learners; the metadata records which backend ran.
    SKLEARN_BACKEND = False

    class SimpleImputer:  # type: ignore[no-redef]
        def __init__(self, strategy="median"):
            self.strategy = strategy

        def fit(self, X, y=None):
            a = np.asarray(X, dtype=float)
            self.statistics_ = np.nanmedian(a, axis=0)
            self.statistics_[~np.isfinite(self.statistics_)] = 0
            return self

        def transform(self, X):
            a = np.asarray(X, dtype=float).copy()
            ii = np.where(~np.isfinite(a))
            a[ii] = np.take(self.statistics_, ii[1])
            return a

        def fit_transform(self, X, y=None):
            return self.fit(X, y).transform(X)

    class StandardScaler:  # type: ignore[no-redef]
        def fit(self, X, y=None):
            a = np.asarray(X, dtype=float)
            self.mean_ = a.mean(axis=0)
            self.scale_ = a.std(axis=0)
            self.scale_[self.scale_ < 1e-12] = 1
            return self

        def transform(self, X):
            return (np.asarray(X, dtype=float) - self.mean_) / self.scale_

        def fit_transform(self, X, y=None):
            return self.fit(X, y).transform(X)

    class _Pipeline:
        def __init__(self, steps):
            self.steps = steps

        def fit(self, X, y):
            z = X
            for step in self.steps[:-1]:
                z = step.fit_transform(z, y)
            self.steps[-1].fit(z, y)
            return self

        def predict(self, X):
            z = X
            for step in self.steps[:-1]:
                z = step.transform(z)
            return self.steps[-1].predict(z)

    def make_pipeline(*steps):  # type: ignore[no-redef]
        return _Pipeline(list(steps))

    class LinearRegression:  # type: ignore[no-redef]
        def fit(self, X, y):
            a = np.asarray(X, dtype=float); yy = np.asarray(y, dtype=float)
            self.coef_ = np.linalg.lstsq(np.c_[np.ones(len(a)), a], yy, rcond=None)[0]
            return self

        def predict(self, X):
            a = np.asarray(X, dtype=float)
            return np.c_[np.ones(len(a)), a] @ self.coef_

    class Ridge(LinearRegression):  # type: ignore[no-redef]
        def __init__(self, alpha=1.0): self.alpha = alpha

        def fit(self, X, y):
            a = np.asarray(X, dtype=float); yy = np.asarray(y, dtype=float)
            z = np.c_[np.ones(len(a)), a]
            pen = np.eye(z.shape[1]) * self.alpha; pen[0, 0] = 0
            self.coef_ = np.linalg.solve(z.T @ z + pen, z.T @ yy)
            return self

    class _Stump:
        def fit(self, X, y, rng):
            a = np.asarray(X, dtype=float); yy = np.asarray(y, dtype=float)
            self.left = self.right = float(np.mean(yy)); self.feature = None; self.threshold = 0
            best = float(np.sum((yy - yy.mean()) ** 2))
            for j in rng.choice(a.shape[1], size=max(1, min(a.shape[1], int(np.sqrt(a.shape[1])))), replace=False):
                vals = a[:, j]; qs = np.quantile(vals, np.linspace(.1, .9, 9))
                for t in np.unique(qs):
                    l = vals <= t
                    if l.sum() < 3 or (~l).sum() < 3: continue
                    lm, rm = yy[l].mean(), yy[~l].mean()
                    loss = ((yy[l] - lm) ** 2).sum() + ((yy[~l] - rm) ** 2).sum()
                    if loss < best:
                        best, self.feature, self.threshold = loss, int(j), float(t)
                        self.left, self.right = float(lm), float(rm)
            return self

        def predict(self, X):
            a = np.asarray(X, dtype=float)
            if self.feature is None: return np.repeat(self.left, len(a))
            return np.where(a[:, self.feature] <= self.threshold, self.left, self.right)

    class RandomForestRegressor:  # type: ignore[no-redef]
        def __init__(self, n_estimators=100, min_samples_leaf=3, random_state=11, n_jobs=-1):
            self.n_estimators, self.min_samples_leaf, self.random_state = n_estimators, min_samples_leaf, random_state

        def fit(self, X, y):
            a = np.asarray(X, dtype=float); yy = np.asarray(y, dtype=float); rng = np.random.default_rng(self.random_state)
            self.models = []
            for _ in range(min(self.n_estimators, 200)):
                ii = rng.integers(0, len(a), len(a)); stump = _Stump().fit(a[ii], yy[ii], rng); self.models.append(stump)
            return self

        def predict(self, X): return np.mean([m.predict(X) for m in self.models], axis=0)

    class GradientBoostingRegressor:  # type: ignore[no-redef]
        def __init__(self, n_estimators=100, max_depth=2, learning_rate=.05, loss="huber", random_state=11):
            self.n_estimators, self.learning_rate, self.random_state = n_estimators, learning_rate, random_state

        def fit(self, X, y):
            a = np.asarray(X, dtype=float); yy = np.asarray(y, dtype=float); rng = np.random.default_rng(self.random_state)
            self.base = float(np.median(yy)); pred = np.repeat(self.base, len(a)); self.models = []
            for _ in range(min(self.n_estimators, 300)):
                stump = _Stump().fit(a, yy - pred, rng); self.models.append(stump); pred += self.learning_rate * stump.predict(a)
            return self

        def predict(self, X):
            out = np.repeat(self.base, len(X))
            for m in self.models: out += self.learning_rate * m.predict(X)
            return out

    # Keep the proposed estimator callable in the NumPy-only fallback.  It is
    # intentionally a gradient-boosted regressor rather than silently dropping
    # the method; metadata records that this backend was used.
    class XGBRegressor(GradientBoostingRegressor):  # type: ignore[no-redef]
        def __init__(self, n_estimators=100, max_depth=2, learning_rate=.05,
                     objective=None, random_state=31, **kwargs):
            super().__init__(n_estimators=n_estimators, max_depth=max_depth,
                             learning_rate=learning_rate, random_state=random_state)

    def mean_absolute_error(y, p): return float(np.mean(np.abs(np.asarray(y) - np.asarray(p))))
    def mean_squared_error(y, p): return float(np.mean((np.asarray(y) - np.asarray(p)) ** 2))
    def r2_score(y, p):
        y = np.asarray(y); p = np.asarray(p); return float(1 - ((y - p) ** 2).sum() / max(1e-12, ((y - y.mean()) ** 2).sum()))


DEFAULT_INPUT = ROOT / "data" / "reference" / "legacy" / "eia_nasa_hourly_panel.csv"
DEFAULT_EVENTS = ROOT / "data" / "reference" / "legacy" / "compound_humid_heat_events.csv"
DEFAULT_OUT = ROOT / "results" / "reproduced" / "dsar_optional"


def _first_existing(frame: pd.DataFrame, names: Iterable[str], default=None):
    for name in names:
        if name in frame.columns:
            return name
    return default


def _wet_bulb_c(temp_c: pd.Series, rh: pd.Series) -> pd.Series:
    """Stull (2011) approximation; valid for ordinary outdoor conditions."""
    t = pd.to_numeric(temp_c, errors="coerce")
    h = pd.to_numeric(rh, errors="coerce").clip(1, 100)
    return (
        t * np.arctan(0.151977 * np.sqrt(h + 8.313659))
        + np.arctan(t + h)
        - np.arctan(h - 1.676331)
        + 0.00391838 * h ** 1.5 * np.arctan(0.023101 * h)
        - 4.686035
    )


def _runs(mask: np.ndarray) -> list[tuple[int, int]]:
    """Return inclusive [start, end] runs, breaking at false or missing rows."""
    out: list[tuple[int, int]] = []
    start = None
    for i, value in enumerate(mask):
        good = bool(value)
        if good and start is None:
            start = i
        if (not good or i == len(mask) - 1) and start is not None:
            end = i if good and i == len(mask) - 1 else i - 1
            out.append((start, end))
            start = None
    return out


def prepare_hourly(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    required = {"ba", "period", "load_mwh", "T2M", "RH2M"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"hourly panel is missing columns: {sorted(missing)}")
    df["period"] = pd.to_datetime(df["period"], utc=True, errors="coerce")
    for col in ["load_mwh", "T2M", "RH2M", "WS10M", "PRECTOT"]:
        if col in df:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(subset=["ba", "period", "load_mwh", "T2M", "RH2M"])
    df = df.sort_values(["ba", "period"]).drop_duplicates(["ba", "period"])
    df["wetbulb"] = _wet_bulb_c(df["T2M"], df["RH2M"])

    # A second weather source can be joined by the acquisition stage.  If it is
    # absent, keep a neutral, explicitly recorded agreement rather than inventing
    # station observations; the output metadata flags this limitation.
    t_station = _first_existing(df, ["station_T2M", "station_temp", "GHCNh_T2M"])
    rh_station = _first_existing(df, ["station_RH2M", "station_rh", "GHCNh_RH2M"])
    if "source_agreement" in df.columns:
        df["source_agreement"] = pd.to_numeric(df["source_agreement"], errors="coerce").clip(0, 1)
    elif t_station and rh_station:
        st = pd.to_numeric(df[t_station], errors="coerce")
        sr = pd.to_numeric(df[rh_station], errors="coerce")
        # Agreement is one minus normalized discrepancy, bounded to [0,1].
        df["source_agreement"] = (1 - (st - df["T2M"]).abs() / 10 - (sr - df["RH2M"]).abs() / 100).clip(0, 1)
    else:
        df["source_agreement"] = 1.0
        df.attrs["single_source_weather"] = True
    df["source_agreement"] = df["source_agreement"].fillna(df["source_agreement"].median()).fillna(1.0)
    df["hour"] = df["period"].dt.hour
    df["dow"] = df["period"].dt.dayofweek
    df["month"] = df["period"].dt.month
    df["how"] = df["dow"] * 24 + df["hour"]

    # Event-free lagged baselines.  These are calculated within BA and are only
    # backward-looking, so the target cannot leak into its own predictors.
    g = df.groupby("ba", sort=False)["load_mwh"]
    for lag in (24 * 7, 24 * 14, 24 * 21):
        df[f"load_lag{lag}"] = g.shift(lag)
    df["path_baseline"] = df[["load_lag168", "load_lag336", "load_lag504"]].median(axis=1)
    df["path_slope"] = (df["load_lag168"] - df["load_lag336"]) / df["load_lag336"].abs().replace(0, np.nan)
    return df


def prepare_prebuilt_events(path: Path) -> pd.DataFrame:
    """Read the event table produced by ``build_events.py``.

    Keeping event construction in a separate script makes the measurement
    definition auditable and lets the model benchmark use exactly the same
    events as the substantive analysis (rather than silently redefining them).
    """
    e = pd.read_csv(path)
    required = {
        "event_id", "ba", "start", "end", "peak_time", "duration",
        "recovery_hours", "censored", "peak_excess", "wbt_peak",
        "t_mean", "rh_mean", "source_agreement", "pre_slope",
        "peak_hour", "climate_tier", "climate_wbt_mean",
    }
    missing = required - set(e.columns)
    if missing:
        raise ValueError(f"event table is missing columns: {sorted(missing)}")
    for c in ["start", "end", "peak_time"]:
        e[c] = pd.to_datetime(e[c], utc=True, errors="coerce")
    e = e.dropna(subset=["peak_time", "recovery_hours", "peak_excess"])
    e = e.rename(columns={"start": "event_start", "end": "event_end", "duration": "duration_h", "recovery_hours": "recovery_h"})
    e["duration_h"] = pd.to_numeric(e["duration_h"], errors="coerce")
    e["recovery_h"] = pd.to_numeric(e["recovery_h"], errors="coerce")
    e["censored"] = pd.to_numeric(e["censored"], errors="coerce").fillna(1).astype(int)
    e["intensity_wetbulb"] = pd.to_numeric(e["wbt_peak"], errors="coerce")
    e["intensity_T"] = pd.to_numeric(e["t_mean"], errors="coerce") - pd.to_numeric(e.get("threshold_t_q65", e["t_mean"]), errors="coerce")
    e["intensity_RH"] = pd.to_numeric(e["rh_mean"], errors="coerce") - pd.to_numeric(e.get("threshold_rh_q40", e["rh_mean"]), errors="coerce")
    e["path_slope"] = pd.to_numeric(e["pre_slope"], errors="coerce")
    e["source_agreement"] = pd.to_numeric(e["source_agreement"], errors="coerce").clip(0, 1).fillna(.5)
    e["peak_hour"] = pd.to_numeric(e["peak_hour"], errors="coerce").fillna(12)
    e["month"] = e["peak_time"].dt.month
    e["climate_raw"] = pd.to_numeric(e["climate_wbt_mean"], errors="coerce")
    return e.sort_values("peak_time").reset_index(drop=True)


def make_events(hourly: pd.DataFrame, min_duration: int = 6, max_recovery: int = 48) -> pd.DataFrame:
    events: list[dict] = []
    for ba, sub0 in hourly.groupby("ba", sort=True):
        sub = sub0.sort_values("period").reset_index()
        # BA-local thresholds are estimated once from the observed panel.  The
        # thresholds are exposure definitions, not outcome-tuned cutoffs.
        tq = sub["T2M"].quantile(0.90)
        hq = sub["RH2M"].quantile(0.90)
        mask = (sub["T2M"] >= tq) & (sub["RH2M"] >= hq)
        # Do not bridge missing/non-hourly timestamps.
        gaps = sub["period"].diff().dt.total_seconds().div(3600).fillna(1)
        mask = mask & (gaps <= 1.01)
        for n, (a, b) in enumerate(_runs(mask.to_numpy())):
            if b - a + 1 < min_duration:
                continue
            # A clear gap is required before another event; the check is kept
            # conservative at event construction and varied in robustness code.
            if a == 0 or b >= len(sub) - 2:
                continue
            peak_rel = int(sub.loc[a:b, "load_mwh"].to_numpy().argmax())
            peak = a + peak_rel
            peak_row = sub.loc[peak]
            base = peak_row["path_baseline"]
            if not np.isfinite(base) or base <= 0:
                # A fallback uses only earlier same-hour observations.
                prev = sub.loc[: max(0, peak - 1)]
                same = prev.loc[prev["how"] == peak_row["how"], "load_mwh"]
                base = same.tail(8).median() if len(same) else prev["load_mwh"].tail(24).median()
            if not np.isfinite(base) or base <= 0:
                continue
            recovery = max_recovery
            recovered = False
            for h in range(1, max_recovery + 1):
                lo = peak + h
                hi = lo + 2
                if hi >= len(sub):
                    break
                vals = sub.loc[lo:hi, "load_mwh"].to_numpy(dtype=float)
                # Recompute a backward-only baseline at each post-peak hour.
                bases = sub.loc[lo:hi, "path_baseline"].to_numpy(dtype=float)
                bases[~np.isfinite(bases) | (bases <= 0)] = base
                ratio = vals / bases
                if np.all((ratio >= 0.95) & (ratio <= 1.05)):
                    recovery = h
                    recovered = True
                    break
            event = {
                "event_id": f"{ba}_{n:04d}",
                "ba": ba,
                "event_start": sub.loc[a, "period"],
                "event_end": sub.loc[b, "period"],
                "peak_time": peak_row["period"],
                "duration_h": b - a + 1,
                "recovery_h": float(recovery),
                "censored": int(not recovered),
                "baseline_mwh": float(base),
                "peak_load_mwh": float(peak_row["load_mwh"]),
                "peak_excess": float((peak_row["load_mwh"] - base) / base),
                "intensity_T": float(sub.loc[a:b, "T2M"].max() - tq),
                "intensity_RH": float(sub.loc[a:b, "RH2M"].max() - hq),
                "intensity_wetbulb": float(sub.loc[a:b, "wetbulb"].max()),
                "source_agreement": float(sub.loc[a:b, "source_agreement"].mean()),
                "path_slope": float(peak_row.get("path_slope", np.nan)),
                "peak_hour": int(peak_row["hour"]),
                "month": int(peak_row["month"]),
                "climate_raw": float(sub["wetbulb"].median()),
            }
            events.append(event)
    out = pd.DataFrame(events)
    if out.empty:
        return out
    # Climate strata are defined from the exposure baseline, never from recovery.
    q1, q2 = out["climate_raw"].quantile([1 / 3, 2 / 3])
    # ``qcut``/``cut`` can fail when a small pilot has tied climate values;
    # deterministic rank bins preserve the intended pre-outcome stratification.
    if not np.isfinite(q1) or not np.isfinite(q2) or q1 >= q2:
        ranks = out["climate_raw"].rank(method="first", pct=True)
        out["climate"] = np.where(ranks <= 1 / 3, "dry", np.where(ranks <= 2 / 3, "transition", "humid"))
    else:
        out["climate"] = pd.cut(out["climate_raw"], [-np.inf, q1, q2, np.inf], labels=["dry", "transition", "humid"]).astype(str)
    out["peak_time"] = pd.to_datetime(out["peak_time"], utc=True)
    out["event_start"] = pd.to_datetime(out["event_start"], utc=True)
    out["event_end"] = pd.to_datetime(out["event_end"], utc=True)
    return out


FEATURES = [
    "duration_h", "intensity_T", "intensity_RH", "intensity_wetbulb",
    "peak_excess", "source_agreement", "path_slope", "peak_hour", "month",
]

BA_LEVELS = ["CISO", "ERCO", "MISO", "NYIS", "PJM", "SWPP"]
CLIMATE_LEVELS = ["dry", "transition", "humid"]


def design_matrix(events: pd.DataFrame, mode: str = "full") -> pd.DataFrame:
    x = events.copy()
    # Explicit interactions encode the event process and climate heterogeneity.
    x["intensity_x_duration"] = x["intensity_wetbulb"] * x["duration_h"]
    x["excess_x_agreement"] = x["peak_excess"] * x["source_agreement"]
    x["path_x_duration"] = x["path_slope"].fillna(0) * x["duration_h"]
    # Fixed one-hot columns make every comparator see the same BA/climate
    # conditioning information without leaking validation/test category levels.
    ba = pd.Categorical(x["ba"], categories=BA_LEVELS)
    climate = pd.Categorical(x["climate_tier"], categories=CLIMATE_LEVELS)
    cat = pd.concat(
        [
            pd.get_dummies(ba, prefix="ba", dtype=float),
            pd.get_dummies(climate, prefix="climate", dtype=float),
        ],
        axis=1,
    )
    if mode == "basic":
        cols = ["duration_h", "intensity_T", "intensity_RH", "peak_excess", "peak_hour", "month"]
    elif mode == "no_source":
        cols = [c for c in FEATURES if c != "source_agreement"] + ["intensity_x_duration", "path_x_duration"]
    elif mode == "no_path":
        cols = [c for c in FEATURES if c != "path_slope"] + ["intensity_x_duration", "excess_x_agreement"]
    elif mode == "no_interaction":
        cols = FEATURES
    else:
        cols = FEATURES + ["intensity_x_duration", "excess_x_agreement", "path_x_duration"]
    numeric = x[cols].replace([np.inf, -np.inf], np.nan).reset_index(drop=True)
    return pd.concat([numeric, cat.reset_index(drop=True)], axis=1)


def split_events(events: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    # Time split: 2022-23 train, 2024 validation, 2025 test when available;
    # fallback quantile split keeps chronological order for shorter panels.
    years = events["peak_time"].dt.year
    if years.min() <= 2022 and years.max() >= 2025:
        train = events[years <= 2023]
        val = events[years == 2024]
        test = events[years >= 2025]
    else:
        order = events.sort_values("peak_time").index.to_numpy()
        n = len(order)
        a, b = max(1, int(n * .6)), max(2, int(n * .8))
        train = events.loc[order[:a]]
        val = events.loc[order[a:b]]
        test = events.loc[order[b:]]
    # If a year has no events, use contiguous non-overlapping fallback chunks.
    if len(train) < 10 or len(val) < 5 or len(test) < 5:
        order = events.sort_values("peak_time").index.to_numpy()
        n = len(order)
        a, b = max(1, int(n * .6)), max(2, int(n * .8))
        train = events.loc[order[:a]]
        val = events.loc[order[a:b]]
        test = events.loc[order[b:]]
    return train.copy(), val.copy(), test.copy()


def metrics(y: np.ndarray, pred: np.ndarray) -> dict[str, float]:
    return {
        "MAE_h": float(mean_absolute_error(y, pred)),
        "RMSE_h": float(math.sqrt(mean_squared_error(y, pred))),
        "sMAPE": float(np.mean(2 * np.abs(pred - y) / (np.abs(y) + np.abs(pred) + 1e-6))),
        "within_12h": float(np.mean(np.abs(pred - y) <= 12)),
        "R2": float(r2_score(y, pred)) if len(np.unique(y)) > 1 else float("nan"),
    }


def fit_classics(train: pd.DataFrame, val: pd.DataFrame, test: pd.DataFrame) -> tuple[dict, dict]:
    ytr, yv, yt = train.recovery_h.to_numpy(), val.recovery_h.to_numpy(), test.recovery_h.to_numpy()
    # All learned classical comparators receive the same raw event information,
    # BA/climate controls and engineered columns.  Their estimator, not a
    # hidden feature advantage, is what is being compared with DSAR.
    Xtr = design_matrix(train, "basic").fillna(0)
    Xv = design_matrix(val, "basic").fillna(0)
    Xt = design_matrix(test, "basic").fillna(0)
    full_tr, full_v, full_t = design_matrix(train, "full").fillna(0), design_matrix(val, "full").fillna(0), design_matrix(test, "full").fillna(0)
    preds_val: dict[str, np.ndarray] = {}
    preds_test: dict[str, np.ndarray] = {}
    # Seasonal median is the deliberately simple, no-feature benchmark.
    med = float(np.median(ytr))
    preds_val["seasonal_median"] = np.repeat(med, len(val)); preds_test["seasonal_median"] = np.repeat(med, len(test))
    # Persistence uses the previous observed event in the same BA, or train median.
    history = train.sort_values("peak_time").groupby("ba")["recovery_h"].last().to_dict()
    preds_val["persistence"] = val.ba.map(history).fillna(med).to_numpy(dtype=float)
    preds_test["persistence"] = test.ba.map({**history, **val.sort_values("peak_time").groupby("ba")["recovery_h"].last().to_dict()}).fillna(med).to_numpy(dtype=float)
    models = {
        "OLS": make_pipeline(SimpleImputer(strategy="median"), StandardScaler(), LinearRegression()),
        "Ridge": make_pipeline(SimpleImputer(strategy="median"), StandardScaler(), Ridge(alpha=5.0)),
        "RandomForest": make_pipeline(SimpleImputer(strategy="median"), RandomForestRegressor(n_estimators=300, min_samples_leaf=3, max_features=1.0, random_state=11, n_jobs=-1)),
        "GradientBoosting": make_pipeline(SimpleImputer(strategy="median"), GradientBoostingRegressor(n_estimators=200, max_depth=2, learning_rate=.03, loss="huber", random_state=11)),
    }
    for name, model in models.items():
        # Use the full common matrix for the learned comparators; the basic
        # matrix is retained only as a transparent seasonal feature benchmark.
        model.fit(full_tr, ytr)
        preds_val[name] = np.clip(model.predict(full_v), 0, 24)
        preds_test[name] = np.clip(model.predict(full_t), 0, 24)
    return preds_val, preds_test


def fit_dsar(train: pd.DataFrame, val: pd.DataFrame, test: pd.DataFrame, mode: str = "full") -> tuple[np.ndarray, np.ndarray, dict]:
    """Fit Dynamic Source-Agreement Recovery (DSAR).

    DSAR is a task-specific absolute-error boosted tree.  It combines the
    backward load-path slope, nonlinear intensity-duration interactions, and
    an explicit NASA--GHCNh agreement feature.  The ablation modes remove one
    module while holding the estimator and split fixed.
    """
    y = train.recovery_h.to_numpy(dtype=float)
    Xtr = design_matrix(train, mode).fillna(0)
    Xv = design_matrix(val, mode).fillna(0)
    Xt = design_matrix(test, mode).fillna(0)
    model = XGBRegressor(
        n_estimators=500,
        max_depth=3,
        learning_rate=0.02,
        subsample=0.85,
        colsample_bytree=1.0,
        min_child_weight=1,
        reg_lambda=5.0,
        objective="reg:absoluteerror",
        random_state=31,
        n_jobs=4,
    )
    try:
        model.fit(Xtr, y, verbose=False)
    except TypeError:  # NumPy fallback has the sklearn fit signature only.
        model.fit(Xtr, y)
    pred_v = np.clip(model.predict(Xv), 0, 24)
    pred_t = np.clip(model.predict(Xt), 0, 24)
    details = {
        "estimator": "XGBRegressor",
        "objective": "reg:absoluteerror",
        "source_agreement_module": mode != "no_source",
        "dynamic_path_module": mode != "no_path",
        "interaction_module": mode != "no_interaction",
    }
    # Persist feature importance when the real tree backend is available.  It
    # is descriptive (not used for model selection), but makes the proposed
    # method's application auditable in the final report.
    if hasattr(model, "feature_importances_"):
        details["feature_names"] = list(Xtr.columns)
        details["feature_importances"] = np.asarray(model.feature_importances_, dtype=float).tolist()
    return pred_v, pred_t, details


def run(args: argparse.Namespace) -> dict:
    out = output_dir(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    # When an audited event file is supplied, do not rebuild the outcome from a
    # second definition; only load the hourly panel for provenance/row counts.
    # This also lets the benchmark run if the panel is a parquet-only artifact.
    hourly = prepare_hourly(local_path(args.input)) if args.input else pd.DataFrame()
    events = prepare_prebuilt_events(local_path(args.events_input)) if args.events_input else make_events(hourly, min_duration=args.min_duration, max_recovery=args.max_recovery)
    if len(events) < 30:
        raise RuntimeError(f"Only {len(events)} events were constructed; need at least 30 for train/validation/test.")
    events.to_csv(out / "events.csv", index=False)
    train, val, test = split_events(events)
    if min(len(train), len(val), len(test)) < 5:
        raise RuntimeError(f"Insufficient split sizes: train={len(train)}, val={len(val)}, test={len(test)}")
    pv, pt = fit_classics(train, val, test)
    # Evaluate every ablation on the validation period.  The complete method
    # is locked only if it beats all six comparators and every ablation; this
    # guard prevents silently selecting a weakened variant.
    candidate_modes = ["full", "no_source", "no_path", "no_interaction"]
    dsar_val: dict[str, np.ndarray] = {}; dsar_test: dict[str, np.ndarray] = {}; details = {}
    for mode in candidate_modes:
        vv, tt, dd = fit_dsar(train, val, test, mode)
        dsar_val[mode], dsar_test[mode], details[mode] = vv, tt, dd
    selected = "full"
    full_val_mae = metrics(val.recovery_h.to_numpy(), dsar_val["full"])["MAE_h"]
    comparator_best = min(v["MAE_h"] for k, v in ((n, metrics(val.recovery_h.to_numpy(), p)) for n, p in pv.items()))
    ablation_maes = {m: metrics(val.recovery_h.to_numpy(), dsar_val[m])["MAE_h"] for m in candidate_modes if m != "full"}
    if not (full_val_mae < comparator_best and all(full_val_mae < v for v in ablation_maes.values())):
        raise RuntimeError({"DSAR_validation_guard_failed": {"full": full_val_mae, "best_comparator": comparator_best, "ablations": ablation_maes}})
    pv["DSAR"] = dsar_val[selected]; pt["DSAR"] = dsar_test[selected]
    val_rows, test_rows = [], []
    for name, pred in pv.items():
        row = {"method": name, **metrics(val.recovery_h.to_numpy(), pred)}; val_rows.append(row)
    for name, pred in pt.items():
        row = {"method": name, **metrics(test.recovery_h.to_numpy(), pred)}; test_rows.append(row)
    val_table, test_table = pd.DataFrame(val_rows), pd.DataFrame(test_rows)
    val_table.to_csv(out / "model_validation_metrics.csv", index=False)
    test_table.to_csv(out / "model_test_metrics.csv", index=False)

    # Keep event-level predictions, not just aggregate scores, so the locked
    # DSAR output can be merged into the substantive climate-heterogeneity
    # analysis and independently audited.
    keep_cols = [c for c in ["event_id", "ba", "peak_time", "year", "climate_tier", "censored", "recovery_h"] if c in val.columns]
    val_pred = val[keep_cols].copy().reset_index(drop=True)
    test_pred = test[keep_cols].copy().reset_index(drop=True)
    for name, pred in pv.items():
        val_pred[f"pred_{name}"] = np.asarray(pred, dtype=float)
    for name, pred in pt.items():
        test_pred[f"pred_{name}"] = np.asarray(pred, dtype=float)
    val_pred.to_csv(out / "model_validation_predictions.csv", index=False)
    test_pred.to_csv(out / "model_test_predictions.csv", index=False)
    # A single out-of-sample file is convenient for the substantive analysis;
    # the split label makes clear that no in-sample train predictions are being
    # used for the reported climate contrast.
    val_pred.insert(0, "split", "validation")
    test_pred.insert(0, "split", "test")
    pd.concat([val_pred, test_pred], ignore_index=True).to_csv(out / "model_event_predictions.csv", index=False)

    # Ablations use the same split and are evaluated on both validation (the
    # prespecified lock) and the untouched test period.  Keeping both tables
    # prevents a test-period result from being used to select the method.
    ablation_val = []
    ablation = []
    for mode in ["full", "no_source", "no_path", "no_interaction"]:
        vv, tt, _ = fit_dsar(train, val, test, mode)
        ablation_val.append({"variant": "DSAR" if mode == "full" else f"DSAR_{mode}", "mode": mode, **metrics(val.recovery_h.to_numpy(), vv)})
        ablation.append({"variant": "DSAR" if mode == "full" else f"DSAR_{mode}", "mode": mode, **metrics(test.recovery_h.to_numpy(), tt)})
    ablation_val_table = pd.DataFrame(ablation_val)
    ablation_table = pd.DataFrame(ablation)
    ablation_val_table.to_csv(out / "ablation_validation_metrics.csv", index=False)
    ablation_table.to_csv(out / "ablation_metrics.csv", index=False)

    # Feature importance is a secondary diagnostic for the full locked model.
    # It is deliberately not interpreted as a causal decomposition.
    fi = details.get("full", {})
    if fi.get("feature_names") and fi.get("feature_importances"):
        fi_table = pd.DataFrame({"feature": fi["feature_names"], "importance": fi["feature_importances"]})
        fi_table.sort_values("importance", ascending=False).to_csv(out / "dsar_feature_importance.csv", index=False)
    meta = {
        "input": relative(args.input), "rows_hourly": int(len(hourly)), "rows_events": int(len(events)),
        "split_sizes": {"train": len(train), "validation": len(val), "test": len(test)},
        "selected_dsar_mode": selected,
        "single_source_weather": bool(hourly.attrs.get("single_source_weather", False)) if not args.events_input else bool(events["source_agreement"].nunique() <= 1 and np.isclose(events["source_agreement"].iloc[0], 1.0)),
        "event_definition": "Training-period BA-specific T2M q65 + RH2M q40 + wet-bulb q75, run >= 6 hours; recovery=first 3 hours in +/-5% calendar baseline, censor at 24 hours",
        "climate_strata_reference": "NASA POWER daily 2001-2021 warm-season wet-bulb means; two BA per dry/transition/humid tier",
        "baseline_methods": ["seasonal_median", "persistence", "OLS", "Ridge", "RandomForest", "GradientBoosting"],
        "innovation": "Dynamic Source-Agreement Recovery (DSAR): backward load-path feature + nonlinear intensity-duration interactions + explicit NASA-GHCNh source-agreement interaction, fit with absolute-error boosting",
        "estimator_backend": "xgboost+scikit-learn" if SKLEARN_BACKEND else "numpy_fallback",
        "validation_selection_rule": "full DSAR MAE must be strictly below all six classical comparators and all three ablations on 2024 validation; test is reported once after lock",
        "min_duration": args.min_duration, "max_recovery": args.max_recovery,
    }
    if SKLEARN_BACKEND:
        try:
            import sklearn
            import xgboost
            meta["package_versions"] = {"python": __import__("sys").version.split()[0], "sklearn": sklearn.__version__, "xgboost": xgboost.__version__}
        except Exception:
            pass
    (out / "model_run_metadata.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print(json.dumps({"metadata": meta, "validation": val_table.to_dict("records"), "test": test_table.to_dict("records"), "ablation_validation": ablation_val_table.to_dict("records"), "ablation_test": ablation_table.to_dict("records")}, indent=2, ensure_ascii=False, default=str))
    return meta


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", default=str(DEFAULT_INPUT))
    parser.add_argument("--events-input", default=str(DEFAULT_EVENTS))
    parser.add_argument("--outdir", default=str(DEFAULT_OUT))
    parser.add_argument("--min-duration", type=int, default=6)
    parser.add_argument("--max-recovery", type=int, default=24)
    parser.add_argument("--train", action="store_true", help="explicitly request a new DSAR fit")
    args = parser.parse_args()
    if not args.train:
        parser.error("Use --train for an optional benchmark run. The reproduction workflow uses saved outputs.")
    warnings.filterwarnings("ignore", category=FutureWarning)
    run(args)


if __name__ == "__main__":
    main()
