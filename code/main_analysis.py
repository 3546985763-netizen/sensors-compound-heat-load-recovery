#!/usr/bin/env python3
"""Primary event-level analysis for the compound humid-heat Idea.

The script is intentionally separate from the model benchmark.  It reads the
audited event table created by :mod:`build_events`, estimates the pre-specified
dry/transition/humid recovery contrast, and writes all quantities needed by the
final report.  Recovery is the observed number of hours from the event load
peak until the first three consecutive observations within +/-5% of the
calendar-matched non-event baseline; values at 24 hours are right-censored by
the construction and are retained as the primary capped outcome.

The primary uncertainty interval is a reproducible stratified event bootstrap
(10,000 resamples).  A permutation p-value and Mann--Whitney p-value are also
reported as distribution-robust checks.  The HC3 regression is descriptive
conditional adjustment, not a causal claim: climate tier is a BA-level
exposure and the pilot has only six BAs.

If the model benchmark has produced event-level DSAR predictions, the script
also merges them and reports the model-implied climate contrast.  This makes
the new method part of the substantive analysis without silently recreating a
second model definition.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from scipy.stats import mannwhitneyu


from repo_paths import ALIGNMENT, DSAR, PROCESSED, RESULTS, local_path, output_dir, relative

DEFAULT_EVENTS = PROCESSED / "compound_humid_heat_events.csv"
DEFAULT_OUT = RESULTS


def _difference(a: np.ndarray, b: np.ndarray) -> float:
    """Mean(a) - mean(b), returning NaN for an empty arm."""

    if len(a) == 0 or len(b) == 0:
        return float("nan")
    return float(np.mean(a) - np.mean(b))


def bootstrap_difference(
    dry: np.ndarray,
    humid: np.ndarray,
    n_boot: int = 10_000,
    seed: int = 20261130,
) -> tuple[float, float, float]:
    """Stratified event bootstrap CI for dry minus humid mean recovery.

    Resampling is performed independently within each climate arm, preserving
    the observed arm sizes and making the calculation exactly reproducible.
    """

    if len(dry) < 2 or len(humid) < 2:
        return float("nan"), float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    d = rng.integers(0, len(dry), size=(n_boot, len(dry)))
    h = rng.integers(0, len(humid), size=(n_boot, len(humid)))
    diffs = dry[d].mean(axis=1) - humid[h].mean(axis=1)
    lo, hi = np.quantile(diffs, [0.025, 0.975])
    return float(np.mean(diffs)), float(lo), float(hi)


def permutation_pvalue(
    dry: np.ndarray,
    humid: np.ndarray,
    n_perm: int = 20_000,
    seed: int = 20261131,
) -> float:
    """Two-sided randomization p-value for the difference in means."""

    if len(dry) == 0 or len(humid) == 0:
        return float("nan")
    observed = abs(_difference(dry, humid))
    values = np.concatenate([dry, humid])
    n_dry = len(dry)
    rng = np.random.default_rng(seed)
    # Chunking keeps memory bounded while remaining deterministic.
    exceed = 0
    done = 0
    while done < n_perm:
        n = min(2_000, n_perm - done)
        # Each row is an independent random assignment with the observed arm
        # size.  Sorting random scores is faster and avoids a huge permutation
        # matrix for the 358-event pilot.
        order = np.argsort(rng.random((n, len(values))), axis=1)
        left = values[order[:, :n_dry]].mean(axis=1)
        right = values[order[:, n_dry:]].mean(axis=1)
        exceed += int(np.sum(np.abs(left - right) >= observed - 1e-12))
        done += n
    # Add-one correction prevents a reported zero p-value.
    return float((exceed + 1) / (n_perm + 1))


def group_table(events: pd.DataFrame) -> pd.DataFrame:
    rows = []
    order = ["dry", "transition", "humid"]
    for tier in order:
        g = events.loc[events["climate_tier"] == tier, "recovery_hours"].dropna()
        rows.append(
            {
                "climate_tier": tier,
                "n_events": int(len(g)),
                "n_ba": int(events.loc[events["climate_tier"] == tier, "ba"].nunique()),
                "mean_recovery_h": float(g.mean()) if len(g) else np.nan,
                "median_recovery_h": float(g.median()) if len(g) else np.nan,
                "sd_recovery_h": float(g.std(ddof=1)) if len(g) > 1 else np.nan,
                "censored_rate": float(events.loc[events["climate_tier"] == tier, "censored"].mean()),
                "mean_duration_h": float(events.loc[events["climate_tier"] == tier, "duration"].mean()),
                "mean_source_agreement": float(events.loc[events["climate_tier"] == tier, "source_agreement"].mean()),
            }
        )
    return pd.DataFrame(rows)


def fit_hc3(events: pd.DataFrame) -> pd.DataFrame:
    """Fit a transparent HC3 linear adjustment and return coefficient rows."""

    try:
        import statsmodels.formula.api as smf
    except Exception as exc:  # pragma: no cover - dependency is in the project venv
        return pd.DataFrame(
            [{"term": "statsmodels_unavailable", "error": repr(exc)}]
        )

    d = events.copy()
    # Use explicit reference level dry.  These are event exposure attributes
    # or pre-event path controls; no post-recovery variable is included.
    formula = (
        "recovery_hours ~ C(climate_tier, Treatment(reference='dry')) "
        "+ duration + peak_excess + wbt_peak + pre_slope + source_agreement"
    )
    try:
        fit = smf.ols(formula, data=d).fit(cov_type="HC3")
    except Exception as exc:
        return pd.DataFrame([{"term": "model_failed", "error": repr(exc)}])
    rows = []
    for term in fit.params.index:
        rows.append(
            {
                "term": term,
                "coefficient": float(fit.params[term]),
                "std_error_HC3": float(fit.bse[term]),
                "p_value": float(fit.pvalues[term]),
                "ci_low_95": float(fit.conf_int().loc[term, 0]),
                "ci_high_95": float(fit.conf_int().loc[term, 1]),
                "n": int(fit.nobs),
                "r_squared": float(fit.rsquared),
            }
        )
    return pd.DataFrame(rows)


def _load_optional_predictions(events: pd.DataFrame) -> tuple[pd.DataFrame, str | None]:
    """Attach the locked historical predictions only to the legacy cohort."""
    if ALIGNMENT == "utc":
        return events, None
    path = DSAR / "legacy" / "model_event_predictions.csv"
    predictions = pd.read_csv(path, usecols=["event_id", "pred_DSAR", "split", "year"])
    if not predictions["split"].map({"validation": 2024, "test": 2025}).eq(predictions["year"]).all():
        raise ValueError("Unexpected DSAR prediction split")
    if not predictions["event_id"].isin(events["event_id"]).all():
        raise ValueError("Saved DSAR predictions do not match the historical event IDs")
    predictions = predictions[["event_id", "pred_DSAR"]].rename(columns={"pred_DSAR": "DSAR"})
    return events.merge(predictions, on="event_id", how="left", validate="one_to_one"), relative(path)


def run(events_path: Path = DEFAULT_EVENTS, outdir: Path = DEFAULT_OUT, n_boot: int = 10_000, n_perm: int = 20_000) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    e = pd.read_csv(events_path)
    required = {"event_id", "ba", "year", "duration", "peak_excess", "wbt_peak", "source_agreement", "pre_slope", "climate_tier", "recovery_hours", "censored"}
    missing = required - set(e.columns)
    if missing:
        raise ValueError(f"event table missing required columns: {sorted(missing)}")
    for c in ["recovery_hours", "duration", "peak_excess", "wbt_peak", "source_agreement", "pre_slope", "censored"]:
        e[c] = pd.to_numeric(e[c], errors="coerce")
    e = e.dropna(subset=["recovery_hours", "climate_tier", "ba"]).copy()
    e["climate_tier"] = pd.Categorical(e["climate_tier"], categories=["dry", "transition", "humid"], ordered=True)
    e, prediction_source = _load_optional_predictions(e)

    groups = group_table(e)
    groups.to_csv(outdir / "main_group_summary.csv", index=False)

    dry = e.loc[e["climate_tier"] == "dry", "recovery_hours"].to_numpy(float)
    humid = e.loc[e["climate_tier"] == "humid", "recovery_hours"].to_numpy(float)
    transition = e.loc[e["climate_tier"] == "transition", "recovery_hours"].to_numpy(float)
    obs = _difference(dry, humid)
    boot_mean, ci_low, ci_high = bootstrap_difference(dry, humid, n_boot=n_boot)
    perm_p = permutation_pvalue(dry, humid, n_perm=n_perm)
    mw = mannwhitneyu(dry, humid, alternative="two-sided")
    contrast_rows = [
        {
            "contrast": "dry_minus_humid_capped",
            "sample": "all_events",
            "n_dry": len(dry),
            "n_humid": len(humid),
            "n_transition": len(transition),
            "dry_mean_h": float(dry.mean()),
            "humid_mean_h": float(humid.mean()),
            "transition_mean_h": float(transition.mean()),
            "difference_h": obs,
            "bootstrap_mean_h": boot_mean,
            "ci_low_95_h": ci_low,
            "ci_high_95_h": ci_high,
            "permutation_p_two_sided": perm_p,
            "mannwhitney_u": float(mw.statistic),
            "mannwhitney_p_two_sided": float(mw.pvalue),
        }
    ]

    unc = e.loc[e["censored"] == 0]
    ud = unc.loc[unc["climate_tier"] == "dry", "recovery_hours"].to_numpy(float)
    uh = unc.loc[unc["climate_tier"] == "humid", "recovery_hours"].to_numpy(float)
    if len(ud) and len(uh):
        uboot_mean, uci_low, uci_high = bootstrap_difference(ud, uh, n_boot=n_boot, seed=20261201)
        umw = mannwhitneyu(ud, uh, alternative="two-sided")
        up = permutation_pvalue(ud, uh, n_perm=n_perm, seed=20261202)
        contrast_rows.append(
            {
                "contrast": "dry_minus_humid_uncensored",
                "sample": "censored_equals_zero",
                "n_dry": len(ud),
                "n_humid": len(uh),
                "n_transition": int((unc["climate_tier"] == "transition").sum()),
                "dry_mean_h": float(ud.mean()),
                "humid_mean_h": float(uh.mean()),
                "transition_mean_h": float(unc.loc[unc["climate_tier"] == "transition", "recovery_hours"].mean()),
                "difference_h": _difference(ud, uh),
                "bootstrap_mean_h": uboot_mean,
                "ci_low_95_h": uci_low,
                "ci_high_95_h": uci_high,
                "permutation_p_two_sided": up,
                "mannwhitney_u": float(umw.statistic),
                "mannwhitney_p_two_sided": float(umw.pvalue),
            }
        )
    contrasts = pd.DataFrame(contrast_rows)
    contrasts.to_csv(outdir / "main_effects.csv", index=False)
    contrasts.to_csv(outdir / "main_contrasts.csv", index=False)

    regression = fit_hc3(e)
    regression.to_csv(outdir / "main_regression.csv", index=False)

    # Model-implied contrast is supplementary and only appears when the exact
    # DSAR event predictions have been written by model_compare.py.
    model_contrast = None
    if "DSAR" in e.columns and e["DSAR"].notna().sum() >= 10:
        md = e.loc[e["climate_tier"] == "dry", "DSAR"].dropna().to_numpy(float)
        mh = e.loc[e["climate_tier"] == "humid", "DSAR"].dropna().to_numpy(float)
        if len(md) and len(mh):
            model_contrast = {"n_dry": len(md), "n_humid": len(mh), "dry_minus_humid_predicted_h": _difference(md, mh), "prediction_source": prediction_source}
            pd.DataFrame([model_contrast]).to_csv(outdir / "dsar_main_contrast.csv", index=False)

    # A compact, dependency-light figure is part of the auditable output.
    try:
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7.0, 4.6), dpi=160)
        order = ["dry", "transition", "humid"]
        vals = [e.loc[e["climate_tier"] == tier, "recovery_hours"].to_numpy(float) for tier in order]
        # Matplotlib 3.9 renamed ``labels`` to ``tick_labels``; use the
        # latter on current environments and fall back for older releases.
        try:
            ax.boxplot(vals, tick_labels=["Dry", "Transition", "Humid"], showmeans=True, meanline=True, patch_artist=True, boxprops={"facecolor": "#c7dff2"})
        except TypeError:  # pragma: no cover - compatibility with mpl < 3.9
            ax.boxplot(vals, labels=["Dry", "Transition", "Humid"], showmeans=True, meanline=True, patch_artist=True, boxprops={"facecolor": "#c7dff2"})
        rng = np.random.default_rng(20261132)
        for i, y in enumerate(vals, start=1):
            if len(y):
                ax.scatter(i + rng.normal(0, 0.055, len(y)), y, s=9, alpha=0.20, color="#1f4e79", edgecolors="none")
        ax.set_ylabel("Recovery time (hours; capped at 24)")
        ax.set_xlabel("Climate background")
        ax.set_title("Compound humid-heat event recovery by climate background")
        ax.grid(axis="y", alpha=0.22)
        fig.tight_layout()
        fig.savefig(outdir / "recovery_by_climate.png", bbox_inches="tight")
        plt.close(fig)
    except Exception as exc:  # pragma: no cover
        (outdir / "figure_error.txt").write_text(repr(exc), encoding="utf-8")

    meta = {
        "events_path": relative(events_path),
        "n_events": int(len(e)),
        "climate_counts": e["climate_tier"].value_counts().to_dict(),
        "primary_outcome": "recovery_hours, capped/right-censored at 24 hours",
        "bootstrap": {"n_resamples": int(n_boot), "seed": 20261130, "interval": "percentile 95%", "sampling": "within climate arm"},
        "permutation": {"n_resamples": int(n_perm), "seed": 20261131, "two_sided": True},
        "regression": "OLS with HC3 standard errors; descriptive conditional adjustment",
        "prediction_source": prediction_source,
        "model_contrast": model_contrast,
    }
    (outdir / "main_analysis_metadata.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print(json.dumps({"groups": groups.to_dict("records"), "contrasts": contrasts.to_dict("records"), "prediction_source": prediction_source}, indent=2, ensure_ascii=False, default=str))
    return meta


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--events", default=str(DEFAULT_EVENTS))
    parser.add_argument("--outdir", default=str(DEFAULT_OUT))
    parser.add_argument("--n-boot", type=int, default=10_000)
    parser.add_argument("--n-perm", type=int, default=20_000)
    args = parser.parse_args()
    run(local_path(args.events), output_dir(args.outdir), args.n_boot, args.n_perm)


if __name__ == "__main__":
    main()
