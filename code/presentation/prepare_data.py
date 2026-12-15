#!/usr/bin/env python3
"""Create small, source-traceable plotting tables from the reported result tables."""
from __future__ import annotations

import csv
from repo_paths import RESULTS

OUT = RESULTS / "figure_data"


def read_csv(name: str):
    folder = RESULTS / "mechanisms" if name.startswith(("f2_", "b4_")) else RESULTS
    with (folder / name).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_csv(name: str, fieldnames, rows):
    path = OUT / name
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)


def make_data():
    group = {r["climate_tier"]: r for r in read_csv("main_group_summary.csv")}
    contrast = read_csv("main_contrasts.csv")[0]
    write_csv(
        "rq2_main.csv",
        ["row_id", "kind", "label", "mean_recovery_h", "ci_low_h", "ci_high_h", "n", "censored_rate"],
        [
            {"row_id": k, "kind": "group", "label": k, "mean_recovery_h": group[k]["mean_recovery_h"], "ci_low_h": "", "ci_high_h": "", "n": group[k]["n_events"], "censored_rate": group[k]["censored_rate"]}
            for k in ("dry", "transition", "humid")
        ]
        + [{"row_id": "dry_minus_humid_capped", "kind": "contrast", "label": "dry minus humid", "mean_recovery_h": contrast["difference_h"], "ci_low_h": contrast["ci_low_95_h"], "ci_high_h": contrast["ci_high_95_h"], "n": int(contrast["n_dry"]) + int(contrast["n_humid"]), "censored_rate": ""}],
    )

    robust = read_csv("robustness_results.csv")
    labels = {
        "uncensored_only": "Uncensored events",
        "tolerance_10pct_two_hours": "Wider baseline / tolerance",
        "nasa_wetbulb_q90_only": "NASA WBT 90th percentile",
    }
    write_csv(
        "rq2_robustness.csv",
        ["row_id", "label", "difference_h", "ci_low_h", "ci_high_h", "p_one_sided", "n_total"],
        [{"row_id": r["spec"], "label": labels[r["spec"]], "difference_h": r["dry_minus_humid_h"], "ci_low_h": r["bootstrap_ci_low_h"], "ci_high_h": r["bootstrap_ci_high_h"], "p_one_sided": r["one_sided_mannwhitney_p"], "n_total": r["n_total"]} for r in robust],
    )

    independent = read_csv("independent_validation_results.csv")
    validation_labels = {
        "ghcnh_window_confirmation_ge50pct": "GHCNh window confirmation",
        "high_source_agreement": "High source agreement",
        "low_source_agreement": "Low source agreement",
        "ghcnh_station_only_exposure": "GHCNh station-only exposure",
        "2025_time_out": "Held-out 2025",
    }
    leave_one = read_csv("validation_leave_one_ba.csv")
    rows = [
        {"row_id": r["analysis"], "label": validation_labels[r["analysis"]], "difference_h": r["dry_minus_humid_h"], "ci_low_h": r["bootstrap_ci_low_h"], "ci_high_h": r["bootstrap_ci_high_h"], "p_one_sided": r["one_sided_mannwhitney_p"], "n_total": r["n_total"], "group": "independent", "status": "significant" if r["significance_pass"] == "True" else "direction only"}
        for r in independent
    ]
    rows += [
        {"row_id": r["analysis"], "label": "Leave out " + r["excluded_ba"], "difference_h": r["dry_minus_humid_h"], "ci_low_h": r["bootstrap_ci_low_h"], "ci_high_h": r["bootstrap_ci_high_h"], "p_one_sided": r["one_sided_mannwhitney_p"], "n_total": r["n_total"], "group": "leave-one", "status": "direction reversal" if r["excluded_ba"] == "NYIS" else "direction retained"}
        for r in leave_one
    ]
    write_csv("rq2_validation.csv", ["row_id", "label", "difference_h", "ci_low_h", "ci_high_h", "p_one_sided", "n_total", "group", "status"], rows)

    interaction = read_csv("f2_interaction_robustness.csv")
    leave_interaction = read_csv("f2_leave_one_ba.csv")
    interaction_rows = [
        {"row_id": "F2_recovery_main", "label": "Primary recovery equation", "coef_h_per_c": interaction[0]["coef"], "ci_low": interaction[0]["ci_low"], "ci_high": interaction[0]["ci_high"], "n": interaction[0]["n"], "group": "primary", "p": interaction[0]["p_hc3"]},
        {"row_id": "F2_GHCNh_station_peak", "label": "Independent GHCNh station", "coef_h_per_c": interaction[4]["coef"], "ci_low": interaction[4]["ci_low"], "ci_high": interaction[4]["ci_high"], "n": interaction[4]["n"], "group": "validation", "p": interaction[4]["p_hc3"]},
    ]
    interaction_rows += [
        {"row_id": r["analysis"], "label": "Leave out " + r["omitted_ba"], "coef_h_per_c": r["coef"], "ci_low": r["ci_low"], "ci_high": r["ci_high"], "n": r["n"], "group": "leave-one", "p": r["p_hc3"]}
        for r in leave_interaction
    ]
    write_csv("rq3_interaction.csv", ["row_id", "label", "coef_h_per_c", "ci_low", "ci_high", "n", "group", "p"], interaction_rows)

    dose = read_csv("b4_intensity_mitigation.csv")
    dose_labels = {
        "B4_NASA_peak_intensity": "NASA peak WBT excess · primary",
        "B4_NASA_peak_intensity_tolerance10": "NASA peak · alternative recovery",
        "B4_NASA_mean_intensity": "NASA mean WBT excess",
        "B4_NASA_mean_intensity_tolerance10": "NASA mean · alternative recovery",
        "B4_GHCNh_station_intensity": "GHCNh station peak · independent",
    }
    write_csv("rq4_dose.csv", ["row_id", "label", "gap_change_h", "ci_low_h", "ci_high_h", "n", "group"], [
        {"row_id": r["analysis"], "label": dose_labels[r["analysis"]], "gap_change_h": r["gap_change_q25_q75"], "ci_low_h": r["gap_change_boot_ci_low"], "ci_high_h": r["gap_change_boot_ci_high"], "n": r["n"], "group": "primary" if r["analysis"] in {"B4_NASA_peak_intensity", "B4_NASA_mean_intensity"} else ("validation" if "GHCNh" in r["analysis"] else "alternative")} for r in dose
    ])



if __name__ == "__main__":
    make_data()
