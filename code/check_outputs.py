"""Compare regenerated CSVs and displayed manuscript values with the snapshot."""

from collections import Counter
from decimal import Decimal
from itertools import zip_longest
import json
import re
import sys

import numpy as np
import pandas as pd

from repo_paths import REFERENCE, ROOT, relative

DATA_REFERENCE = ROOT / "data" / "reference"
DATA_NEW = ROOT / "data" / "reproduced"
RESULTS_NEW = ROOT / "results" / "reproduced"
TABLES = {
    "table1_models": ("main.tex", "tab:results-models"),
    "table2_ablation": ("main.tex", "tab:results-ablation"),
    "table3_formation": ("main.tex", "tab:results-formation"),
    "table4_mitigation": ("main.tex", "tab:results-mitigation"),
    "tableS1_groups": ("supplementary_material.tex", "tab:supp-groups"),
    "tableS2_adjusted": ("supplementary_material.tex", "tab:supp-adjusted"),
    "tableS3_checks": ("supplementary_material.tex", "tab:supp-checks"),
    "tableS4_mediation": ("supplementary_material.tex", "tab:supp-mediation"),
    "tableS5_interactions": ("supplementary_material.tex", "tab:supp-interactions"),
    "tableS6_supply": ("supplementary_material.tex", "tab:supp-supply"),
    "tableS7_mitigation": ("supplementary_material.tex", "tab:supp-mitigation"),
}


def published_table(filename, label):
    source = (REFERENCE / "paper" / filename).read_text(encoding="utf-8")
    marker = source.index(r"\label{" + label + "}")
    environment = "longtable" if label == "tab:supp-supply" else "table"
    return source[marker:source.index(r"\end{" + environment + "}", marker)]


def numeric_rows(tex):
    """Read displayed numeric row values, retaining signs and scientific notation."""
    rows = Counter()
    for line in tex.splitlines():
        if line.startswith("%") or " & " not in line:
            continue
        body = line.split(" & ", 1)[1]
        body = re.sub(r"\\multicolumn\{\d+\}\{[^}]*\}\{", "", body)
        body = re.sub(r"([0-9.]+)\\times10\^\{(-?\d+)\}", r"\1e\2", body)
        values = re.findall(r"[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?", body)
        if values:
            rows[tuple(str(Decimal(value).normalize()) for value in values)] += 1
    return rows


def compare_csv(reference, regenerated):
    size = 30_000
    # Retaining text dtypes in mixed EIA records avoids inconsistent inference
    # between chunks. Comparison otherwise preserves file row and column order.
    kwargs = {"dtype": {"period_local": "str"}} if reference.name == "eia930_aux_panel.csv" else {}
    with pd.read_csv(reference, chunksize=size, **kwargs) as before, pd.read_csv(regenerated, chunksize=size, **kwargs) as after:
        total_rows = 0
        max_delta = 0.0
        for a, b in zip_longest(before, after):
            if a is None or b is None:
                raise AssertionError("different number of rows")
            if reference.name == "dsar_main_contrast.csv":
                a, b = a.drop(columns="prediction_source"), b.drop(columns="prediction_source")
            pd.testing.assert_frame_equal(a, b, check_dtype=False, check_exact=False, rtol=1e-10, atol=1e-12)
            numeric = a.select_dtypes(include="number").columns.intersection(b.select_dtypes(include="number").columns)
            if len(a) and len(numeric):
                delta = (a[numeric] - b[numeric]).abs().max().max()
                if pd.notna(delta):
                    max_delta = max(max_delta, float(delta))
            total_rows += len(a)
    return {"rows": total_rows, "max_absolute_numeric_delta": max_delta}


def collect_directory(before, after, excluded=()):
    rows = {}
    for reference in sorted(before.glob("*.csv")):
        if reference.name in excluded:
            continue
        regenerated = after / reference.name
        try:
            detail = compare_csv(reference, regenerated)
        except (AssertionError, FileNotFoundError, ValueError) as exc:
            detail = {"difference": str(exc)[:1800]}
        rows[relative(regenerated)] = detail
    return rows


def compare_tables():
    rows = {}
    for name, (filename, label) in TABLES.items():
        reference = numeric_rows(published_table(filename, label))
        new_path = RESULTS_NEW / "legacy" / "tables" / f"{name}.tex"
        generated = numeric_rows(new_path.read_text(encoding="utf-8"))
        rows[name] = {
            "published_rows": sum(reference.values()),
            "unmatched_published": list((reference - generated).elements()),
            "unmatched_generated": list((generated - reference).elements()),
        }
    return rows


def check_utc():
    """Check the claims printed together in the UTC review paragraph set."""
    main = RESULTS_NEW / "utc"
    mech = main / "mechanisms"
    checks = {}

    def compare(folder, name, key, value, cells):
        row = pd.read_csv(folder / name).set_index(key).loc[value]
        printed = {c: format(row[c], spec) for c, (spec, _) in cells.items()}
        expected = {c: text for c, (_, text) in cells.items()}
        checks[value] = {"rendered": printed, "matches_paper": printed == expected}

    compare(main, "main_contrasts.csv", "sample", "all_events", {
        "dry_mean_h": (".2f", "15.10"), "humid_mean_h": (".2f", "11.37"),
        "difference_h": (".2f", "3.73"), "ci_low_95_h": (".2f", "1.30"),
        "ci_high_95_h": (".2f", "6.08"), "permutation_p_two_sided": (".5f", "0.00315")})
    for filename, value, expected in [
        ("independent_validation_results.csv", "2025_time_out", ("2.21", "-2.50", "6.73")),
        ("validation_leave_one_ba.csv", "leave_out_NYIS", ("-1.34", "-4.10", "1.42")),
    ]:
        compare(main, filename, "analysis", value, dict(zip(
            ["dry_minus_humid_h", "bootstrap_ci_low_h", "bootstrap_ci_high_h"],
            ((".2f", v) for v in expected), strict=True)))
    compare(mech, "f1_f3_mediation_robustness.csv", "analysis", "F1_main_capped", {
        "indirect": (".2f", "4.34"), "event_boot_ci_low": (".2f", "1.32"),
        "event_boot_ci_high": (".2f", "7.03")})
    for value, coef, p in [("F2_recovery_main", "2.32", "0.132"), ("F2_GHCNh_station_peak", "1.68", "0.063")]:
        compare(mech, "f2_interaction_robustness.csv", "analysis", value,
                {"coef": (".2f", coef), "p_holm_family": (".3f", p)})
    compare(mech, "b4_intensity_mitigation.csv", "analysis", "B4_NASA_peak_intensity", {
        "gap_change_q25_q75": (".2f", "4.16"), "gap_change_boot_ci_low": (".2f", "0.31"),
        "gap_change_boot_ci_high": (".2f", "8.03")})
    compare(mech, "b3_relief_equivalence.csv", "analysis", "B3_GHCNh_WBT_6h", {
        "shrink_boot_ci_low": (".2f", "-0.66"), "shrink_boot_ci_high": (".2f", "4.90")})
    aux = pd.read_csv(mech / "eia930_aux_regressions.csv")
    row = aux[aux["analysis"].eq("aux_post6_anomaly") & aux["term"].str.contains(r"\[T\.humid\]")].iloc[0]
    observed = [format(row[k], ".3f" if k == "p" else ".2f") for k in ("coef", "ci_low", "ci_high", "p")]
    checks["aux_post6_anomaly_humid"] = {"rendered": observed, "matches_paper": observed == ["-0.16", "-3.00", "2.68", "0.911"]}
    return checks


def main():
    csv_checks = {}
    for branch in ("common", "legacy", "utc"):
        csv_checks.update(collect_directory(DATA_REFERENCE / branch, DATA_NEW / branch))
    for branch in ("legacy", "utc"):
        csv_checks.update(collect_directory(REFERENCE / branch, RESULTS_NEW / branch))
        csv_checks.update(collect_directory(REFERENCE / branch / "mechanisms", RESULTS_NEW / branch / "mechanisms",
                                            excluded={"mechanism_results.csv"}))
    csv_checks.update(collect_directory(REFERENCE / "figure_data", RESULTS_NEW / "legacy" / "figure_data"))
    tables = compare_tables()
    utc = check_utc()
    legacy_regression = pd.read_csv(RESULTS_NEW / "legacy" / "main_regression.csv")
    humid_row = legacy_regression[legacy_regression["term"].str.endswith("[T.humid]")].iloc[0]
    known = {
        "location": "Main Section 4.2, humid group HC3 standard error",
        "main_text": "1.886",
        "supplementary_table_S2": "1.887",
        "recomputed_at_three_decimals": format(humid_row["std_error_HC3"], ".3f"),
        "recomputed_unrounded": float(humid_row["std_error_HC3"]),
    }
    payload = {"csv": csv_checks, "table_cells": tables, "utc_display": utc,
               "known_manuscript_difference": known}
    path = RESULTS_NEW / "comparison.json"
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    count = sum("difference" in result for result in csv_checks.values())
    table_count = sum(bool(t["unmatched_published"] or t["unmatched_generated"]) for t in tables.values())
    utc_count = sum(not result["matches_paper"] for result in utc.values())
    print(f"CSV files compared: {len(csv_checks)} ({count} differ)")
    print(f"Table cell sets compared: {len(tables)} ({table_count} differ)")
    print(f"UTC display checks: {len(utc)} ({utc_count} differ)")
    print(relative(path))
    return int(count + table_count + utc_count > 0)


if __name__ == "__main__":
    sys.exit(main())
