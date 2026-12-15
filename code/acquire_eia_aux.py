#!/usr/bin/env python3
"""Acquire EIA-930 demand/forecast/generation/interchange auxiliaries.

The parent pilot used only type=D demand.  This companion download retrieves
the official EIA-930 type codes D, DF, NG and TI for the same six BAs and years
so supply shocks and forecast error can be audited in mechanism work.  Raw
responses are retained; no values are imputed.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
import time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import pandas as pd

from acquire_data import BA_TZ


from repo_paths import ALIGNMENT, PROCESSED, RAW, relative, require_cached

AUX_RAW = RAW / "eia930_aux"
OUT = PROCESSED
URL = "https://api.eia.gov/v2/electricity/rto/region-data/data/"
BAS = ["ERCO", "MISO", "PJM", "CISO", "SWPP", "NYIS"]
TYPES = ["D", "DF", "NG", "TI"]


def fetch(ba: str, year: int, api_key: str, retries: int = 8) -> Path:
    out = AUX_RAW / f"eia930_aux_{ba}_{year}.json"
    if out.exists() and out.stat().st_size > 100:
        return out
    require_cached(out)
    rows: list[dict] = []
    offset = 0
    while True:
        params: list[tuple[str, str]] = [
            ("api_key", api_key), ("frequency", "hourly"), ("data[0]", "value"),
            ("facets[respondent][]", ba), ("start", f"{year}-01-01T00"),
            ("end", f"{year}-12-31T23"), ("sort[0][column]", "period"),
            ("sort[0][direction]", "asc"), ("offset", str(offset)), ("length", "5000"),
        ]
        params.extend(("facets[type][]", typ) for typ in TYPES)
        url = URL + "?" + urlencode(params)
        payload = None
        last = None
        for attempt in range(retries):
            try:
                req = Request(url, headers={"User-Agent": "research-idea-reproducible-pipeline/1.0"})
                with urlopen(req, timeout=180) as response:
                    payload = json.loads(response.read().decode("utf-8"))
                break
            except Exception as exc:
                last = exc
                time.sleep(min(2.0 * (attempt + 1), 15.0))
        if payload is None:
            raise RuntimeError(f"EIA auxiliary request failed for {ba} {year}: {last!r}")
        if "error" in payload:
            raise RuntimeError(f"EIA auxiliary API error for {ba} {year}: {payload['error']}")
        response = payload.get("response", {})
        page = response.get("data", [])
        rows.extend(page)
        total = int(response.get("total", len(rows)))
        if not page or len(rows) >= total:
            break
        offset += len(page)
        time.sleep(.15)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"response": {"total": len(rows), "data": rows}}, ensure_ascii=False), encoding="utf-8")
    return out


def tidy(path: Path, ba: str) -> pd.DataFrame:
    d = json.loads(path.read_text(encoding="utf-8"))["response"]["data"]
    x = pd.DataFrame(d)
    if x.empty:
        return x
    x["ba"] = ba
    x["period_local"] = x["period"]
    hours = pd.to_datetime(x["period"], format="%Y-%m-%dT%H", errors="coerce")
    if ALIGNMENT == "legacy":
        hours = hours.dt.tz_localize(BA_TZ[ba], ambiguous="NaT", nonexistent="NaT")
    else:
        hours = hours.dt.tz_localize("UTC")
    x["period"] = hours.dt.tz_convert("UTC")
    x["value"] = pd.to_numeric(x["value"], errors="coerce")
    return x[["ba", "period", "period_local", "type", "type-name", "value", "value-units"]]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--start-year", type=int, default=2022)
    ap.add_argument("--end-year", type=int, default=2025)
    ap.add_argument("--api-key", default=os.environ.get("EIA_API_KEY", "DEMO_KEY"))
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()
    AUX_RAW.mkdir(parents=True, exist_ok=True); OUT.mkdir(parents=True, exist_ok=True)
    frames = []
    files = []
    jobs = [(ba, year) for ba in BAS for year in range(args.start_year, args.end_year + 1)]
    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
        futs = {pool.submit(fetch, ba, year, args.api_key): (ba, year) for ba, year in jobs}
        paths = []
        for fut in as_completed(futs):
            paths.append(fut.result())
    for path in sorted(paths):
        ba = path.name.split("_")[2]
        files.append(relative(path)); frames.append(tidy(path, ba))
    x = pd.concat(frames, ignore_index=True).drop_duplicates(["ba", "period", "type"])
    x = x.sort_values(["ba", "period", "type"]).reset_index(drop=True)
    x.to_csv(OUT / "eia930_aux_panel.csv", index=False)
    wide = x.pivot_table(index=["ba", "period"], columns="type", values="value", aggfunc="first").reset_index()
    wide = wide.rename(columns={"D": "demand_mwh", "DF": "forecast_mwh", "NG": "net_generation_mwh", "TI": "total_interchange_mwh"})
    if {"demand_mwh", "forecast_mwh"}.issubset(wide.columns):
        wide["forecast_error_mwh"] = wide["demand_mwh"] - wide["forecast_mwh"]
        wide["abs_forecast_error_mwh"] = wide["forecast_error_mwh"].abs()
    if {"demand_mwh", "net_generation_mwh", "total_interchange_mwh"}.issubset(wide.columns):
        wide["balance_residual_mwh"] = wide["net_generation_mwh"] - wide["demand_mwh"] - wide["total_interchange_mwh"]
    wide.to_csv(OUT / "eia930_aux_panel_wide.csv", index=False)
    facet_meta = AUX_RAW / "eia930_aux_type_codes.json"
    # A separately retained facet response documents the official type codes;
    # it is not part of the row-counted yearly downloads.
    if facet_meta.exists():
        files.append(relative(facet_meta))
    manifest = {"url": URL, "types": TYPES, "bas": BAS, "years": [args.start_year, args.end_year], "workers": args.workers, "rows_long": int(len(x)), "rows_wide": int(len(wide)), "raw_files": files, "facet_metadata": relative(facet_meta) if facet_meta.exists() else None, "processed_long": relative(OUT / "eia930_aux_panel.csv"), "processed_wide": relative(OUT / "eia930_aux_panel_wide.csv"), "alignment": ALIGNMENT, "legacy_dst_localization": ALIGNMENT == "legacy"}
    (OUT / "eia930_aux_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(manifest, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
