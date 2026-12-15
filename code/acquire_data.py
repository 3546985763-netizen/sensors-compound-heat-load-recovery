#!/usr/bin/env python3
"""Acquire a small, reproducible real-data panel for the selected Idea.

The script intentionally downloads only the 2022--2025 hourly observations needed
for the pilot panel (six EIA balancing authorities and one NASA POWER point per
authority).  It does not fabricate missing values.  Raw API responses are kept
under data/raw and the tidy joined panel is written under data/processed.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path
from typing import Iterable
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import pandas as pd


from repo_paths import ALIGNMENT, PROCESSED, RAW, require_cached

EIA_URL = "https://api.eia.gov/v2/electricity/rto/region-data/data/"
NASA_URL = "https://power.larc.nasa.gov/api/temporal/hourly/point"

# Representative coordinates are deliberately documented and kept fixed.  They
# are used as a common NASA point exposure for the pilot; the final polygon-weighted
# construction can replace them once the complete BA boundary crosswalk is frozen.
BA_POINTS = {
    "ERCO": (-97.5, 30.3),  # Texas
    "MISO": (-89.5, 39.8),  # Midwest
    "PJM": (-77.5, 39.0),   # Mid-Atlantic
    "CISO": (-119.5, 36.8), # California
    "SWPP": (-97.5, 35.5),  # Southwest Power Pool (EIA respondent code)
    "NYIS": (-74.5, 42.8),  # New York
}

BA_TZ = {
    "ERCO": "America/Chicago",
    "MISO": "America/Chicago",
    "PJM": "America/New_York",
    "CISO": "America/Los_Angeles",
    "SWPP": "America/Chicago",
    "NYIS": "America/New_York",
}


def get_json(url: str, timeout: int = 180) -> dict:
    req = Request(url, headers={"User-Agent": "research-idea-reproducible-pipeline/1.0"})
    with urlopen(req, timeout=timeout) as response:
        return json.loads(response.read().decode("utf-8"))


def years(start: int, end: int) -> Iterable[int]:
    return range(start, end + 1)


def fetch_eia(ba: str, year: int, api_key: str, sleep: float = 0.15) -> Path:
    out = RAW / f"eia930_{ba}_{year}.json"
    if out.exists() and out.stat().st_size > 100:
        return out
    require_cached(out)
    rows: list[dict] = []
    offset = 0
    while True:
        query = {
            "api_key": api_key,
            "frequency": "hourly",
            "data[0]": "value",
            "facets[respondent][]": ba,
            "facets[type][]": "D",
            "start": f"{year}-01-01T00",
            "end": f"{year}-12-31T23",
            "sort[0][column]": "period",
            "sort[0][direction]": "asc",
            "offset": str(offset),
            "length": "5000",
        }
        payload = get_json(EIA_URL + "?" + urlencode(query))
        response = payload.get("response", {})
        page = response.get("data", [])
        rows.extend(page)
        total = int(response.get("total", len(rows)))
        if not page or len(rows) >= total:
            break
        offset += len(page)
        time.sleep(sleep)
    out.write_text(json.dumps({"response": {"total": len(rows), "data": rows}}, ensure_ascii=False), encoding="utf-8")
    return out


def fetch_nasa(ba: str, year: int, lon: float, lat: float, sleep: float = 0.15) -> Path:
    out = RAW / f"nasa_power_{ba}_{year}.json"
    if out.exists() and out.stat().st_size > 100:
        return out
    require_cached(out)
    query = {
        # NASA POWER returns the bias-corrected precipitation field under
        # PRECTOTCORR even when the uncorrected alias is requested.
        "parameters": "T2M,RH2M,WS10M,PRECTOTCORR",
        "community": "SB",
        "longitude": str(lon),
        "latitude": str(lat),
        "start": f"{year}0101",
        "end": f"{year}1231",
        "format": "JSON",
        "time-standard": "UTC",
    }
    payload = get_json(NASA_URL + "?" + urlencode(query))
    out.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")
    time.sleep(sleep)
    return out


def tidy_eia(path: Path, ba: str) -> pd.DataFrame:
    payload = json.loads(path.read_text(encoding="utf-8"))
    frame = pd.DataFrame(payload["response"]["data"])
    if frame.empty:
        return frame
    frame["ba"] = ba
    hours = pd.to_datetime(frame["period"], format="%Y-%m-%dT%H", errors="coerce")
    if ALIGNMENT == "legacy":
        # Historical reinterpretation of UTC labels, retained for the manuscript figures.
        hours = hours.dt.tz_localize(BA_TZ[ba], ambiguous="NaT", nonexistent="NaT")
    else:
        hours = hours.dt.tz_localize("UTC")
    frame["period"] = hours.dt.tz_convert("UTC")
    frame = frame.dropna(subset=["period"])
    frame["load_mwh"] = pd.to_numeric(frame["value"], errors="coerce")
    return frame[["ba", "period", "load_mwh", "respondent-name"]]


def tidy_nasa(path: Path, ba: str) -> pd.DataFrame:
    payload = json.loads(path.read_text(encoding="utf-8"))
    params = payload.get("properties", {}).get("parameter", {})
    if not params:
        return pd.DataFrame()
    frame = pd.DataFrame(params)
    frame.index = pd.to_datetime(frame.index, format="%Y%m%d%H", utc=True)
    frame = frame.rename_axis("period").reset_index()
    frame["ba"] = ba
    # NASA names are retained verbatim and units are documented in the inventory.
    frame = frame.rename(columns={"PRECTOTCORR": "PRECTOT"})
    return frame[["ba", "period", "T2M", "RH2M", "WS10M", "PRECTOT"]]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--start-year", type=int, default=2022)
    parser.add_argument("--end-year", type=int, default=2025)
    parser.add_argument("--bas", nargs="+", default=list(BA_POINTS))
    parser.add_argument("--api-key", default=os.environ.get("EIA_API_KEY", "DEMO_KEY"))
    args = parser.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    PROCESSED.mkdir(parents=True, exist_ok=True)

    eia_frames: list[pd.DataFrame] = []
    weather_frames: list[pd.DataFrame] = []
    for ba in args.bas:
        if ba not in BA_POINTS:
            raise ValueError(f"Unknown BA {ba}; choose from {sorted(BA_POINTS)}")
        lon, lat = BA_POINTS[ba]
        for year in years(args.start_year, args.end_year):
            eia_path = fetch_eia(ba, year, args.api_key)
            nasa_path = fetch_nasa(ba, year, lon, lat)
            eia_frames.append(tidy_eia(eia_path, ba))
            weather_frames.append(tidy_nasa(nasa_path, ba))

    eia = pd.concat(eia_frames, ignore_index=True).drop_duplicates(["ba", "period"])
    weather = pd.concat(weather_frames, ignore_index=True).drop_duplicates(["ba", "period"])
    panel = eia.merge(weather, on=["ba", "period"], how="inner", validate="one_to_one")
    panel = panel.sort_values(["ba", "period"]).reset_index(drop=True)
    panel.to_csv(PROCESSED / "eia_nasa_hourly_panel.csv", index=False)
    # A compact machine-readable manifest makes the acquisition auditable.
    manifest = {
        "download_date_utc": pd.Timestamp.utcnow().isoformat(),
        "years": [args.start_year, args.end_year],
        "alignment": ALIGNMENT,
        "bas": args.bas,
        "eia_api": EIA_URL,
        "nasa_api": NASA_URL,
        "rows_eia": int(len(eia)),
        "rows_weather": int(len(weather)),
        "rows_joined": int(len(panel)),
        "columns": list(panel.columns),
    }
    (PROCESSED / "acquisition_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(manifest, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
