#!/usr/bin/env python3
"""Download the planned 2001--2021 NASA POWER climate baseline.

The event panel uses hourly POWER values for 2022--2025.  This separate daily
baseline is used only to describe climate background, so no load or recovery
outcome enters the strata definition.  Raw JSON responses are retained.
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd


from repo_paths import COMMON, RAW, relative, require_cached

OUT = COMMON
URL = "https://power.larc.nasa.gov/api/temporal/daily/point"
POINTS = {
    "ERCO": (-97.5, 30.3), "MISO": (-89.5, 39.8),
    "PJM": (-77.5, 39.0), "CISO": (-119.5, 36.8),
    "SWPP": (-97.5, 35.5), "NYIS": (-74.5, 42.8),
}


def wet_bulb(t: pd.Series, rh: pd.Series) -> pd.Series:
    t = pd.to_numeric(t, errors="coerce")
    h = pd.to_numeric(rh, errors="coerce").clip(1, 100)
    return (t * np.arctan(0.151977 * np.sqrt(h + 8.313659))
            + np.arctan(t + h) - np.arctan(h - 1.676331)
            + 0.00391838 * h ** 1.5 * np.arctan(0.023101 * h) - 4.686035)


def fetch(ba: str, lon: float, lat: float) -> Path:
    path = RAW / f"nasa_power_climate_{ba}_2001_2021.json"
    if path.exists() and path.stat().st_size > 100:
        return path
    require_cached(path)
    q = {"parameters": "T2M,RH2M", "community": "SB", "longitude": str(lon),
         "latitude": str(lat), "start": "20010101", "end": "20211231",
         "format": "JSON", "time-standard": "UTC"}
    req = Request(URL + "?" + urlencode(q), headers={"User-Agent": "research-idea-reproducible-pipeline/1.0"})
    last = None
    for attempt in range(1, 7):
        try:
            with urlopen(req, timeout=180) as r:
                path.write_bytes(r.read())
            break
        except Exception as exc:  # transient POWER/proxy TLS failures are common
            last = exc
            if attempt == 6:
                raise
            time.sleep(float(attempt) * 2.0)
    if not path.exists() or path.stat().st_size <= 100:
        raise RuntimeError(f"NASA baseline response missing for {ba}: {last!r}")
    time.sleep(.5)
    return path


def tidy(path: Path, ba: str) -> pd.DataFrame:
    d = json.loads(path.read_text(encoding="utf-8"))
    params = d["properties"]["parameter"]
    out = pd.DataFrame(params)
    out.index = pd.to_datetime(out.index, format="%Y%m%d", utc=True)
    out = out.rename_axis("date").reset_index()
    out["ba"] = ba
    out["T2M"] = pd.to_numeric(out["T2M"], errors="coerce")
    out["RH2M"] = pd.to_numeric(out["RH2M"], errors="coerce")
    out["wbt_nasa"] = wet_bulb(out["T2M"], out["RH2M"])
    out["year"] = out.date.dt.year
    out["month"] = out.date.dt.month
    out["warm"] = out.month.between(5, 10)
    return out[["ba", "date", "year", "month", "warm", "T2M", "RH2M", "wbt_nasa"]]


def main() -> None:
    RAW.mkdir(parents=True, exist_ok=True); OUT.mkdir(parents=True, exist_ok=True)
    frames = []
    for ba, (lon, lat) in POINTS.items():
        frames.append(tidy(fetch(ba, lon, lat), ba))
    all_d = pd.concat(frames, ignore_index=True)
    all_d.to_csv(OUT / "nasa_climate_baseline_2001_2021_daily.csv", index=False)
    warm = all_d[all_d.warm & all_d.T2M.notna() & all_d.RH2M.notna()]
    summary = (warm.groupby("ba", as_index=False)
               .agg(baseline_warm_days=("date", "size"),
                    baseline_wbt_mean=("wbt_nasa", "mean"),
                    baseline_wbt_p90=("wbt_nasa", lambda x: x.quantile(.90)),
                    baseline_rh_mean=("RH2M", "mean"),
                    baseline_t_mean=("T2M", "mean")))
    summary.to_csv(OUT / "climate_baseline_2001_2021_summary.csv", index=False)
    manifest = {"url": URL, "start": 2001, "end": 2021, "frequency": "daily",
                "parameters": ["T2M", "RH2M"], "bas": list(POINTS),
                "rows": int(len(all_d)), "warm_rows": int(len(warm)),
                "raw_files": [relative(RAW / f"nasa_power_climate_{ba}_2001_2021.json") for ba in POINTS],
                "processed": relative(OUT / "nasa_climate_baseline_2001_2021_daily.csv")}
    (OUT / "climate_baseline_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps({"manifest": manifest, "summary": summary.to_dict("records")}, indent=2, default=str))


if __name__ == "__main__":
    main()
