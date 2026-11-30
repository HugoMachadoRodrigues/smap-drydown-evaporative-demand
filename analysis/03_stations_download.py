"""Download in-situ soil moisture from stations inside the EPA Level I Great Plains, 2015-2026.

USCRN (NOAA NCEI, public): hourly02 files per station and year; soil moisture and temperature
    at 5, 10, 20, 50 and 100 cm, precipitation.
SCAN (USDA NRCS AWDB REST API, public): daily soil moisture (SMS, % vol) and soil temperature
    (STO) at 2, 4, 8, 20 and 40 inches, and precipitation (PRCP). Each SCAN station carries the
    code of the NRCS laboratory pedon described at the site (pedonCode), used later for the
    measured soil properties.

Outputs: $GEODERMA_DATA/stations/uscrn/<file>.txt, stations/scan/<triplet>.json,
         data/processed/stations.csv (network, id, name, lat, lon, elevation, pedonCode, years)
Run:     python analysis/03_stations_download.py
"""

from __future__ import annotations

import json
import os
import re
import time
from pathlib import Path

import geopandas as gpd
import pandas as pd
import requests
from shapely.geometry import Point

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
OUT = DATA / "stations"
YEARS = range(2015, 2027)
USCRN = "https://www.ncei.noaa.gov/pub/data/uscrn/products"
AWDB = "https://wcc.sc.egov.usda.gov/awdbRestApi/services/v1"
STATES = ["MT", "ND", "SD", "WY", "NE", "CO", "KS", "OK", "TX", "NM", "MN", "IA", "MO"]
UA = {"User-Agent": "geoderma-cultivation-signature research script"}


def great_plains():
    g = gpd.read_file(ROOT / "data" / "raw" / "ecoregions" / "us_eco_l3.shp")
    g = g[g["NA_L1NAME"].str.upper() == "GREAT PLAINS"].dissolve().to_crs(4326)
    return g.geometry.iloc[0]


def get(url, **kw):
    for a in range(4):
        try:
            r = requests.get(url, headers=UA, timeout=180, **kw)
            r.raise_for_status()
            return r
        except Exception as e:  # noqa: BLE001
            print(f"   retry {a + 1}: {url[:90]} {e}", flush=True)
            time.sleep(10 * (a + 1))
    raise RuntimeError(url)


def uscrn(gp) -> list[dict]:
    st = pd.read_csv(f"{USCRN}/stations.tsv", sep="\t", dtype=str)
    st = st[st["NETWORK"] == "USCRN"]
    st = st[[gp.contains(Point(float(r.LONGITUDE), float(r.LATITUDE))) for r in st.itertuples()]]
    d = OUT / "uscrn"; d.mkdir(parents=True, exist_ok=True)
    listing = {y: set(re.findall(r'CRNH0203-\d{4}-[A-Za-z_0-9.]+?\.txt', get(f"{USCRN}/hourly02/{y}/").text))
               for y in YEARS}
    rows = []
    for r in st.itertuples():
        stem = f"{r.STATE}_{r.LOCATION}_{r.VECTOR}".replace(" ", "_")
        got = []
        for y in YEARS:
            fn = f"CRNH0203-{y}-{stem}.txt"
            if fn not in listing[y]:
                continue
            p = d / fn
            if not p.exists():
                p.write_bytes(get(f"{USCRN}/hourly02/{y}/{fn}").content)
            got.append(y)
        rows.append({"network": "USCRN", "id": r.WBAN, "name": stem, "lat": float(r.LATITUDE),
                     "lon": float(r.LONGITUDE), "elev_m": float(r.ELEVATION) * 0.3048, "pedon": "",
                     "years": f"{min(got)}-{max(got)}" if got else ""})
        print(f"   USCRN {stem}: {len(got)} years", flush=True)
    return rows


def scan(gp) -> list[dict]:
    d = OUT / "scan"; d.mkdir(parents=True, exist_ok=True)
    rows = []
    for s in STATES:
        st = get(f"{AWDB}/stations", params={"stationTriplets": f"*:{s}:SCAN"}).json()
        for x in st:
            if not gp.contains(Point(x["longitude"], x["latitude"])):
                continue
            p = d / f"{x['stationTriplet'].replace(':', '_')}.json"
            if not p.exists():
                data = get(f"{AWDB}/data", params={"stationTriplets": x["stationTriplet"],
                                                   "elements": "SMS:*,STO:*,PRCP", "duration": "DAILY",
                                                   "beginDate": "2015-01-01", "endDate": "2026-11-10"}).json()
                p.write_text(json.dumps(data))
            n = sum(len(e.get("values", [])) for e in json.loads(p.read_text())[0].get("data", [])
                    if e["stationElement"]["elementCode"] == "SMS") if p.stat().st_size > 2 else 0
            rows.append({"network": "SCAN", "id": x["stationTriplet"], "name": x["name"], "lat": x["latitude"],
                         "lon": x["longitude"], "elev_m": (x.get("elevation") or 0) * 0.3048,
                         "pedon": x.get("pedonCode") or "", "years": f"{x['beginDate'][:4]}-", "sms_values": n})
            print(f"   SCAN {x['stationTriplet']} {x['name']}: {n} soil-moisture values, pedon {x.get('pedonCode')}",
                  flush=True)
    return rows


def main() -> None:
    PROC.mkdir(parents=True, exist_ok=True)
    gp = great_plains()
    print("1. USCRN", flush=True)
    rows = uscrn(gp)
    print("2. SCAN", flush=True)
    rows += scan(gp)
    df = pd.DataFrame(rows)
    df.to_csv(PROC / "stations.csv", index=False)
    print(df.groupby("network").size().to_string())
    print(f"   SCAN stations with a lab pedon: {(df['pedon'].astype(str).str.len() > 0).sum()}")


if __name__ == "__main__":
    main()
