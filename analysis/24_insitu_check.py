"""In-situ check of the 9 km result: do 5 cm sensors under cropland lose wet-stage water faster than
under grassland, and is the excess in the first days after rain?

Stations: CONUS SCAN (17; daily SMS at 2 in = 5 cm) and Great Plains USCRN (03; 5 cm). Land cover at
each station from CDL 2017-2021 (Planetary Computer usda-cdl, 30 m), classed as in 01:
    pix_crop   share of the 5 years in which the station pixel is crop
    ring_crop  mean crop share within 250 m (5 years)
    ring_grass mean grass share within 250 m
A station is "crop" if pix_crop >= 0.6 and "grass" if the pixel is grass in >= 3 of 5 years.
Caveat: SCAN sensors often sit in a small sod plot inside or beside a field; the 30 m pixel and
the 250 m ring bracket that.

5 cm metrics (warm season, April-October, same rules as 05/09/21): theta_w = 1st percentile;
theta_rel = (theta - theta_w) / (theta_p95 - theta_w); k = loss / (theta - theta_w) in the wet band
(theta_rel > 0.7): all pairs, pairs starting 0-1 d after the wetting (early) and >= 2 d (late).

Contrast: OLS of ln k on crop (1/0) + climate (ppt, vpdmax, tmean) + texture (sand, clay where
measured), station bootstrap (2000 draws). Reported as exp(b), crop / grass.

Outputs: data/processed/station_landcover.csv, insitu_check.csv
Run:     python analysis/24_insitu_check.py
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import planetary_computer as pc
import pystac_client
import rasterio
from pyproj import Transformer
from rasterio.windows import Window

HERE = Path(__file__).parent


def load(name, f):
    spec = importlib.util.spec_from_file_location(name, HERE / f)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


m01 = load("m01", "01_greatplains_feasibility.py")
m05 = load("m05", "05_drydowns.py")
m06 = load("m06", "06_station_drydowns.py")
PROC = m05.PROC
YEARS = range(2017, 2022)
rng = np.random.default_rng(20261117)
cat = pystac_client.Client.open("https://planetarycomputer.microsoft.com/api/stac/v1")
to5070 = Transformer.from_crs(4326, 5070, always_xy=True)


def landcover(lat: float, lon: float) -> dict:
    x, y = to5070.transform(lon, lat)
    pix, crop, grass = [], [], []
    for yr in YEARS:
        items = list(cat.search(collections=["usda-cdl"], intersects={"type": "Point", "coordinates": [lon, lat]},
                                datetime=str(yr), query={"usda_cdl:type": {"eq": "cropland"}}).items())
        if not items:
            continue
        with rasterio.open(pc.sign(items[0].assets["cropland"].href)) as r:
            row, col = r.index(x, y)
            a = r.read(1, window=Window(col - 8, row - 8, 17, 17), boundless=True, fill_value=0)
        c = m01.LUT[a]
        yy, xx = np.mgrid[-8:9, -8:9]
        ring = (np.hypot(yy, xx) * 30 <= 250) & (a > 0)
        pix.append(int(c[8, 8]))
        crop.append(float((c[ring] == 1).mean())); grass.append(float((c[ring] == 2).mean()))
    pix = np.array(pix)
    return {"pix_crop": float((pix == 1).mean()), "pix_grass": float((pix == 2).mean()),
            "ring_crop": float(np.mean(crop)), "ring_grass": float(np.mean(grass)), "cdl_years": len(pix)}


def k_metrics(s: pd.Series) -> dict:
    s = s[s.index >= "2015-03-31"]
    t = ((s.index - s.index[0]).days).to_numpy(); th = s.to_numpy(float); mo = s.index.month.to_numpy()
    thw, thp = np.percentile(th, 1) - 0.005, np.percentile(th, 95)
    allk, early, late = [], [], []
    for e in m05.events_for(t, th, None, None):
        if not 4 <= mo[e[0]] <= 10:
            continue
        for a, b in zip(e[:-1], e[1:]):
            mid = (th[a] + th[b]) / 2
            if (mid - thw) / (thp - thw) <= 0.7 or th[b] >= th[a]:
                continue
            k = (th[a] - th[b]) / (t[b] - t[a]) / max(mid - thw, 0.005)
            allk.append(k); (early if t[a] - t[e[0]] <= 1 else late).append(k)
    f = lambda v: float(np.median(v)) if len(v) >= 8 else np.nan
    return {"k5_wet": f(allk), "k5_early": f(early), "k5_late": f(late), "n_wet": len(allk)}


def contrast(d, y, xs, nb=2000):
    e = d.dropna(subset=[y] + xs)
    e = e[e[y] > 0]
    Z = (e[xs] - e[xs].mean()) / e[xs].std()
    X = np.column_stack([np.ones(len(e)), e.crop.to_numpy(float)] + [Z[c] for c in xs])
    yy = np.log(e[y].to_numpy())
    b = np.linalg.lstsq(X, yy, rcond=None)[0][1]
    bs = []
    for _ in range(nb):
        i = rng.integers(0, len(e), len(e))
        if e.crop.iloc[i].nunique() < 2:
            continue
        bs.append(np.linalg.lstsq(X[i], yy[i], rcond=None)[0][1])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return {"outcome": y, "controls": "+".join(xs) or "-", "n_crop": int(e.crop.sum()), "n_grass": int((1 - e.crop).sum()),
            "ratio": np.exp(b), "ci_lo": np.exp(lo), "ci_hi": np.exp(hi)}


def main() -> None:
    scan = pd.read_csv(PROC / "scan_national_stations.csv")[["id", "name", "lat", "lon", "sand", "clay", "ppt", "vpdmax", "tmean", "ap"]]
    scan["network"] = "SCAN"
    us = pd.read_csv(PROC / "stations.csv", dtype={"id": str})
    us = us[us.network == "USCRN"][["network", "id", "name", "lat", "lon"]]
    st = pd.concat([scan, us], ignore_index=True)
    f = PROC / "station_landcover.csv"
    if f.exists():
        lc = pd.read_csv(f, dtype={"id": str})
    else:
        rows = []
        for r in st.itertuples():
            try:
                rows.append({"id": r.id, **landcover(r.lat, r.lon)})
            except Exception as e:  # noqa: BLE001
                print("   landcover failed", r.id, e, flush=True)
        lc = pd.DataFrame(rows); lc.to_csv(f, index=False, float_format="%.3f")
    st = st.merge(lc, on="id")
    km = []
    for r in st.itertuples():
        try:
            s = m06.uscrn_series(r.name) if r.network == "USCRN" else m06.scan_series(r.id)
            km.append({"id": r.id, **k_metrics(s)})
        except Exception as e:  # noqa: BLE001
            print("   series failed", r.id, e, flush=True)
    st = st.merge(pd.DataFrame(km), on="id")
    if st[["ppt", "vpdmax", "tmean"]].isna().any().any():  # USCRN: PRISM at the station from 17
        m17 = load("m17", "17_scan_national_anchor.py")
        miss = st.ppt.isna()
        st.loc[miss, ["ppt", "tmean", "vpdmax"]] = m17.climate(st[miss].drop(columns=["ppt", "tmean", "vpdmax"]))[["ppt", "tmean", "vpdmax"]].to_numpy()
    st["crop"] = np.where(st.pix_crop >= 0.6, 1, np.where(st.pix_grass >= 0.6, 0, np.nan))
    st.to_csv(PROC / "insitu_stations.csv", index=False, float_format="%.5f")
    d = st.dropna(subset=["crop"])
    print(d.groupby(["network", "crop"]).size().to_string(), flush=True)
    recs = []
    for y in ("k5_wet", "k5_early", "k5_late"):
        for xs in ([], ["ppt", "vpdmax", "tmean"], ["ppt", "vpdmax", "tmean", "sand", "clay"]):
            recs.append(contrast(d, y, xs)); print(recs[-1], flush=True)
    # ring version: continuous crop share within 250 m among all stations
    e = st.dropna(subset=["k5_wet", "ppt", "vpdmax", "tmean"])
    for y in ("k5_wet", "k5_early", "k5_late"):
        ee = e.dropna(subset=[y]); ee = ee[ee[y] > 0]
        rho = pd.Series(np.log(ee[y])).rank().corr(pd.Series(ee.ring_crop - ee.ring_grass).rank())
        recs.append({"outcome": y, "controls": "spearman ring_crop-ring_grass", "n_crop": len(ee), "ratio": rho})
    res = pd.DataFrame(recs)
    res.to_csv(PROC / "insitu_check.csv", index=False, float_format="%.6f")
    print(res.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
