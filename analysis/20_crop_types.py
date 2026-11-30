"""Crop-type phase test: does each crop dry faster when its soil is bare?

If the faster 9 km wet-stage loss over cropland (18, 19) is surface drying of exposed soil, it should
follow each crop's bare season:
    winter small grains (winter wheat, rye; canopy Apr-Jun, harvested Jun-Jul, bare Jul-Sep)
    summer row crops   (corn, soybean, sorghum, cotton, sunflower; bare Apr-May, canopy Jul-Aug)
    spring small grains (spring wheat, durum, barley, oats; bare Apr-May, harvested Aug)
    fallow / idle      (bare or weedy all season)
    alfalfa            (perennial cover)
Shares come from CDL 2017, 2019 and 2021 (Planetary Computer, 240 m overview, nearest neighbour),
averaged over years, for the 15,119 cells of the local FE sample (19). The FE model replaces the
crop - grass contrast with the shares of each type (grass and the remainder as reference):
    ln k = sum_t b_t * f_t + covariates + 1 degree block FE;  exp(b_t) = all-type-t / all-grass
with the 2 degree block bootstrap.

Outputs: data/processed/cell_crop_types_conus.csv, crop_type_phase.csv
Run:     python analysis/20_crop_types.py
"""

from __future__ import annotations

import os
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import planetary_computer as pc
import pystac_client
import rasterio
from pyproj import Transformer
from rasterio.enums import Resampling

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
CACHE = DATA / "cdl_types_conus"
YEARS, OV = (2017, 2019, 2021), 8
EASE_RES, EASE_X0, EASE_Y0, EASE_NCOL = 9008.055210146, -17367530.44516138, 7314540.830638505, 3856
TYPES = {"winter": [24, 26, 27, 225, 236, 238], "summer": [1, 2, 4, 5, 6, 12, 13, 239, 240, 241, 254],
         "spring": [21, 22, 23, 28], "fallow": [61], "alfalfa": [36],
         "grass": [37, 62, 152, 171, 176, 181]}
LUT = np.zeros(256, np.uint8)  # 0 other
for i, (k, v) in enumerate(TYPES.items(), 1):
    LUT[v] = i
COV = ["sand", "clay", "ppt", "tmean", "vpdmax"]
rng = np.random.default_rng(20261113)


def tile(key: str, href: str, year: int) -> pd.DataFrame:
    f = CACHE / f"{year}_{key}.parquet"
    if f.exists():
        return pd.read_parquet(f)
    for a in range(5):
        try:
            with rasterio.open(pc.sign(href)) as r:
                h, w = r.height // OV, r.width // OV
                a_ = r.read(1, out_shape=(h, w), resampling=Resampling.nearest)
                t = r.transform * r.transform.scale(r.width / w, r.height / h)
            break
        except rasterio.errors.RasterioIOError as e:
            print("retry", key, e, flush=True); time.sleep(20 * (a + 1))
    rows, cols = np.nonzero(a_ > 0)
    xs, ys = t.c + (cols + 0.5) * t.a, t.f + (rows + 0.5) * t.e
    ex, ey = Transformer.from_crs(5070, 6933, always_xy=True).transform(xs, ys)
    cell = (np.floor((EASE_Y0 - np.asarray(ey)) / EASE_RES).astype(np.int64) * EASE_NCOL
            + np.floor((np.asarray(ex) - EASE_X0) / EASE_RES).astype(np.int64))
    cls = LUT[a_[rows, cols]]
    d = pd.crosstab(cell, cls).reindex(columns=range(len(TYPES) + 1), fill_value=0)
    d.columns = ["other"] + list(TYPES)
    d.index.name = "cell"
    d.to_parquet(f)
    return d


def shares(cells: pd.Index) -> pd.DataFrame:
    CACHE.mkdir(parents=True, exist_ok=True)
    cat = pystac_client.Client.open("https://planetarycomputer.microsoft.com/api/stac/v1")
    jobs = []
    for y in YEARS:
        for it in cat.search(collections=["usda-cdl"], bbox=[-125, 24.3, -66.5, 49.5], datetime=str(y),
                             query={"usda_cdl:type": {"eq": "cropland"}}).items():
            jobs.append((it.id.split("_", 2)[2], it.assets["cropland"].href, y))
    print(f"{len(jobs)} tile-years", flush=True)
    parts = []
    with ThreadPoolExecutor(8) as ex:
        for i, d in enumerate(ex.map(lambda j: tile(*j), jobs), 1):
            parts.append(d[d.index.isin(cells)])
            if i % 200 == 0:
                print(f"   {i}/{len(jobs)}", flush=True)
    s = pd.concat(parts).groupby(level=0).sum()
    return s.div(s.sum(axis=1), axis=0).add_prefix("p_")


def within(X, y, fe):
    Xd = pd.DataFrame(X).groupby(fe).transform(lambda s: s - s.mean()).to_numpy()
    yd = y - pd.Series(y).groupby(fe).transform("mean").to_numpy()
    return np.linalg.lstsq(Xd, yd, rcond=None)[0]


def fe(d: pd.DataFrame, o: str, types, nb=300):
    d = d[d[o].notna() & (d[o] > 0)]
    fe_ = (np.floor(d.lat) * 1000 + np.floor(d.lon)).to_numpy()
    Z = (d[COV] - d[COV].mean()) / d[COV].std()
    X = np.column_stack([d[f"p_{t}"] for t in types] + [Z[c] for c in COV] + [Z[c] ** 2 for c in COV])
    y = np.log(d[o].to_numpy())
    b = within(X, y, fe_)[:len(types)]
    blk = (np.floor(d.lat / 2) * 1000 + np.floor(d.lon / 2)).to_numpy()
    ub = np.unique(blk); idx = {k: np.flatnonzero(blk == k) for k in ub}
    bs = np.array([within(X[ii], y[ii], fe_[ii])[:len(types)] for ii in
                   (np.concatenate([idx[k] for k in rng.choice(ub, ub.size)]) for _ in range(nb))])
    lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
    return [{"outcome": o, "type": t, "cells": len(d), "ratio": np.exp(b[i]), "ci_lo": np.exp(lo[i]),
             "ci_hi": np.exp(hi[i])} for i, t in enumerate(types)]


def main() -> None:
    d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
    f = PROC / "cell_crop_types_conus.csv"
    if not f.exists():
        shares(d.index).to_csv(f, float_format="%.4f")
    d = d.join(pd.read_csv(f).set_index("cell"))
    types = ["winter", "summer", "spring", "fallow", "alfalfa"]
    print(d[[f"p_{t}" for t in types + ["grass", "other"]]].describe().round(3).to_string(), flush=True)
    recs = []
    for o in ["k_wet_all", "k_wet_MAM", "k_wet_JJA", "k_wet_SON", "k_dry_all"] + [f"k_wet_m{m:02d}" for m in range(4, 11)]:
        r = fe(d, o, types); recs += r
        print(pd.DataFrame(r).round(3).to_string(index=False, header=False), flush=True)
    res = pd.DataFrame(recs)
    res.to_csv(PROC / "crop_type_phase.csv", index=False, float_format="%.4f")
    print(res.pivot(index="outcome", columns="type", values="ratio").round(3).to_string())


if __name__ == "__main__":
    main()
