"""Extract Aqua MODIS daytime land surface temperature (MYD11A1 v061, ~13:30 local, 1 km) for the 15,119 cells of
the local FE sample, Apr-Oct 2015-2021 (the CDL years of the crop-type analysis).

Each 9 km EASE2 cell is represented by a 9 x 9 grid of points 1 km apart around its centre (EASE2 metres), mapped to
MODIS sinusoidal tile/row/col. Pixels are kept when QC_Day bits 0-1 <= 1 (LST produced) and bits 6-7 <= 1 (LST
error <= 2 K); the cell value is the mean of the valid pixels when at least 41 of the 81 are valid, else NaN.
Source: Microsoft Planetary Computer collection modis-11A1-061 (COGs), hrefs signed at read time.

Outputs: $GEODERMA_DATA/lst_aqua/{YYYY}.npz (dates, lst[days, cells] in K), cells.json
Run:     python analysis/30a_lst_extract.py
"""

from __future__ import annotations

import datetime as dt
import importlib.util
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import planetary_computer as pc
import pystac_client
import rasterio
from pyproj import Transformer

HERE = Path(__file__).parent


def load(n, f):
    s = importlib.util.spec_from_file_location(n, HERE / f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


m19 = load("m19", "19_why_faster.py")
PROC, DATA = m19.PROC, m19.DATA
OUT = DATA / "lst_aqua"
YEARS = range(2015, 2022)
R = 6371007.181
TILE = 1111950.5197665
PIX = TILE / 1200
X0, Y0 = -20015109.355798, 10007554.677899
MINVALID = 41


def pixel_map(d: pd.DataFrame) -> pd.DataFrame:
    to_ease = Transformer.from_crs(4326, 6933, always_xy=True)
    to_ll = Transformer.from_crs(6933, 4326, always_xy=True)
    x, y = to_ease.transform(d.lon.to_numpy(), d.lat.to_numpy())
    off = np.arange(-4, 5) * 1000.0
    ox, oy = np.meshgrid(off, off)
    px = (x[:, None] + ox.ravel()[None]).ravel(); py = (y[:, None] + oy.ravel()[None]).ravel()
    lon, lat = to_ll.transform(px, py)
    sx = R * np.radians(lon) * np.cos(np.radians(lat)); sy = R * np.radians(lat)
    h = np.floor((sx - X0) / TILE).astype(int); v = np.floor((Y0 - sy) / TILE).astype(int)
    col = np.floor((sx - (X0 + h * TILE)) / PIX).astype(int); row = np.floor(((Y0 - v * TILE) - sy) / PIX).astype(int)
    return pd.DataFrame({"j": np.repeat(np.arange(len(d)), 81), "tile": [f"h{a:02d}v{b:02d}" for a, b in zip(h, v)],
                         "row": np.clip(row, 0, 1199), "col": np.clip(col, 0, 1199)})


def items_for_year(cat, y: int, tiles: set) -> dict:
    out = {}
    for m in range(4, 11):
        end = (dt.date(y, m + 1, 1) - dt.timedelta(days=1)).isoformat()
        s = cat.search(collections=["modis-11A1-061"], bbox=[-125, 24, -66, 50],
                       datetime=f"{y}-{m:02d}-01/{end}", query={"platform": {"eq": "aqua"}})
        for it in s.items():
            a, t = it.id.split(".")[1:3]  # A{YYYY}{DOY}, h..v..
            if t in tiles:
                day = dt.date(int(a[1:5]), 1, 1) + dt.timedelta(days=int(a[5:8]) - 1)
                out[(day, t)] = it
    return out


def read_tile(item, rows, cols):
    sit = pc.sign(item)
    with rasterio.open(sit.assets["LST_Day_1km"].href) as r:
        lst = r.read(1)[rows, cols]
    with rasterio.open(sit.assets["QC_Day"].href) as r:
        qc = r.read(1)[rows, cols]
    ok = (lst > 0) & ((qc & 3) <= 1) & (((qc >> 6) & 3) <= 1)
    return np.where(ok, lst * 0.02, np.nan).astype(np.float32)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
    (OUT / "cells.json").write_text(json.dumps([int(c) for c in d.index]))
    pm = pixel_map(d)
    groups = {t: g for t, g in pm.groupby("tile")}
    print(f"{len(d)} cells, {len(groups)} tiles", flush=True)
    cat = pystac_client.Client.open("https://planetarycomputer.microsoft.com/api/stac/v1")
    for y in YEARS:
        f = OUT / f"{y}.npz"
        if f.exists():
            continue
        items = items_for_year(cat, y, set(groups))
        dates = sorted({k[0] for k in items})
        acc = np.zeros((len(dates), len(d)), np.float32); cnt = np.zeros((len(dates), len(d)), np.int16)
        di = {x: i for i, x in enumerate(dates)}

        def job(key):
            day, t = key; g = groups[t]
            for k in range(4):
                try:
                    return key, read_tile(items[key], g.row.to_numpy(), g.col.to_numpy())
                except Exception as e:  # transient blob / token errors
                    err = e
            print(f"   failed {key}: {err}", flush=True)
            return key, None

        with ThreadPoolExecutor(12) as ex:
            for n, (key, v) in enumerate(ex.map(job, sorted(items))):
                if v is None:
                    continue
                g = groups[key[1]]; i = di[key[0]]; ok = np.isfinite(v)
                np.add.at(acc[i], g.j.to_numpy()[ok], v[ok]); np.add.at(cnt[i], g.j.to_numpy()[ok], 1)
                if n % 500 == 0:
                    print(f"   {y}: {n}/{len(items)}", flush=True)
        lst = np.where(cnt >= MINVALID, acc / np.maximum(cnt, 1), np.nan).astype(np.float32)
        np.savez_compressed(f, dates=np.array(dates, dtype="datetime64[D]"), lst=lst)
        print(f"{y} done: {len(dates)} days, valid share {np.isfinite(lst).mean():.2f}", flush=True)


if __name__ == "__main__":
    main()
