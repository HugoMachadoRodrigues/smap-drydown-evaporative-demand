"""Feasibility: how much of each SMAP 9 km cell in the Great Plains changed between grassland
and cropland during the SMAP era?

Land cover: USDA NASS Cropland Data Layer (CDL), 2015-2021, read from Microsoft Planetary
Computer at its 120 m overview (nearest neighbour, i.e. a regular 1-in-16 sample of 30 m pixels;
about 5600 samples per 9 km cell). Each sample is classed each year as
    crop   annual and perennial field crops, double crops and fallow/idle cropland
    grass  grassland/pasture, other hay, shrubland
    other  everything else (water, developed, forest, wetland, barren)
A conversion is a stable switch: two years of one class followed by two years of the other.
    expansion    grass, grass -> crop, crop   (first crop year 2017-2020)
    abandonment  crop, crop -> grass, grass   (first grass year 2017-2020; includes CRP enrolment)
Requiring two years on each side removes most one-year CDL confusions between hay, pasture and
crops (cf. Lark et al. 2015, 2020).

Grid: SMAP EASE-Grid 2.0 global 9 km (EPSG:6933, M09). Region: EPA Level I ecoregion Great
Plains (CEC 9.0). For every cell: the land sampled inside the region, and the fraction of it
that expanded, was abandoned, or stayed grass or crop in all seven years.

REGION=conus (region.py): the whole conterminous US (all Level III ecoregions dissolved).

Outputs: data/processed/greatplains_conversion_cells.csv (conus_...), *_summary.csv, figures/qc/*.png
Run:     python analysis/01_greatplains_feasibility.py   (REGION=conus for CONUS)
"""

from __future__ import annotations

import io
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import planetary_computer as pc
import pystac_client
import rasterio
import requests
from pyproj import Transformer
from rasterio.enums import Resampling
from rasterio.features import rasterize

import sys
sys.path.insert(0, str(Path(__file__).parent))
import region  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RAW, PROC, QC = ROOT / "data" / "raw", ROOT / "data" / "processed", ROOT / "figures" / "qc"
YEARS = list(range(2015, 2022))
EVENT_YEARS = range(2017, 2021)
OV = 4  # overview factor: 30 m -> 120 m
ECO_URL = "https://dmap-prod-oms-edc.s3.us-east-1.amazonaws.com/ORD/Ecoregions/us/us_eco_l3.zip"
STAC = "https://planetarycomputer.microsoft.com/api/stac/v1"

# EASE-Grid 2.0 global, 9 km (SMAP M09)
EASE_RES = 9008.055210146
EASE_X0, EASE_Y0 = -17367530.44516138, 7314540.830638505
EASE_NCOL = 3856

GRASS = {37, 62, 152, 171, 176, 181}
CROP = set(range(1, 37)) | set(range(38, 58)) | {61} | set(range(66, 78)) | set(range(204, 255))
LUT = np.zeros(256, np.uint8)  # 0 other, 1 crop, 2 grass, 255 nodata
LUT[list(CROP)] = 1
LUT[list(GRASS)] = 2
LUT[0] = 255


def great_plains() -> gpd.GeoDataFrame:
    d = RAW / "ecoregions"
    shp = d / "us_eco_l3.shp"
    if not shp.exists():
        d.mkdir(parents=True, exist_ok=True)
        r = requests.get(ECO_URL, timeout=300)
        r.raise_for_status()
        zipfile.ZipFile(io.BytesIO(r.content)).extractall(d)
        shp = next(d.rglob("us_eco_l3.shp"))
    g = gpd.read_file(shp)
    if not region.CONUS:  # CONUS: all ecoregions = the conterminous US land area
        g = g[g["NA_L1NAME"].str.upper() == "GREAT PLAINS"]
    return g.dissolve().to_crs(5070)[["geometry"]]


def tiles(gp: gpd.GeoDataFrame) -> dict[str, dict[int, str]]:
    cat = pystac_client.Client.open(STAC)  # unsigned: hrefs are signed at read time (tokens last ~1 h)
    bbox = list(gp.to_crs(4326).total_bounds)
    out: dict[str, dict[int, str]] = {}
    for y in YEARS:
        for it in cat.search(collections=["usda-cdl"], bbox=bbox, datetime=str(y),
                             query={"usda_cdl:type": {"eq": "cropland"}}).items():
            key = it.id.split("_", 2)[2]  # tile id without type and year
            out.setdefault(key, {})[y] = it.assets["cropland"].href
    return out


def process_tile(key: str, hrefs: dict[int, str], geom) -> pd.DataFrame | None:
    """Cached per tile in $GEODERMA_DATA/cdl_tiles[_conus]/, so an interrupted run resumes."""
    import os, time
    cache = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap")) / f"cdl_tiles{region.SFX}"
    cache.mkdir(parents=True, exist_ok=True)
    f = cache / f"{key}.parquet"
    if f.exists():
        d = pd.read_parquet(f)
        return None if d.empty else d
    for a in range(5):
        try:
            d = _process_tile(hrefs, geom)
            break
        except rasterio.errors.RasterioIOError as e:
            print(f"   retry {a + 1} {key}: {e}", flush=True); time.sleep(20 * (a + 1))
    else:
        raise RuntimeError(key)
    (pd.DataFrame() if d is None else d).to_parquet(f)
    return d


def _process_tile(hrefs: dict[int, str], geom) -> pd.DataFrame | None:
    if len(hrefs) < len(YEARS):
        return None
    stack = []
    for y in YEARS:
        with rasterio.open(pc.sign(hrefs[y])) as r:
            h, w = r.height // OV, r.width // OV
            a = r.read(1, out_shape=(h, w), resampling=Resampling.nearest)
            t = r.transform * r.transform.scale(r.width / w, r.height / h)
        stack.append(LUT[a])
    s = np.stack(stack)  # years x rows x cols
    inside = rasterize([geom], out_shape=(h, w), transform=t, fill=0, default_value=1, dtype="uint8").astype(bool)
    ok = inside & (s != 255).all(axis=0) & ~(s == 0).all(axis=0)  # sampled land, not always "other"
    if not ok.any():
        return None
    rows, cols = np.nonzero(ok)
    xs, ys = t.c + (cols + 0.5) * t.a, t.f + (rows + 0.5) * t.e
    ex, ey = Transformer.from_crs(5070, 6933, always_xy=True).transform(xs, ys)
    cell = (np.floor((EASE_Y0 - np.asarray(ey)) / EASE_RES).astype(np.int64) * EASE_NCOL
            + np.floor((np.asarray(ex) - EASE_X0) / EASE_RES).astype(np.int64))
    v = s[:, rows, cols]
    yi = {y: i for i, y in enumerate(YEARS)}
    exp_year = np.zeros(v.shape[1], np.int16)
    ab_year = np.zeros(v.shape[1], np.int16)
    for y in EVENT_YEARS:
        a, b, c, d = (v[yi[y + k]] for k in (-2, -1, 0, 1))
        e = (a == 2) & (b == 2) & (c == 1) & (d == 1) & (exp_year == 0)
        f = (a == 1) & (b == 1) & (c == 2) & (d == 2) & (ab_year == 0)
        exp_year[e] = y
        ab_year[f] = y
    df = pd.DataFrame({"cell": cell, "n": 1, "expansion": (exp_year > 0).astype(np.int32),
                       "abandonment": (ab_year > 0).astype(np.int32),
                       "stable_grass": (v == 2).all(axis=0).astype(np.int32),
                       "stable_crop": (v == 1).all(axis=0).astype(np.int32)})
    for y in EVENT_YEARS:
        df[f"exp_{y}"] = (exp_year == y).astype(np.int32)
        df[f"ab_{y}"] = (ab_year == y).astype(np.int32)
    return df.groupby("cell").sum()


def main() -> None:
    PROC.mkdir(parents=True, exist_ok=True); QC.mkdir(parents=True, exist_ok=True)
    print("1. Great Plains (EPA Level I)", flush=True)
    gp = great_plains()
    geom = gp.geometry.iloc[0]
    print(f"   area {gp.area.iloc[0] / 1e6:,.0f} km2", flush=True)
    print("2. CDL tiles", flush=True)
    tl = tiles(gp)
    tl = {k: v for k, v in tl.items() if len(v) == len(YEARS)}
    print(f"   {len(tl)} tiles with all {len(YEARS)} years", flush=True)
    print("3. Tiles -> 9 km cells", flush=True)
    parts = []
    with ThreadPoolExecutor(8) as ex:
        futs = {ex.submit(process_tile, k, v, geom): k for k, v in tl.items()}
        for i, f in enumerate(futs, 1):
            r = f.result()
            if r is not None:
                parts.append(r)
            if i % 25 == 0:
                print(f"   {i}/{len(futs)}", flush=True)
    cells = pd.concat(parts).groupby(level=0).sum()
    cells.index.name = "cell"
    cells["row"], cells["col"] = cells.index // EASE_NCOL, cells.index % EASE_NCOL
    full = (EASE_RES / (30 * OV)) ** 2  # samples in a whole cell
    cells["land_share"] = cells["n"] / full
    for c in ("expansion", "abandonment", "stable_grass", "stable_crop"):
        cells[f"f_{c}"] = cells[c] / cells["n"]
    cells.to_csv(PROC / region.CELLS, float_format="%.4f")

    print("4. Summary", flush=True)
    core = cells[cells["land_share"] >= 0.8]
    recs = []
    for c in ("expansion", "abandonment"):
        for th in (0.05, 0.10, 0.20, 0.30):
            recs.append({"direction": c, "threshold": th, "cells": int((core[f"f_{c}"] >= th).sum()),
                         "share_of_cells": float((core[f"f_{c}"] >= th).mean())})
        recs.append({"direction": c, "threshold": "max", "cells": int(len(core)),
                     "share_of_cells": float(core[f"f_{c}"].max())})
        recs.append({"direction": c, "threshold": "total_km2", "cells": int(len(core)),
                     "share_of_cells": float(cells[c].sum() * (30 * OV) ** 2 / 1e6)})
    summ = pd.DataFrame(recs)
    summ.to_csv(PROC / region.CELLS.replace("cells", "summary"), index=False, float_format="%.4f")
    print(f"   {len(core):,} cells with >= 80% of their area sampled inside the Great Plains")
    print(summ.to_string(index=False))
    quicklook(cells)


def quicklook(cells: pd.DataFrame) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    r0, r1, c0, c1 = cells["row"].min(), cells["row"].max(), cells["col"].min(), cells["col"].max()
    fig, axs = plt.subplots(1, 2, figsize=(12, 7))
    for ax, c in zip(axs, ("f_expansion", "f_abandonment")):
        g = np.full((r1 - r0 + 1, c1 - c0 + 1), np.nan)
        g[cells["row"] - r0, cells["col"] - c0] = cells[c]
        im = ax.imshow(g, cmap="magma_r", vmin=0, vmax=0.2)
        ax.set_title(f"{c} (share of sampled land, 2017-2020 events)")
        ax.axis("off"); fig.colorbar(im, ax=ax, shrink=0.6)
    fig.tight_layout(); fig.savefig(QC / region.CELLS.replace(".csv", ".png"), dpi=110)


if __name__ == "__main__":
    main()
