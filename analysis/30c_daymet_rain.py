"""Daily precipitation for the 15,119 cells of the local FE sample (rain screening of the LST windows in 30b).

Daymet v4 daily (1 km, Lambert conformal conic; Microsoft Planetary Computer zarr, 1980-2020): mean precipitation
over the 9 x 9 km footprint of each 9 km EASE2 cell (Daymet pixels within +-4 km of the cell centre in Daymet
x/y), Apr-Oct 2015-2020. Daymet years have 365 days (31 December dropped in leap years); dates are taken from the
store's time coordinate.

Outputs: $GEODERMA_DATA/daymet_prcp_sample.npz (dates, prcp[days, cells] mm/d)
Run:     python analysis/30c_daymet_rain.py
"""

from __future__ import annotations

import json
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import planetary_computer as pc
import pystac_client
import xarray as xr
from pyproj import Transformer

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
YEARS = range(2015, 2021)
HALF = 4  # pixels each side -> 9 x 9 km


def main() -> None:
    d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
    cells = json.loads((DATA / "lst_aqua" / "cells.json").read_text())
    assert cells == [int(c) for c in d.index]
    cat = pystac_client.Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
    a = cat.get_collection("daymet-daily-na").assets["zarr-abfs"]
    kw = {k: v for k, v in a.extra_fields["xarray:open_kwargs"].items() if k not in ("chunks", "engine")}
    ds = xr.open_dataset(a.href, engine="zarr", chunks=None, storage_options=a.extra_fields["xarray:storage_options"], **kw)
    lcc = ("+proj=lcc +lat_1=25 +lat_2=60 +lat_0=42.5 +lon_0=-100 +x_0=0 +y_0=0 +a=6378137 +rf=298.257223563 +units=m")
    x, y = Transformer.from_crs(4326, lcc, always_xy=True).transform(d.lon.to_numpy(), d.lat.to_numpy())
    xs, ys = ds.x.values, ds.y.values  # x increasing, y decreasing, 1000 m
    ci = np.rint((x - xs[0]) / 1000).astype(int); ri = np.rint((ys[0] - y) / 1000).astype(int)
    assert np.all(np.abs(xs[ci] - x) <= 500) and np.all(np.abs(ys[ri] - y) <= 500)
    times = pd.DatetimeIndex(ds.time.values).normalize()
    CY, CX = 284, 584
    keys = sorted({(r // CY, c // CX) for r0, c0 in zip(ri, ci) for r in (r0 - HALF, r0 + HALF) for c in (c0 - HALF, c0 + HALF)})
    print(f"{len(d)} cells, {len(keys)} spatial chunks x {len(YEARS)} years", flush=True)
    out_dates, out = [], []
    for yr in YEARS:
        ti = np.flatnonzero((times.year == yr) & (times.month >= 4) & (times.month <= 10))
        block = {}

        def job(k):
            r, c = k
            v = ds.prcp.isel(time=slice(ti[0], ti[-1] + 1), y=slice(r * CY, (r + 1) * CY), x=slice(c * CX, (c + 1) * CX)).values
            return k, v

        with ThreadPoolExecutor(8) as ex:
            for k, v in ex.map(job, keys):
                block[k] = v
        res = np.full((len(ti), len(d)), np.nan, np.float32)
        for j, (r0, c0) in enumerate(zip(ri, ci)):
            acc = []
            for r in range(r0 - HALF, r0 + HALF + 1):
                for c in range(c0 - HALF, c0 + HALF + 1):
                    acc.append(block[(r // CY, c // CX)][:, r % CY, c % CX])
            res[:, j] = np.nanmean(np.stack(acc, 1), axis=1)
        out.append(res); out_dates.append(times[ti].values.astype("datetime64[D]"))
        print(f"{yr} done, mean Apr-Oct rain {np.nanmean(res):.2f} mm/d", flush=True)
    np.savez_compressed(DATA / "daymet_prcp_sample.npz", dates=np.concatenate(out_dates), prcp=np.concatenate(out))


if __name__ == "__main__":
    main()
