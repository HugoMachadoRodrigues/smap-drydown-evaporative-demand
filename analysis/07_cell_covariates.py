"""Soil and climate covariates for every SMAP 9 km cell of the Great Plains, for matching.

Soil: SoilGrids 2.0 (ISRIC, 250 m; read at its 1 km overview): sand and clay (%) at 0-5 and 5-15 cm,
    and SOC (g/kg) at 0-5 cm (SOC responds to land use, so it describes but is not matched on).
Climate: PRISM annual grids at 4 km, 2016-2024 means: precipitation (mm), mean temperature (C),
    maximum vapour pressure deficit (hPa).
Each source is warped to a 0.02 deg lon/lat grid over the Great Plains box (average resampling)
and the pixels are averaged into their EASE-Grid 2.0 9 km cell.

Outputs: data/processed/cell_covariates.csv
Run:     python analysis/07_cell_covariates.py
"""

from __future__ import annotations

import io
import os
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import requests
from affine import Affine
from pyproj import Transformer
from rasterio.enums import Resampling
from rasterio.vrt import WarpedVRT

import sys as _sys
_sys.path.insert(0, str(Path(__file__).parent))
import region  # noqa: E402
RS = region.SFX

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
EASE_RES, EASE_X0, EASE_Y0, EASE_NCOL = 9008.055210146, -17367530.44516138, 7314540.830638505, 3856
BOX = region.BOX
RES = 0.02
W, H = int((BOX[2] - BOX[0]) / RES), int((BOX[3] - BOX[1]) / RES)
DST_T = Affine(RES, 0, BOX[0], 0, -RES, BOX[3])
SG = "/vsicurl/https://files.isric.org/soilgrids/latest/data/{p}/{p}_{d}_mean.vrt"
SOIL = [("sand", "0-5cm", 0.1), ("sand", "5-15cm", 0.1), ("clay", "0-5cm", 0.1), ("clay", "5-15cm", 0.1),
        ("soc", "0-5cm", 0.1)]
PRISM = "https://services.nacse.org/prism/data/get/us/4km/{v}/{y}"
YEARS = range(2016, 2025)


def pixel_cells() -> np.ndarray:
    lon = BOX[0] + (np.arange(W) + 0.5) * RES
    lat = BOX[3] - (np.arange(H) + 0.5) * RES
    LON, LAT = np.meshgrid(lon, lat)
    x, y = Transformer.from_crs(4326, 6933, always_xy=True).transform(LON, LAT)
    return (np.floor((EASE_Y0 - y) / EASE_RES).astype(np.int64) * EASE_NCOL
            + np.floor((x - EASE_X0) / EASE_RES).astype(np.int64))


def warp(path: str, overview: int | None = None, nodata=None) -> np.ndarray:
    kw = {"overview_level": overview} if overview is not None else {}
    with rasterio.open(path, **kw) as src:
        with WarpedVRT(src, crs="EPSG:4326", transform=DST_T, width=W, height=H, resampling=Resampling.average,
                       src_nodata=nodata if nodata is not None else src.nodata) as v:
            a = v.read(1, masked=True)
    return a.astype(np.float32).filled(np.nan)


def prism(var: str) -> np.ndarray:
    d = DATA / "prism"; d.mkdir(parents=True, exist_ok=True)
    stack = []
    for y in YEARS:
        tif = d / f"prism_{var}_us_25m_{y}.tif"
        if not tif.exists():
            r = requests.get(PRISM.format(v=var, y=y), timeout=300)
            r.raise_for_status()
            z = zipfile.ZipFile(io.BytesIO(r.content))
            name = next(n for n in z.namelist() if n.endswith(".tif"))
            tif.write_bytes(z.read(name))
        stack.append(warp(str(tif)))
    return np.nanmean(np.stack(stack), axis=0)


def to_cells(a: np.ndarray, cell: np.ndarray, keep: pd.Index) -> pd.Series:
    ok = np.isfinite(a)
    s = pd.Series(a[ok]).groupby(cell[ok]).mean()
    return s.reindex(keep)


def main() -> None:
    cells = pd.read_csv(PROC / f"drydown_cells{RS}.csv")[["cell", "row", "col"]].set_index("cell")
    pc = pixel_cells()
    out = pd.DataFrame(index=cells.index)
    x = EASE_X0 + (cells["col"] + 0.5) * EASE_RES
    y = EASE_Y0 - (cells["row"] + 0.5) * EASE_RES
    out["lon"], out["lat"] = Transformer.from_crs(6933, 4326, always_xy=True).transform(x.to_numpy(), y.to_numpy())
    for p, dep, f in SOIL:
        print(f"SoilGrids {p} {dep}", flush=True)
        out[f"{p}_{dep.replace('-', '_')}"] = to_cells(warp(SG.format(p=p, d=dep), overview=0) * f, pc, out.index)
    for v in ("ppt", "tmean", "vpdmax"):
        print(f"PRISM {v}", flush=True)
        out[v] = to_cells(prism(v), pc, out.index)
    out["sand"] = out[["sand_0_5cm", "sand_5_15cm"]].mean(axis=1)
    out["clay"] = out[["clay_0_5cm", "clay_5_15cm"]].mean(axis=1)
    out.to_csv(PROC / f"cell_covariates{RS}.csv", float_format="%.4f")
    print(out.describe().T[["count", "mean", "min", "max"]].round(2).to_string())


if __name__ == "__main__":
    main()
