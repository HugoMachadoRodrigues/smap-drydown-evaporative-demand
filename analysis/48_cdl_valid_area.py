"""Share of every EASE2 9 km cell with valid CDL data, from the 240 m tile caches of 20 (2017, 2019, 2021).

01 keeps only samples that are cropland or grassland in at least one year, so cells that are always "other" (forest,
water, developed) are absent from conus_conversion_cells.csv although their cropland and grassland shares are known to be
zero. This table separates zero cover (valid CDL data) from missing data (outside the CDL) for the 33-40 km kernels.
Output: data/processed/cdl_valid_share.csv (cell, row, col, valid_share in 0-1)
Run:    python analysis/48_cdl_valid_area.py
"""
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
YEARS, NCOL = (2017, 2019, 2021), 3856
FULL = len(YEARS) * (9008.055210146 / 240) ** 2  # valid samples of a full cell over the three years
files = [f for y in YEARS for f in sorted((DATA / "cdl_types_conus").glob(f"{y}_*.parquet"))]
assert files, "run 20_crop_types.py first"
with ThreadPoolExecutor(6) as ex:
    n = pd.concat(list(ex.map(lambda f: pd.read_parquet(f).sum(axis=1), files))).groupby(level=0).sum()
v = pd.DataFrame({"row": n.index // NCOL, "col": n.index % NCOL, "valid_share": (n / FULL).clip(upper=1)}, index=n.index)
v.index.name = "cell"
v.to_csv(ROOT / "data" / "processed" / "cdl_valid_share.csv", float_format="%.4f")
print(f"{len(v):,} cells with valid CDL data; {(v.valid_share < 0.5).sum():,} with less than half of their area")
