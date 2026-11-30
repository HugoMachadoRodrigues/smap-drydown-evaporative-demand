"""Means per 1 degree block of the sample: cells, maximum VPD, stable cropland and grassland shares, shrubland share.

Input: data/processed/why_faster_cells.csv (44), cell_grass_classes_conus.csv (35). Output: results/block_summary.csv
Run:   python analysis/47_block_summary.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
d["shrub"] = pd.read_csv(PROC / "cell_grass_classes_conus.csv").set_index("cell").p_shrub.reindex(d.index)
b = d.assign(lat0=np.floor(d.lat), lon0=np.floor(d.lon)).groupby(["lat0", "lon0"]).agg(
    cells=("lat", "size"), vpdmax=("vpdmax", "mean"), crop=("f_stable_crop", "mean"), grass=("f_stable_grass", "mean"), shrub=("shrub", "mean")).reset_index()
b.to_csv(ROOT / "results" / "block_summary.csv", index=False, float_format="%.3f")
print(len(b), "blocks,", int(b.cells.sum()), "cells")
