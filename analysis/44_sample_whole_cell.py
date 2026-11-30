"""Land-cover shares as fractions of the whole 9 km cell, and the within-block sample that follows.

01 divides the stable-crop and stable-grass samples by the CDL samples that are not "other" in all seven years, so the
published shares were conditional on the retained pixels (product of two 80% filters, about 64% of the cell at the
limit). Here the denominator is the whole cell: the number of 120 m samples of a full EASE2 cell (or the number
retained, where projection rounding makes it larger). Pixels that are always "other" (forest, wetland, water,
developed) therefore count as neither cropland nor grassland. The conditional shares are kept as fc_* for the
sensitivity of 34.

Outputs: data/processed/conus_conversion_cells.csv (f_stable_* redefined, fc_* conditional),
         data/processed/why_faster_cells.csv (cells with f_crop + f_grass >= 0.8 of the whole cell, irrigated <= 5%,
         k_wet defined, 1 degree block range of f_crop >= 0.3)
Run:     python analysis/44_sample_whole_cell.py
"""
import shutil
from pathlib import Path
import numpy as np, pandas as pd
PROC = Path(__file__).resolve().parents[1] / "data" / "processed"
COV = ["sand", "clay", "ppt", "tmean", "vpdmax"]

lu = pd.read_csv(PROC / "conus_conversion_cells.csv").set_index("cell")
assert "fc_stable_crop" not in lu, "already redefined"
for c in ("stable_crop", "stable_grass"):
    lu[f"fc_{c}"] = lu[f"f_{c}"]
    lu[f"f_{c}"] = lu[f"f_{c}"] * lu.land_share.clip(upper=1)
lf = pd.read_csv(PROC / "cell_loss_function_conus.csv").set_index("cell")
cv = pd.read_csv(PROC / "cell_covariates_conus.csv").set_index("cell")
irr = pd.read_csv(PROC / "cell_irrigation_conus.csv").set_index("cell")["irr_frac"]
d = lf.join(cv[["lon", "lat"] + COV]).join(lu[["f_stable_crop", "f_stable_grass"]])
d = d[d[COV + ["k_wet_all"]].notna().all(axis=1)]
d = d[(irr.reindex(d.index).fillna(0) <= 0.05) & ((d.f_stable_crop + d.f_stable_grass) >= 0.8)]
fe = np.floor(d.lat) * 1000 + np.floor(d.lon)
d = d[d.f_stable_crop.groupby(fe).transform(lambda s: s.max() - s.min()) >= 0.3]
bk = PROC / "why_faster_cells_classified_denominator.csv"
if not bk.exists():  # output of 19 (conditional shares), kept for the denominator sensitivity of 34
    shutil.copy(PROC / "why_faster_cells.csv", bk)
old = pd.read_csv(bk).set_index("cell")
new = old[old.index.isin(d.index)].copy()
print("selected", len(d), "of which in the published sample", len(new), "| not in it:", len(d) - len(new))
for c in ("stable_crop", "stable_grass"):
    new[f"fc_{c}"] = new[f"f_{c}"]; new[f"f_{c}"] = lu[f"f_{c}"].reindex(new.index)
b = np.floor(new.lat) * 1000 + np.floor(new.lon)
print("blocks", b.nunique(), "2 deg", (np.floor(new.lat / 2) * 1000 + np.floor(new.lon / 2)).nunique(), "min range", new.f_stable_crop.groupby(b).agg(lambda s: s.max() - s.min()).min())
lu.to_csv(PROC / "conus_conversion_cells.csv", float_format="%.5f")
new.to_csv(PROC / "why_faster_cells.csv", float_format="%.5f")
