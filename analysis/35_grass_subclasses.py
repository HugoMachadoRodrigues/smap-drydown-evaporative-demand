"""Grassland comparator by CDL class (pre-submission revision).

"Grassland" in the main contrast pools grassland/pasture (CDL 62, 171, 176, 181), other hay/non-alfalfa (37) and
shrubland (152). Shares of each, of cropland (CDL crop codes of 01) and of everything else are computed for the
15,119 cells from CDL 2017, 2019 and 2021 (Planetary Computer, 240 m overview, nearest neighbour, as in 20), then:
  (1) ln k_wet = b_crop p_crop + b_hay p_hay + b_shrub p_shrub + b_oth p_other + covariates + 1 degree block FE,
      grassland/pasture as the only reference: exp(b_crop) = all-crop vs all-grassland/pasture;
  (2) the main T contrast in cells where hay + shrubland < 5% of the cell;
  (3) the main T contrast in cells where hay + shrubland < 20% of the grass-type area.
Canonical bootstrap of fe_common.

Outputs: data/processed/cell_grass_classes_conus.csv, grass_subclasses.csv
Run:     python analysis/35_grass_subclasses.py
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import fe_common as F  # noqa: E402

spec = importlib.util.spec_from_file_location("m20", HERE / "20_crop_types.py")
m20 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m20)
PROC, DATA = m20.PROC, m20.DATA

CROP = list(range(1, 37)) + list(range(38, 58)) + [61] + list(range(66, 78)) + list(range(204, 255))
CLASSES = {"crop": CROP, "grasspast": [62, 171, 176, 181], "hay": [37], "shrub": [152]}
LUT = np.zeros(256, np.uint8)
for i, (k, v) in enumerate(CLASSES.items(), 1):
    LUT[v] = i
m20.TYPES = CLASSES
m20.LUT = LUT
m20.CACHE = DATA / "cdl_grass_conus"


def main() -> None:
    d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
    f = PROC / "cell_grass_classes_conus.csv"
    if not f.exists():
        m20.shares(d.index).to_csv(f, float_format="%.4f")
    s = pd.read_csv(f).set_index("cell").reindex(d.index)
    print(s.describe().round(3).to_string())
    print("corr(p_crop, f_stable_crop) %.3f" % np.corrcoef(s.p_crop.fillna(0), d.f_stable_crop)[0, 1])
    y = np.log(d.k_wet_all.to_numpy())
    recs = []
    r = F.estimate(d, y, [s.p_crop.to_numpy(), s.p_hay.to_numpy(), s.p_shrub.to_numpy(), s.p_other.to_numpy()], nterm=4)
    for j, nm in enumerate(["cropland", "other hay", "shrubland", "all other classes"]):
        recs.append(F.ratio_row(f"{nm} vs grassland/pasture only", r, j, 1.0))
    T = (d.f_stable_crop - d.f_stable_grass).to_numpy()
    mix = s.p_hay + s.p_shrub
    for lab, m in (("cells with hay + shrubland < 5% of the cell", mix < 0.05),
                   ("cells with hay + shrubland < 20% of grass-type area", mix / (mix + s.p_grasspast) < 0.2)):
        e = d[m.to_numpy()]
        r = F.estimate(e, np.log(e.k_wet_all.to_numpy()), [(e.f_stable_crop - e.f_stable_grass).to_numpy()])
        recs.append(F.ratio_row(f"main contrast, {lab}", r))
    gt = s[["p_grasspast", "p_hay", "p_shrub"]].sum(1)
    for c in ("p_grasspast", "p_hay", "p_shrub"):
        recs.append({"quantity": f"{c} share of grass-type area (area-weighted over cells)",
                     "ratio": float(s[c].sum() / gt.sum())})
    res = pd.DataFrame(recs)
    res.to_csv(PROC / "grass_subclasses.csv", index=False, float_format="%.6f")
    print(res.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
