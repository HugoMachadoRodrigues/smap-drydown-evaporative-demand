"""Example 3: the estimator of the paper on synthetic cells with a known effect.

Simulates 60 one-degree blocks of 9 km cells, adds a cropland effect of +8% on ln k plus block effects and covariates,
and recovers it with analysis/fe_common.py (within-block regression, bootstrap over 2 degree blocks).
Run from the repository root: python examples/03_within_block_estimator.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))
import fe_common as F  # noqa: E402

rng = np.random.default_rng(0)
lat0, lon0 = np.meshgrid(np.arange(36, 46), np.arange(-104, -98), indexing="ij")
frames = []
for la, lo in zip(lat0.ravel(), lon0.ravel()):
    n = 60
    crop = rng.uniform(0, 1, n)
    d = pd.DataFrame({"lat": la + rng.uniform(0, 1, n), "lon": lo + rng.uniform(0, 1, n), "f_crop": crop, "f_grass": 1 - crop})
    for c in F.COV:
        d[c] = rng.normal(0, 1, n)
    d["block"] = rng.normal(0, 0.3)
    frames.append(d)
d = pd.concat(frames, ignore_index=True)
T = (d.f_crop - d.f_grass).to_numpy()      # -1 all grassland, +1 all cropland
true_ratio = 1.08
lnk = np.log(true_ratio) / 2 * T + d.block + 0.1 * d.sand + rng.normal(0, 0.25, len(d))

r = F.estimate(d, lnk, [T], nb=500)
ratio, lo, hi = (float(np.exp(2 * x[0])) for x in (r["est"], r["lo"], r["hi"]))
print(f"true ratio {true_ratio:.3f}; estimated {ratio:.3f} (95% interval {lo:.3f}-{hi:.3f}); "
      f"{r['cells']:,} cells, {r['fe_blocks']} one-degree blocks, {r['boot_blocks']} bootstrap blocks")
