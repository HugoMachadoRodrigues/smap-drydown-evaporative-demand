"""Two more checks of the surface-drying explanation for the faster 9 km crop loss (18-20).

Demand: local FE model of 18 with an interaction (f_crop - f_grass) x z(covariate), for VPDmax,
    precipitation and sand. Evaporation from bare soil should grow with atmospheric demand (VPD);
    drainage through the profile should grow with sand.
Stage: within the wet band (theta_rel > 0.7), k from AM-to-AM pairs whose first day is 0-1 days
    after the wetting (stage-1, energy-limited evaporation) versus >= 2 days after it, at the same
    relative wetness. Drainage depends on wetness, not on time since rain; stage-1 evaporation on
    time since rain. A crop excess concentrated early points to evaporation.

Outputs: data/processed/stage_demand.csv
Run:     python analysis/21_stage_demand.py
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
spec = importlib.util.spec_from_file_location("m05", HERE / "05_drydowns.py")
m05 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m05)
PROC, DATA = m05.PROC, m05.DATA
COV = ["sand", "clay", "ppt", "tmean", "vpdmax"]
rng = np.random.default_rng(20261114)


def within(X, y, fe):
    Xd = pd.DataFrame(X).groupby(fe).transform(lambda s: s - s.mean()).to_numpy()
    yd = y - pd.Series(y).groupby(fe).transform("mean").to_numpy()
    return np.linalg.lstsq(Xd, yd, rcond=None)[0][:2]


def fe(d, o, mod=None, nb=300):
    e = d[(d[o] > 0)].dropna(subset=[o] + COV)
    fe_ = (np.floor(e.lat) * 1000 + np.floor(e.lon)).to_numpy()
    Z = (e[COV] - e[COV].mean()) / e[COV].std()
    x = (e.f_stable_crop - e.f_stable_grass).to_numpy()
    X = np.column_stack([x, x * Z[mod] if mod else np.zeros_like(x)] + [Z[c] for c in COV] + [Z[c] ** 2 for c in COV])
    if not mod:
        X = np.delete(X, 1, axis=1)
    y = np.log(e[o].to_numpy())
    b = within(X, y, fe_)
    blk = (np.floor(e.lat / 2) * 1000 + np.floor(e.lon / 2)).to_numpy()
    ub = np.unique(blk); idx = {k: np.flatnonzero(blk == k) for k in ub}
    bs = np.array([within(X[ii], y[ii], fe_[ii]) for ii in
                   (np.concatenate([idx[k] for k in rng.choice(ub, ub.size)]) for _ in range(nb))])
    j = 1 if mod else 0
    lo, hi = np.percentile(bs[:, j], [2.5, 97.5])
    return {"outcome": o, "term": f"crop x {mod}" if mod else "crop", "cells": len(e),
            "ratio_at_mean": np.exp(2 * b[0]), "est": np.exp(2 * b[j]), "ci_lo": np.exp(2 * lo), "ci_hi": np.exp(2 * hi)}


def stage_k(d: pd.DataFrame) -> pd.DataFrame:
    z = np.load(DATA / "smap_cube_conus.npz")
    dates, row0, col0 = z["dates"], int(z["row0"]), int(z["col0"])
    month = dates.astype("datetime64[M]").astype(int) % 12 + 1
    days = (dates - dates[0]).astype(int)
    r = (d["row"] - row0).to_numpy(int); c = (d["col"] - col0).to_numpy(int)
    sm = z["sm_am"][:, r, c].astype(np.float32)
    out = []
    for j, cell in enumerate(d.index):
        s = sm[:, j]; ok = np.isfinite(s)
        t, th, mo = days[ok], s[ok], month[ok]
        thw, thp = d.at[cell, "theta_w"], d.at[cell, "theta_p95"]
        early, late = [], []
        for e in m05.events_for(t, th, None, None):
            if not 4 <= mo[e[0]] <= 10:
                continue
            for a, b in zip(e[:-1], e[1:]):
                mid = (th[a] + th[b]) / 2
                if (mid - thw) / (thp - thw) <= 0.7 or th[b] >= th[a]:
                    continue
                k = (th[a] - th[b]) / (t[b] - t[a]) / max(mid - thw, 0.005)
                (early if t[a] - t[e[0]] <= 1 else late).append(k)
        out.append((cell, np.median(early) if len(early) >= 8 else np.nan,
                    np.median(late) if len(late) >= 8 else np.nan))
    return pd.DataFrame(out, columns=["cell", "k_wet_early", "k_wet_late"]).set_index("cell")


def main() -> None:
    d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
    recs = []
    for o in ("k_wet_all", "k_wet_MAM", "k_wet_SON", "k_dry_all"):
        for mod in ("vpdmax", "ppt", "sand"):
            recs.append(fe(d, o, mod)); print(recs[-1], flush=True)
    d = d.join(stage_k(d))
    d[["k_wet_early", "k_wet_late"]].to_csv(PROC / "cell_stage_k_conus.csv", float_format="%.5f")
    for o in ("k_wet_early", "k_wet_late"):
        recs.append(fe(d, o)); print(recs[-1], flush=True)
    res = pd.DataFrame(recs)
    res.to_csv(PROC / "stage_demand.csv", index=False, float_format="%.4f")
    print(res.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
