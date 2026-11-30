"""Why does cropland lose wet-stage water faster than grassland at 9 km (18)? Diagnostics.

Same local fixed-effects design as 18 (CONUS, non-irrigated cells with stable crop + grass >= 0.8,
1 degree blocks where the crop share varies by >= 0.3; ratio all-crop / all-grass, 2 degree block
bootstrap), applied to outcomes and controls that separate the candidate explanations:

  1. Tile drainage      east vs west of 97 W (subsurface drainage is concentrated in the east)
  2. Evaporation        day (06->18 h, AM->PM) vs night (18->06 h, PM->next AM) loss per unit of
                        water above the floor, wet band, no wetting in between. Drainage runs day
                        and night; soil evaporation runs by day.
  3. Vegetation /       VOD by season; k_wet with VOD as a control; the retrieval depends on VOD.
     retrieval
  4. Normalization      theta_w, theta_p95 and the raw wet-band loss rate (m3 m-3 d-1)
  5. Season             k_wet by month (April-October)
  6. Landscape          k_wet with DEM slope and relief as controls (from 19b, if present)

Outputs: data/processed/why_faster_cells.csv, why_faster.csv
Run:     python analysis/19_why_faster.py
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
COV = ["sand", "clay", "ppt", "tmean", "vpdmax"]
rng = np.random.default_rng(20261112)
NOISE = 0.01


def sample() -> pd.DataFrame:
    lf = pd.read_csv(PROC / "cell_loss_function_conus.csv").set_index("cell")
    cv = pd.read_csv(PROC / "cell_covariates_conus.csv").set_index("cell")
    lu = pd.read_csv(PROC / "conus_conversion_cells.csv").set_index("cell")[["f_stable_crop", "f_stable_grass", "row", "col"]]
    irr = pd.read_csv(PROC / "cell_irrigation_conus.csv").set_index("cell")["irr_frac"]
    dc = pd.read_csv(PROC / "drydown_cells_conus.csv").set_index("cell")[["theta_w", "theta_p95", "n_events"]]
    d = lf.join(cv[["lon", "lat"] + COV]).join(lu).join(dc)
    d = d[d[COV + ["k_wet_all"]].notna().all(axis=1)]
    d = d[(irr.reindex(d.index).fillna(0) <= 0.05) & ((d.f_stable_crop + d.f_stable_grass) >= 0.8)]
    fe = np.floor(d.lat) * 1000 + np.floor(d.lon)
    rngc = d.f_stable_crop.groupby(fe).transform(lambda s: s.max() - s.min())
    return d[rngc >= 0.3].copy()


def cube_metrics(d: pd.DataFrame) -> pd.DataFrame:
    z = np.load(DATA / "smap_cube_conus.npz")
    dates, row0, col0 = z["dates"], int(z["row0"]), int(z["col0"])
    month = dates.astype("datetime64[M]").astype(int) % 12 + 1
    r = (d["row"] - row0).to_numpy(int); c = (d["col"] - col0).to_numpy(int)
    am = z["sm_am"][:, r, c].astype(np.float32)
    pm = z["sm_pm"][:, r, c].astype(np.float32)
    vod = z["vod_am"][:, r, c].astype(np.float32)
    thw, thp = d["theta_w"].to_numpy(), d["theta_p95"].to_numpy()
    rel = (am - thw) / (thp - thw)
    ex = (am - thw).clip(min=0.005)
    warm = (month >= 4) & (month <= 10)
    # day: AM(d) -> PM(d), 12 h; night: PM(d) -> AM(d+1), 12 h; require no wetting across both legs
    am1 = np.vstack([am[1:], np.full((1, am.shape[1]), np.nan, np.float32)])
    base = np.isfinite(am) & np.isfinite(pm) & np.isfinite(am1) & warm[:, None]
    base &= (pm <= am + NOISE) & (am1 <= pm + NOISE) & (am1 < am)
    out = {}
    for band, sel in (("wet", rel > 0.7), ("dry", (rel >= 0.2) & (rel < 0.5))):
        ok = base & sel
        n = ok.sum(0)
        for name, v in ((f"k_day_{band}", (am - pm) / 0.5 / ex), (f"k_night_{band}", (pm - am1) / 0.5 / ex),
                        (f"pm_minus_am_{band}", pm - am)):
            out[name] = np.where(n >= 15, np.nanmedian(np.where(ok, v, np.nan), 0), np.nan)
    both = np.isfinite(am) & np.isfinite(pm)
    out["pm_minus_am_all"] = np.nanmedian(np.where(both & warm[:, None], pm - am, np.nan), 0)
    wetting = both & (pm > am + 0.02)  # rain between 06 and 18 h
    out["pm_minus_am_rainday"] = np.nanmedian(np.where(wetting, pm - am, np.nan), 0)
    out["am_cold"] = np.nanmedian(np.where(both & ~warm[:, None], pm - am, np.nan), 0)
    for s, mm in (("MAM", (3, 4, 5)), ("JJA", (6, 7, 8)), ("SON", (9, 10, 11))):
        out[f"vod_{s}"] = np.nanmean(np.where(np.isin(month, mm)[:, None], vod, np.nan), 0)
    return pd.DataFrame(out, index=d.index)


def monthly_kwet(d: pd.DataFrame) -> pd.DataFrame:
    pr = pd.read_parquet(DATA / "drydown_pairs_conus.parquet")
    pr = pr[pr.cell.isin(d.index)].join(d[["theta_w", "theta_p95"]], on="cell")
    pr = pr[(pr.loss_rate > 0) & (pr.theta_p95 > pr.theta_w + 0.02)]
    rel = (pr.theta_mid - pr.theta_w) / (pr.theta_p95 - pr.theta_w)
    pr = pr[rel > 0.7].assign(k=lambda x: x.loss_rate / (x.theta_mid - x.theta_w).clip(lower=0.005))
    out = {}
    for m in range(4, 11):
        g = pr[pr.month == m].groupby("cell")["k"].agg(["median", "size"])
        out[f"k_wet_m{m:02d}"] = g["median"].where(g["size"] >= 8)
    g = pr.groupby("cell")
    out["L_wet_all"] = g["loss_rate"].median()
    out["theta_mid_wet"] = g["theta_mid"].median()
    return pd.DataFrame(out)


def within(X, y, fe):
    Xd = pd.DataFrame(X).groupby(fe).transform(lambda s: s - s.mean()).to_numpy()
    yd = y - pd.Series(y).groupby(fe).transform("mean").to_numpy()
    return np.linalg.lstsq(Xd, yd, rcond=None)[0][0]


def fe(d: pd.DataFrame, o: str, extra=(), log=True, nb=400):
    d = d[d[[o] + list(extra)].notna().all(axis=1)]
    if log:
        d = d[d[o] > 0]
    fe_ = (np.floor(d.lat) * 1000 + np.floor(d.lon)).to_numpy()
    cs = COV + list(extra)
    Z = (d[cs] - d[cs].mean()) / d[cs].std()
    X = np.column_stack([d.f_stable_crop - d.f_stable_grass] + [Z[c] for c in cs] + [Z[c] ** 2 for c in COV])
    y = np.log(d[o].to_numpy()) if log else d[o].to_numpy()
    b = within(X, y, fe_)
    blk = (np.floor(d.lat / 2) * 1000 + np.floor(d.lon / 2)).to_numpy()
    ub = np.unique(blk); idx = {k: np.flatnonzero(blk == k) for k in ub}
    bs = [within(X[ii], y[ii], fe_[ii]) for ii in
          (np.concatenate([idx[k] for k in rng.choice(ub, ub.size)]) for _ in range(nb))]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    f = (lambda v: np.exp(2 * v)) if log else (lambda v: 2 * v)
    return {"outcome": o, "controls": "+".join(extra) or "-", "scale": "ratio" if log else "difference",
            "cells": len(d), "est": f(b), "ci_lo": f(lo), "ci_hi": f(hi)}


def main() -> None:
    d = sample()
    print(f"{len(d):,} cells in the local FE sample", flush=True)
    d = d.join(cube_metrics(d)).join(monthly_kwet(d))
    dem = PROC / "cell_terrain_conus.csv"
    if dem.exists():
        d = d.join(pd.read_csv(dem).set_index("cell"))
    d.to_csv(PROC / "why_faster_cells.csv", float_format="%.5f")
    recs = []
    add = lambda r, tag="CONUS": (recs.append({"subset": tag, **r}), print(recs[-1], flush=True))
    add(fe(d, "k_wet_all"))
    add(fe(d[d.lon >= -97], "k_wet_all"), "east of 97W")
    add(fe(d[d.lon < -97], "k_wet_all"), "west of 97W")
    add(fe(d[d.lon < -100], "k_wet_all"), "west of 100W")
    for b in ("wet", "dry"):
        add(fe(d, f"k_day_{b}")); add(fe(d, f"k_night_{b}"))
        add(fe(d, f"pm_minus_am_{b}", log=False))
    for o in ("pm_minus_am_all", "pm_minus_am_rainday", "am_cold"):
        add(fe(d, o, log=False))
    for s in ("MAM", "JJA", "SON"):
        add(fe(d, f"vod_{s}"))
    add(fe(d, "k_wet_all", extra=("vod_JJA", "vod_SON")))
    add(fe(d, "theta_w", log=False)); add(fe(d, "theta_p95", log=False))
    add(fe(d, "theta_mid_wet", log=False)); add(fe(d, "L_wet_all"))
    add(fe(d, "n_events"))
    for m in range(4, 11):
        add(fe(d, f"k_wet_m{m:02d}"))
    if "slope_mean" in d:
        add(fe(d, "slope_mean")); add(fe(d, "relief"))
        add(fe(d, "k_wet_all", extra=("slope_mean", "relief")))
    res = pd.DataFrame(recs)
    res.to_csv(PROC / "why_faster.csv", index=False, float_format="%.4f")
    print(res.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
