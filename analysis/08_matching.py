"""Matched contrast of drydown time scales between stable cropland and stable grassland cells.

Treated: cells with >= 80% stable cropland (CDL 2015-2021, 01); controls: cells with >= 80% stable
grassland. Each cropland cell is matched, with replacement, to its K = 3 nearest grassland cells in
the Mahalanobis distance of sand, clay (SoilGrids, 0-15 cm), precipitation, mean temperature and
maximum VPD (PRISM 2016-2024), among grassland cells within 250 km, keeping matches with a
distance <= CALIPER. Balance is reported as standardized mean differences (SMD).

Outcomes per cell (05): median tau of drydowns with R2 >= 0.5 in MAM, JJA, SON and all seasons,
the dry floor theta_w and the 95th percentile of soil moisture. The contrast is the mean over
cropland cells of log(tau_crop) - mean log(tau of its matches), reported as a ratio
exp(contrast). 95% CI by bootstrap over 2 x 2 degree blocks of cropland cells (500 draws).

Complement: OLS over all cells of log(tau) on the stable-crop and stable-grass fractions plus a
quadratic surface of the five covariates, with the same block bootstrap; reported as the ratio
for a cell going from all grass to all crop.

Outputs: data/processed/matching_balance.csv, matched_contrast.csv, regression_contrast.csv,
         matched_pairs.csv
Run:     python analysis/08_matching.py [--no-irrigated]
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import sys as _sys
_sys.path.insert(0, str(Path(__file__).parent))
import region  # noqa: E402
RS = region.SFX

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
COV = ["sand", "clay", "ppt", "tmean", "vpdmax"]
OUTC = ["tau_MAM", "tau_JJA", "tau_SON", "tau_all"]
K, RADIUS_KM, CALIPER, NBOOT = 3, 250.0, 1.0, 500
rng = np.random.default_rng(20261111)
NO_IRR = "--no-irrigated" in sys.argv  # drop cells with > 5% irrigated land (MIrAD-US 2017, 07b)
SFX = ("_noirr" if NO_IRR else "") + RS


def smd(a: pd.DataFrame, b: pd.DataFrame, cols) -> pd.Series:
    return pd.Series({c: (a[c].mean() - b[c].mean()) / np.sqrt((a[c].var() + b[c].var()) / 2) for c in cols})


def blocks(df: pd.DataFrame) -> np.ndarray:
    return (np.floor(df["lat"] / 2).astype(int) * 1000 + np.floor(df["lon"] / 2).astype(int)).to_numpy()


def boot(values: np.ndarray, blk: np.ndarray) -> tuple[float, float]:
    ub = np.unique(blk)
    idx = {b: np.flatnonzero(blk == b) for b in ub}
    est = []
    for _ in range(NBOOT):
        pick = rng.choice(ub, ub.size, replace=True)
        ii = np.concatenate([idx[b] for b in pick])
        est.append(np.nanmean(values[ii]))
    return tuple(np.nanpercentile(est, [2.5, 97.5]))


def main() -> None:
    d = pd.read_csv(PROC / f"drydown_cells{RS}.csv").set_index("cell")
    cv = pd.read_csv(PROC / f"cell_covariates{RS}.csv").set_index("cell")
    lu = pd.read_csv(PROC / region.CELLS).set_index("cell")[["f_stable_crop", "f_stable_grass"]]
    df = d.join(cv, rsuffix="_cv").join(lu).dropna(subset=COV)
    if NO_IRR:
        irr = pd.read_csv(PROC / f"cell_irrigation{RS}.csv").set_index("cell")["irr_frac"]
        df = df[irr.reindex(df.index).fillna(0) <= 0.05]
    crop = df[df["f_stable_crop"] >= 0.8]
    grass = df[df["f_stable_grass"] >= 0.8]
    print(f"cropland cells {len(crop):,}, grassland cells {len(grass):,}", flush=True)

    Z = df[COV]
    VI = np.linalg.inv(np.cov(Z.to_numpy().T))
    L = np.linalg.cholesky(VI)
    zc, zg = crop[COV].to_numpy() @ L, grass[COV].to_numpy() @ L  # Euclidean = Mahalanobis
    # candidates within RADIUS_KM, then nearest in covariate space
    km = lambda s: np.column_stack([s["lat"] * 111.0, s["lon"] * 111.0 * np.cos(np.radians(s["lat"]))])  # noqa: E731
    geo_tree = cKDTree(km(grass))
    pairs = []
    for i, nb in enumerate(geo_tree.query_ball_point(km(crop), r=RADIUS_KM)):
        if len(nb) < K:
            continue
        dist = np.linalg.norm(zg[nb] - zc[i], axis=1)
        order = np.argsort(dist)[:K]
        if dist[order[-1]] > CALIPER:
            continue
        for o in order:
            pairs.append((crop.index[i], grass.index[nb[o]], dist[o]))
    pr = pd.DataFrame(pairs, columns=["crop_cell", "grass_cell", "distance"])
    pr.to_csv(PROC / f"matched_pairs{SFX}.csv", index=False, float_format="%.4f")
    mc = crop.loc[pr["crop_cell"].unique()]
    mg = grass.loc[pr["grass_cell"]]
    print(f"matched cropland cells {len(mc):,} of {len(crop):,} ({len(mc) / len(crop):.0%}); "
          f"distinct grassland controls {pr['grass_cell'].nunique():,}", flush=True)

    cols = COV + ["theta_w", "theta_p95", "soc_0_5cm"]
    bal = pd.DataFrame({"smd_before": smd(crop, grass, cols), "smd_after": smd(mc, mg, cols)})
    bal.to_csv(PROC / f"matching_balance{SFX}.csv", float_format="%.3f")
    print(bal.round(2).to_string(), flush=True)

    recs = []
    blk = blocks(mc)
    for o in OUTC + ["theta_w", "theta_p95"]:
        logt = o.startswith("tau")
        f = np.log if logt else (lambda v: v)
        ctrl = pr.assign(v=f(grass.loc[pr["grass_cell"], o].to_numpy())).groupby("crop_cell")["v"].mean()
        diff = (f(mc[o]) - ctrl.reindex(mc.index)).to_numpy()
        lo, hi = boot(diff, blk)
        m = np.nanmean(diff)
        recs.append({"outcome": o, "n": int(np.isfinite(diff).sum()),
                     "estimate": float(np.exp(m)) if logt else float(m),
                     "ci_lo": float(np.exp(lo)) if logt else float(lo), "ci_hi": float(np.exp(hi)) if logt else float(hi),
                     "scale": "ratio crop/grass" if logt else "difference crop - grass (m3/m3)"})
    res = pd.DataFrame(recs)
    res.to_csv(PROC / f"matched_contrast{SFX}.csv", index=False, float_format="%.4f")
    print(res.round(3).to_string(index=False), flush=True)

    # complement: regression over all cells
    X0 = df[COV].to_numpy(); X0 = (X0 - X0.mean(0)) / X0.std(0)
    quad = [X0] + [X0[:, [i]] * X0[:, [j]] for i in range(5) for j in range(i, 5)]
    X = np.column_stack([np.ones(len(df)), df["f_stable_crop"], df["f_stable_grass"]] + quad)
    blk_all = blocks(df)
    regs = []
    for o in OUTC:
        y = np.log(df[o].to_numpy())
        ok = np.isfinite(y)
        beta = np.linalg.lstsq(X[ok], y[ok], rcond=None)[0]
        eff = beta[1] - beta[2]
        ub = np.unique(blk_all[ok]); idx = {b: np.flatnonzero(blk_all[ok] == b) for b in ub}
        bs = []
        for _ in range(200):
            ii = np.concatenate([idx[b] for b in rng.choice(ub, ub.size)])
            bb = np.linalg.lstsq(X[ok][ii], y[ok][ii], rcond=None)[0]
            bs.append(bb[1] - bb[2])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        regs.append({"outcome": o, "n": int(ok.sum()), "ratio_all_crop_vs_all_grass": float(np.exp(eff)),
                     "ci_lo": float(np.exp(lo)), "ci_hi": float(np.exp(hi))})
    rg = pd.DataFrame(regs)
    rg.to_csv(PROC / f"regression_contrast{SFX}.csv", index=False, float_format="%.4f")
    print(rg.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
