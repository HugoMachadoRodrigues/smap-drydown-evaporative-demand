"""Wet-end (drainage-stage) versus dry-end loss rates, cropland against grassland.

From the drydown pairs of 05 (mid-point soil moisture theta and loss rate L = -dtheta/dt), each
cell's moisture is scaled between its dry floor theta_w and its 95th percentile:
    theta_rel = (theta - theta_w) / (theta_p95 - theta_w)
and the loss per unit of water above the floor, k = L / (theta - theta_w) (1/day; equal to 1/tau
for a linear loss function), is summarized by its median in two bands:
    k_wet  theta_rel > 0.7        drainage dominates; reflects soil structure and conductivity
    k_dry  0.2 <= theta_rel < 0.5  evapotranspiration limited; reflects vegetation and climate
and their ratio k_wet / k_dry (the drainage boost). Bands need >= 15 pairs per cell and season.

Contrasts use the matched pairs of 08 without irrigated cells (matched_pairs_noirr.csv) and the
same regression over all non-irrigated cells, with the 2 x 2 degree block bootstrap of 08.

Outputs: data/processed/cell_loss_function.csv, loss_function_contrast.csv
Run:     python analysis/09_loss_function.py
"""

from __future__ import annotations

import importlib.util
import os
from pathlib import Path

import numpy as np
import pandas as pd

import sys as _sys
_sys.path.insert(0, str(Path(__file__).parent))
import region  # noqa: E402
RS = region.SFX

spec = importlib.util.spec_from_file_location("m08", Path(__file__).with_name("08_matching.py"))
m08 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m08)
PROC, DATA = m08.PROC, Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
SEASON = {12: "DJF", 1: "DJF", 2: "DJF", 3: "MAM", 4: "MAM", 5: "MAM", 6: "JJA", 7: "JJA", 8: "JJA",
          9: "SON", 10: "SON", 11: "SON"}
MIN_PAIRS = 15


def cell_table() -> pd.DataFrame:
    pr = pd.read_parquet(DATA / f"drydown_pairs{m08.RS}.parquet")
    cells = pd.read_csv(PROC / f"drydown_cells{m08.RS}.csv").set_index("cell")[["theta_w", "theta_p95"]]
    pr = pr.join(cells, on="cell")
    pr = pr[(pr["loss_rate"] > 0) & (pr["theta_p95"] > pr["theta_w"] + 0.02)]
    pr["rel"] = (pr["theta_mid"] - pr["theta_w"]) / (pr["theta_p95"] - pr["theta_w"])
    pr["k"] = pr["loss_rate"] / (pr["theta_mid"] - pr["theta_w"]).clip(lower=0.005)
    pr["season"] = pr["month"].map(SEASON)
    pr["band"] = np.where(pr["rel"] > 0.7, "wet", np.where((pr["rel"] >= 0.2) & (pr["rel"] < 0.5), "dry", None))
    pr = pr[pr["band"].notna() & (pr["season"] != "DJF")]
    out = []
    for season, sub in list(pr.groupby("season")) + [("all", pr)]:
        g = sub.groupby(["cell", "band"])["k"].agg(["median", "size"]).unstack("band")
        t = pd.DataFrame({f"k_wet_{season}": g[("median", "wet")].where(g[("size", "wet")] >= MIN_PAIRS),
                          f"k_dry_{season}": g[("median", "dry")].where(g[("size", "dry")] >= MIN_PAIRS)})
        t[f"boost_{season}"] = t[f"k_wet_{season}"] / t[f"k_dry_{season}"]
        out.append(t)
    return pd.concat(out, axis=1)


def main() -> None:
    lf = cell_table()
    lf.to_csv(PROC / f"cell_loss_function{m08.RS}.csv", float_format="%.5f")
    print(f"{len(lf):,} cells; k_wet_all available in {lf['k_wet_all'].notna().sum():,}", flush=True)
    cv = pd.read_csv(PROC / f"cell_covariates{m08.RS}.csv").set_index("cell")
    lu = pd.read_csv(PROC / m08.region.CELLS).set_index("cell")[["f_stable_crop", "f_stable_grass"]]
    irr = pd.read_csv(PROC / f"cell_irrigation{m08.RS}.csv").set_index("cell")["irr_frac"]
    df = lf.join(cv).join(lu).dropna(subset=m08.COV)
    df = df[irr.reindex(df.index).fillna(0) <= 0.05]
    pairs = pd.read_csv(PROC / f"matched_pairs_noirr{m08.RS}.csv")
    crop_ids = pairs["crop_cell"].unique()
    mc = df.loc[df.index.intersection(crop_ids)]
    blk = m08.blocks(mc)
    recs = []
    outcomes = [f"{q}_{s}" for q in ("k_wet", "k_dry", "boost") for s in ("all", "MAM", "JJA", "SON")]
    for o in outcomes:
        ctrl = pairs.assign(v=np.log(df[o].reindex(pairs["grass_cell"]).to_numpy())).groupby("crop_cell")["v"].mean()
        diff = (np.log(mc[o]) - ctrl.reindex(mc.index)).to_numpy()
        lo, hi = m08.boot(diff, blk)
        rec = {"outcome": o, "matched_n": int(np.isfinite(diff).sum()), "matched_ratio": float(np.exp(np.nanmean(diff))),
               "matched_lo": float(np.exp(lo)), "matched_hi": float(np.exp(hi))}
        # regression complement
        X0 = df[m08.COV].to_numpy(); X0 = (X0 - X0.mean(0)) / X0.std(0)
        quad = [X0] + [X0[:, [i]] * X0[:, [j]] for i in range(5) for j in range(i, 5)]
        X = np.column_stack([np.ones(len(df)), df["f_stable_crop"], df["f_stable_grass"]] + quad)
        y = np.log(df[o].to_numpy()); ok = np.isfinite(y)
        beta = np.linalg.lstsq(X[ok], y[ok], rcond=None)[0]
        ba = m08.blocks(df)[ok]; ub = np.unique(ba); idx = {b: np.flatnonzero(ba == b) for b in ub}
        bs = []
        for _ in range(200):
            ii = np.concatenate([idx[b] for b in m08.rng.choice(ub, ub.size)])
            bb = np.linalg.lstsq(X[ok][ii], y[ok][ii], rcond=None)[0]
            bs.append(bb[1] - bb[2])
        lo2, hi2 = np.percentile(bs, [2.5, 97.5])
        rec.update({"regression_n": int(ok.sum()), "regression_ratio": float(np.exp(beta[1] - beta[2])),
                    "regression_lo": float(np.exp(lo2)), "regression_hi": float(np.exp(hi2))})
        recs.append(rec)
    res = pd.DataFrame(recs)
    res.to_csv(PROC / f"loss_function_contrast{m08.RS}.csv", index=False, float_format="%.4f")
    with pd.option_context("display.width", 200):
        print(res.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
