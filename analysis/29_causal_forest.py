"""Heterogeneity of the cultivation signature: double machine learning (DML) and a causal forest.

Same sample, treatment and fixed effects as the local FE design (18/19):
    Y = ln k (k_wet_all; also k_wet_early), T = f_crop - f_grass, 1 degree block FE.
Block FE are removed first by within-block demeaning of Y and T (Frisch-Waugh); the nuisance models get each
covariate as level and as within-block deviation. Ratios crop/grass = exp(2 * tau).
All cross-fitting uses folds of 2 degree blocks (GroupKFold, 5 folds); CIs come from a 2 degree block bootstrap
(300 draws) of the final-stage regressions with the cross-fitted residuals held fixed.

A. Partially linear DML, average effect, with flexible (LightGBM) adjustment for growing covariate sets:
     W0 soil + climate (the linear FE covariates)      W1 = W0 + terrain (slope, relief, elevation)
     W2 = W1 + county tillage (intensive, no-till, cover-crop shares)
     W3 = W2 + crop mix of the 1 degree block's cropland
   Diagnostic only: W3c = W2 + crop mix of the cell's own cropland. It is undefined (filled) where the cell has
   little cropland, so it carries information on T itself and should not be conditioned on.
B. Subgroup effects (transparent heterogeneity): with the W1 residuals, the effect within terciles of each modifier,
   and the top - bottom tercile ratio.
C. Causal forest (econml CausalForestDML, W = W1, X = modifiers) for the CONUS map; honest checks over 10 random
   half-splits by 2 degree block (each half's forest, 500 trees, predicts the other half): BLP loading b
   (Chernozhukov et al. 2018; b > 0 means real heterogeneity, b = 1 ideal) and GATES by quartile of out-of-sample
   tau, reported as medians over splits. The cell-level forest intervals (ratio_lo/hi) ignore spatial dependence
   and are not used as significance. Climate modifiers vary almost only between regions (1-3% of their variance
   lies within 2 degree blocks; county tillage 17-18%), so part B also reports terciles of the within-region
   deviation of each modifier.

Modifiers X: sand, clay, ppt, tmean, vpdmax, slope, county tillage (intensive, no-till, cover), block crop mix
(winter grains, summer row crops, fallow as shares of the block's cropland, CDL 2017-2021).

Outputs: data/processed/causal_forest.csv, cell_cate_conus.csv
Run:     python analysis/29_causal_forest.py
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from econml.dml import CausalForestDML
from lightgbm import LGBMRegressor
from sklearn.model_selection import GroupKFold

HERE = Path(__file__).parent


def load(n, f):
    s = importlib.util.spec_from_file_location(n, HERE / f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


m22 = load("m22", "22_tillage.py")
PROC = m22.PROC
SEED = 20261112
rng = np.random.default_rng(SEED)
W0 = ["sand", "clay", "ppt", "tmean", "vpdmax"]
W1 = W0 + ["slope_mean", "relief", "elev"]
TILL = ["intensive", "notill", "cover"]
BMIX = ["b_winter", "b_summer", "b_fallow"]
CMIX = ["c_winter", "c_summer", "c_fallow"]
X_COLS = W0 + ["slope_mean"] + TILL + BMIX
NB = 300
NSPLIT = 10


def data() -> pd.DataFrame:
    d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
    d = d.join(pd.read_csv(PROC / "cell_stage_k_conus.csv").set_index("cell"))
    d = d.join(m22.cells_to_counties(d, pd.read_csv(PROC / "county_tillage.csv")))
    t = pd.read_csv(PROC / "cell_crop_types_conus.csv").set_index("cell").reindex(d.index)
    crop = t[["p_winter", "p_summer", "p_spring", "p_fallow", "p_alfalfa", "p_other"]].sum(axis=1)
    d["fe1"] = np.floor(d.lat) * 1000 + np.floor(d.lon)
    d["blk2"] = np.floor(d.lat / 2) * 1000 + np.floor(d.lon / 2)
    bt = t.groupby(d.fe1).transform("sum"); bcrop = crop.groupby(d.fe1).transform("sum")
    for c in ("winter", "summer", "fallow"):
        d[f"b_{c}"] = bt[f"p_{c}"] / bcrop
        d[f"c_{c}"] = (t[f"p_{c}"] / crop).where(crop > 0.05)
    for c in TILL + BMIX + CMIX:
        d[c] = d[c].fillna(d[c].median())
    return d


def wdemean(v, g):
    return v - pd.Series(v).groupby(g).transform("mean").to_numpy()


def lgbm():
    return LGBMRegressor(n_estimators=300, learning_rate=0.03, num_leaves=15, min_child_samples=40,
                         subsample=0.8, subsample_freq=1, colsample_bytree=0.8, verbose=-1, random_state=SEED)


def feats(d, cols):
    """Levels and within-1-degree-block deviations: Y and T are block-demeaned, so the nuisance models need the
    covariates' within-block deviations to remove their effect (levels alone cannot locate a cell in its block)."""
    F = d[cols].to_numpy(float)
    return np.column_stack([F, F - pd.DataFrame(F).groupby(d.fe1.to_numpy()).transform("mean").to_numpy()])


def residuals(Y, T, F, blk):
    yr, tr = np.empty(len(Y)), np.empty(len(Y))
    for a, b in GroupKFold(n_splits=5).split(F, groups=blk):
        yr[b] = Y[b] - lgbm().fit(F[a], Y[a]).predict(F[b])
        tr[b] = T[b] - lgbm().fit(F[a], T[a]).predict(F[b])
    return yr, tr


def boot(stat, blk, n=NB):
    ub = np.unique(blk); idx = {k: np.flatnonzero(blk == k) for k in ub}
    return np.array([stat(np.concatenate([idx[k] for k in rng.choice(ub, ub.size)])) for _ in range(n)])


def slope(yr, tr):
    return np.sum(tr * yr) / np.sum(tr * tr)


def rec(term, est, bs=None, f=lambda v: np.exp(2 * v), **kw):
    r = {"term": term, "est": f(est), **kw}
    if bs is not None:
        lo, hi = np.percentile(bs, [2.5, 97.5]); r.update(ci_lo=f(lo), ci_hi=f(hi))
    return r


def part_a(Y, T, d, blk):
    out, keep = [], None
    sets = {"W0 soil+climate": W0, "W1 +terrain": W1, "W2 +tillage": W1 + TILL, "W3 +block crop mix (constant within block: absorbed by FE, uninformative)": W1 + TILL + BMIX,
            "W3c +cell crop mix (diagnostic, leaks T)": W1 + TILL + CMIX}
    for name, cols in sets.items():
        yr, tr = residuals(Y, T, feats(d, cols), blk)
        if name.startswith("W1"):
            keep = (yr, tr)
        r2 = 1 - np.var(tr) / np.var(T)
        out.append(rec(f"A DML ATE {name}", slope(yr, tr), boot(lambda i: slope(yr[i], tr[i]), blk),
                       r2_T=r2))
        print(out[-1], flush=True)
    return out, keep


def part_b(yr, tr, d, blk):
    """Terciles of each modifier (between and within region) and of its deviation from the 2 degree block mean
    (within region only: separates moderation from regional differences)."""
    out = []
    for c in X_COLS:
        dev = d[c] - d[c].groupby(d.blk2).transform("mean")
        for kind, v in (("", d[c]), ("within-region ", dev)):
            if kind and dev.std() < 1e-9:
                continue
            q = np.digitize(v.to_numpy(), np.quantile(v, [1 / 3, 2 / 3]))
            if not kind:
                for k in range(3):
                    m = q == k
                    out.append(rec(f"B {c} tercile {k + 1}", slope(yr[m], tr[m]),
                                   boot(lambda i: slope(yr[i][m[i]], tr[i][m[i]]), blk), var=c))
            hi, lo = q == 2, q == 0
            out.append(rec(f"B {kind}{c} top/bottom tercile", slope(yr[hi], tr[hi]) - slope(yr[lo], tr[lo]),
                           boot(lambda i: slope(yr[i][hi[i]], tr[i][hi[i]]) - slope(yr[i][lo[i]], tr[i][lo[i]]), blk),
                           var=c, within_share=float(dev.var() / d[c].var())))
            print(out[-1], flush=True)
    return out


def forest(Y, T, X, W, groups, n=1000):
    est = CausalForestDML(model_y=lgbm(), model_t=lgbm(), discrete_treatment=False, cv=GroupKFold(n_splits=5),
                          n_estimators=n, min_samples_leaf=40, max_samples=0.45, honest=True, inference=True,
                          random_state=SEED, n_jobs=-1)
    est.fit(Y, T, X=X, W=W, groups=groups)
    return est


def part_c(Y, T, yr, tr, d, blk):
    X, W = d[X_COLS].to_numpy(), feats(d, W1)
    est = forest(Y, T, X, W, blk)
    tau = est.effect(X).ravel(); lb, ub_ = est.effect_interval(X, alpha=0.05)
    ate = est.ate_inference(X); lo, hi = ate.conf_int_mean()
    out = [{"term": "C forest ATE", "est": np.exp(2 * ate.mean_point), "ci_lo": np.exp(2 * lo), "ci_hi": np.exp(2 * hi)}]
    out += [{"term": f"C importance {c}", "est": float(v)} for c, v in zip(X_COLS, est.feature_importances_)]
    # honest checks over NSPLIT random half-splits by 2 degree block (Chernozhukov et al.: median of estimates and
    # of CI bounds); each half's forest predicts the other half
    ub = np.unique(blk)
    splits = []
    oos_first = None
    for sp in range(NSPLIT):
        a = np.isin(blk, rng.permutation(ub)[: ub.size // 2])
        oos = np.empty(len(Y))
        for fm, pm in ((a, ~a), (~a, a)):
            oos[pm] = forest(Y[fm], T[fm], X[fm], W[fm], blk[fm], n=500).effect(X[pm]).ravel()
        oos_first = oos if oos_first is None else oos_first
        tc = oos - oos.mean(); q = np.digitize(oos, np.quantile(oos, [0.25, 0.5, 0.75]))

        def blp(i):
            return np.linalg.lstsq(np.column_stack([tr[i], tr[i] * tc[i]]), yr[i], rcond=None)[0][1]
        bs = boot(blp, blk, n=200)
        row = {"b": blp(np.arange(len(Y))), "b_lo": np.percentile(bs, 2.5), "b_hi": np.percentile(bs, 97.5),
               "b_p": float((bs <= 0).mean())}
        for k in range(4):
            m = q == k
            g = boot(lambda i: slope(yr[i][m[i]], tr[i][m[i]]), blk, n=200)
            row.update({f"g{k}": slope(yr[m], tr[m]), f"g{k}_lo": np.percentile(g, 2.5), f"g{k}_hi": np.percentile(g, 97.5)})
        splits.append(row); print(f"   split {sp}: b = {row['b']:.3f}", flush=True)
    S = pd.DataFrame(splits).median()
    out.append({"term": f"C BLP heterogeneity loading b (median of {NSPLIT} splits)", "est": S.b, "ci_lo": S.b_lo,
                "ci_hi": S.b_hi, "p_le0": S.b_p})
    for k in range(4):
        out.append({"term": f"C GATES Q{k + 1} (median of {NSPLIT} splits)", "est": np.exp(2 * S[f"g{k}"]),
                    "ci_lo": np.exp(2 * S[f"g{k}_lo"]), "ci_hi": np.exp(2 * S[f"g{k}_hi"])})
    oos = oos_first
    cate = pd.DataFrame({"ratio": np.exp(2 * tau), "ratio_lo": np.exp(2 * lb.ravel()), "ratio_hi": np.exp(2 * ub_.ravel()),
                         "ratio_oos": np.exp(2 * oos)}, index=d.index)
    for r in out:
        print(r, flush=True)
    return out, cate


def run(d, outcome):
    d = d[d[outcome] > 0]
    g, blk = d.fe1.to_numpy(), d.blk2.to_numpy()
    Y = wdemean(np.log(d[outcome].to_numpy()), g)
    T = wdemean((d.f_stable_crop - d.f_stable_grass).to_numpy(), g)
    recs = [{"term": "cells", "est": len(d)}]
    # reference: within-block OLS with linear + square covariates (the 18 design)
    Z = ((d[W0] - d[W0].mean()) / d[W0].std())
    F = np.column_stack([Z, Z ** 2]); F = F - pd.DataFrame(F).groupby(g).transform("mean").to_numpy()
    yl = Y - F @ np.linalg.lstsq(F, Y, rcond=None)[0]; tl = T - F @ np.linalg.lstsq(F, T, rcond=None)[0]
    recs.append(rec("A linear FE (18 design)", slope(yl, tl), boot(lambda i: slope(yl[i], tl[i]), blk)))
    a, (yr, tr) = part_a(Y, T, d, blk); recs += a
    recs += part_b(yr, tr, d, blk)
    c, cate = part_c(Y, T, yr, tr, d, blk); recs += c
    return [{"outcome": outcome, **r} for r in recs], cate.add_prefix(f"{outcome}_")


def main() -> None:
    d = data()
    recs, cates = [], []
    for o in ("k_wet_all", "k_wet_early"):
        r, c = run(d, o); recs += r; cates.append(c)
    pd.concat(cates, axis=1).join(d[["lat", "lon"]]).to_csv(PROC / "cell_cate_conus.csv", float_format="%.5f")
    res = pd.DataFrame(recs)
    res.to_csv(PROC / "causal_forest.csv", index=False, float_format="%.4f")
    print(res.drop(columns=[c for c in res if c.startswith("var")]).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
