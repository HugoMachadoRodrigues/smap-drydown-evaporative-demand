"""Canonical within-block estimator and spatial block bootstrap, shared by 33-36 (pre-submission revision).

Model (Section 3.3):  ln y = b * T + sum_c (g_c z_c + h_c z_c^2) + block FE,  T = f_crop - f_grass,
z = standardised covariates (sand, clay, ppt, tmean, vpdmax). Reported ratio exp(2b): an all-crop cell against an
all-grass cell of the same 1 degree block.

Inference: cluster (block) bootstrap over 2 x 2 degree blocks, B = 2000, seed 20261113. Blocks are drawn with
replacement; a block drawn twice enters as two distinct copies (its fixed-effect groups are relabelled), so the
within transformation of each copy is computed separately. Percentile intervals.
Every estimate in the revised manuscript uses this routine, so one point estimate has one interval.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

COV = ["sand", "clay", "ppt", "tmean", "vpdmax"]
SEED, B = 20261113, 2000


def fe_codes(lat, lon, deg=1.0):
    return pd.factorize(np.floor(np.asarray(lat) / deg) * 10000 + np.floor(np.asarray(lon) / deg))[0]


def demean(M, g):
    n = np.bincount(g)
    if M.ndim == 1:
        return M - (np.bincount(g, M) / n)[g]
    return M - np.column_stack([np.bincount(g, M[:, j]) / n for j in range(M.shape[1])])[g]


def ols_within(X, y, g):
    return np.linalg.lstsq(demean(X, g), demean(y, g), rcond=None)[0]


def design(d: pd.DataFrame, treat, cov=COV, extra=()):
    """treat: list of 1-D arrays (the terms of interest, first columns). Covariates standardised on d."""
    cs = list(cov) + list(extra)
    Z = ((d[cs] - d[cs].mean()) / d[cs].std()).to_numpy()
    Zq = ((d[list(cov)] - d[list(cov)].mean()) / d[list(cov)].std()).to_numpy() ** 2
    return np.column_stack(list(treat) + [Z, Zq])


def estimate(d: pd.DataFrame, y, treat, nterm=1, fe_deg=1.0, boot_deg=2.0, cov=COV, extra=(), nb=B, seed=SEED,
             return_draws=False, align=False):
    """align=True draws from all bootstrap blocks of d (also those without data for this y), so that fits of several
    outcomes on the same d share their draws (joint bands over the crop x month family).
    FE blocks must nest in bootstrap blocks; each draw then only re-weights per-block cross-products of the demeaned
    data, which is algebraically identical to the cell-level resampling with relabelled copies.
    y: outcome array (already logged if needed). Returns dict with est (array of nterm coefficients),
    lo/hi percentile limits and sample sizes. Rows with non-finite y or covariates are dropped."""
    X = design(d, treat, cov, extra)
    y = np.asarray(y, float)
    ok = np.isfinite(y) & np.isfinite(X).all(1)
    blk_all = fe_codes(d.lat, d.lon, boot_deg)
    d, X, y = d[ok], X[ok], y[ok]
    g = fe_codes(d.lat, d.lon, fe_deg)
    b = ols_within(X, y, g)[:nterm]
    blk = blk_all[ok] if align else fe_codes(d.lat, d.lon, boot_deg)
    assert abs(boot_deg / fe_deg - round(boot_deg / fe_deg)) < 1e-9, "FE blocks must nest in bootstrap blocks"
    nblk, gmax = (blk_all.max() + 1 if align else blk.max() + 1), g.max() + 1
    Xd, yd = demean(X, g), demean(y, g)
    XX = np.zeros((nblk, X.shape[1], X.shape[1])); Xy = np.zeros((nblk, X.shape[1]))
    for k in range(nblk):
        m = blk == k
        if m.any():
            XX[k], Xy[k] = Xd[m].T @ Xd[m], Xd[m].T @ yd[m]
    rng = np.random.default_rng(seed)
    draws = np.empty((nb, nterm))
    for i in range(nb):
        w = np.bincount(rng.integers(0, nblk, nblk), minlength=nblk).astype(float)
        draws[i] = np.linalg.lstsq(np.tensordot(w, XX, 1), w @ Xy, rcond=None)[0][:nterm]
    lo, hi = np.percentile(draws, [2.5, 97.5], axis=0)
    out = {"est": b, "lo": lo, "hi": hi, "cells": int(ok.sum()), "fe_blocks": int(gmax), "boot_blocks": int(np.unique(blk).size),
           "se": draws.std(0, ddof=1)}
    if return_draws:
        out["draws"] = draws
    return out


def ratio_row(name, r, j=0, scale=2.0, **extra):
    """exp(scale * b): scale 2 for T = f_crop - f_grass in [-1, 1]; 1 for a share or a bin dummy."""
    return {"quantity": name, "ratio": float(np.exp(scale * r["est"][j])), "ci_lo": float(np.exp(scale * r["lo"][j])),
            "ci_hi": float(np.exp(scale * r["hi"][j])), "cells": r["cells"], "fe_blocks": r["fe_blocks"],
            "boot_blocks": r["boot_blocks"], **extra}


def pairwise_contrast(a, b):
    """Percentile interval (2.5-97.5%) and two-sided bootstrap p of a - b from independent draws a and b, over all pairs."""
    b = np.sort(np.asarray(b, float)); a = np.asarray(a, float)
    ge = np.searchsorted(b, a, side="right")  # pairs with b <= a, that is a - b >= 0
    le = b.size - np.searchsorted(b, a, side="left")  # pairs with b >= a
    n = a.size * b.size
    d = (a[:, None] - b[None, :: max(1, b.size // 5000)]).ravel()
    return float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5)), float(min(1.0, 2 * min(ge.sum(), le.sum()) / n))
