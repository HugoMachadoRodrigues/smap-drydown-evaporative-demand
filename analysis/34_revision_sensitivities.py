"""Pre-submission revision: one estimator, one bootstrap, and the sensitivity analyses of the manuscript.

All estimates use fe_common (1 degree block FE; 2 degree block bootstrap, B = 2000, seed 20261113) on the 12,179 cells
of the whole-cell sample (44), so every number in the manuscript has one interval.

A  Headline estimates re-run with the canonical bootstrap (k_wet by season, k_dry, unscaled loss, early/late, dose
   bins, bootstrap block size, VOD and terrain controls, east/west of 97 W, VPD and sand interactions) and the
   permutation diagnostic (1,000 within-block permutations; Monte Carlo p = (r + 1)/(n + 1)).
B  Rate definition: log rate k_log = ln[(th_a - th_w)/(th_b - th_w)]/dt; non-positive pairs kept; observation
   spacing (dt) by cover; k from pairs with dt <= 2 d only.
C  Drydown stage: first pair only (j = 0); pairs starting 0-1 d after the wetting observation (manuscript "early");
   paired test of early vs late (cell-level ln k_early - ln k_late on T, same cells); wetting size, initial wetness,
   wetting interval and drydown length by cover.
D  Rain: Daymet v4 (Apr-Oct 2015-2020). Wetting confirmed (>= 2 mm on the days from the previous observation to the
   wetting observation) and less than 1 mm on the days strictly between t0 and tb; two stricter variants
   require the wetting rain before t0 and zero rain on every day from ta to tb, or from t0 to tb. Same period
   without the rain screen, and the CDL period 2015-2021, for comparison. Rain-to-first-observation interval.
E  Radiometric support: crop/grass shares and soil covariates smoothed with a Gaussian kernel of 33 km (contributing
   domain of the 9 km enhanced posting) and 40 km FWHM over the EASE2 grid; neighbourhood-homogeneous cells; thinned
   samples (every 2nd and 4th row/column, 18 and 36 km spacing). Residual spatial correlation by distance.
F  Crop types with grassland/pasture alone as reference (hay, shrubland and other classes as their own shares), seasonal estimates, monthly
   estimates with simultaneous (sup-t) 95% bands over the crop x month family; share distributions.

Outputs: data/processed/revision_estimates.csv (ratios), revision_levels.csv (differences in levels),
         revision_residual_correlation.csv
Run:     python analysis/34_revision_sensitivities.py
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import fe_common as F  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
EASE_RES = 9.008055210146  # km
R, L = [], []


def add(section, name, r, j=0, scale=2.0, **kw):
    R.append(F.ratio_row(name, r, j, scale, section=section, **kw))
    x = R[-1]
    print(f"[{section}] {name}: {x['ratio']:.3f} ({x['ci_lo']:.3f}-{x['ci_hi']:.3f}) n={x['cells']}", flush=True)


def add_level(section, name, r, j=0, scale=2.0, **kw):
    L.append({"section": section, "quantity": name, "diff": float(scale * r["est"][j]), "ci_lo": float(scale * r["lo"][j]),
              "ci_hi": float(scale * r["hi"][j]), "cells": r["cells"], **kw})
    x = L[-1]
    print(f"[{section}] {name}: {x['diff']:+.4f} ({x['ci_lo']:+.4f} to {x['ci_hi']:+.4f}) n={x['cells']}", flush=True)


def logy(s):
    s = np.asarray(s, float)
    return np.where(s > 0, np.log(np.where(s > 0, s, 1)), np.nan)


# ---------------------------------------------------------------- data
def load():
    d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
    d["T"] = d.f_stable_crop - d.f_stable_grass
    p = pd.read_parquet(DATA / "pairs_detail_conus.parquet")
    day0 = np.datetime64(p.day0.iat[0]); p = p.drop(columns="day0")
    p = p[p.cell.isin(d.index)].join(d[["theta_w", "theta_p95"]], on="cell").reset_index(drop=True)
    p["dt"] = (p.tb - p.ta).astype(np.float32)
    p["loss"] = (p.th_a - p.th_b) / p.dt
    p["mid"] = (p.th_a + p.th_b) / 2
    p["rel"] = (p.mid - p.theta_w) / (p.theta_p95 - p.theta_w)
    p["k"] = p.loss / (p.mid - p.theta_w).clip(lower=0.005)
    xa, xb = p.th_a - p.theta_w, p.th_b - p.theta_w
    p["klog"] = np.where((xa > 0) & (xb > 0), np.log(xa.clip(lower=1e-6) / xb.clip(lower=1e-6)) / p.dt, np.nan)
    p["year"] = ((day0 + p.ta.to_numpy().astype("timedelta64[D]")).astype("datetime64[Y]").astype(int) + 1970).astype(np.int16)
    p["since"] = p.ta - p.t0
    p["valid"] = p.theta_p95 > p.theta_w + 0.02
    return d, p, day0


def cell_stat(p, mask=None, col="k", minp=15, stat="median"):
    x = p if mask is None else p.loc[mask]
    g = x.groupby("cell")[col]
    v = g.agg(stat) if isinstance(stat, str) else g.apply(stat)
    return v.where(g.size() >= minp)


def fe_ratio(d, series, section, name, treat=None, scale=2.0, **kw):
    y = logy(series.reindex(d.index))
    r = F.estimate(d, y, [d["T"].to_numpy() if treat is None else treat], **{k: v for k, v in kw.items() if k in ("boot_deg", "extra", "fe_deg")})
    add(section, name, r, scale=scale, **{k: v for k, v in kw.items() if k not in ("boot_deg", "extra", "fe_deg")})
    return r


# ---------------------------------------------------------------- A headline
def part_a(d, p):
    T = d["T"].to_numpy()
    wet = p.valid & (p.rel > 0.7) & p.month.between(3, 11)
    k_wet = cell_stat(p, wet & (p.loss > 0))
    ok = np.isfinite(k_wet.reindex(d.index)) & np.isfinite(d.k_wet_all)
    print("check: rebuilt k_wet vs 05/09 k_wet_all, corr %.4f, median ratio %.4f" % (
        np.corrcoef(np.log(k_wet.reindex(d.index)[ok]), np.log(d.k_wet_all[ok]))[0, 1],
        np.median(k_wet.reindex(d.index)[ok] / d.k_wet_all[ok])))
    for o, lab in (("k_wet_all", "k wet stage, Mar-Nov (primary)"), ("k_wet_MAM", "k wet, MAM"), ("k_wet_JJA", "k wet, JJA"),
                   ("k_wet_SON", "k wet, SON"), ("k_dry_all", "k dry stage (rel 0.2-0.5)")):
        fe_ratio(d, d[o], "A", lab)
    # unscaled loss with the same pairs and threshold as the primary k
    fe_ratio(d, cell_stat(p, wet & (p.loss > 0), col="loss"), "A", "unscaled loss rate, wet stage, Mar-Nov")
    st = pd.read_csv(PROC / "cell_stage_k_conus.csv").set_index("cell")
    for o, lab in (("k_wet_early", "early (pairs starting 0-1 d after wetting, Apr-Oct)"),
                   ("k_wet_late", "late (pairs starting >= 2 d after wetting, Apr-Oct)")):
        fe_ratio(d, st[o], "A", lab)
    for bd in (1, 2, 4):
        fe_ratio(d, d.k_wet_all, "A", f"primary k, bootstrap over {bd} deg blocks", boot_deg=bd)
    y = logy(d.k_wet_all)
    for extra, lab in ((("vod_MAM", "vod_JJA", "vod_SON"), "with seasonal VOD"), (("slope_mean", "relief"), "with slope and relief")):
        r = F.estimate(d, y, [T], extra=extra); add("A", f"primary k, {lab}", r)
    for lab, m in (("west of 97 W", d.lon < -97), ("east of 97 W", d.lon >= -97)):
        e = d[m]; r = F.estimate(e, logy(e.k_wet_all), [e["T"].to_numpy()]); add("A", f"primary k, {lab}", r)
    bins = [(0.2, 0.4), (0.4, 0.6), (0.6, 0.8), (0.8, 1.01)]
    X = [((d.f_stable_crop >= a) & (d.f_stable_crop < b)).astype(float).to_numpy() for a, b in bins]
    r = F.estimate(d, y, X, nterm=4)
    for j, (a, b) in enumerate(bins):
        add("A", f"dose: crop share {a:.1f}-{min(b, 1):.1f} vs < 0.2", r, j=j, scale=1.0)
    Z = (d[F.COV] - d[F.COV].mean()) / d[F.COV].std()
    for mod in ("vpdmax", "sand"):
        r = F.estimate(d, y, [T, T * Z[mod].to_numpy()], nterm=2)
        add("A", f"interaction: change in crop effect per SD {mod}", r, j=1)
    # permutation diagnostic
    g = F.fe_codes(d.lat, d.lon); Xc = F.design(d, [T]); okp = np.isfinite(y)
    obs = np.exp(2 * F.ols_within(Xc[okp], y[okp], g[okp])[0])
    rng = np.random.default_rng(F.SEED)
    order = np.argsort(g, kind="stable"); starts = np.r_[0, np.flatnonzero(np.diff(g[order])) + 1]
    grp = np.split(order, starts[1:]); draws = []
    for _ in range(1000):
        Tp = T.copy()
        for ix in grp:
            Tp[ix] = T[rng.permutation(ix)]
        Xp = Xc.copy(); Xp[:, 0] = Tp
        draws.append(np.exp(2 * F.ols_within(Xp[okp], y[okp], g[okp])[0]))
    draws = np.array(draws)
    r_ = int((np.abs(np.log(draws)) >= abs(np.log(obs))).sum())
    R.append({"section": "A", "quantity": "permutation diagnostic (1,000 within-block permutations of T)", "ratio": obs,
              "ci_lo": float(np.percentile(draws, 2.5)), "ci_hi": float(np.percentile(draws, 97.5)), "cells": int(okp.sum()),
              "note": f"exceedances {r_}; Monte Carlo p = {(r_ + 1) / 1001:.4f}; interval = 2.5-97.5% of permuted ratios"})
    print(R[-1])
    return wet


# ---------------------------------------------------------------- B rate definition
def part_b(d, p, wet):
    pos = wet & (p.loss > 0)
    fe_ratio(d, cell_stat(p, pos, col="klog"), "B", "log rate k_log, wet stage, Mar-Nov")
    allp = wet
    fe_ratio(d, cell_stat(p, allp, col="k"), "B", "k incl. non-positive pairs (median), wet stage")
    nonpos = cell_stat(p, allp, col="loss", stat=lambda s: (s <= 0).mean())
    r = F.estimate(d, nonpos.reindex(d.index).to_numpy(), [d["T"].to_numpy()]); add_level("B", "share of non-positive pairs", r,
                                                                                         mean=float(nonpos.mean()))
    dtm = cell_stat(p, pos, col="dt", stat="mean")
    r = F.estimate(d, dtm.reindex(d.index).to_numpy(), [d["T"].to_numpy()]); add_level("B", "mean pair spacing dt (d)", r,
                                                                                    mean=float(dtm.mean()))
    for v in (1, 2, 3):
        sh = cell_stat(p, pos, col="dt", stat=lambda s, v=v: (s == v).mean() if v < 3 else (s >= 3).mean())
        r = F.estimate(d, sh.reindex(d.index).to_numpy(), [d["T"].to_numpy()])
        add_level("B", f"share of pairs with dt {'=' if v < 3 else '>='} {v} d", r, mean=float(sh.mean()))
    fe_ratio(d, cell_stat(p, pos & (p.dt <= 2), minp=10), "B", "k from pairs with dt <= 2 d")
    fe_ratio(d, cell_stat(p, pos & (p.dt == 1), minp=8), "B", "k from pairs with dt = 1 d")


# ---------------------------------------------------------------- C stage
def part_c(d, p, wet):
    T = d["T"].to_numpy()
    aprOct = p.month.between(4, 10)
    pos = p.valid & (p.rel > 0.7) & (p.th_b < p.th_a) & aprOct
    early, late, first = pos & (p.since <= 1), pos & (p.since >= 2), pos & (p.j == 0)
    ke, kl, kf = cell_stat(p, early, minp=8), cell_stat(p, late, minp=8), cell_stat(p, first, minp=8)
    fe_ratio(d, ke, "C", "early: pairs starting 0-1 d after wetting obs (as in manuscript)")
    fe_ratio(d, kf, "C", "first pair only (j = 0)")
    fe_ratio(d, cell_stat(p, pos & (p.j >= 1), minp=8), "C", "all later pairs (j >= 1)")
    fe_ratio(d, kl, "C", "late: pairs starting >= 2 d after wetting obs")
    both = ke.reindex(d.index).notna() & kl.reindex(d.index).notna()
    e = d[both]
    for nm, s in (("early, cells with both", ke), ("late, cells with both", kl)):
        r = F.estimate(e, logy(s.reindex(e.index)), [e["T"].to_numpy()]); add("C", nm, r)
    diff = logy(ke.reindex(e.index)) - logy(kl.reindex(e.index))
    r = F.estimate(e, diff, [e["T"].to_numpy()]); add("C", "paired test: early/late ratio of crop-grass ratios", r)
    bothf = kf.reindex(d.index).notna() & cell_stat(p, pos & (p.j >= 1), minp=8).reindex(d.index).notna()
    e2 = d[bothf]
    diff2 = logy(kf.reindex(e2.index)) - logy(cell_stat(p, pos & (p.j >= 1), minp=8).reindex(e2.index))
    r = F.estimate(e2, diff2, [e2["T"].to_numpy()]); add("C", "paired test: first pair / later pairs", r)
    # event descriptors (per drydown, Apr-Oct)
    ev = p[p.valid & aprOct & (p.j == 0)].copy()
    ev["jump"] = np.nan
    ev["rel0"] = (ev.th_a - ev.theta_w) / (ev.theta_p95 - ev.theta_w)
    ev["gap"] = (ev.t0 - ev.t_prev).astype(float)
    lens = p[p.valid & aprOct].groupby(["cell", "ev"]).tb.max() - p[p.valid & aprOct].groupby(["cell", "ev"]).t0.first()
    ev = ev.join(lens.rename("length"), on=["cell", "ev"])
    for col, lab in (("rel0", "relative wetness at the wetting observation"), ("gap", "wetting interval t0 - t_prev (d)"),
                     ("length", "drydown length (d)"), ("dt", "first-pair spacing (d)")):
        s = cell_stat(ev, None, col=col, minp=5)
        r = F.estimate(d, s.reindex(d.index).to_numpy(), [T]); add_level("C", lab, r, mean=float(s.mean()))
    return early, late


# ---------------------------------------------------------------- D rain
def part_d(d, p, day0):
    z = np.load(DATA / "daymet_prcp_sample.npz")
    ddates = z["dates"].astype("datetime64[D]"); P = z["prcp"].astype(np.float32)
    off = (ddates - day0).astype(int)
    nday = off.max() + 2
    full = np.full((nday, P.shape[1]), np.nan, np.float32); full[off] = P
    C = np.vstack([np.zeros((1, P.shape[1]), np.float32), np.nancumsum(full, 0, dtype=np.float64).astype(np.float32)])
    Nn = np.vstack([np.zeros((1, P.shape[1]), np.int32), np.cumsum(np.isnan(full), 0, dtype=np.int32)])
    import json
    col = pd.Series({int(c): i for i, c in enumerate(json.loads((DATA / "lst_aqua" / "cells.json").read_text()))})  # column order of the Daymet extract
    q = p[(p.tb < nday - 1) & (p.t_prev >= off.min())].copy()
    ci = col.reindex(q.cell).to_numpy()

    def rsum(lo, hi):  # inclusive day range; nan if any day missing, 0 if empty
        lo, hi = np.asarray(lo), np.asarray(hi)
        empty = hi < lo
        hi2 = np.where(empty, lo, hi)
        s = C[hi2 + 1, ci] - C[lo, ci]
        miss = (Nn[hi2 + 1, ci] - Nn[lo, ci]) > 0
        return np.where(empty, 0.0, np.where(miss, np.nan, s))

    q["rain_wet"] = rsum(q.t_prev, q.t0)
    q["rain_wet_strict"] = rsum(q.t_prev, q.t0 - 1)
    q["rain_t0"] = rsum(q.t0, q.t0)
    # overpasses are at 06:00 and Daymet days are calendar days: rain on day t0 is mostly the wetting itself and rain on
    # day tb mostly falls after the second overpass, so the screen covers the days strictly between t0 and tb; the
    # strict screen also requires both end days (t0 and tb) to be dry
    q["rain_in"] = rsum(q.t0 + 1, q.tb - 1)
    q["rain_in_strict"] = rsum(q.t0, q.tb)
    lag = np.full(len(q), np.nan)
    for k in range(4, -1, -1):  # last day with >= 1 mm in [t_prev, t0]
        dday = q.t0.to_numpy() - k
        v = full[np.clip(dday, 0, nday - 1), ci]
        hit = (dday >= q.t_prev.to_numpy()) & (v >= 1)
        lag = np.where(hit, k, lag)
    q["lag"] = lag
    period = q.month.between(4, 10) & (q.year <= 2020)
    base = q.valid & (q.rel > 0.7) & (q.loss > 0) & period
    conf = base & (q.rain_wet >= 2) & (q.rain_in < 1)
    strict = base & (q.rain_wet_strict >= 2) & (q.rain_in_strict == 0)
    q["rain_pair"] = rsum(q.ta, q.tb)
    pairdry = base & (q.rain_wet_strict >= 2) & (q.rain_pair == 0)
    print("pairs: period %d, rain-confirmed %d (%.0f%%), strict %d" % (base.sum(), conf.sum(), 100 * conf.mean() / base.mean(), strict.sum()))
    ev0 = q[period & (q.j == 0) & q.valid]
    R.append({"section": "D", "quantity": "share of drydowns with Daymet-confirmed wetting (>= 2 mm)", "ratio": float((ev0.rain_wet >= 2).mean()),
              "note": "not a ratio: share over all Apr-Oct 2015-2020 drydowns"})
    for minp in (8, 15):
        fe_ratio(d, cell_stat(q, base, minp=minp), "D", f"k wet, Apr-Oct 2015-2020, no rain screen (>= {minp} pairs)")
        fe_ratio(d, cell_stat(q, conf, minp=minp), "D", f"k wet, rain-confirmed, no intermediate rain (>= {minp} pairs)")
    for minp in (8, 15):
        fe_ratio(d, cell_stat(q, strict, minp=minp), "D", f"k wet, no rain from t0 to tb (>= {minp} pairs)")
        fe_ratio(d, cell_stat(q, pairdry, minp=minp), "D", f"k wet, no rain from ta to tb (>= {minp} pairs)")
    for lab, m in (("early", q.since <= 1), ("first pair", q.j == 0), ("late", q.since >= 2)):
        fe_ratio(d, cell_stat(q, conf & m & (q.th_b < q.th_a), minp=5), "D", f"{lab}, rain-confirmed (>= 5 pairs)")
    ke = cell_stat(q, conf & (q.since <= 1), minp=5); kl = cell_stat(q, conf & (q.since >= 2), minp=5)
    both = ke.reindex(d.index).notna() & kl.reindex(d.index).notna(); e = d[both]
    r = F.estimate(e, logy(ke.reindex(e.index)) - logy(kl.reindex(e.index)), [e["T"].to_numpy()])
    add("D", "paired test early/late, rain-confirmed", r)
    s = cell_stat(ev0[ev0.rain_wet >= 2], None, col="lag", minp=5, stat="mean")
    r = F.estimate(d, s.reindex(d.index).to_numpy(), [d["T"].to_numpy()]); add_level("D", "rain-to-wetting-observation lag (d)", r, mean=float(s.mean()))
    dist = ev0[ev0.rain_wet >= 2].lag.value_counts(normalize=True).sort_index()
    print("lag distribution:", dist.round(3).to_dict())
    R.append({"section": "D", "quantity": "lag distribution (share of confirmed drydowns by days rain-to-obs)", "ratio": np.nan,
              "note": "; ".join(f"{int(k)} d: {v:.2f}" for k, v in dist.items())})
    wet = p.valid & (p.rel > 0.7) & p.month.between(3, 11) & (p.loss > 0)
    for minp in (10, 15):
        ka, kb = cell_stat(p, wet & (p.year <= 2021), minp=minp), cell_stat(p, wet & (p.year >= 2022), minp=minp)
        fe_ratio(d, ka, "D", f"k wet, 2015-2021 (>= {minp} pairs)"); fe_ratio(d, kb, "D", f"k wet, 2022-2026 (>= {minp} pairs)")
        e = d[(ka.reindex(d.index).notna() & kb.reindex(d.index).notna()).to_numpy()]
        for lab, kk in (("2015-2021", ka), ("2022-2026", kb), ("full record", d.k_wet_all)):
            fe_ratio(e, kk, "D", f"k wet, {lab}, cells with >= {minp} pairs in both periods")


# ---------------------------------------------------------------- E radiometric support
def smooth(grid_df, cols, fwhm_km):
    sig = fwhm_km / 2.3548 / EASE_RES
    h = int(np.ceil(3 * sig))
    r0, c0 = grid_df.row.min() - h, grid_df.col.min() - h
    nr, nc = grid_df.row.max() - r0 + h + 1, grid_df.col.max() - c0 + h + 1
    rr, cc = (grid_df.row - r0).to_numpy(), (grid_df.col - c0).to_numpy()
    yy, xx = np.mgrid[-h:h + 1, -h:h + 1]
    w = np.exp(-(yy ** 2 + xx ** 2) / (2 * sig ** 2))
    out = {}
    from scipy.signal import fftconvolve
    for c_ in cols:
        v = np.zeros((nr, nc)); m = np.zeros((nr, nc))
        ok = np.isfinite(grid_df[c_].to_numpy())
        v[rr[ok], cc[ok]] = grid_df[c_].to_numpy()[ok]; m[rr[ok], cc[ok]] = 1
        num, den = fftconvolve(v, w, mode="same"), fftconvolve(m, w, mode="same")
        out[c_] = pd.Series(num[rr, cc] / np.maximum(den[rr, cc], 1e-9), index=grid_df.index)
    return pd.DataFrame(out)


def support(fw, index):
    """Cropland and grassland shares and soil averaged over a Gaussian kernel (FWHM fw km), for the cells in index.
    Cover: kernel sum of the shares of the whole cell / kernel sum of the area with valid CDL data (48), so that a cell
    that is always in other classes counts as zero cover and a cell outside the CDL counts as missing. Soil: mean over
    the cells with data. `present`: the cover renormalised over the cells of the table only (version 1.0.0)."""
    lu = pd.read_csv(PROC / "conus_conversion_cells.csv").set_index("cell")
    vs = pd.read_csv(PROC / "cdl_valid_share.csv").set_index("cell")
    cv = pd.read_csv(PROC / "cell_covariates_conus.csv").set_index("cell")[["sand", "clay"]]
    sh = ["f_stable_crop", "f_stable_grass"]
    g = vs.join(lu[sh], how="left")
    g[sh] = g[sh].fillna(0.0)
    g = g[g.valid_share > 0].join(cv)
    s = smooth(g, sh + ["valid_share", "sand", "clay"], fw)
    out = pd.DataFrame({c: s[c] / s.valid_share for c in sh} | {c: s[c] for c in ("sand", "clay")})
    old = smooth(lu[["row", "col"] + sh], sh, fw)
    out["T_present"] = (old.f_stable_crop - old.f_stable_grass).reindex(out.index)
    out["n_zero_cells"] = len(g.index.difference(lu.index))
    return out.reindex(index)


def part_e(d):
    old = pd.read_csv(PROC / "why_faster_cells_classified_denominator.csv").set_index("cell")
    for lab, e, tt in (("conditional shares, conditional 80% filter", old, old.f_stable_crop - old.f_stable_grass),
                       ("conditional shares, whole-cell sample", d, d.fc_stable_crop - d.fc_stable_grass)):
        for o, on in (("k_wet_all", "k wet"), ("k_dry_all", "k dry")):
            r = F.estimate(e, logy(e[o]), [tt.to_numpy()]); add("E", f"denominator: {lab}, {on}", r)
    y = logy(d.k_wet_all)
    for fw in (33, 40):
        s = support(fw, d.index)
        Ts = (s.f_stable_crop - s.f_stable_grass).to_numpy()
        print(f"{fw} km: {int(s.n_zero_cells.iloc[0])} zero-cover cells added; |dT| against the cells-present kernel max {np.nanmax(np.abs(Ts - s.T_present)):.4f}, mean {np.nanmean(np.abs(Ts - s.T_present)):.5f}")
        r = F.estimate(d.assign(sand=s.sand, clay=s.clay), y, [s.T_present.to_numpy()]); add("E", f"T smoothed {fw} km, kernel renormalised over the cells of the table only", r)
        e = d.copy(); e["sand"], e["clay"] = s.sand.to_numpy(), s.clay.to_numpy()
        r = F.estimate(e, y, [Ts]); add("E", f"T smoothed, Gaussian {fw} km FWHM (soil smoothed too)", r)
        r = F.estimate(d, y, [Ts]); add("E", f"T smoothed {fw} km, cell-scale soil", r)
        r = F.estimate(d, y, [d["T"].to_numpy(), Ts], nterm=2)
        add("E", f"cell T, jointly with smoothed {fw} km T", r, j=0); add("E", f"smoothed {fw} km T, jointly with cell T", r, j=1)
        if fw == 33:
            hom = np.abs(d["T"].to_numpy() - Ts) < 0.25
            e = d[hom]; r = F.estimate(e, logy(e.k_wet_all), [e["T"].to_numpy()]); add("E", "homogeneous neighbourhood |T - T33| < 0.25", r)
            R[-1]["note"] = f"corr(T, T33) = {np.corrcoef(d['T'], Ts)[0, 1]:.3f}"
    for step, km in ((2, 18), (3, 27), (4, 36)):
        for off in range(1):
            m = (d.row % step == off) & (d.col % step == off)
            e = d[m]; r = F.estimate(e, logy(e.k_wet_all), [e["T"].to_numpy()]); add("E", f"thinned sample, {km} km spacing", r)
    # residual correlation by distance
    X = F.design(d, [d["T"].to_numpy()]); ok = np.isfinite(y)
    gg = F.fe_codes(d.lat, d.lon)
    b = F.ols_within(X[ok], y[ok], gg[ok])
    res = F.demean(y[ok], gg[ok]) - F.demean(X[ok], gg[ok]) @ b
    # use residuals without block demeaning too (blocks absorb only levels)
    xy = np.column_stack([d.col.to_numpy()[ok], d.row.to_numpy()[ok]]) * EASE_RES
    rng = np.random.default_rng(1); n = ok.sum()
    i = rng.integers(0, n, 3_000_000); j = rng.integers(0, n, 3_000_000)
    dist = np.hypot(*(xy[i] - xy[j]).T)
    edges = np.array([0.1, 12, 20, 30, 45, 60, 90, 120, 180, 250, 400])
    rows = []
    rs = (res - res.mean()) / res.std()
    for a, bb in zip(edges[:-1], edges[1:]):
        m = (dist >= a) & (dist < bb)
        rows.append({"dist_lo_km": a, "dist_hi_km": bb, "pairs": int(m.sum()), "corr": float(np.mean(rs[i[m]] * rs[j[m]]))})
    rc = pd.DataFrame(rows); rc.to_csv(PROC / "revision_residual_correlation.csv", index=False, float_format="%.6f")
    print(rc.round(3).to_string(index=False))


# ---------------------------------------------------------------- F crop types
def part_f(d):
    ct = pd.read_csv(PROC / "cell_crop_types_conus.csv").set_index("cell").reindex(d.index)
    gc = pd.read_csv(PROC / "cell_grass_classes_conus.csv").set_index("cell").reindex(d.index)
    ct = ct.join(gc[["p_grasspast", "p_hay", "p_shrub"]])
    types = ["winter", "summer", "spring", "fallow", "alfalfa", "other", "hay", "shrub"]  # reference: grassland/pasture
    X = [ct[f"p_{t}"].to_numpy() for t in types]
    q = ct[[f"p_{t}" for t in types] + ["p_grasspast"]].describe(percentiles=[.5, .9, .99]).T
    print(q.round(3).to_string())
    for t in types + ["grasspast"]:
        R.append({"section": "F", "quantity": f"share p_{t}: mean / 90th / 99th / max", "ratio": np.nan,
                  "note": f"{ct[f'p_{t}'].mean():.3f} / {ct[f'p_{t}'].quantile(.9):.3f} / {ct[f'p_{t}'].quantile(.99):.3f} / {ct[f'p_{t}'].max():.3f}"})
    outs = [("k_wet_all", "all"), ("k_wet_MAM", "MAM"), ("k_wet_JJA", "JJA"), ("k_wet_SON", "SON")]
    for o, lab in outs:
        r = F.estimate(d, logy(d[o]), X, nterm=len(types))
        for j, t in enumerate(types[:5]):
            add("F", f"{t} vs grassland only, {lab}", r, j=j, scale=1.0)
    # monthly family with simultaneous bands
    fam = []
    for m in range(4, 11):
        r = F.estimate(d, logy(d[f"k_wet_m{m:02d}"]), X, nterm=len(types), return_draws=True, align=True)
        for j, t in enumerate(types[:5]):
            fam.append((m, t, r["est"][j], r["draws"][:, j], r["cells"]))
    D = np.column_stack([f[3] for f in fam]); est = np.array([f[2] for f in fam])
    sd = D.std(0, ddof=1); tmax = np.max(np.abs((D - est) / sd), axis=1); crit = np.percentile(tmax, 95)
    print(f"sup-t critical value over {len(fam)} crop x month estimates: {crit:.2f}")
    for (m, t, b, dr, n), s in zip(fam, sd):
        lo, hi = np.percentile(dr, [2.5, 97.5])
        R.append({"section": "F", "quantity": f"{t} vs grassland only, month {m:02d}", "ratio": float(np.exp(b)),
                  "ci_lo": float(np.exp(lo)), "ci_hi": float(np.exp(hi)), "cells": n,
                  "sim_lo": float(np.exp(b - crit * s)), "sim_hi": float(np.exp(b + crit * s)),
                  "note": f"simultaneous band over {len(fam)} crop x month estimates (sup-t {crit:.2f})"})


def main() -> None:
    d, p, day0 = load()
    print(f"{len(d):,} cells, {len(p):,} pairs", flush=True)
    parts = sys.argv[1:] or list("abcdef")
    wet = part_a(d, p) if "a" in parts else None
    if wet is None:
        wet = p.valid & (p.rel > 0.7) & p.month.between(3, 11)
    if "b" in parts: part_b(d, p, wet)
    if "c" in parts: part_c(d, p, wet)
    if "d" in parts: part_d(d, p, day0)
    if "e" in parts: part_e(d)
    if "f" in parts: part_f(d)
    tag = "" if len(parts) == 6 else "_" + "".join(parts)
    pd.DataFrame(R).to_csv(PROC / f"revision_estimates{tag}.csv", index=False, float_format="%.6f")
    pd.DataFrame(L).to_csv(PROC / f"revision_levels{tag}.csv", index=False, float_format="%.6f")


if __name__ == "__main__":
    main()
