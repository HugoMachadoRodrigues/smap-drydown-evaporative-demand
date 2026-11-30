"""Data behind the explanatory figures (trajectories instead of single numbers).

A. SMAP composite drydowns: normalized soil moisture w = (theta - theta_w) / (theta_0 - theta_w) on days 0-6 after a
   wetting (theta_0 = first obs after the wetting), median per cell over events, for crop-dominated cells
   (crop - grass share >= 0.6) and grass-dominated cells (<= -0.6). Block-matched: for each 1 degree block with both
   kinds of cell, the mean trajectory of each kind; then the mean over blocks, 95% CI by 2 degree block bootstrap.
   Seasons: bare-soil months (Apr, May, Sep) and canopy months (Jul, Aug).
B. Placebo: 1,000 within-block permutations of crop - grass share for k_wet (full distribution).
C. MODIS LST trajectories: relative LST change since day 0 (rel_k - rel_0, K) on days 1-5 after Daymet-confirmed
   wettings, and in dry-spell placebo windows; per cell median over windows (>= 3) by season; crop - grass contrast
   per day with the local FE design (difference scale).
D. HYDRUS-1D central case (silt loam, spring, central parameters) with 3-hourly profiles for days 0-6 after the rain:
   theta 0-5 cm and 5-15 cm, cumulative evaporation, transpiration, flux at 30 cm, for G, CT, B, H, NT.
E. NEON Konza: mean midday EF on days 0-5 after rain-screened wettings, by site and season.

Outputs: data/processed/fig_smap_composite.csv, fig_placebo_draws.csv, fig_lst_trajectory.csv, fig_hydrus_central.csv,
         fig_neon_ef.csv
Run:     python analysis/41_figure_data.py [A B C D E]
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent


def load(n, f):
    s = importlib.util.spec_from_file_location(n, HERE / f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


m05 = load("m05", "05_drydowns.py")
m19 = load("m19", "19_why_faster.py")
PROC, DATA = m19.PROC, m19.DATA
rng = np.random.default_rng(20261113)
GROUPS = {"bare-soil months (Apr, May, Sep)": (4, 5, 9), "canopy months (Jul, Aug)": (7, 8)}


def cells():
    d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
    d["T"] = d.f_stable_crop - d.f_stable_grass
    d["fe1"] = np.floor(d.lat) * 1000 + np.floor(d.lon)
    d["blk2"] = np.floor(d.lat / 2) * 1000 + np.floor(d.lon / 2)
    return d


# ------------------------------------------------------------------------------------------------ A
def part_a(d):
    sel = d[(d["T"] >= 0.6) | (d["T"] <= -0.6)]
    z = np.load(DATA / "smap_cube_conus.npz")
    idx = json.loads((DATA / "smap_dap_conus" / "grid_index.json").read_text())
    dates = z["dates"]; days = (dates - dates[0]).astype(int)
    mo = dates.astype("datetime64[M]").astype(int) % 12 + 1
    sm = z["sm_am"][:, (sel.row - idx["row0"]).to_numpy(int), (sel.col - idx["col0"]).to_numpy(int)].astype(np.float32)
    rows = []
    for j, cell in enumerate(sel.index):
        s = sm[:, j]; ok = np.isfinite(s)
        t, th, mm = days[ok], s[ok], mo[ok]
        thw = sel.at[cell, "theta_w"]
        acc = {g: {k: [] for k in range(7)} for g in GROUPS}
        for e in m05.events_for(t, th, None, None):
            g = next((g for g, ms in GROUPS.items() if mm[e[0]] in ms), None)
            if g is None or th[e[0]] - thw < 0.03:
                continue
            for i in e:
                k = t[i] - t[e[0]]
                if k <= 6:
                    acc[g][k].append((th[i] - thw) / (th[e[0]] - thw))
        for g in GROUPS:
            for k in range(7):
                if len(acc[g][k]) >= 3:
                    rows.append((cell, g, k, float(np.median(acc[g][k]))))
    c = pd.DataFrame(rows, columns=["cell", "group", "day", "w"]).join(sel[["T", "fe1", "blk2"]], on="cell")
    c["kind"] = np.where(c["T"] > 0, "crop", "grass")
    b = c.groupby(["group", "day", "fe1", "kind"]).agg(w=("w", "mean"), blk2=("blk2", "first")).reset_index()
    w = b.pivot_table(index=["group", "day", "fe1", "blk2"], columns="kind", values="w").dropna().reset_index()
    out = []
    for (g, k), x in w.groupby(["group", "day"]):
        ub = x.blk2.unique(); idx = {u: np.flatnonzero(x.blk2.to_numpy() == u) for u in ub}
        bs = []
        for _ in range(1000):
            ii = np.concatenate([idx[u] for u in rng.choice(ub, ub.size)])
            bs.append((x.crop.to_numpy()[ii].mean(), x.grass.to_numpy()[ii].mean(), (x.crop - x.grass).to_numpy()[ii].mean()))
        bs = np.array(bs)
        q = np.percentile(bs, [2.5, 97.5], axis=0)
        out.append({"group": g, "day": k, "blocks": len(x), "crop": x.crop.mean(), "crop_lo": q[0, 0], "crop_hi": q[1, 0],
                    "grass": x.grass.mean(), "grass_lo": q[0, 1], "grass_hi": q[1, 1],
                    "diff": (x.crop - x.grass).mean(), "diff_lo": q[0, 2], "diff_hi": q[1, 2]})
    r = pd.DataFrame(out)
    r.to_csv(PROC / "fig_smap_composite.csv", index=False, float_format="%.5f")
    print(r.round(3).to_string(index=False))


# ------------------------------------------------------------------------------------------------ B
def part_b(d, nb=1000):
    x = d[d.k_wet_all > 0]
    g = x.fe1.to_numpy()
    Z = (x[m19.COV] - x[m19.COV].mean()) / x[m19.COV].std()
    W = np.column_stack([Z, Z ** 2])
    Wd = W - pd.DataFrame(W).groupby(g).transform("mean").to_numpy()
    y = np.log(x.k_wet_all.to_numpy()); y = y - pd.Series(y).groupby(g).transform("mean").to_numpy()
    yr = y - Wd @ np.linalg.lstsq(Wd, y, rcond=None)[0]
    t0 = x["T"].to_numpy()

    def est(t):
        td = t - pd.Series(t).groupby(g).transform("mean").to_numpy()
        tr = td - Wd @ np.linalg.lstsq(Wd, td, rcond=None)[0]
        return np.exp(2 * np.sum(tr * yr) / np.sum(tr * tr))
    obs = est(t0)
    s = pd.Series(t0)
    draws = [est(s.groupby(g).transform(lambda v: v.sample(frac=1, random_state=int(rng.integers(1e9))).to_numpy()).to_numpy())
             for _ in range(nb)]
    pd.DataFrame({"ratio": draws}).assign(observed=obs).to_csv(PROC / "fig_placebo_draws.csv", index=False, float_format="%.5f")
    print(f"observed {obs:.4f}; permuted 2.5/50/97.5% {np.percentile(draws, [2.5, 50, 97.5]).round(4)}")


# ------------------------------------------------------------------------------------------------ C
def part_c(d):
    m30 = load("m30", "30b_lst_analysis.py")
    ldates, rel = m30.lst_daily(d)
    prcp = m30.daymet(ldates)
    z = np.load(DATA / "smap_cube_conus.npz")
    idx = json.loads((DATA / "smap_dap_conus" / "grid_index.json").read_text())
    sdates = z["dates"]; keep = (sdates >= ldates.min()) & (sdates <= ldates.max()); sdates = sdates[keep]
    sm = z["sm_am"][keep][:, (d.row - idx["row0"]).to_numpy(int), (d.col - idx["col0"]).to_numpy(int)].astype(np.float32)
    lpos = {x: i for i, x in enumerate(ldates)}
    days = (sdates - sdates[0]).astype(int); mo = sdates.astype("datetime64[M]").astype(int) % 12 + 1
    lm = ldates.astype("datetime64[M]").astype(int) % 12 + 1
    rows = {}
    for j, cell in enumerate(d.index):
        s = sm[:, j]; ok = np.isfinite(s)
        t, th, dd, mm = days[ok], s[ok], sdates[ok], mo[ok]
        r = rel[:, j]; pr = prcp[:, j]
        acc = {}
        for e in m05.events_for(t, th, None, None):
            sn = m30.SEAS.get(mm[e[0]])
            p0 = lpos.get(dd[e[0]]); pm1 = lpos.get(dd[e[0]] - np.timedelta64(1, "D"))
            if sn is None or p0 is None or pm1 is None or not (pr[pm1] >= 2 or pr[p0] >= 2) or not np.isfinite(r[p0]):
                continue
            last = min(5, t[e[-1]] - t[e[0]])
            for k in range(1, last + 1):
                q = lpos.get(dd[e[0]] + np.timedelta64(k, "D"))
                if q is None or not (pr[q] < 1):
                    break
                if np.isfinite(r[q]):
                    acc.setdefault(("rain", sn, k), []).append(r[q] - r[p0])
        for q0 in range(3, len(ldates) - 6, 3):
            sn = m30.SEAS.get(int(lm[q0]))
            if sn is None or (ldates[q0 + 5] - ldates[q0 - 3]).astype(int) != 8 or not np.all(pr[q0 - 3:q0 + 6] < 1):
                continue
            if not np.isfinite(r[q0]):
                continue
            for k in range(1, 6):
                if np.isfinite(r[q0 + k]):
                    acc.setdefault(("placebo", sn, k), []).append(r[q0 + k] - r[q0])
        for key, v in acc.items():
            if len(v) >= 3:
                rows.setdefault(cell, {})["|".join(map(str, key))] = float(np.median(v))
        if j % 3000 == 0:
            print(f"   {j}/{len(d)}", flush=True)
    m = pd.DataFrame.from_dict(rows, orient="index")
    x = d.join(m)
    out = []
    for col in m.columns:
        kind, sn, k = col.split("|")
        r = m19.fe(x, col, log=False, nb=300)
        out.append({"kind": kind, "season": sn, "day": int(k), "cells": r["cells"], "est": r["est"], "ci_lo": r["ci_lo"],
                    "ci_hi": r["ci_hi"]})
    o = pd.DataFrame(out).sort_values(["kind", "season", "day"])
    o.to_csv(PROC / "fig_lst_trajectory.csv", index=False, float_format="%.5f")
    print(o.round(3).to_string(index=False))


# ------------------------------------------------------------------------------------------------ D
def part_d():
    h = load("h31", "31_hydrus.py")
    import phydrus as ps
    q = h.draw(np.random.default_rng(0), True)
    out = []
    for scn in ("G", "CT", "B", "H", "NT"):
        layers, lai, mulch, root_depth, pet = h.setup(scn, "spring", "silt loam", q)
        ws = h.RUNS / f"fig_{scn}"
        h.shutil.rmtree(ws, ignore_errors=True)
        ml = ps.Model(exe_name=h.EXE, ws_name=str(ws), name="m", description=scn, mass_units="-", time_unit="days",
                      length_unit="cm", print_screen=False)
        tmax = h.SPIN + h.AFTER
        prints = list(np.round(np.arange(h.SPIN - 0.875, h.SPIN + 7.0, 0.125), 3))
        ml.add_time_info(tinit=0, tmax=tmax, print_array=prints, dt=1e-4, dtmin=1e-7, dtmax=0.02)
        ml.add_waterflow(model=0, maxit=20, tolth=1e-4, tolh=0.1, linitw=False, top_bc=3, bot_bc=4, ha=1e-6, hb=1e4)
        mt = ml.get_empty_material_df(n=3); mt.loc[[1, 2, 3]] = layers; ml.add_material(mt)
        prof = ps.create_profile(0, [-20, -28, -150], dx=0.5, h=-300, mat=[1, 2, 3], lay=[1, 2, 3])
        depth = -prof.x.to_numpy(float)
        beta = np.where(depth <= root_depth, np.exp(-depth / (root_depth / 3)), 0.0)
        prof["Beta"] = np.round(beta / beta.max(), 5); ml.add_profile(prof)
        t = np.arange(1, tmax + 1, dtype=float)
        rain = np.where((t <= h.SPIN) & (t % 5 == 0), 5 * q["rain_spin"], 0.0); rain[t == h.SPIN] = h.EVENT / 10
        cov = np.exp(-0.463 * lai)
        atm = pd.DataFrame({"tAtm": t, "Prec": rain, "rSoil": pet * cov * mulch, "rRoot": pet * (1 - cov), "hCritA": 1e5,
                            "rB": 0.0, "hB": 0.0, "ht": 0.0, "tTop": 0.0, "tBot": 0.0, "Ampl": 0.0})
        F = dict(tatm=0.0, prec=0.0, rsoil=0.0, rroot=0.0, hcrita=1e5, rb=0.0, hb=0.0, ht=0.0, ttop=0.0, tbot=0.0, ampl=0.0)
        ml.add_atmospheric_bc(atm, ldailyvar=True, hcrits=0.0, **F)
        ml.add_root_uptake(model=0, poptm=[-25, -25, -25])
        ml.write_input(); ml.simulate()
        txt = (ws / "NOD_INF.OUT").read_text().split("\n")
        import re
        prof_t, i = {}, 0
        while i < len(txt):
            mt_ = re.match(r"\s*Time:\s*([-\d.Ee+]+)", txt[i])
            if mt_:
                tt = round(float(mt_.group(1)), 3); j = i + 1
                while not txt[j].strip().startswith("Node"):
                    j += 1
                j += 1
                while not re.match(r"\s*\d", txt[j]):
                    j += 1
                rr = []
                while txt[j].strip() and not txt[j].strip().startswith("end"):
                    f = txt[j].split(); rr.append((float(f[1]), float(f[3]), float(f[6]))); j += 1
                prof_t[tt] = np.array(rr); i = j
            i += 1
        tl = h.tlevel(ws)
        for tt in prints:
            x = prof_t.get(round(tt, 3))
            if x is None:
                continue
            z = -x[:, 0]
            row = {"scn": scn, "t": tt - h.SPIN,
                   "theta_0_5": np.trapezoid(x[z <= 5, 1], z[z <= 5]) / 5,
                   "theta_5_15": np.trapezoid(x[(z >= 5) & (z <= 15), 1], z[(z >= 5) & (z <= 15)]) / 10,
                   "q30": -x[np.argmin(np.abs(z - 30)), 2]}
            k = (tl.Time - tt).abs().idxmin()
            row.update(E=tl.at[k, "sum(Evap)"], T=tl.at[k, "sum(vRoot)"])
            out.append(row)
        for zz, th in zip(-prof_t[round(h.SPIN + 0.25, 3)][:, 0], prof_t[round(h.SPIN + 0.25, 3)][:, 1]):
            out.append({"scn": scn, "t": np.nan, "depth": zz, "theta_profile_day0": th,
                        "theta_profile_day3": float(np.interp(zz, -prof_t[round(h.SPIN + 3.25, 3)][:, 0],
                                                              prof_t[round(h.SPIN + 3.25, 3)][:, 1]))})
        h.shutil.rmtree(ws, ignore_errors=True)
    o = pd.DataFrame(out)
    base = o[o.t.notna()].copy()
    for c in ("E", "T"):  # cumulative from day 0 (06:00 after the rain)
        b0 = base[np.isclose(base.t, 0.25)].set_index("scn")[c]
        base[c] = base[c] - base.scn.map(b0)
    o = pd.concat([base, o[o.t.isna()]])
    o.to_csv(PROC / "fig_hydrus_central.csv", index=False, float_format="%.5f")
    print(base[np.isin(np.round(base.t, 3), [0.25, 1.25, 2.25, 3.25])][["scn", "t", "theta_0_5", "theta_5_15", "E", "T"]].round(3).to_string())


# ------------------------------------------------------------------------------------------------ E
def part_e():
    m32 = load("m32", "32b_neon_pairs.py")
    rows = []
    for site in ("KONA", "KONZ"):
        ef = m32.midday_ef(site); wd = m32.wet_days(site); rn = m32.rain(site)
        for _, r in wd.iterrows():
            sn = m32.SEAS.get(r.start.month)
            if sn is None:
                continue
            last = min(5, (r.end - r.start).days)
            for k in range(0, last + 1):
                day = r.start + pd.Timedelta(days=k)
                if k >= 1 and rn.get(day, 0) >= 1:
                    break
                if day in ef.index:
                    rows.append({"site": site, "season": sn, "event": r.start, "day": k, "EF": ef[day]})
    e = pd.DataFrame(rows)
    out = []
    for (site, sn, k), x in e.groupby(["site", "season", "day"]):
        v = x.EF.to_numpy()
        bs = [rng.choice(v, v.size).mean() for _ in range(1000)]
        out.append({"site": site, "season": sn, "day": k, "n": v.size, "EF": v.mean(), "lo": np.percentile(bs, 2.5),
                    "hi": np.percentile(bs, 97.5)})
    o = pd.DataFrame(out)
    o.to_csv(PROC / "fig_neon_ef.csv", index=False, float_format="%.4f")
    print(o.round(3).to_string(index=False))


if __name__ == "__main__":
    parts = sys.argv[1:] or ["A", "B", "C", "D", "E"]
    d = cells()
    for p in parts:
        print(f"== part {p}", flush=True)
        {"A": lambda: part_a(d), "B": lambda: part_b(d), "C": lambda: part_c(d), "D": part_d, "E": part_e}[p]()
