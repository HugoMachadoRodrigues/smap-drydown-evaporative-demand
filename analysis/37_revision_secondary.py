"""Secondary checks re-estimated with the canonical estimator of fe_common (pre-submission revision, step 4).

A. Retrieval check: k_wet / early / late from SCA-H, SCA-V, TB-V, TB-H (cell values of 25) and DCA under the same
   rules (25.kwet, Apr-Oct wettings), each contrasted with fe_common.estimate (ratio exp(2b)).
B. MODIS LST: post-rain and dry-spell placebo slopes, excess (post-rain minus placebo), seasonal relative LST
   (cell values of 30b), difference scale 2b (K or K/d).
C. LST trajectories with a balanced cohort: only windows with valid relative LST on every day 0..K (K = 2, 3), so the
   same windows enter every day; per cell median over >= 3 such windows; crop - grass difference per day (2b). Also the
   number of cells per day in the unbalanced trajectory of 41 (fig_lst_trajectory.csv) for the caption.
D. Analysis variants of the old robustness panel, now with the canonical estimator: wet-band threshold 0.6 and 0.8,
   at least 30 pairs per cell, fixed-effect blocks of 0.5 and 2 degrees, cells at least 90% cropland plus grassland.

Outputs: data/processed/revision_secondary.csv, fig_lst_trajectory_balanced.csv
Run:     python analysis/37_revision_secondary.py [A B C D]
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import fe_common as F  # noqa: E402


def load(n, f):
    s = importlib.util.spec_from_file_location(n, HERE / f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


m05 = load("m05", "05_drydowns.py")
m19 = load("m19", "19_why_faster.py")
PROC, DATA = m19.PROC, m19.DATA


def cells():
    d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
    d["T"] = d.f_stable_crop - d.f_stable_grass
    return d


def row(name, r, scale, section):
    b, lo, hi = r["est"][0], r["lo"][0], r["hi"][0]
    f = (lambda v: float(np.exp(2 * v))) if scale == "ratio" else (lambda v: float(2 * v))
    return {"section": section, "quantity": name, "scale": scale, "est": f(b), "ci_lo": f(lo), "ci_hi": f(hi),
            "cells": r["cells"], "fe_blocks": r["fe_blocks"], "boot_blocks": r["boot_blocks"]}


def part_a(d):
    m25 = load("m25", "25_retrieval_check.py")
    x = pd.read_csv(PROC / "cell_retrieval_check_conus.csv").set_index("cell").reindex(d.index)
    z = np.load(DATA / "smap_cube_conus.npz")
    idx = json.loads((DATA / "smap_dap_conus" / "grid_index.json").read_text())
    s = z["sm_am"][:, (d.row - idx["row0"]).to_numpy(int), (d.col - idx["col0"]).to_numpy(int)].astype(np.float32)
    k = m25.kwet(s, z["dates"], False); k.index = d.index
    x = x.join(k.add_prefix("dca_"))
    recs = []
    for src in ("dca", "scah", "scav", "tbv", "tbh"):
        for o in ("k_wet", "k_early", "k_late"):
            y = x[f"{src}_{o}"].to_numpy()
            y = np.where(y > 0, y, np.nan)
            r = F.estimate(d, np.log(y), [d["T"].to_numpy()])
            recs.append(row(f"{src} {o}", r, "ratio", "retrieval")); print(recs[-1], flush=True)
    return recs


def part_b(d):
    x = pd.read_csv(PROC / "cell_lst_conus.csv").set_index("cell").reindex(d.index)
    recs = []
    for c in x.columns:
        if c.startswith(("n_", "np_")):
            continue
        r = F.estimate(d, x[c].to_numpy(), [d["T"].to_numpy()])
        recs.append(row(f"lst {c}", r, "difference", "lst")); print(recs[-1], flush=True)
    for sn in ("spring", "summer", "autumn"):
        recs.append({"section": "lst", "quantity": f"lst windows {sn}: total / cells with >= 3",
                     "note": f"{int(x[f'n_{sn}'].sum())} / {int((x[f'n_{sn}'] >= 3).sum())}"})
    return recs


def part_b2(d):
    """Table 4 on one sample: after-rain and placebo slopes re-estimated on exactly the cells that have the excess
    (both a post-rain slope from >= 3 windows and a placebo slope), so that excess = after rain - placebo holds
    exactly (OLS is linear in y; same cells, covariates, blocks and bootstrap draws)."""
    x = pd.read_csv(PROC / "cell_lst_conus.csv").set_index("cell").reindex(d.index)
    recs = []
    for sfx in ("3", ""):
        for sn in ("spring", "summer", "autumn", "all"):
            m = x[f"lst_excess{sfx}_{sn}"].notna().to_numpy()
            for c in (f"lst_slope{sfx}_{sn}", f"placebo_slope{sfx}_{sn}", f"lst_excess{sfx}_{sn}"):
                y = np.where(m, x[c].to_numpy(), np.nan)
                r = F.estimate(d, y, [d["T"].to_numpy()])
                recs.append(row(f"common {c}", r, "difference", "lst_common")); print(recs[-1], flush=True)
    return recs


def part_c(d):
    m30 = load("m30", "30b_lst_analysis.py")
    ldates, rel = m30.lst_daily(d)
    prcp = m30.daymet(ldates, d)
    z = np.load(DATA / "smap_cube_conus.npz")
    idx = json.loads((DATA / "smap_dap_conus" / "grid_index.json").read_text())
    sdates = z["dates"]; keep = (sdates >= ldates.min()) & (sdates <= ldates.max()); sdates = sdates[keep]
    sm = z["sm_am"][keep][:, (d.row - idx["row0"]).to_numpy(int), (d.col - idx["col0"]).to_numpy(int)].astype(np.float32)
    lpos = {v: i for i, v in enumerate(ldates)}
    days = (sdates - sdates[0]).astype(int); mo = sdates.astype("datetime64[M]").astype(int) % 12 + 1
    lm = ldates.astype("datetime64[M]").astype(int) % 12 + 1
    rows = {}
    nwin = {}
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
            traj = [r[p0]]
            for k in range(1, last + 1):
                q = lpos.get(dd[e[0]] + np.timedelta64(k, "D"))
                if q is None or not (pr[q] < 1):
                    break
                traj.append(r[q])
            traj = np.array(traj)
            for K in (2, 3):
                if traj.size > K and np.isfinite(traj[:K + 1]).all():
                    acc.setdefault(("rain", sn, K), []).append(traj[1:K + 1] - traj[0])
        for q0 in range(3, len(ldates) - 6, 3):
            sn = m30.SEAS.get(int(lm[q0]))
            if sn is None or (ldates[q0 + 5] - ldates[q0 - 3]).astype(int) != 8 or not np.all(pr[q0 - 3:q0 + 6] < 1):
                continue
            v = r[q0:q0 + 4]
            for K in (2, 3):
                if np.isfinite(v[:K + 1]).all():
                    acc.setdefault(("placebo", sn, K), []).append(v[1:K + 1] - v[0])
        for key, v in acc.items():
            nwin[key] = nwin.get(key, 0) + len(v)
            if len(v) >= 3:
                med = np.median(np.vstack(v), axis=0)
                for k, val in enumerate(med, 1):
                    rows.setdefault(cell, {})[f"{key[0]}|{key[1]}|{key[2]}|{k}"] = float(val)
        if j % 3000 == 0:
            print(f"   {j}/{len(d)}", flush=True)
    m = pd.DataFrame.from_dict(rows, orient="index").reindex(d.index)
    out = []
    for col in m.columns:
        kind, sn, K, k = col.split("|")
        r = F.estimate(d, m[col].to_numpy(), [d["T"].to_numpy()])
        out.append({"kind": kind, "season": sn, "cohort_K": int(K), "day": int(k), "cells": r["cells"],
                    "windows": nwin[(kind, sn, int(K))], "est": float(2 * r["est"][0]), "ci_lo": float(2 * r["lo"][0]),
                    "ci_hi": float(2 * r["hi"][0])})
        print(out[-1], flush=True)
    o = pd.DataFrame(out).sort_values(["kind", "season", "cohort_K", "day"])
    o.to_csv(PROC / "fig_lst_trajectory_balanced.csv", index=False, float_format="%.5f")
    print(o.round(3).to_string(index=False))


def part_d(d):
    m34 = load("m34", "34_revision_sensitivities.py")
    _, p, _ = m34.load()
    T = d["T"].to_numpy()
    base = p.valid & p.month.between(3, 11) & (p.loss > 0)
    recs = []

    def est(name, k, dd=d, **kw):
        y = np.log(k.reindex(dd.index).to_numpy())
        r = F.estimate(dd, np.where(np.isfinite(y), y, np.nan), [dd["T"].to_numpy()], **kw)
        recs.append(row(name, r, "ratio", "variants")); print(recs[-1], flush=True)

    for thr in (0.6, 0.8):
        est(f"wet band rel > {thr}", m34.cell_stat(p, base & (p.rel > thr)))
    for mp in (20, 30, 40, 60, 80):
        est(f"at least {mp} wet-stage pairs per cell", m34.cell_stat(p, base & (p.rel > 0.7), minp=mp))
    est("fixed-effect blocks 0.5 deg", d.k_wet_all, fe_deg=0.5)
    est("fixed-effect blocks 2 deg (bootstrap 4 deg)", d.k_wet_all, fe_deg=2.0, boot_deg=4.0)
    e = d[(d.f_stable_crop + d.f_stable_grass) >= 0.9]
    est("cells >= 90% stable cropland + grassland", e.k_wet_all, dd=e)
    # climate modification: contrast within terciles of the moderator, across the sample and within regions
    # (terciles of the deviation from the 2 degree block mean)
    blk2 = np.floor(d.lat / 2) * 1000 + np.floor(d.lon / 2)
    for mod in ("vpdmax", "tmean"):
        for scope, v in (("all", d[mod]), ("within region", d[mod] - d[mod].groupby(blk2).transform("mean"))):
            q = pd.qcut(v, 3, labels=["low", "mid", "high"])
            for lab in ("low", "mid", "high"):
                e = d[(q == lab).to_numpy()]
                est(f"tercile {lab} of {mod} ({scope})", e.k_wet_all, dd=e)
    return recs


def main():
    d = cells()
    parts = sys.argv[1:] or ["A", "B", "C", "D"]
    f = PROC / "revision_secondary.csv"
    old = pd.read_csv(f) if f.exists() else pd.DataFrame(columns=["section"])
    for p in parts:
        if p == "C":
            part_c(d); continue
        recs = {"A": part_a, "B": part_b, "B2": part_b2, "D": part_d}[p](d)
        sec = {"A": "retrieval", "B": "lst", "B2": "lst_common", "D": "variants"}[p]
        old = pd.concat([old[old.section != sec], pd.DataFrame(recs)])
        old.to_csv(f, index=False, float_format="%.6f")
        print(pd.DataFrame(recs).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
