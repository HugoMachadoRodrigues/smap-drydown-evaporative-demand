"""Independent (thermal, non-microwave) check: after rain, does cropland surface warm back faster than grassland?

If the 5 cm soil under cropland dries faster in the first days after rain (bare-soil stage-1 evaporation), the
evaporative cooling of its surface fades faster, so its daytime land surface temperature (LST) should rise faster
relative to its neighbours. Data: Aqua MODIS LST (~13:30, 30a), SMAP AM wetting events (rules of 05).

Relative LST: rel[c, day] = LST[c, day] - mean LST of the sample cells in the same 1 degree block that day
(>= 5 valid cells), which removes the day's weather and the overpass geometry shared by the block.
Per event (wetting = first SMAP AM obs after the rise; day 0 = that day's Aqua overpass): OLS slope of rel over days
0-5 while the drydown lasts (no new wetting), >= 3 clear days including day 0 or 1. Per cell and season (spring
Apr-May, summer Jun-Aug, autumn Sep-Oct, all Apr-Oct): median slope over >= 5 events. Also the mean rel LST on clear
days of each season (level, descriptive).
Rain screen (Daymet v4 daily, 9 x 9 km mean, 30c; so 2015-2020 only): a post-rain window needs >= 2 mm on day -1 or
day 0 and ends before the first later day with >= 1 mm. Placebo (seasonal trends such as green-up, senescence or
harvest): the same slope over 6-day windows inside dry spells (< 1 mm every day from day -3 to day 5; start every 3rd
day); the post-rain effect is the post-rain contrast minus the placebo contrast (lst_excess_*). Block reference: at
least half of the block's sample cells clear that day. Cells need >= 5 windows per season (main) or >= 3 (suffix 3).
Contrast: local FE design of 18 on the difference scale: crop - grass (K/day for the slopes).

Prediction (bare-soil evaporation): crop - grass slope > 0 in spring and autumn, ~0 or < 0 in summer (closed canopy).

Outputs: data/processed/cell_lst_conus.csv, lst_contrast.csv
Run:     python analysis/30b_lst_analysis.py
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent


def load(n, f):
    s = importlib.util.spec_from_file_location(n, HERE / f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


m05 = load("m05", "05_drydowns.py")
m19 = load("m19", "19_why_faster.py")
PROC, DATA = m19.PROC, m19.DATA
LST = DATA / "lst_aqua"
SEAS = {4: "spring", 5: "spring", 6: "summer", 7: "summer", 8: "summer", 9: "autumn", 10: "autumn"}


def lst_daily(d: pd.DataFrame):
    cells = json.loads((LST / "cells.json").read_text())
    ix = pd.Series(np.arange(len(cells)), index=cells).reindex(d.index)
    assert ix.notna().all(), "cells missing from the extraction"
    ix = ix.to_numpy(int)
    parts = [np.load(f) for f in sorted(LST.glob("20*.npz"))]
    dates = np.concatenate([p["dates"] for p in parts]); x = np.concatenate([p["lst"][:, ix] for p in parts])
    keep = dates <= np.datetime64("2020-12-31")  # Daymet rain screen available through 2020
    dates, x = dates[keep], x[keep]
    blk = (np.floor(d.lat) * 1000 + np.floor(d.lon)).to_numpy()
    rel = np.full_like(x, np.nan)
    for b in np.unique(blk):
        j = np.flatnonzero(blk == b)
        v = x[:, j]; n = np.isfinite(v).sum(axis=1)
        # stable reference: at least half of the block's sample cells (and >= 5) clear that day
        mu = np.where((n >= max(5, 0.5 * j.size)), np.nanmean(np.where(np.isfinite(v), v, np.nan), axis=1), np.nan)
        rel[:, j] = v - mu[:, None]
    return dates, rel


def daymet(ldates, d) -> np.ndarray:
    z = np.load(DATA / "daymet_prcp_sample.npz")
    cells = json.loads((LST / "cells.json").read_text())
    ix = pd.Series(np.arange(len(cells)), index=cells).reindex(d.index).to_numpy(int)
    P = z["prcp"][:, ix]
    pos = {dd: i for i, dd in enumerate(z["dates"])}
    out = np.full((len(ldates), P.shape[1]), np.nan, np.float32)
    for i, dd in enumerate(ldates):
        k = pos.get(dd)
        if k is not None:
            out[i] = P[k]
    return out


def cell_metrics(d: pd.DataFrame, ldates, rel, prcp) -> pd.DataFrame:
    z = np.load(DATA / "smap_cube_conus.npz")
    idx = json.loads((DATA / "smap_dap_conus" / "grid_index.json").read_text())
    sdates = z["dates"]
    keep = (sdates >= ldates.min()) & (sdates <= ldates.max())
    sdates = sdates[keep]
    sm = z["sm_am"][keep][:, (d.row - idx["row0"]).to_numpy(int), (d.col - idx["col0"]).to_numpy(int)].astype(np.float32)
    lpos = {day: i for i, day in enumerate(ldates)}
    days = (sdates - sdates[0]).astype(int)
    mo = sdates.astype("datetime64[M]").astype(int) % 12 + 1
    lm = ldates.astype("datetime64[M]").astype(int) % 12 + 1
    rows = []
    for j, cell in enumerate(d.index):
        s = sm[:, j]; ok = np.isfinite(s)
        t, th, dd, mm = days[ok], s[ok], sdates[ok], mo[ok]
        r = rel[:, j]; pr = prcp[:, j]
        acc, plc = {}, {}
        for e in m05.events_for(t, th, None, None):
            sn = SEAS.get(mm[e[0]])
            p0 = lpos.get(dd[e[0]])
            pm1 = lpos.get(dd[e[0]] - np.timedelta64(1, "D"))
            if sn is None or p0 is None or pm1 is None:
                continue
            # the wetting must show in Daymet (>= 2 mm on day -1 or day 0); the window ends before the next rain
            if not (pr[pm1] >= 2 or pr[p0] >= 2):
                continue
            last = min(5, t[e[-1]] - t[e[0]])
            for k in range(1, last + 1):
                q = lpos.get(dd[e[0]] + np.timedelta64(k, "D"))
                if q is None or not (pr[q] < 1):
                    last = k - 1; break
            ks, vs = [], []
            for k in range(0, last + 1):
                q = lpos.get(dd[e[0]] + np.timedelta64(k, "D"))
                if q is not None and np.isfinite(r[q]):
                    ks.append(k); vs.append(r[q])
            if len(ks) >= 3 and min(ks) <= 1:
                acc.setdefault(sn, []).append(np.polyfit(ks, vs, 1)[0])
        # placebo: 6-day windows inside a dry spell (Daymet < 1 mm every day from day -3 to day 5), every 3rd day
        for q0 in range(3, len(ldates) - 6, 3):
            d0 = ldates[q0]; sn = SEAS.get(int(lm[q0]))
            if sn is None or (ldates[q0 + 5] - ldates[q0 - 3]).astype(int) != 8:
                continue
            w = pr[q0 - 3:q0 + 6]
            if not np.all(w < 1):
                continue
            v = r[q0:q0 + 6]; ok2 = np.isfinite(v)
            if ok2.sum() >= 3 and ok2[:2].any():
                plc.setdefault(sn, []).append(np.polyfit(np.arange(6)[ok2], v[ok2], 1)[0])
        row = {"cell": cell}
        for nmin, tag in ((5, ""), (3, "3")):
            allv, pall = [], []
            for sn in ("spring", "summer", "autumn"):
                v = acc.get(sn, []); allv += v
                row[f"lst_slope{tag}_{sn}"] = float(np.median(v)) if len(v) >= nmin else np.nan
                pv = plc.get(sn, []); pall += pv
                row[f"placebo_slope{tag}_{sn}"] = float(np.median(pv)) if len(pv) >= nmin else np.nan
            row[f"lst_slope{tag}_all"] = float(np.median(allv)) if len(allv) >= nmin + 3 else np.nan
            row[f"placebo_slope{tag}_all"] = float(np.median(pall)) if len(pall) >= nmin + 3 else np.nan
            for sn in ("spring", "summer", "autumn", "all"):
                row[f"lst_excess{tag}_{sn}"] = row[f"lst_slope{tag}_{sn}"] - row[f"placebo_slope{tag}_{sn}"]
        for sn in ("spring", "summer", "autumn"):
            row[f"n_{sn}"] = len(acc.get(sn, [])); row[f"np_{sn}"] = len(plc.get(sn, []))
        for sn, ms in (("spring", (4, 5)), ("summer", (6, 7, 8)), ("autumn", (9, 10))):
            v = r[np.isin(lm, ms)]
            row[f"lst_rel_{sn}"] = float(np.nanmean(v)) if np.isfinite(v).sum() >= 20 else np.nan
        rows.append(row)
        if j % 3000 == 0:
            print(f"   {j}/{len(d)}", flush=True)
    return pd.DataFrame(rows).set_index("cell")


def main() -> None:
    d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
    f = PROC / "cell_lst_conus.csv"
    if f.exists():
        m = pd.read_csv(f, index_col=0)
    else:
        ldates, rel = lst_daily(d)
        m = cell_metrics(d, ldates, rel, daymet(ldates, d)); m.to_csv(f, float_format="%.5f")
    d = d.join(m)
    recs = []
    for o in [c for c in m.columns if c.startswith(("lst_", "placebo_"))]:
        r = m19.fe(d, o, log=False, nb=400); recs.append(r); print(r, flush=True)
    res = pd.DataFrame(recs)
    res.to_csv(PROC / "lst_contrast.csv", index=False, float_format="%.5f")
    print(res.round(4).to_string(index=False))
    print(m.describe().T.round(3).to_string())


if __name__ == "__main__":
    main()
