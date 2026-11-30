"""Identify and fit soil-moisture drydowns in SMAP 9 km cells of the Great Plains.

Series: AM soil moisture from 04 (quality-filtered). Cells: EASE-Grid 2.0 9 km cells with at
least 80% of their area inside the EPA Level I Great Plains (01).

Drydown (after McColl et al. 2017, Nat. Geosci./GRL): it starts at an observation that is at
least DTH_UP = 0.02 m3/m3 wetter than the previous one (a wetting), with both no more than
MAX_GAP = 4 days apart, and continues while each next observation is no more than
NOISE = 0.01 m3/m3 wetter than the last and no more than MAX_GAP days later. A drydown needs at
least MIN_OBS = 4 observations spanning at least 4 days.

Fit: theta(t) = theta_w + dtheta * exp(-t / tau), with theta_w fixed at the cell's 1st percentile
of all valid AM retrievals (the dry floor), by linear regression of ln(theta - theta_w) on t.

Loss pairs: every pair of consecutive observations inside a drydown gives a mid-point soil
moisture and a loss rate -dtheta/dt (m3 m-3 d-1), for the loss-function analysis.

Outputs: $GEODERMA_DATA/drydown_events.parquet, drydown_pairs.parquet;
         data/processed/drydown_cells.csv (per cell: theta_w, events and median tau by season)
Run:     python analysis/05_drydowns.py
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd

import sys as _sys
_sys.path.insert(0, str(Path(__file__).parent))
import region  # noqa: E402
RS = region.SFX

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
EASE_NCOL = 3856
DTH_UP, NOISE, MAX_GAP, MIN_OBS, MIN_SPAN = 0.02, 0.01, 4, 4, 4
SEASON = {12: "DJF", 1: "DJF", 2: "DJF", 3: "MAM", 4: "MAM", 5: "MAM", 6: "JJA", 7: "JJA", 8: "JJA",
          9: "SON", 10: "SON", 11: "SON"}


def events_for(t: np.ndarray, th: np.ndarray, vod: np.ndarray, vwc: np.ndarray):
    """t (days), th (m3/m3) of the valid observations of one cell -> list of index arrays."""
    out, i, n = [], 1, len(t)
    while i < n:
        if th[i] - th[i - 1] >= DTH_UP and t[i] - t[i - 1] <= MAX_GAP:
            j = i
            while j + 1 < n and t[j + 1] - t[j] <= MAX_GAP and th[j + 1] - th[j] <= NOISE:
                j += 1
            if j - i + 1 >= MIN_OBS and t[j] - t[i] >= MIN_SPAN:
                out.append(np.arange(i, j + 1))
            i = j + 1
        else:
            i += 1
    return out


def main() -> None:
    z = np.load(DATA / region.CUBE)
    dates, row0, col0 = z["dates"], int(z["row0"]), int(z["col0"])
    sm, vod, vwc = z["sm_am"], z["vod_am"], z["vwc_am"]
    days = (dates - dates[0]).astype(int)
    cells = pd.read_csv(PROC / region.CELLS)
    cells = cells[cells["land_share"] >= 0.8]
    print(f"{len(cells):,} Great Plains cells; cube {sm.shape}", flush=True)
    ev_rows, pair_rows, cell_rows = [], [], []
    for k, (cell, row, col) in enumerate(cells[["cell", "row", "col"]].itertuples(index=False)):
        r, c = row - row0, col - col0
        if not (0 <= r < sm.shape[1] and 0 <= c < sm.shape[2]):
            continue
        s = sm[:, r, c].astype(np.float32)
        ok = np.isfinite(s)
        if ok.sum() < 100:
            continue
        t, th = days[ok], s[ok]
        v, w = vod[ok, r, c].astype(np.float32), vwc[ok, r, c].astype(np.float32)
        th_w = float(np.percentile(th, 1)) - 0.005
        evs = events_for(t, th, v, w)
        taus = []
        for e in evs:
            tt = (t[e] - t[e[0]]).astype(float)
            y = np.log(np.maximum(th[e] - th_w, 1e-4))
            A = np.vstack([np.ones_like(tt), tt]).T
            coef, res, *_ = np.linalg.lstsq(A, y, rcond=None)
            yhat = A @ coef
            r2 = 1 - np.sum((y - yhat) ** 2) / max(np.sum((y - y.mean()) ** 2), 1e-12)
            tau = -1 / coef[1] if coef[1] < 0 else np.nan
            d0 = dates[ok][e[0]].astype("datetime64[D]").astype(object)
            ev_rows.append((cell, d0, d0.month, len(e), float(tt[-1]), float(th[e[0]]), float(th[e[-1]]), th_w,
                            float(tau), float(r2), float(np.nanmean(v[e])), float(np.nanmean(w[e]))))
            dt = np.diff(t[e]).astype(float)
            pair_rows.append(np.column_stack([np.full(len(dt), cell), np.full(len(dt), d0.month),
                                              (th[e][1:] + th[e][:-1]) / 2, -np.diff(th[e]) / dt]))
            taus.append((SEASON[d0.month], tau, r2))
        rec = {"cell": cell, "row": row, "col": col, "n_obs": int(ok.sum()), "theta_w": th_w,
               "theta_p95": float(np.percentile(th, 95)), "n_events": len(evs)}
        tv = pd.DataFrame(taus, columns=["season", "tau", "r2"]) if taus else pd.DataFrame(columns=["season", "tau", "r2"])
        tv = tv[(tv["r2"] >= 0.5) & tv["tau"].between(0.5, 60)]
        for sname in ("MAM", "JJA", "SON", "DJF"):
            g = tv[tv["season"] == sname]["tau"]
            rec[f"n_{sname}"], rec[f"tau_{sname}"] = len(g), float(g.median()) if len(g) else np.nan
        rec["tau_all"] = float(tv["tau"].median()) if len(tv) else np.nan
        cell_rows.append(rec)
        if k % 2000 == 0:
            print(f"   {k:,}/{len(cells):,} cells, {len(ev_rows):,} drydowns", flush=True)
    ev = pd.DataFrame(ev_rows, columns=["cell", "start", "month", "n_obs", "span_days", "theta0", "theta_end",
                                        "theta_w", "tau_days", "r2", "vod", "vwc"])
    ev.to_parquet(DATA / f"drydown_events{RS}.parquet", index=False)
    pr = pd.DataFrame(np.vstack(pair_rows), columns=["cell", "month", "theta_mid", "loss_rate"])
    pr = pr.astype({"cell": np.int64, "month": np.int8, "theta_mid": np.float32, "loss_rate": np.float32})
    pr.to_parquet(DATA / f"drydown_pairs{RS}.parquet", index=False)
    cr = pd.DataFrame(cell_rows)
    cr.to_csv(PROC / f"drydown_cells{RS}.csv", index=False, float_format="%.4f")
    good = ev[(ev["r2"] >= 0.5) & ev["tau_days"].between(0.5, 60)]
    print(f"{len(ev):,} drydowns in {len(cr):,} cells; {len(good):,} with R2 >= 0.5 and 0.5 <= tau <= 60 d", flush=True)
    print(f"median tau {good['tau_days'].median():.1f} d (IQR {good['tau_days'].quantile(.25):.1f}-"
          f"{good['tau_days'].quantile(.75):.1f}); events per cell median {cr['n_events'].median():.0f}", flush=True)
    print(good.groupby(good["month"].map(SEASON))["tau_days"].describe()[["count", "50%"]].to_string())


if __name__ == "__main__":
    main()
