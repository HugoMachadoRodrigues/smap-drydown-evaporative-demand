"""Drydowns at the in-situ stations (5 cm), with the same rules and fit as the SMAP cells (05).

USCRN (hourly02): soil moisture at 5 cm at 06:00 local standard time (the SMAP AM overpass),
    kept when the 5 cm soil temperature is >= 2 C; missing = -99/-9999.
SCAN (AWDB daily): SMS at 2 in (5 cm), % vol / 100, kept when STO at 2 in is >= 2 C.
Values outside 0.01-0.60 m3/m3 are dropped. Each station is placed in its EASE-Grid 2.0 9 km cell,
so its drydowns can be compared with those of the SMAP cell around it.

Outputs: $GEODERMA_DATA/station_drydowns.parquet; data/processed/station_drydown_summary.csv
Run:     python analysis/06_station_drydowns.py
"""

from __future__ import annotations

import importlib.util
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Transformer

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
spec = importlib.util.spec_from_file_location("dd", Path(__file__).with_name("05_drydowns.py"))
dd = importlib.util.module_from_spec(spec); spec.loader.exec_module(dd)

USCRN_COLS = ["wban", "utc_date", "utc_time", "lst_date", "lst_time", "crx_vn", "lon", "lat", "t_calc", "t_avg",
              "t_max", "t_min", "p_calc", "solarad", "solarad_f", "solarad_max", "solarad_max_f", "solarad_min",
              "solarad_min_f", "sur_type", "sur_temp", "sur_temp_f", "sur_max", "sur_max_f", "sur_min", "sur_min_f",
              "rh", "rh_f", "sm5", "sm10", "sm20", "sm50", "sm100", "st5", "st10", "st20", "st50", "st100"]


def uscrn_series(name: str) -> pd.Series:
    files = sorted((DATA / "stations" / "uscrn").glob(f"CRNH0203-*-{name}.txt"))
    df = pd.concat([pd.read_csv(f, sep=r"\s+", header=None, names=USCRN_COLS,
                                usecols=["lst_date", "lst_time", "sm5", "st5"]) for f in files])
    df = df[df["lst_time"] == 600]
    ok = (df["sm5"] >= 0.01) & (df["sm5"] <= 0.60) & (df["st5"] >= 2) & (df["st5"] < 90)
    df = df[ok]
    return pd.Series(df["sm5"].to_numpy(), index=pd.to_datetime(df["lst_date"].astype(str)))


def scan_series(triplet: str) -> pd.Series:
    js = json.loads((DATA / "stations" / "scan" / f"{triplet.replace(':', '_')}.json").read_text())
    sm, st = {}, {}
    for e in js[0].get("data", []):
        se = e["stationElement"]
        if se.get("heightDepth") != -2:
            continue
        target = sm if se["elementCode"] == "SMS" else st if se["elementCode"] == "STO" else None
        if target is None:
            continue
        for v in e.get("values", []):
            if v.get("value") is not None:
                target[v["date"]] = v["value"]
    s = pd.Series(sm, dtype=float) / 100.0
    t = (pd.Series(st, dtype=float) - 32) * 5 / 9  # degF -> C
    s.index = pd.to_datetime(s.index); t.index = pd.to_datetime(t.index)
    s = s[(s >= 0.01) & (s <= 0.60)]
    s = s[t.reindex(s.index).fillna(-99) >= 2]
    return s.sort_index()


def drydowns(s: pd.Series):
    t = ((s.index - s.index[0]).days).to_numpy()
    th = s.to_numpy(dtype=float)
    th_w = float(np.percentile(th, 1)) - 0.005
    rows = []
    for e in dd.events_for(t, th, th, th):
        tt = (t[e] - t[e[0]]).astype(float)
        y = np.log(np.maximum(th[e] - th_w, 1e-4))
        A = np.vstack([np.ones_like(tt), tt]).T
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        yhat = A @ coef
        r2 = 1 - np.sum((y - yhat) ** 2) / max(np.sum((y - y.mean()) ** 2), 1e-12)
        rows.append((s.index[e[0]], s.index[e[0]].month, len(e), float(tt[-1]), float(th[e[0]]), float(th[e[-1]]),
                     th_w, float(-1 / coef[1]) if coef[1] < 0 else np.nan, float(r2)))
    return rows, th_w


def main() -> None:
    st = pd.read_csv(PROC / "stations.csv", dtype={"id": str, "pedon": str})
    tr = Transformer.from_crs(4326, 6933, always_xy=True)
    ev, summ = [], []
    for r in st.itertuples():
        try:
            s = uscrn_series(r.name) if r.network == "USCRN" else scan_series(r.id)
        except Exception as e:  # noqa: BLE001
            print(f"   {r.network} {r.name}: {e}", flush=True)
            continue
        s = s[s.index >= "2015-03-31"]
        if len(s) < 200:
            print(f"   {r.network} {r.name}: only {len(s)} valid days", flush=True)
            continue
        rows, th_w = drydowns(s)
        x, y = tr.transform(r.lon, r.lat)
        cell = int(np.floor((dd_y0 - y) / dd_res)) * dd.EASE_NCOL + int(np.floor((x - dd_x0) / dd_res))
        for row in rows:
            ev.append((r.network, r.id, cell) + row)
        d = pd.DataFrame(rows, columns=["start", "month", "n_obs", "span", "theta0", "theta_end", "theta_w", "tau", "r2"])
        g = d[(d["r2"] >= 0.5) & d["tau"].between(0.5, 60)]
        rec = {"network": r.network, "id": r.id, "name": r.name, "cell": cell, "pedon": r.pedon, "n_days": len(s),
               "theta_w": th_w, "n_events": len(d), "n_good": len(g), "tau_all": g["tau"].median()}
        for sname in ("MAM", "JJA", "SON"):
            gg = g[g["month"].map(dd.SEASON) == sname]["tau"]
            rec[f"tau_{sname}"], rec[f"n_{sname}"] = gg.median(), len(gg)
        summ.append(rec)
        print(f"   {r.network} {r.name}: {len(s)} days, {len(d)} drydowns, median tau {rec['tau_all']:.1f} d", flush=True)
    pd.DataFrame(ev, columns=["network", "id", "cell", "start", "month", "n_obs", "span_days", "theta0", "theta_end",
                              "theta_w", "tau_days", "r2"]).to_parquet(DATA / "station_drydowns.parquet", index=False)
    sm = pd.DataFrame(summ)
    sm.to_csv(PROC / "station_drydown_summary.csv", index=False, float_format="%.4f")
    print(sm.groupby("network")[["n_events", "n_good", "tau_all"]].median().to_string())


dd_res, dd_x0, dd_y0 = 9008.055210146, -17367530.44516138, 7314540.830638505

if __name__ == "__main__":
    main()
