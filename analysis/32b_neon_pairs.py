"""NEON crop vs grass pairs: near-surface drydowns and post-rain evaporative fraction (independent of SMAP).

Pairs: KONA (cropland) vs KONZ (tallgrass prairie), ~5 km apart, same weather; STER (dryland cropland) vs CPER
(shortgrass steppe), ~150 km apart (different storms: season-level comparison only). Data from 32a.

1. Soil moisture: top sensor (~6 cm) of each soil plot, value at 06:00 local standard time each day. Drydowns and
   loss function exactly as for SMAP and the SCAN/USCRN stations (05/24): wetting >= 0.02 m3/m3, noise 0.01, gaps
   <= 4 d, >= 4 obs over >= 4 d; wet band (theta - theta_w)/(theta_p95 - theta_w) > 0.7 with theta_w = p1 - 0.005 and
   p95 per plot and year (sensor swaps / recalibrations); k = loss / (theta_mid - theta_w); early = pairs starting
   0-1 d after the wetting. Pairs with >= 1 mm of gauge rain between their two dates are dropped.
   Events: plot drydown starts at one site within 1 day of each other form one event; k is the median over the
   event's plots and pairs, and all CIs resample events (not plot-pairs).
   NEON's sensor calibration is biased in absolute terms; k is unchanged by a linear calibration error because
   theta_w and theta_p95 come from the same sensor.
2. Fluxes: midday (10:00-14:00 local standard time) turbulent LE and H with NEON final QF = 0, >= 6 of 8 half hours;
   evaporative fraction EF = LE / (LE + H). Site wetting days = days on which at least half of the plots start a
   drydown; EF on days 0-5 after a wetting while no new wetting occurs and no gauge rain >= 1 mm falls on days 1-5
   (the window is cut at the first rainy day); per event: EF(0-1) (mean of days 0 and 1),
   EF decline = OLS slope of EF over days 0-5 (>= 4 valid days).
3. Matched events (KONA vs KONZ): wetting dates within 1 day at both sites; paired crop - grass differences.
Rain: daily weighing gauge (KONZ, CPER; KONA uses the KONZ gauge 5 km away) or throughfall (STER).
Seasons: spring Apr-May, summer Jun-Aug, autumn Sep-Oct. CIs: 2000 bootstrap draws over events (seasonal medians)
or over matched events (paired). Crop at the cropland towers: CDL pixel at the tower each year (for interpretation).

Outputs: data/processed/neon_pairs.csv, neon_events.csv, neon_cdl.csv
Run:     python analysis/32b_neon_pairs.py
"""

from __future__ import annotations

import importlib.util
import os
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent


def load(n, f):
    s = importlib.util.spec_from_file_location(n, HERE / f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


m05 = load("m05", "05_drydowns.py")
PROC = m05.PROC
DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
NEON = DATA / "neon"
SITES = {"KONA": ("crop", -6, 39.110446, -96.612935), "KONZ": ("grass", -6, 39.100774, -96.563075),
         "STER": ("crop", -7, 40.461894, -103.02929), "CPER": ("grass", -7, 40.815536, -104.745591)}
PAIRS = [("KONA", "KONZ"), ("STER", "CPER")]
RAIN = {"KONA": "KONZ", "KONZ": "KONZ", "STER": "STER", "CPER": "CPER"}
SEAS = {4: "spring", 5: "spring", 6: "summer", 7: "summer", 8: "summer", 9: "autumn", 10: "autumn"}
rng = np.random.default_rng(20261112)


def read(site: str, prod: str) -> pd.DataFrame:
    fs = sorted((NEON / site).glob(f"{prod}_*.parquet"))
    return pd.concat([pd.read_parquet(f) for f in fs]).sort_index() if fs else pd.DataFrame()


def local(df: pd.DataFrame, off: int) -> pd.DataFrame:
    df = df.copy(); df.index = df.index.tz_convert(None) + pd.Timedelta(hours=off); return df


def rain(site: str) -> pd.Series:
    r = read(RAIN[site], "precip")
    if r.empty:
        return pd.Series(dtype=float)
    x = r.P.copy(); x.index = pd.DatetimeIndex(x.index).tz_localize(None).normalize()
    return x.groupby(level=0).sum(min_count=1)


def cluster_events(starts: pd.Series) -> pd.Series:
    """Event id per drydown start: starts within 1 day of the previous one join its event."""
    u = np.sort(starts.unique())
    ids, cur, last = {}, -1, None
    for d in u:
        if last is None or (d - last) > np.timedelta64(1, "D"):
            cur += 1
        ids[d] = cur; last = d
    return starts.map(ids)


def plot_pairs(site: str) -> pd.DataFrame:
    sw = local(read(site, "swc"), SITES[site][1])
    am = sw[(sw.index.hour == 6) & (sw.index.minute == 0)]
    am.index = am.index.normalize()
    rn = rain(site)
    rows = []
    for plot in am.columns:
        s_all = am[plot].dropna()
        s_all = s_all[(s_all > 0) & (s_all < 0.7)]
        for yr, s in s_all.groupby(s_all.index.year):
            if len(s) < 60:
                continue
            t = (s.index - s.index[0]).days.to_numpy(); th = s.to_numpy(float); mo = s.index.month.to_numpy()
            thw, thp = np.percentile(th, 1) - 0.005, np.percentile(th, 95)
            for e in m05.events_for(t, th, None, None):
                if mo[e[0]] not in SEAS:
                    continue
                start = s.index[e[0]]
                for a, b in zip(e[:-1], e[1:]):
                    mid = (th[a] + th[b]) / 2
                    if (mid - thw) / (thp - thw) <= 0.7 or th[b] >= th[a]:
                        continue
                    between = rn.reindex(pd.date_range(s.index[a] + pd.Timedelta(days=1), s.index[b]))
                    if (between >= 1).any():
                        continue
                    k = (th[a] - th[b]) / (t[b] - t[a]) / max(mid - thw, 0.005)
                    rows.append({"site": site, "plot": plot, "start": start, "season": SEAS[mo[e[0]]],
                                 "phase": "early" if t[a] - t[e[0]] <= 1 else "late", "k": k})
    out = pd.DataFrame(rows)
    if len(out):
        out["event"] = cluster_events(out.start)
    return out


def event_k(pairs: pd.DataFrame) -> pd.DataFrame:
    """One value per event and phase: median over the event's plots and pairs."""
    g = pairs.groupby(["site", "event", "phase"])
    return g.agg(k=("k", "median"), start=("start", "min"), season=("season", "first"),
                 n_plots=("plot", "nunique")).reset_index()


def wet_days(site: str) -> pd.DataFrame:
    """Site wetting days: >= half of the plots start a drydown that day (from all plot events, any band)."""
    sw = local(read(site, "swc"), SITES[site][1])
    am = sw[(sw.index.hour == 6) & (sw.index.minute == 0)]; am.index = am.index.normalize()
    starts, ends, nplots = [], [], 0
    for plot in am.columns:
        s = am[plot].dropna(); s = s[(s > 0) & (s < 0.7)]
        if len(s) < 100:
            continue
        nplots += 1
        t = (s.index - s.index[0]).days.to_numpy(); th = s.to_numpy(float)
        for e in m05.events_for(t, th, None, None):
            starts.append(s.index[e[0]]); ends.append(s.index[e[-1]])
    ev = pd.DataFrame({"start": starts, "end": ends})
    g = ev.groupby("start").agg(n=("end", "size"), end=("end", "median")).reset_index()
    return g[g.n >= max(1, nplots / 2)].assign(site=site)


def midday_ef(site: str) -> pd.Series:
    f = local(read(site, "flux"), SITES[site][1])
    le = f.LE_turb.where(f.qf_LE_turb == 0); h = f.H_turb.where(f.qf_H_turb == 0)
    m = (f.index.hour >= 10) & (f.index.hour < 14)
    d = pd.DataFrame({"LE": le[m], "H": h[m]}).dropna()
    g = d.groupby(d.index.normalize()).agg(LE=("LE", "mean"), H=("H", "mean"), n=("LE", "size"))
    g = g[(g.n >= 6) & (g.LE + g.H > 50)]
    return (g.LE / (g.LE + g.H)).rename("EF")


def ef_events(site: str, ef: pd.Series, wd: pd.DataFrame) -> pd.DataFrame:
    rn = rain(site)
    rows = []
    for _, r in wd.iterrows():
        if r.start.month not in SEAS:
            continue
        last = min(5, (r.end - r.start).days)
        for k in range(1, last + 1):  # cut the window at the first day with gauge rain
            if rn.get(r.start + pd.Timedelta(days=k), 0) >= 1:
                last = k - 1; break
        days = [r.start + pd.Timedelta(days=k) for k in range(last + 1)]
        v = ef.reindex(days)
        ks = np.arange(len(days))[v.notna().to_numpy()]
        row = {"site": site, "start": r.start, "season": SEAS[r.start.month],
               "EF01": v.iloc[:2].mean() if v.iloc[:2].notna().any() else np.nan,
               "EF_slope": np.polyfit(ks, v.dropna().to_numpy(), 1)[0] if len(ks) >= 4 else np.nan}
        rows.append(row)
    return pd.DataFrame(rows)


def boot_ratio(a, b, f=np.median, n=2000):
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if len(a) < 5 or len(b) < 5:
        return np.nan, np.nan, np.nan, len(a), len(b)
    bs = [f(rng.choice(a, a.size)) / f(rng.choice(b, b.size)) for _ in range(n)]
    return f(a) / f(b), *np.percentile(bs, [2.5, 97.5]), len(a), len(b)


def boot_diff(a, b, f=np.median, n=2000):
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if len(a) < 5 or len(b) < 5:
        return np.nan, np.nan, np.nan, len(a), len(b)
    bs = [f(rng.choice(a, a.size)) - f(rng.choice(b, b.size)) for _ in range(n)]
    return f(a) - f(b), *np.percentile(bs, [2.5, 97.5]), len(a), len(b)


def paired(d, n=2000):
    d = np.asarray(d, float); d = d[np.isfinite(d)]
    if len(d) < 5:
        return np.nan, np.nan, np.nan, len(d)
    bs = [np.median(rng.choice(d, d.size)) for _ in range(n)]
    return np.median(d), *np.percentile(bs, [2.5, 97.5]), len(d)


def cdl():
    m24 = load("m24", "24_insitu_check.py")
    m24.YEARS = range(2015, 2025)
    rows = []
    import rasterio
    import planetary_computer as pc
    for site in ("KONA", "STER"):
        lat, lon = SITES[site][2:]
        x, y = m24.to5070.transform(lon, lat)
        for yr in m24.YEARS:
            it = list(m24.cat.search(collections=["usda-cdl"], intersects={"type": "Point", "coordinates": [lon, lat]},
                                     datetime=str(yr), query={"usda_cdl:type": {"eq": "cropland"}}).items())
            if not it:
                continue
            with rasterio.open(pc.sign(it[0].assets["cropland"].href)) as r:
                v = next(r.sample([(x, y)]))[0]
            rows.append({"site": site, "year": yr, "cdl_code": int(v)})
    return pd.DataFrame(rows)


def main() -> None:
    pairs = pd.concat([plot_pairs(s) for s in SITES])
    wd = {s: wet_days(s) for s in SITES}
    efe = pd.concat([ef_events(s, midday_ef(s), wd[s]) for s in SITES])
    pairs.to_csv(PROC / "neon_events.csv", index=False)
    ek = event_k(pairs)
    print(ek.groupby(["site", "season", "phase"]).size().unstack().to_string(), flush=True)
    recs = []
    for c, g in PAIRS:
        for sn in ("spring", "summer", "autumn", "all"):
            sel = (lambda x: x) if sn == "all" else (lambda x: x[x.season == sn])
            for ph in ("early", "late"):
                a = sel(ek[(ek.site == c) & (ek.phase == ph)]).k
                b = sel(ek[(ek.site == g) & (ek.phase == ph)]).k
                r = boot_ratio(a, b)
                recs.append({"pair": f"{c}/{g}", "season": sn, "metric": f"k {ph} (ratio)", "est": r[0], "ci_lo": r[1],
                             "ci_hi": r[2], "n_crop": r[3], "n_grass": r[4]})
            for mtr in ("EF01", "EF_slope"):
                r = boot_diff(sel(efe[efe.site == c])[mtr], sel(efe[efe.site == g])[mtr])
                recs.append({"pair": f"{c}/{g}", "season": sn, "metric": f"{mtr} crop - grass", "est": r[0],
                             "ci_lo": r[1], "ci_hi": r[2], "n_crop": r[3], "n_grass": r[4]})
    # matched events at Konza
    a, b = wd["KONA"], wd["KONZ"]
    m = []
    for _, r in a.iterrows():
        dd = (b.start - r.start).abs()
        if len(dd) and dd.min() <= pd.Timedelta(days=1):
            m.append((r.start, b.start.iloc[dd.argmin()]))
    early = pairs[pairs.phase == "early"].groupby(["site", "start"]).k.median()  # by plot start date, for matching
    efi = efe.set_index(["site", "start"])
    rows = []
    for sa, sb in m:
        ka, kb = early.get(("KONA", sa), np.nan), early.get(("KONZ", sb), np.nan)
        rows.append({"start": sa, "season": SEAS.get(sa.month), "logk": np.log(ka / kb) if ka > 0 and kb > 0 else np.nan,
                     "dEF01": efi.EF01.get(("KONA", sa), np.nan) - efi.EF01.get(("KONZ", sb), np.nan),
                     "dEF_slope": efi.EF_slope.get(("KONA", sa), np.nan) - efi.EF_slope.get(("KONZ", sb), np.nan)})
    mm = pd.DataFrame(rows)
    for sn in ("spring", "summer", "autumn", "all"):
        x = mm if sn == "all" else mm[mm.season == sn]
        r = paired(x.logk)
        recs.append({"pair": "KONA/KONZ matched", "season": sn, "metric": "k early (paired ratio)",
                     "est": np.exp(r[0]), "ci_lo": np.exp(r[1]), "ci_hi": np.exp(r[2]), "n_crop": r[3]})
        for mtr in ("dEF01", "dEF_slope"):
            r = paired(x[mtr])
            recs.append({"pair": "KONA/KONZ matched", "season": sn, "metric": f"{mtr} (paired crop - grass)",
                         "est": r[0], "ci_lo": r[1], "ci_hi": r[2], "n_crop": r[3]})
    res = pd.DataFrame(recs)
    res.to_csv(PROC / "neon_pairs.csv", index=False, float_format="%.4f")
    print(res.round(3).to_string(index=False))
    c = cdl(); c.to_csv(PROC / "neon_cdl.csv", index=False)
    print(c.pivot(index="year", columns="site", values="cdl_code").to_string())


if __name__ == "__main__":
    main()
