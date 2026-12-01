"""Data behind Figs. 3, 4, 8, 9 and 13 of the article (descriptive summaries and influence; run after 44-47).

  A  setting of each cell: T, maximum VPD, k_wet, number of wet-stage pairs, shrubland share of the grass-type area
  B  composite drydowns: storage above the dry floor relative to its value at the wetting observation,
     w(t) = (theta - theta_w) / (theta_0 - theta_w), in drydowns that start wet (relative moisture > 0.7), March-November,
     and last at least 6 days, so that the same drydowns contribute to every lag up to day 6. Per cell: median w at each
     lag (at least 5 drydowns). Group curves: cells with T >= 0.5 or <= -0.5, mean of the 1 degree block means of the
     blocks that hold both groups; contrast: 2b of the model of fe_common on w (difference scale), all cells, by VPD
     tercile.
  C  leave-one-2-degree-block-out ratio of the main estimate, and the cells of each block
  D  structural benchmark: pedons, stations (partial residuals) and bootstrap draws (seed and order of 46)
  E  HYDRUS-1D: 06:00 theta of the 0-5 cm layer from day 0 to 11 after the rain, percentiles over the 99 random draws
Outputs: data/processed/fig_cells_setting.csv, fig_composite_w.csv, fig_composite_contrast.csv, fig_influence.csv,
         fig_benchmark_pedons.csv, fig_benchmark_stations.csv, fig_benchmark_draws.csv, fig_hydrus_theta.csv
Run:  python analysis/51_figure_data.py [A B C D E]
"""
import importlib.util, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).parent; sys.path.insert(0, str(HERE)); import fe_common as F


def load(n, f):
    s = importlib.util.spec_from_file_location(n, HERE / f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


m34 = load("m34", "34_revision_sensitivities.py"); PROC, DATA = m34.PROC, m34.DATA
TER = ["low", "mid", "high"]


def cells():
    d, p, day0 = m34.load()
    gc = pd.read_csv(PROC / "cell_grass_classes_conus.csv").set_index("cell").reindex(d.index)
    gt = gc.p_grasspast + gc.p_hay + gc.p_shrub
    d["shrub_share"] = (gc.p_shrub / gt).where(gt > 0.05)
    pos = p[p.valid & (p.rel > 0.7) & (p.loss > 0) & p.month.between(3, 11)]
    d["n"] = pos.groupby("cell").size().reindex(d.index)
    d["ter"] = pd.qcut(d.vpdmax, 3, labels=TER).astype(str)
    return d, p


def part_a(d, p):
    d[["lat", "lon", "row", "col", "T", "f_stable_crop", "vpdmax", "ter", "k_wet_all", "n", "shrub_share"]].to_csv(PROC / "fig_cells_setting.csv", float_format="%.6f")
    print(d[["vpdmax", "k_wet_all", "n", "shrub_share"]].describe().round(3).to_string())


def part_b(d, p):
    q = pd.read_parquet(DATA / "pairs_detail_conus.parquet"); q = q[q.cell.isin(d.index) & q.month.between(3, 11)]
    thw, t95 = d.theta_w.reindex(q.cell).to_numpy(), d.theta_p95.reindex(q.cell).to_numpy()
    q = q.assign(ua=(q.th_a - thw), ub=(q.th_b - thw), span=t95 - thw, la=q.ta - q.t0, lb=q.tb - q.t0)
    first = q[q.j == 0].set_index(["cell", "ev"]); last = q.groupby(["cell", "ev"]).lb.max()
    keep = first[(first.ua / first.span > 0.7)].index.intersection(last[last >= 6].index)
    print(f"{len(keep):,} drydowns that start wet and last at least 6 days")
    u0 = first.loc[keep, "ua"]
    a = q.set_index(["cell", "ev"]).loc[keep]
    o = pd.concat([a[["la", "ua"]].rename(columns={"la": "lag", "ua": "u"}), a[["lb", "ub"]].rename(columns={"lb": "lag", "ub": "u"})]).reset_index().drop_duplicates(["cell", "ev", "lag"])
    o = o[o.lag <= 6]; o["w"] = o.u.to_numpy() / u0.reindex(pd.MultiIndex.from_frame(o[["cell", "ev"]])).to_numpy()
    c = o.groupby(["cell", "lag"]).w.agg(["median", "size"]).reset_index(); c = c[c["size"] >= 5]
    W = c.pivot(index="cell", columns="lag", values="median").reindex(d.index); print(W.notna().sum().to_dict())
    fe = pd.Series(F.fe_codes(d.lat, d.lon), index=d.index)
    rows, con = [], []
    b2 = pd.Series(F.fe_codes(d.lat, d.lon, 2.0), index=d.index); rng = np.random.default_rng(F.SEED)
    for g in ["all"] + TER:
        k = np.ones(len(d), bool) if g == "all" else (d.ter == g).to_numpy()
        for lag in range(0, 7):
            x = pd.DataFrame({"w": W.loc[k, lag], "fe": fe[k], "b2": b2[k], "T": d["T"][k]}).dropna()
            x = x[x["T"].abs() >= 0.5]; x["kind"] = np.where(x["T"] > 0, "crop", "grass")
            m = x.groupby(["fe", "kind"]).w.mean().unstack().reindex(columns=["crop", "grass"]).dropna(); bb = x.groupby("fe").b2.first().reindex(m.index).to_numpy()
            ub = np.unique(bb); ix = {u: np.flatnonzero(bb == u) for u in ub}; M = m.to_numpy()
            bs = np.array([M[np.concatenate([ix[u] for u in rng.choice(ub, ub.size)])].mean(0) for _ in range(1000)]) if len(m) else np.full((1, 2), np.nan)
            lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
            if len(m) < 5:
                print("too few blocks", g, lag, len(m), x.kind.value_counts().to_dict()); continue
            for j, kd in enumerate(("crop", "grass")):
                rows.append(dict(tercile=g, lag=lag, kind=kd, w=m[kd].mean(), lo=lo[j], hi=hi[j], blocks=len(m), cells=int(((x.kind == kd) & x.fe.isin(m.index)).sum())))
            if lag:
                r = F.estimate(d[k], W.loc[k, lag].to_numpy(), [d["T"][k].to_numpy()])
                con.append(dict(tercile=g, lag=lag, diff=2 * r["est"][0], lo=2 * r["lo"][0], hi=2 * r["hi"][0], cells=r["cells"], fe_blocks=r["fe_blocks"]))
    pd.DataFrame(rows).to_csv(PROC / "fig_composite_w.csv", index=False, float_format="%.6f")
    c = pd.DataFrame(con); c.to_csv(PROC / "fig_composite_contrast.csv", index=False, float_format="%.6f")
    print(pd.DataFrame(rows).pivot_table(index=["tercile", "lag"], columns="kind", values="w").round(3).to_string()); print(c.round(4).to_string())


def part_c(d, p):
    y = np.log(d.k_wet_all.to_numpy()); T = d["T"].to_numpy(); fe = F.fe_codes(d.lat, d.lon)
    X, yd = F.demean(F.design(d, [T]), fe), F.demean(y, fe); b2 = F.fe_codes(d.lat, d.lon, 2.0); o = []
    full = np.exp(2 * np.linalg.lstsq(X, yd, rcond=None)[0][0])
    for k in range(b2.max() + 1):
        m = b2 != k; s = d[~m]
        o.append((np.floor(s.lat.iloc[0] / 2) * 2, np.floor(s.lon.iloc[0] / 2) * 2, len(s), s.vpdmax.mean(), np.exp(2 * np.linalg.lstsq(X[m], yd[m], rcond=None)[0][0]), full))
    o = pd.DataFrame(o, columns=["lat2", "lon2", "cells", "vpdmax", "ratio_without", "ratio_all"]).sort_values("ratio_without")
    o.to_csv(PROC / "fig_influence.csv", index=False, float_format="%.6f"); print(o.head(5).round(4).to_string(), o.tail(3).round(4).to_string(), len(o))


def part_d(d, p):
    import geopandas as gpd
    m14 = load("m14", "14_kssl_ap_contrast.py"); NB = 20000; rng = np.random.default_rng(20261130)
    x = m14.surface_layers(); num = x.columns.drop(["pedon_key", "site_obsdate", "corr_taxorder", "samp_taxorder", "hzn_desgn"]); x[num] = x[num].apply(pd.to_numeric, errors="coerce")
    eco = gpd.read_file(m14.ROOT / "data" / "raw" / "ecoregions" / "us_eco_l3.shp"); gp = eco[eco["NA_L1NAME"].str.upper() == "GREAT PLAINS"].to_crs(4326).union_all()
    x = x[gpd.GeoSeries(gpd.points_from_xy(x["lon"], x["lat"]), crs=4326).within(gp).to_numpy()].copy()
    hz = x["hzn_desgn"].fillna("").str.strip(); x["ap"] = np.select([hz.str.match(r"^\d*Ap"), hz.str.match(r"^\d*A(?![a-z]*p)")], [1, 0], -1)
    x = x[x["ap"] >= 0].drop_duplicates("pedon_key"); x["air"] = 1 - x.bulk_density_third_bar / 2.65 - x.water_retention_third_bar * x.bulk_density_third_bar / 100
    x = x.dropna(subset=["sand_total", "clay_total", "air"])
    st = pd.read_csv(PROC / "scan_national_stations.csv"); cov = ["ppt", "vpdmax", "tmean", "sand", "clay"]; st = st.dropna(subset=["k_wet_all", "air"] + cov)

    def wols(X, y):
        out = np.empty(NB)
        for i in range(NB):
            w = np.bincount(rng.integers(0, len(y), len(y)), minlength=len(y)).astype(float); A = X.T * w
            out[i] = np.linalg.solve(A @ X, A @ y)[1]
        return out
    s, c = x.sand_total / 100, x.clay_total / 100
    Xp = np.column_stack([np.ones(len(x)), x.ap, s, c, s ** 2, c ** 2, s * c]); a = np.linalg.lstsq(Xp, x.air.to_numpy(), rcond=None)[0]; ad = wols(Xp, x.air.to_numpy())
    Z = np.column_stack([np.ones(len(st))] + [(st[v] - st[v].mean()) / st[v].std() for v in cov]); Xs = np.column_stack([Z[:, :1], st.air, Z[:, 1:]]); ly = np.log(st.k_wet_all.to_numpy())
    b = np.linalg.lstsq(Xs, ly, rcond=None)[0]; bd = wols(Xs, ly)
    # texture-adjusted air-filled porosity: residual of the texture terms plus the mean texture effect
    tx = Xp[:, 2:] @ a[2:]; pd.DataFrame(dict(ap=x.ap, air_adj=x.air - tx + tx.mean())).to_csv(PROC / "fig_benchmark_pedons.csv", index=False, float_format="%.6f")
    ra = st.air - Z @ np.linalg.lstsq(Z, st.air.to_numpy(), rcond=None)[0]; rk = ly - Z @ np.linalg.lstsq(Z, ly, rcond=None)[0]
    pd.DataFrame(dict(great_plains=st.great_plains, air_partial=ra + st.air.mean(), lnk_partial=rk + ly.mean())).to_csv(PROC / "fig_benchmark_stations.csv", index=False, float_format="%.6f")
    ms = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell"); D = {"d_air": ad, "slope": bd, "ln_benchmark": ad * bd}
    print("d_air %.5f (%.5f %.5f) slope %.5f (%.4f %.4f) benchmark %.5f (%.5f %.5f)" % (a[1], *np.percentile(ad, [2.5, 97.5]), b[1], *np.percentile(bd, [2.5, 97.5]), np.exp(a[1] * b[1]), *np.exp(np.percentile(ad * bd, [2.5, 97.5]))))
    out = pd.DataFrame(D)
    for g in ["all"] + TER:
        k = np.ones(len(d), bool) if g == "all" else (d.ter == g).to_numpy()
        r = F.estimate(d[k], np.log(d.k_wet_all.to_numpy())[k], [d["T"].to_numpy()[k]], return_draws=True); v = np.full(NB, np.nan); v[: F.B] = 2 * r["draws"][:, 0]; out[f"ln_smap_{g}"] = v
        print(g, np.exp(2 * r["est"][0]), np.exp(2 * r["lo"][0]), np.exp(2 * r["hi"][0]))
    out.to_csv(PROC / "fig_benchmark_draws.csv", index=False, float_format="%.6f")


def part_e(d, p):
    z = np.load(DATA / "hydrus_rev_daily_theta05.npz"); o = []
    for soil in ("siltloam", "loam", "sandyloam"):
        for key in sorted({"_".join(k.split("_")[1:]) for k in z.files if k.split("_")[1] == soil}):
            A = np.array([z[f"d{i:03d}_{key}"] for i in range(1, 100) if f"d{i:03d}_{key}" in z.files])[:, 90:101]  # series: days 30-130 at 06:00; index 90 = day 120
            _, season, scn, hist = ("x_" + key).split("_", 1)[1].split("_")
            for t in range(A.shape[1]):
                q = np.percentile(A[:, t], [5, 25, 50, 75, 95]); o.append((soil, season, scn, hist, t, len(A), *q))
    o = pd.DataFrame(o, columns=["soil", "season", "scn", "hist", "day", "n", "p5", "p25", "p50", "p75", "p95"]); o.to_csv(PROC / "fig_hydrus_theta.csv", index=False, float_format="%.6f")
    print(o[(o.soil == "siltloam") & (o.season == "spring") & (o.day < 5)].pivot_table(index=["scn", "hist"], columns="day", values="p50").round(3).to_string())


if __name__ == "__main__":
    D = cells()
    for w in sys.argv[1:] or list("ABCDE"):
        print(f"== {w}", flush=True); globals()[f"part_{w.lower()}"](*D)
