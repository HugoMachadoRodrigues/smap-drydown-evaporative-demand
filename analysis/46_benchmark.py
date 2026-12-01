"""Structural benchmark with pedon and station uncertainty, and the direct contrast with SMAP on the log scale.

Pedons: the surface-layer table of 14 (KSSL, Great Plains; Ap vs A; texture-adjusted OLS). Stations: the CONUS SCAN
table of 17 (slope of ln k_wet on air-filled porosity given climate and texture). Each of 20,000 replicates resamples
pedons and stations independently; benchmark = exp(slope x d_air). Pedons that belong to a SCAN station are counted and
removed in a sensitivity. The direct contrast is ln(SMAP ratio) - ln(benchmark), with SMAP draws from fe_common.
Output: data/processed/benchmark_contrast.csv
"""
import importlib.util, sys
from pathlib import Path
import geopandas as gpd, numpy as np, pandas as pd
HERE = Path(__file__).parent; sys.path.insert(0, str(HERE)); import fe_common as F
spec = importlib.util.spec_from_file_location("m14", HERE / "14_kssl_ap_contrast.py"); m14 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m14)
PROC, DATA = m14.PROC, m14.DATA
NB = 20000
rng = np.random.default_rng(20261130)
d = m14.surface_layers()
num = d.columns.drop(["pedon_key", "site_obsdate", "corr_taxorder", "samp_taxorder", "hzn_desgn"])
d[num] = d[num].apply(pd.to_numeric, errors="coerce")
eco = gpd.read_file(m14.ROOT / "data" / "raw" / "ecoregions" / "us_eco_l3.shp")
gp = eco[eco["NA_L1NAME"].str.upper() == "GREAT PLAINS"].to_crs(4326).union_all()
d = d[gpd.GeoSeries(gpd.points_from_xy(d["lon"], d["lat"]), crs=4326).within(gp).to_numpy()].copy()
hz = d["hzn_desgn"].fillna("").str.strip()
d["ap"] = np.select([hz.str.match(r"^\d*Ap"), hz.str.match(r"^\d*A(?![a-z]*p)")], [1, 0], -1)
d = d[d["ap"] >= 0].drop_duplicates("pedon_key")
d["air"] = 1 - d.bulk_density_third_bar / 2.65 - d.water_retention_third_bar * d.bulk_density_third_bar / 100
x = d.dropna(subset=["sand_total", "clay_total", "air"])
st = pd.read_csv(PROC / "scan_national_stations.csv")
cov = ["ppt", "vpdmax", "tmean", "sand", "clay"]
st = st.dropna(subset=["k_wet_all", "air"] + cov)

def wols(X, y, n):  # bootstrap by multinomial weights on a linear model, coefficient 1
    out = np.empty(n)
    for i in range(n):
        w = np.bincount(rng.integers(0, len(y), len(y)), minlength=len(y)).astype(float)
        XtW = X.T * w
        out[i] = np.linalg.solve(XtW @ X, XtW @ y)[1]
    return out

def pedon(x):
    s, c = x.sand_total / 100, x.clay_total / 100
    X = np.column_stack([np.ones(len(x)), x.ap, s, c, s ** 2, c ** 2, s * c]); y = x.air.to_numpy()
    return np.linalg.lstsq(X, y, rcond=None)[0][1], wols(X, y, NB)

def station(e):
    X = np.column_stack([np.ones(len(e)), e.air] + [(e[v] - e[v].mean()) / e[v].std() for v in cov]); y = np.log(e.k_wet_all.to_numpy())
    return np.linalg.lstsq(X, y, rcond=None)[0][1], wols(X, y, NB)

m = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
r = F.estimate(m, np.log(m.k_wet_all.to_numpy()), [(m.f_stable_crop - m.f_stable_grass).to_numpy()], nb=F.B, return_draws=True)
smap, sdraw = 2 * r["est"][0], 2 * r["draws"][:, 0]
shared = x.pedon_key.astype(str).isin(st.pedon.astype(str))
rows = []
for lab, xx in (("all pedons", x), ("pedons of SCAN stations removed", x[~shared])):
    a, ad = pedon(xx); b, bd = station(st)
    est, dr = a * b, ad * bd
    diff = smap - est; plo, phi, pb = F.pairwise_contrast(sdraw, dr)
    if lab == "all pedons":
        np.save(PROC / "benchmark_draws.npy", dr)
    se = np.sqrt(sdraw.var(ddof=1) + dr.var(ddof=1))
    rows.append(dict(set=lab, n_ap=int(xx.ap.sum()), n_a=int((xx.ap == 0).sum()), shared=int(shared.sum()), d_air=a, d_air_lo=np.percentile(ad, 2.5),
                     d_air_hi=np.percentile(ad, 97.5), slope=b, slope_lo=np.percentile(bd, 2.5), slope_hi=np.percentile(bd, 97.5), n_stations=len(st),
                     benchmark=np.exp(est), bench_lo=np.exp(np.percentile(dr, 2.5)), bench_hi=np.exp(np.percentile(dr, 97.5)),
                     p_bench_ge1=float((dr >= 0).mean()), smap=np.exp(smap), log_diff=diff, ratio=np.exp(diff), ratio_lo=np.exp(plo),
                     ratio_hi=np.exp(phi), z=diff / se, p_boot=pb))
o = pd.DataFrame(rows); o.to_csv(PROC / "benchmark_contrast.csv", index=False, float_format="%.5f"); print(o.T.to_string())
