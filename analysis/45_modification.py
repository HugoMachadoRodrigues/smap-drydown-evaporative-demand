"""Where the wet-stage contrast comes from (evaporative demand, region, shrubland, number of pairs) and whether the
other retrievals, the brightness temperatures and MODIS LST show the same pattern.

  V  ratio by tercile of maximum VPD (cell-level terciles, as in 37 part D) for DCA (main rules; Apr-Oct rules), SCA-H,
     SCA-V, TB-V, TB-H, the 33 km share, the dry stage, and the excess LST re-warming
  R  the same inside and outside 30-36 N, 100-104 W (defined after inspecting the influence of the 2 degree blocks:
     exploratory) and leave-one-2-degree-block-out influence
  M  interactions of T with block means (1 degree) of VPD, shrubland share of the grass-type area, log number of pairs,
     precipitation, sand; single and joint. Block means, because cell shrubland share is mechanically tied to T.
  N  number of pairs: minimum-pair subsets; random thinning of the pair-rich cells to the pair counts of the pair-poor
  C  comparator (grassland/pasture vs shrubland) and crop types outside the box
  S  contrast over realised within-block differences (SD and interquartile range of T at 9, 33, 40 km)
  B  contrast against the structural benchmark (46) in the sample, by VPD tercile and outside the box
Output: data/processed/modification.csv
"""
import importlib.util, json, os, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).parent; sys.path.insert(0, str(HERE)); import fe_common as F

def load(n, f):
    s = importlib.util.spec_from_file_location(n, HERE / f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m

m34, m25 = load("m34", "34_revision_sensitivities.py"), load("m25", "25_retrieval_check.py")
PROC, DATA = m34.PROC, m34.DATA
ly, R = m34.logy, []

def add(sec, name, r, j=0, scale=2.0, kind="ratio", **kw):
    f = np.exp if kind == "ratio" else (lambda v: v)
    R.append({"section": sec, "quantity": name, "kind": kind, "est": float(f(scale * r["est"][j])), "ci_lo": float(f(scale * r["lo"][j])),
              "ci_hi": float(f(scale * r["hi"][j])), "cells": r["cells"], "fe_blocks": r["fe_blocks"], "boot_blocks": r["boot_blocks"], **kw})
    x = R[-1]; print(f"[{sec}] {name}: {x['est']:.4f} ({x['ci_lo']:.4f} to {x['ci_hi']:.4f}) n={x['cells']} boot={x['boot_blocks']}", flush=True)

def info(sec, name, v, **kw):
    R.append({"section": sec, "quantity": name, "kind": "value", "est": float(v), **kw}); print(f"[{sec}] {name}: {v:.4f} {kw}", flush=True)

d, p, day0 = m34.load()
gc = pd.read_csv(PROC / "cell_grass_classes_conus.csv").set_index("cell").reindex(d.index)
ct = pd.read_csv(PROC / "cell_crop_types_conus.csv").set_index("cell").reindex(d.index)
d = d.join(gc.add_prefix("g_")).join(ct.add_prefix("t_"))
pos = p[p.valid & (p.rel > 0.7) & (p.loss > 0) & p.month.between(3, 11)]
d["n"] = pos.groupby("cell").size().reindex(d.index)
y = ly(d.k_wet_all); T = d["T"].to_numpy(); fe = pd.Series(F.fe_codes(d.lat, d.lon), index=d.index)
box = ((d.lat >= 30) & (d.lat < 36) & (d.lon >= -104) & (d.lon < -100)).to_numpy()
ter = pd.qcut(d.vpdmax, 3, labels=["low", "mid", "high"]).astype(str).to_numpy()
G = {"all": np.ones(len(d), bool), "VPD low": ter == "low", "VPD mid": ter == "mid", "VPD high": ter == "high", "VPD high, outside box": (ter == "high") & ~box,
     "box": box, "outside box": ~box}
for g, k in G.items():
    info("V", f"group {g}: cells", k.sum(), note=f"vpd {d.vpdmax[k].mean():.1f} ({d.vpdmax[k].min():.1f}-{d.vpdmax[k].max():.1f}) hPa; shrub {gc.p_shrub[k].mean():.3f}; pairs median {d.n[k].median():.0f}; ppt {d.ppt[k].mean():.0f}; crop {d.f_stable_crop[k].mean():.2f}")

def est(sec, name, yy, k, t=T, scale=2.0, kind="ratio", dd=d, **kw):
    r = F.estimate(dd[k], np.asarray(yy)[k], [np.asarray(t)[k]], **kw); add(sec, name, r, scale=scale, kind=kind); return r

# sources
x = pd.read_csv(PROC / "cell_retrieval_check_conus.csv").set_index("cell").reindex(d.index)
fd = PROC / "cell_dca_aprOct.csv"
if not fd.exists():
    z = np.load(DATA / "smap_cube_conus.npz"); idx = json.loads((DATA / "smap_dap_conus" / "grid_index.json").read_text())
    s = z["sm_am"][:, (d.row - idx["row0"]).to_numpy(int), (d.col - idx["col0"]).to_numpy(int)].astype(np.float32)
    k = m25.kwet(s, z["dates"], False); k.index = d.index; k.to_csv(fd, float_format="%.5f")
dca = pd.read_csv(fd, index_col=0).reindex(d.index)
SRC = {"DCA main": y, "DCA Apr-Oct rules": ly(dca.k_wet), "SCA-H": ly(x.scah_k_wet), "SCA-V": ly(x.scav_k_wet), "TB-V": ly(x.tbv_k_wet), "TB-H": ly(x.tbh_k_wet)}
lst = pd.read_csv(PROC / "cell_lst_conus.csv", index_col=0).reindex(d.index)
lu = pd.read_csv(PROC / "conus_conversion_cells.csv").set_index("cell")
grid = lu[["row", "col", "f_stable_crop", "f_stable_grass"]].join(pd.read_csv(PROC / "cell_covariates_conus.csv").set_index("cell")[["sand", "clay"]])
S = {fw: m34.smooth(grid, ["f_stable_crop", "f_stable_grass", "sand", "clay"], fw).reindex(d.index) for fw in (33, 40)}
Ts = {fw: (S[fw].f_stable_crop - S[fw].f_stable_grass).to_numpy() for fw in S}
D33 = d.assign(sand=S[33].sand, clay=S[33].clay)
for g, k in G.items():
    sec = "V" if "VPD" in g or g == "all" else "R"
    for nm, yy in SRC.items():
        est(sec, f"{nm}, {g}", yy, k)
    est(sec, f"DCA, share at 33 km, {g}", y, k, t=Ts[33], dd=D33)
    est(sec, f"dry stage, {g}", ly(d.k_dry_all), k)
    for c, nm in (("lst_excess3_all", "LST excess, all seasons"), ("lst_excess3_spring", "LST excess, spring"), ("lst_excess3_summer", "LST excess, summer"), ("lst_excess3_autumn", "LST excess, autumn")):
        est(sec, f"{nm}, {g}", lst[c].to_numpy(), k, kind="diff")
    for o in ("k_wet_MAM", "k_wet_JJA", "k_wet_SON"):
        est(sec, f"{o}, {g}", ly(d[o]), k)
# seasons x box: done above. influence
r = F.estimate(d, y, [T], nb=2)
X = F.demean(F.design(d, [T]), fe.to_numpy()); yd = F.demean(y, fe.to_numpy()); b2 = F.fe_codes(d.lat, d.lon, 2.0)
inf = []
for k in range(b2.max() + 1):
    m = b2 != k; inf.append((np.floor(d.lat[~m].iloc[0] / 2) * 2, np.floor(d.lon[~m].iloc[0] / 2) * 2, int((~m).sum()), np.exp(2 * np.linalg.lstsq(X[m], yd[m], rcond=None)[0][0])))
inf = pd.DataFrame(inf, columns=["lat", "lon", "n", "ratio"]).sort_values("ratio")
info("R", "leave-one-2-degree-block-out: minimum ratio", inf.ratio.min(), note=str(inf.iloc[0].to_dict())); info("R", "leave-one-2-degree-block-out: maximum ratio", inf.ratio.max())
for i in range(1, 4): info("R", f"leave-one-out rank {i+1}", inf.ratio.iloc[i], note=str(inf.iloc[i].to_dict()))
# moderators
gt = d.g_p_grasspast + d.g_p_hay + d.g_p_shrub
B = {"VPD": d.vpdmax.groupby(fe).transform("mean"), "shrub share of grass-type area": d.g_p_shrub.groupby(fe).transform("sum") / gt.groupby(fe).transform("sum"),
     "log pairs": np.log(d.n).groupby(fe).transform("mean"), "precipitation": d.ppt.groupby(fe).transform("mean"), "sand": d.sand.groupby(fe).transform("mean")}
Z = {k: ((v - v.mean()) / v.std()).to_numpy() for k, v in B.items()}
cc = pd.DataFrame(B).groupby(fe).first().corr(method="spearman")
info("M", "Spearman VPD x shrub (blocks)", cc.loc["VPD", "shrub share of grass-type area"]); info("M", "Spearman VPD x log pairs (blocks)", cc.loc["VPD", "log pairs"])
for k in B:
    add("M", f"T x {k}", F.estimate(d, y, [T, T * Z[k]], nterm=2), j=1)
for combo in (["VPD", "shrub share of grass-type area"], ["VPD", "log pairs"], ["VPD", "shrub share of grass-type area", "log pairs"], ["VPD", "shrub share of grass-type area", "precipitation", "sand"]):
    r = F.estimate(d, y, [T] + [T * Z[k] for k in combo], nterm=len(combo) + 1)
    for j, k in enumerate(combo, 1): add("M", f"joint [{' + '.join(combo)}]: T x {k}", r, j=j)
hi = ter == "high"; bs = B["shrub share of grass-type area"].to_numpy()
for lab, k in (("VPD high, block shrub < 0.1", hi & (bs < .1)), ("VPD high, block shrub >= 0.5", hi & (bs >= .5)), ("VPD low/mid, block shrub >= 0.5", ~hi & (bs >= .5)), ("VPD low/mid, block shrub < 0.1", ~hi & (bs < .1))):
    est("M", lab, y, k)
# number of pairs
na = pos[pos.year <= 2021].groupby("cell").size().reindex(d.index).fillna(0); nb_ = pos[pos.year >= 2022].groupby("cell").size().reindex(d.index).fillna(0)
rich = ((na >= 15) & (nb_ >= 15)).to_numpy()
for lab, k in (("rich (>= 15 pairs in 2015-2021 and in 2022-2026)", rich), ("poor", ~rich)):
    info("N", f"{lab}: cells", k.sum(), note=f"vpd {d.vpdmax[k].mean():.1f}; shrub {gc.p_shrub[k].mean():.2f}; pairs median {d.n[k].median():.0f}; in box {box[k].mean():.2f}")
    for nm, yy in SRC.items(): est("N", f"{nm}, {lab}", yy, k)
    est("N", f"LST excess, {lab}", lst.lst_excess3_all.to_numpy(), k, kind="diff")
rng = np.random.default_rng(7); q = pos[pos.cell.isin(d.index[rich])][["cell", "k"]]
for nm in (15, 30):
    v = []
    for _ in range(20):
        u = q.assign(u=rng.random(len(q))).sort_values(["cell", "u"]); kk = u[u.groupby("cell").cumcount() < nm].groupby("cell").k.median().reindex(d.index)
        v.append(np.exp(2 * F.estimate(d[rich], ly(kk)[rich], [T[rich]], nb=2)["est"][0]))
    info("N", f"rich cells thinned to {nm} pairs (mean of 20)", np.mean(v), ci_lo=min(v), ci_hi=max(v))
pl_ = F.estimate(d, np.log(d.n.to_numpy()), [T]); add("N", "number of pairs, crop/grass", pl_)
# comparator and crop types
for g in ("all", "VPD high", "outside box", "VPD high, outside box"):
    k = G[g]; e = d[k]; r = F.estimate(e, y[k], [e.g_p_crop.to_numpy(), e.g_p_shrub.to_numpy(), e.g_p_hay.to_numpy(), e.g_p_other.to_numpy()], nterm=4, return_draws=True)
    add("C", f"cropland vs grassland/pasture, {g}", r, 0, 1.0); add("C", f"shrubland vs grassland/pasture, {g}", r, 1, 1.0)
    dd_ = r["draws"][:, 0] - r["draws"][:, 1]
    add("C", f"cropland vs shrubland, {g}", {**r, "est": [r["est"][0] - r["est"][1]], "lo": [np.percentile(dd_, 2.5)], "hi": [np.percentile(dd_, 97.5)]}, 0, 1.0)
tys = ["winter", "summer", "spring", "fallow", "alfalfa"]
for o in ("k_wet_all", "k_wet_MAM", "k_wet_JJA", "k_wet_SON"):
    e = d[~box]; r = F.estimate(e, ly(e[o]), [e[f"t_p_{t}"].to_numpy() for t in tys] + [e.t_p_other.to_numpy(), e.g_p_hay.to_numpy(), e.g_p_shrub.to_numpy()], nterm=8)
    for j, t in enumerate(tys): add("C", f"{t} vs grassland/pasture, {o}, outside box", r, j, 1.0)
# realised contrasts
for lab, t, dd in (("9 km", T, d), ("33 km", Ts[33], D33), ("40 km", Ts[40], d.assign(sand=S[40].sand, clay=S[40].clay))):
    r = F.estimate(dd, y, [t]); w = F.demean(np.asarray(t, float), fe.to_numpy()); iq = pd.Series(np.asarray(t)).groupby(fe.to_numpy()).agg(lambda v: v.quantile(.75) - v.quantile(.25)).median()
    rg = pd.Series(np.asarray(t)).groupby(fe.to_numpy()).agg(lambda v: v.max() - v.min()).median()
    info("S", f"within-block SD of T, {lab}", w.std()); info("S", f"median within-block range of T, {lab}", rg)
    add("S", f"contrast per within-block SD x 2, {lab}", r, scale=2 * w.std()); add("S", f"contrast per median within-block IQR ({iq:.2f}), {lab}", r, scale=iq)
# benchmark
bm = pd.read_csv(PROC / "benchmark_contrast.csv").iloc[0]; lb = np.log(bm.benchmark); sb = (np.log(bm.bench_hi) - np.log(bm.bench_lo)) / 3.92
from scipy.stats import norm
for g in ("all", "VPD low", "VPD mid", "VPD high", "outside box"):
    k = G[g]; r = F.estimate(d[k], y[k], [T[k]], return_draws=True); dif = 2 * r["est"][0] - lb; se = np.hypot(2 * r["draws"][:, 0].std(ddof=1), sb)
    R.append({"section": "B", "quantity": f"SMAP / benchmark, {g}", "kind": "ratio", "est": np.exp(dif), "ci_lo": np.exp(dif - 1.96 * se), "ci_hi": np.exp(dif + 1.96 * se), "cells": int(k.sum()), "note": f"z {dif/se:.2f}, p {2*(1-norm.cdf(abs(dif/se))):.4f}"}); print(R[-1], flush=True)
pd.DataFrame(R).to_csv(PROC / "modification.csv", index=False, float_format="%.5f")
