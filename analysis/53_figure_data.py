"""Data of the block-by-block figure: the cropland-grassland contrast of each 1-degree block.

Same model as the main estimate (Section 3.3): ln k and T are demeaned by block and the pooled covariate terms are
removed (Frisch-Waugh); the slope of the residuals within each block is its contrast, exp(2 b_block). The information
(sum of squares of residual T) is the weight that makes the blocks average to the main estimate. The tercile summaries resample 2-degree blocks.
Run: python analysis/53_figure_data.py
"""
from pathlib import Path
import sys
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent)); from fe_common import demean, design, fe_codes
P = Path(__file__).parents[1] / "data" / "processed"
d = pd.read_csv(P / "fig_cells_setting.csv").merge(pd.read_csv(P / "cell_covariates_conus.csv").drop(columns=["lat", "lon", "vpdmax"]), on="cell")
g = fe_codes(d.lat, d.lon); X = design(d, [d["T"].to_numpy()]); y = np.log(d.k_wet_all.to_numpy()); Xd, yd = demean(X, g), demean(y, g)
b = np.linalg.lstsq(Xd, yd, rcond=None)[0]; print("pooled ratio", np.exp(2 * b[0]).round(4))
C = Xd[:, 1:]; rt = Xd[:, 0] - C @ np.linalg.lstsq(C, Xd[:, 0], rcond=None)[0]; ry = yd - C @ np.linalg.lstsq(C, yd, rcond=None)[0]
d["g"], d["rt"], d["ry"] = g, rt, ry; o = []
for k, u in d.groupby("g"):
    w = (u.rt ** 2).sum(); o.append(dict(lat1=np.floor(u.lat.mean()), lon1=np.floor(u.lon.mean()), cells=len(u), vpdmax=u.vpdmax.mean(), info=w, ratio=np.exp(2 * (u.rt * u.ry).sum() / w)))
o = pd.DataFrame(o); print("weighted mean of blocks", np.exp(np.average(np.log(o.ratio), weights=o["info"])).round(4), len(o))
q1, q2 = d.groupby("ter").vpdmax.max()[["low", "mid"]]; print("cuts", q1, q2); o["ter"] = np.select([o.vpdmax <= q1, o.vpdmax <= q2], ["low", "mid"], "high")
o["b2"] = fe_codes(o.lat1, o.lon1, 2.0); rng = np.random.default_rng(20261113); r = []
for t, u in o.groupby("ter"):
    S = u.assign(p=u.ratio > 1).groupby("b2").agg(s=("p", "sum"), n=("p", "size")).to_numpy(float); i = rng.integers(0, len(S), (4000, len(S))); v = S[i, 0].sum(1) / S[i, 1].sum(1)
    r.append(dict(ter=t, blocks=len(u), share_faster=(u.ratio > 1).mean(), lo=np.percentile(v, 2.5), hi=np.percentile(v, 97.5), ratio=np.exp(np.average(np.log(u.ratio), weights=u["info"]))))
print(pd.DataFrame(r).round(3)); o.drop(columns="b2").to_csv(P / "fig_block_ratio.csv", index=False); pd.DataFrame(r).to_csv(P / "fig_block_summary.csv", index=False)
from scipy.stats import spearmanr; print(spearmanr(o.vpdmax, o.ratio))
