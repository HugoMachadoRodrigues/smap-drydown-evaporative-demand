"""HYDRUS-1D post-change checks from the saved 06:00 series of 36 (pre-submission revision, second round).

Reads the daily 0-5 cm theta of every run (data: hydrus_rev_daily_theta05.npz, days 30-130; the first 90 values are
days 30-119 before the event, the rest days 0-10 after it) and computes fixed-pair post-event rates with theta_w from
the pre-event series of the run (1st percentile - 0.005), so that no pair selection depends on the cover after the
change: k(0-1) and k(1-2). Ratios to the grassland run of the same draw, soil and season; medians and 5th-95th
percentiles over draws 1-99, by scenario, history and soil; also the Table 5 summary of k_post, k_post03 and k_wet_all.

Outputs: data/processed/hydrus_rev_fixedpairs.csv, hydrus_rev_table5.csv
Run:     python analysis/36b_hydrus_postchange.py
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
spec = importlib.util.spec_from_file_location("m31", HERE / "31_hydrus.py")
m31 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m31)
PROC, DATA = m31.PROC, m31.DATA
NPRE = 90


def fixed_pairs() -> pd.DataFrame:
    z = np.load(PROC / "hydrus_rev_daily_theta05.npz")
    rows = []
    for key in z.files:
        th = z[key].astype(float); pre, tp = th[:NPRE], th[NPRE:]
        thw = np.percentile(pre, 1) - 0.005
        k = lambda a: (tp[a] - tp[a + 1]) / max((tp[a] + tp[a + 1]) / 2 - thw, 0.005)
        p = key.split("_")
        rows.append({"draw": int(p[0][1:]), "soil": p[1], "season": p[2], "scn": p[3],
                     "hist": {"r": "realistic", "c": "controlled"}[p[4]], "k01_pre": k(0), "k12_pre": k(1)})
    d = pd.DataFrame(rows); key = ["draw", "soil", "season"]
    g = d[d.scn == "G"].set_index(key)
    out = []
    for (scn, hist, soil), x in d[(d.scn != "G") & (d.draw > 0)].groupby(["scn", "hist", "soil"]):
        x = x.set_index(key); gg = g.reindex(x.index)
        for m in ("k01_pre", "k12_pre"):
            lr = np.log(x[m] / gg[m]).dropna()
            out.append({"scn": scn, "hist": hist, "soil": soil, "metric": m, "median": float(np.exp(lr.median())),
                        "p05": float(np.exp(lr.quantile(.05))), "p95": float(np.exp(lr.quantile(.95))), "n": len(lr)})
    return pd.DataFrame(out)


def table5() -> pd.DataFrame:
    s = pd.read_csv(PROC / "hydrus_rev_summary.csv")
    rows = []
    for (season, scn, hist, metric), x in s[s.metric.isin(["k_post", "k_post03", "k_wet_all", "L_01"])].groupby(
            ["season", "scn", "hist", "metric"]):
        rows.append({"season": season, "scn": scn, "hist": hist, "metric": metric,
                     "median_min": x["median"].min(), "median_max": x["median"].max(),
                     "p05_min": x.p05.min(), "p95_max": x.p95.max()})
    return pd.DataFrame(rows)


def main() -> None:
    f = fixed_pairs(); f.to_csv(PROC / "hydrus_rev_fixedpairs.csv", index=False, float_format="%.6f")
    t = table5(); t.to_csv(PROC / "hydrus_rev_table5.csv", index=False, float_format="%.6f")
    with pd.option_context("display.width", 200, "display.max_rows", 300):
        print(f.pivot_table(index=["scn", "hist", "metric"], columns="soil", values="median").round(3).to_string())
        print(t.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
