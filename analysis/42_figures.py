"""Earlier figures of the manuscript, replaced by 50_figures.py, which still uses the Fig. 1 helpers of this script.

Each figure carries one message, stated in its panels with arrows and text boxes so that it reads without the
caption. Data: processed outputs of 18-32 and 41 (trajectories), SMAP cube for the method example.

Fig 1  Design: where the comparison is made (map), how (one 1 degree block), and what is measured (one real drydown).
Fig 2  Main result: cropland dries faster after rain while its soil is bare; the effect sits in the first days.
Fig 3  It is not an artefact: retrieval-free sources, estimators, choices, placebo distribution, dose-response.
Fig 4  It follows each crop's bare season, and evaporative demand.
Fig 5  An independent thermal signal: the cropland surface re-warms faster after rain (MODIS LST).
Fig 6  Physics (HYDRUS-1D): exposure, not tillage hydraulics, speeds surface drying; residue reverses it.
Fig S1 Causal-forest map (descriptive); Fig S2 NEON Konza evaporative fraction after rain.

Colours: crop #c8601e and grass #1f7fa8 (validated: CVD-safe, >= 3:1 on white); scenario palette validated with
direct labels and line styles as secondary encoding. Ratio estimates: filled marker when the 95% CI excludes 1.
Run: python analysis/42_figures.py [fig numbers]
"""

from __future__ import annotations

import importlib.util
import json
import os
import sys
from pathlib import Path

import geopandas as gpd
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import ConnectionPatch, FancyBboxPatch, Rectangle, Polygon, FancyArrowPatch

HERE = Path(__file__).parent
ROOT = HERE.parent
PROC = ROOT / "data" / "processed"
FIG = ROOT / "figures"
DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
MM = 1 / 25.4

CROP, GRASS = "#c8601e", "#1f7fa8"
NOTILL, BARE, HYD = "#2e9d5b", "#e3a33a", "#8a8985"
INK, INK2, INK3, GRID, PAPER = "#1d1d1b", "#55544f", "#8a8985", "#e9e8e3", "#f6f5f1"
SHARE = LinearSegmentedColormap.from_list("share", ["#0d4a6b", GRASS, "#9cc7dd", "#f1f0ec", "#ecb48f", CROP, "#6e300b"])
RATIO = LinearSegmentedColormap.from_list("ratio", ["#0d4a6b", GRASS, "#b9d6e6", "#f4f3ef", "#efc19f", CROP, "#6e300b"])

mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7,
    "axes.labelsize": 7, "axes.titlesize": 7.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5,
    "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 400,
    "pdf.fonttype": 42, "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.titlepad": 4,
    "mathtext.default": "regular",
})
BOX = dict(boxstyle="round,pad=0.35,rounding_size=0.15", fc=PAPER, ec="none")
ARW = dict(arrowstyle="-|>", color=INK, lw=0.7, shrinkA=2, shrinkB=2, mutation_scale=6)


def load(n, f):
    s = importlib.util.spec_from_file_location(n, HERE / f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"{name}.{ext}", bbox_inches="tight", pad_inches=0.03)
    plt.close(fig); print("saved", name, flush=True)


def letter(ax, s, x=-0.08, y=1.0):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=9, fontweight="bold", ha="left", va="bottom")


def note(ax, x, y, s, ha="left", va="center", fs=6.3, transform=None, **kw):
    return ax.text(x, y, s, ha=ha, va=va, fontsize=fs, color=INK, bbox=BOX, transform=transform or ax.transData, zorder=10,
                   linespacing=1.25, **kw)


def arrow(ax, xy_from, xy_to, transform=None, **kw):
    a = dict(ARW); a.update(kw)
    ax.annotate("", xy=xy_to, xytext=xy_from, xycoords=transform or "data", textcoords=transform or "data",
                arrowprops=a, zorder=11)


def ratio_marks(ax, x, est, lo, hi, color=INK, horizontal=False, ms=3.8, lw=1.0, z=3):
    sig = (lo > 1) | (hi < 1)
    for xi, e, l_, h, s in zip(np.atleast_1d(x), np.atleast_1d(est), np.atleast_1d(lo), np.atleast_1d(hi), np.atleast_1d(sig)):
        if horizontal:
            ax.plot([l_, h], [xi, xi], color=color, lw=lw, solid_capstyle="round", zorder=z)
            ax.plot(e, xi, "o", ms=ms, mfc=color if s else "white", mec=color, mew=1.0, zorder=z + 1)
        else:
            ax.plot([xi, xi], [l_, h], color=color, lw=lw, solid_capstyle="round", zorder=z)
            ax.plot(xi, e, "o", ms=ms, mfc=color if s else "white", mec=color, mew=1.0, zorder=z + 1)


def one_line(ax, axis="y", v=1.0, label=None):
    (ax.axhline if axis == "y" else ax.axvline)(v, color=INK3, lw=0.7, zorder=1)


def grid(ax, axis="y"):
    ax.grid(True, axis=axis, color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)


def cells():
    d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
    d["T"] = d.f_stable_crop - d.f_stable_grass
    d["fe1"] = np.floor(d.lat) * 1000 + np.floor(d.lon)
    return d


def states():
    g = gpd.read_file(f"zip://{DATA / 'census' / 'cb_2022_us_county_500k.zip'}")
    g = g[~g.STUSPS.isin(["AK", "HI", "PR", "GU", "VI", "MP", "AS"])]
    return g.dissolve("STUSPS").to_crs(5070)


EASE_CS, EASE_X0, EASE_Y0 = 9008.055210146, -17367530.445161499, 7314540.830638712


def cell_polys(ax, d, values, cmap, norm, crs_out=5070, **kw):
    """Draw each SMAP 9 km cell on its exact EASE2 footprint (corners from row/col), projected to crs_out."""
    from matplotlib.collections import PolyCollection
    from pyproj import Transformer
    tr = Transformer.from_crs(6933, crs_out, always_xy=True)
    c, r = d.col.to_numpy(float), d.row.to_numpy(float)
    xs = EASE_X0 + np.stack([c, c + 1, c + 1, c], 1) * EASE_CS
    ys = EASE_Y0 - np.stack([r, r, r + 1, r + 1], 1) * EASE_CS
    X, Y = tr.transform(xs.ravel(), ys.ravel())
    verts = np.stack([X.reshape(-1, 4), Y.reshape(-1, 4)], -1)
    pc = PolyCollection(verts, cmap=cmap, norm=norm, linewidths=0.15, edgecolors="face", **kw)
    pc.set_array(np.asarray(values)); ax.add_collection(pc)
    return pc, verts


def halo(t, w=2.2):
    import matplotlib.patheffects as pe
    t.set_path_effects([pe.withStroke(linewidth=w, foreground="white")]); return t


# =================================================================================================== Fig 1
def pick_block(d):
    """Illustration block: the most cells with >= 10 crop- and grass-dominated cells each (not a selection on results)."""
    x = d.assign(la=np.floor(d.lat), lo=np.floor(d.lon))
    g = x.groupby(["la", "lo"]).agg(n=("T", "size"), crop=("T", lambda v: (v > 0.7).sum()), grass=("T", lambda v: (v < -0.7).sum()))
    g = g[(g.crop >= 10) & (g.grass >= 10)].sort_values("n", ascending=False)
    la, lo = g.index[0]
    return int(la), int(lo), x[(x.la == la) & (x.lo == lo)]


def example_event(b):
    """Method illustration: one crop-dominated cell of the block, the Apr/May/Sep drydown with the densest overpasses
    in days 0-6 (day 1 observed) starting high in the wet band."""
    m05 = load("m05", "05_drydowns.py")
    z = np.load(DATA / "smap_cube_conus.npz")
    idx = json.loads((DATA / "smap_dap_conus" / "grid_index.json").read_text())
    cand = b[b["T"] > 0.7]
    dates = z["dates"]; days = (dates - dates[0]).astype(int); mo = dates.astype("datetime64[M]").astype(int) % 12 + 1
    sm = z["sm_am"][:, (cand.row - idx["row0"]).to_numpy(int), (cand.col - idx["col0"]).to_numpy(int)].astype(np.float32)
    best = None
    for j, cell in enumerate(cand.index):
        s_ = sm[:, j]; ok = np.flatnonzero(np.isfinite(s_))
        thw, thp = cand.at[cell, "theta_w"], cand.at[cell, "theta_p95"]
        for e in m05.events_for(days[ok], s_[ok], None, None):
            i0 = ok[e[0]]; dd = days[ok[e]] - days[i0]
            rel0 = (s_[i0] - thw) / (thp - thw)
            if mo[i0] not in (4, 5, 9) or 1 not in dd or rel0 < 0.9:
                continue
            score = (dd <= 6).sum() + 0.5 * (dd <= 3).sum()
            if best is None or score > best[0]:
                best = (score, cell, j, i0, ok[e])
    _, cell, j, i0, ev = best
    s_ = sm[:, j]; win = np.arange(i0 - 3, i0 + 10)
    return dict(cell=cell, date=str(dates[i0]), days=days[win] - days[i0], theta=s_[win], ev=days[ev] - days[i0],
                evt=s_[ev], thw=cand.at[cell, "theta_w"], thp=cand.at[cell, "theta_p95"])


def fig1():
    d = cells(); st = states()
    lat0, lon0, b = pick_block(d)
    norm = TwoSlopeNorm(vmin=-1, vcenter=0, vmax=1)
    fig = plt.figure(figsize=(190 * MM, 124 * MM))
    # (a) map
    ax = fig.add_axes([0.0, 0.33, 0.63, 0.60])
    st.plot(ax=ax, color="#ecebe6", edgecolor="white", lw=0.6, zorder=0)
    cell_polys(ax, d, d["T"], SHARE, norm, zorder=2)
    ax.set_xlim(-2.36e6, 2.26e6); ax.set_ylim(0.26e6, 3.18e6); ax.set_aspect("equal"); ax.set_axis_off()
    fig.text(0.005, 0.975, "a", fontsize=9, fontweight="bold", va="top")
    fig.text(0.025, 0.975, f"Where: {len(d):,} SMAP 9 km cells in {d.fe1.nunique()} one-degree blocks of mixed cropland and grassland",
             fontsize=7.2, fontweight="bold", va="top")
    fig.text(0.025, 0.948, "Within-block comparisons with soil and climate covariates", fontsize=6.4, color=INK2, va="top")
    bb = gpd.GeoSeries.from_xy([lon0, lon0 + 1, lon0 + 1, lon0], [lat0, lat0, lat0 + 1, lat0 + 1], crs=4326).to_crs(5070)
    ax.add_patch(Polygon(np.c_[bb.x, bb.y], closed=True, fill=False, ec=INK, lw=1.1, zorder=5))
    towers = [("Konza", 39.105, -96.59, (60e3, -150e3), "left"), ("Sterling", 40.462, -103.03, (-60e3, -190e3), "right"),
              ("CPER", 40.816, -104.746, (-80e3, 90e3), "right")]
    for name, la, lo, (dx, dy), ha in towers:
        p_ = gpd.GeoSeries.from_xy([lo], [la], crs=4326).to_crs(5070)
        ax.plot(p_.x, p_.y, "^", ms=4.5, color=INK, mec="white", mew=0.7, zorder=7)
        halo(ax.text(p_.x[0] + dx, p_.y[0] + dy, name, fontsize=6, ha=ha, va="center", zorder=8))
    halo(ax.text(0.45e6, 0.55e6, "▲ NEON eddy-covariance towers", fontsize=6, color=INK2, ha="left"))
    # colour bar
    cax = fig.add_axes([0.05, 0.40, 0.20, 0.014])
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=SHARE), cax=cax, orientation="horizontal", ticks=[-1, 0, 1])
    cb.ax.set_xticklabels(["all grassland", "mixed", "all cropland"]); cb.outline.set_visible(False)
    cb.ax.tick_params(length=0, pad=2, labelsize=6)
    cax.set_title("Cropland − grassland share of the cell\n(stable classes, CDL 2015–2021; shares of the whole cell)", fontsize=6.2, pad=3, fontweight="normal")
    # (b) zoom on the native EASE2 grid (cells are squares there)
    from pyproj import Transformer
    bx = fig.add_axes([0.665, 0.40, 0.31, 0.50])
    cell_polys(bx, b, b["T"], SHARE, norm, crs_out=6933, zorder=2)
    te = Transformer.from_crs(4326, 6933, always_xy=True)
    ex_ = [EASE_X0 + b.col.min() * EASE_CS, EASE_X0 + (b.col.max() + 1) * EASE_CS]
    ey_ = [EASE_Y0 - (b.row.max() + 1) * EASE_CS, EASE_Y0 - b.row.min() * EASE_CS]
    bx.add_patch(Rectangle((ex_[0], ey_[0]), ex_[1] - ex_[0], ey_[1] - ey_[0], fill=False, ec=INK, lw=1.1, zorder=5))
    bx.set_xlim(ex_[0] - 5e3, ex_[1] + 5e3); bx.set_ylim(ey_[0] - 5e3, ey_[1] + 5e3)
    bx.set_aspect("equal"); bx.set_xticks([]); bx.set_yticks([])
    [s_.set_visible(False) for s_ in bx.spines.values()]
    fig.text(0.645, 0.975, "b", fontsize=9, fontweight="bold", va="top")
    fig.text(0.665, 0.975, f"One block, {lat0}–{lat0 + 1}°N {-lon0 - 1}–{-lon0}°W", fontsize=7.2, fontweight="bold", va="top")
    fig.text(0.665, 0.948, f"{len(b)} cells, cropland and grassland side by side", fontsize=6.4, color=INK2, va="top")
    for yA, yB in ((bb.y.max(), 1.0), (bb.y.min(), 0.0)):
        fig.add_artist(ConnectionPatch(xyA=(bb.x.max(), yA), coordsA=ax.transData, xyB=(0.0, yB), coordsB=bx.transAxes,
                                       color=INK3, lw=0.5, ls=(0, (2, 2))))
    ev = example_event(b)
    r_ = b.loc[ev["cell"]]
    x0_ = EASE_X0 + r_.col * EASE_CS; y1_ = EASE_Y0 - r_.row * EASE_CS
    bx.add_patch(Rectangle((x0_, y1_ - EASE_CS), EASE_CS, EASE_CS, fill=False, ec=INK, lw=1.7, zorder=6))
    halo(bx.annotate("cell in c", xy=(x0_ + EASE_CS, y1_ - EASE_CS / 2), xytext=(x0_ + 3.2 * EASE_CS, y1_ + 0.8 * EASE_CS),
                     fontsize=6, arrowprops=dict(arrowstyle="-", lw=0.6, color=INK), zorder=7))
    bx.text(0.0, -0.035, "9 km SMAP cells (EASE-Grid 2.0)", transform=bx.transAxes, fontsize=5.8, color=INK2, va="top")
    # (c) the measurement on one real drydown
    cx = fig.add_axes([0.075, 0.075, 0.55, 0.20])
    thw, thp = ev["thw"], ev["thp"]
    wet = thw + 0.7 * (thp - thw)
    cx.axhspan(wet, thp + 0.08, color=CROP, alpha=0.07, lw=0, zorder=0)
    cx.axhline(thw, color=INK2, lw=0.7, ls=(0, (1, 1.5)))
    cx.text(-3.3, thw + 0.004, "θ$_w$, the cell's dry floor", fontsize=5.9, color=INK2, va="bottom")
    cx.text(-3.3, wet + 0.004, "wet stage: upper 30% of the cell's range", fontsize=5.9, color=INK2, va="bottom")
    ok = np.isfinite(ev["theta"])
    cx.plot(ev["days"][ok], ev["theta"][ok], "o", color=INK3, ms=3.2, mec="white", mew=0.4, zorder=2)
    cx.plot(ev["ev"], ev["evt"], "-o", color=CROP, ms=4, mec="white", mew=0.5, lw=1.0, zorder=3)
    for k_, (ta, tb, a_, b_) in enumerate(zip(ev["ev"][:-1], ev["ev"][1:], ev["evt"][:-1], ev["evt"][1:])):
        if (a_ + b_) / 2 <= wet or ta > 5:
            continue
        kk = (a_ - b_) / (tb - ta) / ((a_ + b_) / 2 - thw)
        cx.annotate(f"k = {kk:.2f}" + (" (early)" if ta <= 1 else ""), xy=((ta + tb) / 2, (a_ + b_) / 2),
                    xytext=((ta + tb) / 2 + 0.3, (a_ + b_) / 2 + 0.03), fontsize=5.9, arrowprops=dict(arrowstyle="-", lw=0.5, color=INK2))
    cx.axvline(-0.5, color=INK3, lw=0.6, ls=(0, (2, 2)))
    cx.text(-0.6, 0.97, "rain", transform=cx.get_xaxis_transform(), ha="right", va="top", fontsize=6, color=INK2)
    cx.set_xlim(-3.4, 9.5); cx.set_xticks(range(-3, 10)); cx.set_ylim(thw - 0.02, max(np.nanmax(ev["theta"]), thp) + 0.05)
    cx.set_xlabel(f"Days since the first SMAP morning overpass after rain (crop cell of b, {ev['date']})")
    cx.set_ylabel("SMAP soil moisture\n(m$^3$ m$^{-3}$)"); grid(cx)
    fig.text(0.005, 0.30, "c", fontsize=9, fontweight="bold", va="top")
    fig.text(0.025, 0.30, "What: the loss rate k of each pair of overpasses during the wet stage of a drydown", fontsize=7.2,
             fontweight="bold", va="top")
    bx2 = fig.add_axes([0.70, 0.06, 0.29, 0.25]); bx2.axis("off")
    bx2.add_patch(FancyBboxPatch((0, 0), 1, 1, boxstyle="round,pad=0,rounding_size=0.04", fc=PAPER, ec="none",
                                 transform=bx2.transAxes))
    bx2.text(0.05, 0.92, "Loss rate per unit of water above the floor", fontsize=6.6, fontweight="bold", va="top")
    bx2.text(0.05, 0.74, r"$k = \dfrac{(\theta_a-\theta_b)\,/\,(t_b-t_a)}{\bar{\theta}-\theta_w}$   (d$^{-1}$)",
             fontsize=8, va="top")
    bx2.text(0.05, 0.42, "• a, b: consecutive overpasses of a drydown\n• per cell: median k of all wet-stage pairs\n"
             "  (early: the pair starting on day 0–1)\n• effect: ln k of crop vs grass cells of the\n  same block (fixed effects, covariates)",
             fontsize=6, va="top", linespacing=1.3)
    save(fig, "fig1_design")


# =================================================================================================== Fig 2
def fig2():
    w = pd.read_csv(PROC / "why_faster.csv"); w = w[(w.subset == "CONUS") & (w.controls == "-")].set_index("outcome")
    sd = pd.read_csv(PROC / "stage_demand.csv").set_index(["outcome", "term"])
    fe = pd.read_csv(PROC / "local_fe_contrast.csv"); fe = fe[fe.region == "CONUS"].set_index("outcome")
    im = pd.read_csv(PROC / "inference_mediation.csv"); pl = pd.read_csv(PROC / "fig_placebo_draws.csv")
    fig = plt.figure(figsize=(190 * MM, 96 * MM))
    a = fig.add_axes([0.20, 0.13, 0.36, 0.70])
    rows = [("All wet-stage drydown pairs", fe.loc["k_wet_all", ["ratio_all_crop_vs_all_grass", "ci_lo", "ci_hi"]], True),
            ("First pair after rain (days 0–1)", sd.loc[("k_wet_early", "crop"), ["est", "ci_lo", "ci_hi"]], False),
            ("Later pairs (day ≥ 2)", sd.loc[("k_wet_late", "crop"), ["est", "ci_lo", "ci_hi"]], False),
            ("Raw loss, m$^3$ m$^{-3}$ d$^{-1}$ (no scaling)", w.loc["L_wet_all", ["est", "ci_lo", "ci_hi"]], False),
            ("Dry stage (θ near the floor)", fe.loc["k_dry_all", ["ratio_all_crop_vs_all_grass", "ci_lo", "ci_hi"]], False)]
    a.axvspan(0.905, 1.003, color=INK3, alpha=0.13, lw=0, zorder=0)
    a.axvline(0.95, color=INK2, lw=0.9, ls=(0, (4, 2)), zorder=1)
    for i, (name, v, main) in enumerate(rows):
        e, lo, hi = [float(x) for x in v.to_numpy()]
        ratio_marks(a, -i, e, lo, hi, horizontal=True, color=CROP if main else INK, ms=5.5 if main else 4.5,
                    lw=1.6 if main else 1.0)
        a.text(hi + 0.005, -i, f"{e:.3f} ({lo:.3f}–{hi:.3f})", va="center", fontsize=6, color=INK2)
    one_line(a, "x")
    a.set_yticks([-i for i in range(len(rows))]); a.set_yticklabels([r_[0] for r_ in rows])
    a.tick_params(axis="y", length=0); a.spines["left"].set_visible(False)
    a.set_xlim(0.88, 1.27); a.set_ylim(-4.6, 1.45); grid(a, "x")
    a.set_xlabel("Loss rate k, all-cropland cell / all-grassland cell")
    a.text(0.954, 1.35, "Expected from Ap\ncompaction alone:\n0.95 (0.905–1.003)", fontsize=5.9, color=INK2, va="top")
    note(a, 1.265, 1.35, "Cropland soil dries ~7% faster in\nthe first days after rain, opposite to\nthe expected slowdown; later and in\nthe dry stage the difference\nvanishes or reverses", ha="right", va="top", fs=6.0)
    fig.text(0.005, 0.975, "a", fontsize=9, fontweight="bold", va="top")
    fig.text(0.025, 0.975, "Cropland soil dries faster after rain, early in the drydown", fontsize=7.2, fontweight="bold", va="top")
    fig.text(0.025, 0.945, "Within-block contrast, 15,119 cells; filled: 95% CI (2° block bootstrap) excludes 1",
             fontsize=6.3, color=INK2, va="top")
    # (b) placebo
    b = fig.add_axes([0.70, 0.60, 0.28, 0.28])
    v = pl.ratio.to_numpy(); obs = pl.observed.iloc[0]
    b.hist(v, bins=35, color=INK3, alpha=0.55, edgecolor="white", lw=0.3)
    b.axvline(obs, color=CROP, lw=1.6)
    b.set_xlim(0.975, 1.075); b.set_yticks([]); b.spines["left"].set_visible(False)
    b.set_xlabel("k, crop / grass")
    top = b.get_ylim()[1]
    b.set_ylim(0, top * 1.45)
    note(b, 0.977, top * 1.40, f"{len(v):,} placebo maps:\ncrop shares shuffled\nwithin each block", va="top", fs=5.8)
    b.annotate(f"observed {obs:.3f}\nnone of {len(v):,}\nplacebos reach it", xy=(obs, top * 0.5), xytext=(obs - 0.006, top * 0.62),
               fontsize=5.8, ha="right", va="center", arrowprops=ARW)
    fig.text(0.665, 0.975, "b", fontsize=9, fontweight="bold", va="top")
    fig.text(0.685, 0.975, "Not chance", fontsize=7.2, fontweight="bold", va="top")
    # (c) dose-response
    c = fig.add_axes([0.70, 0.13, 0.28, 0.30])
    dose = im[im.test == "dose"]
    xs = np.array([0.1, 0.3, 0.5, 0.7, 0.9]); est = np.r_[1.0, dose.est]; lo = np.r_[1.0, dose.ci_lo]; hi = np.r_[1.0, dose.ci_hi]
    c.fill_between(xs, lo, hi, color=CROP, alpha=0.16, lw=0)
    c.plot(xs, est, "-o", color=CROP, ms=3.6, mec="white", mew=0.5, lw=1.1)
    one_line(c); grid(c)
    c.set_xticks(xs); c.set_xticklabels(["<0.2\n(ref.)", "0.2–\n0.4", "0.4–\n0.6", "0.6–\n0.8", "0.8–\n1"], fontsize=5.9)
    c.set_xlabel("Stable-cropland share of the cell"); c.set_ylabel("k relative to\n< 0.2 cropland")
    c.set_ylim(0.985, 1.09)
    fig.text(0.665, 0.50, "c", fontsize=9, fontweight="bold", va="top")
    fig.text(0.685, 0.50, "More cropland, faster drying", fontsize=7.2, fontweight="bold", va="top")
    save(fig, "fig2_main_result")


def fig3():
    rc = pd.read_csv(PROC / "retrieval_check.csv").set_index("outcome")
    rb = pd.read_csv(PROC / "local_fe_robustness.csv").set_index("variant")
    cf = pd.read_csv(PROC / "causal_forest.csv"); cf = cf[cf.outcome == "k_wet_all"].set_index("term")
    im = pd.read_csv(PROC / "inference_mediation.csv")
    groups = [
        ("Soil moisture source (same drydown rules)", [
            ("DCA retrieval (the product)", rc.loc["dca_k_wet"], INK), ("SCA-H retrieval", rc.loc["scah_k_wet"], INK),
            ("SCA-V retrieval", rc.loc["scav_k_wet"], INK), ("Brightness temperature V", rc.loc["tbv_k_wet"], CROP),
            ("Brightness temperature H", rc.loc["tbh_k_wet"], CROP)]),
        ("Estimator", [
            ("Linear fixed effects (main)", cf.loc["A linear FE (18 design)"], INK),
            ("Double ML: soil + climate", cf.loc["A DML ATE W0 soil+climate"], INK),
            ("Double ML: + terrain", cf.loc["A DML ATE W1 +terrain"], INK),
            ("Double ML: + county tillage", cf.loc["A DML ATE W2 +tillage"], INK)]),
        ("Analysis choices", [
            ("Wet band > 0.6", rb.loc["wet band rel > 0.6"], INK), ("Wet band > 0.8", rb.loc["wet band rel > 0.8"], INK),
            ("≥ 30 drydown pairs per cell", rb.loc["min pairs 30"], INK), ("0.5° blocks", rb.loc["FE blocks 0.5 deg"], INK),
            ("2° blocks", rb.loc["FE blocks 2.0 deg"], INK), ("Cells ≥ 90% crop + grass", rb.loc["crop+grass >= 0.9"], INK)]),
        ("Bootstrap block size", [
            ("1° (214 blocks)", im[im.term.str.startswith("1 deg")].iloc[0], INK),
            ("2° (87 blocks, main)", im[im.term.str.startswith("2 deg")].iloc[0], INK),
            ("4° (35 blocks)", im[im.term.str.startswith("4 deg")].iloc[0], INK)]),
    ]
    fig = plt.figure(figsize=(140 * MM, 112 * MM))
    a = fig.add_axes([0.36, 0.09, 0.62, 0.80])
    y, ticks, labels = 0.0, [], []
    for gi, (g, rows) in enumerate(groups):
        top = y + 0.75
        a.text(-0.56, y + 0.35, g, transform=a.get_yaxis_transform(), fontsize=6.6, fontweight="bold", va="center")
        for name, r, col in rows:
            e = float(r.get("est", r.get("ratio"))); lo, hi = float(r.ci_lo), float(r.ci_hi)
            ratio_marks(a, y - 0.6, e, lo, hi, horizontal=True, color=col, ms=4.2)
            ticks.append(y - 0.6); labels.append(name); y -= 1
        if gi % 2 == 0:
            a.axhspan(y - 0.15, top, color=PAPER, zorder=0, lw=0)
        y -= 0.9
    a.set_yticks(ticks); a.set_yticklabels(labels, fontsize=6.3)
    a.tick_params(axis="y", length=0); a.spines["left"].set_visible(False)
    one_line(a, "x"); a.set_xlim(0.95, 1.25); a.set_ylim(y + 0.5, 0.95); grid(a, "x")
    a.set_xlabel("Wet-stage loss rate k, crop / grass")
    note(a, 1.248, -6.3, "No retrieval at all:\nlarger contrast.\nThe retrieval damps\nit, not creates it", ha="right", va="center", fs=5.9)
    fig.text(0.005, 0.975, "The contrast does not depend on the retrieval, the estimator or the analysis choices",
             fontsize=7.2, fontweight="bold", va="top")
    save(fig, "fig3_checks")


# =================================================================================================== Fig 4
def fig4():
    ct = pd.read_csv(PROC / "crop_type_phase.csv")
    cf = pd.read_csv(PROC / "causal_forest.csv"); cf = cf[cf.outcome == "k_wet_all"].set_index("term")
    types = [("winter", "Winter grains"), ("summer", "Summer row crops"), ("spring", "Spring grains"),
             ("fallow", "Summer fallow"), ("alfalfa", "Alfalfa (perennial)")]
    months = list(range(4, 11)); ml = ["Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct"]
    M = np.full((len(types), 7), np.nan); S = np.zeros_like(M, bool)
    for i, (t, _) in enumerate(types):
        for j, m in enumerate(months):
            r = ct[(ct.outcome == f"k_wet_m{m:02d}") & (ct.type == t)]
            M[i, j] = r.ratio.iloc[0]; S[i, j] = (r.ci_lo.iloc[0] > 1) | (r.ci_hi.iloc[0] < 1)
    fig = plt.figure(figsize=(190 * MM, 100 * MM))
    a = fig.add_axes([0.13, 0.17, 0.47, 0.66])
    norm = TwoSlopeNorm(vmin=0.5, vcenter=1.0, vmax=1.6)
    im_ = a.imshow(M, cmap=RATIO, norm=norm, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            dark = M[i, j] > 1.38 or M[i, j] < 0.68
            a.text(j, i, f"{M[i, j]:.2f}" + ("*" if S[i, j] else ""), ha="center", va="center", fontsize=6.3,
                   color="white" if dark else INK, fontweight="bold" if S[i, j] else "normal")
    bare = {"winter": [(3.5, 6.5)], "summer": [(-0.5, 1.5), (5.5, 6.5)], "spring": [(4.5, 6.5)], "fallow": [], "alfalfa": []}
    for i, (t, _) in enumerate(types):
        for x0, x1 in bare[t]:
            a.add_patch(Rectangle((x0 + 0.04, i - 0.46), x1 - x0 - 0.08, 0.92, fill=False, ec=INK, lw=1.1, ls=(0, (2.5, 1.5))))
    a.set_xticks(range(7)); a.set_xticklabels(ml); a.set_yticks(range(len(types))); a.set_yticklabels([t for _, t in types])
    a.tick_params(length=0); [s_.set_visible(False) for s_ in a.spines.values()]
    cax = fig.add_axes([0.20, 0.06, 0.33, 0.022])
    cb = fig.colorbar(im_, cax=cax, orientation="horizontal", ticks=[0.5, 0.7, 1.0, 1.3, 1.6])
    cb.outline.set_visible(False); cb.ax.tick_params(length=0, labelsize=6)
    cax.text(-0.03, 0.5, "dries slower", transform=cax.transAxes, ha="right", va="center", fontsize=6, color=INK2)
    cax.text(1.03, 0.5, "dries faster than grassland", transform=cax.transAxes, ha="left", va="center", fontsize=6, color=INK2)
    fig.text(0.005, 0.975, "a", fontsize=9, fontweight="bold", va="top")
    fig.text(0.025, 0.975, "Cropland dries fastest after the winter-grain harvest; slower under summer canopy and permanent cover",
             fontsize=7.2, fontweight="bold", va="top")
    fig.text(0.025, 0.945, "k of an all-type cell / k of an all-grass cell, same block; * 95% CI excludes 1; "
             "dashed: months of bare soil or stubble for that crop (Great Plains calendar)", fontsize=6.2, color=INK2, va="top")
    n = fig.add_axes([0.615, 0.17, 0.17, 0.66]); n.axis("off")
    txt = [(0.98, "Winter grains", "harvested in June: stubble or\ntilled soil Aug–Oct, the fastest\ndrying (1.33* in Sep)"),
           (0.66, "Summer row crops", "seedbed in Apr–May (1.11);\nclosed canopy in Jul–Aug,\nslower (0.81*, 0.88*)"),
           (0.33, "Alfalfa, fallow", "permanent cover and\nstubble-mulch fallow:\nslower all season")]
    for y_, h_, b_ in txt:
        n.text(0.02, y_, h_, fontsize=6.4, fontweight="bold", va="top", transform=n.transAxes)
        n.text(0.02, y_ - 0.065, b_, fontsize=6.0, va="top", transform=n.transAxes, linespacing=1.25)
    # (b) demand
    b = fig.add_axes([0.86, 0.20, 0.125, 0.60])
    for vi, (v, vl) in enumerate([("vpdmax", "VPD"), ("tmean", "Temp.")]):
        xs = vi * 3.8 + np.arange(3)
        r = np.array([cf.loc[f"B {v} tercile {k + 1}", ["est", "ci_lo", "ci_hi"]].to_numpy(float) for k in range(3)])
        b.plot(xs, r[:, 0], color=CROP, lw=0.6, alpha=0.6)
        ratio_marks(b, xs, r[:, 0], r[:, 1], r[:, 2], color=CROP, ms=4)
        b.text(xs[1], -0.13, vl, ha="center", fontsize=6.3, va="top", transform=b.get_xaxis_transform())
    one_line(b); grid(b)
    b.set_xticks([0, 1, 2, 3.8, 4.8, 5.8]); b.set_xticklabels(["L", "M", "H"] * 2, fontsize=6)
    b.set_ylim(0.87, 1.32); b.set_ylabel("k, crop / grass\nwithin tercile", labelpad=2)
    w1 = cf.loc["B within-region vpdmax top/bottom tercile"]
    fig.text(0.80, 0.975, "b", fontsize=9, fontweight="bold", va="top")
    fig.text(0.82, 0.975, "Larger where\nevaporative demand\nis high", fontsize=7.2, fontweight="bold", va="top")
    fig.text(0.82, 0.86, f"high / low VPD within\na region: {w1.est:.2f} ({w1.ci_lo:.2f}–{w1.ci_hi:.2f})", ha="left", va="top",
             fontsize=6, color=INK2)
    save(fig, "fig4_crop_calendar")


# =================================================================================================== Fig 5
def fig5():
    t = pd.read_csv(PROC / "fig_lst_trajectory.csv")
    lc = pd.read_csv(PROC / "lst_contrast.csv").set_index("outcome")
    seas = [("spring", "April–May (soil of most cropland bare)"), ("summer", "June–August (crop canopy)"),
            ("autumn", "September–October (after harvest)")]
    fig, axs = plt.subplots(1, 3, figsize=(190 * MM, 74 * MM), sharey=True, gridspec_kw={"wspace": 0.07})
    fig.subplots_adjust(top=0.80, bottom=0.17, left=0.08, right=0.99)
    for k, (ax, (s, sl)) in enumerate(zip(axs, seas)):
        for kind, col, ls, lab in (("rain", CROP, "-", "after rain"), ("placebo", INK3, (0, (3, 2)), "dry spell (placebo)")):
            x = t[(t.kind == kind) & (t.season == s)].sort_values("day")
            xs = np.r_[0, x.day]; e = np.r_[0, x.est]; lo = np.r_[0, x.ci_lo]; hi = np.r_[0, x.ci_hi]
            ax.fill_between(xs, lo, hi, color=col, alpha=0.18 if kind == "rain" else 0.12, lw=0)
            ax.plot(xs, e, ls=ls, color=col, lw=1.4, marker="o" if kind == "rain" else None, ms=3, mec="white", mew=0.5)
            if k == 0 and kind == "rain":
                ax.text(xs[-1] + 0.12, e[-1] + 0.25, lab, fontsize=6.1, va="center")
            if k == 0 and kind == "placebo":
                ax.text(2.0, -0.45, lab, fontsize=6.1, va="center", color=INK)
        ax.axhline(0, color=INK3, lw=0.6)
        ax.set_xlim(0, 6.6 if k == 0 else 5.3); ax.set_xticks(range(6))
        ax.set_title(f"{'abc'[k]}   {sl}", fontsize=6.9, fontweight="bold")
        ex = lc.loc[f"lst_excess3_{s}"]
        n = int(t[(t.kind == "rain") & (t.season == s)].cells.median())
        note(ax, 0.04, 0.96, f"slope after rain − placebo:\n{ex.est:+.2f} K d$^{{-1}}$ ({ex.ci_lo:+.2f} to {ex.ci_hi:+.2f})\n~{n:,} cells per day",
             transform=ax.transAxes, va="top", fs=5.9)
        grid(ax)
    axs[0].set_ylabel("Surface warming since day 0,\ncropland cell − grassland cell (K)")
    axs[1].set_xlabel("Days after the first SMAP overpass following rain (MODIS Aqua land surface temperature, 13:30)")
    note(axs[1], 0.96, 0.62, "Under a closed canopy the\ntwo surfaces re-warm alike", transform=axs[1].transAxes, ha="right", fs=6)
    note(axs[2], 0.96, 0.62, "Stubble and tilled soil after\nharvest: the crop surface\nwarms back faster", transform=axs[2].transAxes, ha="right", fs=6)
    fig.text(0.005, 0.975, "An independent thermal signal: as its wet surface dries, cropland warms back faster than grassland",
             fontsize=7.2, fontweight="bold", va="top")
    fig.text(0.005, 0.925, "Same blocks, Daymet-confirmed rain, 2015–2020; relative LST = cell − block mean of the day; "
             "placebo: windows inside dry spells", fontsize=6.3, color=INK2, va="top")
    save(fig, "fig5_thermal")


# =================================================================================================== Fig 6
def column(ax, x0, w, kind):
    """Schematic soil column: layers, cover, roots."""
    soil_top, base = 0.0, -1.0
    ax.add_patch(Rectangle((x0, base), w, soil_top - base, fc="#d9c6a8", ec="none", zorder=1))
    if kind in ("CT", "H"):
        ax.add_patch(Rectangle((x0, -0.30), w, 0.30, fc="#c9a97c", ec="none", zorder=2))
        ax.add_patch(Rectangle((x0, -0.42), w, 0.12, fc="#9c7a52", ec="none", zorder=2))
        ax.text(x0 + w - 0.03, -0.15, "tilled Ap", ha="right", va="center", fontsize=5.4, color=INK)
        ax.text(x0 + w - 0.03, -0.36, "pan", ha="right", va="center", fontsize=5.4, color="white")
    rng = np.random.default_rng(3)
    if kind in ("G", "H"):  # grass, litter, roots
        for xi in np.linspace(x0 + 0.05, x0 + w - 0.05, 14):
            h = rng.uniform(0.18, 0.3)
            ax.plot([xi, xi + rng.uniform(-0.03, 0.03)], [0, h], color="#3f7d3a", lw=0.9, zorder=3)
            ax.plot([xi, xi + rng.uniform(-0.04, 0.04)], [0, -rng.uniform(0.25, 0.6)], color="#7a5c3a", lw=0.4, zorder=2)
        ax.add_patch(Rectangle((x0, 0), w, 0.03, fc="#a68a4a", ec="none", zorder=3))
    if kind == "NT":
        for xi in np.linspace(x0 + 0.04, x0 + w - 0.06, 9):
            ax.plot([xi, xi + 0.07], [0.015, 0.03], color="#a68a4a", lw=1.6, zorder=3, solid_capstyle="round")
    ax.plot([x0, x0 + w], [0, 0], color=INK, lw=0.6, zorder=4)
    ax.add_patch(Rectangle((x0 - 0.04, -0.05), 0.025, 0.05, fc=INK, ec="none", zorder=5))


def fig6():
    h = pd.read_csv(PROC / "fig_hydrus_central.csv"); ts = h[h.t.notna()].copy()
    r = pd.read_csv(PROC / "hydrus_ratios.csv"); r = r[r.season == "spring"]
    col = {"G": GRASS, "CT": CROP, "B": BARE, "H": HYD, "NT": NOTILL}
    names = {"G": "Grassland", "CT": "Tillage + bare soil", "B": "Bare soil only", "H": "Tilled Ap + pan only",
             "NT": "No-till + residue"}
    order = ["G", "CT", "B", "H", "NT"]
    fig = plt.figure(figsize=(190 * MM, 138 * MM))
    fig.text(0.005, 0.985, "a", fontsize=9, fontweight="bold", va="top")
    fig.text(0.025, 0.985, "HYDRUS-1D: what each surface does with 25 mm of spring rain (silt loam, central parameters)",
             fontsize=7.2, fontweight="bold", va="top")
    fig.text(0.025, 0.958, "Arrows: evaporation E (orange) and transpiration T (green) over days 0–3, mm; boxes: water lost "
             "from the top 5 cm on day 0–1", fontsize=6.3, color=INK2, va="top")
    a = fig.add_axes([0.02, 0.56, 0.96, 0.36])
    a.set_xlim(0, 10); a.set_ylim(-1.25, 1.25); a.axis("off")
    d3 = ts[np.isclose(ts.t, 3.25)].set_index("scn")
    for i, s in enumerate(order):
        x0 = 0.2 + i * 1.98; w = 1.55
        column(a, x0, w, s)
        a.text(x0 + w / 2, 1.22, names[s], ha="center", va="top", fontsize=6.6, fontweight="bold")
        E, T = d3.at[s, "E"] * 10, d3.at[s, "T"] * 10
        for xx, val, cc, base, lab in ((x0 + 0.38, E, CROP, 0.06, "E"), (x0 + 1.12, T, NOTILL, 0.33 if s in ("G", "H") else 0.06, "T")):
            ln = 0.05 + 0.06 * val
            a.add_patch(FancyArrowPatch((xx, base), (xx, base + ln), arrowstyle="-|>", mutation_scale=6 + val,
                                        lw=0.5 + 0.3 * val, color=cc, zorder=6))
            a.text(xx, base + ln + 0.03, f"{lab} {val:.1f}", ha="center", va="bottom", fontsize=6)
        x = ts[ts.scn == s].set_index(ts[ts.scn == s].t.round(3))
        loss = (x.at[0.25, "theta_0_5"] - x.at[1.25, "theta_0_5"]) * 50  # mm in 0-5 cm (5 cm x vol fraction x 10)
        a.text(x0 + w / 2, -1.2, f"top 5 cm, day 0→1:\n−{loss:.1f} mm", ha="center", va="bottom", fontsize=6,
               bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=col[s], lw=1.1))
    # (b) cumulative loss from the top 5 cm since day 0: two phases
    b = fig.add_axes([0.075, 0.075, 0.42, 0.38])
    styles = {"G": "-", "CT": "-", "B": (0, (1, 1.2)), "H": (0, (4, 1.5)), "NT": (0, (2.5, 1, 0.8, 1))}
    for s in ["G", "CT", "NT"]:
        x = ts[(ts.scn == s) & (ts.t >= 0.25)].sort_values("t")
        yv = (x.theta_0_5.iloc[0] - x.theta_0_5) * 50
        b.plot(x.t - 0.25, yv, ls=styles[s], color=col[s], lw=1.6)
        b.text(x.t.iloc[-1] - 0.25 + 0.12, yv.iloc[-1] + {"G": 0.0, "CT": 0.25, "NT": -0.35}[s], names[s], fontsize=6.2, va="center")
    b.axvspan(0, 1, color=CROP, alpha=0.08, lw=0)
    b.set_xlim(0, 8.6); b.set_xticks(range(0, 7)); b.set_ylim(0, 11.8)
    b.set_xlabel("Days since the first 06:00 after the rain"); b.set_ylabel("Water lost from the top 5 cm\nsince day 0 (mm)")
    grid(b)
    note(b, 0.15, 10.9, "Days 0–1: evaporation from\nthe bare surface leads", va="top", fs=6)
    arrow(b, (0.8, 9.2), (0.75, 3.6))
    note(b, 3.0, 2.6, "Later: grass roots keep drawing\nwater from the top 5 cm and the\ngrassland catches up and overtakes\n(cf. dry stage 0.944 in Fig. 2a)", fs=6)
    fig.text(0.005, 0.50, "b", fontsize=9, fontweight="bold", va="top")
    fig.text(0.025, 0.50, "Two phases: bare soil loses more first, roots take over later", fontsize=7.2, fontweight="bold", va="top")
    # (c) Monte Carlo
    c = fig.add_axes([0.68, 0.075, 0.30, 0.38])
    soils = ["silt loam", "loam", "sandy loam"]
    for i, s in enumerate(["CT", "B", "H", "NT"]):
        for j, so in enumerate(soils):
            v = r[(r.scn == s) & (r.soil == so)].L_early_0_5.dropna().to_numpy()
            y = -i + (1 - j) * 0.24
            q = np.percentile(v, [5, 25, 50, 75, 95])
            c.plot([q[0], q[4]], [y, y], color=col[s], lw=0.8, solid_capstyle="round")
            c.add_patch(Rectangle((q[1], y - 0.08), q[3] - q[1], 0.16, fc=col[s], ec="white", lw=0.4, zorder=3))
            c.plot([q[2], q[2]], [y - 0.08, y + 0.08], color="white", lw=1.2, zorder=4)
            if i == 0:
                c.text(1.85, y, so, fontsize=5.5, va="center", color=INK2)
    one_line(c, "x"); grid(c, "x")
    c.set_yticks([0, -1, -2, -3]); c.set_yticklabels([names[s] for s in ["CT", "B", "H", "NT"]])
    c.tick_params(axis="y", length=0); c.spines["left"].set_visible(False)
    c.set_xscale("log"); c.set_xticks([0.6, 0.8, 1, 1.25, 1.6]); c.set_xticklabels(["0.6", "0.8", "1", "1.25", "1.6"])
    c.minorticks_off(); c.set_xlim(0.55, 2.3); c.set_ylim(-3.55, 0.55)
    c.set_xlabel("Water lost from the top 5 cm, day 0–1,\nratio to grassland (boxes 25–75%, lines 5–95%)")
    fig.text(0.545, 0.50, "c", fontsize=9, fontweight="bold", va="top")
    fig.text(0.565, 0.50, "Exposure, not tilled hydraulics, drives it", fontsize=7.2, fontweight="bold", va="top")
    fig.text(0.565, 0.474, "200 parameter draws per soil (Ap, pan, cover, litter, wetness, demand)", fontsize=6.2,
             color=INK2, va="top")
    save(fig, "fig6_hydrus")


# =================================================================================================== Fig S1, S2
def figS1():
    c = pd.read_csv(PROC / "cell_cate_conus.csv"); st = states()
    fig = plt.figure(figsize=(140 * MM, 92 * MM))
    ax = fig.add_axes([0, 0.08, 0.8, 0.9])
    st.plot(ax=ax, color="#eeede8", edgecolor="white", lw=0.5)
    norm = TwoSlopeNorm(vmin=0.8, vcenter=1.0, vmax=1.4)
    cell_polys(ax, c.join(cells()[['row', 'col']], on='cell'), c.k_wet_all_ratio, RATIO, norm, zorder=2)
    ax.set_xlim(-2.36e6, 2.26e6); ax.set_ylim(0.26e6, 3.18e6); ax.set_aspect("equal"); ax.set_axis_off()
    cax = fig.add_axes([0.08, 0.06, 0.4, 0.02])
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=RATIO), cax=cax, orientation="horizontal",
                      ticks=[0.8, 0.9, 1.0, 1.2, 1.4])
    cb.outline.set_visible(False); cb.set_label("Causal-forest estimate of k, crop / grass", fontsize=6.3)
    note(ax, 0.98, 0.05, "Descriptive map: heterogeneity is\nborderline (BLP loading 0.42,\n−0.00–0.79, median of 10 splits);\nstrongest in the warm Southern Plains",
         transform=ax.transAxes, ha="right", va="bottom", fs=6)
    save(fig, "figS1_cate_map")


def figS2():
    e = pd.read_csv(PROC / "fig_neon_ef.csv")
    fig, axs = plt.subplots(1, 3, figsize=(190 * MM, 70 * MM), sharey=True, gridspec_kw={"wspace": 0.07})
    fig.subplots_adjust(top=0.78, bottom=0.17, left=0.08, right=0.99)
    for k, (ax, (s, sl)) in enumerate(zip(axs, [("spring", "Apr–May"), ("summer", "Jun–Aug"), ("autumn", "Sep–Oct")])):
        for site, c_ in (("KONA", CROP), ("KONZ", GRASS)):
            x = e[(e.site == site) & (e.season == s)].sort_values("day")
            ax.fill_between(x.day, x.lo, x.hi, color=c_, alpha=0.15, lw=0)
            ax.plot(x.day, x.EF, "-o", color=c_, ms=3, mec="white", mew=0.5, lw=1.2)
        ax.set_title(f"{'abc'[k]}   {sl}", fontsize=7, fontweight="bold"); ax.set_xlim(-0.2, 5.2)
        ax.set_xticks(range(6)); grid(ax)
    legend_items = [("cropland tower (KONA)", CROP), ("tallgrass prairie tower (KONZ)", GRASS)]
    from matplotlib.lines import Line2D
    fig.legend([Line2D([], [], color=c_, marker="o", ms=3, lw=1.2) for _, c_ in legend_items], [t_ for t_, _ in legend_items],
               loc="upper right", bbox_to_anchor=(0.99, 0.905), ncol=2, frameon=False, fontsize=6.3)
    axs[0].set_ylabel("Midday evaporative fraction\nLE / (LE + H)")
    axs[1].set_xlabel("Days after a wetting (rain-screened; NEON Konza towers 5 km apart, 2017–2024)")
    note(axs[2], 0.97, 0.97, "after harvest: the crop field\nevaporates more right after\nrain, then falls toward the\nprairie (days 0–1: +0.19,\n0.02–0.27; 12 vs 8 events)",
         transform=axs[2].transAxes, ha="right", va="top", fs=5.9)
    fig.text(0.005, 0.975, "Eddy covariance at Konza: more of the energy goes to evaporation over the bare crop field just after rain",
             fontsize=7.2, fontweight="bold", va="top")
    fig.text(0.005, 0.925, "Weak, supporting evidence: one tower pair, few events per season", fontsize=6.3, color=INK2, va="top")
    save(fig, "figS2_neon")


def figS3():
    w = pd.read_csv(PROC / "why_faster.csv"); w = w[(w.subset == "CONUS") & (w.controls == "-")].set_index("outcome")
    comp = pd.read_csv(PROC / "fig_smap_composite.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(190 * MM, 70 * MM), gridspec_kw={"wspace": 0.28})
    fig.subplots_adjust(top=0.82, bottom=0.16, left=0.07, right=0.98)
    r = np.array([w.loc[f"k_wet_m{m:02d}", ["est", "ci_lo", "ci_hi"]].to_numpy(float) for m in range(4, 11)])
    a.plot(range(7), r[:, 0], color=INK, lw=0.8)
    ratio_marks(a, np.arange(7), r[:, 0], r[:, 1], r[:, 2], ms=4.5)
    one_line(a); grid(a); a.set_xticks(range(7)); a.set_xticklabels(["Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct"])
    a.set_ylabel("k, crop / grass (all crop types)"); a.set_ylim(0.86, 1.13)
    note(a, 0.02, 0.05, "Month by month the pattern follows the\ncrop calendar (above 1 in Apr–May and Sep,\nbelow in Jul–Aug), but no single month\nis significant: fewer pairs per month",
         transform=a.transAxes, va="bottom", fs=5.9)
    a.set_title("a  All cropland by month (hollow: 95% CI includes 1)", fontsize=7)
    for g_, ls in (("bare", "-"), ("canopy", (0, (3, 2)))):
        x = comp[comp.group.str.startswith(g_) & (comp.day != 4)]
        b.fill_between(x.day, x.diff_lo, x.diff_hi, color=CROP if g_ == "bare" else GRASS, alpha=0.15, lw=0)
        b.plot(x.day, x["diff"], ls=ls, marker="o", ms=3, color=CROP if g_ == "bare" else GRASS, mec="white", mew=0.5)
        b.text(6.15, x["diff"].iloc[-1], "Apr, May, Sep" if g_ == "bare" else "Jul, Aug", fontsize=6, va="center")
    b.axhline(0, color=INK3, lw=0.6); grid(b); b.set_xlim(0, 7.2)
    b.set_xlabel("Days since the first overpass after rain"); b.set_ylabel("Water above the floor relative to day 0,\ncrop-dominated − grass-dominated cells")
    b.set_title("b  Block-matched composite drydowns (89 blocks)", fontsize=7)
    note(b, 0.03, 0.05, "below 0: crop cells hold less of\ntheir day-0 water (dried faster)", transform=b.transAxes, va="bottom", fs=5.9)
    save(fig, "figS3_monthly_composite")


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3", "4", "5", "6", "S1", "S2", "S3"]
    for w_ in which:
        globals()[f"fig{w_}"]()
