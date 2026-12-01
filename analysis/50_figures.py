"""Figures 1-7 of the manuscript, drawn from the canonical estimates only (no estimate is computed here, except the
percentiles of the HYDRUS ensemble and the k of the example drydown in Fig. 1c).

Print size: 180 mm wide, Arial, text 6.5-8 pt, fonts embedded (TrueType), PDF vector + PNG 600 dpi.
Colours: cropland / faster than grassland = rust; grassland / slower = blue; maps and heat map: 'vik' (Crameri).
Filled marker: the 95% interval excludes the reference value; open marker: it includes it.

Replaces 42_figures.py and 43_figures_revision.py for the figures of the manuscript (42 still provides the cell, block
and example-drydown helpers of Fig. 1). Figs. 2-7 need only results/ copied to data/processed/ (without the cell table of
19 and 44, Fig. 2c omits the number of cells per bin); Fig. 1 needs the processed cell data and the downloads of 01, 22,
30a and 30c.

Run:  python analysis/50_figures.py [1 2 3 4 5 6 7]
"""

from __future__ import annotations

import importlib.util
import json
import os
import sys
from pathlib import Path

import geopandas as gpd
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from cmcrameri import cm as cmc
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch, Patch, Polygon, Rectangle
from pyproj import Transformer

HERE = Path(__file__).parent
ROOT = HERE.parent
PROC, FIG = ROOT / "data" / "processed", ROOT / "figures"
DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
MM = 1 / 25.4
CROP, GRASS, GREEN = "#c8551b", "#1f6f9f", "#2f8f5b"
INK, INK2, INK3, RULE, BAND = "#111111", "#4a4a4a", "#8c8c8c", "#e4e4e4", "#d9d9d9"
BM = (0.950, 0.903, 1.002)  # structural benchmark (46_benchmark.py)

RC = ({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica"], "font.size": 7.5,
    "axes.labelsize": 7.5, "axes.titlesize": 7.8, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "xtick.labelcolor": INK, "ytick.labelcolor": INK, "text.color": INK, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.6, "ytick.major.size": 2.6,
    "axes.spines.top": False, "axes.spines.right": False, "axes.titleweight": "regular", "axes.titlelocation": "left",
    "axes.titlepad": 4, "savefig.dpi": 600, "pdf.fonttype": 42, "mathtext.fontset": "custom", "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold", "mathtext.default": "it", "legend.frameon": False, "hatch.linewidth": 0.6,
})
mpl.rcParams.update(RC)
VIK = mpl.colors.LinearSegmentedColormap.from_list("vik_cut", cmc.vik(np.linspace(0.07, 0.93, 256)))


def load(name):
    s = importlib.util.spec_from_file_location(name[:2], HERE / f"{name}.py")
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"{name}.pdf"); fig.savefig(FIG / f"{name}.png")
    plt.close(fig); print("saved", name, flush=True)


def panel(fig, x, y, letter, title=""):
    """Bold panel letter and a short descriptive title, at a figure position (top left)."""
    fig.text(x, y, f"({letter})", fontsize=8.5, fontweight="bold", va="top", ha="left")
    if title:
        fig.text(x + 0.030, y - 0.0006, title, fontsize=7.8, va="top", ha="left")


def mark(ax, pos, e, lo, hi, color=INK, horizontal=True, ms=4.6, lw=1.1, ref=1.0, marker="o", z=4):
    sig = (lo > ref) or (hi < ref)
    xy = ([lo, hi], [pos, pos]) if horizontal else ([pos, pos], [lo, hi])
    ax.plot(*xy, color=color, lw=lw, solid_capstyle="butt", zorder=z)
    ax.plot(*((e, pos) if horizontal else (pos, e)), marker, ms=ms, mfc=color if sig else "white", mec=color, mew=1.1,
            zorder=z + 1)


def bench(ax, horizontal=False):
    """Structural benchmark: line and 95% band."""
    (ax.axhspan if horizontal else ax.axvspan)(BM[1], BM[2], color=BAND, alpha=0.75, lw=0, zorder=0)
    (ax.axhline if horizontal else ax.axvline)(BM[0], color=INK2, lw=0.9, ls=(0, (3.5, 2)), zorder=1)


def ref1(ax, horizontal=False, v=1.0):
    (ax.axhline if horizontal else ax.axvline)(v, color=INK2, lw=0.7, zorder=1)


def rules(ax, axis="x"):
    ax.grid(True, axis=axis, color=RULE, lw=0.5, zorder=0); ax.set_axisbelow(True)


RE = pd.concat([pd.read_csv(PROC / "revision_estimates.csv"), pd.read_csv(PROC / "grass_subclasses.csv")]).drop_duplicates("quantity").set_index("quantity")
SE = pd.read_csv(PROC / "revision_secondary.csv").drop_duplicates("quantity").set_index("quantity")
MO = pd.read_csv(PROC / "modification.csv").drop_duplicates(["section", "quantity"]).set_index(["section", "quantity"])


def q(k):
    r = RE.loc[k]; return float(r.ratio), float(r.ci_lo), float(r.ci_hi), int(r.cells)


def s(k):
    r = SE.loc[k]; return float(r.est), float(r.ci_lo), float(r.ci_hi), int(r.cells)


def m(sec, k):
    r = MO.loc[(sec, k)]; return float(r.est), float(r.ci_lo), float(r.ci_hi), int(r.cells)


def fmt(v):
    return f"{v[0]:.3f} ({v[1]:.3f}–{v[2]:.3f})"


# ================================================================================================ Fig. 1
def polys(ax, d, values, crs, cmap, norm, lw=0.1, **kw):
    """SMAP cells on their exact EASE-Grid 2.0 footprint."""
    X0, Y0, CS = -17367530.445161499, 7314540.830638712, 9008.055210146
    tr = Transformer.from_crs(6933, crs, always_xy=True)
    c, r = d.col.to_numpy(float), d.row.to_numpy(float)
    xs, ys = X0 + np.stack([c, c + 1, c + 1, c], 1) * CS, Y0 - np.stack([r, r, r + 1, r + 1], 1) * CS
    x, y = tr.transform(xs.ravel(), ys.ravel())
    pc = PolyCollection(np.stack([x.reshape(-1, 4), y.reshape(-1, 4)], -1), cmap=cmap, norm=norm, linewidths=lw,
                        edgecolors="face", **kw)
    pc.set_array(np.asarray(values)); ax.add_collection(pc); return pc


def ring(x0, x1, y0, y1, crs, n=40):
    lon = np.r_[np.linspace(x0, x1, n), np.full(n, x1), np.linspace(x1, x0, n), np.full(n, x0)]
    lat = np.r_[np.full(n, y0), np.linspace(y0, y1, n), np.full(n, y1), np.linspace(y1, y0, n)]
    return np.c_[Transformer.from_crs(4326, crs, always_xy=True).transform(lon, lat)]


def halo(t, w=2.0):
    import matplotlib.patheffects as pe
    t.set_path_effects([pe.withStroke(linewidth=w, foreground="white")]); return t


def benchmark_sites():
    """The pedons and stations that enter the structural benchmark (same selection as 46_benchmark.py)."""
    m14 = load("14_kssl_ap_contrast")
    d = m14.surface_layers()
    num = d.columns.drop(["pedon_key", "site_obsdate", "corr_taxorder", "samp_taxorder", "hzn_desgn"])
    d[num] = d[num].apply(pd.to_numeric, errors="coerce")
    eco = gpd.read_file(ROOT / "data" / "raw" / "ecoregions" / "us_eco_l3.shp")
    gp = eco[eco["NA_L1NAME"].str.upper() == "GREAT PLAINS"].to_crs(4326).union_all()
    d = d[gpd.GeoSeries(gpd.points_from_xy(d.lon, d.lat), crs=4326).within(gp).to_numpy()].copy()
    hz = d.hzn_desgn.fillna("").str.strip()
    d["ap"] = np.select([hz.str.match(r"^\d*Ap"), hz.str.match(r"^\d*A(?![a-z]*p)")], [1, 0], -1)
    d = d[d.ap >= 0].drop_duplicates("pedon_key")
    d["air"] = 1 - d.bulk_density_third_bar / 2.65 - d.water_retention_third_bar * d.bulk_density_third_bar / 100
    d = d.dropna(subset=["sand_total", "clay_total", "air"])
    st = pd.read_csv(PROC / "scan_national_stations.csv").dropna(subset=["k_wet_all", "air", "ppt", "vpdmax", "tmean", "sand", "clay"])
    return d, st, gp


def fig1():
    f42 = load("42_figures")
    d = f42.cells(); la, lo, b = f42.pick_block(d); ev = f42.example_event(b)
    ped, scan, gp = benchmark_sites(); mpl.rcParams.update(RC)  # the helper modules set their own style
    print(f"  Fig. 1: {len(d)} cells, {d.fe1.nunique()} blocks; block {la}-{la + 1}N {-lo - 1}-{-lo}W, {len(b)} cells; "
          f"{len(ped)} pedons ({int(ped.ap.sum())} Ap), {len(scan)} stations")
    f = "cb_2022_us_county_500k.zip"; z = DATA / f  # written by 22_tillage.py
    st = gpd.read_file(f"zip://{z if z.exists() else DATA / 'census' / f}")
    st = st[~st.STUSPS.isin(["AK", "HI", "PR", "GU", "VI", "MP", "AS"])].dissolve("STUSPS").to_crs(5070)
    gpa = gpd.GeoSeries([gp], crs=4326).to_crs(5070)
    to = Transformer.from_crs(4326, 5070, always_xy=True)
    norm = mpl.colors.TwoSlopeNorm(vmin=-1, vcenter=0, vmax=1)
    fig = plt.figure(figsize=(180 * MM, 172 * MM))

    # (a) map of the sample
    ax = fig.add_axes([0.010, 0.375, 0.585, 0.585])
    st.plot(ax=ax, color="#f4f4f4", edgecolor="#bdbdbd", lw=0.45, zorder=0)
    gpa.boundary.plot(ax=ax, color=INK2, lw=0.8, zorder=3)
    polys(ax, d, d["T"], 5070, VIK, norm, zorder=2)
    xlim, ylim = (-2.36e6, 0.63e6), (0.24e6, 3.10e6)
    ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel(""); ax.set_ylabel("")
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_color(INK2); sp.set_linewidth(0.6)
    for lon in (-110, -100):  # graticule
        x, y = to.transform(np.full(200, lon), np.linspace(24, 52, 200)); ax.plot(x, y, color="#9a9a9a", lw=0.35, ls=(0, (1, 2)), zorder=1)
        k = np.argmin(abs(y - ylim[0])); halo(ax.text(x[k], ylim[0] + 3.5e4, f"{-lon}° W", fontsize=6.5, ha="center", va="bottom", zorder=8))
    for lat in (30, 35, 40, 45):
        x, y = to.transform(np.linspace(-126, -90, 300), np.full(300, lat)); ax.plot(x, y, color="#9a9a9a", lw=0.35, ls=(0, (1, 2)), zorder=1)
        k = np.argmin(abs(x - xlim[1])); halo(ax.text(xlim[1] - 2.5e4, y[k], f"{lat}° N", fontsize=6.5, ha="right", va="center", zorder=8))
    ax.add_patch(Polygon(ring(-104, -100, 30, 36, 5070), closed=True, fill=False, ec=INK, lw=1.1, ls=(0, (4, 2)), zorder=6))
    ax.add_patch(Polygon(ring(lo, lo + 1, la, la + 1, 5070), closed=True, fill=False, ec=INK, lw=1.3, zorder=7))
    for name, lat, lon, dx, dy, ha in (("KONA, KONZ", 39.105, -96.59, 7e4, 0, "left"), ("STER", 40.462, -103.03, -5e4, -9.5e4, "right"),
                                       ("CPER", 40.816, -104.746, -7e4, 4e4, "right")):
        x, y = to.transform(lon, lat); ax.plot(x, y, "^", ms=5.6, mfc="#ffd23f", mec=INK, mew=0.7, zorder=9)
        halo(ax.text(x + dx, y + dy, name, fontsize=6.8, ha=ha, va="center", zorder=9))
    x0, y0 = 0.16e6, 0.33e6  # scale bar (Albers equal area)
    ax.plot([x0, x0 + 4e5], [y0, y0], color=INK, lw=1.6, solid_capstyle="butt", zorder=9)
    ax.text(x0 + 2e5, y0 + 3e4, "400 km", fontsize=6.8, ha="center", va="bottom")
    panel(fig, 0.010, 0.992, "a", f"Sample: {len(d):,} SMAP 9 km cells in {d.fe1.nunique()} one-degree blocks")
    # inset: sites of the structural benchmark
    ix = fig.add_axes([0.018, 0.382, 0.232, 0.148]); ix.set_facecolor("white")
    st.plot(ax=ix, color="#f4f4f4", edgecolor="#d0d0d0", lw=0.25, zorder=0); gpa.boundary.plot(ax=ix, color=INK2, lw=0.6, zorder=3)
    px, py = to.transform(ped.lon.to_numpy(), ped.lat.to_numpy()); ix.plot(px, py, ".", ms=1.1, color=GREEN, alpha=0.6, mew=0, zorder=2, rasterized=True)
    sx, sy = to.transform(scan.lon.to_numpy(), scan.lat.to_numpy()); ix.plot(sx, sy, "o", ms=2.2, mfc="white", mec=INK, mew=0.6, zorder=4)
    ix.set_xlim(-2.40e6, 2.30e6); ix.set_ylim(0.22e6, 3.22e6); ix.set_aspect("equal"); ix.set_xticks([]); ix.set_yticks([]); ix.set_xlabel(""); ix.set_ylabel("")
    for sp in ix.spines.values():
        sp.set_visible(True); sp.set_color(INK2); sp.set_linewidth(0.5)
    ix.text(0.5, 1.03, "Sites of the structural benchmark", transform=ix.transAxes, fontsize=6.8, ha="center", va="bottom", bbox=dict(fc="white", ec="none", pad=1.0))
    fig.canvas.draw(); inv = ax.transData.inverted(); bbx = ix.get_window_extent(); (ax0, ay0), (ax1, ay1) = inv.transform(bbx.p0), inv.transform(bbx.p1)
    cxy = np.c_[to.transform(d.lon.to_numpy(), d.lat.to_numpy())]; hid = (cxy[:, 0] > ax0) & (cxy[:, 0] < ax1) & (cxy[:, 1] > ay0) & (cxy[:, 1] < ay1 + 1.2e5)
    assert not hid.any(), f"inset hides {int(hid.sum())} cells"
    # legend and colour bar on the right, shared by a and b
    han = [Line2D([], [], color=INK2, lw=0.9, label="Great Plains (EPA Level I)"),
           Line2D([], [], color=INK, lw=1.1, ls=(0, (4, 2)), label="30–36° N, 100–104° W (Section 4.4)"),
           Line2D([], [], marker="s", ls="", mfc="none", mec=INK, mew=1.3, ms=5.5, label="block shown in (b)"),
           Line2D([], [], marker="^", ls="", mfc="#ffd23f", mec=INK, mew=0.7, ms=5.6, label="NEON eddy-covariance towers"),
           Line2D([], [], marker=".", ls="", color=GREEN, ms=5, label=f"KSSL surface horizons ({len(ped):,})"),
           Line2D([], [], marker="o", ls="", mfc="white", mec=INK, mew=0.7, ms=3.6, label=f"SCAN stations ({len(scan)})")]
    fig.legend(handles=han, loc="upper left", bbox_to_anchor=(0.612, 0.520), fontsize=6.9, handlelength=1.7, labelspacing=0.42, borderpad=0)
    cax = fig.add_axes([0.645, 0.553, 0.310, 0.013])
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=VIK), cax=cax, orientation="horizontal", ticks=[-1, -0.5, 0, 0.5, 1])
    cb.set_ticklabels(["−1", "−0.5", "0", "0.5", "1"]); cb.outline.set_linewidth(0.5); cb.ax.tick_params(length=2.2, pad=1.5, labelsize=6.8)
    cax.set_title("$T$ = stable cropland − stable grassland share", fontsize=7.2, pad=3, loc="center")
    cax.text(-0.02, 0.5, "grass", transform=cax.transAxes, ha="right", va="center", fontsize=6.8); cax.text(1.02, 0.5, "crop", transform=cax.transAxes, ha="left", va="center", fontsize=6.8)

    # (b) one block on the native grid
    bx = fig.add_axes([0.655, 0.625, 0.300, 0.325])
    polys(bx, b, b["T"], 6933, VIK, norm, lw=0.5, zorder=2)
    for c in bx.collections:
        c.set_edgecolor("white")
    X0, Y0, CS = -17367530.445161499, 7314540.830638712, 9008.055210146
    ex, ey = [X0 + b.col.min() * CS, X0 + (b.col.max() + 1) * CS], [Y0 - (b.row.max() + 1) * CS, Y0 - b.row.min() * CS]
    bx.set_xlim(ex[0], ex[1]); bx.set_ylim(ey[0], ey[1]); bx.set_aspect("equal"); bx.set_xticks([]); bx.set_yticks([]); bx.set_facecolor("#efefef")
    for sp in bx.spines.values():
        sp.set_visible(True); sp.set_color(INK); sp.set_linewidth(1.2)
    r = b.loc[ev["cell"]]
    bx.add_patch(Rectangle((X0 + r.col * CS, Y0 - (r.row + 1) * CS), CS, CS, fill=False, ec="black", lw=1.8, zorder=6, clip_on=False))
    halo(bx.annotate("cell in (c)", xy=(X0 + (r.col + 1) * CS, Y0 - (r.row + 0.5) * CS), xytext=(X0 + (r.col + 2.1) * CS, Y0 - (r.row - 1.1) * CS),
                     fontsize=7, arrowprops=dict(arrowstyle="-", lw=0.7, color=INK), zorder=8))
    bx.plot([ex[0] + 0.3 * CS, ex[0] + 0.3 * CS + 2 * 9008], [ey[0] - 0.45 * CS] * 2, color=INK, lw=1.6, clip_on=False, solid_capstyle="butt")
    bx.text(ex[0] + 2.6 * CS, ey[0] - 0.45 * CS, "18 km", fontsize=6.8, va="center", ha="left")
    panel(fig, 0.612, 0.992, "b", f"One block ({la}–{la + 1}° N, {-lo - 1}–{-lo}° W; {len(b)} cells)")

    # (c) loss rate on a real drydown, with the Daymet rain of the cell
    z = np.load(DATA / "daymet_prcp_sample.npz"); cells = json.loads((DATA / "lst_aqua" / "cells.json").read_text())
    j = cells.index(int(ev["cell"])); t0 = np.datetime64(ev["date"])
    dd = np.arange(-4, 11); rain = np.array([z["prcp"][np.flatnonzero(z["dates"] == t0 + np.timedelta64(int(k), "D"))[0], j] for k in dd])
    cx = fig.add_axes([0.080, 0.058, 0.560, 0.190])
    thw, thp = ev["thw"], ev["thp"]; wet = thw + 0.7 * (thp - thw)
    cx.axhspan(wet, 0.32, color="#f7e3d7", lw=0, zorder=0); cx.axhline(thw, color=INK2, lw=0.9, ls=(0, (1, 1.2)), zorder=1)
    cx.text(9.9, thw - 0.004, "dry floor $θ_w$", fontsize=6.9, ha="right", va="top"); cx.text(9.9, wet + 0.004, "wet stage: $θ_{rel}$ > 0.7", fontsize=6.9, ha="right", va="bottom")
    ok = np.isfinite(ev["theta"]); pre = ok & (ev["days"] < 0)
    cx.plot(ev["days"][pre], ev["theta"][pre], "o", ms=4.2, mfc="white", mec=INK3, mew=1.0, zorder=3)
    cx.plot(ev["ev"], ev["evt"], "-", color=CROP, lw=1.3, zorder=3)
    for ta, th in zip(ev["ev"], ev["evt"]):
        cx.plot(ta, th, "o", ms=5, mfc=CROP, mec="white", mew=0.7, zorder=4)
    off = iter([(0.55, 0.034), (0.10, 0.036), (0.35, 0.030)])
    for ta, tb, a, c in zip(ev["ev"][:-1], ev["ev"][1:], ev["evt"][:-1], ev["evt"][1:]):
        if (a + c) / 2 <= wet:
            continue
        k = (a - c) / (tb - ta) / ((a + c) / 2 - thw); ox, oy = next(off)
        cx.annotate(f"$k$ = {k:.2f} d$^{{\\mathrm{{−1}}}}$", xy=((ta + tb) / 2, (a + c) / 2), xytext=((ta + tb) / 2 + ox, (a + c) / 2 + oy), fontsize=7,
                    arrowprops=dict(arrowstyle="-", lw=0.6, color=INK2), ha="left", va="bottom")
        print(f"    pair {ta}-{tb}: k {k:.4f}")
    cx.set_xlim(-4.4, 10.1); cx.set_ylim(0, 0.32); cx.set_xticks(range(-4, 11)); cx.set_yticks([0, 0.1, 0.2, 0.3])
    cx.set_xlabel(f"Days since the first morning overpass after rain ({pd.Timestamp(t0):%-d %B %Y})"); cx.set_ylabel("SMAP soil moisture θ (m$^{\\mathrm{3}}$ m$^{\\mathrm{−3}}$)")
    rx = fig.add_axes([0.080, 0.262, 0.560, 0.046], sharex=cx); rx.bar(dd, rain, width=0.62, color="#5b9bc8", zorder=2); rx.set_ylim(0, 22); rx.set_yticks([0, 20])
    rx.tick_params(labelbottom=False, bottom=False); cx.text(-0.004, 1.0, "", transform=cx.transAxes); rx.text(0.995, 0.93, "Daymet rain (mm d$^{\\mathrm{-1}}$)", transform=rx.transAxes, fontsize=6.9, ha="right", va="top", color="#2b6c9e")
    print("    rain", dict(zip(dd.tolist(), rain.round(1).tolist())))
    panel(fig, 0.010, 0.340, "c", "Loss rate of one drydown of the outlined cropland cell")
    tx = fig.add_axes([0.725, 0.040, 0.268, 0.262]); tx.axis("off")
    tx.text(0, 0.97, "Loss rate of a pair of consecutive\noverpasses $a$, $b$:", fontsize=7.2, va="top", linespacing=1.35)
    tx.text(0.04, 0.68, r"$k=\dfrac{(\theta_a-\theta_b)\,/\,(t_b-t_a)}{\mathrm{max}(\bar{\theta}-\theta_w,\ \mathrm{0.005})}$", fontsize=9.6, va="center")
    tx.text(0, 0.46, "$k_{wet}$ of a cell: median $k$ of its wet-stage\npairs with positive loss, March–November\n(≥ 15 pairs). Contrast: ln $k_{wet}$ of cropland\n"
            "against grassland cells of the same 1°\nblock, given soil and climate.", fontsize=7.2, va="top", linespacing=1.35)
    save(fig, "fig1_design")


# ================================================================================================ Fig. 2
def fig2():
    fig = plt.figure(figsize=(180 * MM, 96 * MM))
    a = fig.add_axes([0.222, 0.150, 0.228, 0.725])
    rows = [("Structural benchmark", None, None), ("Wet stage, March–November", q("k wet stage, Mar-Nov (primary)"), CROP), ("   Spring (March–May)", q("k wet, MAM"), INK),
            ("   Summer (June–August)", q("k wet, JJA"), INK), ("   Autumn (September–November)", q("k wet, SON"), INK),
            ("Dry stage ($θ_{rel}$ 0.2–0.5)", q("k dry stage (rel 0.2-0.5)"), INK)]
    bench(a); ref1(a); rules(a)
    ys = [0, -1.25, -2.25, -3.25, -4.25, -5.5]
    for y, (lab, v, c) in zip(ys, rows):
        if v is None:
            mark(a, y, *BM, color=INK2, marker="D", ms=4.6); n, txt = "", f"{BM[0]:.3f} ({BM[1]:.3f}–{BM[2]:.3f})"
        else:
            mark(a, y, *v[:3], color=c, ms=6 if c == CROP else 4.8, lw=1.7 if c == CROP else 1.1); n, txt = f"{v[3]:,}", fmt(v)
        a.text(-0.03, y, lab, transform=a.get_yaxis_transform(), ha="right", va="center", fontsize=7.3)
        a.text(1.16, y, n, transform=a.get_yaxis_transform(), ha="right", va="center", fontsize=7.2)
        a.text(1.20, y, txt, transform=a.get_yaxis_transform(), ha="left", va="center", fontsize=7.2)
    a.text(1.16, 1.0, "cells", transform=a.get_yaxis_transform(), ha="right", va="bottom", fontsize=7, color=INK2); a.text(1.20, 1.0, "ratio (95% CI)", transform=a.get_yaxis_transform(), ha="left", va="bottom", fontsize=7, color=INK2)
    a.set_ylim(-6.1, 0.6); a.set_xlim(0.88, 1.18); a.set_yticks([]); a.spines["left"].set_visible(False); a.set_xticks([0.9, 1.0, 1.1])
    a.set_xlabel("$k$ ratio, all-cropland / all-grassland cell")
    panel(fig, 0.008, 0.985, "a", "Sample-wide contrast and structural benchmark")
    b = fig.add_axes([0.750, 0.625, 0.240, 0.270]); pl = pd.read_csv(PROC / "fig_placebo_draws.csv"); obs = float(pl.observed.iloc[0])
    b.hist(pl.ratio, bins=np.arange(0.974, 1.0301, 0.002), color="#b5b5b5", edgecolor="white", lw=0.3); b.axvline(obs, color=CROP, lw=1.7); ref1(b)
    pr = RE.loc["permutation diagnostic (1,000 within-block permutations of T)"]; lo, hi = float(pr.ci_lo), float(pr.ci_hi); top = b.get_ylim()[1]
    b.set_xlim(0.965, 1.085); b.set_xticks([0.98, 1.00, 1.02, 1.04, 1.06, 1.08]); b.set_ylabel("maps"); b.set_xlabel("$k$ ratio, crop / grass")
    b.text(obs - 0.002, top * 0.98, f"observed\n{obs:.3f}", color=CROP, fontsize=7, ha="right", va="top", linespacing=1.2)
    b.text(1.0225, top * 0.36, f"{len(pl):,} permuted\nmaps: 0 reach it", fontsize=6.8, ha="left", va="center", color=INK2, linespacing=1.25)
    assert int((np.abs(np.log(pl.ratio)) >= abs(np.log(obs))).sum()) == 0
    panel(fig, 0.690, 0.985, "b", "Permutation of $T$ within blocks")
    c = fig.add_axes([0.750, 0.150, 0.240, 0.265]); cells = PROC / "why_faster_cells.csv"; w = pd.read_csv(cells).f_stable_crop if cells.exists() else None
    n = [] if w is None else [int(((w >= x) & (w < y)).sum()) for x, y in ((-1, .2), (.2, .4), (.4, .6), (.6, .8), (.8, 1.01))]
    ref1(c, True); rules(c, "y"); c.plot(0, 1, "s", ms=4.6, mfc="white", mec=INK2, mew=1.1, zorder=5); e = [1.0]
    for i, k in enumerate(("0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0"), 1):
        v = q(f"dose: crop share {k} vs < 0.2"); mark(c, i, *v[:3], color=CROP, horizontal=False); e.append(v[0])
    c.plot(range(5), e, color=CROP, lw=0.8, alpha=0.6, zorder=3); c.set_xlim(-0.5, 4.5); c.set_ylim(0.985, 1.11); c.set_yticks([1.0, 1.05, 1.1])
    c.set_xticks(range(5)); lab = ("< 0.2", "0.2–0.4", "0.4–0.6", "0.6–0.8", "≥ 0.8")
    c.set_xticklabels([f"{l}\n{k:,}" for l, k in zip(lab, n)] if n else lab, fontsize=6.6, linespacing=1.35)
    c.set_xlabel("Stable-cropland share (below: cells)" if n else "Stable-cropland share"); c.set_ylabel("$k$ relative to\n< 0.2 cropland")
    panel(fig, 0.690, 0.470, "c", "Dose–response")
    han = [Line2D([], [], color=CROP, marker="o", mfc=CROP, ms=4.6, lw=1.1, label="interval excludes 1"), Line2D([], [], color=CROP, marker="o", mfc="white", mec=CROP, ms=4.6, lw=1.1, label="interval includes 1"), Line2D([], [], color=INK2, lw=0.9, ls=(0, (3.5, 2)), label="benchmark (band: 95% CI)")]
    han[0].set_color(INK); han[0].set_markerfacecolor(INK); han[1].set_color(INK); han[1].set_markeredgecolor(INK)
    fig.legend(handles=han, loc="lower left", bbox_to_anchor=(0.004, 0.004), fontsize=6.7, handlelength=1.8, labelspacing=0.3)
    print("  Fig. 2 n per bin", n, "permutation 95%", round(lo, 3), round(hi, 3))
    save(fig, "fig2_main_result")


# ================================================================================================ Fig. 3
def fig3():
    P = "k wet stage, Mar-Nov (primary)"
    G = [("Rate definition and sampling", [("Finite difference $k$ (main)", q(P), 1), ("Log rate $k_{log}$ (= 1/τ)", q("log rate k_log, wet stage, Mar-Nov"), 0), ("Unscaled loss, same pairs", q("unscaled loss rate, wet stage, Mar-Nov"), 0),
            ("Non-positive pairs kept", q("k incl. non-positive pairs (median), wet stage"), 0), ("Pairs with Δ$t$ ≤ 2 d", q("k from pairs with dt <= 2 d"), 0), ("Pairs with Δ$t$ = 1 d", q("k from pairs with dt = 1 d"), 0)]),
         ("Rain screen (Daymet, April–October 2015–2020)", [("No screen, ≥ 8 pairs", q("k wet, Apr-Oct 2015-2020, no rain screen (>= 8 pairs)"), 0), ("Confirmed wetting, < 1 mm from $t_0$ to $t_b$, ≥ 8 pairs", q("k wet, rain-confirmed, no intermediate rain (>= 8 pairs)"), 0),
            ("Same, ≥ 15 pairs", q("k wet, rain-confirmed, no intermediate rain (>= 15 pairs)"), 0), ("No rain from $t_a$ to $t_b$, ≥ 8 pairs", q("k wet, no rain from ta to tb (>= 8 pairs)"), 0), ("No rain from $t_0$ to $t_b$, ≥ 8 pairs", q("k wet, no rain from t0 to tb (>= 8 pairs)"), 0)]),
         ("Period (cells with ≥ 15 pairs in both)", [("2015–2021", q("k wet, 2015-2021, cells with >= 15 pairs in both periods"), 0), ("2022–2026", q("k wet, 2022-2026, cells with >= 15 pairs in both periods"), 0)]),
         ("Soil-moisture source (same April–October rules)", [("DCA retrieval", s("dca k_wet"), 0), ("SCA-H retrieval", s("scah k_wet"), 0), ("SCA-V retrieval", s("scav k_wet"), 0), ("Brightness temperature, V", s("tbv k_wet"), 0), ("Brightness temperature, H", s("tbh k_wet"), 0)]),
         ("Grassland comparator", [("Grassland/pasture only as reference", q("cropland vs grassland/pasture only"), 0), ("Cells with < 5% hay + shrubland", q("main contrast, cells with hay + shrubland < 5% of the cell"), 0)]),
         ("Support of the cropland share", [("9 km grid cell (main)", q(P), 1), ("Smoothed to 33 km", q("T smoothed, Gaussian 33 km FWHM (soil smoothed too)"), 0), ("Smoothed to 40 km", q("T smoothed, Gaussian 40 km FWHM (soil smoothed too)"), 0), ("Homogeneous neighbourhoods", q("homogeneous neighbourhood |T - T33| < 0.25"), 0)]),
         ("Bootstrap blocks", [("1°", q("primary k, bootstrap over 1 deg blocks"), 0), ("2° (main)", q("primary k, bootstrap over 2 deg blocks"), 1), ("4°", q("primary k, bootstrap over 4 deg blocks"), 0)]),
         ("Analysis choices", [("Wet band $θ_{rel}$ > 0.6", s("wet band rel > 0.6"), 0), ("Wet band $θ_{rel}$ > 0.8", s("wet band rel > 0.8"), 0), ("≥ 30 pairs per cell", s("at least 30 wet-stage pairs per cell"), 0), ("≥ 60 pairs per cell", s("at least 60 wet-stage pairs per cell"), 0),
            ("Fixed-effect blocks of 0.5°", s("fixed-effect blocks 0.5 deg"), 0), ("Fixed-effect blocks of 2°", s("fixed-effect blocks 2 deg (bootstrap 4 deg)"), 0), ("Cells ≥ 90% cropland + grassland", s("cells >= 90% stable cropland + grassland"), 0)])]
    fig = plt.figure(figsize=(180 * MM, 226 * MM)); a = fig.add_axes([0.385, 0.052, 0.335, 0.915])
    y = 0.0; main = q(P); a.axvline(main[0], color=CROP, lw=0.8, ls=(0, (1.2, 1.6)), zorder=1); bench(a); ref1(a); rules(a)
    tr = a.get_yaxis_transform(); L, N, T = -1.135, 1.20, 1.24
    for gi, (g, rows) in enumerate(G):
        a.text(L, y, g, transform=tr, fontsize=7.5, fontweight="bold", va="center", ha="left")
        if gi:
            a.plot([L, 1.83], [y + 0.66] * 2, transform=tr, color="#cfcfcf", lw=0.5, clip_on=False)
        y -= 1
        for lab, v, main_ in rows:
            c = CROP if main_ else INK
            a.text(L + 0.035, y, lab, transform=tr, fontsize=7.2, va="center", ha="left")
            mark(a, y, *v[:3], color=c, ms=4.8); a.text(N, y, f"{v[3]:,}", transform=tr, fontsize=7.1, va="center", ha="right"); a.text(T, y, fmt(v), transform=tr, fontsize=7.1, va="center", ha="left"); y -= 1
        y -= 0.35
    a.set_ylim(y + 0.75, 0.75); a.set_xlim(0.87, 1.40); a.set_xticks([0.9, 1.0, 1.1, 1.2, 1.3, 1.4]); a.set_yticks([]); a.spines["left"].set_visible(False)
    a.text(L, 1.013, "Check", transform=a.transAxes, fontsize=7.4, va="bottom", color=INK2); a.text(N, 1.013, "cells", transform=a.transAxes, fontsize=7.4, va="bottom", ha="right", color=INK2); a.text(T, 1.013, "ratio (95% CI)", transform=a.transAxes, fontsize=7.4, va="bottom", color=INK2)
    for yy in (1.008,):
        a.plot([L, 1.83], [yy, yy], transform=a.transAxes, color=INK, lw=0.8, clip_on=False)
    a.set_xlabel("Wet-stage $k$ ratio, all-cropland / all-grassland cell")
    han = [Line2D([], [], color=INK, marker="o", mfc=INK, ms=4.6, lw=1.1, label="interval excludes 1"), Line2D([], [], color=INK, marker="o", mfc="white", ms=4.6, lw=1.1, label="interval includes 1"),
           Line2D([], [], color=CROP, lw=0.9, ls=(0, (1.2, 1.6)), marker="o", mfc=CROP, ms=4.6, label="main estimate"), (Patch(fc=BAND, ec="none"))]
    han[-1].set_label("structural benchmark")
    fig.legend(handles=han, loc="lower left", bbox_to_anchor=(0.002, 0.000), fontsize=6.9, handlelength=1.9, labelspacing=0.35, ncol=2, columnspacing=1.2)
    save(fig, "fig3_checks")


# ================================================================================================ Fig. 4
def fig4():
    types = [("winter", "Winter small\ngrains"), ("summer", "Summer row\ncrops"), ("spring", "Spring small\ngrains"), ("fallow", "Fallow\nand idle"), ("alfalfa", "Alfalfa")]
    bare = {"winter": (8, 10), "summer": ((4, 5), (10, 10)), "spring": (9, 10)}
    fig = plt.figure(figsize=(180 * MM, 124 * MM))
    a = fig.add_axes([0.098, 0.155, 0.592, 0.755]); norm = mpl.colors.TwoSlopeNorm(vmin=np.log(0.5), vcenter=0, vmax=np.log(1.6))
    for i, (t, lab) in enumerate(types):
        for j, mo in enumerate(range(4, 11)):
            v = RE.loc[f"{t} vs grassland only, month {mo:02d}"]; e, lo, hi = float(v.ratio), float(v.ci_lo), float(v.ci_hi)
            col = VIK(norm(np.log(e))); sig = lo > 1 or hi < 1; sim = v.sim_lo > 1 or v.sim_hi < 1
            lum = 0.2126 * col[0] + 0.7152 * col[1] + 0.0722 * col[2]; tc = "white" if lum < 0.48 else INK
            a.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fc=col, ec="white", lw=1.4, zorder=1))
            a.text(j, i - 0.10, f"{e:.2f}" + ("*" if sig else ""), ha="center", va="center", fontsize=9.2, color=tc, fontweight="bold" if sig else "normal", zorder=3)
            a.text(j, i + 0.20, f"{lo:.2f}–{hi:.2f}", ha="center", va="center", fontsize=6.6, color=tc, zorder=3)
            if sim:
                a.add_patch(Rectangle((j - 0.47, i - 0.47), 0.94, 0.94, fill=False, ec="black", lw=2.0, zorder=5))
        w = bare.get(t, ())
        for x0, x1 in ((w,) if w and not isinstance(w[0], tuple) else w):
            a.plot([x0 - 4 - 0.42, x1 - 4 + 0.42], [i + 0.40] * 2, color="black", lw=2.4, solid_capstyle="butt", zorder=6)
            a.plot([x0 - 4 - 0.42, x1 - 4 + 0.42], [i + 0.40] * 2, color="#ffd23f", lw=1.3, solid_capstyle="butt", zorder=7)
    a.set_xlim(-0.5, 6.5); a.set_ylim(4.5, -0.5); a.set_xticks(range(7)); a.set_xticklabels(["April", "May", "June", "July", "August", "September", "October"])
    a.set_yticks(range(5)); a.set_yticklabels([l for _, l in types], linespacing=1.15); a.tick_params(length=0)
    for sp in a.spines.values():
        sp.set_visible(False)
    a.set_xlabel("Month of the wetting", labelpad=3)
    panel(fig, 0.006, 0.988, "a", "$k$ ratio, all-type cell / all-grassland/pasture cell of the same block (95% CI)")
    cax = fig.add_axes([0.098, 0.046, 0.250, 0.015]); cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=VIK), cax=cax, orientation="horizontal")
    tk = [0.5, 0.6, 0.8, 1.0, 1.25, 1.6]; cb.set_ticks(np.log(tk)); cb.set_ticklabels([f"{x:g}" for x in tk]); cb.ax.minorticks_off(); cb.outline.set_linewidth(0.5); cb.ax.tick_params(length=2.2, pad=1.5, labelsize=6.8)
    cax.text(0.0, 1.5, "slower than grass", transform=cax.transAxes, fontsize=6.8, ha="left", va="bottom"); cax.text(1.0, 1.5, "faster", transform=cax.transAxes, fontsize=6.8, ha="right", va="bottom")
    han = [Line2D([], [], color="none", marker="$\\mathbf{*}$", mfc=INK, mec="none", ms=5, label="pointwise 95% interval excludes 1"), Patch(fc="none", ec="black", lw=2.0, label="simultaneous band (35 estimates) excludes 1"),
           Line2D([], [], color="#ffd23f", lw=2.4, label="bare soil or stubble (Great Plains calendar)")]
    import matplotlib.patheffects as pe
    han[2].set_path_effects([pe.Stroke(linewidth=3.6, foreground="black"), pe.Normal()])
    fig.legend(handles=han, loc="lower left", bbox_to_anchor=(0.372, 0.004), fontsize=6.8, handlelength=1.6, labelspacing=0.35)
    for k, (v, lab, yb) in enumerate((("vpdmax", "Maximum VPD", 0.575), ("tmean", "Mean temperature", 0.155))):
        b = fig.add_axes([0.775, yb, 0.215, 0.335]); bench(b, True); ref1(b, True); rules(b, "y")
        for scope, col, dx, mk in (("all", CROP, -0.13, "o"), ("within region", INK, 0.13, "s")):
            r_ = [s(f"tercile {t} of {v} ({scope})") for t in ("low", "mid", "high")]
            b.plot(np.arange(3) + dx, [x[0] for x in r_], color=col, lw=0.8, alpha=0.55, zorder=3)
            for i, x in enumerate(r_):
                mark(b, i + dx, *x[:3], color=col, horizontal=False, marker=mk, ms=4.4)
        b.set_xlim(-0.5, 2.5); b.set_ylim(0.86, 1.32); b.set_yticks([0.9, 1.0, 1.1, 1.2, 1.3]); b.set_xticks(range(3)); b.set_xticklabels(["low", "middle", "high"])
        b.set_xlabel(f"Tercile of {lab[0].lower() + lab[1:] if lab != 'Maximum VPD' else 'maximum VPD'}", labelpad=2); b.set_ylabel("$k$ ratio, crop / grass")
        if k == 0:
            b.legend(handles=[Line2D([], [], color=CROP, marker="o", mfc=CROP, ms=4.2, lw=1.1, label="across the sample"), Line2D([], [], color=INK, marker="s", mfc=INK, ms=4.0, lw=1.1, label="within regions")],
                     loc="upper left", bbox_to_anchor=(-0.02, 1.04), fontsize=6.7, handlelength=1.6, labelspacing=0.3)
    panel(fig, 0.712, 0.988, "b", "Climate terciles")
    save(fig, "fig4_crop_calendar")


# ================================================================================================ Fig. 5
def fig5():
    fig = plt.figure(figsize=(180 * MM, 142 * MM))
    src = [("DCA main", "DCA (product)"), ("SCA-H", "SCA-H"), ("SCA-V", "SCA-V"), ("TB-V", "TB, V pol."), ("TB-H", "TB, H pol.")]
    GR = [("VPD low", "L", CROP, "o"), ("VPD mid", "M", CROP, "o"), ("VPD high", "H", CROP, "o"), ("VPD high, outside box", "H*", INK, "s")]
    x0, w, gap = 0.085, 0.166, 0.0175
    for i, (k, lab) in enumerate(src):
        a = fig.add_axes([x0 + i * (w + gap), 0.585, w, 0.345]); bench(a, True); ref1(a, True); rules(a, "y")
        vs = [m("V", f"{k}, {g}") for g, *_ in GR]
        a.plot(range(3), [v[0] for v in vs[:3]], color=CROP, lw=0.9, alpha=0.55, zorder=3)
        for j, (v, (_, _, c, mk)) in enumerate(zip(vs, GR)):
            mark(a, j, *v[:3], color=c, horizontal=False, marker=mk, ms=5 if mk == "o" else 4.4); a.text(j, v[2] + 0.012, f"{v[0]:.2f}", fontsize=6.7, ha="center", va="bottom", color=c)
        a.set_xlim(-0.6, 3.6); a.set_ylim(0.87, 1.50); a.set_yticks([0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5]); a.set_xticks(range(4)); a.set_xticklabels([g[1] for g in GR], fontsize=6.8)
        a.set_title(lab, fontsize=7.6, loc="center", pad=3)
        if i:
            a.set_yticklabels([]); a.spines["left"].set_visible(False); a.tick_params(axis="y", length=0)
        else:
            a.set_ylabel("Wet-stage $k$ ratio, crop / grass")
    fig.text(0.53, 0.527, "Tercile of mean annual maximum VPD (L < 14.6, M 14.6–19.6, H > 19.6 hPa; H*: H without 30–36° N, 100–104° W)", fontsize=7.2, ha="center", va="top")
    panel(fig, 0.006, 0.990, "a", "Contrast by VPD tercile, retrieval and brightness temperature")
    b = fig.add_axes([0.085, 0.118, 0.375, 0.295]); ref1(b, True, 0); rules(b, "y"); n_ = []
    for i, (sn, lab) in enumerate((("all seasons", "All"), ("spring", "Apr–May"), ("summer", "Jun–Aug"), ("autumn", "Sep–Oct"))):
        es = []
        for j, g in enumerate(("VPD low", "VPD mid", "VPD high")):
            v = m("V", f"LST excess, {sn}, {g}"); mark(b, i * 4 + j, *v[:3], color=CROP, horizontal=False, ref=0, ms=4.8); es.append(v[0]); n_.append(v[3])
        b.plot([i * 4 + j for j in range(3)], es, color=CROP, lw=0.8, alpha=0.55, zorder=3)
        b.text(i * 4 + 1, -0.135, lab, transform=b.get_xaxis_transform(), ha="center", va="top", fontsize=7.2)
        if i:
            b.axvline(i * 4 - 1, color=RULE, lw=0.6)
    b.set_xlim(-0.9, 14.9); b.set_ylim(-0.12, 0.78); b.set_yticks([0, 0.2, 0.4, 0.6]); b.set_xticks([i * 4 + j for i in range(4) for j in range(3)]); b.set_xticklabels(["L", "M", "H"] * 4, fontsize=7)
    b.set_ylabel("Excess LST re-warming\ncrop − grass (K d$^{\\mathrm{-1}}$)")
    panel(fig, 0.006, 0.462, "b", "MODIS LST re-warming after rain (terciles L, M, H)")
    c = fig.add_axes([0.545, 0.118, 0.448, 0.295]); bench(c, True); ref1(c, True); rules(c, "y")
    rows = [("≥ 15", q("k wet stage, Mar-Nov (primary)"), CROP)] + [(f"≥ {k}", s(f"at least {k} wet-stage pairs per cell"), CROP) for k in (20, 30, 40, 60, 80)]
    reg = [("outside", m("R", "DCA main, outside box"), INK), ("inside", m("R", "DCA main, box"), INK)]
    xs = list(range(6)) + [7.2, 8.4]
    for x, (lab, v, col) in zip(xs, rows + reg):
        mark(c, x, *v[:3], color=col, horizontal=False, ms=4.8, marker="o" if col == CROP else "s")
    c.plot(xs[:6], [r_[1][0] for r_ in rows], color=CROP, lw=0.8, alpha=0.55, zorder=3); c.axvline(6.1, color=RULE, lw=0.6)
    c.set_xlim(-0.6, 9.0); c.set_ylim(0.88, 1.40); c.set_yticks([0.9, 1.0, 1.1, 1.2, 1.3, 1.4]); c.set_xticks(xs)
    c.set_xticklabels([f"{l}\n{v[3]:,}" for l, v, _ in rows] + [f"{l}\n{v[3]:,}" for l, v, _ in reg], fontsize=6.5, linespacing=1.3)
    c.text(7.8, -0.205, "region", transform=c.get_xaxis_transform(), ha="center", va="top", fontsize=7.2); c.text(2.5, -0.205, "minimum wet-stage pairs per cell (below: cells)", transform=c.get_xaxis_transform(), ha="center", va="top", fontsize=7.2)
    c.set_ylabel("DCA $k$ ratio, crop / grass")
    panel(fig, 0.490, 0.462, "c", "DCA: number of pairs and 30–36° N, 100–104° W")
    han = [Line2D([], [], color=INK, marker="o", mfc=INK, ms=4.6, lw=1.1, label="interval excludes the reference (1 or 0)"), Line2D([], [], color=INK, marker="o", mfc="white", ms=4.6, lw=1.1, label="interval includes it"),
           Line2D([], [], color=INK2, lw=0.9, ls=(0, (3.5, 2)), label="structural benchmark (band: 95% CI)")]
    fig.legend(handles=han, loc="lower center", bbox_to_anchor=(0.5, -0.004), ncol=3, fontsize=6.9, handlelength=1.9, columnspacing=2.0)
    print("  Fig. 5b cells", n_)
    save(fig, "fig5_demand")


# ================================================================================================ Fig. 6
def fig6():
    t = pd.read_csv(PROC / "fig_lst_trajectory_balanced.csv"); t = t[t.cohort_K == 2]
    fig, axs = plt.subplots(1, 3, figsize=(180 * MM, 78 * MM), sharey=True); fig.subplots_adjust(left=0.085, right=0.995, top=0.735, bottom=0.205, wspace=0.08)
    for k, (ax, (sn, lab)) in enumerate(zip(axs, (("spring", "April–May"), ("summer", "June–August"), ("autumn", "September–October")))):
        ref1(ax, True, 0); rules(ax, "y")
        for kind, col, dx, mk, ls in (("rain", CROP, -0.045, "o", "-"), ("placebo", INK, 0.045, "s", (0, (3, 1.6)))):
            x = t[(t.kind == kind) & (t.season == sn)].sort_values("day")
            ax.plot(np.r_[0, x.day] + dx, np.r_[0, x.est], color=col, lw=1.2, ls=ls, zorder=3)
            ax.plot(0 + dx, 0, marker=mk, ms=4.6, mfc=col, mec=col, zorder=5)
            for _, r in x.iterrows():
                mark(ax, r.day + dx, r.est, r.ci_lo, r.ci_hi, color=col, horizontal=False, ref=0, marker=mk, ms=4.8 if mk == "o" else 4.2)
        ra, pl = (t[(t.kind == z) & (t.season == sn)].iloc[0] for z in ("rain", "placebo")); ex = SE.loc[f"lst lst_excess3_{sn}"]
        fig_x = ax.get_position().x0
        fig.text(fig_x + 0.002, 0.905, f"after rain: {int(ra.cells):,} cells, {int(ra.windows):,} windows\ndry spell: {int(pl.cells):,} cells, {int(pl.windows):,} windows\n"
                 f"excess slope: {ex.est:+.2f} ({ex.ci_lo:+.2f} to {ex.ci_hi:+.2f}) K d$^{{\\mathrm{{-1}}}}$".replace("+-", "−"), fontsize=6.8, va="top", linespacing=1.35)
        panel(fig, fig_x - (0.080 if k == 0 else 0.004), 0.985, "abc"[k], lab)
        ax.set_xlim(-0.2, 2.25); ax.set_xticks([0, 1, 2]); ax.set_yticks([-1, 0, 1, 2, 3])
        if k:
            ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    axs[0].set_ylabel("Change in relative LST since day 0,\ncrop − grass (K)"); axs[1].set_xlabel("Days after the first SMAP overpass following the wetting")
    han = [Line2D([], [], color=CROP, marker="o", mfc=CROP, ms=4.6, lw=1.2, label="after rain"), Line2D([], [], color=INK, marker="s", mfc=INK, ms=4.2, lw=1.2, ls=(0, (3, 1.6)), label="dry spell (placebo)"),
           Line2D([], [], color=INK3, marker="o", mfc="white", mec=INK3, ms=4.6, lw=1.1, label="open: 95% interval includes 0")]
    fig.legend(handles=han, loc="lower center", bbox_to_anchor=(0.54, -0.012), ncol=3, fontsize=7, handlelength=2.2, columnspacing=2.2)
    save(fig, "fig6_thermal")


# ================================================================================================ Fig. 7
def fig7():
    runs = pd.read_csv(PROC / "hydrus_rev_runs.csv"); con = pd.read_csv(PROC / "hydrus_rev_contrasts.csv"); runs, con = runs[runs.draw > 0], con[con.draw > 0]
    fig = plt.figure(figsize=(180 * MM, 118 * MM))
    a = fig.add_axes([0.062, 0.195, 0.318, 0.690]); x = runs[(runs.soil == "silt loam") & (runs.season == "spring")]
    cases = [("G", "realistic", "Grass"), ("Hc", "controlled", "Compacted\nAp, grass"), ("B0", "controlled", "Bare, grass\nhistory"), ("B0", "realistic", "Bare, own\nhistory")]
    CE, CR, CD = "#e3a33a", "#2f8f5b", "#1f6f9f"
    for i, (sc, h, lab) in enumerate(cases):
        v = x[(x.scn == sc) & (x["hist"] == h)][["dS_3d", "E_3d", "q5_3d", "RWU5_3d"]].mean(); bot = 0.0
        for val, col, tc in ((v.E_3d, CE, INK), (v.RWU5_3d, CR, "white"), (max(v.q5_3d, 0), CD, "white")):
            if val <= 0.001:
                continue
            a.bar(i, val, bottom=bot, color=col, width=0.62, ec="white", lw=0.8, zorder=2)
            if val > 0.5:
                a.text(i, bot + val / 2, f"{val:.1f}", ha="center", va="center", fontsize=7.2, color=tc, zorder=4)
            bot += val
        if v.q5_3d < 0:
            a.bar(i, v.q5_3d, color="white", width=0.62, ec=CD, lw=0.9, hatch="/////", zorder=2); t_ = a.text(i, v.q5_3d / 2, f"{v.q5_3d:.1f}".replace("-", "−"), ha="center", va="center", fontsize=7.2, zorder=4); t_.set_bbox(dict(fc="white", ec="none", pad=0.8))
        net = -v.dS_3d; a.plot([i - 0.40, i + 0.40], [net, net], color="black", lw=2.0, zorder=6, solid_capstyle="butt")
        halo(a.text(i + 0.33, net + 0.14, f"{net:.1f}", ha="left", va="bottom", fontsize=7.6, fontweight="bold", zorder=7), 2.4)
    a.axhline(0, color=INK2, lw=0.7, zorder=3); rules(a, "y"); a.set_xlim(-0.5, 3.85); a.set_ylim(-4.6, 12.2); a.set_yticks([-4, -2, 0, 2, 4, 6, 8, 10]); a.set_yticklabels(["−4", "−2", "0", "2", "4", "6", "8", "10"])
    a.set_xticks(range(4)); a.set_xticklabels([c[2] for c in cases], fontsize=6.8, linespacing=1.15); a.tick_params(axis="x", length=0); a.set_ylabel("Water of the 0–5 cm layer, days 0–3 (mm)", labelpad=1)
    han = [Patch(fc=CE, label="evaporation"), Patch(fc=CR, label="root uptake"), Patch(fc=CD, label="drainage through 5 cm"), Patch(fc="white", ec=CD, hatch="/////", label="upward supply"), Line2D([], [], color="black", lw=2, label="net loss")]
    fig.legend(handles=han, loc="lower left", bbox_to_anchor=(0.010, 0.000), ncol=3, fontsize=6.8, handlelength=1.5, columnspacing=1.0, labelspacing=0.35)
    panel(fig, 0.006, 0.988, "a", "Water balance after 25 mm of rain (silt loam)")
    b = fig.add_axes([0.605, 0.195, 0.272, 0.690])
    R = [("spring", "Hc", "Compacted Ap, grass"), ("spring", "H", "Loosened Ap, grass"), ("spring", "B0", "Strictly bare"), ("spring", "Bc", "Compacted Ap, bare"), ("spring", "CT0", "Tilled Ap, bare"), ("spring", "NT", "No-till, residue"),
         ("autumn", "SB", "Stubble"), ("autumn", "SBt", "Stubble, tilled"), ("summer", "CS", "Row crop, closed canopy")]
    bench(b); b.axvspan(0.980, 1.205, color=CROP, alpha=0.10, lw=0, zorder=0); ref1(b); rules(b); y, yt, tr = 0.0, [], b.get_yaxis_transform(); last = None
    MK = {"sandy loam": "^", "loam": "o", "silt loam": "s"}
    for sea, sc, lab in R:
        if sea != last:
            if last:
                y -= 0.10; b.plot([-0.66, 1.36], [y + 0.45] * 2, transform=tr, color="#cfcfcf", lw=0.5, clip_on=False)
            b.text(-0.66, y, sea.capitalize(), transform=tr, ha="left", va="center", fontsize=7.2, fontweight="bold"); y -= 0.78
        last = sea; both = sc not in ("Hc", "H", "CS")
        b.text(-0.62, y - (0.21 if both else 0), lab, transform=tr, ha="left", va="center", fontsize=7.1)
        for h, col, dy in (("controlled", INK2, 0.0), ("realistic", CROP, -0.42)):
            if sc in ("Hc", "H") and h == "realistic" or sc == "CS" and h == "controlled":
                continue
            g = con[(con.season == sea) & (con.scn == sc) & (con["hist"] == h)]; v = np.exp(g.lr_k_post.dropna()); p5, p25, p75, p95 = np.percentile(v, [5, 25, 75, 95]); yy = y + (dy if both else 0)
            b.plot([p5, p95], [yy, yy], color=col, lw=0.9, zorder=3); b.add_patch(Rectangle((p25, yy - 0.135), p75 - p25, 0.27, fc=col, ec="none", alpha=0.35, zorder=3))
            med = np.exp(g.groupby("soil").lr_k_post.median())
            for so, mk in MK.items():
                b.plot(med[so], yy, mk, ms=3.6, mfc="white", mec=col, mew=1.0, zorder=5)
            b.text(1.03, yy, f"{med.min():.2f}–{med.max():.2f}", transform=tr, ha="left", va="center", fontsize=6.9, color=col)
        y -= 1.18 if both else 0.85
    b.set_ylim(y + 0.35, 0.45); b.set_xscale("log"); b.set_xlim(0.36, 2.75); b.set_xticks([0.4, 0.6, 0.8, 1, 1.25, 1.6, 2, 2.5]); b.set_xticklabels(["0.4", "0.6", "0.8", "1", "1.25", "1.6", "2", "2.5"], fontsize=6.8); b.minorticks_off()
    b.set_yticks([]); b.spines["left"].set_visible(False); b.set_xlabel("Post-change wet-stage $k$, ratio to grass", labelpad=2); b.text(1.03, 1.005, "medians of\nthe 3 soils", transform=b.transAxes, fontsize=6.7, color=INK2, va="bottom", ha="left", linespacing=1.15)
    han = [Line2D([], [], color=INK2, lw=4, alpha=0.6, label="grass history (controlled)"), Line2D([], [], color=CROP, lw=4, alpha=0.6, label="own history (realistic)")] + [Patch(fc="none", ec="none", label="box 25–75%, line 5–95%")] + [Line2D([], [], ls="", marker=mk, mfc="white", mec=INK, ms=4, label=f"median, {so}") for so, mk in MK.items()] + \
          [Patch(fc=BAND, label="structural benchmark"), Patch(fc=CROP, alpha=0.15, label="SMAP (DCA), VPD terciles")]
    fig.legend(handles=han, loc="lower left", bbox_to_anchor=(0.415, 0.000), ncol=3, fontsize=6.7, handlelength=1.4, columnspacing=0.8, labelspacing=0.35)
    panel(fig, 0.425, 0.988, "b", "Post-change wet-stage $k$ of the 0–5 cm layer")
    save(fig, "fig7_hydrus")


if __name__ == "__main__":
    names = {"1": fig1, "2": fig2, "3": fig3, "4": fig4, "5": fig5, "6": fig6, "7": fig7}
    for w in sys.argv[1:] or sorted(names):
        names[w]()
