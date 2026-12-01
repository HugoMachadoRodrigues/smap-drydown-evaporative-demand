"""Figures of the article: 1 concept, 2 design, 3 setting, 4 benchmark, 5 average contrast,
6 checks, 7 evaporative demand, 8 composite drydowns, 9 influence and moderators, 10 crop calendar, 11 LST, 12 in-situ
records, 13 HYDRUS-1D, and the graphical abstract (0). Values come from the canonical estimates and from the data of
51_figure_data.py; nothing is estimated here except the percentiles of the HYDRUS-1D ensemble and the example drydown.

Width 180 mm, Arial, PDF (TrueType embedded) and PNG 600 dpi. Rust: cropland / faster; blue: grassland / slower.
Filled symbol: the 95% interval excludes the reference; open symbol: it includes it.
Figs. 2, 3 and 9 need the downloads of 01 and 22 (maps), and Fig. 2 also the processed cell data; the others need only
results/ copied to data/processed/.

Run: python analysis/52_figures.py [0 1 ... 13]
"""
from __future__ import annotations
import importlib.util, json, sys
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt, matplotlib.patheffects as pe
import numpy as np, pandas as pd, geopandas as gpd
from cmcrameri import cm as cmc
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, Patch, PathPatch, Polygon, Rectangle
from matplotlib.path import Path as MPath
from pyproj import Transformer
from scipy.stats import gaussian_kde
HERE = Path(__file__).parent
_s = importlib.util.spec_from_file_location("f50", HERE / "50_figures.py"); f50 = importlib.util.module_from_spec(_s); _s.loader.exec_module(f50)
from types import SimpleNamespace
PROC, FIG, DATA, ROOT, MM = f50.PROC, f50.FIG, f50.DATA, f50.ROOT, f50.MM
CROP, GRASS, GREEN, INK, INK2, INK3, RULE, BAND, BM, VIK = f50.CROP, f50.GRASS, f50.GREEN, f50.INK, f50.INK2, f50.INK3, f50.RULE, f50.BAND, f50.BM, f50.VIK
mark, bench, ref1, rules, q, s, m, fmt, halo, polys, ring = f50.mark, f50.bench, f50.ref1, f50.rules, f50.q, f50.s, f50.m, f50.fmt, f50.halo, f50.polys, f50.ring
RE, SE, MO = f50.RE, f50.SE, f50.MO
SEAS = {'k_wet_MAM': '{t} vs grassland only, MAM', 'k_wet_JJA': '{t} vs grassland only, JJA', 'k_wet_SON': '{t} vs grassland only, SON'}
VC = {"low": "#d9a21f", "mid": "#d9772b", "high": "#93261c"}  # VPD terciles, light to dark
VL = {"low": "Low VPD (< 14.6 hPa)", "mid": "Middle VPD (14.6–19.6 hPa)", "high": "High VPD (> 19.6 hPa)"}
RC = {**f50.RC, "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.4, "xtick.labelsize": 7.4, "ytick.labelsize": 7.4, "legend.fontsize": 7.3}
mpl.rcParams.update(RC)


def save(fig, name):
    FIG.mkdir(exist_ok=True); fig.savefig(FIG / f"{name}.pdf"); fig.savefig(FIG / f"{name}.png", dpi=600); plt.close(fig); print("saved", name, flush=True)


def panel(fig, x, y, letter, title=""):
    fig.text(x, y, letter, fontsize=10, fontweight="bold", va="top", ha="left")
    if title:
        fig.text(x + 0.024, y - 0.0016, title, fontsize=8.4, va="top", ha="left", fontweight="medium")


def states():
    f = "cb_2022_us_county_500k.zip"; z = DATA / f
    st = gpd.read_file(f"zip://{z if z.exists() else DATA / 'census' / f}"); st = st[~st.STUSPS.isin(["AK", "HI", "PR", "GU", "VI", "MP", "AS"])]
    eco = gpd.read_file(ROOT / "data" / "raw" / "ecoregions" / "us_eco_l3.shp"); gp = eco[eco["NA_L1NAME"].str.upper() == "GREAT PLAINS"].to_crs(5070).union_all()
    return st.dissolve("STUSPS").to_crs(5070), gpd.GeoSeries([gp], crs=5070)


# ---------------------------------------------------------------------------------------------- 1 concept
def profile(ax, x0, kind, rng):
    """One soil column of the concept figure (data units: cm-like, surface at y = 0)."""
    W, top = 10.0, 0.0; crop = kind == "crop"
    ax.add_patch(Rectangle((x0, -8.6), W, 8.6, fc="#b58d63", ec="none", zorder=1))
    ax.add_patch(Rectangle((x0, -3.6), W, 3.6, fc="#7a5436" if not crop else "#8a6242", ec="none", zorder=2))
    if crop:
        ax.add_patch(Rectangle((x0, -4.5), W, 0.9, fc="#5d4029", ec="none", zorder=2))
    n, r0, r1 = (34, 0.10, 0.27) if not crop else (34, 0.04, 0.12)
    for _ in range(n):  # air-filled pores of the surface horizon
        ax.add_patch(Circle((x0 + rng.uniform(0.35, W - 0.35), rng.uniform(-3.35, -0.25)), rng.uniform(r0, r1), fc="#f3e9dc", ec="none", alpha=0.9, zorder=3))
    ax.add_patch(Rectangle((x0, -1.5), W, 1.5, fc="#5aa6d6", ec="none", alpha=0.30, zorder=4))
    ax.plot([x0, x0 + W], [-1.5, -1.5], color="white", lw=0.8, ls=(0, (3, 2)), zorder=5)
    if not crop:
        for xx in np.linspace(x0 + 0.5, x0 + W - 0.5, 25):
            for _ in range(3):
                d, h = rng.normal(0, 0.28), rng.uniform(1.0, 1.9)
                ax.add_patch(PathPatch(MPath([(xx, 0), (xx + 0.2 * d, h * 0.6), (xx + d, h)], [1, 3, 3]), fc="none", ec="#4f8f4a", lw=0.9, zorder=6))
            ax.add_patch(PathPatch(MPath([(xx, 0), (xx + rng.normal(0, .25), -1.8), (xx + rng.normal(0, .35), -rng.uniform(3, 5.6))], [1, 3, 3]), fc="none", ec="#e9d9b8", lw=0.5, alpha=0.8, zorder=5))
        ax.add_patch(Rectangle((x0, 0), W, 0.16, fc="#b89b5e", ec="none", zorder=6))
    else:
        for xx in np.arange(x0 + 0.9, x0 + W, 1.6):
            for dx in (-0.12, 0.1):
                ax.plot([xx + dx, xx + dx * 1.2], [0, rng.uniform(0.28, 0.5)], color="#c9a65a", lw=1.5, solid_capstyle="round", zorder=6)
    ax.plot([x0, x0 + W], [0, 0], color="#3b2a1c", lw=1.0, zorder=7)


def arrow(ax, x, y0, y1, w, col, z=9, head=3.2, hatch=None):
    ax.add_patch(FancyArrowPatch((x, y0), (x, y1), arrowstyle=f"simple,tail_width={w},head_width={w * 2.1},head_length={head * 1.6}", fc=col, ec="white", lw=0.8, zorder=z))


def draw_profiles(ax, rng):
    CE, CT, CD = "#e3952b", "#2f8f5b", "#1f6f9f"
    profile(ax, 0, "grass", rng); profile(ax, 13.2, "crop", rng)
    # grassland fluxes
    arrow(ax, 2.1, 0.5, 2.7, 3.6, CE); arrow(ax, 5.2, 0.8, 3.9, 7.0, CT); arrow(ax, 8.1, -1.1, -2.9, 4.6, CD)
    # cropland fluxes
    arrow(ax, 15.6, 0.4, 3.9, 9.0, CE); arrow(ax, 18.3, -2.7, -0.7, 4.6, "#63a8d6"); arrow(ax, 21.2, -1.1, -2.2, 2.8, CD)
    for x, y, t in ((2.1, 2.95, "evaporation"), (5.2, 4.1, "transpiration"), (15.6, 4.1, "evaporation")):
        ax.text(x, y, t, ha="center", va="bottom", fontsize=7.4, color=INK)
    tx = dict(fontsize=7.2, color="white", ha="center", va="center", zorder=10, path_effects=[pe.withStroke(linewidth=1.6, foreground="#4a3523")])
    ax.text(8.1, -3.25, "drainage", **tx); ax.text(21.2, -2.6, "slower\ndrainage", linespacing=1.0, **{**tx, "va": "top"}); ax.text(18.3, -3.05, "upward\nsupply", linespacing=1.0, **{**tx, "va": "top"})
    ax.text(5, -7.9, "A horizon under roots:\nmore air-filled pores", ha="center", va="bottom", fontsize=7.4, color=INK, linespacing=1.15, zorder=10)
    ax.text(18.2, -7.9, "Ap horizon and plough pan:\ncompacted, fewer air-filled pores", ha="center", va="bottom", fontsize=7.4, color=INK, linespacing=1.15, zorder=10)
    ax.text(5, 6.35, "Grassland", ha="center", fontsize=10, fontweight="bold", color=GRASS); ax.text(18.2, 6.35, "Cropland", ha="center", fontsize=10, fontweight="bold", color=CROP)
    ax.text(5, 5.55, "canopy and litter all year", ha="center", fontsize=7.4, color=INK2); ax.text(18.2, 5.55, "stubble or bare soil for weeks to months", ha="center", fontsize=7.4, color=INK2)
    ax.annotate("", xy=(11.6, 0), xytext=(11.6, -1.5), arrowprops=dict(arrowstyle="<->", lw=0.8, color=INK)); ax.text(11.6, -1.75, "0–5 cm\nseen by\nSMAP", ha="center", va="top", fontsize=7.2, linespacing=1.1)
    ax.set_xlim(-0.3, 23.5); ax.set_ylim(-8.7, 7.4); ax.set_aspect("equal"); ax.axis("off")


def fig1():
    rng = np.random.default_rng(4); fig = plt.figure(figsize=(180 * MM, 92 * MM))
    ax = fig.add_axes([0.005, 0.02, 0.645, 0.90]); draw_profiles(ax, rng)
    panel(fig, 0.005, 0.99, "a", "Two changes after conversion, one observed process")
    b = fig.add_axes([0.690, 0.165, 0.300, 0.745]); b.set_xlim(0.84, 1.28); b.set_ylim(0, 10); b.set_yticks([]); b.spines["left"].set_visible(False)
    b.axvline(1, color=INK2, lw=0.8, zorder=1); b.add_patch(Rectangle((BM[1], 5.75), BM[2] - BM[1], 1.5, fc=BAND, ec="none", zorder=0)); b.plot([BM[0]] * 2, [5.75, 7.25], color=INK2, lw=0.9, ls=(0, (3.5, 2)), zorder=1)
    def ar(y, x1, col, lw=2.6):
        b.add_patch(FancyArrowPatch((1, y), (x1, y), arrowstyle="-|>,head_length=4,head_width=2.4", lw=lw, color=col, shrinkA=0, shrinkB=0, zorder=4))
    bg = dict(fc="white", ec="none", pad=1.2)
    b.text(0.842, 9.75, "Structure", fontsize=8.6, fontweight="bold", color=GRASS, va="top", bbox=bg, zorder=3); b.text(0.842, 8.95, "Compaction leaves fewer air-filled pores:\nslower loss in cropland.", fontsize=7.4, va="top", color=INK, linespacing=1.25, bbox=bg, zorder=3); ar(6.5, 0.95, GRASS)
    b.text(1.02, 6.5, "benchmark: 0.95\n(0.90–1.00), from\npedons and stations", fontsize=7.4, va="center", linespacing=1.25)
    b.text(0.842, 4.75, "Cover", fontsize=8.6, fontweight="bold", color=CROP, va="top", bbox=bg, zorder=3); b.text(0.842, 3.95, "Exposure raises evaporation: faster loss in\ncropland, more so under higher demand.", fontsize=7.4, va="top", color=INK, linespacing=1.25, bbox=bg, zorder=3)
    for y, x1, lw, lab in ((1.95, 1.045, 2.0, "low"), (1.25, 1.095, 2.6, "demand"), (0.50, 1.17, 3.4, "high")):
        ar(y, x1, CROP, lw); b.text(0.985, y, lab, ha="right", va="center", fontsize=7.4, color=INK2)
    b.set_xticks([0.9, 1.0, 1.1, 1.2]); b.set_xlabel("Wet-stage loss rate, cropland / grassland"); b.text(0.90, -1.62, "", fontsize=6)
    panel(fig, 0.672, 0.99, "b", "Expected direction of each change")
    save(fig, "fig1_concept")


# ---------------------------------------------------------------------------------------------- 3 setting
def fig3():
    d = pd.read_csv(PROC / "fig_cells_setting.csv"); st, gp = states()
    fig = plt.figure(figsize=(180 * MM, 176 * MM)); to = Transformer.from_crs(4326, 5070, always_xy=True)
    P = [("vpdmax", "Mean annual maximum VPD (hPa)", cmc.lajolla_r.reversed() if False else cmc.lajolla.reversed(), (9, 28), [10, 15, 20, 25], None),
         ("k_wet_all", "Wet-stage loss rate $k_{wet}$ (d$^{\\mathrm{−1}}$)", cmc.lapaz.reversed(), (0.06, 0.24), [0.06, 0.12, 0.18, 0.24], None),
         ("n", "Wet-stage pairs per cell", cmc.devon.reversed(), (15, 140), [15, 50, 100, 140], None),
         ("shrub_share", "Shrubland share of the grass-type area", cmc.bamako.reversed(), (0, 1), [0, 0.5, 1], None)]
    for i, (v, lab, cm, (a, b), tk, _) in enumerate(P):
        ax = fig.add_axes([0.008 + 0.500 * (i % 2), 0.525 - 0.510 * (i // 2), 0.484, 0.432]); st.plot(ax=ax, color="#f3f3f1", edgecolor="#c4c4c4", lw=0.4, zorder=0)
        x = d.dropna(subset=[v]); norm = mpl.colors.Normalize(a, b)
        polys(ax, x, x[v], 5070, cm, norm, zorder=2); gp.boundary.plot(ax=ax, color=INK2, lw=0.6, zorder=3)
        ax.add_patch(Polygon(ring(-104, -100, 30, 36, 5070), closed=True, fill=False, ec=INK, lw=1.0, ls=(0, (4, 2)), zorder=6))
        ax.set_xlim(-2.10e6, 0.36e6); ax.set_ylim(0.28e6, 3.03e6); ax.set_aspect("equal", adjustable="box", anchor="NW"); ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel(""); ax.set_ylabel("")
        for sp in ax.spines.values():
            sp.set_visible(False)
        cax = ax.inset_axes([0.030, 0.105, 0.300, 0.026]); ext = "max" if v in ("k_wet_all", "n") else ("both" if v == "vpdmax" else "neither")
        cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cm), cax=cax, orientation="horizontal", ticks=tk, extend=ext, extendfrac=0.06); cb.outline.set_linewidth(0.4); cb.ax.tick_params(length=2, pad=1.5, labelsize=7.2)
        bx = fig.add_axes([0.434 + 0.500 * (i % 2), 0.600 - 0.510 * (i // 2), 0.056, 0.300])
        for j, k in enumerate(("low", "mid", "high")):
            u = x.loc[x.ter == k, v]; p5, p25, p50, p75, p95 = np.percentile(u, [5, 25, 50, 75, 95]); bx.plot([j, j], [p5, p95], color=VC[k], lw=1.1, zorder=2); bx.add_patch(Rectangle((j - 0.3, p25), 0.6, p75 - p25, fc=VC[k], ec="none", zorder=3)); bx.plot([j - 0.3, j + 0.3], [p50, p50], color="white", lw=1.4, zorder=4)
        bx.set_xlim(-0.55, 2.55); bx.set_ylim(*{"vpdmax": (7, 30), "k_wet_all": (0.04, 0.28), "n": (0, 170), "shrub_share": (-0.03, 1.03)}[v]); bx.set_xticks(range(3)); bx.set_xticklabels(["L", "M", "H"], fontsize=7.2); bx.tick_params(axis="y", labelsize=6.8, pad=1.5); bx.tick_params(axis="x", length=0); rules(bx, "y")
        if i in (0, 2):
            pass
        bx.set_title("by VPD\ntercile", fontsize=7.2, loc="center", pad=3, linespacing=1.1)
        panel(fig, 0.008 + 0.500 * (i % 2), 0.992 - 0.510 * (i // 2), "abcd"[i], lab)
    save(fig, "fig3_setting")


# ---------------------------------------------------------------------------------------------- 4 benchmark
def fig4():
    p, t, w = (pd.read_csv(PROC / f"fig_benchmark_{x}.csv") for x in ("pedons", "stations", "draws")); bc = pd.read_csv(PROC / "benchmark_contrast.csv").iloc[0]
    fig = plt.figure(figsize=(180 * MM, 74 * MM)); Y0, H = 0.175, 0.675
    a = fig.add_axes([0.062, Y0, 0.255, H]); g = np.linspace(-0.02, 0.45, 300); rng = np.random.default_rng(1)
    for k, col, lab, y in ((0, GRASS, "A", 1.0), (1, CROP, "Ap", 0.0)):
        v = p.air_adj[p.ap == k].to_numpy(); kd = gaussian_kde(v)(g); kd = kd / kd.max() * 0.62
        a.fill_between(g, y, y + kd, color=col, alpha=0.30, lw=0, zorder=2); a.plot(g, y + kd, color=col, lw=1.2, zorder=3)
        a.plot(v, y - 0.05 - rng.uniform(0, 0.15, v.size), ".", ms=0.9, color=col, alpha=0.35, mew=0, zorder=2, rasterized=True)
        mn = v.mean(); a.plot([mn, mn], [y - 0.22, y + 0.68], color=col, lw=1.4, zorder=5); a.text(0.452, y + 0.50, f"{lab} horizons\nn = {v.size:,}", ha="right", va="center", fontsize=7.4, color=col, linespacing=1.25, fontweight="bold")
    mA, mP = p.air_adj[p.ap == 0].mean(), p.air_adj[p.ap == 1].mean(); a.annotate("", xy=(mP, 0.80), xytext=(mA, 0.80), arrowprops=dict(arrowstyle="-|>", lw=1.1, color=INK), zorder=6)
    halo(a.text((mA + mP) / 2 - 0.028, 0.80, f"{bc.d_air:.3f}\n({bc.d_air_lo:.3f} to {bc.d_air_hi:.3f})".replace("-", "−"), ha="right", va="center", fontsize=7.2, linespacing=1.2, zorder=7))
    a.set_xlim(-0.01, 0.455); a.set_ylim(-0.30, 1.75); a.set_yticks([]); a.spines["left"].set_visible(False); a.set_xlabel("Air-filled porosity at 33 kPa,\ntexture-adjusted (m$^{\\mathrm{3}}$ m$^{\\mathrm{−3}}$)")
    panel(fig, 0.006, 0.990, "a", "Pedons: Ap against A")
    b = fig.add_axes([0.398, Y0, 0.255, H]); b.scatter(t.air_partial, t.lnk_partial, s=13, fc=np.where(t.great_plains, GREEN, "white"), ec=GREEN, lw=0.8, alpha=0.9, zorder=3); rules(b, "both")
    x = np.linspace(t.air_partial.min(), t.air_partial.max(), 60); xm, ym = t.air_partial.mean(), t.lnk_partial.mean(); b.plot(x, ym + bc.slope * (x - xm), color=INK, lw=1.4, zorder=5)
    Sx = w.slope.to_numpy()[:, None] * (x - xm)[None]; lo, hi = np.percentile(Sx, [2.5, 97.5], axis=0); b.fill_between(x, ym + lo, ym + hi, color=INK, alpha=0.12, lw=0, zorder=1)
    b.set_ylim(np.log(0.017), np.log(0.17)); yt = [0.02, 0.04, 0.08, 0.16]; b.set_yticks(np.log(yt)); b.set_yticklabels([f"{v:g}" for v in yt]); b.set_xlabel("Air-filled porosity at 33 kPa (partial)"); b.set_ylabel("Station $k_{wet}$ (d$^{\\mathrm{−1}}$, partial)")
    b.text(0.03, 0.97, f"slope {bc.slope:.2f} ({bc.slope_lo:.2f} to {bc.slope_hi:.2f})\n{int(bc.n_stations)} SCAN stations".replace("-", "−"), transform=b.transAxes, va="top", fontsize=7.2, linespacing=1.3)
    b.plot([], [], "o", ms=4, mfc=GREEN, mec=GREEN, label="Great Plains"); b.plot([], [], "o", ms=4, mfc="white", mec=GREEN, label="elsewhere"); b.legend(loc="lower right", fontsize=7, handletextpad=0.1, borderpad=0.1, labelspacing=0.25)
    panel(fig, 0.338, 0.990, "b", "Stations: effect on the loss rate")
    c = fig.add_axes([0.700, Y0, 0.292, H]); xs = np.linspace(0.80, 1.40, 500); rows = [("Benchmark", np.exp(w.ln_benchmark), INK2, BM), ] + [(f"SMAP, {n} VPD", np.exp(w[f"ln_smap_{k}"].dropna()), VC[k], m("V", f"DCA main, VPD {k}")) for k, n in (("low", "low"), ("mid", "middle"), ("high", "high"))]
    for i, (lab, v, col, e) in enumerate(rows):
        y = 3 - i; kd = gaussian_kde(v)(xs); kd = kd / kd.max() * 0.74; c.fill_between(xs, y, y + kd, color=col, alpha=0.35, lw=0, zorder=3); c.plot(xs, y + kd, color=col, lw=1.2, zorder=4); c.plot([e[1], e[2]], [y - 0.07] * 2, color=col, lw=2.0, zorder=5, solid_capstyle="butt"); c.plot(e[0], y - 0.07, "o", ms=4.4, mfc=col, mec="white", mew=0.7, zorder=6)
        hx, ha = (1.402, "right") if i < 3 else (0.800, "left")
        c.text(hx, y + 0.56, lab, ha=ha, fontsize=7.4, color=col, fontweight="bold"); halo(c.text(hx, y + 0.27, f"{e[0]:.3f} ({e[1]:.3f}–{e[2]:.3f})", ha=ha, fontsize=7.2, zorder=8))
    c.axvline(1, color=INK2, lw=0.8, zorder=1); c.axvline(BM[0], color=INK2, lw=0.9, ls=(0, (3.5, 2)), zorder=1); c.set_xlim(0.80, 1.41); c.set_ylim(-0.28, 3.95); c.set_yticks([]); c.spines["left"].set_visible(False); c.set_xticks([0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.4]); c.set_xlabel("$k$ ratio, cropland / grassland")
    panel(fig, 0.680, 0.990, "c", "Bootstrap distributions")
    save(fig, "fig4_benchmark")


# ---------------------------------------------------------------------------------------------- 5 composites
def fig8():
    w, c = pd.read_csv(PROC / "fig_composite_w.csv"), pd.read_csv(PROC / "fig_composite_contrast.csv"); w, c = w[w.lag != 4], c[c.lag != 4]
    fig = plt.figure(figsize=(180 * MM, 96 * MM))
    for i, t in enumerate(("low", "mid", "high")):
        a = fig.add_axes([0.098 + 0.304 * i, 0.455, 0.282, 0.435]); rules(a, "y"); x = w[w.tercile == t]
        for kd, col, ls in (("grass", GRASS, "-"), ("crop", CROP, "-")):
            v = x[x.kind == kd].sort_values("lag"); a.fill_between(v.lag, v.lo, v.hi, color=col, alpha=0.18, lw=0, zorder=2); a.plot(v.lag, v.w, ls, color=col, lw=1.8, zorder=4); a.plot(v.lag, v.w, "o", ms=4.2, mfc=col, mec="white", mew=0.7, zorder=5)
        n = x[x.lag == 3]; a.text(0.97, 0.965, f"{int(n.blocks.iloc[0])} blocks\n{int(n[n.kind == 'crop'].cells.iloc[0]):,} crop, {int(n[n.kind == 'grass'].cells.iloc[0]):,} grass cells", transform=a.transAxes, ha="right", va="top", fontsize=7.1, color=INK2, linespacing=1.3)
        a.set_xlim(-0.25, 6.3); a.set_ylim(0.24, 1.04); a.set_xticks(range(0, 7)); a.set_xticklabels([]); a.set_yticks([0.4, 0.6, 0.8, 1.0])
        if i:
            a.set_yticklabels([]); a.spines["left"].set_visible(False); a.tick_params(axis="y", length=0)
        else:
            a.set_ylabel("Water above the dry floor,\nrelative to day 0"); a.legend(handles=[Line2D([], [], color=GRASS, marker="o", mfc=GRASS, mec="white", ms=4.6, lw=1.8, label="grassland (T ≤ −0.5)"), Line2D([], [], color=CROP, marker="o", mfc=CROP, mec="white", ms=4.6, lw=1.8, label="cropland (T ≥ 0.5)")], loc="lower left", fontsize=7.3, borderpad=0.1, handlelength=1.6)
        fig.text(0.098 + 0.304 * i, 0.985, VL[t], fontsize=8.6, va="top", ha="left", fontweight="bold", color=VC[t])
        b = fig.add_axes([0.098 + 0.304 * i, 0.135, 0.282, 0.275]); ref1(b, True, 0); rules(b, "y"); e = c[c.tercile == t].sort_values("lag"); b.plot(e.lag, e["diff"], color=VC[t], lw=1.0, alpha=0.6, zorder=3)
        for _, r in e.iterrows():
            mark(b, r.lag, r["diff"], r.lo, r.hi, color=VC[t], horizontal=False, ref=0, ms=5.2, lw=1.4)
        b.set_xlim(-0.25, 6.3); b.set_ylim(-0.085, 0.065); b.set_xticks(range(0, 7)); b.set_yticks([-0.08, -0.04, 0, 0.04]); b.set_yticklabels(["−0.08", "−0.04", "0", "0.04"])
        if i:
            b.set_yticklabels([]); b.spines["left"].set_visible(False); b.tick_params(axis="y", length=0)
        else:
            b.set_ylabel("Adjusted difference,\ncrop − grass"); b.text(0.02, 0.04, "cropland drier", transform=b.transAxes, fontsize=7.1, color=INK2); b.text(0.02, 0.90, "cropland wetter", transform=b.transAxes, fontsize=7.1, color=INK2)
    fig.text(0.53, 0.012, "Days since the wetting observation", ha="center", va="bottom", fontsize=8)
    fig.text(0.004, 0.985, "a", fontsize=10, fontweight="bold", va="top"); fig.text(0.004, 0.425, "b", fontsize=10, fontweight="bold", va="top")
    save(fig, "fig8_composites")


# ---------------------------------------------------------------------------------------------- figures redrawn from 50
def _patch(name):
    f50.panel = panel; f50.save = lambda fig, n: save(fig, name); mpl.rcParams.update(RC)


def fig2():
    _patch("fig2_design"); f50.RC = RC; f50.fig1()


def fig5():
    _patch("fig5_average"); f50.fig2()


def fig6():
    import inspect
    src = inspect.getsource(f50.fig3); ns = dict(q=q, s=s); exec("def rows():\n" + src[src.index("\n") + 1:src.index("    fig = plt.figure")] + "    return G, q(P)\n", ns); G, main = ns["rows"]()  # the same list of checks as the earlier figure
    fig = plt.figure(figsize=(180 * MM, 128 * MM)); half = (G[:4], G[4:]); S_ = lambda x: x.replace("(Daymet, April–October 2015–2020)", "(Daymet)").replace("(same April–October rules)", "(April–October)").replace("(cells with ≥ 15 pairs in both)", "(≥ 15 pairs in both)").replace("Confirmed wetting, < 1 mm from $t_0$ to $t_b$, ≥ 8 pairs", "< 1 mm from $t_0$ to $t_b$, ≥ 8 pairs").replace(" as reference", "")
    for h, GG in enumerate(half):
        x0 = 0.502 * h; a = fig.add_axes([x0 + 0.228, 0.115, 0.117, 0.845]); tr = a.get_yaxis_transform(); L, N, T = -1.86, 1.47, 1.07; y = 0.0; a.axvline(main[0], color=CROP, lw=0.8, ls=(0, (1.2, 1.6)), zorder=1); bench(a); ref1(a); rules(a)
        for gi, (g, rows) in enumerate(GG):
            a.text(L, y, S_(g), transform=tr, fontsize=7.8, fontweight="bold", va="center"); y -= 1
            for lab, v, main_ in rows:
                c = CROP if main_ else INK; a.text(L + 0.06, y, S_(lab), transform=tr, fontsize=7.2, va="center"); mark(a, y, *v[:3], color=c, ms=4.6, lw=1.3); a.text(T, y, fmt(v), transform=tr, fontsize=7, va="center"); y -= 1
            y -= 0.35
        a.set_ylim(-22.6, 0.75); a.set_xlim(0.87, 1.40); a.set_xticks([1.0, 1.2, 1.4]); a.set_yticks([]); a.spines["left"].set_visible(False); a.set_xlabel("$k$ ratio, crop / grass")
        for xx, tx, ha in ((L, "Check", "left"), (T, "ratio (95% CI)", "left")):
            a.text(xx, 1.012, tx, transform=a.transAxes, fontsize=7.4, va="bottom", ha=ha, color=INK2)
        a.plot([L, 2.30], [1.007] * 2, transform=a.transAxes, color=INK, lw=0.8, clip_on=False)
    fig.legend(handles=[Line2D([], [], color=INK, marker="o", mfc=INK, ms=4.6, lw=1.3, label="interval excludes 1"), Line2D([], [], color=INK, marker="o", mfc="white", ms=4.6, lw=1.3, label="interval includes 1"), Line2D([], [], color=CROP, lw=0.9, ls=(0, (1.2, 1.6)), marker="o", mfc=CROP, ms=4.6, label="main estimate"), Patch(fc=BAND, label="structural benchmark")], loc="lower center", bbox_to_anchor=(0.5, -0.008), ncol=4, fontsize=7.3, handlelength=1.9, columnspacing=2)
    save(fig, "fig6_checks")


def fig11():
    _patch("fig11_lst"); f50.fig6()


# ---------------------------------------------------------------------------------------------- 8 evaporative demand
def fig7():
    fig = plt.figure(figsize=(180 * MM, 150 * MM)); src = [("DCA main", "DCA product"), ("SCA-H", "SCA-H"), ("SCA-V", "SCA-V"), ("TB-V", "TB, V pol."), ("TB-H", "TB, H pol.")]
    GR = [("VPD low", "L", VC["low"], "o"), ("VPD mid", "M", VC["mid"], "o"), ("VPD high", "H", VC["high"], "o"), ("VPD high, outside box", "H*", INK, "s")]; x0, w, gap = 0.080, 0.166, 0.0185
    for i, (k, lab) in enumerate(src):
        a = fig.add_axes([x0 + i * (w + gap), 0.600, w, 0.325]); bench(a, True); ref1(a, True); rules(a, "y"); vs = [m("V", f"{k}, {g}") for g, *_ in GR]
        a.plot(range(3), [v[0] for v in vs[:3]], color=INK3, lw=0.9, zorder=3)
        for j, (v, (_, _, c, mk)) in enumerate(zip(vs, GR)):
            mark(a, j, *v[:3], color=c, horizontal=False, marker=mk, ms=6 if mk == "o" else 5, lw=1.6); a.text(j, v[2] + 0.012, f"{v[0]:.2f}", fontsize=7.2, ha="center", va="bottom", color=INK)
        a.set_xlim(-0.6, 3.6); a.set_ylim(0.87, 1.50); a.set_yticks([0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5]); a.set_xticks(range(4)); a.set_xticklabels([g[1] for g in GR]); a.set_title(lab, fontsize=8, loc="center", pad=3)
        if i:
            a.set_yticklabels([]); a.spines["left"].set_visible(False); a.tick_params(axis="y", length=0)
        else:
            a.set_ylabel("Wet-stage $k$ ratio,\ncropland / grassland")
    panel(fig, 0.004, 0.992, "a", "Contrast by VPD tercile, retrieval and brightness temperature")
    b = fig.add_axes([0.080, 0.130, 0.395, 0.345]); ref1(b, True, 0); rules(b, "y")
    for i, (sn, lab) in enumerate((("all seasons", "All"), ("spring", "Apr–May"), ("summer", "Jun–Aug"), ("autumn", "Sep–Oct"))):
        es = [m("V", f"LST excess, {sn}, {g}") for g in ("VPD low", "VPD mid", "VPD high")]; b.plot([i * 4 + j for j in range(3)], [v[0] for v in es], color=INK3, lw=0.9, zorder=3)
        for j, v in enumerate(es):
            mark(b, i * 4 + j, *v[:3], color=VC[("low", "mid", "high")[j]], horizontal=False, ref=0, ms=5.6, lw=1.6)
        b.text(i * 4 + 1, -0.115, lab, transform=b.get_xaxis_transform(), ha="center", va="top", fontsize=7.6)
        if i:
            b.axvline(i * 4 - 1, color=RULE, lw=0.6)
    b.set_xlim(-0.9, 14.9); b.set_ylim(-0.12, 0.78); b.set_yticks([0, 0.2, 0.4, 0.6]); b.set_xticks([i * 4 + j for i in range(4) for j in range(3)]); b.set_xticklabels(["L", "M", "H"] * 4); b.set_ylabel("Excess LST re-warming,\ncrop − grass (K d$^{\\mathrm{−1}}$)")
    panel(fig, 0.004, 0.528, "b", "MODIS re-warming after rain")
    for k, (v, lab) in enumerate((("vpdmax", "maximum VPD"), ("tmean", "mean temperature"))):
        c = fig.add_axes([0.575 + 0.218 * k, 0.130, 0.200, 0.345]); bench(c, True); ref1(c, True); rules(c, "y")
        for scope, dx, mk in (("all", -0.13, "o"), ("within region", 0.13, "s")):
            rr = [s(f"tercile {t} of {v} ({scope})") for t in ("low", "mid", "high")]; c.plot(np.arange(3) + dx, [x[0] for x in rr], color=CROP if mk == "o" else INK, lw=0.9, alpha=0.5, zorder=3)
            for i, x in enumerate(rr):
                mark(c, i + dx, *x[:3], color=CROP if mk == "o" else INK, horizontal=False, marker=mk, ms=5.2 if mk == "o" else 4.6, lw=1.4)
        c.set_xlim(-0.5, 2.5); c.set_ylim(0.86, 1.32); c.set_yticks([0.9, 1.0, 1.1, 1.2, 1.3]); c.set_xticks(range(3)); c.set_xticklabels(["L", "M", "H"]); c.set_xlabel(f"Tercile of {lab}", labelpad=2)
        if k:
            c.set_yticklabels([]); c.spines["left"].set_visible(False); c.tick_params(axis="y", length=0)
        else:
            c.set_ylabel("DCA $k$ ratio", labelpad=1); c.legend(handles=[Line2D([], [], color=CROP, marker="o", mfc=CROP, ms=4.8, lw=1.3, label="across sample"), Line2D([], [], color=INK, marker="s", mfc=INK, ms=4.4, lw=1.3, label="within regions")], loc="upper left", bbox_to_anchor=(-0.03, 1.03), fontsize=7.2, handlelength=1.5, labelspacing=0.25)
    panel(fig, 0.505, 0.528, "c", "Across the sample and within regions")
    han = [Line2D([], [], color=VC[k], marker="o", mfc=VC[k], ms=5, lw=1.5, label=f"{t}: {VL[k].split('(')[1][:-1]}") for k, t in (("low", "L"), ("mid", "M"), ("high", "H"))] + [Line2D([], [], color=INK, marker="s", mfc=INK, ms=4.6, lw=1.5, label="H*: H without 30–36° N, 100–104° W"), Line2D([], [], color=INK2, lw=0.9, ls=(0, (3.5, 2)), label="benchmark (95% band)")]
    fig.legend(handles=han, loc="lower center", bbox_to_anchor=(0.5, -0.006), ncol=5, fontsize=7.1, handlelength=1.6, columnspacing=1.3); save(fig, "fig7_demand")


# ---------------------------------------------------------------------------------------------- 9 influence and moderators
def fig9():
    inf = pd.read_csv(PROC / "fig_influence.csv"); st, gp = states(); fig = plt.figure(figsize=(180 * MM, 116 * MM)); full = inf.ratio_all.iloc[0]
    ax = fig.add_axes([0.004, 0.010, 0.470, 0.905]); st.plot(ax=ax, color="#f3f3f1", edgecolor="#c4c4c4", lw=0.4, zorder=0); dv = inf.ratio_without - full; norm = mpl.colors.TwoSlopeNorm(vmin=-0.018, vcenter=0, vmax=0.018)
    for (_, r), v in zip(inf.iterrows(), dv):
        ax.add_patch(Polygon(ring(r.lon2, r.lon2 + 2, r.lat2, r.lat2 + 2, 5070), closed=True, fc=VIK(norm(-v)), ec="white", lw=0.7, zorder=2))
    to = Transformer.from_crs(4326, 5070, always_xy=True); gp.boundary.plot(ax=ax, color=INK2, lw=0.7, zorder=4); ax.add_patch(Polygon(ring(-104, -100, 30, 36, 5070), closed=True, fill=False, ec=INK, lw=1.2, ls=(0, (4, 2)), zorder=6))
    for _, r in inf.head(2).iterrows():
        x, y = to.transform(r.lon2 + 1, r.lat2 + 1); ax.text(x, y, f"{r.ratio_without:.3f}", fontsize=6.6, ha="center", va="center", zorder=8, color="white", fontweight="bold")
    ax.set_xlim(-2.12e6, 0.62e6); ax.set_ylim(0.24e6, 3.08e6); ax.set_aspect("equal", anchor="NW"); ax.axis("off")
    cax = ax.inset_axes([0.02, 0.10, 0.34, 0.024]); cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=VIK), cax=cax, orientation="horizontal", ticks=[-0.015, 0, 0.015]); cb.set_ticklabels(["−0.015", "0", "+0.015"]); cb.outline.set_linewidth(0.4); cb.ax.tick_params(length=2, pad=1.5, labelsize=7.2); cax.set_title("pull of the block on\nthe ratio of 1.075", fontsize=7.4, loc="left", pad=3, linespacing=1.15)
    panel(fig, 0.004, 0.992, "a", "Leave-one-block-out influence")
    b = fig.add_axes([0.690, 0.615, 0.300, 0.295]); ref1(b); rules(b); T = "shrub share of grass-type area"; J = f"joint [VPD + {T} + log pairs]"
    R = [("VPD", "maximum VPD"), (T, "shrubland share"), ("log pairs", "log number of pairs")]
    for i, (k, lab) in enumerate(R):
        e1, e2 = m("M", f"T x {k}"), m("M", f"{J}: T x {k}"); mark(b, 2 - i + 0.15, *e1[:3], color=INK3, ms=5, lw=1.4); mark(b, 2 - i - 0.15, *e2[:3], color=CROP, ms=5, lw=1.4, marker="s"); b.text(-0.04, 2 - i, lab, transform=b.get_yaxis_transform(), ha="right", va="center", fontsize=7.6)
    b.set_ylim(-0.6, 2.6); b.set_yticks([]); b.spines["left"].set_visible(False); b.set_xlim(0.89, 1.18); b.set_xticks([0.9, 1.0, 1.1]); b.set_xlabel("Change of the $k$ ratio per SD")
    b.legend(handles=[Line2D([], [], color=INK3, marker="o", mfc=INK3, ms=4.8, lw=1.4, label="alone"), Line2D([], [], color=CROP, marker="s", mfc=CROP, ms=4.6, lw=1.4, label="jointly")], loc="lower right", bbox_to_anchor=(1.02, -0.02), fontsize=7.2, handlelength=1.5)
    panel(fig, 0.500, 0.992, "b", "Moderators of the contrast")
    c = fig.add_axes([0.565, 0.150, 0.425, 0.305]); bench(c, True); ref1(c, True); rules(c, "y")
    rows = [("≥ 15", q("k wet stage, Mar-Nov (primary)"), CROP)] + [(f"≥ {k}", s(f"at least {k} wet-stage pairs per cell"), CROP) for k in (20, 30, 40, 60, 80)]; reg = [("outside", m("R", "DCA main, outside box"), INK), ("inside", m("R", "DCA main, box"), INK)]; xs = list(range(6)) + [7.2, 8.4]
    for x, (lab, v, col) in zip(xs, rows + reg):
        mark(c, x, *v[:3], color=col, horizontal=False, ms=5.4, lw=1.5, marker="o" if col == CROP else "s")
    c.plot(xs[:6], [r_[1][0] for r_ in rows], color=CROP, lw=0.9, alpha=0.5, zorder=3); c.axvline(6.1, color=RULE, lw=0.6); c.set_xlim(-0.6, 9.0); c.set_ylim(0.88, 1.40); c.set_yticks([0.9, 1.0, 1.1, 1.2, 1.3, 1.4]); c.set_xticks(xs); c.set_xticklabels([f"{l}\n{v[3]:,}" for l, v, _ in rows + reg], fontsize=6.9, linespacing=1.3)
    c.text(7.8, -0.265, "30–36° N,\n100–104° W", transform=c.get_xaxis_transform(), ha="center", va="top", fontsize=7.2, linespacing=1.1); c.text(2.5, -0.265, "minimum wet-stage pairs per cell\n(below: cells)", transform=c.get_xaxis_transform(), ha="center", va="top", fontsize=7.2, linespacing=1.1); c.set_ylabel("DCA $k$ ratio", labelpad=1)
    panel(fig, 0.500, 0.528, "c", "Number of pairs and region"); save(fig, "fig9_influence")


# ---------------------------------------------------------------------------------------------- 10 crop calendar
def fig10():
    types = [("winter", "Winter small\ngrains"), ("summer", "Summer row\ncrops"), ("spring", "Spring small\ngrains"), ("fallow", "Fallow\nand idle"), ("alfalfa", "Alfalfa")]; bare = {"winter": ((8, 10),), "summer": ((4, 5), (10, 10)), "spring": ((9, 10),)}
    fig = plt.figure(figsize=(180 * MM, 122 * MM)); a = fig.add_axes([0.098, 0.165, 0.560, 0.745]); norm = mpl.colors.TwoSlopeNorm(vmin=np.log(0.5), vcenter=0, vmax=np.log(1.6))
    for i, (t, lab) in enumerate(types):
        for j, mo in enumerate(range(4, 11)):
            v = RE.loc[f"{t} vs grassland only, month {mo:02d}"]; e, lo, hi = float(v.ratio), float(v.ci_lo), float(v.ci_hi); col = VIK(norm(np.log(e))); sig = lo > 1 or hi < 1; sim = v.sim_lo > 1 or v.sim_hi < 1; tc = "white" if 0.2126 * col[0] + 0.7152 * col[1] + 0.0722 * col[2] < 0.48 else INK
            a.add_patch(FancyBboxPatch((j - 0.455, i - 0.455), 0.91, 0.91, boxstyle="round,pad=0,rounding_size=0.07", fc=col, ec="black" if sim else "none", lw=2.0, zorder=5 if sim else 1)); a.text(j, i - 0.12, f"{e:.2f}" + ("*" if sig else ""), ha="center", va="center", fontsize=9, color=tc, fontweight="bold" if sig else "normal", zorder=6); a.text(j, i + 0.15, f"{lo:.2f}–{hi:.2f}", ha="center", va="center", fontsize=6.5, color=tc, zorder=6)
        for w0, w1 in bare.get(t, ()):
            a.plot([w0 - 4 - 0.34, w1 - 4 + 0.34], [i + 0.345] * 2, color="#ffd23f", lw=2.2, solid_capstyle="round", zorder=7, path_effects=[pe.Stroke(linewidth=3.4, foreground="black"), pe.Normal()])
    a.set_xlim(-0.5, 6.5); a.set_ylim(4.5, -0.5); a.set_xticks(range(7)); a.set_xticklabels(["Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct"]); a.set_yticks(range(5)); a.set_yticklabels([l for _, l in types], linespacing=1.15); a.tick_params(length=0)
    for sp in a.spines.values():
        sp.set_visible(False)
    a.set_xlabel("Month of the wetting", labelpad=3); panel(fig, 0.004, 0.990, "a", "Ratio to grassland/pasture by month (95% CI)")
    cax = fig.add_axes([0.098, 0.052, 0.235, 0.015]); cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=VIK), cax=cax, orientation="horizontal"); tk = [0.5, 0.6, 0.8, 1.0, 1.25, 1.6]; cb.set_ticks(np.log(tk)); cb.set_ticklabels([f"{x:g}" for x in tk]); cb.ax.minorticks_off(); cb.outline.set_linewidth(0.4); cb.ax.tick_params(length=2, pad=1.5, labelsize=7.1); cax.text(0, 1.5, "slower than grass", transform=cax.transAxes, fontsize=7.1, va="bottom"); cax.text(1, 1.5, "faster", transform=cax.transAxes, fontsize=7.1, ha="right", va="bottom")
    han = [Line2D([], [], color="none", marker="$\\mathbf{*}$", mfc=INK, mec="none", ms=5, label="pointwise 95% interval excludes 1"), Patch(fc="none", ec="black", lw=2.0, label="simultaneous band (35 estimates) excludes 1"), Line2D([], [], color="#ffd23f", lw=2.2, path_effects=[pe.Stroke(linewidth=3.4, foreground="black"), pe.Normal()], label="bare soil or stubble (Great Plains calendar)")]
    fig.legend(handles=han, loc="lower left", bbox_to_anchor=(0.352, 0.004), fontsize=7.1, handlelength=1.6, labelspacing=0.35)
    b = fig.add_axes([0.690, 0.165, 0.300, 0.745]); ref1(b); rules(b); o = {"k_wet_MAM": ("Mar–May", "#7fb069"), "k_wet_JJA": ("Jun–Aug", "#c8551b"), "k_wet_SON": ("Sep–Nov", "#6b4e9b")}
    for i, (t, _) in enumerate(types):
        for k, (oc, (lab, col)) in enumerate(o.items()):
            mark(b, i + (k - 1) * 0.24, *q(SEAS[oc].format(t=t))[:3], color=col, ms=5, lw=1.5)
    b.set_ylim(4.5, -0.5); b.set_xscale("log"); b.set_xlim(0.36, 1.75); b.set_xticks([0.4, 0.6, 0.8, 1, 1.25, 1.6]); b.set_xticklabels(["0.4", "0.6", "0.8", "1", "1.25", "1.6"]); b.minorticks_off(); b.set_yticks([]); b.spines["left"].set_visible(False); b.set_xlabel("$k$ ratio, crop type / grassland/pasture", labelpad=3)
    b.legend(handles=[Line2D([], [], color=c_, marker="o", mfc=c_, ms=4.8, lw=1.5, label=l_) for l_, c_ in o.values()], loc="lower right", bbox_to_anchor=(1.02, 0.0), fontsize=7.2, handlelength=1.5, frameon=True, facecolor="white", edgecolor="none", framealpha=0.9); panel(fig, 0.680, 0.990, "b", "By season"); save(fig, "fig10_crops")


# ---------------------------------------------------------------------------------------------- 12 in-situ records
def fig12():
    ins = pd.read_csv(PROC / "insitu_check.csv"); ne = pd.read_csv(PROC / "neon_pairs.csv"); ef = pd.read_csv(PROC / "fig_neon_ef.csv"); fig = plt.figure(figsize=(180 * MM, 112 * MM))
    a = fig.add_axes([0.290, 0.560, 0.235, 0.350]); ref1(a); rules(a); a.axvspan(1.011, 1.135, color=CROP, alpha=0.13, lw=0, zorder=0); a.axvline(1.075, color=CROP, lw=0.9, ls=(0, (1.2, 1.6)), zorder=1); y = 0
    for oc, lab in (("k5_wet", "whole wet stage"), ("k5_early", "first pairs after rain")):
        a.text(-1.10, y, lab, transform=a.get_yaxis_transform(), fontsize=7.6, fontweight="bold", va="center"); y -= 1
        for ctl, cl in (("-", "no covariates"), ("ppt+vpdmax+tmean", "climate"), ("ppt+vpdmax+tmean+sand+clay", "climate and texture")):
            r = ins[(ins.outcome == oc) & (ins.controls == ctl)].iloc[0]; mark(a, y, r.ratio, r.ci_lo, r.ci_hi, color=INK, ms=5, lw=1.4); a.text(-1.05, y, cl, transform=a.get_yaxis_transform(), fontsize=7.4, va="center"); a.text(-0.05, y, f"{int(r.n_crop)} / {int(r.n_grass)}", transform=a.get_yaxis_transform(), fontsize=7.2, va="center", ha="right"); y -= 1
        y -= 0.3
    a.text(-0.05, 0.75, "crop / grass", transform=a.get_yaxis_transform(), fontsize=7, ha="right", va="center", color=INK2); a.set_ylim(y + 0.7, 0.6); a.set_xlim(0.66, 1.24); a.set_xticks([0.7, 0.8, 0.9, 1, 1.1, 1.2]); a.set_yticks([]); a.spines["left"].set_visible(False); a.set_xlabel("Station $k$ ratio, crop / grass (5 cm)"); panel(fig, 0.004, 0.992, "a", "SCAN and USCRN stations")
    b = fig.add_axes([0.665, 0.560, 0.325, 0.350]); ref1(b); rules(b); y = 0
    for pr, pl in (("KONA/KONZ", "Konza"), ("STER/CPER", "Sterling–Central Plains")):
        b.text(-0.30, y, pl, transform=b.get_yaxis_transform(), fontsize=7.6, fontweight="bold", va="center"); y -= 1
        for sn in ("spring", "summer", "autumn", "all"):
            for mt, dy, col, mk in (("k early (ratio)", 0.17, "#7a9cc6", "o"), ("k late (ratio)", -0.17, INK, "s")):
                r = ne[(ne.pair == pr) & (ne.season == sn) & (ne.metric == mt)].iloc[0]; mark(b, y + dy, r.est, r.ci_lo, r.ci_hi, color=col, ms=4.6, lw=1.3, marker=mk)
            b.text(-0.27, y, sn if sn != "all" else "all seasons", transform=b.get_yaxis_transform(), fontsize=7.4, va="center"); y -= 1
        y -= 0.25
    b.set_xscale("log"); b.set_xlim(0.19, 3.2); b.set_xticks([0.25, 0.5, 1, 2]); b.set_xticklabels(["0.25", "0.5", "1", "2"]); b.minorticks_off(); b.set_ylim(y + 0.7, 0.6); b.set_yticks([]); b.spines["left"].set_visible(False); b.set_xlabel("Tower-site $k$ ratio, crop / grass (top sensors)"); b.legend(handles=[Line2D([], [], color="#7a9cc6", marker="o", mfc="#7a9cc6", ms=4.6, lw=1.3, label="early pairs"), Line2D([], [], color=INK, marker="s", mfc=INK, ms=4.4, lw=1.3, label="late pairs")], loc="lower left", bbox_to_anchor=(0.25, 0.995), ncol=2, fontsize=7.2, handlelength=1.5, columnspacing=1.0, borderpad=0.1); panel(fig, 0.553, 0.992, "b", "NEON site pairs: soil moisture")
    for i, sn in enumerate(("spring", "summer", "autumn")):
        c = fig.add_axes([0.075 + 0.312 * i, 0.110, 0.290, 0.290]); rules(c, "y")
        for site, col, mk, dx in (("KONZ", GRASS, "o", -0.06), ("KONA", CROP, "s", 0.06)):
            v = ef[(ef.site == site) & (ef.season == sn)].sort_values("day"); c.plot(v.day + dx, v.EF, color=col, lw=1.4, zorder=3)
            for _, r in v.iterrows():
                c.plot([r.day + dx] * 2, [r.lo, r.hi], color=col, lw=1.1, zorder=3); c.plot(r.day + dx, r.EF, mk, ms=4.6, mfc=col, mec="white", mew=0.6, zorder=4)
        c.set_xlim(-0.4, 5.4); c.set_ylim(0.2, 1.0); c.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0]); c.set_title(sn.capitalize(), fontsize=8, loc="center", pad=2)
        if i:
            c.set_yticklabels([]); c.spines["left"].set_visible(False); c.tick_params(axis="y", length=0)
        else:
            c.set_ylabel("Midday evaporative fraction"); c.legend(handles=[Line2D([], [], color=GRASS, marker="o", mfc=GRASS, mec="white", ms=5, lw=1.4, label="KONZ (tallgrass prairie)"), Line2D([], [], color=CROP, marker="s", mfc=CROP, mec="white", ms=5, lw=1.4, label="KONA (cropland)")], loc="lower left", fontsize=7.2, handlelength=1.6, borderpad=0.1)
    fig.text(0.53, 0.008, "Days after the wetting", ha="center", fontsize=8); panel(fig, 0.004, 0.462, "c", "Konza: evaporative fraction after rain"); save(fig, "fig12_insitu")


# ---------------------------------------------------------------------------------------------- 13 HYDRUS-1D
def fig13():
    th = pd.read_csv(PROC / "fig_hydrus_theta.csv"); fig = plt.figure(figsize=(180 * MM, 196 * MM))
    S = [("G", "r", "Grassland", GRASS, "-"), ("Hc", "c", "Compacted Ap under grass", "#7fa8cc", (0, (4, 1.5))), ("B0", "c", "Bare, grass history", "#e39a5b", (0, (4, 1.5))), ("B0", "r", "Bare, own history", CROP, "-"), ("NT", "r", "No-till with residue", GREEN, "-")]
    for i, (so, sl) in enumerate((("siltloam", "Silt loam"), ("loam", "Loam"), ("sandyloam", "Sandy loam"))):
        a = fig.add_axes([0.070 + 0.312 * i, 0.765, 0.292, 0.190]); rules(a, "y")
        for sc, h, lab, col, ls in S:
            v = th[(th.soil == so) & (th.season == "spring") & (th.scn == sc) & (th["hist"] == h) & (th.day <= 8)]
            if sc in ("G", "B0") and h == "r":
                a.fill_between(v.day, v.p25, v.p75, color=col, alpha=0.15, lw=0, zorder=1)
            a.plot(v.day, v.p50, color=col, lw=1.7, ls=ls, zorder=4, label=lab); a.plot(v.day, v.p50, "o", ms=2.8, mfc=col, mec="white", mew=0.4, zorder=5)
        a.set_xlim(-0.2, 8.2); a.set_ylim(0.06, 0.41); a.set_xticks(range(0, 9, 2)); a.set_yticks([0.1, 0.2, 0.3, 0.4]); a.set_title(sl, fontsize=8.2, loc="center", pad=2)
        if i:
            a.set_yticklabels([]); a.spines["left"].set_visible(False); a.tick_params(axis="y", length=0)
        else:
            a.set_ylabel("θ, 0–5 cm (m$^{\\mathrm{3}}$ m$^{\\mathrm{−3}}$)")
        if i == 1:
            a.set_xlabel("Days after 25 mm of rain (06:00)", labelpad=2)
    fig.legend(*fig.axes[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(0.53, 0.726), ncol=5, fontsize=7.3, handlelength=2.2, columnspacing=1.4)
    panel(fig, 0.004, 0.996, "a", "Soil moisture of the top 5 cm, spring (median of 99 draws; shading 25–75%)")
    _patch("x"); runs = pd.read_csv(PROC / "hydrus_rev_runs.csv"); con = pd.read_csv(PROC / "hydrus_rev_contrasts.csv"); runs, con = runs[runs.draw > 0], con[con.draw > 0]
    b = fig.add_axes([0.070, 0.095, 0.300, 0.530]); x = runs[(runs.soil == "silt loam") & (runs.season == "spring")]; CE, CR, CD = "#e3a33a", GREEN, GRASS
    for i, (sc, h, lab) in enumerate((("G", "realistic", "Grass"), ("Hc", "controlled", "Compact\nAp, grass"), ("B0", "controlled", "Bare,\ngrass\nhistory"), ("B0", "realistic", "Bare,\nown\nhistory"))):
        v = x[(x.scn == sc) & (x["hist"] == h)][["dS_3d", "E_3d", "q5_3d", "RWU5_3d"]].mean(); bot = 0.0
        for val, col, tc in ((v.E_3d, CE, INK), (v.RWU5_3d, CR, "white"), (max(v.q5_3d, 0), CD, "white")):
            if val > 0.001:
                b.bar(i, val, bottom=bot, color=col, width=0.66, ec="white", lw=1.0, zorder=2)
                if val > 0.5:
                    b.text(i, bot + val / 2, f"{val:.1f}", ha="center", va="center", fontsize=7.6, color=tc, zorder=4)
                bot += val
        if v.q5_3d < 0:
            b.bar(i, v.q5_3d, color="white", width=0.66, ec=CD, lw=0.9, hatch="/////", zorder=2); b.text(i, v.q5_3d / 2, f"{v.q5_3d:.1f}".replace("-", "−"), ha="center", va="center", fontsize=7.6, zorder=4, bbox=dict(fc="white", ec="none", pad=0.8))
        net = -v.dS_3d; b.plot([i - 0.42, i + 0.42], [net, net], color="black", lw=2.2, zorder=6, solid_capstyle="butt"); halo(b.text(i + 0.34, net + 0.14, f"{net:.1f}", ha="left", va="bottom", fontsize=8, fontweight="bold", zorder=7), 2.4)
        b.text(i, -4.95, lab, ha="center", va="top", fontsize=7.2, linespacing=1.05)
    b.axhline(0, color=INK2, lw=0.8, zorder=3); rules(b, "y"); b.set_xlim(-0.5, 3.9); b.set_ylim(-4.8, 12.4); b.set_yticks(range(-4, 13, 2)); b.set_yticklabels([str(v).replace("-", "−") for v in range(-4, 13, 2)]); b.set_xticks([]); b.spines["bottom"].set_visible(False); b.set_ylabel("Water of the 0–5 cm layer, days 0–3 (mm)", labelpad=1)
    fig.legend(handles=[Patch(fc=CE, label="evaporation"), Patch(fc=CR, label="root uptake"), Patch(fc=CD, label="drainage through 5 cm"), Patch(fc="white", ec=CD, hatch="/////", label="upward supply"), Line2D([], [], color="black", lw=2.2, label="net loss")], loc="lower left", bbox_to_anchor=(0.004, -0.003), ncol=3, fontsize=7.1, handlelength=1.4, columnspacing=0.9, labelspacing=0.3)
    panel(fig, 0.004, 0.664, "b", "Water balance, silt loam")
    c = fig.add_axes([0.612, 0.095, 0.262, 0.530]); R = [("spring", "Hc", "Compacted Ap, grass"), ("spring", "H", "Loosened Ap, grass"), ("spring", "B0", "Strictly bare"), ("spring", "Bc", "Compacted Ap, bare"), ("spring", "CT0", "Tilled Ap, bare"), ("spring", "NT", "No-till, residue"), ("autumn", "SB", "Stubble"), ("autumn", "SBt", "Stubble, tilled"), ("summer", "CS", "Row crop, closed canopy")]
    bench(c); c.axvspan(0.980, 1.205, color=CROP, alpha=0.10, lw=0, zorder=0); ref1(c); rules(c); y, tr, last = 0.0, c.get_yaxis_transform(), None; MK = {"sandy loam": "^", "loam": "o", "silt loam": "s"}
    for sea, sc, lab in R:
        if sea != last:
            if last:
                y -= 0.10; c.plot([-0.72, 1.40], [y + 0.45] * 2, transform=tr, color="#cfcfcf", lw=0.5, clip_on=False)
            c.text(-0.72, y, sea.capitalize(), transform=tr, va="center", fontsize=7.8, fontweight="bold"); y -= 0.80
        last = sea; both = sc not in ("Hc", "H", "CS"); c.text(-0.68, y - (0.21 if both else 0), lab, transform=tr, va="center", fontsize=7.5)
        for h, col, dy in (("controlled", INK2, 0.0), ("realistic", CROP, -0.42)):
            if sc in ("Hc", "H") and h == "realistic" or sc == "CS" and h == "controlled":
                continue
            g = con[(con.season == sea) & (con.scn == sc) & (con["hist"] == h)]; v = np.exp(g.lr_k_post.dropna()); p5, p25, p75, p95 = np.percentile(v, [5, 25, 75, 95]); yy = y + (dy if both else 0); c.plot([p5, p95], [yy, yy], color=col, lw=0.9, zorder=3); c.add_patch(Rectangle((p25, yy - 0.14), p75 - p25, 0.28, fc=col, ec="none", alpha=0.35, zorder=3)); med = np.exp(g.groupby("soil").lr_k_post.median())
            for so, mk in MK.items():
                c.plot(med[so], yy, mk, ms=4, mfc="white", mec=col, mew=1.0, zorder=5)
            c.text(1.03, yy, f"{med.min():.2f}–{med.max():.2f}", transform=tr, va="center", fontsize=7.3, color=col)
        y -= 1.18 if both else 0.85
    c.set_ylim(y + 0.35, 0.45); c.set_xscale("log"); c.set_xlim(0.36, 2.75); c.set_xticks([0.4, 0.6, 0.8, 1, 1.4, 2]); c.set_xticklabels(["0.4", "0.6", "0.8", "1", "1.4", "2"]); c.minorticks_off(); c.set_yticks([]); c.spines["left"].set_visible(False); c.set_xlabel("Post-change wet-stage $k$, ratio to grass", labelpad=2); c.text(1.03, 1.0, "medians of\nthe 3 soils", transform=c.transAxes, fontsize=7.1, color=INK2, va="bottom", linespacing=1.1)
    fig.legend(handles=[Line2D([], [], color=INK2, lw=4, alpha=0.6, label="grass history"), Line2D([], [], color=CROP, lw=4, alpha=0.6, label="own history")] + [Line2D([], [], ls="", marker=mk, mfc="white", mec=INK, ms=4, label=so) for so, mk in MK.items()] + [Patch(fc=BAND, label="benchmark"), Patch(fc=CROP, alpha=0.15, label="SMAP, VPD terciles")], loc="lower left", bbox_to_anchor=(0.408, -0.003), ncol=4, fontsize=7.1, handlelength=1.3, columnspacing=0.9, labelspacing=0.3)
    panel(fig, 0.408, 0.664, "c", "Response of the loss rate by scenario"); save(fig, "fig13_hydrus")


# ---------------------------------------------------------------------------------------------- graphical abstract
def fig0():
    rng = np.random.default_rng(4); fig = plt.figure(figsize=(180 * MM, 78 * MM)); ax = fig.add_axes([0.005, 0.015, 0.535, 0.860]); draw_profiles(ax, rng)
    fig.text(0.272, 0.975, "Cultivation changes soil structure and cover together", fontsize=8.6, fontweight="bold", ha="center", va="top"); fig.text(0.785, 0.975, "Satellite drydowns respond to evaporative demand", fontsize=8.6, fontweight="bold", ha="center", va="top")
    b = fig.add_axes([0.625, 0.185, 0.360, 0.640]); bench(b, True); ref1(b, True); rules(b, "y"); vs = [m("V", f"DCA main, VPD {k}") for k in ("low", "mid", "high")]; b.plot(range(3), [v[0] for v in vs], color=INK3, lw=1.2, zorder=3)
    for i, (v, k) in enumerate(zip(vs, ("low", "mid", "high"))):
        mark(b, i, *v[:3], color=VC[k], horizontal=False, ms=9, lw=2.6); b.text(i + 0.11, v[0] + 0.014, f"{v[0]:.2f}", fontsize=9, fontweight="bold", color=VC[k], va="bottom")
    b.text(2.52, 0.925, "structural benchmark: 0.95", fontsize=7.6, va="center", ha="right", color=INK2); b.set_xlim(-0.4, 2.55); b.set_ylim(0.88, 1.31); b.set_yticks([0.9, 1.0, 1.1, 1.2, 1.3]); b.set_xticks(range(3)); b.set_xticklabels(["low", "middle", "high"], fontsize=8.4); b.set_xlabel("Vapour pressure deficit (terciles, 12,179 SMAP cells)", fontsize=8.4); b.set_ylabel("Loss rate after rain,\ncropland / grassland", fontsize=8.4); save(fig, "graphical_abstract")


if __name__ == "__main__":
    F = {k[3:]: v for k, v in list(globals().items()) if k.startswith("fig") and k[3:].isdigit()}
    for w in sys.argv[1:] or sorted(F, key=int):
        F[w]()
