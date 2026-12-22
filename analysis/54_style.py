"""Shared look of the article figures: 150 mm wide, 8 pt text at final size, panel letters with a take-away title,
rounded text boxes with arrows, and the direction of the ratio written on every panel that shows it."""
import importlib.util, sys
from pathlib import Path
import cmcrameri.cm as cmc, geopandas as gpd, matplotlib as mpl, matplotlib.patheffects as pe, matplotlib.pyplot as plt, numpy as np, pandas as pd
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, Patch, PathPatch, Polygon, Rectangle
from matplotlib.path import Path as MPath
from pyproj import Transformer
sys.path.insert(0, str(Path(__file__).parent))
_s = importlib.util.spec_from_file_location("f50", Path(__file__).parent / "50_figures.py"); f50 = importlib.util.module_from_spec(_s); _s.loader.exec_module(f50)
PROC, ROOT, FIG, MM, BM = f50.PROC, f50.ROOT, f50.FIG, f50.MM, f50.BM
q, s, m, RE, SE, polys, ring = f50.q, f50.s, f50.m, f50.RE, f50.SE, f50.polys, f50.ring
W = 150.0
CROP, GRASS, GREEN, GOLD = "#c4501b", "#1d6a96", "#3f8f5b", "#e0a030"
CROPL, GRASSL, GREENL, GOLDL, PAPER = "#fbece3", "#e6f0f6", "#e8f3ea", "#fdf4df", "#f6f5f2"
INK, INK2, INK3, RULE, BAND = "#1a1a1a", "#4d4d4d", "#8f8f8f", "#e6e6e6", "#d5d8da"
VC = {"low": "#e2ab36", "mid": "#d9742b", "high": "#8f2420"}
VN = {"low": "Low demand", "mid": "Middle demand", "high": "High demand"}
VR = {"low": "VPD < 14.6 hPa", "mid": "14.6–19.6 hPa", "high": "VPD > 19.6 hPa"}
VIK = f50.VIK
mpl.rcParams.update({**f50.RC, "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.5, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.edgecolor": INK3, "xtick.color": INK3, "ytick.color": INK3, "axes.linewidth": 0.7, "axes.labelcolor": INK, "xtick.labelcolor": INK, "ytick.labelcolor": INK, "text.color": INK, "axes.labelpad": 3})


class Fig:
    """Figure laid out in millimetres from the top left corner."""
    def __init__(self, h): self.h = h; self.f = plt.figure(figsize=(W * MM, h * MM)); self.names = []
    def ax(self, x, y, w, h, **k): return self.f.add_axes([x / W, 1 - (y + h) / self.h, w / W, h / self.h], **k)
    def text(self, x, y, t, **k): return self.f.text(x / W, 1 - y / self.h, t, **{"va": "top", "ha": "left", "fontsize": 8, **k})
    def head(self, x, y, letter, title, sub=None):
        self.text(x, y, f"({letter})", fontsize=9.5, fontweight="bold"); self.text(x + 6.2, y + 0.15, title, fontsize=9, fontweight="bold", linespacing=1.1)
        if sub: self.text(x + 6.2, y + 4.3 + 3.8 * title.count("\n"), sub, color=INK2, linespacing=1.15)
    def canvas(self):
        a = self.f.add_axes([0, 0, 1, 1], zorder=-5); a.set_xlim(0, W); a.set_ylim(self.h, 0); a.axis("off"); return a
    def over(self):
        a = self.canvas(); a.set_zorder(20); a.patch.set_alpha(0); return a
    def save(self, name):
        FIG.mkdir(exist_ok=True); self.f.savefig(FIG / f"{name}.pdf"); self.f.savefig(FIG / f"{name}.png", dpi=600); plt.close(self.f); print("saved", name, flush=True)


def note(ax, t, at, to=None, c=INK2, fc="white", rad=0.2, ha="center", va="center", coords="data", tcoords=None, size=8, lw=0.9, z=12, pad=0.32, shrink=2.5, **k):
    """Rounded text box at `at`, with an arrow to `to`."""
    kw = dict(fontsize=size, ha=ha, va=va, linespacing=1.18, zorder=z, bbox=dict(boxstyle=f"round,pad={pad},rounding_size=0.35", fc=fc, ec=c, lw=lw), annotation_clip=False, **k)
    if to is None: return ax.annotate(t, xy=at, xycoords=tcoords or coords, **kw)
    return ax.annotate(t, xy=to, xytext=at, xycoords=coords, textcoords=tcoords or coords, arrowprops=dict(arrowstyle="-|>,head_length=0.38,head_width=0.19", color=c, lw=1.1, connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=shrink), **kw)


def arrow(ax, a, b, c=INK2, lw=1.2, rad=0.0, z=8, head=0.4, **k):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=f"-|>,head_length={head * 10},head_width={head * 5}", mutation_scale=1, lw=lw, color=c, connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=0, zorder=z, clip_on=False, **k))


def box(ax, x, y, w, h, fc="white", ec=INK3, lw=0.8, r=1.6, z=1):
    ax.add_patch(FancyBboxPatch((x + r, y + r), w - 2 * r, h - 2 * r, boxstyle=f"round,pad={r},rounding_size={r}", fc=fc, ec=ec, lw=lw, zorder=z, clip_on=False))


def bare(ax, keep=("bottom",)):
    for k, sp in ax.spines.items(): sp.set_visible(k in keep)
    if "left" not in keep: ax.tick_params(axis="y", length=0)


def grid(ax, axis="y"): ax.grid(True, axis=axis, color=RULE, lw=0.6, zorder=0); ax.set_axisbelow(True)


def mark(ax, pos, v, c=INK, horizontal=True, ms=6, lw=1.8, ref=1.0, mk="o", z=5):
    e, lo, hi = v[:3]; sig = lo > ref or hi < ref; L = ([lo, hi], [pos, pos]) if horizontal else ([pos, pos], [lo, hi])
    ax.plot(*L, color=c, lw=lw, solid_capstyle="round", zorder=z); ax.plot(*((e, pos) if horizontal else (pos, e)), mk, ms=ms, mfc=c if sig else "white", mec=c if not sig else "white", mew=1.4 if not sig else 0.7, zorder=z + 1)


def bench(ax, vertical=True, label=None, at=None, **k):
    (ax.axvspan if vertical else ax.axhspan)(BM[1], BM[2], color=BAND, alpha=0.8, lw=0, zorder=0); (ax.axvline if vertical else ax.axhline)(BM[0], color=INK2, lw=0.9, ls=(0, (3.5, 2)), zorder=1)


def ref(ax, v=1.0, vertical=True): (ax.axvline if vertical else ax.axhline)(v, color=INK2, lw=0.9, zorder=1)


def direction(ax, y=1.03, x0=1.0, L=0.16, txt=("slower in\ncropland", "faster in\ncropland"), one=False):
    """Direction of a horizontal ratio axis, above the panel: an arrow each way from 1."""
    p = lambda v: ax.transAxes.inverted().transform(ax.transData.transform((v, ax.get_ylim()[0])))[0]; x = p(x0); kw = dict(transform=ax.transAxes)
    sep = " " if one else "\n"; t = [k.replace("\n", sep) for k in txt]
    arrow(ax, (x - 0.012, y), (x - L, y), GRASS, 1.5, **kw); arrow(ax, (x + 0.012, y), (x + L, y), CROP, 1.5, **kw)
    ax.text(x - L - 0.015, y, t[0], transform=ax.transAxes, ha="right", va="center", color=GRASS, linespacing=1.0, fontweight="bold"); ax.text(x + L + 0.015, y, t[1], transform=ax.transAxes, ha="left", va="center", color=CROP, linespacing=1.0, fontweight="bold")


def vdirection(ax, x, L=0.05, y0=1.0, txt=("slower in\ncropland", "faster in\ncropland"), side="left", dx=None):
    """Same for a vertical ratio axis, in data units along y."""
    arrow(ax, (x, y0 + L * 0.1), (x, y0 + L), CROP, 1.5); arrow(ax, (x, y0 - L * 0.1), (x, y0 - L), GRASS, 1.5)


def fm(v, d=3): return f"{v[0]:.{d}f} ({v[1]:.{d}f}–{v[2]:.{d}f})".replace("-", "−")
def fs(v, d=2): return f"{v[0]:+.{d}f} ({v[1]:.{d}f} to {v[2]:.{d}f})".replace("-", "−")


def lines(ax, us=False, fc="#f4f3f0", ec="#c9c7c2", lw=0.5):
    d = pd.read_csv(PROC / ("map_state_lines_us.csv" if us else "map_state_lines.csv")); ax.add_collection(PolyCollection([g[["x", "y"]].to_numpy() for _, g in d.groupby("part")], fc=fc, ec=ec, lw=lw, zorder=0))


_gp = []
def plains(ax, lw=0.9, c=INK2):
    if not _gp:
        e = gpd.read_file(ROOT / "data" / "raw" / "ecoregions" / "us_eco_l3.shp"); _gp.append(gpd.GeoSeries([e[e["NA_L1NAME"].str.upper() == "GREAT PLAINS"].to_crs(5070).union_all().simplify(1500)], crs=5070))
    a = ax.get_autoscale_on(); _gp[0].boundary.plot(ax=ax, color=c, lw=lw, zorder=3); ax.set_xlabel(""); ax.set_ylabel("")


def mapax(ax, xl=(-1.52e6, 0.40e6), yl=(0.28e6, 3.02e6)):
    ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect("equal", anchor="NW"); ax.set_xticks([]); ax.set_yticks([]); bare(ax, ())


def cbar(f, cax, cmap, norm, ticks, labels=None, extend="neither"):
    cb = f.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal", ticks=ticks, extend=extend, extendfrac=0.05); cb.outline.set_linewidth(0); cb.ax.tick_params(length=2, pad=1.5)
    if labels: cb.set_ticklabels(labels)
    return cb


SHP = Polygon
def shp_box(ax, c=INK, lw=1.4): ax.add_patch(Polygon(ring(-104, -100, 30, 36, 5070), closed=True, fill=False, ec=c, lw=lw, ls=(0, (3.5, 1.8)), zorder=6))
to5070 = Transformer.from_crs(4326, 5070, always_xy=True)
