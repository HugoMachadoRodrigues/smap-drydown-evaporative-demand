"""Workflow diagram of the README. Writes docs/img/workflow_light.png and workflow_dark.png.

Run from the repository root: python examples/make_workflow_figure.py
"""
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"]})
THEMES = {"light": dict(bg="#ffffff", ink="#1d1d1b", ink2="#55544f", inp="#f1f0ec", mid="#dcebf3", out="#f8e3d3", edge="#8a8985"),
          "dark": dict(bg="#0d1117", ink="#f0efec", ink2="#b5b3ac", inp="#21262d", mid="#163447", out="#4a2a14", edge="#8b949e")}
# key: (x, y, kind, title, detail)
B = {"smap": (0, 5.0, "inp", "SMAP 9 km soil moisture", "5 sources: DCA, SCA, TB"),
     "cdl": (0, 4.0, "inp", "CDL shares", "crop, grass; whole cell"),
     "cov": (0, 3.0, "inp", "Soil, climate, terrain", "SoilGrids, PRISM, DEM"),
     "kssl": (0, 2.0, "inp", "KSSL pedons, SCAN stations", "air-filled porosity"),
     "lst": (0, 1.0, "inp", "MODIS LST, Daymet rain", "after-rain windows"),
     "hyd": (0, 0.0, "inp", "HYDRUS-1D", "6,600 runs"),
     "dry": (1, 5.0, "mid", "Drydowns", "wet-stage loss rate k"),
     "con": (1, 3.5, "mid", "Within-block contrast", "1° effects, 2° bootstrap"),
     "ben": (1, 2.0, "mid", "Structural benchmark", "compaction alone"),
     "war": (1, 1.0, "mid", "Re-warming after rain", "minus dry-spell placebo"),
     "sce": (1, 0.0, "mid", "Scenarios", "exposure vs compaction"),
     "mod": (2, 3.5, "out", "Where it comes from", "VPD, region, crop type, season"),
     "cmp": (2, 2.0, "out", "Against the benchmark", "compatible or opposite"),
     "the": (2, 1.0, "out", "Thermal evidence", "by VPD tercile and season"),
     "phy": (2, 0.0, "out", "Physical plausibility", "residue, stubble, canopy")}
E = [("smap", "dry"), ("dry", "con"), ("cdl", "con"), ("cov", "con"), ("kssl", "ben"), ("con", "mod"), ("con", "cmp"), ("ben", "cmp"), ("lst", "war"), ("war", "the"), ("hyd", "sce"), ("sce", "phy")]
W, H, DX = 3.1, 0.72, 4.4
for name, c in THEMES.items():
    fig, ax = plt.subplots(figsize=(11, 5.6), facecolor=c["bg"])
    fig.subplots_adjust(0.01, 0.01, 0.99, 0.91)
    ax.set_facecolor(c["bg"]); ax.axis("off"); ax.set_xlim(-0.1, 2 * DX + W + 0.1); ax.set_ylim(-0.55, 5.55)
    for a, b in E:
        (xa, ya, *_), (xb, yb, *_) = B[a], B[b]
        if xa == xb:
            p, q = (xa * DX + W / 2, ya - H / 2 - 0.04), (xb * DX + W / 2, yb + H / 2 + 0.04)
        else:
            p, q = (xa * DX + W + 0.04, ya), (xb * DX - 0.04, yb)
        ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=11, color=c["edge"], lw=1.3, zorder=1))
    for x, y, kind, t, d in B.values():
        ax.add_patch(FancyBboxPatch((x * DX, y - H / 2), W, H, boxstyle="round,pad=0,rounding_size=0.12", fc=c[kind], ec="none", zorder=2))
        ax.text(x * DX + W / 2, y + 0.13, t, ha="center", va="center", fontsize=10.5, fontweight="bold", color=c["ink"], zorder=3)
        ax.text(x * DX + W / 2, y - 0.17, d, ha="center", va="center", fontsize=8.8, color=c["ink2"], zorder=3)
    for k, t in enumerate(("Inputs (public)", "Analysis", "Output")):
        fig.text(0.013 + 0.98 * (k * DX + W / 2 + 0.1) / (2 * DX + W + 0.2), 0.955, t, ha="center", fontsize=11.5, color=c["ink2"])
    (ROOT / "docs" / "img").mkdir(parents=True, exist_ok=True)
    fig.savefig(ROOT / "docs" / "img" / f"workflow_{name}.png", dpi=170, facecolor=c["bg"]); plt.close(fig)
print("written docs/img/workflow_light.png and workflow_dark.png")
