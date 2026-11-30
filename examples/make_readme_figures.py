"""Figures of the README, drawn for this repository (they are not the figures of the article).

  overview  where the cells are (1 degree blocks, vapour pressure deficit) and a heat table of the contrast by source
  seasons   seasonal path of three crop types against grassland/pasture
  average   how the sample-wide contrast changes with the minimum number of wet-stage pairs per cell
  exposure  HYDRUS-1D: distribution of the simulated ratio for six surface states

Each is written twice, docs/img/<name>_light.png and _dark.png. Reads results/ only.
Run from the repository root: python examples/make_readme_figures.py
"""
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Rectangle
from scipy.stats import gaussian_kde

ROOT = Path(__file__).resolve().parents[1]
RES, IMG = ROOT / "results", ROOT / "docs" / "img"
IMG.mkdir(parents=True, exist_ok=True)
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9.5})
THEMES = {"light": dict(bg="#ffffff", ink="#1d1d1b", ink2="#55544f", grid="#e9e8e3", none="#f4f3ef", s=("#2a78d6", "#eb6834", "#1baf7a"),
                        vpd=["#fbe9dc", "#f0b48a", "#d9732e", "#8f3f10"], div=["#1f7fa8", "#f4f3ef", "#c8601e"], land="#f1f0ec"),
          "dark": dict(bg="#0d1117", ink="#f0efec", ink2="#b5b3ac", grid="#262b33", none="#30363d", s=("#3987e5", "#d95926", "#199e70"),
                       vpd=["#4a2a14", "#8f4a1c", "#d9732e", "#f6c39a"], div=["#3a9cc7", "#30363d", "#d9732e"], land="#161b22")}
MOD = pd.read_csv(RES / "modification.csv").drop_duplicates(["section", "quantity"]).set_index(["section", "quantity"])
REV = pd.read_csv(RES / "revision_estimates.csv").drop_duplicates("quantity").set_index("quantity")
SEC = pd.read_csv(RES / "revision_secondary.csv").drop_duplicates("quantity").set_index("quantity")


def title(fig, c, t, sub, y=0.97, dy=0.075):
    fig.text(0.015, y, t, fontsize=14, fontweight="bold", color=c["ink"], va="top")
    fig.text(0.015, y - dy, sub, fontsize=9.2, color=c["ink2"], va="top")


def bare(ax, c):
    ax.set_facecolor(c["bg"]); ax.tick_params(length=0, colors=c["ink2"])
    for s in ax.spines.values():
        s.set_visible(False)


def save(fig, name, theme, c):
    fig.savefig(IMG / f"{name}_{theme}.png", dpi=180, facecolor=c["bg"]); plt.close(fig)


def overview(theme, c):
    b = pd.read_csv(RES / "block_summary.csv")
    fig = plt.figure(figsize=(11, 5.4), facecolor=c["bg"])
    a = fig.add_axes([0.05, 0.10, 0.40, 0.68]); bare(a, c)
    cmap = LinearSegmentedColormap.from_list("v", c["vpd"])
    for r in b.itertuples():
        a.add_patch(Rectangle((r.lon0, r.lat0), 1, 1, fc=cmap((r.vpdmax - 8) / 20), ec=c["bg"], lw=0.8))
    a.add_patch(Rectangle((-104, 30), 4, 6, fill=False, ec=c["ink"], lw=1.4, ls=(0, (3, 2))))
    a.annotate("30–36° N,\n100–104° W", xy=(-104, 35.3), xytext=(-113.5, 35.3), fontsize=8.2, color=c["ink2"], va="center", arrowprops=dict(arrowstyle="-", color=c["ink2"], lw=0.7))
    a.set_xlim(-123, -93); a.set_ylim(25.5, 49.5); a.set_aspect(1.28)
    a.set_xticks([-120, -110, -100]); a.set_xticklabels(["120° W", "110° W", "100° W"]); a.set_yticks([30, 35, 40, 45]); a.set_yticklabels(["30° N", "35° N", "40° N", "45° N"])
    a.grid(True, color=c["grid"], lw=0.7); a.set_axisbelow(True)
    a.set_title(f"{int(b.cells.sum()):,} cells in {len(b)} one-degree blocks", loc="left", fontsize=10.5, fontweight="bold", color=c["ink"])
    cax = fig.add_axes([0.065, 0.145, 0.10, 0.022]); cax.imshow(np.linspace(0, 1, 100)[None], cmap=cmap, aspect="auto"); cax.set_yticks([]); cax.set_xticks([0, 99]); cax.set_xticklabels(["8", "28 hPa"], fontsize=7.8)
    cax.tick_params(length=0, colors=c["ink2"]); [s.set_visible(False) for s in cax.spines.values()]
    cax.set_title("max. vapour pressure deficit", fontsize=7.8, color=c["ink2"], pad=3, loc="left")
    h = fig.add_axes([0.655, 0.10, 0.335, 0.58]); bare(h, c)
    src = [("DCA main", "SMAP product (DCA)"), ("SCA-H", "Single channel, H"), ("SCA-V", "Single channel, V"), ("TB-V", "Brightness temp., V"), ("TB-H", "Brightness temp., H")]
    norm = TwoSlopeNorm(vmin=0.8, vcenter=1, vmax=1.35); dv = LinearSegmentedColormap.from_list("d", c["div"])
    for i, (k, lab) in enumerate(src):
        for j, t in enumerate(("low", "mid", "high")):
            r = MOD.loc[("V", f"{k}, VPD {t}")]; sig = r.ci_lo > 1 or r.ci_hi < 1
            fc = dv(norm(r.est)); lum = 0.299 * fc[0] + 0.587 * fc[1] + 0.114 * fc[2]
            h.add_patch(Rectangle((j + 0.02, i + 0.03), 0.96, 0.94, fc=fc, ec="none"))
            h.text(j + 0.5, i + 0.40, f"{r.est:.2f}", ha="center", va="center", fontsize=13, fontweight="bold" if sig else "normal", color="#ffffff" if lum < 0.55 else "#1d1d1b")
            h.text(j + 0.5, i + 0.74, f"{r.ci_lo:.2f}–{r.ci_hi:.2f}", ha="center", va="center", fontsize=7.6, color="#ffffff" if lum < 0.55 else "#1d1d1b")
    h.set_xlim(0, 3); h.set_ylim(5, 0); h.set_yticks(np.arange(5) + 0.5); h.set_yticklabels([s[1] for s in src]); h.xaxis.tick_top()
    h.set_xticks(np.arange(3) + 0.5); h.set_xticklabels(["low VPD", "middle", "high VPD"])
    h.set_title("Loss rate, cropland ÷ grassland", loc="left", fontsize=10.5, fontweight="bold", color=c["ink"], pad=24)
    h.text(-1.15, 5.12, "Bold: 95% interval excludes 1. Compaction alone would give 0.95 (0.90–1.00).", fontsize=8, color=c["ink2"], va="top")
    title(fig, c, "Where the air is driest, the cropland–grassland contrast is largest", "Wet-stage soil-moisture loss rate seen by SMAP, compared inside one-degree blocks; above 1 means cropland dries faster")
    save(fig, "overview", theme, c)


def seasons(theme, c):
    fig, ax = plt.subplots(figsize=(8, 4.8), facecolor=c["bg"]); fig.subplots_adjust(0.09, 0.10, 0.76, 0.78); bare(ax, c)
    for col, (k, lab) in zip(c["s"], (("summer", "Summer row crops"), ("winter", "Winter small grains"), ("fallow", "Fallow and idle"))):
        r = np.array([REV.loc[f"{k} vs grassland only, {s}", ["ratio", "ci_lo", "ci_hi"]].astype(float) for s in ("MAM", "JJA", "SON")])
        ax.fill_between(range(3), r[:, 1], r[:, 2], color=col, alpha=0.12, lw=0); ax.plot(range(3), r[:, 0], color=col, lw=2.2, marker="o", ms=8, mec=c["bg"], mew=1.5)
        ax.text(2.1, r[2, 0], f"{lab}  {r[2, 0]:.2f}", color=c["ink"], va="center", fontsize=9.5)
    ax.axhline(1, color=c["ink2"], lw=1); ax.set_xticks(range(3)); ax.set_xticklabels(["Mar–May", "Jun–Aug", "Sep–Nov"]); ax.set_xlim(-0.1, 2.05); ax.set_ylim(0.52, 1.65)
    ax.grid(True, axis="y", color=c["grid"], lw=0.8); ax.set_axisbelow(True); ax.set_ylabel("Loss rate ÷ grassland/pasture", color=c["ink2"])
    title(fig, c, "Each crop follows its own calendar", "Ratio to grassland/pasture in the same block; bands: 95% intervals; exploratory", dy=0.085)
    save(fig, "seasons", theme, c)


def average(theme, c):
    n = [15, 20, 30, 40, 60, 80]
    rows = [REV.loc["k wet stage, Mar-Nov (primary)", ["ratio", "ci_lo", "ci_hi"]]] + [SEC.loc[f"at least {k} wet-stage pairs per cell", ["est", "ci_lo", "ci_hi"]] for k in n[1:]]
    r = np.array([x.astype(float).to_numpy() for x in rows]); N = [int(REV.loc["k wet stage, Mar-Nov (primary)", "cells"])] + [int(SEC.loc[f"at least {k} wet-stage pairs per cell", "cells"]) for k in n[1:]]
    fig, ax = plt.subplots(figsize=(8, 4.8), facecolor=c["bg"]); fig.subplots_adjust(0.09, 0.20, 0.97, 0.78); bare(ax, c)
    ax.fill_between(n, r[:, 1], r[:, 2], color=c["s"][0], alpha=0.18, lw=0); ax.plot(n, r[:, 0], color=c["s"][0], lw=2.2, marker="o", ms=8, mec=c["bg"], mew=1.5)
    for x, (e, _, hi), k in zip(n, r, N):
        ax.text(x, e + 0.011, f"{e:.3f}", ha="center", fontsize=9, color=c["ink"]); ax.text(x, 0.925, f"{k:,}", ha="center", fontsize=8, color=c["ink2"])
    ax.axhline(1, color=c["ink2"], lw=1); ax.set_ylim(0.915, 1.17); ax.set_xlim(11, 84); ax.set_xticks(n); ax.grid(True, axis="y", color=c["grid"], lw=0.8); ax.set_axisbelow(True)
    ax.set_xlabel("Minimum number of wet-stage pairs per cell (grey: cells left)", color=c["ink2"]); ax.set_ylabel("Loss rate, cropland ÷ grassland", color=c["ink2"])
    title(fig, c, "The average shrinks in well-observed cells", "Sample-wide contrast of the SMAP product; band: 95% interval. Few pairs mark hot, dry, shrubby cells", dy=0.085)
    save(fig, "average", theme, c)


def exposure(theme, c):
    d = pd.read_csv(RES / "hydrus_rev_contrasts.csv"); d = d[(d.draw > 0) & (d["hist"] == "controlled")]
    rows = [("Hc", "Compacted soil under grass"), ("NT", "No-till with residue"), ("SB", "Autumn stubble"), ("Bc", "Compacted and bare"), ("B0", "Bare soil"), ("CT0", "Tilled and bare")]
    fig, ax = plt.subplots(figsize=(8, 5.2), facecolor=c["bg"]); fig.subplots_adjust(0.30, 0.13, 0.97, 0.80); bare(ax, c)
    x = np.linspace(np.log(0.5), np.log(2.4), 400)
    for i, (s, lab) in enumerate(rows):
        v = d[d.scn == s].lr_k_post.dropna().to_numpy(); y = gaussian_kde(v, 0.25)(x); y = 0.86 * y / y.max(); base = len(rows) - 1 - i; col = c["s"][0] if s in ("Hc",) else c["s"][1]
        ax.fill_between(np.exp(x), base, base + y, color=col, alpha=0.28, lw=0); ax.plot(np.exp(x), base + y, color=col, lw=1.6)
        m = np.exp(np.median(v)); ax.plot([m, m], [base, base + 0.84], color=c["ink"], lw=1.2); ax.text(2.35, base + 0.30, f"median {m:.2f}", fontsize=8.8, color=c["ink"], va="bottom", ha="right")
    ax.axvline(1, color=c["ink2"], lw=1); ax.set_xscale("log"); ax.set_xticks([0.6, 0.8, 1, 1.25, 1.6, 2]); ax.set_xticklabels(["0.6", "0.8", "1", "1.25", "1.6", "2"]); ax.minorticks_off(); ax.set_xlim(0.5, 2.4)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[1] for r in rows][::-1]); ax.set_ylim(-0.1, len(rows) + 0.15); ax.grid(True, axis="x", color=c["grid"], lw=0.8); ax.set_axisbelow(True)
    ax.set_xlabel("Simulated loss rate of the top 5 cm ÷ grassland", color=c["ink2"])
    title(fig, c, "In HYDRUS-1D, exposure outweighs compaction", "Spread over 99 parameter draws and three soils, same grass history; line: median. Blue: structure only", dy=0.08)
    save(fig, "exposure", theme, c)


for theme, c in THEMES.items():
    for f in (overview, seasons, average, exposure):
        f(theme, c)
print("written docs/img/{overview,seasons,average,exposure}_{light,dark}.png")
