"""Summary figure of the README: wet-stage ratio by tercile of vapour pressure deficit, for five SMAP sources.

Reads results/modification.csv and results/benchmark_contrast.csv; writes docs/img/summary_light.png and
summary_dark.png (GitHub shows the one that matches the reader's theme).
Run from the repository root: python examples/make_readme_figure.py
"""
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MOD = pd.read_csv(ROOT / "results" / "modification.csv")
MOD = MOD[MOD.section == "V"].set_index("quantity")
BEN = pd.read_csv(ROOT / "results" / "benchmark_contrast.csv").iloc[0]
SOURCES = [("DCA main", "DCA (product)"), ("SCA-H", "SCA-H"), ("SCA-V", "SCA-V"), ("TB-V", "Brightness temp. V"), ("TB-H", "Brightness temp. H")]
THEMES = {"light": dict(bg="#ffffff", ink="#1d1d1b", ink2="#55544f", grid="#e9e8e3", band="#8a8985", mark="#c8601e"),
          "dark": dict(bg="#0d1117", ink="#f0efec", ink2="#b5b3ac", grid="#262b33", band="#8a8985", mark="#d9732e")}
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9})

for name, c in THEMES.items():
    fig, axs = plt.subplots(1, 5, figsize=(10, 4.3), sharey=True, facecolor=c["bg"], gridspec_kw={"wspace": 0.08})
    fig.subplots_adjust(top=0.70, bottom=0.15, left=0.075, right=0.99)
    for i, (ax, (key, lab)) in enumerate(zip(axs, SOURCES)):
        ax.set_facecolor(c["bg"])
        ax.axhspan(BEN.bench_lo, BEN.bench_hi, color=c["band"], alpha=0.22, lw=0)
        ax.axhline(BEN.benchmark, color=c["band"], lw=1, ls=(0, (4, 2)))
        ax.axhline(1, color=c["ink2"], lw=0.9)
        for j, t in enumerate(("low", "mid", "high")):
            r = MOD.loc[f"{key}, VPD {t}"]
            sig = r.ci_lo > 1 or r.ci_hi < 1
            ax.plot([j, j], [r.ci_lo, r.ci_hi], color=c["mark"], lw=2, solid_capstyle="round")
            ax.plot(j, r.est, "o", ms=8.5, mfc=c["mark"] if sig else c["bg"], mec=c["mark"], mew=1.8, zorder=4)
            ax.text(j, r.ci_hi + 0.012, f"{r.est:.2f}", ha="center", va="bottom", fontsize=8, color=c["ink"])
        ax.set_title(lab, fontsize=9.5, fontweight="bold", color=c["ink"], pad=8)
        ax.set_xticks(range(3)); ax.set_xticklabels(["low", "middle", "high"], color=c["ink2"])
        ax.set_xlim(-0.55, 2.55); ax.set_ylim(0.87, 1.50)
        ax.grid(True, axis="y", color=c["grid"], lw=0.8); ax.set_axisbelow(True)
        ax.tick_params(length=0, colors=c["ink2"])
        for s in ax.spines.values():
            s.set_visible(False)
    axs[0].text(2.5, BEN.bench_lo + 0.004, "structural benchmark", fontsize=7.2, color=c["ink2"], ha="right", va="bottom")
    axs[0].set_ylabel("Loss rate, cropland ÷ grassland", color=c["ink2"])
    axs[2].set_xlabel("Tercile of mean annual maximum vapour pressure deficit", color=c["ink2"])
    fig.text(0.012, 0.965, "The cropland–grassland contrast is largest where the air is driest", fontsize=13.5, fontweight="bold", color=c["ink"], va="top")
    fig.text(0.012, 0.885, "Ratio of the wet-stage soil-moisture loss rate within one-degree blocks, 95% intervals; filled: the interval excludes 1. "
             "Above 1: cropland faster.", fontsize=8.8, color=c["ink2"], va="top")
    (ROOT / "docs" / "img").mkdir(parents=True, exist_ok=True)
    fig.savefig(ROOT / "docs" / "img" / f"summary_{name}.png", dpi=200, facecolor=c["bg"])
    plt.close(fig)
print("written docs/img/summary_light.png and summary_dark.png")
