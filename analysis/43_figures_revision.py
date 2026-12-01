"""Earlier Figures 2-7 of the manuscript, from the canonical estimates only (replaced by 50_figures.py).

Fig 1 is unchanged (42_figures.py fig1). Styling, colours and helpers come from 42_figures.py.

Fig 2  Wet-stage contrast against the structural benchmark; seasons and dry stage; permutation diagnostic; dose.
Fig 3  Checks: rate definition, rain screen, retrieval, comparator, radiometric support, inference, analysis choices.
Fig 4  Crop calendar (grassland/pasture-only reference; pointwise and simultaneous bands) and climate terciles.
Fig 5  MODIS LST after rain, balanced cohort (same windows on days 0-3), against dry-spell placebo windows.
Fig 6  HYDRUS-1D: 0-5 cm water balance (silt loam, medians over draws) and ensemble wet-stage k ratios.

Data: revision_estimates.csv, revision_secondary.csv (37), fig_placebo_draws.csv, fig_lst_trajectory_balanced.csv,
      hydrus_rev_runs.csv, hydrus_rev_contrasts.csv.
Run:  python analysis/43_figures_revision.py [2 3 4 5 6 7]
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
_s = importlib.util.spec_from_file_location("f42", HERE / "42_figures.py")
f42 = importlib.util.module_from_spec(_s); _s.loader.exec_module(f42)
plt, PROC, MM = f42.plt, f42.PROC, f42.MM
CROP, GRASS, BARE, HYD, NOTILL = f42.CROP, f42.GRASS, f42.BARE, f42.HYD, f42.NOTILL
INK, INK2, INK3, GRID, PAPER = f42.INK, f42.INK2, f42.INK3, f42.GRID, f42.PAPER
ratio_marks, one_line, grid, note, save, ARW = f42.ratio_marks, f42.one_line, f42.grid, f42.note, f42.save, f42.ARW
Rectangle, TwoSlopeNorm, RATIO = f42.Rectangle, f42.TwoSlopeNorm, f42.RATIO

RE = pd.concat([pd.read_csv(PROC / "revision_estimates.csv"), pd.read_csv(PROC / "grass_subclasses.csv")]).drop_duplicates("quantity").set_index("quantity")
SEC = pd.read_csv(PROC / "revision_secondary.csv").set_index("quantity")


def q(name):
    r = RE.loc[name]
    return float(r.ratio), float(r.ci_lo), float(r.ci_hi)


def s2(name):
    r = SEC.loc[name]
    return float(r.est), float(r.ci_lo), float(r.ci_hi)


def head(fig, x, y, letter, title, sub=None):
    fig.text(x, y, letter, fontsize=9, fontweight="bold", va="top")
    fig.text(x + 0.02, y, title, fontsize=7.2, fontweight="bold", va="top")
    if sub:
        fig.text(x + 0.02, y - 0.03, sub, fontsize=6.2, color=INK2, va="top")


# ============================================================================================ Fig 2
def fig2():
    pl = pd.read_csv(PROC / "fig_placebo_draws.csv")
    fig = plt.figure(figsize=(190 * MM, 96 * MM))
    a = fig.add_axes([0.21, 0.13, 0.36, 0.68])
    rows = [("Wet stage, March–November", q("k wet stage, Mar-Nov (primary)"), True),
            ("   spring (March–May)", q("k wet, MAM"), False),
            ("   summer (June–August)", q("k wet, JJA"), False),
            ("   autumn (September–November)", q("k wet, SON"), False),
            ("Dry stage (relative wetness 0.2–0.5)", q("k dry stage (rel 0.2-0.5)"), False)]
    a.axvspan(0.903, 1.002, color=INK3, alpha=0.13, lw=0, zorder=0)
    a.axvline(0.95, color=INK2, lw=0.9, ls=(0, (4, 2)), zorder=1)
    for i, (name, (e, lo, hi), main) in enumerate(rows):
        ratio_marks(a, -i, e, lo, hi, horizontal=True, color=CROP if main else INK, ms=5.5 if main else 4.5,
                    lw=1.6 if main else 1.0)
        a.text(hi + 0.005, -i, f"{e:.3f} ({lo:.3f}–{hi:.3f})", va="center", fontsize=6, color=INK2)
    one_line(a, "x")
    a.set_yticks([-i for i in range(len(rows))]); a.set_yticklabels([r_[0] for r_ in rows])
    a.tick_params(axis="y", length=0); a.spines["left"].set_visible(False)
    a.set_xlim(0.88, 1.24); a.set_ylim(-4.6, 1.45); grid(a, "x")
    a.set_xlabel("Wet-stage loss rate k, all-cropland cell / all-grassland cell")
    a.text(0.953, 1.35, "Structural benchmark\n(Ap compaction alone):\n0.95 (0.903–1.002)", fontsize=5.9, color=INK2,
           va="top")
    note(a, 1.235, 1.35, "Sample-wide averages;\nthe contrast depends on\nevaporative demand\n(Fig. 5)",
         ha="right", va="top", fs=6.0)
    head(fig, 0.005, 0.975, "a", "Average contrast across the sample, against the structural benchmark",
         "Within-block contrast, 12,179 cells, 187 blocks; filled: 95% CI (2° block bootstrap, B = 2,000) excludes 1")
    # (b) permutation diagnostic
    b = fig.add_axes([0.71, 0.60, 0.27, 0.27])
    v = pl.ratio.to_numpy(); obs = pl.observed.iloc[0]
    b.hist(v, bins=35, color=INK3, alpha=0.55, edgecolor="white", lw=0.3)
    b.axvline(obs, color=CROP, lw=1.6)
    b.set_xlim(0.972, 1.085); b.set_yticks([]); b.spines["left"].set_visible(False)
    b.set_xlabel("k, crop / grass")
    top = b.get_ylim()[1]; b.set_ylim(0, top * 1.45)
    note(b, 0.974, top * 1.40, f"{len(v):,} maps with T\npermuted within\neach block", va="top", fs=5.8)
    b.annotate(f"observed {obs:.3f}\n0 of {len(v):,} reach it\n(p = 0.001)", xy=(obs, top * 0.5),
               xytext=(obs - 0.006, top * 0.62), fontsize=5.8, ha="right", va="center", arrowprops=ARW)
    head(fig, 0.67, 0.975, "b", "Permutation diagnostic")
    # (c) dose-response
    c = fig.add_axes([0.71, 0.13, 0.27, 0.30])
    bins = ["0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0"]
    d = np.array([q(f"dose: crop share {b_} vs < 0.2") for b_ in bins])
    xs = np.array([0.1, 0.3, 0.5, 0.7, 0.9])
    est, lo, hi = np.r_[1.0, d[:, 0]], np.r_[1.0, d[:, 1]], np.r_[1.0, d[:, 2]]
    c.fill_between(xs, lo, hi, color=CROP, alpha=0.16, lw=0)
    c.plot(xs, est, "-o", color=CROP, ms=3.6, mec="white", mew=0.5, lw=1.1)
    one_line(c); grid(c)
    c.set_xticks(xs); c.set_xticklabels(["<0.2\n(ref.)", "0.2–\n0.4", "0.4–\n0.6", "0.6–\n0.8", "0.8–\n1"], fontsize=5.9)
    c.set_xlabel("Stable-cropland share of the cell"); c.set_ylabel("k relative to\n< 0.2 cropland")
    c.set_ylim(0.985, 1.11)
    head(fig, 0.67, 0.50, "c", "Dose–response")
    save(fig, "fig2_main_result")


# ============================================================================================ Fig 3
def fig3():
    groups = [
        ("Rate definition", [
            ("k, main (finite difference)", q("k wet stage, Mar-Nov (primary)"), CROP),
            ("Log rate k_log (= 1/τ)", q("log rate k_log, wet stage, Mar-Nov"), INK),
            ("Unscaled loss, same pairs", q("unscaled loss rate, wet stage, Mar-Nov"), INK),
            ("Non-positive pairs kept", q("k incl. non-positive pairs (median), wet stage"), INK),
            ("Pairs with Δt ≤ 2 d", q("k from pairs with dt <= 2 d"), INK),
            ("Pairs with Δt = 1 d", q("k from pairs with dt = 1 d"), INK)]),
        ("Rain screen (Daymet, Apr–Oct 2015–2020)", [
            ("No screen, same period", q("k wet, Apr-Oct 2015-2020, no rain screen (>= 8 pairs)"), INK),
            ("Confirmed, < 1 mm between t0 and tb, ≥ 8 pairs", q("k wet, rain-confirmed, no intermediate rain (>= 8 pairs)"), INK),
            ("Same, ≥ 15 pairs", q("k wet, rain-confirmed, no intermediate rain (>= 15 pairs)"), INK),
            ("No rain from ta to tb, ≥ 8 pairs", q("k wet, no rain from ta to tb (>= 8 pairs)"), INK),
            ("No rain from t0 to tb, ≥ 8 pairs", q("k wet, no rain from t0 to tb (>= 8 pairs)"), INK)]),
        ("Period (cells with ≥ 15 pairs in both)", [
            ("2015–2021", q("k wet, 2015-2021, cells with >= 15 pairs in both periods"), INK),
            ("2022–2026", q("k wet, 2022-2026, cells with >= 15 pairs in both periods"), INK)]),
        ("Soil moisture source (same rules, Apr–Oct)", [
            ("DCA retrieval (the product)", s2("dca k_wet"), INK),
            ("SCA-H retrieval", s2("scah k_wet"), INK),
            ("SCA-V retrieval", s2("scav k_wet"), INK),
            ("Brightness temperature V", s2("tbv k_wet"), CROP),
            ("Brightness temperature H", s2("tbh k_wet"), CROP)]),
        ("Grassland comparator", [
            ("Grassland/pasture only as reference", q("cropland vs grassland/pasture only"), INK),
            ("Cells with < 5% hay + shrubland", q("main contrast, cells with hay + shrubland < 5% of the cell"), INK)]),
        ("Support of the cropland share", [
            ("9 km grid cell (main)", q("k wet stage, Mar-Nov (primary)"), CROP),
            ("Smoothed to 33 km", q("T smoothed, Gaussian 33 km FWHM (soil smoothed too)"), CROP),
            ("Smoothed to 40 km", q("T smoothed, Gaussian 40 km FWHM (soil smoothed too)"), CROP),
            ("Homogeneous neighbourhoods", q("homogeneous neighbourhood |T - T33| < 0.25"), INK)]),
        ("Spatial inference (bootstrap blocks)", [
            ("1° (187 blocks)", q("primary k, bootstrap over 1 deg blocks"), INK),
            ("2° (75 blocks, main)", q("primary k, bootstrap over 2 deg blocks"), INK),
            ("4° blocks", q("primary k, bootstrap over 4 deg blocks"), INK)]),
        ("Analysis choices", [
            ("Wet band > 0.6", s2("wet band rel > 0.6"), INK), ("Wet band > 0.8", s2("wet band rel > 0.8"), INK),
            ("≥ 30 pairs per cell", s2("at least 30 wet-stage pairs per cell"), INK),
            ("≥ 60 pairs per cell", s2("at least 60 wet-stage pairs per cell"), INK),
            ("0.5° fixed-effect blocks", s2("fixed-effect blocks 0.5 deg"), INK),
            ("2° fixed-effect blocks", s2("fixed-effect blocks 2 deg (bootstrap 4 deg)"), INK),
            ("Cells ≥ 90% crop + grass", s2("cells >= 90% stable cropland + grassland"), INK)]),
    ]
    n = sum(len(r) for _, r in groups) + 0.9 * len(groups)
    fig = plt.figure(figsize=(150 * MM, (22 + 4.4 * n) * MM))
    a = fig.add_axes([0.38, 0.06, 0.60, 0.88])
    y, ticks, labels = 0.0, [], []
    for gi, (g, rows) in enumerate(groups):
        top = y + 0.75
        a.text(-0.62, y + 0.35, g, transform=a.get_yaxis_transform(), fontsize=6.4, fontweight="bold", va="center")
        for name, (e, lo, hi), col in rows:
            ratio_marks(a, y - 0.6, e, lo, hi, horizontal=True, color=col, ms=4.2)
            a.text(1.445, y - 0.6, f"{e:.3f}", va="center", ha="right", fontsize=5.8, color=INK2)
            ticks.append(y - 0.6); labels.append(name); y -= 1
        if gi % 2 == 0:
            a.axhspan(y - 0.15, top, color=PAPER, zorder=0, lw=0)
        y -= 0.9
    a.set_yticks(ticks); a.set_yticklabels(labels, fontsize=6.3)
    a.tick_params(axis="y", length=0); a.spines["left"].set_visible(False)
    one_line(a, "x"); a.set_xlim(0.90, 1.45); a.set_ylim(y + 0.5, 0.95); grid(a, "x")
    a.set_xlabel("Wet-stage loss rate k, all-cropland / all-grassland cell (95% CI; filled: excludes 1)")
    fig.text(0.005, 0.995, "Sample-wide contrast: point estimates are mostly above 1, but the size varies and shrinks to 1.02\n"
             "in cells with at least 60 wet-stage pairs and to 1.005 with confirmed rain and at least 15 pairs",
             fontsize=7.2, fontweight="bold", va="top")
    save(fig, "fig3_checks")


# ============================================================================================ Fig 4
def fig4():
    types = [("winter", "Winter grains"), ("summer", "Summer row crops"), ("spring", "Spring grains"),
             ("fallow", "Fallow and idle"), ("alfalfa", "Alfalfa (perennial)")]
    months = list(range(4, 11)); ml = ["Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct"]
    M = np.full((len(types), 7), np.nan); P = np.zeros_like(M, bool); S = np.zeros_like(M, bool)
    for i, (t, _) in enumerate(types):
        for j, m in enumerate(months):
            r = RE.loc[f"{t} vs grassland only, month {m:02d}"]
            M[i, j] = r.ratio; P[i, j] = (r.ci_lo > 1) | (r.ci_hi < 1); S[i, j] = (r.sim_lo > 1) | (r.sim_hi < 1)
    fig = plt.figure(figsize=(190 * MM, 100 * MM))
    a = fig.add_axes([0.13, 0.17, 0.47, 0.64])
    norm = TwoSlopeNorm(vmin=0.5, vcenter=1.0, vmax=1.6)
    im_ = a.imshow(M, cmap=RATIO, norm=norm, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            dark = M[i, j] > 1.38 or M[i, j] < 0.68
            a.text(j, i, f"{M[i, j]:.2f}" + ("*" if P[i, j] else ""), ha="center", va="center", fontsize=6.3,
                   color="white" if dark else INK, fontweight="bold" if P[i, j] else "normal")
            if S[i, j]:
                a.add_patch(Rectangle((j - 0.47, i - 0.47), 0.94, 0.94, fill=False, ec=INK, lw=1.4, zorder=5))
    bare = {"winter": [(3.5, 6.5)], "summer": [(-0.5, 1.5), (5.5, 6.5)], "spring": [(4.5, 6.5)], "fallow": [], "alfalfa": []}
    for i, (t, _) in enumerate(types):
        for x0, x1 in bare[t]:
            a.add_patch(Rectangle((x0 + 0.04, i - 0.46), x1 - x0 - 0.08, 0.92, fill=False, ec=INK2, lw=0.9,
                                  ls=(0, (2.5, 1.5))))
    a.set_xticks(range(7)); a.set_xticklabels(ml); a.set_yticks(range(len(types))); a.set_yticklabels([t for _, t in types])
    a.tick_params(length=0); [s_.set_visible(False) for s_ in a.spines.values()]
    cax = fig.add_axes([0.20, 0.06, 0.33, 0.022])
    cb = fig.colorbar(im_, cax=cax, orientation="horizontal", ticks=[0.5, 0.7, 1.0, 1.3, 1.6])
    cb.outline.set_visible(False); cb.ax.tick_params(length=0, labelsize=6)
    cax.text(-0.03, 0.5, "slower", transform=cax.transAxes, ha="right", va="center", fontsize=6, color=INK2)
    cax.text(1.03, 0.5, "faster than grassland/pasture", transform=cax.transAxes, ha="left", va="center", fontsize=6,
             color=INK2)
    head(fig, 0.005, 0.975, "a", "Exploratory crop calendar: faster after the winter-grain harvest, slower under closed canopies",
         "k of an all-type cell / all-grassland/pasture cell, same block; * pointwise 95% CI excludes 1; solid box: "
         "simultaneous band (35 estimates) excludes 1;\ndashed: months of bare soil or stubble for that crop (Great Plains calendar)")
    nb = fig.add_axes([0.615, 0.17, 0.17, 0.64]); nb.axis("off")
    txt = [(0.98, "Winter grains", "stubble or tilled soil after\nthe June–July harvest;\nSeptember survives the\nsimultaneous band"),
           (0.62, "Summer row crops", "slower in July, under the\nclosed canopy\n(pointwise only)"),
           (0.30, "Alfalfa", "rare (at most about\n45% of a cell):\nratios extrapolate")]
    for y_, h_, b_ in txt:
        nb.text(0.02, y_, h_, fontsize=6.4, fontweight="bold", va="top", transform=nb.transAxes)
        nb.text(0.02, y_ - 0.065, b_, fontsize=6.0, va="top", transform=nb.transAxes, linespacing=1.25)
    # (b) climate terciles
    b = fig.add_axes([0.855, 0.20, 0.135, 0.58])
    for vi, (v, vl) in enumerate([("vpdmax", "VPD"), ("tmean", "Temp.")]):
        for si, (scope, col, dx) in enumerate((("all", CROP, -0.14), ("within region", INK2, 0.14))):
            xs = vi * 3.8 + np.arange(3) + dx
            r = np.array([s2(f"tercile {k} of {v} ({scope})") for k in ("low", "mid", "high")])
            b.plot(xs, r[:, 0], color=col, lw=0.6, alpha=0.6)
            ratio_marks(b, xs, r[:, 0], r[:, 1], r[:, 2], color=col, ms=3.6)
        b.text(vi * 3.8 + 1, -0.13, vl, ha="center", fontsize=6.3, va="top", transform=b.get_xaxis_transform())
    one_line(b); grid(b)
    b.set_xticks([0, 1, 2, 3.8, 4.8, 5.8]); b.set_xticklabels(["L", "M", "H"] * 2, fontsize=6)
    b.set_ylim(0.85, 1.35); b.set_ylabel("k, crop / grass within tercile", labelpad=2)
    b.text(0.02, 0.98, "across the sample", color=CROP, fontsize=5.8, transform=b.transAxes, va="top")
    b.text(0.02, 0.92, "within regions", color=INK2, fontsize=5.8, transform=b.transAxes, va="top")
    head(fig, 0.80, 0.975, "b", "Climate")
    fig.text(0.82, 0.945, "larger where VPD\nand temperature are high", fontsize=6.2, color=INK2, va="top")
    save(fig, "fig4_crop_calendar")


# ============================================================================================ Fig 5 (evaporative demand)
MO = pd.read_csv(PROC / "modification.csv").drop_duplicates(["section", "quantity"]).set_index(["section", "quantity"])


def m_(sec, name):
    r = MO.loc[(sec, name)]
    return float(r.est), float(r.ci_lo), float(r.ci_hi)


def fig_demand():
    fig = plt.figure(figsize=(190 * MM, 104 * MM))
    a = fig.add_axes([0.065, 0.17, 0.50, 0.62])
    src = [("DCA main", "DCA\n(product)", CROP), ("SCA-H", "SCA-H", INK2), ("SCA-V", "SCA-V", INK2), ("TB-V", "TB V", GRASS), ("TB-H", "TB H", GRASS)]
    for i, (k, lab, col) in enumerate(src):
        for j, g in enumerate(("VPD low", "VPD mid", "VPD high", "VPD high, outside box")):
            e, lo, hi = m_("V", f"{k}, {g}")
            x = i * 5.2 + j
            ratio_marks(a, x, e, lo, hi, color=col if j < 3 else INK3, ms=4.6 if j < 3 else 3.8)
        a.plot([i * 5.2 + j for j in range(3)], [m_("V", f"{k}, VPD {t}")[0] for t in ("low", "mid", "high")], color=col, lw=0.7, alpha=0.6)
        a.text(i * 5.2 + 1.5, -0.12, lab, ha="center", va="top", fontsize=6.6, fontweight="bold", transform=a.get_xaxis_transform())
    a.axhspan(0.903, 1.002, color=INK3, alpha=0.13, lw=0, zorder=0); a.axhline(0.95, color=INK2, lw=0.8, ls=(0, (4, 2)))
    a.text(25.2, 0.953, "structural\nbenchmark", fontsize=5.6, color=INK2, ha="right", va="bottom")
    one_line(a); grid(a); a.set_ylim(0.88, 1.46); a.set_xlim(-0.8, 25.4)
    a.set_xticks([i * 5.2 + j for i in range(5) for j in range(4)]); a.set_xticklabels(["L", "M", "H", "H*"] * 5, fontsize=5.8)
    a.set_ylabel("Wet-stage k, all-cropland / all-grassland cell")
    head(fig, 0.005, 0.975, "a", "The contrast is largest in the upper VPD tercile in every source",
         "L, M, H: terciles of mean annual maximum VPD (< 14.6, 14.6–19.6, > 19.6 hPa);\n"
         "H*: upper tercile without 30–36° N, 100–104° W; 95% intervals; filled: excludes 1")
    b = fig.add_axes([0.655, 0.56, 0.335, 0.23])
    for i, (s_, lab) in enumerate((("all seasons", "All"), ("spring", "Spring"), ("summer", "Summer"), ("autumn", "Autumn"))):
        for j, g in enumerate(("VPD low", "VPD mid", "VPD high")):
            e, lo, hi = m_("V", f"LST excess, {s_}, {g}"); x = i * 4 + j
            b.plot([x, x], [lo, hi], color=CROP, lw=1, solid_capstyle="round"); b.plot(x, e, "o", ms=3.8, mfc=CROP if (lo > 0) or (hi < 0) else "white", mec=CROP, mew=1)
        b.text(i * 4 + 1, -0.24, lab, ha="center", va="top", fontsize=6, transform=b.get_xaxis_transform())
    b.axhline(0, color=INK3, lw=0.7); grid(b); b.set_xticks([i * 4 + j for i in range(4) for j in range(3)]); b.set_xticklabels(["L", "M", "H"] * 4, fontsize=5.6)
    b.set_ylabel("Excess LST\nre-warming (K d$^{-1}$)", fontsize=6.3)
    head(fig, 0.60, 0.975, "b", "MODIS LST re-warming after rain", "Same terciles; after rain minus dry-spell placebo,\ncropland − grassland")
    c = fig.add_axes([0.655, 0.17, 0.335, 0.20])
    rows = [("≥ 15", q("k wet stage, Mar-Nov (primary)")), ("≥ 20", s2("at least 20 wet-stage pairs per cell")), ("≥ 30", s2("at least 30 wet-stage pairs per cell")),
            ("≥ 40", s2("at least 40 wet-stage pairs per cell")), ("≥ 60", s2("at least 60 wet-stage pairs per cell")), ("≥ 80", s2("at least 80 wet-stage pairs per cell"))]
    for i, (lab, v) in enumerate(rows): ratio_marks(c, i, *v, color=CROP, ms=4)
    for i, (lab, g) in enumerate((("outside\nbox", "outside box"), ("box", "box"))): ratio_marks(c, 7 + i, *m_("R", f"DCA main, {g}"), color=INK2, ms=4)
    one_line(c); grid(c); c.set_xticks(list(range(6)) + [7, 8]); c.set_xticklabels([r_[0] for r_ in rows] + ["outside\nbox", "box"], fontsize=5.8)
    c.set_ylim(0.95, 1.38); c.set_ylabel("DCA ratio", fontsize=6.3); c.set_xlabel("Minimum wet-stage pairs per cell                       Region", fontsize=6.3)
    head(fig, 0.60, 0.465, "c", "Where the sample-wide DCA contrast comes from", "Box: 30–36° N, 100–104° W (1,521 cells, 5 bootstrap blocks)")
    save(fig, "fig5_demand")


# ============================================================================================ Fig 6
def fig5():
    t = pd.read_csv(PROC / "fig_lst_trajectory_balanced.csv"); t = t[t.cohort_K == 2]
    seas = [("spring", "April–May"), ("summer", "June–August"), ("autumn", "September–October")]
    fig, axs = plt.subplots(1, 3, figsize=(190 * MM, 72 * MM), sharey=True, gridspec_kw={"wspace": 0.07})
    fig.subplots_adjust(top=0.80, bottom=0.17, left=0.08, right=0.99)
    for k, (ax, (s, sl)) in enumerate(zip(axs, seas)):
        for kind, col, ls, lab in (("rain", CROP, "-", "after rain"), ("placebo", INK3, (0, (3, 2)), "dry spell (placebo)")):
            x = t[(t.kind == kind) & (t.season == s)].sort_values("day")
            xs = np.r_[0, x.day]; e = np.r_[0, x.est]; lo = np.r_[0, x.ci_lo]; hi = np.r_[0, x.ci_hi]
            ax.fill_between(xs, lo, hi, color=col, alpha=0.18 if kind == "rain" else 0.12, lw=0)
            ax.plot(xs, e, ls=ls, color=col, lw=1.4, marker="o" if kind == "rain" else None, ms=3, mec="white", mew=0.5)
            if k == 0:
                ax.text(2.06, e[-1], lab, fontsize=6.1, va="center", color=INK)
        ax.axhline(0, color=INK3, lw=0.6)
        ax.set_xlim(0, 3.1 if k == 0 else 2.15); ax.set_xticks(range(3))
        ax.set_title(f"{'abc'[k]}   {sl}", fontsize=6.9, fontweight="bold")
        ex = SEC.loc[f"lst lst_excess3_{s}"]
        nr = int(t[(t.kind == "rain") & (t.season == s)].cells.iloc[0])
        nw = int(t[(t.kind == "rain") & (t.season == s)].windows.iloc[0])
        note(ax, 0.04, 0.96, f"slope after rain − placebo:\n{ex.est:+.2f} K d$^{{-1}}$ ({ex.ci_lo:+.2f} to {ex.ci_hi:+.2f})\n"
             f"balanced cohort: {nr:,} cells,\n{nw:,} windows", transform=ax.transAxes, va="top", fs=5.9)
        grid(ax)
    axs[0].set_ylabel("Change in relative LST since day 0,\ncropland cell − grassland cell (K)")
    axs[1].set_xlabel("Days after the first SMAP overpass following rain (MODIS Aqua, about 13:30)")
    fig.text(0.005, 0.975, "Complementary thermal evidence: after rain, the cropland surface re-warms faster than the grassland surface",
             fontsize=7.2, fontweight="bold", va="top")
    fig.text(0.005, 0.925, "Same windows on days 0–2; Daymet-confirmed rain, 2015–2020; relative LST = cell − block mean of the day; "
             "placebo: windows inside dry spells", fontsize=6.3, color=INK2, va="top")
    save(fig, "fig6_thermal")


# ============================================================================================ Fig 6
def fig6():
    runs = pd.read_csv(PROC / "hydrus_rev_runs.csv")
    con = pd.read_csv(PROC / "hydrus_rev_contrasts.csv")
    runs, con = runs[runs.draw > 0], con[con.draw > 0]  # the 99 sampled draws, as in Table 5 (the central case is excluded)
    fig = plt.figure(figsize=(190 * MM, 100 * MM))
    # (a) 0-5 cm balance, silt loam, days 0-3, medians over draws
    a = fig.add_axes([0.07, 0.17, 0.33, 0.62])
    cases = [("G", "realistic", "Grassland"), ("Hc", "controlled", "Compacted Ap\nunder grass"),
             ("B0", "controlled", "Bare soil,\ngrass history"), ("B0", "realistic", "Bare soil,\nown history")]
    x = runs[(runs.soil == "silt loam") & (runs.season == "spring")]
    for i, (scn, hist, lab) in enumerate(cases):
        m = x[(x.scn == scn) & (x["hist"] == hist)][["dS_3d", "E_3d", "q5_3d", "RWU5_3d"]].mean()
        E, R, Q = m.E_3d, m.RWU5_3d, m.q5_3d
        bottom = 0.0
        for val, col, hatch in ((E, BARE, None), (R, NOTILL, None), (max(Q, 0), GRASS, None)):
            a.bar(i, val, bottom=bottom, color=col, width=0.6, edgecolor="white", lw=0.5)
            bottom += val
        if Q < 0:
            a.bar(i, Q, color="white", width=0.6, edgecolor=GRASS, lw=0.8, hatch="////")
        a.plot([i - 0.38, i + 0.38], [-m.dS_3d, -m.dS_3d], color=INK, lw=1.4)
        a.text(i + 0.33, -m.dS_3d + 0.25, f"{-m.dS_3d:.1f}", fontsize=5.8, ha="left", va="bottom", color=INK)
    a.axhline(0, color=INK3, lw=0.6)
    a.set_xticks(range(len(cases))); a.set_xticklabels([c[2] for c in cases], fontsize=6)
    a.set_ylabel("0–5 cm water balance, days 0–3 (mm)\nlosses up, supply from below down"); grid(a)
    a.set_ylim(-4.6, 11.8); a.set_xlim(-0.5, 3.75)
    for yy, col, lab, hatch in ((11.2, BARE, "evaporation", None), (10.4, NOTILL, "root uptake", None),
                                (9.6, GRASS, "drainage through 5 cm", None)):
        a.add_patch(Rectangle((-0.42, yy - 0.25), 0.18, 0.5, fc=col, ec="none"))
        a.text(-0.18, yy, lab, fontsize=5.8, va="center")
    a.add_patch(Rectangle((-0.42, 8.55), 0.18, 0.5, fc="white", ec=GRASS, hatch="////", lw=0.8))
    a.text(-0.18, 8.8, "upward supply from below", fontsize=5.8, va="center")
    a.plot([-0.42, -0.24], [8.0, 8.0], color=INK, lw=1.4); a.text(-0.18, 8.0, "net loss", fontsize=5.8, va="center")
    head(fig, 0.005, 0.975, "a", "Exposure replaces root uptake by evaporation",
         "Silt loam, 25 mm spring rain; means over 99 draws")
    # (b) ensemble ratios of the post-change wet-stage k (pre-event normalisation; 36 k_post)
    b = fig.add_axes([0.58, 0.12, 0.40, 0.70])
    rows = [("spring", "Hc", "Compacted Ap under grass"), ("spring", "H", "Loosened Ap under grass"),
            ("spring", "B0", "Strictly bare"), ("spring", "Bc", "Compacted Ap, bare"), ("spring", "CT0", "Tilled Ap, bare"),
            ("spring", "NT", "No-till with residue"), ("autumn", "SB", "Autumn stubble"),
            ("autumn", "SBt", "Autumn stubble, tilled"), ("summer", "CS", "Summer row crop, closed canopy")]
    b.axvspan(0.903, 1.002, color=INK3, alpha=0.13, lw=0, zorder=0)
    b.axvline(0.95, color=INK2, lw=0.8, ls=(0, (4, 2)), zorder=1)
    b.axvspan(0.980, 1.205, color=CROP, alpha=0.10, lw=0, zorder=0)
    for i, (sea, scn, lab) in enumerate(rows):
        for h_, col, dy in (("controlled", INK2, 0.17), ("realistic", CROP, -0.17)):
            v = np.exp(con[(con.season == sea) & (con.scn == scn) & (con["hist"] == h_)].lr_k_post.dropna().to_numpy())
            if v.size == 0 or (scn in ("Hc", "H") and h_ == "realistic"):
                continue
            yy = -i + (0 if scn in ("Hc", "H", "CS") else dy)
            col = INK2 if scn in ("Hc", "H") else (CROP if scn == "CS" else col)
            p = np.percentile(v, [5, 25, 50, 75, 95])
            b.plot([p[0], p[4]], [yy, yy], color=col, lw=0.8, solid_capstyle="round")
            b.add_patch(Rectangle((p[1], yy - 0.11), p[3] - p[1], 0.22, fc=col, ec="white", lw=0.4, zorder=3))
            b.plot([p[2], p[2]], [yy - 0.11, yy + 0.11], color="white", lw=1.2, zorder=4)
    one_line(b, "x"); grid(b, "x")
    b.set_yticks([-i for i in range(len(rows))]); b.set_yticklabels([r_[2] for r_ in rows], fontsize=6.2)
    b.tick_params(axis="y", length=0); b.spines["left"].set_visible(False)
    b.set_xscale("log"); b.set_xticks([0.4, 0.6, 0.8, 1, 1.25, 1.6, 2.0, 2.5])
    b.set_xticklabels(["0.4", "0.6", "0.8", "1", "1.25", "1.6", "2", "2.5"]); b.minorticks_off()
    b.set_xlim(0.36, 2.7); b.set_ylim(-8.6, 0.9)
    b.set_xlabel("Post-change wet-stage k of the top 5 cm, ratio to grassland\n(boxes 25–75%, lines 5–95%, 99 draws × 3 soils)")
    b.text(0.90, 0.75, "benchmark", fontsize=5.6, color=INK2, ha="right", va="center")
    b.text(1.225, 0.75, "SMAP, VPD terciles", fontsize=5.6, color=CROP, ha="left", va="center")
    b.text(2.65, -2.0, "grass history", fontsize=5.8, color=INK2, ha="right", va="bottom")
    b.text(2.65, -2.15, "own history", fontsize=5.8, color=CROP, ha="right", va="top")
    head(fig, 0.44, 0.975, "b", "Compaction slows the top 5 cm slightly; exposure speeds it up",
         "Grey band: structural benchmark; orange band: SMAP (DCA) contrast across VPD terciles")
    save(fig, "fig7_hydrus")


if __name__ == "__main__":
    which = sys.argv[1:] or ["2", "3", "4", "5", "6", "7"]
    for w in which:
        {"2": fig2, "3": fig3, "4": fig4, "5": fig_demand, "6": fig5, "7": fig6}[w]()
