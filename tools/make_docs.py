"""Rebuild docs/TABLES.md (Tables 2-5 from results/*.csv; Tables 1 and 6 from tools/table1.md and table6.md), docs/SCRIPTS.md
(from the docstrings) and docs/FIGURES.md (from tools/captions.md). Run from the repository root: python tools/make_docs.py
"""
import ast
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]; P = ROOT / "results"; DOC = ROOT / "docs"
RE = pd.concat([pd.read_csv(P / "revision_estimates.csv"), pd.read_csv(P / "grass_subclasses.csv")]).drop_duplicates("quantity").set_index("quantity")
SE = pd.read_csv(P / "revision_secondary.csv").drop_duplicates("quantity").set_index("quantity")
MO = pd.read_csv(P / "modification.csv").drop_duplicates(["section", "quantity"]).set_index(["section", "quantity"])
DM = pd.read_csv(P / "dml_v5.csv")
f = lambda e, l, h: f"{e:.3f} ({l:.3f}–{h:.3f})"
R = lambda q: f(*RE.loc[q, ["ratio", "ci_lo", "ci_hi"]].astype(float)); n = lambda q, T=RE: f"{int(T.loc[q, 'cells']):,}"
S = lambda q: f(*SE.loc[q, ["est", "ci_lo", "ci_hi"]].astype(float))
rows = []
def r(g, v, t, c): rows.append(f"| {g} | {v} | {t} | {c} |")
def re_(g, v, q): r(g, v, R(q), n(q))
def se_(g, v, q): r(g, v, S(q), n(q, SE))
re_("Sample-wide estimate", "k_wet, March–November", "k wet stage, Mar-Nov (primary)")
for b in (1, 4): re_("Bootstrap block" if b == 1 else "", f"{b}°", f"primary k, bootstrap over {b} deg blocks")
re_("Denominator of the shares", "Conditional (classified pixels), 80% filter on them", "denominator: conditional shares, conditional 80% filter, k wet")
re_("", "Conditional shares, whole-cell sample", "denominator: conditional shares, whole-cell sample, k wet")
re_("Rate definition", "Log rate k_log", "log rate k_log, wet stage, Mar-Nov"); re_("", "Unscaled loss, same pairs", "unscaled loss rate, wet stage, Mar-Nov")
re_("", "Non-positive pairs kept", "k incl. non-positive pairs (median), wet stage"); re_("", "Pairs with Δt ≤ 2 d (≥ 10 pairs)", "k from pairs with dt <= 2 d"); re_("", "Pairs with Δt = 1 d (≥ 8 pairs)", "k from pairs with dt = 1 d")
for mp in (8, 15):
    g = f"Rain screen, Apr–Oct 2015–2020, ≥ {mp} pairs"
    re_(g, "No screen", f"k wet, Apr-Oct 2015-2020, no rain screen (>= {mp} pairs)"); re_("", "Confirmed wetting, < 1 mm between t0 and tb", f"k wet, rain-confirmed, no intermediate rain (>= {mp} pairs)")
    re_("", "Confirmed wetting, no rain from ta to tb", f"k wet, no rain from ta to tb (>= {mp} pairs)"); re_("", "Confirmed wetting, no rain from t0 to tb", f"k wet, no rain from t0 to tb (>= {mp} pairs)")
for mp in (10, 15):
    re_(f"Period, ≥ {mp} pairs", "2015–2021", f"k wet, 2015-2021 (>= {mp} pairs)"); re_("", "2022–2026", f"k wet, 2022-2026 (>= {mp} pairs)")
    re_("", "2015–2021, cells in both", f"k wet, 2015-2021, cells with >= {mp} pairs in both periods"); re_("", "2022–2026, cells in both", f"k wet, 2022-2026, cells with >= {mp} pairs in both periods")
for i, mp in enumerate((20, 30, 40, 60, 80)): se_("Minimum pairs per cell" if i == 0 else "", f"{mp}", f"at least {mp} wet-stage pairs per cell")
re_("Radiometric support", "T smoothed to 33 km", "T smoothed, Gaussian 33 km FWHM (soil smoothed too)"); re_("", "T smoothed to 40 km", "T smoothed, Gaussian 40 km FWHM (soil smoothed too)")
re_("", "Cell T, jointly with 33 km T", "cell T, jointly with smoothed 33 km T"); re_("", "33 km T, jointly with cell T", "smoothed 33 km T, jointly with cell T")
re_("", "Homogeneous neighbourhoods", "homogeneous neighbourhood |T - T33| < 0.25")
for k in (18, 27, 36): re_("", f"Thinned to {k} km spacing", f"thinned sample, {k} km spacing")
re_("Comparator", "Cropland vs grassland/pasture only", "cropland vs grassland/pasture only"); re_("", "Shrubland vs grassland/pasture", "shrubland vs grassland/pasture only"); re_("", "Cells with < 5% hay + shrubland", "main contrast, cells with hay + shrubland < 5% of the cell")
re_("Confounders", "With seasonal VOD", "primary k, with seasonal VOD"); re_("", "With slope and relief", "primary k, with slope and relief"); re_("", "West of 97° W", "primary k, west of 97 W"); re_("", "East of 97° W", "primary k, east of 97 W")
se_("Analysis choices", "Wet band > 0.6", "wet band rel > 0.6"); se_("", "Wet band > 0.8", "wet band rel > 0.8"); se_("", "Fixed-effect blocks 0.5°", "fixed-effect blocks 0.5 deg"); se_("", "Fixed-effect blocks 2° (4° bootstrap)", "fixed-effect blocks 2 deg (bootstrap 4 deg)"); se_("", "Cells ≥ 90% stable cropland + grassland", "cells >= 90% stable cropland + grassland")
for i, (a, b) in enumerate((("dca", "DCA product"), ("scah", "SCA-H"), ("scav", "SCA-V"), ("tbv", "Brightness temperature V"), ("tbh", "Brightness temperature H"))): se_("Retrieval (same rules, Apr–Oct)" if i == 0 else "", b, f"{a} k_wet")
for i, (k, b) in enumerate((("W0", "soil and climate"), ("W1", "+ terrain"), ("W2", "+ county tillage shares"))):
    x = DM[DM.term.str.contains(k + " ")].iloc[0]; r("DML" if i == 0 else "", b, f(x.est, x.ci_lo, x.ci_hi), n("k wet stage, Mar-Nov (primary)"))
T2 = "| Check | Variant | Ratio (95% CI) | Cells |\n|---|---|---|---|\n" + "\n".join(rows)
cols = ["VPD low", "VPD mid", "VPD high", "VPD high, outside box", "outside box"]
def m(q, g, kind):
    x = MO.loc[("R" if g in ("box", "outside box") else "V", f"{q}, {g}")]
    return f(x.est, x.ci_lo, x.ci_hi) if kind == "r" else f"{x.est:+.2f} ({x.ci_lo:.2f}–{x.ci_hi:.2f})".replace("-0.", "−0.").replace("–−", " to −") if x.ci_lo >= 0 else f"{x.est:+.2f} (−{abs(x.ci_lo):.2f} to {x.ci_hi:.2f})"
lines = [("DCA, March–November", "DCA main", "r"), ("DCA, April–October rules", "DCA Apr-Oct rules", "r"), ("SCA-H", "SCA-H", "r"), ("SCA-V", "SCA-V", "r"), ("Brightness temperature V", "TB-V", "r"), ("Brightness temperature H", "TB-H", "r"),
         ("DCA, share at 33 km", "DCA, share at 33 km", "r"), ("Dry stage (DCA)", "dry stage", "r"), ("LST excess, all seasons", "LST excess, all seasons", "d"), ("LST excess, spring", "LST excess, spring", "d"), ("LST excess, summer", "LST excess, summer", "d"), ("LST excess, autumn", "LST excess, autumn", "d")]
T3 = "| Source | Low VPD (< 14.6 hPa) | Middle (14.6–19.6 hPa) | High (> 19.6 hPa) | High, without 30–36° N, 100–104° W | All VPD, without it |\n|---|---|---|---|---|---|\n" + "\n".join(f"| {a} | " + " | ".join(m(q, g, k) for g in cols) + " |" for a, q, k in lines)
T4 = "| Crop type | All months | March–May | June–August | September–November |\n|---|---|---|---|---|\n" + "\n".join(f"| {lab} | " + " | ".join(R(f"{t} vs grassland only, {s}") for s in ("all", "MAM", "JJA", "SON")) + " |" for t, lab in (("winter", "Winter small grains"), ("summer", "Summer row crops"), ("spring", "Spring small grains"), ("fallow", "Fallow and idle"), ("alfalfa", "Alfalfa")))
g5 = lambda q: "{:+.2f} ({})".format(float(SE.loc[q].est), (lambda a, b: f"{a:.2f}–{b:.2f}" if a >= 0 else f"−{abs(a):.2f} to {b:.2f}".replace("to -", "to −"))(float(SE.loc[q].ci_lo), float(SE.loc[q].ci_hi))).replace("(+", "(").replace("-", "−")
T5 = "| Season | After rain | Dry-spell placebo | Excess (after rain − placebo) | Cells |\n|---|---|---|---|---|\n" + "\n".join(f"| {lab} | {g5(f'common lst_slope3_{s}')} | {g5(f'common placebo_slope3_{s}')} | {g5(f'common lst_excess3_{s}')} | {n(f'common lst_excess3_{s}', SE)} |" for s, lab in (("spring", "April–May"), ("summer", "June–August"), ("autumn", "September–October"), ("all", "All")))

T = {1: (ROOT / "tools" / "table1.md").read_text(), 6: (ROOT / "tools" / "table6.md").read_text()}
CAP = {2: "**Table 2.** Wet-stage loss-rate ratio, all-cropland / all-grassland cell of the same 1° block: sample-wide estimate and checks. DML: double machine learning. VOD: vegetation optical depth.",
       3: "**Table 3.** Contrast by tercile of mean annual maximum vapour pressure deficit (VPD): ratio of the loss rate, and excess LST re-warming (K d⁻¹, after rain minus dry-spell placebo). The sample size differs by source.",
       4: "**Table 4.** Wet-stage ratio by crop type and season, against grassland/pasture in the same 1° block (exploratory; pointwise 95% intervals).",
       5: "**Table 5.** MODIS land surface temperature after rain: crop − grass difference in the slope of relative LST over days 0–5 (K d⁻¹)."}
out = ["# Tables", "", "All values are ratios (or differences, where stated) with 95% intervals from the bootstrap over 2° blocks. Tables 2–5 are generated from [`results/`](../results); rebuild with `python tools/make_docs.py`.", "",
       "[1](#table-1) · [2](#table-2) · [3](#table-3) · [4](#table-4) · [5](#table-5) · [6](#table-6)", ""]
for k in range(1, 7):
    out += [f"## Table {k}", "", T[k].strip() if k in T else CAP[k] + "\n\n" + {2: T2, 3: T3, 4: T4, 5: T5}[k], ""]
(DOC / "TABLES.md").write_text("\n".join(out))

GROUPS = [("SMAP cells and drydowns", ["region", "01", "02b", "04", "05", "07", "07b", "08", "09"]), ("Pedons, stations and benchmark", ["03", "06", "10", "14", "17", "46"]),
          ("Sample, cell attributes and pairs", ["19", "19b", "20", "21", "22", "25", "33", "44"]), ("Rain and land surface temperature", ["30a", "30b", "30c"]),
          ("Estimates", ["fe", "29", "29b", "34", "35", "37", "45", "run"]), ("In-situ and NEON", ["24", "32a", "32b"]), ("HYDRUS-1D", ["00", "31", "36", "36b"]), ("Figures", ["41", "42", "43"])]
doc = {}
for f in sorted((ROOT / "analysis").glob("*.py")):
    d = (ast.get_docstring(ast.parse(f.read_text())) or "").split("\n\n")[0]
    doc[f.name.split("_")[0] if f.name[0].isdigit() else f.name.split("_")[0].removesuffix(".py")] = (f.name, " ".join(d.split()))
out = ["# Scripts", "", "One line per script, from its docstring; open the file for inputs, outputs and the command. Run order: [`REPRODUCE.md`](REPRODUCE.md).", ""]
used = set()
for title, keys in GROUPS:
    out += [f"## {title}", "", "| Script | What it does |", "|---|---|"]
    for k in keys:
        n, d = doc[k]; used.add(k); d = d.replace("|", "\\|")
        out.append(f"| [`{n}`](../analysis/{n}) | {d} |")
    out.append("")
assert used == set(doc), set(doc) - used
(DOC / "SCRIPTS.md").write_text("\n".join(out))

cap = (ROOT / "tools" / "captions.md").read_text()
caps = {int(m.group(1)): " ".join(b.split()) for b in cap.split("\n---\n") if (m := re.search(r"\*\*Fig\. (\d)\.\*\*", b))}
NAME = {1: "fig1_design", 2: "fig2_main_result", 3: "fig3_checks", 4: "fig4_crop_calendar", 5: "fig5_demand", 6: "fig6_thermal", 7: "fig7_hydrus"}
SCR = {1: "42_figures.py"} | {k: "43_figures_revision.py" for k in range(2, 8)}
out = ["# Figures", "", "The seven figures of the manuscript. Vector versions (PDF) are in [`figures/`](../figures). Section numbers refer to the manuscript.", ""]
for k in range(1, 8):
    out += [f"## Figure {k}", "", f"![Figure {k}](../figures/{NAME[k]}.png)", "", caps[k], "",
            f"[PDF](../figures/{NAME[k]}.pdf) · script [`{SCR[k]}`](../analysis/{SCR[k]}) (`python analysis/{SCR[k]} {k}`)", ""]
(DOC / "FIGURES.md").write_text("\n".join(out))
print("written docs/TABLES.md, SCRIPTS.md, FIGURES.md")
