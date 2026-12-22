"""Figures of the article (second design). Every number is read from data/processed.
Run: python analysis/54_figures.py [1 2 ... 17]"""
import importlib.util, sys
from pathlib import Path
_s = importlib.util.spec_from_file_location("st54", Path(__file__).parent / "54_style.py"); _m = importlib.util.module_from_spec(_s); _s.loader.exec_module(_m); globals().update({k: v for k, v in vars(_m).items() if not k.startswith("__")})


# ------------------------------------------------------------------------------------------------ concept
def soil(ax, x0, w, kind, rng, d=30.0):
    """Soil block of the concept figure: canvas in mm, y grows downwards, surface at y = 0 of the local frame `d` deep."""
    Y = soil.y; crop = kind == "crop"
    grad = np.linspace(0, 1, 60)[:, None]; cm = mpl.colors.LinearSegmentedColormap.from_list("s", ["#6b4a30", "#8a6343", "#b98f63", "#cfae84"] if not crop else ["#86623f", "#8d6846", "#b98f63", "#cfae84"])
    im = ax.imshow(grad, extent=(x0, x0 + w, Y + d, Y), cmap=cm, aspect="auto", zorder=1, interpolation="bicubic")
    n = 95 if not crop else 95; r0, r1 = (0.28, 0.85) if not crop else (0.16, 0.40)
    pts = []
    while len(pts) < n:
        x, y, r = rng.uniform(x0 + 1, x0 + w - 1), Y + rng.uniform(1.0, 11.5), rng.uniform(r0, r1)
        if all((x - a) ** 2 + (y - b) ** 2 > (r + c + 0.18) ** 2 for a, b, c in pts): pts.append((x, y, r)); ax.add_patch(Ellipse((x, y), 2.2 * r, 1.8 * r, angle=rng.uniform(0, 180), fc="#f6ecdd", ec="none", alpha=0.92, zorder=3))
    ax.add_patch(Rectangle((x0, Y), w, 6.0, fc="#4aa3d8", alpha=0.30, ec="none", zorder=4)); ax.plot([x0, x0 + w], [Y + 6] * 2, color="white", lw=1.1, ls=(0, (4, 2)), zorder=5)
    if crop:
        ax.add_patch(Rectangle((x0, Y + 13.0), w, 3.2, fc="#4f3724", ec="none", zorder=3)); ax.text(x0 + w / 2, Y + 14.6, "plough pan", color="white", ha="center", va="center", zorder=6)
        for xx in np.arange(x0 + 3, x0 + w - 1, 5.4):
            for dx in (-0.5, 0.4): ax.plot([xx + dx, xx + dx * 1.3], [Y, Y - rng.uniform(1.6, 3.0)], color="#cda75a", lw=1.8, solid_capstyle="round", zorder=6)
    else:
        for xx in np.linspace(x0 + 0.8, x0 + w - 0.8, 46):
            for _ in range(3):
                dx, h = rng.normal(0, 1.1), rng.uniform(4.0, 8.0); ax.add_patch(PathPatch(MPath([(xx, Y), (xx + 0.2 * dx, Y - h * 0.6), (xx + dx, Y - h)], [1, 3, 3]), fc="none", ec=rng.choice(["#5d9c4f", "#3f7f43", "#86b266"]), lw=1.0, zorder=6))
            ax.add_patch(PathPatch(MPath([(xx, Y), (xx + rng.normal(0, .9), Y + 7), (xx + rng.normal(0, 1.4), Y + rng.uniform(11, 21))], [1, 3, 3]), fc="none", ec="#efe0c0", lw=0.55, alpha=0.75, zorder=5))
    ax.plot([x0, x0 + w], [Y, Y], color="#33241a", lw=1.2, zorder=7)


def fat(ax, a, b, c, w=7, z=9): ax.add_patch(FancyArrowPatch(a, b, arrowstyle=f"simple,tail_width={w},head_width={w * 2.0},head_length={w * 1.15}", mutation_scale=1, fc=c, ec="white", lw=0.9, zorder=z, shrinkA=0, shrinkB=0))


def fig1():
    rng = np.random.default_rng(4); F = Fig(140); a = F.canvas(); CE, CT, CD = "#e8962e", GREEN, "#2378ad"; soil.y = 41.0
    F.head(1, 1, "a", "Converting grassland to cropland changes the soil and its cover together")
    for x0, k, n, c, t in ((2, "grass", "Grassland", GRASS, "canopy, roots and litter all year"), (86, "crop", "Cropland", CROP, "stubble or bare soil for weeks to months")):
        soil(a, x0, 62, k, rng, 27); a.text(x0 + 0.5, 9.4, n, fontsize=11, fontweight="bold", color=c, va="top"); a.text(x0 + 0.5, 14.2, t, color=INK2, va="top")
    fat(a, (11, 39.5), (11, 29.5), CE, 5); fat(a, (27, 34), (27, 22), CT, 9); fat(a, (54, 44), (54, 54), CD, 6)
    a.text(11, 28.6, "evaporation", ha="center"); a.text(27, 21, "transpiration", ha="center"); T = dict(ha="center", va="center", color="white", zorder=10, path_effects=[pe.withStroke(linewidth=2.2, foreground="#4a3422")])
    a.text(54, 56.0, "drainage", **T)
    fat(a, (97, 40), (97, 24), CE, 11); fat(a, (113, 53), (113, 43.5), "#6bb3de", 6); fat(a, (138, 44), (138, 50.5), CD, 4)
    a.text(97, 23, "more evaporation", ha="center"); a.text(113, 59.5, "water drawn up", **T); a.text(138, 59.5, "less drainage", **T)
    note(a, "many large pores\n(A horizon)", (41, 62.5), (37, 50), GRASS, GRASSL, 0.15); note(a, "fewer air-filled pores\n(Ap horizon)", (128, 29), (126, 45.5), CROP, CROPL, -0.15)
    a.plot([66.5, 66.5], [41, 47], color=INK, lw=1.0); [a.plot([65.6, 67.4], [y, y], color=INK, lw=1.0) for y in (41, 47)]; note(a, "SMAP sees\nonly the top\n0–5 cm", (75, 53.5), (67, 44), INK2, PAPER, -0.3)
    arrow(a, (66.5, 32), (83.5, 32), INK2, 2.4, head=0.6); a.text(75, 30.4, "cultivation", ha="center", va="bottom", fontweight="bold")
    F.head(1, 73, "b", "The two changes push the drying rate after rain in opposite directions")
    t = np.linspace(0, 6, 80); C = [(2, "Structure", GRASS, GRASSL, "Fewer air-filled pores\nslow the loss of water", [(0.36, CROP, "-")], "slower in cropland"), (52, "Cover", CROP, CROPL, "Exposed soil evaporates\nmore, above all in dry air", [(0.56, "#eeb397", "-"), (0.80, "#dc8353", "-"), (1.25, CROP, "-")], "faster in cropland"), (102, "Both together", INK2, PAPER, "The satellite records\nonly the net result", [], "which one dominates?")]
    for x, n, c, fc, tx, cv, res in C:
        box(a, x, 80.5, 46, 57.5, fc, c, 0.9, 2); a.text(x + 23, 84.2, n, fontsize=10, fontweight="bold", color=c, ha="center", va="center"); a.text(x + 23, 91.4, tx, ha="center", va="center", linespacing=1.2)
        g = F.ax(x + 6.5, 97.5, 36.5, 26.5, zorder=3); g.set_facecolor("white"); g.plot(t, np.exp(-0.42 * t), color=GRASS, lw=2.2, zorder=4)
        for k, col, ls in cv: g.plot(t, np.exp(-k * t), color=col, lw=2.0, ls=ls, zorder=3)
        g.set_xlim(0, 6); g.set_ylim(0, 1.08); g.set_xticks([]); g.set_yticks([]); g.set_xlabel("days after rain", labelpad=2); g.set_ylabel("soil water", labelpad=2)
        if n == "Structure": g.text(3.0, 0.46, "cropland", color=CROP, fontweight="bold"); g.text(0.65, 0.18, "grassland", color=GRASS, fontweight="bold", transform=g.transData)
        if n == "Cover": g.text(1.9, 0.56, "grassland", color=GRASS, fontweight="bold"); arrow(g, (3.05, 0.335), (1.62, 0.115), CROP, 1.8); g.text(3.15, 0.38, "cropland,\nin drier air", color=CROP, fontweight="bold", va="center", linespacing=1.05)
        if n == "Both together": g.fill_between(t, np.exp(-1.25 * t), np.exp(-0.36 * t), color=CROP, alpha=0.18, lw=0); g.text(2.55, 0.52, "cropland:\nabove or below?", color=CROP, fontweight="bold", linespacing=1.1)
        a.text(x + 23, 133.4, res, ha="center", va="center", fontweight="bold", color=c, fontsize=8.5)
    for x, sy in ((50, "+"), (100, "=")): a.text(x, 109, sy, fontsize=16, fontweight="bold", ha="center", va="center", color=INK2, zorder=9, path_effects=[pe.withStroke(linewidth=5, foreground="white")])
    F.save("fig01_concept")


# ------------------------------------------------------------------------------------------------ approach
def icon(a, k, x, y):
    if k == "pit":
        for i, c in enumerate(("#6b4a30", "#a67c52", "#d1b088")): a.add_patch(Rectangle((x - 4, y - 5 + 3.6 * i), 8, 3.6, fc=c, ec="none", zorder=4))
        a.plot([x - 4, x + 4], [y - 5] * 2, color=GREEN, lw=2.4, zorder=5)
        for i in range(7): a.add_patch(Circle((x - 3.1 + i * 1.03, y - 3.2 + 0.8 * (i % 2)), 0.34, fc="#f6ecdd", ec="none", zorder=5))
    if k == "probe":
        a.add_patch(Rectangle((x - 4.5, y + 0.3), 9, 5, fc="#a67c52", ec="none", zorder=3)); a.plot([x - 2, x - 2], [y + 0.3, y - 5.2], color=INK2, lw=1.6, zorder=4); a.add_patch(Rectangle((x - 3.6, y - 5.4), 3.2, 2.2, fc=GOLD, ec="none", zorder=5)); a.plot([x - 2, x - 2, x + 0.4], [y + 0.3, y + 2.4, y + 2.4], color=INK2, lw=1.2, zorder=4)
        for d in (-0.5, 0, 0.5): a.plot([x + 0.4, x + 3.6], [y + 2.4 + d] * 2, color="white", lw=0.9, zorder=5)
    if k == "sat":
        a.add_patch(Rectangle((x - 1.3, y - 4.6), 2.6, 2.8, fc=INK2, ec="none", zorder=5))
        for sx in (-1, 1): a.add_patch(Rectangle((x + sx * 3.1 - 1.6, y - 4.2), 3.2, 2.0, fc=GRASS, ec="white", lw=0.4, zorder=5))
        a.add_patch(Polygon([(x, y - 1.8), (x - 4, y + 4.4), (x + 4, y + 4.4)], fc=GOLD, alpha=0.35, ec="none", zorder=3)); a.add_patch(Ellipse((x, y + 4.4), 8, 1.8, fc=GREEN, ec="none", zorder=4))
    if k == "therm":
        a.plot([x - 1.6, x - 1.6], [y - 4.4, y + 2.8], color=INK3, lw=4.2, solid_capstyle="round", zorder=4); a.plot([x - 1.6, x - 1.6], [y - 1.6, y + 2.8], color=CROP, lw=2.2, solid_capstyle="round", zorder=5); a.add_patch(Circle((x - 1.6, y + 3.4), 1.5, fc=CROP, ec=INK3, lw=0.6, zorder=6)); a.add_patch(Circle((x + 2.6, y - 2.8), 1.5, fc=GOLD, ec="none", zorder=5))
        for t in np.linspace(0, 2 * np.pi, 9)[:-1]: a.plot([x + 2.6 + 2.0 * np.cos(t), x + 2.6 + 2.8 * np.cos(t)], [y - 2.8 + 2.0 * np.sin(t), y - 2.8 + 2.8 * np.sin(t)], color=GOLD, lw=1.0, zorder=5)
    if k == "tower":
        a.plot([x - 2.4, x, x + 2.4], [y + 4.6, y - 5, y + 4.6], color=INK2, lw=1.2, zorder=4)
        for i in range(4): w_ = 0.5 + 0.55 * i; a.plot([x - w_, x + w_], [y - 3 + 2.2 * i] * 2, color=INK2, lw=0.9, zorder=4)
        a.plot([x, x + 3.6], [y - 4.6] * 2, color=INK2, lw=1.2); a.add_patch(Circle((x + 3.6, y - 4.6), 0.8, fc=GRASS, ec="none", zorder=5)); a.plot([x - 4.5, x + 4.5], [y + 4.8] * 2, color=GREEN, lw=2.2)
    if k == "model":
        a.add_patch(Rectangle((x - 3, y - 5), 6, 10, fc="white", ec=INK2, lw=0.9, zorder=4))
        for i in range(8): a.plot([x - 3, x + 3], [y - 3.9 + 1.12 * i] * 2, color=INK3, lw=0.5, zorder=5)
        yy = np.linspace(-5, 5, 40); a.plot(x + 2.0 * np.tanh((yy + 1) / 1.6) - 0.1, y + yy, color=GRASS, lw=1.6, zorder=6)


def fig2():
    F = Fig(126); a = F.canvas(); b1 = pd.read_csv(PROC / "benchmark_contrast.csv").iloc[0]; e = q("k wet stage, Mar-Nov (primary)")
    COL = [(1.5, GRASS, GRASSL, "1", "What would structure\nalone predict?", [("pit", "Soil pits", "3,215 surface horizons:\nair-filled pores, A and Ap"), ("probe", "Soil sensors", "125 SCAN stations: do\npores change drying?")], "Structural benchmark", f"{BM[0]:.3f} ({BM[1]:.3f}–{BM[2]:.3f})", "about 5% slower in cropland"),
           (51.5, CROP, CROPL, "2", "What does the\nsatellite record?", [("sat", "SMAP soil moisture", "12,179 cells of 9 km in\n187 blocks of 1°"), ("therm", "Other signals", "other retrievals, brightness\nand surface temperatures")], "Observed contrast", f"{e[0]:.3f} ({e[1]:.3f}–{e[2]:.3f})", "about 8% faster in cropland"),
           (101.5, GREEN, GREENL, "3", "What can explain\nthe difference?", [("model", "HYDRUS-1D", "6,600 simulations: cover\nand structure apart"), ("tower", "Towers and stations", "SCAN, USCRN and NEON\nrecords on the ground")], "Simulated response", "1.35–1.44  |  0.96–0.98", "bare soil and compacted soil")]
    for x, c, fc, n, ttl, cards, r1, r2, r3 in COL:
        box(a, x, 1, 47, 95, fc, "none", 0, 2.5, 0); a.add_patch(Circle((x + 6, 8), 3.6, fc=c, ec="none", zorder=4)); a.text(x + 6, 8.1, n, color="white", fontweight="bold", fontsize=11, ha="center", va="center", zorder=5); a.text(x + 11.5, 8, ttl, fontsize=9, fontweight="bold", va="center", color=INK, linespacing=1.1)
        for i, (ic, h, t) in enumerate(cards):
            y = 16 + 27 * i; box(a, x + 2, y, 43, 24, "white", "none", 0, 1.8, 2); icon(a, ic, x + 8.5, y + 7); a.text(x + 14.5, y + 5.6, h, fontweight="bold", va="center", zorder=5, fontsize=8.5); a.text(x + 4.5, y + 17.6, t, va="center", linespacing=1.2, zorder=5)
        fat(a, (x + 23.5, 68), (x + 23.5, 75.5), c, 7); box(a, x + 2, 76, 43, 18, c, "none", 0, 1.8, 3)
        a.text(x + 23.5, 79.5, r1, color="white", ha="center", va="center", zorder=5); a.text(x + 23.5, 84.8, r2, color="white", ha="center", va="center", fontsize=9.5, fontweight="bold", zorder=5); a.text(x + 23.5, 90.4, r3, color="white", ha="center", va="center", zorder=5)
        arrow(a, (x + 23.5, 96.5), (x + 23.5, 103.2), INK2, 1.6, head=0.5)
    box(a, 1.5, 104, 147, 20.5, PAPER, INK2, 0.9, 2, 2); a.text(75, 109.6, "Do satellite drydowns reflect soil structure?", fontsize=10.5, fontweight="bold", ha="center", va="center", zorder=5)
    a.text(75, 118, "If they do, the observed ratio should stay near the benchmark, whatever the evaporative demand.\nA ratio above 1 needs another cause, such as exposed soil under high evaporative demand.", ha="center", va="center", linespacing=1.25, zorder=5)
    F.save("fig02_approach")


# ------------------------------------------------------------------------------------------------ design
def fig3():
    d = pd.read_csv(PROC / "fig_cells_setting.csv"); F = Fig(176); ov = F.over(); norm = mpl.colors.TwoSlopeNorm(vmin=-1, vcenter=0, vmax=1)
    F.head(1, 1, "a", "Cropland meets grassland on the Plains", "12,179 SMAP cells of 9 km in 187 blocks of 1°")
    a = F.ax(0, 10, 85, 90); lines(a); polys(a, d, d["T"], 5070, VIK, norm, zorder=2); plains(a); shp_box(a); a.add_patch(Polygon(ring(-103, -102, 41, 42, 5070), closed=True, fill=False, ec=INK, lw=1.6, zorder=8)); mapax(a, (-2.20e6, 0.50e6), (0.24e6, 3.10e6))
    for n, la, lo, dx, dy, ha in (("Konza towers", 39.105, -96.59, 6e4, 9e4, "left"), ("Sterling and Central\nPlains towers", 40.64, -103.9, -1.1e5, -1.35e5, "right")):
        for p in ([(39.105, -96.59)] if n[0] == "K" else [(40.462, -103.03), (40.816, -104.746)]): x, y = to5070.transform(p[1], p[0]); a.plot(x, y, "^", ms=6.5, mfc="#ffd23f", mec=INK, mew=0.8, zorder=9)
    x, y = to5070.transform(-96.59, 39.105); note(a, "Konza\ntowers", (x + 3.0e5, y + 3.0e5), (x, y), INK2, rad=0.2, shrink=4); x, y = to5070.transform(-104.746, 40.816); note(a, "Sterling and\nCentral Plains\ntowers", (-1.40e6, y - 1.6e5), (x, y), INK2, rad=-0.2, shrink=4)
    note(a, "highest demand,\ntested apart (Fig. 11)", (-1.45e6, 0.66e6), (-0.78e6, 0.92e6), INK2, rad=-0.2); note(a, "Great Plains\nlimit", (0.27e6, 2.80e6), (-0.05e6, 2.55e6), INK2, rad=0.25)
    a.plot([-0.10e6, 0.30e6], [0.345e6] * 2, color=INK, lw=2, solid_capstyle="butt"); a.text(0.10e6, 0.37e6, "400 km", ha="center", va="bottom")
    F.head(87, 1, "b", "One block: neighbours\nunder the same climate"); b = d[(np.floor(d.lat) == 41) & (np.floor(d.lon) == -103)]; bx = F.ax(95, 11.5, 48, 47); polys(bx, b, b["T"], 6933, VIK, norm, lw=0.8, zorder=2); bx.collections[0].set_edgecolor("white")
    X0, Y0, CS = -17367530.445161499, 7314540.830638712, 9008.055210146; bx.set_xlim(X0 + b.col.min() * CS, X0 + (b.col.max() + 1) * CS); bx.set_ylim(Y0 - (b.row.max() + 1) * CS, Y0 - b.row.min() * CS); bx.set_aspect("equal"); bx.set_xticks([]); bx.set_yticks([]); bx.set_facecolor("#ececec")
    for sp in bx.spines.values(): sp.set_visible(True); sp.set_color(INK); sp.set_linewidth(1.6)
    r = b[b.cell == 1057369].iloc[0]; bx.add_patch(Rectangle((X0 + r.col * CS, Y0 - (r.row + 1) * CS), CS, CS, fill=False, ec="black", lw=2.2, zorder=6, clip_on=False))
    F.f.canvas.draw(); T = lambda ax, p: ov.transData.inverted().transform(ax.transData.transform(p)); c0 = T(a, ring(-103, -102, 41, 42, 5070)[0:80].max(0)); bl = T(bx, (bx.get_xlim()[0], bx.get_ylim()[1])); bb = T(bx, (bx.get_xlim()[0], bx.get_ylim()[0]))
    arrow(ov, tuple(c0 + (0.6, 0.8)), (bl[0] - 1, (bl[1] + bb[1]) / 2 - 8), INK2, 1.3, -0.15)
    cax = F.ax(97, 67, 44, 2.6); cbar(F.f, cax, VIK, norm, [-1, 0, 1], ["all grassland", "half and half", "all cropland"]); F.text(119, 61.6, "Land cover of each cell (T)", ha="center", fontweight="bold")
    F.head(87, 77, "c", "Sites of the benchmark"); ix = F.ax(90, 82, 58, 34); lines(ix, True, lw=0.35); plains(ix, 0.7); p = pd.read_csv(PROC / "map_pedon_pixels.csv"); ix.plot(p.x, p.y, ".", ms=0.9, mew=0, color="#4aa56a", alpha=0.9, zorder=2, rasterized=True)
    sc = pd.read_csv(PROC / "scan_national_stations.csv").dropna(subset=["k_wet_all", "air", "ppt", "vpdmax", "tmean", "sand", "clay"]); assert len(sc) == 125; sx, sy = to5070.transform(sc.lon.to_numpy(), sc.lat.to_numpy()); ix.plot(sx, sy, "o", ms=2.8, mfc="white", mec=INK, mew=0.8, zorder=4); mapax(ix, (-2.42e6, 2.32e6), (0.22e6, 3.22e6))
    F.f.legend(handles=[Line2D([], [], marker="o", ls="", color=GREEN, ms=3.5, label="3,215 soil pits"), Line2D([], [], marker="o", ls="", mfc="white", mec=INK, ms=4, label="125 SCAN stations")], loc="upper center", bbox_to_anchor=(119 / W, 1 - 115 / 176), ncol=2, handletextpad=0.2, columnspacing=1.5)
    F.head(1, 122, "d", "How the loss rate k is read from one drydown", "the outlined cropland cell of (b)")
    e, rn = pd.read_csv(PROC / "fig_example_drydown.csv"), pd.read_csv(PROC / "fig_example_rain.csv"); c = F.ax(17, 139, 86, 28.5); rx = F.ax(17, 131.5, 86, 7, sharex=c); wet, thw = e.wet_limit[0], e.theta_w[0]
    c.axhspan(wet, 0.335, color=CROPL, lw=0, zorder=0); c.axhline(thw, color=INK2, lw=1, ls=(0, (1.2, 1.2))); c.plot(e.day, e.theta, color=CROP, lw=1.8, zorder=3); c.plot(e.day, e.theta, "o", ms=6.5, mfc=CROP, mec="white", mew=0.9, zorder=5); c.set_xlim(-4.5, 10.5); c.set_ylim(0, 0.335); c.set_yticks([0, 0.1, 0.2, 0.3]); c.set_xticks(range(-4, 11, 2)); c.set_xlabel("days since the first overpass after rain"); c.set_ylabel("soil moisture\n(m$^{\\mathrm{3}}$ m$^{\\mathrm{−3}}$)")
    c.text(-4.3, wet + 0.008, "wet stage", color=CROP, fontweight="bold", va="bottom"); c.text(-4.3, thw + 0.008, "dry floor $θ_w$", va="bottom", color=INK2)
    th, dy = e.theta.to_numpy(), e.day.to_numpy(); kk = [(th[i] - th[i + 1]) / (dy[i + 1] - dy[i]) / ((th[i] + th[i + 1]) / 2 - thw) for i in range(3)]
    for i, (at, rad) in enumerate((((2.5, 0.290), 0.2), ((2.0, 0.095), 0.0), ((6.6, 0.245), 0.2))): note(c, f"k = {kk[i]:.2f} d$^{{\\mathrm{{−1}}}}$", at, ((dy[i] + dy[i + 1]) / 2, (th[i] + th[i + 1]) / 2), CROP, rad=rad, ha="center", pad=0.22)
    rx.bar(rn.day, rn.rain, width=0.7, color="#5b9bc8"); rx.set_ylim(0, 21); rx.set_yticks([]); bare(rx, ("bottom",)); rx.tick_params(labelbottom=False, bottom=False); rx.text(-1.2, 11, "rain (17 mm on day −2)", va="center", color="#2b6c9e")
    box(ov, 107, 131.5, 42, 43.5, PAPER, INK3, 0.8, 1.8, 1); F.text(109.5, 133.8, "Loss rate of one pair\nof overpasses", fontweight="bold", linespacing=1.15, zorder=30).set_in_layout(True)
    for x_, y_, t_, z_ in ((128, 146.2, r"$k=\frac{\mathrm{water\ lost\ per\ day}}{\mathrm{water\ above\ the\ floor}}$", 10.5),): ov.text(x_, y_, t_, fontsize=z_, ha="center", va="center", zorder=30)
    ov.text(109.5, 153.5, "Only wet-stage pairs count.\nThe cell value is their median\n(at least 15 pairs). Each cell\nis compared with the others\nof its own block.", va="top", linespacing=1.22, zorder=30)
    F.save("fig03_design")


# ------------------------------------------------------------------------------------------------ setting
def fig4():
    d = pd.read_csv(PROC / "fig_cells_setting.csv"); F = Fig(162)
    P = [("vpdmax", "Air gets drier to the south", "mean annual maximum VPD (hPa)", cmc.lajolla.reversed(), (9, 28), [10, 15, 20, 25], (7, 30), "both"), ("k_wet_all", "The surface dries faster there", "wet-stage loss rate k (d$^{\\mathrm{−1}}$)", cmc.lapaz.reversed(), (0.06, 0.24), [0.06, 0.12, 0.18, 0.24], (0.04, 0.28), "max"),
         ("n", "Fewer usable pairs in the south", "wet-stage pairs per cell", cmc.devon.reversed(), (15, 140), [15, 50, 100, 140], (0, 170), "max"), ("shrub_share", "Shrubs replace grass where it is driest", "shrubland share of grass-type area", cmc.bamako.reversed(), (0, 1), [0, 0.5, 1], (-0.03, 1.03), "neither")]
    for i, (v, h, lab, cm, (lo, hi), tk, yl, ex) in enumerate(P):
        X, Y = 76 * (i % 2), 81 * (i // 2); F.head(X + 1, Y + 1, "abcd"[i], h, lab); a = F.ax(X, Y + 11, 54.5, 57.7); lines(a); x = d.dropna(subset=[v]); nm = mpl.colors.Normalize(lo, hi); polys(a, x, x[v], 5070, cm, nm, zorder=2); plains(a, 0.8); shp_box(a, INK, 1.3); mapax(a, (-2.20e6, 0.50e6), (0.24e6, 3.10e6))
        cbar(F.f, F.ax(X + 6, Y + 72, 44, 2.4), cm, nm, tk, extend=ex); b = F.ax(X + 61.3, Y + 21, 12, 39)
        for j, k in enumerate(("low", "mid", "high")):
            u = x.loc[x.ter == k, v]; p5, p25, p50, p75, p95 = np.percentile(u, [5, 25, 50, 75, 95]); b.plot([j, j], [p5, p95], color=VC[k], lw=1.4, solid_capstyle="round"); b.add_patch(FancyBboxPatch((j - 0.27, p25), 0.54, max(p75 - p25, 1e-6), boxstyle="square,pad=0", fc=VC[k], ec="none", zorder=3)); b.plot([j - 0.27, j + 0.27], [p50, p50], color="white", lw=1.8, zorder=4)
        b.set_xlim(-0.5, 2.5); b.set_ylim(*yl); b.set_xticks([0, 1, 2]); b.set_xticklabels(["low", "mid", "high"], rotation=90); bare(b, ("bottom",)); b.yaxis.tick_left(); b.tick_params(axis="y", length=0, pad=0); b.tick_params(axis="x", length=0, pad=2); grid(b); F.text(X + 66.2, Y + 12.5, "cells by VPD\ntercile", ha="center", linespacing=1.05, color=INK2)
        T = {0: ("median\n25.7 hPa", (-1.45e6, 0.72e6), (-0.78e6, 0.92e6)), 1: ("median\n0.17 d$^{\\mathrm{−1}}$", (-1.45e6, 0.72e6), (-0.78e6, 0.92e6)), 2: ("median\n38 pairs", (-1.45e6, 0.72e6), (-0.78e6, 0.92e6)), 3: ("median\n0.93", (-1.45e6, 0.72e6), (-0.78e6, 0.92e6))}[i]; note(a, T[0], T[1], T[2], INK2, rad=-0.25)
    F.save("fig04_setting")


# ------------------------------------------------------------------------------------------------ benchmark
def fig5():
    from scipy.stats import gaussian_kde
    p, t, w = (pd.read_csv(PROC / f"fig_benchmark_{x}.csv") for x in ("pedons", "stations", "draws")); bc = pd.read_csv(PROC / "benchmark_contrast.csv").iloc[0]; F = Fig(155); mi_ = lambda s_: s_.replace("-", "−")
    F.head(1, 1, "a", "Ploughed horizons hold less air", "3,215 surface horizons, same texture"); a = F.ax(4, 15, 66, 47); g = np.linspace(0, 0.44, 300); rng = np.random.default_rng(1)
    for k, col, lab, y in ((0, GRASS, "A horizon\n(not ploughed)", 1.0), (1, CROP, "Ap horizon\n(ploughed)", 0.0)):
        v = p.air_adj[p.ap == k].to_numpy(); kd = gaussian_kde(v)(g); kd = kd / kd.max() * 0.62; a.fill_between(g, y, y + kd, color=col, alpha=0.35, lw=0, zorder=2); a.plot(g, y + kd, color=col, lw=1.6, zorder=3); a.plot(v, y - 0.05 - rng.uniform(0, 0.15, v.size), ".", ms=1.3, color=col, alpha=0.3, mew=0, rasterized=True); mn = v.mean(); a.plot([mn, mn], [y, y + 0.66], color=col, lw=2, zorder=5); a.text(0.44, y + 0.56, f"{lab}\nn = {v.size:,}", ha="right", va="top", color=col, fontweight="bold", linespacing=1.15)
    mA, mP = p.air_adj[p.ap == 0].mean(), p.air_adj[p.ap == 1].mean(); a.plot([mA, mA], [0.66, 1.0], color=GRASS, lw=1, ls=":"); arrow(a, (mA, 0.76), (mP, 0.76), INK, 1.8, z=9); note(a, mi_(f"{bc.d_air:.3f}"), (0.035, 0.84), (mP, 0.76), INK2, rad=0.15, fontweight="bold"); a.set_xlim(-0.005, 0.445); a.set_ylim(-0.25, 1.7); a.set_yticks([]); bare(a); a.set_xlabel("air-filled porosity at 33 kPa (m$^{\\mathrm{3}}$ m$^{\\mathrm{−3}}$)")
    F.head(76, 1, "b", "Less air, slower drying, but uncertain", "125 SCAN stations, same climate and texture"); b = F.ax(89, 15, 59, 47); grid(b); b.scatter(t.air_partial, t.lnk_partial, s=17, fc=np.where(t.great_plains, GREEN, "white"), ec=GREEN, lw=0.9, zorder=3); x = np.linspace(t.air_partial.min(), t.air_partial.max(), 60); xm, ym = t.air_partial.mean(), t.lnk_partial.mean(); Sx = w.slope.to_numpy()[:, None] * (x - xm)[None]; lo, hi = np.percentile(Sx, [2.5, 97.5], axis=0); b.fill_between(x, ym + lo, ym + hi, color=INK, alpha=0.13, lw=0); b.plot(x, ym + bc.slope * (x - xm), color=INK, lw=2, zorder=5)
    b.set_ylim(np.log(0.0125), np.log(0.24)); b.set_yticks(np.log([0.02, 0.04, 0.08, 0.16])); b.set_yticklabels(["0.02", "0.04", "0.08", "0.16"]); b.set_xlabel("air-filled porosity (m$^{\\mathrm{3}}$ m$^{\\mathrm{−3}}$)"); b.set_ylabel("loss rate k (d$^{\\mathrm{−1}}$)", labelpad=1); note(b, mi_(f"slope {bc.slope:.2f}\n({bc.slope_lo:.2f} to {bc.slope_hi:.2f})"), (0.24, 0.89), None, INK2, tcoords="axes fraction", fontweight="bold"); b.legend(handles=[Line2D([], [], marker="o", ls="", mfc=GREEN, mec=GREEN, ms=4.5, label="Great Plains"), Line2D([], [], marker="o", ls="", mfc="white", mec=GREEN, ms=4.5, label="elsewhere")], loc="lower right", ncol=2, handletextpad=0.1, borderpad=0.1, columnspacing=1.0)
    c0 = F.canvas(); y = 77
    for x_, w_, t1, t2, c, fc in ((3, 35, "change in air-filled pores", mi_(f"{bc.d_air:.3f}"), GRASS, GRASSL), (46, 35, "effect of pores on ln k", f"{bc.slope:.2f}", GREEN, GREENL), (89, 58, "structural benchmark: ratio of loss rates", mi_(f"exp({bc.d_air:.3f} × {bc.slope:.2f}) = {BM[0]:.3f}"), INK2, PAPER)): box(c0, x_, y, w_, 14, fc, c, 1, 1.8); c0.text(x_ + w_ / 2, y + 4, t1, ha="center", va="center"); c0.text(x_ + w_ / 2, y + 9.6, t2, ha="center", va="center", fontsize=11, fontweight="bold", color=c)
    c0.text(42, y + 7, "×", fontsize=15, ha="center", va="center", fontweight="bold"); c0.text(85, y + 7, "=", fontsize=15, ha="center", va="center", fontweight="bold"); arrow(c0, (20, 71.5), (20, 76.4), GRASS, 1.6); arrow(c0, (112, 71.5), (66, 76.4), GREEN, 1.6)
    F.head(1, 95, "c", "Only under high demand does the satellite depart from the benchmark", "distribution of the ratio in 2,000 bootstrap samples; bar: 95% interval"); c = F.ax(38, 106, 78, 38); xs = np.linspace(0.82, 1.36, 500); rows = [("Benchmark", "structure alone", w.ln_benchmark, INK2, BM)] + [(f"SMAP, {n}", VR[k], w[f"ln_smap_{k}"].dropna(), VC[k], m("V", f"DCA main, VPD {k}")) for k, n in (("low", "low demand"), ("mid", "middle"), ("high", "high demand"))]
    bench(c); ref(c)
    for i, (l1, l2, v, col, e) in enumerate(rows):
        yy = 3 - i; kd = gaussian_kde(np.exp(v))(xs); kd = kd / kd.max() * 0.72; c.fill_between(xs, yy, yy + kd, color=col, alpha=0.4, lw=0, zorder=3); c.plot(xs, yy + kd, color=col, lw=1.4, zorder=4); c.plot([e[1], e[2]], [yy] * 2, color=col, lw=2.6, zorder=5, solid_capstyle="round"); c.plot(e[0], yy, "o", ms=6, mfc=col, mec="white", mew=0.9, zorder=6)
        c.text(-0.03, yy + 0.46, l1, transform=c.get_yaxis_transform(), ha="right", va="center", fontweight="bold", color=col); c.text(-0.03, yy + 0.08, l2, transform=c.get_yaxis_transform(), ha="right", va="center", color=INK2); c.text(1.02, yy + 0.27, fm(e), transform=c.get_yaxis_transform(), va="center")
    c.set_xlim(0.82, 1.36); c.set_ylim(-0.25, 3.85); c.set_yticks([]); bare(c); c.set_xticks([0.9, 1, 1.1, 1.2, 1.3]); c.set_xlabel("ratio of loss rates, cropland / grassland"); note(c, "above it", (1.075, 0.62), (1.13, 0.22), VC["high"], rad=0.15); note(c, "compatible with\nstructure alone", (1.21, 2.35), (1.055, 1.75), INK2, rad=0.15)
    F.save("fig05_benchmark")


# ------------------------------------------------------------------------------------------------ average
def fig6():
    F = Fig(157); P = "k wet stage, Mar-Nov (primary)"; F.head(1, 1, "a", "On average cropland dries faster while wet and slower once dry", "ratio of loss rates, all-cropland / all-grassland cell, with 95% interval"); a = F.ax(43, 20, 66, 50)
    R = [("Structure alone", "benchmark", BM, INK2, "D"), ("Wet stage", "March–November", q(P), CROP, "o"), ("spring", "", q("k wet, MAM"), INK, "o"), ("summer", "", q("k wet, JJA"), INK, "o"), ("autumn", "", q("k wet, SON"), INK, "o"), ("Dry stage", "March–November", q("k dry stage (rel 0.2-0.5)"), GRASS, "o")]; ys = [0, -1.35, -2.35, -3.15, -3.95, -5.2]
    bench(a); ref(a); grid(a, "x")
    for y, (l1, l2, v, c, mk) in zip(ys, R):
        main = l2 != ""; mark(a, y, v, c, ms=8 if main else 6, lw=2.6 if main else 1.7, mk=mk) if mk == "o" else (a.plot(v[1:3], [y, y], color=c, lw=2.6, solid_capstyle="round"), a.plot(v[0], y, "D", ms=7, mfc=c, mec="white", zorder=6))
        T = dict(transform=a.get_yaxis_transform(), va="center"); a.text(-0.03, y + (0.2 if main else 0), l1, ha="right", fontweight="bold" if main else "normal", color=c, **T)
        if main: a.text(-0.03, y - 0.27, l2, ha="right", color=INK2, **T)
        a.text(1.03, y, fm(v), ha="left", fontweight="bold" if c == CROP else "normal", **T)
    a.set_xlim(0.88, 1.20); a.set_ylim(-5.8, 0.6); a.set_yticks([]); bare(a); a.set_xticks([0.9, 0.95, 1, 1.05, 1.1, 1.15]); a.set_xlabel("ratio of loss rates"); direction(a, 1.055, 1.0, 0.10, one=True)
    note(a, "opposite to what\nstructure predicts", (1.138, -0.36), (1.082, -1.18), CROP, CROPL, rad=-0.2)
    F.head(1, 84, "b", "Not a chance pattern", "land cover shuffled within blocks 1,000 times"); b = F.ax(8, 99, 60, 39); pl = pd.read_csv(PROC / "fig_placebo_draws.csv"); obs = float(pl.observed.iloc[0]); assert int((np.abs(np.log(pl.ratio)) >= abs(np.log(obs))).sum()) == 0
    hh, ed = np.histogram(pl.ratio, np.arange(0.974, 1.0301, 0.002)); kp = hh > 0; assert hh.sum() == 1000; b.bar(ed[:-1][kp] + 0.001, hh[kp], width=0.0017, color="#a9b4bb", zorder=3); top = b.get_ylim()[1]; b.plot([obs, obs], [0, top * 0.62], color=CROP, lw=2.6, zorder=4); b.plot(obs, top * 0.62, "o", ms=8, color=CROP, mec="white", zorder=5); b.text(obs, top * 0.70, f"observed\n{obs:.3f}", color=CROP, ha="center", va="bottom", fontweight="bold", linespacing=1.1); note(b, "no shuffled map\ncomes close", (1.045, top * 0.30), (1.0165, top * 0.12), INK2, rad=0.2); b.set_xlim(0.965, 1.092); b.set_yticks([]); bare(b); b.set_xticks([0.98, 1, 1.02, 1.04, 1.06, 1.08]); b.set_xlabel("ratio of loss rates")
    F.head(76, 84, "c", "More cropland, faster drying", "loss rate relative to cells with < 20% cropland"); c = F.ax(89, 99, 59, 39); grid(c); ref(c, 1, False); v = [(1, 1, 1)] + [q(f"dose: crop share {k} vs < 0.2") for k in ("0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0")]; c.fill_between(range(5), [x[1] for x in v], [x[2] for x in v], color=CROP, alpha=0.12, lw=0); c.plot(range(5), [x[0] for x in v], color=CROP, lw=1.6, zorder=3); c.plot(0, 1, "s", ms=6, mfc="white", mec=INK2, mew=1.4, zorder=6)
    for i in range(1, 5): mark(c, i, v[i], CROP, False, 7, 2)
    c.set_xlim(-0.4, 4.4); c.set_ylim(0.985, 1.125); c.set_yticks([1, 1.05, 1.1]); c.set_yticklabels(["1.00", "1.05", "1.10"]); c.set_xticks(range(5)); c.set_xticklabels(["< 20", "20–40", "40–60", "60–80", "> 80"]); c.set_xlabel("cropland share of the cell (%)"); note(c, "levels off above\nabout 60%", (0.95, 1.098), (2.9, 1.053), CROP, CROPL, rad=-0.25)
    F.f.legend(handles=[Line2D([], [], color=INK, marker="o", mfc=INK, mec="white", ms=7, lw=1.8, label="interval excludes 1"), Line2D([], [], color=INK, marker="o", mfc="white", mec=INK, ms=6, lw=1.8, label="interval includes 1"), Patch(fc=BAND, label="benchmark, 95% band")], loc="lower center", bbox_to_anchor=(0.5, -0.004), ncol=3); F.save("fig06_average")


# ------------------------------------------------------------------------------------------------ checks
def fig7():
    P = "k wet stage, Mar-Nov (primary)"; M = q(P)
    G = [("How the rate is computed", "Same answer with\nevery definition;\nweaker in 1-day pairs", [("main estimate", M), ("log rate (1/τ)", q("log rate k_log, wet stage, Mar-Nov")), ("loss not scaled", q("unscaled loss rate, wet stage, Mar-Nov")), ("non-positive pairs kept", q("k incl. non-positive pairs (median), wet stage")), ("pairs up to 2 days apart", q("k from pairs with dt <= 2 d")), ("pairs 1 day apart", q("k from pairs with dt = 1 d"))]),
         ("Rain during the drydown (2015–2020)", "Same sign, but every\ninterval includes 1", [("no screen", q("k wet, Apr-Oct 2015-2020, no rain screen (>= 8 pairs)")), ("rain confirmed, dry after it", q("k wet, rain-confirmed, no intermediate rain (>= 8 pairs)")), ("same, at least 15 pairs", q("k wet, rain-confirmed, no intermediate rain (>= 15 pairs)")), ("no rain within the pair", q("k wet, no rain from ta to tb (>= 8 pairs)")), ("no rain since the wetting", q("k wet, no rain from t0 to tb (>= 8 pairs)"))]),
         ("Period (cells sampled in both)", "Stable in time", [("2015–2021", q("k wet, 2015-2021, cells with >= 15 pairs in both periods")), ("2022–2026", q("k wet, 2022-2026, cells with >= 15 pairs in both periods"))]),
         ("Satellite signal", "Other retrievals and raw\nbrightness temperature\ngive larger contrasts", [("SMAP baseline (DCA)", s("dca k_wet")), ("single channel, H (SCA-H)", s("scah k_wet")), ("single channel, V (SCA-V)", s("scav k_wet")), ("brightness temperature, V", s("tbv k_wet")), ("brightness temperature, H", s("tbh k_wet"))]),
         ("Reference cover", "Shrubs and hay do not\nset the sign", [("grassland/pasture only", q("cropland vs grassland/pasture only")), ("little hay or shrubland", q("main contrast, cells with hay + shrubland < 5% of the cell"))]),
         ("Area over which cover is averaged", "Grows at the scale of\nthe sensor footprint", [("smoothed to 33 km", q("T smoothed, Gaussian 33 km FWHM (soil smoothed too)")), ("smoothed to 40 km", q("T smoothed, Gaussian 40 km FWHM (soil smoothed too)")), ("homogeneous surroundings", q("homogeneous neighbourhood |T - T33| < 0.25"))]),
         ("Analysis choices", "Smaller in cells with\nmany pairs, which lie\nmostly outside the\ndriest region (Fig. 11)", [("wetter band (> 0.8)", s("wet band rel > 0.8")), ("wider band (> 0.6)", s("wet band rel > 0.6")), ("at least 30 pairs", s("at least 30 wet-stage pairs per cell")), ("at least 60 pairs", s("at least 60 wet-stage pairs per cell")), ("blocks of 0.5°", s("fixed-effect blocks 0.5 deg")), ("blocks of 2°", s("fixed-effect blocks 2 deg (bootstrap 4 deg)")), ("cells ≥ 90% crop + grass", s("cells >= 90% stable cropland + grassland"))])]
    n = sum(len(g[2]) + 1.35 for g in G); F = Fig(190); a = F.ax(43, 13, 45, 160); c0 = F.canvas(); y = 0.0; k = 160 / n; a.set_ylim(-n, 0); a.set_xlim(0.88, 1.40); T = dict(transform=a.get_yaxis_transform(), va="center")
    for gi, (g, rd, rows) in enumerate(G):
        h = (len(rows) + 1.15) * k; Yt = 13 - y * k; box(c0, 0.8, Yt, 148.4, h, PAPER if gi % 2 == 0 else "white", RULE if gi % 2 else "none", 0.7, 1.4, 0); a.text(-0.94, y - 0.62, g, fontweight="bold", zorder=9, bbox=dict(fc=PAPER if gi % 2 == 0 else "white", ec="none", pad=0.6), **T); c0.text(118.5, Yt + h / 2 + 0.3, rd, va="center", linespacing=1.18, color=INK, zorder=5) ; y -= 1.15
        for lab, v in rows: y -= 0.5; col = CROP if lab == "main estimate" else INK; a.text(-0.03, y, lab, ha="right", color=col, **T); mark(a, y, v, col, ms=6, lw=1.8); a.text(1.03, y, fm(v, 2), **T); y -= 0.5
        y -= 0.20
    a.patch.set_alpha(0); bench(a); ref(a); a.axvline(M[0], color=CROP, lw=1, ls=(0, (1.2, 1.6)), zorder=1); a.set_yticks([]); bare(a); a.set_xticks([0.9, 1, 1.1, 1.2, 1.3]); a.set_xlabel("ratio of loss rates, cropland / grassland"); direction(a, 1.024, 1.0, 0.10); F.text(118.5, 7.5, "Reading", fontweight="bold"); F.text(89.3, 7.5, "ratio (95% CI)", color=INK2)
    F.f.legend(handles=[Line2D([], [], color=CROP, lw=1.1, ls=(0, (1.2, 1.6)), label="main estimate"), Patch(fc=BAND, label="structure alone"), Line2D([], [], color=INK, marker="o", mfc="white", mec=INK, ms=6, lw=1.8, label="includes 1")], loc="lower center", bbox_to_anchor=(0.5, -0.004), ncol=3); F.save("fig07_checks")


# ------------------------------------------------------------------------------------------------ demand
def fig8():
    F = Fig(158); K = ("low", "mid", "high"); F.head(1, 1, "a", "Every satellite signal gives its largest contrast where the air is driest", "ratio of loss rates by tercile of maximum VPD, with 95% interval")
    S_ = [("DCA main", "SMAP baseline\n(DCA)"), ("SCA-H", "single channel\nH"), ("SCA-V", "single channel\nV"), ("TB-V", "brightness\ntemperature V"), ("TB-H", "brightness\ntemperature H")]
    for i, (k, lab) in enumerate(S_):
        a = F.ax(13 + 27.3 * i, 20, 25.5, 48); bench(a, False); ref(a, 1, False); grid(a); v = [m("V", f"{k}, VPD {z}") for z in K]; o = m("V", f"{k}, VPD high, outside box"); a.plot(range(3), [x[0] for x in v], color=INK3, lw=1.2, zorder=3)
        for j, z in enumerate(K): mark(a, j, v[j], VC[z], False, 8, 2.4); a.text(j, v[j][2] + 0.012, f"{v[j][0]:.2f}", ha="center", va="bottom", fontweight="bold" if z == "high" else "normal", zorder=9, path_effects=[pe.withStroke(linewidth=2, foreground="white")])
        mark(a, 2.75, o, INK, False, 6, 1.6, mk="s"); a.set_xlim(-0.6, 3.2); a.set_ylim(0.87, 1.50); a.set_yticks([0.9, 1, 1.1, 1.2, 1.3, 1.4]); a.set_xticks(range(3)); a.set_xticklabels(["low", "mid", "high"]); a.set_title(lab, fontsize=8, loc="center", pad=1, linespacing=1.05)
        if i: a.set_yticklabels([]); bare(a)
        else:
            a.set_ylabel("cropland / grassland", labelpad=1); arrow(a, (-0.2, 1.215), (-0.2, 1.31), CROP, 1.8); a.text(0.0, 1.26, "faster in\ncropland", color=CROP, fontweight="bold", va="center", linespacing=1.05); a.text(3.1, 0.913, "structure alone", ha="right", va="bottom", color=INK2)
        if i == 2: note(a, "without the\nhighest-demand\nregion", (0.75, 1.405), (2.78, o[2] + 0.003), INK2, rad=-0.45, pad=0.22)
    F.text(80, 74, "evaporative demand (tercile of maximum VPD)", ha="center")
    F.head(1, 83, "b", "The surface also re-warms faster", "MODIS temperature after rain, crop − grass"); b = F.ax(13, 100, 59, 42); ref(b, 0, False); grid(b)
    for i, (sn, lab) in enumerate((("all seasons", "all year"), ("spring", "Apr–May"), ("summer", "Jun–Aug"), ("autumn", "Sep–Oct"))):
        es = [m("V", f"LST excess, {sn}, VPD {g}") for g in K]; b.plot([i * 4 + j for j in range(3)], [v[0] for v in es], color=INK3, lw=1, zorder=3)
        for j, v in enumerate(es): mark(b, i * 4 + j, v, VC[K[j]], False, 6.5, 2, ref=0)
        b.text(i * 4 + 1, -0.03, lab, transform=b.get_xaxis_transform(), ha="center", va="top")
    b.set_xlim(-0.8, 14.8); b.set_ylim(-0.12, 0.80); b.set_yticks([0, 0.2, 0.4, 0.6]); b.set_xticks([]); b.set_ylabel("excess warming (K d$^{\\mathrm{−1}}$)", labelpad=1); note(b, "strongest\nin spring", (10.0, 0.70), (6.3, 0.62), INK2, rad=0.15)
    F.head(76, 83, "c", "Also within regions, for VPD\nand for temperature")
    for k, (v, lab) in enumerate((("vpdmax", "maximum VPD"), ("tmean", "mean temperature"))):
        c = F.ax(88 + 31 * k, 100, 29, 42); bench(c, False); ref(c, 1, False); grid(c)
        for sc, dx, mk, col in (("all", -0.13, "o", CROP), ("within region", 0.13, "s", INK)):
            rr = [s(f"tercile {t} of {v} ({sc})") for t in K]; c.plot(np.arange(3) + dx, [x[0] for x in rr], color=col, lw=1, alpha=0.5, zorder=3); [mark(c, i + dx, x, col, False, 6.5 if mk == "o" else 5.5, 1.8, mk=mk) for i, x in enumerate(rr)]
        c.set_xlim(-0.5, 2.5); c.set_ylim(0.87, 1.42); c.set_yticks([0.9, 1, 1.1, 1.2, 1.3, 1.4]); c.set_xticks(range(3)); c.set_xticklabels(["low", "mid", "high"]); c.set_xlabel(lab)
        if k: c.set_yticklabels([]); bare(c)
        else: c.legend(handles=[Line2D([], [], color=CROP, marker="o", ms=6, mec="white", lw=1.8, label="across sample"), Line2D([], [], color=INK, marker="s", ms=5.5, mec="white", lw=1.8, label="within regions")], loc="upper left", bbox_to_anchor=(-0.04, 1.04), handlelength=1.3, labelspacing=0.2, borderpad=0.1)
    F.f.legend(handles=[Line2D([], [], color=VC[k], marker="o", ms=7, mec="white", lw=2.2, label=f"{t}: {VR[k]}") for k, t in zip(K, ("low", "mid", "high"))] + [Line2D([], [], color=INK, marker="o", mfc="white", mec=INK, ms=6, lw=1.6, label="open: no clear difference")], loc="lower center", bbox_to_anchor=(0.5, -0.004), ncol=4, handlelength=1.5, columnspacing=1.4); F.save("fig08_demand")


# ------------------------------------------------------------------------------------------------ block by block
def fig9():
    o = pd.read_csv(PROC / "fig_block_ratio.csv"); u = pd.read_csv(PROC / "fig_block_summary.csv").set_index("ter"); F = Fig(117); F.head(1, 1, "a", "The contrast has a geography", "ratio of loss rates within each 1° block"); a = F.ax(0, 11, 82, 86.5); lines(a); nm = mpl.colors.TwoSlopeNorm(vmin=np.log(0.6), vcenter=0, vmax=np.log(1.667))
    for _, r in o.iterrows():
        w = np.clip(np.sqrt(r["info"] / o["info"].quantile(0.75)), 0.45, 1); cx, cy = r.lon1 + 0.5, r.lat1 + 0.5; a.add_patch(Polygon(ring(cx - w / 2, cx + w / 2, cy - w / 2, cy + w / 2, 5070, 8), closed=True, fc=VIK(nm(np.clip(np.log(r.ratio), np.log(0.6), np.log(1.667)))), ec="white", lw=0.4, zorder=2))
    plains(a); shp_box(a); mapax(a, (-2.20e6, 0.50e6), (0.24e6, 3.10e6)); note(a, "mostly faster\nin cropland", (-1.50e6, 0.95e6), (-0.80e6, 1.18e6), CROP, CROPL, rad=-0.2); note(a, "mixed: faster and\nslower side by side", (-1.48e6, 1.72e6), (-0.62e6, 2.02e6), INK2, rad=-0.2)
    cbar(F.f, F.ax(12, 100, 52, 2.6), VIK, nm, np.log([0.6, 0.8, 1, 1.25, 1.667]), ["0.6", "0.8", "1", "1.25", "1.67"], "both"); F.text(12, 95.8, "slower in cropland", color=GRASS, fontweight="bold"); F.text(64, 95.8, "faster", ha="right", color=CROP, fontweight="bold"); F.text(12, 108.5, "small square or circle: little cover contrast\nin the block", color=INK2)
    F.head(86, 1, "b", "Blocks lean to faster drying\nas demand rises"); b = F.ax(97, 14, 51, 46); grid(b); ref(b, 1, False); sz = 8 + 60 * np.clip(o["info"] / o["info"].quantile(0.95), 0, 1); b.scatter(o.vpdmax, np.clip(o.ratio, 0.42, 2.4), s=sz, c=[VC[t] for t in o.ter], alpha=0.75, ec="white", lw=0.5, zorder=3); b.set_yscale("log"); b.set_ylim(0.40, 2.5); b.set_yticks([0.5, 0.75, 1, 1.5, 2]); b.set_yticklabels(["0.5", "0.75", "1", "1.5", "2"]); b.minorticks_off(); b.set_xlabel("maximum VPD of the block (hPa)"); b.set_ylabel("ratio of loss rates", labelpad=1)
    print("clipped", int(((o.ratio < .42) | (o.ratio > 2.4)).sum()), o.ratio.min(), o.ratio.max())
    F.head(86, 71, "c", "Share of blocks where cropland\ndries faster"); c = F.ax(103, 84, 45, 20); c.axvline(50, color=INK2, lw=0.9, ls=(0, (3, 2)), zorder=4)
    for i, k in enumerate(("low", "mid", "high")): r = u.loc[k]; c.barh(-i, 100 * r.share_faster, color=VC[k], height=0.66, zorder=2); c.plot([100 * r.lo, 100 * r.hi], [-i, -i], color=INK, lw=1.3, zorder=5); c.text(2, -i, f"{100 * r.share_faster:.0f}%", va="center", color="white" if k != "low" else INK, fontweight="bold", zorder=6); c.text(-2, -i, f"{k} ({int(r.blocks)})", ha="right", va="center")
    c.set_xlim(0, 102); c.set_yticks([]); bare(c); c.set_xticks([0, 50, 100]); c.set_xticklabels(["0", "50% (even)", "100"]); F.text(125.5, 109, "(number of blocks in brackets)", ha="center", color=INK2); F.save("fig09_blocks")


# ------------------------------------------------------------------------------------------------ composites
def fig10():
    w, c = pd.read_csv(PROC / "fig_composite_w.csv"), pd.read_csv(PROC / "fig_composite_contrast.csv"); w, c = w[w.lag != 4], c[c.lag != 4]; F = Fig(129); F.head(1, 1, "a", "Only under high demand does cropland keep less water", "653,403 drydowns averaged by day; water left above the dry floor, relative to day 0")
    for i, t in enumerate(("low", "mid", "high")):
        X = 16 + 45 * i; a = F.ax(X, 21, 42.5, 46); grid(a); x = w[w.tercile == t]
        for kd, col in (("grass", GRASS), ("crop", CROP)): v = x[x.kind == kd].sort_values("lag"); a.fill_between(v.lag, v.lo, v.hi, color=col, alpha=0.18, lw=0); a.plot(v.lag, v.w, color=col, lw=2.2, zorder=4); a.plot(v.lag, v.w, "o", ms=5.5, mfc=col, mec="white", mew=0.8, zorder=5)
        a.set_xlim(-0.3, 6.35); a.set_ylim(0.22, 1.06); a.set_xticks(range(7)); a.set_xticklabels([]); a.set_yticks([0.4, 0.6, 0.8, 1]); F.text(X + 21, 13.2, f"{VN[t]}", ha="center", fontweight="bold", color=VC[t], fontsize=9); F.text(X + 21, 17, VR[t], ha="center", color=INK2)
        if i: a.set_yticklabels([]); bare(a)
        else: a.set_ylabel("water left (fraction)"); a.text(0.2, 0.42, "grassland", color=GRASS, fontweight="bold"); a.text(0.2, 0.33, "cropland", color=CROP, fontweight="bold")
        g3 = {k_: float(x[(x.kind == k_) & (x.lag == 3)].w.iloc[0]) for k_ in ("crop", "grass")}; d3 = c[(c.tercile == t) & (c.lag == 3)].iloc[0]
        note(a, "curves overlap" if t != "high" else "cropland keeps\nless water", (4.2, 0.93), (3.02, max(g3.values()) + 0.01), INK2 if t != "high" else CROP, "white" if t != "high" else CROPL, rad=0.15)
        b = F.ax(X, 82, 42.5, 32); grid(b); ref(b, 0, False); e = c[c.tercile == t].sort_values("lag"); b.axhspan(-0.09, 0, color=CROPL, alpha=0.6, lw=0, zorder=0); b.axhspan(0, 0.07, color=GRASSL, alpha=0.6, lw=0, zorder=0); b.plot(e.lag, e["diff"], color=VC[t], lw=1.2, alpha=0.7)
        for _, r in e.iterrows(): mark(b, r.lag, (r["diff"], r.lo, r.hi), VC[t], False, 6.5, 2, ref=0)
        b.set_xlim(-0.3, 6.35); b.set_ylim(-0.09, 0.07); b.set_xticks(range(7)); b.set_yticks([-0.08, -0.04, 0, 0.04])
        if i: b.set_yticklabels([]); bare(b)
        else: b.set_yticklabels(["−0.08", "−0.04", "0", "0.04"]); b.set_ylabel("crop − grass"); b.text(0.0, 0.062, "cropland wetter", color=GRASS, fontweight="bold", va="top"); b.text(0.0, -0.084, "cropland drier", color=CROP, fontweight="bold")
        if t == "high": note(b, f"{d3['diff']:.3f} on day 3".replace("-", "−"), (4.2, 0.052), (3.02, d3.hi), CROP, "white", rad=0.2)
    F.head(1, 71.5, "b", "Difference between the two curves, given soil and climate"); F.text(80, 119.6, "days since the first overpass after rain", ha="center"); F.text(80, 124.2, "filled symbol: 95% interval excludes 0; open: includes 0", ha="center", color=INK2); F.save("fig10_composites")


# ------------------------------------------------------------------------------------------------ influence
def fig11():
    inf = pd.read_csv(PROC / "fig_influence.csv"); F = Fig(132); full = inf.ratio_all.iloc[0]; F.head(1, 1, "a", "One region pulls the average up", f"change of the ratio (1.075) due to each 2° block"); a = F.ax(0, 11, 80, 84.5); lines(a); dv = full - inf.ratio_without; nm = mpl.colors.TwoSlopeNorm(vmin=-0.018, vcenter=0, vmax=0.018)
    for (_, r), v in zip(inf.iterrows(), dv): a.add_patch(Polygon(ring(r.lon2, r.lon2 + 2, r.lat2, r.lat2 + 2, 5070), closed=True, fc=VIK(nm(v)), ec="white", lw=0.8, zorder=2))
    plains(a); shp_box(a, INK, 1.7); mapax(a, (-2.20e6, 0.50e6), (0.24e6, 3.10e6)); r = inf.iloc[0]; x, y = to5070.transform(r.lon2 + 1, r.lat2 + 1); note(a, f"without this block\nthe ratio is {r.ratio_without:.3f}", (-1.45e6, 0.80e6), (x, y), CROP, CROPL, rad=-0.2)
    note(a, "most blocks\nchange little", (-1.55e6, 1.85e6), (-0.75e6, 2.05e6), INK2, rad=-0.2); cbar(F.f, F.ax(10, 103, 54, 2.6), VIK, nm, [-0.015, 0, 0.015], ["−0.015", "0", "+0.015"]); F.text(10, 98.8, "lowers the ratio", color=GRASS, fontweight="bold"); F.text(64, 98.8, "raises it", ha="right", color=CROP, fontweight="bold")
    F.head(84, 1, "b", "Evaporative demand matters\nmost among linked conditions"); b = F.ax(109, 17, 39, 30); ref(b); grid(b, "x"); T = "shrub share of grass-type area"; J = f"joint [VPD + {T} + log pairs]"
    for i, (k, lab) in enumerate((("VPD", "maximum\nVPD"), (T, "shrubland\nshare"), ("log pairs", "number of\npairs"))): mark(b, 2 - i + 0.17, m("M", f"T x {k}"), INK3, ms=6.5, lw=2); mark(b, 2 - i - 0.17, m("M", f"{J}: T x {k}"), CROP, ms=6, lw=2, mk="s"); b.text(-0.04, 2 - i, lab, transform=b.get_yaxis_transform(), ha="right", va="center", linespacing=1.05)
    b.set_ylim(-0.5, 2.5); b.set_yticks([]); bare(b); b.set_xlim(0.86, 1.18); b.set_xticks([0.9, 1, 1.1]); b.set_xlabel("change of the ratio per SD"); F.f.legend(handles=[Line2D([], [], color=INK3, marker="o", ms=6.5, mec="white", lw=2, label="alone"), Line2D([], [], color=CROP, marker="s", ms=6, mec="white", lw=2, label="all three together")], loc="upper left", bbox_to_anchor=(90 / W, 1 - 56.5 / 132), ncol=2, handlelength=1.4, columnspacing=1.2)
    F.head(84, 67, "c", "Outside that region the\ncontrast is small"); c = F.ax(96, 81, 52, 36); bench(c, False); ref(c, 1, False); grid(c); R = [("whole\nsample", q("k wet stage, Mar-Nov (primary)"), CROP, "o"), ("inside", m("R", "DCA main, box"), VC["high"], "s"), ("outside", m("R", "DCA main, outside box"), INK, "s")]
    for i, (l, v, col, mk) in enumerate(R): mark(c, i, v, col, False, 9, 2.8, mk=mk); c.text(i + 0.14, v[0] + 0.012, f"{v[0]:.3f}", fontweight="bold", color=col, va="bottom")
    c.set_xlim(-0.5, 2.75); c.set_ylim(0.88, 1.38); c.set_yticks([0.9, 1, 1.1, 1.2, 1.3]); c.set_xticks(range(3)); c.set_xticklabels([f"{l}\n{v[3]:,} cells" if "\n" not in l else f"all\n{v[3]:,} cells" for l, v, *_ in R]); c.set_ylabel("ratio of loss rates", labelpad=1); c.text(0.35, 0.925, "structure alone", va="center", color=INK2)
    box(F.canvas(), 2, 112, 78, 19, PAPER, INK3, 0.8, 1.8, 1); F.text(5, 114, "How to read this", fontweight="bold"); F.text(5, 118.2, "The box (30–36° N, 100–104° W) holds 12% of the\ncells and has very dry air, mostly shrubland and few\nusable pairs, so these causes cannot be told apart.", linespacing=1.2)
    F.save("fig11_influence")


# ------------------------------------------------------------------------------------------------ crops
def fig12():
    types = [("winter", "Winter small\ngrains"), ("summer", "Summer row\ncrops"), ("spring", "Spring small\ngrains"), ("fallow", "Fallow\nand idle"), ("alfalfa", "Alfalfa")]; bareM = {"winter": ((8, 10),), "summer": ((4, 5), (10, 10)), "spring": ((9, 10),)}
    F = Fig(161); F.head(1, 1, "a", "Drying depends on crop type and month (exploratory)", "ratio of the loss rate to grassland/pasture, with 95% interval, by month of the wetting"); a = F.ax(21, 15, 127, 77); nm = mpl.colors.TwoSlopeNorm(vmin=np.log(0.5), vcenter=0, vmax=np.log(1.6))
    for i, (t, lab) in enumerate(types):
        for j, mo in enumerate(range(4, 11)):
            v = RE.loc[f"{t} vs grassland only, month {mo:02d}"]; e, lo, hi = float(v.ratio), float(v.ci_lo), float(v.ci_hi); col = VIK(nm(np.log(e))); sig = lo > 1 or hi < 1; sim = v.sim_lo > 1 or v.sim_hi < 1; tc = "white" if 0.2126 * col[0] + 0.7152 * col[1] + 0.0722 * col[2] < 0.5 else INK
            a.add_patch(FancyBboxPatch((j - 0.46, i - 0.45), 0.92, 0.90, boxstyle="round,pad=0,rounding_size=0.08", fc=col, ec="black" if sim else "none", lw=2.4, zorder=5 if sim else 1)); a.text(j, i - 0.17, f"{e:.2f}" + ("*" if sig else ""), ha="center", va="center", fontsize=10, color=tc, fontweight="bold" if sig else "normal", zorder=6); a.text(j, i + 0.12, f"{lo:.2f}–{hi:.2f}", ha="center", va="center", color=tc, zorder=6)
        for w0, w1 in bareM.get(t, ()): a.plot([w0 - 4.34, w1 - 3.66], [i + 0.345] * 2, color="#ffd23f", lw=3, solid_capstyle="round", zorder=7, path_effects=[pe.Stroke(linewidth=4.4, foreground="black"), pe.Normal()])
    a.set_xlim(-0.5, 6.5); a.set_ylim(4.5, -0.5); a.set_xticks(range(7)); a.set_xticklabels(["Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct"]); a.set_yticks(range(5)); a.set_yticklabels([l for _, l in types], linespacing=1.1); a.tick_params(length=0); bare(a, ())
    cb = cbar(F.f, F.ax(21, 104, 46, 2.8), VIK, nm, np.log([0.5, 0.7, 1, 1.6]), ["0.5", "0.7", "1", "1.6"]); cb.ax.minorticks_off(); F.text(21, 99.6, "slower than grass", color=GRASS, fontweight="bold"); F.text(67, 99.6, "faster", ha="right", color=CROP, fontweight="bold")
    F.f.legend(handles=[Line2D([], [], color="#ffd23f", lw=3, path_effects=[pe.Stroke(linewidth=4.4, foreground="black"), pe.Normal()], label="bare soil or stubble (regional calendar)"), Line2D([], [], color="none", marker="$\\mathbf{*}$", mfc=INK, mec="none", ms=6, label="95% interval excludes 1"), Patch(fc="none", ec="black", lw=2.2, label="also after allowing for 35 comparisons")], loc="upper left", bbox_to_anchor=(76 / W, 1 - 98 / 161), handlelength=1.8, labelspacing=0.3)
    F.head(1, 116, "b", "Same picture by season"); o = [("k_wet_MAM", "spring", "#86b266"), ("k_wet_JJA", "summer", GOLD), ("k_wet_SON", "autumn", "#7a4f9e")]; SEAS = {"k_wet_MAM": "MAM", "k_wet_JJA": "JJA", "k_wet_SON": "SON"}; b = F.ax(21, 124, 127, 31); grid(b); ref(b, 1, False)
    for i, (t, lab) in enumerate(types):
        if i: b.axvline(i - 0.5, color=RULE, lw=0.8)
        for k, (oc, l, col) in enumerate(o): mark(b, i + (k - 1) * 0.22, q(f"{t} vs grassland only, {SEAS[oc]}"), col, False, 7.5, 2.4)
    b.set_yscale("log"); b.set_ylim(0.33, 1.9); b.set_yticks([0.4, 0.6, 1, 1.6]); b.set_yticklabels(["0.4", "0.6", "1", "1.6"]); b.minorticks_off(); b.set_xlim(-0.5, 4.5); b.set_xticks(range(5)); b.set_xticklabels([l.replace("\n", " ") for _, l in types]); b.tick_params(axis="x", length=0); b.set_ylabel("ratio to grassland", labelpad=2)
    note(b, "faster after harvest", (-0.02, 0.47), (0.21, 1.16), CROP, CROPL, rad=0.15); note(b, "slower under a\nclosed canopy", (1.0, 0.50), (1.0, 0.77), GRASS, GRASSL, rad=0.0); note(b, "fallow slower in\nautumn: unexplained", (2.45, 0.45), (3.19, 0.60), INK2, rad=0.2)
    F.f.legend(handles=[Line2D([], [], color=c_, marker="o", ms=7, mec="white", lw=2.4, label=l_) for _, l_, c_ in o], loc="upper right", bbox_to_anchor=(0.995, 1 - 114.5 / 161), ncol=3, handlelength=1.5, columnspacing=1.4); F.save("fig12_crops")


# ------------------------------------------------------------------------------------------------ LST
def fig13():
    t = pd.read_csv(PROC / "fig_lst_trajectory_balanced.csv"); t = t[t.cohort_K == 2]; F = Fig(93); 
    F.text(1, 1, "After rain, cropland surfaces warm back faster in spring and autumn", fontsize=9, fontweight="bold"); F.text(1, 5.3, "change in surface temperature since day 0, cropland minus grassland (MODIS), with 95% interval", color=INK2)
    for k, (sn, lab) in enumerate((("spring", "April–May"), ("summer", "June–August"), ("autumn", "September–October"))):
        X = 14 + 46 * k; a = F.ax(X, 19, 43, 47); grid(a); ref(a, 0, False); F.text(X - (13 if k == 0 else 1), 12.6, f"({'abc'[k]})", fontsize=9.5, fontweight="bold"); F.text(X + (5.5 if k else -6.8), 12.8, lab, fontsize=9, fontweight="bold")
        D = {}
        for kind, col, dx, mk in (("placebo", INK3, 0.05, "s"), ("rain", CROP, -0.05, "o")):
            x = t[(t.kind == kind) & (t.season == sn)].sort_values("day"); a.fill_between(np.r_[0, x.day], np.r_[0, x.ci_lo], np.r_[0, x.ci_hi], color=col, alpha=0.13, lw=0); a.plot(np.r_[0, x.day] + dx, np.r_[0, x.est], color=col, lw=2.2, ls="-" if kind == "rain" else (0, (3, 1.4)), zorder=3); a.plot(dx, 0, mk, ms=7, mfc=col, mec="white", zorder=6); D[kind] = x
            for _, r in x.iterrows(): mark(a, r.day + dx, (r.est, r.ci_lo, r.ci_hi), col, False, 7.5 if mk == "o" else 6, 2.2, ref=0, mk=mk)
        r2 = D["rain"][D["rain"].day == 2].iloc[0]; note(a, f"{r2.est:+.2f} K\nby day 2".replace("-", "−"), (0.45, 2.75) if k == 0 else (1.0, 1.75), (1.92, r2.est + (0.05 if k else 0.0)), CROP, CROPL, rad=-0.2, fontweight="bold")
        a.set_xlim(-0.22, 2.3); a.set_ylim(-1.1, 3.35); a.set_xticks([0, 1, 2]); a.set_yticks([-1, 0, 1, 2, 3])
        if k: a.set_yticklabels([]); bare(a)
        else: a.set_ylabel("temperature change (K)")
        ex = SE.loc[f"lst lst_excess3_{sn}"]; F.text(X + 21.5, 78, f"{int(r2.cells):,} cells, {int(r2.windows):,} windows", ha="center", color=INK2)
    F.text(82, 72.5, "days after the first overpass following rain", ha="center"); F.f.legend(handles=[Line2D([], [], color=CROP, marker="o", ms=7, mec="white", lw=2.2, label="after rain"), Line2D([], [], color=INK3, marker="s", ms=6, mec="white", lw=2.2, ls=(0, (3, 1.4)), label="dry spells (control)"), Line2D([], [], color=INK2, marker="o", mfc="white", mec=INK2, ms=6.5, lw=1.8, label="open: interval includes 0")], loc="lower center", bbox_to_anchor=(0.5, -0.006), ncol=3); F.save("fig13_lst")


# ------------------------------------------------------------------------------------------------ in situ
def fig14():
    ins = pd.read_csv(PROC / "insitu_check.csv"); ne = pd.read_csv(PROC / "neon_pairs.csv"); ef = pd.read_csv(PROC / "fig_neon_ef.csv"); F = Fig(168); E_, L_ = "#6f9fc8", INK
    F.head(1, 1, "a", "Stations do not resolve the contrast", "station loss rates at 5 cm, crop / grass"); a = F.ax(36, 19, 36, 50); ref(a); grid(a, "x"); a.axvspan(1.011, 1.135, color=CROP, alpha=0.16, lw=0); y = 0; T = dict(transform=a.get_yaxis_transform(), va="center")
    for oc, lab in (("k5_wet", "Whole wet stage"), ("k5_early", "First pairs after rain")):
        a.text(-0.95, y, lab, fontweight="bold", **T); y -= 1
        for ctl, cl in (("-", "no adjustment"), ("ppt+vpdmax+tmean", "same climate"), ("ppt+vpdmax+tmean+sand+clay", "same climate, soil")): r = ins[(ins.outcome == oc) & (ins.controls == ctl)].iloc[0]; mark(a, y, (r.ratio, r.ci_lo, r.ci_hi), INK, ms=7, lw=2.2); a.text(-0.04, y, cl, ha="right", **T); y -= 1
        y -= 0.35
    a.set_ylim(y + 0.7, 0.6); a.set_xlim(0.66, 1.24); a.set_xticks([0.7, 0.8, 0.9, 1, 1.1, 1.2]); a.set_xticklabels(["0.7", "0.8", "0.9", "1", "1.1", "1.2"]); a.set_yticks([]); bare(a); a.set_xlabel("ratio of loss rates"); a.text(1.073, 0.68, "SMAP", color=CROP, fontweight="bold", ha="center", va="bottom")
    F.head(77, 1, "b", "Tower sites: mostly at or below 1", "top soil sensors, about 10 cm deep, crop / grass"); b = F.ax(104, 19, 44, 50); ref(b); grid(b, "x"); y = 0; T = dict(transform=b.get_yaxis_transform(), va="center")
    for pr, pl in (("KONA/KONZ", "Konza"), ("STER/CPER", "Sterling–Central Plains")):
        b.text(-0.55, y, pl, fontweight="bold", zorder=9, bbox=dict(fc="white", ec="none", pad=0.5), **T); y -= 1
        for sn in ("spring", "summer", "autumn", "all"):
            for mt, dy, col, mk in (("k early (ratio)", 0.18, E_, "o"), ("k late (ratio)", -0.18, L_, "s")): r = ne[(ne.pair == pr) & (ne.season == sn) & (ne.metric == mt)].iloc[0]; mark(b, y + dy, (r.est, r.ci_lo, r.ci_hi), col, ms=6, lw=1.8, mk=mk)
            b.text(-0.04, y, sn if sn != "all" else "all seasons", ha="right", **T); y -= 1
        y -= 0.25
    b.set_xscale("log"); b.set_xlim(0.19, 3.2); b.set_xticks([0.25, 0.5, 1, 2]); b.set_xticklabels(["0.25", "0.5", "1", "2"]); b.minorticks_off(); b.set_ylim(y + 0.7, 0.6); b.set_yticks([]); bare(b); b.set_xlabel("ratio of loss rates"); F.f.legend(handles=[Line2D([], [], color=E_, marker="o", ms=6, mec="white", lw=1.8, label="first pairs after rain"), Line2D([], [], color=L_, marker="s", ms=6, mec="white", lw=1.8, label="later pairs")], loc="upper right", bbox_to_anchor=(0.998, 1 - 11.5 / 168), ncol=2, handlelength=1.4, columnspacing=1.2)
    c0 = F.canvas(); box(c0, 2, 82.5, 146, 15, PAPER, INK3, 0.8, 1.8); c0.text(6, 90, "Why they\nmay differ\nfrom SMAP", fontweight="bold", va="center", linespacing=1.1); c0.text(29, 90, "Many station sensors sit in grass plots beside the field, not in the crop. Sensors at 5 cm or\nintegrating about 10 cm average the fast top centimetres with slower soil below, and the\npaired tower sites also differ in soil and installation.", va="center", linespacing=1.2)
    F.head(1, 102, "c", "At Konza, cropland evaporates clearly more only in autumn", "midday evaporative fraction after rain, with 95% interval")
    for i, sn in enumerate(("spring", "summer", "autumn")):
        X = 14 + 46 * i; c = F.ax(X, 117, 43, 38); grid(c)
        for site, col, mk, dx in (("KONZ", GRASS, "o", -0.07), ("KONA", CROP, "s", 0.07)):
            v = ef[(ef.site == site) & (ef.season == sn)].sort_values("day"); c.plot(v.day + dx, v.EF, color=col, lw=2, zorder=3)
            for _, r in v.iterrows(): c.plot([r.day + dx] * 2, [r.lo, r.hi], color=col, lw=1.5, zorder=3); c.plot(r.day + dx, r.EF, mk, ms=6.5 if mk == "o" else 6, mfc=col, mec="white", mew=0.8, zorder=4)
        c.set_xlim(-0.4, 5.4); c.set_ylim(0.2, 1.0); c.set_yticks([0.2, 0.4, 0.6, 0.8, 1]); F.text(X + 21.5, 112, sn.capitalize(), ha="center", fontweight="bold")
        d_ = ne[(ne.pair == "KONA/KONZ") & (ne.season == sn) & ne.metric.str.contains("EF")]; e_ = d_[d_.metric.str.contains("0")].iloc[0] if len(d_) else None
        if e_ is not None and sn == "autumn": note(c, f"{e_.est:+.2f} on days 0–1\n({e_.ci_lo:.2f} to {e_.ci_hi:.2f})", (3.4, 0.88), (0.65, 0.59), CROP, CROPL, rad=0.25)
        if i: c.set_yticklabels([]); bare(c)
        else: c.set_ylabel("evaporative fraction"); c.text(0.0, 0.31, "prairie", color=GRASS, fontweight="bold"); c.text(0.0, 0.235, "cropland", color=CROP, fontweight="bold")
    F.text(82, 161.5, "days after the wetting", ha="center"); F.save("fig14_insitu")


# ------------------------------------------------------------------------------------------------ HYDRUS mechanism
def fig16():
    runs = pd.read_csv(PROC / "hydrus_rev_runs.csv", low_memory=False); runs = runs[runs.draw > 0]; x = runs[(runs.soil == "silt loam") & (runs.season == "spring")]; F = Fig(161); a = F.canvas(); CE, CD = "#e8962e", "#2378ad"
    F.head(1, 1, "a", "Bare soil swaps root uptake for evaporation, partly fed from below", "water of the top 5 cm in the 3 days after 25 mm of rain (mm); simulated, silt loam; arrow width follows the flux")
    S_ = [("G", "realistic", "Grassland", GRASS, 1), ("Hc", "controlled", "Compacted soil\nunder grass", "#5f93b8", 1), ("B0", "controlled", "Bare soil, after\na grass cover", "#d98a55", 0), ("B0", "realistic", "Bare soil,\nkept bare", CROP, 0)]; top, bot, rng = 52, 66, np.random.default_rng(2)
    for i, (sc, h, lab, col, veg) in enumerate(S_):
        X = 2 + 37 * i; v = x[(x.scn == sc) & (x["hist"] == h)][["dS_3d", "E_3d", "q5_3d", "RWU5_3d"]].mean(); net = -v.dS_3d; a.text(X + 17.5, 15.5, lab, ha="center", va="center", fontweight="bold", fontsize=9, color=col, linespacing=1.1)
        a.add_patch(Rectangle((X, top), 35, bot - top, fc="#8a6343", ec="none", zorder=1)); a.add_patch(Rectangle((X, bot), 35, 14, fc="#c9a67b", ec="none", zorder=1)); a.plot([X, X + 35], [bot, bot], color="white", lw=1.1, ls=(0, (4, 2)), zorder=3); a.plot([X, X + 35], [top, top], color="#33241a", lw=1.4, zorder=4)
        n = 26; r1 = 0.75 if sc != "Hc" else 0.38
        for _ in range(n): r_ = rng.uniform(0.25, r1); a.add_patch(Ellipse((X + rng.uniform(1.5, 33.5), rng.uniform(top + 1.4, bot - 1.4)), 2 * r_, 1.7 * r_, fc="#f6ecdd", ec="none", alpha=0.85, zorder=2))
        if veg:
            for xx in np.linspace(X + 0.8, X + 34.2, 30):
                for _ in range(2): dx, hh = rng.normal(0, 0.9), rng.uniform(2.4, 5.0); a.add_patch(PathPatch(MPath([(xx, top), (xx + 0.2 * dx, top - hh * 0.6), (xx + dx, top - hh)], [1, 3, 3]), fc="none", ec=rng.choice(["#5d9c4f", "#3f7f43", "#86b266"]), lw=0.9, zorder=5))
        wd = lambda mm: 3.0 + 1.55 * mm; TK = dict(ha="center", fontweight="bold", zorder=12)
        L = 10 + 1.05 * v.E_3d; xe = X + (9.5 if veg else 17.5); fat(a, (xe, top + 3.5), (xe, top - L), CE, wd(v.E_3d)); a.text(xe, top - L - 1.2, f"{v.E_3d:.1f}", va="bottom", fontsize=9.5, **TK)
        if v.RWU5_3d > 0.01: fat(a, (X + 25, top + 3.5), (X + 25, top - 12.5), GREEN, wd(v.RWU5_3d)); a.text(X + 25, top - 13.7, f"{v.RWU5_3d:.1f}", va="bottom", fontsize=9.5, **TK)
        if v.q5_3d > 0: fat(a, (X + 17.5, bot - 3.5), (X + 17.5, bot + 7), CD, wd(v.q5_3d) + 1); a.text(X + 17.5, bot + 11, f"{v.q5_3d:.1f} drains", va="center", **TK)
        else: fat(a, (X + 17.5, bot + 7.5), (X + 17.5, bot - 4.0), "#63b0de", wd(-v.q5_3d) + 1.5); a.text(X + 17.5, bot + 11, f"{-v.q5_3d:.1f} drawn up", va="center", **TK)
        box(a, X + 3.5, 82, 28, 9.5, col, "none", 0, 1.6, 3); a.text(X + 17.5, 86.8, f"net loss {net:.1f}", color="white", ha="center", va="center", fontweight="bold", fontsize=9.5, zorder=5); print(sc, h, v.round(2).to_dict(), round(net, 2))
    F.f.legend(handles=[Patch(fc=CE, label="evaporation"), Patch(fc=GREEN, label="root uptake"), Patch(fc=CD, label="drainage below 5 cm"), Patch(fc="#63b0de", label="upward supply")], loc="upper center", bbox_to_anchor=(0.5, 1 - 92.5 / 161), ncol=4, handlelength=1.2, columnspacing=1.8)
    F.head(1, 101, "b", "Laid bare after a grass cover, soil dries faster for about three days", "simulated moisture of the top 5 cm in spring; median of 99 parameter sets, shading 25–75%"); th = pd.read_csv(PROC / "fig_hydrus_theta.csv")
    C = [("G", "r", "grassland", GRASS, "-"), ("B0", "c", "bare, after a grass cover", "#e39a5b", (0, (4, 1.3))), ("B0", "r", "kept bare", CROP, "-"), ("NT", "r", "no-till with residue", GREEN, "-")]
    for i, (so, sl) in enumerate((("siltloam", "Silt loam"), ("loam", "Loam"), ("sandyloam", "Sandy loam"))):
        X = 14 + 46 * i; c = F.ax(X, 116, 43, 29); grid(c)
        for sc, h, lab, col, ls in C:
            v = th[(th.soil == so) & (th.season == "spring") & (th.scn == sc) & (th["hist"] == h) & (th.day <= 8)]
            if h == "r" and sc != "NT": c.fill_between(v.day, v.p25, v.p75, color=col, alpha=0.14, lw=0)
            c.plot(v.day, v.p50, color=col, lw=2.1, ls=ls, zorder=4, label=lab)
        c.set_xlim(0, 8); c.set_ylim(0.06, 0.42); c.set_xticks(range(0, 9, 2)); c.set_yticks([0.1, 0.2, 0.3, 0.4]); c.text(0.97, 0.95, sl, transform=c.transAxes, ha="right", va="top", fontweight="bold")
        if i: c.set_yticklabels([]); bare(c)
        else: c.set_ylabel("θ (m$^{\\mathrm{3}}$ m$^{\\mathrm{−3}}$)"); h_ = c.get_legend_handles_labels()
    F.text(82, 150.3, "days after rain", ha="center"); F.f.legend(*h_, loc="lower center", bbox_to_anchor=(0.5, -0.008), ncol=4, handlelength=2, columnspacing=1.6); F.save("fig16_hydrus_water")


# ------------------------------------------------------------------------------------------------ HYDRUS scenarios
def fig15():
    con = pd.read_csv(PROC / "hydrus_rev_contrasts.csv", low_memory=False); con = con[con.draw > 0]; F = Fig(164); c0 = F.canvas()
    F.text(1, 1, "Exposure raises the loss rate more than compaction lowers it", fontsize=9, fontweight="bold"); F.text(1, 5.3, "simulated loss rate after rain, ratio to grassland; box 25–75% and line 5–95% of 99 parameter sets", color=INK2)
    G = [("Only the soil changes", GRASS, GRASSL, [("spring", "Hc", "compacted"), ("spring", "H", "freshly loosened")], "small effect:\nbelow or near 1"), ("Only the cover changes", CROP, CROPL, [("spring", "B0", "strictly bare")], "large effect"), ("Soil and cover change", "#8a4f2a", "#f5ece3", [("spring", "Bc", "compacted, bare"), ("spring", "CT0", "tilled, bare")], "exposure\noutweighs\ncompaction"), ("Residue protects the soil", GREEN, GREENL, [("spring", "NT", "no-till with residue"), ("autumn", "SB", "standing stubble"), ("autumn", "SBt", "stubble, then tilled")], "residue damps it,\ntillage restores it"), ("Summer crop", GOLD, GOLDL, [("summer", "CS", "closed canopy")], "SMAP: 0.87, not\nreproduced")]
    rowh, y, a = 5.6, 24.0, F.ax(46, 24, 58, 112); a.patch.set_alpha(0); a.set_ylim(136, 24); a.set_xscale("log"); a.set_xlim(0.4, 2.6); MK = {"sandy loam": "^", "loam": "o", "silt loam": "s"}; T = dict(transform=a.get_yaxis_transform(), va="center"); res = []
    for g, col, fc, rows, rd in G:
        lines_ = [(sea, sc, lab, h) for sea, sc, lab in rows for h in (("controlled", "realistic") if sc not in ("Hc", "H", "CS") else (("controlled",) if sc != "CS" else ("realistic",)))]; h0 = 5.2 + rowh * len(lines_) + 1.6; box(c0, 0.8, y, 148.4, h0, fc, "none", 0, 1.6, 0); c0.text(3, y + 3.2, g, fontweight="bold", color=INK, va="center", zorder=6, fontsize=8.5); c0.text(126, y + h0 / 2, rd, va="center", linespacing=1.15, zorder=6); yy = y + 5.2 + rowh / 2
        for sea, sc, lab, h in lines_:
            gx = con[(con.season == sea) & (con.scn == sc) & (con["hist"] == h)]; v = np.exp(gx.lr_k_post.dropna()); p5, p25, p75, p95 = np.percentile(v, [5, 25, 75, 95]); med = np.exp(gx.groupby("soil").lr_k_post.median()); dk = h == "realistic" and sc not in ("CS",)
            a.plot([p5, p95], [yy, yy], color=col, lw=1.3, zorder=3); a.add_patch(FancyBboxPatch((p25, yy - 1.5), p75 - p25, 3.0, boxstyle="square,pad=0", fc="white" if dk else col, ec=col, lw=1.2, alpha=1 if dk else 0.55, zorder=3))
            for so, mk in MK.items(): a.plot(med[so], yy, mk, ms=5.2, mfc="white", mec=INK, mew=1.1, zorder=6)
            a.text(-0.03, yy, lab if h == "controlled" or sc == "CS" else "own history", ha="right", color=INK if not dk else INK2, **T); a.text(1.03, yy, f"{med.min():.2f}–{med.max():.2f}", **T); yy += rowh
        y += h0 + 1.2
    print("end y", y); a.set_ylim(y, 24); a.set_position([46 / W, 1 - y / 164, 58 / W, (y - 24) / 164]); bench(a); ref(a); a.set_yticks([]); bare(a); a.set_xticks([0.5, 0.7, 1, 1.4, 2]); a.set_xticklabels(["0.5", "0.7", "1", "1.4", "2"]); a.minorticks_off(); a.set_xlabel("loss rate relative to grassland", labelpad=1)
    x1 = 46 + 58 * np.log(1 / 0.4) / np.log(2.6 / 0.4); arrow(c0, (x1 - 1, 17.5), (x1 - 8, 17.5), GRASS, 1.5); arrow(c0, (x1 + 1, 17.5), (x1 + 8, 17.5), CROP, 1.5); c0.text(x1 - 9, 17.5, "slower than\ngrassland", ha="right", va="center", color=GRASS, fontweight="bold", linespacing=1.05); c0.text(x1 + 9, 17.5, "faster than\ngrassland", va="center", color=CROP, fontweight="bold", linespacing=1.05); F.text(106, 14.3, "medians of\nthe three soils", color=INK2, linespacing=1.05); F.text(126, 16.1, "Reading", fontweight="bold")
    F.f.legend(handles=[Line2D([], [], ls="", marker=mk, mfc="white", mec=INK, ms=5.2, mew=1.1, label=so) for so, mk in MK.items()] + [Patch(fc=BAND, label="structural benchmark"), Patch(fc=INK3, ec=INK3, alpha=0.6, label="grass history"), Patch(fc="white", ec=INK3, lw=1.2, label="own history")], loc="lower center", bbox_to_anchor=(0.5, -0.006), ncol=6, handlelength=1.1, columnspacing=1.0, handletextpad=0.4); F.save("fig15_hydrus_scenarios")


# ------------------------------------------------------------------------------------------------ synthesis
def fig17():
    F = Fig(149); a = F.canvas(); K = ("low", "mid", "high"); c = pd.read_csv(PROC / "fig_composite_contrast.csv"); F.head(1, 1, "a", "All lines of evidence, by evaporative demand", "cropland against grassland, with 95% interval")
    day3 = [tuple(c[(c.tercile == k) & (c.lag == 3)][["diff", "lo", "hi"]].iloc[0]) for k in K]; sm = [m("V", f"DCA main, VPD {k}") for k in K]
    ROW = [("Structure alone", "benchmark, no satellite data", [BM] * 3, 1, 1), ("SMAP loss rate", "baseline product (DCA)", sm, 1, 1), ("SMAP loss rate", "single channel, H", [m("V", f"SCA-H, VPD {k}") for k in K], 1, 1), ("SMAP loss rate", "single channel, V", [m("V", f"SCA-V, VPD {k}") for k in K], 1, 1), ("Brightness temperature", "V polarisation", [m("V", f"TB-V, VPD {k}") for k in K], 1, 1), ("Brightness temperature", "H polarisation", [m("V", f"TB-H, VPD {k}") for k in K], 1, 1), ("Mean drying curves", "water left on day 3 (% points)", [tuple(100 * z for z in d_) for d_ in day3], 0, -1), ("Surface re-warming", "MODIS, difference in K d$^{\\mathrm{−1}}$", [m("V", f"LST excess, all seasons, VPD {k}") for k in K], 0, 1)]
    X0, CW, Y0, RH = 46, 34.3, 21, 9.6
    for j, k in enumerate(K): box(a, X0 + CW * j + 0.6, 11.3, CW - 1.2, 8.6, VC[k], "none", 0, 1.4, 1); a.text(X0 + CW * (j + 0.5), 13.9, VN[k], ha="center", va="center", color="white" if k != "low" else INK, fontweight="bold", zorder=4); a.text(X0 + CW * (j + 0.5), 17.4, VR[k], ha="center", va="center", color="white" if k != "low" else INK, zorder=4)
    for i, (l1, l2, vs, rf, sg) in enumerate(ROW):
        y = Y0 + RH * i + (1.6 if i else 0); a.text(1.5, y + 3.1, l1, fontweight="bold", va="center"); a.text(1.5, y + 6.7, l2, va="center", color=INK2)
        for j, v in enumerate(vs):
            up = (v[1] > rf) if sg > 0 else (v[2] < rf); dn = (v[2] < rf) if sg > 0 else (v[1] > rf); fc, tc = (CROP, "white") if up else ((GRASS, "white") if dn else ("#e9e8e4", INK)); x = X0 + CW * j; box(a, x + 0.6, y, CW - 1.2, RH - 1.1, fc, "none", 0, 1.3, 2); d = 3 if rf else (1 if l1[0] == "M" else 2)
            t = f"{v[0]:.2f}" if rf else ("0.0" if abs(v[0]) < 0.05 and d == 1 else f"{v[0]:+.{d}f}"); iv = f"{v[1]:.2f}–{v[2]:.2f}" if rf else f"{v[1]:.{d}f} to {v[2]:.{d}f}"; a.text(x + 7.2, y + RH / 2 - 0.45, t.replace("-", "−"), ha="center", va="center", color=tc, fontweight="bold", fontsize=9.5, zorder=4); a.text(x + CW - 2.4, y + RH / 2 - 0.45, iv.replace("-", "−"), ha="right", va="center", color=tc, zorder=4)
    yb = Y0 + RH * len(ROW) + 3.6; X = 46.6
    for fc, t in ((CROP, "points to faster drying in cropland"), ("#e9e8e4", "no clear difference")): box(a, X, yb, 5, 3.6, fc, "none", 0, 0.8, 2); a.text(X + 6.4, yb + 1.9, t, va="center"); X += 60
    Y = yb + 9; F.head(1, Y, "b", "What a satellite drydown can and cannot tell"); Y += 7; H = 149 - Y - 1.5
    for x, w, col, fc, h, t in ((1.5, 46, CROP, CROPL, "It varies with", "• evaporative demand\n• cover, residue and season\n• the retrieval product\n• the area over which cover\n   is averaged"), (52, 46, GRASS, GRASSL, "It does not show", "• better structure when\n   cropland dries faster\n• intact structure when there\n   is no difference: cover and\n   structure can cancel"), (102.5, 46, GREEN, GREENL, "To infer structure", "• compare within the same\n   demand, cover and season\n• report product and support\n• check against pedons\n   and stations")):
        box(a, x, Y, w, H, fc, col, 1, 2); a.text(x + w / 2, Y + 4.6, h, ha="center", va="center", fontweight="bold", fontsize=9.5, color=col); a.text(x + 3.5, Y + 8.6, t, va="top", linespacing=1.28)
    for x in (47.9, 98.4): arrow(a, (x, Y + H / 2), (x + 3.7, Y + H / 2), INK2, 1.6)
    F.save("fig17_synthesis")


if __name__ == "__main__":
    for n in sys.argv[1:] or [str(i) for i in range(1, 18)]: globals()["fig" + n]()
